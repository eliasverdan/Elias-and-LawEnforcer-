#!/usr/bin/env python3
"""
k3_sampler.py  --  Stage 1 foundation: point sampling and the sigma-measure
                   on a quartic K3 in P^3.

This is the part of Stage 1 where correctness matters and where bugs are
silent, so it is built and validated BEFORE any machine learning is attached.
Pure numpy; no TensorFlow dependency.

WHAT IT DOES
------------
1. Samples points on a quartic K3 by intersecting random lines in P^3 with the
   hypersurface (Shiffman-Zelditch / Douglas et al.): a line z(t) = p + t q
   meets a quartic in exactly 4 points, obtained as roots of a degree-4
   polynomial.  Exact, no rejection sampling, no root-finding iteration.

2. Computes, at each point, the ratio

       r  =  (omega^2 / 2)  /  (Omega ^ Omegabar)

   which is the object the Ricci-flat condition sets to a constant.  The
   coordinate volume element cancels in the ratio, leaving

       r  =  det(g_pullback) * |dQ/da_dep|^2

   with g the pullback of the ambient Fubini-Study metric to the hypersurface
   and a_dep the locally eliminated affine coordinate.

3. Computes the accuracy measure

       sigma = <|1 - r/kappa|>_CY ,      kappa = <r>_CY

   the standard Monge-Ampere residual.  sigma = 0 exactly for a Ricci-flat
   metric; for the Fubini-Study metric it is O(0.1).  This is the number
   Stage 1 must drive down and validate against the literature.

NUMERICAL CARE TAKEN
--------------------
* the patch index is chosen as argmax |z_i|, so no coordinate is ever near
  zero in the denominator;
* the eliminated coordinate is chosen as argmax |dQ/da|, so the implicit
  function theorem is applied in its best-conditioned direction;
* sampling weights w = 1/r_FS convert the line-induced (Fubini-Study) measure
  to the Calabi-Yau measure Omega ^ Omegabar;
* every stage carries a self-check.

Author: gate-526 follow-on, Stage 1 of NUMERICAL_STACK_SETUP_v94.md
"""

from __future__ import annotations

import numpy as np

# --------------------------------------------------------------------------
# The hypersurface.  Fermat quartic by default; psi deforms it off Fermat so
# that genericity can be tested (the Dwork pencil).
# --------------------------------------------------------------------------


class Quartic:
    """Q(z) = sum z_i^4  -  4 psi z_0 z_1 z_2 z_3   (Dwork pencil; psi=0 Fermat)."""

    def __init__(self, psi: complex = 0.0):
        self.psi = complex(psi)

    def value(self, z):
        z = np.asarray(z)
        return (z ** 4).sum(axis=-1) - 4 * self.psi * np.prod(z, axis=-1)

    def grad(self, z):
        """dQ/dz_i, shape (..., 4)."""
        z = np.asarray(z)
        g = 4 * z ** 3
        if self.psi != 0:
            prod = np.prod(z, axis=-1, keepdims=True)
            with np.errstate(divide="ignore", invalid="ignore"):
                g = g - 4 * self.psi * np.where(z != 0, prod / z, 0.0)
        return g

    def line_coeffs(self, p, q):
        """Coefficients c_0..c_4 of Q(p + t q) as a polynomial in t.

        For the Fermat part sum (p_i + t q_i)^4 the binomial expansion is
        exact and term-by-term.  The psi term is a product of four linear
        factors, expanded by convolution.
        """
        c = np.zeros(5, dtype=complex)
        binom = [1, 4, 6, 4, 1]
        for k in range(5):
            c[k] = binom[k] * np.sum(p ** (4 - k) * q ** k)
        if self.psi != 0:
            poly = np.array([1.0 + 0j])
            for i in range(4):
                poly = np.convolve(poly, np.array([p[i], q[i]]))  # p_i + t q_i
            # np.convolve here yields ascending powers since each factor is
            # given ascending; verify length
            c = c - 4 * self.psi * poly[::-1][::-1][:5]
        return c


# --------------------------------------------------------------------------
# Sampling
# --------------------------------------------------------------------------

def sample_points(Q: Quartic, n_lines: int, rng: np.random.Generator):
    """Intersect n_lines random lines with Q; return points in C^4 (projective
    representatives, normalised so max|z_i| = 1)."""
    pts = []
    for _ in range(n_lines):
        p = rng.normal(size=4) + 1j * rng.normal(size=4)
        q = rng.normal(size=4) + 1j * rng.normal(size=4)
        c = Q.line_coeffs(p, q)
        # numpy.roots wants descending powers
        roots = np.roots(c[::-1])
        for t in roots:
            z = p + t * q
            m = np.max(np.abs(z))
            if m > 0 and np.isfinite(m):
                pts.append(z / m)
    return np.array(pts)


# --------------------------------------------------------------------------
# Geometry at a point:  pullback FS metric and the ratio r
# --------------------------------------------------------------------------

def ratio_at(Q: Quartic, z: np.ndarray):
    """Return r = det(g_pullback) * |dQ/da_dep|^2 at a projective point z.

    Returns None if the point is too degenerate to use.
    """
    imax = int(np.argmax(np.abs(z)))
    w = z / z[imax]                      # affine patch, w[imax] = 1
    others = [i for i in range(4) if i != imax]

    # Q restricted to the patch is a function of the three affine coords.
    # Its gradient there is the ambient gradient in those slots.
    g_amb = Q.grad(w)
    dQ = g_amb[others]                   # dQ/da for the 3 affine coords

    idep_local = int(np.argmax(np.abs(dQ)))
    dQ_dep = dQ[idep_local]
    if abs(dQ_dep) < 1e-10:
        return None
    free_local = [k for k in range(3) if k != idep_local]

    # Jacobian J: d(a_1,a_2,a_3) / d(u,v),  3x2
    J = np.zeros((3, 2), dtype=complex)
    for col, k in enumerate(free_local):
        J[k, col] = 1.0
        J[idep_local, col] = -dQ[k] / dQ_dep

    # Ambient Fubini-Study metric in affine coords a (3 of them):
    #   K = log(1 + |a|^2),  G_ab = (delta_ab (1+|a|^2) - conj(a_a) a_b)/(1+|a|^2)^2
    a = w[others]
    s = 1.0 + np.vdot(a, a).real
    G = (np.eye(3) * s - np.outer(np.conj(a), a)) / s ** 2

    g = J.conj().T @ G @ J               # 2x2 hermitian pullback
    det_g = np.linalg.det(g).real
    if not np.isfinite(det_g) or det_g <= 0:
        return None

    return det_g * abs(dQ_dep) ** 2


def sigma_measure(Q: Quartic, pts: np.ndarray):
    """Weighted Monge-Ampere residual.

    Points from the line construction are distributed with respect to the
    Fubini-Study volume on the hypersurface, so converting to the Calabi-Yau
    measure Omega ^ Omegabar uses weights w = 1/r_FS.
    """
    rs = []
    for z in pts:
        r = ratio_at(Q, z)
        if r is not None and r > 0:
            rs.append(r)
    rs = np.array(rs)
    wts = 1.0 / rs                       # FS volume -> CY volume
    kappa = np.sum(wts * rs) / np.sum(wts)
    sigma = np.sum(wts * np.abs(1.0 - rs / kappa)) / np.sum(wts)
    return sigma, kappa, rs, wts


# --------------------------------------------------------------------------
# Self-checks
# --------------------------------------------------------------------------

def main():
    print("=" * 74)
    print("K3 SAMPLER + SIGMA-MEASURE  --  Stage 1 foundation, self-check")
    print("=" * 74)

    passed = failed = 0

    def check(name, cond, detail=""):
        nonlocal passed, failed
        ok = bool(cond)
        if ok:
            passed += 1
        else:
            failed += 1
        print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f" -- {detail}" if detail else ""))

    rng = np.random.default_rng(20260809)

    for psi, label in ((0.0, "Fermat  (psi=0)"), (0.5, "Dwork   (psi=0.5)")):
        print(f"\n--- {label} ---")
        Q = Quartic(psi)
        pts = sample_points(Q, n_lines=1500, rng=rng)

        check(f"{label}: 4 points per line",
              abs(len(pts) - 4 * 1500) <= 8, f"{len(pts)} points from 1500 lines")

        res = np.abs(Q.value(pts))
        check(f"{label}: points lie ON the quartic",
              np.max(res) < 1e-8, f"max |Q(z)| = {np.max(res):.3e}")

        sig, kap, rs, wts = sigma_measure(Q, pts)
        print(f"       kappa = {kap:.6f}")
        print(f"       sigma = {sig:.6f}   <- Fubini-Study baseline")
        check(f"{label}: sigma is a sane O(0.1) FS baseline",
              0.01 < sig < 1.0, f"sigma = {sig:.4f}")
        check(f"{label}: r is strictly positive everywhere used",
              np.all(rs > 0))

        # Convergence: sigma must be stable as N grows (Monte-Carlo, so
        # compare two independent halves).
        h = len(pts) // 2
        s1, _, _, _ = sigma_measure(Q, pts[:h])
        s2, _, _, _ = sigma_measure(Q, pts[h:])
        rel = abs(s1 - s2) / (0.5 * (s1 + s2))
        check(f"{label}: sigma stable across independent halves",
              rel < 0.10, f"{s1:.4f} vs {s2:.4f}, rel diff {rel:.3%}")

        # Projective invariance: r is a ratio of two things that scale the
        # same way, so rescaling a representative must not change sigma.
        scaled = pts * (0.37 + 0.91j)
        s_scaled, _, _, _ = sigma_measure(Q, scaled)
        check(f"{label}: sigma invariant under rescaling representatives",
              abs(s_scaled - sig) < 1e-9, f"{s_scaled:.10f} vs {sig:.10f}")

    print("\n" + "=" * 74)
    print(f"{passed}/{passed + failed} checks passed")
    print("=" * 74)
    print("\nNOTE: sigma above is the FUBINI-STUDY baseline, not a Ricci-flat")
    print("metric.  Stage 1 is complete only when a trained metric drives this")
    print("number down by an order of magnitude and the result is compared to")
    print("published values.  That training run is NOT done here.")
    return 0 if failed == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
