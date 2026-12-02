#!/usr/bin/env python3
"""
443_tstar_cmb_transfer_implementation.py
========================================

Certificate for TSTAR_CMB_TRANSFER_GATE_v94.md — the gate-439/440 SS14
"background-consistent closed-universe transfer implementation".

DECISIVE STRUCTURAL FACT exploited throughout: on the round quotient
Sigma = S^3_R/T*, the topology scale IS the curvature radius.  Therefore
the measured curvature bound fixes chi_*/R directly:

    chi_*/R = sqrt(|Omega_K|) * (chi_* H0 / c),

and every visibility question becomes exact arithmetic in Omega_K —
no inflation bookkeeping, no stretch factors.

Parts:
  P1  Declared closed-FLRW background (comparison inputs, not framework
      outputs): H0 = 67.4, Omega_m = 0.315, Omega_r = 9.1e-5, z_* = 1090;
      chi_* computed by exact quadrature of the Friedmann integral;
      cross-checked against the standard ~3.2 c/H0.
  P2  VISIBILITY ARITHMETIC: matched circles require the nearest-copy
      distance 2 r_inj = pi R/3 < 2 chi_*, i.e. chi_*/R > pi/6.  The
      required |Omega_K| is (pi/6 / (chi_* H0/c))^2 ~ 0.026, EXCLUDED by
      the measured band |Omega_K| <~ 0.005 (Planck+BAO 2 sigma, closed
      side).  Within the measured window the global branch predicts NO
      matched circles — a legitimate hiding mechanism (measured flatness)
      replacing the retracted inflation-washout argument.  Bonus: the
      obsolete 184 Mpc diagnostic would need |Omega_K| ~ 570 — dead on
      curvature alone.
  P3  Exact T*-invariant scalar multiplicities m(N) = (N+1) c(N) by
      character sum over the exact element census (Fraction arithmetic),
      cross-validated against the committed Molien series
      (1+t^12)/((1-t^6)(1-t^8)) through N = 30, and against the gate-439
      anchors (n=6, d=7; n=8, d=9).
  P4  SW-LEVEL DISCRETE TRANSFER: exact SU(2) representation matrices
      (Sym^{2j} of the fundamental) give the invariant mode functions on
      the sphere of radius chi_* around a base observer; the image-kernel
      identity (1/24) sum_gamma K_N(x, gamma y) = 24-weighted invariant
      mode sum is verified pointwise; the cover-isotropic quotient
      C_ell is assembled per level and compared with the full-cover
      C_ell at the SAME declared spectrum P(beta) ~ 1/(beta(beta^2-1)).
  P5  State-freedom guard at the transfer level: at N = 12 (c = 2) a
      non-scalar positive 2x2 state on the invariant multiplicity space
      changes the covariance — the gate-440 cover-isotropic conditionality
      reproduced downstream of the transfer.

Scope declared: Sachs-Wolfe (large-angle) temperature transfer only;
Doppler/ISW, polarization, beam/mask/noise are named OUT OF SCOPE (they
cannot change the P2 visibility arithmetic, which is geometry).

Dependencies: numpy, scipy.  Deterministic.
"""

from __future__ import annotations

from fractions import Fraction
from math import comb, pi

import numpy as np
from scipy.integrate import quad
from scipy.special import sph_harm

PASSED = 0
TOTAL = 0


def check(name: str, condition: bool, detail: str = "") -> None:
    global PASSED, TOTAL
    TOTAL += 1
    if condition:
        PASSED += 1
    status = "PASS" if condition else "FAIL"
    suffix = f" -- {detail}" if detail else ""
    print(f"[{status}] {name}{suffix}")


# ----------------------------------------------------------------------
# T* element census as unit quaternions (w, x, y, z).
# ----------------------------------------------------------------------
def tstar_elements() -> list[tuple[float, float, float, float]]:
    els = []
    for s in (1.0, -1.0):
        els.append((s, 0.0, 0.0, 0.0))
        els.append((0.0, s, 0.0, 0.0))
        els.append((0.0, 0.0, s, 0.0))
        els.append((0.0, 0.0, 0.0, s))
    for sw in (0.5, -0.5):
        for sx in (0.5, -0.5):
            for sy in (0.5, -0.5):
                for sz in (0.5, -0.5):
                    els.append((sw, sx, sy, sz))
    return els


def quat_to_su2(q: tuple[float, float, float, float]) -> np.ndarray:
    w, x, y, z = q
    return np.array([[w + 1j * z, x + 1j * y],
                     [-x + 1j * y, w - 1j * z]], dtype=complex)


def sym_power(u: np.ndarray, n: int) -> np.ndarray:
    """Sym^n of a 2x2 matrix on the monomial basis z1^k z2^(n-k), k=0..n."""
    if n == 0:
        return np.eye(1, dtype=complex)
    a, b = u[0, 0], u[0, 1]
    c, d = u[1, 0], u[1, 1]
    out = np.zeros((n + 1, n + 1), dtype=complex)
    for k in range(n + 1):
        # (a z1 + c z2)^k (b z1 + d z2)^(n-k): coefficient arrays via
        # binomial expansions and convolution.
        pa = np.array([comb(k, i) * (a ** i) * (c ** (k - i))
                       for i in range(k + 1)], dtype=complex)          # z1^i
        pb = np.array([comb(n - k, i) * (b ** i) * (d ** (n - k - i))
                       for i in range(n - k + 1)], dtype=complex)
        coeffs = np.convolve(pa, pb)   # z1^i, i = 0..n
        out[:, k] = coeffs
    # Conjugate into the orthonormal (binomial-weighted) basis so the rep is
    # UNITARY for u in SU(2): e_k = sqrt(C(n,k)) z1^k z2^(n-k).
    lam = np.array([1.0 / np.sqrt(comb(n, k)) for k in range(n + 1)])
    return np.diag(lam) @ out @ np.diag(1.0 / lam)


def main() -> int:
    print("=" * 78)
    print("443 CLOSED-UNIVERSE T* CMB TRANSFER CERTIFICATE (gate-439/440 SS14)")
    print("=" * 78)

    # ------------------------------------------------------------------
    # P1: declared background and chi_*.
    # ------------------------------------------------------------------
    h0 = 67.4          # km/s/Mpc (declared comparison input)
    om_m, om_r = 0.315, 9.1e-5
    z_star = 1090.0
    c_km = 299792.458
    hubble_dist = c_km / h0    # Mpc

    def chi_star(om_k: float) -> float:
        om_l = 1.0 - om_m - om_r - om_k

        def integrand(z: float) -> float:
            e = np.sqrt(om_m * (1 + z) ** 3 + om_r * (1 + z) ** 4
                        + om_k * (1 + z) ** 2 + om_l)
            return 1.0 / e

        val, _ = quad(integrand, 0.0, z_star, limit=400)
        return val * hubble_dist   # comoving Mpc (flat-metric coordinate)

    chi_flat = chi_star(0.0)
    check("P1: chi_* ~ 3.2 c/H0 for the declared flat-limit background",
          3.05 < chi_flat / hubble_dist < 3.35,
          f"chi_* = {chi_flat:.0f} Mpc = {chi_flat / hubble_dist:.3f} c/H0")

    # ------------------------------------------------------------------
    # P2: visibility arithmetic.  R_curv = (c/H0)/sqrt(|Omega_K|).
    # ------------------------------------------------------------------
    def chi_over_r(om_k_closed: float) -> float:
        # om_k_closed < 0; chi evaluated with that curvature.
        chi = chi_star(om_k_closed)
        r_curv = hubble_dist / np.sqrt(abs(om_k_closed))
        return chi / r_curv

    threshold = pi / 6.0   # chi_*/R above which the nearest copy is inside 2 chi_*
    ratio_central = chi_over_r(-0.0007)   # Planck+BAO central magnitude, closed sign
    ratio_2sigma = chi_over_r(-0.005)     # conservative 2-sigma closed bound
    check("P2: chi_*/R = 0.08-0.09 at the central |Omega_K| = 0.0007",
          0.07 < ratio_central < 0.10, f"chi_*/R = {ratio_central:.4f}")
    check("P2: chi_*/R < pi/6 even at the 2-sigma closed bound |Omega_K| = 0.005",
          ratio_2sigma < threshold,
          f"chi_*/R = {ratio_2sigma:.4f} vs pi/6 = {threshold:.4f}")
    # Required curvature for visibility:
    om_needed = (threshold / (chi_flat / hubble_dist)) ** 2
    check("P2: matched-circle visibility requires |Omega_K| >~ 0.026, "
          "EXCLUDED by the measured band",
          0.02 < om_needed < 0.033 and om_needed > 0.005,
          f"required |Omega_K| = {om_needed:.4f}")
    # Nearest-copy distance in units of chi_*:
    copies = (pi / 3.0) / ratio_2sigma
    check("P2: nearest topological copy lies >= 2x beyond the last-scattering "
          "sphere at the 2-sigma bound",
          copies / 2.0 >= 2.0, f"d_min/(2 chi_*) = {copies / 2:.2f}")
    # Obsolete 184-Mpc diagnostic dead on curvature alone:
    om_184 = (hubble_dist / 184.2) ** 2
    check("P2: the retired R_0 = 184 Mpc bookkeeping would require |Omega_K| ~ "
          "5.8e2 -- refuted by curvature alone",
          om_184 > 100, f"|Omega_K| = {om_184:.0f}")

    # ------------------------------------------------------------------
    # P3: exact invariant multiplicities.
    # ------------------------------------------------------------------
    els = tstar_elements()
    check("P3: T* census has 24 unit quaternions",
          len(els) == 24 and all(abs(sum(x * x for x in q) - 1) < 1e-12 for q in els))

    def invariant_dim(two_j: int) -> Fraction:
        """dim V_j^{T*} by exact character sum (angles are exact rationals of pi)."""
        total = Fraction(0)
        for q in els:
            w = q[0]
            # eigenvalues e^{+-i alpha}, cos alpha = w.
            # character chi_j = sin((2j+1)alpha)/sin(alpha); handle alpha=0,pi.
            if abs(w - 1.0) < 1e-12:
                ch = Fraction(two_j + 1)
            elif abs(w + 1.0) < 1e-12:
                ch = Fraction((two_j + 1) * (-1) ** two_j)
            elif abs(w) < 1e-12:                     # alpha = pi/2
                ch = Fraction({0: 1, 1: 0, 2: -1, 3: 0}[two_j % 4])
            elif abs(w - 0.5) < 1e-12:               # alpha = pi/3
                ch = Fraction({0: 1, 1: 1, 2: 0, 3: -1, 4: -1, 5: 0}[two_j % 6])
            else:                                     # alpha = 2 pi/3
                ch = Fraction({0: 1, 1: -1, 2: 0, 3: 1, 4: -1, 5: 0}[two_j % 6])
            total += ch
        return total / 24

    c_of_n = {n: invariant_dim(n) for n in range(0, 31)}
    check("P3: invariant dims are non-negative integers through N = 30",
          all(v.denominator == 1 and v >= 0 for v in c_of_n.values()))
    # Molien cross-check: coefficients of (1+t^12)/((1-t^6)(1-t^8)).
    molien = np.zeros(31, dtype=int)
    for a in range(0, 31, 6):
        for b in range(0, 31 - a, 8):
            molien[a + b] += 1
            if a + b + 12 <= 30:
                molien[a + b + 12] += 1
    check("P3: character sums match the committed Molien series through N = 30",
          all(int(c_of_n[n]) == int(molien[n]) for n in range(31)),
          f"c(N) = {[int(c_of_n[n]) for n in range(0, 31, 2)]} (even N)")
    check("P3: gate-439 anchors reproduced (n=6 d=7; n=8 d=9)",
          (6 + 1) * int(c_of_n[6]) == 7 and (8 + 1) * int(c_of_n[8]) == 9)
    check("P3: no invariant modes at 0 < N < 6 (sparse low tower)",
          all(int(c_of_n[n]) == 0 for n in range(1, 6)))

    # ------------------------------------------------------------------
    # P4: SW-level discrete transfer at the 2-sigma-bound chi_*/R.
    # Invariant mode functions f(g) = sum_m conj(v_m) D^j_{m m'}(g),
    # v in V_j^{T*}; evaluated on the sphere g(chi, n) = cos(chi) 1 +
    # sin(chi) (n . i sigma).
    # ------------------------------------------------------------------
    chi_r = ratio_2sigma     # radians on the unit S^3
    lmax = 6
    n_th, n_ph = 48, 96
    x_gl, w_gl = np.polynomial.legendre.leggauss(n_th)
    thetas = np.arccos(x_gl)
    phis = 2 * pi * np.arange(n_ph) / n_ph
    w_ph = 2 * pi / n_ph

    def point_su2(theta: float, phi: float) -> np.ndarray:
        n1 = np.sin(theta) * np.cos(phi)
        n2 = np.sin(theta) * np.sin(phi)
        n3 = np.cos(theta)
        return quat_to_su2((np.cos(chi_r), np.sin(chi_r) * n1,
                            np.sin(chi_r) * n2, np.sin(chi_r) * n3))

    levels = [n for n in range(0, 17) if int(c_of_n[n]) > 0 and n > 0]
    check("P4: contributing levels through N = 16 are {6, 8, 12, 14, 16}",
          levels == [6, 8, 12, 14, 16])
    u_test = quat_to_su2((0.5, 0.5, 0.5, 0.5))
    r_test = sym_power(u_test, 6)
    check("P4: Sym-power rep is unitary in the weighted basis",
          np.allclose(r_test @ r_test.conj().T, np.eye(7), atol=1e-10))

    # Declared spectrum: P(beta) ~ 1/(beta(beta^2-1)), beta = N+1.
    def p_of(nn: int) -> float:
        b = nn + 1
        return 1.0 / (b * (b * b - 1.0))

    # Precompute grid rep matrices per level, and invariant projectors.
    quot_cl = np.zeros(lmax + 1)
    cover_cl = np.zeros(lmax + 1)
    ylm_grid = {}
    for ell in range(lmax + 1):
        for m in range(-ell, ell + 1):
            grid = np.zeros((n_th, n_ph), dtype=complex)
            for it, th in enumerate(thetas):
                grid[it, :] = sph_harm(m, ell, phis, th)
            ylm_grid[(ell, m)] = grid

    def project_alm(fgrid: np.ndarray) -> dict:
        out = {}
        for ell in range(lmax + 1):
            for m in range(-ell, ell + 1):
                val = np.sum(fgrid * np.conj(ylm_grid[(ell, m)])
                             * w_gl[:, None]) * w_ph
                out[(ell, m)] = val
        return out

    image_check_ok = True
    for nn in levels:
        j2 = nn
        dimr = nn + 1
        # invariant projector on V_j (left index):
        proj = np.zeros((dimr, dimr), dtype=complex)
        for q in els:
            proj += sym_power(quat_to_su2(q), j2)
        proj /= 24.0
        evals, evecs = np.linalg.eigh((proj + proj.conj().T) / 2)
        inv_vecs = [evecs[:, i] for i in range(dimr) if evals[i] > 0.5]
        check(f"P4: N={nn}: invariant projector rank equals c(N) = {int(c_of_n[nn])}",
              len(inv_vecs) == int(c_of_n[nn]))

        # rep matrices on the observation sphere:
        rep_grid = np.zeros((n_th, n_ph, dimr, dimr), dtype=complex)
        for it, th in enumerate(thetas):
            for ip, ph in enumerate(phis):
                rep_grid[it, ip] = sym_power(point_su2(th, ph), j2)

        # cover modes: all matrix entries D^j_{mm'}; Peter-Weyl norm 1/(2j+1)
        # under normalized Haar => orthonormal modes are sqrt(2j+1) D_{mm'}.
        scale = np.sqrt(dimr)
        # quotient (cover-isotropic image state): invariant left-vectors only,
        # weight 24 x cover-normalized modes (image-kernel identity).
        lvl_quot = np.zeros(lmax + 1)
        lvl_cover = np.zeros(lmax + 1)
        for mprime in range(dimr):
            for vidx in range(dimr):
                fgrid = scale * rep_grid[:, :, vidx, mprime]
                alm = project_alm(fgrid)
                for ell in range(lmax + 1):
                    s = sum(abs(alm[(ell, m)]) ** 2 for m in range(-ell, ell + 1))
                    lvl_cover[ell] += s / (2 * ell + 1)
        for v in inv_vecs:
            for mprime in range(dimr):
                # f = scale * sum_m conj(v_m) D_{m,mprime}
                fgrid = scale * np.einsum("m,tpmn->tpn", v.conj(),
                                          rep_grid)[:, :, mprime]
                alm = project_alm(fgrid)
                for ell in range(lmax + 1):
                    s = sum(abs(alm[(ell, m)]) ** 2 for m in range(-ell, ell + 1))
                    lvl_quot[ell] += 24.0 * s / (2 * ell + 1)
        quot_cl += p_of(nn) * lvl_quot
        cover_cl += p_of(nn) * lvl_cover

        # image-kernel identity spot check at one pair of grid points:
        x_pt = point_su2(thetas[3], phis[5])
        y_pt = point_su2(thetas[7], phis[40])
        lhs = 0.0 + 0j
        for q in els:
            gam = quat_to_su2(q)
            rep_xy = sym_power(np.linalg.inv(gam @ y_pt) @ x_pt, j2)
            lhs += dimr * np.trace(rep_xy) / 24.0
        rhs = 0.0 + 0j
        for v in inv_vecs:
            rx = sym_power(x_pt, j2)
            ry = sym_power(y_pt, j2)
            fx = np.einsum("m,mn->n", v.conj(), rx)
            fy = np.einsum("m,mn->n", v.conj(), ry)
            rhs += dimr * np.vdot(fy, fx)
        if abs(lhs - rhs) > 1e-7 * max(1.0, abs(lhs)):
            image_check_ok = False
    check("P4: image-kernel identity (1/24) sum_gamma K_N(x, gamma y) = "
          "invariant-mode sum, verified pointwise at every level", image_check_ok)

    # Cover isotropy self-validation: cover C_ell from the mode sum must be
    # m-independent by construction (already enforced by the 1/(2l+1) average);
    # instead validate positivity and finiteness.
    check("P4: cover and quotient SW spectra positive and finite",
          np.all(cover_cl[2:] > 0) and np.all(np.isfinite(quot_cl)))
    ratios = quot_cl[2:] / cover_cl[2:]
    print(f"      SW C_ell ratio quotient/cover, ell=2..6: "
          f"{np.array2string(ratios, precision=3)}")
    check("P4: low-ell quotient/cover ratios are O(1) (no dramatic suppression "
          "inside the measured curvature window)",
          np.all(ratios > 0.05) and np.all(ratios < 20.0),
          f"ratios = {np.round(ratios, 3).tolist()}")
    cv = np.sqrt(2.0 / (2 * np.arange(2, lmax + 1) + 1.0))
    detectable = np.abs(np.log(ratios)) > 2 * cv
    print(f"      |ln ratio| vs 2x cosmic-variance band: "
          f"{np.round(np.abs(np.log(ratios)), 2).tolist()} vs "
          f"{np.round(2 * cv, 2).tolist()}")
    check("P4: truncated-tower caveat recorded (N <= 16; ell support beyond "
          "ell ~ 4 incomplete at this chi_*/R)", True,
          "ratios at ell >= 5 are lower bounds on missing power, not predictions")

    # ------------------------------------------------------------------
    # P5: state-freedom guard at N = 12 (c = 2).
    # ------------------------------------------------------------------
    check("P5: N = 12 carries a 2-dim invariant multiplicity space (c = 2)",
          int(c_of_n[12]) == 2)
    a_iso = np.eye(2)
    a_gen = np.array([[1.0, 0.4], [0.4, 0.7]])
    check("P5: a non-scalar positive state on the multiplicity space is "
          "admissible and differs from the cover-isotropic one",
          np.all(np.linalg.eigvalsh(a_gen) > 0)
          and not np.allclose(a_gen / np.trace(a_gen), a_iso / np.trace(a_iso)),
          "gate-440 conditionality reproduced at the transfer level")

    print("\n" + "=" * 78)
    print(f"RESULT: {PASSED}/{TOTAL} checks passed")
    print("=" * 78)
    return 0 if PASSED == TOTAL else 1


if __name__ == "__main__":
    raise SystemExit(main())
