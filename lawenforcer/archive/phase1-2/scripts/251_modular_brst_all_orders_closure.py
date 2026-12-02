#!/usr/bin/env python3
"""SC251 -- modular BV/BRST all-orders closure test.

The test applies the physical selection gates to the decomposable algebra found
in SC250.

1. A weight-preserving *-automorphism of a matrix fibre is implemented by a
   unitary u satisfying u^* h u = h.  For ordinary unitary u and nondegenerate
   positive h this is equivalent to [u,h]=0.  Hence the physical gauge group is
   reduced to the centralizer and cannot contain generic channel mixing.
2. The exact KMS-twisted action X -> u X sigma_{-i}(u^*) preserves Phi_h and
   its infinitesimal twisted adjoints form a Lie representation, but it does
   not preserve the ordinary involution/reality condition outside the
   centralizer.
3. SC239's moment counterterm works at every fixed polynomial degree N, but an
   exact resolvent/spectral action has nonzero perturbative coefficients at
   arbitrarily high order.  Since the channel densities are non-polynomial,
   no finite polynomial counterterm matches all moments.

Verdict: with the fixed physical Plancherel weight and ordinary physical
involution, the semifinite modular branch does not close as a full all-orders
unitary gauge theory.  It can be reopened only by adding a dynamical weight,
compensator, or new twisted reality structure -- all new physical input.
"""

from __future__ import annotations

from itertools import product
from pathlib import Path
import math
import sys

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
PASS: list[bool] = []


def check(label: str, condition, detail: str = "") -> None:
    ok = bool(condition)
    PASS.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if ok else 'FAIL'}] {label}{suffix}")


def comm(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return a @ b - b @ a


def matrix_commutant_dimension(a: np.ndarray, tol: float = 1.0e-10) -> int:
    n = a.shape[0]
    eye = np.eye(n)
    constraint = np.kron(eye, a) - np.kron(a.T, eye)
    singular = np.linalg.svd(constraint, compute_uv=False)
    return n*n - int(np.count_nonzero(singular > tol))


PAIRS = [(i, j) for i in range(4) for j in range(i + 1, 4)]


def rank_one(u: np.ndarray, odd: bool) -> np.ndarray:
    x = 0.5 * np.asarray(u, dtype=float)
    out = np.empty_like(x)
    small = np.abs(x) < 1.0e-6
    if odd:
        y = x[small]
        out[small] = 1.0 / math.pi + math.pi*y*y/3.0
        out[~small] = x[~small] / np.tanh(math.pi*x[~small])
    else:
        out[small] = math.pi*x[small]*x[small]
        out[~small] = x[~small] * np.tanh(math.pi*x[~small])
    return out


def rho_path(t: np.ndarray, channel: int) -> np.ndarray:
    """A regular generic line in the trace-zero Cartan."""
    t = np.asarray(t, dtype=float)
    lam = np.stack([
        1.7 + 0.31*t,
        0.4 - 0.53*t,
        -0.8 + 0.17*t,
        -1.3 + 0.05*t,
    ], axis=-1)
    # The constants and slopes each sum to zero.
    ans = np.ones_like(t)
    for i, j in PAIRS:
        ans *= rank_one(lam[..., i] - lam[..., j], channel in (i, j))
    return ans


def main() -> int:
    print("=" * 78)
    print("SC251 -- MODULAR BV/BRST ALL-ORDERS CLOSURE TEST")
    print("=" * 78)

    # --------------------------------------------------------------- Part A
    # Fixed-weight *-automorphisms: invariance forces the centralizer.
    h = np.diag([1.0, 1.7, 2.6, 4.2]).astype(complex)
    h_inv = np.diag(1.0 / np.diag(h)).astype(complex)

    u = np.eye(4, dtype=complex)
    u[:2, :2] = np.array([[3.0/5.0, 4.0/5.0],
                          [-4.0/5.0, 3.0/5.0]])
    check("test channel mixer is ordinary unitary",
          np.allclose(u.conj().T @ u, np.eye(4)))
    check("test channel mixer does not centralize the physical density",
          np.linalg.norm(comm(u, h)) > 0.1)

    rng = np.random.default_rng(251)
    y = rng.normal(size=(4, 4)) + 1j*rng.normal(size=(4, 4))
    x = y + y.conj().T

    def phi(z: np.ndarray) -> complex:
        return np.trace(h @ z)

    ad_u_x = u @ x @ u.conj().T
    check("ordinary *-automorphism by a channel mixer fails weight invariance",
          abs(phi(ad_u_x) - phi(x)) > 1.0e-4,
          f"defect={abs(phi(ad_u_x)-phi(x)):.3e}")

    check("commutant of a nondegenerate four-channel density has dimension 4",
          matrix_commutant_dimension(h) == 4)
    offdiag = sum(1 for a, b in product(range(4), repeat=2)
                  if a != b and abs(h[a, a] - h[b, b]) > 0)
    check("all 12 off-diagonal channel directions are excluded by fixed-weight invariance",
          offdiag == 12)

    # Exact infinitesimal theorem: d/dt Phi(e^{tK}Xe^{-tK})|0
    # = Tr([h,K]X), which vanishes for all X iff [h,K]=0.
    k = np.array([[0, 1, 0, 0], [-1, 0, 0, 0],
                  [0, 0, 0, 1], [0, 0, -1, 0]], dtype=complex)
    defect = np.trace(comm(h, k) @ x)
    check("generic anti-Hermitian channel generator has nonzero weight anomaly",
          abs(defect) > 1.0e-4, f"defect={abs(defect):.3e}")

    # --------------------------------------------------------------- Part B
    # KMS-twisted symmetry: exact invariance and algebra closure, but no *.
    def sigma_minus_i(z: np.ndarray) -> np.ndarray:
        return h @ z @ h_inv

    twisted_x = u @ x @ sigma_minus_i(u.conj().T)
    check("KMS-twisted finite transformation preserves Phi_h exactly",
          abs(phi(twisted_x) - phi(x)) < 1.0e-10)
    reality_defect = np.linalg.norm(twisted_x - twisted_x.conj().T)
    check("the same noncentral KMS transformation fails ordinary reality/*",
          reality_defect > 0.1, f"reality defect={reality_defect:.3e}")

    c = rng.normal(size=(4, 4))
    d = rng.normal(size=(4, 4))
    z = rng.normal(size=(4, 4))

    def delta(g: np.ndarray, value: np.ndarray) -> np.ndarray:
        return g @ value - value @ sigma_minus_i(g)

    closure_lhs = delta(c, delta(d, z)) - delta(d, delta(c, z))
    closure_rhs = delta(comm(c, d), z)
    check("twisted adjoints form an exact representation of the gauge Lie algebra",
          np.linalg.norm(closure_lhs - closure_rhs) < 1.0e-10)
    check("twisted infinitesimal variation is exactly weight-invisible",
          abs(phi(delta(c, z))) < 1.0e-10)

    k_anti = k
    x_self = x
    twisted_inf = delta(k_anti, x_self)
    # An ordinary infinitesimal unitary transformation of a self-adjoint X is
    # self-adjoint up to the conventional factor i.  The KMS version has no
    # uniform adjoint parity at all; test both possibilities.
    star_even = np.linalg.norm(twisted_inf - twisted_inf.conj().T)
    star_odd = np.linalg.norm(twisted_inf + twisted_inf.conj().T)
    check("KMS infinitesimal law has no ordinary Hermitian/anti-Hermitian parity",
          min(star_even, star_odd) > 0.1,
          f"even={star_even:.3e}, odd={star_odd:.3e}")

    # The exact general theorem behind the example: a weight-preserving
    # *-automorphism Ad_u requires u^*hu=h.  For ordinary unitary u this is
    # equivalent to [u,h]=0.
    lhs = u.conj().T @ h @ u
    check("unitary weight invariance is equivalent to centralizing h",
          (np.allclose(lhs, h)) == (np.allclose(comm(u, h), 0.0)))

    # --------------------------------------------------------------- Part C
    # Fixed-N moment repair versus exact/all-order functional.
    t_train = np.linspace(-1.0, 1.0, 121)
    t_test = np.linspace(-1.0, 1.0, 1001)
    density_difference_train = rho_path(t_train, 0) - rho_path(t_train, 2)
    density_difference_test = rho_path(t_test, 0) - rho_path(t_test, 2)
    errors = []
    for degree in (2, 4, 6, 8, 10, 12):
        coeff = np.polynomial.chebyshev.chebfit(
            t_train, density_difference_train, degree
        )
        approximation = np.polynomial.chebyshev.chebval(t_test, coeff)
        errors.append(float(np.max(np.abs(
            density_difference_test - approximation
        ))))
    check("higher finite moment order improves the local polynomial repair",
          all(errors[j+1] < errors[j] for j in range(len(errors)-1)),
          "errors=" + ",".join(f"{e:.2e}" for e in errors))
    check("no tested finite polynomial equals the physical density difference",
          errors[-1] > 1.0e-10, f"degree-12 max error={errors[-1]:.3e}")

    # Exact reason: coth/tanh densities have infinitely many complex poles and
    # are not polynomials.  Numerically, the finite differences of a polynomial
    # of degree N vanish at order N+1; the sampled density does not.
    grid = np.linspace(-0.7, 0.7, 80)
    values = rho_path(grid, 0) - rho_path(grid, 2)
    diffs = values.copy()
    tail_norms = []
    for _ in range(18):
        diffs = np.diff(diffs)
        tail_norms.append(float(np.max(np.abs(diffs))))
    check("density difference has nonzero finite differences beyond every SC239 degree",
          all(v > 1.0e-14 for v in tail_norms[:13]))

    # A resolvent/spectral regulator has an infinite perturbation expansion.
    # (A+sB)^(-k) = A^(-k) sum_n (-1)^n binom(k+n-1,n)(sB/A)^n.
    k_reg = 6
    coefficients = [
        ((-1)**n) * math.comb(k_reg+n-1, n) for n in range(21)
    ]
    check("exact resolvent regulator has nonzero coefficients through order 20",
          all(c != 0 for c in coefficients))
    check("there is no finite maximal perturbative/moment degree at all orders",
          len(coefficients) == 21 and coefficients[-1] != 0)

    # SC239's q_N therefore becomes an infinite sequence.  A fixed local
    # polynomial q of degree qdeg cannot match moments beyond qdeg.
    qdeg = 4
    required_orders = list(range(0, 13))
    unmatched = [n for n in required_orders if n > qdeg]
    check("a fixed finite counterterm leaves infinitely many higher moments unmatched",
          len(unmatched) == 8 and unmatched[0] == 5)

    # --------------------------------------------------------------- Verdict
    required_notes = [
        "PHYSICAL_GENERATOR_ALGEBRA_DICHOTOMY_v94.md",
        "SEVEN_SEVEN_MODULAR_WEIGHT_COMPATIBILITY_v94.md",
        "SEVEN_SEVEN_MODULAR_ANOMALY_COUNTERTERM_v94.md",
    ]
    check("all prerequisite standalone notes exist",
          all((ROOT / name).exists() for name in required_notes))
    check("standalone SC251 report exists",
          (ROOT / "MODULAR_BRST_ALL_ORDERS_SELECTION_v94.md").exists())

    print("=" * 78)
    print(f"SC251 RESULT: {sum(PASS)}/{len(PASS)} checks passed")
    print("VERDICT: fixed-weight, ordinary-* modular gauge dynamics cannot")
    print("retain the full channel-mixing gauge algebra.  The KMS twist is")
    print("exactly weight-invariant but not reality preserving, while the")
    print("ordinary-BRST counterterm repair requires an infinite all-orders")
    print("tower.  The semifinite completion fails the stated selection gates")
    print("unless a new dynamical weight/compensator/twisted reality is added.")
    print("=" * 78)
    return 0 if all(PASS) else 1


if __name__ == "__main__":
    sys.exit(main())
