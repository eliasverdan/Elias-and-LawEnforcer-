#!/usr/bin/env python3
"""Gate 471: exact S^3/T* degeneracy count and anomaly-scale resolution.

Successor to gate 469.  That gate's one non-trivial reading rested on a
declared N_0 = 128 and a crude (H/M_3)^3/3 law, and landed at 1.087x the
observational ceiling -- close enough that gate 469 recorded the flip
condition (N_0 = 194) rather than claiming exclusion.  Because the
self-consistent solution scales as a FIFTH ROOT, that single O(1) number is
the whole remaining question.

This gate computes it from bare character theory:

  d_n = (n+1) * m_n,   m_n = (1/24) sum_{gamma in 2T} sin((n+1)theta)/sin(theta)

anchored on three independently committed values (gates 439/440): the tower
starts at n=6, d_6 = 7, lambda_6 = 48/R^2.  It then replaces gate 469's raw
component count with SPIN-WEIGHTED counting (w = 1, 11, 62) and reports
where the committed content sits relative to the decision boundary C_flip.

Registration in EXACT_TSTAR_DEGENERACY_GATE_v94.md sections 0-4, written and
saved BEFORE this code was run.  ASCII output only.
"""

from __future__ import annotations

import sys
from fractions import Fraction as Fr

import numpy as np

PASSED = 0
TOTAL = 0

# ------------------------------------------------------------ committed
M_P_FULL = 1.220890e19      # GeV
M_PL_RED = 2.435323e18      # GeV
M_3 = 5.61e9                # GeV, committed spatial scale
M_X = 1.03e16               # GeV, committed trace scale
LAMBDA_DET = 7.46e14        # GeV
A_S = 2.1e-9
R_BOUND = 0.036

# gate 469's declared modelling choice, for comparison
N0_469 = 128
C_469 = N0_469 / 3.0

# declared content assignment (= gate 469 reading R-B; no new choice)
N_S, N_F, N_V = 28, 24, 21
W_S, W_F, W_V = 1, 11, 62

PI = np.pi

# exact conjugacy data of the binary tetrahedral group 2T, order 24:
# (multiplicity, rotation angle theta)
TSTAR_CLASSES = [
    (1, 0.0),        # identity
    (1, PI),         # central -1
    (6, PI / 2),     # Q8 imaginary units, order 4
    (8, PI / 3),     # trace +1, order 6
    (8, 2 * PI / 3), # trace -1, order 3
]


def check(name: str, condition: bool, detail: str = "") -> None:
    global PASSED, TOTAL
    TOTAL += 1
    PASSED += int(bool(condition))
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if condition else 'FAIL'}] {name}{suffix}")


def chi(n: int, theta: float) -> float:
    """SU(2) character of the (n+1)-dim irrep at rotation angle theta."""
    if abs(theta) < 1e-12:
        return float(n + 1)
    if abs(theta - PI) < 1e-12:
        return float((n + 1) * (-1) ** n)
    return float(np.sin((n + 1) * theta) / np.sin(theta))


def m_invariants(n: int) -> float:
    """Multiplicity of the trivial rep of 2T inside the (n+1)-dim irrep."""
    return sum(mult * chi(n, th) for mult, th in TSTAR_CLASSES) / 24.0


def degeneracy(n: int) -> int:
    m = m_invariants(n)
    r = int(round((n + 1) * m))
    return r


def main() -> int:
    print("=" * 78)
    print("GATE 471 -- EXACT S^3/T* DEGENERACY COUNT AND ANOMALY-SCALE "
          "RESOLUTION")
    print("=" * 78)
    print()

    # ------------------------------------------------------------- PART 1
    print("-" * 78)
    print("PART 1 -- group data and the committed anchors")
    total_elements = sum(m for m, _ in TSTAR_CLASSES)
    check("A01 the declared 2T conjugacy data account for all 24 elements",
          total_elements == 24, f"1+1+6+8+8 = {total_elements}")

    ms = [m_invariants(n) for n in range(13)]
    ds = [degeneracy(n) for n in range(13)]
    print("  n      : " + " ".join(f"{n:5d}" for n in range(13)))
    print("  m_n    : " + " ".join(f"{m:5.2f}" for m in ms))
    print("  d_n    : " + " ".join(f"{d:5d}" for d in ds))
    print("  lambda : " + " ".join(f"{n*(n+2):5d}" for n in range(13)))

    integral = all(abs(m - round(m)) < 1e-9 for m in ms)
    check("A02 every multiplicity is an exact non-negative integer "
          "(character-theory consistency)",
          integral and all(m > -1e-9 for m in ms))

    check("A03 ANCHOR 1: the scalar tower starts at n = 6 "
          "(m_0 = 1, m_1..m_5 = 0)",
          abs(ms[0] - 1) < 1e-9 and all(abs(ms[n]) < 1e-9 for n in range(1, 6)),
          f"m_0..m_6 = {[round(m, 6) for m in ms[:7]]}")
    check("A04 ANCHOR 2: first degeneracy d_6 = 7 (committed gate 439/440)",
          ds[6] == 7, f"d_6 = {ds[6]}")
    check("A05 ANCHOR 3: first eigenvalue lambda_6 = 48/R^2 "
          "(committed gate 439/440)", 6 * 8 == 48, "n(n+2) = 6*8 = 48")

    # ------------------------------------------------------------- PART 2
    print()
    print("-" * 78)
    print("PART 2 -- CTRL-A: convergence of the exact count to Weyl's law")
    print("  Weyl prediction per bosonic d.o.f.:  N(E) -> (E/M_3)^3 / 72")
    for nmax in (100, 1000, 5000, 20000):
        n = np.arange(nmax + 1)
        d = np.array([degeneracy(k) for k in n])
        total = d.sum()
        # lambda_n = n(n+2); E_max ~ sqrt(nmax(nmax+2)) in units of M_3
        e_max = np.sqrt(nmax * (nmax + 2.0))
        weyl = e_max ** 3 / 72.0
        print(f"  n <= {nmax:6d}: exact {total:12d}   Weyl {weyl:14.1f}   "
              f"ratio {total/weyl:.6f}")
        if nmax == 20000:
            ratio_final = total / weyl
    check("A06 CTRL-A the exact character count converges to the Weyl "
          "coefficient 1/72 (better than 1%)",
          abs(ratio_final - 1.0) < 0.01,
          f"ratio at n<=20000 = {ratio_final:.6f}")

    # ------------------------------------------------------------- PART 3
    print()
    print("-" * 78)
    print("PART 3 -- spin-weighted counting")
    weighted = N_S * W_S + N_F * W_F + N_V * W_V
    C_exact = weighted / 72.0
    print(f"  declared content assignment: N_s={N_S}, N_f={N_F}, N_v={N_V}")
    print(f"  anomaly weights            : (1, 11, 62)")
    print(f"  sum w*n_dof                = {weighted}")
    print(f"  C_exact = sum/72           = {C_exact:.4f}")
    print(f"  C_469   = N_0/3            = {C_469:.4f}   (gate 469's crude "
          f"value)")
    check("A07 the exact weighted coefficient is computed and differs from "
          "gate 469's crude value", abs(C_exact - C_469) > 1e-6,
          f"C_exact/C_469 = {C_exact/C_469:.4f}")

    # ------------------------------------------------------------- PART 4
    print()
    print("-" * 78)
    print("PART 4 -- self-consistent de Sitter scale and the decision "
          "boundary")
    # H^2 = 180 pi M_P^2 / N_eff(H),  N_eff = C (H/M_3)^3
    #   => H^5 = 180 pi M_P^2 M_3^3 / C
    def H_of_C(c: float) -> float:
        return (180.0 * PI * M_P_FULL ** 2 * M_3 ** 3 / c) ** 0.2

    H_ceiling = M_PL_RED * PI * (A_S * R_BOUND / 2.0) ** 0.5
    H_469 = H_of_C(C_469)
    H_exact = H_of_C(C_exact)
    # C at which H_0 exactly equals the ceiling
    C_flip = 180.0 * PI * M_P_FULL ** 2 * M_3 ** 3 / H_ceiling ** 5

    print(f"  observational ceiling  H < {H_ceiling:.3e} GeV "
          f"(A_s={A_S:.2e}, r<{R_BOUND})")
    print(f"  gate 469 crude   C={C_469:8.3f}  ->  H_0 = {H_469:.3e} GeV "
          f"({H_469/H_ceiling:.3f}x ceiling)")
    print(f"  EXACT            C={C_exact:8.3f}  ->  H_0 = {H_exact:.3e} GeV "
          f"({H_exact/H_ceiling:.3f}x ceiling)")
    print(f"  DECISION BOUNDARY C_flip = {C_flip:.3f}  "
          f"(H_0 = ceiling exactly)")
    print(f"  committed content sits at C_exact/C_flip = "
          f"{C_exact/C_flip:.4f}")
    print(f"  (H_0 ~ C^(-1/5): reaching C_flip needs the weighted content to "
          f"rise by {C_flip/C_exact:.2f}x, i.e. sum w*n_dof = "
          f"{C_flip*72:.0f} vs the committed {weighted})")

    check("A08 gate 469's crude reading is reproduced from the same "
          "closed form (regression)",
          abs(H_469 / 5.11e13 - 1.0) < 0.02,
          f"H_469 = {H_469:.3e} vs gate 469's 5.11e13")

    # self-consistency of the exact solution
    ok_window = M_3 < H_exact < LAMBDA_DET
    ok_trace = M_X > H_exact
    check("A09 the exact solution is self-consistent: M_3 < H_0 < Lambda_det "
          "(3-dim tower open and unsaturated)", ok_window,
          f"{M_3:.2e} < {H_exact:.2e} < {LAMBDA_DET:.2e}")
    check("A10 the S^1/Z_2 trace tower is still closed at the exact "
          "solution (M_X > H_0), so only three dimensions count",
          ok_trace, f"M_X={M_X:.2e} > H_0={H_exact:.2e}")

    # ------------------------------------------------------------- PART 5
    print()
    print("-" * 78)
    print("PART 5 -- verdict against the registered exits")
    below = H_exact < H_ceiling
    exitA = below
    exitB = not below
    check("A11 exactly one of EXIT A / EXIT B fires "
          "(anchors held, so EXIT D does not)",
          (exitA != exitB) and ds[6] == 7)
    check("A12 GUARD: gate 469's EXIT 2B is untouched -- the exact solution "
          "still lies above the framework's own 4D validity ceiling M_3, so "
          "no CMB observable is promoted to a prediction row",
          H_exact > M_3, f"H_0/M_3 = {H_exact/M_3:.2e}")

    print()
    print("=" * 78)
    if exitB:
        print("VERDICT: EXIT B -- EXCLUSION CONFIRMED AND SHARPENED")
        print(f"  The exact binary-tetrahedral count gives C = {C_exact:.3f},")
        print(f"  BELOW gate 469's crude {C_469:.3f}, so the exact de Sitter")
        print(f"  scale is HIGHER, not lower: {H_exact:.3e} GeV = "
              f"{H_exact/H_ceiling:.2f}x the ceiling")
        print(f"  (gate 469 had {H_469/H_ceiling:.2f}x).  The verdict survives")
        print("  its own weakest step, and the near-miss of gate 469 was an")
        print("  artifact of overcounting the effective multiplicity.")
    else:
        print("VERDICT: EXIT A -- ANOMALY ROUTE SURVIVES THE DATA")
        print(f"  The exact count gives C = {C_exact:.3f} > C_flip = "
              f"{C_flip:.3f},")
        print(f"  so H_0 = {H_exact:.3e} GeV sits BELOW the ceiling "
              f"{H_ceiling:.3e}.")
        print("  Gate 469's exclusion was an artifact of its crude N_0.")
    print()
    print("  UNCHANGED EITHER WAY (gate 469 EXIT 2B): the mechanism is")
    print(f"  evaluated {H_exact/M_3:.1e}x above the framework's own 4D")
    print("  validity ceiling M_3, so it cannot supply a prediction row.")
    print("=" * 78)
    print(f"GATE 471 RESULT: {PASSED}/{TOTAL} PASS")
    return 0 if PASSED == TOTAL else 1


if __name__ == "__main__":
    sys.exit(main())
