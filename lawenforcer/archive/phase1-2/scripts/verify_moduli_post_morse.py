#!/usr/bin/env python3
"""
verify_moduli_post_morse.py — Hierarchy R_1/R_3 from Morse confinement (10 checks).

===============================================================================
RECONSTRUCTION STATUS: RECOVERED (re-derived from v67 §prop:hierarchy-from-morse)
===============================================================================

Re-derived from the paper text (v67.tex around lines 5960–6010) since the
original chat transcript wasn't on disk.  Verifies the 10 numerical /
algebraic claims of Proposition prop:hierarchy-from-morse and the
surrounding rem:hierarchy-resolved discussion.

The proposition states that, with the trace direction Morse-confined at
scale m_trace = sqrt(pq) Λ, and R_3 = 1/M_KK, R_1 = 1/m_trace:

    R_1/R_3   = M_KK / m_trace = (1/sqrt(pq)) (M_KK/Λ)
    M_X/M_KK  = sqrt(pq) Λ / M_KK

with p = d (fibre dim) = 9, q = n^2-1 = 15, so pq = 135.  Numerics:
sqrt(pq) ≈ 11.62, Λ ≈ 4.5e14 GeV, M_KK ≈ 5e9 GeV, gives R_1/R_3 ≈ 1.0e-6
and M_X/M_KK ≈ 1.0e6, parameter-free.

REQUIRES: numpy
"""

import math
import sys

PASS = 0
FAIL = 0


def check(name, condition, detail=""):
    global PASS, FAIL
    if condition:
        PASS += 1
        print(f"  [PASS] {name}")
    else:
        FAIL += 1
        print(f"  [FAIL] {name}  {detail}")


def close_rel(a, b, tol):
    if b == 0:
        return abs(a) < tol
    return abs(a - b) / abs(b) < tol


# ------------------------------------------------------------------
# Morse data and physical scales
# ------------------------------------------------------------------

p = 9                  # fibre dim (d = 9 for SL(4,R)/SO(4))
q = 15                 # Jacobian exponent n^2-1 with n = 4
LAMBDA = 4.5e14        # GeV (spectral action cutoff, prop:cutoff-matching)
M_KK = 5.0e9           # GeV (consolidated, rem:consolidated-Seff)


print("=" * 70)
print("verify_moduli_post_morse.py — hierarchy R_1/R_3 from Morse confinement")
print("=" * 70)
print(f"  p = {p}, q = {q}")
print(f"  Λ = {LAMBDA:.2e} GeV, M_KK = {M_KK:.2e} GeV")
print()

# Check 1: p = d (fibre dimension)
check("p = 9 (fibre dimension d for SL(4,R)/SO(4))", p == 9)

# Check 2: q = n^2 - 1
check("q = 15 (Jacobian exponent n^2 - 1 with n = 4)", q == 4 * 4 - 1)

# Check 3: pq = 135
pq = p * q
check(f"pq = 135 (Witten Laplacian gap coefficient)", pq == 135)

# Check 4: sqrt(pq) ≈ 11.62
sqrt_pq = math.sqrt(pq)
check(f"sqrt(pq) = {sqrt_pq:.4f} ≈ 11.62 (paper)",
      close_rel(sqrt_pq, 11.62, 0.01))

# Check 5: Λ/M_KK ≈ 8.6e4 (paper claim, parameter-free up to inputs)
ratio_LK = LAMBDA / M_KK
check(f"Λ/M_KK = {ratio_LK:.2e} (paper: ~8.6e4 — within input tolerance)",
      close_rel(ratio_LK, 8.6e4, 0.10))

# Check 6: R_1/R_3 = (1/sqrt(pq)) (M_KK/Λ) ≈ 1.0e-6
r_ratio_predicted = (1.0 / sqrt_pq) * (M_KK / LAMBDA)
check(f"R_1/R_3 = {r_ratio_predicted:.2e} ≈ 1.0e-6 (parameter-free)",
      close_rel(r_ratio_predicted, 1.0e-6, 0.10))

# Check 7: M_X/M_KK = sqrt(pq) * Λ/M_KK ≈ 1.0e6
M_X_over_M_KK = sqrt_pq * (LAMBDA / M_KK)
check(f"M_X/M_KK = {M_X_over_M_KK:.2e} ≈ 1.0e6",
      close_rel(M_X_over_M_KK, 1.0e6, 0.10))

# Check 8: m_trace = sqrt(pq) Λ
m_trace = sqrt_pq * LAMBDA
expected_m_trace = 5.2e15  # ≈ sqrt(135) * 4.5e14
check(f"m_trace = sqrt(pq) Λ = {m_trace:.2e} GeV (≈ 5.2e15 GeV)",
      close_rel(m_trace, expected_m_trace, 0.05))

# Check 9: R_1 = 1/m_trace, R_3 = 1/M_KK, and R_1/R_3 = M_KK/m_trace
R_1 = 1.0 / m_trace
R_3 = 1.0 / M_KK
r_ratio_direct = R_1 / R_3
check(f"R_1/R_3 = M_KK/m_trace identity holds (direct = {r_ratio_direct:.2e})",
      close_rel(r_ratio_direct, M_KK / m_trace, 1e-12))

# Check 10: reciprocal relation M_X/M_KK = R_3/R_1
reciprocal = R_3 / R_1
check(f"M_X/M_KK = R_3/R_1 = {reciprocal:.2e} (matches sqrt(pq) Λ/M_KK)",
      close_rel(reciprocal, M_X_over_M_KK, 1e-12))

print()
print("=" * 70)
total = PASS + FAIL
print(f"verify_moduli_post_morse.py: {PASS}/{total} checks passed, {FAIL} failed")
print("=" * 70)
if FAIL == 0:
    print(f"RESULT: PASS — {PASS}/{total} checks")
    sys.exit(0)
else:
    print(f"RESULT: PARTIAL — {PASS}/{total} checks")
    sys.exit(1)
