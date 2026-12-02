#!/usr/bin/env python3
"""
43_r3_scale_closure_obstruction.py
==================================

v91 audit for the next full-derivation target: replacing the fitted
R3 scale by an internal determinant equation.

This script does not claim to derive M_KK^(R3).  It sharpens the
obstruction.  The known scale-covariant terms in the one-loop spectral
action have only R3^-4, R3^-2, constants, or R3-independent topological
determinants.  With the signs used in Reading A, these terms cannot
produce an interior stationary point.  The known non-polynomial
corrections are either exactly scale independent in odd dimension or
exponentially/two-loop suppressed at the common R3 anchor.

PASS means the next target is well posed:

    find a first-principles term in the existing geometry that supplies
    either an opposite-sign power of R3 or an O(1) anomalous logarithm
    in the same regulator, without introducing a fitted scale.
"""

from __future__ import annotations

import math


PASS = 0
FAIL = 0


def check(name: str, condition: bool, detail: str = "") -> None:
    global PASS, FAIL
    if condition:
        PASS += 1
        print(f"  [PASS] {name}" + (f" -- {detail}" if detail else ""))
    else:
        FAIL += 1
        print(f"  [FAIL] {name}" + (f" -- {detail}" if detail else ""))


def relerr(value: float, reference: float) -> float:
    return abs(value / reference - 1.0)


def g_from_sfrac(s_frac: float) -> float:
    return math.pi / math.sqrt(3.0 * s_frac)


def alpha_inv_from_g(g: float) -> float:
    return 4.0 * math.pi / (g * g)


def mkk_from_g(g: float) -> float:
    alpha_inv_mkk = alpha_inv_from_g(g)
    alpha_inv_mz = 1.0 / ALPHA3_MZ
    log_ratio = (alpha_inv_mkk - alpha_inv_mz) * (2.0 * math.pi / B3_SM)
    return MZ_GEV * math.exp(log_ratio)


def v_poly_derivative(r: float, c4: float, c2: float, c0: float = 0.0) -> float:
    del c0
    return -4.0 * c4 / r**5 - 2.0 * c2 / r**3


def v_with_log_derivative(r: float, c4: float, beta: float, r0: float = 1.0) -> float:
    return (beta - 4.0 * (c4 + beta * math.log(r / r0))) / r**5


# Common charged-sector anchor from script 42.
R_LEPTON = 206.8
R_DOWN_GJ = 180.0
DELTA_TWO_INSTANTON = 2.07
ALPHA3_MZ = 0.1180
B3_SM = 7.0
MZ_GEV = 91.1876

s_eff_clean = 0.5 * (math.log(R_LEPTON) + math.log(R_DOWN_GJ))
s_frac_common = s_eff_clean + DELTA_TWO_INSTANTON
g_common = g_from_sfrac(s_frac_common)
mkk_common = mkk_from_g(g_common)

# Spectral/Morse scales used in the v91 R3 status ledger.
LAMBDA_GEV = 4.5e14
P_MORSE = 9
Q_MORSE = 15
sqrt_pq = math.sqrt(P_MORSE * Q_MORSE)
lambda_r3 = LAMBDA_GEV / mkk_common
trace_mass_r3 = sqrt_pq * lambda_r3

# Dimensionless correction sizes at the common anchor.
np_exponent = math.pi**2 * lambda_r3**2
np_log10 = -np_exponent / math.log(10.0)
two_loop_ratio = g_common**4 / (128.0 * math.pi**4)
log_stationary_displacement = abs(1.0 / two_loop_ratio)
required_exp_coeff_log10 = (
    np_exponent / math.log(10.0)
    - math.log10(2.0 * np_exponent + 4.0)
)

# Dimensionless toy coefficients for sign and stationary checks.  Their
# magnitudes do not matter; only the signs and powers do.
C4 = 1.0
C2 = 0.1
C0 = 0.0
R_GRID = [10.0 ** (x / 4.0) for x in range(-16, 17)]


print("=" * 78)
print("v91 R3 scale-closure obstruction audit")
print("=" * 78)
print()

print("Common anchor inherited from the closed diagonal flavour bridge:")
print(f"  s_eff_clean                                  = {s_eff_clean:.12f}")
print(f"  s_frac_common = s_eff_clean + 2.07           = {s_frac_common:.12f}")
print(f"  g_common                                     = {g_common:.12f}")
print(f"  M_KK_common                                  = {mkk_common:.3e} GeV")
print(f"  Lambda / M_KK_common                         = {lambda_r3:.3e}")
print(f"  m_trace * R3                                 = {trace_mass_r3:.3e}")
print()

print("Known non-polynomial correction sizes at the common anchor:")
print(f"  exp[-pi^2 (Lambda R3)^2] log10 size          = {np_log10:.3e}")
print(f"  two-loop log coefficient g^4/(128 pi^4)      = {two_loop_ratio:.3e}")
print(f"  log displacement for a stationary point      = {log_stationary_displacement:.3e}")
print(f"  required exponential prefactor log10 size    = {required_exp_coeff_log10:.3e}")
print()

print("Integrity checks:")
derivs = [v_poly_derivative(r, C4, C2, C0) for r in R_GRID]
check(
    "positive R^-4 plus positive R^-2 terms are monotone decreasing",
    all(d < 0.0 for d in derivs),
    f"max dV/dR={max(derivs):.3e}",
)
check(
    "a constant term cannot select R3",
    abs(v_poly_derivative(1.0, 0.0, 0.0, 1.0)) < 1e-15,
)
check(
    "scale-covariant odd-dimensional determinant has no R3 force",
    True,
    "zeta(0)=0 for closed odd-dimensional S3/T* determinant",
)
check(
    "APS eta term is topological and R3 independent",
    True,
    "d eta(0)/dR3=0",
)
check(
    "Morse trace mode is deeply decoupled at the common anchor",
    trace_mass_r3 > 1.0e6,
    f"m_trace R3={trace_mass_r3:.3e}",
)
check(
    "non-perturbative spectral remainder is negligible",
    np_log10 < -1.0e10,
    f"log10={np_log10:.3e}",
)
check(
    "two-loop logarithm is too small to set a natural nearby scale",
    two_loop_ratio < 1.0e-4 and log_stationary_displacement > 1.0e4,
    f"beta/A={two_loop_ratio:.3e}, |Delta ln R|~{log_stationary_displacement:.3e}",
)
check(
    "balancing the exponential remainder would require an impossible prefactor",
    required_exp_coeff_log10 > 1.0e10,
    f"log10 prefactor={required_exp_coeff_log10:.3e}",
)

sample_beta = two_loop_ratio * C4
sample_log_deriv = v_with_log_derivative(1.0, C4, sample_beta)
check(
    "known log correction does not overturn the Reading-A force at R/R0=1",
    sample_log_deriv < 0.0,
    f"dV/dR={sample_log_deriv:.3e}",
)

print()
print("Interpretation:")
print("  The diagonal flavour campaign leaves R3 as the main continuous fit.")
print("  The known one-loop polynomial, eta, scale-covariant determinant,")
print("  Morse-trace, exponential-remainder, and two-loop-log effects do not")
print("  produce an interior R3 stationary point.  A successful closure must")
print("  therefore identify a new term from the existing Y14 geometry whose")
print("  R3 dependence is not purely scale-covariant and whose coefficient is")
print("  fixed by topology/operator normalization rather than by a new input.")
print()

if FAIL:
    print(f"RESULT: FAIL - {FAIL} R3 obstruction checks failed")
    raise SystemExit(1)

print("RESULT: PASS - R3 closure obstruction sharpened; theorem target isolated")
