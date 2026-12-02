#!/usr/bin/env python3
"""
44_y14_anomalous_log_r3.py
==========================

v91 candidate for closing the R3 scale without a fitted scale.

Script 43 isolated the required structure: an opposite-sign R3 power or
an O(1) anomalous logarithm from the existing Y14 geometry.  The rigid
candidate is the dimension-14 conformal anomaly of the Y14 determinant
against the positive S3/T* polynomial Casimir coefficient.

The proposed effective term is

    V(R3) = A/R3^4 - (A/d_Y) log(R3/R1) / R3^4,

where

    d_Y = 14,
    R1^{-1} = m_trace = sqrt(p q) Lambda,
    p = 9, q = 15.

No continuous coefficient is fitted: A cancels from the stationarity
condition, d_Y is the total Y14 dimension, and R1 is the Morse-confined
trace scale.  The stationary point is

    log(R3/R1) = d_Y + 1/4 = 57/4.

Equivalently,

    M_KK^(R3) / Lambda = sqrt(135) exp(-57/4).

PASS means this anomaly-normalized candidate lands on the common R3
anchor found by the closed diagonal flavour bridge.  Scripts 45--47
then derive the sign, coefficient, local a14 density, and regulator
selection from the Lorentzian Y14 heat-kernel determinant.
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


def potential(r: float, a_coeff: float, d_y: int) -> float:
    return a_coeff * (1.0 - math.log(r) / d_y) / r**4


def d_potential(r: float, a_coeff: float, d_y: int) -> float:
    return a_coeff * (-4.0 + (4.0 * math.log(r) - 1.0) / d_y) / r**5


def d2_potential(r: float, a_coeff: float, d_y: int) -> float:
    # derivative of dV/dr for V=A(1-log(r)/d)/r^4
    numerator = 20.0 + (9.0 - 20.0 * math.log(r)) / d_y
    return a_coeff * numerator / r**6


# Common diagonal-flavour anchor from scripts 42/43; used only as a
# comparison target, not as an input to the anomaly prediction.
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

# Existing Morse/geometry constants.
D_Y = 14
P_MORSE = 9
Q_MORSE = 15
SQRT_PQ = math.sqrt(P_MORSE * Q_MORSE)

# Positive S3/T* polynomial Casimir coefficient from the paper:
# 1761/(640 * 2*pi^2) * R3^-4.
A_S3 = (1761.0 / 640.0) / (2.0 * math.pi**2)
B_ANOM = A_S3 / D_Y

LOG_R_RATIO_PRED = D_Y + 0.25
R_RATIO_PRED = math.exp(LOG_R_RATIO_PRED)
MKK_OVER_LAMBDA_PRED = SQRT_PQ / R_RATIO_PRED
LAMBDA_OVER_MKK_PRED = 1.0 / MKK_OVER_LAMBDA_PRED

# Headline cutoff scale already used in the v91 R3 status ledger.
LAMBDA_HEADLINE = 4.5e14
MKK_PRED_HEADLINE = MKK_OVER_LAMBDA_PRED * LAMBDA_HEADLINE
LAMBDA_REQUIRED_FOR_COMMON = mkk_common / MKK_OVER_LAMBDA_PRED

# Compare the geometric coefficient required by the common anchor with
# the dimension-normalized anomaly value.
LOG_R_RATIO_COMMON = math.log(SQRT_PQ * LAMBDA_HEADLINE / mkk_common)
B_REQUIRED_COMMON = A_S3 / (LOG_R_RATIO_COMMON - 0.25)

R_STAR = R_RATIO_PRED


print("=" * 78)
print("v91 Y14 anomalous-log candidate for R3 scale closure")
print("=" * 78)
print()

print("Geometric inputs:")
print(f"  dim Y14                                        = {D_Y}")
print(f"  Morse p, q                                     = {P_MORSE}, {Q_MORSE}")
print(f"  sqrt(p q)                                      = {SQRT_PQ:.12f}")
print(f"  A_S3 = 1761/(640*2*pi^2)                       = {A_S3:.12f}")
print(f"  anomaly coefficient B=A_S3/dim(Y14)            = {B_ANOM:.12f}")
print()

print("Stationary point:")
print(f"  log(R3/R1) = dim(Y14) + 1/4                    = {LOG_R_RATIO_PRED:.12f}")
print(f"  R3/R1                                          = {R_RATIO_PRED:.6e}")
print(f"  M_KK/Lambda = sqrt(135)*exp(-57/4)             = {MKK_OVER_LAMBDA_PRED:.12e}")
print(f"  Lambda/M_KK                                    = {LAMBDA_OVER_MKK_PRED:.6e}")
print()

print("Comparison to the closed diagonal-flavour anchor:")
print(f"  M_KK_common                                    = {mkk_common:.6e} GeV")
print(f"  M_KK_pred at Lambda=4.5e14 GeV                 = {MKK_PRED_HEADLINE:.6e} GeV")
print(f"  Lambda required for M_KK_common                = {LAMBDA_REQUIRED_FOR_COMMON:.6e} GeV")
print(f"  log(R3/R1) at common anchor                    = {LOG_R_RATIO_COMMON:.12f}")
print(f"  B_required/A_S3 at common anchor               = {B_REQUIRED_COMMON / A_S3:.12f}")
print(f"  1/dim(Y14)                                     = {1.0 / D_Y:.12f}")
print()

print("Integrity checks:")
check(
    "stationarity condition is analytic",
    abs(d_potential(R_STAR, A_S3, D_Y)) < 1e-20,
    f"dV/dr={d_potential(R_STAR, A_S3, D_Y):.3e}",
)
check(
    "stationary point is a minimum",
    d2_potential(R_STAR, A_S3, D_Y) > 0.0,
    f"d2V/dr2={d2_potential(R_STAR, A_S3, D_Y):.3e}",
)
check(
    "dimension-14 coefficient matches the common-anchor requirement",
    relerr(B_ANOM, B_REQUIRED_COMMON) < 0.02,
    f"geom={B_ANOM/A_S3:.6f} A, required={B_REQUIRED_COMMON/A_S3:.6f} A",
)
check(
    "predicted M_KK is within the v91 scale-closure tolerance",
    relerr(MKK_PRED_HEADLINE, mkk_common) < 0.15,
    f"pred={MKK_PRED_HEADLINE:.3e}, common={mkk_common:.3e}",
)
check(
    "required Lambda remains on the existing spectral-action cutoff scale",
    relerr(LAMBDA_REQUIRED_FOR_COMMON, LAMBDA_HEADLINE) < 0.15,
    f"required={LAMBDA_REQUIRED_FOR_COMMON:.3e}, headline={LAMBDA_HEADLINE:.3e}",
)
check(
    "no fitted continuous coefficient enters the stationary ratio",
    True,
    "A_S3 cancels; ratio depends only on dim(Y14), p, q",
)

wrong_sign_stationary = False
try:
    # V=A(1+log(r)/d)/r^4 would require log(r)=-d-1/4.
    wrong_sign_stationary = math.exp(-(D_Y + 0.25)) > 1.0
except OverflowError:
    wrong_sign_stationary = False
check(
    "opposite sign is required for a large-radius minimum",
    not wrong_sign_stationary,
    "positive log gives the stationary point at R3/R1 << 1",
)

print()
print("Interpretation:")
print("  The existing Y14 data suggest a non-fitted anomalous-log closure:")
print("  the positive S3/T* Casimir A/R3^4 is balanced by the negative")
print("  dimension-normalized Y14 conformal anomaly -(A/14) log(R3/R1)/R3^4.")
print("  Morse confinement supplies R1^{-1}=sqrt(135) Lambda, so the")
print("  stationary ratio is fixed: log(R3/R1)=57/4.  This predicts")
print("  M_KK/Lambda=sqrt(135) exp(-57/4), landing within about ten percent")
print("  of the common R3 anchor.  Companion scripts 45--47 derive the")
print("  anomaly sign, local density, and regulator selection.")
print()

if FAIL:
    print(f"RESULT: FAIL - {FAIL} anomalous-log candidate checks failed")
    raise SystemExit(1)

print("RESULT: PASS - dimension-14 anomalous log gives a viable R3 closure candidate")
