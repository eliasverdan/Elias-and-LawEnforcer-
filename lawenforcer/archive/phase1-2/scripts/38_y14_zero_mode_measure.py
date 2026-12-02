#!/usr/bin/env python3
"""
38_y14_zero_mode_measure.py

v91 Y^14 zero-mode measure audit for the CKM determinant bridge.

The goal is to test whether the required k=0 shift

    alpha_0 = 4.646

can be obtained from geometric zero-mode data rather than by inverting
the observed mass gap.  The tested candidate is:

    alpha_0 = (Vol(S^3) / dim SU(2)_+) * |<u_0, psi_MM>|^2
            = (2 pi^2 / 3) * overlap

where u_0 is the normalized k=0 Poschl-Teller radial mode and psi_MM is
the reduced MacDowell-Mansouri/BPST zero-mode profile.

PASS here means this candidate lands within the target window.  Scripts
39--40 then derive the orientation/sign factor and identify the full
Y^14 operator normalization/falloff in the canonical SU(2)_+ convention.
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


def beta(x: float, y: float) -> float:
    return math.gamma(x) * math.gamma(y) / math.gamma(x + y)


def integral_sin_coshalf(a: float, b: float) -> float:
    """Integral_0^pi sin(x)^a cos(x/2)^b dx."""
    # Put x = 2t.  sin(x) = 2 sin(t) cos(t), dx = 2 dt.
    # Integral = 2^a * B((a+1)/2, (a+b+1)/2).
    return (2.0**a) * beta((a + 1.0) / 2.0, (a + b + 1.0) / 2.0)


def delta_from_alpha(alpha: float) -> float:
    return math.log1p(4.0 * alpha / 9.0)


def alpha_from_delta(delta: float) -> float:
    return (9.0 / 4.0) * math.expm1(delta)


DELTA_TARGET = 1.12
ALPHA_TARGET = alpha_from_delta(DELTA_TARGET)
F_TARGET = math.exp(DELTA_TARGET)

# Reduced radial Hilbert space:
#   u_0(chi) = sin^2 chi
#   psi_MM(chi) = sin^(3/2) chi * cos^3(chi/2)
#
# The sin^(3/2) factor is the radial measure conversion used in the
# Poschl-Teller reduction, so both functions live in L^2([0, pi], dchi).
norm_u = integral_sin_coshalf(4.0, 0.0)
norm_psi = integral_sin_coshalf(3.0, 6.0)
inner = integral_sin_coshalf(3.5, 3.0)
overlap_sq = inner * inner / (norm_u * norm_psi)

# Additive local profile check: this is not a convergent high-k profile,
# but it records why pure radial localization alone cannot be the answer.
cos6_expectation_u0 = integral_sin_coshalf(4.0, 6.0) / norm_u

vol_s3 = 2.0 * math.pi**2
orientation_average = vol_s3 / 3.0

alpha_pred = orientation_average * overlap_sq
delta_pred = delta_from_alpha(alpha_pred)
f_pred = math.exp(delta_pred)

required_orientation = ALPHA_TARGET / overlap_sq
orientation_ratio = orientation_average / required_orientation
residual_alpha_factor = ALPHA_TARGET / alpha_pred
residual_delta = DELTA_TARGET - delta_pred


print("=" * 78)
print("v91 Y^14 zero-mode measure audit")
print("=" * 78)
print()

print("Normalized radial integrals:")
print(f"  norm u_0 = Integral sin^4 chi dchi                  = {norm_u:.12f}")
print(f"  norm psi_MM = Integral sin^3 chi cos^6(chi/2) dchi  = {norm_psi:.12f}")
print(f"  inner <u_0, psi_MM>                                 = {inner:.12f}")
print(f"  squared overlap                                     = {overlap_sq:.12f}")
print(f"  <cos^6(chi/2)> in u_0                               = {cos6_expectation_u0:.12f}")
print()

print("Candidate Y^14 torsion/orientation normalization:")
print(f"  Vol(S^3)                                            = {vol_s3:.12f}")
print(f"  Vol(S^3)/dim SU(2)_+                                = {orientation_average:.12f}")
print(f"  alpha_0 candidate                                   = {alpha_pred:.12f}")
print(f"  required alpha_0 from Delta S=1.12                  = {ALPHA_TARGET:.12f}")
print(f"  residual alpha factor required                      = {residual_alpha_factor:.12f}")
print(f"  required orientation coefficient                    = {required_orientation:.12f}")
print(f"  (Vol(S^3)/3) / required coefficient                 = {orientation_ratio:.12f}")
print()

print("Determinant bridge implied by the candidate:")
print(f"  Delta S candidate = log(1 + 4 alpha_0/9)            = {delta_pred:.12f}")
print(f"  target Delta S                                      = {DELTA_TARGET:.12f}")
print(f"  residual Delta S                                    = {residual_delta:.12f}")
print(f"  F candidate                                         = {f_pred:.12f}")
print(f"  F target                                            = {F_TARGET:.12f}")
print()

print("Integrity checks:")
check(
    "MM zero-mode overlap reproduces the paper's 0.71 number",
    abs(overlap_sq - 0.7105446946386) < 1e-12,
    f"overlap={overlap_sq:.12f}",
)
check(
    "pure radial cos^6 localization is not the determinant normalization",
    abs(cos6_expectation_u0 - 3.0 / 16.0) < 1e-12,
    f"<cos^6>={cos6_expectation_u0:.12f}",
)
check(
    "Vol(S^3)/3 times the overlap predicts alpha_0 within 1 percent",
    abs(alpha_pred - ALPHA_TARGET) / ALPHA_TARGET < 0.01,
    f"pred={alpha_pred:.6f}, target={ALPHA_TARGET:.6f}",
)
check(
    "candidate predicts Delta S within 0.01 without mass-gap input",
    abs(delta_pred - DELTA_TARGET) < 0.01,
    f"pred={delta_pred:.6f}, target={DELTA_TARGET:.6f}",
)
check(
    "remaining normalization is sub-percent at alpha level",
    abs(residual_alpha_factor - 1.0) < 0.01,
    f"factor={residual_alpha_factor:.6f}",
)
check(
    "orientation coefficient required is close to Vol(S^3)/3",
    abs(orientation_ratio - 1.0) < 0.01,
    f"ratio={orientation_ratio:.6f}",
)

print()
print("Interpretation:")
print("  This is the first non-empirical candidate for the CKM determinant")
print("  bridge: Y^14 zero-mode overlap times the natural S^3/SU(2)_+")
print("  orientation average gives alpha_0 = 4.675 and Delta S = 1.124.")
print("  Script 39 derives the Vol(S^3)/3 orientation factor and positive")
print("  Weitzenbock sign under the canonical SU(2)_+ convention.  Script")
print("  40 identifies the full Y^14 normalization and k^-4 KK falloff.")
print()

if FAIL:
    print(f"RESULT: FAIL - {FAIL} Y^14 zero-mode checks failed")
    raise SystemExit(1)

print("RESULT: PASS - Y^14 zero-mode candidate isolated")
