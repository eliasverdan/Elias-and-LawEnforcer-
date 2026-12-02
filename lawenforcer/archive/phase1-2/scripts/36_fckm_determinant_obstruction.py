#!/usr/bin/env python3
"""
36_fckm_determinant_obstruction.py

v91 audit for the CKM determinant bridge.

Script 35 showed that the up-vs-lepton/down exponent gap is numerically
the same quantity as log F_CKM.  This script asks the next, sharper
question: does the existing gravitational-determinant formula predict
that number, or does it still invert the observed gap to define the
required k=0 eigenvalue shift?

PASS here means the proof obligation is cleanly isolated.  It is not a
claim that F_CKM has already been derived from first principles.
"""

import math


PASS = 0
FAIL = 0


def check(name, condition, detail=""):
    global PASS, FAIL
    if condition:
        PASS += 1
        print(f"  [PASS] {name}" + (f" -- {detail}" if detail else ""))
    else:
        FAIL += 1
        print(f"  [FAIL] {name}" + (f" -- {detail}" if detail else ""))


def relerr(a, b):
    return abs(a - b) / abs(b)


# Phenomenological exponent ledger, matching script 35.
R_LEPTON = 206.8
R_DOWN_GJ = 180.0
R_UP = 588.0
DELTA_NOMINAL = 1.12
M_KK_COMMON = 3.752e9
M_PL_REDUCED = 2.435e18


def clean_lepton_down_exponent():
    return 0.5 * (math.log(R_LEPTON) + math.log(R_DOWN_GJ))


def delta_from_alpha(alpha):
    """k=0 T*-gap determinant ansatz: d0=2, lambda0^2=(3/2)^2."""
    d0 = 2.0
    lambda0_sq = (1.5) ** 2
    return 0.5 * d0 * math.log1p(alpha / lambda0_sq)


def alpha_from_delta(delta):
    d0 = 2.0
    lambda0_sq = (1.5) ** 2
    return lambda0_sq * math.expm1(delta / (0.5 * d0))


print("=" * 78)
print("v91 F_CKM determinant-obstruction ledger")
print("=" * 78)
print()

s_clean = clean_lepton_down_exponent()
delta_empirical = math.log(R_UP) - s_clean
f_empirical = math.exp(delta_empirical)
f_nominal = math.exp(DELTA_NOMINAL)

alpha_required_nominal = alpha_from_delta(DELTA_NOMINAL)
alpha_required_empirical = alpha_from_delta(delta_empirical)
alpha_pert = (M_KK_COMMON / M_PL_REDUCED) ** 2
delta_pert = delta_from_alpha(alpha_pert)

print("Bridge ledger:")
print(f"  clean lepton/down exponent        = {s_clean:.6f}")
print(f"  up exponent log(m_c/m_u)          = {math.log(R_UP):.6f}")
print(f"  empirical up-clean gap            = {delta_empirical:.6f}")
print(f"  nominal log F_CKM                 = {DELTA_NOMINAL:.6f}")
print(f"  empirical F bridge                = {f_empirical:.6f}")
print(f"  nominal F_CKM                     = {f_nominal:.6f}")
print()

print("Existing determinant ansatz:")
print("  Delta S(alpha_0) = log(1 + 4 alpha_0 / 9)")
print(f"  alpha_0 required by nominal Delta = {alpha_required_nominal:.6f}")
print(f"  alpha_0 required by empirical gap = {alpha_required_empirical:.6f}")
print(f"  Delta from alpha_0=1              = {delta_from_alpha(1.0):.6f}")
print(f"  Delta from alpha_0=2              = {delta_from_alpha(2.0):.6f}")
print(f"  Delta from alpha_0=4              = {delta_from_alpha(4.0):.6f}")
print()

print("Perturbative scale check:")
print(f"  common M_KK^(R3)                  = {M_KK_COMMON:.3e} GeV")
print(f"  reduced M_Pl                      = {M_PL_REDUCED:.3e} GeV")
print(f"  perturbative alpha=(M_KK/M_Pl)^2  = {alpha_pert:.3e}")
print(f"  Delta S(alpha_pert)               = {delta_pert:.3e}")
print(f"  alpha_required/alpha_pert         = {alpha_required_nominal / alpha_pert:.3e}")
print()

delta_low = delta_from_alpha(0.9 * alpha_required_nominal)
delta_high = delta_from_alpha(1.1 * alpha_required_nominal)

print("Sensitivity:")
print(f"  Delta at 0.9 alpha_required       = {delta_low:.6f}")
print(f"  Delta at 1.1 alpha_required       = {delta_high:.6f}")
print(f"  20 percent alpha window in Delta  = {delta_high - delta_low:.6f}")
print()

print("Integrity checks:")
check(
    "script-35 bridge is numerically the CKM determinant gap",
    abs(delta_empirical - DELTA_NOMINAL) < 0.01,
    f"gap={delta_empirical:.6f}, nominal={DELTA_NOMINAL:.6f}",
)
check(
    "existing determinant formula reproduces Delta only after inverting for alpha_0",
    abs(delta_from_alpha(alpha_required_nominal) - DELTA_NOMINAL) < 1e-12,
    f"alpha_0={alpha_required_nominal:.6f}",
)
check(
    "alpha_0 required by empirical gap is close to nominal alpha_0",
    relerr(alpha_required_empirical, alpha_required_nominal) < 0.02,
    f"empirical={alpha_required_empirical:.6f}, nominal={alpha_required_nominal:.6f}",
)
check(
    "perturbative gravitational coupling is far too small",
    alpha_required_nominal / alpha_pert > 1e15,
    f"shortfall={alpha_required_nominal / alpha_pert:.3e}",
)
simple_alphas = [1.0, 2.0, 2.25, 3.0, 4.0]
best_simple = min(simple_alphas, key=lambda a: abs(delta_from_alpha(a) - DELTA_NOMINAL))
check(
    "simple O(1) normalisations do not by themselves fix log F_CKM",
    abs(delta_from_alpha(best_simple) - DELTA_NOMINAL) > 0.05,
    f"best alpha={best_simple:.2f}, Delta={delta_from_alpha(best_simple):.6f}",
)
check(
    "F_CKM remains sensitive to the undetermined alpha_0",
    (delta_high - delta_low) > 0.10,
    f"Delta window={delta_high - delta_low:.6f}",
)

print()
print("Interpretation:")
print("  The T* spectral gap fixes the k=0 determinant shape,")
print("  Delta S = log(1 + 4 alpha_0/9).")
print("  It does not yet fix alpha_0.  A full derivation must produce")
print("  alpha_0 = 4.646 (or Delta S = 1.12 directly) from the Y^14")
print("  zero-mode/determinant measure without using the observed")
print("  up-vs-down/lepton mass gap as input.")
print()

if FAIL:
    print(f"RESULT: FAIL - {FAIL} obstruction-ledger checks failed")
    raise SystemExit(1)

print("RESULT: PASS - F_CKM determinant obstruction isolated")
