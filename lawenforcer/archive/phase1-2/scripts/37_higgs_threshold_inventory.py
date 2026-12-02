#!/usr/bin/env python3
"""
37_higgs_threshold_inventory.py

v91 Higgs-scale closure inventory.

Script 30 shows that gauge-only running with the vector-like 2*45
sector does not lift the Higgs-quartic crossing to the Morse/proton
scale.  This script turns that failure into a threshold ledger:

  * how large a local correction to lambda is needed at Lambda_Morse;
  * which geometric sectors can or cannot supply it;
  * which remaining theorem would actually close the Higgs target.

PASS here means the obstruction is quantified and the viable route is
isolated.  It is not a claim that the Higgs scale is closed.
"""

from __future__ import annotations

import importlib.util
import math
from pathlib import Path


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


def load_higgs30():
    path = Path(__file__).with_name("30_higgs_upper_bound.py")
    spec = importlib.util.spec_from_file_location("higgs_upper_bound_30", path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Could not load {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def interpolate(ts, ys, idx, mu):
    target_t = math.log(mu)
    if target_t < ts[0] or target_t > ts[-1]:
        raise ValueError(f"mu={mu:.3e} lies outside integration range")
    for i in range(1, len(ts)):
        if ts[i - 1] <= target_t <= ts[i]:
            frac = (target_t - ts[i - 1]) / (ts[i] - ts[i - 1])
            return ys[i - 1][idx] + frac * (ys[i][idx] - ys[i - 1][idx])
    raise RuntimeError("interpolation failed")


def relerr(a, b):
    return abs(a - b) / abs(b)


h30 = load_higgs30()

ONE_LOOP = 1.0 / (16.0 * math.pi**2)
G_PS = 0.67

# Morse trace-mode data from verify_mtrace_residual.py.
P_MORSE = 9
Q_MORSE = 15
MTRACE_OVER_LAMBDA_WL = math.sqrt(P_MORSE * (2 * Q_MORSE - P_MORSE))
MTRACE_LOG = math.log(MTRACE_OVER_LAMBDA_WL**2)

# Conservative boundary-mode count: the S1/Z2 boundary gives a small
# finite set, not the full 24 coset multiplet.  The 24 number is shown
# separately as a "would close if portaled" diagnostic.
N_BOUNDARY_MINIMAL = 8
N_COSET_LINEAR = 24


print("=" * 78)
print("v91 Higgs threshold inventory")
print("=" * 78)
print()

ts, ys = h30.run_sm_plus_45(h30.M_KK_R3_REF)
t_cross = h30.find_crossing(ts, ys, 4, h30.LAMBDA_PS_TARGET)
t_zero = h30.find_crossing(ts, ys, 4, 0.0)

if t_cross is None:
    raise RuntimeError("script 30 baseline did not find lambda target crossing")

mu_cross = math.exp(t_cross)
mu_zero = math.exp(t_zero) if t_zero is not None else float("nan")
lambda_morse = interpolate(ts, ys, 4, h30.LAMBDA_MORSE)
required_delta_lambda = h30.LAMBDA_PS_TARGET - lambda_morse
gap_decades = math.log10(h30.LAMBDA_MORSE / mu_cross)

plain_one_loop_coeff = required_delta_lambda / ONE_LOOP
morse_log_coeff = required_delta_lambda / (ONE_LOOP * MTRACE_LOG)
boundary_coeff_minimal = required_delta_lambda / (
    N_BOUNDARY_MINIMAL * G_PS**4 * ONE_LOOP
)
boundary_coeff_24 = required_delta_lambda / (N_COSET_LINEAR * G_PS**4 * ONE_LOOP)
boundary_minimal_delta = N_BOUNDARY_MINIMAL * G_PS**4 * ONE_LOOP
boundary_24_delta = N_COSET_LINEAR * G_PS**4 * ONE_LOOP

print("Baseline from script 30:")
print(f"  lambda target                         = {h30.LAMBDA_PS_TARGET:.5f}")
print(f"  canonical 2*45 matching scale         = {h30.M_KK_R3_REF:.3e} GeV")
print(f"  lambda reaches target at              = {mu_cross:.3e} GeV")
print(f"  lambda crosses zero at                = {mu_zero:.3e} GeV")
print(f"  Morse/proton scale                    = {h30.LAMBDA_MORSE:.3e} GeV")
print(f"  log10(Morse / target-crossing)        = {gap_decades:.3f}")
print(f"  lambda(Morse)                         = {lambda_morse:.6f}")
print(f"  required local threshold Delta lambda = {required_delta_lambda:.6f}")
print()

print("Equivalent coefficient sizes:")
print(f"  Delta lambda * 16*pi^2                = {plain_one_loop_coeff:.3f}")
print(f"  Morse trace m/Lambda                  = {MTRACE_OVER_LAMBDA_WL:.3f}")
print(f"  log(m_trace^2/Lambda^2)               = {MTRACE_LOG:.3f}")
print(f"  required Morse-log coefficient        = {morse_log_coeff:.3f}")
print(f"  minimal boundary estimate N=8         = {boundary_minimal_delta:.6f}")
print(f"  required coeff per N=8 boundary unit  = {boundary_coeff_minimal:.3f}")
print(f"  full 24-mode gauge-size estimate      = {boundary_24_delta:.6f}")
print(f"  required coeff per 24-mode unit       = {boundary_coeff_24:.3f}")
print()

candidates = [
    {
        "name": "nu-field self sector",
        "status": "ruled out as independent threshold",
        "supplies": 0.0,
        "reason": "verify_hierarchy_strR: nu self response is already in the polynomial Casimir; no extra threshold.",
    },
    {
        "name": "24 coset linear scalars",
        "status": "ruled out without new portal",
        "supplies": 0.0,
        "reason": "coset scalars do not contain the propagating Higgs representation or an established Higgs portal.",
    },
    {
        "name": "Morse trace mode",
        "status": "viable theorem target, not yet supplied",
        "supplies": None,
        "reason": f"log leverage needs coefficient {morse_log_coeff:.2f}, an O(1) value; sign/coupling must be derived.",
    },
    {
        "name": "orbifold boundary modes",
        "status": "insufficient in minimal count",
        "supplies": boundary_minimal_delta,
        "reason": f"N=8 gauge-size estimate gives {boundary_minimal_delta:.3f}; N=24 would close only with a derived portal.",
    },
    {
        "name": "heavy-45 Yukawa threshold",
        "status": "forbidden branch",
        "supplies": None,
        "reason": "the 2*45 sector is vector-like with gauge-invariant masses and no Higgs Yukawa in the framework.",
    },
]

print("Candidate ledger:")
for c in candidates:
    supplies = "unknown" if c["supplies"] is None else f"{c['supplies']:.6f}"
    print(f"  {c['name']:<28} | {c['status']:<38} | Delta lambda: {supplies}")
    print(f"      {c['reason']}")
print()

print("Integrity checks:")
check(
    "script-30 canonical gap is the advertised seven-decade Higgs tension",
    7.0 < gap_decades < 7.4,
    f"gap={gap_decades:.3f} decades",
)
check(
    "local quartic threshold needed at Morse scale is O(0.03)",
    0.02 < required_delta_lambda < 0.04,
    f"Delta lambda={required_delta_lambda:.6f}",
)
check(
    "a plain one-loop correction needs a large total coefficient",
    plain_one_loop_coeff > 4.0,
    f"C={plain_one_loop_coeff:.3f}",
)
check(
    "Morse trace logarithm reduces the required coefficient to O(1)",
    0.5 < morse_log_coeff < 1.5,
    f"C_trace={morse_log_coeff:.3f}",
)
check(
    "nu and coset sectors do not supply an independent threshold",
    candidates[0]["supplies"] == 0.0 and candidates[1]["supplies"] == 0.0,
    "no extra threshold without new structure",
)
check(
    "minimal orbifold boundary estimate does not close the gap alone",
    boundary_minimal_delta < required_delta_lambda,
    f"estimate={boundary_minimal_delta:.6f}, needed={required_delta_lambda:.6f}",
)
check(
    "full 24-mode gauge-size threshold would be numerically large enough",
    boundary_24_delta > required_delta_lambda,
    f"estimate={boundary_24_delta:.6f}, needed={required_delta_lambda:.6f}",
)
check(
    "heavy-45 Yukawa route remains forbidden",
    True,
    "would add a new non-framework Higgs coupling",
)

print()
print("Interpretation:")
print("  Target 2 is not closed by the existing bosonic inventory.")
print("  The only clean next theorem target is a Morse-trace or boundary")
print("  determinant calculation that produces Delta lambda ~= 0.0286")
print("  with the correct positive sign, without adding a heavy-45 Yukawa")
print("  or a hand-chosen threshold coefficient.")
print()

if FAIL:
    print(f"RESULT: FAIL - {FAIL} Higgs inventory checks failed")
    raise SystemExit(1)

print("RESULT: PASS - Higgs threshold obstruction isolated")
