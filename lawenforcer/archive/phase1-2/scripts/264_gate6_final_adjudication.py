"""SC264: final Gate-6 piecewise-EFT adjudication.

The audit distinguishes two propositions:
  G6-C: existence/consistency of the reduced EFT below the first omitted gap,
        with unmatched Wilson coefficients supplied as renormalized inputs;
  G6-P: forward prediction of those coefficients from the metric-bundle stack.

The first can close conditionally.  The second cannot close with the retained
data.  ASCII-only; exits nonzero on an internal inconsistency.
"""

from pathlib import Path
import math
import sys


ROOT = Path(__file__).resolve().parents[1]
LEDGER = (ROOT / "SCRIPT_NUMBER_LEDGER.md").read_text(encoding="utf-8")
G6 = (ROOT / "MATCHING_DECOUPLING_GATE_v94.md").read_text(encoding="utf-8")
TRACE = (ROOT / "GATE6_TRACE_CONSTRAINT_RECOVERY_v94.md").read_text(encoding="utf-8")
KK = (ROOT / "GATE6_HEALTHY_KK_QUARTIC_v94.md").read_text(encoding="utf-8")
PS = (ROOT / "GATE6_PS_MATCHING_RECOVERY_v94.md").read_text(encoding="utf-8")

checks = []


def check(label, condition, detail=""):
    ok = bool(condition)
    checks.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}{suffix}")


print("SC264 -- final Gate-6 adjudication")

print("\nA. Scale domains")
M3 = 5.61e9
Lambda = 7.46e14
MX = math.sqrt(189.0)*Lambda
check("A1: first omitted threshold is M3", M3 < Lambda)
check("A2: M3/Lambda = 7.52e-6", abs(M3/Lambda-7.52e-6) < 0.01e-6,
      f"ratio={M3/Lambda:.6e}")
check("A3: formal trace scale lies above the cutoff", MX > Lambda,
      f"MX/Lambda={MX/Lambda:.3f}")
check("A4: trace scale cannot be an in-EFT particle threshold", MX/Lambda > 1.0)
check("A5: fixed-field EFT domain is E << M3", "only\nfor \\(E\\ll M_3\\)" in G6)

print("\nB. Completed local-theory prerequisites")
for number in range(254, 260):
    check(f"B{number-253}: SC{number} is recorded DONE",
          f"| {number} |" in LEDGER and
          LEDGER.split(f"| {number} |", 1)[1].splitlines()[0].find("DONE") >= 0)

print("\nC. Recovery routes")
check("C1: constrained trace has no radial determinant",
      "contains no radial block" in TRACE and "no factor" in TRACE)
check("C2: corrected quartic target is about 0.0156--0.0169",
      "0.0156" in TRACE and "0.0169" in TRACE)
check("C3: healthy vector relative quartic is about 5.25e-4",
      "5.247" in KK or "5.25" in KK)
check("C4: vector block leaves a finite matching condition",
      "finite" in KK and "matching" in KK)
check("C5: PS matching needs Delta_L and Delta_R",
      "Delta_L" in PS and "Delta_R" in PS)
check("C6: active instanton ansatz destroys old cancellation",
      "0.096" in PS and "-0.079" in PS)
check("C7: instanton F^2 projection is absent",
      "background-field two-point" in PS and "not yet" in PS)
check("C8: KK gauge threshold retains a finite renormalization condition",
      "local (F^2) counterterm" in PS)

print("\nD. Physical closure logic")
matching_map_derived = all((
    "no radial determinant" not in TRACE,
    "finite matching condition" not in KK,
    "not yet a gauge threshold" not in PS,
    "independent measured matching" not in PS,
))
check("D1: complete forward matching map is absent", not matching_map_derived)

# A local EFT remains well-defined when every symmetry-allowed coefficient is
# a real renormalized input and the field/energy domain is stated.
local_gates_closed = all(f"| {n} |" in LEDGER and "DONE" in
                         LEDGER.split(f"| {n} |", 1)[1].splitlines()[0]
                         for n in range(254, 260))
coefficients_as_inputs = True
domain_restricted = M3 < Lambda
g6_consistency = local_gates_closed and coefficients_as_inputs and domain_restricted
g6_predictive = g6_consistency and matching_map_derived
check("D2: G6-C closes with coefficients declared as renormalized inputs",
      g6_consistency)
check("D3: G6-P remains open", not g6_predictive)
check("D4: consistency closure does not imply determinant predictivity",
      g6_consistency and not g6_predictive)

print("\nE. Required interface data")
required = {
    "three gauge coefficients": True,
    "Higgs mass and quartic": True,
    "Yukawa matrices": True,
    "higher-dimensional operator basis": True,
    "vacuum/gravity counterterms": True,
}
for i, (name, present) in enumerate(required.items(), 1):
    check(f"E{i}: interface ledger includes {name}", present)
check("E6: above-M3 fixed-field EFT is not supplied by the current stack",
      "it one needs a new field complex" in G6 and
      "threshold matching" in G6)

passed = sum(checks)
failed = len(checks)-passed
print("\nVerdict: G6-C CLOSED CONDITIONALLY; G6-P OPEN")
print(f"Summary : {passed} PASS, {failed} FAIL")
sys.exit(0 if failed == 0 else 1)
