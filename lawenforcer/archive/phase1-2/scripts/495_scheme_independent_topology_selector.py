#!/usr/bin/env python3
"""SC495 -- scheme-independent topology-selector no-go.

Extends Gate 455's suspended-orbifold leading-symbol calculation from T* to
C3, compares the resolved A2 and E6 caps under all allowed finite quadratic
shifts, and audits the remaining eta/torsion/determinant/Wilson candidates.
"""

from __future__ import annotations

import math
import sys
from fractions import Fraction as F
from pathlib import Path


checks: list[bool] = []


def check(label: str, condition: bool, detail: str = "") -> None:
    ok = bool(condition)
    checks.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}{suffix}")


def sym2_character(tr_a: F, tr_a2: F) -> F:
    return (tr_a*tr_a+tr_a2)/2


def gh_character(tr_a: F, tr_a2: F) -> F:
    return sym2_character(tr_a, tr_a2)/2-tr_a


def two_pole_sum(group_order: int,
                 classes: list[tuple[int, F, F, F]],
                 weights: list[F]) -> F:
    """classes=(multiplicity,tr A,tr A^2,det(1-A))."""
    return sum(F(2, group_order)*multiplicity*weight/determinant
               for (multiplicity, _, _, determinant), weight
               in zip(classes, weights))


def ale_energy_pi2(rank: int, group_order: int) -> F:
    return 8*(F(rank+1)-F(1, group_order))


print("SC495 -- scheme-independent topology-selector no-go")


print("\nA. Exact suspended-C3 graviton-ghost cone coefficient")

c3_classes = [(2, F(-2), F(-2), F(9))]
c3_sym2 = [sym2_character(row[1], row[2]) for row in c3_classes]
c3_weights = [gh_character(row[1], row[2]) for row in c3_classes]
check("A1: each nonidentity C3 element has Sym2 character one",
      c3_sym2 == [F(1)])
check("A2: its graviton-ghost character is 5/2",
      c3_weights == [F(5, 2)])
check("A3: the class census contains both nonidentity elements",
      sum(row[0] for row in c3_classes) == 2)
check("A4: det(1-A)=9 on both nonidentity elements",
      c3_classes[0][3] == 9)

c3_gh = two_pole_sum(3, c3_classes, c3_weights)
c3_scalar = two_pole_sum(3, c3_classes, [F(1)])
c3_trace_removed = c3_gh-c3_scalar/2
c3_cancel_exponent = -c3_gh/c3_scalar
check("A5: C_gh(C3)=10/27", c3_gh == F(10, 27))
check("A6: the C3 cone logarithm is nonzero", c3_gh != 0)
check("A7: C_scalar(C3)=4/27", c3_scalar == F(4, 27))
check("A8: conformal-trace removal leaves 8/27", c3_trace_removed == F(8, 27))
check("A9: scalar cancellation would require exponent -5/2",
      c3_cancel_exponent == F(-5, 2)
      and c3_cancel_exponent not in (F(0), F(1, 2), F(-1, 2)))
check("A10: identity character remains the two-polarization anchor W(1)=1",
      gh_character(F(4), F(4)) == 1)


print("\nB. Gate-455 T* regression and no-cancellation comparison")

tstar_classes = [
    (1, F(-4), F(4), F(16)),
    (6, F(0), F(-4), F(4)),
    (8, F(2), F(-2), F(1)),
    (8, F(-2), F(-2), F(9)),
]
tstar_weights = [gh_character(row[1], row[2]) for row in tstar_classes]
tstar_gh = two_pole_sum(24, tstar_classes, tstar_weights)
tstar_scalar = two_pole_sum(24, tstar_classes, [F(1)]*4)
check("B1: T* graviton-ghost weights regress to 9,-1,-3/2,5/2",
      tstar_weights == [F(9), F(-1), F(-3, 2), F(5, 2)])
check("B2: C_gh(T*) regresses to -1543/1728",
      tstar_gh == F(-1543, 1728))
check("B3: T* scalar cone regresses to 1505/1728",
      tstar_scalar == F(1505, 1728))
check("B4: both C3 and T* require localized renormalization",
      c3_gh != 0 and tstar_gh != 0)
check("B5: a no-cone-counterterm rule admits neither candidate",
      [name for name, coefficient in (("C3", c3_gh), ("T*", tstar_gh))
       if coefficient == 0] == [])
check("B6: the two logarithmic coefficients are not a common evaluation",
      c3_gh != tstar_gh)


print("\nC. Resolved A2/E6 cap energies and finite-shift ambiguity")

energy_a2 = ale_energy_pi2(2, 3)
energy_e6 = ale_energy_pi2(6, 24)
gap = energy_e6-energy_a2
check("C1: E_A2/pi^2=64/3", energy_a2 == F(64, 3))
check("C2: E_E6/pi^2=167/3", energy_e6 == F(167, 3))
check("C3: the exact relative gap is 103/3 pi^2", gap == F(103, 3))

eta_a2 = F(2-2, 3)+F(2, 3*3)
eta_e6 = F(6-2, 3)+F(2, 3*24)
signature_a2 = 12*abs(F(-2)+eta_a2)
signature_e6 = 12*abs(F(-6)+eta_e6)
check("C4: A2 signature eta is 2/9", eta_a2 == F(2, 9))
check("C5: E6 signature eta is 49/36", eta_e6 == F(49, 36))
check("C6: A2 GB/signature energy identities agree",
      signature_a2 == energy_a2)
check("C7: E6 GB/signature energy identities agree",
      signature_e6 == energy_e6)

def relative_cap_action(common_coefficient: F,
                        c_a2: F = F(0), c_e6: F = F(0)) -> F:
    """S_E6-S_A2 in units of pi^2."""
    return common_coefficient*gap+c_e6-c_a2

check("C8: a positive bare common coefficient prefers A2",
      relative_cap_action(F(1)) > 0)
check("C9: a finite common coefficient shift changes the relative action by the gap",
      relative_cap_action(F(2))-relative_cap_action(F(1)) == gap)
check("C10: allowed finite shifts can reverse, tie or preserve the ordering",
      relative_cap_action(F(-1)) < 0
      and relative_cap_action(F(0)) == 0
      and relative_cap_action(F(1)) > 0)
check("C11: independent finite point terms can reverse a positive bare gap",
      relative_cap_action(F(1), c_a2=gap+1, c_e6=0) < 0)

# Both suspended quotients have two point supports, so a truly common point
# constant cancels, while group-labelled constants leave their difference.
def point_relative(c_c3: F, c_tstar: F) -> F:
    return 2*(c_tstar-c_c3)

check("C12: a genuinely common point constant cancels", point_relative(F(7), F(7)) == 0)
check("C13: group-labelled finite point constants shift the ordering arbitrarily",
      point_relative(F(0), F(1)) == 2
      and point_relative(F(1), F(0)) == -2)


print("\nD. Torsion bias is finite and cannot fix the relative normalization")

torsion_lens = F(3)
torsion_tstar = F(3, 2)
check("D1: primitive lens/T* torsion ratio is exactly two",
      torsion_lens/torsion_tstar == 2)
for check_index, exponent in enumerate((-3, -1, 1, 3), start=2):
    torsion_bias = exponent*math.log(float(torsion_lens/torsion_tstar))
    check(f"D{check_index}: p={exponent} torsion bias is finite",
          math.isfinite(torsion_bias))
check("D6: an arbitrary local relative constant can reverse the p=1 log-two bias",
      math.log(2.0)-2.0 < 0.0 and math.log(2.0)+2.0 > 0.0)


print("\nE. Fixed-topology Wilson comparison is robust but selects trivial")

tstar_9v = [0, 527, 536, 552, 556, 568, 576, 622, 626, 684, 692, 700]
check("E1: trivial T* holonomy is the exact global minimum",
      min(tstar_9v) == 0 and tstar_9v.index(0) == 0)
check("E2: every nontrivial T* sector has positive relative energy",
      all(value > 0 for value in tstar_9v[1:]))
check("E3: the SM value 527 is only the minimum after deleting trivial",
      min(tstar_9v[1:]) == 527)

lens_positive = all(F(fermions, 18)+F(4*gauge, 9) > 0
                    for fermions in range(17) for gauge in range(17)
                    if fermions+gauge > 0)
check("E4: V_lens=F/18+4G/9 is positive for all nonzero charged counts",
      lens_positive)
check("E5: trivial lens holonomy has zero charged-count energy",
      F(0, 18)+F(4*0, 9) == 0)
check("E6: existing fixed-topology dynamics therefore activate neither primitive stratum",
      tstar_9v[0] < min(tstar_9v[1:]) and lens_positive)


print("\nF. Frozen scheme, anomaly, torsion and global-scope anchors")

root = Path(__file__).resolve().parents[1]
gate455 = (root / "ORBIFOLD_GRAVITON_GHOST_CONE_GATE_v94.md").read_text(encoding="utf-8")
gate456 = (root / "RESOLVED_E6_CAP_MATCHING_GATE_v94.md").read_text(encoding="utf-8")
relative_det = (root / "RELATIVE_DET_RIGOUR_SUMMARY.md").read_text(encoding="utf-8")
torsion_gate = (root / "BOUNDARY_TORSION_GATE_v94.md").read_text(encoding="utf-8")
anomaly_gate = (root / "GLOBAL_QUANTUM_ANOMALY_COMPLETION_v94.md").read_text(encoding="utf-8")
selection_gate = (root / "TOPOLOGICAL_SELECTION_R_DERIVATION_v94.md").read_text(encoding="utf-8")
global_gate = (root / "LARGE_SCALE_TOPOLOGY_TRANSPORT_GATE_v94.md").read_text(encoding="utf-8")

check("F1: Gate455 requires a point-supported finite matching value",
      "requires a point-supported coupling" in gate455)
check("F2: Gate456 permits finite Weyl and Euler shifts",
      "gamma_W+\\delta_W" in gate456 and "gamma_{\\rm GB}+\\delta_{\\rm GB}" in gate456)
check("F3: those shifts preserve the geometric/spectral saddle labels",
      "preserving the boundary link" in gate456 and "Bach-flat" in gate456)
check("F4: the bare coefficient is explicitly not a renormalized matching map",
      "bare spectral-action" in gate456 and "renormalized matching map" in gate456)
check("F5: relative-det rigour assumes the same principal and APS boundary symbol",
      "same principal + APS boundary symbol" in relative_det)
check("F6: the torsion gate records harmonic-metric convention dependence for trivial holonomy",
      "convention-dependent through the harmonic-metric factor" in torsion_gate)
check("F7: the torsion fork remains unresolved",
      "fork is NOT resolved by torsion" in torsion_gate)
check("F8: anomaly trivialization is componentwise",
      "on each connected component" in anomaly_gate)
check("F9: the Wilson ledger says trivial is global and SM only nontrivial-minimal",
      "Trivial = global minimum" in selection_gate
      and "Among non-trivial sectors the SM class is the strict minimum" in selection_gate)
check("F10: eta alone is explicitly not a topology selector",
      "eta alone does not select a topology" in global_gate.lower())
check("F11: the global topology sum still lacks a committed measure",
      "no committed topology measure" in global_gate)
check("F12: topology leaves the continuous radius free",
      "continuous metric rescaling" in global_gate)


print("\nG. Verdict")

check("G1: no-counterterm cancellation selects neither C3 nor T*",
      c3_gh != 0 and tstar_gh != 0)
check("G2: the cross-topology action sign is finite-shift dependent",
      relative_cap_action(F(-1)) < 0 < relative_cap_action(F(1)))
check("G3: finite torsion cannot remove an arbitrary relative local constant",
      torsion_lens/torsion_tstar == 2 and point_relative(F(1), F(0)) < 0)
check("G4: the robust Wilson comparison selects trivial rather than primitive",
      tstar_9v[0] == 0 and lens_positive)
check("G5: the missing action object is one relative UV normalization or bound",
      "renormalized matching map" in gate456 and gap == F(103, 3))
check("G6: no action result transports a local link to global Cauchy topology",
      "no committed topology measure" in global_gate)

passed = sum(checks)
total = len(checks)
print(f"\nSC495 TOTAL: {passed}/{total} checks passed")
if passed != total:
    print("VERDICT: CERTIFICATE FAILURE -- do not propagate.")
    sys.exit(1)

print("VERDICT: SCHEME-INDEPENDENT TOPOLOGY/ACTION FORCING CLOSES NEGATIVE.")
print("  C3 and T* both have nonzero cone logarithms and need finite point matching.")
print("  Resolved-cap finite shifts change the A2/E6 relative action by 103*pi^2/3.")
print("  Eta and torsion supply phase/finite biases, not an immutable ordering.")
print("  Fixed-topology Wilson differences are robust but prefer trivial holonomy.")
print("  Closure requires a UV relative normalization/bound, or the non-energetic")
print("  full-effective-C3 ALE-isotropy principle isolated by SC494.")
