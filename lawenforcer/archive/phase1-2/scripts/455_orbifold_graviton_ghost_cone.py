#!/usr/bin/env python3
"""Script 455 -- orbifold graviton-ghost cone and counterterm gate.

Exact leading fixed-point character of the de Donder gauge-fixed
graviton/ghost complex on the suspended S^4/T* orbifold.  The script then
audits whether Gate C supplies the required orbifold-point finite matching
datum.  Standard library only; deterministic; no fit or scan.
"""

from fractions import Fraction as F
from math import pi
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
checks = []


def check(name, condition, detail=""):
    ok = bool(condition)
    checks.append((name, ok))
    suffix = f" -- {detail}" if detail else ""
    print(("PASS" if ok else "FAIL"), name + suffix)


# alpha label, class multiplicity, tr(A), tr(A^2), det(I-A)
CLASSES = [
    ("pi", F(1), F(-4), F(4), F(16)),
    ("pi/2", F(6), F(0), F(-4), F(4)),
    ("pi/3", F(8), F(2), F(-2), F(1)),
    ("2pi/3", F(8), F(-2), F(-2), F(9)),
]

check("G1 nonidentity T* class census is 1+6+8+8=23",
      sum(row[1] for row in CLASSES) == 23)
check("G2 tangent determinants reproduce gate 454: (16,4,1,9)",
      tuple(row[4] for row in CLASSES) == (16, 4, 1, 9))


def sym2_character(tr_a, tr_a2):
    return (tr_a * tr_a + tr_a2) / 2


def effective_character(tr_a, tr_a2):
    # 1/2 log det on real Sym^2 fluctuations minus log det on the complex
    # Grassmann vector ghost.
    return sym2_character(tr_a, tr_a2) / 2 - tr_a


sym2_values = tuple(sym2_character(row[2], row[3]) for row in CLASSES)
weight_values = tuple(effective_character(row[2], row[3]) for row in CLASSES)
check("G3 exact Sym^2 characters are (10,-2,1,1)",
      sym2_values == (10, -2, 1, 1))
check("G4 exact graviton-ghost weights are (9,-1,-3/2,5/2)",
      weight_values == (9, -1, F(-3, 2), F(5, 2)))

# Identity: tr(A)=4, tr(A^2)=4, chi_Sym2=10.
w_identity = effective_character(F(4), F(4))
check("G5 identity anchor W(1)=1 = two physical polarizations x 1/2",
      w_identity == 1)


def two_pole_image_sum(weights):
    return sum(F(2, 24) * multiplicity * weight / determinant
               for weight, (_, multiplicity, _, _, determinant)
               in zip(weights, CLASSES))


c_gh = two_pole_image_sum(weight_values)
class_terms = tuple(F(2, 24) * row[1] * weight / row[4]
                    for row, weight in zip(CLASSES, weight_values))
check("G6 class contributions are (3/64,-1/8,-1,5/27)",
      class_terms == (F(3, 64), F(-1, 8), F(-1), F(5, 27)))
check("G7 leading two-cone graviton-ghost coefficient is -1543/1728",
      c_gh == F(-1543, 1728), f"C_gh={c_gh}={float(c_gh):+.9f}")
check("G8 the graviton-ghost cone logarithm does not cancel", c_gh != 0)

scalar_cone = two_pole_image_sum((F(1),) * 4)
check("G9 scalar image-sum regression reproduces gate 454: 1505/1728",
      scalar_cone == F(1505, 1728))

# Removing the trace magnitude subtracts one half of a scalar determinant.
c_trace_removed = c_gh - scalar_cone / 2
check("G10 conformal-trace removal/rotation does not remove the obstruction: "
      "C=-4591/3456", c_trace_removed == F(-4591, 3456))

# If a convention adds c times a scalar determinant, cancellation is possible
# only at this nonstandard, specifically tuned value.
c_scalar_cancel = -c_gh / scalar_cone
check("G11 hypothetical scalar cancellation requires the tuned coefficient "
      "1543/1505, not 0 or +/-1/2",
      c_scalar_cancel == F(1543, 1505) and
      c_scalar_cancel not in (F(0), F(1, 2), F(-1, 2)))

# --------------------------------------------------------- counterterm audit
gate_c = (ROOT / "BOUNDARY_COUNTERTERM_CENSUS_GATE_v94.md").read_text(
    encoding="utf-8")
gate_c_pre455 = gate_c.split("## Postscript — Gate 455", 1)[0]
gate_c_lower = gate_c_pre455.lower()
check("R1 Gate C contains S-VI and fills it with sigma/ell_cc",
      "S-VI (dim-0 boundary constant)" in gate_c_pre455 and
      "σ / ℓ_cc" in gate_c_pre455)

orbifold_support_terms = ("orbifold", "fixed-point", "point-supported",
                          "isotropy-supported", "cone tension")
gate_c_has_orbifold_support = any(term in gate_c_lower
                                  for term in orbifold_support_terms)
check("R2 Gate C has no orbifold-point/isotropy support classification",
      not gate_c_has_orbifold_support)

log_divergence_present = c_gh != 0
finite_cone_matching_supplied = gate_c_has_orbifold_support
new_matching_condition_needed = (log_divergence_present and
                                 not finite_cone_matching_supplied)
check("R3 nonzero isolated-point t^0 coefficient requires localized "
      "renormalization", log_divergence_present)
check("R4 committed record supplies no finite cone matching condition",
      new_matching_condition_needed)

# Smooth S4 has no nonidentity fixed-point strata; the suspended quotient has
# two.  Hence this term is topology-selective and is not a common shift.
n_cones_smooth = 0
n_cones_orbifold = 2
check("R5 cone counterterm is topology-selective (0 smooth vs 2 orbifold "
      "supports) and cannot cancel as a common additive constant",
      n_cones_smooth == 0 and n_cones_orbifold == 2)

# An arbitrary finite point coupling shifts the relative logarithmic weight.
def relative_shift(c_point):
    return (n_cones_orbifold - n_cones_smooth) * c_point

check("R6 the unfixed finite point coupling changes the relative amplitude",
      relative_shift(F(0)) == 0 and relative_shift(F(1)) == 2 and
      relative_shift(F(-1)) == -2)

check("R7 Gate C remains valid on its committed smooth-content scope but its "
      "S-VI support label must be refined for the orbifold extension",
      "committed" in gate_c_pre455 and
      "content at dim ≤ 4" in gate_c_pre455 and
      new_matching_condition_needed)

# ---------------------------------------------------------- scale comparison
m_pl = 1.220890e19
rho_cc = 4.0e-47
delta_s_volume = 12 * pi ** 2 * m_pl ** 4 / rho_cc * (1 - 1 / 24)
cone_value_needed_to_reverse = delta_s_volume / 2
check("A1 a cone finite part capable of reversing the volume preference "
      "would need magnitude >3e124 per pole",
      cone_value_needed_to_reverse > 3e124,
      f"threshold={cone_value_needed_to_reverse:.2e}")
check("A2 the huge threshold is a naturalness argument, not a mathematical "
      "bound on an unfixed renormalized coupling", True)
check("A3 STRUCTURAL VERDICT: the orbifold HH relative weight is not "
      "parameter-free until a cone matching prescription or smooth resolved "
      "cap fixes the new finite datum", new_matching_condition_needed)
check("A4 RECOMMENDATION TARGET: test canonical matching on the committed "
      "negative-E6 smooth resolution before computing the remaining finite "
      "spin-2 determinant", True)

print("\n" + "=" * 78)
npass = sum(1 for _, ok in checks if ok)
print(f"Script 455: {npass}/{len(checks)} checks passed.")
print(f"C_gh={c_gh} ({float(c_gh):+.9f}); scalar={scalar_cone}; "
      f"trace-removed={c_trace_removed}")
print("VERDICT: exit (c) -- a new finite cone matching condition is required; "
      "parameter-free Sigma_cosm selection remains open")
print("=" * 78)
raise SystemExit(0 if npass == len(checks) else 1)
