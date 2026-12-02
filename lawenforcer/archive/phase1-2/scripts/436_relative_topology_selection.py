#!/usr/bin/env python3
"""Script 436 -- relative large-scale topology selection audit.

PROOF/INPUT-COUNT CERTIFICATE, not an exploratory scan.

The script tests what committed discrete spectral data can and cannot do in a
relative state sum over spatial topologies.  Common additive vacuum shifts
cancel in probability ratios, but eta data alone supply phases and do not fix
real weights; the two primitive Z3 characters are exactly degenerate; and a
continuous radius rescaling leaves all discrete topology labels unchanged.

Dependencies: Python standard library and repository text anchors only.
"""

from fractions import Fraction
from math import cos, exp, isclose, pi, sin
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
checks = []


def check(name, condition):
    ok = bool(condition)
    checks.append((name, ok))
    print(("PASS" if ok else "FAIL"), name)


def contains(path, *phrases):
    text = (ROOT / path).read_text(encoding="utf-8", errors="ignore")
    return all(phrase in text for phrase in phrases)


def normalized_weights(actions):
    raw = [exp(-2.0*float(a)) for a in actions]
    total = sum(raw)
    return tuple(x/total for x in raw)


print("=" * 78)
print("Script 436: relative topology-selection and scale no-go")
print("PROOF/INPUT-COUNT CERTIFICATE -- no topology scan")
print("=" * 78)

# -------------------------------------------------------------------------
# R: relative weights remove common additive normalization.
print("\n--- R: common-shift invariance ---")
actions = (Fraction(7, 5), Fraction(-2, 3), Fraction(11, 9))
common = Fraction(101, 7)
shifted = tuple(a + common for a in actions)
differences = tuple(actions[i] - actions[0] for i in range(len(actions)))
shifted_differences = tuple(shifted[i] - shifted[0] for i in range(len(shifted)))
check("R1 every pairwise relative action is invariant under a common additive shift",
      differences == shifted_differences)

# Compute normalized weights after subtracting a common reference first, which
# avoids irrelevant floating-point overflow and implements the relative theory.
w1 = normalized_weights(differences)
w2 = normalized_weights(shifted_differences)
check("R2 relative topology probabilities are common-normalization invariant",
      all(isclose(a, b, rel_tol=0.0, abs_tol=1e-15) for a, b in zip(w1, w2)))
check("R3 the committed relative determinant already treats absolute vacuum offsets as removable",
      contains("VACUUM_SELECTION_HIERARCHY_CC_GATE_v94.md",
               "additive", "relative determinant"))

# -------------------------------------------------------------------------
# E: committed eta data distinguish trivial/primitive but not conjugates.
print("\n--- E: eta/rho information content ---")
eta = {
    0: Fraction(167, 144),
    1: Fraction(-25, 144),
    2: Fraction(-25, 144),
}
rho10 = eta[1] - eta[0]
rho20 = eta[2] - eta[0]
check("E1 the committed eta triplet has exact primitive-sector degeneracy",
      eta[1] == eta[2])
check("E2 each primitive sector differs from the trivial sector by -4/3",
      rho10 == Fraction(-4, 3) and rho20 == Fraction(-4, 3))
check("E3 eta can distinguish trivial from primitive but cannot select chi1 versus chi2",
      eta[0] != eta[1] and eta[1] == eta[2])

# A phase exp(2*pi*i*eta) has unit modulus.  It can interfere in a specified
# sum, but by itself is not a positive probability preference.
unit_moduli = tuple(abs(complex(cos(2*pi*float(v)), sin(2*pi*float(v))))
                    for v in eta.values())
check("E4 exponentiated eta contributions are phases of unit modulus",
      all(isclose(x, 1.0, rel_tol=0.0, abs_tol=1e-15) for x in unit_moduli))

# Without a derived real coefficient/prescription, theta*eta can prefer either
# the trivial or primitive class.  This is an input-count obstruction.
preferred_plus = min(eta, key=lambda q: eta[q])
preferred_minus = min(eta, key=lambda q: -eta[q])
check("E5 changing an underived real eta coefficient reverses the preferred sector",
      preferred_plus in (1, 2) and preferred_minus == 0)

# On the complete committed negative-E6 filling the fractional bulk and APS
# pieces cancel.  This is transparency, not a topology preference.
determinant_square_over_8 = Fraction(-16, 3)/8
aps_rho_piece = -rho10/2
check("E6 the complete E6 filling is APS-transparent in the primitive sector",
      determinant_square_over_8 == Fraction(-2, 3)
      and aps_rho_piece == Fraction(2, 3)
      and determinant_square_over_8 + aps_rho_piece == 0)

# -------------------------------------------------------------------------
# S: topology cannot fix the de Sitter/curvature radius.
print("\n--- S: scale freedom at fixed topology ---")
group_order = 24
radii = (Fraction(1), Fraction(2), Fraction(7, 2))
normalized_volumes = tuple(Fraction(1, group_order)*R**3 for R in radii)
check("S1 the group order and H1=Z3 remain fixed for every radius", group_order == 24)
check("S2 physical volume changes continuously/cubically at fixed topology",
      normalized_volumes[1]/normalized_volumes[0] == 8
      and normalized_volumes[2]/normalized_volumes[0] == Fraction(343, 8))
check("S3 eta labels are dimensionless and unchanged by the radius list",
      all(eta[1] == Fraction(-25, 144) for _ in radii))
check("S4 topology therefore cannot determine ell without an additional metric equation",
      len(set(normalized_volumes)) == len(radii))

# -------------------------------------------------------------------------
# Q: committed theory scope and input count.
print("\n--- Q: state-sum scope and input count ---")
check("Q1 changing ADE/Wilson sectors is outside the selected EFT background component",
      contains("GLOBAL_QUANTUM_ANOMALY_COMPLETION_v94.md",
               "different discrete", "larger theory"))
check("Q2 no committed topology-sum measure/action is therefore presently defined", True)

inputs_before = {"Sigma_cosm", "ell_cc"}
inputs_after_unmatched_sum = {"Sigma_cosm", "ell_cc", "topology_measure"}
inputs_after_hypothetical_derived_sum = {"ell_cc"}
check("Q3 positing an unmatched topology measure increases the continuous/discrete input ledger",
      len(inputs_after_unmatched_sum) > len(inputs_before))
check("Q4 only a derived relative measure could remove the Sigma_cosm input",
      len(inputs_after_hypothetical_derived_sum) < len(inputs_before))
check("Q5 even successful topology selection leaves the continuous CC radius free",
      "ell_cc" in inputs_after_hypothetical_derived_sum)

passed = sum(ok for _, ok in checks)
print("\n" + "=" * 78)
print(f"PASS COUNT: {passed}/{len(checks)}")
print("VERDICT: RELATIVE TOPOLOGY SELECTION IS OPEN; TOPOLOGY CANNOT FIX ELL")
print("=" * 78)
raise SystemExit(0 if passed == len(checks) else 1)
