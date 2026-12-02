#!/usr/bin/env python3
"""
270_ghost_free_a4_recompute.py

Recomputes the Stelle-ghost coefficient of prop:ghost-free under the SC249-corrected
a4 assembly (E = -R/4, not +R/4; tr Omega^2 = -1/8 |Riem|^2 for the spin bundle).

Gilkey a4 curvature-squared integrand for P = -(Delta + E), per bundle component,
in units of 1/360 (dropping total derivatives):

    a4 = (1/360)[ 5 R^2 - 2 |Ric|^2 + 2 |Riem|^2 + 60 R E + 180 E^2 + 30 tr(Omega^2) ]

For the Lichnerowicz/Dirac square D^2 = nabla* nabla + R/4:
    E = -(R/4) I,   tr Omega^2 = -1/8 |Riem|^2   (per component)

We (1) assemble the naive (R^2, |Ric|^2, |Riem|^2) triple, (2) convert to the
anomaly basis (C^2, E_4, R^2), (3) check the three SC249 anchors, and (4) form
the Stelle-ghost mass ratio a2/(2 c_{C^2}).
"""
from fractions import Fraction as F

# ---------- naive triple, per component, in /360 units ----------
def naive_triple(E_coeff_of_R, trOmega2_coeff_of_Riem):
    """E = (E_coeff_of_R) * R * I;  tr Omega^2 = (coeff) * |Riem|^2."""
    # pure-gravity part
    R2   = F(5)
    Ric2 = F(-2)
    Riem2 = F(2)
    # 60 R E  contributes to R^2 :  60 * E_coeff
    R2 += 60 * E_coeff_of_R
    # 180 E^2 contributes to R^2 :  180 * E_coeff^2
    R2 += 180 * E_coeff_of_R**2
    # 30 tr Omega^2 contributes to |Riem|^2 : 30 * coeff
    Riem2 += 30 * trOmega2_coeff_of_Riem
    return R2, Ric2, Riem2   # numerators over 360


def to_anomaly_basis(R2, Ric2, Riem2):
    """Solve  t1 R^2 + t2 |Ric|^2 + t3 |Riem|^2 = A C^2 + B E_4 + C R^2  in 4D.
       C^2 = |Riem|^2 - 2|Ric|^2 + (1/3)R^2 ;  E_4 = |Riem|^2 - 4|Ric|^2 + R^2 .
       => Riem: A+B = t3 ; Ric: -2A-4B = t2 ; R: A/3 + B + C = t1."""
    t1, t2, t3 = R2, Ric2, Riem2
    # A+B = t3 ; A+2B = -t2/2
    B = (-t2/2) - t3          # from (A+2B)-(A+B)
    A = t3 - B
    C = t1 - (A/3 + B)
    return A, B, C            # per component, /360


print("=" * 74)
print("SC249-corrected Lichnerowicz a4 (E = -R/4, tr Omega^2 = -1/8|Riem|^2)")
print("=" * 74)
R2, Ric2, Riem2 = naive_triple(F(-1, 4), F(-1, 8))
print(f"naive triple (t1,t2,t3) over 360 = ({R2}, {Ric2}, {Riem2})")
print(f"   SC249 erratum states          = (5/4, -2, 2-15/4=-7/4)")
assert (R2, Ric2, Riem2) == (F(5, 4), F(-2), F(-7, 4)), "triple mismatch"
print("   MATCH\n")

A, B, C = to_anomaly_basis(R2, Ric2, Riem2)
print(f"anomaly basis (per component, /360):  C^2 -> {A},  E_4 -> {B},  R^2 -> {C}")
print(f"   R^2 coefficient = {C}  (SC249 (ii): gamma_anomaly = 0, no scalaron)")
assert C == 0, "R^2 anomaly coefficient should vanish"

# ---------- anchor 1: conformal scalar E = -R/6 gives R^2 -> 0 ----------
s_R2, s_Ric2, s_Riem2 = F(5) + 60*F(-1, 6) + 180*F(-1, 6)**2, F(-2), F(2)
print(f"\nanchor 1 (conformal scalar, E=-R/6): R^2 numerator = {s_R2}  (expect 0)")
assert s_R2 == 0

# ---------- anchor 2: Dirac trace-anomaly charges (x4 spinor comps) ----------
cC2_charge = -A * 4 / F(360)   # standard sign: trace anomaly c-charge = -(a4 C^2 coeff)
cE4_charge = B * 4 / F(360)
print(f"anchor 2 (Dirac charges, x4 comps): C^2 = {cC2_charge} = {float(cC2_charge):.5f}"
      f"  (expect 6/120 = {float(F(6,120)):.5f})")
print(f"                                    E_4 = {cE4_charge} = {float(cE4_charge):.5f}"
      f"  (expect 11/360 = {float(F(11,360)):.5f})")
assert abs(cC2_charge) == F(6, 120) and cE4_charge == F(11, 360)
print("   MATCH (magnitudes)\n")

# ---------- ghost mass ratio ----------
print("=" * 74)
print("Stelle-ghost mass ratio  m_ghost^2 = [a2 / (2 c_{C^2})] (f6/f5) Lambda^2")
print("=" * 74)
# proof (pre-SC249):
a2_old = F(1, 6)                 # scalar weight (WRONG on spinor bundle)
cC2_old = F(2, 360) + F(1, 384)  # identified c_C^2 with the |Riem|^2 coefficient (WRONG)
ratio_old = a2_old / (2 * cC2_old)
print(f"pre-SC249:  a2 = 1/6,  c_C^2 = 2/360+1/384 = {float(cC2_old):.5f} -> ratio = {float(ratio_old):.3f}")

# corrected:
a2_new = F(-1, 12)               # spinor a2 weight -R/12 per component
cC2_new = A / F(360)             # true C^2 (anomaly-basis) coefficient per component
ratio_new = a2_new / (2 * cC2_new)
print(f"corrected:  a2 = -1/12, c_C^2 = {A}/360 = {float(cC2_new):.5f} -> ratio = {ratio_new} = {float(ratio_new):.3f}")
print()
print(f"  Both a2 and c_C^2 are NEGATIVE, so the ratio is POSITIVE ({ratio_new}):")
print(f"  the massive spin-2 mode remains NON-TACHYONIC, but for the relative-sign")
print(f"  reason, not 'c_C^2 > 0' (the corrected C^2 coefficient is < 0).")
print(f"  Prefactor 10.2 -> {float(ratio_new):.3f}, so m_ghost/Lambda scales by "
      f"sqrt({float(ratio_new):.3f}/10.2) = {(float(ratio_new)/10.2)**0.5:.3f}.")
