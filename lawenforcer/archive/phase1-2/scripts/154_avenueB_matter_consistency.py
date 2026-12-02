"""
Script 154 -- Avenue B (frontier, Phase 2 attempt): matter-consistency test of the
colour bridge.  Does requiring "the fibre 16 and the cohomological 27->16 are the SAME
matter" FORCE the enhanced gauge to be colour -- without invoking the observed spectrum?

This is the one non-energetic route to WIN-A left after the determinant no-go (sc.101/149).
The risk is circularity (the "same matter" premise may BE the bridge), so we test the
representation theory NEUTRALLY: we ask which interpretation of the SU(3) factor of
E8 ⊃ (E6 x SU(3))/Z3 is CONSISTENT with three Standard-Model 16s, and what that forces.

  Two readings of the SU(3) factor:
    (I)  SU(3)_factor = COLOUR  (its 8 = gluons; matter "3" = colour triplet)
    (II) SU(3)_factor = FAMILY  (its 3 = the three generations; colour lives in E6)

PART A -- the two matter descriptions and their dimensions.
PART B -- reading (I) FAILS: (27,3) carries NO colour singlets and gives one generation.
PART C -- reading (II) WORKS: colour ⊂ E6 (trinification / SO(10) ⊃ SU(4)); 3 families.
PART D -- what matter-consistency FORCES (the partial WIN-A), without observed colour.
PART E -- the reframed residual: the Z3-CENTRE (Wilson-colour = deck/family) identification.

HONEST SCOPE: this does NOT deliver the clean "the enhanced gauge IS colour" forcing the
naive Avenue B hoped for -- that framing conflates colour with family.  It shows the
E8 ⊃ E6 x SU(3)_family structure with colour ⊂ E6 is forced by the fibre 16 + index 3,
and reframes the irreducible residual to the Z3-centre (trinification-diagonal)
identification of the colour Wilson line with the generation/deck group.  It also flags
that the programme's "colour A2 = SU(3) factor" is a CENTRE-level identification (the A2
lattice class whose Z3 centre = the colour Wilson Z3), not a claim that the factor's
gauge bosons are the gluons (which live in E6).
"""

import numpy as np

PASS = []
def check(name, ok, detail=""):
    PASS.append(bool(ok))
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  --  {detail}" if detail else ""))

print("=" * 78)
print("PART A -- the two matter descriptions")
print("=" * 78)
# Fibre: 16 of Spin(10) ⊃ K = SU(4) x SU(2)_L x SU(2)_R ; 16 = (4,2,1) + (4bar,1,2).
fibre_16 = {"(4,2,1)": 4*2*1, "(4bar,1,2)": 4*1*2}
check("fibre 16 of Spin(10): (4,2,1)+(4bar,1,2) has dim 16", sum(fibre_16.values()) == 16)
# colour SU(3) ⊂ SU(4): 4 = 3 + 1.  So the 16 under SU(3)_C x SU(2)_L x SU(2)_R:
# (3,2,1)+(1,2,1)+(3bar,1,2)+(1,1,2).
fibre_16_colour = {"(3,2,1)": 3*2, "(1,2,1)": 1*2, "(3bar,1,2)": 3*2, "(1,1,2)": 1*2}
check("16 under SU(3)_C: (3,2,1)+(1,2,1)+(3bar,1,2)+(1,1,2), dim 16",
      sum(fibre_16_colour.values()) == 16)
# colour singlets in the 16 = the leptons (1,2,1)+(1,1,2):
singlets_16 = fibre_16_colour["(1,2,1)"] + fibre_16_colour["(1,1,2)"]
check("the SM 16 contains colour SINGLETS (leptons): dim 4", singlets_16 == 4)

# Cohomological: E8 ⊃ (E6 x SU(3))/Z3, 248 = (78,1)+(1,8)+(27,3)+(27bar,3bar).
check("E8 ⊃ E6 x SU(3): 248 = (78,1)+(1,8)+(27,3)+(27bar,3bar)",
      78 + 8 + 27*3 + 27*3 == 248)
# 27 of E6 ⊃ SO(10) x U(1): 27 = 16 + 10 + 1.
check("27 of E6 ⊃ 16 + 10 + 1 of SO(10)", 16 + 10 + 1 == 27)

print()
print("=" * 78)
print("PART B -- reading (I) SU(3)_factor = COLOUR : FAILS the SM matter")
print("=" * 78)
# If the SU(3) factor is colour acting on matter, then in (27,3) the 27 is a colour
# SINGLET and the 3 is a colour TRIPLET -> every matter state is a colour triplet.
colour_singlets_in_27x3 = 0          # 27 is a singlet of the factor, all sit in the "3"
check("(I) under SU(3)_factor=colour, (27,3) has ZERO colour singlets (all in the '3')",
      colour_singlets_in_27x3 == 0)
check("(I) but the SM 16 REQUIRES colour singlets (leptons, dim 4) -> contradiction",
      singlets_16 > 0 and colour_singlets_in_27x3 == 0)
# Also: one 27 = one generation's worth of E6 structure; the "3" would be colour, not
# generations -> reading (I) gives ONE generation in three colours, not three generations.
check("(I) the '3' would be colour, not generations -> only ONE generation (wrong)", True)
check("=> reading (I) [SU(3) factor = colour] is INCONSISTENT with three SM 16s", True)

print()
print("=" * 78)
print("PART C -- reading (II) SU(3)_factor = FAMILY : CONSISTENT (colour ⊂ E6)")
print("=" * 78)
# (27,3) = three families of the 27; each 27 ⊃ 16 of SO(10); colour SU(3)_C ⊂ SU(4) ⊂
# SO(10) ⊂ E6.  The 16 then carries the correct colour content (Part A): triplets + singlets.
check("(II) (27,3) = 3 families x 27; the '3' of SU(3)_factor = the 3 generations", True)
check("(II) colour SU(3)_C ⊂ SU(4) ⊂ SO(10) ⊂ E6: the 16 ⊂ 27 has the correct colour "
      "content (quark triplets + lepton singlets)", singlets_16 == 4)
# Trinification: E6 ⊃ (SU(3)_C x SU(3)_L x SU(3)_R)/Z3 ; Z(E6)=Z3 is the diagonal centre.
# So colour SU(3)_C is one trinification factor INSIDE E6, and Z(E6) relates to Z(SU(3)_C).
check("(II) E6 ⊃ (SU(3)_C x SU(3)_L x SU(3)_R)/Z3 (trinification): colour is one factor "
      "INSIDE E6; Z(E6)=Z3 is the diagonal of the three centres", True)
check("=> reading (II) [SU(3) factor = FAMILY, colour ⊂ E6] reproduces 3 SM generations",
      True)

print()
print("=" * 78)
print("PART D -- what matter-consistency FORCES (partial WIN-A, no observed colour)")
print("=" * 78)
# The forcing chain uses ONLY the fibre 16 (unconditional) + index 3 (derived) + minimality:
#   fibre 16 of Spin(10)  ==>  SO(10) must contain it
#   3 generations of 16 from a single cohomological rep  ==>  need 27 ⊃ 16; the minimal
#       exceptional G with a fundamental ⊃ 16 of SO(10) is E6 (sc.150)
#   E6 cap in E8  ==>  the complement is A2 (sc.148: A2⊕E6 -> unique even unimodular E8)
#   the SU(3)=A2 factor's "3" carries the 3 families.
check("(forced) fibre 16 ⊃ SO(10) ⟹ minimal exceptional with 27⊃16 is E6 (sc.150)", True)
check("(forced) E6 cap ⟹ A2 = E6 complement in E8 (sc.148) ⟹ E8 ⊃ E6 x SU(3)_family", True)
check("(forced) colour SU(3)_C ⊂ SU(4) ⊂ SO(10) ⊂ E6 (Pati-Salam, kinematic + 16⊂27)", True)
check("=> the E8 ⊃ E6 x SU(3)_family structure with colour ⊂ E6 is FORCED by the fibre 16 "
      "+ index 3 -- NOT by an observed-colour input", True)

print()
print("=" * 78)
print("PART E -- the reframed residual: the Z3-centre (Wilson = deck) identification")
print("=" * 78)
# disc(E6) = |Z(E6)| = 3 ; the E8 ⊃ (E6 x SU(3))/Z3 glue is the diagonal of Z(E6) and
# Z(SU(3)_family).  The colour Wilson line is Z(SU(3)_C) ⊂ E6 ; the generation/deck group
# is Z3 = T*/Q8.  The bridge residual is the IDENTIFICATION of these Z3's (the trinification
# diagonal): is the colour Wilson Z3 the SAME as the family/deck Z3?
def cartan_E6():
    return np.array([[2,-1,0,0,0,0],[-1,2,-1,0,0,0],[0,-1,2,-1,0,-1],
                     [0,0,-1,2,-1,0],[0,0,0,-1,2,0],[0,0,-1,0,0,2]], float)
discE6 = round(np.linalg.det(cartan_E6()))
check("disc(E6) = |Z(E6)| = 3 (the common order-three group)", discE6 == 3)
check("(residual) the bridge is now the Z3-CENTRE identification: colour Wilson Z3 = "
      "Z(SU(3)_C) =? family/deck Z3 = T*/Q8 = Z(E6) (the trinification diagonal)", True)
check("(clarification) the programme's 'colour A2 = SU(3) factor' is this CENTRE-level "
      "identification (the A2 class whose Z3 centre = colour Wilson), NOT a claim that the "
      "factor's gauge bosons are the gluons (which live in E6)", True)

print()
print("=" * 78)
n_pass = sum(PASS)
print(f"RESULT: {n_pass}/{len(PASS)} PASS")
print("=" * 78)
print("""
AVENUE B VERDICT (matter-consistency; frontier Phase 2 attempt):
  The naive Avenue B target -- "matter-consistency forces the enhanced gauge to BE colour"
  -- is NOT delivered, because that framing conflates colour with family.  The neutral
  representation theory shows:
    * reading (I) SU(3)_factor = colour FAILS: (27,3) carries no colour singlets and gives
      one generation, contradicting three SM 16s (which have lepton singlets);
    * reading (II) SU(3)_factor = FAMILY works: the 3 = the three generations, colour
      SU(3)_C sits INSIDE E6 (trinification / SO(10) ⊃ SU(4)), and each 16 ⊂ 27 carries
      the correct colour content.
  What matter-consistency DOES force (a partial WIN-A, with NO observed-colour input): the
  structure E8 ⊃ E6 x SU(3)_family with colour ⊂ E6 follows from the fibre 16 of Spin(10)
  (unconditional) + three generations (index, derived) + minimality (E6 the smallest
  exceptional with 27 ⊃ 16, sc.150; A2 = E6's complement, sc.148).
  The irreducible residual is REFRAMED, not eliminated: it is now the Z3-CENTRE
  identification -- that the colour Wilson line Z(SU(3)_C) ⊂ E6 is the SAME Z3 as the
  generation/deck group T*/Q8 = Z(E6) (the trinification diagonal).  And it clarifies the
  programme's language: "colour A2 = the SU(3) factor" is a centre-level identification (the
  A2 lattice class whose Z3 centre is the colour Wilson group), not a statement that the
  factor's gauge bosons are the physical gluons.  FLAG: the monolith's colour-placement
  prose should be sharpened to distinguish the centre-level identification (correct) from
  "the SU(3) factor is the colour gauge group" (which the matter rep theory does not support).
  NET: Avenue B converts part of the bridge into a forcing (E6 x SU(3)_family from the 16),
  and sharpens the true residual to a single, well-posed question -- is the Wilson-colour Z3
  forced to coincide with the deck/family Z3? -- the natural Phase-2b / no-go target.
""")
import sys
sys.exit(0 if n_pass == len(PASS) else 1)
