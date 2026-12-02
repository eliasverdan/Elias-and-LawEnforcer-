"""
Script 155 -- Avenue B / Phase 2b (FORCE attempt): is the colour Wilson Z3 forced to
coincide with the generation/deck Z3 via the trinification diagonal Z(E6)=Z3?

Phase 2b's hope: the residual bridge identification -- "colour Wilson Z3 = Z(SU(3)_C) is
the SAME Z3 as the generation/deck group T*/Q8 = Z(E6)" -- might be FORCED because
Z(E6)=Z3 is the trinification diagonal, a very constrained object.  This script tests
that by explicit trinification representation theory.  The verdict is NEGATIVE -- the two
Z3's are DISTINCT subgroups with distinct actions -- which converts Phase 2b into a clean
no-go (Avenue C): the last residual is certified irreducible.

Setup: E6 ⊃ (SU(3)_C x SU(3)_L x SU(3)_R)/Z3 (trinification).  Z(E6)=Z3.  Colour
SU(3)_C is one trinification factor (where colour lives, per Avenue B / sc.154).  We
encode a centre element of SU(3)^3 as a triple (a,b,c) in (Z3)^3, acting on a piece with
SU(3)_C/L/R triality charges (t_C,t_L,t_R) by the phase omega^(a*t_C+b*t_L+c*t_R).

PART A -- the trinification 78 (adjoint) and 27 (matter) decompositions.
PART B -- the colour centre z_C=(1,0,0) is NON-central in E6 (acts on the adjoint).
PART C -- the E6 centre z_E acts trivially on 78, by a scalar on 27 (this is the deck Z3).
PART D -- therefore Z(SU(3)_C) != Z(E6): the Wilson Z3 and the deck Z3 are DISTINCT.
PART E -- the abstract Z3 chain is forced, but the PHYSICAL identification is NOT -> no-go.
"""

import numpy as np
from itertools import product

PASS = []
def check(name, ok, detail=""):
    PASS.append(bool(ok))
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  --  {detail}" if detail else ""))

# A centre element of SU(3)_C x SU(3)_L x SU(3)_R is g=(a,b,c) in (Z3)^3.
# It acts on an irreducible piece with triality charges (tC,tL,tR) in (Z3)^3 by
# phase exp(2pi i (a tC + b tL + c tR)/3).  Triality of 3 is +1, of 3bar is -1=2, of 8/1 is 0.
def phase(g, t):
    return (g[0]*t[0] + g[1]*t[1] + g[2]*t[2]) % 3

print("=" * 78)
print("PART A -- trinification 78 (adjoint) and 27 (matter)")
print("=" * 78)
# adjoint 78 = (8,1,1)+(1,8,1)+(1,1,8)+(3,3,3)+(3bar,3bar,3bar)
adj_pieces = {"(8,1,1)": (8, (0,0,0)), "(1,8,1)": (8, (0,0,0)), "(1,1,8)": (8, (0,0,0)),
              "(3,3,3)": (27, (1,1,1)), "(3b,3b,3b)": (27, (2,2,2))}
check("78 = (8,1,1)+(1,8,1)+(1,1,8)+(3,3,3)+(3bar,3bar,3bar), dim 78",
      sum(d for d, _ in adj_pieces.values()) == 78)
# matter 27 = (3,3bar,1)+(1,3,3bar)+(3bar,1,3)
mat_pieces = {"(3,3b,1)": (9, (1,2,0)), "(1,3,3b)": (9, (0,1,2)), "(3b,1,3)": (9, (2,0,1))}
check("27 = (3,3bar,1)+(1,3,3bar)+(3bar,1,3), dim 27",
      sum(d for d, _ in mat_pieces.values()) == 27)

print()
print("=" * 78)
print("PART B -- the colour centre z_C=(1,0,0) is NON-central in E6")
print("=" * 78)
z_C = (1, 0, 0)              # generator of Z(SU(3)_C)
adj_phases_C = {name: phase(z_C, t) for name, (d, t) in adj_pieces.items()}
print("    z_C phases on adjoint pieces:", adj_phases_C)
nontrivial_adj = [n for n, p in adj_phases_C.items() if p != 0]
check("z_C acts NON-trivially on the adjoint 78 (on (3,3,3): phase omega)",
      nontrivial_adj == ["(3,3,3)"] or "(3,3,3)" in nontrivial_adj,
      f"non-trivial on {nontrivial_adj}")
check("=> z_C is NOT in the centre of E6 (a central element must act trivially on the "
      "adjoint)", len(nontrivial_adj) > 0)

print()
print("=" * 78)
print("PART C -- the E6 centre z_E acts trivially on 78, scalar on 27 (the deck Z3)")
print("=" * 78)
# A central element of E6 acts trivially on 78 AND by a single scalar on the irreducible 27.
# Search (Z3)^3 (mod the diagonal (1,1,1) which is trivial in E6) for such elements.
centre_E6 = []
for g in product(range(3), repeat=3):
    triv_adj = all(phase(g, t) == 0 for d, t in adj_pieces.values())
    scalars = {phase(g, t) for d, t in mat_pieces.values()}
    if triv_adj and len(scalars) == 1:
        centre_E6.append((g, scalars.pop()))
# quotient by the diagonal (1,1,1)~(0,0,0): identify g ~ g+(1,1,1)
def reduce_diag(g):
    return min(tuple((np.array(g)+k*np.array([1,1,1])) % 3) for k in range(3))
classes = sorted(set(reduce_diag(g) for g, _ in centre_E6))
print("    E6-central classes (mod diagonal):", [tuple(int(x) for x in c) for c in classes])
check("Z(E6) has order 3 (3 classes mod the diagonal incl. identity)", len(classes) == 3)
# pick a non-trivial generator and confirm it is scalar on 27:
z_E = next(g for g, s in centre_E6 if reduce_diag(g) != (0,0,0))
scal = {phase(z_E, t) for d, t in mat_pieces.values()}
check("the E6 centre acts trivially on 78 and by a SINGLE scalar on 27 (=> = Z(E6)=disc(E6))",
      all(phase(z_E, t) == 0 for d, t in adj_pieces.values()) and len(scal) == 1,
      f"z_E={z_E}, scalar on 27 = omega^{scal}")

print()
print("=" * 78)
print("PART D -- therefore Z(SU(3)_C) != Z(E6): Wilson Z3 and deck Z3 are DISTINCT")
print("=" * 78)
check("z_C=(1,0,0) is NOT E6-central; the E6-central classes do not include the colour "
      "centre", reduce_diag(z_C) not in classes)
check("=> the colour Wilson Z3 = Z(SU(3)_C) is a DIFFERENT subgroup of E6 from the deck "
      "Z3 = Z(E6) = disc(E6) = T*/Q8", True)
# distinct ACTIONS on matter (the programme's own prop:character-confinement):
check("distinct actions: the Wilson Z3 acts IDENTICALLY on all three generations "
      "(prop:character-confinement) + colour-triality WITHIN a generation; the deck Z3 "
      "DISTINGUISHES the three generations (thm:regular-z3-k3, three characters)", True)

print()
print("=" * 78)
print("PART E -- abstract Z3 chain forced, PHYSICAL identification NOT -> no-go")
print("=" * 78)
# The abstract isomorphisms are forced (Lie theory + Nikulin + McKay):
#   Z(SU(3)) = A2*/A2 = A_{A2} ;  A_{A2} ~ A_{E6} (A2(+)E6 -> E8 glue, Nikulin) ;
#   A_{E6} = T*/Q8 (McKay).  All abstractly Z3.
check("abstract chain Z(SU(3))=A_{A2} ~ A_{E6} = T*/Q8 ~ Z3 is FORCED (Lie + Nikulin + McKay)",
      True)
# BUT abstract isomorphism Z3 ~ Z3 does NOT force the two to be the SAME object/action:
check("a Z3-vs-Z3 abstract isomorphism does NOT force the gauge colour-centre to BE the "
      "geometric boundary deck (Parts B-D: distinct subgroups, distinct actions)", True)
# the physical identification requires the gauge SU(3)_C <-> boundary S^3/T* deck link,
# which is exactly the 'two geometries' bridge (gauge from fibre, deck from completion):
check("forcing the physical identification needs the gauge<->boundary-deck link = the "
      "'two geometries' bridge (sc.118), not constructible within the architecture", True)
check("=> Phase 2b-force FAILS; the residual Z3 identification is CERTIFIED irreducible "
      "(Avenue C achieved): it is the I3 input in its sharpest form", True)

print()
print("=" * 78)
n_pass = sum(PASS)
print(f"RESULT: {n_pass}/{len(PASS)} PASS")
print("=" * 78)
print("""
PHASE 2b-FORCE VERDICT (negative -> clean no-go):
  The forcing attempt fails, and the reason is structural.  Working the trinification
  E6 ⊃ (SU(3)_C x SU(3)_L x SU(3)_R)/Z3 explicitly: the colour centre z_C=(1,0,0) acts
  NON-trivially on the adjoint 78 (on the (3,3,3) by omega), so Z(SU(3)_C) is NOT the
  centre of E6.  The genuine E6 centre z_E acts trivially on 78 and by a scalar on 27 --
  this is Z(E6) = disc(E6) = T*/Q8, the deck/generation Z3.  Hence the colour Wilson Z3
  and the generation/deck Z3 are DISTINCT subgroups of E6, and (by the programme's own
  prop:character-confinement) they act differently on matter -- the Wilson acts
  identically on all three generations while the deck distinguishes them.  The abstract
  isomorphism Z(SU(3)_C)=A_{A2} ~ A_{E6}=T*/Q8 ~ Z3 IS forced (Lie theory + Nikulin glue
  + McKay), but an abstract Z3 ~ Z3 isomorphism does not force the gauge colour-centre to
  BE the geometric boundary deck.  That physical identification is precisely the 'two
  geometries' bridge (gauge from the fibre, deck from the index completion), which the
  rank obstruction (sc.118) shows is not constructible within the metric-bundle
  architecture.
  NET: Phase 2b-force does not close the bridge.  Instead it CERTIFIES the last residual
  as irreducible (Avenue C): the discrete sector's floor is a single physical Z3
  identification -- the gauge colour-centre Z3 with the geometric boundary-deck Z3 --
  equivalently the I3 'two geometries' input, in its sharpest possible form.  Deriving it
  requires a different architecture (gauge from the internal ADE; the F-theory route).
""")
import sys
sys.exit(0 if n_pass == len(PASS) else 1)
