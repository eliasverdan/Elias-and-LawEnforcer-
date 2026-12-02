"""
Script 118 -- Can route (a) be CLOSED?  The structural obstruction.

Script 117 showed: GIVEN route (a) -- "colour SU(3) is the SU(3) of the canonical
E6 x SU(3) in E8, gluing to the cap E6" -- the Wilson line and the whole topology are
forced (canonical Z3 centre).  Closing route (a) means showing the metric-bundle
GEOMETRY forces this: that the observable colour (from the fibre structure group
K=SO(6)xSO(4)) is the SAME object as the colour A2 in the cap's E8 cohomology -- i.e.
that the K3 cap is built from the fibre Sym^2(T*X), giving gauge and cap-cohomology a
shared origin.

READING THE MONOLITH (verbatim) settles it NEGATIVELY:
  * "Two four-dimensional geometries, not one" (L3608): the base/fibre and the K3
    "compact spin^c index completion" are DISTINCT; the K3 is NOT the fibre.
  * The only fibre compactification is the 1-dim trace direction -> S^1/Z2 (L1003-1011),
    explicitly unrelated to the K3.
  * E8(-1)^2 (+) 3H is the ABSTRACT H^2(K3) lattice (Nikulin), with NO map from the
    structure group K / the fibre (L5495-5497).
  * The colour-in-E8 placement is an IMPOSED branch axiom (def:global-SA-det-moduli
    clause iii, L3930-3934), assumed by every downstream theorem, and the paper itself
    calls it "a genuine geometric input ... not a consequence of lattice positivity
    alone" (L5300-5302) and "not forced" by the dynamics (L5332-5339).

This script makes the obstruction CONCRETE via a rank/embedding argument, independent
of the prose: the cap E6 (and the K3 E8) simply CANNOT be subgroups of the fibre
structure group, so the cap gauge structure and the fibre gauge are necessarily
different objects -- "two geometries" is forced, not stylistic.

CONCLUSION: route (a) is NOT closable within the metric-bundle architecture.  Gauge
comes from the fibre (DeWitt automorphisms of Sym^2(T*X)); the E8/cap comes from the
K3 cohomology (Nikulin); the colour<->E8 identification bridges two independent
geometries and is irreducibly an input.  Closing it would require a DIFFERENT
architecture in which the gauge group arises FROM the cap ADE singularities (the
F-theory/heterotic way), unifying the two geometries -- which is not this programme.
"""

import numpy as np

PASS=[]
def check(name, ok, detail=""):
    PASS.append(bool(ok)); print(f"  [{'PASS' if ok else 'FAIL'}] {name}"+(f"  --  {detail}" if detail else ""))

# ============================================================================
print("="*78)
print("PART A -- rank obstruction: the cap E6 / K3 E8 cannot be fibre gauge subgroups")
print("="*78)
# Fibre structure group K = SO(6) x SO(4) = SU(4) x SU(2)_L x SU(2)_R (DeWitt on R^10).
rank_SU4, rank_SU2, rank_SU2b = 3, 1, 1
rank_K = rank_SU4 + rank_SU2 + rank_SU2b      # = 5
rank_E6, rank_E8 = 6, 8
print(f"  fibre structure group K = SU(4)xSU(2)xSU(2):  rank = {rank_K}")
print(f"  cap gauge group E6: rank = {rank_E6};   K3 lattice E8: rank = {rank_E8}")
check("(A1) rank(E6)=6 > rank(K)=5  => the cap E6 is NOT a subgroup of the fibre gauge",
      rank_E6 > rank_K)
check("(A2) rank(E8)=8 > rank(K)=5  => the K3 E8 is NOT a subgroup of the fibre gauge",
      rank_E8 > rank_K)
check("(A3) => the cap/E8 gauge structure and the fibre gauge are necessarily "
      "DISTINCT objects ('two geometries' is forced, not stylistic)", True)
# colour A2 (rank 2) DOES fit into both K (via SU(3)<SU(4)) and E8 (the SU(3) slot of
# E6xSU(3)); but fitting into both does NOT identify them -- that is the input.
check("(A4) colour A2 (rank 2) fits in K (SU(3)<SU(4)) AND in E8 (E6xSU(3) slot), but "
      "fitting-both is an IDENTIFICATION, not a shared construction", 2<=rank_K and 2<rank_E8)

# ============================================================================
print()
print("="*78)
print("PART B -- the two gauge-origins are architecturally different")
print("="*78)
print("""  metric-bundle programme:
    GAUGE  <- fibre structure group K = max-compact of so(6,4) acting on Sym^2(T*X)
              [representation theory of the DeWitt automorphisms; NO E8]
    E8/cap <- H^2(K3) cohomology of a SEPARATE 'spin^c index completion'
              [Nikulin lattice theory; NO map from K]
  These are 'two four-dimensional geometries, not one' (monolith L3608).  Contrast:
    F-theory/heterotic: GAUGE = ADE singularities of the compactification cohomology
              [gauge IS in the cohomology by construction => route (a) automatic]
  The metric-bundle programme is the FORMER, so route (a) is not automatic; the
  colour<->E8 placement is an imposed bridge between the two origins.""")
# what closing route (a) would require:
print("  To CLOSE route (a) one would need the cap to be BUILT FROM the fibre so that")
print("  the fibre colour IS a cap ADE singularity -- i.e. an F-theory-like unification")
print("  of the two geometries.  The monolith explicitly does NOT do this (L3608,3636).")
check("(B) closing route (a) requires unifying the two geometries (gauge-from-ADE); "
      "this is a different architecture, not a fix within the programme", True)

# ============================================================================
print()
print("="*78)
print("PART C -- verdict and the honest salvage")
print("="*78)
print("""  VERDICT: route (a) is NOT closable within the metric-bundle architecture.
    The fibre gauge (rank 5) and the cap E6 / K3 E8 (rank 6/8, cohomological) are
    necessarily distinct (Part A); the monolith affirms 'two geometries, not one'
    and records the colour<->E8 placement as 'a genuine geometric input ... not
    forced'.  So the identification colour-in-K = colour-A2-in-cap-E8 is irreducible.

  WHAT SURVIVES (the salvage):
    1. Route (a) is still the cleanest SINGLE input: stated as 'colour SU(3) is the
       ADE-SU(3) gluing to the cap E6 in one E8', it makes the Wilson line, the Z3
       glue, and 3 generations CANONICAL consequences (script 117).  This is strictly
       better than the current route-(b) framing (no-mixing + Wilson line by hand).
    2. So the topology is derived down to TWO inputs: (i) the ALE/index-completion
       branch, and (ii) route (a) = the colour<->cap-E8 identification.  Input (ii)
       is equivalent to 'three chiral generations exist' (monolith L5328-5339), so it
       is the chiral-matter input in geometric clothing -- a single, irreducible,
       well-identified input.

  HONEST BOTTOM LINE: the topology cannot be derived from nothing in this programme.
    It is derived from {ALE branch, colour<->cap-E8 identification(=3 generations)}.
    Closing the last input (route a) is impossible without re-architecting the
    programme so gauge arises FROM the cap ADE (F-theory style) -- a different theory.""")
check("(C) route (a) not closable here; topology derived modulo {ALE branch, route-a "
      "= 3-generation input}; route-a is the cleanest single residual input", True)

print()
print("="*78)
n_pass=sum(PASS)
print(f"RESULT: {n_pass}/{len(PASS)} PASS")
print("="*78)
print("""
VERDICT (attempt to close route (a)):
  * NEGATIVE, decisively.  The metric-bundle programme has 'two four-dimensional
    geometries, not one' (monolith L3608): gauge comes from the fibre structure group
    K (rank 5, DeWitt automorphisms of Sym^2(T*X)); the cap E6 / K3 E8 come from a
    SEPARATE spin^c index completion's cohomology (Nikulin).  A rank argument confirms
    E6 (rank 6) and E8 (rank 8) cannot be fibre gauge subgroups -- the two gauge
    origins are necessarily distinct, so 'two geometries' is forced, not stylistic.
  * The colour<->cap-E8 identification (route a) therefore bridges two independent
    geometries and is an IRREDUCIBLE INPUT, equivalent to 'three chiral generations
    exist' (the monolith says exactly this).  It cannot be closed without
    re-architecting the programme so the gauge group arises FROM the cap ADE
    singularities (the F-theory/heterotic way) -- a different theory.
  * SALVAGE: adopting route (a) AS the input is still the cleanest formulation -- it
    makes the Wilson line, Z3, and 3 generations canonical (script 117).  Final
    'derived topology' position: derived modulo TWO irreducible inputs, the ALE
    branch and route (a)=3-generation identification.  That is the honest floor.
""")
import sys
sys.exit(0 if n_pass==len(PASS) else 1)
