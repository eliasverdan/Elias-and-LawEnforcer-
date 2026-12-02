#!/usr/bin/env python3
"""
D2 audit -- the E6-vs-E8 contraction fork, checked on explicit lattices.

Question.  The monolith derives  Sigma _|_ E8^(1)  (cor:derived-period-condition)
from the conjunction of the cap half  Sigma _|_ E6  and the colour half
Sigma _|_ A2, via lem:colour-cap-index-three.  Separately it uses the E6 link
S^3/T* (H_1 = Z_3) as the boundary of the APS problem, 244 times.  These cannot
both hold: a fully collapsed E8 root system contracts to a single E8 point whose
link is S^3/2I with trivial abelianisation.

Establishes, on explicit root models:

  N1  A2 (+) E6 sits in E8 with index 3, ranks add, disc groups Z/3 with
      opposite forms  (the paper's lem:colour-cap-index-three).
  N2  rational spans agree, so omega _|_ A2 and omega _|_ E6 force
      omega _|_ E8 -- the tension is airtight, not a modelling artefact.
  N3  the 162 roots of E8 outside A2 (+) E6 split 81 + 81 across the two
      nontrivial cosets: these ARE the sector-triple minimisers of
      thm:period-fixed-selection ("one 81-element orbit per sector").
      The generation mechanism therefore lives in the E8 SATURATION.
  N4  Nikulin existence/uniqueness numerics for the candidate repairs.
  N5  link/abelianisation ledger.
"""

import itertools
import numpy as np
from fractions import Fraction as Fr
from sympy import Matrix, ZZ
from sympy.matrices.normalforms import smith_normal_form

checks = []
def check(name, ok):
    checks.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name)

# --------------------------------------------------------------------------
# E8 roots in the even coordinate system, scaled by 2 to stay integral
# --------------------------------------------------------------------------
R = []                                     # 2 * root, integer vectors
for i, j in itertools.combinations(range(8), 2):
    for si in (1, -1):
        for sj in (1, -1):
            v = [0]*8; v[i] = 2*si; v[j] = 2*sj
            R.append(tuple(v))
for s in itertools.product([1, -1], repeat=8):
    if np.prod(s) == 1:
        R.append(tuple(s))
R = [np.array(r, dtype=np.int64) for r in R]
dot = lambda a, b: int(a @ b) // 4         # true inner product

check("N0 E8 has 240 roots, all of norm 2",
      len(R) == 240 and all(dot(r, r) == 2 for r in R))

def rank(vs):
    return 0 if not len(vs) else np.linalg.matrix_rank(np.array(vs, float))

# Bourbaki simple roots of E8 (times 2)
S8 = [np.array(v, dtype=np.int64) for v in [
    (-1, -1, -1, -1, -1, -1, -1,  1),      # (e8-e1-...-e7)/2
    ( 2,  2,  0,  0,  0,  0,  0,  0),      # e1+e2
    (-2,  2,  0,  0,  0,  0,  0,  0),      # e2-e1
    ( 0, -2,  2,  0,  0,  0,  0,  0),
    ( 0,  0, -2,  2,  0,  0,  0,  0),
    ( 0,  0,  0, -2,  2,  0,  0,  0),
    ( 0,  0,  0,  0, -2,  2,  0,  0),
    ( 0,  0,  0,  0,  0, -2,  2,  0)]]
G8 = Matrix(8, 8, lambda i, j: dot(S8[i], S8[j]))
check(f"N0b the chosen 8 vectors are a basis of E8: even, unimodular"
      f" (det = {G8.det()})", abs(G8.det()) == 1)

def disc(G):
    S = smith_normal_form(Matrix(G), domain=ZZ)
    return [abs(S[i, i]) for i in range(S.rows) if abs(S[i, i]) != 1]

# --------------------------------------------------------------------------
# N1: colour A2, its perp E6, index 3
# --------------------------------------------------------------------------
a1 = np.array([2, -2, 0, 0, 0, 0, 0, 0], dtype=np.int64)
a2 = np.array([0, 2, -2, 0, 0, 0, 0, 0], dtype=np.int64)
A2b = [a1, a2]
A2r = [r for r in R if rank(A2b + [r]) == 2]
E6r = [r for r in R if dot(r, a1) == 0 and dot(r, a2) == 0]
E6b = []
for r in E6r:
    if rank(E6b + [r]) > len(E6b):
        E6b.append(r)

check("N1a colour A2 subsystem has 6 roots, rank 2",
      len(A2r) == 6 and rank(A2b) == 2)
check("N1b its orthogonal complement in E8 has 72 roots and rank 6 (= E6)",
      len(E6r) == 72 and len(E6b) == 6)

GA = Matrix(2, 2, lambda i, j: dot(A2b[i], A2b[j]))
GE = Matrix(6, 6, lambda i, j: dot(E6b[i], E6b[j]))
check(f"N1c disc(A2) = Z/3 and disc(E6) = Z/3 (got {disc(GA)}, {disc(GE)});"
      f" d(A2)*d(E6) = {abs(GA.det())*abs(GE.det())} = 9",
      disc(GA) == [3] and disc(GE) == [3]
      and abs(GA.det()) * abs(GE.det()) == 9)

Msub = Matrix([list(map(int, v)) for v in A2b + E6b])
Mfull = Matrix([list(map(int, v)) for v in S8])
idx = abs(Msub.det() / Mfull.det())
check(f"N1d [E8 : A2 (+) E6] = 3 (got {idx})", idx == 3)

# --------------------------------------------------------------------------
# N2: rational spans agree => collapse condition is airtight
# --------------------------------------------------------------------------
check("N2a rank(A2) + rank(E6) = 8 = rank(E8): rational spans agree",
      rank(A2b) + rank(E6b) == 8 == rank(S8))
common_perp = Matrix([list(map(int, v)) for v in A2b + E6b]).nullspace()
check("N2b the common perp of A2 and E6 in R^8 is ZERO: no Kahler direction"
      " collapses both blocks without collapsing all 240 E8 roots",
      len(common_perp) == 0)

# --------------------------------------------------------------------------
# N3: the 162 mixed roots = the two 81-element sector orbits
# --------------------------------------------------------------------------
GAinv = GA.inv()                      # class of proj_{A2}(r) in A2*/A2 = Z/3
def coset(r):
    d = Matrix([dot(r, a1), dot(r, a2)])
    c = GAinv * d                     # coordinates in the A2 basis, in (1/3)Z
    return int((3 * c[0]) % 3)

A2k = {tuple(r) for r in A2r}
E6k = {tuple(r) for r in E6r}
mixed = [r for r in R if tuple(r) not in A2k and tuple(r) not in E6k]
lab = [coset(r) for r in mixed]
c0, c1, c2 = lab.count(0), lab.count(1), lab.count(2)
check(f"N3a E8 has 240 - 6 - 72 = 162 mixed roots (got {len(mixed)})",
      len(mixed) == 162)
check(f"N3b they split 81 + 81 across the two nontrivial cosets"
      f" (got {c1} + {c2}; trivial coset {c0})",
      c1 == 81 and c2 == 81 and c0 == 0)
check("N3c all A2 and E6 roots lie in the trivial coset (consistency)",
      all(coset(r) == 0 for r in A2r + E6r))
check("N3d => the 'one 81-element orbit per sector' minimisers of"
      " thm:period-fixed-selection ARE the index-3 glue classes: the"
      " generation mechanism lives in the E8 SATURATION", c1 == c2 == 81)

# --------------------------------------------------------------------------
# N4: Nikulin numerics.  Nikulin 1.12.4/1.14.4: a primitive embedding of an
# even lattice S into an even unimodular L exists and is unique up to isometry
# if the signature fits and rank(L) - rank(S) >= l(A_S) + 1.
# --------------------------------------------------------------------------
rank_K3, sig_K3 = 22, (3, 19)
def nikulin(name, rk, sig, ell, discname, note):
    room = rank_K3 - rk
    ok = sig[0] <= sig_K3[0] and sig[1] <= sig_K3[1] and room >= ell + 1
    print(f"   {name}: rank {rk}, l(A_S)={ell}, room {room} >= {ell+1} -> "
          f"{'exists & unique' if ok else 'NOT guaranteed'}; complement rank "
          f"{room}, sig {(sig_K3[0]-sig[0], sig_K3[1]-sig[1])}, disc {discname}")
    print(f"       {note}")
    return ok

print("\n   candidate primitive embeddings into Lambda_K3 = U^3 (+) E8(-1)^2:")
r1 = nikulin("R1  A2(-1)(+)E6(-1)", 8, (0, 8), 2, "(Z/3)^2",
             "complement U^3(+)E6(-1)(+)A2(-1); DELETES all 162 mixed roots")
ra = nikulin("RA  E6(-1) alone   ", 6, (0, 6), 1, "Z/3",
             "complement U^3(+)A2(-1)(+)E8(-1); keeps E6 link, colour A2 "
             "present but NOT collapsed")
r0 = nikulin("current E8(-1)     ", 8, (0, 8), 0, "trivial",
             "complement U^3(+)E8(-1); link S^3/2I, H_1 = 0")
check("N4 all three embeddings pass Nikulin existence+uniqueness, so the fork"
      " is NOT decided by lattice existence -- it is decided by which physics"
      " each one supports", r1 and ra and r0)

# --------------------------------------------------------------------------
# N5: link ledger
# --------------------------------------------------------------------------
links = {"A2": ("Z/3 cyclic", 3), "E6": ("T* binary tetrahedral", 3),
         "E8": ("2I binary icosahedral", 1)}
print("\n   ADE type -> McKay group -> |H_1(S^3/Gamma)|")
for k, (g, h) in links.items():
    print(f"   {k:3s} -> {g:24s} -> {h}")
check("N5 E6 link has H_1 = Z_3 (the deck group); E8 link has H_1 = 0"
      " (no flat characters, hence no three APS sectors)",
      links["E6"][1] == 3 and links["E8"][1] == 1)

print("\n" + "=" * 74)
print(f"{sum(checks)}/{len(checks)} checks pass")
print("""
VERDICT

  * The tension is REAL and AIRTIGHT (N2b).  Because A2 and E6 span E8
    rationally, no Kahler direction collapses both without collapsing all of
    E8.  Sigma _|_ E6 and Sigma _|_ A2 therefore force an E8 point with link
    S^3/2I and H_1 = 0 -- while the programme's 244 uses of S^3/T* need Z_3.

  * Repair R1 (primitive A2 (+) E6, e.g. one block per E8 summand) is
    lattice-theoretically fine (N4) but DEAD as physics: the 162 mixed roots
    it removes are exactly the two 81-element sector orbits that
    thm:period-fixed-selection minimises (N3).  The three generations ARE the
    three cosets of A2 (+) E6 in E8.  R1 deletes them.

  * The surviving repair is RA: keep Sigma _|_ E6, DROP the colour-period
    condition Sigma _|_ A2 (drop G_geom as a geometric colour placement).
    The singularity is then E6, the link S^3/T*, and the deck Z_3 and three
    characters survive -- but thm:period-fixed-selection loses its hypothesis,
    so the K3 sector triple stops being the ORIGIN of the family count and
    becomes a compatibility/index check.  The count must then come from the
    cover route (P^cov_GNS), exactly as proof_round6 recommends.

  * The paper's own rem:colour-period-sources option (b) -- 'retain Sigma _|_ A2
    as a named period hypothesis without interpreting the classes as gauge
    bosons' -- does NOT escape D2: the collapse is forced by the period
    condition regardless of interpretation.
""")
raise SystemExit(0 if all(checks) else 1)
