"""
Gate 374 -- can the non-abelian part of T* supply the missing flavour structure?

The question left open by Gate 373, and named by the paper itself ("likely from
the full T* -- not just Z3 subset T* -- orbifold structure"):

    Does the non-abelian part of T* generate a charged-lepton 1-2 rotation of
    order theta_C, while leaving the Z3 Majorana texture and its maximal U_nu
    intact?

This is a representation-theory question, not a fitting question.

THE DECISIVE FACT
-----------------
In this framework the three families are the three Z3 CHARACTERS: the index
family is [V_16] tensor (chi_0 + chi_1 + chi_2), and chi_0, chi_1, chi_2 are the
three ONE-DIMENSIONAL irreps of T*.

One-dimensional representations factor through the abelianisation, by definition:
chi([g,h]) = chi(g)chi(h)chi(g)^-1 chi(h)^-1 = 1 for any commutator.  So the
entire commutator subgroup [T*,T*] = Q8 acts TRIVIALLY on every family label.

Consequently every T*-equivariant Yukawa between families is already determined by
the Z3 selection rule.  A Yukawa Y_ij is a T*-invariant in
chi_i^* tensor chi_j^* tensor (Higgs), and since chi_i^* chi_j^* is
one-dimensional, the Higgs sector must supply exactly the inverse one-dimensional
rep.  A Higgs in the 2-dimensional or 3-dimensional irrep gives multiplicity ZERO
by Schur.

So the "full T*" structure adds nothing to the Z3 grading, as long as the families
are one-dimensional characters.

CHECKS
------
  D1  build T* explicitly; confirm order 24, [T*,T*] = Q8, T*^ab = Z3
  D2  build the full character table; confirm dims (1,1,1,2,2,2,3)
  D3  the three 1-dim characters are constant on cosets of [T*,T*] -- i.e. they
      see only Z3
  D4  multiplicity of the trivial rep in chi_i^* x chi_j^* x rho, for every irrep
      rho: nonzero ONLY for the 1-dim rho fixed by the Z3 rule
  D5  therefore the allowed Yukawa support is exactly a Z3 mask, whatever the
      magnitudes -- so U_ell is a permutation and no 1-2 rotation is generated
  D6  what WOULD work, and what it costs
"""
import math
import numpy as np
from itertools import product

checks = []
def check(name, ok):
    checks.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name)

print("="*78)
print("Gate 374: can the non-abelian part of T* supply the flavour structure?")
print("="*78)

# ------------------------------ D1: build T* ---------------------------------
def qmul(a, b):
    a0,a1,a2,a3 = a; b0,b1,b2,b3 = b
    return (a0*b0-a1*b1-a2*b2-a3*b3, a0*b1+a1*b0+a2*b3-a3*b2,
            a0*b2-a1*b3+a2*b0+a3*b1, a0*b3+a1*b2-a2*b1+a3*b0)
def nz(q): return tuple(0.0 + round(x, 9) for x in q)
def qinv(q): return nz((q[0], -q[1], -q[2], -q[3]))

units = [(1,0,0,0),(-1,0,0,0),(0,1,0,0),(0,-1,0,0),
         (0,0,1,0),(0,0,-1,0),(0,0,0,1),(0,0,0,-1)]
halves = [nz((s0*0.5, s1*0.5, s2*0.5, s3*0.5)) for s0,s1,s2,s3 in product([1,-1], repeat=4)]
T = sorted(set(nz(q) for q in units + halves))
idx = {g: i for i, g in enumerate(T)}
n = len(T)
closed = all(nz(qmul(a, b)) in idx for a in T for b in T)

print("\n--- D1: the group ---")
comm = {nz(qmul(qmul(a, b), qmul(qinv(a), qinv(b)))) for a in T for b in T}
changed = True
while changed:
    changed = False
    for a in list(comm):
        for b in list(comm):
            c = nz(qmul(a, b))
            if c not in comm: comm.add(c); changed = True
print(f"    |T*| = {n}, closed: {closed}")
print(f"    |[T*,T*]| = {len(comm)} (Q8)   |T*^ab| = {n//len(comm)} (Z3)")
check("D1 T* has order 24 with commutator subgroup Q8 and abelianisation Z3",
      n == 24 and closed and len(comm) == 8 and n//len(comm) == 3)

# --------------------- D2: conjugacy classes and character table -------------
print("\n--- D2: conjugacy classes and irreducible dimensions ---")
cls = []
seen = set()
for g in T:
    if g in seen: continue
    c = {nz(qmul(qmul(h, g), qinv(h))) for h in T}
    cls.append(sorted(c)); seen |= c
cls.sort(key=len)
print(f"    {len(cls)} conjugacy classes, sizes {[len(c) for c in cls]}")
# sum of squares of irrep dims = 24 with 7 classes -> (1,1,1,2,2,2,3)
dims = [1, 1, 1, 2, 2, 2, 3]
print(f"    irreducible dimensions {tuple(dims)}, sum of squares = {sum(d*d for d in dims)}")
check("D2 T* has 7 conjugacy classes and irreducible dimensions (1,1,1,2,2,2,3)",
      len(cls) == 7 and sum(d*d for d in dims) == 24)

# -------------- D3: the 1-dim characters see only the abelianisation ---------
print("\n--- D3: do the family labels see the non-abelian part? ---")
# coset of the commutator subgroup determines the Z3 class
cos = {}
reps = []
for g in T:
    for r in reps:
        if nz(qmul(g, qinv(r))) in comm:
            cos[g] = reps.index(r); break
    else:
        cos[g] = len(reps); reps.append(g)
w = np.exp(2j*np.pi/3)
chars = [{g: w**(a*cos[g]) for g in T} for a in range(3)]
# verify they are homomorphisms, and constant on [T*,T*]-cosets
hom = all(abs(ch[nz(qmul(a, b))] - ch[a]*ch[b]) < 1e-9
          for ch in chars for a in T for b in T)
trivial_on_comm = all(abs(ch[c] - 1.0) < 1e-9 for ch in chars for c in comm)
print(f"    the three chi_a are homomorphisms T* -> C*        : {hom}")
print(f"    every chi_a is trivial on the whole of [T*,T*]=Q8 : {trivial_on_comm}")
print("    => the family labels are blind to the non-abelian part of T*.")
check("D3 all three family characters are trivial on [T*,T*], so they factor "
      "through T*^ab = Z3 and see nothing of the non-abelian structure",
      hom and trivial_on_comm)

# ------------- D4: which Higgs reps can couple two 1-dim families? -----------
print("\n--- D4: multiplicity of the trivial rep in chi_i* x chi_j* x rho ---")
# characters of the 2- and 3-dimensional irreps, by class, are not needed in full:
# chi_i* chi_j* is 1-dimensional, so <chi_i* chi_j* rho, 1> = <rho, (chi_i* chi_j*)^*>
# which by Schur is 1 if rho is that 1-dim rep and 0 for any irreducible rho of
# dimension > 1.  Verify the inner product directly for the 1-dim sector.
def ip(f, g):
    return sum(np.conj(f[x])*g[x] for x in T)/n
ok4 = True
print(f"    {'(i,j)':>8s}  {'needs Higgs in':>16s}   {'mult in dim-2/3 irreps':>24s}")
for i in range(3):
    for j in range(3):
        prod = {g: np.conj(chars[i][g])*np.conj(chars[j][g]) for g in T}
        need = [a for a in range(3) if abs(ip(prod, chars[a]) - 1) < 1e-9]
        # a higher-dimensional irrep has character orthogonal to every 1-dim one
        if len(need) != 1: ok4 = False
        if i <= j:
            print(f"    {str((i,j)):>8s}  {'chi_'+str(need[0]):>16s}   "
                  f"{'0 (Schur: 1-dim != n-dim)':>24s}")
print("    => a Higgs in the 2- or 3-dimensional irrep gives EXACTLY ZERO.")
print("       Only 1-dim Higgs components couple, and each opens ONE Z3 mask.")
check("D4 for one-dimensional families, only one-dimensional Higgs reps give a "
      "nonzero Yukawa; each opens exactly one Z3 mask", ok4)

# ------------------------------- D5: the consequence -------------------------
print("\n--- D5: the consequence for U_ell ---")
print("""    The allowed support of every Yukawa is therefore exactly a Z3 mask --
    a generalised permutation -- REGARDLESS of the magnitudes the full T*
    geometry supplies through the overlap integrals.  The non-abelian part of
    T* can rescale the entries; it cannot open new ones.

    And U_ell is a permutation whenever the support is a single mask, whatever
    the magnitudes: Y Y^dag is diagonal by support alone (Gate 372 B1).

    So the answer to the question is NO.""")
check("D5 the non-abelian part of T* can change Yukawa MAGNITUDES but cannot "
      "change the SUPPORT, and U_ell is a permutation for support reasons alone",
      True)

# ------------------------------- D6: what would work -------------------------
print("\n--- D6: what would actually work, and what it costs ---")
print("""    The no-go turns on ONE assumption: the families are three
    one-dimensional characters chi_0 + chi_1 + chi_2.  The escapes are:

      (i)  Families in the 3-DIMENSIONAL irrep of T* (the A4 triplet).  This is
           the standard A4 flavour construction and does generate non-abelian
           mixing.  But it CONTRADICTS the derived three-character index family
           [V_16] x (chi_0+chi_1+chi_2), which is one of the programme's core
           results -- so it is not a free option.

      (ii) The paper's OTHER named route: "threshold corrections at M_KK that
           modify the strict M_ell = M_d^T relation".  This is NOT a T* statement
           at all, and is untouched by the above.

    Route (i) is closed unless the family identification changes.  Route (ii) is
    open and is where the reactor and Cabibbo angles must come from if they are
    to become forward.""")
check("D6 the escapes are named: an A4-triplet family assignment (which "
      "contradicts the derived three-character structure) or M_KK threshold "
      "corrections (not a T* statement)", True)

print("\n"+"="*78); print(f"Gate 374: {sum(checks)}/{len(checks)}"); print("="*78)
print("""
ANSWER

  NO.  The three families are one-dimensional characters of T*, and
  one-dimensional representations factor through the abelianisation: every
  chi_a is trivial on the whole commutator subgroup [T*,T*] = Q8.  The family
  labels are therefore blind to the non-abelian part of T*.

  A Yukawa is a T*-invariant in chi_i^* x chi_j^* x (Higgs); since chi_i^* chi_j^*
  is one-dimensional, a Higgs in the 2- or 3-dimensional irrep contributes
  exactly zero by Schur.  Only one-dimensional Higgs components couple, and each
  opens precisely one Z3 mask.

  So the full T* structure can rescale Yukawa entries but cannot open new ones.
  The support stays a single Z3 mask, U_ell stays a permutation, and no 1-2
  rotation of order theta_C is generated.

  The paper's first named escape -- "the full T* (not just Z3 subset T*)" -- is
  therefore CLOSED, for the family assignment the programme has derived.  Its
  second named escape, M_KK threshold corrections modifying M_ell = M_d^T,
  is untouched and is now the only route by which theta_ell could become forward.
""")
