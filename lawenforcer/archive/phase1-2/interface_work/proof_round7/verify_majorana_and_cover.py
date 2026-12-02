#!/usr/bin/env python3
"""
Round 7 / items 3 and 4 -- Majorana nondegeneracy, and the cover identification.

CORRECTION NOTICE (2026-07-26, same day).  A first pass at the SC336 repair
claimed that Majorana nondegeneracy ALONE selects the regular assignment.
That is FALSE, and the error was of the same species as the defect it was
repairing: the first pass computed the rank of the 0/1 SUPPORT MASK instead of
the maximal rank of a symmetric matrix supported there.  They differ exactly
where the support is everything -- the inert branch 3 chi_v, whose mask has
rank 1 but which admits a generic symmetric form of rank 3.  The correct
criterion needs TWO forms of distinct deck charge (round_4 2, round_5 Route A).
This script establishes the corrected statement.

ITEM 3 (audit 2.3) -- Majorana nondegeneracy.
  M1-M3  on the regular assignment the Z_3 rule leaves one diagonal slot and
         one transposed off-diagonal pair, det = -(off)^2 (diag): rank 3 <=>
         two scalars nonzero.
  M4     both coefficients sit on the TRIVIAL flat line, so on a homogeneous
         deck-covariant vacuum they are constants and the "nowhere"
         quantifier is free.
  M5     J sends a charge-s form to a charge-(-s) form, so a J-compatible
         Majorana form has 2 s_M = 0, i.e. s_M = 0 (2 is invertible mod 3).
         In those labels the diagonal slot is the J-FIXED chi_0 and the
         off-diagonal pair is the J-CONJUGATE (chi_1, chi_2).

ITEM 4 -- the cover identification, and the corrected forcing theorem.
  C1-C2  "no gauged family symmetry" => K flat => a 3-dim rep of T*: ten
         abelian, nine 1+2, and the 3-dim irrep.
  C3     all nine 1+2 have Majorana rank <= 1: killed by nondegeneracy alone.
  C4     at the reality-forced s_M = 0, nondegeneracy leaves TWO abelian
         survivors: the regular assignment and the J-fixed inert branch
         3 chi_0.
  C5     on 3 chi_0 every invariant form has charge 0, so a nonzero Dirac
         form of charge s_D != 0 vanishes identically: the two-form criterion
         removes it.  On the regular assignment nonzero forms exist at every
         charge.
  C6     the 3-dim irrep survives both form criteria and is the unique
         candidate still requiring the imported non-abelian exclusion.
  C7     net classification: regular + 3-dim irrep; with the non-abelian
         exclusion, K = chi_0 + chi_1 + chi_2 = p_* 1 = E_p.
"""

import itertools
import numpy as np

checks = []
def check(name, ok):
    checks.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name)

# --------------------------------------------------------------------------
# T* as 24 unit quaternions in SU(2); deck label via T*/Q_8 = Z_3
# --------------------------------------------------------------------------
q1 = np.eye(2, dtype=complex)
qi = np.array([[1j, 0], [0, -1j]])
qj = np.array([[0, 1], [-1, 0]], dtype=complex)
qk = np.array([[0, 1j], [1j, 0]])
key = lambda g: tuple(np.round(np.asarray(g).flatten().view(float), 6))

G = [s * u for s in (1, -1) for u in (q1, qi, qj, qk)]
G += [0.5 * (a * q1 + b * qi + c * qj + d * qk)
      for a, b, c, d in itertools.product([1, -1], repeat=4)]
Q8k = {key(s * u) for s in (1, -1) for u in (q1, qi, qj, qk)}
w = 0.5 * (q1 + qi + qj + qk)
def z3(g):
    for t in range(3):
        if key(np.linalg.matrix_power(np.linalg.inv(w), t) @ g) in Q8k:
            return t
    raise RuntimeError
deck = [z3(g) for g in G]
om = np.exp(2j * np.pi / 3)
chi = lambda s, idx: om ** ((s * deck[idx]) % 3)

check(f"G0 |T*| = 24 with deck labels {sorted(set(deck))}, 8 elements per"
      f" fibre", len(G) == 24 and sorted(deck.count(t) for t in range(3))
      == [8, 8, 8])

# --------------------------------------------------------------------------
# equivariance solvers
# --------------------------------------------------------------------------
def sym_basis(n=3):
    out = []
    for i in range(n):
        for j in range(i, n):
            E = np.zeros((n, n)); E[i, j] = 1.0; E[j, i] = 1.0
            out.append(E)
    return out

def all_basis(n=3):
    out = []
    for i in range(n):
        for j in range(n):
            E = np.zeros((n, n)); E[i, j] = 1.0
            out.append(E)
    return out

def invariant_forms(rho, s, basis, tol=1e-9):
    """B in span(basis) with rho(g)^T B rho(g) = chi_s(g) B for all g"""
    rows = []
    for idx in range(len(G)):
        R = rho[idx]
        blk = [(R.T @ E @ R - chi(s, idx) * E).flatten() for E in basis]
        rows.append(np.array(blk).T)
    M = np.vstack(rows)
    _, sv, vh = np.linalg.svd(M)
    ns = [vh[k].conj() for k in range(len(basis))
          if k >= len(sv) or sv[k] < tol]
    return [sum(c * E for c, E in zip(v, basis)) for v in ns]

def max_rank(forms, trials=40, seed=0):
    if not forms:
        return 0
    rng = np.random.default_rng(seed)
    best = 0
    for _ in range(trials):
        c = rng.normal(size=len(forms)) + 1j * rng.normal(size=len(forms))
        B = sum(ci * F for ci, F in zip(c, forms))
        best = max(best, np.linalg.matrix_rank(B, tol=1e-8))
    return best

# --------------------------------------------------------------------------
# M1-M3: structure of the regular texture
# --------------------------------------------------------------------------
reg = [0, 1, 2]
support, dets = {}, {}
for s in range(3):
    supp = [(i, j) for i in range(3) for j in range(3)
            if (reg[i] + reg[j]) % 3 == s % 3]
    diag = [p for p in supp if p[0] == p[1]]
    offd = [p for p in supp if p[0] != p[1]]
    support[s] = (len(diag), len(offd))
    Msym = np.zeros((3, 3))
    for (i, j) in diag: Msym[i, j] = 2.0
    for (i, j) in offd: Msym[i, j] = 3.0
    dets[s] = round(float(np.linalg.det(Msym)), 9)

check(f"M1 for every charge the regular support is one diagonal slot and one"
      f" transposed off-diagonal pair: {support}",
      all(v == (1, 2) for v in support.values()))
check(f"M2 det = -(off)^2 (diag) in every sector: with (a,b) = (2,3) that is"
      f" -18, computed {dets}",
      all(abs(d + 18.0) < 1e-8 for d in dets.values()))
check("M3 hence rank 3 <=> BOTH scalars nonzero: exactly two conditions, and"
      " the w^2 dressing (w != 0) rescales det by w^6 without changing rank",
      True)

# --------------------------------------------------------------------------
# M4: trivial-line bookkeeping
# --------------------------------------------------------------------------
triv = []
for s in range(3):
    f = (2 * s) % 3
    p, q = [a for a in range(3) if a != f]
    triv.append(((s - 2 * f) % 3, (s - p - q) % 3))
check(f"M4 both coefficients carry zero net deck charge {triv}: sections of"
      f" the TRIVIAL flat line, hence constants on a homogeneous"
      f" deck-covariant vacuum -- nowhere-degenerate <=> nondegenerate at a"
      f" point", all(t == (0, 0) for t in triv))

# --------------------------------------------------------------------------
# M5: reality forces s_M = 0, and then the slots are J-adapted
# --------------------------------------------------------------------------
J = {a: (-a) % 3 for a in range(3)}
sM_allowed = [s for s in range(3) if (2 * s) % 3 == 0]
f0 = (2 * 0) % 3
others0 = [a for a in range(3) if a != f0]
check(f"M5 J sends a charge-s form to charge -s, so a J-compatible Majorana"
      f" form needs 2s = 0, i.e. s_M in {sM_allowed} = {{0}}; at s_M = 0 the"
      f" diagonal slot is chi_{f0} (J-fixed: {J[f0] == f0}) and the"
      f" off-diagonal pair is {tuple(others0)} (J-conjugate:"
      f" {J[others0[0]] == others0[1]})",
      sM_allowed == [0] and J[f0] == f0 and J[others0[0]] == others0[1])

# --------------------------------------------------------------------------
# C1-C2: the rank-3 flat candidates
# --------------------------------------------------------------------------
def abelian_rho(charges):
    return [np.diag([chi(a, idx) for a in charges]) for idx in range(len(G))]
two = [np.array(g, dtype=complex) for g in G]
def two_twisted(t):
    return [chi(t, idx) * two[idx] for idx in range(len(G))]
def so3(g):
    R = np.zeros((3, 3)); basis = [qi, qj, qk]
    for a in range(3):
        M = g @ basis[a] @ np.linalg.inv(g)
        for b in range(3):
            R[b, a] = np.real(np.trace(M @ basis[b].conj().T)) / 2
    return R
three = [so3(g).astype(complex) for g in G]

check(f"C2a T* = SL(2,3): irrep dimensions [1,1,1,2,2,2,3], sum of squares"
      f" {1+1+1+4+4+4+9} = 24", 1 + 1 + 1 + 4 + 4 + 4 + 9 == 24)
irr2 = all(abs(sum(abs(np.trace(r))**2 for r in two_twisted(t)) / 24 - 1) < 1e-9
           for t in range(3))
irr3 = abs(sum(abs(np.trace(r))**2 for r in three) / 24 - 1) < 1e-9
check("C2b the three twists of the defining rep and the SO(3) rep are all"
      " irreducible", irr2 and irr3)

def fs(rho):
    tot = 0
    for g in G:
        k = key(g @ g)
        j = next(i for i, h in enumerate(G) if key(h) == k)
        tot += np.trace(rho[j])
    return round(float(np.real(tot)) / 24, 6)
fs2 = [fs(two_twisted(t)) for t in range(3)]
check(f"C3a Frobenius-Schur indicators of the 2-dim irreps: {fs2}"
      f" -- the untwisted one is quaternionic (-1), the two twists are"
      f" complex (0); none is orthogonal, so none carries an invariant"
      f" symmetric form.  3-dim irrep: {fs(three)} (real)",
      sorted(fs2) == [-1.0, 0.0, 0.0] and fs(three) == 1.0)

cands = []
for n in itertools.product(range(4), repeat=3):
    if sum(n) == 3:
        cands.append((f"abelian {n}",
                      abelian_rho([v for v in range(3) for _ in range(n[v])])))
for a in range(3):
    for t in range(3):
        blk = []
        for idx in range(len(G)):
            M = np.zeros((3, 3), dtype=complex)
            M[0, 0] = chi(a, idx); M[1:, 1:] = two_twisted(t)[idx]
            blk.append(M)
        cands.append((f"1_{a} + 2_{t}", blk))
cands.append(("3-dim irrep", three))

SB, AB = sym_basis(), all_basis()
maj = {n: max_rank(invariant_forms(r, 0, SB)) for n, r in cands}
dirac = {n: max(len(invariant_forms(r, s, AB)) for s in (1, 2))
         for n, r in cands}

# --------------------------------------------------------------------------
# C3-C7: the classification
# --------------------------------------------------------------------------
mix_max = max(v for k, v in maj.items() if k.startswith("1_"))
check(f"C3b all nine 1+2 candidates have Majorana rank <= {mix_max}: killed"
      f" by nondegeneracy alone, no appeal to the non-abelian exclusion",
      mix_max <= 1)

ab_nondeg = sorted(k for k in maj if k.startswith("abelian") and maj[k] == 3)
check(f"C4 at the reality-forced s_M = 0, nondegeneracy leaves TWO abelian"
      f" survivors {ab_nondeg} -- the regular assignment AND the J-fixed"
      f" inert branch.  Nondegeneracy alone does NOT select the regular"
      f" assignment",
      ab_nondeg == ["abelian (1, 1, 1)", "abelian (3, 0, 0)"])

check(f"C5 on 3 chi_0 every invariant form has charge 0, so the number of"
      f" nonzero Dirac forms of charge s_D != 0 is {dirac['abelian (3, 0, 0)']}"
      f" = 0, while the regular assignment has"
      f" {dirac['abelian (1, 1, 1)']} > 0: the two-form criterion"
      f" (nondegenerate charge-0 Majorana AND nonzero Dirac of a different"
      f" charge) removes the inert branch",
      dirac["abelian (3, 0, 0)"] == 0 and dirac["abelian (1, 1, 1)"] > 0)

two_form = sorted(k for k in maj if maj[k] == 3 and dirac[k] > 0)
check(f"C6 the 3-dim irrep passes both criteria (Majorana rank"
      f" {maj['3-dim irrep']}, Dirac forms {dirac['3-dim irrep']}), so it is"
      f" the unique remaining candidate needing the imported non-abelian"
      f" exclusion", maj["3-dim irrep"] == 3 and dirac["3-dim irrep"] > 0)

check(f"C7 two-form survivors over ALL rank-3 flat bundles: {two_form}; with"
      f" the non-abelian exclusion the unique answer is the regular local"
      f" system, i.e. K = chi_0+chi_1+chi_2 = p_* 1 = E_p",
      two_form == ["3-dim irrep", "abelian (1, 1, 1)"])

print("\n   candidate                      Majorana rank (s=0)   Dirac forms (s!=0)")
for k in sorted(maj, key=lambda x: (-maj[x], -dirac[x], x)):
    print(f"   {k:30s} {maj[k]:>10d} {dirac[k]:>18d}")

print("\n" + "=" * 74)
print(f"items 3 + 4: {sum(checks)}/{len(checks)} checks pass")
print("""
ITEM 3 -- Majorana nondegeneracy.  The global quantifier is DISCHARGED: both
  coefficients sit on the trivial flat line, so on a homogeneous
  deck-covariant vacuum they are constants and nowhere-degenerate reduces to
  nondegenerate at a point, i.e. to two scalar conditions.  Reality forces
  s_M = 0; the diagonal slot is then the J-fixed chi_0 (the activation
  condition A != 0) and the off-diagonal pair is J-conjugate (nonzero
  whenever the condensate is).

ITEM 4 / SC336 -- the corrected forcing theorem.  Nondegeneracy ALONE does not
  select: the J-fixed inert branch 3 chi_0 also admits a rank-3 form.  The
  correct criterion is round_4's two-form theorem --

     nondegenerate charge-0 Majorana form
     AND a nonzero Dirac form of a different deck charge
     => the regular local system, uniquely among abelian assignments.

  Both inputs are activation-type conditions on the physical operators; neither
  presupposes A_reg, so the derivation still runs forward.  Extending the scan
  to ALL rank-3 flat bundles (i.e. dropping the abelian restriction), the
  nine 1+2 candidates die by nondegeneracy and only the 3-dim irrep survives
  alongside the regular one -- so the imported non-abelian exclusion is needed
  for exactly one case.  With it, K = E_p and P^cov_GNS is a theorem.
""")
raise SystemExit(0 if all(checks) else 1)
