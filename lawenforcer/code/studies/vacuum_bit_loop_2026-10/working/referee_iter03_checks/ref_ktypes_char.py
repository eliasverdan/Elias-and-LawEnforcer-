"""Referee check (iteration 3): twist counts of Pati-Salam K-types over the 16 Z3 sectors by CHARACTERS (Jacobi-Trudi
Schur polynomials at the sector holonomies), independent of the semistandard-tableau enumeration in s3b_*.py.

Twisted complex components of a K-type V in sector s (holonomy h of order 3):
  untwisted = dim V^h = (1/3) sum_{m=0..2} chi(h^m) = (dim + 2 Re chi(h))/3,   T(s) = (2/3)(dim - Re chi(h)).
SU(4): chi at diag(w^e1..w^e4) = Schur s_lambda, lambda = (a1+a2+a3, a2+a3, a3), by Jacobi-Trudi det[h_{l_i - i + j}].
SU(2) spin j at diag(w^f1, w^f2): sum over n1 + n2 = 2j of w^(n1 f1 + n2 f2).
Sector exponents as NGE (nge_common.SU4, SU2): A (0,0,0,0), B (1,1,1,0), C (0,0,1,2), D (1,1,2,2); I (0,0), w (1,2).
"""
import itertools
import cmath
import json
import os

W = cmath.exp(2j * cmath.pi / 3)
SU4 = {'A': (0, 0, 0, 0), 'B': (1, 1, 1, 0), 'C': (0, 0, 1, 2), 'D': (1, 1, 2, 2)}
SU2 = {'I': (0, 0), 'w': (1, 2)}
SECTORS = [(a, b, c) for a in 'ABCD' for b in 'Iw' for c in 'Iw']
BII = ('B', 'I', 'I')


def sname(s):
    return '%s-%s-%s' % s


def h_complete(k, xs):
    if k < 0:
        return 0
    # h_k by dynamic programming over variables
    dp = [1] + [0] * k
    for x in xs:
        for d in range(1, k + 1):
            dp[d] = dp[d] + x * dp[d - 1]
    return dp[k]


def det(M):
    n = len(M)
    if n == 1:
        return M[0][0]
    tot = 0
    for j in range(n):
        minor = [row[:j] + row[j + 1:] for row in M[1:]]
        tot += (-1) ** j * M[0][j] * det(minor)
    return tot


def schur(lam, xs):
    lam = [l for l in lam if l > 0]
    if not lam:
        return 1
    n = len(lam)
    M = [[h_complete(lam[i] - i + j, xs) for j in range(n)] for i in range(n)]
    return det(M)


def dim4(a1, a2, a3):
    return (a1 + 1) * (a2 + 1) * (a3 + 1) * (a1 + a2 + 2) * (a2 + a3 + 2) * (a1 + a2 + a3 + 3) // 12


def chi4(lab, X):
    a1, a2, a3 = lab
    xs = [W ** e for e in SU4[X]]
    return schur((a1 + a2 + a3, a2 + a3, a3), xs)


def chi2(twoj, Y):
    f1, f2 = SU2[Y]
    return sum(W ** (n1 * f1 + (twoj - n1) * f2) for n1 in range(twoj + 1))


def T(rep, s):
    lab, tl, tr = rep
    d = dim4(*lab) * (tl + 1) * (tr + 1)
    c = chi4(lab, s[0]) * chi2(tl, s[1]) * chi2(tr, s[2])
    v = 2 * (d - c.real) / 3
    r = round(v)
    assert abs(v - r) < 1e-6, (rep, s, v)
    return r


def dimrep(rep):
    lab, tl, tr = rep
    return dim4(*lab) * (tl + 1) * (tr + 1)


NAMES = {(1, 0, 0): '4', (0, 0, 1): '4b', (0, 1, 0): '6', (2, 0, 0): '10', (0, 0, 2): '10b', (1, 0, 1): '15',
         (1, 1, 0): '20', (0, 1, 1): '20b', (0, 2, 0): "20'", (3, 0, 0): '20"', (0, 0, 3): '20"b', (2, 0, 1): '36',
         (1, 0, 2): '36b', (1, 2, 0): '60', (0, 2, 1): '60b', (2, 1, 0): '45', (0, 1, 2): '45b', (1, 1, 1): '64',
         (0, 1, 3): '84p[0,1,3]', (3, 1, 0): '84p[3,1,0]', (2, 0, 2): '84'}


def rn(rep):
    lab, tl, tr = rep
    return f"({NAMES.get(lab, str(list(lab)))},{tl + 1},{tr + 1})"


out = {}
# ---- controls
print("dimension check of Jacobi-Trudi at the identity:",
      all(abs(schur((a1 + a2 + a3, a2 + a3, a3), [1, 1, 1, 1]) - dim4(a1, a2, a3)) < 1e-9
          for a1, a2, a3 in itertools.product(range(5), repeat=3)))
for lab, ref in {(0, 1, 0): (0, 6, 4, 2), (2, 0, 0): (0, 9, 6, 6), (0, 2, 0): (0, 12, 14, 10), (2, 0, 1): (0, 27, 24, 24),
                 (1, 2, 0): (0, 42, 40, 44), (1, 0, 0): (0, 3, 2, 4), (1, 0, 1): (0, 6, 10, 8)}.items():
    got = tuple(T((lab, 0, 0), (X, 'I', 'I')) for X in 'ABCD')
    print(f"   t(A..D) of {NAMES[lab]:4s}: {got}  (ITER_02/DN: {ref})  {'ok' if got == ref else 'MISMATCH'}")
r10b = ((0, 0, 2), 2, 0)
print("(10bar,3,1) per sector:", "  ".join(f"{sname(s)}:{T(r10b, s)}" for s in SECTORS))
r10 = ((2, 0, 0), 0, 2)
print("(10,1,3)    per sector:", "  ".join(f"{sname(s)}:{T(r10, s)}" for s in SECTORS))
r6 = ((0, 1, 0), 0, 0)
print("(6,1,1)     per sector:", "  ".join(f"{sname(s)}:{T(r6, s)}" for s in SECTORS))
xl = ((1, 0, 0), 1, 0)
print("X_L (4,2,1) per sector:", "  ".join(f"{sname(s)}:{T(xl, s)}" for s in SECTORS))


# ---- fermionic K-types: odd quadrality (a1 + a3 odd), odd 2jL + 2jR
def fermionic(amax, jmax):
    reps = []
    for lab in itertools.product(range(amax + 1), repeat=3):
        if sum(lab) > amax or (lab[0] + 2 * lab[1] + 3 * lab[2]) % 2 == 0:
            continue
        for tl in range(jmax + 1):
            for tr in range(jmax + 1):
                if (tl + tr) % 2 == 1:
                    reps.append((lab, tl, tr))
    return reps


reps = fermionic(4, 5)
print(f"\nfermionic K-types (a1+a2+a3 <= 4, 2j <= 5): {len(reps)}")
Tm = {r: {s: T(r, s) for s in SECTORS} for r in reps}
uniq = [r for r in reps if all(Tm[r][BII] > Tm[r][s] for s in SECTORS if s != BII)]
print(f"B-unique (B-I-I the strict unique twist maximum): {len(uniq)}")
for r in uniq:
    ru = max((s for s in SECTORS if s != BII), key=lambda s: Tm[r][s])
    print(f"   {rn(r):18s} dim {dimrep(r):5d}  T(B-I-I) {Tm[r][BII]:5d}  runner-up {sname(ru)} {Tm[r][ru]}  "
          f"T(A-w-I) {Tm[r][('A','w','I')]}  T(A-I-w) {Tm[r][('A','I','w')]}")
inb = [r for r in reps if Tm[r][BII] == max(Tm[r].values())]
print(f"B-I-I among the maxima: {len(inb)}")
dbl = [r for r in reps if r[1] == 1 or r[2] == 1]
ok = all(max(Tm[r][('A', 'w', 'I')], Tm[r][('A', 'I', 'w')]) == dimrep(r) for r in dbl)
print(f"every doublet-carrying fermionic K-type ({len(dbl)}) fully twisted in A-w-I or A-I-w: {ok}")
nod = [r for r in uniq if r[1] == 1 or r[2] == 1]
print("B-unique K-types with a doublet:", nod)
# larger range
big = fermionic(6, 9)
ub = [r for r in big if all(T(r, BII) > T(r, s) for s in SECTORS if s != BII)]
print(f"\nlarger range (a1+a2+a3 <= 6, 2j <= 9): {len(big)} fermionic K-types, {len(ub)} B-unique;"
      f" SU(4) labels among them: {sorted(set(r[0] for r in ub))}")
print("   spins (2jL+1, 2jR+1) among them:", sorted(set((r[1] + 1, r[2] + 1) for r in ub)))
# also bosonic B-unique (for context): even quadrality and even 2jL + 2jR
bos = []
for lab in itertools.product(range(5), repeat=3):
    if sum(lab) > 4 or (lab[0] + 2 * lab[1] + 3 * lab[2]) % 2 == 1:
        continue
    for tl in range(6):
        for tr in range(6):
            if (tl + tr) % 2 == 0:
                bos.append((lab, tl, tr))
ubos = [r for r in bos if all(T(r, BII) > T(r, s) for s in SECTORS if s != BII)]
print(f"bosonic K-types (same range): {len(bos)}, B-unique: {len(ubos)}; examples:",
      [rn(r) for r in ubos[:12]])

# ---- LR pairs of B-unique K-types: (r, jL, jR) with its parity image (conj r, jR, jL)
CONJ = {(2, 0, 1): (1, 0, 2), (1, 0, 2): (2, 0, 1), (0, 1, 3): (3, 1, 0), (3, 1, 0): (0, 1, 3)}
print("\nLR-parity pairs (r, jL, jR) + (rbar, jR, jL): twist maximum of the pair")
for r in uniq:
    p = (CONJ[r[0]], r[2], r[1])
    tot = {s: Tm[r][s] + T(p, s) for s in SECTORS}
    m = max(tot.values())
    print(f"   {rn(r)} + {rn(p)}: max {m} at {[sname(s) for s in SECTORS if tot[s] == m]}")

# ---- the natural H8 content (h8_candidates run 3, first q of each family tower, levels 0-2)
L36, L60, L20, L4 = (2, 0, 1), (1, 2, 0), (1, 1, 0), (1, 0, 0)
B36, B60, B20, B4 = (1, 0, 2), (0, 2, 1), (0, 1, 1), (0, 0, 1)
towerL = [(L4, 1, 0), (L20, 0, 1), (L20, 2, 1), (L36, 1, 0), (L36, 1, 2), (L60, 1, 0), (L36, 3, 0), (L60, 1, 2),
          (L60, 3, 2)]
towerR = [(B4, 0, 1), (B20, 1, 0), (B20, 1, 2), (B36, 0, 1), (B36, 2, 1), (B60, 0, 1), (B36, 0, 3), (B60, 2, 1),
          (B60, 2, 3)]
for nm, content in (("left tower", towerL), ("right tower", towerR), ("parity pair", towerL + towerR)):
    tot = {s: sum(T(r, s) for r in content) for s in SECTORS}
    order = sorted(SECTORS, key=lambda s: -tot[s])
    print(f"natural H8 content, {nm}: top " + ", ".join(f"{sname(s)} {tot[s]}" for s in order[:4])
          + f"; B-I-I {tot[BII]}")
print("level-2 rungs of the first q, twist maxima:")
for r in [(L36, 1, 0), (L36, 1, 2), (L60, 1, 0), (L36, 3, 0), (L60, 1, 2), (L60, 3, 2)]:
    tt = {s: T(r, s) for s in SECTORS}
    m = max(tt.values())
    print(f"   {rn(r):12s} max {m} at {[sname(s) for s in SECTORS if tt[s] == m]}; T(B-I-I) {tt[BII]}")

# ---- the Dirac-index K-types of the 16 (h8_dirac_run1_output.txt S2, with their signs)
I16 = [(+1, ((2, 0, 1), 5, 2)), (+1, ((1, 0, 2), 2, 5)), (+1, ((1, 0, 0), 7, 0)), (+1, ((0, 0, 1), 0, 7)),
       (+1, ((1, 2, 0), 5, 0)), (+1, ((0, 2, 1), 0, 5)), (+1, ((0, 0, 5), 0, 1)), (+1, ((0, 1, 3), 2, 3)),
       (+1, ((2, 0, 3), 0, 3)), (+1, ((3, 0, 2), 3, 0)), (+1, ((3, 1, 0), 3, 2)), (+1, ((5, 0, 0), 1, 0)),
       (-1, ((3, 0, 0), 4, 3)), (-1, ((0, 0, 3), 3, 4)), (-1, ((1, 1, 0), 6, 1)), (-1, ((0, 1, 1), 1, 6)),
       (-1, ((1, 0, 4), 1, 2)), (-1, ((1, 1, 2), 1, 4)), (-1, ((2, 1, 1), 4, 1)), (-1, ((4, 0, 1), 2, 1))]
print("\nDirac index of the 16 (H8 h8_dirac S2): 20 K-types")
for label, wts in (("unsigned (all 20, ITER_03's choice)", [1] * 20),
                   ("+ part only (12)", [1 if s > 0 else 0 for s, _ in I16]),
                   ("- part only (8)", [1 if s < 0 else 0 for s, _ in I16]),
                   ("signed index (+/-)", [s for s, _ in I16])):
    tot = {s: sum(w * T(r, s) for w, (_, r) in zip(wts, I16)) for s in SECTORS}
    order = sorted(SECTORS, key=lambda s: -tot[s])
    print(f"   {label:38s}: top " + ", ".join(f"{sname(s)} {tot[s]}" for s in order[:3])
          + f"; B-I-I {tot[BII]} (rank {order.index(BII) + 1})")
bu16 = [r for _, r in I16 if all(T(r, BII) > T(r, s) for s in SECTORS if s != BII)]
print("   B-unique among the 16's index K-types:", [rn(r) for r in bu16])

json.dump({rn(r): {sname(s): Tm[r][s] for s in SECTORS} for r in uniq},
          open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ref_bunique_counts.json'), 'w'), indent=1)
