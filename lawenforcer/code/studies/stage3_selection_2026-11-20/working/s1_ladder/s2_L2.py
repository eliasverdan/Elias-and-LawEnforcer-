# s2_L2.py - Test SEL S1, level L2 (representations of Spin(6,4) = real form of Spin(10,C), c = -1, restricted to K).
# Written 20 Nov 2026 before its first run.
# EXPECTED (stated before the first run):
#  F1  c = -1 in Spin(10) is the kernel of Spin(10) -> SO(10); the c = -1 irreducibles are those with Dynkin labels
#      a4 + a5 odd. Their dimensions in increasing order start 16, 144, 560, 672, 720, 1200, 1440, ...
#  F2  16 -> (4,2,1) + (4b,1,2) (with the label convention of sel_lib);
#      144 -> 16bar-type pair + (20,2,1)-type pair + a pair with one isospin triplet, six K-irreducibles.
#  F3  Every c = -1 irreducible is chiral under K (no K-irreducible self-conjugate, none with its conjugate), because
#      the volume element z in the centre of Spin(10) lies in K and acts as +i or -i on the whole irreducible.
#      z-class = (a4 - a5 + 2 a2... ) is computed here from the K content instead (quadrality + isospin test), not assumed.
#  F4  SU(4)^3 anomaly of every restriction is 0.
#  F5  A sum of irreducibles is chiral under K iff all summands have the same z-class; so the admissible L2 modules
#      of dimension < 144 are k x 16 or k x 16bar, and the first rivals are 144 and 144bar (alone) and 16 + 144 in
#      the same class (dimension 160). Checked for all multisets of total dimension <= 304.
#  F6  Lorentz content (natural variant): 16 -> (3/2,1/2) + (1/2,3/2) (DISPOSITIONS_CFO), all j1 + j2 integer.
#  F7  The smallest isospin on which ALL K-constituents of a c = -1 irreducible other than 16, 16bar stay <= 1/2: none
#      (every such irreducible contains an isospin >= 1).
# Output: out_L2.txt
from collections import Counter
import itertools
from sel_lib import *

out = open(__file__.replace('s2_L2.py', 'out_L2.txt'), 'w')
def P(*a):
    print(*a, file=out); out.flush()

MAXDIM = 3000
irr = []
B = 6
for lam in itertools.product(range(B), repeat=5):
    if (lam[3] + lam[4]) % 2 == 1:
        d = D5.dim(lam)
        if d <= MAXDIM:
            irr.append((d, lam))
irr.sort()
P("== c = -1 irreducibles of so(10), dimension <=", MAXDIM, "(labels a1..a5; conjugation swaps a4, a5) ==")
P("   dimensions:", [d for d, l in irr])
# guard: any label >= B would have larger dimension? check the smallest dimension with a label equal to B
guard = min(D5.dim(tuple(B if i == j else (1 if (i == 4 and j != 4 and j != 3) else 0) for i in range(5))) for j in range(5))
P("   (smallest c=-1-type dimension with a label =", B, "is at least", guard, ")")

def zclass(content):
    # z acts on (R,m,n) by a 4th root of unity fixed by (quadrality, m): quadrality q in {1,3}, m even or odd
    cl = set()
    for (l, m, n), k in content.items():
        cl.add((su4_quadrality(l), m % 2))
    return cl

data = {}
P("\n== branching to K = SU(4) x SU(2) x SU(2) ==")
for d, lam in irr:
    if d > 1500:
        continue
    c = branch_d5_ps(lam)
    assert sum(ps_dim(r)*k for r, k in c.items()) == d
    ano = sum(k*su4_anomaly(r[0])*r[1]*r[2] for r, k in c.items())
    allc = all(ps_c(r) == -1 and ps_allowed(r) for r in c)
    selfconj = [r for r in c if ps_conj(r) == r]
    withconj = [r for r in c if ps_conj(r) in c]
    maxiso = max(max(r[1], r[2]) for r in c)
    mult_gt1 = max(c.values())
    cls = zclass(c)
    lor = branch_d5_lorentz(lam)
    lorint = all((a + b) % 2 == 0 for a, b in lor)
    data[lam] = (d, c, cls)
    P(f"\n {d} {lam}: {len(c)} K-types ({sum(c.values())} with multiplicity), SU(4)^3 = {ano}, all c=-1: {allc}, "
      f"self-conjugate K-types: {len(selfconj)}, K-types with conjugate present: {len(withconj)}, "
      f"max isospin dimension: {maxiso}, max multiplicity: {mult_gt1}, z-class tags: {sorted(cls)}")
    if d <= 720:
        P("    K: " + ' + '.join((f"{k} " if k > 1 else '') + ps_name(r) for r, k in sorted(c.items(), key=lambda t: (ps_dim(t[0]), t[0]))))
    if d <= 144:
        P("    Lorentz (2j1,2j2): " + ' + '.join((f"{k} " if k > 1 else '') + str(r) for r, k in sorted(lor.items())),
          " ; all j1+j2 integer:", lorint)
    else:
        P("    Lorentz: all j1+j2 integer:", lorint, "; max 2j1:", max(a for a, b in lor), "; types:", len(lor))

P("\n== sums: all multisets of c = -1 irreducibles with total dimension <= 304 ==")
small = [(d, lam) for d, lam in irr if d <= 304]
P("irreducibles available:", small)
def chiral(content):
    return all(ps_conj(r) not in content for r in content)
res = {}
def rec(i, dim, cur):
    if i == len(small):
        if dim > 0:
            tot = Counter()
            for (d, lam), k in cur:
                for r, m in data[lam][1].items():
                    tot[r] += k*m
            classes = set()
            for (d, lam), k in cur:
                classes |= {frozenset(data[lam][2])}
            res.setdefault(dim, []).append((tuple(cur), chiral(tot), len(classes) == 1))
        return
    rec(i + 1, dim, cur)
    k = 1
    while dim + k*small[i][0] <= 304:
        rec(i + 1, dim + k*small[i][0], cur + [(small[i], k)])
        k += 1
rec(0, 0, [])
mismatch = 0
for dim in sorted(res):
    ch = [x for x in res[dim] if x[1]]
    mismatch += sum(1 for x in res[dim] if x[1] != x[2])
    P(f"   dim {dim:3d}: {len(res[dim]):3d} modules, {len(ch)} chiral under K:",
      ['+'.join(f"{k}x{d}{lam}" for (d, lam), k in cur) for cur, a, b in ch])
P("modules where 'chiral' differs from 'all summands in one z-class':", mismatch)

P("\n== does any L2 irreducible other than 16, 16bar satisfy isospin <= 1/2? ==")
P("   ", [(d, max(max(r[1], r[2]) for r in data[lam][1])) for d, lam in irr if lam in data])
P("== is the L3 rival (20,2,1)+(20b,1,2) [and its images] inside the 144? ==")
for d, lam in irr:
    if d == 144:
        c = data[lam][1]
        P("   ", lam, [ps_name(r) for r in c if su4_dim(r[0]) == 20])
out.close()
