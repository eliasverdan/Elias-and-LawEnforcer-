# s1_L0_L3.py - Test SEL S1, levels L0 and L3. Written 20 Nov 2026 before its first run.
# EXPECTED (stated before the first run):
#  E1  L0 (every isospin), c = -1, chiral (no irreducible together with its conjugate; no c = -1 irreducible is
#      self-conjugate), SU(4)^3 = 0: counts at total dimension 16, 32, 48 are 2, 16, 90 (DISPOSITIONS_NSA S4), nothing
#      at other dimensions <= 48; all irreducibles in them have SU(4) part 4 or 4b.
#  E2  L3 (m, n <= 2): counts at 16..160 step 16 are 2,2,2,2,6,42,18,18,20,30 (NSA s5_output); first non-family set at
#      dimension 80; the SU(4) representations in the dimension-80 rivals are 20 = [011]-type and 20'' = [300]-type.
#  E3  Lemma (4-only): with only (4,2,1),(4,1,2),(4b,2,1),(4b,1,2): every chiral anomaly-free multiset is k x 16 or
#      k x 16bar; checked by brute force to dimension 160 (proof by hand in the report).
#  E4  Hand bound: every c = -1 SU(4) irreducible other than 4, 4b has |A| >= 7 and dimension >= 20.
# Output: out_L0_L3.txt
import sys, itertools
from collections import Counter, defaultdict
from sel_lib import *

out = open(__file__.replace('s1_L0_L3.py', 'out_L0_L3.txt'), 'w')
def P(*a):
    print(*a, file=out); out.flush()

def irreps(maxdim, maxiso):
    L = []
    for l in su4_irreps(maxdim):
        if su4_quadrality(l) % 2 == 0:
            continue
        d = su4_dim(l)
        for m in range(1, maxiso + 1):
            for n in range(1, maxiso + 1):
                if (m + n) % 2 == 1 and d*m*n <= maxdim:
                    L.append((l, m, n))
    return L

def anomaly(irr):
    l, m, n = irr
    return su4_anomaly(l)*m*n

def enumerate_sets(irrs, maxdim):
    """all multisets of irrs with total dim <= maxdim, anomaly 0, never an irreducible with its conjugate."""
    irrs = sorted(irrs, key=lambda r: (ps_dim(r), r))
    idx = {r: i for i, r in enumerate(irrs)}
    dims = [ps_dim(r) for r in irrs]
    anos = [anomaly(r) for r in irrs]
    conj = [idx[ps_conj(r)] for r in irrs]
    res = defaultdict(list)
    N = len(irrs)
    # bound on anomaly reachable per unit dimension, for pruning
    maxrate = max(abs(a)/d for a, d in zip(anos, dims))
    def rec(i, dim, ano, cur, used):
        if abs(ano) > maxrate*(maxdim - dim) + 1e-9:
            return
        if i == N:
            if ano == 0 and dim > 0:
                res[dim].append(tuple(cur))
            return
        # k copies of irreducible i
        rec(i + 1, dim, ano, cur, used)
        if conj[i] in used:
            return
        k = 1
        while dim + k*dims[i] <= maxdim:
            cur.append((i, k)); used.add(i)
            rec(i + 1, dim + k*dims[i], ano + k*anos[i], cur, used)
            cur.pop(); used.discard(i)
            k += 1
    rec(0, 0, 0, [], set())
    return irrs, res

def show(irrs, s):
    return ' + '.join((f"{k} " if k > 1 else '') + ps_name(irrs[i]) for i, k in s)

S16 = Counter({((1, 0, 0), 2, 1): 1, ((0, 0, 1), 1, 2): 1})
S16b = Counter({((0, 0, 1), 2, 1): 1, ((1, 0, 0), 1, 2): 1})
def is_family(irrs, s):
    c = Counter({irrs[i]: k for i, k in s})
    for F in (S16, S16b):
        ks = set(c[r] for r in F)
        if set(c) == set(F) and len(ks) == 1:
            return True
    return False

P("== anomaly table (A(4) = 1), c = -1 SU(4) irreducibles of dimension <= 160 ==")
tab = sorted((su4_dim(l), l, su4_anomaly(l)) for l in su4_irreps(160) if su4_quadrality(l) % 2 == 1)
for d, l, a in tab:
    P(f"   {su4_name(l):>12}  dim {d:4d}  A = {a:6d}   dim mod 8 = {d % 8}  A - dim/4 mod 2 = {(a - d//4) % 2}")
P("controls: A(10)=", su4_anomaly((2, 0, 0)), " A(6)=", su4_anomaly((0, 1, 0)), " A(15)=", su4_anomaly((1, 0, 1)),
  " A(20)=", su4_anomaly((1, 1, 0)), su4_anomaly((0, 1, 1)), " A(20'')=", su4_anomaly((3, 0, 0)))
non4 = [(d, l, a) for d, l, a in tab if d > 4]
P("E4: min dim of c=-1 irreducible other than 4,4b:", min(d for d, l, a in non4), " min |A|:", min(abs(a) for d, l, a in non4),
  " (over dim <= 160)")

P("\n== L0: every isospin, total dimension <= 48 ==")
irrs, res = enumerate_sets(irreps(48, 12), 48)
P("candidate irreducibles:", len(irrs))
for d in sorted(res):
    fam = sum(is_family(irrs, s) for s in res[d])
    su4s = sorted(set(su4_name(irrs[i][0]) for s in res[d] for i, k in s))
    P(f"   dim {d:3d}: {len(res[d]):4d} sets, {fam} multiples of the 16 / 16bar; SU(4) parts: {su4s}")
P("dimension-32 sets:")
for s in res.get(32, []):
    P("     ", show(irrs, s))
P("dimension-48 sets (first 30):")
for s in res.get(48, [])[:30]:
    P("     ", show(irrs, s))
maxiso = max(max(irrs[i][1], irrs[i][2]) for d in res for s in res[d] for i, k in s)
P("largest isospin dimension appearing:", maxiso)
# sets at 32 and 48 with isospin dimension <= 3 (isospin <= 1): the first relaxation of L3
for d in (32, 48):
    low = [s for s in res.get(d, []) if all(max(irrs[i][1], irrs[i][2]) <= 3 for i, k in s) and not is_family(irrs, s)]
    P(f"   dim {d}: non-family sets with isospin dimension <= 3: {len(low)}")
    for s in low[:8]:
        P("       ", show(irrs, s))

P("\n== L3: isospin <= 1/2 (m, n <= 2), total dimension <= 160 ==")
irrs3, res3 = enumerate_sets(irreps(160, 2), 160)
P("candidate irreducibles:", len(irrs3))
first = None
for d in sorted(res3):
    fam = sum(is_family(irrs3, s) for s in res3[d])
    P(f"   dim {d:3d}: {len(res3[d]):4d} sets, {fam} multiples of the 16 / 16bar")
    if first is None and fam < len(res3[d]):
        first = d
P("first dimension with a non-family set:", first)
for d in (80, 96):
    P(f"non-family sets at dimension {d}:")
    for s in res3[d]:
        if not is_family(irrs3, s):
            P("     ", show(irrs3, s), "   A-parts:", [(su4_name(irrs3[i][0]), su4_anomaly(irrs3[i][0])) for i, k in s])

P("\n== Lemma check: only (4,2,1),(4,1,2),(4b,2,1),(4b,1,2); total dimension <= 160 ==")
four = [((1, 0, 0), 2, 1), ((1, 0, 0), 1, 2), ((0, 0, 1), 2, 1), ((0, 0, 1), 1, 2)]
irrs4, res4 = enumerate_sets(four, 160)
bad = [(d, show(irrs4, s)) for d in res4 for s in res4[d] if not is_family(irrs4, s)]
P("sets:", {d: len(res4[d]) for d in sorted(res4)})
P("non-family sets:", bad)
out.close()
