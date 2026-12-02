# ref_a.py  (referee, Lead A).  Independent of the authors' code: pure weight/character arithmetic, integers only.
# EXPECTATIONS, written before the first run:
#  E1  P4 = SU(4)^3: V = (2;4,2,1)+(2;4bar,1,2); adjoint J=0: (15,1,1)+(1,3,1)+(1,1,3); J=1: 2(1,1,1)+(1,3,1)+(1,1,3).
#      cubic anomaly (4_a, 4_b, 4_c units) = (+4,+4,0).
#  E2  P5 = SU(8)xSU(2)LxSU(2)R, V=(8,2,1)+(8bar,1,2): V = (2,16); adjoint J=0: PS adjoint (21);
#      J=1: (1,1,1)+(15,1,1). SU(8) cubic anomaly 2-2 = 0. SU(2)_L doublets in V (as a G-rep): 8, even.
#  E3  SU(16) with 16+16bar, 8 = (4,2_L): second block is (4bar,2,1), not (4bar,1,2): fails.
#  E4  su(2) in so(10): the spinor 16 is all doublets only for vector partition [3,1^7].
#  E5  SU(n) irreps (n<=33) of dim 4, 8, 16, 32 that are not self-conjugate: only the defining ones of SU(4), SU(8), SU(16), SU(32)
#      and their conjugates.
#  E6  P1,P2,P3: (2,16); J=1 triplet counts 1, 2, 5.
from collections import Counter
from itertools import product
import sys

# ---------- su(4) irreps by semistandard tableaux ----------
def ssyt_weights(lam, n=4):
    lam = [x for x in lam if x > 0]
    cells = [(r, c) for r in range(len(lam)) for c in range(lam[r])]
    out = Counter()
    fill = {}
    def rec(i):
        if i == len(cells):
            cnt = [0]*n
            for v in fill.values():
                cnt[v] += 1
            out[tuple(cnt)] += 1
            return
        r, c = cells[i]
        lo = 0
        if c > 0: lo = max(lo, fill[(r, c-1)])
        if r > 0: lo = max(lo, fill[(r-1, c)] + 1)
        for v in range(lo, n):
            fill[(r, c)] = v
            rec(i+1)
        fill.pop((r, c), None)
    rec(0)
    return out

def dyn(w):
    return (w[0]-w[1], w[1]-w[2], w[2]-w[3])

def su4_irrep(a):
    lam = (a[0]+a[1]+a[2], a[1]+a[2], a[2])
    W = Counter()
    for w, m in ssyt_weights(lam).items():
        W[dyn(w)] += m
    return W

def su2_irrep(twoj):
    return Counter({m: 1 for m in range(-twoj, twoj+1, 2)})

def irrep(hw):
    g2, a, l2, r2 = hw
    W = Counter()
    for (g, mg), (c, mc), (l, ml), (r, mr) in product(su2_irrep(g2).items(), su4_irrep(a).items(),
                                                     su2_irrep(l2).items(), su2_irrep(r2).items()):
        W[(g, c, l, r)] += mg*mc*ml*mr
    return W

def height(w):
    g, a, l, r = w
    return 1000*g + 3*a[0] + 5*a[1] + 6*a[2] + 50*l + 51*r   # positive on every positive root

def decompose(W):
    W = Counter({k: v for k, v in W.items() if v})
    res = Counter()
    while W:
        hw = max(W, key=height)
        m = W[hw]
        assert m > 0 and hw[0] >= 0 and min(hw[1]) >= 0 and hw[2] >= 0 and hw[3] >= 0, ("not dominant", hw, m)
        for k, v in irrep(hw).items():
            W[k] -= m*v
            assert W[k] >= 0, ("negative multiplicity", hw, k)
            if W[k] == 0: del W[k]
        res[hw] += m
    return res

NAMES = {(0,0,0): '1', (1,0,0): '4', (0,0,1): '4b', (0,1,0): '6', (2,0,0): '10', (0,0,2): '10b', (1,0,1): '15',
         (0,2,0): "20'", (1,1,0): '20', (0,1,1): '20b'}
def show(res):
    items = sorted(res.items(), key=lambda kv: (kv[0][0], kv[0]))
    return ' + '.join(f"{m}x[J={hw[0]/2:g};({NAMES.get(hw[1], hw[1])},{hw[2]+1},{hw[3]+1})]" for hw, m in items)

# ---------- groups as lists of SU(n) factors with labelled defining states ----------
# state label: (g2, colour e-vector (4 ints), l2, r2)
def lab(g=0, c=None, l=0, r=0):
    e = [0, 0, 0, 0]
    if c is not None: e[c] = 1
    return (g, tuple(e), l, r)
def add(x, y, s=1):
    return (x[0]+s*y[0], tuple(a+s*b for a, b in zip(x[1], y[1])), x[2]+s*y[2], x[3]+s*y[3])
ZERO = lab()
def fin(x):
    return (x[0], dyn(x[1]), x[2], x[3])

def adjoint(factors):
    W = Counter()
    for st in factors:
        n = len(st)
        for i in range(n):
            for j in range(n):
                if i != j: W[fin(add(st[i], st[j], -1))] += 1
        W[fin(ZERO)] += n-1
    return W

def Vweights(factors, summands):
    W = Counter()
    for summ in summands:
        sts = [[(s if sgn > 0 else add(ZERO, s, -1)) for s in factors[f]] for f, sgn in summ]
        for combo in product(*sts):
            x = ZERO
            for s in combo: x = add(x, s)
            W[fin(x)] += 1
    return W

def cubic(factors, summands):
    out = []
    for f, st in enumerate(factors):
        if len(st) < 3: out.append(None); continue
        a = 0
        for summ in summands:
            d = 1; sg = 0
            for ff, sgn in summ:
                if ff == f: sg = sgn
                else: d *= len(factors[ff])
            a += sg*d
        out.append(a)
    return out

TARGET = Counter({(1, (1,0,0), 1, 0): 1, (1, (0,0,1), 0, 1): 1})
def run(name, factors, summands):
    V = decompose(Vweights(factors, summands))
    A = decompose(adjoint(factors))
    nJ0 = sum(m*((hw[2]+1)*(hw[3]+1)*sum(su4_irrep(hw[1]).values())) for hw, m in A.items() if hw[0] == 0)
    nJ1 = sum(m*((hw[2]+1)*(hw[3]+1)*sum(su4_irrep(hw[1]).values())) for hw, m in A.items() if hw[0] == 2)
    other = [hw for hw in A if hw[0] not in (0, 2)]
    print(name)
    print("   V       =", show(V), "| == (2,16):", V == TARGET)
    print("   adjoint =", show(A))
    print(f"   dim centraliser (J=0 states) {nJ0}; J=1 triplets {nJ1}; other J: {other}; cubic anomaly per factor {cubic(factors, summands)}")
    return V, A

G2 = [lab(g=1), lab(g=-1)]
L2 = [lab(l=1), lab(l=-1)]
R2 = [lab(r=1), lab(r=-1)]
C4 = [lab(c=i) for i in range(4)]
A4 = [add(x, y) for x in G2 for y in L2]          # 4 = (2_g, 2_L)
B4 = [add(x, y) for x in G2 for y in R2]          # 4 = (2_g, 2_R)
E8 = [add(x, y) for x in G2 for y in C4]          # 8 = (2_g, 4)

print("E1"); run("P4 SU(4)^3, V=(4,1,4)+(1,4,4b)", [A4, B4, C4], [[(0,1),(2,1)], [(1,1),(2,-1)]])
run("P4' with 4b on b", [A4, B4, C4], [[(0,1),(2,1)], [(1,-1),(2,-1)]])
run("P4'' (4,1,4)+(1,4,4)", [A4, B4, C4], [[(0,1),(2,1)], [(1,1),(2,1)]])
print("E2"); run("P5 SU(8)xSU(2)LxSU(2)R, V=(8,2,1)+(8b,1,2)", [E8, L2, R2], [[(0,1),(1,1)], [(0,-1),(2,1)]])
run("P5x  V=(8,2,1)+(8,1,2)", [E8, L2, R2], [[(0,1),(1,1)], [(0,1),(2,1)]])
print("E6"); run("P1 SU(2)xPS", [G2, L2, R2, C4], [[(0,1),(1,1),(3,1)], [(0,1),(2,1),(3,-1)]])
Ga, Gb = G2, G2
run("P2 SU(2)ga x SU(2)gb x PS (diag)", [Ga, Gb, L2, R2, C4], [[(0,1),(2,1),(4,1)], [(1,1),(3,1),(4,-1)]])
run("P3 SU(4)a x SU(2)gb x SU(2)R x SU(4)c", [A4, Gb, R2, C4], [[(0,1),(3,1)], [(1,1),(2,1),(3,-1)]])
print("E3")
F16 = [add(add(x, y), z) for x in G2 for y in C4 for z in L2]   # 16 = (2_g; 4, 2_L)
run("SU(16), V=16+16b", [F16], [[(0,1)], [(0,-1)]])
# SU(16) with a different identification for the second block is impossible: the labels of 16b are minus those of 16.

print("E4  su(2) in so(10): spinor content by vector partition")
def partitions(n, mx=None):
    mx = mx or n
    if n == 0: yield []; return
    for p in range(min(n, mx), 0, -1):
        for rest in partitions(n-p, p): yield [p]+rest
for P in partitions(10):
    if any(P.count(p) % 2 for p in set(P) if p % 2 == 0): continue      # orthogonal: even parts with even multiplicity
    w = []
    for p in P: w += [2*m - (p-1) for m in range(p)]                     # doubled T3 weights of the vector
    pos = sorted([x for x in w if x > 0]); zeros = w.count(0)
    c = pos + [0]*(zeros//2)
    assert len(c) == 5 and sorted(w) == sorted(c + [-x for x in c]), (P, w)
    S = Counter()
    for signs in product([1, -1], repeat=5):
        if signs.count(-1) % 2 == 0:
            S[sum(s*x for s, x in zip(signs, c))] += 1                    # 4 x T3
    alld = set(S) == {2, -2}
    if alld or P[0] <= 3: print("   ", P, "spinor 4*T3 multiset", dict(sorted(S.items())), "ALL DOUBLETS" if alld else "")

print("E5  SU(n) irreps of dimension 2,4,8,16,32, n = 2..33")
from fractions import Fraction
def weyl_dim(a):
    n = len(a)+1; d = Fraction(1)
    for i in range(n-1):
        for j in range(i, n-1):
            d *= Fraction(sum(a[i:j+1]) + (j-i+1), j-i+1)
    return d
for n in range(2, 34):
    found = []
    def rec(a, i):
        d = weyl_dim(a)
        if d > 32: return
        if d in (2, 4, 8, 16, 32): found.append((int(d), tuple(a)))
        for k in range(i, n-1):
            b = list(a); b[k] += 1
            rec(b, k)
    rec([0]*(n-1), 0)
    found = sorted(set(found))
    for d, a in found:
        sc = a == a[::-1]
        print(f"    SU({n}) dim {d} labels {a if n <= 8 else [i+1 for i, x in enumerate(a) if x]} {'self-conjugate' if sc else 'COMPLEX'}")
