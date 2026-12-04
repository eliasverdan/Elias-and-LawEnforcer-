# Main-session check: are there X-charged gauge-invariant scalar operators of dimension 5 (and 3) in the benchmark
# content R = Delta_R (10,1,3), L = Delta_L (10,3,1), P = Phi (1,2,2), S = Sigma (15,2,2)?  Graded by X only.
# Method as in fermion_number_fix c1_quartics.py (Weyl alternating sum), own code, exact rational arithmetic.
import itertools
from collections import defaultdict
from fractions import Fraction as Fr

def su4_w(c):
    s = sum(c); return tuple(4 * x - s for x in c)
E = [tuple(1 if i == j else 0 for i in range(4)) for j in range(4)]
add = lambda u, v: tuple(a + b for a, b in zip(u, v))
neg = lambda u: tuple(-a for a in u)
W10 = [su4_w(add(E[i], E[j])) for i in range(4) for j in range(i, 4)]
W15 = [su4_w(add(E[i], neg(E[j]))) for i in range(4) for j in range(4) if i != j] + [(0, 0, 0, 0)] * 3
W1 = [(0, 0, 0, 0)]
S1, S2, S3 = [0], [1, -1], [2, 0, -2]

def field(w4, wl, wr, X, both=True):
    out = []
    for a in w4:
        for l in wl:
            for r in wr:
                out.append(tuple(a) + (l, r, X))
                if both: out.append(neg(a) + (-l, -r, -X))
    return out

def content(names):
    V = []
    if 'R' in names: V += field(W10, S1, S3, 2)
    if 'L' in names: V += field(W10, S3, S1, 2)
    if 'P' in names: V += field(W1, S2, S2, 0)
    if 'S' in names: V += field(W15, S2, S2, 0)
    return V

def char(V, k=1):
    d = defaultdict(int)
    for w in V: d[tuple(k * x for x in w)] += 1
    return dict(d)

def mul(A, B):
    d = defaultdict(int)
    for u, a in A.items():
        for v, b in B.items():
            d[add(u, v)] += a * b
    return dict(d)

RHO4 = (3, 1, -1, -3)
def psign(p):
    s = 1
    for i in range(4):
        for j in range(i + 1, 4):
            if p[i] > p[j]: s = -s
    return s
SHIFTS = []
for p in itertools.permutations(range(4)):
    d4 = tuple(2 * (RHO4[i] - RHO4[p[i]]) for i in range(4))
    for sl, dl in ((1, 0), (-1, 2)):
        for sr, dr in ((1, 0), (-1, 2)):
            SHIFTS.append((psign(p) * sl * sr, d4 + (dl, dr)))

def invariants(terms):
    res = defaultdict(Fr)
    for c, A, B in terms:
        idx = defaultdict(list)
        for v, b in B.items(): idx[v[:6]].append((v[6], b))
        for u, a in A.items():
            for s, sh in SHIFTS:
                need = tuple(x - y for x, y in zip(sh, u[:6]))
                for X, b in idx.get(need, ()):
                    res[u[6] + X] += c * s * a * b
    out = {}
    for k, v in res.items():
        if v != 0:
            assert v.denominator == 1 and v > 0, (k, v)
            out[k] = int(v)
    return dict(sorted(out.items()))

def symk(V, k):
    p = {j: char(V, j) for j in range(1, k + 1)}
    one = {tuple([0] * 7): 1}
    p11 = mul(p[1], p[1])
    if k == 3:
        return [(Fr(1, 6), p11, p[1]), (Fr(3, 6), p[1], p[2]), (Fr(2, 6), p[3], one)]
    if k == 4:
        return [(Fr(1, 24), p11, p11), (Fr(6, 24), p11, p[2]), (Fr(3, 24), p[2], p[2]),
                (Fr(8, 24), p[1], p[3]), (Fr(6, 24), p[4], one)]
    if k == 5:
        p111 = mul(p11, p[1])
        return [(Fr(1, 120), p111, p11), (Fr(10, 120), p111, p[2]), (Fr(15, 120), mul(p[2], p[2]), p[1]),
                (Fr(20, 120), p11, p[3]), (Fr(20, 120), p[2], p[3]), (Fr(30, 120), p[1], p[4]),
                (Fr(24, 120), p[5], one)]

for names in (['R', 'L', 'P'], ['R', 'L', 'P', 'S']):
    V = content(names)
    print('content', ' '.join(names), ' real dimension', len(V))
    for k in (3, 4, 5):
        inv = invariants(symk(V, k))
        tot = sum(inv.values())
        print('   degree %d: total %d ; by X: %s ; X-charged: %d' % (k, tot, inv, tot - inv.get(0, 0)))
print('controls expected at degree 4: R L P 43 total / 37 neutral ; R L P S 229 total / 191 neutral ; degree 3: none')
