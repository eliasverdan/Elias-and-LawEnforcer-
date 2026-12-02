# C1: count Pati-Salam-invariant real quartics of the benchmark scalar content, graded by X (fermion number).
# Own code, exact integer character arithmetic (Weyl: mult of trivial rep = sum_w sgn(w) m(rho - w rho)).
# No record code is imported. Pure python, single thread.
import itertools, sys
from collections import defaultdict
from fractions import Fraction

# weight = (a1,a2,a3,a4 | l | r | X | grading...)   SU(4) part: 4*eps-coordinates minus trace (integers, sum 0)
def su4_w(counts):  # counts = number of boxes of each eps_i (may be negative)
    s = sum(counts)
    return tuple(4 * c - s for c in counts)

E = [tuple(1 if i == j else 0 for i in range(4)) for j in range(4)]
def add(u, v): return tuple(a + b for a, b in zip(u, v))
def neg(u): return tuple(-a for a in u)

W10 = [su4_w(add(E[i], E[j])) for i in range(4) for j in range(i, 4)]
W15 = [su4_w(add(E[i], neg(E[j]))) for i in range(4) for j in range(4) if i != j] + [(0, 0, 0, 0)] * 3
W1 = [(0, 0, 0, 0)]
S1, S2, S3 = [0], [1, -1], [2, 0, -2]   # SU(2) weights in units 2m

NG = 6  # grading slots: R, R*, L, L*, P, S
def field(w4list, wl, wr, X, slot, conj):
    out = []
    g = tuple(1 if k == slot else 0 for k in range(NG))
    for a in w4list:
        for l in wl:
            for r in wr:
                if conj:
                    out.append(neg(a) + (-l, -r, -X) + g)
                else:
                    out.append(tuple(a) + (l, r, X) + g)
    return out

def content(names):
    V = []
    if 'R' in names:
        V += field(W10, S1, S3, 2, 0, False) + field(W10, S1, S3, 2, 1, True)
    if 'L' in names:
        V += field(W10, S3, S1, 2, 2, False) + field(W10, S3, S1, 2, 3, True)
    if 'P' in names:   # complex (1,2,2): Phi and Phi^* are both (1,2,2), X = 0
        V += field(W1, S2, S2, 0, 4, False) + field(W1, S2, S2, 0, 4, True)
    if 'S' in names:   # complex (15,2,2), X = 0
        V += field(W15, S2, S2, 0, 5, False) + field(W15, S2, S2, 0, 5, True)
    return V

def char(V, k=1):
    d = defaultdict(int)
    for w in V:
        d[tuple(k * x for x in w)] += 1
    return d

def mul(A, B):
    d = defaultdict(int)
    for u, a in A.items():
        for v, b in B.items():
            d[add(u, v)] += a * b
    return d

def lin(terms):
    d = defaultdict(Fraction)
    for c, A in terms:
        for u, a in A.items():
            d[u] += Fraction(c) * a
    return d

def sym4(V):
    # returned as a list of (coefficient, A, B): the character is sum c * A * B, products left unexpanded
    p1, p2, p3, p4 = char(V, 1), char(V, 2), char(V, 3), char(V, 4)
    p1p1 = mul(p1, p1)
    one = {tuple([0] * len(V[0])): 1}
    return [(Fraction(1, 24), p1p1, p1p1), (Fraction(6, 24), p1p1, p2), (Fraction(3, 24), p2, p2),
            (Fraction(8, 24), p1, p3), (Fraction(6, 24), p4, one)]

def sym2(V):
    p1, p2 = char(V, 1), char(V, 2)
    one = {tuple([0] * len(V[0])): 1}
    return [(Fraction(1, 2), p1, p1), (Fraction(1, 2), p2, one)]

def sym3(V):
    p1, p2, p3 = char(V, 1), char(V, 2), char(V, 3)
    one = {tuple([0] * len(V[0])): 1}
    return [(Fraction(1, 6), mul(p1, p1), p1), (Fraction(3, 6), p1, p2), (Fraction(2, 6), p3, one)]

# Weyl group data: rho - w rho for SU(4) x SU(2) x SU(2)
RHO4 = (3, 1, -1, -3)  # 2*rho in eps coords; in our 4*eps units rho = 2*(3,1,-1,-3) = (6,2,-2,-6)
def perm_sign(p):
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
            SHIFTS.append((perm_sign(p) * sl * sr, d4 + (dl, dr)))

def invariants(terms):
    # multiplicity of the trivial representation, graded by (X, field numbers); products filtered, never expanded
    res = defaultdict(Fraction)
    for c, A, B in terms:
        idx = defaultdict(list)
        for v, b in B.items():
            idx[v[:6]].append((v[6:], b))
        for u, a in A.items():
            u6, ug = u[:6], u[6:]
            for s, sh in SHIFTS:
                need = tuple(x - y for x, y in zip(sh, u6))
                for vg, b in idx.get(need, ()):
                    res[add(ug, vg)] += c * s * a * b
    return {k: v for k, v in res.items() if v != 0}

names = ['R', 'R*', 'L', 'L*', 'P', 'S']
def mono(g):
    return ' '.join('%s^%d' % (names[i], g[i]) if g[i] > 1 else names[i] for i in range(NG) if g[i])

def report(tag, flds, fn=sym4, verbose=False):
    V = content(flds)
    inv = invariants(fn(V))
    for v in inv.values():
        assert v.denominator == 1 and v > 0, v
    byX = defaultdict(int)
    for k, v in inv.items():
        byX[k[0]] += int(v)
    tot = sum(byX.values())
    print('%-22s real dim %3d  total %3d  X-neutral %3d  X-charged %3d  by X: %s'
          % (tag, len(V), tot, byX.get(0, 0), tot - byX.get(0, 0), dict(sorted(byX.items()))))
    if verbose:
        for k in sorted(inv):
            if k[0] != 0:
                print('     X = %+d   %-18s  %d   (X mod 3 = %d)' % (k[0], mono(k[1:]), inv[k], k[0] % 3))
    return byX, inv

print('X assignment: psi_L (4,2,1) +1; psi^c (4bar,1,2) -1; Delta_R (10,1,3) +2; Delta_L (10,3,1) +2; Phi 0; Sigma 0')
print('centre check: exp(2 pi i X/4) vs SU(4) quadrality q (i^q on the field):')
for nm, X, q in (('psi_L', 1, 1), ('psi^c', -1, -1), ('Delta_R', 2, 2), ('Delta_L', 2, 2), ('Phi', 0, 0), ('Sigma', 0, 0)):
    print('   %-8s X = %+d  quadrality %+d  X - q mod 4 = %d' % (nm, X, q, (X - q) % 4))
print()
print('QUARTICS (Sym^4, invariants of SU(4) x SU(2)_L x SU(2)_R)')
report('R', ['R'])
report('R L', ['R', 'L'])
report('R L P (control 43/37)', ['R', 'L', 'P'], verbose=True)
report('S', ['S'])
report('P S', ['P', 'S'])
byX, inv = report('R L P S (control 229/191)', ['R', 'L', 'P', 'S'], verbose=True)
bad = [X for X in byX if X != 0 and X % 3 == 0]
print()
print('X-charged quartics with X divisible by 3:', bad if bad else 'NONE')
print('all quartic X values divisible by 4:', all(X % 4 == 0 for X in byX))
print()
print('LOWER DIMENSION (gauge-invariant, X-charged would matter too)')
report('quadratic, R L P S', ['R', 'L', 'P', 'S'], fn=sym2, verbose=True)
report('cubic, R L P S', ['R', 'L', 'P', 'S'], fn=sym3, verbose=True)
