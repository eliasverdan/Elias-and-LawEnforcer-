# Scoping GP-F, route F4: which declared zeros of the gauge-loop benchmark can an anomaly-free discrete symmetry of the
# family-universal torus (X, PQ) enforce, as a function of the family number N, while ALLOWING the PQ-charged couplings
# that point A uses?  Logic of nmin/nmin_a1.py (same charge conventions), own code, exact integers, pure python.
#
# Phases psi_L -> e^{2 pi i alpha}, psi^c -> e^{2 pi i beta}. Charges (A,B) = coefficients of (alpha, beta):
#   psi_L (1,0)  psi^c (0,1)  Delta_R (0,-2)  Delta_L (2,0)  Phi (1,1)  Sigma (1,1).   X = A - B,  PQ = A.
# Anomaly-free elements (necessary conditions, one-instanton vertices of SU(2)_L, SU(2)_R, SU(4)):
#   alpha = j/4N, beta = k/4N, j + k even: the group G_N of order 8 N^2.
import itertools
from collections import defaultdict
from fractions import Fraction
from math import gcd

def su4_w(c):
    s = sum(c); return tuple(4 * x - s for x in c)
E = [tuple(1 if i == j else 0 for i in range(4)) for j in range(4)]
def add(u, v): return tuple(a + b for a, b in zip(u, v))
def neg(u): return tuple(-a for a in u)
W10 = [su4_w(add(E[i], E[j])) for i in range(4) for j in range(i, 4)]
W15 = [su4_w(add(E[i], neg(E[j]))) for i in range(4) for j in range(4) if i != j] + [(0, 0, 0, 0)] * 3
W1 = [(0, 0, 0, 0)]
S1, S2, S3 = [0], [1, -1], [2, 0, -2]
def field(w4, wl, wr, slot):
    out = []
    for sgn in (1, -1):
        g = tuple(sgn if k == slot else 0 for k in range(4)) + tuple(1 if k == slot else 0 for k in range(4))
        for a in w4:
            for l in wl:
                for r in wr:
                    out.append(tuple(sgn * x for x in (tuple(a) + (l, r))) + g)
    return out
V = field(W10, S1, S3, 0) + field(W10, S3, S1, 1) + field(W1, S2, S2, 2) + field(W15, S2, S2, 3)
assert len(V) == 248
def char(V, k=1):
    d = defaultdict(int)
    for w in V: d[tuple(k * x for x in w)] += 1
    return d
def mul(A, B):
    d = defaultdict(int)
    for u, a in A.items():
        for v, b in B.items(): d[add(u, v)] += a * b
    return d
p1, p2, p3, p4 = char(V, 1), char(V, 2), char(V, 3), char(V, 4)
p11 = mul(p1, p1); one = {tuple([0] * 14): 1}
terms = [(Fraction(1, 24), p11, p11), (Fraction(6, 24), p11, p2), (Fraction(3, 24), p2, p2),
         (Fraction(8, 24), p1, p3), (Fraction(6, 24), p4, one)]
RHO4 = (3, 1, -1, -3)
def psign(p):
    s = 1
    for i in range(4):
        for j in range(i + 1, 4):
            if p[i] > p[j]: s = -s
    return s
SH = []
for p in itertools.permutations(range(4)):
    d4 = tuple(2 * (RHO4[i] - RHO4[p[i]]) for i in range(4))
    for sl, dl in ((1, 0), (-1, 2)):
        for sr, dr in ((1, 0), (-1, 2)):
            SH.append((psign(p) * sl * sr, d4 + (dl, dr)))
res = defaultdict(Fraction)
for c, A, B in terms:
    idx = defaultdict(list)
    for v, b in B.items(): idx[v[:6]].append((v[6:], b))
    for u, a in A.items():
        u6, ug = u[:6], u[6:]
        for s, sh in SH:
            need = tuple(x - y for x, y in zip(sh, u6))
            for vg, b in idx.get(need, ()): res[add(ug, vg)] += c * s * a * b
inv = {k: int(v) for k, v in res.items() if v != 0}
CH = {0: (0, -2), 1: (2, 0), 2: (1, 1), 3: (1, 1)}
names = 'RLPS'
def AB(k): return (sum(k[i] * CH[i][0] for i in range(4)), sum(k[i] * CH[i][1] for i in range(4)))
def typ(k):
    net, gross = k[:4], k[4:]; out = []
    for i in range(4):
        npos = (gross[i] + net[i]) // 2; nneg = (gross[i] - net[i]) // 2
        if npos: out.append(names[i] + ('^%d' % npos if npos > 1 else ''))
        if nneg: out.append(names[i] + '*' + ('^%d' % nneg if nneg > 1 else ''))
    return ' '.join(out)
byAB = defaultdict(int); bytype = defaultdict(int)
for k, m in inv.items():
    byAB[AB(k)] += m; bytype[(AB(k), typ(k))] += m
tot = sum(inv.values())
nX0 = sum(m for (a, b), m in byAB.items() if a == b); n00 = byAB[(0, 0)]
print('CONTROLS (record: 229 total, 191 X-neutral, 83 X- and PQ-neutral, 38 X-charged, 108 PQ-charged X-neutral)')
print('  total %d ; X-neutral %d ; neutral %d ; X-charged %d ; PQ-charged X-neutral %d' % (tot, nX0, n00, tot - nX0, nX0 - n00))
print()
print('1. THE PQ-CHARGED, X-NEUTRAL QUARTICS BY CHARGE AND TYPE (+ charges; conjugates have the opposite charge)')
for ((a, b), t), m in sorted(bytype.items()):
    if a == b and a > 0: print('   (A,B) = (%+d,%+d)  %-12s %d' % (a, b, t, m))
print('   Point A uses b84 (R R* P P), b85, b86 (R R* P S), b93 (R R* S S) [record: GLHE_PROTOCOL T3]: all of charge (2,2).')
print('   (Types as the record writes them, R R~ P P etc.; here the same charge class appears as the monomials above.)')
n22 = byAB[(2, 2)]; n44 = byAB[(4, 4)]
print('   Charge classes of the 108: (2,2) x %d, (-2,-2) x %d, (4,4) x %d, (-4,-4) x %d.' % (n22, byAB[(-2, -2)], n44, byAB[(-4, -4)]))
print('   Zero at Lambda_b in the benchmark: the other %d of the (+-2,+-2) class and all %d of the (+-4,+-4) class.'
      % (n22 + byAB[(-2, -2)] - 4, n44 + byAB[(-4, -4)]))
print('   An abelian family-universal symmetry acts on a coupling only through (A,B). It cannot separate the four used')
print('   (2,2) couplings from the unused ones of the same charge, and (4,4) = 2 x (2,2): THEOREM (one line).')
print()

ch38 = sorted(set((ab) for (ab, t) in bytype if ab[0] != ab[1]))
def GN(N): return [(j, k) for j in range(4 * N) for k in range(4 * N) if (j + k) % 2 == 0]
def act(g, q, N): return (g[0] * q[0] + g[1] * q[1]) % (4 * N)
def count(G, N, cls):
    """number of quartics in charge classes cls that some element of G acts on non-trivially"""
    return sum(m for ab, m in byAB.items() if ab in cls and any(act(g, ab, N) for g in G))
PQc = {(2, 2), (-2, -2), (4, 4), (-4, -4)}
Xc = {ab for ab in byAB if ab[0] != ab[1]}
OTHER = {'Yukawa psi_L Phi psi^c (the Phi-tilde one)': (2, 2), 'Yukawa psi_L Sigma psi^c (the Sigma-tilde one)': (2, 2),
         'holomorphic bidoublet mass Phi Phi': (2, 2), 'mixed mass Phi Sigma: none (15 x 1 has no singlet)': None}
print('2. FOR EACH N: what the anomaly-free group can forbid')
print('   G_N = all anomaly-free elements; H_N = those that leave the charge (2,2) of point A\'s couplings invariant.')
print('   N | |G_N| | of 38 forbiddable by G_N | of 108 PQ-charged forbiddable by G_N | |H_N| | of 38 forbiddable by H_N |'
      ' of 108 forbiddable by H_N | elements of H_N acting on (4,4)')
for N in range(1, 7):
    G = GN(N); H = [g for g in G if act(g, (2, 2), N) == 0]
    print('   %d | %4d | %2d | %3d | %3d | %2d | %d | %d' % (
        N, len(G), count(G, N, Xc), count(G, N, PQc), len(H), count(H, N, Xc), count(H, N, PQc),
        sum(1 for g in H if act(g, (4, 4), N))))
print('   So: at EVERY N, a symmetry that allows point A\'s four couplings forbids none of the other 104 PQ-charged ones.')
print('   Those zeros cannot be selection rules of any family-universal abelian symmetry; they are boundary values.')
print()
print('3. WHICH OF THE 108 COULD BE FORBIDDEN AT ALL (if point A\'s couplings were given up), by class and N')
for N in range(1, 7):
    G = GN(N)
    f22 = any(act(g, (2, 2), N) for g in G); f44 = any(act(g, (4, 4), N) for g in G)
    both = [g for g in G if act(g, (2, 2), N) and act(g, (4, 4), N) and all(act(g, q, N) for q in Xc)]
    print('   N = %d : class (2,2) forbiddable: %-5s class (4,4) forbiddable: %-5s ; single elements forbidding all 38 and all 108: %d'
          % (N, f22, f44, len(both)))
print('   (N = 1: nothing. N = 2: the (4,4) class and the six X = +-8 quartics are beyond every anomaly-free element.)')
print()
print('4. OTHER DIMENSION <= 4 TERMS OF CHARGE (2,2) THAT THE STORED BENCHMARK SETS TO ZERO')
for nm, q in OTHER.items():
    print('   %-50s charge %s' % (nm, q))
print('   Same charge as point A\'s quartics, so the same statement: no symmetry allowing point A forbids them.')
print()
print('5. THE X-TYPE SUBGROUP AND PARITY')
print('   P (reflection with the left-right exchange) maps psi_L <-> conj(psi^c): (alpha, beta) -> (-beta, -alpha).')
for N in range(1, 7):
    G = GN(N)
    good = [g for g in G if all(act(g, q, N) for q in Xc) and act(g, (2, 2), N) == 0]
    cyc = set()
    for g in good:
        grp = frozenset(((m * g[0]) % (4 * N), (m * g[1]) % (4 * N)) for m in range(4 * N))
        cyc.add(grp)
    pinv = sum(1 for grp in cyc if all(((-k) % (4 * N), (-j) % (4 * N)) in grp for (j, k) in grp))
    print('   N = %d : elements forbidding all 38 and allowing (2,2): %3d ; cyclic groups they generate: %2d ; of these mapped to'
          ' themselves by P: %d' % (N, len(good), len(cyc), pinv))
print()
print('6. LITERAL K2 AND THE GLOBAL REMNANT (for route F1)')
print('   With the 38 zero, the anomaly-free remnant of U(1)_X is Z_4N; modulo the SU(4) centre Z_4 it is Z_N.')
for N in range(1, 7):
    # which X-charges does Z_4N forbid among 4, 8
    f4 = (4 % (4 * N)) != 0; f8 = (8 % (4 * N)) != 0
    print('   N = %d : exact global remnant beyond the gauge group: Z_%d ; it forbids X = +-4: %-5s X = +-8: %-5s'
          % (N, N, f4, f8))
print('   N = 1: no exact symmetry beyond the gauge group exists (so "the symmetry group is G_F" holds as it stands).')
print('   N = 2: an exact Z_2 exists; it protects 32 of the 38. N >= 3: an exact Z_N exists and protects all 38.')
