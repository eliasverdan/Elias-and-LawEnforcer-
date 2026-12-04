# Check NMIN, attack A1 (and the selection rules for A2): grade the 229 Pati-Salam-invariant real quartics of
# (Delta_R, Delta_L, Phi, Sigma) by EVERY family-universal abelian charge, and decide which anomaly-free discrete
# symmetries forbid the 38 X-charged ones, as a function of the family number N.
# Own code. Exact integer character arithmetic (power sums + Weyl alternating sum). Pure python, single thread.
#
# Family-universal phases:  psi_L -> e^{2 pi i alpha} psi_L ,  psi^c -> e^{2 pi i beta} psi^c .
# Yukawa/Majorana couplings (W1_PROTOCOL l.19-21: psi^c psi^c Delta_R, psi_L psi_L conj(Delta_L), psi_L conj(Phi) psi^c,
# and the same form with Sigma) fix the scalar charges as (A,B) = coefficient of (alpha, beta):
#   psi_L (1,0)  psi^c (0,1)  Delta_R (0,-2)  Delta_L (2,0)  Phi (1,1)  Sigma (1,1)
# X = A - B (fermion number), PQ = A (the record's PQ: R 0, L 2, P 1, S 1; gls_count.py l.4).
import itertools, sys
from collections import defaultdict
from fractions import Fraction
from math import gcd

def su4_w(c):
    s = sum(c)
    return tuple(4 * x - s for x in c)
E = [tuple(1 if i == j else 0 for i in range(4)) for j in range(4)]
def add(u, v): return tuple(a + b for a, b in zip(u, v))
def neg(u): return tuple(-a for a in u)
W10 = [su4_w(add(E[i], E[j])) for i in range(4) for j in range(i, 4)]
W15 = [su4_w(add(E[i], neg(E[j]))) for i in range(4) for j in range(4) if i != j] + [(0, 0, 0, 0)] * 3
W1 = [(0, 0, 0, 0)]
S1, S2, S3 = [0], [1, -1], [2, 0, -2]

# grading: net field numbers (nR - nR*, nL - nL*, nP - nP*, nS - nS*) and gross numbers (R+R*, L+L*, P+P*, S+S*)
def field(w4, wl, wr, slot):
    out = []
    for sgn in (1, -1):
        g = tuple(sgn if k == slot else 0 for k in range(4)) + tuple(1 if k == slot else 0 for k in range(4))
        for a in w4:
            for l in wl:
                for r in wr:
                    w = tuple(a) + (l, r)
                    out.append((tuple(sgn * x for x in w)) + g)
    return out
V = field(W10, S1, S3, 0) + field(W10, S3, S1, 1) + field(W1, S2, S2, 2) + field(W15, S2, S2, 3)
assert len(V) == 248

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
p1, p2, p3, p4 = char(V, 1), char(V, 2), char(V, 3), char(V, 4)
p11 = mul(p1, p1)
one = {tuple([0] * 14): 1}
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
    for v, b in B.items():
        idx[v[:6]].append((v[6:], b))
    for u, a in A.items():
        u6, ug = u[:6], u[6:]
        for s, sh in SH:
            need = tuple(x - y for x, y in zip(sh, u6))
            for vg, b in idx.get(need, ()):
                res[add(ug, vg)] += c * s * a * b
inv = {k: int(v) for k, v in res.items() if v != 0}
for k, v in res.items():
    assert v.denominator == 1 and v >= 0, (k, v)

CH = {0: (0, -2), 1: (2, 0), 2: (1, 1), 3: (1, 1)}   # (A,B) of Delta_R, Delta_L, Phi, Sigma
def AB(k):
    return (sum(k[i] * CH[i][0] for i in range(4)), sum(k[i] * CH[i][1] for i in range(4)))
names = 'RLPS'
def typ(k):
    net, gross = k[:4], k[4:]
    out = []
    for i in range(4):
        npos = (gross[i] + net[i]) // 2; nneg = (gross[i] - net[i]) // 2
        if npos: out.append(names[i] + ('^%d' % npos if npos > 1 else ''))
        if nneg: out.append(names[i] + '*' + ('^%d' % nneg if nneg > 1 else ''))
    return ' '.join(out)

tot = sum(inv.values())
byAB = defaultdict(int); rows = defaultdict(int)
for k, m in inv.items():
    a, b = AB(k)
    byAB[(a, b)] += m
    rows[(a - b, a, b, typ(k))] += m
nX0 = sum(m for (a, b), m in byAB.items() if a == b)
nX0PQ0 = byAB.get((0, 0), 0)
print('CONTROLS (record: 229 total, 191 X-neutral, 83 X- and PQ-neutral, 38 X-charged = 16+16+3+3)')
print('  total %d ; X-neutral (A=B) %d ; X- and PQ-neutral (A=B=0) %d ; X-charged %d' % (tot, nX0, nX0PQ0, tot - nX0))
byX = defaultdict(int)
for (a, b), m in byAB.items(): byX[a - b] += m
print('  by X = A-B :', dict(sorted(byX.items())))
print('  every invariant has A, B even and A-B = 0 mod 4 (centres of SU(2)_L, SU(2)_R, SU(4)):',
      all(a % 2 == 0 and b % 2 == 0 and (a - b) % 4 == 0 for (a, b) in byAB))
print()
print('ALL 229 BY (A,B):   (A,B) : number     [X = A-B, PQ = A]')
for (a, b), m in sorted(byAB.items(), key=lambda t: (abs(t[0][0] - t[0][1]), t[0])):
    print('   (%+d,%+d) : %3d    X = %+d  PQ = %+d' % (a, b, m, a - b, a))
print()
print('THE 38 X-CHARGED, BY FIELD TYPE (field with star = conjugate):  X  (A,B)  type  number')
ch38 = []
for (x, a, b, t), m in sorted(rows.items()):
    if x != 0:
        print('   X = %+d  (A,B) = (%+d,%+d)  %-14s %d' % (x, a, b, t, m))
        ch38.append(((a, b), t, m))
print('   total', sum(m for _, _, m in ch38))
print('   Phi enters none of the 38:', all('P' not in t for _, t, _ in ch38))
print()

# ---------------- anomalies of the general family-universal U(1)_(a,b) ----------------
print('ANOMALY COEFFICIENTS PER FAMILY of the U(1) with charges psi_L = a, psi^c = b (index 1 per fundamental;')
print('(4,2,1) = 2 quartets = 4 SU(2)_L doublets; (4bar,1,2) = 2 antiquartets = 4 SU(2)_R doublets):')
print('   SU(4)^2 : 2a + 2b ;  SU(2)_L^2 : 4a ;  SU(2)_R^2 : 4b ;  grav^2 : 8a + 8b ;  cubic : 8a^3 + 8b^3')
for nm, a, b in (('X  (1,-1)', 1, -1), ('PQ (1,0)', 1, 0), ('a=b (1,1)', 1, 1), ('R-number (0,1)', 0, 1)):
    print('   %-15s SU(4)^2 %+d  SU(2)_L^2 %+d  SU(2)_R^2 %+d  grav %+d  cubic %+d'
          % (nm, 2 * a + 2 * b, 4 * a, 4 * b, 8 * a + 8 * b, 8 * a ** 3 + 8 * b ** 3))
print()
print('An element (alpha,beta) of the torus multiplies the one-instanton vertex of SU(2)_L, SU(2)_R, SU(4) by')
print('exp(2 pi i 4N alpha), exp(2 pi i 4N beta), exp(2 pi i 2N(alpha+beta)). Necessary conditions for an anomaly-free')
print('element: all three equal 1. So alpha = j/4N, beta = k/4N with j+k even: the group G_N, of order 8N^2.')
print('An operator of charge (A,B) is neutral under ALL of G_N iff (jA+kB)/4N is an integer for all j+k even,')
print('i.e. iff A = 0 mod 2N and A+B = 0 mod 4N, i.e. iff (A,B) lies in the lattice generated by the instanton')
print('charges (4N,0), (0,4N), (2N,2N).  [brute-force check of this equivalence below]')
print()

def GN(N):
    return [(j, k) for j in range(4 * N) for k in range(4 * N) if (j + k) % 2 == 0]
def neutral_under(G, N, q):
    return all((j * q[0] + k * q[1]) % (4 * N) == 0 for j, k in G)
def in_lattice(N, q):
    return q[0] % (2 * N) == 0 and (q[0] + q[1]) % (4 * N) == 0
def instanton_combo(N, q):
    # (A,B) = nL (4N,0) + nR (0,4N) + n4 (2N,2N), smallest |nL|+|nR|+|n4|
    best = None
    for n4 in range(-4, 5):
        a, b = q[0] - 2 * N * n4, q[1] - 2 * N * n4
        if a % (4 * N) == 0 and b % (4 * N) == 0:
            c = (a // (4 * N), b // (4 * N), n4)
            if best is None or sum(map(abs, c)) < sum(map(abs, best)): best = c
    return best

print('CASE (a): EXACT PQ. Symmetry of gauge + Yukawa + Majorana + the 83 neutral quartics: the full torus (X and PQ).')
print('For each N: which of the 38 are neutral under every anomaly-free element (so NO anomaly-free discrete')
print('subgroup of the torus, with any admixture of PQ or of the gauge centres, forbids them).')
for N in range(1, 7):
    G = GN(N)
    assert len(G) == 8 * N * N
    for q, t, m in ch38:
        assert neutral_under(G, N, q) == in_lattice(N, q)
    for (a, b) in byAB:
        assert neutral_under(G, N, (a, b)) == in_lattice(N, (a, b))
    unprot = [(q, t, m) for q, t, m in ch38 if in_lattice(N, q)]
    n = sum(m for _, _, m in unprot)
    print('  N = %d : |G_N| = %3d ; of the 38, NOT forbiddable: %2d ; forbiddable: %2d' % (N, len(G), n, 38 - n))
    for q, t, m in unprot:
        nl, nr, n4 = instanton_combo(N, q)
        print('        (A,B) = (%+d,%+d) %-12s x%d   = %+d SU(2)_L + %+d SU(2)_R + %+d SU(4) instantons'
              % (q[0], q[1], t, m, nl, nr, n4))
    allneutral = sum(mm for (a, b), mm in byAB.items() if in_lattice(N, (a, b)))
    print('        (of all 229 quartics, %d are neutral under G_N; %d of the 108 PQ-charged X-neutral ones are)'
          % (allneutral, sum(mm for (a, b), mm in byAB.items() if a == b and a != 0 and in_lattice(N, (a, b)))))
print()

print('CASE (b): PQ BROKEN AS IN THE BENCHMARK. Point A uses couplings of type R R* P P, R R* P S, R R* S S (GLHE')
print('protocol l.23; controls output l.9-18), charge (A,B) = (2,2). The surviving elements obey 2(alpha+beta) integer.')
for N in range(1, 7):
    G = [(j, k) for (j, k) in GN(N) if (2 * (j + k)) % (4 * N) == 0]
    unprot = [(q, t, m) for q, t, m in ch38 if neutral_under(G, N, q)]
    n = sum(m for _, _, m in unprot)
    # which cyclic subgroups forbid all 38
    gens = []
    for g in G:
        if all((g[0] * q[0] + g[1] * q[1]) % (4 * N) != 0 for q, _, _ in ch38):
            gens.append(g)
    print('  N = %d : surviving anomaly-free group order %3d ; of the 38 not forbiddable: %2d ; elements g with <g>'
          ' forbidding all 38: %d' % (N, len(G), n, len(gens)))
print()

print('CYCLIC SUBGROUPS THAT FORBID ALL 38, case (a) (elements g = (j,k)/4N of G_N acting non-trivially on each of the 38),')
print('listed modulo the gauge centres c4 = (N,-N) [SU(4)], cL = (2N,0), cR = (0,2N):')
for N in range(1, 7):
    G = GN(N)
    cen = set()
    for x in range(4):
        for y in range(2):
            for z in range(2):
                cen.add(((x * N + 2 * N * y) % (4 * N), (-x * N + 2 * N * z) % (4 * N)))
    good = [g for g in G if all((g[0] * q[0] + g[1] * q[1]) % (4 * N) != 0 for q, _, _ in ch38)]
    classes = set()
    for g in good:
        classes.add(min(((g[0] + c[0]) % (4 * N), (g[1] + c[1]) % (4 * N)) for c in cen))
    def desc(g):
        j, k = g
        o = (4 * N) // gcd(gcd(j, k), 4 * N)
        isX = (j + k) % (4 * N) == 0
        return '(%d,%d)/%d order %d%s' % (j, k, 4 * N, o, ' [X-type]' if isX else '')
    # is X-type modulo centre?
    def xtype_mod_centre(g):
        return any(((g[0] + c[0]) + (g[1] + c[1])) % (4 * N) == 0 for c in cen)
    nx = sum(1 for g in classes if xtype_mod_centre(g))
    print('  N = %d : |centre| = %d ; good elements %3d ; classes mod centre %2d ; of these inside U(1)_X mod centre: %d'
          % (N, len(cen), len(good), len(classes), nx))
    if N <= 3:
        for g in sorted(classes):
            print('        ', desc(g), '' if xtype_mod_centre(g) else '  (uses PQ)')
print()
print('READING: N = 1: G_1 is contained in the gauge centres (order 8 = |centre|), nothing new exists.')
print('N = 2: the 6 quartics R^4, R^2 L^2, L^4 (+ c.c.) are neutral under every anomaly-free element of the torus.')
print('N >= 3: G_N forbids all 38.')
