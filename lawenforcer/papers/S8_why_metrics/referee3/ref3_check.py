"""Referee 3 checks for S8 subsection wn:sub:feynman. Paper conventions:
eta = diag(1,-1,-1,-1); covectors; k(.)xi = k(x)xi + xi(x)k; (i_k h)_nu = k^mu h_{mu nu};
G_lam(h,h') = tr(g^-1 h g^-1 h') + lam tr(g^-1 h) tr(g^-1 h'); k^a = k(x)a - a(x)k."""
import sympy as sp
import numpy as np

eta = sp.diag(1, -1, -1, -1)
ei = eta.inv()
res = []


def chk(name, ok):
    res.append(bool(ok))
    print(('PASS ' if ok else 'FAIL ') + name)


def sig(Bm):
    ev = np.linalg.eigvalsh(np.array(Bm.tolist(), dtype=float))
    return (int((ev > 0).sum()), int((ev < 0).sum()))


k = sp.Matrix(sp.symbols('k0:4'))            # covector components k_mu
ku = ei * k                                   # k^mu
k2 = (k.T * ei * k)[0]
pairs = [(i, j) for i in range(4) for j in range(i, 4)]


def vec(h):
    return sp.Matrix([h[i, j] for (i, j) in pairs])


def mat(v):
    h = sp.zeros(4, 4)
    for n, (i, j) in enumerate(pairs):
        h[i, j] = v[n]
        h[j, i] = v[n]
    return h


basis = [mat([1 if n == m else 0 for n in range(10)]) for m in range(10)]


def tr(h):
    return (ei * h).trace()


def odot(a, b):
    return a * b.T + b * a.T


def PidD(h):
    v = h * ku - sp.Rational(1, 2) * tr(h) * k       # i_k h - (1/2) tr h k
    return odot(k, v)


def opmat(f):
    return sp.Matrix.hstack(*[vec(f(b)) for b in basis])


def Gmat(lam):
    return sp.Matrix(10, 10, lambda a, b: (ei * basis[a] * ei * basis[b]).trace() + lam * tr(basis[a]) * tr(basis[b]))


Z10 = sp.zeros(10, 10)
P = opmat(PidD)
chk('dD: Pi^2 = <k,k> Pi (paper normalisation)', (P * P - k2 * P).applyfunc(sp.expand) == Z10)
lam = sp.symbols('lam')
A = Gmat(lam) * P
asym = (A - A.T).applyfunc(sp.expand)
cs = set()
for e in asym:
    if e != 0:
        cs |= set(sp.Poly(e, *k).coeffs())
sol = sp.solve(list(cs), lam, dict=True)
chk('dD: G_lam Pi symmetric iff lam = -1/2  (solution %s)' % sol, sol == [{lam: sp.Rational(-1, 2)}])
a_, b_ = sp.symbols('a b')
Gab = sp.Matrix(10, 10, lambda a, b: a_ * (ei * basis[a] * ei * basis[b]).trace() + b_ * tr(basis[a]) * tr(basis[b]))
A2 = Gab * P
as2 = (A2 - A2.T).applyfunc(sp.expand)
cs = set()
for e in as2:
    if e != 0:
        cs |= set(sp.Poly(e, *k).coeffs())
sol2 = sp.solve(list(cs), [a_, b_], dict=True)
chk('dD: invariant form a tr(hh) + b tr tr: B Pi symmetric iff b = -a/2  (%s)' % sol2, len(sol2) == 1 and sp.simplify((a_ + 2 * b_).subs(sol2[0])) == 0)
Ph = P / 2
chk('control: (1/2) Pi_dD is NOT a Feynman structure', (Ph * Ph - k2 * Ph).applyfunc(sp.expand) != Z10)
Pt = opmat(lambda h: odot(k, h * ku - tr(h) * k))
chk('control: trace coefficient 1 instead of 1/2 fails Pi^2 = k^2 Pi', (Pt * Pt - k2 * Pt).applyfunc(sp.expand) != Z10)
Ps1 = opmat(lambda h: (k * (h * ku - sp.Rational(1, 2) * tr(h) * k).T + (h * ku - sp.Rational(1, 2) * tr(h) * k) * k.T) / 2)
chk('control: with k(.)xi = (k xi + xi k)/2 the formula fails', (Ps1 * Ps1 - k2 * Ps1).applyfunc(sp.expand) != Z10)

B = Gmat(sp.Rational(-1, 2))
K = (k2 * B - B * P).applyfunc(sp.expand)
hs = sp.Matrix(sp.symbols('h0:10'))
H = mat(hs)
kh = H * ku
khk = (ku.T * H * ku)[0]
FP = k2 * (ei * H * ei * H).trace() - 2 * (kh.T * ei * kh)[0] + 2 * khk * tr(H) - k2 * tr(H) ** 2
chk('K = <k,k> G_{-1/2} - G_{-1/2} Pi_dD is twice the standard Fierz-Pauli symbol', sp.expand((hs.T * K * hs)[0] - FP) == 0)
xi = sp.Matrix(sp.symbols('x0:4'))
chk('K kills k(.)xi', (K * vec(odot(k, xi))).applyfunc(sp.expand) == sp.zeros(10, 1))
gen = {k[0]: 3, k[1]: 1, k[2]: -2, k[3]: 1}
nul = {k[0]: 1, k[1]: 0, k[2]: 0, k[3]: 1}
nul2 = {k[0]: 5, k[1]: 3, k[2]: 0, k[3]: 4}
chk('dD: rank 4 at generic k and at two null k', (P.subs(gen).rank(), P.subs(nul).rank(), P.subs(nul2).rank()) == (4, 4, 4))
kn = k.subs(nul)
unit = [sp.Matrix([1 if i == j else 0 for i in range(4)]) for j in range(4)]
kv = sp.Matrix.hstack(*[vec(odot(kn, u)) for u in unit])
chk('dD: im Pi_dD(null k) = k(.)V_1', sp.Matrix.hstack(P.subs(nul), kv).rank() == 4 and kv.rank() == 4)
chk('dD: G_{-1/2} vanishes on im Pi_dD(null k)', (P.subs(nul).T * B * P.subs(nul)) == Z10)

# ---- Maxwell
PM = k * k.T * ei                                  # A -> <k,A> k
chk('Maxwell: Pi^2 = k^2 Pi and eta^-1 Pi symmetric',
    (PM * PM - k2 * PM).applyfunc(sp.expand) == sp.zeros(4, 4) and (ei * PM - (ei * PM).T) == sp.zeros(4, 4))

# ---- two-form
ap = [(i, j) for i in range(4) for j in range(i + 1, 4)]


def amat(v):
    b = sp.zeros(4, 4)
    for n, (i, j) in enumerate(ap):
        b[i, j] = v[n]
        b[j, i] = -v[n]
    return b


def avec(b):
    return sp.Matrix([b[i, j] for (i, j) in ap])


ab = [amat([1 if n == m else 0 for n in range(6)]) for m in range(6)]


def wedge(a, b):
    return a * b.T - b * a.T


def PiKR(b):
    return wedge(k, (ku.T * b).T)       # k ^ i_k b,  (i_k b)_nu = k^mu b_{mu nu}


PK = sp.Matrix.hstack(*[avec(PiKR(b)) for b in ab])
# metric form <b,b'> = (1/2) b_{mn} b'^{mn}  (so <a^b,a^b> = <a,a><b,b> - <a,b>^2)
BK = sp.Matrix(6, 6, lambda a, b: -sp.Rational(1, 2) * (ei * ab[a] * ei * ab[b]).trace())
Z6 = sp.zeros(6, 6)
chk('2-form: Pi^2 = k^2 Pi with k^a = k(x)a - a(x)k', (PK * PK - k2 * PK).applyfunc(sp.expand) == Z6)
chk('2-form: (metric form) Pi symmetric', (BK * PK - (BK * PK).T).applyfunc(sp.expand) == Z6)
chk('2-form: rank 3 generic, 2 null', (PK.subs(gen).rank(), PK.subs(nul).rank()) == (3, 2))
l = sp.Matrix([1, 0, 0, -1])
kl = avec(wedge(kn, l))
kdotl = (kn.T * ei * l)[0]
chk('2-form: <k^l,k^l> = -<k,l>^2  (%s vs %s)' % ((kl.T * BK * kl)[0], -kdotl ** 2), (kl.T * BK * kl)[0] == -kdotl ** 2)
e12 = avec(wedge(unit[1], unit[2]))
chk('2-form: physical mode e1^e2 has norm +1 for the metric form', (e12.T * BK * e12)[0] == 1)
eps = sp.symbols('eps')
kp = kn + eps * unit[0]
sub = {k[i]: kp[i] for i in range(4)}
kV = sp.Matrix.hstack(*[avec(wedge(kp, u)) for u in unit])
e7 = sp.Rational(1, 7)
chk('2-form: im Pi(k + eps t) = (k + eps t)^V off shell',
    sp.Matrix.hstack(PK.subs(sub).subs(eps, e7), kV.subs(eps, e7)).rank() == 3)
chk('2-form: limit plane k^V has dim 3 and contains k^l (not null)',
    kV.subs(eps, 0).rank() == 3 and sp.Matrix.hstack(kV.subs(eps, 0), kl).rank() == 3)

# ---- Maxwell + 2-form, physical modes positive: B = -eta^-1 (+) metric form
Bmk = sp.diag(-ei, BK)
Pmk = sp.diag(PM, PK)
chk('Maxwell + 2-form: signature (6,4)', sig(Bmk) == (6, 4))
chk('Maxwell + 2-form: Feynman structure, rank 4 generic, 3 null',
    (Pmk * Pmk - k2 * Pmk).applyfunc(sp.expand) == Z10 and (Bmk * Pmk - (Bmk * Pmk).T).applyfunc(sp.expand) == Z10
    and (Pmk.subs(gen).rank(), Pmk.subs(nul).rank()) == (4, 3))

# ---- Maxwell + six scalars
B9 = sp.diag(-ei, sp.eye(6))
P9 = sp.diag(PM, sp.zeros(6, 6))
chk('Maxwell + 6 scalars: signature (9,1), rank 1 generic and null', sig(B9) == (9, 1) and (P9.subs(gen).rank(), P9.subs(nul).rank()) == (1, 1))

# ---- loose reading of "irreducible": Maxwell + 3 scalars + 3 scalars absent from the action (shift symmetry)
Bs = sp.diag(-ei, sp.eye(3), -sp.eye(3))
Ps = sp.diag(PM, sp.zeros(3, 3), k2 * sp.eye(3))
chk('shift example: Feynman structure on V+6x1, signature (6,4), rank 4 generic / 1 null, no gauge-for-gauge',
    (Ps * Ps - k2 * Ps).applyfunc(sp.expand) == Z10 and (Bs * Ps - (Bs * Ps).T).applyfunc(sp.expand) == Z10
    and sig(Bs) == (6, 4) and (Ps.subs(gen).rank(), Ps.subs(nul).rank()) == (4, 1))
# Maxwell + 3 scalars + 3 wrong-sign scalars: irreducible, kinetic form (6,4), fails only (N3b+)
Pg = sp.diag(PM, sp.zeros(6, 6))
chk('ghost-scalar example: irreducible Feynman structure on V+6x1 with a (6,4) kinetic form (fails only positivity)',
    sig(Bs) == (6, 4) and (Bs * Pg - (Bs * Pg).T).applyfunc(sp.expand) == Z10 and (Pg.subs(gen).rank(), Pg.subs(nul).rank()) == (1, 1))

# ---- Proposition U
c = sp.symbols('c1:6')


def O(h):
    return (c[0] * k2 * h + c[1] * k2 * eta * tr(h) + c[2] * k * k.T * tr(h) + c[3] * eta * (ku.T * h * ku)[0]
            + c[4] * odot(k, h * ku))


PO = opmat(O)
c3 = sp.symbols('c3')
c4v = -(1 + c3) / (1 + 2 * c3)
fam = {c[0]: 0, c[4]: 1, c[2]: c3, c[3]: c4v, c[1]: c3 * c4v / 2}
PF = PO.subs(fam)
chk('U: the family (c1=0, c5=1, c2=c3c4/2, c4=-(1+c3)/(1+2c3)) satisfies Pi^2 = k^2 Pi', (PF * PF - k2 * PF).applyfunc(sp.simplify) == Z10)
beta = -1 / (1 + 2 * c3)


def Eb(h, b):
    return h + (b - 1) * sp.Rational(1, 4) * tr(h) * eta


PC = opmat(lambda h: Eb(PidD(Eb(h, 1 / beta)), beta))
chk('U: family = E_beta Pi_dD E_beta^-1 with beta = -1/(1+2 c3)', (PF - PC).applyfunc(sp.simplify) == Z10)
chk('U: de Donder is c3 = -1 (beta = 1)', (PF.subs(c3, -1) - P).applyfunc(sp.simplify) == Z10)
PO1 = PO.subs({c[0]: 0, c[4]: 1})
D = (PO1 * PO1 - k2 * PO1).applyfunc(sp.expand)
eqs = set()
for e in D:
    if e != 0:
        eqs |= set(sp.Poly(e, *k).coeffs())
solU = sp.solve(list(eqs), [c[1], c[2], c[3]], dict=True)
print('     all solutions of Pi^2 = k^2 Pi with c1 = 0, c5 = 1:', solU)
ranks = set()
for s_ in solU:
    Pq = PO1.subs(s_)
    free = sorted(Pq.free_symbols - set(k), key=str)
    Pq = Pq.subs({f: sp.Rational(3, 7) for f in free})
    ranks.add((Pq.subs(gen).rank(), Pq.subs(nul).rank()))
print('     (generic, null) ranks of these solutions:', ranks)
chk('U: every solution with a=0, b=1 and generic rank 4 has null rank 4', all(r == (4, 4) for r in ranks if r[0] == 4))

# ---- WTDiff: gauge directions {k(.)xi : <k,xi>=0} + R eta
kg = k.subs(gen)
kgu = ei * kg
tv = sp.Matrix([list(kgu)]).nullspace()
Gw = sp.Matrix.hstack(*[vec(odot(kg, x)) for x in tv], vec(eta))
r = sp.Matrix.hstack(PF.subs(gen), Gw).rank()
chk('WTDiff: its 4 gauge directions are not the image of any generic-rank-4 Feynman structure on Sym^2 (joint rank %d)' % r,
    Gw.rank() == 4 and r > 4)

# ---- weight bounds of Lemma R2 from (j1,j2) weights: boost m1-m2
from fractions import Fraction as F
from collections import Counter


def wts(j1, j2, real_double=False):
    cnt = Counter()
    m1s = [F(-2 * j1 + 2 * i, 2) for i in range(int(2 * j1) + 1)]
    m2s = [F(-2 * j2 + 2 * i, 2) for i in range(int(2 * j2) + 1)]
    for m1 in m1s:
        for m2 in m2s:
            cnt[m1 - m2] += 1
    return cnt


def dbl(j):            # realification of (j,0) = (j,0)+(0,j)
    return wts(j, 0) + wts(0, j)


one = Counter({F(0): 1})
V = wts(F(1, 2), F(1, 2))
Y = wts(1, 1)
L2 = dbl(1)
Mj = dbl(F(1, 2))
S3 = dbl(F(3, 2))
W = dbl(2)


def tot(*parts):
    t = Counter()
    for p in parts:
        t += p
    return t


def times(p, n):
    t = Counter()
    for _ in range(n):
        t += p
    return t


mods = {
    'Y+1': tot(Y, one), 'L2+V': tot(L2, V), 'L2+4x1': tot(L2, times(one, 4)), 'V+V+2x1': tot(V, V, times(one, 2)),
    'V+6x1': tot(V, times(one, 6)), 'M+M+2x1': tot(Mj, Mj, times(one, 2)), 'L2+M': tot(L2, Mj),
    'V+M+2x1': tot(V, Mj, times(one, 2)), 'M+6x1': tot(Mj, times(one, 6)), 'W': W, 'S3+2x1': tot(S3, times(one, 2))}
exp = {'Y+1': 4, 'L2+V': 3, 'L2+4x1': 2, 'V+V+2x1': 2, 'V+6x1': 1, 'M+M+2x1': 0, 'L2+M': 2, 'V+M+2x1': 1, 'M+6x1': 0,
       'W': 6, 'S3+2x1': 4}
ok = True
for name, t in mods.items():
    assert sum(t.values()) == 10, name
    bnd = sum(min(t[a], t[a + 2]) for a in list(t))
    p0 = 4 - (10 - t[F(0)]) // 2
    print('     %-9s bound %d  dim T_0 %d  dim T_-2 %d  dim P_0 needed %d' % (name, bnd, t[F(0)], t[F(-2)], p0))
    ok = ok and bnd == exp[name]
chk('R2: all eleven bounds as in the paper (table, "at most two", 6 and 4)', ok)
chk('paragraph after the proof: M+M+2x1 needs dim P_0 = 0 (so "each rival needs a weight-zero gauge direction" is false)',
    4 - (10 - mods['M+M+2x1'][F(0)]) // 2 == 0)
print('PASS %d  FAIL %d' % (sum(res), len(res) - sum(res)))
