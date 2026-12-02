"""cb_lib.py - own exact Lie-algebra routines for Scoping CB, route R2 (hypercolour), 20 Nov 2026.
Library only (no output of its own). Controls are in r2a_controls.py.

CONVENTIONS (fixed before any run)
  Simple algebra (typ, n), typ in A, B, C, D; Cartan matrix A_ij = <alpha_i, alpha_j^vee>; inner product with
  long roots of length^2 2 (B1: the single root has length^2 1, so that T(vector of SO(3)) = 1 like all SO(n)).
  Irreducibles by Dynkin labels. Weights by Freudenthal's formula; tensor products by peeling highest weights.
  C2(R) = (1/2)(lam, lam + 2 rho);  T(R) = dim R * C2(R) / dim G.
  => SU(n): T(fund) = 1/2, C2(adj) = n.  Sp(2n): T(fund) = 1/2, C2(adj) = n+1.  SO(n): T(vector) = 1, C2(adj) = n-2.
  b = (11/3) C2(G) - (2/3) sum_Weyl T(R); b > 0 <=> asymptotically free.
  Delta C2 (channel R1 x R2 -> Rp) = C2(R1) + C2(R2) - C2(Rp); > 0 attractive.
  Frobenius-Schur: +1 real, -1 pseudo-real, 0 complex.
  Product groups: irreducible = tuple of Dynkin tuples, one per simple factor.
  Pati-Salam: PS = [A3, A1, A1]; ((a,b,c),(m-1,),(n-1,)). Quadrality q = a+2b+3c mod 4.
  Standard Model inside PS: SU(3) = first two nodes of A3; 3(B-L) = a1+2a2+3a3 on a weight (a1,a2,a3);
  Y = T3R + (B-L)/2, so 6Y = 3*aR + (a1+2a2+3a3). SM irreducible = (su3 Dynkin, (mL-1,), 6Y).
"""
from fractions import Fraction as Fr
from functools import lru_cache
from math import lcm


def _inv(M):
    n = len(M)
    a = [[Fr(x) for x in row] + [Fr(int(i == j)) for j in range(n)] for i, row in enumerate(M)]
    for c in range(n):
        p = next(r for r in range(c, n) if a[r][c] != 0)
        a[c], a[p] = a[p], a[c]
        pv = a[c][c]
        a[c] = [x / pv for x in a[c]]
        for r in range(n):
            if r != c and a[r][c] != 0:
                f = a[r][c]
                a[r] = [x - f * y for x, y in zip(a[r], a[c])]
    return [row[n:] for row in a]


def _add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def _sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


class Alg:
    def __init__(s, typ, n):
        s.typ, s.n = typ, n
        A = [[0] * n for _ in range(n)]
        for i in range(n):
            A[i][i] = 2
        for i in range(n - 1):
            A[i][i + 1] = A[i + 1][i] = -1
        d = [2] * n
        if typ == 'B':
            d[n - 1] = 1
            if n >= 2:
                A[n - 2][n - 1] = -2
        if typ == 'C':
            assert n >= 2
            d = [1] * n
            d[n - 1] = 2
            A[n - 1][n - 2] = -2
        if typ == 'D':
            assert n >= 4
            A[n - 2][n - 1] = A[n - 1][n - 2] = 0
            A[n - 3][n - 1] = A[n - 1][n - 3] = -1
        s.A, s.d = A, d
        G = [[Fr(A[i][j] * d[j], 2) for j in range(n)] for i in range(n)]
        assert all(G[i][j] == G[j][i] for i in range(n) for j in range(n))
        Gi = _inv(G)
        W = [[Fr(d[i], 2) * Gi[i][j] * Fr(d[j], 2) for j in range(n)] for i in range(n)]
        s.L = lcm(*[x.denominator for row in W for x in row])
        s.W = [[int(x * s.L) for x in row] for row in W]
        s.sr = [tuple(A[i]) for i in range(n)]           # simple roots, Dynkin labels
        # positive roots (root coordinates) by closure under simple reflections
        seen = set()
        stack = [tuple(int(i == j) for j in range(n)) for i in range(n)]
        while stack:
            b = stack.pop()
            if b in seen:
                continue
            seen.add(b)
            for i in range(n):
                k = sum(b[j] * A[j][i] for j in range(n))
                g = list(b)
                g[i] -= k
                stack.append(tuple(g))
        pos = [b for b in seen if all(x >= 0 for x in b)]
        assert 2 * len(pos) == len(seen)
        s.posD = [tuple(sum(b[k] * A[k][j] for k in range(n)) for j in range(n)) for b in pos]
        s.rho = (1,) * n
        s.dimG = n + 2 * len(pos)
        s.m = [sum(row) for row in _inv(A)]              # <lam, rho^vee> = sum m_j a_j
        s._w = {}
        s._t = {}
        s._sa = {}

    def ip(s, a, b):
        W = s.W
        n = s.n
        return sum(a[i] * W[i][j] * b[j] for i in range(n) for j in range(n) if a[i] and b[j])

    def height(s, w):
        return s.ip(w, s.rho)

    def dim_weyl(s, lam):
        num = den = 1
        lr = _add(lam, s.rho)
        for al in s.posD:
            num *= s.ip(lr, al)
            den *= s.ip(s.rho, al)
        assert num % den == 0
        return num // den

    def C2(s, lam):
        return Fr(s.ip(lam, _add(lam, tuple(2 * x for x in s.rho))), 2 * s.L)

    def T(s, lam):
        return s.dim_weyl(lam) * s.C2(lam) / s.dimG

    def weights(s, lam):
        lam = tuple(lam)
        if lam in s._w:
            return s._w[lam]
        lr = s.ip(_add(lam, s.rho), _add(lam, s.rho))
        W = {lam: 1}
        level = [lam]
        while level:
            cand = set()
            for mu in level:
                for i in range(s.n):
                    q = 0
                    nu = _add(mu, s.sr[i])
                    while nu in W:
                        q += 1
                        nu = _add(nu, s.sr[i])
                    if mu[i] + q > 0:
                        cand.add(_sub(mu, s.sr[i]))
            new = []
            for mu in cand:
                num = 0
                for al in s.posD:
                    nu = _add(mu, al)
                    while nu in W:
                        num += W[nu] * s.ip(nu, al)
                        nu = _add(nu, al)
                mr = _add(mu, s.rho)
                den = lr - s.ip(mr, mr)
                assert den > 0 and (2 * num) % den == 0 and num > 0
                new.append((mu, 2 * num // den))
            for mu, m in new:
                W[mu] = m
            level = [mu for mu, _ in new]
        assert sum(W.values()) == s.dim_weyl(lam)
        s._w[lam] = W
        return W

    def decompose(s, wd):
        wd = {k: v for k, v in wd.items() if v}
        out = {}
        while wd:
            top = max(wd, key=s.height)
            m = wd[top]
            assert m > 0 and all(x >= 0 for x in top)
            out[top] = m
            for w, k in s.weights(top).items():
                wd[w] = wd.get(w, 0) - m * k
                assert wd[w] >= 0
                if wd[w] == 0:
                    del wd[w]
        return out

    def tensor(s, l1, l2):
        key = (tuple(l1), tuple(l2))
        if key not in s._t:
            wd = {}
            for w1, m1 in s.weights(l1).items():
                for w2, m2 in s.weights(l2).items():
                    w = _add(w1, w2)
                    wd[w] = wd.get(w, 0) + m1 * m2
            s._t[key] = s.decompose(wd)
        return s._t[key]

    def symalt(s, lam):
        """(Sym^2, Lambda^2) as dicts irreducible -> multiplicity."""
        lam = tuple(lam)
        if lam not in s._sa:
            lst = []
            for w, m in s.weights(lam).items():
                lst += [w] * m
            sy, al = {}, {}
            for i in range(len(lst)):
                w = _add(lst[i], lst[i])
                sy[w] = sy.get(w, 0) + 1
                for j in range(i + 1, len(lst)):
                    w = _add(lst[i], lst[j])
                    sy[w] = sy.get(w, 0) + 1
                    al[w] = al.get(w, 0) + 1
            s._sa[lam] = (s.decompose(sy), s.decompose(al))
        return s._sa[lam]

    def conj(s, lam):
        W = s.weights(lam)
        low = min(W, key=s.height)
        return tuple(-x for x in low)

    def FS(s, lam):
        lam = tuple(lam)
        if s.conj(lam) != lam:
            return 0
        e = 2 * sum(mj * a for mj, a in zip(s.m, lam))
        assert e.denominator == 1
        return -1 if int(e) % 2 else 1

    def anomaly(s, lam):
        """cubic anomaly coefficient, A(fund) = 1; zero unless type A with n >= 2."""
        if s.typ != 'A' or s.n < 2:
            return 0
        N = s.n + 1

        def cub(l):
            tot = Fr(0)
            for w, m in s.weights(l).items():
                tr = Fr(sum((i + 1) * w[i] for i in range(s.n)), N)
                for k in range(N):
                    e = sum(w[i] for i in range(k, s.n)) - tr
                    tot += m * e ** 3
            return tot
        a = cub(lam) / cub((1,) + (0,) * (s.n - 1))
        assert a.denominator == 1
        return int(a)


class PG:
    """product of simple algebras; irreducible = tuple of Dynkin tuples"""

    def __init__(s, facs):
        s.f = [Alg(t, n) for t, n in facs]
        s.k = len(s.f)

    def dim(s, r):
        d = 1
        for a, l in zip(s.f, r):
            d *= a.dim_weyl(l)
        return d

    def C2f(s, r):
        return [a.C2(l) for a, l in zip(s.f, r)]

    def C2(s, r):
        return sum(s.C2f(r))

    def Tf(s, r):
        d = s.dim(r)
        return [a.T(l) * d / a.dim_weyl(l) for a, l in zip(s.f, r)]

    def conj(s, r):
        return tuple(a.conj(l) for a, l in zip(s.f, r))

    def FS(s, r):
        p = 1
        for a, l in zip(s.f, r):
            p *= a.FS(l)
        return p

    def anomf(s, r):
        d = s.dim(r)
        return [a.anomaly(l) * d // a.dim_weyl(l) for a, l in zip(s.f, r)]

    @staticmethod
    def _mul(d1, d2):
        out = {}
        for k1, m1 in d1.items():
            for k2, m2 in d2.items():
                out[k1 + (k2,)] = out.get(k1 + (k2,), 0) + m1 * m2
        return out

    @staticmethod
    def _sum(d1, d2):
        out = dict(d1)
        for k, m in d2.items():
            out[k] = out.get(k, 0) + m
        return out

    def tensor(s, r1, r2):
        out = {(): 1}
        for a, l1, l2 in zip(s.f, r1, r2):
            out = s._mul(out, a.tensor(l1, l2))
        return out

    def symalt(s, r):
        S, A = {(): 1}, {}
        for a, l in zip(s.f, r):
            sy, al = a.symalt(l)
            S, A = s._sum(s._mul(S, sy), s._mul(A, al)), s._sum(s._mul(S, al), s._mul(A, sy))
        return S, A

    def trivial(s):
        return tuple((0,) * a.n for a in s.f)


# ---------------------------------------------------------------- Pati-Salam and the Standard Model
PS = PG([('A', 3), ('A', 1), ('A', 1)])
SU3 = Alg('A', 2)


def ps(r4, m, n):
    return (tuple(r4), (m - 1,), (n - 1,))


def quad(r):
    a, b, c = r[0]
    return (a + 2 * b + 3 * c) % 4


def in_quotient(r):
    return (quad(r) + r[1][0] + r[2][0]) % 2 == 0


def c_of(r):
    return -1 if quad(r) % 2 else 1


def ps_T(r):
    """(T4, TL, TR) of one Weyl multiplet"""
    return tuple(PS.Tf(r))


def ps_A(r):
    return PS.anomf(r)[0]


_names4 = {(0, 0, 0): '1', (1, 0, 0): '4', (0, 0, 1): '4b', (0, 1, 0): '6', (2, 0, 0): '10', (0, 0, 2): '10b',
           (1, 0, 1): '15', (1, 1, 0): '20', (0, 1, 1): '20b', (0, 2, 0): "20'", (3, 0, 0): "20''",
           (0, 0, 3): "20''b", (2, 0, 1): '36', (1, 0, 2): '36b', (2, 1, 0): '45', (0, 1, 2): '45b',
           (1, 1, 1): '64', (0, 3, 0): '50', (4, 0, 0): '35', (0, 0, 4): '35b', (1, 2, 0): '60', (0, 2, 1): '60b',
           (2, 0, 2): '84', (3, 0, 1): "70", (1, 0, 3): "70b"}


def ps_name(r):
    return '(%s,%d,%d)' % (_names4.get(r[0], str(list(r[0]))), r[1][0] + 1, r[2][0] + 1)


@lru_cache(maxsize=None)
def ps_to_sm(r):
    """restriction to SU(3) x SU(2)_L x U(1)_Y: dict (su3 Dynkin, (mL-1,), 6Y) -> multiplicity"""
    r4, mL, nR = r
    byY = {}
    for w, m in PS.f[0].weights(r4).items():
        x3 = w[0] + 2 * w[1] + 3 * w[2]
        for aR in range(-nR[0], nR[0] + 1, 2):
            y6 = 3 * aR + x3
            d = byY.setdefault(y6, {})
            d[(w[0], w[1])] = d.get((w[0], w[1]), 0) + m
    out = {}
    for y6, wd in byY.items():
        for l, m in SU3.decompose(wd).items():
            out[(l, mL, y6)] = m
    return out


def sm_conj(s):
    return ((s[0][1], s[0][0]), s[1], -s[2])


def sm_FS(s):
    if s[2] != 0 or s[0][0] != s[0][1]:
        return 0
    return -1 if s[1][0] % 2 else 1


def sm_dim(s):
    return SU3.dim_weyl(s[0]) * (s[1][0] + 1)


@lru_cache(maxsize=None)
def wanted(r):
    """number of Standard-Model singlets with B-L != 0 in the PS irreducible r (as (.,1,n) orientation)"""
    r4, mL, nR = r
    if mL[0] != 0:
        return 0
    byx = {}
    for w, m in PS.f[0].weights(r4).items():
        x3 = w[0] + 2 * w[1] + 3 * w[2]
        d = byx.setdefault(x3, {})
        d[(w[0], w[1])] = d.get((w[0], w[1]), 0) + m
    cnt = 0
    for x3, wd in byx.items():
        if x3 == 0 or x3 % 3:
            continue
        k = SU3.decompose(wd).get((0, 0), 0)
        aR = -x3 // 3                      # 2*T3R = -(B-L)
        if k and abs(aR) <= nR[0] and (aR - nR[0]) % 2 == 0:
            cnt += k
    return cnt


def mirror(r):
    return (r[0], r[2], r[1])


# ---------------------------------------------------------------- hypercolour catalogue
def _su(n):
    z = (0,) * (n - 1)

    def e(*idx):
        l = list(z)
        for i in idx:
            l[i] += 1
        return (tuple(l),)
    reps = {'F': e(0)}
    if n >= 3:
        reps['Fb'] = e(n - 2)
        reps['S'] = e(0, 0)
        reps['Sb'] = e(n - 2, n - 2)
    if n >= 4:
        reps['A'] = e(1)
    if n >= 5:
        reps['Ab'] = e(n - 3)
    reps['Adj'] = e(0, n - 2) if n >= 3 else ((2,),)
    return reps


def _par(*idx):
    return lambda r: -1 if sum(r[0][i] for i in idx) % 2 else 1


HC = {}
for _n in range(2, 7):
    zc = []
    if _n % 2 == 0:
        zc = [('z=-1 in SU(%d)' % _n, (lambda n: (lambda r: -1 if sum((i + 1) * r[0][i] for i in range(n - 1)) % 2 else 1))(_n))]
    HC['SU%d' % _n] = dict(facs=[('A', _n - 1)], reps=_su(_n), z=zc)
HC['SO3'] = dict(facs=[('A', 1)], reps={'V': ((2,),), 'S2': ((4,),)}, z=[])
HC['SO4'] = dict(facs=[('A', 1), ('A', 1)], reps={'V': ((1,), (1,)), 'S2': ((2,), (2,))},
                 z=[('-1 in SO(4)', lambda r: -1 if r[0][0] % 2 else 1)])
HC['SO5'] = dict(facs=[('B', 2)], reps={'V': ((1, 0),), 'Sp': ((0, 1),), 'Adj': ((0, 2),), 'S2': ((2, 0),)},
                 z=[('-1 in Spin(5)', _par(1))])
HC['SO6'] = dict(facs=[('A', 3)], reps={'V': ((0, 1, 0),), 'Sp': ((1, 0, 0),), 'Spb': ((0, 0, 1),),
                                         'Adj': ((1, 0, 1),), 'S2': ((0, 2, 0),)},
                 z=[('-1 in Spin(6)', _par(0, 2))])
HC['SO7'] = dict(facs=[('B', 3)], reps={'V': ((1, 0, 0),), 'Adj': ((0, 1, 0),), 'S2': ((2, 0, 0),), 'Sp': ((0, 0, 1),)},
                 z=[('-1 in Spin(7)', _par(2))])
HC['SO8'] = dict(facs=[('D', 4)], reps={'V': ((1, 0, 0, 0),), 'Adj': ((0, 1, 0, 0),), 'S2': ((2, 0, 0, 0),),
                                         'Sp': ((0, 0, 1, 0),), 'Spb': ((0, 0, 0, 1),)},
                 z=[('-1 in Spin(8) (V even)', _par(2, 3)), ('central element with V, Sp odd', _par(0, 2))])
HC['SO9'] = dict(facs=[('B', 4)], reps={'V': ((1, 0, 0, 0),), 'Adj': ((0, 1, 0, 0),), 'S2': ((2, 0, 0, 0),),
                                         'Sp': ((0, 0, 0, 1),)}, z=[('-1 in Spin(9)', _par(3))])
HC['SO10'] = dict(facs=[('D', 5)], reps={'V': ((1, 0, 0, 0, 0),), 'Adj': ((0, 1, 0, 0, 0),), 'S2': ((2, 0, 0, 0, 0),),
                                          'Sp': ((0, 0, 0, 1, 0),), 'Spb': ((0, 0, 0, 0, 1),)},
                  z=[('-1 in Spin(10)', _par(3, 4))])
HC['Sp4'] = dict(facs=[('C', 2)], reps={'F': ((1, 0),), 'A': ((0, 1),), 'Adj': ((2, 0),)}, z=[('-1 in Sp(4)', _par(0))])
HC['Sp6'] = dict(facs=[('C', 3)], reps={'F': ((1, 0, 0),), 'A': ((0, 1, 0),), 'Adj': ((2, 0, 0),)},
                 z=[('-1 in Sp(6)', _par(0, 2))])
HC['Sp8'] = dict(facs=[('C', 4)], reps={'F': ((1, 0, 0, 0),), 'A': ((0, 1, 0, 0),), 'Adj': ((2, 0, 0, 0),)},
                 z=[('-1 in Sp(8)', _par(0, 2))])
_pg_cache = {}


def hc_group(name):
    if name not in _pg_cache:
        _pg_cache[name] = PG(HC[name]['facs'])
    return _pg_cache[name]


def hc_symplectic(name):
    """indices of simple factors with a Witten anomaly (pi_4 = Z_2): SU(2) and Sp(2n); Spin(5) = Sp(4) is B2
    (FIX after run 1: B2 was missing, so Spin(5) sets with an odd number of spinors were wrongly kept)"""
    return [i for i, (t, n) in enumerate(HC[name]['facs']) if (t == 'A' and n == 1) or t == 'C' or (t == 'B' and n == 2)]
