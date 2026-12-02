"""Referee check R3 (independent of h3_checks.py L5).

(a) Exact Ricci tensor (own Christoffel/Ricci code, exact inverse metric) of g = eta + e f(k.x) H with f(s) = s + s^2/2,
    so that first derivatives do NOT vanish at the origin and the exact Ricci is not linear in e. Its e-derivative at
    e = 0, at the origin, is compared with (1/2) f''(0) (k_a (Hk)_b + k_b (Hk)_a - k^2 H_ab - k_a k_b tr H), for a
    null and for a non-null k.
(b) On the cone, with a symbolic rational null vector k = w(-(1+p^2+q^2), 2p, 2q, 1-p^2-q^2) and symbolic H:
    linearised Ricci = (k v + v k)/2; Ricci = 0 forces v = 0 (stronger than k ^ v = 0); k ^ v = 0 iff Ricci = c k k;
    pure gauge H = k(.)xi gives v = 0 there.
Run: python r3_ricci.py > r3_ricci_output.txt
"""
import itertools
import random

import sympy as sp

ETA = sp.diag(-1, 1, 1, 1)
RES = []


def rep(name, ok, detail=''):
    RES.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  | {detail}" if detail else ''), flush=True)


def dot(a, b):
    return (a.T * ETA * b)[0, 0]


def hk(h, k):
    return h * ETA * k


def tr(h):
    return (ETA * h).trace()


xs = sp.symbols('t x y z')
e, lam = sp.symbols('e lam')


def exact_ricci_origin(k, Hn, f):
    s = sum(k[i] * xs[i] for i in range(4))
    gl = ETA + lam * Hn
    gil = gl.inv()                                   # rational in lam
    prof = e * f(s)
    g = gl.subs(lam, prof)
    gi = gil.subs(lam, prof)
    dg = [[[sp.diff(g[a, b], xs[c]) for c in range(4)] for b in range(4)] for a in range(4)]
    Gam = [[[sum(gi[c, d] * (dg[d][a][b] + dg[d][b][a] - dg[a][b][d]) for d in range(4)) / 2
             for b in range(4)] for a in range(4)] for c in range(4)]
    at0 = {xx: 0 for xx in xs}
    R = sp.zeros(4, 4)
    G0 = [[[Gam[c][a][b].subs(at0) for b in range(4)] for a in range(4)] for c in range(4)]
    for a in range(4):
        for b in range(a, 4):
            expr = 0
            for c in range(4):
                expr += sp.diff(Gam[c][a][b], xs[c]).subs(at0) - sp.diff(Gam[c][a][c], xs[b]).subs(at0)
                for d in range(4):
                    expr += G0[c][c][d] * G0[d][a][b] - G0[c][b][d] * G0[d][a][c]
            R[a, b] = R[b, a] = sp.simplify(expr)
    return R


random.seed(3)
Hn = sp.zeros(4, 4)
for a in range(4):
    for b in range(a, 4):
        Hn[a, b] = Hn[b, a] = sp.Integer(random.randint(-4, 4))
f = lambda s: s + s ** 2 / 2          # f(0) = 0, f'(0) = 1, f''(0) = 1
for name, k in (('null', sp.Matrix([-3, 2, 2, 1])), ('timelike', sp.Matrix([-3, 1, 1, 0]))):
    if name == 'null':
        assert dot(k, k) == 0
    R = exact_ricci_origin(k, Hn, f)
    R1 = R.applyfunc(lambda x: sp.diff(x, e).subs(e, 0))
    R2 = R.applyfunc(lambda x: sp.diff(x, e, 2).subs(e, 0))
    pred = (k * hk(Hn, k).T + hk(Hn, k) * k.T - dot(k, k) * Hn - k * k.T * tr(Hn)) / 2
    v = hk(Hn, k) - k * tr(Hn) / 2
    ok = (R1 - pred).applyfunc(sp.simplify) == sp.zeros(4, 4)
    extra = ''
    if name == 'null':
        ok = ok and (R1 - (k * v.T + v * k.T) / 2).applyfunc(sp.simplify) == sp.zeros(4, 4)
        extra = '; equals (k v + v k)/2 on the cone'
    rep(f'R-L5a ({name} k) exact Ricci at the origin of eta + e (s + s^2/2) H, s = k.x: its e-derivative equals the '
        f'linearised formula (1/2)(k(Hk) + (Hk)k - k^2 H - k k trH){extra}; second order nonzero (not vacuous)',
        ok and R2 != sp.zeros(4, 4))

# (b) symbolic null cone
p, qq, w = sp.symbols('p q w', positive=True)
k = w * sp.Matrix([-(1 + p ** 2 + qq ** 2), 2 * p, 2 * qq, 1 - p ** 2 - qq ** 2])
assert sp.simplify(dot(k, k)) == 0
hs = sp.symbols('h0:10')
H = sp.zeros(4, 4)
n_ = 0
for a in range(4):
    for b in range(a, 4):
        H[a, b] = H[b, a] = hs[n_]
        n_ += 1
v = hk(H, k) - k * tr(H) / 2
Ric = (k * hk(H, k).T + hk(H, k) * k.T - dot(k, k) * H - k * k.T * tr(H)) / 2
rep('R-L5b symbolic null k (rational parametrisation) and symbolic H: linearised Ricci = (k v + v k)/2',
    (Ric - (k * v.T + v * k.T) / 2).applyfunc(sp.simplify) == sp.zeros(4, 4))
# injectivity of v -> k v + v k (k != 0): the 16 x 4 matrix has rank 4
vv = sp.Matrix(sp.symbols('v0:4'))
Mv = sp.Matrix([[sp.diff(x, vi) for vi in vv] for x in (k * vv.T + vv * k.T)])
rk = Mv.subs({p: sp.Rational(1, 3), qq: sp.Rational(2, 7), w: 1}).rank()
rep('R-L5c on the cone, Ricci = 0 forces v = 0 (v -> k v + v k is injective, rank 4), so vacuum waves give '
    'k ^ v = 0 (indeed v = 0)', rk == 4)
# k ^ v = 0 iff v = c k iff Ricci = c k k
c = sp.Symbol('c')
Rc = (k * (c * k).T + (c * k) * k.T) / 2
rep('R-L5d k ^ v = 0 means v = c k, and then Ricci = c k k (null-dust form); conversely Ricci = c k k forces v = c k',
    (Rc - c * k * k.T).applyfunc(sp.simplify) == sp.zeros(4, 4))
xi = sp.Matrix(sp.symbols('xi0:4'))
Hg = k * xi.T + xi * k.T
vg = hk(Hg, k) - k * tr(Hg) / 2
rep('R-L5e pure gauge H = k(.)xi has v = k^2 xi = 0 on the cone', vg.applyfunc(sp.simplify) == sp.zeros(4, 1))
kv = (k * v.T - v * k.T).subs({p: sp.Rational(1, 3), qq: sp.Rational(2, 7), w: 1})
rep('R-L5f a generic H has k ^ v != 0 on the cone', kv != sp.zeros(4, 4))

print()
print(f'{sum(RES)}/{len(RES)} checks passed')
