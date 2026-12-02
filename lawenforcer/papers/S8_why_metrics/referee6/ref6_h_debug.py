# Referee 6, item (h): which of the three sub-checks of the (h) line in ref6_appendix.py fails, and why.
import sympy as sp
eta = sp.diag(1, -1, -1, -1)
idx = [(i, j) for i in range(4) for j in range(i, 4)]
def Eb(i, j):
    m = sp.zeros(4, 4); m[i, j] = 1; m[j, i] = 1; return m
basis = [Eb(i, j) for (i, j) in idx]
vec = lambda h: sp.Matrix([h[i, j] for (i, j) in idx])
op = lambda f: sp.Matrix.hstack(*[vec(f(b)) for b in basis])
k = sp.Matrix(sp.symbols('k0:4')); ku = eta * k; s = (k.T * eta * k)[0]
tr = lambda h: (eta * h).trace(); ik = lambda h: h * ku; hkk = lambda h: (ku.T * h * ku)[0]
odot = lambda a, b: a * b.T + b * a.T
Z = sp.zeros(10, 10)
def G(lam): return sp.Matrix(10, 10, lambda i, j: (eta * basis[i] * eta * basis[j]).trace() + lam * tr(basis[i]) * tr(basis[j]))
def E(b): return op(lambda h: h + (b - 1) / 4 * tr(h) * eta)
PidD = op(lambda h: odot(k, ik(h) - sp.Rational(1, 2) * tr(h) * k))
knull = {k[0]: 1, k[1]: 0, k[2]: 0, k[3]: 1}
for lv in (sp.Rational(-1, 2), sp.Rational(-1, 3), sp.Integer(-1), sp.Rational(-13, 50)):
    for sg in (1, -1):
        bv = sg * sp.sqrt(-1 / (1 + 4 * lv))
        Eb_ = E(bv); Gm = G(lv)
        Pb = (Eb_ * PidD * Eb_.inv()).applyfunc(sp.simplify)
        t1 = (Eb_.T * Gm * Eb_ - G(sp.Rational(-1, 2))).applyfunc(sp.simplify) == Z
        Pn = Pb.subs(knull)
        t2 = (Pn.T * Gm * Pn).applyfunc(sp.simplify) == Z
        t3 = (Gm * Pb - (Gm * Pb).T).applyfunc(sp.simplify) == Z
        t4 = (Pb * Pb - s * Pb).applyfunc(sp.simplify) == Z
        print(f'lam={lv}, beta={bv}:  G_lam o E_beta = G_-1/2: {t1};  image null at null k: {t2};  G_lam Pi_beta symmetric: {t3};  Pi^2 = s Pi: {t4};  rank at null k: {Pn.rank()}')
