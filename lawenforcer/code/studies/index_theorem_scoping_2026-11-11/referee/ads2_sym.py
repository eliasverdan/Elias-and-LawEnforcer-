"""Referee, ADS2.md: symbolic checks (fresh; uses nothing of the authors' code).

S1  (E1) and the Xi' formula, complex mu (b, c split into real and imaginary parts).
S2  the real-mu version: d/dr [ -k c b - k b^2/3 + (mu - 2s) k (b cdot - c bdot) ].
S3  no logarithm at r*: Frobenius obstruction for the exponent-0 solution; value of c/b at r*; the exponent-1 solution.
S4  residue of Xi at r*.
S5  Riccati equation; (m - m_p)' at m = m_p; barriers at m = -1/3, m = 0, n = 0.
S6  Moebius algebra: Im W, Re W, Z_lambda, Z_p.
"""
import sympy as sp

r, s, M = sp.symbols('r s M', positive=True)
mur, mui = sp.symbols('mu_r mu_i', real=True)
mu = mur + sp.I * mui
f = 1 + s * r ** 2 - M / r
u = 1 + 3 * s * r ** 2
D = u - 3 * f
k = r ** 3 * f / D
ok_all = True


def rep(name, ok, extra=''):
    global ok_all
    ok_all &= bool(ok)
    print('[%s] %s %s' % ('PASS' if ok else 'FAIL', name, extra))


# ---- S1
br, bi, cr, ci = sp.symbols('b_r b_i c_r c_i', real=True)
b = br + sp.I * bi
c = cr + sp.I * ci
bp = -((f + u) * b + D * c) / (f * r)
cp = ((mu * r ** 2 - 2 * f) * b - 2 * (D + 1) * c) / (r * D)
vars_ = [br, bi, cr, ci]
ders = [sp.re(sp.expand(bp)), sp.im(sp.expand(bp)), sp.re(sp.expand(cp)), sp.im(sp.expand(cp))]


def ddr(expr):
    return sp.diff(expr, r) + sum(sp.diff(expr, v) * d for v, d in zip(vars_, ders))


kcb = k * c * sp.conjugate(b)
E1 = ddr(sp.re(sp.expand(kcb))) + sp.I * ddr(sp.im(sp.expand(kcb)))
E1_claim = r ** 2 * f * (mu * r ** 2 - 2 * f) * (br ** 2 + bi ** 2) / D ** 2 - r ** 2 * (cr ** 2 + ci ** 2)
rep('S1a (E1)', sp.simplify(sp.expand(E1 - E1_claim)) == 0)
Xi = -sp.re(sp.expand(kcb)) - k * (br ** 2 + bi ** 2) / 3 + (mur - 2 * s) * sp.im(sp.expand(kcb)) / mui
Xip = ddr(Xi)
claim = r ** 2 * ((cr + br / 3) ** 2 + (ci + bi / 3) ** 2) + sp.Rational(2, 9) * r ** 2 * (br ** 2 + bi ** 2)
rep('S1b Xi\' = r^2|c+b/3|^2 + (2/9) r^2 |b|^2', sp.simplify(sp.expand(Xip - claim)) == 0)

# ---- S2 real mu, mu-derivative
m_ = sp.Symbol('mu', real=True)
B, C, Bd, Cd = sp.symbols('B C Bd Cd', real=True)
bpR = -((f + u) * B + D * C) / (f * r)
cpR = ((m_ * r ** 2 - 2 * f) * B - 2 * (D + 1) * C) / (r * D)
bdp = -((f + u) * Bd + D * Cd) / (f * r)
cdp = ((m_ * r ** 2 - 2 * f) * Bd - 2 * (D + 1) * Cd) / (r * D) + r ** 2 * B / (r * D)
XR = -k * C * B - k * B ** 2 / 3 + (m_ - 2 * s) * k * (B * Cd - C * Bd)
XRp = sp.diff(XR, r) + sp.diff(XR, B) * bpR + sp.diff(XR, C) * cpR + sp.diff(XR, Bd) * bdp + sp.diff(XR, Cd) * cdp
rep('S2 real-mu identity', sp.simplify(sp.expand(XRp - (r ** 2 * (C + B / 3) ** 2 + sp.Rational(2, 9) * r ** 2 * B ** 2))) == 0)

# ---- S3 Frobenius at r* = 3M/2
x = sp.Symbol('x')
mu_c = sp.Symbol('mu')          # generic complex
rs = sp.Rational(3, 2) * M
Mat = sp.Matrix([[-(f + u) / (f * r), -D / (f * r)], [(mu_c * r ** 2 - 2 * f) / (r * D), -2 * (D + 1) / (r * D)]])
Matx = Mat.subs(r, rs + x)
A = (Matx * x).applyfunc(lambda e: sp.simplify(sp.limit(e, x, 0)))
B0 = ((Matx - A / x)).applyfunc(lambda e: sp.simplify(sp.limit(e, x, 0)))
print('    residue matrix A =', A.tolist(), ' eigenvalues', A.eigenvals())
fs = f.subs(r, rs)
mb = sp.simplify(-A[1, 0])        # A = [[0,0],[-m_b,1]]
rep('S3a c/b at r* equals (mu r*^2 - 2 f)/2', sp.simplify(mb - (mu_c * rs ** 2 - 2 * fs) / 2) == 0 and A[0, 0] == 0 and A[0, 1] == 0 and A[1, 1] == 1,
    ' m_b = %s' % sp.factor(mb))
y0 = sp.Matrix([1, mb])
left = sp.Matrix([[A[1, 0], 0]])  # left eigenvector of A for eigenvalue 1: l (A - 1) = 0
left = sp.Matrix([[-mb, 1]])
rep('S3b left eigenvector', sp.simplify((left * (A - sp.eye(2))).norm()) == 0)
obst = sp.simplify((left * B0 * y0)[0])
rep('S3c Frobenius obstruction (coefficient of x log x) vanishes identically in mu, s, M', obst == 0, ' obstruction = %s' % obst)
# explicit series of both solutions to order 4 as a second check
order = 5
coef_b = sp.symbols('p0:%d' % (order + 1))
coef_c = sp.symbols('q0:%d' % (order + 1))
bs = sum(coef_b[i] * x ** i for i in range(order + 1))
cs = sum(coef_c[i] * x ** i for i in range(order + 1))
rr = rs + x
fx = f.subs(r, rr); ux = u.subs(r, rr); Dx = D.subs(r, rr)
e1 = sp.expand(sp.series(sp.together(fx * rr * sp.diff(bs, x) + (fx + ux) * bs + Dx * cs) * rr ** 2, x, 0, order).removeO())
e2 = sp.expand(sp.series(sp.together(rr * Dx * sp.diff(cs, x) - (mu_c * rr ** 2 - 2 * fx) * bs + 2 * (Dx + 1) * cs) * rr ** 2, x, 0, order).removeO())
eqs = [sp.expand(e1).coeff(x, i) for i in range(order - 1)] + [sp.expand(e2).coeff(x, i) for i in range(order - 1)]
sol = sp.solve(eqs, list(coef_b[1:order]) + list(coef_c[:1]) + list(coef_c[2:order]), dict=True)
rep('S3d two-parameter analytic family at r* (free: b(r*), c\'(r*)) through order %d' % (order - 1), len(sol) == 1,
    ' c0 = %s' % sp.factor(sol[0][coef_c[0]]) if sol else '')
if sol:
    # exponent-1 solution: p0 = 0, q1 = 1
    b_exp1 = [sp.simplify(sol[0].get(coef_b[i], coef_b[i]).subs({coef_b[0]: 0, coef_c[1]: 1})) for i in range(1, order)]
    print('    exponent-1 solution: c = x + ..., b coefficients x^1..x^%d:' % (order - 1), [sp.factor(e) for e in b_exp1])

# ---- S4 residue
res = sp.simplify(-(mur * rs ** 2 - 2 * fs) / 2 - sp.Rational(1, 3) + (mur - 2 * s) * rs ** 2 / 2)
rep('S4 residue factor -Re m_b - 1/3 + (Re mu - 2s) r*^2/2 = 0', res == 0, ' f(r*) = %s' % sp.simplify(fs))

# ---- S5 Riccati and barriers
mm = sp.Symbol('m_', real=True)
mprime = sp.simplify((cpR * B - C * bpR) / B ** 2).subs(C, mm * B)
mprime = sp.simplify(mprime)
ric = (m_ * r ** 2 - 2 * f) / (r * D) + mm * ((f + u) / (f * r) - 2 * (D + 1) / (r * D)) + D / (f * r) * mm ** 2
rep('S5a Riccati equation', sp.simplify(mprime - ric) == 0)
q = D / 2 + 3 * f
rep('S5b q = r f\'/2 + 2 f = (u + 3f)/2', sp.simplify(q - (r * sp.diff(f, r) / 2 + 2 * f)) == 0 and sp.simplify(q - (u + 3 * f) / 2) == 0)
mp = -f / q
dmp = sp.simplify(ric.subs(mm, mp) - sp.diff(mp, r))
claim = r * (m_ * (u + 3 * f) ** 2 - 24 * f * s * u) / (D * (u + 3 * f) ** 2)
rep('S5c (m - m_p)\' at m = m_p', sp.simplify(dmp - claim) == 0, ' difference: %s' % sp.simplify(dmp - claim))
b13 = sp.simplify(9 * f * r * D * ric.subs(mm, -sp.Rational(1, 3)) + (2 * D ** 2 + 18 * f * s * r ** 2 - 9 * f * m_ * r ** 2))
rep('S5d barrier at m = -1/3', b13 == 0)
rep('S5e m\' at m = 0 is (mu r^2 - 2f)/(r Delta)', sp.simplify(ric.subs(mm, 0) - (m_ * r ** 2 - 2 * f) / (r * D)) == 0)
nn = sp.Symbol('n_', real=True)
nprime = sp.simplify(-ric.subs(mm, 1 / nn) * nn ** 2)
rep('S5f n\' at n = 0 is -Delta/(f r)', sp.simplify(nprime.subs(nn, 0) + D / (f * r)) == 0)
# sign helper: m_p + 1/3 = (q - 3f)/(3q) = Delta/(6q)
rep('S5g m_p + 1/3 = Delta/(6 q)', sp.simplify(mp + sp.Rational(1, 3) - D / (6 * q)) == 0)
# flat space, mu = 0: m_p is an exact solution of the Riccati equation
rep('S5h flat, mu = 0: m = m_p solves the Riccati equation', sp.simplify(dmp.subs({s: 0, m_: 0})) == 0)

# ---- S6 Moebius
R_, F_, Q_, x_l = sp.symbols('R F Q x_lam', positive=True)
mre, mim = sp.symbols('m_re m_im', real=True)
mc = mre + sp.I * mim
Wc = R_ * (1 + 3 * mc) / (F_ + Q_ * mc)
den2 = (F_ + Q_ * mre) ** 2 + (Q_ * mim) ** 2
rep('S6a Im W = R (3f - q) Im m / |f + q m|^2', sp.simplify(sp.im(Wc) - R_ * (3 * F_ - Q_) * mim / den2) == 0)
rep('S6b Re W |f+qm|^2/R = 3q|m|^2 + (q+3f) Re m + f', sp.simplify(sp.re(Wc) * den2 / R_ - (3 * Q_ * (mre ** 2 + mim ** 2) + (Q_ + 3 * F_) * mre + F_)) == 0)
msol = sp.solve(sp.Eq(R_ * (1 + 3 * mm) / (F_ + Q_ * mm), -x_l), mm)[0]
rep('S6c root value: m + 1/3 = x (q - 3f)/(3 (3R + x q))', sp.simplify(msol + sp.Rational(1, 3) - x_l * (Q_ - 3 * F_) / (3 * (3 * R_ + x_l * Q_))) == 0)
print('ALL PASS' if ok_all else 'SOME FAIL')
