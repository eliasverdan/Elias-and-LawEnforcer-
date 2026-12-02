"""Referee: the a-linear part of the engine's Hessian density, on shell, as 4 a C[b,c] r^2 + dJ/dr; find J.
Uses the engine's symbolic Reduction class only to build 2 sqrt(g) h^{ab} E_ab (the same density the engine integrates)."""
import os, sys
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', 'lms_positive_lambda_2026-10-15'))
import lms_lambda_positive_checks as eng

r = eng.r
s, M = sp.symbols('s M')
fs = 1 + s * r ** 2 - M / r
red = eng.Reduction(4, f=fs)
a, b, c = [sp.Function(k)(r) for k in 'abc']
g = red.g
h = sp.diag(a * fs, b / fs, c * g[2, 2], c * g[3, 3])
hess, norm, gauge, Pd = red.densities(h, eng.lam_s, -3 * s)
at = {x: sp.pi / 3 for x in red.th}
ang0 = sp.simplify((red.sqrtg / r ** 2).subs(at))
dens = sp.expand(sp.simplify(hess.subs(at) / ang0))
eps = sp.Symbol('eps')
# a-linear part
da = sp.expand(sp.diff(dens.subs({a: eps * a}).doit(), eps).subs(eps, 0))
aa = sp.simplify(sp.diff(dens.subs({a: eps * a}).doit(), eps, 2))
print('lapse-lapse part of the density (on shell):', aa)
C = -sp.diff(r * fs * b, r) / r ** 2 + c / r ** 2 + fs * sp.diff(c, r, 2) + (3 * fs / r + sp.diff(fs, r) / 2) * sp.diff(c, r)
rest = sp.expand(da - 4 * a * C * r ** 2)
# ansatz J = a (p1 b + p2 c + p3 c') + a' (p4 b + p5 c)
p = sp.symbols('p1:6', cls=sp.Function)
J = a * (p[0](r) * b + p[1](r) * c + p[2](r) * sp.diff(c, r)) + sp.diff(a, r) * (p[3](r) * b + p[4](r) * c)
resid = sp.expand(rest - sp.diff(J, r))
# collect coefficients of independent monomials
mons = {}
A0, A1, A2, B0, B1, C0, C1, C2 = sp.symbols('A0 A1 A2 B0 B1 C0 C1 C2')
rep = [(sp.diff(a, r, 2), A2), (sp.diff(a, r), A1), (a, A0), (sp.diff(b, r), B1), (b, B0), (sp.diff(c, r, 2), C2), (sp.diff(c, r), C1), (c, C0)]
e = resid
for old, new in rep:
    e = e.subs(old, new)
e = sp.expand(e)
poly = sp.Poly(e, A0, A1, A2, B0, B1, C0, C1, C2)
eqs = [sp.simplify(co) for co in poly.coeffs()]
# solve algebraically for p-functions from the highest-derivative equations
P1, P2, P3, P4, P5 = sp.symbols('P1:6')
sol = {}
terms = dict(zip(poly.monoms(), poly.coeffs()))
gens = poly.gens
def coef(**kw):
    mon = tuple(kw.get(str(gn), 0) for gn in gens)
    return terms.get(mon, 0)
# A2*B0: -p4 ; A2*C0: -p5 ; A1*C1: -(p3 + p5) ; A1*B0 ; A0*B1: -p1 ; A0*C2: -p3 ...
eq_p4 = coef(A2=1, B0=1); eq_p5 = coef(A2=1, C0=1); eq_p3 = coef(A0=1, C2=1); eq_p1 = coef(A0=1, B1=1)
s4 = sp.solve(eq_p4, p[3](r))[0]; s5 = sp.solve(eq_p5, p[4](r))[0]; s3 = sp.solve(eq_p3, p[2](r))[0]; s1 = sp.solve(eq_p1, p[0](r))[0]
print('p4 (a\' b):', sp.simplify(s4), '  p5 (a\' c):', sp.factor(sp.simplify(s5)), '  p3 (a c\'):', sp.factor(sp.simplify(s3)), '  p1 (a b):', sp.factor(sp.simplify(s1)))
J1 = J.subs({p[3](r): s4, p[4](r): s5, p[2](r): s3, p[0](r): s1}).doit()
resid1 = sp.expand(rest - sp.diff(J1, r))
e = resid1
for old, new in rep:
    e = e.subs(old, new)
e = sp.expand(e)
poly = sp.Poly(e, A0, A1, A2, B0, B1, C0, C1, C2)
terms = dict(zip(poly.monoms(), poly.coeffs())); gens = poly.gens
eq_p2 = coef(A0=1, C1=1)
s2 = sp.solve(sp.simplify(eq_p2), p[1](r))[0]
print('p2 (a c):', sp.factor(sp.simplify(s2)))
J2 = J1.subs(p[1](r), s2).doit()
print('remaining residual (must be 0):', sp.simplify(rest - sp.diff(J2, r)))
print('J =', sp.factor(sp.simplify(J2)))
rh = sp.Symbol('r_h', positive=True)
Jh = sp.simplify(J2.subs(M, rh * (1 + s * rh ** 2)))
print('J at the bolt (f = 0):', sp.simplify(Jh.subs(r, rh)))
