"""Thermodynamic identities used in S2 (n = 4, f = 1 + s r^2 - m/r, s >= 0).  Written 13 Nov 2026 for the S2 draft.

T1  York's reduced action I(r_h) = beta_w E(r_h) - pi r_h^2, E = R (sqrt(1 + s R^2) - sqrt(f(R))), has its saddle at
    beta_w = beta(r_h) sqrt(f(R)), and there I'' = pi r_h (1 + 3 s r_h^2) (1/(R f(R)) - 2B), B = d ln beta/dm.
T2  With dm = 1, the wall combination of the mu = 0 regular TT solution is (f b + q c)(R) = f(R) I''/(pi r_h (1+3 s r_h^2)).
T3  R_z >= r* = 3m/2, with equality only for s = 0:  r* f(r*) <= 1/(2B) for 0 <= 3 s r_h^2 < 1.
T3c (13 Nov, referee m1) 1 - 2B r* f(r*) = x(1+3x)(5+3x)/4, x = s r_h^2.
T4  (13 Nov, referee S1) the near-bolt logarithmic dressing is g = +theta ln x/(4(1+lam)) (dressing added).
Run: python s2_thermo.py
"""
import sympy as sp

r, s, R, rh, bw = sp.symbols('r s R r_h beta_w', positive=True)
m = rh * (1 + s * rh**2)
f = lambda rr: 1 + s * rr**2 - m / rr
beta = 4 * sp.pi * rh / (1 + 3 * s * rh**2)
B = (1 - 3 * s * rh**2) / (rh * (1 + 3 * s * rh**2)**2)
E = R * (sp.sqrt(1 + s * R**2) - sp.sqrt(f(R)))
I = bw * E - sp.pi * rh**2
ok = []
I1 = sp.diff(I, rh)
sol = sp.simplify(I1.subs(bw, beta * sp.sqrt(f(R))))
ok.append(('T1a saddle at beta_w = beta sqrt(f(R))', sp.simplify(sol) == 0))
I2 = sp.diff(I, rh, 2).subs(bw, beta * sp.sqrt(f(R)))
target = sp.pi * rh * (1 + 3 * s * rh**2) * (1 / (R * f(R)) - 2 * B)
ok.append(('T1b I\'\' = pi r_h (1+3 s r_h^2)(1/(R f) - 2B)', sp.simplify(I2 - target) == 0))
# T2: from the closed form f b + q c = -(2B - 1/(R f)) (R - r_h)(1 + s (R^2 + R r_h + r_h^2))/R
fbqc = -(2 * B - 1 / (R * f(R))) * (R - rh) * (1 + s * (R**2 + R * rh + rh**2)) / R
ok.append(('T2 (f b + q c)(R) = f(R) I\'\'/(pi r_h (1 + 3 s r_h^2))',
           sp.simplify(fbqc - f(R) * target / (sp.pi * rh * (1 + 3 * s * rh**2))) == 0))
# T3: with x = s r_h^2, r* f(r*) / r_h = (1+x)/2 + (27/8) x (1+x)^3 ;  1/(2B r_h) = (1+3x)^2/(2(1-3x))
x = sp.symbols('x', nonnegative=True)
rs = sp.Rational(3, 2) * m
lhs = sp.simplify((rs * f(rs) / rh).subs(s, x / rh**2))
ok.append(('T3a r* f(r*)/r_h = (1+x)/2 + 27 x (1+x)^3/8',
           sp.simplify(lhs - ((1 + x) / 2 + sp.Rational(27, 8) * x * (1 + x)**3)) == 0))
poly = sp.expand(4 * (1 + 3 * x)**2 - (1 - 3 * x) * (4 * (1 + x) + 27 * x * (1 + x)**3))   # 8 (1-3x) (RHS - LHS)
print('8(1-3x)(1/(2B r_h) - r* f(r*)/r_h) =', sp.factor(poly))
ok.append(('T3b 8(1-3x)(1/(2B r_h) - r* f(r*)/r_h) = x (3x+1)^3 (3x+5), positive for x > 0',
           sp.expand(poly - x * (3 * x + 1)**3 * (3 * x + 5)) == 0))
# T3c (added 13 Nov after the S2 referee read, item m1): 1 - 2 B r* f(r*) = x (1+3x)(5+3x)/4, no division by 1-3x
expr = sp.simplify((1 - 2 * B * rs * f(rs)).subs(s, x / rh**2))
ok.append(('T3c 1 - 2B r* f(r*) = x(1+3x)(5+3x)/4',
           sp.simplify(expr - x * (1 + 3 * x) * (5 + 3 * x) / 4) == 0))
# T4 (added 13 Nov, referee item S1): Euler-Lagrange equation of the near-bolt dressing functional
#   int [(a+g)^2 + (b+g+2xg')^2 + lam (a+b+2g+2xg')^2] dx  with  g = k ln x + g0  ->  k = (a-b)/(4(1+lam))
lam, a_, b_, k_, g0 = sp.symbols('lam a b k g0')
xs = sp.symbols('xs', positive=True)
g = sp.Function('g')(xs)
Lg = (a_ + g)**2 + (b_ + g + 2 * xs * g.diff(xs))**2 + lam * (a_ + b_ + 2 * g + 2 * xs * g.diff(xs))**2
EL = sp.diff(sp.diff(Lg, g.diff(xs)), xs) - sp.diff(Lg, g)
res = sp.expand(sp.simplify(EL.subs(g, k_ * sp.log(xs) + g0).doit()))
print('T4 Euler-Lagrange residual with g = k ln x + g0:', sp.factor(res))
ksol = sp.solve(res, k_)
ok.append(('T4 log dressing g = +theta ln x/(4(1+lam)), theta = a - b (residual -2a + 2b + 8k(1+lam))',
           sp.simplify(res - (-2 * a_ + 2 * b_ + 8 * k_ * (1 + lam))) == 0
           and len(ksol) == 1 and sp.simplify(ksol[0] - (a_ - b_) / (4 * (1 + lam))) == 0))
for name, v in ok:
    print(('[PASS] ' if v else '[FAIL] ') + name)
print(f'{sum(v for _, v in ok)} passed, {sum(not v for _, v in ok)} failed')
