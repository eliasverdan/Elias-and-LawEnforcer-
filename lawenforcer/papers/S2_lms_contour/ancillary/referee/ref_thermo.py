"""Referee: York's I'', wall value, R_z > r* factorisation, G(r*) = 0, log-dressing sign, flat cubic."""
import sympy as sp
r, s, R, rh, bw, x = sp.symbols('r s R r_h beta_w x', positive=True)
mm = rh + s*rh**3
f = lambda z: 1 + s*z**2 - mm/z
# York, derived by hand differently: differentiate in m rather than r_h, then convert
E = R*(sp.sqrt(1 + s*R**2) - sp.sqrt(f(R)))
beta = 4*sp.pi*rh/(1 + 3*s*rh**2)
I = bw*E - sp.pi*rh**2
I1 = sp.diff(I, rh)
bsol = sp.solve(sp.Eq(I1, 0), bw)[0]
print('saddle beta_w / (beta sqrt f):', sp.simplify(bsol/(beta*sp.sqrt(f(R)))))
I2 = sp.simplify(sp.diff(I, rh, 2).subs(bw, bsol))
B = sp.diff(sp.log(beta), rh)/sp.diff(mm, rh)
print('B formula:', sp.simplify(B - (1 - 3*s*rh**2)/(rh*(1 + 3*s*rh**2)**2)))
print('I\'\' formula:', sp.simplify(I2 - sp.pi*rh*(1 + 3*s*rh**2)*(1/(R*f(R)) - 2*B)))
# heat capacity sign: C = dE/dT_w, T_w = 1/(beta sqrt f(R)); check sign(C) = sign(I'') numerically on samples
Tw = 1/(beta*sp.sqrt(f(R)))
Cv = sp.diff(E, rh)/sp.diff(Tw, rh)
import random
bad = 0
for _ in range(400):
    sv = random.choice([0, random.uniform(0, 3)]); rv = random.uniform(0.1, 2); Rv = rv*random.uniform(1.01, 6)
    sub = {s: sv, rh: rv, R: Rv}
    c_ = float(Cv.subs(sub)); i_ = float(I2.subs(sub))
    if c_*i_ < 0: bad += 1
print('sign(C) != sign(I\'\') in', bad, 'of 400 samples')
# R_z > r*: independent route -- compare 2B R f(R) at R = r* with 1
rs = sp.Rational(3, 2)*mm
expr = sp.factor(sp.simplify((1 - 2*B*rs*f(rs)).subs(s, x/rh**2)))
print('1 - 2B r* f(r*) =', expr)
# Gegenueberstellung with the paper's factorisation: 8(1-3x)(1/(2B r_h) - r* f(r*)/r_h)
lhs = sp.simplify((8*(1 - 3*x)*(1/(2*B*rh) - rs*f(rs)/rh)).subs(s, x/rh**2))
print('paper factorisation residual:', sp.simplify(sp.expand(lhs) - sp.expand(x*(3*x + 1)**3*(3*x + 5))))
# G(r*) = 0 directly
X_, Y_, bb = sp.symbols('X Y bb', real=True)
mloc = sp.symbols('m', positive=True)
fl = lambda z: 1 + s*z**2 - mloc/z
rst = 3*mloc/2
mb = ((X_ + sp.I*Y_)*rst**2 - 2*fl(rst))/2
cbbar = mb*bb**2
G = -sp.re(cbbar) - bb**2/3 + (X_ - 2*s)*sp.im(cbbar)/Y_
print('G(r*):', sp.simplify(G))
# flat cubic min
rho = sp.symbols('rho', positive=True)
cub = rho**3 - 2*rho**2 - 2*rho + 6
crit = [z for z in sp.solve(sp.diff(cub, rho), rho) if z.is_real and z > 1]
print('flat cubic critical pts >1:', crit, [sp.N(cub.subs(rho, z)) for z in crit])
# log dressing sign: minimise int [(a+g)^2 + (b+g+2xg')^2 + lam (a+b+2g+2xg')^2] dx near x=0
lam, a, b, kk, g0 = sp.symbols('lam a b k g0')
xs = sp.symbols('xs', positive=True)
g = sp.Function('g')(xs)
Lg = (a + g)**2 + (b + g + 2*xs*g.diff(xs))**2 + lam*(a + b + 2*g + 2*xs*g.diff(xs))**2
EL = sp.diff(sp.diff(Lg, g.diff(xs)), xs) - sp.diff(Lg, g)
trial = kk*sp.log(xs) + g0
res = sp.simplify(sp.expand(EL.subs(g, trial).doit()))
print('EL residual with g = k ln x + g0:', sp.collect(sp.expand(res), sp.log(xs)))
ksol = sp.solve(sp.expand(res).coeff(sp.log(xs), 0), kk)
print('k solving constant part:', [sp.simplify(z) for z in ksol], ' (a - b = theta)')
