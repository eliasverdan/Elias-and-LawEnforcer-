"""Referee, ADS2.md item 6: the regular TT solution at mu = 0 in closed form (mass variation plus a radial
diffeomorphism), and hence the zero-mode radius.

Family g_m = f beta(m)^2 dtheta^2/(4 pi^2) + dr^2/f + r^2 dOmega, f = 1 + s r^2 - m/r, beta = 4 pi/f'(r_h).
h = dm * d/dm g_m + Lie_{xi d_r} g_m in mixed components (a, b, c, c):
    a = dm (2 B - 1/(r f)) + xi f'/f,   b = 2 xi' - xi f'/f + dm/(r f),   c = 2 xi/r,     B = dln(beta)/dm.
Traceless: (r^2 xi)' = -dm B r^2.  Regular at the bolt: xi(r_h) = dm/(r_h f'(r_h)) (the shift of the horizon).
Claim checked here: this (b, c) solves the TT system of PROOF.md section 1 at mu = 0 identically, and c = -b at
the bolt.  Then the wall condition f b + q c = 0 reads 2 B = 1/(R f(R)), i.e. d/dm [beta sqrt(f(R))] = 0.
"""
import sympy as sp

r, s, rh, R = sp.symbols('r s r_h R', positive=True)
m = rh * (1 + s * rh ** 2)
f = 1 + s * r ** 2 - m / r
u = 1 + 3 * s * r ** 2
D = u - 3 * f
fp = sp.diff(f, r)
# B = dln(beta)/dm, beta = 4 pi r_h/(1 + 3 s r_h^2)
B = sp.simplify(sp.diff(sp.log(rh / (1 + 3 * s * rh ** 2)), rh) / sp.diff(m, rh))
print('B =', sp.factor(B))
dm = 1
xi = (-dm * B * (r ** 3 - rh ** 3) + 3 * rh ** 2 * dm / (1 + 3 * s * rh ** 2)) / (3 * r ** 2)
a = dm * (2 * B - 1 / (r * f)) + xi * fp / f
b = 2 * sp.diff(xi, r) - xi * fp / f + dm / (r * f)
c = 2 * xi / r
print('[%s] traceless' % ('PASS' if sp.simplify(a + b + 2 * c) == 0 else 'FAIL'))
e1 = sp.simplify(sp.diff(b, r) + ((f + u) * b + D * c) / (f * r))
e2 = sp.simplify(sp.diff(c, r) - ((0 * r ** 2 - 2 * f) * b - 2 * (D + 1) * c) / (r * D))
print('[%s] b-equation residual: %s' % ('PASS' if e1 == 0 else 'FAIL', e1))
print('[%s] c-equation (mu = 0) residual: %s' % ('PASS' if e2 == 0 else 'FAIL', e2))
bh = sp.simplify(sp.limit(b, r, rh))
ch = sp.simplify(c.subs(r, rh))
print('[%s] regular at the bolt with c = -b: b(r_h) = %s, c(r_h) = %s' % ('PASS' if sp.simplify(bh + ch) == 0 else 'FAIL', sp.factor(bh), sp.factor(ch)))
q = D / 2 + 3 * f
den = sp.simplify((f * b + q * c))
claim = sp.simplify(den - (-(f / 1) * (2 * B - 1 / (r * f))) * 1)
# f b + q c  should be proportional to (2B - 1/(r f)): compute the ratio
ratio = sp.simplify(den / (2 * B - 1 / (r * f)))
print('(f b + q c)/(2B - 1/(r f)) =', sp.factor(ratio))
# closed form of the zero-mode radius: R f(R) = 1/(2B)
print('zero-mode radius:  R + s R^3 - m = 1/(2B) =', sp.factor(1 / (2 * B)))
print('flat space (s = 0): R - r_h =', sp.simplify((1 / (2 * B)).subs(s, 0)), ' -> R = 3 r_h/2')
# value of m = c/b at r* and comparison with -1/3 - s r*^2
rs = sp.Rational(3, 2) * m
print('[%s] c/b at r* equals -f(r*) = -1/3 - s r*^2' % ('PASS' if sp.simplify((c / b).subs(r, rs) + sp.Rational(1, 3) + s * rs ** 2) == 0 else 'FAIL'))
import mpmath as mp
for (sv, rhv) in ((1, 0.2), (1, 0.3), (1, 0.4), (1, 0.45), (1, 0.5), (1, 0.55), (1, 0.57), (0.05, 1.0), (4, 0.2), (4, 0.25)):
    mv = rhv * (1 + sv * rhv ** 2)
    if 1 - 3 * sv * rhv ** 2 <= 0:
        print('s=%g rh=%g: no zero-mode radius (3 s r_h^2 >= 1)' % (sv, rhv)); continue
    rhs = rhv * (1 + 3 * sv * rhv ** 2) ** 2 / (2 * (1 - 3 * sv * rhv ** 2))
    Rz = mp.findroot(lambda x: x + sv * x ** 3 - mv - rhs, 1.5 * mv * 1.1)
    print('s=%g rh=%g: r* = %.8f, closed-form zero-mode radius %.14f' % (sv, rhv, 1.5 * mv, Rz))
