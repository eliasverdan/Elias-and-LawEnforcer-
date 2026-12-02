"""Referee, ALPHA.md section 1: symbolic re-derivation in the near-bolt (Rindler) model.

Model: f'/f = 1/x exactly, weight r^2 -> const, c-component of the gauge direction dropped.
Gauge direction (g, g + u, 0), u = 2 x g'.  Data (a, phi, phi).
(1) DeWitt density on a gauge direction and the integration by parts.
(2) Pairing of data with gauge: source J.
(3) Box model of the note: minimiser, reduced norm, and the 2x2 reduced form on (a0, phi0).
(4) Scale-invariant model on (0, infinity): on x^(-1/2 + i tau) the reduction is a 2x2 Hermitian symbol M(tau).
(5) D dimensions: a^2 + b^2 + (D-2) c^2 + lam (a + b + (D-2) c)^2.
"""
import sympy as sp

x, lam, l = sp.symbols('x lambda ell', positive=True)
lamr = sp.symbols('lambda', real=True)
g = sp.Function('g')(x)
u = 2 * x * sp.diff(g, x)


def dens(A, B, C, lam_, D=4):
    return A ** 2 + B ** 2 + (D - 2) * C ** 2 + lam_ * (A + B + (D - 2) * C) ** 2


print('(1) density on (g, g+u, 0):')
d = sp.expand(dens(g, g + u, 0, lamr))
target = 2 * (1 + 2 * lamr) * g ** 2 + (2 + 4 * lamr) * g * u + (1 + lamr) * u ** 2
print('    equals 2(1+2lam)g^2 + (2+4lam) g u + (1+lam) u^2 :', sp.simplify(d - sp.expand(target)) == 0)
# g u = x (g^2)' ; g^2 + g u = (x g^2)'
print('    g^2 + g u - d/dx(x g^2) =', sp.simplify(g ** 2 + g * u - sp.diff(x * g ** 2, x)))
print('    so  G(gauge) = (1+lam) int u^2 + (2+4lam) [x g^2] between the ends')
for name, gg in (('ln x', sp.log(x)), ('x^-s', None)):
    if gg is not None:
        print('    g = ln x :  x g^2 -> %s at 0;  u^2 = %s (integrable)' % (sp.limit(x * gg ** 2, x, 0), sp.simplify((2 * x * sp.diff(gg, x)) ** 2)))
s = sp.symbols('s', positive=True)
print('    g = x^-s :  x g^2 = x^(1-2s), u^2 = 4 s^2 x^(-2s): both need s < 1/2 (same condition)')

print('(2) pairing of data (a, phi, phi) with the gauge direction:')
a = sp.Function('a')(x)
ph = sp.Function('phi')(x)
A, B, C = a, ph, ph
T = A + B + 2 * C
pair = A * g + B * (g + u) + lamr * T * (2 * g + u)       # C-part of the gauge direction dropped
psi = ph + lamr * T
J = a - ph - 2 * x * sp.diff(psi, x)
# pair = J g + d/dx(2 x psi g)
print('    pair - [J g + d/dx(2 x psi g)] =', sp.simplify(sp.expand(pair - J * g - sp.diff(2 * x * psi * g, x))))
print('    J = a - phi - 2 x (phi + lam T)\'   (T = a + 3 phi);  J(0) = theta = a(0) - phi(0)')

print('(3) box model of the note: constant data on (0, ell), g(ell) = 0')
th = sp.symbols('theta', real=True)
gmin = th * sp.log(x / l) / (4 * (1 + lamr))            # minimiser of (1+lam) int u^2 + 2 theta int g  (data + gauge)
Ggg = sp.integrate((1 + lamr) * (2 * x * sp.diff(gmin, x)) ** 2, (x, 0, l))
cross = 2 * th * sp.integrate(gmin, (x, 0, l))
print('    G(gauge) + 2 G(data, gauge) at the minimiser =', sp.simplify(Ggg + cross), '  [expected -theta^2 ell/(4(1+lam))]')
a0, p0 = sp.symbols('a0 phi0', real=True)
k = 1 / (4 * (1 + lamr))
form = sp.expand(dens(a0, p0, p0, lamr) - k * (a0 - p0) ** 2)
M2 = sp.Matrix([[sp.diff(form, a0, 2) / 2, sp.diff(form, a0, p0) / 2], [sp.diff(form, a0, p0) / 2, sp.diff(form, p0, 2) / 2]])
print('    (1,1) entry:', sp.factor(M2[0, 0]), '   det:', sp.factor(M2.det()))
print('    sign of the (1,1) entry changes at lam = -1/2 (alpha = -1); det changes sign at lam = -2/3 (alpha = -4/3)')

print('(4) scale-invariant model on (0, infinity); Hardy operator H J = (1/x) int_0^x J; on x^(-1/2+i tau): H = h')
tau = sp.symbols('tau', real=True)
h = 1 / (sp.Rational(1, 2) + sp.I * tau)
# reduced form = int [a^2 + 3 phi^2 + lam (a+3phi)^2] - k int (H J)^2 ;   H J = H(a - phi + 2 psi) - 2 psi
# psi = lam a + (1+3lam) phi
p = (1 + 2 * lamr) * h - 2 * lamr
q = (1 + 6 * lamr) * h - 2 * (1 + 3 * lamr)
M11 = sp.simplify(1 + lamr - k * sp.expand(p * sp.conjugate(p)))
M22 = sp.simplify(3 + 9 * lamr - k * sp.expand(q * sp.conjugate(q)))
M12 = sp.simplify(3 * lamr - k * sp.expand(sp.conjugate(p) * q))
det = sp.factor(sp.simplify(M11 * M22 - M12 * sp.conjugate(M12)))
print('    M11 =', sp.factor(M11))
print('    M22 =', sp.factor(M22))
print('    M12 =', sp.factor(M12))
print('    det =', det)
print('    M12 at lam = -1/2:', sp.factor(sp.simplify(M12.subs(lamr, -sp.Rational(1, 2)))))
print('    det at tau -> infinity:', sp.factor(sp.limit(det, tau, sp.oo)), '   det at tau = 0:', sp.factor(det.subs(tau, 0)))
print('    at lam = -1/2 the density on (a + g, g + u, 0) is', sp.factor(sp.expand(dens(a + g, g + u, 0, -sp.Rational(1, 2)))))

print('(5) D dimensions: the density on (a + g, g + u, 0) does not involve D:')
Dd = sp.symbols('D', positive=True)
print('    ', sp.factor(sp.expand(dens(a + g, g + u, 0, lamr, Dd) - dens(a + g, g + u, 0, lamr, 4))), ' (difference from D = 4)')
print('    trace reversal h.h - (1/2)(tr h)^2 is lam = -1/2 in every D; the DeWitt-degenerate value is lam = -1/D;')
print('    the 2-dimensional (tau, r) block  A^2 + B^2 + lam (A+B)^2 = (1/2)(A-B)^2 + (1/2 + lam)(A+B)^2  degenerates at lam = -1/2 in every D')
