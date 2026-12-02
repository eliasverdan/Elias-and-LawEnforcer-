"""Referee, ADS2.md: the negative eigenvalue of unstable AdS cavities from my own secular function
(pole theta of m(.;R) located first, then the root of Z = Z_lam between theta and 0), for comparison with the engine.
Also the two edge cases of Theorem B: the sign of W(0;R) - and the value of b(R;0) - along R for one small and
one large black hole (is there a radius where b(R; 0) = 0?)."""
import os
import sys
import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from ads2_lib import Geo, x_lam_ivp


def Zd(g, mu, al):
    b, c, _ = g.solve(mu)
    x = x_lam_ivp(g, mu, al)
    Zl = x * abs(g.Dl[-1]) / (6 * (3 * g.R + x * g.q) * (2 * g.s - mu))
    return (c[-1] / b[-1] + 1 / 3) / (mu - 2 * g.s) - Zl


Rz45 = 1.005584350379426
print('== negative eigenvalue from my secular function')
for (rh, R) in [(0.3, 0.6), (0.45, Rz45 * 1.005), (0.45, Rz45 * 1.03), (0.45, 2.0), (0.3, 2.0), (0.2, 0.33)]:
    g = Geo(1, rh, R, 110)
    cap = min(4000.0, (28.0 / (R - rh)) ** 2)
    xs = -np.logspace(np.log10(cap), -6, 400)
    bs = np.array([g.solve(x)[0][-1] for x in xs])
    j = np.where(np.sign(bs[:-1]) != np.sign(bs[1:]))[0]
    if len(j) == 0:
        theta = None
        lo = xs[0]
    else:
        theta = brentq(lambda x: g.solve(x)[0][-1], xs[j[-1]], xs[j[-1] + 1], xtol=1e-13)
        lo = theta * (1 - 1e-9)
    out = []
    for al in (-0.55, -1.0, -1.5, -1.95):
        try:
            root = brentq(lambda x: Zd(g, x, al), lo, -1e-9, xtol=1e-13)
            out.append('%.6f' % root)
        except ValueError:
            out.append('none(d(lo)=%.2g,d(0-)=%.2g)' % (Zd(g, lo, al), Zd(g, -1e-9, al)))
    print('   rh=%.2f R=%.5f: poles of m(.;R) on [-%.0f, 0): %d, last at %s ; root of Z = Z_lam for alpha = -0.55, -1, -1.5, -1.95: %s'
          % (rh, R, cap, len(j), theta, ', '.join(out)))
    sys.stdout.flush()

print('== mu = 0 solution along R (closed form, ads2_zero_mode.py): radius where b(R; 0) = 0')
import sympy as sp
r, s, rh = sp.symbols('r s r_h', positive=True)
m = rh * (1 + s * rh ** 2)
f = 1 + s * r ** 2 - m / r
B = (1 - 3 * s * rh ** 2) / (rh * (1 + 3 * s * rh ** 2) ** 2)
xi = (-B * (r ** 3 - rh ** 3) + 3 * rh ** 2 / (1 + 3 * s * rh ** 2)) / (3 * r ** 2)
b = sp.simplify((2 * sp.diff(xi, r) - xi * sp.diff(f, r) / f + 1 / (r * f)) * f * r ** 3)   # numerator of b
print('   numerator of b(r; mu = 0) (times f r^3):', sp.factor(b))
for (sv, rv) in ((1, 0.3), (1, 0.45), (1, 0.6), (1, 1.0), (1, 2.0), (0.05, 1.0)):
    num = sp.Poly(sp.together(b.subs({s: sv, rh: rv})).as_numer_denom()[0], r)
    roots = [complex(z) for z in num.nroots()]
    rs_ = 1.5 * rv * (1 + sv * rv ** 2)
    real = sorted(z.real for z in roots if abs(z.imag) < 1e-9 and z.real > rv * (1 + 1e-9))
    print('   s=%g rh=%g r*=%.4f: zeros of b(.;0) beyond the bolt: %s' % (sv, rv, rs_, np.round(real, 6)))
