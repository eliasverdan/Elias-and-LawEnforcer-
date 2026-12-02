"""Referee debug: x_lam on the negative axis (Riccati IVP for Phi, independent of the collocation) and the
negative-axis root for one unstable cavity."""
import sys, os
import numpy as np
from scipy.integrate import solve_ivp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from ads2_lib import Geo


def Phi_ivp(L, s, rh, R):
    M = rh * (1 + s * rh ** 2)
    f = lambda x: 1 + s * x ** 2 - M / x
    f1 = lambda x: 2 * s * x + M / x ** 2
    # P = phi'/phi:  P' = -P^2 - (2/r + f'/f) P - L/f ; regular: P(rh) = -L/f'(rh)
    e = 1e-7 * rh
    P0 = -L / f1(rh)
    sol = solve_ivp(lambda x, y: [-y[0] ** 2 - (2 / x + f1(x) / f(x)) * y[0] - L / f(x)], (rh + e, R), [P0], method='Radau', rtol=1e-10, atol=1e-12)
    return sol.y[0, -1]


s, rh, R = [float(a) for a in sys.argv[1:4]]
g = Geo(s, rh, R, 110)
g2 = Geo(s, rh, R, 180)
print('r* = %.5f, m_p = %.5f, q = %.4f' % (g.rs, g.mp, g.q))
for al in (-0.6, -1.0, -1.9):
    print('alpha', al)
    for mu in (-1e-4, -1e-2, -0.1, -1, -3, -10, -30, -100, -300, -1000, -3000):
        L = g.Lof(mu, al)
        P = Phi_ivp(L, s, rh, R)
        x_ivp = 2 * P / (-mu)
        x_col = g.x_lam(complex(mu), al).real
        b, c, _ = g.solve(mu)
        b2, c2, _ = g2.solve(mu)
        m = c[-1] / b[-1]
        m2 = c2[-1] / b2[-1]
        W = g.R * (1 + 3 * m2) / (g.fR + g.q * m2)
        print('  mu=%9.4g L=%10.4g x_ivp=%12.6g x_col=%12.6g | m(N=110)=%12.6g m(N=180)=%12.6g W=%10.5g  W+x=%10.5g' % (mu, L, x_ivp, x_col, m, m2, W, W + x_ivp))
