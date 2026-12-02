"""Validate ufp_ivp against ufp_lib collocation (moderate mu) and the authors' integrator (comparison), with timing."""
import os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..'))
import ufp_lib as L
import ufp_ivp as V
import ads_beyond as ab
import secular as sc

worst = worst2 = worstP = 0
t0 = time.time(); n = 0
for (s, rh, R) in [(0, 1.0, 1.6), (0, 1.0, 4.0), (0, 1.0, 1.501), (1, 0.3, 1.0), (1, 0.3, 2.5), (1, 1.0, 4.0), (1, 0.45, 1.2), (0, 1.0, 1.3), (0, 1.0, 1.5)]:
    for mu in (-1e-3, -0.3, -2.0, -15.0, -60.0, complex(-1, 2), complex(-20, 5), complex(0, 3)):
        m1, b1 = V.Ttilde_parts(mu, s, rh, R); n += 1
        b, c = L.tt_wall(mu, s, rh, R, 128)
        e = abs(c / b - m1) / abs(m1)
        worst = max(worst, e)
        if abs(R - 1.5 * rh * (1 + s * rh ** 2)) > 1e-6:
            b2, c2 = ab.solve_bc(mu, s, rh, R)
            worst2 = max(worst2, abs(c2 / b2 - m1) / abs(m1))
        Lv = -3.0 * s + mu * 1.0
        P1 = V.scalar_Phi(Lv, s, rh, R)
        ph, dph = L.scalar_solve(Lv, s, rh, R, 128)
        worstP = max(worstP, abs(P1 - dph / ph) / max(abs(P1), 1e-3))
print('m(R): ivp vs collocation worst %.1e ; ivp vs authors worst %.1e ; Phi: ivp vs collocation %.1e' % (worst, worst2, worstP))
print('time per TT ivp solve: %.1f ms' % (1e3 * (time.time() - t0) / n / 3))
t0 = time.time()
for mu in (-2000.0, -20000.0):
    m1, b1 = V.Ttilde_parts(mu, 0, 1.0, 1.52)
    b2, c2 = ab.solve_bc(mu, 0, 1.0, 1.52)
    print('large |mu| = %g, flat R=1.52: m ivp %s, authors %s ; b(R) ivp %.3e authors %.3e' % (mu, m1, c2 / b2, b1.real, b2.real))
print('time %.2f s' % (time.time() - t0))
