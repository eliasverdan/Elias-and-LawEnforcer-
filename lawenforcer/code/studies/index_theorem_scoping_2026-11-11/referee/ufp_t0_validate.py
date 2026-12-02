"""Validate the referee collocation solver: against the closed form at mu = 0, against the authors' complex-detour
integrator (comparison only), and convergence in N."""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..'))
import ufp_lib as L
import ads_beyond as ab

print('closed form at mu=0 (ADS2 sec.5), normalised b(r_h)=1: max rel. error of (b, c) over nodes')
for (s, rh, R) in [(0, 1.0, 1.6), (0, 1.0, 4.0), (0, 1.0, 30.0), (1, 0.3, 1.0), (1, 0.3, 3.0), (1, 1.0, 4.0)]:
    m, f, f1 = L.geom(s, rh)
    for N in (48, 96):
        rr, b, c, s1, s2 = L.tt_solve(0.0, s, rh, R, N)
        B = (1 - 3 * s * rh ** 2) / (rh * (1 + 3 * s * rh ** 2) ** 2)
        xi = (-B * (rr ** 3 - rh ** 3) + 3 * rh ** 2 / (1 + 3 * s * rh ** 2)) / (3 * rr ** 2)
        xip = (-B * 3 * rr ** 2) / (3 * rr ** 2) - 2 * xi / rr
        with np.errstate(all='ignore'):
            bc = 2 * xip - xi * f1(rr) / f(rr) + 1 / (rr * f(rr))
        cc = 2 * xi / rr
        nb = -cc[-1]                           # b(r_h) = -c(r_h)
        eb = np.max(np.abs(b[:-1] - bc[:-1] / nb)) / np.max(np.abs(b)); ec = np.max(np.abs(c - cc / nb)) / np.max(np.abs(c))
        print('  s=%d rh=%.1f R=%5.1f N=%3d: err b %.1e, c %.1e; smallest sing. values %.1e, %.1e' % (s, rh, R, N, eb, ec, s1, s2))

print('against the authors\' integrator: m = c/b at the wall')
worst = 0
for (s, rh, R) in [(0, 1.0, 1.6), (0, 1.0, 4.0), (1, 0.3, 1.0), (1, 0.3, 2.5), (1, 1.0, 4.0), (1, 0.45, 1.2)]:
    for mu in (-0.3, -2.0, -15.0, -60.0, complex(-1, 2), complex(-20, 5)):
        N = 128
        b, c = L.tt_wall(mu, s, rh, R, N)
        b2, c2 = ab.solve_bc(mu, s, rh, R)
        e = abs(c / b - c2 / b2) / abs(c2 / b2)
        worst = max(worst, e)
        if e > 1e-6:
            print('   s=%d rh=%.2f R=%.2f mu=%s: mine %s authors %s rel %.1e' % (s, rh, R, mu, c / b, c2 / b2, e))
print('  worst relative difference in m(R): %.1e' % worst)
