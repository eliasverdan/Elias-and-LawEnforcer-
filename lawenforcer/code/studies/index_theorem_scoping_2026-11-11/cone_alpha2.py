"""Follow-up to cone_alpha.py: does the threshold tend to alpha = -1?
B1  index threshold with a well-resolved gauge set, as the low-resolution space grows (n = 3 ... 20)
B2  the alpha at which the reduced norm of one lapse a = (R - r)/L * exp(-x/eps) changes sign, as eps -> 0
"""
import sys
import io
import contextlib
import numpy as np
from scipy.optimize import brentq
with contextlib.redirect_stdout(io.StringIO()):
    import cone_alpha as ca

geoms = [(0, 1.0, 1.2), (0, 1.0, 2.0), (1, 1.0, 4.0), (1, 0.3, 1.0)]
grid = -np.round(np.arange(0.90, 1.60, 0.005), 3)
for (s, rh, R) in geoms:
    geo = ca.Geo(s, rh, R, nq=900, power=6)
    tag = '%s rh=%.2f R=%.2f' % ('AdS ' if s else 'flat', rh, R)
    W = ca.orthonormalise(geo, geo.gauges(40, 10, jmax=3))
    out = []
    for n in (3, 6, 12, 20):
        E0, theta = geo.low(n)
        th, wmin = ca.threshold(geo, E0, W, n + 1, grid)
        out.append('n=%d: %s' % (n, 'none' if th is None else '%.3f' % th))
    print('B1 %s (gauge rank %d): index threshold  %s' % (tag, len(W), '  '.join(out)))
    out = []
    for eps in (np.inf, 1 / 3, 1 / 10, 1 / 30, 1 / 100):
        a0 = (geo.R - geo.r) / geo.L * np.exp(-geo.x / (eps * geo.L))
        h0 = [(a0, 0 * a0, 0 * a0)]

        def red(al):
            lam = al / 2
            Ghw = geo.gram(h0, W, lam)[0]
            return geo.gram(h0, h0, lam)[0, 0] - Ghw @ np.linalg.solve(geo.gram(W, W, lam), Ghw)
        try:
            root = brentq(red, -1.95, -0.55, xtol=1e-6)
            out.append('eps=%.3g: %.4f' % (eps, root))
        except ValueError:
            out.append('eps=%.3g: no sign change (%.1e, %.1e)' % (eps, red(-0.55), red(-1.95)))
    print('B2 %s: alpha at which the reduced norm of the lapse changes sign  %s' % (tag, '  '.join(out)))
    sys.stdout.flush()
