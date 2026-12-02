"""Referee test 1: reproduce CONE.md section 2 and 3 with own code (truncation V, cone angle free and tied)."""
import sys
import numpy as np
import scipy.linalg as sla
import cone_ref_lib as L

geoms = [(0, 1.0, 1.2), (0, 1.0, 1.45), (0, 1.0, 2.0), (0, 1.0, 4.0), (1, 0.3, 0.45), (1, 0.3, 1.0), (1, 0.6, 2.0), (1, 1.0, 4.0)]
rng = np.random.default_rng(1)
worst = dict(first=0, gauge=0, york=0, bb=0)
for (s, rh, R) in geoms:
    g = L.Geom(s, rh, R)
    d1, d2 = g.d2I()
    for N in (8, 12, 16):
        V, S, Wc = L.product_with_gauge(g, N + 2, N + 2, N - 1)
        bulk, bolt = S.lin()
        worst['first'] = max(worst['first'], np.max(np.abs(bulk + bolt)) / np.max(np.abs(bolt)))
        o = L.analyse(V)
        ot = L.analyse(V, tied=True)
        worst['gauge'] = max(worst['gauge'], o['gres'])
        # York: the single constraint-surface direction, plus a random lapse
        z = o['Zs'][:, 0].copy()
        ia = V.idx('a')
        z[ia] += rng.normal(size=len(ia))
        Q = V.Q()
        val = z @ Q @ z
        dr = rh * (V.E['ch'] @ z) / 2
        rel = val / (0.5 * d2 * dr ** 2) - 1
        worst['york'] = max(worst['york'], abs(rel))
        # pure-b block
        ib = np.arange(N + 3, 2 * N + 6)
        Jb = S.J[1][:, ib]
        ref = -(g.P / 8) * Jb.T @ ((g.w * (1 + 3 * s * g.x ** 2))[:, None] * Jb)
        worst['bb'] = max(worst['bb'], np.abs(S.Q()[np.ix_(ib, ib)] - ref).max() / np.abs(ref).max())
        print('%s rh=%.2f R=%.2f I\'\'=%+.4f d1=%.1e N=%2d' % ('AdS ' if s else 'flat', rh, R, d2, d1, N))
        print(L.line('   free:', o))
        print('        York ratio - 1 = %.1e; expected inertia (+%d,-%d)' % (rel, N + 3 + (d2 > 0), N + 3 + (d2 < 0)))
        print(L.line('   tied:', ot))
        sys.stdout.flush()
print('worst: first-order %.1e, gauge residual %.1e, York %.1e, pure-b block %.1e' % (worst['first'], worst['gauge'], worst['york'], worst['bb']))
