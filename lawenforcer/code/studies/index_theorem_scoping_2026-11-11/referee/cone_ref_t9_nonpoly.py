"""Referee test 9: the gauge-fixed truncation ISO with NON-polynomial function spaces S for a and phi:
   'sin'  : sin(w_k (R - r)),  w_k = (k + 1/2) pi / (R - r_h)      (vanish at R, free at r_h)
   'cos'  : cos(w_k (r - r_h))                                      (vanish at R, zero slope at r_h)
York's exact tangent adjoined; M exact (polynomial) gauge directions adjoined.  Also the pure-trace count check:
negative index of G just below alpha = -1/2 equals the number of pure-trace vectors (here dim S)."""
import sys
import numpy as np
import cone_ref_lib as L
from cone_ref_lib import Gen
from cone_ref_t3_break import york_tangent


def S_fun(g, kind, k):
    R, rh = g.R, g.rh
    if kind == 'sin':
        w = (k + 0.5) * np.pi / (R - rh)
        return Gen(lambda x: np.sin(w * (R - x)), lambda x: -w * np.cos(w * (R - x)), lambda x: -w * w * np.sin(w * (R - x)))
    w = (k + 0.5) * np.pi / (R - rh)
    return Gen(lambda x: np.cos(w * (x - rh)), lambda x: -w * np.sin(w * (x - rh)), lambda x: -w * w * np.cos(w * (x - rh)))


def space(g, kind, n, M):
    S = L.Space(g)
    z = L.zero(g)
    for k in range(n + 1):
        S.add(S_fun(g, kind, k), z, z, 'a')
    for k in range(n + 1):
        S.add(z, S_fun(g, kind, k), S_fun(g, kind, k), 'y')
    b0, c0 = york_tangent(g)
    S.add(z, b0, c0, 'y')
    for k in range(M):
        S.gauge(g.poly(k), 'w')
    return S.finish()


AL = (-0.5001, -0.55, -1.2, -1.9)
for (s, rh, R) in [(0, 1.0, 1.2), (0, 1.0, 1.45), (1, 1.0, 4.0), (1, 0.3, 0.45), (0, 1.0, 2.0)]:
    g = L.Geom(s, rh, R, nq=400)
    d2 = g.d2I()[1]
    exp = 0 if d2 > 0 else 1
    print('=== %s rh=%.2f R=%.2f I2=%+.3f (%s)' % ('AdS' if s else 'flat', rh, R, d2, 'stable' if d2 > 0 else 'unstable'))
    for kind, ns in (('sin', (5, 9, 13)), ('cos', (5, 9))):
        for n in ns:
            for M in (0, n // 2, n):
                o = L.analyse(space(g, kind, n, M), alphas=AL)
                both = o['can_ok'] and all(l['nbad'] == 0 for l in o['lms'])
                print('  %-4s n=%2d M=%2d: canonical %d (ker-eig %s), Qneg %d; alpha:bad(Gneg,complex) %s %s' % (
                    kind, n, M, o['can_ok'], ' '.join('%.3g' % v for v in o['ev'][:3]), o['inertiaQ'][1],
                    ' '.join('%.4f:%d%s(%d,%d)' % (l['alpha'], l['nbad'], '' if l['nbad'] == exp else '!', l['gneg'], l['ncplx']) for l in o['lms']),
                    'BOTH' if both else ''))
                sys.stdout.flush()
