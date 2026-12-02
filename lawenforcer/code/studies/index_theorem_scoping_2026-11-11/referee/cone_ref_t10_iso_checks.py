"""Referee test 10: sanity checks of the counterexample truncation ISO.
(1) York: Q(u0 + any lapse) = (1/2) I2 (delta r_h)^2;  Q(u0, lapse) = 0;  gauge residual.
(2) the lowest LMS eigenvalue at alpha = -1 in engine units (times 16/P) against the engine values quoted in CONE.md
    (2.886267, -0.617297, -5.790579, 1.702851), for M = 0, n/2, n.
(3) the pure-trace count: negative index of G on the space at alpha = -0.5001 against dim S."""
import numpy as np
import scipy.linalg as sla
import cone_ref_lib as L
from cone_ref_t3_break import iso_space

rng = np.random.default_rng(7)
quoted = {(0, 1.0, 1.2): 2.886267, (0, 1.0, 2.0): -0.617297, (1, 0.3, 1.0): -5.790579, (1, 1.0, 4.0): 1.702851}
for (s, rh, R), q in quoted.items():
    g = L.Geom(s, rh, R)
    d2 = g.d2I()[1]
    for n in (8, 12):
        S = iso_space(g, n, M=n)
        Q = S.Q()
        iu0 = 2 * (n + 1)                                   # index of York's tangent
        ia = S.idx('a')
        z = np.zeros(S.n)
        z[iu0] = 1.0
        cross = np.max(np.abs(Q[ia, iu0])) / np.max(np.abs(Q))
        z2 = z.copy()
        z2[ia] = rng.normal(size=len(ia))
        dr = rh * S.E['ch'][iu0] / 2
        rel = (z2 @ Q @ z2) / (0.5 * d2 * dr ** 2) - 1
        iw = S.idx('w')
        gres = np.linalg.norm(Q[:, iw], 2) / np.linalg.norm(Q, 2)
        lows = []
        for M in (0, n // 2, n):
            o = L.analyse(iso_space(g, n, M=M), alphas=(-1.0,))
            mu = np.sort(o['lms'][0]['mu'].real) * 16 / g.P
            lows.append('%d: %.6f (bad %d)' % (M, mu[np.argmin(np.abs(mu - q))], o['lms'][0]['nbad']))
        Gm = S.G(-0.5001)
        print('%s rh=%.1f R=%.1f n=%d: Q(u0, lapse) %.1e; Q(u0 + random lapse)/((1/2) I2 dr_h^2) - 1 = %.1e; gauge residual %.1e; eigenvalue nearest the engine value %.6f at alpha=-1, M = %s; neg index of G at -0.5001: %d (dim S = %d)' % (
            'AdS' if s else 'flat', rh, R, n, cross, rel, gres, q, ', '.join(lows), L.inertia(Gm)[1], n + 1))
