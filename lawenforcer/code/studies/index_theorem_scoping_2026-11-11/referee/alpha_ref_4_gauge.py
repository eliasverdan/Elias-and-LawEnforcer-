"""Referee: positivity of G on gauge directions (the note's check A1).

Closed form derived by the referee (one integration by parts, boundary terms vanish when xi^2/x -> 0 at the bolt and
xi(R) = 0):
    G(gauge xi) = 12 s int r^2 xi^2 / f dr + 4 (1 + lam) int ((r^2 xi)')^2 / r^2 dr       (>= 0 for lam > -1)
G1  the identity, gauge family by gauge family (polynomial, ln^j, x^sigma), relative error
G2  smallest eigenvalue of G on L2-orthonormalised gauge sets across the window, by family
"""
import sys
import numpy as np
import alpha_ref_lib as L


def closed(geo, kind, k, par, lam):
    r, R, rh = geo.r, geo.R, geo.rh
    w, w1, w2 = geo.wfun(kind, k, par)
    x = geo.x
    p = r * x * (r - R)
    p1 = x * (r - R) + r * (r - R) + r * x
    xi = p * w
    xi1 = p1 * w + p * w1
    d = 2 * r * xi + r ** 2 * xi1
    return 12 * geo.s * np.sum(geo.wr * r ** 2 * xi ** 2 / geo.f) + 4 * (1 + lam) * np.sum(geo.wr * d ** 2 / r ** 2)


for g in L.GEOMS:
    for (nq, power) in ((1000, 6), (1400, 20)):
        geo = L.Geo(*g, nq=nq, power=power)
        fams = [('poly', [('poly', k, None) for k in range(0, 40, 3)]),
                ('ln^1..4', [('log', k, j) for j in (1, 2, 3, 4) for k in (0, 3, 7)]),
                ('x^0.5,x^0.25', [('pow', k, sg) for sg in (0.5, 0.25) for k in (0, 3, 5)]),
                ('x^-0.25', [('pow', k, -0.25) for k in (0, 1, 3)]),
                ('x^-0.4', [('pow', k, -0.4) for k in (0, 1, 3)])]
        out = []
        for nm, lst in fams:
            worst = 0.0
            for (kind, k, par) in lst:
                v = [geo.gauge(kind, k, par)]
                G0, G1 = geo.gram01(v, v)
                for lam in (-0.3, -0.5, -0.75, -0.99):
                    num = G0[0, 0] + lam * G1[0, 0]
                    cf = closed(geo, kind, k, par, lam)
                    worst = max(worst, abs(num - cf) / G0[0, 0])
            out.append('%s %.1e' % (nm, worst))
        print('G1 %s nq=%d p=%d: |G - closed form| / G0, worst over family and lam: %s' % (L.tag(g), nq, power, '; '.join(out)))
        sets = [('poly 60', dict(M=60)),
                ('poly 60 + ln^1..4', dict(M=60, logs=[(1, 10), (2, 10), (3, 8), (4, 6)])),
                ('poly 60 + x^.5, x^.25', dict(M=60, pows=[(0.5, 6), (0.25, 4)])),
                ('poly 60 + x^-.25', dict(M=60, pows=[(-0.25, 4)])),
                ('all', dict(M=60, logs=[(1, 10), (2, 10), (3, 8), (4, 6)], pows=[(0.5, 6), (0.25, 4), (-0.25, 4)]))]
        for nm, kw in sets:
            W = L.orthonormalise(geo, geo.gauges(**kw))
            G0, G1 = geo.gram01(W, W)
            res = []
            for al in (-0.52, -1.0, -1.5, -1.9, -1.98, -1.989):
                w = np.linalg.eigvalsh((G0 + al / 2 * G1 + (G0 + al / 2 * G1).T) / 2)
                res.append('%.3f: %+.2e' % (al, w.min()))
            print('   G2 %s (rank %d): min eig  %s' % (nm, len(W), '  '.join(res)))
        sys.stdout.flush()
