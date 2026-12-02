"""Referee: the dressed lapse (ALPHA.md section 1, the minimiser and the first remark; check A4).

Lapse a0 = (R - r)/L (theta = 1), G-orthogonalised against a rich gauge set.  Near the bolt, for the dressed vector:
  slope   d a / d ln x                      prediction theta/(4(1+lam))
  a - b                                      prediction theta (1 - 1/(2(1+lam)))   (the note's remark)
  a - b + 2 x a'                             the first-order change of the proper angle N'/h, times 2:
        delta(N'/h)/(N'/h) = (a - b)/2 + x a' at the bolt.  Invariant under xi ~ x ln x.  Prediction: theta, any alpha.
Averages over 1e-9 < x/L < 1e-4.
"""
import sys
import numpy as np
import alpha_ref_lib as L

RICH = dict(M=40, logs=[(1, 10), (2, 10), (3, 8), (4, 6)], pows=[(0.5, 6), (0.25, 4)])
for g in L.GEOMS:
    geo = L.Geo(*g, nq=1200, power=10)
    W = L.orthonormalise(geo, geo.gauges(**RICH))
    a0 = (geo.R - geo.r) / geo.L
    h0 = [geo.field(a=a0)]
    da0 = -np.ones_like(geo.r) / geo.L
    G0ww, G1ww = geo.gram01(W, W); G0hw, G1hw = geo.gram01(h0, W)
    WA = np.array([w['a'] for w in W]); WB = np.array([w['b'] for w in W])
    # a' of a gauge vector: (xi F)' = xi' F + xi F', with xi = r c/2, xi' = (r c' + c)/2
    XI = np.array([geo.r * w['c'] / 2 for w in W]); XI1 = np.array([(geo.r * w['cp'] + w['c']) / 2 for w in W])
    WA1 = XI1 * geo.F + XI * geo.Fp
    sel = (geo.x / geo.L > 1e-9) & (geo.x / geo.L < 1e-4)
    out = []
    for al in (-0.6, -0.8, -0.95, -1.0, -1.05, -1.2, -1.5, -1.9):
        lam = al / 2
        co = np.linalg.solve(G0ww + lam * G1ww, (G0hw + lam * G1hw)[0])
        ad = a0 - co @ WA
        bd = -co @ WB
        ad1 = da0 - co @ WA1
        slope = np.polyfit(geo.lnx[sel], ad[sel], 1)[0]
        amb = np.mean((ad - bd)[sel])
        inv = np.mean((ad - bd + 2 * geo.x * ad1)[sel])
        out.append('%.2f: slope*4(1+lam) %.4f; a-b %.4f (pred %.4f); a-b+2xa\' %.4f' % (al, slope * 4 * (1 + lam), amb, 1 - 1 / (2 * (1 + lam)), inv))
    print('%s:\n    %s' % (L.tag(g), '\n    '.join(out)))
    sys.stdout.flush()
