"""Referee check R3b (CB): refit treatment (b)'s R(t) from out/cb_beta2_<k>.json (run 4) with even powers only
(V is even in h, so a1 = a3 = 0 exactly), and recompute the (b) shift of lambda at 2 mu_m from the even-only
coefficients. Light: reads JSON only.

EXPECTED OUTCOME (written before the first run): even-only residuals of the same order as the 5-term ones (1e-11 to
1e-8 of max |R|); the (b) shifts change by < 1e-4.
"""
import json
import math
import pathlib

import numpy as np

OUT = pathlib.Path(__file__).resolve().parent.parent / 'out'
for k in (0, 1, 3, 5):
    b = json.loads((OUT / f'cb_beta2_{k}.json').read_text(encoding='utf-8'))
    a = json.loads((OUT / f'cb_{k}.json').read_text(encoding='utf-8'))
    t = np.array([p['t'] for p in b['points']]); R = np.array([p['R'] / p['s'] ** 4 for p in b['points']])
    X5 = np.vstack([t ** 0, t, t ** 2, t ** 3, t ** 4]).T
    Xe = np.vstack([t ** 0, t ** 2, t ** 4]).T
    c5, *_ = np.linalg.lstsq(X5, R, rcond=None); ce, *_ = np.linalg.lstsq(Xe, R, rcond=None)
    r5 = np.max(np.abs(X5 @ c5 - R)) / np.max(np.abs(R)); re = np.max(np.abs(Xe @ ce - R)) / np.max(np.abs(R))
    line = (f'point {k}: residual 5-term {r5:.2e}, even-only {re:.2e}; (a, b, c) 5-term ({c5[0]:+.6e}, {c5[2]:+.6e}, {c5[4]:+.6e})'
            f' even ({ce[0]:+.6e}, {ce[1]:+.6e}, {ce[2]:+.6e}); a1/a {c5[1] / c5[0]:+.1e}, a3/c {c5[3] / c5[4]:+.1e}')
    row = a['scales'][1]
    if row['two'].get('lam') is not None:
        Lg = math.log(2.0); Kt, Bt = row['two']['K_eff'], row['two']['B_eff']

        def dl(aa, bb, cc):
            return 4 * (cc * Lg - 2 * Kt * bb * Lg / (4 * Bt) + Kt * Kt * aa * Lg / (4 * Bt * Bt))
        line += f'; 2 mu_m shift 5-term {dl(c5[0], c5[2], c5[4]):+.6f}, even-only {dl(ce[0], ce[1], ce[2]):+.6f}'
        line += (f'; parts at 2 mu_m: 4c L {4 * c5[4] * Lg:+.5f}, -2(K/B) b L {-2 * Kt / Bt * c5[2] * Lg:+.5f},'
                 f' (K/B)^2 a L {(Kt / Bt) ** 2 * c5[0] * Lg:+.5f} (K/B = {Kt / Bt:.2f})')
    print(line)
