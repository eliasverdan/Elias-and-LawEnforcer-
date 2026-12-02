"""Referee test 8: the 15 Oct engine (black box) against my cone-inclusive form.

(1) on tied fields a(r_h) = b(r_h):  engine Hessian / my Q  (claim 16/P) and engine norm / my G.
(2) on UNTIED fields: D(h) = engine(h) - (16/P) Q_cone(h) must be a quadratic form in the bolt values only.  Fit it on
    the six monomials of (a_h, b_h, c_h) and report the coefficients in units of r_h (1 + 3 s r_h^2), and the residual.
"""
import os
import sys
import numpy as np
import cone_ref_lib as L
from cone_ref_lib import RF

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', 'lms_positive_lambda_2026-10-15'))
import lms_lambda_positive_checks as eng

rng = np.random.default_rng(3)
for (s, rh, R) in [(0, 1.0, 1.2), (0, 1.0, 2.0), (1, 0.3, 1.0), (1, 1.0, 4.0)]:
    g = L.Geom(s, rh, R)
    alpha = -1.3
    sec = eng.sector(4, 'sph')
    fnum, Lam = eng.background(4, s, g.m)
    dom = eng.Domain(rh, R, 48, kind='r')
    M = sec.build(dom, alpha, Lam, fnum, horizon=0, wall=1)
    rn = dom.u1 + (dom.x + 1) * (dom.u2 - dom.u1) / 2
    deg = 6
    S = L.Space(g)
    z = L.zero(g)
    fl = []
    for k in range(deg + 1):
        pa = RF(g, (g.r - g.R) * g.poly(k), 1)
        pb = RF(g, g.poly(k), 1)
        pc = RF(g, (g.r - g.R) * g.poly(k), 0)
        S.add(pa, z, z, 'a'); fl.append((pa, z, z))
        S.add(z, pb, z, 'y'); fl.append((z, pb, z))
        S.add(z, z, pc, 'y'); fl.append((z, z, pc))
    S.finish()
    Q, G = S.Q(), S.G(alpha)
    # node values of every basis vector
    Hn = np.array([np.concatenate([np.asarray(f_(rn), float) * np.ones_like(rn) for f_ in tr]) for tr in fl]).T
    QE = Hn.T @ M['hess'] @ Hn
    GE = Hn.T @ M['norm'] @ Hn
    tie = S.E['ah'] - S.E['bh']
    import scipy.linalg as sla
    Et = sla.null_space(tie[None, :])
    rH, rG = [], []
    for _ in range(8):
        v = Et @ rng.normal(size=Et.shape[1])
        rH.append((v @ QE @ v) / (v @ Q @ v))
        rG.append((v @ GE @ v) / (v @ G @ v))
    rH, rG = np.array(rH), np.array(rG)
    # untied difference
    rows, rhs = [], []
    for _ in range(60):
        v = rng.normal(size=S.n)
        a_, b_, c_ = S.E['ah'] @ v, S.E['bh'] @ v, S.E['ch'] @ v
        rows.append([a_ * a_, a_ * b_, b_ * b_, a_ * c_, b_ * c_, c_ * c_])
        rhs.append(v @ QE @ v - (16 / g.P) * (v @ Q @ v))
    rows, rhs = np.array(rows), np.array(rhs)
    co, res, *_ = np.linalg.lstsq(rows, rhs, rcond=None)
    unit = rh * (1 + 3 * s * rh ** 2)
    resid = np.max(np.abs(rows @ co - rhs)) / np.max(np.abs(rhs))
    print('%s rh=%.1f R=%.1f: tied: engine/mine Hessian = %.9f (16/P = %.9f, spread %.1e), norm ratio %.12f (spread %.1e)' % (
        'AdS ' if s else 'flat', rh, R, rH.mean(), 16 / g.P, np.ptp(rH) / abs(rH.mean()), rG.mean(), np.ptp(rG)))
    print('      untied: engine - (16/P) Q_cone = r_h(1+3 s r_h^2) * [ %+.6f a_h^2 %+.6f a_h b_h %+.6f b_h^2 %+.6f a_h c_h %+.6f b_h c_h %+.6f c_h^2 ], fit residual %.1e' % (
        *(co / unit), resid))
    print('      for comparison, (16/P)(I_smooth - I_cone)_2 = r_h(1+3 s r_h^2) * (1/2)(a_h - b_h)(a_h + 3 b_h - 4 c_h) = [ +0.5 a^2 +1.0 ab -1.5 b^2 -2.0 ac +2.0 bc ]')
