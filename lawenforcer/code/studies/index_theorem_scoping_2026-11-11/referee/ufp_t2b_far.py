"""Referee: far walls, where the negative eigenvalue sits within ~1e-9 of the pole theta and the T~-based real-axis
count of ufp_t2_count.py cannot resolve it.  Here the count uses the pole-free wall determinant
     D(mu) = mu R (b + 3c) - 2 Phi (f b + q c)
with (b, c) from the referee IVP solver (normalised by POSITIVE factors only, so the sign of D is meaningful on the
real axis).  Sign changes of D on (lo, -1e-7) = real roots of odd order.  Also: theta, the distance root - theta,
the argument principle for T~ with M = 2|theta| (no cap), and the engine on a logarithmic grid.
"""
import os, sys
import numpy as np
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..'))
sys.path.insert(0, os.path.join(HERE, '..', '..', 'lms_positive_lambda_2026-10-15'))
import ufp_lib as L
import ufp_ivp as V
from ufp_t2_count import winding_half
import lms_lambda_positive_checks as eng


def Dfun(mu, alpha, s, rh, R):
    m, f, f1 = L.geom(s, rh)
    lam = alpha / 2
    Lv = (-3.0 * s + mu * (-(1 + 4 * lam) / 2)) / (1 + lam)
    b, c = V.TT(mu, s, rh, R, rtol=1e-11).wall()
    b, c = b.real, c.real
    Phi = V.scalar_Phi(Lv, s, rh, R, 1e-11).real
    fR = f(R); q = R * f1(R) / 2 + 2 * fR
    return mu * R * (b + 3 * c) - 2 * Phi * (fR * b + q * c), b


def engine_log(s, rh, R, alpha):
    out = []
    for N in (60, 80):
        res, dom, fnum, Lam = eng.run_case(4, 'sph', 'b', alpha, rh, R, N=N, s=s, grid='log')
        out.append([m_['mu'] for m_ in res['phys'] if abs(m_['mu']) < 200])
    keep = [w for w in out[0] if min([abs(w - v) for v in out[1]] + [1e9]) < 1e-5 * max(1, abs(w))]
    return sorted(keep, key=lambda z: z.real)


cases = [(0, 1.0, 40.0), (0, 1.0, 150.0), (1, 0.3, 30.0), (1, 0.45, 30.0), (1, 0.55, 30.0), (0, 1.0, 12.0), (1, 0.3, 4.15032)]
for (s, rh, R) in cases:
    m, f, f1 = L.geom(s, rh)
    lo = -1.05 * 2 / rh ** 2
    grid = -np.logspace(np.log10(-lo), -7, 240)
    bR = lambda mu: V.TT(mu, s, rh, R, rtol=1e-11).wall()[0].real
    bv = np.array([bR(x) for x in grid])
    ib = np.where(np.sign(bv[:-1]) != np.sign(bv[1:]))[0]
    th = [brentq(bR, grid[i], grid[i + 1], xtol=1e-15, rtol=1e-15) for i in ib]
    print('%s s=%g rh=%.2f R=%.4f: zeros of b(R;.) on (%.4g, -1e-7): %s' % ('flat' if s == 0 else 'AdS', s, rh, R, lo, ' '.join('%.12f' % t for t in th)))
    for alpha in (-0.55, -1.95):
        dv = np.array([Dfun(x, alpha, s, rh, R)[0] for x in grid])
        idx = np.where(np.sign(dv[:-1]) != np.sign(dv[1:]))[0]
        roots = [brentq(lambda x: Dfun(x, alpha, s, rh, R)[0], grid[i], grid[i + 1], xtol=1e-15, rtol=1e-15) for i in idx]
        Mr = 2.0 * abs(th[0]) if th else 5.0
        fun = lambda z: V.Ttilde(z, alpha, s, rh, R, rtol=1e-9)
        wn, step, nev, v0, v1 = winding_half(fun, Mr)
        npole = sum(1 for t in th if abs(t) < Mr)
        try:
            ev = engine_log(s, rh, R, alpha)
            evs = ' '.join('%.9g' % z.real for z in ev[:2]) + ' (# with Re<=0: %d)' % sum(1 for z in ev if z.real <= 0)
        except Exception as e:
            evs = 'engine failed: %r' % (e,)
        print('    a=%+.2f: sign changes of D: %d, roots %s ; root - theta = %s ; arg principle M=%.4g: zeros = %.3f (winding %.3f + poles %d, max step %.2f, evals %d) ; engine (log grid, N=60/80) lowest: %s'
              % (alpha, len(roots), ' '.join('%.12f' % r_ for r_ in roots), ('%.3e' % (roots[0] - th[0])) if roots and th else 'n/a', Mr, wn + npole, wn, npole, step, nev, evs))
        sys.stdout.flush()
