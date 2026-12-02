"""Referee test of Lemma W (UNSTABLE.md sec. 1) with the referee's IVP solver (ufp_ivp.py; real axis, local
collocation patch across r*, renormalised segments).
 A. at mu = -fac*bound, fac in (1.0001, 1.3, 3): steps (i), (ii)/(iii), (iv) and the conclusion, incl. the
    quantitative statement  n(r) >= -2/E(r*) + Lam(r)  and  r0 <= r1 (Lam(r1) = 2/(|mu| r*^2)).
 B. the true threshold theta(R) (the zero of b(R; .)) against the bound; down-set: mu in (theta, 0) no zero of b in
    (r*, R]; mu < theta exactly one.
 C. mu ABOVE the bound (less negative), below theta: which steps of the proof fail while the conclusion still holds?
"""
import os, sys
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ufp_lib as L
import ufp_ivp as V

geoms = [(0, 1.0, 1.52), (0, 1.0, 1.6), (0, 1.0, 2.0), (0, 1.0, 4.0), (0, 1.0, 12.0), (0, 1.0, 40.0),
         (1, 0.3, 0.50), (1, 0.3, 0.55), (1, 0.3, 1.0), (1, 0.3, 2.5), (1, 0.3, 10.0), (1, 0.45, 1.2),
         (1, 0.6, 2.0), (1, 1.0, 4.0), (1, 2.0, 16.0), (0.01, 1.0, 3.0), (25.0, 0.05, 0.2)]


def Lam_fn(s, rh):
    m, f, f1 = L.geom(s, rh); rs = 1.5 * m
    return lambda x: quad(lambda z: abs(3 * m / z - 2) / (f(z) * z), rs, x, epsabs=1e-13, epsrel=1e-12, limit=200)[0]


def analyse(mu, s, rh, R, ng=1500):
    m, f, f1 = L.geom(s, rh)
    rs = 1.5 * m
    T = V.TT(mu, s, rh, R, dense=True)
    rin = np.linspace(rh, rs, ng // 3 + 2)[1:-1]
    bi, ci = T.at(rin); bi, ci = bi.real, ci.real
    mb = (mu * rin ** 2 - 2 * f(rin)) / 2
    dmin_in = np.min(ci / bi - mb)
    step_i = bool(np.all(bi > 0) and dmin_in > 0)
    bs, cs = T.at([rs]); bs, cs = bs.real[0], cs.real[0]
    d_star = cs / bs - (mu * rs ** 2 - 2 * f(rs)) / 2
    ro = np.linspace(rs, R, ng + 1)[1:]
    bo, co = T.at(ro); bo, co = bo.real, co.real
    sg = np.sign(bo)
    idx = np.where(sg <= 0)[0]
    nzeros = int(np.sum(sg[1:] != sg[:-1])) + (1 if sg[0] <= 0 else 0)
    if len(idx) == 0:
        mo = co / bo
        mbo = (mu * ro ** 2 - 2 * f(ro)) / 2
        return dict(step_i=step_i, d_star=d_star, wrap=None, nzeros=0, dmax_out=np.max(mo - mbo), dmin_in=dmin_in)
    k = idx[0]
    g = lambda r_: T.at([r_])[0].real[0]
    r0 = brentq(g, ro[k - 1] if k > 0 else rs * (1 + 1e-12), ro[k], xtol=1e-13)
    mo = co[:k] / bo[:k]
    mbo = (mu * ro[:k] ** 2 - 2 * f(ro[:k])) / 2
    dmax_out = np.max(mo - mbo) if k > 0 else -np.inf
    Lam = Lam_fn(s, rh)
    Es = -mu * rs ** 2 + 2 * f(rs)
    viol = -np.inf
    for j in range(0, k, max(1, k // 50)):
        viol = max(viol, (-2 / Es + Lam(ro[j])) - 1 / mo[j])
    target = 2 / (abs(mu) * rs ** 2)
    r1 = brentq(lambda x: Lam(x) - target, rs, R) if Lam(R) > target else None
    return dict(step_i=step_i, d_star=d_star, wrap=r0, dmax_out=dmax_out, viol=viol, r1=r1, nzeros=nzeros, dmin_in=dmin_in,
                m_after_pos=bool(np.all(co[k + 1:] / bo[k + 1:] > 0)) if k + 1 < len(bo) else True)


if __name__ == '__main__':
    print('A. Lemma W at mu = -fac * bound.  columns: geometry, bound and its two halves, mu; (i) d>0 and b>0 inside r*; d(r*); first zero r0 of b;')
    print('   r1 with Lam(r1) = 2/(|mu| r*^2) [claim r0 <= r1 < R]; (iii) max of d on (r*, r0) [claim < 0]; (iv) max of (-2/E* + Lam(r)) - n(r) [claim <= 0];')
    print('   number of zeros of b on (r*, R]; m > 0 after the zero')
    allok = True
    for (s, rh, R) in geoms:
        m, f, f1 = L.geom(s, rh); rs = 1.5 * m
        LamR = Lam_fn(s, rh)(R)
        b1, b2 = 2 / rh ** 2, 2 / (rs ** 2 * LamR)
        bound = max(b1, b2)
        for fac in (1.0001, 1.3, 3.0):
            mu = -fac * bound
            a = analyse(mu, s, rh, R)
            ok = (a['step_i'] and a['wrap'] is not None and a['dmax_out'] < 0 and a['viol'] <= 1e-9 and a['r1'] is not None
                  and a['wrap'] <= a['r1'] * (1 + 1e-9) and a['r1'] < R and a['nzeros'] == 1 and a['m_after_pos'])
            allok &= bool(ok)
            print('  s=%-5g rh=%.2f R=%6.2f r*=%.3f bound=%10.3f (2/rh^2=%.3f, 2/(r*^2 Lam_R)=%.3f) mu=%11.3f | (i) %s (min d %.2e) | d(r*)=%.1e | r0=%s r1=%s | (iii) max d=%.2e | (iv) %.1e | zeros %s | m>0 after: %s | %s'
                  % (s, rh, R, rs, bound, b1, b2, mu, a['step_i'], a['dmin_in'], a['d_star'], ('%.6f' % a['wrap']) if a['wrap'] else 'NONE',
                     ('%.6f' % a['r1']) if a.get('r1') else 'n/a', a.get('dmax_out', np.nan), a.get('viol', np.nan), a.get('nzeros'), a.get('m_after_pos'), 'OK' if ok else '*** FAIL'))
            sys.stdout.flush()
    print('A: all OK' if allok else 'A: FAILURES')

    print()
    print('B. true threshold theta(R) = zero of b(R; mu) on mu < 0, against the bound; down-set property')
    thetas = {}
    for (s, rh, R) in geoms:
        m, f, f1 = L.geom(s, rh); rs = 1.5 * m
        LamR = Lam_fn(s, rh)(R)
        bound = max(2 / rh ** 2, 2 / (rs ** 2 * LamR))
        bR = lambda mu: V.TT(mu, s, rh, R).wall()[0].real
        grid = -np.concatenate([np.logspace(np.log10(1.02 * bound), -5, 140), [0.0]])
        vals = np.array([bR(x) for x in grid])
        idx = np.where(np.sign(vals[:-1]) != np.sign(vals[1:]))[0]
        th = [brentq(bR, grid[i], grid[i + 1], xtol=1e-12) for i in idx]
        msg = ''
        if len(th) == 1:
            bad = 0
            for mu in np.concatenate([th[0] * np.array([0.999, 0.9, 0.5, 0.1, 0.01]), th[0] * np.array([1.001, 1.1, 2.0])]):
                a = analyse(mu, s, rh, R, ng=900)
                want = 0 if mu > th[0] else 1
                bad += (a['nzeros'] != want)
            msg = 'down-set check: %d violations in 8' % bad
            thetas[(s, rh, R)] = th[0]
        print('  s=%-5g rh=%.2f R=%6.2f I\'\'%s0: zeros of b(R;.) on (-1.02 bound, 0): %d  theta=%s  bound=%.4f  theta/(-bound)=%s  sign b(R;0)=%+d  %s'
              % (s, rh, R, '>' if L.d2I_sign(s, rh, R) > 0 else '<', len(th), ' '.join('%.6f' % t for t in th), bound,
                 ('%.4f' % (th[0] / -bound)) if th else '-', np.sign(vals[-1]), msg))
        sys.stdout.flush()

    print()
    print('C. mu between theta and -bound (hypothesis of Lemma W fails, conclusion still true): which proof steps fail?')
    for key, th in thetas.items():
        s, rh, R = key
        m, f, f1 = L.geom(s, rh); rs = 1.5 * m
        LamR = Lam_fn(s, rh)(R)
        b1, b2 = 2 / rh ** 2, 2 / (rs ** 2 * LamR)
        for mu in (1.02 * th, 0.5 * (th - max(b1, b2))):
            a = analyse(mu, s, rh, R, ng=900)
            print('  s=%-5g rh=%.2f R=%6.2f theta=%.4f bound=%.4f (2/rh^2=%.3f) mu=%9.4f [x(r_h)=%.3f]: (i) %s (min d %.2e) | r0=%s r1=%s | (iii) max d %.2e | (iv) %.1e | zeros %s'
                  % (s, rh, R, th, max(b1, b2), b1, mu, abs(mu) * rh ** 2 / 2, a['step_i'], a['dmin_in'], ('%.5f' % a['wrap']) if a['wrap'] else 'NONE',
                     ('%.5f' % a['r1']) if a.get('r1') else 'none<R', a.get('dmax_out', np.nan), a.get('viol', np.nan), a['nzeros']))
            sys.stdout.flush()
