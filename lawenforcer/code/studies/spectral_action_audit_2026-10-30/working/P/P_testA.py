"""Auditor P: reproduce Test A (RESULTS_2026-09-24_predictive_tests.md) with the independent engine."""
import os, sys, math
import numpy as np
from scipy.optimize import brentq
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import P_ps_engine as E

out = []
def log(s):
    print(s, flush=True); out.append(s)

# control 1: general gauge-coefficient code reproduces the SM table
b, B = E.sm_control()
log('SM control b = %s' % np.round(b, 6))
log('SM control B =\n%s' % np.round(B, 6))
ok = np.allclose(b, [41 / 10, -19 / 6, -7]) and np.allclose(B, [[199 / 50, 27 / 10, 44 / 5], [9 / 10, 35 / 6, 12],
                                                                  [11 / 10, 9 / 2, -26]])
log('SM gauge-coefficient control PASS: %s' % ok)
for k, (bb, BB) in E.COEF.items():
    log('content %-9s b = %s   B = %s' % (k, np.round(bb, 6), np.round(BB, 6).tolist()))

# Test A: scan and fit
rows = []
for n in (0.0, 1.0, 2.0, 2.5, 3.0):
    r = E.evaluate_A(n)
    rows.append(r)
    log('n=%.2f mR=%.4e Lam=%.4e g=%.5f yt(Mt)=%.5f lam(Mt)=%.5f Mh=%.2f Mt=%.2f (selfcons Mt=%.2f)' %
        (n, r['mR'], r['Lam'], r['g'], r['yt_Mt'], r['lam_Mt'], r['Mh'], r['Mt'], r['Mt_sc']))

cache = {}
def f(n):
    r = E.evaluate_A(n); cache[n] = r
    return r['Mh'] - E.MH_IN
ns = brentq(f, 1.9, 2.1, xtol=1e-7)
r = cache[ns] if ns in cache else E.evaluate_A(ns)
log('FIT: n*=%.5f  mR=%.4e  Lam=%.4e  g=%.5f  yt(Lam)=%.4f lh=%.4f lhs=%.4f ls=%.4f  lam(mR)=%.5f' %
    (ns, r['mR'], r['Lam'], r['g'], r['yL'][0], r['yL'][3], r['yL'][4], r['yL'][5], r['lam_mR']))
log('     yt(Mt)=%.5f lam(Mt)=%.5f  Mh=%.3f  Mt(fixed mu=172.57)=%.3f  Mt(self-consistent)=%.3f' %
    (r['yt_Mt'], r['lam_Mt'], r['Mh'], r['Mt'], r['Mt_sc']))
log('RECORD: n*=1.9785 mR=3.821e13 Lam=1.222e15 g=0.5313 yt(Lam)=0.4763 lh=0.315 lhs=0.898 ls=2.258 '
    'lam(mR)=-0.0715 yt(Mt)=0.9839 Mt=181.74')

# variants: one-loop PS gauge, 3-loop SM
for lab, kw in (('PS gauge 1-loop', dict(gauge_loops=1)), ('SM 3-loop', dict(sm_loops=3))):
    cache2 = {}
    def f2(n):
        rr = E.evaluate_A(n, **kw); cache2[n] = rr
        return rr['Mh'] - E.MH_IN
    n2 = brentq(f2, 1.8, 2.2, xtol=1e-7)
    rr = cache2[n2]
    log('variant %-16s n*=%.5f Mt=%.3f (selfcons %.3f) mR=%.4e Lam=%.4e g=%.5f' %
        (lab, n2, rr['Mt'], rr['Mt_sc'], rr['mR'], rr['Lam'], rr['g']))

# control 2 (must fail): flip the sign of the SU(4) gauge term in beta_yt -> Mt must move far from 181.7
import P_ps_engine as E2
orig = E2.ps_beta
def bad_beta(t, y, coef, gauge_loops=2, has_s=True, has_N=True):
    d = orig(t, y, coef, gauge_loops, has_s, has_N)
    d[3] += 2 * E2.K * y[3] * 45.0 / 4.0 * y[0] ** 2 * 0.1     # 10% weaker SU(4) focusing in yt
    return d
E2.ps_beta = bad_beta
rb = E2.evaluate_A(ns)
E2.ps_beta = orig
log('CONTROL (10%% weaker SU(4) term in beta_yt) at n*: Mt=%.2f Mh=%.2f -> differs from 181.74 by %.2f GeV '
    '(control must move Mt by > 0.5 GeV): %s' % (rb['Mt'], rb['Mh'], rb['Mt'] - 181.74, abs(rb['Mt'] - 181.74) > 0.5))

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'P_testA_output.txt'), 'w') as fh:
    fh.write('\n'.join(out) + '\n')
