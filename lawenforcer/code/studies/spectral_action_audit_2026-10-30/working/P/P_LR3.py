"""Auditor P: reproduce LR.3 (RESULTS_2026-09-24_adjoint_parity_tests.md l.761-767): Test A pipeline with content
LR = composite + (4,2,1) + (1,3,1)_real + (1,1,3)_real + (15,1,1)_real, and LR0 = composite + (4,2,1)."""
import os, sys, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scipy.optimize import brentq
import P_ps_engine as E
E.CONTENT['LR'] = E.CONTENT['LRT'] + [(('15', '1', '1'), 0.5)]
E.COEF['LR'] = E.gauge_coeffs(E.PS, E.FERM_PS, E.CONTENT['LR'])
out = []
for c, rec in (('LR', 'n*=1.99757 Mt=182.190 mR=4.518e13 Lam=1.345e15 g=0.53447'),
               ('LR0', 'n*=1.98835 Mt=181.861 mR=4.518e13 Lam=1.138e15 g=0.53368')):
    cache = {}
    def f(n):
        r = E.evaluate_A(n, content=c); cache[n] = r
        return r['Mh'] - E.MH_IN
    ns = brentq(f, 1.9, 2.1, xtol=1e-7)
    r = cache[ns]
    s = ('%s: b=%s n*=%.5f Mt(fixed)=%.3f Mt(self-consistent)=%.3f mR=%.4e Lam=%.4e g=%.5f   [record: %s]' %
         (c, [round(x, 4) for x in E.COEF[c][0]], ns, r['Mt'], r['Mt_sc'], r['mR'], r['Lam'], r['g'], rec))
    print(s); out.append(s)
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'P_LR3_output.txt'), 'w').write('\n'.join(out) + '\n')
