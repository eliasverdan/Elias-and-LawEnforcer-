"""pt_C_control.py -- K2 = protocol C.0: SM engine control against Buttazzo et al.

K2 : SM two-loop running from the Buttazzo matching formulas (55),(57)-(60) at the measured masses up to
     M_Pl = 1.22e19 GeV reproduces eq. (61): lambda within 0.003, g1, g2, g3, y_t within 1 %.
C.0: SM alone with lambda(k_tr) = 0 at k_tr = M_Pl: (i) the upward run reproduces (61e) within 0.003 at the measured
     masses; (ii) the stability-type prediction M_h[lambda(M_Pl) = 0] agrees with eq. (64) within 1 GeV.
Diagnostics (non-verdict): three-loop running, y_b and y_tau included, Buttazzo's own central inputs,
the downward version of (ii).
"""
import sys, math
import pt_engine as E
E.startup(__file__)
import numpy as np
from scipy.optimize import brentq

I = E.INPUTS
rec = {}


def say(*a):
    print(*a, flush=True)


def run_up(Mt, Mh, als, MW, loops=2, qcd4=False, ybt=False, mu=E.MPL, dlam=0.0):
    c = E.buttazzo_couplings(Mt, Mh, als, MW, dlam=dlam)
    y0 = [c['g1'], c['g2'], c['g3'], c['yt'], c['lam']]
    if ybt:
        # y_b(M_t) from m_b(M_t) = 2.70 GeV (from m_b(m_b) = 4.18 GeV), y_tau(M_t) from m_tau = 1.777 GeV
        y0 += [math.sqrt(2) * 2.70 / E.V_EW, math.sqrt(2) * 1.777 / E.V_EW]
    s = E.integrate(E.sm_rhs, math.log(Mt), math.log(mu), y0, args=(loops, qcd4, ybt))
    return dict(zip(['g1', 'g2', 'g3', 'yt', 'lam'], [float(v) for v in s.y[:5, -1]]))


say('================ K2 / C.0 (i): SM couplings at M_Pl = 1.22e19 GeV ================')
cases = [('protocol inputs (M_t=172.57, M_h=125.20, a_s=0.1180, M_W=80.3692)', I['Mt'], I['Mh'], I['alphas'], I['MW']),
         ('Buttazzo central inputs (173.34, 125.15, 0.1184, 80.384)', 173.34, 125.15, 0.1184, 80.384)]
okK2 = True
for (lab, Mt, Mh, als, MW) in cases:
    ref = E.buttazzo_61(Mt, Mh, als, MW)
    say('--', lab)
    say('   eq. (61):           ' + '  '.join('%s=%.5f' % (k, ref[k]) for k in ['g1', 'g2', 'g3', 'yt', 'lam']))
    for (tag, kw) in [('2-loop (engine primary)', dict(loops=2)), ('3-loop (V4 set)', dict(loops=3)),
                      ('3-loop + 4-loop QCD', dict(loops=3, qcd4=True)), ('2-loop + y_b, y_tau', dict(loops=2, ybt=True))]:
        r = run_up(Mt, Mh, als, MW, **kw)
        rel = {k: r[k] / ref[k] - 1 for k in ['g1', 'g2', 'g3', 'yt']}
        dl = r['lam'] - ref['lam']
        say('   %-24s ' % tag + '  '.join('%s=%.5f' % (k, r[k]) for k in ['g1', 'g2', 'g3', 'yt', 'lam'])
            + '   rel.dev g1 %+.4f g2 %+.4f g3 %+.4f yt %+.4f ; d(lambda) %+.5f' % (rel['g1'], rel['g2'], rel['g3'], rel['yt'], dl))
        rec[lab + ' ' + tag] = dict(values=r, ref=ref, rel=rel, dlam=dl)
        if tag.startswith('2-loop (engine') and lab.startswith('protocol'):
            okK2 = all(abs(v) < 0.01 for v in rel.values()) and abs(dl) < 0.003
            rec['K2_primary'] = dict(rel=rel, dlam=dl)
say('K2 (two-loop engine at the protocol inputs; lambda within 0.003, g and y_t within 1 %%): %s' % ('PASS' if okK2 else 'FAIL'))

say('\n================ C.0 (ii): stability-type prediction, lambda(M_Pl) = 0 ================')
bound = E.buttazzo_64(I['Mt'], I['alphas'])
say('eq. (64) at M_t = %.2f, a_s = %.4f: M_h > %.3f GeV (+-0.3 theory)' % (I['Mt'], I['alphas'], bound))
out = {}
for (tag, kw) in [('2-loop (engine primary)', dict(loops=2)), ('3-loop', dict(loops=3)), ('2-loop + y_b, y_tau', dict(loops=2, ybt=True))]:
    f = lambda Mh: run_up(I['Mt'], Mh, I['alphas'], I['MW'], **kw)['lam']
    Mh0 = brentq(f, 110.0, 150.0, xtol=1e-8)
    out[tag] = Mh0
    say('   %-24s M_h[lambda(1.22e19) = 0] = %.3f GeV ; minus eq.(64) = %+.3f GeV' % (tag, Mh0, Mh0 - bound))
# downward variant: g_i and y_t at M_Pl from the measured-mass run, lambda(M_Pl) = 0, run down, invert (55),(57)
r = run_up(I['Mt'], I['Mh'], I['alphas'], I['MW'])
yk = [r['g1'], r['g2'], r['g3'], r['yt'], 0.0]
s = E.integrate(E.sm_rhs, math.log(E.MPL), math.log(I['Mt']), yk, args=(2, False))
Mh_d, Mt_d = E.invert_pole(s.y[4, -1], s.y[3, -1], I['alphas'])
say('   downward variant (g, y_t fixed at M_Pl from the measured run; lambda(M_Pl)=0): M_h = %.3f, M_t = %.3f' % (Mh_d, Mt_d))
say('   (61e) linear formula itself gives M_h[lambda=0] = %.3f GeV at these inputs' %
    (125.15 + (0.0143 + 0.0066 * (I['Mt'] - 173.34) - 0.0018 * (I['alphas'] - 0.1184) / 0.0007) / 0.0029))
ok_ii = abs(out['2-loop (engine primary)'] - bound) < 1.0
okC0 = okK2 and ok_ii
say('C.0 (i) (61e) within 0.003: %s ; (ii) M_h within 1 GeV of (64): %s  ->  C.0 %s' %
    (abs(rec['K2_primary']['dlam']) < 0.003, ok_ii, 'PASS' if okC0 else 'FAIL'))
rec['C0'] = dict(bound64=bound, Mh_lambda0=out, downward=[Mh_d, Mt_d], K2=okK2, ii=ok_ii, verdict='PASS' if okC0 else 'FAIL')
E.save_json('pt_C_control.json', rec)
