"""pl_Q_nfit_check.py -- SUPPLEMENTARY (not pre-registered as a decision): how robust is Q's pre-registered secondary
report S1, the A-style fit (n fitted to M_h = 125.20 GeV, M_t predicted; the Q run gave n* = 1.462, M_t = 173.26 GeV)?

This script was written after the Q run.
- It applies test A's rule structure to Q's boundary data. Each variant of Q's variation set W1-W8 re-fits n* to
  M_h = 125.20 GeV and recomputes M_t. Delta_th(M_t) is the largest shift.
- The A-style reading is PASS if |M_t - 172.57| <= 0.58 + Delta_th(M_t).
- Also recorded at each fit: consistency, and lam_h >= 0 on [m_R, k_tr].
- It cannot change any verdict (frozen rule 3). A test of this model would need its own frozen protocol.

Usage (Codex 3.12 runtime): python pl_Q_nfit_check.py > ../results/pl_Q_nfit_check_run1_output.txt
Record: ../results/pl_Q_nfit_check.json
"""
import sys, math, time, json
import pl_common as C
C.startup(__file__)
import numpy as np
from scipy.optimize import brentq

E, I = C.E, C.I
RT4PI = math.sqrt(4 * math.pi)
MH_T, MT_T = I['Mh'], I['Mt']
rec = dict(variants={})
T0 = time.time()


def say(*a):
    print(*a, flush=True)


qj = json.loads((C.RESULTS / 'pl_Q_run.json').read_text(encoding='utf-8'))
fit0 = qj['S1']['fits'][0]
scan = qj['S1']['scan']
say('Q run, S1 fit: n* = %.6f, M_h = %.4f, M_t = %.4f GeV' % (fit0['n'], fit0['Mh'], fit0['Mt']))
u15 = np.array(scan['1.5']['u'], float)            # the solved n = 1.5 point as the starting guess
Mt15 = scan['1.5']['Mt']


def q_at(n, kw, state):
    c = C.cfg_pl(n_target=n, **kw)
    c['Mt_in'] = state['Mt']
    s = C.solve_Q(c, state['u'])
    if not s['ok']:
        s = C.solve_Q(c, u15)
    if not s['ok']:
        raise RuntimeError('no Q solution at n = %.6f (%s)' % (n, s['message']))
    state['u'], state['Mt'], state['s'] = s['u'], s['point']['Mt'], s
    return s


def fit(kw, label):
    state = dict(u=u15.copy(), Mt=Mt15, s=None)
    h = lambda n: q_at(n, kw, state)['point']['Mh'] - MH_T
    a, b = 1.30, 1.65
    ha, hb = h(a), h(b)
    k = 0
    while ha * hb > 0 and k < 6:
        a, b = a - 0.15, b + 0.15
        ha, hb = h(a), h(b)
        k += 1
    if ha * hb > 0:
        raise RuntimeError('no sign change of M_h - 125.20 in [%.2f, %.2f]' % (a, b))
    nstar = brentq(h, a, b, xtol=1e-6)
    s = q_at(nstar, kw, state)
    pt = s['point']; d = pt['diag']
    cons = dict(f_in_range=all(0.0 < v < RT4PI for v in (pt['y_ktr'][5], pt['y_mR'][5])), perturbative=bool(d['perturbative']),
                lam_h_nonnegative=d['PS_min_lam_h'] >= -1e-12, PS_min_lam_h=d['PS_min_lam_h'], PS_min_lam_s=d['PS_min_lam_s'],
                PS_bounded=bool(d['PS_bounded']), SM_min_lambda=d['SM_min_lambda'],
                SM_zero_crossings_GeV=d['SM_lambda_zero_crossings_GeV'])
    ok = cons['f_in_range'] and cons['perturbative'] and cons['lam_h_nonnegative']
    say('%-5s n* = %.5f  M_h = %.4f  M_t = %.4f GeV  f(m_R) = %.4f  lam_s(m_R) = %+.4f  lam(m_R) = %+.5f  consistent %s  (%s)'
        % (label, nstar, pt['Mh'], pt['Mt'], pt['y_mR'][5], pt['y_mR'][8], pt['tr'].lam_match, ok, kw))
    return dict(n=nstar, Mh=pt['Mh'], Mt=pt['Mt'], consistent=ok, consistency=cons, y_mR=pt['y_mR'], y_ktr=pt['y_ktr'],
                mR=pt['mR'], Lambda=pt['Lambda'], M_N=d['neutrino']['M_N'], lam_match=float(pt['tr'].lam_match))


say('\n================ central (re-fit) ================')
cen = fit({}, 'fit')
rec['central'] = cen
VARS = [('W1a', dict(k_tr=E.MPL_RED / 10)), ('W1b', dict(k_tr=E.MPL_RED * 10)), ('W2', dict(ps_gl=1)),
        ('W3a', dict(match_c=1.0 / 3.0)), ('W3b', dict(match_c=3.0)), ('W4', dict(v3=True)), ('W5', dict(sm_loops=3)),
        ('W6a', dict(alphas=0.1171)), ('W6b', dict(alphas=0.1189)),
        ('W7a', dict(dlam=+0.00030, dyt=+0.00050)), ('W7b', dict(dlam=-0.00030, dyt=-0.00050)),
        ('W8', dict(mnu_target=C.MNU_TARGET_W8))]
say('\n================ variation set, each re-fitting n* to M_h = 125.20 GeV ================')
dMt = {}
for (lab, kw) in VARS:
    try:
        r = fit(kw, lab)
        r['dMt'] = r['Mt'] - cen['Mt']
        dMt[lab] = r['dMt']
        rec['variants'][lab] = r
    except Exception as e:
        say('%-5s no fit: %s' % (lab, e))
        dMt[lab] = float('nan')
        rec['variants'][lab] = dict(error=str(e))
fin = {k: v for k, v in dMt.items() if np.isfinite(v)}
D = max(abs(v) for v in fin.values()) if fin else float('nan')
dev = abs(cen['Mt'] - MT_T)
bound = 2 * I['sMt'] + D
read = 'INCONCLUSIVE' if (not np.isfinite(D) or D > 5.0) else ('PASS' if (cen['consistent'] and dev <= bound) else 'FAIL')
say('\nshifts dM_t: ' + '  '.join('%s %+.3f' % (k, v) for k, v in dMt.items()))
say('Delta_th(M_t) = %.3f GeV (largest %s); variants without a fit: %s'
    % (D, max(fin, key=lambda k: abs(fin[k])) if fin else '-', [k for k, v in dMt.items() if not np.isfinite(v)]))
say('A-style reading (SUPPLEMENTARY, not a verdict): |M_t - 172.57| = %.3f GeV against 0.58 + Delta_th = %.3f GeV -> %s'
    % (dev, bound, read))
rec['reading'] = dict(dev=dev, bound=bound, Delta_th=D, reading=read)
say('%.0f s' % (time.time() - T0))
C.save_json('pl_Q_nfit_check.json', rec)
