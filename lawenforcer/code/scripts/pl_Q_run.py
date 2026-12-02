"""pl_Q_run.py -- variant Q (multiple-point principle) of the frozen Planck-scale protocol, with its variation set and
the secondary reports S1, S2 and S3 for Q.

Protocol: RESULTS_2026-09-24_planck_scale_tests.md, sections 1, 3, 5, 6 and 8.
Usage (Codex 3.12 runtime): python pl_Q_run.py > ../results/pl_Q_run_runN_output.txt
Record: ../results/pl_Q_run.json

Q.
- Boundary conditions: lam_h = lam_hs = lam_s = 0 and beta_lam_h = 0 at k_tr = M_Pl_red, with A.1's one-loop PS
  beta function, i.e. 6 y_t^4 + 2 y_nu^4 = (3/8)[2 gL^4 + 2 gR^4 + (gL^2 + gR^2)^2].
- Unknowns: y_t, y_nu, f (parametrised at Lambda) and the gauge fit.
- Conditions: the beta condition, n(m_R) = 1, m_nu3^min = 0.050 eV.
- Predictions: M_t and M_h. The input couplings at mu = M_t are evaluated at the predicted M_t (self-consistent).
- Requirement (section 1): lam_h >= 0 on [m_R, k_tr], i.e. the second vacuum is a degenerate minimum.

Decision.
- Q-T: PASS if Q is consistent and |M_t - 172.57| <= 2 x 0.29 + Delta_th(M_t); FAIL otherwise; INCONCLUSIVE if
  Delta_th(M_t) > 5 GeV.
- Q-H: the same for M_h, with 2 x 0.11 + Delta_th(M_h).
- Q: ALIVE if both PASS; DEAD if either FAILs; INCONCLUSIVE otherwise.
- Delta_th is the maximum shift over W1-W8. Variants without a solution are listed and excluded.
"""
import sys, math, time, json
import pl_common as C
C.startup(__file__)
import numpy as np
from scipy.optimize import brentq, root

E, I = C.E, C.I
RT4PI = math.sqrt(4 * math.pi)
MH_T, MT_T = I['Mh'], I['Mt']
rec = dict(variants={}, S1={})
T0 = time.time()


def say(*a):
    print(*a, flush=True)


def consistency(pt):
    d = pt['diag']
    f_ok = all(0.0 < v < RT4PI for v in (pt['y_ktr'][5], pt['y_mR'][5]))
    pert = bool(d['perturbative'])
    lamh_ok = d['PS_min_lam_h'] >= -1e-12
    return (f_ok and pert and lamh_ok), dict(f_in_range=f_ok, perturbative=pert, lam_h_nonnegative=lamh_ok,
                                             PS_max_abs_lambda=d['PS_max_abs_lambda'], PS_max_yukawa=d['PS_max_yukawa'],
                                             PS_bounded=bool(d['PS_bounded']), PS_min_lam_h=d['PS_min_lam_h'],
                                             PS_min_lam_s=d['PS_min_lam_s'], PS_min_copositivity=d['PS_min_copositivity'],
                                             SM_min_lambda=d['SM_min_lambda'],
                                             SM_zero_crossings_GeV=d['SM_lambda_zero_crossings_GeV'])


def summary(s):
    pt = s['point']
    if pt is None:
        return dict(ok=False, message=s['message'])
    d = pt['diag']
    return dict(ok=s['ok'], message=s['message'], nfev=s['nfev'], max_residual=float(np.nanmax(np.abs(s['res']))),
                Mt_iterations=s.get('Mt_iterations'), Mt_in=pt['cfg']['Mt_in'], u=[float(v) for v in s['u']],
                Mh=pt['Mh'], Mt=pt['Mt'], mnu=pt['mnu'], n_cond=pt['n_cond'], n_scale=pt['n_scale'], mR=pt['mR'],
                Lambda=pt['Lambda'], g=pt['g'], y_ktr=pt['y_ktr'], y_mR=pt['y_mR'], lam_match=float(pt['tr'].lam_match),
                betacond=pt['betacond'], neutrino=d['neutrino'], spectrum=d['spectrum'])


def show(label, s):
    pt = s['point']
    if pt is None:
        say('%-5s NO EVALUATION (%s)' % (label, s['message']))
        return
    d = pt['diag']; nu = d['neutrino']
    yk, ym = pt['y_ktr'], pt['y_mR']
    say('%-5s solved=%s (max residual %.1e, %d evaluations, M_t iterations %s)  M_t = %.4f GeV  M_h = %.4f GeV  '
        'm_nu3^min = %.5f eV' % (label, s['ok'], float(np.nanmax(np.abs(s['res']))), s['nfev'], s.get('Mt_iterations'),
                                 pt['Mt'], pt['Mh'], pt['mnu']))
    say('      m_R = %.5e  Lambda = %.5e  g = %.5f  M_N = %.4e GeV (= %.3f m_R)  n = %.6f at %s  beta condition %.1e'
        % (pt['mR'], pt['Lambda'], pt['g'], nu['M_N'], nu['M_N'] / pt['mR'], pt['n_cond'], pt['n_scale'], pt['betacond']))
    say('      at k_tr: g4 %.5f  gL %.5f  gR %.5f  y_t %.5f  y_nu %.5f  f %.5f' % tuple(yk[:6]))
    say('      at m_R : g4 %.5f  gL %.5f  gR %.5f  y_t %.5f  y_nu %.5f  f %.5f  lam_h %.5f  lam_hs %.5f  lam_s %.5f'
        '  -> lam(m_R) = %+.5f' % (tuple(ym[:9]) + (float(pt['tr'].lam_match),)))


def solve_fb(cfg, guesses, point_fn=None):
    best = None
    for g in guesses:
        s = C.solve_Q(cfg, g, point_fn=point_fn)
        if s['ok']:
            return s
        if best is None or (s['point'] is not None and (best['point'] is None or
                                                        np.nanmax(np.abs(s['res'])) < np.nanmax(np.abs(best['res'])))):
            best = s
    return best


# guesses: P's central solution if available, then generic starts (y_t(k_tr) near 0.40 needs y_t(Lambda) near 0.46)
G0 = []
try:
    pj = json.loads((C.RESULTS / 'pl_P_run.json').read_text(encoding='utf-8'))
    if pj.get('central', {}).get('ok'):
        G0.append(np.array(pj['central']['u'], float))
except Exception:
    pass
G0 += [np.concatenate([C.A_GUESS_X, v]) for v in ([0.46, 0.46, 0.65], [0.45, 0.45, 0.60], [0.48, 0.48, 0.80],
                                                   [0.50, 0.50, 1.00])]

# ------------------------------------------------------------------------------------------------------------
say('\n================ Q central: quartics and beta_lam_h zero at k_tr = M_Pl_red; n(m_R) = 1, m_nu3 = 0.050 eV ================')
cfg0 = C.cfg_pl()
t1 = time.time()
s0 = solve_fb(cfg0, G0)
show('Q', s0)
if not s0['ok']:
    say('Q central: NO SOLUTION of the conditions (%s) -> Q inconsistent' % s0['message'])
    rec['central'] = summary(s0)
    rec['decision'] = dict(Q_T='FAIL', Q_H='FAIL', Q='DEAD', reason='no solution')
    C.save_json('pl_Q_run.json', rec)
    sys.exit(0)
ok0, cons0 = consistency(s0['point'])
say('      consistency (f in range, perturbative, lam_h >= 0 on [m_R, k_tr]): %s  %s' % (ok0, cons0))
say('      (%.0f s)' % (time.time() - t1))
rec['central'] = summary(s0)
rec['central']['consistent'] = ok0
rec['central']['consistency'] = cons0

# ------------------------------------------------------------------------------------------------------------
say('\n================ Q variation set W1-W8 ================')
VARS = [('W1a', dict(k_tr=E.MPL_RED / 10), 'k_tr = M_Pl_red/10'), ('W1b', dict(k_tr=E.MPL_RED * 10), 'k_tr = 10 M_Pl_red'),
        ('W2', dict(ps_gl=1), 'PS gauge running at one loop'),
        ('W3a', dict(match_c=1.0 / 3.0), 'matching at m_R/3'), ('W3b', dict(match_c=3.0), 'matching at 3 m_R'),
        ('W4', dict(v3=True), 's and N removed at their computed masses'),
        ('W5', dict(sm_loops=3), 'SM running at three loops'),
        ('W6a', dict(alphas=0.1171), 'alpha_s = 0.1171'), ('W6b', dict(alphas=0.1189), 'alpha_s = 0.1189'),
        ('W7a', dict(dlam=+0.00030, dyt=+0.00050), 'Buttazzo theory terms +'),
        ('W7b', dict(dlam=-0.00030, dyt=-0.00050), 'Buttazzo theory terms -'),
        ('W8', dict(mnu_target=C.MNU_TARGET_W8), 'neutrino target 0.058 eV')]
dMt, dMh = {}, {}
for (lab, kw, desc) in VARS:
    c = C.cfg_pl(**kw)
    c['Mt_in'] = s0['point']['Mt']
    s = solve_fb(c, [s0['u']] + G0)
    show(lab, s)
    say('      [%s]' % desc)
    entry = dict(desc=desc, **summary(s))
    if s['ok']:
        okv, consv = consistency(s['point'])
        entry.update(consistent=okv, consistency=consv, dMt=s['point']['Mt'] - s0['point']['Mt'],
                     dMh=s['point']['Mh'] - s0['point']['Mh'])
        dMt[lab], dMh[lab] = entry['dMt'], entry['dMh']
    else:
        dMt[lab] = dMh[lab] = float('nan')
    rec['variants'][lab] = entry
finT = {k: v for k, v in dMt.items() if np.isfinite(v)}
finH = {k: v for k, v in dMh.items() if np.isfinite(v)}
missing = [k for k, v in dMt.items() if not np.isfinite(v)]
DT = max(abs(v) for v in finT.values()) if finT else float('nan')
DH = max(abs(v) for v in finH.values()) if finH else float('nan')
say('\nshifts: ' + '  '.join('%s dM_t %+.3f dM_h %+.3f' % (k, dMt[k], dMh[k]) for k in dMt))
say('Delta_th(M_t) = %.3f GeV (largest %s); Delta_th(M_h) = %.3f GeV (largest %s); variants without a solution: %s'
    % (DT, max(finT, key=lambda k: abs(finT[k])) if finT else '-', DH, max(finH, key=lambda k: abs(finH[k])) if finH else '-',
       missing))

# ------------------------------------------------------------------------------------------------------------
Mt_c, Mh_c = s0['point']['Mt'], s0['point']['Mh']
devT, devH = abs(Mt_c - MT_T), abs(Mh_c - MH_T)
bT, bH = 2 * I['sMt'] + DT, 2 * I['sMh'] + DH


def rule(ok, D, dev, bound):
    if not ok:
        return 'FAIL'
    if not np.isfinite(D) or D > 5.0:
        return 'INCONCLUSIVE'
    return 'PASS' if dev <= bound else 'FAIL'


QT, QH = rule(ok0, DT, devT, bT), rule(ok0, DH, devH, bH)
QV = 'ALIVE' if (QT == 'PASS' and QH == 'PASS') else ('DEAD' if 'FAIL' in (QT, QH) else 'INCONCLUSIVE')
say('\nQ-T: |M_t^pred - 172.57| = |%.4f - 172.57| = %.3f GeV against 0.58 + Delta_th = %.3f GeV -> Q-T %s'
    % (Mt_c, devT, bT, QT))
say('Q-H: |M_h^pred - 125.20| = |%.4f - 125.20| = %.3f GeV against 0.22 + Delta_th = %.3f GeV -> Q-H %s'
    % (Mh_c, devH, bH, QH))
say('Q verdict: %s' % QV)
rec['decision'] = dict(Q_T=QT, Q_H=QH, Q=QV, Mt=Mt_c, Mh=Mh_c, devT=devT, devH=devH, boundT=bT, boundH=bH,
                       Delta_th_Mt=DT, Delta_th_Mh=DH, missing_variants=missing)

# ------------------------------------------------------------------------------------------------------------
say('\n================ S1: the Dirac admixture n(m_R) (not decisive) ================')
prev = {1.0: s0['u']}
rows = {1.0: rec['central']}
MhN = {1.0: Mh_c}
MtN = {1.0: Mt_c}


def solve_n(n, guess):
    c = C.cfg_pl(n_target=n)
    c['Mt_in'] = MtN[min(MtN, key=lambda m: abs(m - n))]
    return solve_fb(c, [guess, s0['u']])


for n in [1.5, 2.0, 2.5, 3.0, 0.5, 0.0]:
    ref = min(prev, key=lambda m: abs(m - n))
    g = np.array(prev[ref], float)
    g[4] = g[4] * math.sqrt(max(n, 1e-4) / max(ref, 1e-4))
    s = solve_n(n, g)
    if s['ok']:
        prev[n] = s['u']; MhN[n] = s['point']['Mh']; MtN[n] = s['point']['Mt']
        say('  n = %.1f : M_t = %.4f GeV  M_h = %.4f GeV  (m_nu3 = %.5f eV, f(m_R) = %.4f, y_t(k_tr) = %.5f, lam(m_R) = %+.5f)'
            % (n, s['point']['Mt'], s['point']['Mh'], s['point']['mnu'], s['point']['y_mR'][5], s['point']['y_ktr'][3],
               s['point']['tr'].lam_match))
    else:
        say('  n = %.1f : no solution (%s)%s' % (n, s['message'], '; with y_nu = 0 no f gives m_nu3 = 0.050 eV' if n == 0 else ''))
    rows[n] = summary(s)
rec['S1']['scan'] = {('%.1f' % k): v for k, v in sorted(rows.items())}
ns = sorted(MhN)
brs = [(ns[i], ns[i + 1]) for i in range(len(ns) - 1) if (MhN[ns[i]] - MH_T) * (MhN[ns[i + 1]] - MH_T) < 0]
fits = []
for (a, b) in brs:
    cache = {}

    def fun(n):
        ref = min(prev, key=lambda m: abs(m - n))
        g = np.array(prev[ref], float)
        g[4] = g[4] * math.sqrt(n / ref)
        s = solve_n(n, g)
        if not s['ok']:
            raise RuntimeError('no Q solution at n = %g' % n)
        prev[n] = s['u']; MtN[n] = s['point']['Mt']; cache[n] = s
        return s['point']['Mh'] - MH_T
    try:
        nstar = brentq(fun, a, b, xtol=1e-7)
        sst = cache.get(nstar) or C.solve_Q(C.cfg_pl(n_target=nstar), prev[nstar])
        fits.append(dict(n=nstar, Mt=sst['point']['Mt'], Mh=sst['point']['Mh'], mnu=sst['point']['mnu']))
        say('  A-style fit: n* = %.5f gives M_h = %.4f GeV and M_t(n*) = %.4f GeV' % (nstar, sst['point']['Mh'], sst['point']['Mt']))
    except Exception as e:
        say('  A-style fit in [%.1f, %.1f] failed: %s' % (a, b, e))
if not brs:
    say('  A-style fit: M_h(n) - 125.20 does not change sign on the solved grid (%s)'
        % ', '.join('%.1f: %.2f' % (k, MhN[k]) for k in ns))
rec['S1']['fits'] = fits

# ------------------------------------------------------------------------------------------------------------
say('\n================ S2: the Standard Model alone (not decisive) ================')
try:
    q0 = json.loads((C.RESULTS / 'pl_controls.json').read_text(encoding='utf-8'))['Q0']
    say('Q_SM = control Q.0 (1.22e19 GeV): M_t = %.4f GeV, M_h = %.4f GeV ; Q minus Q_SM: dM_t = %+.4f GeV, dM_h = %+.4f GeV'
        % (q0['Mt'], q0['Mh'], Mt_c - q0['Mt'], Mh_c - q0['Mh']))
    rec['S2'] = dict(Q0=q0, dMt=Mt_c - q0['Mt'], dMh=Mh_c - q0['Mh'])
except Exception as e:
    say('Q.0 record not readable: %s' % e)
    rec['S2'] = dict(error=str(e))


def Fsm(v, mu):
    y = C.sm_couplings_at(v[0], v[1], I['alphas'], I['MW'], mu)
    return [100.0 * y[4], 1.0e4 * C.sm_dlam_dt(y)]


solr = root(Fsm, [174.0, 131.0], args=(E.MPL_RED,), method='hybr', options=dict(xtol=1e-14))
say('(informational) the SM multiple-point point at the same scale M_Pl_red = 2.435e18 GeV: M_t = %.4f GeV, M_h = %.4f GeV'
    ' (%s); Q minus it: dM_t = %+.4f, dM_h = %+.4f GeV' % (solr.x[0], solr.x[1], solr.message, Mt_c - solr.x[0], Mh_c - solr.x[1]))
rec['S2']['SM_MPP_at_MPl_red'] = dict(Mt=float(solr.x[0]), Mh=float(solr.x[1]), dMt=Mt_c - float(solr.x[0]),
                                      dMh=Mh_c - float(solr.x[1]))

# ------------------------------------------------------------------------------------------------------------
say('\n================ S3: left-right parity at m_R instead of unification at Lambda (not decisive) ================')
ym = s0['point']['y_mR']
v0 = [math.log(s0['point']['mR']), ym[0], 0.5 * (ym[1] + ym[2]), ym[3], ym[4], ym[5]]
c3 = C.cfg_pl()
c3['Mt_in'] = Mt_c
s3 = solve_fb(c3, [v0], point_fn=C.lr_run_point)
if s3['ok']:
    p3 = s3['point']
    ok3, cons3 = consistency(p3)
    say('S3: solved (max residual %.1e): M_t = %.4f GeV  M_h = %.4f GeV  m_R = %.5e GeV  g4(m_R) = %.5f  gL = gR (m_R) = %.5f'
        '  m_nu3 = %.5f eV ; consistent %s' % (float(np.max(np.abs(s3['res']))), p3['Mt'], p3['Mh'], p3['mR'], s3['u'][1],
                                              s3['u'][2], p3['mnu'], ok3))
    rec['S3'] = dict(summary(s3), consistent=ok3, consistency=cons3)
else:
    say('S3: no solution (%s)' % s3['message'])
    rec['S3'] = dict(ok=False, message=s3['message'])

say('\nSUMMARY Q: M_t^pred = %.4f GeV (Delta_th %.3f, bound %.3f, deviation %.3f) Q-T %s ; M_h^pred = %.4f GeV '
    '(Delta_th %.3f, bound %.3f, deviation %.3f) Q-H %s ; Q %s ; %.0f s'
    % (Mt_c, DT, bT, devT, QT, Mh_c, DH, bH, devH, QH, QV, time.time() - T0))
C.save_json('pl_Q_run.json', rec)
