"""pl_P_run.py -- variant P (asymptotic safety) of the frozen Planck-scale protocol, with its variation set and the
secondary reports S1, S2 and S3 for P.

Protocol: RESULTS_2026-09-24_planck_scale_tests.md, sections 1, 2, 5, 6 and 8.
Usage (Codex 3.12 runtime): python pl_P_run.py > ../results/pl_P_run_runN_output.txt
Record: ../results/pl_P_run.json

P.
- Boundary conditions: lam_h = lam_hs = lam_s = 0 at k_tr = M_Pl_red.
- Unknowns: y_t, y_nu, f (parametrised at Lambda) and the gauge fit.
- Conditions: M_t^pole = 172.57 GeV, n(m_R) = 1, m_nu3^min = 0.050 eV.
- Prediction: M_h.

Decision P-H.
- PASS if P is consistent and |M_h - 125.20| <= 2 x 0.11 + Delta_th(M_h).
- FAIL if P is inconsistent, or if the deviation exceeds that bound.
- INCONCLUSIVE if Delta_th(M_h) > 5 GeV.
- Delta_th = max over W1-W9 of |M_h(variant) - M_h(central)|.
- Variants without a solution are listed and excluded from Delta_th, as the 24 Sep C.1 script did.
"""
import sys, math, time
import pl_common as C
C.startup(__file__)
import numpy as np
from scipy.optimize import brentq

E, I = C.E, C.I
RT4PI = math.sqrt(4 * math.pi)
MH_T = I['Mh']
rec = dict(variants={}, S1={})
T0 = time.time()


def say(*a):
    print(*a, flush=True)


def consistency(pt, mode):
    d = pt['diag']
    f_ok = all(0.0 < v < RT4PI for v in (pt['y_ktr'][5], pt['y_mR'][5]))
    pert = bool(d['perturbative'])
    ok = f_ok and pert
    if mode == 'Q':
        ok = ok and d['PS_min_lam_h'] >= -1e-12
    return ok, dict(f_in_range=f_ok, perturbative=pert, PS_max_abs_lambda=d['PS_max_abs_lambda'],
                    PS_max_yukawa=d['PS_max_yukawa'], PS_bounded=bool(d['PS_bounded']), PS_min_lam_h=d['PS_min_lam_h'],
                    PS_min_lam_s=d['PS_min_lam_s'], PS_min_copositivity=d['PS_min_copositivity'],
                    SM_min_lambda=d['SM_min_lambda'], SM_zero_crossings_GeV=d['SM_lambda_zero_crossings_GeV'])


def summary(s):
    pt = s['point']
    if pt is None:
        return dict(ok=False, message=s['message'])
    d = pt['diag']
    return dict(ok=s['ok'], message=s['message'], nfev=s['nfev'], max_residual=float(np.nanmax(np.abs(s['res']))),
                u=[float(v) for v in s['u']], Mh=pt['Mh'], Mt=pt['Mt'], mnu=pt['mnu'], n_cond=pt['n_cond'],
                n_scale=pt['n_scale'], mR=pt['mR'], Lambda=pt['Lambda'], g=pt['g'], y_ktr=pt['y_ktr'], y_mR=pt['y_mR'],
                lam_match=float(pt['tr'].lam_match), betacond=pt['betacond'], neutrino=d['neutrino'],
                spectrum=d['spectrum'])


def show(label, s):
    pt = s['point']
    if pt is None:
        say('%-5s NO EVALUATION (%s)' % (label, s['message']))
        return
    d = pt['diag']; nu = d['neutrino']
    yk, ym = pt['y_ktr'], pt['y_mR']
    say('%-5s solved=%s (max residual %.1e, %d evaluations)  M_h = %.4f GeV  M_t = %.4f GeV  m_nu3^min = %.5f eV'
        % (label, s['ok'], float(np.nanmax(np.abs(s['res']))), s['nfev'], pt['Mh'], pt['Mt'], pt['mnu']))
    say('      m_R = %.5e  Lambda = %.5e  g = %.5f  M_N = %.4e GeV (= %.3f m_R)  n = %.6f at %s'
        % (pt['mR'], pt['Lambda'], pt['g'], nu['M_N'], nu['M_N'] / pt['mR'], pt['n_cond'], pt['n_scale']))
    say('      at k_tr: g4 %.5f  gL %.5f  gR %.5f  y_t %.5f  y_nu %.5f  f %.5f' % tuple(yk[:6]))
    say('      at m_R : g4 %.5f  gL %.5f  gR %.5f  y_t %.5f  y_nu %.5f  f %.5f  lam_h %.5f  lam_hs %.5f  lam_s %.5f'
        '  -> lam(m_R) = %+.5f' % (tuple(ym[:9]) + (float(pt['tr'].lam_match),)))


def solve_fb(cfg, guesses, point_fn=None):
    best = None
    for g in guesses:
        s = C.solve(cfg, 'P', g, point_fn=point_fn)
        if s['ok']:
            return s
        if best is None or (s['point'] is not None and (best['point'] is None or
                                                        np.nanmax(np.abs(s['res'])) < np.nanmax(np.abs(best['res'])))):
            best = s
    return best


# ------------------------------------------------------------------------------------------------------------
say('\n================ P central: quartics zero at k_tr = M_Pl_red; M_t = 172.57 GeV, n(m_R) = 1, m_nu3 = 0.050 eV ================')
cfg0 = C.cfg_pl()
G0 = [np.concatenate([C.A_GUESS_X, v]) for v in ([0.43, 0.43, 0.62], [0.42, 0.42, 0.50], [0.44, 0.45, 0.75],
                                                  [0.45, 0.46, 1.00])]
t1 = time.time()
s0 = solve_fb(cfg0, G0)
show('P', s0)
if not s0['ok']:
    say('P central: NO SOLUTION of the conditions (%s) -> P inconsistent' % s0['message'])
    rec['central'] = summary(s0)
    rec['decision'] = dict(P_H='FAIL', P='DEAD', reason='no solution')
    C.save_json('pl_P_run.json', rec)
    sys.exit(0)
ok0, cons0 = consistency(s0['point'], 'P')
say('      consistency (f in (0, sqrt(4pi)), perturbative on [M_t, k_tr]): %s  %s' % (ok0, cons0))
say('      (%.0f s)' % (time.time() - t1))
rec['central'] = summary(s0)
rec['central']['consistent'] = ok0
rec['central']['consistency'] = cons0

# ------------------------------------------------------------------------------------------------------------
say('\n================ P variation set W1-W9 ================')
VARS = [('W1a', dict(k_tr=E.MPL_RED / 10), 'k_tr = M_Pl_red/10'), ('W1b', dict(k_tr=E.MPL_RED * 10), 'k_tr = 10 M_Pl_red'),
        ('W2', dict(ps_gl=1), 'PS gauge running at one loop'),
        ('W3a', dict(match_c=1.0 / 3.0), 'matching at m_R/3'), ('W3b', dict(match_c=3.0), 'matching at 3 m_R'),
        ('W4', dict(v3=True), 's and N removed at their computed masses'),
        ('W5', dict(sm_loops=3), 'SM running at three loops'),
        ('W6a', dict(alphas=0.1171), 'alpha_s = 0.1171'), ('W6b', dict(alphas=0.1189), 'alpha_s = 0.1189'),
        ('W7a', dict(dlam=+0.00030, dyt=+0.00050), 'Buttazzo theory terms +'),
        ('W7b', dict(dlam=-0.00030, dyt=-0.00050), 'Buttazzo theory terms -'),
        ('W8', dict(mnu_target=C.MNU_TARGET_W8), 'neutrino target 0.058 eV'),
        ('W9a', dict(pl_q_ktr=(0.003, 0.003, 0.003)), 'quartics +0.003 at k_tr'),
        ('W9b', dict(pl_q_ktr=(-0.003, -0.003, -0.003)), 'quartics -0.003 at k_tr')]
dMh = {}
for (lab, kw, desc) in VARS:
    s = solve_fb(C.cfg_pl(**kw), [s0['u']] + G0)
    show(lab, s)
    say('      [%s]' % desc)
    entry = dict(desc=desc, **summary(s))
    if s['ok']:
        okv, consv = consistency(s['point'], 'P')
        entry.update(consistent=okv, consistency=consv, dMh=s['point']['Mh'] - s0['point']['Mh'])
        dMh[lab] = entry['dMh']
    else:
        dMh[lab] = float('nan')
    rec['variants'][lab] = entry
fin = {k: v for k, v in dMh.items() if np.isfinite(v)}
missing = [k for k, v in dMh.items() if not np.isfinite(v)]
D_th = max(abs(v) for v in fin.values()) if fin else float('nan')
say('\nshifts dM_h: ' + '  '.join('%s %+.3f' % (k, v) for k, v in dMh.items()))
say('Delta_th(M_h) = %.3f GeV (largest: %s); variants without a solution: %s'
    % (D_th, max(fin, key=lambda k: abs(fin[k])) if fin else '-', missing))

# ------------------------------------------------------------------------------------------------------------
Mh_c = s0['point']['Mh']
dev = abs(Mh_c - MH_T)
bound = 2 * I['sMh'] + D_th
if not ok0:
    PH = 'FAIL'
elif not np.isfinite(D_th) or D_th > 5.0:
    PH = 'INCONCLUSIVE'
elif dev <= bound:
    PH = 'PASS'
else:
    PH = 'FAIL'
PV = {'PASS': 'ALIVE', 'FAIL': 'DEAD', 'INCONCLUSIVE': 'INCONCLUSIVE'}[PH]
say('\nP-H: |M_h^pred - 125.20| = |%.4f - 125.20| = %.3f GeV against the bound 0.22 + Delta_th = %.3f GeV -> P-H %s ; P %s'
    % (Mh_c, dev, bound, PH, PV))
rec['decision'] = dict(P_H=PH, P=PV, Mh=Mh_c, dev=dev, bound=bound, Delta_th=D_th, missing_variants=missing)

# ------------------------------------------------------------------------------------------------------------
say('\n================ S1: the Dirac admixture n(m_R) (not decisive) ================')
prev = {1.0: s0['u']}
rows = {1.0: rec['central']}
for n in [1.5, 2.0, 2.5, 3.0, 0.5, 0.0]:
    ref = min(prev, key=lambda m: abs(m - n))
    g = np.array(prev[ref], float)
    g[4] = g[4] * math.sqrt(max(n, 1e-4) / max(ref, 1e-4))
    s = solve_fb(C.cfg_pl(n_target=n), [g, s0['u']])
    if s['ok']:
        prev[n] = s['u']
        say('  n = %.1f : M_h = %.4f GeV  (M_t = %.4f, m_nu3 = %.5f eV, f(m_R) = %.4f, lam(m_R) = %+.5f)'
            % (n, s['point']['Mh'], s['point']['Mt'], s['point']['mnu'], s['point']['y_mR'][5], s['point']['tr'].lam_match))
    else:
        say('  n = %.1f : no solution (%s)%s' % (n, s['message'], '; with y_nu = 0 no f gives m_nu3 = 0.050 eV' if n == 0 else ''))
    rows[n] = summary(s)
rec['S1'] = {('%.1f' % k): v for k, v in sorted(rows.items())}

# ------------------------------------------------------------------------------------------------------------
say('\n================ S2: the Standard Model alone under the same condition (not decisive) ================')
f_sm = lambda Mh: C.sm_couplings_at(I['Mt'], Mh, I['alphas'], I['MW'], E.MPL_RED)[4]
Mh_sm = brentq(f_sm, 110.0, 160.0, xtol=1e-10)
say('P_SM: M_h with lambda(M_Pl_red = 2.435e18 GeV) = 0, M_t = 172.57 GeV (two-loop SM) = %.4f GeV' % Mh_sm)
say('Delta_PS = M_h(P) - M_h(P_SM) = %+.4f GeV' % (Mh_c - Mh_sm))
rec['S2'] = dict(Mh_SM=Mh_sm, Delta_PS=Mh_c - Mh_sm)

# ------------------------------------------------------------------------------------------------------------
say('\n================ S3: left-right parity at m_R instead of unification at Lambda (not decisive) ================')
ym = s0['point']['y_mR']
v0 = [math.log(s0['point']['mR']), ym[0], 0.5 * (ym[1] + ym[2]), ym[3], ym[4], ym[5]]
s3 = solve_fb(cfg0, [v0], point_fn=C.lr_run_point)
if s3['ok']:
    p3 = s3['point']
    say('S3: solved (max residual %.1e): M_h = %.4f GeV  m_R = %.5e GeV  g4(m_R) = %.5f  gL = gR (m_R) = %.5f  '
        'm_nu3 = %.5f eV  n(m_R) = %.6f' % (float(np.max(np.abs(s3['res']))), p3['Mh'], p3['mR'], s3['u'][1], s3['u'][2],
                                           p3['mnu'], p3['n_cond']))
    say('    at k_tr: g4 %.5f gL %.5f gR %.5f y_t %.5f y_nu %.5f f %.5f ; lam(m_R) = %+.5f'
        % (tuple(p3['y_ktr'][:6]) + (float(p3['tr'].lam_match),)))
    rec['S3'] = summary(s3)
else:
    say('S3: no solution (%s)' % s3['message'])
    rec['S3'] = dict(ok=False, message=s3['message'])

say('\nSUMMARY P: M_h^pred = %.4f GeV (Delta_th %.3f GeV, bound %.3f GeV, deviation %.3f GeV) -> P-H %s, P %s ; '
    'S2 Delta_PS = %+.3f GeV ; %.0f s' % (Mh_c, D_th, bound, dev, PH, PV, Mh_c - Mh_sm, time.time() - T0))
C.save_json('pl_P_run.json', rec)
