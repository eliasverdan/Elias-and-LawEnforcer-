"""pt_A_run.py -- protocol test A (constrained spectral Pati-Salam model), sections A.2-A.5.

Central fit (two-loop PS gauge, one-loop PS Yukawa/quartic, two-loop SM, tree matching at m_R), the frozen
variation set V1-V7, the decision rules A-T and A-N, the A verdict, and the secondary model of A.5.
Non-verdict extras (reported, cannot change a verdict): self-consistent inversion scale, f in the two-loop gauge
betas, 4-loop QCD on top of V4, mixed-sign V6, Weinberg operator created at mu_m.
Usage: python pt_A_run.py  -> results/pt_A_run_runN_output.txt, results/pt_A_run.json
"""
import sys, math
import pt_engine as E
E.startup(__file__)
import numpy as np
from scipy.optimize import brentq

I = E.INPUTS
MH_T = I['Mh']
rec = dict(variants={}, extras={})


def say(*a):
    print(*a, flush=True)


def summary(r):
    keys = ['n', 'Mt', 'Mh', 'Mt_sc', 'Mh_sc', 'mR', 'Lambda', 'g', 'yt_Mt', 'lam_Mt', 'lam_match', 'gauge_residual']
    s = {k: r[k] for k in keys if k in r}
    if 'neutrino' in r:
        s['m_nu3_min_eV'] = r['neutrino']['m_nu3_min_eV']; s['M_N'] = r['neutrino']['M_N']
        s['y_nu_MN'] = r['neutrino']['y_nu_MN']; s['eta_W'] = r['neutrino']['eta_W']
    for k in ['spectrum', 'couplings_at_Lambda', 'couplings_at_matching', 'PS_min_lam_h', 'PS_min_lam_s',
              'PS_min_copositivity', 'PS_min_schur', 'PS_bounded', 'PS_max_abs_lambda', 'PS_max_yukawa', 'SM_min_lambda',
              'SM_lambda_zero_crossings_GeV', 'perturbative', 'v3']:
        if k in r:
            s[k] = r[k]
    if 'neutrino' in r:
        s['neutrino'] = r['neutrino']
    return s


def fit_variant(cfg, n0, width=0.3, label=''):
    """Re-fit n* near the central value; fall back to the full [0,3] scan if no sign change in the bracket."""
    a, b = max(0.0, n0 - width), min(3.0, n0 + width)
    ra = E.evaluate(a, cfg); rb = E.evaluate(b, cfg, ra['x'])
    if (ra['Mh'] - MH_T) * (rb['Mh'] - MH_T) < 0:
        roots, _ = E.fit_n(cfg, bracket=(a, b, ra['x']))
    else:
        say('   %s: no sign change in [%.3f, %.3f] -> full scan' % (label, a, b))
        roots, _ = E.fit_n(cfg, ngrid=np.linspace(0.0, 3.0, 31), log=lambda *x: None)
    return roots


def show(label, r):
    nu = r['neutrino']
    say('%-5s n* = %.5f  M_t^pred = %.3f GeV  (M_h = %.4f)  m_R = %.4e  Lambda = %.4e  g = %.5f  lam(m_R) = %+.5f  '
        'm_nu3^min = %.4f eV (M_N = %.3e, y_nu(M_N) = %.4f, eta_W = %.4f)' %
        (label, r['n'], r['Mt'], r['Mh'], r['mR'], r['Lambda'], r['g'], r['lam_match'], nu['m_nu3_min_eV'],
         nu['M_N'], nu['y_nu_MN'], nu['eta_W']))


# ------------------------------------------------------------------------------------------------------------
say('================ A.2 central fit ================')
cfgC = E.default_cfg()
say('inputs:', I)
tg, cg = E.targets_alpha_inv(cfgC)
say('Buttazzo couplings at mu = M_t = %.2f: %s ; alpha_i^-1 targets %s' % (I['Mt'], {k: round(v, 6) for k, v in cg.items()}, np.round(tg, 5)))
say('scan of n in [0, 3] (gauge fit converged separately for every n):')
roots, rows = E.fit_n(cfgC, ngrid=np.linspace(0.0, 3.0, 31), log=say)
rec['central_scan'] = [dict(n=r['n'], Mh=r['Mh'], Mt=r['Mt'], mR=r['mR'], Lambda=r['Lambda'], g=r['g'],
                            lam_match=r['lam_match'], yt_Mt=r['yt_Mt'], lam_Mt=r['lam_Mt']) for r in rows]
say('number of roots n* in [0,3] with M_h = %.2f: %d' % (MH_T, len(roots)))
if not roots:
    say('NO ROOT: n* does not exist in [0, 3]')
    rec['central'] = None
    E.save_json('pt_A_run.json', rec)
    sys.exit(0)
C = roots[0]
show('CENTRAL', C)
rec['central'] = summary(C)
rec['central_all_roots'] = [summary(r) for r in roots]
sp = C['spectrum']
say('heavy spectrum at mu = m_R [w = 2 m_R/gR]: w = %.4e ; M_WR = %.4e (= m_R) ; M_X = %.4e ; M_Zprime = %.4e ; '
    'M_s = sqrt(2 lam_s) w = %.4e ; M_N = f w = %.4e  (M_N/m_R = %.3f, M_s/m_R = %.3f)' %
    (sp['w'], sp['M_WR'], sp['M_X'], sp['M_Zp'], sp['M_s'], sp['M_N'], sp['M_N'] / C['mR'], sp['M_s'] / C['mR']))
say('couplings at Lambda:', {k: round(v, 5) for k, v in C['couplings_at_Lambda'].items()})
say('couplings at m_R  :', {k: round(v, 5) for k, v in C['couplings_at_matching'].items()})
say('MS-bar at mu = 172.57: y_t = %.6f  lambda = %.6f  (measured-input values: y_t = %.6f, lambda = %.6f)' %
    (C['yt_Mt'], C['lam_Mt'], cg['yt'], cg['lam']))
say('self-consistent-scale inversion (non-verdict): M_t = %.3f, M_h = %.3f at this n*' % (C['Mt_sc'], C['Mh_sc']))
say('A.2 step 5 stability:')
say('   perturbativity on [M_t, Lambda]: %s (max |lambda| PS %.3f, SM %.3f; max Yukawa PS %.3f, max y_t SM %.3f)' %
    (C['perturbative'], C['PS_max_abs_lambda'], C['SM_max_abs_lambda'], C['PS_max_yukawa'], C['SM_max_yt']))
say('   PS boundedness: min lam_h %.4f, min lam_s %.4f, min (lam_hs + sqrt(lam_h lam_s)) %.4f -> bounded %s ; '
    'min Schur complement on the PS trajectory %.4f' % (C['PS_min_lam_h'], C['PS_min_lam_s'], C['PS_min_copositivity'],
                                                       C['PS_bounded'], C['PS_min_schur']))
say('   SM segment: min lambda %.5f ; lambda zero crossings (instability scale) %s GeV' %
    (C['SM_min_lambda'], ['%.3e' % v for v in C['SM_lambda_zero_crossings_GeV']]))
say('   neutrino: %s' % C['neutrino'])

# ------------------------------------------------------------------------------------------------------------
say('\n================ A.3 variation set ================')
VARS = [('V1', dict(ps_gl=1), 'PS gauge running at one loop'),
        ('V2a', dict(match_c=1.0 / 3.0), 'matching scale mu_m = m_R/3'),
        ('V2b', dict(match_c=3.0), 'matching scale mu_m = 3 m_R'),
        ('V3', dict(v3=True), 's and N removed at M_s = sqrt(2 lam_s) w, M_N = f w'),
        ('V4', dict(sm_loops=3), 'SM running at three loops'),
        ('V5a', dict(alphas=0.1171), 'alpha_s = 0.1171'),
        ('V5b', dict(alphas=0.1189), 'alpha_s = 0.1189'),
        ('V6a', dict(dlam=+0.00030, dyt=+0.00050), 'Buttazzo (55),(57) theory terms at + extremes'),
        ('V6b', dict(dlam=-0.00030, dyt=-0.00050), 'Buttazzo (55),(57) theory terms at - extremes'),
        ('V7', dict(v7=True), 'finite one-loop gauge thresholds at m_R (implemented)')]
dMt, dnu = {}, {}
for (lab, kw, desc) in VARS:
    cfg = E.default_cfg(**kw)
    rts = fit_variant(cfg, C['n'], label=lab)
    if not rts:
        say('%-5s %s: NO ROOT in [0,3]' % (lab, desc))
        rec['variants'][lab] = dict(desc=desc, root=None)
        continue
    r = rts[0]
    show(lab, r)
    extra = ''
    if lab == 'V3':
        extra = ' | V3 thresholds: %s' % {k: (('%.4e' % v) if isinstance(v, float) else v) for k, v in r['v3'].items()}
    if lab.startswith('V2'):
        extra = ' | physical m_R = mu_m/c ; w, M_N scale with m_R'
    say('      [%s]%s' % (desc, extra))
    dMt[lab] = r['Mt'] - C['Mt']; dnu[lab] = r['neutrino']['m_nu3_min_eV'] - C['neutrino']['m_nu3_min_eV']
    rec['variants'][lab] = dict(desc=desc, **summary(r), dMt=dMt[lab], dnu=dnu[lab], n_roots=len(rts))
say('\nshifts relative to central: ' + '  '.join('%s: dM_t %+.3f, dm_nu %+.4f' % (k, dMt[k], dnu[k]) for k in dMt))
D_th_Mt = max(abs(v) for v in dMt.values())
D_th_nu = max(abs(v) for v in dnu.values())
arg_Mt = max(dMt, key=lambda k: abs(dMt[k]))
say('Delta_th(M_t) = %.3f GeV (from %s) ; Delta_th(m_nu3^min) = %.4f eV' % (D_th_Mt, arg_Mt, D_th_nu))

# ------------------------------------------------------------------------------------------------------------
say('\n================ A.4 decision rules ================')
dev = abs(C['Mt'] - 172.57)
bound = 2 * 0.29 + D_th_Mt
if not roots:
    AT = 'FAIL'
elif D_th_Mt > 5.0:
    AT = 'INCONCLUSIVE'
elif dev <= bound:
    AT = 'PASS'
else:
    AT = 'FAIL'
say('A-T: n* = %.5f in [0,3]: yes ; |M_t^pred - 172.57| = |%.3f - 172.57| = %.3f GeV vs bound 2x0.29 + Delta_th = %.3f GeV ; '
    'Delta_th(M_t) = %.3f (> 5 GeV -> INCONCLUSIVE: %s)  ->  A-T %s' % (C['n'], C['Mt'], dev, bound, D_th_Mt, D_th_Mt > 5, AT))
mnu_c = C['neutrino']['m_nu3_min_eV']
all_nu = [mnu_c] + [rec['variants'][k]['m_nu3_min_eV'] for k in rec['variants'] if rec['variants'][k].get('m_nu3_min_eV') is not None]
if mnu_c <= 0.20:
    AN = 'PASS'
elif all(v > 0.20 for v in all_nu):
    AN = 'FAIL'
else:
    AN = 'INCONCLUSIVE'
say('A-N: m_nu3^min(central) = %.4f eV vs 0.20 eV ; variants range [%.4f, %.4f] eV  ->  A-N %s' %
    (mnu_c, min(all_nu), max(all_nu), AN))
if AT == 'PASS' and AN == 'PASS':
    AV = 'ALIVE'
elif AT == 'FAIL' or AN == 'FAIL':
    AV = 'DEAD'
else:
    AV = 'INCONCLUSIVE'
say('A verdict: %s' % AV)
rec['decision'] = dict(A_T=AT, A_N=AN, A=AV, deviation=dev, bound=bound, Delta_th_Mt=D_th_Mt, Delta_th_mnu=D_th_nu,
                       argmax_Mt=arg_Mt)
E.save_json('pt_A_run.json', rec)

# ------------------------------------------------------------------------------------------------------------
say('\n================ non-verdict extras (reported only) ================')
EXTRAS = [('X_sc', dict(inversion='selfconsistent'), 'couplings read at mu = M_t^pole(n) (self-consistent scale)'),
          ('X_f2', dict(yuk2_f=True), 'f^2 included in the two-loop PS gauge betas (f^2/8, 0, f^2/4)'),
          ('X_V4q', dict(sm_loops=3, qcd4=True), 'V4 plus the 4-loop QCD term of (98)'),
          ('X_O16', dict(scalar_loops='O16'), 'O(4)xO(16) completion: all 16 real Delta components in the scalar loops'),
          ('X_V6pm', dict(dlam=+0.00030, dyt=-0.00050), 'V6 mixed signs (+lambda, -y_t)'),
          ('X_V6mp', dict(dlam=-0.00030, dyt=+0.00050), 'V6 mixed signs (-lambda, +y_t)'),
          ('X_Mh+', dict(Mh_in=I['Mh']), 'target M_h + 0.11 (experimental; fit to 125.31)'),
          ]
for (lab, kw, desc) in EXTRAS:
    cfg = E.default_cfg(**kw)
    if lab == 'X_Mh+':
        a, b = C['n'] - 0.2, C['n'] + 0.2
        ra = E.evaluate(a, cfg); rb = E.evaluate(b, cfg, ra['x'])
        nst = brentq(lambda n: E.evaluate(n, cfg, ra['x'])['Mh'] - (MH_T + 0.11), a, b, xtol=1e-9)
        r = E.evaluate(nst, cfg, ra['x'], full=True)
    else:
        rts = fit_variant(cfg, C['n'], label=lab)
        if not rts:
            say('%-7s %s: no root' % (lab, desc)); continue
        r = rts[0]
    show(lab, r)
    say('      [%s]  dM_t = %+.3f GeV' % (desc, r['Mt'] - C['Mt']))
    rec['extras'][lab] = dict(desc=desc, **summary(r), dMt=r['Mt'] - C['Mt'])
say('Weinberg operator created at mu_m with y_nu(mu_m)^2/M_N (non-verdict): m_nu3 = %.4f eV (primary %.4f eV)' %
    (C['neutrino']['m_nu3_alt_operator_at_mu_m_eV'], mnu_c))
E.save_json('pt_A_run.json', rec)

# ------------------------------------------------------------------------------------------------------------
say('\n================ A.5 secondary model: complex bidoublet + H = (10,1,3)+(6,1,1) ================')
cfgS = E.default_cfg(content='general')
CS = E.CONTENTS['general']
say('b = %s ; b_ab = %s ; s in (10,1,3): C2(s) = 9/2 g4^2 + 2 gR^2 ; boxes lam_s: 45/2 g4^4 + 18 g4^2 gR^2 + 9 gR^4, '
    'lam_hs: 3 gR^4 ; m_R = gR w/sqrt2' % (np.round(CS['b'], 5), np.round(CS['bab'], 4).tolist()))
try:
    rootsS, rowsS = E.fit_n(cfgS, ngrid=np.linspace(0.0, 3.0, 31), log=say)
except Exception as exc:
    say('secondary model fit failed:', exc)
    rootsS, rowsS = [], []
if rootsS:
    S = rootsS[0]
    show('SECOND', S)
    rec['secondary'] = summary(S)
    say('secondary (A.5, reported only): m_R = %.4e GeV, Lambda = %.4e GeV, m_nu3^min = %.4f eV (n* = %.4f)' %
        (S['mR'], S['Lambda'], S['neutrino']['m_nu3_min_eV'], S['n']))
else:
    say('secondary model: no n* in [0,3] with M_h = %.2f' % MH_T)
    if rowsS:
        rs = rowsS[0]
        rec['secondary'] = dict(no_root=True, mR=rs['mR'], Lambda=rs['Lambda'],
                                scan=[dict(n=r['n'], Mh=r['Mh'], Mt=r['Mt']) for r in rowsS])
        # neutrino mass range over n
        nus = []
        for nn in (0.5, 1.5, 3.0):
            rr = E.evaluate(nn, cfgS, full=True)
            nus.append((nn, rr['neutrino']['m_nu3_min_eV']))
        say('secondary: m_R = %.4e, Lambda = %.4e ; m_nu3^min at n = 0.5, 1.5, 3: %s eV' % (rs['mR'], rs['Lambda'], nus))
        rec['secondary']['mnu_range'] = nus
E.save_json('pt_A_run.json', rec)
say('\nSUMMARY A: A-T %s  A-N %s  A %s | n* = %.5f  M_t^pred = %.3f GeV  Delta_th(M_t) = %.3f GeV  m_nu3^min = %.4f eV '
    '| m_R = %.4e  Lambda = %.4e  g = %.5f' % (AT, AN, AV, C['n'], C['Mt'], D_th_Mt, mnu_c, C['mR'], C['Lambda'], C['g']))
