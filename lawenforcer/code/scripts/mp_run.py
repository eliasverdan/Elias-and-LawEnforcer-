"""mp_run.py -- test M of the frozen protocol RESULTS_2026-09-25_mpp_parity_top_mass.md: the central fit (content LRT),
the variation set W1-W11 (section 4), the decision (section 5) and the secondary records S1-S4 (section 2)."""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import mp_common as M
M.startup(__file__)
import math, json, time
import numpy as np

E, C, J = M.E, M.C, M.J
t0 = time.time()


def say(*a):
    print(*a, flush=True)


ctrl = json.loads((M.RESULTS / 'mp_controls.json').read_text(encoding='utf-8'))
ctrl_ok = all(v['ok'] for v in ctrl['verdicts'].values())
say('controls (results/mp_controls.json): all pass = %s' % ctrl_ok)
rec = dict(controls_ok=ctrl_ok)

say('\n================ central: content LRT ================')
g0 = M.content_guess('LRT', log=say)
cen = M.fit('LRT', {}, 'central', log=say, guess=g0)
rec['central'] = cen
if 'error' in cen:
    say('central: NO FIT -> M-T FAIL by rule (no n* in [0.25, 4.0])')

say('\n================ S1: scan of the LRT model ================')
rec['S1'] = M.scan('LRT', [1.0, 1.25, 1.5, 1.75, 2.0], log=say, guess=g0)

VARS = [('W1a', 'LRT', dict(k_tr=E.MPL_RED / 10)), ('W1b', 'LRT', dict(k_tr=E.MPL_RED * 10)),
        ('W2', 'LRT', dict(ps_gl=1)), ('W3a', 'LRT', dict(match_c=1.0 / 3.0)), ('W3b', 'LRT', dict(match_c=3.0)),
        ('W4', 'LRT', dict(v3=True)), ('W5', 'LRT', dict(sm_loops=3)), ('W6a', 'LRT', dict(alphas=0.1171)),
        ('W6b', 'LRT', dict(alphas=0.1189)), ('W7a', 'LRT', dict(dlam=+0.00030, dyt=+0.00050)),
        ('W7b', 'LRT', dict(dlam=-0.00030, dyt=-0.00050)), ('W8', 'LRT', dict(mnu_target=C.MNU_TARGET_W8)),
        ('W10', 'LR0', {}), ('W11', 'LR', {})]
say('\n================ variation set: each re-fits n* to M_h = 125.20 GeV ================')
var = {}
for (lab, content, kw) in VARS:
    try:
        r = M.fit(content, kw, lab, log=say, guess=(g0 if content == 'LRT' else None))
    except Exception as ex:
        say('%-10s FAILED: %s' % (lab, ex))
        r = dict(label=lab, kw=kw, error=str(ex))
    r['content'] = content
    var[lab] = r
rec['variants'] = var

say('\n================ decision (protocol section 5) ================')
cen_ok = 'error' not in cen and cen['consistency']['consistent']
bad = [k for k, v in var.items() if 'error' in v or not v['consistency']['consistent']]
good = {k: v['Mt'] - cen['Mt'] for k, v in var.items() if k not in bad} if 'error' not in cen else {}
all_fit = {k: v['Mt'] - cen['Mt'] for k, v in var.items() if 'error' not in v} if 'error' not in cen else {}
Dth = max((abs(x) for x in good.values()), default=float('nan'))
Dth_all = max((abs(x) for x in all_fit.values()), default=float('nan'))
arg = max(good, key=lambda k: abs(good[k])) if good else '-'
say('shifts dM_t (consistent variants): ' + '  '.join('%s %+.3f' % (k, v) for k, v in good.items()))
say('excluded (inconsistent or no fit): %s' % [(k, var[k].get('error') or
                                                ''.join(x for x in 'abcd' if not var[k]['consistency'][x]))
                                               for k in bad])
say('Delta_th(M_t) = %.3f GeV (largest %s) ; S4, including inconsistent variants with a fit: %.3f GeV' % (Dth, arg, Dth_all))
if 'error' in cen:
    MT = 'FAIL'
    why = 'no n* in [0.25, 4.0] for the central content'
elif not cen_ok:
    MT = 'INCONCLUSIVE'; why = 'central fit inconsistent'
elif len(bad) > 3:
    MT = 'INCONCLUSIVE'; why = 'robustness cap exceeded (%d of 14 excluded)' % len(bad)
elif not np.isfinite(Dth) or Dth > 5.0:
    MT = 'INCONCLUSIVE'; why = 'Delta_th > 5 GeV'
else:
    dev = abs(cen['Mt'] - M.MT_EXP)
    bound = 2 * M.SMT + Dth
    if dev <= bound:
        MT = 'PASS-SHARP' if Dth <= 1.0 else 'PASS-WEAK'
    else:
        MT = 'FAIL'
    why = '|M_t - 172.57| = %.3f GeV against 2 x 0.29 + Delta_th = %.3f GeV' % (dev, bound)
VERD = 'ALIVE' if MT.startswith('PASS') else ('DEAD' if MT == 'FAIL' else 'INCONCLUSIVE')
say('M-T: %s (%s) ; M verdict: %s' % (MT, why, VERD))
rec['decision'] = dict(MT=MT, why=why, verdict=VERD, Delta_th=Dth, Delta_th_arg=arg, excluded=bad,
                       Delta_th_incl_inconsistent=Dth_all, shifts=good)

say('\n================ S3: the sibling (composite, no parity) ================')
sib = ctrl.get('sibling', {})
if 'error' not in cen and sib:
    say('sibling (K-M2): n* = %.5f, M_t = %.4f GeV ; parity model M: n* = %.5f, M_t = %.4f GeV ; '
        'M_t(M) - M_t(sibling) = %+.4f GeV' % (sib['n'], sib['Mt'], cen['n'], cen['Mt'], cen['Mt'] - sib['Mt']))
    rec['S3'] = dict(sibling_n=sib['n'], sibling_Mt=sib['Mt'], dMt=cen['Mt'] - sib['Mt'])
if 'error' not in cen:
    say('\n================ S2: diagnostics at n* ================')
    c = cen
    say('  m_R = %.5e GeV, Lambda = %.5e GeV, g = %.6f ; M_N = %.4e GeV ; m_nu3^min = %.4f eV'
        % (c['mR'], c['Lambda'], c['g'], c['M_N'], c['mnu']))
    say('  at k_tr: g4 %.5f gL %.5f gR %.5f y_t %.5f y_nu %.5f f %.5f ; n_k = %.5f ; MPP identity '
        'g_w (3/(6+2 n_k^2))^(1/4) = %.6f vs y_t(k_tr) = %.6f' % (*c['y_ktr'][:6], c['n_k'], c['yt_ktr_mpp_identity'],
                                                                   c['y_ktr'][3]))
    say('  at the matching scale: g4 %.5f gL %.5f gR %.5f y_t %.5f y_nu %.5f f %.5f lam_h %.5f lam_hs %.5f lam_s %.5f ; '
        'lam(m_R) after the Schur complement = %+.5f' % (*c['yps_m'], c['lam_match']))
    say('  consistency %s ; SM lambda zero crossings (GeV): %s' % (c['consistency'],
                                                                c['consistency']['SM_zero_crossings_GeV']))
M.save_json('mp_run.json', rec)
say('\nSUMMARY M: M-T %s ; verdict %s ; central M_t = %s GeV ; Delta_th = %.3f GeV ; time %.0f s'
    % (MT, VERD, ('%.4f' % cen['Mt']) if 'error' not in cen else '-', Dth, time.time() - t0))
