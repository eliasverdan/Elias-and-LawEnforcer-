"""pt_C_run.py -- protocol test C: C.0 gate, C.1 hybrid (spectral gauge/Yukawa at Lambda, zero quartics at k_tr),
C.2 joint consistency (spectral quartics at Lambda run up to k_tr = reduced Planck mass).
Usage: python pt_C_run.py -> results/pt_C_run_runN_output.txt, results/pt_C_run.json
"""
import sys, math
import pt_engine as E
E.startup(__file__)
import numpy as np
from scipy.optimize import brentq

I = E.INPUTS
MH_T = I['Mh']
rec = dict(C1_variants={})


def say(*a):
    print(*a, flush=True)


# ------------------------------------------------------------------------------------------------------------
say('================ C.0 gate (SM engine control, recomputed) ================')
c = E.buttazzo_couplings(I['Mt'], I['Mh'], I['alphas'], I['MW'])
s = E.integrate(E.sm_rhs, math.log(I['Mt']), math.log(E.MPL), [c['g1'], c['g2'], c['g3'], c['yt'], c['lam']], args=(2, False))
ref = E.buttazzo_61(I['Mt'], I['Mh'], I['alphas'], I['MW'])
dl = s.y[4, -1] - ref['lam']
def lam_pl(Mh):
    cc = E.buttazzo_couplings(I['Mt'], Mh, I['alphas'], I['MW'])
    ss = E.integrate(E.sm_rhs, math.log(I['Mt']), math.log(E.MPL), [cc['g1'], cc['g2'], cc['g3'], cc['yt'], cc['lam']], args=(2, False))
    return ss.y[4, -1]
Mh0 = brentq(lam_pl, 110, 150, xtol=1e-8)
b64 = E.buttazzo_64(I['Mt'], I['alphas'])
C0 = abs(dl) < 0.003 and abs(Mh0 - b64) < 1.0
say('lambda(M_Pl) engine %.5f vs (61e) %.5f (diff %+.5f) ; M_h[lambda(M_Pl)=0] = %.3f vs (64) %.3f (diff %+.3f)  ->  C.0 %s' %
    (s.y[4, -1], ref['lam'], dl, Mh0, b64, Mh0 - b64, 'PASS' if C0 else 'FAIL'))
rec['C0'] = dict(dlam=dl, Mh0=Mh0, b64=b64, verdict='PASS' if C0 else 'FAIL')
if not C0:
    say('C.0 FAILED: C.1 and C.2 are not run.')
    E.save_json('pt_C_run.json', rec)
    sys.exit(0)


def summary(r):
    keys = ['n', 'Mt', 'Mh', 'Mt_sc', 'Mh_sc', 'mR', 'Lambda', 'g', 'yt_Mt', 'lam_Mt', 'lam_match']
    out = {k: r[k] for k in keys if k in r}
    for k in ['couplings_at_Lambda', 'couplings_at_matching', 'PS_min_lam_h', 'PS_min_lam_s', 'PS_min_copositivity',
              'PS_bounded', 'PS_max_abs_lambda', 'PS_max_yukawa', 'SM_min_lambda', 'SM_lambda_zero_crossings_GeV',
              'perturbative', 'neutrino', 'spectrum']:
        if k in r:
            out[k] = r[k]
    return out


def show(label, r):
    nu = r['neutrino']
    q = r['couplings_at_Lambda']
    say('%-6s n* = %.5f  M_t^pred = %.3f  (M_h = %.4f)  m_R = %.4e  Lambda = %.4e  g = %.5f  lam(m_R) = %+.5f  '
        'quartics at Lambda (%.4f, %.4f, %.4f)  at m_R (%.4f, %.4f, %.4f)  m_nu3^min = %.4f eV' %
        (label, r['n'], r['Mt'], r['Mh'], r['mR'], r['Lambda'], r['g'], r['lam_match'], q['lam_h'], q['lam_hs'], q['lam_s'],
         r['yps_m'][6], r['yps_m'][7], r['yps_m'][8], nu['m_nu3_min_eV']))


def fit_variant(cfg, n0, width=0.3, label=''):
    a, b = max(0.0, n0 - width), min(3.0, n0 + width)
    ra = E.evaluate(a, cfg); rb = E.evaluate(b, cfg, ra['x'])
    if (ra['Mh'] - MH_T) * (rb['Mh'] - MH_T) < 0:
        roots, _ = E.fit_n(cfg, bracket=(a, b, ra['x']))
    else:
        say('   %s: no sign change in [%.3f, %.3f] -> full scan' % (label, a, b))
        roots, _ = E.fit_n(cfg, ngrid=np.linspace(0.0, 3.0, 31), log=lambda *x: None)
    return roots


# ------------------------------------------------------------------------------------------------------------
say('\n================ C.1 hybrid: spectral gauge + Yukawa relations at Lambda, lam_h = lam_hs = lam_s = 0 at k_tr ================')
cfgC = E.default_cfg(quartics='planck', k_tr=E.MPL_RED)
say('k_tr = reduced Planck mass = %.4e GeV; PS betas of A.1 continue above Lambda up to k_tr' % E.MPL_RED)
roots, rows = E.fit_n(cfgC, ngrid=np.linspace(0.0, 3.0, 31), log=say)
rec['C1_scan'] = [dict(n=r['n'], Mh=r['Mh'], Mt=r['Mt'], lam_match=r['lam_match']) for r in rows]
say('number of roots n* in [0,3]: %d' % len(roots))
if not roots:
    C1T = 'FAIL'; C1N = 'INCONCLUSIVE'; C1V = 'DEAD'
    say('C.1: n* does not exist in [0,3] -> C1-T FAIL')
    Cc = None
else:
    Cc = roots[0]
    show('C1', Cc)
    rec['C1_central'] = summary(Cc)
    say('   up-run to k_tr: couplings at Lambda (quartics after running down from k_tr): %s' %
        {k: round(v, 5) for k, v in Cc['couplings_at_Lambda'].items()})
    say('   stability: PS bounded %s (min lam_h %.4f, min lam_s %.4f, min copositivity %.4f); perturbative on [M_t, k_tr] %s; '
        'SM lambda zero crossings %s GeV' % (Cc['PS_bounded'], Cc['PS_min_lam_h'], Cc['PS_min_lam_s'], Cc['PS_min_copositivity'],
                                            Cc['perturbative'], ['%.3e' % v for v in Cc['SM_lambda_zero_crossings_GeV']]))
    say('   neutrino: %s' % Cc['neutrino'])
    VARS = [('ktr/10', dict(k_tr=E.MPL_RED / 10), 'k_tr = M_Pl_red/10'),
            ('ktrx10', dict(k_tr=E.MPL_RED * 10), 'k_tr = 10 M_Pl_red'),
            ('V1', dict(ps_gl=1), 'PS gauge running at one loop'),
            ('V2a', dict(match_c=1.0 / 3.0), 'mu_m = m_R/3'),
            ('V2b', dict(match_c=3.0), 'mu_m = 3 m_R'),
            ('V5a', dict(alphas=0.1171), 'alpha_s = 0.1171'),
            ('V5b', dict(alphas=0.1189), 'alpha_s = 0.1189'),
            ('V6a', dict(dlam=+0.00030, dyt=+0.00050), 'Buttazzo theory terms +'),
            ('V6b', dict(dlam=-0.00030, dyt=-0.00050), 'Buttazzo theory terms -')]
    dMt, dnu = {}, {}
    for (lab, kw, desc) in VARS:
        kw2 = dict(quartics='planck', k_tr=E.MPL_RED); kw2.update(kw)
        cfg = E.default_cfg(**kw2)
        rts = fit_variant(cfg, Cc['n'], label=lab)
        if not rts:
            say('%-6s %s: NO ROOT in [0,3]' % (lab, desc)); rec['C1_variants'][lab] = dict(desc=desc, root=None)
            dMt[lab] = float('nan'); continue
        r = rts[0]
        show(lab, r)
        say('       [%s]' % desc)
        dMt[lab] = r['Mt'] - Cc['Mt']; dnu[lab] = r['neutrino']['m_nu3_min_eV'] - Cc['neutrino']['m_nu3_min_eV']
        rec['C1_variants'][lab] = dict(desc=desc, **summary(r), dMt=dMt[lab], dnu=dnu[lab])
    fin = {k: v for k, v in dMt.items() if np.isfinite(v)}
    D_th = max(abs(v) for v in fin.values())
    D_nu = max(abs(v) for v in dnu.values())
    say('\nshifts: ' + '  '.join('%s: dM_t %+.3f' % (k, v) for k, v in dMt.items()))
    say('Delta_th(M_t) = %.3f GeV (from %s); Delta_th(m_nu) = %.4f eV' % (D_th, max(fin, key=lambda k: abs(fin[k])), D_nu))
    dev = abs(Cc['Mt'] - 172.57); bound = 0.58 + D_th
    missing = [k for k, v in dMt.items() if not np.isfinite(v)]
    if D_th > 5.0:
        C1T = 'INCONCLUSIVE'
    elif dev <= bound:
        C1T = 'PASS'
    else:
        C1T = 'FAIL'
    say('C1-T: |M_t^pred - 172.57| = %.3f GeV vs bound %.3f GeV (Delta_th %.3f; variants without a root: %s) -> C1-T %s' %
        (dev, bound, D_th, missing, C1T))
    mnu = Cc['neutrino']['m_nu3_min_eV']
    alln = [mnu] + [rec['C1_variants'][k]['neutrino']['m_nu3_min_eV'] for k in rec['C1_variants'] if 'neutrino' in rec['C1_variants'][k]]
    C1N = 'PASS' if mnu <= 0.20 else ('FAIL' if all(v > 0.20 for v in alln) else 'INCONCLUSIVE')
    say('C1-N: m_nu3^min(central) = %.4f eV (variants %.4f-%.4f) -> C1-N %s' % (mnu, min(alln), max(alln), C1N))
    C1V = 'ALIVE' if (C1T == 'PASS' and C1N == 'PASS') else ('DEAD' if 'FAIL' in (C1T, C1N) else 'INCONCLUSIVE')
    say('C1 verdict: %s' % C1V)
    rec['C1_decision'] = dict(C1_T=C1T, C1_N=C1N, C1=C1V, dev=dev, bound=bound, Delta_th=D_th, Delta_nu=D_nu)
    # non-verdict extras
    for (lab, kw, desc) in [('X_sc', dict(inversion='selfconsistent'), 'couplings read at mu = M_t^pole(n)'),
                            ('X_O16', dict(scalar_loops='O16'), 'O(4)xO(16) completion of the scalar loops')]:
        kw2 = dict(quartics='planck', k_tr=E.MPL_RED); kw2.update(kw)
        rts = fit_variant(E.default_cfg(**kw2), Cc['n'], label=lab)
        if rts:
            show(lab, rts[0])
            say('       [non-verdict: %s]  dM_t = %+.3f GeV' % (desc, rts[0]['Mt'] - Cc['Mt']))
            rec.setdefault('C1_extras', {})[lab] = dict(desc=desc, **summary(rts[0]), dMt=rts[0]['Mt'] - Cc['Mt'])
E.save_json('pt_C_run.json', rec)

# ------------------------------------------------------------------------------------------------------------
say('\n================ C.2 joint: spectral quartics at Lambda run up to k_tr = M_Pl_red ================')
cfgA = E.default_cfg()
LIM = 4 * math.pi
rows2 = []
guess = None
best = (np.inf, None)
for n in np.linspace(0.0, 3.0, 61):
    ra = E.evaluate(float(n), cfgA, guess)
    guess = ra['x']
    x = ra['x']; g = math.sqrt(4 * math.pi / x[2]); tL = x[0] + x[1]
    y0 = E.boundary_at_Lambda(g, float(n))
    ev = E.blowup_event(LIM)
    sol = E.integrate(E.ps_rhs, tL, math.log(E.MPL_RED), y0, args=(E.ps_params(cfgA),), events=[ev], dense=True)
    reached = sol.status == 0
    lam_end = sol.y[6:9, -1]
    mx = float(np.max(np.abs(lam_end))) if reached else float('inf')
    # scale where lam_s first exceeds 4 pi (non-perturbative), if it happens
    mu_np = math.exp(sol.t[-1]) if not reached else None
    rows2.append(dict(n=float(n), reached_k_tr=reached, max_abs_lambda_k_tr=mx, lambdas_end=lam_end.tolist(),
                      mu_end=math.exp(sol.t[-1]), mu_nonperturbative=mu_np, Lambda=ra['Lambda'], Mt=ra['Mt'], Mh=ra['Mh']))
    if mx < best[0]:
        best = (mx, float(n))
    if abs(n * 10 - round(n * 10)) < 1e-9 and round(n * 10) % 5 == 0:
        say('  n=%.2f Lambda=%.3e : %s ; quartics at the end point (lam_h, lam_hs, lam_s) = %s' %
            (n, ra['Lambda'], ('reached k_tr, max|lambda| = %.4f' % mx) if reached else
             ('|coupling| hit 4 pi (non-perturbative) at mu = %.3e GeV before k_tr' % mu_np), np.round(lam_end, 4)))
cons = [r for r in rows2 if r['reached_k_tr'] and r['max_abs_lambda_k_tr'] <= 0.02]
C2 = 'CONSISTENT' if cons else 'INCONSISTENT'
mus = [r['mu_nonperturbative'] for r in rows2 if r['mu_nonperturbative']]
say('C.2: n in [0,3] (61 points) with max_i |lambda_i(k_tr)| <= 0.02: %d ; %d of 61 runs become non-perturbative (|lambda| = 4 pi) '
    'below k_tr, at mu between %.3e and %.3e GeV  ->  C.2 %s' %
    (len(cons), len(mus), min(mus) if mus else float('nan'), max(mus) if mus else float('nan'), C2))
if cons:
    say('   zero-parameter predictions at the consistent n: %s' % [(r['n'], r['Mt'], r['Mh']) for r in cons])
rec['C2'] = dict(verdict=C2, rows=rows2, n_consistent=[r['n'] for r in cons])
E.save_json('pt_C_run.json', rec)
if Cc is not None:
    say('\nSUMMARY C: C.0 %s | C1-T %s  C1-N %s  C1 %s | n* = %.5f  M_t^pred = %.3f GeV  Delta_th = %.3f GeV  m_nu3^min = %.4f eV '
        '| C.2 %s' % (rec['C0']['verdict'], C1T, C1N, C1V, Cc['n'], Cc['Mt'], rec['C1_decision']['Delta_th'],
                      Cc['neutrino']['m_nu3_min_eV'], C2))
else:
    say('\nSUMMARY C: C.0 %s | C1 no root | C.2 %s' % (rec['C0']['verdict'], C2))
