"""jl_fits.py -- J.4 and LR.3 (A's pipeline with the J, LR and LR0 contents, and the variants of protocol section 6)
and LR.4 (recorded consequences) of the frozen protocol RESULTS_2026-09-24_adjoint_parity_tests.md."""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import jl_common as J
import math, json, time
import numpy as np
E = J.E


def say(*a):
    print(*a, flush=True)


def run(label, scalars, overrides):
    t0 = time.time()
    say('\n-- %s: scalars %s, overrides %s' % (label, scalars, overrides))
    with J.swap_content(scalars) as new:
        say('   one-loop b (4, L, R) = %s' % np.round(new['b'], 6))
        cfg = E.default_cfg(**overrides)
        try:
            root, rows = J.fit_pipeline(cfg, log=say)
        except Exception as ex:
            say('   FAILED: %s' % ex)
            return dict(label=label, error=str(ex), b=list(new['b']))
        b = list(new['b'])
    nu = root.get('neutrino', {}) or {}
    d = dict(label=label, b=b, n=root['n'], n_status=root['n_status'], Mt=root['Mt'], Mh=root['Mh'], mR=root['mR'],
             Lambda=root['Lambda'], g=root['g'], m_nu3=nu.get('m_nu3_min_eV'), M_N=nu.get('M_N'), ynu=nu.get('y_nu_MN'),
             perturbative=root.get('perturbative'), PS_bounded=root.get('PS_bounded'), lam_match=root.get('lam_match'),
             yps_m=root.get('yps_m'), rows=[(r['n'], r['Mh'], r['Mt'], r['mR'], r['Lambda'], r['g']) for r in rows])
    say('   -> n* = %.5f (%s), M_t = %.3f GeV, M_h = %.3f GeV, m_R = %.4e GeV, Lambda = %.4e GeV, g = %.5f, '
        'm_nu3^min = %s eV (M_N = %s GeV), perturbative %s, PS-bounded %s ; %.0f s'
        % (d['n'], d['n_status'], d['Mt'], d['Mh'], d['mR'], d['Lambda'], d['g'],
           ('%.4f' % d['m_nu3']) if d['m_nu3'] is not None else '-', ('%.3e' % d['M_N']) if d['M_N'] else '-',
           d['perturbative'], d['PS_bounded'], time.time() - t0))
    return d


if __name__ == '__main__':
    J.startup(__file__)
    t00 = time.time()
    ctrl = json.loads((J.RESULTS / 'jl_controls.json').read_text(encoding='utf-8'))
    ctrl_ok = all(v['ok'] for v in ctrl['verdicts'].values())
    say('controls (results/jl_controls.json): all pass = %s' % ctrl_ok)
    K6 = ctrl['K-J6']
    rec = dict(controls_ok=ctrl_ok)
    VARS = {'central': {}, 'V1 (PS gauge one loop)': dict(ps_gl=1), 'V2a (matching m_R/3)': dict(match_c=1 / 3),
            'V2b (matching 3 m_R)': dict(match_c=3.0)}
    fits = {}
    for (cname, sc) in (('J', J.SC_J), ('LR', J.SC_LR)):
        for vname, ov in VARS.items():
            fits[(cname, vname)] = run('%s / %s' % (cname, vname), sc, ov)
    fits[('LR0', 'central')] = run('LR0 / central', J.SC_LR0, {})

    def ok_fit(d):
        return 'error' not in d and d['mR'] < d['Lambda'] < J.MPL_RED

    say('\n==== J.4 ====')
    dJ = fits[('J', 'central')]
    COMPAT = ok_fit(dJ) and dJ['m_nu3'] is not None and dJ['m_nu3'] <= 0.20
    dth = max(abs(fits[('J', v)]['Mt'] - dJ['Mt']) for v in VARS if v != 'central' and 'error' not in fits[('J', v)]) \
        if 'error' not in dJ else float('nan')
    say('J.4: %s (m_R = %.4e, Lambda = %.4e, m_nu3^min = %s eV) ; secondary A-T reading: M_t = %.3f GeV, '
        'Delta_th = %.3f GeV, |M_t - 172.57| = %.3f against 2 x 0.29 + Delta_th = %.3f -> %s'
        % ('COMPATIBLE' if COMPAT else 'INCOMPATIBLE', dJ.get('mR', float('nan')), dJ.get('Lambda', float('nan')),
           dJ.get('m_nu3'), dJ.get('Mt', float('nan')), dth, abs(dJ.get('Mt', float('nan')) - 172.57), 0.58 + dth,
           'PASS' if abs(dJ.get('Mt', 1e9) - 172.57) <= 0.58 + dth else 'FAIL'))
    say('\n==== LR.3 ====')
    dL = fits[('LR', 'central')]
    FIT = ok_fit(dL)
    dthL = max(abs(fits[('LR', v)]['Mt'] - dL['Mt']) for v in VARS if v != 'central' and 'error' not in fits[('LR', v)]) \
        if 'error' not in dL else float('nan')
    say('LR.3: %s (m_R = %.4e, Lambda = %.4e, g = %.5f, m_nu3^min = %s eV) ; secondary: M_t = %.3f GeV, Delta_th = %.3f'
        % ('FIT' if FIT else 'NO FIT', dL.get('mR', float('nan')), dL.get('Lambda', float('nan')), dL.get('g', float('nan')),
           dL.get('m_nu3'), dL.get('Mt', float('nan')), dthL))
    if 'yps_m' in dL and dL['yps_m']:
        say('   couplings at the matching scale (LR): g4 = %.6f, gL = %.6f, gR = %.6f (g_L = g_R throughout: |gL - gR| = %.2e)'
            % (dL['yps_m'][0], dL['yps_m'][1], dL['yps_m'][2], abs(dL['yps_m'][1] - dL['yps_m'][2])))
    d0 = fits[('LR0', 'central')]
    say('   LR0 (X_L only): %s' % ({k: d0.get(k) for k in ('mR', 'Lambda', 'g', 'n', 'Mt', 'm_nu3')}))

    say('\n==== LR.4 (recorded) ====')
    A_REF = json.loads((J.RESULTS / 'pt_A_run.json').read_text(encoding='utf-8'))['central']
    MN, ynu, mR = A_REF['M_N'], A_REF['y_nu_MN'], A_REF['mR']
    gR = K6['gR_mR']
    w = 2 * mR / gR
    f = MN / w
    v = 246.22
    kL = 1.0
    R1 = lambda xi: 8 * xi * xi * f * f / (kL * kL * ynu * ynu)
    R2 = lambda xi: 4 * f * xi * MN / (kL * ynu * ynu * v)
    xi1 = kL * ynu / (math.sqrt(8.0) * f); xi2 = kL * ynu * ynu * v / (4 * f * MN)
    say('  A central: M_N = %.4e GeV, y_nu(M_N) = %.5f, m_R = %.4e GeV, g_R(m_R) = %.5f -> w = %.4e GeV, f = M_N/w = %.5f'
        % (MN, ynu, mR, gR, w, f))
    for xi in (1e-3, 1e-2, 0.1, 1.0):
        say('  xi = %.0e: m_II/m_I  R1 (composite) = %.4e ; R2 (reduced) = %.4e' % (xi, R1(xi), R2(xi)))
    say('  xi at m_II = m_I: R1 %.4f ; R2 %.3e' % (xi1, xi2))
    rec['LR4'] = dict(M_N=MN, ynu=ynu, mR=mR, gR=gR, w=w, f=f, R1={str(x): R1(x) for x in (1e-3, 1e-2, 0.1, 1.0)},
                      R2={str(x): R2(x) for x in (1e-3, 1e-2, 0.1, 1.0)}, xi_equal=dict(R1=xi1, R2=xi2))
    rec.update(fits={'%s|%s' % k: v for k, v in fits.items()}, J4='COMPATIBLE' if COMPAT else 'INCOMPATIBLE',
               LR3='FIT' if FIT else 'NO FIT', dth_J=dth, dth_LR=dthL)
    J.save_json('jl_fits.json', rec)
    say('\nSUMMARY fits: J.4 %s ; LR.3 %s ; time %.0f s' % (rec['J4'], rec['LR3'], time.time() - t00))
