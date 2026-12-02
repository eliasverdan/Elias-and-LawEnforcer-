"""dt4_diag_w3.py -- T4 diagnostic (recorded, not a protocol control): why W3a, W3b and W4 found no fit in run 1.

At T4.P's central solution (k_tr = M_Pl, delta fixed at its converged value), the same unknowns and n are run with the
matching scale m_R/3, m_R, 3m_R and with the v3 branch, without solving. For each run it prints the engine's reduced
quartics at mu_m, the engine's tree Schur complement, the full-running quartics, the one-loop lambda_eff of the matching
module, and the Higgs mass the run gives. Then it tries the Q solve at fixed n with delta = 0 and with delta taken from
the probe.
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import dt_common as D
D.startup(__file__, 'T4', imports=['pt_engine.py', 'pl_common.py', 'jl_common.py', 'mp_common.py', 'dt2_quartics.py',
                                   'dt4_match.py'])
import math, json
import numpy as np
import mp_common as M
import dt4_match as DM

E, C, J = M.E, M.C, M.J
say = D.say
MPL = 1.2209e19
PC = json.loads((D.RESULTS / 'dt4_job_T4P_central.json').read_text(encoding='utf-8'))
N_C, DELTA_C = PC['n'], PC['delta']
MP = json.loads((D.RESULTS / 'mp_run.json').read_text(encoding='utf-8'))
DM.machinery(log=say)
DM.install()
with J.swap_content(M.CONTENTS['LRT']):
    u0, Mt0 = M.content_guess('LRT', log=say)
    state = dict(u=np.array(u0, float), Mt=MP['central']['Mt'], s=None)
    kw = dict(k_tr=MPL, t4_delta=DELTA_C, t4_cT=0.0)
    s = M.q_at(N_C, kw, state, (np.array(u0, float), Mt0))
    pt = s['point']
    say('T4.P central re-solved at n = %.6f, delta = %+.6e: M_h = %.5f, M_t = %.5f, m_R = %.4e' %
        (N_C, DELTA_C, pt['Mh'], pt['Mt'], pt['mR']))
    u = np.array(s['u'], float)
    Mt_in = pt['Mt']
    for lab, over in (('m_R/3', dict(match_c=1.0 / 3.0)), ('m_R', {}), ('3m_R', dict(match_c=3.0)), ('v3', dict(v3=True))):
        say('\n---- %s ----' % lab)
        for dl in (0.0, DELTA_C):
            c = C.cfg_pl(n_target=N_C, k_tr=MPL, t4_delta=dl, t4_cT=0.0, **over)
            c['Mt_in'] = Mt_in
            try:
                r = C.run_point(u, c)
            except Exception as ex:
                say('  delta %+.3e: run_point failed: %s' % (dl, ex))
                continue
            tr = r['tr']
            y = tr.yps_m
            sch = y[6] - y[7] ** 2 / y[8] if y[8] != 0 else float('nan')
            say('  delta %+.3e: engine at mu_m: lam_h %+.6f lam_hs %+.6f lam_s %+.6f -> tree Schur %+.6f ; matched lam %+.6f ; '
                'M_h = %.4f, M_t(out) = %.4f ; v3 info %s'
                % (dl, y[6], y[7], y[8], sch, tr.lam_match, r['Mh'], r['Mt'],
                   None if tr.v3 is None else {k: (round(v, 4) if isinstance(v, float) else v) for k, v in tr.v3.items()}))
        if lab != 'v3':
            try:
                det = DM.delta_at(tr, c, model='M1')
                say('  one-loop matching at mu_m: lambda_eff = %+.6e, engine tree %+.6e, delta %+.6e, full running %s, '
                    'curv_s %.4f, heavy positive %s (min %.2e), mu/w %.4f'
                    % (det['lam_1loop'], det['lam_engine_tree'], det['delta'],
                       {k: round(v, 6) for k, v in det['c_full'].items()}, det['curv_s'], det['heavy_positive'],
                       det['min_scalar_m2'], det['mu_over_w']))
            except Exception as ex:
                say('  delta_at failed: %s' % ex)
    # Q solves at fixed n for the variants, with delta = 0 and with the probe's delta
    say('\n---- Q solves at n = %.6f ----' % N_C)
    for lab, over in (('m_R/3', dict(match_c=1.0 / 3.0)), ('3m_R', dict(match_c=3.0))):
        c = C.cfg_pl(n_target=N_C, k_tr=MPL, t4_delta=0.0, t4_cT=0.0, **over)
        c['Mt_in'] = Mt_in
        r = C.run_point(u, c)
        det = DM.delta_at(r['tr'], c, model='M1')
        for dl in (0.0, det['delta']):
            c2 = C.cfg_pl(n_target=N_C, k_tr=MPL, t4_delta=dl, t4_cT=0.0, **over)
            c2['Mt_in'] = Mt_in
            sq = C.solve_Q(c2, u)
            if sq['ok']:
                say('  %s, delta %+.6e: Q solution: M_h = %.4f, M_t = %.4f, max|res| %.1e'
                    % (lab, dl, sq['point']['Mh'], sq['point']['Mt'], float(np.max(np.abs(sq['res'])))))
            else:
                say('  %s, delta %+.6e: no Q solution (%s); residuals at the start %s'
                    % (lab, dl, sq['message'], np.round(C.residual(u, c2, 'Q')[0], 6)))
