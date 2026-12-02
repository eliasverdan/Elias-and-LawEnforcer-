"""k12_diag.py -- Test M-J builder's diagnostic of control K12's dry result (pre-freeze; theta = 0; NO Q solve, no fit,
no M_h or M_t).  The PS running is integrated from M-Sigma's RECORDED couplings at k_tr (its run-1 central anchor and its
10^16.00 point; results/msig_curve_central_run1.json, field y_ktr; content LRT + complex Sigma) down to its recorded m_R,
with the engine's ps_rhs and integrator; then the 22 quartics of the LRT content run from zero at k_tr along it (run22,
f_L = f and f_L = 0).  Reported: the reproduction of M-Sigma's recorded couplings at m_R, the full-running quantities of
the consistency conditions (c), (d), (b) under R10, and the full-running vs the engine's truncated Schur complement.

Run (Codex CPython 3.12, PYTHONIOENCODING=utf-8, MSJ_DRY=1):  python k12_diag.py > k12_diag_run1_output.txt
"""
import sys, os, math, json, pathlib, hashlib
SR = pathlib.Path(__file__).resolve().parents[2]
SCR = SR / 'scripts'
sys.path.insert(0, str(SCR / '_deps'))
sys.path.insert(0, str(SCR))
os.environ.setdefault('MSJ_DRY', '1')
import numpy as np
import msj_common as MJ

S, P, M, E, C, J = MJ.S, MJ.P, MJ.M, MJ.E, MJ.C, MJ.J
IDX = MJ.IDX
say = print
say('k12_diag.py ; msj_common %s ; this script %s' % (MJ.sha_file(SCR / 'msj_common.py'), MJ.sha_file(__file__)))
rec = json.loads((SR / 'results' / 'msig_curve_central_run1.json').read_text(encoding='utf-8'))
for lab, r, k in (('anchor (Mbar_Pl)', rec['anchor'], MJ.MPLR), ('10^16.00', rec['points']['16.00'], 1e16)):
    yk = [float(v) for v in r['y_ktr']]
    tk, tm = math.log(k), math.log(float(r['mR']))
    cfg = E.default_cfg(k_tr=k, quartics='planck')
    with J.swap_content(M.CONTENTS['LRT+S']):
        seg = E.integrate(E.ps_rhs, tk, tm, yk, args=(E.ps_params(cfg, True, True),), dense=True)
    ym = seg.y[:, -1]
    yr = r.get('y_t_mR')
    say('\n==== %s: n* = %.10f, m_R = %.6e GeV, f(k_tr) = %.4f ; y_t^PS(m_R) recomputed %.10f (record %s)'
        % (lab, r['n'], r['mR'], yk[5], ym[3], yr))
    say('  engine truncated quartics at m_R: lam_h %.6f lam_hs %.6f lam_s %.6f -> Schur %.6f ; record: lam_s(rm) %.6f, '
        'PS_min_lam_h %.3e' % (ym[6], ym[7], ym[8], ym[6] - ym[7] ** 2 / ym[8], r['consistency']['lam_s_removal'],
                               r['consistency']['PS_min_lam_h']))
    tt = np.linspace(seg.t[0], seg.t[-1], 600)
    tt = tt[tt < tk - 1e-9]
    for fl in ('f', 'zero'):
        sol = MJ.run22(seg, tk, tm, fl)
        c = sol.y[:, -1]
        lq = MJ.light_quartic(c, 0.0, float(ym[2]), 1.0)
        Cs = np.asarray(sol.sol(tt))
        lt = MJ.light_tree_on(Cs, 0.0)
        imin = int(np.argmin(lt))
        say('  f_L = %-4s: full running at m_R: c_Phi1 %+.6f, lam_hs %+.6f, lam_s %+.6f -> Schur %+.6f ; (c) min c_Phi1 on '
            '[m_R, k_tr) %+.3e at log10 mu = %.3f ; (b) max |c_k| %.4f ; (d) lam_s %s'
            % (fl, c[IDX['Phi1']], lq['lam_hs_eff'], lq['lam_s'], lq['lam_light'], lt[imin], tt[imin] / math.log(10),
               np.max(np.abs(Cs)), 'positive' if lq['lam_s'] > 0 else 'NOT positive'))
        say('      c(m_R): ' + ' '.join('%s %+.4f' % (n, c[IDX[n]]) for n in MJ.NAMES))
