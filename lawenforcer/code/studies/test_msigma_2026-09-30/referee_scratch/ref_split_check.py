"""Referee scratch (Test M-Sigma, round 1). Sigma-FREE machinery check of the threshold wrapper with a NON-NULL split
through the full single-point pipeline (pl_common.run_point: down_run + _finish + diagnostics), at the map's fixed
anchor u. No solve, no Sigma: the test multiplet is a real bidoublet X = ('1','2','2',1/2) (b shift (0, 1/6, 1/6)).

 (i)  threshold ('rel', 1 + eps) must approach the plain swap LRT + X as eps -> 0;
 (ii) threshold ('abs', k_tr (1 - eps)) must approach plain LRT as eps -> 0;
 (iii) interior thresholds ('rel', 10), ('abs', 1e15) must run through diagnostics and consistency; the joined dense
      solution must be continuous at t_Sigma, and ps_state must read both sides.
"""
import os, sys, math, json, pathlib
os.environ.setdefault('MSIG_DRY', '1')
SCR = pathlib.Path(__file__).resolve().parents[3] / 'scripts'
sys.path.insert(0, str(SCR))
sys.path.insert(0, str(SCR / '_deps'))
import msig_common as S
import numpy as np
P, M, E, C, J = S.P, S.M, S.E, S.C, S.J
X = ('1', '2', '2', 0.5)
cur = json.loads((S.SR / 'results' / 'pbm_curve_LRT.json').read_text(encoding='utf-8'))
u = np.array(cur['anchor']['snap']['u'])
cfg = C.cfg_pl(n_target=float(cur['anchor']['n']), k_tr=S.MPLR)
cfg['Mt_in'] = cur['anchor']['snap']['Mt']


def rp(swap, spec=None):
    S.reset_stats()
    if spec is None:
        with J.swap_content(swap):
            r = C.run_point(u, cfg)
    else:
        with J.swap_content(swap), S.member_ctx(spec):
            r = C.run_point(u, cfg)
    cons = M.consistency({'ok': True, 'point': r}, dict(k_tr=S.MPLR))
    return r, cons, S.stats_snapshot()


def show(lab, r, ref, cons, st):
    dy = max(abs(a - b) for a, b in zip(r['y_ktr'], ref['y_ktr']))
    print('  %-34s dM_h %+.3e dM_t %+.3e dy_ktr %.2e dm_nu/m_nu %+.2e betacond %+.2e consistent %s splits %d hi %d lo %d'
          % (lab, r['Mh'] - ref['Mh'], r['Mt'] - ref['Mt'], dy, r['mnu'] / ref['mnu'] - 1, r['betacond'],
             cons['consistent'], st['splits'], st['hi_only'], st['lo_only']))


r_lrt, c_lrt, _ = rp(M.SC_LRT)
r_swx, c_swx, _ = rp(M.SC_LRT + [X])
print('reference LRT: M_h %.9f M_t %.9f ; plain swap LRT+X: M_h %.9f M_t %.9f (effect of X: dM_h %+.4f dM_t %+.4f)'
      % (r_lrt['Mh'], r_lrt['Mt'], r_swx['Mh'], r_swx['Mt'], r_swx['Mh'] - r_lrt['Mh'], r_swx['Mt'] - r_lrt['Mt']))
print('(i) rel 1 + eps vs plain swap LRT+X')
for eps in (1e-2, 1e-4, 1e-6):
    r, c, st = rp(M.SC_LRT, dict(key='t', content='LRT', thr=('rel', 1 + eps), sigma=X))
    show('rel 1+%.0e' % eps, r, r_swx, c, st)
print('(ii) abs k_tr (1 - eps) vs plain LRT')
for eps in (1e-2, 1e-4, 1e-6):
    r, c, st = rp(M.SC_LRT, dict(key='t', content='LRT', thr=('abs', S.MPLR * (1 - eps)), sigma=X))
    show('abs k_tr(1-%.0e)' % eps, r, r_lrt, c, st)
print('(iii) interior thresholds (differences against LRT and against the plain swap, for orientation)')
for thr in (('rel', 10.0), ('abs', 1e15), ('rel', 1.5)):
    r, c, st = rp(M.SC_LRT, dict(key='t', content='LRT', thr=thr, sigma=X))
    show('%s vs LRT' % (thr,), r, r_lrt, c, st)
    seg = r['tr'].segments[0][0]
    if isinstance(seg, S.JoinedSolution):
        ts = seg.t_sigma
        a = seg.sol(ts)
        b = seg.pieces[1].sol(ts)
        lo = E.ps_state(r['tr'], ts - 1e-6)[0]
        hi = E.ps_state(r['tr'], ts + 1e-6)[0]
        print('      joined at t_Sigma = %.6f (M = %.4e): |sol(ts) - piece2(ts)| = %.1e ; |ps_state(ts+-1e-6) diff| = %.2e'
              % (ts, math.exp(ts), float(np.max(np.abs(a - b))), float(np.max(np.abs(hi - lo)))))
