"""Referee scratch check 3 (Test M-J, round 1): two more SIGMA-FREE proxies (content LRT, Sigma removed; the anchor
only), with the same harness as ref_check2.py (which reproduced the builder's dry G3 anchor exactly).
  R4  C-II: s_min, kappa_H = 1, the one-family target 0.026 eV (= 0.050 x 34/65.3: the type-I share of m_3(m_R) at
      n = 1 quoted in S1 sec. B2)
  R5  kappa_H = 4/(c^2 g_R^2) = 15.76 (m_chi = c M_H = w_d = 2 m_R/g_R, Test BAU-L's stated order of the heavy X_L
      doublet mass), target 0.050
No file is written by this script (its console output is redirected by the referee).
"""
import os
import sys
import json
import time
import pathlib

os.environ['MSJ_DRY'] = '1'
os.environ['MSJ_NO_SIGMA'] = '1'
for _k in ('MSIG_DRY', 'MSIG_NO_SIGMA', 'MSIG_GRID', 'MSJ_GRID', 'MSJ_THETA0_SIGMA', 'MSJ_FORCE_1B'):
    os.environ.pop(_k, None)
HERE = pathlib.Path(__file__).resolve().parent
SR = HERE.parents[2]
sys.path.insert(0, str(SR / 'scripts'))
import msj_common as MJ

S = MJ.S
assert MJ.DRY and MJ.NO_SIGMA
mem = MJ.member()
assert mem['content'] == 'LRT' and mem['sigma'] is None
t0 = time.time()
g0, note = S.start_guess(mem, lambda *a: None)
G3 = json.loads((HERE.parent / 'dry' / 'msj_curve_G3.json').read_text(encoding='ascii'))


def run(lab, s2, kH, target):
    extra = None if target is None else dict(mnu_target=float(target))
    t1 = time.time()
    with MJ.mj_ctx(s2, 'zero', kH, 'full', 'phi'):
        r, sn = S.fit_point(mem, MJ.MPLR, G3['anchor']['snap'], g0, float(G3['anchor']['n']), lambda *a: None, extra)
    if 'error' in r:
        f = r.get('fit') or {}
        print('%s: NO FIT (%s) ; scan points solved %s ; max consistent M_h %s ; %.0f s'
              % (lab, r['error'][:160], f.get('n_grid_solved'), f.get('max_Mh_consistent_grid'), time.time() - t1),
              flush=True)
        return None
    mj, cs = r.get('mj') or {}, r.get('consistency') or {}
    print('%s: n* %.6f  M_h %.4f  M_t %.4f  consistent %s (fail %s)  item2 %s ; f(k_tr) %.4f ; lambda_s %.5f '
          'lambda_hs^eff %+.5f (vertex %.5f) lambda_light %+.5f ; %.0f s'
          % (lab, r['n'], r['Mh'], r['Mt'], r['consistent'], [q for q in 'abcd' if not cs.get(q, True)], 'item2' in r,
             cs.get('f_ktr', float('nan')), mj.get('lam_s', float('nan')), mj.get('lam_hs_eff', float('nan')),
             mj.get('mu_term', float('nan')), mj.get('lam_light', float('nan')), time.time() - t1), flush=True)
    if 'item2' in r:
        print('   item 2 roots: %s' % [(round(q['n'], 4), round(q['Mt'], 3), q['consistent'])
                                     for q in r['item2']['scan'].get('roots', [])], flush=True)
    return r


s2 = MJ.S_MIN
gR = float(G3['anchor']['mj']['gR_mR'])
run('R4 s_min, kappa_H 1, target 0.026', s2, 1.0, 0.026)
run('R5 s_min, kappa_H %.3f (m_chi = w_d), target 0.050' % (4.0 / ((1.0 - s2) * gR * gR)), s2,
    4.0 / ((1.0 - s2) * gR * gR), None)
print('done in %.0f s ; Q down-runs with Sigma in this process: %d' % (time.time() - t0, MJ.STATS_MJ['sigma_q_runs']))
