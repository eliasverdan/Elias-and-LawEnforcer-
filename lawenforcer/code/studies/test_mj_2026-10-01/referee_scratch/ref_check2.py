"""Referee scratch check 2 (Test M-J, round 1): SIGMA-FREE sensitivity proxies (content LRT, Sigma removed), at the
anchor (Mbar_Pl) only, with the builder's code path (msj_common's R8-R13 inside mj_ctx) and M-Sigma's fit rule.
No Sigma anywhere (MSJ_NO_SIGMA=1; MSJ_DRY=1 keeps the blindness guard armed).  No file is written by this script
(its console output is tee'd to ref_check2_output.txt by the referee).

  R0  reproduction: s_min, kappa_H = 1, f_L = 0, target 0.050 eV -> the builder's dry run 7 G3 anchor (n 1.274620,
      M_t 171.494 GeV)
  R1  C-II: s_min, kappa_H = 1, f_L = 0, the one-family target set to 0.034 eV (the least-admixed pass's own type-I
      heavy-direction share, derivations sec. 2.4; ratio 0.68)
  R2  the same target change at theta = 0 (compare T4.P's W8: +16 % target -> -0.044 GeV)
  R3  kappa_H = 1/(9 c^2) = 0.128 (m_chi = c M_H = m_R/3, the lightest heavy doublet Test BAU-L's ordering allows)
"""
import os
import sys
import json
import math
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

S, P, M, E, C, J = MJ.S, MJ.P, MJ.M, MJ.E, MJ.C, MJ.J
assert MJ.DRY and MJ.NO_SIGMA
mem = MJ.member()
assert mem['content'] == 'LRT' and mem['sigma'] is None
t0 = time.time()
g0, note = S.start_guess(mem, lambda *a: None)
print('starting guess (LRT gauge fit):', note, '%.0f s' % (time.time() - t0))
dry = HERE.parent / 'dry'
G3 = json.loads((dry / 'msj_curve_G3.json').read_text(encoding='ascii'))
G0 = json.loads((dry / 'msj_curve_G0.json').read_text(encoding='ascii'))


def run(lab, s2, kH, target, start_rec):
    extra = None if target is None else dict(mnu_target=float(target))
    t1 = time.time()
    with MJ.mj_ctx(s2, 'zero', kH, 'full', 'phi'):
        r, sn = S.fit_point(mem, MJ.MPLR, start_rec['snap'], g0, float(start_rec['n']), lambda *a: None, extra)
    if 'error' in r:
        print('%s: NO FIT (%s) %.0f s' % (lab, r['error'][:120], time.time() - t1))
        return None
    mj, cs = r.get('mj') or {}, r.get('consistency') or {}
    print('%s: n* %.6f  M_h %.4f  M_t %.4f  consistent %s (fail %s)  item2 %s ; f(k_tr) %.4f f(m_R) %.4f ; lambda_s %.5f '
          'lambda_hs^eff %+.5f (vertex %.5f) lambda_light %+.5f ; m_nu3 phys %.4f eV ; %.0f s'
          % (lab, r['n'], r['Mh'], r['Mt'], r['consistent'], [q for q in 'abcd' if not cs.get(q, True)], 'item2' in r,
             cs.get('f_ktr', float('nan')), cs.get('f_defined', float('nan')), mj.get('lam_s', float('nan')),
             mj.get('lam_hs_eff', float('nan')), mj.get('mu_term', float('nan')), mj.get('lam_light', float('nan')),
             mj.get('m_nu3_phys_eV') or float('nan'), time.time() - t1))
    return r


s2 = MJ.S_MIN
r0 = run('R0 s_min, kappa_H 1, target 0.050 (reproduction of dry run 7: n 1.274620, M_t 171.494)', s2, 1.0, None,
         G3['anchor'])
r1 = run('R1 s_min, kappa_H 1, target 0.034', s2, 1.0, 0.034, G3['anchor'])
r2 = run('R2 theta = 0, target 0.034 (dry run 7 G0 anchor: n 1.555480, M_t 173.566)', 0.0, 1.0, 0.034, G0['anchor'])
r3 = run('R3 s_min, kappa_H 0.128 (m_chi = m_R/3), target 0.050', s2, 1.0 / (9.0 * (1.0 - s2)), None, G3['anchor'])
print('done in %.0f s ; Q down-runs with Sigma in this process: %d' % (time.time() - t0, MJ.STATS_MJ['sigma_q_runs']))
