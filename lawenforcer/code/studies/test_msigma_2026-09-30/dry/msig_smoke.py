"""Pre-freeze smoke test of msig_common's wrapper (no Sigma in any down-run; gauge-only with Sigma).
Computes: (1) one pl_common.run_point (full down-run + diagnostics) at the map's anchor u with content LRT, plain and
with a NULL split at 10 m_R and at 1e15 GeV -- compares M_h, M_t, y_ktr (Sigma-free);
(2) gauge-only: pl_upper_start with the wrapper at M_Sigma above k_tr vs plain LRT (bit identity)."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys, os, math, json, pathlib, time
SCR = pathlib.Path(str(_REPO / "code/scripts"))
sys.path.insert(0, str(SCR))
os.environ['MSIG_DRY'] = '1'
import msig_common as S
import numpy as np
P, M, E, C, J = S.P, S.M, S.E, S.C, S.J
cur = json.loads((S.SR / 'results' / 'pbm_curve_LRT.json').read_text())
u = np.array(cur['anchor']['snap']['u'])
Mt = cur['anchor']['snap']['Mt']
cfg = C.cfg_pl(n_target=float(cur['anchor']['n']), k_tr=S.MPLR)
cfg['Mt_in'] = Mt
t0 = time.time()
with J.swap_content(M.SC_LRT):
    r0 = C.run_point(u, cfg)
print('plain:  Mh %.10f Mt %.10f betacond %.3e n_mR %.10f mnu %.6e (%.1f s)' % (r0['Mh'], r0['Mt'], r0['betacond'], r0['n_mR'], r0['mnu'], time.time() - t0))
print('   record: Mh %.10f Mt %.10f' % (cur['anchor']['Mh'], cur['anchor']['Mt']))
for key in ('K-null10', 'K-null1e15', 'K-pass'):
    m = S.member(key)
    S.reset_stats()
    t0 = time.time()
    with J.swap_content(M.SC_LRT), S.member_ctx(m):
        r = C.run_point(u, cfg)
    seg = r['tr'].segments[0][0]
    print('%-10s Mh %.10f Mt %.10f dMh %.2e dMt %.2e dy_ktr %.2e dmnu %.2e joined %s stats %s (%.1f s)' % (
        key, r['Mh'], r['Mt'], r['Mh'] - r0['Mh'], r['Mt'] - r0['Mt'], max(abs(a - b) for a, b in zip(r['y_ktr'], r0['y_ktr'])),
        r['mnu'] / r0['mnu'] - 1, isinstance(seg, S.JoinedSolution), S.stats_snapshot(), time.time() - t0))
    d, d0 = r['diag'], r0['diag']
    print('     PS_min_lam_h %.6e vs %.6e ; PS_min_lam_s %.6e vs %.6e ; perturbative %s ; lam_s(match) %.10f vs %.10f' % (
        d['PS_min_lam_h'], d0['PS_min_lam_h'], d['PS_min_lam_s'], d0['PS_min_lam_s'], d['perturbative'],
        r['tr'].yps_m[8], r0['tr'].yps_m[8]))
    cons = M.consistency(r | {'point': r} if False else {'ok': True, 'point': r}, dict(k_tr=S.MPLR))
    print('     consistency', {k: cons[k] for k in ('a', 'b', 'c', 'd', 'consistent')})
# gauge-only pass-through bit identity (Sigma above k_tr)
cfg2 = C.cfg_pl(n_target=1.5, k_tr=S.MPLR); cfg2['pl_yuk_L'] = tuple(u[3:6])
x = u[:3]
with J.swap_content(M.SC_LRT):
    a = C.pl_upper_start(x, 0.0, cfg2)[1]
with J.swap_content(M.SC_LRT), S.member_ctx(S.member('K-pass')), S.threshold_at(x):
    b = C.pl_upper_start(x, 0.0, cfg2)[1]
print('pass-through up-run identical:', a == b)
