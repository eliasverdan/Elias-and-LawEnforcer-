"""Test MPP controls (machinery only, run before the freeze; prints no decisive quantity).
C1  Test M positive control: the frozen Test M central fit (scripts/mp_common.py, read-only; nothing written there)
    must give M_t = 173.5277 GeV, n* = 1.55834 (results/mp_run_run1_output.txt line 14).
C2  GL-W window point: combo (1e-5, H), F':0.5, Lambda_b = L_c, lambda_N = 1e4 must reproduce
    glw/glw_windows.json pt_Lc MWR (rel. 1e-6).
C3  machinery: c = 0 is accepted by FastBeta (beta(0) finite, shape 83); the up-run to Mbar_Pl runs; timings.
    Only admissibility flags and timings are printed (no beta_D5, no f*, no M_WR from Mbar_Pl)."""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '2'
import sys, json, time, math, pathlib, io, contextlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
GLM = HERE.parent
ROOT = GLM.parent.parent                       # spectral_route_2026-09
sys.path.insert(0, str(GLM / 'glw'))
import numpy as np
import glw_lib as L
res = {}
# ---------------- C2
W = L.GLW('sigma')
d = json.load(open(GLM / 'glw' / 'glw_windows.json'))
row = [r for r in d['rows'] if r['case'] == [1e-05, 'H'] and r['fit'] == "F':0.5"][0]
Lc = row['window']['L_c']; ref = row['window']['pt_Lc']['MWR']
t0 = time.time()
su, info = W.up(1e-5, 'H', L.fit_by_label("F':0.5"), 3e16)
p, _ = L.scan_point(W, su, Lc, 1e4)
rel = abs(p['MWR'] / ref - 1)
res['C2'] = dict(MWR=p['MWR'], ref=ref, rel=rel, ok=bool(rel < 1e-6), sec=round(time.time() - t0, 1))
print('C2 GL-W pt_Lc reproduction: rel diff %.2e -> %s (%.1f s)' % (rel, 'PASS' if rel < 1e-6 else 'FAIL', res['C2']['sec']), flush=True)
# ---------------- C3
t0 = time.time()
ok3 = True; adm = {}
for pat in ('S', 'H', 'D'):
    for fm in (1e-5, 0.3, 0.5681):
        su2, inf2 = W.up(fm, pat, L.fit_by_label('F:0.5'), L.MPL)
        adm[f'{fm},{pat}'] = W.admissible(inf2, L.MPL)
b0 = W.FB.beta(np.zeros(W.S.K), su2.sol(math.log(L.MPL)))
ok3 = bool(np.all(np.isfinite(b0)) and b0.shape == (W.S.K,))
res['C3'] = dict(admissible_to_MPL=adm, beta0_finite=ok3, K=int(W.S.K), sec=round(time.time() - t0, 1))
print('C3 up-run to Mbar_Pl admissibility (F(0.5)):', adm, '; beta(c=0) finite:', ok3, '(%.1f s)' % res['C3']['sec'], flush=True)
# ---------------- C1 (last: imports Test M's frozen machinery)
sys.path.insert(0, str(ROOT / 'scripts'))
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    import mp_common as M
    M.startup(str(ROOT / 'scripts' / 'mp_run.py'))
    g0 = M.content_guess('LRT', log=lambda *a: None)
    cen = M.fit('LRT', {}, 'central', log=lambda *a: None, guess=g0)
Mt = cen.get('M_t') or cen.get('Mt')
res['C1'] = dict(keys=sorted(cen.keys())[:30], M_t=Mt, n=cen.get('n') or cen.get('n_star'))
okm = Mt is not None and abs(Mt - 173.5277) < 5e-4
res['C1']['ok'] = bool(okm)
print('C1 Test M central:', res['C1'], '->', 'PASS' if okm else 'CHECK', flush=True)
json.dump(L.jclean(res), open(HERE / 'mpp_controls_output.json', 'w'), indent=1)
