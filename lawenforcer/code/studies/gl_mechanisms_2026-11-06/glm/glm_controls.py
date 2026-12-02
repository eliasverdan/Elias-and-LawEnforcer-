"""GL-M controls and machinery tests, run BEFORE the freeze (no decisive quantity: no window with Sigma and a boost
step, no scenario-A scale with Sigma). Every expected value is a record value.
K0  coefficients: one-loop b with Sigma (GL-S), b + class-N step; two-loop B without Sigma = W5's matrix (from W3's
    formula); Y4 per Yukawa structure (W1/GL-C: 4 per y^2; GL-C: 7.5 per f^2; Sigma's s: printed).
K1  GLM('sigma') with no step reproduces three GL-S X1 records (Lambda_b = 2e15 GeV) to 1e-6.
K2  step code path: M_b above the top of the up-run, and c = 0 at M_b = 1e15, equal to no step (1e-9).
K3  GLM('rlp') (GL-S's no-Sigma model; W1's content B2):
    (a) class-N step at M_b = 8.6312e14, lambda_N = 300: W5C's crossing edges 6.8037e15 (1e-5, H) and 7.1393e15
        (0.5681, S), and M_WR/m_R = 1.19452 at 7.690e15 (1e-5, H) [w5/w5c_edge_run1_output.txt];
    (b) compact step at S3 (5.0417e14, 1.614e16), lambda_N = 300: W5 C1 (0.5681, D) M_WR(mu*) = 5.56076e13 and
        (2 mu*) = 6.13164e13 [w5/w5_window_output.json];
    (c) no step, lambda_N = 1e4: GL-C's window for (1e-5, H) [7.6484e15, 1.26206e16] and (0.5681, D)
        [9.0999e15, 1.52678e16] [glc/c1_summary.json] (tests the window finder).
K4  W3/W4 running without Sigma: M_U(2 loop) = 8.6312e14, g_U = 0.55552 (W3); N3 roots compact 5.0417e14 (4 pi f),
    6.4512e14 (NDA) (W4 R8); class N: none at 4 pi f, NDA 4.689e13 (W5C R4); dimension-4 (-2,-3,-3): NDA 1.124e14
    (W4 check); NDA root boundary c ~ -2.5848 (W5C referee S3).
K5  timing with Sigma at Lambda_b = 1e16 GeV (outside every window; GL-S E2's scale), lambda_N = 1e3 and 1e4."""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import glm_rg as G

T0 = time.time()
def log(*a): print(f'[{time.time() - T0:7.1f} s]', *a, flush=True)
OUT = {}
ok_all = True
def check(name, val, ref, tol, rel=True):
    global ok_all
    err = abs(val / ref - 1) if rel else abs(val - ref)
    ok = err <= tol
    ok_all &= ok
    log(f'{name}: {val:.8g} vs record {ref:.8g} ({"rel" if rel else "abs"} err {err:.2e}; tol {tol:.0e}) {"PASS" if ok else "FAIL"}')
    OUT[name] = dict(val=val, ref=ref, err=err, ok=ok)
    return ok

# ------------------------------------------------------------------ K0
S = G.GLM('sigma')
log('K0 b (Sigma) =', S.bv.tolist(), '; class-N b above =', (S.bv + G.C_CLASSN * G.T_IDX).tolist())
check('K0 b4 Sigma', S.bv[0], -2 / 3, 1e-12); check('K0 bL Sigma', S.bv[1], -26 / 3, 1e-12)
check('K0 bL above classN', S.bv[1] + G.C_CLASSN * 6, -71 / 3, 1e-12)
R = G.GLM('rlp')
W5B2 = np.array([[293.1666666666667, 76.5, 76.5], [382.5, 194.66666666666666, 3.0], [382.5, 3.0, 194.66666666666666]])
check('K0 two-loop B (no Sigma) vs W5', float(np.abs(R.B2 - W5B2).max()), 0.0, 1e-9, rel=False)
log('K0 two-loop B with Sigma:', S.B2.tolist())
log('K0 Y4 per unit coupling^2 (no Sigma model):', {k: v.tolist() for k, v in R.Y4u.items()})
log('K0 Y4 per unit coupling^2 (Sigma model):', {k: v.tolist() for k, v in S.Y4u.items()})
check('K0 Y4 y (SU4)', S.Y4u['y'][0], 4.0, 1e-12); check('K0 Y4 y (SU2L)', S.Y4u['y'][1], 4.0, 1e-12)
OUT['K0'] = dict(b_sigma=S.bv.tolist(), B2_sigma=S.B2.tolist(), Y4_sigma={k: v.tolist() for k, v in S.Y4u.items()},
                 Y4_rlp={k: v.tolist() for k, v in R.Y4u.items()})

# ------------------------------------------------------------------ K6 (vectorised beta_c = GL-S's beta_c)
rng = np.random.default_rng(11)
worst = 0.0
for M_ in (S, R):
    for _ in range(20):
        c = rng.normal(size=M_.K) * 3
        g = {'4': 0.5 + 0.2 * rng.random(), 'L': 0.5 + 0.2 * rng.random(), 'R': 0.5 + 0.2 * rng.random()}
        fm_ = [{s: rng.normal() for s in M_.names} for _ in range(3)]
        a = M_.beta_c(c, g, fm_); b = M_.beta_c_gls(c, g, fm_)
        worst = max(worst, float(np.abs(a - b).max() / np.abs(b).max()))
check('K6 vectorised beta_c vs GL-S beta_c (max rel)', worst, 0.0, 1e-13, rel=False)

# ------------------------------------------------------------------ K1 (GL-S X1 records)
X1 = [(2e15, 0.3, 0.5681, 'D', G.gr.fit_F(0.5), 94473875793965.89, 89193248324275.2),
      (2e15, 1.0, 0.4, 'D', G.gr.fit_F(0.7), 76833803126679.75, 68704872788420.48),
      (2e15, 3.0, 0.5681, 'D', G.gr.fit_F(0.5), 63849645131561.6, 57466021075838.086)]
for Lb, lN, fm, pat, fit, mref, muref in X1:
    su = S.run_up_thr(G.fam_for(fm, pat, fit, S.names), 3e16)
    r = S.point(su, Lb, lN)
    check(f'K1 X1 M_WR ({Lb:.0e},{lN},{fm},{pat},{fit["family"]}{fit["sin2"]})', r['MWR'][1.0], mref, 1e-6)
    check(f'K1 X1 mu* ({Lb:.0e},{lN},{fm},{pat},{fit["family"]}{fit["sin2"]})', r['mustar'], muref, 1e-6)

# ------------------------------------------------------------------ K2 (step code path)
fam = G.fam_for(0.5681, 'D', G.gr.fit_F(0.5), S.names)
su0 = S.run_up_thr(fam, 3e16)
r0 = S.point(su0, 2e15, 1.0)
su_hi = S.run_up_thr(fam, 3e16, Mb=5e16, db=G.C_CLASSN * G.T_IDX)
r_hi = S.point(su_hi, 2e15, 1.0)
su_c0 = S.run_up_thr(fam, 3e16, Mb=1e15, db=0.0 * G.T_IDX)
r_c0 = S.point(su_c0, 2e15, 1.0)
check('K2 step above top', r_hi['MWR'][1.0], r0['MWR'][1.0], 1e-9)
check('K2 c = 0 step', r_c0['MWR'][1.0], r0['MWR'][1.0], 1e-8)

# ------------------------------------------------------------------ K3 (no-Sigma model against W5C, W5, GL-C)
def famR(fm, pat):
    return [{'f': fm * G.PATS[pat][i], 'y': (G.YT if i == 2 else 0.0)} for i in range(3)]
from scipy.optimize import brentq
for case, ref in (((1e-5, 'H'), 6.8037e15), ((0.5681, 'S'), 7.1393e15)):
    su = R.run_up_thr(famR(*case), 2.435e18, Mb=8.6312e14, db=G.C_CLASSN * G.T_IDX)
    fn = lambda x: R.point(su, math.exp(x), 300.0)['lam_min']
    edge = math.exp(brentq(fn, math.log(5e15), math.log(1.3e16), xtol=1e-4))
    check(f'K3a W5C class-N edge {case}', edge, ref, 2e-4)
    if case == (1e-5, 'H'):
        check('K3a W5C M_WR/m_R at 7.690e15 (1e-5,H)', R.point(su, 7.690e15, 300.0)['MWR'][1.0] / G.MR, 1.1945197551764004, 1e-6)
su = R.run_up_thr(famR(0.5681, 'D'), 2.435e18, Mb=5.0417e14, db=G.C_COMPACT * G.T_IDX)
r = R.point(su, 1.614e16, 300.0)
check('K3b W5 S3 (0.5681,D) M_WR(mu*)', r['MWR'][1.0], 55607556908956.555, 1e-6)
check('K3b W5 S3 (0.5681,D) M_WR(2mu*)', r['MWR'][2.0], 61316389501091.555, 1e-6)
t1 = time.time()
for case, (lc, lh) in (((1e-5, 'H'), (7648389794120808.0, 1.262057151645447e+16)),
                       ((0.5681, 'D'), (9099943011917670.0, 1.5267752684912402e+16))):
    su = R.run_up_thr(famR(*case), 2.435e18)
    W = R.window(su, lN=1e4, lo=2e15, hi=1e17, ngrid=9, mufacs=(1.0,))
    check(f'K3c GL-C window lower edge {case}', W['per_mu'][1.0]['L_lo'], lc, 3e-4)
    check(f'K3c GL-C window upper edge {case}', W['per_mu'][1.0]['L_hi'], lh, 3e-4)
    OUT[f'K3c_window_{case}'] = W
log(f'K3c two windows in {time.time() - t1:.0f} s')

# ------------------------------------------------------------------ K4 (W3/W4 running without Sigma)
ps = G.PSRun(with_sigma=False)
mu, gU = ps.MU(2)
check('K4 W3 M_U (2 loop)', mu, 8.6312e14, 1e-4); check('K4 W3 g_U', gU, 0.55552, 2e-5)
# tolerance: half a unit in the last printed digit of the record value (run 1 used 3e-4 for 1.124e14, which is printed
# to four digits; 1.12361e14 rounds to it; run 1's output is kept as glm_controls_run1_TOLERANCE_output.txt)
for c, nda, ref, tol in ((3.5, False, 5.0417e14, 1e-4), (3.5, True, 6.4512e14, 1e-4), (-2.5, True, 4.689e13, 1.1e-4),
                         (-0.5, True, 1.124e14, 4.5e-4)):
    roots, mn, v0 = G.n3_roots(ps, c, nda, False)
    if roots:
        check(f'K4 N3 root c={c} {"NDA" if nda else "4pif"}', roots[0]['M_b'], ref, tol)
    else:
        log(f'K4 N3 root c={c}: none (FAIL)'); ok_all = False
roots, mn, v0 = G.n3_roots(ps, -2.5, False, False)
log(f'K4 N3 class N at 4 pi f: roots {[r["M_b"] for r in roots]} (record: none); min |mismatch| {mn:.3f} (record 3.321)')
ok_all &= (not roots)
for c in (-2.58, -2.59):
    roots, mn, v0 = G.n3_roots(ps, c, True, False)
    rts = ['%.4e' % r['M_b'] for r in roots]
    log(f'K4 c = {c}: NDA roots {rts} (record boundary c = -2.5848)')

# ------------------------------------------------------------------ K5 (timing, Sigma, Lambda_b = 1e16, outside any window)
su = S.run_up_thr(fam, 3e16)
for lN in (1e3, 1e4):
    t1 = time.time(); r = S.point(su, 1e16, lN); dt = time.time() - t1
    log(f'K5 Sigma, Lambda_b 1e16, lambda_N {lN:g}: M_WR {r["MWR"][1.0]:.6e} (2mu* {r["MWR"][2.0]:.6e}), mu* {r["mustar"]:.4e}, '
        f'B {r["B"]:.4e}, monotone {r["monotone"]}; {dt:.2f} s')
    OUT[f'K5_{lN:g}'] = dict(MWR=r['MWR'][1.0], mustar=r['mustar'], sec=dt)
log(f'K5 convergence 1e4/1e3 - 1 at 1e16: {OUT["K5_10000"]["MWR"] / OUT["K5_1000"]["MWR"] - 1:+.2e}')
t1 = time.time(); su = S.run_up_thr(fam, 3e16, loops=2); log(f'K5 two-loop up-run {time.time() - t1:.1f} s')
OUT['all_controls_pass'] = bool(ok_all)
def _js(o):
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, np.generic):
        return o.item()
    return str(o)
json.dump(OUT, open(HERE / 'glm_controls_output.json', 'w'), indent=1, default=_js)
log('ALL CONTROLS PASS' if ok_all else 'SOME CONTROL FAILED')
