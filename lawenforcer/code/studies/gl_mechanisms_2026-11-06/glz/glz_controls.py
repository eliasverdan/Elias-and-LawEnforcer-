"""GL-Z controls, run before the freeze (record values and machinery only; no decisive quantity is computed or printed).
K0  model, constants, P_A's scales (GL-M S1s).
K1  FastYuk (the exact polynomial form of W1's one-loop Yukawa beta) against betacore.yukawa_beta_matrices at 40 random
    points; its coefficients printed (T against GL-S's Y2 metadata; the gauge terms against 45/4 and 9/2).
K2  FastBeta against GLS.beta_c at 20 random points.
K3  Gauge1L (exact one-loop with the class-N step at P_A's M_b) against GLM.run_up_thr's numerical gauge couplings.
K4  FastYuk trajectories against GLM.run_up_thr's Yukawas (GL-M's (0.97, D) F(0.5) up-run, step at M_b): up and down.
K5  The shooting closure: Lambda_b values of f_i taken from GL-M's (0.97, D) up-run at 1e16 GeV, (y_3, s_3) unknown
    there, fit values at m_R -> recover GL-M's y_3(1e16), s_3(1e16).
K6  The whole GW chain in FIX mode (f at m_R, GL-M's setting) against the record's windows:
    main_checks/check_glm_largef.py (P_A, class N, F(0.5)): (0.5681, D) [1.66808e15, 2.43062e15], (0.8, D)
    [2.48779e15, 3.61798e15], (0.97, D) [7.57870e15, 1.04653e16], (0.97, S) [2.23704e15, 3.20775e15];
    GL-W (no step) (0.5681, D) F(0.5): L_cross 1.680144e15, L_hi 2.490396e15, extended L_06 7.754243e14.
K7  The top-Yukawa reach: GL-S's fits reproduced by top_reach; the top coupling of phi_u and sigma_u from the model's
    Dirac matrices (normalisation of kq = 1/sqrt12).
K8  Timing only: one Z-A shooting and one down-run at F_UV = 100, lambda_N = 1e4 (nothing physical printed).
Usage: python glz_controls.py [K6]   (K6 is slow: about 4 x 1 min; without the argument it is skipped)"""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import glz_lib as Z

RUN_K6 = len(sys.argv) > 1 and 'K6' in sys.argv[1:]
out = {}; fails = []


def check(name, ok, msg):
    print(f"{name}: {'PASS' if ok else 'FAIL'}  {msg}", flush=True)
    if not ok:
        fails.append(name)


T0 = time.time()
E = Z.Engine(); S = E.S
print(f'K0 model built in {E.build_time:.1f} s; names {E.names}; n = {S.C.n}; K = {S.K}; b = {E.bv}', flush=True)
print(f'K0 P_A: M_b = {Z.MB_PA:.6e}, f_b = {Z.FB_PA:.6e}, R = [{Z.R_PA[0]:.4e}, {Z.R_PA[1]:.4e}], '
      f'Rs = [{Z.RS_PA[0]:.4e}, {Z.RS_PA[1]:.4e}], step {Z.DB_CLASSN}', flush=True)
check('K0', abs(Z.MB_PA - 1.003331e15) / 1.003331e15 < 1e-6 and abs(Z.R_PA[0] - 3.3379e15) < 1e11, 'P_A record values')

# ---------------- K1
FY = E.FY
print('K1 FastYuk coefficients (rows f, y, s; 16 pi^2 beta(x_i)/x_i = sum_t A[x,t] x_t^2 + T[x] sum_j x_j^2 - E . g^2):')
for a, x in enumerate(E.names):
    print(f'   {x}: A = {np.round(FY.A[a], 10)}, T = {FY.T[a]:.10f}, E(g4^2, (gL^2+gR^2)/2) = {np.round(FY.E[a], 10)}; '
          f'lsq resid {FY.lsq_resid[x]:.1e}', flush=True)
rng = np.random.default_rng(99); worst = 0.0; worst_bc = 0.0
for _ in range(40):
    g = {'4': rng.uniform(0.3, 1.3), 'L': rng.uniform(0.3, 1.3)}; g['R'] = g['L']
    fam = [{s: rng.uniform(-2.0, 2.0) for s in E.names} for _ in range(3)]
    if rng.uniform() < 0.3:
        fam[0] = {s: 0.0 for s in E.names}
    by, res = Z.yukawa_beta_matrices(S.M.Ya, fam, Z.gm.fermion_C2(S.M, g))
    worst_bc = max(worst_bc, res)
    fb = FY.beta_dicts(g, fam)
    for i in range(3):
        for x in E.names:
            d = abs(fb[i][x] - by[i][x]) / max(1.0, abs(by[i][x]))
            worst = max(worst, d)
Y2meta = [S.Y2[('R', 'f')], S.Y2[('P', 'y')], S.Y2[('S', 's')]]
check('K1', worst < 1e-11 and np.allclose(FY.T, Y2meta, atol=1e-9) and np.allclose(FY.E[:, 0], 45 / 4, atol=1e-9)
      and np.allclose(FY.E[:, 1], 9 / 2, atol=1e-9),
      f'max |FastYuk - betacore| = {worst:.2e} (40 points); betacore projection residual {worst_bc:.1e}; '
      f'T = {np.round(FY.T, 10)} vs GL-S Y2 {np.round(Y2meta, 10)}')
out['K1'] = dict(A=FY.A.tolist(), T=FY.T.tolist(), E=FY.E.tolist(), max_dev=worst)
af_D = FY.A[0, 0] + 3 * FY.T[0]; af_S = FY.A[0, 0] + FY.T[0]
print(f'   f self-coefficient: pattern D (three equal) {af_D:.6f}, pattern S (one family) {af_S:.6f}; '
      f'leg terms in beta(y): A[y,f] = {FY.A[1, 0]:.6f}, in beta(s): A[s,f] = {FY.A[2, 0]:.6f}', flush=True)

# ---------------- K2
worst = 0.0
for _ in range(20):
    c = rng.normal(size=S.K) * rng.uniform(0.01, 5)
    v = np.concatenate([rng.uniform(0.3, 1.0, 3), rng.uniform(-1.5, 1.5, 9)]); v[2] = v[1]
    g, fam = E.unpack(v)
    a1 = E.FB.beta(c, v); a2 = Z.gr.GLS.beta_c(S, c, g, fam)
    worst = max(worst, float(np.abs(a1 - a2).max() / max(1.0, np.abs(a2).max())))
check('K2', worst < 1e-13, f'max |FastBeta - GLS.beta_c| (rel) = {worst:.2e} (20 points)')

# ---------------- K3, K4 (GL-M's up-run with the class-N step, (0.97, D) F(0.5))
F05 = Z.gr.fit_F(0.5)
gauge = Z.Gauge1L(E.bv, Mb=Z.MB_PA, db=Z.DB_CLASSN)
fam = Z.G.fam_for(0.97, 'D', F05, S.names)
t0 = time.time()
su = S.run_up_thr(fam, 1.0e17, Mb=Z.MB_PA, db=Z.DB_CLASSN, loops=1)
print(f'   GLM.run_up_thr (0.97, D) F(0.5) to 1e17: admissible {su.admissible}, {time.time() - t0:.1f} s', flush=True)
wg = 0.0; wy = 0.0
for mu in (5e13, 3e14, 9.9e14, 1.01e15, 5e15, 1e16, 9e16):
    t = math.log(mu); vref = su.sol(t)
    wg = max(wg, float(np.abs(gauge.g(t) - vref[:3]).max() / vref[:3].max()))
check('K3', wg < 1e-8, f'max rel |Gauge1L - GLM.run_up_thr| gauge = {wg:.2e} at 7 scales across the step')
Yb = np.array([[fam[i][s] for s in E.names] for i in range(3)])
upF = Z.run_up_yuk(E, gauge, Yb, math.log(1e17))
for mu in (5e13, 3e14, 9.9e14, 1.01e15, 5e15, 1e16, 9e16):
    t = math.log(mu); vref = su.sol(t)[3:]; vme = upF.sol(t)
    wy = max(wy, float(np.abs(vme - vref).max() / np.abs(vref).max()))
tb = math.log(1e16)
Ytop = upF.sol(tb).reshape(3, 3)
dn = Z.run_down_yuk(E, gauge, Ytop, tb)
wd = float(np.abs(dn.y[:, -1].reshape(3, 3) - Yb).max())
check('K4', wy < 1e-7 and wd < 1e-10, f'max rel |FastYuk up - GLM up| = {wy:.2e} (GL-M rtol 1e-9); '
      f'down from 1e16 back to m_R: max |dY| = {wd:.2e}')
print(f'   (record: GL-M referee, f(m_R) = 0.97 (D) gives f_3(4e16) ~ 1.05; here f_i(1e16) = '
      f'{np.round(Ytop[:, 0], 6)}, f(9e16) = {np.round(upF.sol(math.log(9e16)).reshape(3, 3)[:, 0], 6)})', flush=True)

# ---------------- K5 shooting closure
Yov = Ytop.copy(); Yov[2, 1] = np.nan; Yov[2, 2] = np.nan
t0 = time.time()
traj, info = Z.solve_traj(E, gauge, 1e16, 'ZA', 'D', None, fit=F05, Y_top_override=Yov)
dy = abs(traj.Y(tb)[2, 1] - Ytop[2, 1]) / abs(Ytop[2, 1]); ds = abs(traj.Y(tb)[2, 2] - Ytop[2, 2]) / abs(Ytop[2, 2])
dm = float(np.abs(traj.Y(Z.TR) - Yb).max())
check('K5', info['ok'] and dy < 1e-9 and ds < 1e-9 and dm < 1e-10,
      f"shooting: nfev {info['nfev']}, resid {info['resid']:.1e}; |dy3|/y3 at 1e16 = {dy:.1e}, |ds3|/s3 = {ds:.1e}; "
      f'trajectory at m_R max |dY| = {dm:.1e} ({time.time() - t0:.2f} s)')

# ---------------- K7 top reach
for lab in ('F:0.5', 'F:0.7', 'F:0.8'):
    ft = Z.fit_by_label(lab)
    tr = Z.top_reach(ft['y'], ft['s'])
    thf = math.asin(math.sqrt(ft['sin2']))
    ok = tr['exact'] and abs(tr['sin_b'] - 1 / math.sqrt(1 + ft['tanb'] ** -2)) < 1e-12 and \
        (abs(math.sin(tr['th_d']) - math.sin(thf)) < 1e-9 or abs(math.sin(tr['th_d']) + math.sin(thf)) < 1e-9)
    check(f'K7 {lab}', ok, f"y {ft['y']:.6f}, s {ft['s']:.6f}: yt_max {tr['yt_max']:.6f}, exact reach "
          f"{tr['yt_reach_exact']:.6f} >= {Z.YT}; sin b {tr['sin_b']:.6e}; b/tau residual {tr['fit_residual_b_tau']:.1e}")
C = S.C; oP = C.off['P']; oS = C.off['S']
h_phi = np.zeros(C.n); h_phi[oP + 0] = 1.0
h_sig = np.zeros(C.n); h_sig[oS + 56 + 0] = 1.0
sv_phi = Z.top_coupling_from_model(E, h_phi, 1.0, 0.0); sv_sig = Z.top_coupling_from_model(E, h_sig, 0.0, 1.0)
print(f'   Dirac singular values per unit |z|: phi_u with y = 1: {np.round(sv_phi, 6)}; sigma_u with s = 1: '
      f'{np.round(sv_sig, 6)} (kq = {Z.KQ:.6f}, |kl| = {abs(Z.KL):.6f})', flush=True)
ok7 = np.allclose(np.sort(sv_phi)[-4:], 1.0, atol=1e-12) and np.isclose(np.sort(sv_sig)[-1], abs(Z.KL), atol=1e-12) and \
    np.any(np.isclose(sv_sig, Z.KQ, atol=1e-12))
check('K7 model', ok7, 'phi_u gives y on its (up-quark + neutrino) entries; sigma_u gives kq (quarks) and |kl| (lepton)')

# ---------------- K8 timing only
t0 = time.time()
fake_lb = 1.0e16
trajA, infoA = Z.solve_traj(E, gauge, fake_lb, 'ZA', 'D', 100.0, fit=F05)
tA = time.time() - t0
t0 = time.time()
sd = Z.down(E, trajA, 1e4, fake_lb) if trajA is not None else None
tD = time.time() - t0
print(f"K8 timing (nothing physical printed): Z-A shooting {tA:.2f} s (nfev {infoA.get('nfev')}, ok {infoA.get('ok')}); "
      f"one quartic down-run {tD:.2f} s (RHS evaluations {sd.nfev if sd is not None else None})", flush=True)

# ---------------- K6 the whole chain against the record's windows (slow)
if RUN_K6:
    recs = [((0.5681, 'D'), (1.66808e15, 2.43062e15)), ((0.8, 'D'), (2.48779e15, 3.61798e15)),
            ((0.97, 'D'), (7.57870e15, 1.04653e16)), ((0.97, 'S'), (2.23704e15, 3.20775e15))]
    for (fm, pat), (rlo, rhi) in recs:
        t0 = time.time()
        ev = Z.Evaluator(E, gauge, 'FIX', pat, F05, None, 1e4, fmax_fix=fm)
        W, grid = Z.find_windows(ev, lo=1e14, hi=3e16, ngrid=17, conv='W1')
        ws = W['windows']
        ok = len(ws) == 1 and abs(ws[0]['L_lo'] / rlo - 1) < 2e-4 and abs(ws[0]['L_hi'] / rhi - 1) < 2e-4
        check(f'K6 ({fm}, {pat})', ok, f"window {[(round(w['L_lo'] / 1e15, 5), round(w['L_hi'] / 1e15, 5), w['lo_by'], w['hi_by']) for w in ws]} e15 "
              f'vs record [{rlo:.5e}, {rhi:.5e}] ({time.time() - t0:.0f} s, {len(ev.cache)} points)')
    gauge0 = Z.Gauge1L(E.bv, Mb=None, db=None)
    t0 = time.time()
    ev = Z.Evaluator(E, gauge0, 'FIX', 'D', F05, None, 1e4, fmax_fix=0.5681)
    W1w, grid = Z.find_windows(ev, lo=2e14, hi=2e16, ngrid=17, conv='W1')
    Wext, _ = Z.find_windows(ev, lo=2e14, hi=2e16, ngrid=17, conv='ext', grid_recs=grid)
    a = W1w['windows']; b = Wext['windows']
    ok = len(a) == 1 and len(b) == 1 and abs(a[0]['L_lo'] / 1.680144e15 - 1) < 2e-4 and \
        abs(a[0]['L_hi'] / 2.490396e15 - 1) < 2e-4 and abs(b[0]['L_lo'] / 7.754243e14 - 1) < 2e-4 and \
        abs(b[0]['L_hi'] / 2.490396e15 - 1) < 2e-4
    check('K6 GL-W', ok, f"W1 {[(w['L_lo'], w['L_hi'], w['lo_by']) for w in a]}; ext {[(w['L_lo'], w['L_hi'], w['lo_by']) for w in b]} "
          f'vs record L_cross 1.680144e15, L_hi 2.490396e15, L_06 7.754243e14 ({time.time() - t0:.0f} s)')

print(f"\nCONTROLS: {'ALL PASS' if not fails else 'FAILED: ' + ', '.join(fails)} ({time.time() - T0:.0f} s)", flush=True)
json.dump(Z.jclean(dict(out, fails=fails, K6_run=RUN_K6)), open(HERE / 'glz_controls_output.json', 'w'), indent=1)
