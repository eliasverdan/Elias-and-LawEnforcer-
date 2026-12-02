"""Test GL-W, controls run BEFORE the freeze (machinery only; no decisive quantity of the content with Sigma is computed
or printed). Usage: python glw_controls.py > glw_controls_run<N>_output.txt ; writes glw_controls_output.json.

K1  generalised fits reproduce GL-S's fit_F / fit_Fp (all ten members).
K2  SM embedding with Sigma: su(3), su(2)_L, Y annihilate n_D5; the b vectors of GL-S's eight Phi+Sigma sectors equal the
    group-theory values; the whole Phi block and the whole Sigma block give b1 - 0.6 b2 - 0.4 b3 = 0; without Sigma the
    su(3) generators equal GL-C's construction (glc_thresholds.SMEmbed._real_gen4).
K3  W-A machinery on the content without Sigma (GLS 'rlp', the PQ-neutral 21-element basis): GL-C's C1 records at the
    limit, (0.5681, D): M_WR at Lambda_b = 1.1787098e16 (crossing) and at the grid point 2e15 * 50^(11/32) (extended).
K4  W-E machinery on the content without Sigma: GL-O's decisive point (1e16, lambda_N 1, (0.5681, D)), the up column:
    mu*, B, v, M_WR, the matching at m_R (Lam_h, K, T_s, T_t, lambda_match, SM status) and P2 at mu* (two-field global
    minimum); the full-field tree check (referee O2's finding: the pure up-column point, deeper than D5).
K5  GL-S's record X1 (Lambda_b 1.5e15, lambda_N 1, (0.5681, D), F(0.5)) reproduced with this wrapper (the record value;
    EXPLORATORY in GL-S, not a point of this test's evaluation sets, which are at lambda_N >= 30).
K6  W-E machinery with Sigma at GL-S's E1 record point (1e16, lambda_N 0.6219327719, (0.5681, D), F(0.5); M_WR out of
    the band): only machinery residuals are printed (D3 has no Goldstone, Phi or Sigma component; K = lambda/2; the
    real eigenspace is an eigenspace). No stability number is printed.
K7  W-D machinery on the content without Sigma: GL-C's C3 record at (0.5681, D), Lambda_b = 1.1787098e16: m_R(own),
    rho, u_spec, u_match, the rematch rho', g4, gL, y_t at m_R(own).
K8  two-loop gauge coefficients: without Sigma = GL-C's K4 (b, B, Y4); with Sigma the one-loop b = (-2/3, -26/3, -26/3).
K9  O(n) series: n = 1 control (2c_k = 3, -17/3, 145/8 + 12 zeta3) and n = 128 = GL-C's b_k. (n = 248 after the freeze.)
K10 inflation formulas: H(1e16) and r(1.0225e16) = 0.01 (GL-I).
K11 timings at a point outside every evaluation set (Lambda_b = 5e16, lambda_N = 1e4, (0.2, H), F(0.6)): up-run,
    W-A point, analysis, W-D evaluate, W-E evaluate with the tree check, multistart. Only timings are printed."""
import sys, math, json, time
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
import glw_lib as L

out = {}
T0 = time.time()


def rel(a, b):
    return abs(a / b - 1) if b != 0 else abs(a)


def show(name, ok, msg):
    out[name] = dict(ok=bool(ok), msg=msg)
    print(f"{name}: {'PASS' if ok else 'FAIL'}  {msg}", flush=True)


W = L.GLW('sigma'); R = L.GLW('rlp')
print(f'models built in {time.time() - T0:.1f} s; n = {W.n} (sigma), {R.n} (rlp)', flush=True)

# K1
d = 0.0
for x in (0.1, 0.3, 0.5, 0.7, 0.9):
    a, b = L.fit_F_g(x), L.GR.fit_F(x)
    d = max(d, *(abs(a[k] - b[k]) for k in ('y', 's', 'tanb', 'ynu')))
    a, b = L.fit_Fp_g(x), L.GR.fit_Fp(x)
    d = max(d, *(abs(a[k] - b[k]) for k in ('y', 's', 'tanb', 'ynu')))
show('K1', d < 1e-14, f'max |fit - GL-S fit| = {d:.1e}')

# K2
ec = W.embed_check
S = W.S
expect = {'sing_up': (0.2, 1 / 3, 0.0), 'sing_dn': (0.2, 1 / 3, 0.0), 'LQ1_a0': (1 / 30, 0.5, 1 / 3),
          'LQ2_a1': (1 / 30, 0.5, 1 / 3), 'LQ1_a1': (49 / 30, 0.5, 1 / 3), 'LQ2_a0': (49 / 30, 0.5, 1 / 3),
          'oct_a0': (0.8, 4 / 3, 2.0), 'oct_a1': (0.8, 4 / 3, 2.0)}
worst = 0.0; bsum = np.zeros(3); bvals = {}
for nm, Q in S.sec.items():
    vecs = []
    for col in Q.T:
        r1 = np.zeros(W.n); r1[S.xi] = col.real; r1[S.yi] = col.imag
        r2 = np.zeros(W.n); r2[S.xi] = -col.imag; r2[S.yi] = col.real
        vecs += [r1, r2]
    V = np.array(vecs).T
    V = V / np.linalg.norm(V, axis=0)
    orth = float(np.abs(V.T @ V - np.eye(V.shape[1])).max())
    b = W.b_of(V); bvals[nm] = b.tolist(); bsum += b
    worst = max(worst, float(np.abs(b - np.array(expect[nm])).max()), orth)
oP, oS = W.C.off['P'], W.C.off['S']
EP = np.eye(W.n)[:, oP:oP + 8]; ES = np.eye(W.n)[:, oS:oS + 120]
bP, bS = W.b_of(EP), W.b_of(ES)
pc = lambda b: b[0] - 0.6 * b[1] - 0.4 * b[2]
T3gc = np.array([L.GT.SMEmbed._real_gen4(R.C, T) for T in [np.pad(T, ((0, 1), (0, 1))) for T in L.su_n_generators(3)]])
d3 = float(np.abs(T3gc - R.t3).max())
ok = max(ec.values()) < 1e-12 and worst < 1e-12 and abs(pc(bP)) < 1e-12 and abs(pc(bS)) < 1e-12 and d3 < 1e-12
show('K2', ok, f'embedding {ec}; sector b vs group theory {worst:.1e}; Phi block b {np.round(bP, 6).tolist()} '
     f'(parity comb {pc(bP):+.1e}); Sigma block b {np.round(bS, 6).tolist()} (parity comb {pc(bS):+.1e}); '
     f'su(3) without Sigma vs GL-C construction {d3:.1e}')
out['K2_sector_b'] = bvals

# K3 (no Sigma: GL-C C1 records)
fitW1 = L.fit_by_label('W1')
suR, infoR = R.up(0.5681, 'D', fitW1, 5e16)
p, _ = L.scan_point(R, suR, 1.1787098003866594e16, 1e4, want_sph=True)
Lg = 2e15 * 50 ** (11 / 32)
q, _ = L.scan_point(R, suR, Lg, 1e4)
ok = p['crossing'] and rel(p['MWR'], 5.941648249108857e13) < 1e-6 and (not q['crossing']) and rel(q['MWR'], 3.9267530176785734e13) < 1e-6
show('K3', ok, f"no Sigma (0.5681, D), lambda_N 1e4: M_WR(1.1787e16) = {p['MWR']:.10e} (GL-C 5.941648249e13, rel "
     f"{rel(p['MWR'], 5.941648249108857e13):.1e}), crossing {p['crossing']}, sph min {p['sph_min']:+.4f}; "
     f"M_WR^ext({Lg:.4e}) = {q['MWR']:.10e} (GL-C 3.926753018e13, rel {rel(q['MWR'], 3.9267530176785734e13):.1e})")

# K4 (no Sigma: GL-O)
gwp = R.point(suR, 1e16, 1.0)
de = L.doublet_eval(R, gwp, suR, light='up', mlist=[('mR', L.MR)], want_tree=True)
mm = de['match_mR']
glo = dict(mustar=6.5534643933723125e13, B=0.007635100342295272, v=1.727222501598129e14, MWR=6.6211484009098945e13,
           Lam_h=0.017941080730149352, K=0.056665629383130335, T_s=0.10513920608216219, T_t=2.4264360279177145e-05,
           lam_match=-0.348889558849168, K_star=0.059686805731264295, Lam_star=0.019744200555447365)
errs = [rel(gwp['mustar'], glo['mustar']), rel(gwp['B'], glo['B']), rel(gwp['v'], glo['v']), rel(gwp['MWR'], glo['MWR']),
        rel(mm['Lam_h'], glo['Lam_h']), rel(mm['K'], glo['K']), rel(mm['T_s'], glo['T_s']), rel(mm['T_t'], glo['T_t']),
        rel(mm['lam_match'], glo['lam_match']), rel(de['K'], glo['K_star']), rel(de['Lam_h'], glo['Lam_star'])]
tf = de['two_field']; tc = de['tree_check']
ok = max(errs) < 1e-6 and mm['SM']['status'] == 'no-ew-vacuum' and not tf['D5_global'] and tc['deeper_than_D5'] \
    and abs(de['K'] - de['K_check']) < 1e-9
show('K4', ok, f"GL-O point: max rel dev {max(errs):.1e}; SM status {mm['SM']['status']}; two-field global min a = "
     f"{tf['a_min']:.3f}, b = {tf['b_min']:.3f}, V = {tf['V_min']:+.6f} (D5 {tf['V_D5']:+.6f}; GL-O P2: b 1.23, a 0, V -0.045108, "
     f"D5 -0.003818); local quartic {de['lam_local']:+.5f}; tree check F_min {tc['F_min']:+.6f} vs -B/2 {tc['GW_depth_D5']:+.6f}, "
     f"doublet fraction {tc['doublet_fraction']:.3f}; K - lambda/2 = {de['K'] - de['K_check']:+.1e}; D3 Goldstone/PS "
     f"components {de['D3_G']:.1e}/{de['D3_PS']:.1e}")
out['K4_detail'] = L.jclean(dict(two_field=tf, tree=tc, match_mR=mm))

# K5 (GL-S X1 record)
fitc = L.fit_by_label('F:0.5')
suS, infoS = W.up(0.5681, 'D', fitc, 5e16)
p, raw = L.scan_point(W, suS, 1.5e15, 1.0, want_analysis=True)
rec = dict(MWR=5.144124410636572e13, mustar=4.686874944340049e13, B=0.007455696295225803, Delta_ii=0.003087345385585319,
           Delta_iv=-0.012549545053487321, lam_up=0.08472748173323626, lam_dn=0.08164013634765094,
           lam_col=0.06909059129416362, sph=0.05686770261872953)
a = p['analysis']
errs = [rel(p['MWR'], rec['MWR']), rel(p['mustar'], rec['mustar']), rel(p['B'], rec['B']),
        rel(a['Delta_ii'], rec['Delta_ii']), rel(a['Delta_iv'], rec['Delta_iv']), rel(a['lam_up'], rec['lam_up']),
        rel(a['lam_dn'], rec['lam_dn']), rel(a['lam_col'], rec['lam_col']), rel(p['sph_min'], rec['sph'])]
show('K5', max(errs) < 1e-6, f'GL-S X1 record reproduced: max rel dev {max(errs):.1e}; symmetry: holomorphic part '
     f"{a['hol_max']:.1e}, off-sector {a['off_sector_max']:.1e}, PS-Delta {a['PS_Delta_coupling']:.1e}")

# K6 (W-E machinery with Sigma at the E1 record point; residuals only)
gwp6 = W.point(suS, 1e16, 0.6219327719)
which, (lam6, nh6, u6, E6) = W.light_doublet(gwp6['c'])
Vpp = np.tensordot(gwp6['c'], W.H_D5, axes=1)
eig_res = float(np.abs(Vpp @ E6 - lam6 * E6).max())
ds6 = W.doublet_setup(nh6)
mm6 = W.match(ds6, gwp6['c'], W.heavy_M2(ds6, gwp6['c'], gwp6['B']))
ok = eig_res < 1e-10 and mm6['D3_G'] < 1e-10 and mm6['D3_PS'] < 1e-10 and abs(mm6['K'] - lam6 / 2) < 1e-10
show('K6', ok, f'with Sigma (E1 record point): light-doublet real eigenspace residual {eig_res:.1e}; D3 Goldstone '
     f"{mm6['D3_G']:.1e}, Phi+Sigma {mm6['D3_PS']:.1e}; K - lambda/2 = {mm6['K'] - lam6 / 2:+.1e}; heavy matrix positive "
     f"{mm6['M2H_min'] > 0}")

# K7 (no Sigma: GL-C C3 record)
TR = L.Thresholds(R)
Eup = R.doublet_sector(R.point(suR, 1.1787098003866594e16, 1e4)['c'], 'up')[3]
rec7, _ = TR.evaluate(0.5681, 'D', 'W1', 1.1787098003866594e16, suR, light_E=Eup)
c3 = dict(mR_own=4.329274239769478e13, rho=1.372435175052628, rho_re=1.3684472969964072, u_spec=0.028907446268718155,
          u_match=0.002018699354959383, g4=0.5681576075122987, gL=0.5404096844572381, yt=0.4588026921148972)
errs = [rel(rec7['mR_own'], c3['mR_own']), rel(rec7['rho'], c3['rho']), rel(rec7['rho_re'], c3['rho_re']),
        rel(rec7['u_spec'], c3['u_spec']), rel(rec7['u_match'], c3['u_match']), rel(rec7['g4_match'], c3['g4']),
        rel(rec7['gL_match'], c3['gL']), rel(rec7['yt_match'], c3['yt'])]
show('K7', max(errs) < 1e-5, f"GL-C C3 record: m_R(own) {rec7['mR_own']:.8e} (GL-C 4.32927424e13), rho' {rec7['rho_re']:.6f} "
     f"(GL-C 1.368447), u_spec {rec7['u_spec']:.6f}, u_match {rec7['u_match']:.6f}; max rel dev {max(errs):.1e}")

# K8
g2S, g2R = L.Gauge2L(W), L.Gauge2L(R)
Bgl = np.array([[293.1667, 76.5, 76.5], [382.5, 194.6667, 3.0], [382.5, 3.0, 194.6667]])
okR = np.allclose(g2R.b, [14 / 3, -11 / 3, -11 / 3], atol=1e-10) and np.abs(g2R.Bm - Bgl).max() < 1e-3 and \
    np.allclose(g2R.Y4u['y'], 4.0, atol=1e-10) and np.allclose(g2R.Y4u['f'], 7.5, atol=1e-10)
okS = np.allclose(g2S.b, [-2 / 3, -26 / 3, -26 / 3], atol=1e-10) and np.allclose(g2S.b, [W.S.b[k] for k in ('4', 'L', 'R')], atol=1e-10)
show('K8', okR and okS, f'no Sigma: b {np.round(g2R.b, 6).tolist()}, B {np.round(g2R.Bm, 4).tolist()}, Y4 y {g2R.Y4u["y"].tolist()} '
     f'f {g2R.Y4u["f"].tolist()} (GL-C K4); with Sigma: b {np.round(g2S.b, 6).tolist()}, B {np.round(g2S.Bm, 4).tolist()}, '
     f'Y4 y {np.round(g2S.Y4u["y"], 6).tolist()} f {np.round(g2S.Y4u["f"], 6).tolist()} s {np.round(g2S.Y4u["s"], 6).tolist()}')
out['K8'] = dict(b_sigma=g2S.b.tolist(), B_sigma=g2S.Bm.tolist(), Y4_sigma={k: v.tolist() for k, v in g2S.Y4u.items()})

# K9
c1 = L.on_coeffs(1); z3 = 1.2020569031595943
ok1 = abs(2 * c1[0] - 3) < 1e-12 and abs(2 * c1[1] + 17 / 3) < 1e-12 and abs(2 * c1[2] - (145 / 8 + 12 * z3)) < 1e-12
b128 = L.on_b(128)
ref = [1.72246, -0.191525, 0.187422, -0.153192, 0.238434]
ok2 = all(abs(x / y - 1) < 2e-5 for x, y in zip(b128, ref))
show('K9', ok1 and ok2, f'n = 1: 2c = {[round(2 * x, 6) for x in c1[:3]]}; n = 128 b_k {[round(x, 6) for x in b128]} (GL-C {ref})')

# K10
inf = L.inflation(1e16, 0.008, 1.3e14)
show('K10', abs(inf['H'] / 2.37e13 - 1) < 3e-3 and abs(L.inflation(1.0225e16, 0.008, 1.3e14)['r'] / 0.01 - 1) < 1e-3,
     f"H(1e16) = {inf['H']:.4e} (GL-I 2.37e13); r(1.0225e16) = {L.inflation(1.0225e16, 0.008, 1.3e14)['r']:.5f}")

# K12 the vectorised beta function (FastBeta) equals GL-S's GLS.beta_c; the fast down-run equals GL-S's run_down
rng = np.random.default_rng(12)
worst = 0.0
for M_ in (W, R):
    S_ = M_.S
    for _ in range(20):
        c = rng.normal(size=S_.K)
        v = np.concatenate([rng.uniform(0.3, 0.8, 3), rng.uniform(-1.5, 1.5, 3 * len(S_.names))])
        g, fam = S_.unpack(v) if hasattr(S_, 'unpack') else (None, None)
        b0 = S_.beta_c(c, g, fam); b1 = M_.FB.beta(c, v)
        worst = max(worst, float(np.abs(b1 - b0).max() / np.abs(b0).max()))
# trajectories: the K5 record point (lambda_N 1) and a lambda_N = 1e4 point outside every evaluation set (5e16, (0.5681, D))
sdA = W.down(suS, 1.0, 1.5e15); sdB = W.down_gls(suS, 1.0, 1.5e15)
dA = float(np.abs(sdA.y[:, -1] - sdB.y[:, -1]).max() / np.abs(sdB.y[:, -1]).max())
sdC = W.down(suS, 1e4, 5e16); sdD = W.down_gls(suS, 1e4, 5e16)
dC = float(np.abs(sdC.y[:, -1] - sdD.y[:, -1]).max() / np.abs(sdD.y[:, -1]).max())
gA, gB = W.method1(sdC, suS), W.method1(sdD, suS)
dM = rel(gA['MWR'], gB['MWR']) if (gA and gB and 'MWR' in gA and 'MWR' in gB) else float('nan')
show('K12', worst < 1e-12 and dA < 1e-7 and dC < 1e-7 and (dM < 1e-7 or dM != dM),
     f'FastBeta vs GLS.beta_c on 40 random (c, couplings): max rel {worst:.1e}; down-run c(m_R) rel diff: lambda_N 1 '
     f'{dA:.1e}, lambda_N 1e4 (5e16, not an evaluation point) {dC:.1e}; M_WR rel diff there {dM:.1e}')

# K11 timings (outside every evaluation set; nothing but timings is printed)
tm = {}
t = time.time(); fit6 = L.fit_by_label('F:0.6'); su11, info11 = W.up(0.2, 'H', fit6, 6e16); tm['up-run'] = time.time() - t
t = time.time(); p11, raw11 = L.scan_point(W, su11, 5e16, 1e4, want_sph=True); tm['W-A point (lambda_N 1e4) + sph'] = time.time() - t
for lNt in (30.0, 1e2, 1e3):
    t = time.time(); L.scan_point(W, su11, 5e16, lNt); tm[f'W-A point (lambda_N {lNt:g})'] = time.time() - t
t = time.time(); _ = W.analysis(raw11['c']); tm['analysis'] = time.time() - t
TS = L.Thresholds(W)
t = time.time(); r11, g11 = TS.evaluate(0.2, 'H', 'F:0.6', 5e16, su11); tm['W-D evaluate (full)'] = time.time() - t
t = time.time(); d11 = L.doublet_eval(W, raw11, su11, mlist=[('mR', L.MR)], want_tree=False); tm['W-E evaluate (no tree)'] = time.time() - t
t = time.time(); d11t = L.tree_doublet_check(W, raw11['c'], W.light_doublet(raw11['c'])[1][3], d11['K']); tm['W-E tree check'] = time.time() - t
t = time.time(); f11 = L.flat_first(W, raw11['c']); tm['W-B multistart'] = time.time() - t
show('K11', True, 'timings (s): ' + ', '.join(f'{k} {v:.1f}' for k, v in tm.items()))
out['K11_timings'] = tm

out['all_pass'] = all(v['ok'] for k, v in out.items() if isinstance(v, dict) and 'ok' in v)
print(f"ALL PASS: {out['all_pass']}; total {time.time() - T0:.0f} s", flush=True)
json.dump(L.jclean(out), open(L.HERE / 'glw_controls_output.json', 'w'), indent=1)
