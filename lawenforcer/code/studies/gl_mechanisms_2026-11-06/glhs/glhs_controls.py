"""Test GL-HS controls (run before the freeze; machinery only). Protocol: ../working/GLHS_PROTOCOL.txt s.5.
Prints residuals, record reproductions and timings only. No point of the evaluation set (GL-W's window points and
Lambda_b^sc points at lambda_N = 1e4, protocol s.3) is evaluated: the non-evaluation point is
NE = (Lambda_b 3e15 GeV, case (0.2, H)), outside every GL-W window (max upper edge 2.518e15) and outside the case list;
the record point is GL-H's referee fixed point at X1 (lambda_N = 1), working/referee_glh/ref_fp_output.txt.
Usage: python glhs_controls.py  ->  glhs_controls_run<N>_output.txt (stdout), glhs_controls_output.json"""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import glhs_lib as G
L, W, gr = G.L, G.W, G.gr

out = {}
T0 = time.time()
hs = G.HS(); S = hs.S; H = hs.H; C = hs.C
print(f'init {time.time() - T0:.1f} s', flush=True)

# ---------------- K1 polynomial Yukawa beta
PY = hs.PY
worst, resmax = PY.check(S, ntest=30)
worst2, resmax2 = PY.check(S, ntest=10, seed=21, physical=False)
out['K1'] = dict(fitres_A=PY.fitres_A, fitres_B=PY.fitres_B, proj_res_max_fit=PY.proj_res_max, max_rel_diff=worst,
                 proj_res_max_test=resmax, max_rel_diff_allfam=worst2, proj_res_allfam=resmax2)
print(f"K1 PolyYukawa: fit residuals A {PY.fitres_A:.2e} B {PY.fitres_B:.2e}; random points (f on 3 families, y and s on "
      f"family 3, random gauge couplings): max rel diff {worst:.2e}, projection residual of the original "
      f"<= {max(resmax, PY.proj_res_max):.2e}; with y, s on every family (outside the model): diff {worst2:.2e}, "
      f"residual {resmax2:.2e}", flush=True)

# ---------------- K2 up-run: polynomial vs GL-S's run_up (no boundary, no Lambda_b: not decisive)
K2 = []
for (fm, pat, y, s) in ((0.2, 'H', 0.9, 0.3), (0.5681, 'D', 1.6, 0.05), (0.4, 'D', 0.6, 1.7)):
    t0 = time.time(); su1 = hs.run_up(fm, pat, y, s, 3e16); t1 = time.time() - t0
    t0 = time.time(); su0 = S.run_up(gr.G0, H.fam(fm, pat, y, s), 3e16); t2 = time.time() - t0
    t_ok0 = su0.t_events[0][0] if len(su0.t_events[0]) else math.log(3e16)
    tt = np.linspace(math.log(gr.MR), min(su1.t_ok, t_ok0) - 1e-6, 60)
    d = max(float(np.abs(su1.sol(t) - su0.sol(t)).max() / np.abs(su0.sol(t)).max()) for t in tt)
    K2.append(dict(case=[fm, pat], y=y, s=s, max_rel=d, t_ok_poly=su1.t_ok, t_ok_orig=float(t_ok0), sec_poly=t1, sec_orig=t2))
    print(f"K2 up-run ({fm},{pat}) y {y} s {s}: max rel diff {d:.2e}; blow ln mu {su1.t_ok:.6f} vs {t_ok0:.6f}; "
          f"{t1:.2f} s vs {t2:.2f} s", flush=True)
out['K2'] = K2

# ---------------- K3 down-run: FastBeta vs GLS.run_down at lambda_N 1e4, non-B1 boundary, NE point
NE_LB, NE_CASE = 3e15, (0.2, 'H')
su = hs.run_up(NE_CASE[0], NE_CASE[1], 0.9, 0.3, 3e16)
K3 = []
for cfg in ((1.0, 1.0), (0.3, 0.5)):
    c0 = hs.c0(1e4, *cfg)
    sdA = hs.run_down(su, c0, NE_LB, gr.MR)
    sdB = S.run_down(su, c0, NE_LB)
    tt = np.linspace(math.log(NE_LB) - 0.05, math.log(gr.MR), 40)
    d = max(float(np.abs(sdA.sol(t) - sdB.sol(t)).max() / np.abs(sdB.sol(t)).max()) for t in tt)
    K3.append(dict(cfg=cfg, max_rel=d))
    print(f'K3 down-run FastBeta vs GLS.beta_c at NE, cfg {cfg}: max rel diff {d:.2e}', flush=True)
out['K3'] = K3

# ---------------- K5 symmetry of the blocks under Phi -> -Phi (y -> -y), Sigma -> -Sigma (s -> -s), NE point
ev = G.Evaluator(hs)
st = G.Setting(*NE_CASE)
K5 = []
for (y, s) in ((0.9, 0.3), (1.4, 0.02), (0.5, 1.2)):
    r0 = ev.at(st, NE_LB, (1.0, 1.0), y, s, want_gw=False)
    r1 = ev.at(st, NE_LB, (1.0, 1.0), y, -s, want_gw=False)
    r2 = ev.at(st, NE_LB, (1.0, 1.0), -y, s, want_gw=False)
    e = []
    for r in (r1, r2):
        for blk in ('Mu', 'Md'):
            a, b = np.array(r0[blk]), np.array(r[blk])
            e.append(max(abs(a[0] - b[0]), abs(a[1] - b[1]), abs(a[2] + b[2])) / max(abs(a).max(), 1e-300))
    K5.append(dict(y=y, s=s, max_rel=max(e), imag=max(r0['imag'], r1['imag'], r2['imag']),
                   cross=max(r0['cross'], r1['cross'], r2['cross'])))
    print(f'K5 symmetry at NE (y {y}, s {s}): diagonal equal and phi-sigma entry odd to {max(e):.2e}; imaginary parts '
          f'{K5[-1]["imag"]:.1e}; up-down cross block {K5[-1]["cross"]:.1e}', flush=True)
out['K5'] = K5

# ---------------- K6 decoupling of the non-B1 boundaries at lambda_N = 1e4 (NE point; relative distances only)
cms = {}
for cfg in ((1.0, 1.0), (0.3, 0.5), (1.0, 0.5), (0.3, 1.0)):
    sd = hs.run_down(su, hs.c0(1e4, *cfg), NE_LB, gr.MR)
    cms[cfg] = sd.sol(math.log(gr.MR))
ref = cms[(0.3, 0.5)]
K6 = {str(k): float(np.abs(v - ref).max() / np.abs(ref).max()) for k, v in cms.items()}
# the same at lambda_N = 1e3 (rate of convergence)
cms3 = {}
for cfg in ((0.3, 0.5), (1.0, 0.5), (0.3, 1.0)):
    sd = hs.run_down(su, hs.c0(1e3, *cfg), NE_LB, gr.MR)
    cms3[cfg] = sd.sol(math.log(gr.MR))
ref3 = cms3[(0.3, 0.5)]
K6_1e3 = {str(k): float(np.abs(v - ref3).max() / np.abs(ref3).max()) for k, v in cms3.items()}
# the bi-O(n) couplings (A^2, P^2, AP projections) just below Lambda_b: kappa / sqrt(lN lP) along the run
sdx = hs.run_down(su, hs.c0(1e4, 0.3, 1.0), NE_LB, gr.MR)
proj = []
Mproj = np.array([H.A2, H.P2, H.AP]).T
for dt in (0.0, 0.01, 0.1, 1.0):
    c = sdx.sol(math.log(NE_LB) - dt)
    co, *_ = np.linalg.lstsq(Mproj, c, rcond=None)
    proj.append(dict(dt=dt, lN=float(co[0]), lP=float(co[1]), two_kappa=float(co[2]),
                     sb_eff=float(co[2] / (2 * math.sqrt(abs(co[0] * co[1]))))))
out['K6'] = dict(lN1e4_rel_to_rho0p3_sb0p5=K6, lN1e3_rel=K6_1e3, proj_rho0p3_sb1=proj)
print(f'K6 decoupling at NE (lambda_N 1e4): max |c_mR - c_mR(0.3,0.5)|/max|c| = {K6}', flush=True)
print(f'K6 same at lambda_N 1e3 (non-B1 only): {K6_1e3}', flush=True)
for p in proj:
    print(f"K6 (rho 0.3, s_b 1) projections on (A^2, P^2, AP) {p['dt']} e-folds below Lambda_b: lN {p['lN']:.4g} "
          f"lP {p['lP']:.4g} s_b,eff {p['sb_eff']:.3e}", flush=True)

# ---------------- K9 closed-form conditions vs GL-H's light_state (random blocks)
rng = np.random.default_rng(3); worst = 0.0; agree = 0; ntry = 400
for _ in range(ntry):
    Mu = rng.normal(size=(2, 2)) * 0.05; Mu = Mu + Mu.T + 0.1 * np.eye(2)
    Md = rng.normal(size=(2, 2)) * 0.05; Md = Md + Md.T + 0.1 * np.eye(2)
    y, s = rng.uniform(0.3, 1.8), 10 ** rng.uniform(-2.4, 0.3); sig = rng.choice([1, -1])
    c = G.conditions((np.array([Mu[0, 0]]), np.array([Mu[1, 1]]), np.array([Mu[0, 1]])),
                     (np.array([Md[0, 0]]), np.array([Md[1, 1]]), np.array([Md[0, 1]])), np.array([y]), np.array([s]), sig)
    if not c['ok'][0]:
        continue
    wu, U = np.linalg.eigh(Mu); u0 = U[:, 0].astype(complex)
    d = np.array([c['cd'][0], c['sd'][0]]); beta = math.atan(c['tb'][0])
    LS = H.light_state(Mu.astype(complex), Md.astype(complex), u0, d, beta)
    worst = max(worst, abs(LS['lam'] - c['lam'][0]), abs(LS['Enorm'] - c['Enorm'][0]))
    agree += int(bool(LS['lowest']) == bool(c['S1'][0]))
out['K9'] = dict(max_abs_diff=worst, S1_agree=agree, n=ntry)
print(f'K9 conditions() vs GL-H light_state on random blocks: max |d lam|, |d E| {worst:.2e}; S1 agrees {agree} times',
      flush=True)

# ---------------- K4 + K8: GL-H record reproduction (referee fixed point, X1, lambda_N = 1) with this code
cfgX = ((1.5e15, 1.0, 0.4, 'D'), 1.0, 1.0)
(LbX, lNX, fmX, patX), rhoX, sbX = cfgX
stX = G.Setting(fmX, patX)
yX, sX, tbX = 0.826854, -0.003589, 1.5
betaX = math.atan(tbX); sbt = math.sin(betaX)
# GL-H's referee parametrisation (ref_fp.pars): cd = YD/(sb y), sd = ssg sqrt(1 - cd^2), s = XD/(sb sd); ssg = +1
cd = L.YD / (sbt * yX); sdv = math.sqrt(1 - cd * cd); sX2 = L.XD / (sbt * sdv)
t0 = time.time()
rX = ev.at(stX, LbX, (rhoX, sbX), yX, sX2, want_gw=True, lN=lNX); bl = rX['bl']
t_eval = time.time() - t0
LS, u0 = G.light_from(hs, bl, np.array([cd, sdv]), betaX, yX, sX2)
gw = rX['gw']
h = LS['h']; rdir = H.real_dir(h)
cR = rX['c_m']
(lD, Kp, Lh), pres = H.plane(cR, rdir)
hbd = float(np.real(h.conj() @ np.block([[bl['Mu'], np.zeros((2, 2))], [np.zeros((2, 2)), bl['Md']]]) @ h))
E = LS['M4'][:2, 2:]
Eh = hs.E_hess(E)
mass_r = float(rdir @ (np.tensordot(cR, S.H_D5, axes=1) + Eh) @ rdir)
two_GLH = 4 * (Lh - Kp * Kp / (4 * gw['B']))
Kf = Kp + (LS['lam'] - hbd) / 2
two_E = 4 * (Lh - Kf * Kf / (4 * gw['B']))
t0 = time.time()
mf0, mfmin0, _ = G.tree_multifield_E(hs, cR, rdir, LS['lam'], 0.0 * Eh)
mfE, mfminE, rmass = G.tree_multifield_E(hs, cR, rdir, LS['lam'], Eh)
g_m, fam_m = hs.unpack(rX['su'].sol(math.log(gr.MR)))
V1a, _ = G.V1_heavy_E(hs, cR, g_m, fam_m, gw['v'], rdir, LS['lam'], gr.MR, 0.0 * E)
a4a, spa = L.GLH.quartic_coef(V1a, gw['v'])
V1b, _ = G.V1_heavy_E(hs, cR, g_m, fam_m, gw['v'], rdir, LS['lam'], gr.MR, E)
a4b, spb = L.GLH.quartic_coef(V1b, gw['v'])
t_match = time.time() - t0
t0 = time.time()
iv = G.iv_at(hs, gw['c_e'], gw['g'], gw['fam'], gw, E)
t_iv = time.time() - t0
lam_GLH = two_GLH + mf0 + 4 * a4a
out['K4'] = dict(lam_h=LS['lam'], eig=LS['eig'], Enorm=LS['Enorm'], lowest=LS['lowest'], MWR=gw['MWR'], conv=gw['conv'],
                 two_field_GLH=two_GLH, dl_mf_GLH=mf0, dl_1loop_GLH=4 * a4a, lam_mR_GLH=lam_GLH,
                 Div_tree=iv['Delta_iv_tree'], Div_CW=iv['Delta_iv_CW'],
                 record=dict(lam_h=0.08593, eig=[0.07988, 0.08422, 0.0854, 0.08593], Enorm=7.984e-4, MWR=5.6869705e13,
                             two_field=-0.15411602, dl_mf=-1.6055e-5, dl_1loop=0.0020139, lam_mR=-0.15211817,
                             Div_tree=-0.0098291223, Div_CW=-0.0066574243))
out['K8'] = dict(K_plane=Kp, hbd_over_2=hbd / 2, lam_h_over_2=LS['lam'] / 2, K_full=Kf, r_mass_with_E=mass_r,
                 r_mass_after_tuning=rmass, two_field_E=two_E, dl_mf_E=mfE, dl_1loop_E=4 * a4b, plane_res=pres)
print(f"K4 GL-H record (X1 referee fixed point, tan b 1.5, y {yX}): lam_h {LS['lam']:.5f} (rec 0.08593), eig "
      f"{[round(x, 5) for x in LS['eig']]} (rec [0.07988, 0.08422, 0.0854, 0.08593]), |E| {LS['Enorm']:.3e} (rec 7.984e-4), "
      f"h lowest {LS['lowest']} (rec False), M_WR {gw['MWR']:.6e} (rec 5.68697e13, {gw['conv']})", flush=True)
print(f"K4   two-field {two_GLH:+.6f} (rec -0.154116), dl_mf {mf0:+.3e} (rec -1.606e-5), dl_1loop {4 * a4a:+.6f} "
      f"(rec +0.0020139), lambda(m_R) {lam_GLH:+.6f} (rec -0.152118); Delta_iv tree {iv['Delta_iv_tree']:+.6f} "
      f"(rec -0.009829), CW {iv['Delta_iv_CW']:+.6f} (rec -0.006657)", flush=True)
print(f"K8 E in K: K_plane {Kp:.6f} = h^dag blockdiag h / 2 {hbd / 2:.6f}; lam_h/2 {LS['lam'] / 2:.6f}; "
      f"r.(V''+E).r {mass_r:.6f} = lam_h {LS['lam']:.6f}; r mass after tuning {rmass:.1e}; two-field with E "
      f"{two_E:+.6f}; dl_mf with E {mfE:+.3e}; dl_1loop with E {4 * a4b:+.6f}", flush=True)

# ---------------- K10 timings
out['K10'] = dict(eval_at_record=t_eval, matching=t_match, iv=t_iv)
print(f'K10 timings: one exact evaluation {t_eval:.2f} s; matching (two thresholds variants) {t_match:.1f} s; (iv) '
      f'{t_iv:.1f} s', flush=True)

# ---------------- K7 interpolation accuracy at NE (B1 and (0.3, 0.5)); error metrics only
t0 = time.time()
combos = [(NE_LB, (1.0, 1.0)), (NE_LB, (0.3, 0.5))]
mp = G.build_map(ev, st, combos)
t_map = time.time() - t0
print(f'K7 map at NE ({len(G.YGRID)} x {len(G.SGRID)} grid, 2 boundaries): {t_map:.0f} s; admissible fraction '
      f'{mp["adm"].mean():.3f}; max imaginary part {np.nanmax(mp["imag"]):.1e}', flush=True)
rng = np.random.default_rng(17)
K7 = {}
for k, (Lb, cfg) in enumerate(combos):
    ip = G.Interp(mp, k)
    errs = dict(Mu=0.0, Md=0.0, RG=0.0, S1m=0.0, E=0.0, RP=0.0, lam=0.0)
    nt = 0; nflip = 0
    for _ in range(45):
        y = float(rng.uniform(0.1, 1.95)); s = float(10 ** rng.uniform(math.log10(0.004), math.log10(2.0)))
        if ip.t_ok(np.array([y]), np.array([s]))[0] < math.log(Lb) + 0.05:
            continue
        r = ev.at(st, Lb, cfg, y, s, want_gw=False)
        if not r['adm']:
            continue
        Mu_i, Md_i = ip.blocks(np.array([y]), np.array([s]))
        scale = max(abs(np.array(r['Mu'])).max(), abs(np.array(r['Md'])).max())
        errs['Mu'] = max(errs['Mu'], float(np.abs(np.array([x[0] for x in Mu_i]) - np.array(r['Mu'])).max() / scale))
        errs['Md'] = max(errs['Md'], float(np.abs(np.array([x[0] for x in Md_i]) - np.array(r['Md'])).max() / scale))
        Mu_e = tuple(np.array([x]) for x in r['Mu']); Md_e = tuple(np.array([x]) for x in r['Md'])
        for sig in (1, -1):
            ci = G.conditions(Mu_i, Md_i, np.array([y]), np.array([s]), sig)
            ce = {kk: float(vv[0]) for kk, vv in G.conditions(Mu_e, Md_e, np.array([y]), np.array([s]), sig).items()}
            if not ci['ok'][0]:
                continue
            errs['RG'] = max(errs['RG'], abs(float(ci['RG'][0]) - ce['RG']))
            errs['S1m'] = max(errs['S1m'], abs(float(ci['S1_margin'][0]) - ce['S1_margin']))
            errs['E'] = max(errs['E'], abs(float(ci['Enorm'][0]) - ce['Enorm']))
            errs['RP'] = max(errs['RP'], abs(float(G.wrap_pi(ci['RP'][0] - ce['RP']))))
            errs['lam'] = max(errs['lam'], abs(float(ci['lam'][0]) - ce['lam']))
            nflip += int(bool(ci['S1'][0]) != bool(ce['S1']))
        nt += 1
    K7[str(cfg)] = dict(errs, ntest=nt, S1_flips=nflip)
    print(f"K7 interpolation at NE cfg {cfg} ({nt} random admissible off-grid points): max rel entry error Mu "
          f"{errs['Mu']:.1e} Md {errs['Md']:.1e}; abs errors R_G {errs['RG']:.1e}, S1 margin {errs['S1m']:.1e}, |E| "
          f"{errs['E']:.1e}, R_P {errs['RP']:.1e} rad, lam_h {errs['lam']:.1e}; S1 classification flips {nflip}", flush=True)
out['K7'] = dict(map_sec=t_map, adm_fraction=float(mp['adm'].mean()), per_cfg=K7)
out['total_sec'] = time.time() - T0
json.dump(L.clean(out), open(HERE / 'glhs_controls_output.json', 'w'), indent=1)
print(f'controls done in {time.time() - T0:.0f} s', flush=True)
