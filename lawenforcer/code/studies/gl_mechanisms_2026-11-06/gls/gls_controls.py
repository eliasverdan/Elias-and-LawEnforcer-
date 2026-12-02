"""GL-S pre-freeze controls and machinery tests (no decisive quantity is computed or printed).
K0  W1 reproduction with this folder's code on the 21-element PQ-neutral (Delta_R, Delta_L, Phi) basis: at W1's
    in-band points (0.5681, S) and (0.5681, D), lambda_N = 1, Lambda_b = 1e16: mu*, A, B, M_WR and the Phi block at m_R
    against W1's scan records (w1/w1_scan_out).
K1  FastVS (Sigma model) against the basis code: values and gradients at random points, random coefficients.
K2  parity and PQ of the Sigma-model beta function: |P^T b - b| for a parity-even c with the Sigma Yukawa (the fit
    F_0.5 values at m_R) and W1's couplings; the gauge b's with Sigma.
K3  Yukawa up-run with Sigma for one fit (F_0.5, pattern D, f = 0.5681): projection residual and timing (the
    admissibility of the fits is computed after the freeze).
K4  timing of one down-run, GW step, sector analysis and FastVS build + multistart at a point outside every evaluation
    set (Lambda_b = 5e16, lambda_N = 0.05, (0.2, H), F_0.5); no physics output is printed.
K5  sector decomposition: orthonormality and completeness of the 8 sectors (asserted in GLS._sectors).
Usage: python gls_controls.py"""
import sys, time, json, math, glob, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gls_rg as gr

out = {}
# ---------------- K0 ----------------
t0 = time.time()
w = gr.GLS('rlp')
W1REC = {}
for f in sorted(glob.glob(str(gr.gm.W1_DIR / 'w1_scan_out' / '*.jsonl'))):
    for l in open(f, encoding='utf-8'):
        r = json.loads(l)
        if r['Lb'] == 1e16 and r['lambdaN'] == 1.0 and r['fmax'] == 0.5681 and r['pattern'] in ('D', 'S'):
            W1REC[r['pattern']] = r
k0 = {}
for pat in ('S', 'D'):
    fam0 = [{'f': 0.5681 * gr.PATS[pat][i], 'y': (gr.YT if i == 2 else 0.0)} for i in range(3)]
    su = w.run_up(gr.G0, fam0, 2.435e18)
    sd = w.run_down(su, 1.0 * w.cN, 1e16)
    G = w.gw(sd, su)
    cR = sd.y[:, -1]
    Vpp = np.tensordot(cR, w.H_D5, axes=1)
    o = w.C.off['P']
    blk = Vpp[o:o + 8, o:o + 8]
    up = [0, 2, 4, 6]; dn = [1, 3, 5, 7]
    ku = float(np.mean(np.linalg.eigvalsh(blk[np.ix_(up, up)]))); kd = float(np.mean(np.linalg.eigvalsh(blk[np.ix_(dn, dn)])))
    ref = W1REC[pat]
    rb = np.array(ref['P2']['Phi_block_eigs'])
    k0[pat] = dict(mustar=G['mustar'], mustar_W1=ref['GW']['mustar'], MWR=G['MWR'], MWR_W1=ref['GW']['MWR'],
                   A=G['A'], A_W1=ref['GW']['A'], B=G['B'], B_W1=ref['GW']['B'],
                   VD5_mR=float(cR @ w.vD5), VD5_mR_W1=ref['VD5_mR'],
                   phi_up=ku, phi_dn=kd, phi_up_W1=float(rb[4:].mean()), phi_dn_W1=float(rb[:4].mean()),
                   yuk_res=w.maxres)
    print(f"K0 ({pat}): M_WR {G['MWR']:.6e} vs W1 {ref['GW']['MWR']:.6e} (rel {G['MWR'] / ref['GW']['MWR'] - 1:+.1e}); "
          f"mu* {G['mustar']:.6e} vs {ref['GW']['mustar']:.6e}; B {G['B']:.6e} vs {ref['GW']['B']:.6e}; "
          f"V(D5,m_R) {cR @ w.vD5:+.6e} vs {ref['VD5_mR']:+.6e}; Phi up/dn at m_R {ku:.6f}/{kd:.6f} vs W1 "
          f"{rb[4:].mean():.6f}/{rb[:4].mean():.6f}", flush=True)
out['K0'] = k0
print(f'K0 time {time.time() - t0:.0f} s', flush=True)

# ---------------- K1, K2, K5 ----------------
t0 = time.time()
S = gr.GLS('sigma')
print(f'Sigma model loaded in {time.time() - t0:.0f} s (K5 sector check passed); gauge b with Sigma: {S.b}', flush=True)
rng = np.random.default_rng(5)
c = rng.normal(size=S.K)
t1 = time.time(); fv = gr.FastVS(S, c); tb = time.time() - t1
X = rng.normal(size=(3, S.C.n))
V, Gd = fv.val_grad(X)
Vr = np.array([c @ S.M.B.val(x) for x in X]); Gr = np.array([c @ S.M.B.grad(x) for x in X])
k1 = dict(val_rel=float(np.abs(V - Vr).max() / np.abs(Vr).max()), grad_rel=float(np.abs(Gd - Gr).max() / np.abs(Gr).max()), build_s=tb)
print(f"K1 FastVS: value rel err {k1['val_rel']:.1e}, gradient rel err {k1['grad_rel']:.1e}; build {tb:.0f} s", flush=True)
out['K1'] = k1
del fv
F = gr.fit_F(0.5)
fam = [{'f': 0.5681, 'y': 0.0, 's': 0.0}, {'f': 0.5681, 'y': 0.0, 's': 0.0}, {'f': 0.5681, 'y': F['y'], 's': F['s']}]
c0 = 0.7 * S.cN
b = S.beta_c(c0, gr.G0, fam)
ferm = np.zeros(S.K)
for key, Fv in S.Fm.items():
    ferm -= sum(np.prod([cp[s] for s in key]) for cp in fam) * Fv
k2 = dict(c0_parity=float(np.abs(S.Pm.T @ c0 - c0).max()), beta_parity=float(np.abs(S.Pm.T @ b - b).max() / np.abs(b).max()),
          ferm_parity=float(np.abs(S.Pm.T @ ferm - ferm).max() / max(np.abs(ferm).max(), 1e-300)), fit=F)
print(f"K2 parity: |P^T c0 - c0| {k2['c0_parity']:.1e}; |P^T b - b|/|b| {k2['beta_parity']:.1e}; fermion part "
      f"{k2['ferm_parity']:.1e}; fit F_0.5 residual {F['fit_residual']:.1e}", flush=True)
out['K2'] = k2

# ---------------- K3 ----------------
t0 = time.time()
su = S.run_up(gr.G0, fam, 2.435e18)
k3 = dict(yuk_proj_res=S.maxres, seconds=time.time() - t0, status=int(su.status))
print(f"K3 Yukawa up-run (F_0.5, D, 0.5681): projection residual {S.maxres:.1e}, {k3['seconds']:.0f} s", flush=True)
out['K3'] = k3

# ---------------- K4 (timing only; no physics printed) ----------------
fam4 = [{'f': 0.2 * gr.PATS['H'][i], 'y': (F['y'] if i == 2 else 0.0), 's': (F['s'] if i == 2 else 0.0)} for i in range(3)]
t0 = time.time(); su4 = S.run_up(gr.G0, fam4, 2.435e18); tu = time.time() - t0
t0 = time.time(); sd4 = S.run_down(su4, 0.05 * S.cN, 5e16); td = time.time() - t0
t0 = time.time(); G4 = S.gw(sd4, su4); tg = time.time() - t0
cc = G4['cs'] if G4 else sd4.y[:, -1]
t0 = time.time(); A4 = S.analyze(cc); ta = time.time() - t0
t0 = time.time(); ff, fv4 = gr.flat_first(S, cc, nrand=4); tf = time.time() - t0
del fv4
k4 = dict(run_up_s=tu, run_down_s=td, gw_s=tg, analyze_s=ta, flat_first_s_with_4_random=tf, nstarts=ff['nstarts'],
          symmetry_checks=dict(hol_max=A4['hol_max'], off_sector_max=A4['off_sector_max'], PS_Delta_coupling=A4['PS_Delta_coupling']))
print(f"K4 timing: up {tu:.1f} s, down {td:.1f} s, GW {tg:.1f} s, analyze {ta:.1f} s, flat-first ({ff['nstarts']} starts) {tf:.0f} s; "
      f"symmetry checks of the D5 block: holomorphic part {A4['hol_max']:.1e}, off-sector {A4['off_sector_max']:.1e}, "
      f"Phi/Sigma-Delta coupling {A4['PS_Delta_coupling']:.1e}", flush=True)
out['K4'] = k4
json.dump(out, open(HERE / 'gls_controls_output.json', 'w'), indent=1, default=float)
print('controls done')
