"""Test GL-C machinery controls, run BEFORE the protocol freeze (no decisive quantity is computed here).
K1  V3 evaluator: V = V3.phi^3/24 and V'' = V3.phi/2 against W1's basis code (val, hess) at random c, phi.
K2  one-loop beta from the sample-point machinery against W1's engine (w.beta_c) at random c and m_R couplings.
K3  O(n) control in W1's model: at c = lambda c_N with g = y = f = 0 the two-loop beta must be
    -12 (3n + 14) lambda^3 c_N / (16 pi^2)^2 (n = 128), i.e. -(3n+14)/3 g^3 for g = 6 lambda (Machacek-Vaughn).
K4  two-loop gauge coefficients against W1's v2l.py matrix and the Dirac term 4 y^2 (and the referee's Majorana
    term 7.5 sum f^2, W1 m1).
K5  W1 record values (not new): M_WR at Lambda_b = 1e16, lambda_N = 30 and 1 (k3_scan_output.json), one loop.
K6  timing: one two-loop beta evaluation; one lambda_N = 1e4 down-run at Lambda_b = 2.435e18 (no M_WR printed).
K7  Schur checks of the two-loop wave-function pieces at a generic c (spread of Lambda^2 over probe coordinates,
    off-diagonal and diagonal spread of Q).
Usage: python controls_prefreeze.py > controls_prefreeze_run<N>_output.txt"""
import sys, math, time, json
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
import glc_common as G

t0 = time.time()
m = G.Model()
w = m.w; C = m.C
rng = np.random.default_rng(1)
out = {}
# K1
c = rng.normal(size=w.K)
phi = rng.normal(size=(2, C.n))
V3 = G.V3Eval(w, c).v3(phi)
v_from = np.einsum('xabc,xa,xb,xc->x', V3, phi, phi, phi) / 24
v_ref = np.array([c @ w.M.B.val(p) for p in phi])
H_from = 0.5 * np.einsum('xabc,xc->xab', V3, phi)
H_ref = np.array([np.tensordot(c, np.array(w.M.B.hess(p)), axes=1) for p in phi])
out['K1'] = dict(val=float(np.abs(v_from - v_ref).max() / np.abs(v_ref).max()), hess=float(np.abs(H_from - H_ref).max() / np.abs(H_ref).max()),
                 symm=float(np.abs(V3 - V3.transpose(0, 2, 1, 3)).max()))
print('K1 V3 evaluator vs basis code: rel. dev. value', out['K1']['val'], '; Hessian', out['K1']['hess'], '; symmetry', out['K1']['symm'], flush=True)
# K2
fam = G.fam0_of(0.5681, 'H')
b_eng = w.beta_c(c, G.G0, fam)
b_smp = m.beta1_sample(c, G.G0, fam)
pq0 = w.pq == 0
out['K2'] = float(np.abs(b_eng - b_smp).max() / np.abs(b_eng).max())
print('K2 one-loop beta, sample-point machinery vs W1 engine: max rel. dev.', out['K2'], flush=True)
# K3
n = C.n
for lam in (0.5, 2.0):
    t1 = time.time()
    b2, dg = m.beta2(lam * w.cN, {'4': 0.0, 'L': 0.0, 'R': 0.0}, [{'f': 0.0, 'y': 0.0}] * 3)
    ref = -12 * (3 * n + 14) * lam ** 3 * w.cN / G.K16 ** 2
    dev = np.abs(b2 - ref).max() / np.abs(ref).max()
    out[f'K3_lam{lam}'] = dict(dev=float(dev), fit_res=dg['fit_res'], lam2=dg['Lam2'], sec=time.time() - t1)
    print(f'K3 O(n) control lambda_N = {lam}: max rel. dev. from -12(3n+14) l^3 c_N: {dev:.2e}; fit residual '
          f'{dg["fit_res"]:.1e}; Lambda^2 per group {np.round(dg["Lam2"], 6)} (expect 2(n+2) l^2 = {2 * (n + 2) * lam ** 2}); '
          f'{time.time() - t1:.1f} s', flush=True)
# K4
b1, Bm, Y4u = m.gauge_coeffs()
Bv2l = np.array([[293.1666667, 76.5, 76.5], [382.5, 194.6666667, 3.0], [382.5, 3.0, 194.6666667]])
out['K4'] = dict(b=b1.tolist(), Bm=Bm.tolist(), Y4_y=Y4u['y'].tolist(), Y4_f=Y4u['f'].tolist(),
                 dev_B=float(np.abs(Bm - Bv2l).max()))
print('K4 one-loop b:', np.round(b1, 6), '(W1: 4.6667, -3.6667, -3.6667)')
print('   two-loop B:', np.round(Bm, 4).tolist(), '; max |B - v2l| =', f'{out["K4"]["dev_B"]:.1e}')
print('   Y4 per unit y (one family):', np.round(Y4u['y'], 6), '(v2l: 4); per unit f (one family):', np.round(Y4u['f'], 6),
      '(referee W1 m1: 7.5)', flush=True)
# K5 record values, one loop (control: k3_scan_output.json)
rec = {(0.5681, 'D', 30.0): 5.1059e13, (1e-5, 'H', 30.0): 6.1832e13, (0.5681, 'D', 1.0): 6.6211e13}
for (fm, pat, lN), ref in rec.items():
    su = m.run_up(G.fam0_of(fm, pat), 2.435e18)
    sd = m.run_down_1L(su, lN * w.cN, 1.0e16, math.log(G.MR))
    r = m.gw_method1(sd, su)
    print(f'K5 record control f {fm} {pat} lambda_N {lN} Lambda_b 1e16: M_WR {r["MWR"]:.5e} (record {ref:.4e}; ratio {r["MWR"] / ref:.5f})', flush=True)
    out[f'K5_{fm}_{pat}_{lN}'] = r['MWR'] / ref
# K6 timing
t1 = time.time(); su = m.run_up(G.fam0_of(0.5681, 'D'), 2.435e18, loops=2); tu = time.time() - t1
t1 = time.time(); sd = m.run_down_1L(su, 1e4 * w.cN, 2.435e18, math.log(G.MR)); td = time.time() - t1
print(f'K6 timing: two-loop up-run {tu:.1f} s; lambda_N = 1e4 down-run from 2.435e18 {td:.1f} s ({sd.nfev} rhs calls; status {sd.status})', flush=True)
t1 = time.time(); g_, fam_ = su.unpack(su.sol(math.log(1e15)))
b2, dg = m.beta2(sd.sol(math.log(1e15)), g_, fam_, return_parts=True)
tb = time.time() - t1
print(f'K6 timing: one full two-loop beta evaluation {tb:.1f} s; fit residual {dg["fit_res"]:.1e}', flush=True)
# K7 Schur checks
print(f'K7 Schur checks at a generic flow point: Lambda^2 probe spread {dg["lam2_spread"]:.1e}; Q off-diagonal '
      f'{dg["Q_offdiag"]:.1e}; Q diagonal spread within groups {dg["Q_diag_spread"]:.1e}; Q per group {np.round(dg["Qg"], 6)}', flush=True)
pq_leak = float(np.abs(b2[~pq0]).max() / np.abs(b2).max())
par_leak = float(np.abs(w.Pm.T @ b2 - b2).max() / np.abs(b2).max())
print(f'K7 two-loop beta: PQ-charged components {pq_leak:.1e} (relative); parity violation {par_leak:.1e}', flush=True)
out['K7'] = dict(lam2_spread=dg['lam2_spread'], Q_offdiag=dg['Q_offdiag'], Q_diag_spread=dg['Q_diag_spread'], pq_leak=pq_leak, par_leak=par_leak)
# K8 (added in run 2, after the run-1 timing): diagonal-only Yukawa invariants (Schur) against the full matrices,
# and the timing of the production call (no parts, diagonal invariants, 44 sample points)
cpt = sd.sol(math.log(1e15))
b_full, _ = m.beta2(cpt, g_, fam_, full_inv=True, project=False)
b_diag, _ = m.beta2(cpt, g_, fam_, full_inv=False, project=False)
out['K8'] = float(np.abs(b_full - b_diag).max() / np.abs(b_full).max())
print(f'K8 diagonal-only Yukawa invariants vs full: max rel. dev. of the two-loop beta {out["K8"]:.1e}', flush=True)
m44 = G.Model(npts=44, verbose=False)
t1 = time.time(); b44, d44 = m44.beta2(cpt, g_, fam_); t44 = time.time() - t1
out['K8_timing_44'] = t44; out['K8_44_vs_50'] = float(np.abs(b44 - b_diag).max() / np.abs(b_diag).max())
print(f'K8 production call (44 points, diagonal invariants): {t44:.1f} s; fit residual {d44["fit_res"]:.1e}; '
      f'44 vs 50 points: max rel. dev. {out["K8_44_vs_50"]:.1e}', flush=True)
json.dump(out, open(G.HERE / 'controls_prefreeze_output.json', 'w'), indent=1, default=float)
print(f'done in {time.time() - t0:.0f} s')
