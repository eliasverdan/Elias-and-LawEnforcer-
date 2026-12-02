"""Referee W5, item 5: 'D5 flat first' at the crossing, with own couplings c(mu*) (ref_common flow) and an own
multistart: BFGS on the scale-invariant F(p) = V4(p)/|p|^4 (W1 used L-BFGS-B on a radial penalty), 11 special + 40
random starts with a different seed. V4 and its gradient from W1's evaluator FastV2 (exact, W1 control); spot values
from the basis code w.M.B.val. Also the spherical Hessian of V4 at n_D5 (own projection). Cases: S3 (0.5681, D),
S3 (1e-5, H), S1 (0.5681, D). 3 quartic runs."""
import sys, json, math, time, pathlib
import numpy as np
from scipy.optimize import minimize
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
t0 = time.time()
import ref_common as rc
from fastv2 import FastV2
from w1_rg import special_starts
w, C = rc.w, rc.C
sp = special_starts(w)
rng = np.random.default_rng(2026)
def log(*a): print(f'[{time.time() - t0:6.1f} s]', *a, flush=True)
def diag(q):
    HR = C.tensor(q, 'R').reshape(8, 8); HL = C.tensor(q, 'L').reshape(8, 8); P = C.tensor(q, 'P')
    nR, nL, nP = np.linalg.norm(HR), np.linalg.norm(HL), np.linalg.norm(P)
    big = HR if nR >= nL else HL
    sv = np.linalg.svd(big, compute_uv=False)
    return dict(normR=float(nR), normL=float(nL), normP=float(nP), sv2_over_sv1=float(sv[1] / sv[0]))
OUT = {}
for p, case in (('S3', (0.5681, 'D')), ('S3', (1e-5, 'H')), ('S1', (0.5681, 'D'))):
    Mb, Lam = rc.S_POINTS[p]
    up = rc.UpRun(rc.f0_of(*case), Mb=Mb); r = rc.flow(up, Lam, 300.0); cs = r['cs']
    fv = FastV2(w, cs)
    def F(x):
        V, G = fv.val_grad(x[None, :]); V = V[0]; G = G[0]; n2 = x @ x
        return V / n2 ** 2, (G * n2 - 4 * V * x) / n2 ** 3
    starts = list(sp.values()) + [rng.normal(size=C.n) for _ in range(40)]
    res = []
    for s in starts:
        o = minimize(F, s / np.linalg.norm(s), jac=True, method='BFGS', options=dict(gtol=1e-11, maxiter=5000))
        q = o.x / np.linalg.norm(o.x); res.append((float(o.fun), q))
    res.sort(key=lambda z: z[0])
    vmin, qmin = res[0]
    d = diag(qmin)
    vD5 = float(cs @ rc.vD5)
    # spot check of FastV2 against the basis code at the minimiser and at a random point
    xr = rng.normal(size=C.n); xr /= np.linalg.norm(xr)
    spot = max(abs(fv.val_grad(qmin[None, :])[0][0] - float(cs @ w.M.B.val(qmin))), abs(fv.val_grad(xr[None, :])[0][0] - float(cs @ w.M.B.val(xr))))
    # spherical Hessian at n_D5
    H = np.tensordot(cs, rc.HD5, axes=1); n = rc.nD5
    Qf, _ = np.linalg.qr(np.column_stack([n, np.eye(C.n)]))  # first column ~ n; the rest span the tangent space
    Qt = Qf[:, 1:C.n]
    assert np.abs(Qt.T @ n).max() < 1e-12
    ev_t = np.linalg.eigvalsh(Qt.T @ (H - 4 * vD5 * np.eye(C.n)) @ Qt)   # Riemannian Hessian of V4 on the sphere at n
    nzero = int(np.sum(np.abs(ev_t) < 1e-9))
    OUT[f'{p}|{case}'] = dict(mustar=r['mustar'], lam_D5_at_mustar=vD5, min_F=vmin, second=res[1][0], n_starts=len(starts),
                              minimiser=d, spot_check=spot, sph_hess_min=float(ev_t.min()), sph_hess_zero_modes=nzero,
                              sph_hess_min_positive=float(min(x for x in ev_t if x > 1e-9)), n_negative_starts=sum(v < -1e-12 for v, _ in res))
    log(f'{p} {case}: mu* = {r["mustar"]:.4e}; lambda_D5(mu*) = {vD5:+.1e}; min over {len(starts)} starts of V4/|p|^4 = {vmin:+.2e} '
        f'(starts ending below -1e-12: {OUT[f"{p}|{case}"]["n_negative_starts"]}); minimiser |D_R|, |D_L|, |Phi| = '
        f'{d["normR"]:.3e}, {d["normL"]:.3e}, {d["normP"]:.1e}, second/first singular value {d["sv2_over_sv1"]:.1e}; '
        f'FastV2 vs basis code {spot:.1e}; spherical Hessian at D5: min {ev_t.min():+.2e}, {nzero} zero modes, '
        f'smallest positive {OUT[f"{p}|{case}"]["sph_hess_min_positive"]:+.4f}')
json.dump(OUT, open(HERE / 'ref_direction_output.json', 'w'), indent=1, default=float)
log('done')
