"""Referee check of W-B (D5 flat first) at two window centres: own multistart of min V_4 on the unit sphere of all 248
fields at mu*, with own starts (40 random, 20 random inside the Phi+Sigma+Delta_L block, W1's special directions, GL-S's
Sigma directions) and own optimiser (L-BFGS on V_4(x/|x|)). FastVS is used only as the V_4 evaluator.
Usage: python ref_wb.py > ref_wb_output.txt"""
import sys, math, json, time
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.optimize import minimize
import ref_lib as R

GLW = R.GLMDIR / 'glw'
WIN = json.load(open(GLW / 'glw_windows.json'))
M = R.Model(); S = M.S; C = M.C
for case, flab in (([0.5681, 'D'], 'F:0.8'), ([1e-5, 'H'], 'F:0.5')):
    t0 = time.time()
    Lb = [r for r in WIN['rows'] if r['case'] == case and r['fit'] == flab][0]['window']['L_c']
    ft = R.fit(flab); su = M.up(case[0], case[1], ft, 3e16); sd = M.down(su, 1e4, Lb); G = M.gw(su, sd)
    fv = R.GR.FastVS(S, G['c'])
    rng = np.random.default_rng(7)
    starts = [rng.normal(size=C.n) for _ in range(40)]
    blk = [i for i in range(C.n) if i >= C.off['L']]               # Delta_L, Phi, Sigma
    for _ in range(20):
        x = np.zeros(C.n); x[blk] = rng.normal(size=len(blk)); starts.append(x)
    starts += list(S.sp.values()) + list(R.GR.sigma_starts(S).values())
    def obj(x):
        r2 = x @ x; v, g = fv.val_grad(x[None, :]); v, g = float(v[0]), g[0]
        f = v / r2 ** 2                                            # V_4(x/|x|) (quartic: homogeneous of degree 4)
        return f, g / r2 ** 2 - 4 * v * x / r2 ** 3
    best = []
    for s0 in starts:
        x0 = s0 / np.linalg.norm(s0)
        res = minimize(obj, x0, jac=True, method='L-BFGS-B', options=dict(maxiter=20000, gtol=1e-13, ftol=1e-16))
        x = res.x / np.linalg.norm(res.x)
        best.append((float(res.fun), x))
    best.sort(key=lambda t: t[0])
    vmin, xmin = best[0]
    info = R.GR.orbit_info_S(S, xmin)
    print(f"({case[0]:g}, {case[1]}) {flab} L_c {Lb:.4e}: mu* {G['mu']:.4e}; min V_4 on the sphere {vmin:+.2e} ({len(starts)} starts); "
          f"lowest five {[f'{b[0]:+.1e}' for b in best[:5]]}; minimiser: |Delta_R| {info['normR']:.4f} |Delta_L| {info['normL']:.1e} "
          f"|Phi| {info['normP']:.1e} |Sigma| {info['normS']:.1e} rank {info['rankR']}/{info['rankL']} stabiliser {info['stab']}; "
          f"overlap with n_D5 {abs(xmin @ M.nD5):.6f}; V_4(n_D5) {M.V4(G['c'], M.nD5):+.1e} [{time.time() - t0:.0f} s]", flush=True)
    del fv
print('ALL DONE')
