"""Referee GL-HS item 3 (D4): the decoupled boundary (0.3, 0.5) at a secondary point.
(a) The colour-singlet-doublet spherical Hessian at D5 (lowest eigenvalue of the two neutral doublet blocks and of the
    full 16-component colour-singlet doublet block, minus 4 lambda_D5(mu_e)) and the minimum of the FULL spherical
    Hessian over all tangent directions (Goldstones removed), on a 7 x 7 grid of compositions (y, s) spanning the
    admissible domain (more extreme than D4's ten), with the referee's own GW point.
(b) An independent multistart of V_4(mu_e) on the unit sphere (own L-BFGS on V(phi)/|phi|^4) at one composition:
    starts at D5 perturbed along the lowest doublet direction, at D5 itself, and random.
Usage: python r_d4.py <case_f> <case_pat> <Lambda_b> -> printed output."""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import r_common as R

fm, pat, Lb = float(sys.argv[1]), sys.argv[2], float(sys.argv[3])
cfg = (0.3, 0.5)
P = R.Ref(fast=True); S = P.S; C = P.C; n = P.nD5
c0 = P.c0(1e4, *cfg)
oP, oS = C.off['P'], C.off['S']
DOUB = list(range(oP, oP + 8)) + [oS + 56 + k for k in range(4)] + [oS + 60 + 56 + k for k in range(4)]
Tn = (C.t @ n)
Ug, sv, _ = np.linalg.svd(np.concatenate([Tn.T, n[:, None]], axis=1), full_matrices=False); Ug = Ug[:, sv > 1e-9 * sv.max()]
Pt = np.eye(C.n) - Ug @ Ug.T      # tangent space at n, Goldstones removed


def at(y, s):
    su, adm = P.up(fm, pat, y, s, Lb)
    if not adm:
        return None
    sd = P.down(su, c0, Lb, nsave=200)
    gw = P.gw(sd, su)
    c = gw['c_e']; lam = gw['lam_D5']
    H = P.hess_D5(c)
    Mu, Md, _ = P.blocks(c)
    dmin2 = min(np.linalg.eigvalsh(np.real(Mu)).min(), np.linalg.eigvalsh(np.real(Md)).min())
    dmin16 = np.linalg.eigvalsh(H[np.ix_(DOUB, DOUB)]).min()
    full = np.linalg.eigvalsh(Pt @ (H - 4 * lam * np.eye(C.n)) @ Pt)
    full = full[np.abs(full) > 1e-10]
    return dict(conv=gw['conv'], mu_e=gw['mu_e'], lamD5=lam, B=gw['B'], h2=dmin2 - 4 * lam, h16=dmin16 - 4 * lam,
                hfull=float(full.min()), c=c, Mu=np.real(Mu), Md=np.real(Md))


print(f'(a) case ({fm}, {pat}), Lambda_b {Lb:.4e}, boundary {cfg}')
ys = (0.05, 0.3, 0.6, 0.9, 1.2, 1.4, 1.6); ss = (0.003, 0.03, 0.3, 0.7, 1.0, 1.2, 1.35)
t0 = time.time(); allh = []
for y in ys:
    row = []
    for s in ss:
        r = at(y, s)
        if r is None:
            row.append('   inadm  ')
            continue
        allh.append((r['h2'], r['h16'], r['hfull'], y, s))
        row.append(f'{r["h2"]:+.4f}/{r["hfull"]:+.4f}')
    print(f'  y {y:.2f}: ' + ' '.join(row) + f'   ({time.time() - t0:.0f} s)', flush=True)
print(f'  columns s = {ss}; entries: neutral-doublet spherical Hessian / full spherical Hessian minimum (v^2 units)')
h2 = [a[0] for a in allh]; h16 = [a[1] for a in allh]; hf = [a[2] for a in allh]
print(f'  over {len(allh)} admissible compositions: neutral-doublet {min(h2):+.4f} to {max(h2):+.4f}; all 16 colour-singlet '
      f'doublet components {min(h16):+.4f} to {max(h16):+.4f}; full tangent space minimum {min(hf):+.4f} to {max(hf):+.4f}')
best = max(allh, key=lambda a: a[0])
print(f'  least negative neutral-doublet Hessian {best[0]:+.4f} at (y, s) = ({best[3]}, {best[4]})', flush=True)

# (b) own multistart at F(0.8)'s composition
F8 = R.gr.fit_F(0.8)
r = at(F8['y'], abs(F8['s']))
c = r['c']; B = S.M.B
def fg(x):
    nx = float(x @ x)
    val = float(c @ B.val(x)); grad = c @ np.array(B.grad(x))
    return val / nx ** 2, grad / nx ** 2 - 4 * val * x / nx ** 3
H = P.hess_D5(c)
w, V = np.linalg.eigh(H[np.ix_(DOUB, DOUB)]); e = np.zeros(C.n); e[DOUB] = V[:, 0]
rng = np.random.default_rng(11)
starts = [('D5', n.copy()), ('D5 + 0.05 doublet', n + 0.05 * e), ('D5 + 0.3 doublet', n + 0.3 * e)] + \
         [(f'random {i}', rng.normal(size=C.n)) for i in range(6)]
print(f'(b) multistart at F(0.8) ({F8["y"]:.4f}, {abs(F8["s"]):.4f}): mu_e {r["mu_e"]:.4e} ({r["conv"]}), V_4(D5) = lambda_D5 = {r["lamD5"]:+.3e}; '
      f'lowest doublet direction: V_4\'\' - 4 lambda = {w[0] - 4 * r["lamD5"]:+.4f}', flush=True)
t1 = time.time()
for lab, x0 in starts:
    res = minimize(fg, x0 / np.linalg.norm(x0), jac=True, method='L-BFGS-B', options=dict(maxiter=3000, gtol=1e-12, ftol=1e-15))
    x = res.x / np.linalg.norm(res.x)
    parts = {nm: float(np.linalg.norm(x[C.off[nm]:C.off[nm] + 2 * C.nc[nm]])) for nm in ('R', 'L', 'P', 'S')}
    dpart = float(np.linalg.norm(x[DOUB]))
    print(f'   start {lab:>18}: min V_4/|phi|^4 = {res.fun:+.6e} (D5 {r["lamD5"]:+.3e}); |Delta_R| {parts["R"]:.3f} |Delta_L| {parts["L"]:.3f} '
          f'|Phi| {parts["P"]:.3f} |Sigma| {parts["S"]:.3f} (colour-singlet doublet part {dpart:.3f}); {res.nit} it ({time.time() - t1:.0f} s)', flush=True)
print('done')
