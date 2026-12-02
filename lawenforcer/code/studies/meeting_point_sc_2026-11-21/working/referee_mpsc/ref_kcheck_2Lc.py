"""Referee: K-checks (B' > 0; spherical Hessian by finite differences; own multistart) and GL-T's a0 at the
consistent two-loop point of (1e-5, H) F:0.5 (start = the record's Lambda*_2L; scalar sector on the two-loop
rematched trajectory), the point on which the word UNDECIDED rests once the 2L variant is made consistent; and the
scale variation (method 2 at mu_m x k) there.
Usage: py -3.11 ref_kcheck_2Lc.py > ref_kcheck_2Lc_output.txt"""
import sys, math, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ref_common as RC
import numpy as np
from scipy.optimize import minimize
L = RC.L
GR = L.GR

T0 = time.time()
R = RC.Ref(); W = R.W; S = W.S; C = W.C; N = C.n
REC = RC.read_records(HERE.parent)
case, flab = (1e-5, 'H'), 'F:0.5'
fm, pat = case
su, info = R.up1(fm, pat, L.fit_by_label(flab), RC.LTOP0)
rec = REC[(RC.ckey(case), flab, '2L')]
out = R.final(fm, pat, flab, su, rec['Lstar'], 2, need_u=True, second=True)
gw2 = out['_gw2']; c = np.asarray(gw2['c']); o = out['_o']; s = out['_s']
n = np.asarray(W.nD5)
print(f"consistent 2L point {case} {flab}: Lambda* {rec['Lstar']:.6e}; rho' {out['rho_re']:.5f} (|ln| "
      f"{abs(math.log(out['rho_re'])):.4f}); u {out['u']:.4f}; crossing' {gw2['crossing']}; lambda_D5(mu_m) "
      f"{float(c @ S.vD5):.6f}; iter_change {out['iter_change']:+.2e}", flush=True)
print(f"K1 B' {gw2['B']:.6e} -> {'PASS' if gw2['B'] > 0 else 'FAIL'}", flush=True)
fv = GR.FastVS(S, c)
vfn = float(fv.val_grad(n[None, :])[0][0])
h = 1e-4
X = np.concatenate([n[None, :] + h * np.eye(N), n[None, :] - h * np.eye(N)])
Gp = np.concatenate([fv.val_grad(X[a:a + 62])[1] for a in range(0, 2 * N, 62)])
H = (Gp[:N] - Gp[N:]) / (2 * h); H = 0.5 * (H + H.T)
g0 = fv.val_grad(n[None, :])[1][0]
Gs = np.array([t @ n for t in C.t]).T
U_, sv, _ = np.linalg.svd(Gs, full_matrices=False)
Q, _ = np.linalg.qr(np.concatenate([n[:, None], U_[:, sv > 1e-9 * sv.max()]], axis=1))
P = np.eye(N) - Q @ Q.T
ev = np.linalg.eigvalsh(P @ (H - (g0 @ n) * np.eye(N)) @ P)
nz = np.sort(ev[np.abs(ev) > 1e-7])
print(f"K2 spherical-Hessian minimum {nz[0]:+.6f} (zero modes {int((np.abs(ev) <= 1e-7).sum())}) -> "
      f"{'PASS' if nz[0] >= -1e-9 else 'FAIL'}", flush=True)


def obj(p):
    r = math.sqrt(p @ p); q = p / r
    v, gr = fv.val_grad(q[None, :]); gr = gr[0]
    return float(v[0]), (gr - (gr @ q) * q) / r


rng = np.random.default_rng(777)
starts = [rng.normal(size=N) for _ in range(16)]
for name, nc in C.fields:
    x = np.zeros(N); x[C.off[name]:C.off[name] + 2 * nc] = rng.normal(size=2 * nc); starts.append(x)
xP = np.zeros(N); xP[W.DOUBLET] = rng.normal(size=len(W.DOUBLET)); starts += [xP, n + 0.5 * xP / np.linalg.norm(xP)]
res = []
for x0 in starts:
    r_ = minimize(obj, x0 / np.linalg.norm(x0), jac=True, method='L-BFGS-B',
                  options=dict(maxiter=30000, gtol=1e-12, ftol=1e-16, maxcor=30))
    q = r_.x / np.linalg.norm(r_.x)
    res.append((float(fv.val_grad(q[None, :])[0][0]), q))
res.sort(key=lambda z: z[0])
vmin, q = res[0]
nr = {name: float(np.linalg.norm(q[C.off[name]:C.off[name] + 2 * nc])) for name, nc in C.fields}
big = max(nr['R'], nr['L']); small = min(nr['R'], nr['L'])
isd5 = bool(abs(vmin - vfn) < 1e-9 * abs(vfn) and small < 1e-5 * big and nr['P'] < 1e-5 * big and nr['S'] < 1e-5 * big)
print(f"K3 own multistart ({len(starts)} starts): lowest {vmin:.10f} vs V(n_D5) {vfn:.10f}; norms "
      + ', '.join(f'{k} {v:.1e}' for k, v in nr.items()) + f" -> D5 first {isd5}; values "
      f"{sorted(set(round(v, 7) for v, _ in res))[:5]}", flush=True)
tau = np.load(RC.NOTES / 'gl_mechanisms_2026-11-06' / 'glt' / 'glt_tau.npy')
print(f"U a0 = c(mu_m).tau/(16 pi N) = {float(c @ tau / (16 * math.pi * 248)):.4f}", flush=True)
sd = gw2['sd']; M0 = None
for k in (1.0, 2 ** 0.5, 2.0, math.e):
    r_ = W.method2(sd, s, math.log(o['mu'] * k)); M = r_['MWR']; M0 = M0 or M
    print(f"SV mu = {k:.4f} mu_m: M_WR {M:.6e}, M/M(mu_m) {M / M0:.4f} (ln {math.log(M / M0):+.4f})", flush=True)
print(f'done in {time.time() - T0:.0f} s', flush=True)
