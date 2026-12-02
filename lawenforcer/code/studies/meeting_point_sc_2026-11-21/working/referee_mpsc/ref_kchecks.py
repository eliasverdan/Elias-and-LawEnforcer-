"""Referee checks at Test MP-SC's (0.5681, D) F:0.5 1L fixed point (the record's Lambda*; ref_fp.py recomputes it):
  K1  B' > 0 at the rematched point;
  K2  the spherical Hessian of V_4 at n_D5 from central finite differences of the gradient (not from the cached H_D5,
      g_D5), Goldstones projected out with the generators;
  K3  a multistart of the referee's own (different starts and seed, objective V(p/|p|) without a penalty, L-BFGS-B) on the
      unit sphere of all 248 fields, and the minimiser's field content;
  U   tree unitarity, GL-T's control measure a0 = c(mu_m).tau/(16 pi N), N = 248 (tau = glt/glt_tau.npy), with an
      independent Monte Carlo sphere average a0 = (N + 2) <V_4>/(4 pi); also at the 2L point and at GL-W's Lambda_b^sc;
  SV  the scale variation of the GW scale at the fixed point (method 2 at mu_m 2^(j/4)), the analogue of GL-W W-G (1).
Usage: py -3.11 ref_kchecks.py > ref_kchecks_output.txt"""
import sys, math, json, time, pathlib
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
print(f'engine built in {R.build_s:.0f} s; n = {N}', flush=True)
REC = RC.read_records(HERE.parent)
case, flab = (0.5681, 'D'), 'F:0.5'
fm, pat = case
fit = L.fit_by_label(flab)
su, info = R.up1(fm, pat, fit, RC.LTOP0)
rec = REC[(RC.ckey(case), flab, '1L')]
out = R.final(fm, pat, flab, su, rec['Lstar'], 1, need_u=False, second=False)
gw2 = out['_gw2']; c = np.asarray(gw2['c']); o = out['_o']; s = out['_s']
n = np.asarray(W.nD5)
lamD5 = float(c @ S.vD5)
print(f"point: Lambda* {rec['Lstar']:.8e}; mu_m {o['mu']:.6e}; crossing' {gw2['crossing']}; M_WR' {gw2['MWR']:.6e} "
      f"(record {rec['MWR_re']:.6e}); rho' {out['rho_re']:.6f} (record {rec['rho_re']:.6f}); lambda_D5(mu_m) {lamD5:.6f}",
      flush=True)

# ---------------------------------------------------------------- K1
print(f"\nK1 B' = {gw2['B']:.6e} (record {rec['B_re']:.6e}) -> {'PASS' if gw2['B'] > 0 else 'FAIL'}", flush=True)

# ---------------------------------------------------------------- evaluator check
t1 = time.time()
fv = GR.FastVS(S, c)
Bas = S.M.B
rng = np.random.default_rng(20261121)
errs = []
for k in range(3):
    x = rng.normal(size=N); x /= np.linalg.norm(x)
    vf = float(fv.val_grad(x[None, :])[0][0]); vb = float(c @ np.asarray(Bas.val(x)))
    errs.append(abs(vf - vb) / max(abs(vb), 1e-300))
vfn = float(fv.val_grad(n[None, :])[0][0])
print(f'evaluator: FastVS vs c.B.val at 3 random unit vectors, max rel diff {max(errs):.1e}; V_4(n_D5) {vfn:.8f} vs '
      f'c.vD5 {lamD5:.8f} ({time.time() - t1:.0f} s)', flush=True)

# ---------------------------------------------------------------- K2: spherical Hessian by finite differences
t1 = time.time()
h = 1e-4
X = np.concatenate([n[None, :] + h * np.eye(N), n[None, :] - h * np.eye(N)])
Gp = np.zeros((2 * N, N))
for a in range(0, 2 * N, 62):
    Gp[a:a + 62] = fv.val_grad(X[a:a + 62])[1]
H = (Gp[:N] - Gp[N:]) / (2 * h)            # H[i, j] = d grad_j / d x_i
asym = float(np.abs(H - H.T).max())
H = 0.5 * (H + H.T)
V0, g0 = fv.val_grad(n[None, :]); g0 = g0[0]
print(f'  gradient at n_D5 parallel to n: |g - (g.n) n| = {np.linalg.norm(g0 - (g0 @ n) * n):.2e}; g.n = {g0 @ n:.8f} '
      f'(4 V = {4 * vfn:.8f}); FD Hessian asymmetry {asym:.1e}', flush=True)
Gs = np.array([t @ n for t in C.t]).T
U_, sv, _ = np.linalg.svd(Gs, full_matrices=False)
Gb = U_[:, sv > 1e-9 * sv.max()]
Q, _ = np.linalg.qr(np.concatenate([n[:, None], Gb], axis=1))
P = np.eye(N) - Q @ Q.T
Hs = P @ (H - (g0 @ n) * np.eye(N)) @ P
ev = np.linalg.eigvalsh(0.5 * (Hs + Hs.T))
nz = np.sort(ev[np.abs(ev) > 1e-7])
print(f'  Goldstones removed: {Gb.shape[1]}; zero modes (|ev| <= 1e-7): {int((np.abs(ev) <= 1e-7).sum())} (expect '
      f'{Gb.shape[1] + 1}); lowest five nonzero {np.round(nz[:5], 6).tolist()}', flush=True)
print(f"K2 spherical-Hessian minimum {nz[0]:+.6f} (record sph_min {rec['sph_min']:+.6f}) -> "
      f"{'PASS' if nz[0] >= -1e-9 else 'FAIL'} ({time.time() - t1:.0f} s)", flush=True)
# where does the lowest mode live?
w, V_ = np.linalg.eigh(0.5 * (Hs + Hs.T))
idx = np.where(np.abs(w) > 1e-7)[0][0]
vec = V_[:, idx]
dbl = float(np.sum(vec[W.DOUBLET] ** 2))
print(f'  lowest nonzero mode: weight on the colour-singlet doublet coordinates {dbl:.4f}', flush=True)


# ---------------------------------------------------------------- K3: own multistart
def field_norms(x):
    out = {}
    for name, nc in C.fields:
        o_ = C.off[name]
        out[name] = float(np.linalg.norm(x[o_:o_ + 2 * nc]))
    return out


def obj(p):
    r = math.sqrt(p @ p); q = p / r
    v, gr = fv.val_grad(q[None, :]); v = float(v[0]); gr = gr[0]
    return v, (gr - (gr @ q) * q) / r


t1 = time.time()
rng = np.random.default_rng(424242)
starts = [('random', rng.normal(size=N)) for _ in range(20)]
for name, nc in C.fields:
    for k in range(2):
        x = np.zeros(N); o_ = C.off[name]; x[o_:o_ + 2 * nc] = rng.normal(size=2 * nc)
        starts.append((f'only {name}', x))
xP = np.zeros(N); xP[W.DOUBLET] = rng.normal(size=len(W.DOUBLET)); starts.append(('colour-singlet doublets', xP))
starts.append(('n_D5 + doublets', n + 0.5 * xP / np.linalg.norm(xP)))
res = []
for lab, x0 in starts:
    r_ = minimize(obj, x0 / np.linalg.norm(x0), jac=True, method='L-BFGS-B',
                  options=dict(maxiter=30000, gtol=1e-12, ftol=1e-16, maxcor=30))
    q = r_.x / np.linalg.norm(r_.x)
    res.append((float(fv.val_grad(q[None, :])[0][0]), lab, q, r_.nit))
res.sort(key=lambda z: z[0])
print(f'\nK3 own multistart ({len(starts)} starts, {time.time() - t1:.0f} s): lowest values', flush=True)
for v, lab, q, nit in res[:8]:
    fnm = field_norms(q)
    HR = C.tensor(q, 'R').reshape(8, 8); HL = C.tensor(q, 'L').reshape(8, 8)
    tR = np.linalg.svd(HR, compute_uv=False); tL = np.linalg.svd(HL, compute_uv=False)
    rk = lambda t_: int((t_ > 1e-4 * max(t_.max(), 1e-300)).sum())
    print(f'  V {v:.10f} (V - V(n_D5) = {v - vfn:+.2e}) from {lab:24s} nit {nit:5d}; norms '
          + ', '.join(f'{k} {x:.2e}' for k, x in fnm.items()) + f'; Takagi rank R {rk(tR)}, L {rk(tL)}', flush=True)
vmin, lab, q, _ = res[0]
fnm = field_norms(q)
big = max(fnm['R'], fnm['L']); small = min(fnm['R'], fnm['L'])
isd5 = bool(abs(vmin - vfn) < 1e-9 * abs(vfn) + 1e-12 and small < 1e-5 * big and fnm['P'] < 1e-5 * big
            and fnm['S'] < 1e-5 * big)
print(f"K3 lowest {vmin:.10f} vs V(n_D5) {vfn:.10f}; minimiser on the D5 orbit (or its parity image): {isd5} "
      f"(record ff_minV {rec['ff_minV']:.10f}, D5 strict {rec['ff_isD5_strict']}) -> {'PASS' if isd5 else 'CHECK'}",
      flush=True)
print(f'  distinct values among the starts (rounded 1e-9): {len(set(round(v, 9) for v, *_ in res))}; highest '
      f'{res[-1][0]:.6f}', flush=True)

# ---------------------------------------------------------------- U: tree unitarity
tau = np.load(RC.NOTES / 'gl_mechanisms_2026-11-06' / 'glt' / 'glt_tau.npy')


def a0_of(cv):
    return float(cv @ tau / (16 * math.pi * 248))


t1 = time.time()
Xs = rng.normal(size=(20000, N)); Xs /= np.linalg.norm(Xs, axis=1)[:, None]
vals = np.concatenate([fv.val_grad(Xs[a:a + 500])[0] for a in range(0, len(Xs), 500)])
a0mc = (N + 2) * vals.mean() / (4 * math.pi); a0err = (N + 2) * vals.std() / math.sqrt(len(vals)) / (4 * math.pi)
print(f'\nU tree unitarity at mu_m (1L fixed point): a0 = c.tau/(16 pi N) = {a0_of(c):.4f}; Monte Carlo (N + 2) <V_4>/(4 pi)'
      f' = {a0mc:.4f} +- {a0err:.4f} ({len(vals)} directions); strict bound 1/2 -> '
      f"{'inside' if a0_of(c) <= 0.5 else 'OUTSIDE'}; lenient bound 1 -> {'inside' if a0_of(c) <= 1 else 'OUTSIDE'}"
      f' ({time.time() - t1:.0f} s)', flush=True)
print(f'  lambda_N(cN) control: a0(c_N) = {a0_of(np.asarray(S.cN)):.6f} vs 250/(16 pi) = {250 / (16 * math.pi):.6f}',
      flush=True)
# a0 along the rematched down-run (from Lambda* to mu_m)
sd = gw2['sd']
for frac in (0.0, 0.25, 0.5, 0.75):
    t = math.log(o['mu']) + frac * (math.log(rec['Lstar']) - math.log(o['mu']))
    print(f'  a0 at mu = {math.exp(t):.3e} GeV: {a0_of(sd.sol(t)):.4f}', flush=True)
del fv
r2 = REC[(RC.ckey(case), flab, '2L')]
for lab, Lx in (('2L fixed point (test construction)', r2['Lstar']), ("GL-W's Lambda_b^sc (rho' = 1)", rec['Lsc_GLW'])):
    t1 = time.time()
    ox = R.final(fm, pat, flab, su, Lx, 1, need_u=False, second=False)
    cx = np.asarray(ox['_gw2']['c'])
    print(f"  a0 at mu_m for {lab}, Lambda {Lx:.5e}: {a0_of(cx):.4f}; rho' {ox['rho_re']:.5f}; lambda_D5(mu_m) "
          f"{float(cx @ S.vD5):.6f} ({time.time() - t1:.0f} s)", flush=True)

# ---------------------------------------------------------------- SV: scale variation at the fixed point
print('\nSV method 2 on the rematched trajectory at mu = mu_m x k (W-G (1) analogue; the test evaluates at mu_m)', flush=True)
M0 = None
for k in (1.0, 2 ** 0.25, 2 ** 0.5, 2 ** 0.75, 2.0, math.e, 4.0):
    t = math.log(o['mu'] * k)
    r_ = W.method2(sd, s, t)
    M = r_.get('MWR')
    if M0 is None:
        M0 = M
    print(f"  mu = {k:.4f} mu_m: lambda_D5 {r_['lam']:+.6f}, B {r_['B']:.6e}, M_WR {M:.6e}, M/M(mu_m) {M / M0:.4f} "
          f"(ln {math.log(M / M0):+.4f})", flush=True)
print(f'\ndone in {time.time() - T0:.0f} s', flush=True)
