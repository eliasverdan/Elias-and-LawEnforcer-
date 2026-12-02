"""Referee BS, part 2 (ref_point.py's sections 1-5a ran; see ref_point_log_run1.txt). Sections:
6 sextet Hessian block at D5 vs c191/2; 7 boundary X part; 8 M_WR sensitivity (stage-2 directions, Lambda_b scaling);
5b own minimisations (L-BFGS-B with restarts) from stored starts (sextet starts, Phi only, randoms)."""
import sys, os, math, time, json, pathlib
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
W = HERE.parent
sys.path.insert(0, str(W))
import numpy as np
from scipy.optimize import minimize
import bs_eng as BE
HE = BE.HE; E4 = BE.E4
t0 = time.time()
R = BE.make_R('bsx')
S = R.S; C = S.C; B = S.M.B
fb, f_in, _ = BE.k1_boundary()
sig = BE.setting(R, f_in, 1.5e15)
c0 = E4.c0_of(R, fb)
ce = np.load(W / 'out' / 'BS1a_order_in.npz')['ce']
st = json.load(open(W / 'out' / 'BS1a.json'))['record']['base']['GW']
gR = json.load(open(W / 'out' / 'BS1a.json'))['record']['majorana']['gR_mu_e']
print(f'engine loaded {time.time() - t0:.0f} s', flush=True)
n = S.nD5; mX = C.mask('X')
rng = np.random.default_rng(99)

# 6
Vpp = np.tensordot(ce, np.array(B.hess(n)), axes=1)
P_ = np.eye(C.n) - np.outer(n, n)
gD = ce @ np.array(B.grad(n))
Hs = P_ @ (0.5 * (Vpp + Vpp.T) - (gD @ n) * np.eye(C.n)) @ P_
wX = np.linalg.eigvalsh(Hs[np.ix_(mX, mX)])
print(f'6. X block of the spherical Hessian at D5: eigenvalues {np.unique(np.round(wX, 10))} (12 coords), c191/2 = {ce[191] / 2:.10f}; '
      f'X-rest coupling max {np.abs(Hs[np.ix_(mX, ~mX)]).max():.1e}; M_X/M_WR = sqrt(c191)/g_R = {math.sqrt(ce[191]) / gR:.5f}; '
      f'15-channel portals c192 {ce[192]:.2e} c193 {ce[193]:.2e}; c194 (|X|^2|D_L|^2) {ce[194]:.6f}', flush=True)

# 7
mA = C.mask('R') | C.mask('L'); mF = C.mask('P'); mS = C.mask('S')
q = lambda p, m: 0.5 * float(p[m] @ p[m])
worstb = 0.0
for _ in range(20):
    p = rng.normal(size=C.n); p0 = p.copy(); p0[mX] = 0
    lhs = float(c0 @ np.array(B.val(p))) - float(c0 @ np.array(B.val(p0)))
    X2 = q(p, mX)
    rhs = 2 * X2 * (q(p, mA) + math.sqrt(0.3) * q(p, mF) + math.sqrt(0.9) * q(p, mS)) + X2 ** 2
    worstb = max(worstb, abs(lhs - rhs) / abs(rhs))
print(f'7. boundary: X-dependent part of V(c0) vs 2|X|^2(|D|^2 + sqrt(pF)|Phi|^2 + sqrt(pS)|Sigma|^2) + |X|^4: worst rel {worstb:.2e}; '
      f'PQ-charged sextet entries of c0: max {np.abs(c0[BE.IXQ]).max():.1e}; PQ-neutral non-A sextet entries max '
      f'{max(abs(c0[k]) for k in BE.IXX if k not in BE.IXQ and k not in (191, 194, 197, 206, 212)):.1e}', flush=True)

# 8
def mwr(Lb=1.5e15, y=None, s=None, a_scale=1.0):
    fb2 = dict(fb)
    if y is not None: fb2['y'] = y
    if s is not None: fb2['s'] = s
    HE.LB = float(Lb)
    c = E4.c0_of(R, fb2)
    if a_scale != 1.0:
        c = c.copy(); c[HE.NN:HE.KTOT] *= a_scale
    rr = HE.evaluate(R, c, fb2['y'], fb2['s'], want_gw=True)
    out = rr['gw']['MWR'] / HE.MR if rr['adm'] and rr['gw'].get('MWR') else None
    HE.LB = 1.5e15
    return out
print(f"8. M_WR/m_R base {mwr():.8f}", flush=True)
print(f"   at y_fit, s_fit (0.53485, 0.0059024): {mwr(y=0.5348526862249348, s=0.005902374331682494):.6f}", flush=True)
print(f"   y only at y_fit: {mwr(y=0.5348526862249348):.6f}", flush=True)
print(f"   PQ amplitude x1.01: {mwr(a_scale=1.01):.6f}; x0.99: {mwr(a_scale=0.99):.6f}", flush=True)
print(f"   Lambda_b 1.37502929e15: {mwr(Lb=1.37502929e15):.8f} (stored BS1b 1.14447907)", flush=True)
print(f"   Lambda_b 1.5e15/1.09705: {mwr(Lb=1.5e15 / 1.09705):.6f}", flush=True)

# 5b
def Vg(x):
    nx = np.linalg.norm(x); u = x / nx
    gr = ce @ np.array(B.grad(u)); v = float(ce @ np.array(B.val(u)))
    gr = gr - (gr @ u) * u
    return v, gr / nx
def own_min(x0):
    opt = dict(gtol=1e-12, ftol=1e-15, maxiter=4000, maxcor=30)
    res = minimize(Vg, x0 / np.linalg.norm(x0), jac=True, method='L-BFGS-B', options=opt)
    nit = res.nit
    for _ in range(4):
        r2 = minimize(Vg, res.x / np.linalg.norm(res.x), jac=True, method='L-BFGS-B', options=opt); nit += r2.nit
        done = r2.fun > res.fun - 1e-13
        if r2.fun < res.fun: res = r2
        if done: break
    u = res.x / np.linalg.norm(res.x)
    nrm = {nm: math.sqrt(float(u[C.mask(nm)] @ u[C.mask(nm)])) for nm, _ in C.fields}
    return res.fun, nrm, nit
od = np.load(W / 'out' / 'BS1a_order_in.npz')
names = list(od['names']); starts = od['starts']
rows = {}
for p in sorted((W / 'out').glob('BS1a_order_part*of3.jsonl')):
    for line in p.read_text(encoding='utf-8').splitlines():
        d = json.loads(line); rows[d['i']] = d
want = [20, 21] + [i for i in range(103, 127) if names[i] in ('X01', 'Xrand0', 'D5_R+0.3 Xrand1', 'D5_R+D5_L+0.3 X03',
        'Phi_up+X01', 'Sig15_up+X03', 'rank2colour_R+0.3 X01', 'D5_L+0.3 X03', 'kickD5_X0', 'random all + X 0', 'random all + X 3')]
for i in want:
    t1 = time.time(); val_, nrm, nit = own_min(starts[i].copy())
    print(f'   5b start {i:3d} {names[i]:24s}: own end V {val_:+.6e} (record {rows[i]["value"]:+.6e}, isD5 {rows[i]["isD5"]}) '
          f'R {nrm["R"]:.3f} L {nrm["L"]:.3f} P {nrm["P"]:.3f} S {nrm["S"]:.3f} X {nrm["X"]:.1e} [{nit} it, {time.time() - t1:.0f} s]', flush=True)
print(f'done {time.time() - t0:.0f} s', flush=True)
