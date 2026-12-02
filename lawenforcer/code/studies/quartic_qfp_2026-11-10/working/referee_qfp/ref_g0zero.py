"""Referee: the infrared-stable zero of the Yukawa-only system (g = 0, f = (1,1,1), y3 = 1). Is its potential
bounded below (local minimisation on the unit sphere from the lowest sampled directions and W1's special ones), and
which orbit is lowest? Also the same zero followed to t = 0.2 (gauge couplings at 20 % of W1's).
Usage: python ref_g0zero.py"""
import sys, json, time, math
import numpy as np
from scipy.optimize import least_squares, minimize
from scipy.linalg import null_space
from ref_lib import Ref, G0, fam_of
import w1_rg
sys.stdout.reconfigure(encoding='utf-8')
r = Ref(); K = r.K; n = r.n; w = r.w; t0 = time.time()
P = lambda *a: print(*a, flush=True)
D = np.load('ref_scan_dirs.npz', allow_pickle=True); Pm = D['Pm']; kind = D['kind']; X = D['X']
PT = np.array(w.Pm).T; QE = null_space(PT - np.eye(K), rcond=1e-9); dimE = QE.shape[1]
GW = np.einsum('mkl,mi,kj,lh->ijh', r.Gs, QE, QE, QE, optimize=True)
def system(g, fam):
    s, d = r.sd(g, fam); DW = QE.T @ (d[:, None] * QE); sW = QE.T @ s
    return (lambda x: 0.5 * np.einsum('ijh,j,h->i', GW, x, x) + DW @ x + sW), (lambda x: np.einsum('ijh,h->ij', GW, x) + DW), s, d
def nunst(c, d, Q=None):
    J = np.einsum('mkl,l->mk', r.Gs, c) + np.diag(d); ev = np.linalg.eigvals(J if Q is None else Q.T @ J @ Q)
    return int((ev.real <= 1e-8 * np.abs(ev).max()).sum()), float(ev.real.min())
fam = fam_of(1.0, 'D', 1.0); rng = np.random.default_rng(1)
FW, JW, s, d = system({'4': 0.0, 'L': 0.0, 'R': 0.0}, fam); xs = None
for k in range(200):
    v = rng.normal(size=dimE); v /= np.linalg.norm(v)
    sol = least_squares(FW, 10 ** rng.uniform(-2, 1) * v, jac=JW, method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15)
    x = sol.x
    if np.linalg.norm(FW(x)) < 1e-11 and nunst(QE @ x, d, QE)[0] == 0:
        xs = x; break
assert xs is not None
def study(tag, c, d):
    V = Pm @ c
    P(f'{tag}: |c| {np.linalg.norm(c):.4f}; unstable directions in E / in all 37: {nunst(c, d, QE)[0]} / {nunst(c, d)[0]}; lowest Re eigenvalue in all 37: {nunst(c, d)[1]:+.4f}')
    P(f'   V on the 6111 sampled directions: {V.min():+.5f} ({kind[int(np.argmin(V))]}) to {V.max():+.5f}; at the special directions: ' +
      ', '.join(f'{str(kind[i]).split(":")[1]} {V[i]:+.4f}' for i in range(11)))
    def obj(p):
        rr = np.sqrt(p @ p); q = p / rr
        v = c @ r.B.val(q); gr = c @ r.B.grad(q); gp = (gr - (gr @ q) * q) / rr
        return v + (rr * rr - 1) ** 2, gp + 4 * (rr * rr - 1) * p
    starts = list(X[np.argsort(V)[:8]]) + list(X[:11]) + [v_ / np.linalg.norm(v_) for v_ in np.random.default_rng(4).normal(size=(6, n))]
    res = []
    for x0 in starts:
        o = minimize(obj, x0, jac=True, method='L-BFGS-B', options=dict(maxiter=3000, gtol=1e-9, ftol=1e-14))
        q = o.x / np.linalg.norm(o.x); res.append((float(c @ r.B.val(q)), q))
    res.sort(key=lambda z: z[0]); vmin, q = res[0]
    info = w1_rg.orbit_info(w, q)
    P(f'   local minimisation from {len(starts)} starts: lowest V = {vmin:+.6f}; values found (sorted, first 8): {[round(z[0], 5) for z in res[:8]]}')
    P(f'   lowest point: norms (R, L, P) = ({info["normR"]:.3f}, {info["normL"]:.3f}, {info["normP"]:.3f}), Takagi ranks ({info["rankR"]}, {info["rankL"]}), '
      f'stabiliser dimension {info["stab"]}; D5: {w1_rg.is_D5(info)}')
    return vmin
out = {}
out['g0'] = study('zero at g = 0, f = (1,1,1), y3 = 1', QE @ xs, d)
x = xs.copy()
for t in np.linspace(0, 0.2, 41)[1:]:
    FWt, JWt, s_t, d_t = system({a: float(t) * v for a, v in G0.items()}, fam)
    for _ in range(30):
        x = x - np.linalg.solve(JWt(x), FWt(x))
    assert np.linalg.norm(FWt(x)) < 1e-10
out['t0.2'] = study('the same zero at t = 0.2 (gauge couplings 20 % of W1\'s)', QE @ x, d_t)
json.dump(out, open('ref_g0zero.json', 'w'))
P('sec', round(time.time() - t0, 1))
