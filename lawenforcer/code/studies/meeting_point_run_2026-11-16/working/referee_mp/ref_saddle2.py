"""Referee check 8b (Test MP): local minimum or saddle, by the Hessian on the sphere.
ref_saddle_P1.py's perturbation test is not conclusive: L-BFGS-B's first step has unit length, so from a perturbed
point it can jump into D5's basin even from a genuine local minimum. Here instead, at each critical point x (re-found
from the start that reached it in ref_points.py), the Riemannian Hessian of V_4 on the unit sphere,
    Hs = P (V_4''(x) - 4 V_4(x) 1) P,  P = 1 - x x^T   (V_4 homogeneous of degree 4, so x.grad V_4 = 4 V_4),
with V_4''(x) = c . B.hess(x) from the basis (engine's model, read-only). Zero modes (the broken generators' directions
and the radial one) are dropped; a negative eigenvalue beyond 1e-9 of the largest means a saddle.
Argument: P1 or P3 (as in ref_points.py). Usage: py -3.11 -u ref_saddle2.py P1 > ref_saddle2_P1_output.txt"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '2'
import sys, math, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[2]
sys.path.insert(0, str(NOTES / 'gl_mechanisms_2026-11-06' / 'glw'))
import numpy as np
from scipy.optimize import brentq, minimize
import glw_lib as L
GR = L.GR
MR = 4.518e13
PID = sys.argv[1]
(fm, pat), flab = {'P1': ((0.5681, 'D'), 'F:0.8'), 'P3': ((1e-5, 'H'), "F':0.5")}[PID]
T0 = time.time()
W = L.GLW('sigma'); S = W.S; C = W.C; N = C.n
su, info = W.up(fm, pat, L.fit_by_label(flab), 3e16)
f = lambda t: su.sol(t)[0] - su.sol(t)[1]
ts = np.linspace(math.log(MR), math.log(3e16), 4000); v = np.array([f(t) for t in ts])
k = np.where(np.sign(v[:-1]) * np.sign(v[1:]) < 0)[0][0]
Lb = math.exp(brentq(f, ts[k], ts[k + 1], xtol=1e-14, rtol=1e-15))
pt = W.point(su, Lb, 1e4)
cm = pt['c']
fv = GR.FastVS(S, cm)
smin, smin_nd = W.sph_mins(cm)
print(f'[{time.time() - T0:.0f} s] {PID} ({fm}, {pat}) {flab} meet_1L: M_WR/m_R {pt["MWR"] / MR:.6f}; engine sph_mins at D5: '
      f'{smin:.6f} (outside doublets {smin_nd:.6f})', flush=True)

E8 = np.eye(8)
e = lambda i, a: E8[2 * i + a]
oo = np.outer
nz = lambda x: x / np.linalg.norm(x)
HR = lambda m: C.assemble({'R': np.asarray(m, complex).reshape(4, 2, 4, 2)})
PHI = lambda m: C.assemble({'P': np.asarray(m, complex)})
oS = C.off['S']
rs = np.random.default_rng(20261121)                   # reproduce ref_points.py's first four draws (same order)
_ = rs.normal(size=N)                                  # D5_R_pert
phi_rand = nz(PHI(rs.normal(size=(2, 2)) + 1j * rs.normal(size=(2, 2))))   # Phi_rand
sig_rand = nz(np.concatenate([np.zeros(oS), rs.normal(size=120)]))         # Sig_rand
u = (e(3, 0) + e(2, 1)) / math.sqrt(2)
starts = {'D5_R': nz(HR(oo(e(3, 0), e(3, 0)))),
          'r1_nonsimple (R4/stab9)': nz(HR(oo(u, u))),
          'r2_lepton_both_iso (R2/stab12)': nz(HR(oo(e(3, 0), e(3, 0)) + oo(e(3, 1), e(3, 1)))),
          'r2_mixed_diag (R2/stab7)': nz(HR(oo(e(3, 0), e(3, 0)) + oo(e(2, 1), e(2, 1)))),
          'r2_colour_same_iso (R2/stab8)': nz(HR(oo(e(3, 0), e(3, 0)) + oo(e(2, 0), e(2, 0)))),
          'Sig_rand (P+S+Scol)': sig_rand,
          'Phi_rand (P/stab18)': phi_rand}


def Rg(x):
    r2 = float(x @ x)
    V, G = fv.val_grad(x[None, :]); V = float(V[0]); G = G[0]
    return V / r2 ** 2, G / r2 ** 2 - 4 * V * x / r2 ** 3


def sphere_min(x0):
    res = minimize(Rg, x0 / np.linalg.norm(x0), jac=True, method='L-BFGS-B',
                   options=dict(maxiter=30000, maxcor=30, gtol=1e-12, ftol=1e-15))
    x = res.x / np.linalg.norm(res.x)
    return float(fv.val_grad(x[None, :])[0][0]), x


VD5 = float(fv.val_grad(S.nD5[None, :])[0][0])
for nm, x0 in starts.items():
    V, x = sphere_min(x0)
    Vpp = np.tensordot(cm, np.array(S.M.B.hess(x)), axes=1)
    Vpp = 0.5 * (Vpp + Vpp.T)
    P = np.eye(N) - np.outer(x, x)
    Hs = P @ (Vpp - 4 * V * np.eye(N)) @ P
    ev = np.linalg.eigvalsh(0.5 * (Hs + Hs.T))
    scale = max(1.0, np.abs(ev).max())
    zero = np.abs(ev) <= 1e-9 * scale
    nzv = ev[~zero]
    sv = np.linalg.svd(C.t @ x, compute_uv=False)
    nbroken = int((sv > 1e-6 * max(1.0, sv.max())).sum())
    nneg = int((nzv < 0).sum())
    word = 'LOCAL MINIMUM' if nneg == 0 else f'SADDLE ({nneg} negative directions)'
    print(f'[{time.time() - T0:.0f} s] {nm:32s} V_4 {V:.9f} (margin {(V - VD5) / VD5:+7.2%}); zero modes {int(zero.sum())} '
          f'(broken generators {nbroken} + radial 1); lowest nonzero eigenvalues {np.round(np.sort(nzv)[:4], 6).tolist()} '
          f'-> {word}', flush=True)
print(f'[{time.time() - T0:.0f} s] done', flush=True)
