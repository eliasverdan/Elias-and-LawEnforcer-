"""Referee check 8 (Test MP): are the non-D5 critical points at P1 local minima or saddles?
Starts on symmetric shapes stay in their symmetry's fixed subspace under a gradient method, so a "local minimum" found
from such a start may be a saddle in the full 248-dimensional sphere. At P1 ((0.5681, D) F:0.8, start at mu_meet(1L);
the post-hoc's first point) I re-find the four lowest non-D5 critical points of ref_points_P1 (from the starts that
reached them), then perturb each by eps * (random unit vector), eps = 1e-2 and 1e-3, four times each, and re-minimise.
A point is a local minimum (to this test) if every perturbed run returns to its value; otherwise the lowest value
reached is printed. Same minimiser and potential as ref_points.py. glw_lib imported read-only.
Usage: py -3.11 -u ref_saddle_P1.py > ref_saddle_P1_output.txt"""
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
T0 = time.time()
W = L.GLW('sigma'); S = W.S; C = W.C
su, info = W.up(0.5681, 'D', L.fit_by_label('F:0.8'), 3e16)
f = lambda t: su.sol(t)[0] - su.sol(t)[1]
ts = np.linspace(math.log(MR), math.log(3e16), 4000); v = np.array([f(t) for t in ts])
k = np.where(np.sign(v[:-1]) * np.sign(v[1:]) < 0)[0][0]
Lb = math.exp(brentq(f, ts[k], ts[k + 1], xtol=1e-14, rtol=1e-15))
pt = W.point(su, Lb, 1e4)
cm = pt['c']
fv = GR.FastVS(S, cm)
VD5 = float(fv.val_grad(S.nD5[None, :])[0][0])
print(f'[{time.time() - T0:.0f} s] P1: Lb {Lb:.6e}, M_WR/m_R {pt["MWR"] / MR:.6f}, V_4(D5) {VD5:.9f}', flush=True)
E8 = np.eye(8)
e = lambda i, a: E8[2 * i + a]
oo = np.outer
nz = lambda x: x / np.linalg.norm(x)
HR = lambda m: C.assemble({'R': np.asarray(m, complex).reshape(4, 2, 4, 2)})
u = (e(3, 0) + e(2, 1)) / math.sqrt(2)
starts = {'r1_nonsimple (-> R4/stab9)': nz(HR(oo(u, u))),
          'r2_lepton_both_iso (-> R2/stab12)': nz(HR(oo(e(3, 0), e(3, 0)) + oo(e(3, 1), e(3, 1)))),
          'r2_mixed_diag (-> R2/stab7)': nz(HR(oo(e(3, 0), e(3, 0)) + oo(e(2, 1), e(2, 1)))),
          'r2_colour_same_iso (-> R2/stab8)': nz(HR(oo(e(3, 0), e(3, 0)) + oo(e(2, 0), e(2, 0))))}


def Rg(x):
    r2 = float(x @ x)
    V, G = fv.val_grad(x[None, :]); V = float(V[0]); G = G[0]
    return V / r2 ** 2, G / r2 ** 2 - 4 * V * x / r2 ** 3


def sphere_min(x0):
    res = minimize(Rg, x0 / np.linalg.norm(x0), jac=True, method='L-BFGS-B',
                   options=dict(maxiter=30000, maxcor=30, gtol=1e-12, ftol=1e-15))
    x = res.x / np.linalg.norm(res.x)
    return float(fv.val_grad(x[None, :])[0][0]), x


def is_d5(x):
    nR = np.linalg.norm(x[C.off['R']:C.off['R'] + 60]); nL = np.linalg.norm(x[C.off['L']:C.off['L'] + 60])
    H = C.tensor(x, 'R' if nR >= nL else 'L').reshape(8, 8)
    s = np.linalg.svd(H, compute_uv=False)
    return bool(s[1] < 1e-3 * s[0] and abs(1 - max(nR, nL)) < 1e-5)


rng = np.random.default_rng(271828)
for nm, x0 in starts.items():
    V0, x = sphere_min(x0)
    ends = []
    for eps in (1e-2, 1e-3):
        for j in range(4):
            Vp, xp = sphere_min(x + eps * nz(rng.normal(size=C.n)))
            ends.append((eps, Vp, is_d5(xp)))
    low = min(ends, key=lambda q: q[1])
    back = sum(abs(q[1] - V0) < 1e-8 for q in ends)
    verdict = 'LOCAL MINIMUM (all perturbed runs return)' if back == len(ends) else \
        f'SADDLE: perturbed runs descend, lowest {low[1]:.9f} (eps {low[0]:g}, D5: {low[2]})'
    print(f'[{time.time() - T0:.0f} s] {nm}: V_4 = {V0:.9f} (margin {(V0 - VD5) / VD5:+.2%}); {back}/{len(ends)} perturbed '
          f'runs return; ends: {", ".join(f"{q[1]:.6f}" + ("(D5)" if q[2] else "") for q in ends)} -> {verdict}', flush=True)
print(f'[{time.time() - T0:.0f} s] done', flush=True)
