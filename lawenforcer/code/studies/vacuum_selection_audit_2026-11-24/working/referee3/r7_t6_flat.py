"""r7_t6_flat.py -- referee 3 (resumed).
(a) [T6b] completeness: cat family (v_+ + e^{i phi} v_-)/sqrt2 for the spinors of SO(7), SO(8), SO(9) (2 lambda = sum of two
    orthogonal roots; NOT in the report's list of type-(b) representations) and for controls.
(b) (R6): Sp(4) 20 = Sym^3(4) has TWO flat directions of Q beyond the orbit.  Is hw still a local maximum?
(c) [T9] real adjoint formulas against direct numerics (SO(7) 21: 34/33; SO(10) 45: 8/7).
"""
import time
import numpy as np
from ref_lib import *


def pairs(N):
    return [(i, j) for i in range(N) for j in range(i + 1, N)]


def so_sub_spinor(N, M, chir=+1):
    """spinor of so(M) (M even) restricted to so(N), N < M: generators (i<j<N)."""
    S = so_spinor(M, chir)
    idx = [k for k, (i, j) in enumerate(pairs(M)) if j < N]
    return S[idx]


def hw_lw(T, seed=7):
    rng = np.random.default_rng(seed)
    c = rng.normal(size=len(T))
    h = np.einsum('a,aij->ij', c, T)
    w, U = np.linalg.eigh(h)
    assert w[-1] - w[-2] > 1e-6 and w[1] - w[0] > 1e-6
    return U[:, -1], U[:, 0], h


print('--- (a) cat family for self-conjugate V: F/F(hw) at a = b = 1/sqrt2, phases 0, 0.9, and at a = 0.3')
cases = [('SO7 8 spinor   [2 lam = (e1+e2) + e3]', so_sub_spinor(7, 8), 10),
         ('SO8 8s spinor  [2 lam = (e1+e2) + (e3+e4)]', so_spinor(8, +1), 12),
         ('SO9 16 spinor  [2 lam = (e1+e2) + (e3+e4)]', so_sub_spinor(9, 10), 14),
         ('SO11 32 spinor [type (a): not a sum of two roots]', np.concatenate([so_sub_spinor(11, 12, +1)]), 18),
         ('SO12 32 spinor [type (a)]', so_spinor(12, +1), 20),
         ('SO7 7 vector   [type (b), control]', so_vec(7), 10)]
for name, T, CA in cases:
    vp, vm, h = hw_lw(T)
    Fh = F(vp, T)
    out = []
    for a, ph in [(np.sqrt(0.5), 0.0), (np.sqrt(0.5), 0.9), (0.3, 0.0), (0.3, 0.9)]:
        b = np.sqrt(1 - a * a) * np.exp(1j * ph)
        H = b * vp + a * vm
        out.append(F(H / np.linalg.norm(H), T) / Fh)
    fb, Hb, vals = multistart(T, nstart=12, seed=3)
    print(f'   {name:52s} dim {T.shape[1]:3d}  C2={casimir(T)[0, 0].real:.4f}  F(lw)/F(hw)={F(vm, T) / Fh:.6f}  cat: {np.round(out, 6)}  max/F(hw)={fb / Fh:.6f}', flush=True)

print('--- (b) Sp(4) 20 = (3,0) = Sym^3 of the 4: the two flat directions of Q')
s4 = so_sub_spinor(5, 6)                      # 4 of so(5) = sp(4), 10 generators
print('   4 of so(5): C2 =', round(casimir(s4)[0, 0].real, 6), ' (expected (lam,lam+2rho) = 5/2)')
t10 = top(s4, s4, 10)
t20 = top(t10, s4, 20)
CA = 6.0
vp, vm, h = hw_lw(t20)
Fh = F(vp, t20)
print(f'   C2(20) = {casimir(t20)[0, 0].real:.6f}  F(hw) = {Fh:.6f}  T1 residual {t1_residual(vp, t20, CA):.1e}   [T2: |lam|^4 + (CA/4)|lam|^2 with |lam|^2 = 9/2: {4.5 ** 2 + 1.5 * 4.5:.6f}]')
Q = hessian_Q(t20, vp, CA)
e, U = np.linalg.eigh(Q)
print('   Q eigenvalues:', np.round(e, 5))
ker = U[:, np.abs(e) < 1e-7]
# remove v and the complex span of the tangent vectors
tang = np.array([t @ vp for t in t20]).T
tang = np.concatenate([tang, vp[:, None]], axis=1)
ut, st, _ = np.linalg.svd(tang, full_matrices=False)
ut = ut[:, st > 1e-8]
flat = ker - ut @ (ut.conj().T @ ker)
uf, sf, _ = np.linalg.svd(flat, full_matrices=False)
flat = uf[:, sf > 1e-6]
print(f'   kernel dim {ker.shape[1]} (incl. v), complex tangent+v dim {ut.shape[1]}, flat directions: {flat.shape[1]}')
# weights of the flat directions under the Cartan element h (generic): compare with weights of v_-
hw_val = np.vdot(vp, h @ vp).real
for k in range(flat.shape[1]):
    u = flat[:, k]
    print(f'      flat {k}: <h> = {np.vdot(u, h @ u).real:+.5f} (hw {hw_val:+.5f}), variance of h {np.linalg.norm(h @ u - np.vdot(u, h @ u) * u):.2e}, |<v_-|u>| = {abs(np.vdot(vm, u)):.5f}')
# diagonalise h inside the flat space to get weight vectors
hf = flat.conj().T @ h @ flat
wf, Vf = np.linalg.eigh(hf)
flatw = flat @ Vf
for k in range(flatw.shape[1]):
    u = flatw[:, k]
    print(f'      flat weight vector {k}: h-eigenvalue {wf[k]:+.5f}, residual {np.linalg.norm(h @ u - wf[k] * u):.2e}, |<v_-|u>| = {abs(np.vdot(vm, u)):.5f}, F(u)/F(hw) = {F(u, t20) / Fh:.8f}')
rng = np.random.default_rng(5)
worst = -1
print('   F((v + eps u)/|.|)/F(hw) - 1 along flat directions u (random unit combinations), and local re-maximisation from there:')
for trial in range(8):
    c = rng.normal(size=flat.shape[1]) + 1j * rng.normal(size=flat.shape[1])
    if trial < flatw.shape[1]:
        c = np.zeros(flat.shape[1], complex); c[trial] = 1; u = flatw @ c
    else:
        u = flat @ c
    u = u / np.linalg.norm(u)
    row = []
    for eps in (0.05, 0.1, 0.2, 0.4, 1.0):
        H = vp + eps * u
        row.append(F(H / np.linalg.norm(H), t20) / Fh - 1)
    f2, H2 = maximise(t20, vp + 0.3 * u)
    worst = max(worst, f2 / Fh)
    print('      ', ' '.join(f'{x:+.3e}' for x in row), f'  re-maximised from eps=0.3: {f2 / Fh:.10f}', flush=True)
fb, Hb, vals = multistart(t20, nstart=60, seed=11)
print(f'   multistart 60: best/F(hw) = {fb / Fh:.10f}; |mu|^2/|lam|^2 at best = {mu2(Hb, t20) / mu2(vp, t20):.4f};  worst re-maximised {worst:.10f}')

print('--- (c) [T9] real adjoint: closed forms against numerics (real-field multistart)')
V7 = so_vec(7); a7 = sub(tensor(V7, V7), C2=10.0, dim=21)
V10 = so_vec(10); a10 = sub(tensor(V10, V10), C2=16.0, dim=45)
for name, T, pred in [('SO7 21  : max/F(Re hw) predicted 34/33 = 1.030303', a7, 34 / 33), ('SO10 45 : predicted 8/7 = 1.142857', a10, 8 / 7)]:
    # real structure: adjoint realised on antisymmetric tensors inside V(x)V; realness: use the vectors X = sum c_a (generator-like)
    # simplest: Re(hw) = (v_+ + v_-) with the relative phase that maximises / minimises F -- report both
    vp, vm, h = hw_lw(T)
    Fh = F(vp, T)
    vals = [F((vp + np.exp(1j * ph) * vm) / np.sqrt(2), T) / Fh for ph in np.linspace(0, 2 * np.pi, 13)]
    fb, Hb, v = multistart(T, nstart=16, seed=2)
    print(f'   {name}:  F(Re hw)/F(hw) over phases: min {min(vals):.6f} max {max(vals):.6f};  complex max/F(hw) = {fb / Fh:.6f};  max/F(Re hw) = {fb / Fh / max(vals):.6f}   (pred {pred:.6f})', flush=True)
