"""r8_so10_560.py -- referee 3 (resumed): conjecture C1 on a complex-type representation the authors did not run:
SO(10) 560 = (0,1,0,0,1) = top of 45 (x) 16.   Q spectrum at hw and a small multistart."""
import time
import numpy as np
from ref_lib import *

t0 = time.time()
V = so_vec(10)
S = so_spinor(10, +1)
assert same_structure(V, S)
A = sub(tensor(V, V), C2=16.0, dim=45)
assert same_structure(V, A)
T = top(A, S, 560)
del A
d = T.shape[1]
c2 = casimir(T)[0, 0].real
print(f'SO(10) 560: dim {d}, C2 = {c2:.6f} (expected 29.25), built in {time.time() - t0:.0f}s', flush=True)
CA = 16.0
v = hw_vector(T)
Fh = F(v, T)
print(f'F(hw) = {Fh:.6f}  ([T2]: (21/4)^2 + 4*(21/4) = {5.25 ** 2 + 21:.6f});  |mu|^2 = {mu2(v, T):.6f};  T1 residual {t1_residual(v, T, CA):.1e};  unbroken {unbroken(v, T)[0]}', flush=True)

# second-order form Q (same formula as ref_lib.hessian_Q, with matmul instead of einsum for the big term)
ng = len(T)
Av = T @ v
G = Av.conj() @ Av.T
term1 = np.zeros((d, d), complex)
GT = np.tensordot(G, T, axes=(1, 0))
for a in range(ng):
    term1 += T[a] @ GT[a]
term1 *= 2
del GT
R = np.einsum('ai,bij->abj', Av.conj(), T)
term2 = 2 * np.einsum('bai,abj->ij', R.conj(), R)
mu = np.einsum('i,ai->a', v.conj(), Av).real
o1 = 2 * np.einsum('a,aij->ij', mu, T) + 2 * np.einsum('ai,aj->ij', Av, Av.conj())
Q = term1 + term2 + CA / 4 * o1 - 2 * Fh * np.eye(d)
P = np.eye(d) - np.outer(v, v.conj())
Q = P @ Q @ P
Q = (Q + Q.conj().T) / 2
e, U = np.linalg.eigh(Q)
npos = int(np.sum(e > 1e-7)); nneg = int(np.sum(e < -1e-7)); nz = len(e) - npos - nneg - 1
print(f'Q at hw: {npos} positive, {nz} zero (complex tangent directions expected: {(45 - unbroken(v, T)[0] - 1) // 2}), {nneg} negative;  max eig {e[-1]:+.6f}, top five {np.round(e[-5:], 5)}   [{time.time() - t0:.0f}s]', flush=True)
if npos:
    u = U[:, -1]
    for eps in (0.1, 0.3, 0.6, 1.0):
        H = v + eps * u
        print(f'   along the top eigenvector, eps = {eps}: F/F(hw) = {F(H / np.linalg.norm(H), T) / Fh:.8f}', flush=True)

rng = np.random.default_rng(31)
best = 0
starts = []
if npos:
    starts.append(('hw + 0.5 top eigvec', v + 0.5 * U[:, -1]))
starts.append(('near hw', v + 0.2 * (rng.normal(size=d) + 1j * rng.normal(size=d)) / np.sqrt(2 * d)))
for k in range(7):
    starts.append((f'random {k}', rng.normal(size=d) + 1j * rng.normal(size=d)))
for name, h0 in starts:
    t1 = time.time()
    f, H = maximise(T, h0, maxiter=800)
    best = max(best, f)
    print(f'   start {name:22s}: F/F(hw) = {f / Fh:.8f}   unbroken {unbroken(H, T)[0]}  |mu|^2/|lam|^2 = {mu2(H, T) / mu2(v, T):.4f}   [{time.time() - t1:.0f}s]', flush=True)
print(f'best/F(hw) = {best / Fh:.8f};  C1 {"CONSISTENT" if (npos > 0) == (best > Fh * (1 + 1e-7)) else "VIOLATED (check!)"}   [{time.time() - t0:.0f}s total]', flush=True)
