"""Referee 2: is the SO(5)xSO(5) orbit a local maximum of F?  What are the 7 extra zero modes at the Spin(7) point?"""
import numpy as np
from scipy.optimize import minimize
import rc

rng = np.random.default_rng(6)
Ta = rc.T126


def neg_F(v):
    H = v[:126] + 1j * v[126:]
    nrm = np.linalg.norm(H); Hn = H / nrm
    V = Ta @ Hn
    M = np.real(V.conj() @ V.T)
    F = np.sum(M * M)
    g = 4 * np.einsum('aij,aj->i', Ta, M @ V)
    g = (g - np.vdot(Hn, g).real * Hn) / nrm
    return -F, -np.concatenate([g.real, g.imag])


def F_of(H):
    return rc.F_direct(H / np.linalg.norm(H))[0]


def tangent_space(H):
    """real span of orbit directions i T_a H, the phase direction i H and the radial direction H (as real 252-vectors)."""
    vs = [1j * (T @ H) for T in Ta] + [1j * H, H]
    A = np.array([np.concatenate([v.real, v.imag]) for v in vs])
    r_orbit = np.linalg.matrix_rank(A[:45], tol=1e-8)
    r_all = np.linalg.matrix_rank(A, tol=1e-8)
    return A, r_orbit, r_all


def negT(th):
    return -rc.invariants(np.diag(np.exp(1j * th)) / 4)[1]


best = (0, None)
for _ in range(8):
    r = minimize(negT, 2 * np.pi * rng.random(16), method='BFGS', options={'gtol': 1e-12})
    if -r.fun > best[0]:
        best = (-r.fun, r.x)
H55 = rc.H_of(np.diag(np.exp(1j * best[1])) / 4); H55 /= np.linalg.norm(H55)
H7 = np.load('H_bestR.npy'); H7 /= np.linalg.norm(H7)

for name, H in [('SO(5)xSO(5) point', H55), ('Spin(7) point', H7)]:
    A, r_orbit, r_all = tangent_space(H)
    print(f'{name}: F = {F_of(H):.6f}; orbit dimension {r_orbit}; orbit + phase + radial: {r_all}')
    for eps in [0.02, 0.1, 0.3]:
        ends = []
        for s in range(6):
            d = rng.normal(size=126) + 1j * rng.normal(size=126); d /= np.linalg.norm(d)
            H0 = H + eps * d
            r = minimize(neg_F, np.concatenate([H0.real, H0.imag]), jac=True, method='L-BFGS-B', options={'maxiter': 8000, 'gtol': 1e-11, 'ftol': 1e-16})
            ends.append(round(-r.fun, 4))
        Fmin_local = min(F_of(H + eps * (lambda d: d / np.linalg.norm(d))(rng.normal(size=126) + 1j * rng.normal(size=126))) for _ in range(200))
        Fmax_local = max(F_of(H + eps * (lambda d: d / np.linalg.norm(d))(rng.normal(size=126) + 1j * rng.normal(size=126))) for _ in range(200))
        print(f'   perturbation {eps}: F on 200 random perturbed points in [{Fmin_local:.5f}, {Fmax_local:.5f}]; maximiser from 6 perturbed starts ends at {ends}')

# extra zero modes at the Spin(7) point: Hessian null space minus the tangent space
V = Ta @ H7
M = np.real(V.conj() @ V.T)
F0 = np.sum(M * M)
n = 252
Hess = np.zeros((n, n))
for kk in range(n):
    d = np.zeros(126, complex); d[kk % 126] = 1 if kk < 126 else 1j
    dV = Ta @ d
    dM = np.real(dV.conj() @ V.T); dM = dM + dM.T
    hv = 4 * np.einsum('aij,aj->i', Ta, M @ dV) + 4 * np.einsum('aij,aj->i', Ta, dM @ V)
    Hess[:, kk] = np.concatenate([hv.real, hv.imag])
Hess = 0.5 * (Hess + Hess.T)
hr = np.concatenate([H7.real, H7.imag])
Pt = np.eye(n) - np.outer(hr, hr)
w, U = np.linalg.eigh(Pt @ (Hess - 4 * F0 * np.eye(n)) @ Pt)
null = U[:, np.abs(w) < 1e-6]
A, r_orbit, r_all = tangent_space(H7)
q, _ = np.linalg.qr(A.T)
q = q[:, :r_all]
extra = null - q @ (q.T @ null)
u, s, vh = np.linalg.svd(extra, full_matrices=False)
ex = u[:, s > 1e-6]
print('Spin(7) point: Hessian null space', null.shape[1], '; of which outside orbit+phase+radial:', ex.shape[1])
for trial in range(4):
    d = ex @ rng.normal(size=ex.shape[1]); d /= np.linalg.norm(d)
    dc = d[:126] + 1j * d[126:]
    ts = np.array([-0.2, -0.1, -0.05, 0.05, 0.1, 0.2])
    Fs = np.array([F_of(H7 + t * dc) for t in ts])
    # F is a function on the sphere; fit F - F0 = c3 t^3 + c4 t^4 (+ c2 t^2 to confirm it vanishes)
    Am = np.stack([ts ** 2, ts ** 3, ts ** 4], 1)
    co = np.linalg.lstsq(Am, Fs - F0, rcond=None)[0]
    print(f'   along an extra zero mode: F - F0 at t = {ts} : {np.round(Fs - F0, 6)};  fit c2, c3, c4 = {np.round(co, 4)}')
