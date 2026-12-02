"""Referee 2: Hessian of F on the unit sphere at the SO(5)xSO(5) point and at the R = 7/13 point (are they local maxima,
saddles?).  Exact second variation as in r1."""
import numpy as np
from scipy.optimize import minimize
import rc

rng = np.random.default_rng(2)
Ta = rc.T126


def hess_sphere(Hh):
    V = Ta @ Hh
    M = np.real(V.conj() @ V.T)
    F0 = np.sum(M * M)
    g0 = 4 * np.einsum('aij,aj->i', Ta, M @ V)
    n = 252
    Hess = np.zeros((n, n))
    for kk in range(n):
        d = np.zeros(126, complex); d[kk % 126] = 1 if kk < 126 else 1j
        dV = Ta @ d
        dM = np.real(dV.conj() @ V.T); dM = dM + dM.T
        hv = 4 * np.einsum('aij,aj->i', Ta, M @ dV) + 4 * np.einsum('aij,aj->i', Ta, dM @ V)
        Hess[:, kk] = np.concatenate([hv.real, hv.imag])
    Hess = 0.5 * (Hess + Hess.T)
    hr = np.concatenate([Hh.real, Hh.imag])
    Pt = np.eye(n) - np.outer(hr, hr)
    gt = g0 - np.vdot(Hh, g0).real * Hh
    return F0, np.linalg.norm(gt), np.linalg.eigvalsh(Pt @ (Hess - 4 * F0 * np.eye(n)) @ Pt)


def negT(th):
    return -rc.invariants(np.diag(np.exp(1j * th)) / 4)[1]


best = (0, None)
for _ in range(8):
    r = minimize(negT, 2 * np.pi * rng.random(16), method='BFGS', options={'gtol': 1e-12})
    if -r.fun > best[0]:
        best = (-r.fun, r.x)
H55 = rc.H_of(np.diag(np.exp(1j * best[1])) / 4); H55 /= np.linalg.norm(H55)
H7 = np.load('H_bestR.npy'); H7 /= np.linalg.norm(H7)
for name, H in [('SO(5)xSO(5) point', H55), ('R = 7/13 (Spin(7)) point', H7)]:
    F0, gn, ev = hess_sphere(H)
    vals, cnt = np.unique(np.round(ev, 3), return_counts=True)
    print(f'{name}: F = {F0:.6f}, |tangential gradient| = {gn:.2e}, Hessian eigenvalues (value: multiplicity): {dict(zip(vals, cnt))}')
    print(f'     positive: {int(np.sum(ev > 1e-6))}, zero: {int(np.sum(abs(ev) <= 1e-6))}, negative: {int(np.sum(ev < -1e-6))}')
