"""Referee 2: corrected count of the Hessian zero modes of F at the SO(5)xSO(5) and Spin(7) points (tangent space
from an SVD, points polished first), and the behaviour of F along the extra zero modes at the Spin(7) point."""
import numpy as np
from scipy.optimize import minimize
import rc

rng = np.random.default_rng(8)
Ta = rc.T126


def F_of(H):
    return rc.F_direct(H / np.linalg.norm(H))[0]


def grad_t(H):
    V = Ta @ H
    M = np.real(V.conj() @ V.T)
    g = 4 * np.einsum('aij,aj->i', Ta, M @ V)
    return g - np.vdot(H, g).real * H


def polish(H, steps=4000):
    """Newton-free polish: project the tangential gradient to zero by small gradient steps (works at a local maximum)."""
    for _ in range(steps):
        g = grad_t(H)
        if np.linalg.norm(g) < 1e-13:
            break
        H = H + 0.004 * g
        H /= np.linalg.norm(H)
    return H


def hess_sphere(Hh):
    V = Ta @ Hh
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
    hr = np.concatenate([Hh.real, Hh.imag])
    Pt = np.eye(n) - np.outer(hr, hr)
    return F0, Pt @ (Hess - 4 * F0 * np.eye(n)) @ Pt


def tangent_basis(H, tol=1e-6):
    vs = [1j * (T @ H) for T in Ta]
    A = np.array([np.concatenate([v.real, v.imag]) for v in vs])
    u, s, vh = np.linalg.svd(A, full_matrices=False)
    r_orbit = int(np.sum(s > tol))
    B = np.vstack([vh[:r_orbit], np.concatenate([(1j * H).real, (1j * H).imag])[None], np.concatenate([H.real, H.imag])[None]])
    u2, s2, vh2 = np.linalg.svd(B, full_matrices=False)
    r_all = int(np.sum(s2 > tol))
    return vh2[:r_all].T, r_orbit, r_all, s


def negT(th):
    return -rc.invariants(np.diag(np.exp(1j * th)) / 4)[1]


best = (0, None)
for _ in range(8):
    r = minimize(negT, 2 * np.pi * rng.random(16), method='BFGS', options={'gtol': 1e-12})
    if -r.fun > best[0]:
        best = (-r.fun, r.x)
H55 = rc.H_of(np.diag(np.exp(1j * best[1])) / 4); H55 /= np.linalg.norm(H55)
H55 = polish(H55)
H7 = np.load('H_bestR.npy'); H7 /= np.linalg.norm(H7)
# polish the Spin(7) point by projecting onto its own construction: P_126(xi xi^T) from the top Takagi vector
S7 = rc.S_of(H7)
W, s, Vh = np.linalg.svd(S7)
xi = W[:, 0]
S7b = rc.proj126(np.outer(xi, xi)); H7b = rc.H_of(S7b); H7b /= np.linalg.norm(H7b)
ph = np.vdot(H7b, H7); H7b = H7b * ph / abs(ph)
print('Spin(7) point rebuilt as P_126(xi xi^T): distance to the optimiser point', np.linalg.norm(H7b - H7), ' |grad_t| =', np.linalg.norm(grad_t(H7b)))
H7 = H7b

for name, H in [('SO(5)xSO(5) point', H55), ('Spin(7) point', H7)]:
    F0, Hs = hess_sphere(H)
    w, U = np.linalg.eigh(Hs)
    Q, r_orbit, r_all, sv = tangent_basis(H)
    null = U[:, np.abs(w) < 1e-5]
    resid = np.linalg.norm(Hs @ Q)                           # tangent space must be Hessian-null at a critical point
    extra = null - Q @ (Q.T @ null)
    se = np.linalg.svd(extra, compute_uv=False)
    print(f'{name}: F = {F0:.8f}, |grad_t| = {np.linalg.norm(grad_t(H)):.1e}, orbit dimension {r_orbit} (smallest kept / largest dropped singular value '
          f'{sv[r_orbit - 1]:.2e} / {sv[r_orbit] if r_orbit < len(sv) else 0:.2e}), orbit + phase + radial = {r_all}, |Hess . tangent| = {resid:.1e}')
    vals, cnt = np.unique(np.round(w, 3), return_counts=True)
    print(f'     Hessian spectrum {dict(zip(vals, cnt))};  null {null.shape[1]}, extra zero modes beyond orbit + phase + radial: {int(np.sum(se > 1e-4))}')
    if np.sum(se > 1e-4) > 0:
        u, s_, vh = np.linalg.svd(extra, full_matrices=False)
        ex = u[:, s_ > 1e-4]
        cmax = 0
        for trial in range(12):
            d = ex @ rng.normal(size=ex.shape[1]); d /= np.linalg.norm(d)
            dc = d[:126] + 1j * d[126:]
            ts = np.array([-0.16, -0.08, -0.04, -0.02, 0.02, 0.04, 0.08, 0.16])
            Fs = np.array([F_of(H + t * dc) for t in ts])
            Am = np.stack([ts ** 2, ts ** 3, ts ** 4, ts ** 5, ts ** 6], 1)
            co = np.linalg.lstsq(Am, Fs - F0, rcond=None)[0]
            if trial < 4:
                print(f'     along a random extra zero mode: F - F0 = {co[0]:+.2e} t^2 {co[1]:+.4f} t^3 {co[2]:+.4f} t^4 ...;  F - F0 at t = +-0.08: {Fs[2 - 1] - F0:+.6f}, {Fs[6] - F0:+.6f}')
            cmax = max(cmax, abs(co[1]))
        print(f'     largest |cubic coefficient| over 12 random extra directions: {cmax:.4f}')
        # can F increase to second order when an extra zero mode is combined with a compensating non-null direction? -> full escape test
        ends = []
        for s in range(6):
            d = ex @ rng.normal(size=ex.shape[1]); d /= np.linalg.norm(d)
            dc = d[:126] + 1j * d[126:]
            ends.append(max(F_of(H + t * dc) for t in np.linspace(-0.3, 0.3, 61)) - F0)
        print('     max over t in [-0.3, 0.3] of F - F0 along 6 random extra directions (straight lines):', np.round(ends, 6))
