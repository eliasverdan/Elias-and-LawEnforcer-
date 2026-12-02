"""Generic engine: F(H) = sum_ab (Re<T_a H, T_b H>)^2, its gradient, multistart maximiser (from a3_other_groups.py)."""
import itertools
import numpy as np
from scipy.optimize import minimize

rng = np.random.default_rng(11)


def F_and_grad(H, Ts):
    V = np.array([T @ H for T in Ts])               # (nG, d)
    M = np.real(V.conj() @ V.T)
    F = np.sum(M * M)
    W = M @ V                                        # sum_b M_ab T_b H
    g = 4 * sum(T @ w for T, w in zip(Ts, W))        # dF/d conj(H) (times 2 for real coords below)
    return F, g, M


def maximise(Ts, d, nstart=40, real=False, seed_vecs=()):
    def f(v):
        H = v[:d] + (0 if real else 1j * v[d:])
        nrm = np.linalg.norm(H)
        Hn = H / nrm
        F, g, _ = F_and_grad(Hn, Ts)
        # gradient of F(H/|H|) w.r.t. real coords: project out radial part
        g = g - np.real(np.vdot(Hn, g)) * Hn
        g = g / nrm
        gr = np.real(g) if real else np.concatenate([np.real(g), np.imag(g)])
        return -F, -gr
    out = []
    for s in range(nstart):
        if s < len(seed_vecs):
            H0 = seed_vecs[s] + 0.05 * (rng.normal(size=d) + (0 if real else 1j * rng.normal(size=d)))
        else:
            H0 = rng.normal(size=d) + (0 if real else 1j * rng.normal(size=d))
        v0 = np.real(H0) if real else np.concatenate([np.real(H0), np.imag(H0)])
        r = minimize(f, v0, jac=True, method='L-BFGS-B', options={'maxiter': 5000, 'gtol': 1e-11, 'ftol': 1e-15})
        H = r.x[:d] + (0 if real else 1j * r.x[d:])
        out.append((-r.fun, H / np.linalg.norm(H)))
    out.sort(key=lambda z: -z[0])
    return out


def describe(H, Ts, label):
    F, _, M = F_and_grad(H / np.linalg.norm(H), Ts)
    ev = np.sort(np.linalg.eigvalsh(M))[::-1]
    nz = ev[ev > 1e-8]
    vals, counts = np.unique(np.round(nz, 5), return_counts=True)
    spec = ', '.join(f'{c}x{v:g}' for v, c in sorted(zip(vals, counts), reverse=True))
    print(f'   {label}: F = {F:.6f}  tr M2 = {ev.sum():.6f}  massless = {len(ev) - len(nz)}  massive spectrum: {spec}')
    return F


