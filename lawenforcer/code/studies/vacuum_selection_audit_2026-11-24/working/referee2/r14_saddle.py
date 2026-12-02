"""Referee 2: is the Spin(7) point a local maximum of F or a (degenerate) saddle?
Along an extra flat direction d (Hessian zero mode outside the orbit) F = F0 - c t^4 on the straight line; a
second-order-compensated curve t d + t^2 x*, x* = -Hess^+ b, b = (1/2) d^2/dt^2 grad F(t d), has
F - F0 = (b.|Hess|^+ b / 2 - c) t^4.  Evaluate F on that curve directly."""
import numpy as np
import rc

rng = np.random.default_rng(12)
Ta = rc.T126


def F_real(y):
    H = y[:126] + 1j * y[126:]
    return rc.F_direct(H / np.linalg.norm(H))[0]


def grad_real(y):
    """gradient of y -> F(y/|y|) in real coordinates"""
    H = y[:126] + 1j * y[126:]
    nrm = np.linalg.norm(H); Hn = H / nrm
    V = Ta @ Hn
    M = np.real(V.conj() @ V.T)
    g = 4 * np.einsum('aij,aj->i', Ta, M @ V)
    g = (g - np.vdot(Hn, g).real * Hn) / nrm
    return np.concatenate([g.real, g.imag])


H7 = np.load('H_bestR.npy'); H7 /= np.linalg.norm(H7)
S7 = rc.S_of(H7); W, s, Vh = np.linalg.svd(S7)
H7b = rc.H_of(rc.proj126(np.outer(W[:, 0], W[:, 0]))); H7b /= np.linalg.norm(H7b)
ph = np.vdot(H7b, H7); H7 = H7b * ph / abs(ph)
y0 = np.concatenate([H7.real, H7.imag])
F0 = F_real(y0)
n = 252
Hs = np.zeros((n, n)); h = 1e-5
for k in range(n):
    e = np.zeros(n); e[k] = h
    Hs[:, k] = (grad_real(y0 + e) - grad_real(y0 - e)) / (2 * h)
Hs = 0.5 * (Hs + Hs.T)
w, U = np.linalg.eigh(Hs)
print('F0 =', F0, ' Hessian (finite differences of the exact gradient): zero modes', int(np.sum(abs(w) < 1e-4)), ' largest eigenvalue', w.max())
# tangent space: orbit (incl. phase) + radial
vs = [1j * (T @ H7) for T in Ta] + [1j * H7, H7]
A = np.array([np.concatenate([v.real, v.imag]) for v in vs])
u_, s_, vh_ = np.linalg.svd(A, full_matrices=False)
Q = vh_[:int(np.sum(s_ > 1e-6))].T
null = U[:, abs(w) < 1e-4]
extra = null - Q @ (Q.T @ null)
ue, se, _ = np.linalg.svd(extra, full_matrices=False)
ex = ue[:, se > 1e-3]
print('extra flat directions:', ex.shape[1])
nonnull = abs(w) > 1e-4
Hpinv = (U[:, nonnull] / w[nonnull]) @ U[:, nonnull].T
best = -1e9
for trial in range(10):
    d = ex @ rng.normal(size=ex.shape[1]); d /= np.linalg.norm(d)
    t0 = 0.02
    b = (grad_real(y0 + t0 * d) + grad_real(y0 - t0 * d) - 2 * grad_real(y0)) / (2 * t0 ** 2)
    b_nn = U[:, nonnull] @ (U[:, nonnull].T @ b)
    xs = -Hpinv @ b_nn
    gain = -0.5 * b_nn @ Hpinv @ b_nn
    line = [(F_real(y0 + t * d) - F0) / t ** 4 for t in (0.05, 0.1)]
    curve = [(F_real(y0 + t * d + t * t * xs) - F0) / t ** 4 for t in (0.03, 0.05, 0.1)]
    best = max(best, max(curve))
    if trial < 5:
        print(f'  direction {trial}: straight line (F-F0)/t^4 = {np.round(line, 4)};  predicted gain b.|H|^+ b/2 = {gain:.4f};  compensated curve (F-F0)/t^4 = {np.round(curve, 4)}')
print('largest (F - F0)/t^4 found on compensated curves over 10 random flat directions:', best, ' -> ', 'SADDLE (F increases)' if best > 0 else 'no increase found at this order')
