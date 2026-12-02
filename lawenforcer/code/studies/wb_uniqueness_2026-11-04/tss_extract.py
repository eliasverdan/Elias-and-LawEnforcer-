"""Verbatim extract of scripts/tss_common.py (l.486-491 composite, l.659-660, l.755-869 Galerkin) with constants; made 4 Nov because _deps is cp312-only."""
import math
import numpy as np
from scipy.optimize import minimize
PI = math.pi
MARGIN = 0.3
SIGMA_HI = 1.0 / (1.0 - MARGIN) ** 2
def composite(X):
    H = np.empty((8, 8), complex)
    for i in range(8):
        for j in range(8):
            H[i, j] = X[j // 2, i % 2] * X[i // 2, j % 2]
    return H

W3 = np.exp(2j * PI / 3)
WB_DIAG = np.array([W3, W3, W3, 1.0])
# ---- Galerkin (T4): exact quadrature on S^3 (Hopf coordinates), analytic gradient -------------------------------------
_IDX8 = np.arange(8)
_AI = (_IDX8 // 2)[:, None] * np.ones(8, int)[None, :]
_ai = (_IDX8 % 2)[:, None] * np.ones(8, int)[None, :]
_BJ = np.ones(8, int)[:, None] * (_IDX8 // 2)[None, :]
_bj = np.ones(8, int)[:, None] * (_IDX8 % 2)[None, :]


def gk_comp(X):
    """batched composite: X (P,4,2) -> H (P,8,8), H[p,i,j] = X[p, j//2, i%2] X[p, i//2, j%2] (as composite())."""
    return X[:, _BJ, _ai] * X[:, _AI, _bj]


def gk_bil(X, Y):
    return X[:, _BJ, _ai] * Y[:, _AI, _bj] + Y[:, _BJ, _ai] * X[:, _AI, _bj]


def gk_phi(Gm, Yb):
    Pn = Gm.shape[0]
    G4 = Gm.reshape(Pn, 4, 2, 4, 2)
    return np.einsum('picKb,pib->pKc', G4, Yb) + np.einsum('pKaJc,pJa->pKc', G4, Yb)


def gk_quadrature(nu=6, na=12):
    """Exact for trigonometric degree < na in each Hopf angle and polynomial degree < 2 nu in u = |z1|^2."""
    xg, wg = np.polynomial.legendre.leggauss(nu)
    u = (xg + 1) / 2; wu = wg / 2
    al = 2 * PI * np.arange(na) / na
    U, A, Bb = np.meshgrid(u, al, al, indexing='ij')
    W = np.meshgrid(wu, np.ones(na) / na, np.ones(na) / na, indexing='ij')
    return ((np.sqrt(U) * np.exp(1j * A)).ravel(), (np.sqrt(1 - U) * np.exp(1j * Bb)).ravel(),
            (W[0] * W[1] * W[2]).ravel())


class Galerkin:
    """E[x] = <V(H(y))> + (lam/3) <|grad_S H(y)|^2> on the unit S^3 (average over L(3,1) = average over S^3), X lepton
    row = zero mode (x0, 2 complex), colour rows X_ja(z) = x_ja1 z1 + x_ja2 z2 (lowest twisted multiplet, character w).
    28 real parameters; V = 2 c4 tr(HH^+)^2 - 2 c2 |H|^2 (one family; three families reduce to it, sec. 1.5)."""

    def __init__(self, c2=1.0, c4=0.5, nu=6, na=12):
        self.c2, self.c4 = c2, c4
        self.z1, self.z2, self.w = gk_quadrature(nu, na)
        self.P = len(self.w)

    def fields(self, p):
        c = p[0::2] + 1j * p[1::2]
        x0 = c[:2]
        xc = c[2:].reshape(3, 2, 2)
        X = np.zeros((self.P, 4, 2), complex)
        X[:, 3, :] = x0[None, :]
        X[:, :3, :] = xc[None, :, :, 0] * self.z1[:, None, None] + xc[None, :, :, 1] * self.z2[:, None, None]
        X1 = np.zeros((self.P, 4, 2), complex); X2 = np.zeros((self.P, 4, 2), complex)
        X1[:, :3, :] = xc[None, :, :, 0]
        X2[:, :3, :] = xc[None, :, :, 1]
        return X, X1, X2, x0, xc

    def energy(self, p, lam, grad=True):
        X, X1, X2, x0, xc = self.fields(p)
        H = gk_comp(X)
        HH = H @ np.conj(np.transpose(H, (0, 2, 1)))
        v = 2 * self.c4 * np.einsum('pij,pji->p', HH, HH).real - 2 * self.c2 * np.einsum('pij,pij->p', H, np.conj(H)).real
        H1 = gk_bil(X, X1); H2 = gk_bil(X, X2)
        R = self.z1[:, None, None] * H1 + self.z2[:, None, None] * H2
        e = 2 * (np.sum(np.abs(H1) ** 2, axis=(1, 2)) + np.sum(np.abs(H2) ** 2, axis=(1, 2))) - np.sum(np.abs(R) ** 2, axis=(1, 2))
        E = float(np.sum(self.w * (v + lam / 3.0 * e)))
        if not grad:
            return E
        GV = 4 * self.c4 * HH @ H - 2 * self.c2 * H
        G1 = 2 * H1 - np.conj(self.z1)[:, None, None] * R
        G2 = 2 * H2 - np.conj(self.z2)[:, None, None] * R
        Xb, X1b, X2b = np.conj(X), np.conj(X1), np.conj(X2)
        dX = gk_phi(GV, Xb) + lam / 3.0 * (gk_phi(G1, X1b) + gk_phi(G2, X2b))
        dX1 = lam / 3.0 * gk_phi(G1, Xb)
        dX2 = lam / 3.0 * gk_phi(G2, Xb)
        g0 = np.einsum('p,pc->c', self.w, dX[:, 3, :])
        gc = np.zeros((3, 2, 2), complex)
        gc[:, :, 0] = np.einsum('p,pjc->jc', self.w * np.conj(self.z1), dX[:, :3, :]) + np.einsum('p,pjc->jc', self.w, dX1[:, :3, :])
        gc[:, :, 1] = np.einsum('p,pjc->jc', self.w * np.conj(self.z2), dX[:, :3, :]) + np.einsum('p,pjc->jc', self.w, dX2[:, :3, :])
        gcx = np.concatenate([g0, gc.ravel()])
        gr = np.zeros(28)
        gr[0::2] = 2 * gcx.real
        gr[1::2] = 2 * gcx.imag
        return E, gr

    def e_sm(self):
        return -self.c2 ** 2 / (2 * self.c4)

    def p_sm(self):
        p = np.zeros(28)
        p[0] = (self.c2 / (2 * self.c4)) ** 0.25
        return p

    def search(self, sigma, nstart, seed):
        lam = sigma * 2 * self.c2
        rng = np.random.default_rng(seed)
        best = (np.inf, None)
        rows = []
        for s in range(nstart):
            if s == 0:
                p0 = self.p_sm() + 1e-3 * rng.normal(size=28)
            elif s < 10:
                p0 = self.p_sm() + 0.3 * rng.normal(size=28)
            else:
                p0 = rng.normal(size=28) * rng.uniform(0.3, 1.5)
            res = minimize(self.energy, p0, args=(lam,), jac=True, method='L-BFGS-B',
                           options=dict(maxiter=5000, ftol=1e-15, gtol=1e-11))
            rows.append(float(res.fun))
            if res.fun < best[0]:
                best = (float(res.fun), res.x)
        _, _, _, x0, xc = self.fields(best[1])
        return dict(sigma=sigma, lam=lam, E_min=best[0], E_SM=self.e_sm(), twisted_norm=float(np.linalg.norm(xc)),
                    zero_mode_norm=float(np.linalg.norm(x0)), n_start=nstart, seed=seed,
                    n_below=int(sum(1 for v in rows if v < self.e_sm() - 1e-9 * abs(self.e_sm()))))


