"""O14 (CSDR over N): shared helpers. Importing this module checks the frozen protocol's prefix hash."""
import hashlib
import itertools
import os
import sys

import numpy as np
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
FROZEN_SHA = '8578f4d06700caad1df5ce6b04d38d11ea81a38e710f544a04b572afafa2dfc3'
MARK = b'===== END OF FROZEN PREFIX ====='


def check_frozen():
    t = open(os.path.join(HERE, 'O14_FROZEN.txt'), 'rb').read()
    i = t.index(MARK) + len(MARK)
    j = t.index(b'\n', i) + 1
    h = hashlib.sha256(t[:j]).hexdigest()
    if h != FROZEN_SHA:
        print('STOP: frozen prefix hash mismatch', h)
        sys.exit(2)
    return h


FROZEN_HASH = check_frozen()


# ---------------------------------------------------------------- Lie-algebra basics
def E(n, i, j):
    """so(n) generator e_i e_j^T - e_j e_i^T."""
    M = np.zeros((n, n))
    M[i, j], M[j, i] = 1.0, -1.0
    return M


def comm(A, B):
    return A @ B - B @ A


def n2(X):
    """Tr(X^dagger X)."""
    return float(np.real(np.vdot(X, X)))


def realvec(X):
    X = np.asarray(X)
    return np.concatenate([X.real.ravel(), X.imag.ravel()]) if np.iscomplexobj(X) else X.ravel()


def coords(X, basis):
    """Least-squares coordinates of X in a list of matrices, and the residual norm."""
    A = np.array([realvec(np.asarray(b, dtype=complex)) for b in basis]).T
    y = realvec(np.asarray(X, dtype=complex))
    c, *_ = np.linalg.lstsq(A, y, rcond=None)
    return c, float(np.linalg.norm(A @ c - y))


def so_basis(n):
    return [E(n, i, j) for i in range(n) for j in range(i + 1, n)]


def su_basis(n):
    out = []
    for k in range(n - 1):
        d = np.zeros(n, dtype=complex)
        d[:k + 1] = 1.0
        d[k + 1] = -(k + 1)
        out.append(1j * np.diag(d) / np.sqrt((k + 1) * (k + 2)))
    for i in range(n):
        for j in range(i + 1, n):
            a = np.zeros((n, n), dtype=complex)
            a[i, j], a[j, i] = 1.0, -1.0
            out.append(a / np.sqrt(2))
            b = np.zeros((n, n), dtype=complex)
            b[i, j], b[j, i] = 1j, 1j
            out.append(b / np.sqrt(2))
    return out


def null_space(A, tol=1e-9):
    if A.shape[1] == 0:
        return np.zeros((0, 0))
    u, s, vt = np.linalg.svd(A, full_matrices=A.shape[0] < A.shape[1])
    scale = s[0] if s.size and s[0] > 0 else 1.0
    rank = int(np.sum(s > tol * scale))
    return vt[rank:].T


def centraliser(gbasis, mats, tol=1e-9):
    """Basis (list of matrices) of {X in span(gbasis): [X, m] = 0 for all m in mats}."""
    cols = [np.concatenate([realvec(np.asarray(comm(b, m), dtype=complex)) for m in mats]) for b in gbasis]
    ns = null_space(np.array(cols).T, tol)
    return [sum(c * b for c, b in zip(v, gbasis)) for v in ns.T]


def isotypic_multiplicity(gbasis_on, rho_r, casimir_value, dimT, tol=1e-7):
    """dim Hom_R(T, g) from the Casimir of ad(rho(r)) on an orthonormal real basis of g."""
    B = np.array([realvec(np.asarray(b, dtype=complex)) for b in gbasis_on])  # rows orthonormal
    C = np.zeros((len(gbasis_on), len(gbasis_on)))
    for J in rho_r:
        adJ = np.array([B @ realvec(np.asarray(comm(J, b), dtype=complex)) for b in gbasis_on]).T
        C += adJ @ adJ
    ev = np.linalg.eigvalsh((C + C.T) / 2)
    cnt = int(np.sum(np.abs(ev - casimir_value) < tol * max(1.0, abs(casimir_value))))
    return cnt / dimT, ev


def orthonormalise(basis):
    B = np.array([realvec(np.asarray(b, dtype=complex)) for b in basis])
    nrm = np.linalg.norm(B, axis=1)
    G = (B @ B.T) / np.outer(nrm, nrm)
    if np.max(np.abs(G - np.eye(len(basis)))) > 1e-10:
        raise ValueError('basis not orthogonal')
    return [b / n for b, n in zip(basis, nrm)]


# ---------------------------------------------------------------- cosets
class Coset:
    """s = r + m in a faithful matrix representation; blocks labels each coset generator ('5' or '3')."""

    def __init__(self, r, m, blocks):
        self.r, self.m, self.blocks = list(r), list(m), list(blocks)
        full = self.r + self.m
        nr, nm = len(self.r), len(self.m)
        self.f_mm_r = np.zeros((nm, nm, nr))
        self.f_mm_m = np.zeros((nm, nm, nm))
        self.f_rm = np.zeros((nr, nm, nm))
        self.res = 0.0
        for a in range(nm):
            for b in range(nm):
                c, res = coords(comm(self.m[a], self.m[b]), full)
                self.f_mm_r[a, b], self.f_mm_m[a, b] = c[:nr], c[nr:]
                self.res = max(self.res, res)
            for I in range(nr):
                c, res = coords(comm(self.r[I], self.m[a]), full)
                self.f_rm[I, a] = c[nr:]
                self.res = max(self.res, res, float(np.max(np.abs(c[:nr]))))
        self.symmetric_defect = float(np.max(np.abs(self.f_mm_m))) if nm else 0.0

    def casimir_on_m(self):
        C = sum(self.f_rm[I] @ self.f_rm[I] for I in range(len(self.r)))
        return C


def weights(blocks, a=1.0, b=1.0, natural=False):
    nm = len(blocks)
    W = np.zeros((nm, nm))
    for i in range(nm):
        for j in range(nm):
            if blocks[i] == blocks[j]:
                W[i, j] = a ** -4 if blocks[i] == '5' else b ** -4
            else:
                W[i, j] = (-1.0 if natural else 1.0) * a ** -2 * b ** -2
    return W


class Model:
    """CSDR scalar potential V = sum_{a<b} W_ab |F_ab|^2, phi = sum_k p_k Phi[k]."""

    def __init__(self, cs, rho_r, Phi, W):
        self.cs, self.W = cs, W
        self.rho = np.array(rho_r, dtype=complex) if len(rho_r) else None
        self.Phi = np.array(Phi, dtype=complex)  # (K, nm, n, n)
        self.K, self.nm, self.n = self.Phi.shape[0], self.Phi.shape[1], self.Phi.shape[2]
        self.pairs = [(a, b) for a in range(self.nm) for b in range(a + 1, self.nm)]

    def phi(self, p):
        return np.tensordot(p, self.Phi, axes=1)

    def Fs(self, phi):
        out = []
        for a, b in self.pairs:
            F = -comm(phi[a], phi[b])
            if self.rho is not None:
                F = F + np.tensordot(self.cs.f_mm_r[a, b], self.rho, axes=1)
            if np.any(self.cs.f_mm_m[a, b]):
                F = F + np.tensordot(self.cs.f_mm_m[a, b], phi, axes=1)
            out.append(F)
        return out

    def V_phi(self, phi):
        return sum(self.W[a, b] * n2(F) for (a, b), F in zip(self.pairs, self.Fs(phi)))

    def V(self, p):
        return self.V_phi(self.phi(p))

    def grad(self, p):
        phi = self.phi(p)
        G = np.zeros((self.nm, self.n, self.n), dtype=complex)
        for (a, b), F in zip(self.pairs, self.Fs(phi)):
            w = 2.0 * self.W[a, b]
            Fd = F.conj().T
            if np.any(self.cs.f_mm_m[a, b]):
                for c in range(self.nm):
                    G[c] += w * self.cs.f_mm_m[a, b, c] * Fd
            G[a] -= w * comm(phi[b], Fd)
            G[b] -= w * comm(Fd, phi[a])
        return np.real(np.einsum('cij,kcji->k', G, self.Phi))

    def Fvec(self, p):
        phi = self.phi(p)
        return np.concatenate([np.sqrt(abs(self.W[a, b])) * realvec(F)
                               for (a, b), F in zip(self.pairs, self.Fs(phi))])

    def jacobian(self, p, h=1e-3):
        cols = []
        for k in range(self.K):
            e = np.zeros(self.K)
            e[k] = h
            cols.append((self.Fvec(p + e) - self.Fvec(p - e)) / (2 * h))
        return np.array(cols).T

    def equivariance_defect(self):
        """max over basis directions of |[rho(J_I), phi_a] - f_rm[I,a,b] phi_b|."""
        if self.rho is None:
            return 0.0
        d = 0.0
        for k in range(self.K):
            ph = self.Phi[k]
            for I in range(len(self.rho)):
                for a in range(self.nm):
                    X = comm(self.rho[I], ph[a]) - np.tensordot(self.cs.f_rm[I, a], ph, axes=1)
                    d = max(d, float(np.max(np.abs(X))))
        return d

    def cubic_coefficient(self, rng, ndir=200):
        """max |c3| / (|c2|+|c4|+1e-30) of V(t u) = c0 + c2 t^2 + c3 t^3 + c4 t^4 (+c1 t) over random u."""
        ts = np.array([-2.0, -1.0, -0.5, 0.5, 1.0, 2.0, 0.0])
        A = np.vander(ts, 5, increasing=True)
        worst = 0.0
        for _ in range(ndir):
            u = rng.standard_normal(self.K)
            u /= np.linalg.norm(u)
            vals = np.array([self.V(t * u) for t in ts])
            c, *_ = np.linalg.lstsq(A, vals, rcond=None)
            worst = max(worst, abs(c[3]) / (abs(c[2]) + abs(c[4]) + 1e-30), abs(c[1]) / (abs(c[2]) + abs(c[4]) + 1e-30))
        return worst

    def minimise(self, p0, gtol=1e-10, maxiter=20000):
        r = minimize(self.V, p0, jac=self.grad, method='L-BFGS-B',
                     options={'gtol': gtol, 'ftol': 1e-16, 'maxiter': maxiter, 'maxcor': 30})
        return r.x, float(r.fun), float(np.linalg.norm(self.grad(r.x)))


def unbroken_dim(hbasis, phis, tol=1e-7):
    if not hbasis:
        return 0
    cols = [np.concatenate([realvec(np.asarray(comm(h, ph), dtype=complex)) for ph in phis]) for h in hbasis]
    return len(hbasis) - int(np.linalg.matrix_rank(np.array(cols).T, tol=tol * max(1.0, np.max(np.abs(cols)))))


def kernel_dim(J, tol=1e-7):
    s = np.linalg.svd(J, compute_uv=False)
    return int(np.sum(s < tol * max(1.0, s[0]))) + max(0, J.shape[1] - len(s))


def su2_images(fr):
    """2x2 anti-Hermitian tau_I with [tau_I, tau_J] = fr[I,J,K] tau_K (fr: so(3) structure constants)."""
    sig = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
    for perm in itertools.permutations(range(3)):
        for sg in itertools.product([1, -1], repeat=3):
            tau = [sg[i] * (-0.5j) * sig[perm[i]] for i in range(3)]
            ok = all(np.allclose(comm(tau[I], tau[J]), sum(fr[I, J, K] * tau[K] for K in range(3)), atol=1e-12)
                     for I in range(3) for J in range(3))
            if ok:
                return tau
    raise ValueError('no su(2) image found')
