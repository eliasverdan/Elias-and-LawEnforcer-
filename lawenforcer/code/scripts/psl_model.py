"""psl_model.py -- the 40-coordinate general-seed model, copied verbatim from scripts/phh_run.py l.52-255
(sha256 of phh_run.py at copy time: 34deaea3322983bb3adcaa3bc6c7323eb5b2b2635a626c222a7923228537564a), for RESULTS_2026-10-25_partner_slope_lemma.md.
Nothing below the import block was edited.
"""
import numpy as np

QB = [np.eye(2, dtype=complex), np.diag([1j, -1j]), np.array([[0, 1], [-1, 0]], complex),
      np.array([[0, 1j], [1j, 0]], complex)]
QB2 = QB[2]
Pu = np.array([[1, 0], [0, 0]], complex)
Pd = np.array([[0, 0], [0, 1]], complex)


def tilde(F):
    return -QB2 @ F.conj() @ QB2


def Bof(F, S, Y):
    Yu, Yd, Yn, Ye = Y
    return (np.kron(np.eye(4), np.kron(F, Yu) + np.kron(tilde(F), Yd))
            + np.kron(S, np.kron(F, Yn - Yu) + np.kron(tilde(F), Ye - Yd)))


def composite(X):
    H = np.empty((8, 8), complex)
    for i in range(8):
        for j in range(8):
            H[i, j] = X[j // 2, i % 2] * X[i // 2, j % 2]
    return H


def traces(B, H):
    K = B.conj().T @ B
    HH = H @ H.conj().T
    tr2 = 4 * np.trace(K).real + 2 * np.sum(np.abs(H) ** 2)
    tr4 = 4 * np.trace(K @ K).real + 8 * np.trace(K @ HH).real + 2 * np.trace(HH @ HH).real
    return tr2, tr4, np.trace(K).real


# coordinates q in R^40: F (8) | S (16: 4 diagonal, then (i<j) real, imag) | X (16)
IF, IS, IX = slice(0, 8), slice(8, 24), slice(24, 40)
SPAIRS = [(i, j) for i in range(4) for j in range(i + 1, 4)]


def unpack(q):
    f = q[IF]
    F = np.array([[f[0] + 1j * f[1], f[2] + 1j * f[3]], [f[4] + 1j * f[5], f[6] + 1j * f[7]]])
    s = q[IS]
    S = np.diag(s[:4]).astype(complex)
    for k, (i, j) in enumerate(SPAIRS):
        S[i, j] = s[4 + 2 * k] + 1j * s[5 + 2 * k]
        S[j, i] = s[4 + 2 * k] - 1j * s[5 + 2 * k]
    x = q[IX]
    X = np.array([[x[2 * (2 * I + a)] + 1j * x[2 * (2 * I + a) + 1] for a in range(2)] for I in range(4)])
    return F, S, X


def pack(F, S, X):
    q = np.zeros(40)
    q[IF] = [F[0, 0].real, F[0, 0].imag, F[0, 1].real, F[0, 1].imag, F[1, 0].real, F[1, 0].imag,
             F[1, 1].real, F[1, 1].imag]
    s = np.zeros(16)
    s[:4] = np.real(np.diag(S))
    for k, (i, j) in enumerate(SPAIRS):
        s[4 + 2 * k] = S[i, j].real
        s[5 + 2 * k] = S[i, j].imag
    q[IS] = s
    x = np.zeros(16)
    for I in range(4):
        for a in range(2):
            x[2 * (2 * I + a)] = X[I, a].real
            x[2 * (2 * I + a) + 1] = X[I, a].imag
    q[IX] = x
    return q


class Model:
    def __init__(self, y, c2, c4, delta=0.0):
        yu, yd, yn, ye = y
        self.Y = [np.array([[yu]], complex), np.array([[yd]], complex), np.array([[yn]], complex),
                  np.array([[ye]], complex)]
        self.c2, self.c4, self.delta = c2, c4, delta

    def V(self, q):
        F, S, X = unpack(q)
        tr2, tr4, trK = traces(Bof(F, S, self.Y), composite(X))
        return self.c4 * tr4 - self.c2 * tr2 + self.delta * 4 * trK

    def dBdH(self, q, e):
        """Exact linearisation of (B, H) along coordinate vector e at q."""
        F, S, X = unpack(q)
        dF, dS, dX = unpack(e)
        dB = Bof(dF, S, self.Y) + (Bof(F, S + dS, self.Y) - Bof(F, S, self.Y))
        dH = composite(X + dX) - composite(X) - composite(dX)       # the bilinear part: dcomposite(X, dX)
        return dB, dH

    def metric(self, q, dirs):
        L = [self.dBdH(q, d) for d in dirs]
        n = len(dirs)
        G = np.zeros((n, n))
        for i in range(n):
            for j in range(i, n):
                g = 4 * np.real(np.vdot(L[i][0], L[j][0])) + 2 * np.real(np.vdot(L[i][1], L[j][1]))
                G[i, j] = G[j, i] = g
        return G


NODES = np.cos(np.pi * (np.arange(11) + 0.5) / 11)        # Chebyshev points on [-1, 1]


def line_poly(f, q, d, tau=0.5):
    vals = np.array([f(q + tau * t * d) for t in NODES])
    c = np.polynomial.polynomial.polyfit(NODES, vals, 8)
    return c[1] / tau, 2 * c[2] / tau ** 2          # first derivative, second derivative along d


def grad_hess(f, q, dirs):
    n = len(dirs)
    g = np.zeros(n)
    Q = np.zeros(n)
    for i, d in enumerate(dirs):
        g[i], Q[i] = line_poly(f, q, d)
    Hm = np.diag(Q.copy())
    for i in range(n):
        for j in range(i + 1, n):
            _, Qij = line_poly(f, q, dirs[i] + dirs[j])
            Hm[i, j] = Hm[j, i] = 0.5 * (Qij - Q[i] - Q[j])
    return g, Hm


def fd_hess(f, q, dirs, h):
    n = len(dirs)
    Hm = np.zeros((n, n))
    for i in range(n):
        for j in range(i, n):
            di, dj = dirs[i], dirs[j]
            v = (f(q + h * di + h * dj) - f(q + h * di - h * dj) - f(q - h * di + h * dj) + f(q - h * di - h * dj)) / (4 * h * h)
            Hm[i, j] = Hm[j, i] = v
    return Hm


def gen_eig(Hm, G, tol=1e-10):
    """Generalized eigenvalues of (Hm, G) on the range of G; also returns the null-space residual of Hm."""
    w, U = np.linalg.eigh(G)
    keep = w > tol * max(w.max(), 1e-300)
    P = U[:, keep] / np.sqrt(w[keep])
    lam = np.linalg.eigvalsh(P.T @ Hm @ P)
    N = U[:, ~keep]
    null_res = float(np.max(np.abs(N.T @ Hm @ N))) if N.shape[1] else 0.0
    return np.sort(lam), int((~keep).sum()), null_res


def eye40(idx):
    E = np.eye(40)
    return [E[i] for i in idx]


XIDX = list(range(24, 40))
ALL = list(range(40))


def xcoord(I, a, part):
    return 24 + 2 * (2 * I + a) + part


SHAPE_IDX = [xcoord(j, 1, p) for j in range(3) for p in (0, 1)]


def su_basis(n):
    out = []
    for i in range(n):
        for j in range(i + 1, n):
            m = np.zeros((n, n), complex); m[i, j] = 1; m[j, i] = -1; out.append(m)
            m = np.zeros((n, n), complex); m[i, j] = 1j; m[j, i] = 1j; out.append(m)
    for k in range(n - 1):
        d = np.zeros(n, complex); d[:k + 1] = 1j; d[k + 1] = -1j * (k + 1)
        out.append(np.diag(d))
    return out


def gauge_vectors(q):
    F, S, X = unpack(q)
    vecs = []
    Z2, Z4 = np.zeros((2, 2), complex), np.zeros((4, 4), complex)
    for A4 in su_basis(4):
        vecs.append(pack(Z2, A4 @ S - S @ A4, A4 @ X))
    for AL in su_basis(2):
        vecs.append(pack(AL @ F, Z4, np.zeros((4, 2), complex)))
    for AR in su_basis(2):
        vecs.append(pack(-F @ AR, Z4, X @ AR.T))
    return np.array(vecs)


def random_unitary(n, rng):
    M = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    Qm, R = np.linalg.qr(M)
    Qm = Qm @ np.diag(np.diag(R) / np.abs(np.diag(R)))
    return Qm / np.linalg.det(Qm) ** (1.0 / n)


rng = np.random.default_rng(20260927)
CCVS_Y = (2.0, 2.0, 1.0, 1.0)          # (y_u, y_d, y_nu, y_e): k_u = k_d = 2, k_nu = k_e = 1


def aligned_point(v, s, r):
    F = v * Pu
    S = np.zeros((4, 4), complex); S[3, 3] = s
    X = np.zeros((4, 2), complex); X[3, 0] = r
    return pack(F, S, X)

