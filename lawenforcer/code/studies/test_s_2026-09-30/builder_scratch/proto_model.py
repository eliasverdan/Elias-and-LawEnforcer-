"""Prototype of the S1 model pieces: copy of the phh_run.py model; twisted block with KK energy (T1); carrier (S0.2)."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys, math
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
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
    q[IF] = [F[0, 0].real, F[0, 0].imag, F[0, 1].real, F[0, 1].imag, F[1, 0].real, F[1, 0].imag, F[1, 1].real, F[1, 1].imag]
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
        self.Y = [np.array([[v]], complex) for v in (yu, yd, yn, ye)]
        self.c2, self.c4, self.delta = c2, c4, delta

    def V(self, q):
        F, S, X = unpack(q)
        tr2, tr4, trK = traces(Bof(F, S, self.Y), composite(X))
        return self.c4 * tr4 - self.c2 * tr2 + self.delta * 4 * trK

    def dBdH(self, q, e):
        F, S, X = unpack(q)
        dF, dS, dX = unpack(e)
        dB = Bof(dF, S, self.Y) + (Bof(F, S + dS, self.Y) - Bof(F, S, self.Y))
        dH = composite(X + dX) - composite(X) - composite(dX)
        return dB, dH

    def metric(self, q, dirs):
        L = [self.dBdH(q, d) for d in dirs]
        n = len(dirs)
        G = np.zeros((n, n))
        for i in range(n):
            for j in range(i, n):
                G[i, j] = G[j, i] = 4 * np.real(np.vdot(L[i][0], L[j][0])) + 2 * np.real(np.vdot(L[i][1], L[j][1]))
        return G


NODES = np.cos(np.pi * (np.arange(11) + 0.5) / 11)


def line_poly(f, q, d, tau=0.5):
    vals = np.array([f(q + tau * t * d) for t in NODES])
    c = np.polynomial.polynomial.polyfit(NODES, vals, 8)
    return c[1] / tau, 2 * c[2] / tau ** 2


def grad_hess(f, q, dirs):
    n = len(dirs)
    g = np.zeros(n); Q = np.zeros(n)
    for i, d in enumerate(dirs):
        g[i], Q[i] = line_poly(f, q, d)
    Hm = np.diag(Q.copy())
    for i in range(n):
        for j in range(i + 1, n):
            _, Qij = line_poly(f, q, dirs[i] + dirs[j])
            Hm[i, j] = Hm[j, i] = 0.5 * (Qij - Q[i] - Q[j])
    return g, Hm


def gen_eig(Hm, G, tol=1e-10):
    w, U = np.linalg.eigh(G)
    keep = w > tol * max(w.max(), 1e-300)
    P = U[:, keep] / np.sqrt(w[keep])
    lam = np.linalg.eigvalsh(P.T @ Hm @ P)
    N = U[:, ~keep]
    null_res = float(np.max(np.abs(N.T @ Hm @ N))) if N.shape[1] else 0.0
    return np.sort(lam), int((~keep).sum()), null_res


def aligned_point(v, s, r):
    F = v * Pu
    S = np.zeros((4, 4), complex); S[3, 3] = s
    X = np.zeros((4, 2), complex); X[3, 0] = r
    return pack(F, S, X)


# ---- W_B twist bookkeeping on the 40 coordinates
w3 = np.exp(2j * np.pi / 3)
WBd = np.array([w3, w3, w3, 1.0])


def twist_split():
    tw, un = [], []
    for k in range(8):
        un.append(k)                                  # F untwisted
    for k in range(4):
        un.append(8 + k)                              # S diagonal
    for kk, (i, j) in enumerate(SPAIRS):
        ph = WBd[i] * np.conj(WBd[j])
        for p in (0, 1):
            (un if abs(ph - 1) < 1e-12 else tw).append(8 + 4 + 2 * kk + p)
    for I in range(4):
        for a in range(2):
            for p in (0, 1):
                (un if abs(WBd[I] - 1) < 1e-12 else tw).append(24 + 2 * (2 * I + a) + p)
    return sorted(tw), sorted(un)


if __name__ == '__main__':
    TW, UN = twist_split()
    print('twisted %d untwisted %d' % (len(TW), len(UN)))
    c2, c4 = 2.0, 1.0
    CCVS_Y = (2.0, 2.0, 1.0, 1.0)
    E = np.eye(40)
    for eps in (1e-2, 1e-3):
        v = eps / 2
        m = Model(CCVS_Y, c2, c4, delta=c2 - 8 * c4 * v * v)
        q = aligned_point(v, 2.0, 1.0)
        g, Hm = grad_hess(m.V, q, [E[i] for i in range(40)])
        G = m.metric(q, [E[i] for i in range(40)])
        print('eps %.0e |grad| %.1e ; max|H(tw,un)| %.1e ; max|G(tw,un)| %.1e' % (
            eps, np.max(np.abs(g)), np.max(np.abs(Hm[np.ix_(TW, UN)])), np.max(np.abs(G[np.ix_(TW, UN)]))))
        Ht, Gt = Hm[np.ix_(TW, TW)], G[np.ix_(TW, TW)]
        Hu, Gu = Hm[np.ix_(UN, UN)], G[np.ix_(UN, UN)]
        lu, nnu, ru = gen_eig(Hu, Gu)
        print('   untwisted spectrum (on range G; %d null, res %.1e): %s' % (nnu, ru, np.round(lu, 6)))
        for lamkk in (0.0, 1.0 * 2 * c2, 2 * c2 * (1 - 1e-6), 2 * c2, 2 * c2 * 2.0408):
            lt, nnt, rt = gen_eig(Ht + lamkk * Gt, Gt)
            print('   lambda_KK = %.6f (x 2c2 = %.6f): twisted %s ; null %d res %.1e' % (lamkk, lamkk / (2 * c2),
                  np.round(lt, 6), nnt, rt))
