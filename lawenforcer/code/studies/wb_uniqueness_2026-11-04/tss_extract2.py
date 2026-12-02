"""Verbatim extract of scripts/tss_common.py l.469-565 (Hessian model) and l.616 (CCVS_Y), plus l.659-660 (W_B); 4 Nov (cp312 _deps)."""
import math
import numpy as np
PI = math.pi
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
                g = 4 * np.real(np.vdot(L[i][0], L[j][0])) + 2 * np.real(np.vdot(L[i][1], L[j][1]))
                G[i, j] = G[j, i] = g
        return G
CCVS_Y = (2.0, 2.0, 1.0, 1.0)          # (y_u, y_d, y_nu, y_e): k_u = k_d = 2, k_nu = k_e = 1
W3 = np.exp(2j * PI / 3)
WB_DIAG = np.array([W3, W3, W3, 1.0])

def aligned_point(v, s, r):
    F = v * Pu
    S = np.zeros((4, 4), complex); S[3, 3] = s
    X = np.zeros((4, 2), complex); X[3, 0] = r
    return pack(F, S, X)
