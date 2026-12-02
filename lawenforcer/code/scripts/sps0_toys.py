"""sps0_toys.py -- the toy theories of Test SPS-0 (RESULTS_2026-10-26_test_sps0.md): the SU(2) and SU(3) top-Yukawa
controls (K1-K3, K6) and the SU(4) toy with N vector-like (4 + 4bar) Weyl pairs and one complex 10 (one flavour block;
the flavour multiplicity enters through Theory.fm)."""
import numpy as np
from sps0_mv import Theory, sym4_from_poly

PAULI = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
EPS2 = np.array([[0, 1], [-1, 0]])


def real_rep(M):
    """complex n x n acting on z = x + i y -> real 2n x 2n acting on (x, y)"""
    return np.block([[M.real, -M.imag], [M.imag, M.real]])


def gellmann():
    l = np.zeros((8, 3, 3), complex)
    l[0][0, 1] = l[0][1, 0] = 1
    l[1][0, 1] = -1j; l[1][1, 0] = 1j
    l[2][0, 0] = 1; l[2][1, 1] = -1
    l[3][0, 2] = l[3][2, 0] = 1
    l[4][0, 2] = -1j; l[4][2, 0] = 1j
    l[5][1, 2] = l[5][2, 1] = 1
    l[6][1, 2] = -1j; l[6][2, 1] = 1j
    l[7] = np.diag([1, 1, -2]) / np.sqrt(3)
    return l


def sm_toy(gauged, ncol=3, fm=1):
    """Q[c, alpha] -> 2c + alpha, tc[c] -> 2 ncol + c; H = (x + i y)/sqrt2, phi = (x0, x1, y0, y1).
    gauged = 'SU2' (colour as flavour) or 'SU3' (ncol must be 3)."""
    nF = 3 * ncol
    nS = 4
    TF, TS = [], []
    if gauged == 'SU2':
        for A in range(3):
            t = np.zeros((nF, nF), complex)
            for c in range(ncol):
                t[2 * c:2 * c + 2, 2 * c:2 * c + 2] = PAULI[A] / 2
            TF.append(t)
            TS.append(-1j * real_rep(1j * PAULI[A] / 2))
        CA = 2.0
    else:
        lam = gellmann()
        for A in range(8):
            t = np.zeros((nF, nF), complex)
            for al in range(2):
                idx = [2 * c + al for c in range(3)]
                t[np.ix_(idx, idx)] = lam[A] / 2
            t[6:9, 6:9] = -lam[A].conj() / 2
            TF.append(t)
            TS.append(np.zeros((nS, nS), complex))
        CA = 3.0
    Yt = np.zeros((nS, nF, nF), complex)
    for c in range(ncol):
        for al in range(2):
            for be in range(2):
                e = EPS2[al, be]
                if e == 0:
                    continue
                i, j = 2 * c + al, 2 * ncol + c
                for a, coef in ((be, 1 / np.sqrt(2)), (2 + be, 1j / np.sqrt(2))):
                    Yt[a, i, j] += e * coef
                    Yt[a, j, i] += e * coef
    lamt = sym4_from_poly(nS, lambda p: (0.5 * np.dot(p, p)) ** 2, None)
    return Theory(TF, TS, CA, [('yt', Yt)], [('lam', lamt)], fmult=fm)


def su_gens(n):
    out = []
    for i in range(n):
        for j in range(i + 1, n):
            m = np.zeros((n, n), complex); m[i, j] = m[j, i] = 0.5; out.append(m)
            m = np.zeros((n, n), complex); m[i, j] = -0.5j; m[j, i] = 0.5j; out.append(m)
    for k in range(1, n):
        d = np.zeros(n); d[:k] = 1; d[k] = -k
        out.append(np.diag(d / np.sqrt(2 * k * (k + 1))).astype(complex))
    return out


def sym_basis(n):
    E = []
    for a in range(n):
        for b in range(a, n):
            m = np.zeros((n, n))
            if a == b:
                m[a, a] = 1
            else:
                m[a, b] = m[b, a] = 1 / np.sqrt(2)
            E.append(m)
    return E


def su4_toy(fm):
    n = 4
    T = su_gens(n)
    E = sym_basis(n)
    nz = len(E)
    nS = 2 * nz
    TF = []
    for t in T:
        m = np.zeros((8, 8), complex)
        m[:4, :4] = t
        m[4:, 4:] = -t.conj()
        TF.append(m)
    TS = []
    for t in T:
        M = np.array([[np.trace(E[k].T @ (t @ E[l] + E[l] @ t.T)) for l in range(nz)] for k in range(nz)])
        TS.append(-1j * real_rep(1j * M))
    Yy = np.zeros((nS, 8, 8), complex)
    Yt = np.zeros((nS, 8, 8), complex)
    for k in range(nz):
        Yy[k, :4, :4] += E[k] / np.sqrt(2)
        Yy[nz + k, :4, :4] += -1j * E[k] / np.sqrt(2)
        Yt[k, 4:, 4:] += E[k] / np.sqrt(2)
        Yt[nz + k, 4:, 4:] += 1j * E[k] / np.sqrt(2)

    def Smat(p):
        z = (p[:nz] + 1j * p[nz:]) / np.sqrt(2)
        return sum(zk * Ek for zk, Ek in zip(z, E))

    def dtr(p):
        S = Smat(p)
        return np.trace(S.conj().T @ S).real ** 2

    def str_(p):
        S = Smat(p)
        A = S.conj().T @ S
        return np.trace(A @ A).real
    lu = sym4_from_poly(nS, dtr, None)
    lv = sym4_from_poly(nS, str_, None)
    th = Theory(TF, TS, 4.0, [('y', Yy), ('yt', Yt)], [('u', lu), ('v', lv)], fmult=fm)
    th.Smat = Smat
    return th
