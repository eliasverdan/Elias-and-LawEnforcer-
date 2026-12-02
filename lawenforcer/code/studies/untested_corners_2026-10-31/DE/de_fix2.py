"""de_fix2.py -- Test DE, deviation D2 continued (31 Oct 2026): error bars for the supplementary Li comparison.

de_fix.py's D2 table printed W(S8) - W(D5) without errors. At beta = 100 and small norm two entries were positive
(+1.9e-4, +3.4e-4), while DE-4's direction-Monte-Carlo errors at beta = 100 were ~3e-3. Here the same quantity is
recomputed with 10-batch errors, 400 000 directions, for s in {0.1, 0.2, 0.35} s* and beta in {10, 30, 100}, plus the
classical value. Everything else is de_fix.py's construction (copied).
Run:  python de_fix2.py   (writes de_fix2_output.txt)
"""
import itertools
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = open(os.path.join(HERE, 'de_fix2_output.txt'), 'w', encoding='utf-8')


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    OUT.write(s + '\n')
    OUT.flush()


I2 = np.eye(2, dtype=complex)
s1 = np.array([[0, 1], [1, 0]], complex)
s2 = np.array([[0, -1j], [1j, 0]], complex)
s3 = np.array([[1, 0], [0, -1]], complex)


def kr(*ms):
    out = ms[0]
    for m in ms[1:]:
        out = np.kron(out, m)
    return out


def close(a, b, tol=1e-9):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b)))) < tol


def real_structures(G):
    n_, dim, found = len(G), G[0].shape[0], {}
    for eta in (+1, -1):
        for r in range(n_ + 1):
            for T in itertools.combinations(range(n_), r):
                C = np.eye(dim, dtype=complex)
                for a in T:
                    C = C @ G[a]
                Ci = np.linalg.inv(C)
                if all(close(C @ np.conj(G[a]) @ Ci, eta * G[a]) for a in range(n_)):
                    found[eta] = (T, C)
                    break
            if eta in found:
                break
    return found


g6 = [kr(s1, I2, I2), kr(s2, I2, I2), kr(s3, s1, I2), kr(s3, s2, I2), kr(s3, s3, s1), kr(s3, s3, s2)]
chi6 = 1j * g6[0] @ g6[1] @ g6[2] @ g6[3] @ g6[4] @ g6[5]
g4 = [1j * kr(s1, I2), 1j * kr(s2, I2), 1j * kr(s3, s1), 1j * kr(s3, s2)]
chi4 = g4[0] @ g4[1] @ g4[2] @ g4[3]
I8, I4, N = np.eye(8), np.eye(4), 32
Gam = [np.kron(g, I4) for g in g6] + [np.kron(chi6, g) for g in g4]
T_C, C = real_structures(Gam)[+1]
Ci = np.linalg.inv(C)
Jop = lambda X: C @ np.conj(X) @ Ci
Jv = lambda v: C @ np.conj(v)


def basis_in(P):
    vs = []
    for i in np.where(np.abs(np.diag(P)) > 0.5)[0]:
        v = np.zeros(P.shape[0], complex)
        v[i] = 1.0
        vs.append(v)
    return vs


e4 = basis_in((I8 + chi6) / 2)
e2R = basis_in((I4 - chi4) / 2)
e2L = basis_in((I4 + chi4) / 2)
rb = [np.kron(e4[I], e2R[t]) for I in range(4) for t in range(2)]
MAJ_B = np.array([[np.outer(Jv(rb[a]), rb[b].conj()) for b in range(8)] for a in range(8)])
Dmaj = lambda H: (lambda M: M + M.conj().T)(np.einsum('ab,abij->ij', H, MAJ_B))


def dirac_complex(phi):
    Y = np.zeros((N, N), complex)
    for I in range(4):
        for s_ in range(2):
            for t_ in range(2):
                Y += phi[s_, t_] * np.outer(np.kron(e4[I], e2L[s_]), np.kron(e4[I], e2R[t_]).conj())
    Z_ = Y + Y.conj().T
    return (Z_ + Jop(Z_)) / 2


PH_B = []
for s_ in range(2):
    for t_ in range(2):
        for part in (1.0, 1j):
            ph = np.zeros((2, 2), complex)
            ph[s_, t_] = part
            PH_B.append(dirac_complex(ph))
PH_B = np.array(PH_B)
g_ = -1.0
s_star = np.sqrt(-g_ / 2)


def vec(I, t):
    v = np.zeros(8, complex)
    v[2 * I + t] = 1.0
    return v


H_D5 = np.outer(vec(3, 0), vec(3, 0))
H_S8 = np.eye(8) / np.sqrt(8)


def S_of(phis, DH):
    D = np.einsum('ni,ijk->njk', phis, PH_B) + DH[None]
    D2 = D @ D
    return g_ * np.real(np.einsum('njj->n', D2)) + np.real(np.einsum('njk,njk->n', D2, D2.conj()))


N_DIR = 400000
dirs = np.random.default_rng(31201).normal(size=(N_DIR, 8))
dirs /= np.linalg.norm(dirs, axis=1, keepdims=True)


def logR_of(H, beta, s):
    DH = Dmaj(s * H)
    S0 = S_of(np.zeros((1, 8)), DH)[0]
    A2, A4 = [], []
    for k_ in range(0, N_DIR, 5000):
        d = dirs[k_:k_ + 5000]
        S1 = S_of(d, DH) - S0
        S2 = S_of(2 * d, DH) - S0
        A2.append((16 * S1 - S2) / 12)
        A4.append((S2 - 4 * S1) / 12)
    A2, A4 = np.concatenate(A2), np.concatenate(A4)
    ustar = np.maximum(-A2 / (2 * A4), 0)
    umax = float(np.max(ustar + 12 / np.sqrt(beta * A4)) + 1.0)
    out = np.empty(N_DIR)
    for k_ in range(0, N_DIR, 20000):
        a2, a4 = A2[k_:k_ + 20000, None], A4[k_:k_ + 20000, None]
        u = np.linspace(0, umax, 6001)[None, :]
        lg = 3 * np.log(u + 1e-300) - beta * (a2 * u + a4 * u ** 2)
        m = lg.max(1, keepdims=True)
        ex = np.exp(lg - m)
        du = u[0, 1] - u[0, 0]
        out[k_:k_ + 20000] = m[:, 0] + np.log(du * (ex.sum(1) - 0.5 * (ex[:, 0] + ex[:, -1]))) + np.log(0.5)
    return S0, out


def lme(a):
    mm = a.max()
    return mm + np.log(np.mean(np.exp(a - mm)))


def ess(a):
    w = np.exp(a - a.max())
    return w.sum() ** 2 / (w ** 2).sum()


say('=== D2 continued: W(S8) - W(D5) with 10-batch errors, 400 000 directions (positive = rank one lower)')
for sf in [0.1, 0.2, 0.35]:
    s = sf * s_star
    gap0 = S_of(np.zeros((1, 8)), Dmaj(s * H_S8))[0] - S_of(np.zeros((1, 8)), Dmaj(s * H_D5))[0]
    for beta in [10.0, 30.0, 100.0]:
        Sa, la = logR_of(H_S8, beta, s)
        Sb, lb = logR_of(H_D5, beta, s)
        dW = (Sa - lme(la) / beta) - (Sb - lme(lb) / beta)
        bat = [(Sa - lme(la[b::10]) / beta) - (Sb - lme(lb[b::10]) / beta) for b in range(10)]
        err = float(np.std(bat) / np.sqrt(10))
        say(f'  s = {sf:.2f} s*, beta = {beta:5.0f}: W(S8) - W(D5) = {dW:+.6f} +- {err:.1e}   '
            f'(phi = 0 gap {gap0:+.6f}; ESS S8 {ess(la):.0f}, D5 {ess(lb):.0f})')
OUT.close()
