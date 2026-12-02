"""dt_fin.py -- reading-A finite-geometry helpers for the dynamics tests of 25 September 2026 (T3 stage A and later).
The same constructions as section 0 of dt1_run.py (T1), as a module. It imports jl_common unchanged and calls
finite_objects() once (about four minutes: fst_check2/3 compute their fluctuation spaces at import).

Conventions: H_F = C^32, J = C o conj, gamma_F = chi, Krein beta = chi_m; particles live in the "4" sector (chi_p = +1):
psiL(I, s) = e4[I] (x) 2_L state s, psiR(I, t) = e4[I] (x) 2_R state t (colour I = 0, 1, 2 quarks, 3 lepton; s, t = 0
for T3 = +1/2, 1 for -1/2). Named arena components are built with to_menu (beta-self-adjoint, J-real completion).
"""
import math
import numpy as np
import jl_common as JL

F = JL.finite_objects()
F3 = F['F3']
N = F['N']
Cm = F['C']
Ci = np.linalg.inv(Cm)
chi, beta = F['chi'], F['chi_m']
W66 = F['W66']
e4 = [np.asarray(v) for v in F3.e4]
e2R = [np.asarray(v) for v in F3.e2R]
g6, chi4 = F3.g6, F3.chi4
I8, I4 = np.eye(8), np.eye(4)
E4m = np.array(e4).T
so6_8 = [0.5 * g6[a] @ g6[b] for a in range(6) for b in range(a + 1, 6)]
qL4 = [X[:4, :4] for X in F['suL']]
qR4 = [X[:4, :4] for X in F['suR']]
chi4L = (np.eye(4) + chi4) / 2
E2L = np.eye(4)[:, np.where(np.abs(np.diag(chi4L)) > 0.5)[0]]
E2R = np.array(e2R).T


def Jc(X):
    return Cm @ np.conj(X) @ Ci


def Jv(v):
    return Cm @ np.conj(v)


def fit(gens, target, block):
    A = np.array([block(g).ravel() for g in gens]).T
    x, *_ = np.linalg.lstsq(np.vstack([A.real, A.imag]),
                            np.concatenate([target.ravel().real, target.ravel().imag]), rcond=None)
    G = sum(xc * g for xc, g in zip(x, gens))
    return G, float(np.max(np.abs(block(G) - target)))


blk4 = lambda g: E4m.conj().T @ g @ E4m
blkL = lambda g: E2L.conj().T @ g @ E2L
blkR = lambda g: E2R.conj().T @ g @ E2R


def colour_gen(d):
    G8, r = fit(so6_8, 1j * np.diag(np.asarray(d, float)), blk4)
    return np.kron(G8, I4)


SIG = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
TR4 = [fit(qR4, 0.5j * s, blkR)[0] for s in SIG]
TL4 = [fit(qL4, 0.5j * s, blkL)[0] for s in SIG]
T_R = [np.kron(I8, G) for G in TR4]
T_L = [np.kron(I8, G) for G in TL4]
gBL = colour_gen([1 / 3, 1 / 3, 1 / 3, -1.0])
Lup, Ldn = E2L[:, 0], E2L[:, 1]
Rup, Rdn = E2R[:, 0], E2R[:, 1]


def psiL(I, s):
    return np.kron(e4[I], Lup if s == 0 else Ldn)


def psiR(I, t):
    return np.kron(e4[I], Rup if t == 0 else Rdn)


def to_menu(Y):
    Z = (Y + beta @ Y.conj().T @ beta) / 2
    return (Z + Jc(Z)) / 2


def dirac(T, s, t):
    """sum_IJ T_IJ |psiL(I,s)><psiR(J,t)| completed into the arena."""
    Y = np.zeros((N, N), complex)
    for I in range(4):
        for J in range(4):
            if T[I, J] != 0:
                Y += T[I, J] * np.outer(psiL(I, s), psiR(J, t).conj())
    return to_menu(Y)


def majorana(pa, pb):
    return to_menu(np.outer(Jv(pa), pb.conj()) + np.outer(Jv(pb), pa.conj()))


D_MAJ = F['D_maj']                        # the reading-A nu_R Majorana line (norm sqrt 2)


def vec(M):
    return np.concatenate([M.real.ravel(), M.imag.ravel()])
