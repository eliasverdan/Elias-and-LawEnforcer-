"""O13 (vacuum-bit loop, iteration 4): machinery for the exchange-sign atlas. Library module (no output on import).

The Majorana block H in Sym^2(C^8), C^8 = C^4 (colour; index 3 = lepton) (x) C^2 (SU(2)_R), with the record's index
p = 2 I + a (nge_common / tss_common `composite`). PS acts by H -> (U (x) V) H (U (x) V)^T.

A heavy scalar Phi in a PS irrep R coupled to the condensate either
  pp: mu Phi^dagger . P_R(H (x) H) + h.c.      (H H channel, Sym^2 of the arena)
  ph: mu Phi . P_R(H (x) H^dagger)             (H H^dagger channel, arena (x) arena*)
induces, at tree level, the quartic -(|mu|^2/M^2) || P_R(...) ||^2, negative semidefinite: the exchange lowers the
energy most where the channel projection is largest. For a channel R with multiplicity m the most general
single-field term is -<v, (1_R (x) mu mu^dagger) v>; here channels are resolved into irreducible copies by the
commutant of the PS action.
"""
import itertools
import math
import numpy as np

# ---------------------------------------------------------------- the arena
PAIRS = [(p, q) for p in range(8) for q in range(p, 8)]          # 36


def sym_basis():
    B = []
    for p, q in PAIRS:
        E = np.zeros((8, 8), complex)
        if p == q:
            E[p, p] = 1.0
        else:
            E[p, q] = E[q, p] = 1 / math.sqrt(2)
        B.append(E)
    return B


SB = sym_basis()


def to_vec(H):
    return np.array([np.vdot(E, H) for E in SB])


def to_mat(h):
    return sum(c * E for c, E in zip(h, SB))


def composite(X):
    """the record's cone map (nge_common.composite, copied)."""
    H = np.empty((8, 8), complex)
    for i in range(8):
        for j in range(8):
            H[i, j] = X[j // 2, i % 2] * X[i // 2, j % 2]
    return H


# ---------------------------------------------------------------- PS generators (Hermitian, Tr T^a T^b = delta/2)
def herm_basis(n):
    out = []
    for i in range(n):
        for j in range(i + 1, n):
            M = np.zeros((n, n), complex)
            M[i, j] = M[j, i] = 0.5
            out.append(M)
            M = np.zeros((n, n), complex)
            M[i, j], M[j, i] = -0.5j, 0.5j
            out.append(M)
    for k in range(1, n):
        M = np.zeros((n, n), complex)
        for i in range(k):
            M[i, i] = 1
        M[k, k] = -k
        out.append(M / math.sqrt(2 * k * (k + 1)))
    return out


T4 = herm_basis(4)          # 15
T2 = herm_basis(2)          # 3
I4, I2 = np.eye(4), np.eye(2)


def gen8(T, which):
    return np.kron(T, I2) if which == 4 else np.kron(I4, T)


def rho(X8):
    """the action dH = X H + H X^T on the arena, as a 36 x 36 matrix in the basis SB."""
    cols = [to_vec(X8 @ E + E @ X8.T) for E in SB]
    return np.array(cols).T


RHO4 = [rho(gen8(T, 4)) for T in T4]
RHO2 = [rho(gen8(T, 2)) for T in T2]


def casimir_blocks(space):
    """Casimirs C4 = sum rho(T)^2 and C2R on the pp or ph space. Returns (C4, C2R, dim)."""
    n = 36
    if space == 'pp':
        # symmetric tensors h (x) h' + h' (x) h, basis of Sym^2(C^36) of dim 666
        idx = [(i, j) for i in range(n) for j in range(i, n)]
        P = np.zeros((n * n, len(idx)), complex)
        for k, (i, j) in enumerate(idx):
            if i == j:
                P[i * n + j, k] = 1.0
            else:
                P[i * n + j, k] = P[j * n + i, k] = 1 / math.sqrt(2)
        lift = lambda R: np.kron(R, np.eye(n)) + np.kron(np.eye(n), R)
    else:
        P = np.eye(n * n, dtype=complex)
        lift = lambda R: np.kron(R, np.eye(n)) - np.kron(np.eye(n), R.conj())   # conjugate rep: -conj(rho(T))
    C4 = sum(P.conj().T @ lift(R) @ lift(R) @ P for R in RHO4)
    C2 = sum(P.conj().T @ lift(R) @ lift(R) @ P for R in RHO2)
    return C4, C2, P


def tensor(h, space):
    if space == 'pp':
        return np.kron(h, h)
    return np.kron(h, h.conj())


def su4_casimir(lab):
    """quadratic Casimir with Tr T^a T^b = delta/2 on the 4 (C(4) = 15/8), from Dynkin labels [a1, a2, a3]."""
    a1, a2, a3 = lab
    x = np.array([(a1 + 2 * a2 + a3) / 2, (a1 + a3) / 2, (a1 - a3) / 2])
    return (x @ (x + np.array([4.0, 2.0, 0.0]))) / 2


def su4_dim(lab):
    a1, a2, a3 = lab
    return (a1 + 1) * (a2 + 1) * (a3 + 1) * (a1 + a2 + 2) * (a2 + a3 + 2) * (a1 + a2 + a3 + 3) // 12


SU4_TABLE = [lab for lab in itertools.product(range(5), repeat=3) if sum(lab) <= 4]


def name4(lab):
    names = {(0, 0, 0): '1', (1, 0, 0): '4', (0, 0, 1): '4b', (0, 1, 0): '6', (2, 0, 0): '10', (0, 0, 2): '10b',
             (1, 0, 1): '15', (0, 2, 0): "20'", (1, 1, 0): '20', (0, 1, 1): '20b', (2, 0, 1): '36', (1, 0, 2): '36b',
             (2, 1, 0): '45', (0, 1, 2): '45b', (0, 3, 0): '50', (1, 2, 0): '60', (0, 2, 1): '60b', (1, 1, 1): '64',
             (2, 0, 2): '84', (2, 2, 0): '126', (0, 2, 2): '126b', (4, 0, 0): '35', (0, 0, 4): '35b', (3, 0, 1): '70',
             (1, 0, 3): '70b', (0, 4, 0): '105', (2, 0, 0): '10'}
    return names.get(lab, str(list(lab)))
