"""Referee's independent model (31 Oct 2026).

Own construction, NOT importing frontier_survey/algebra.py or fast_scan.py:
 - PS generators on C^16 = L (+) R^c, L = (4,2,1) index 2a+w, R^c = (4bar,1,2) index 2a+r (record's index convention).
 - Channel projectors on Herm(16) from joint eigenspaces of block projectors and the adjoint Casimir
   superoperators of SU(4), SU(2)_L, SU(2)_R (no partial traces; a different method from depth_core._split8).
 - V4(M; c) = sum_r (b - c_r) |Pi_r P|^2, P = M^dag M, b = 1.
 - The 80-field arena M = [[0, O], [O^T, Y]], O = 1_4 (x) F (F 2x2 complex), Y complex symmetric 8x8.
"""
import numpy as np

CH = ['L15', 'L3', 'L153', 'R15', 'R3', 'R153', 'X6', 'X10', 'Sm', 'Sp']


def su_gens(n):
    """Hermitian generators of su(n), Tr(T_a T_b) = delta_ab/2."""
    g = []
    for i in range(n):
        for j in range(i + 1, n):
            X = np.zeros((n, n), complex); X[i, j] = X[j, i] = 0.5; g.append(X)
            Y = np.zeros((n, n), complex); Y[i, j] = -0.5j; Y[j, i] = 0.5j; g.append(Y)
    for k in range(1, n):
        D = np.zeros((n, n), complex); D[:k, :k] = np.eye(k); D[k, k] = -k
        g.append(D / np.sqrt(2 * k * (k + 1)))
    return g


T4, T2 = su_gens(4), su_gens(2)
I2, I4, Z8 = np.eye(2), np.eye(4), np.zeros((8, 8))


def blk(A, B):
    M = np.zeros((16, 16), complex); M[:8, :8] = A; M[8:, 8:] = B; return M


# PS generators on the 16 (Hermitian)
G_SU4 = [blk(np.kron(T, I2), -np.kron(T.conj(), I2)) for T in T4]
G_SU2L = [blk(np.kron(I4, t), Z8) for t in T2]
G_SU2R = [blk(Z8, -np.kron(I4, t.conj())) for t in T2]
PS = G_SU4 + G_SU2L + G_SU2R

# orthonormal real basis of Herm(16): <A,B> = Re Tr(A^dag B)
def herm_basis(n=16):
    B = []
    for i in range(n):
        E = np.zeros((n, n), complex); E[i, i] = 1; B.append(E)
    for i in range(n):
        for j in range(i + 1, n):
            E = np.zeros((n, n), complex); E[i, j] = E[j, i] = 1 / np.sqrt(2); B.append(E)
            E = np.zeros((n, n), complex); E[i, j] = -1j / np.sqrt(2); E[j, i] = 1j / np.sqrt(2); B.append(E)
    return np.array(B)


HB = herm_basis()           # (256, 16, 16)
HBf = HB.reshape(256, -1)


def vec(X):
    return np.real(HBf.conj() @ X.reshape(-1))


def unvec(v):
    return np.tensordot(v, HB, 1)


def superop(f):
    """matrix of a real-linear map f: Herm -> Herm in the basis HB."""
    return np.array([vec(f(E)) for E in HB]).T


def casimir_op(gens):
    return superop(lambda X: sum(g @ (g @ X - X @ g) - (g @ X - X @ g) @ g for g in gens))


C4op = casimir_op(G_SU4)
C2Lop = casimir_op(G_SU2L)
C2Rop = casimir_op(G_SU2R)
CPSop = C4op + C2Lop + C2Rop
PLLop = superop(lambda X: blk(X[:8, :8], Z8))
PRRop = superop(lambda X: blk(Z8, X[8:, 8:]))
PLRop = np.eye(256) - PLLop - PRRop


def spectral_projector(A, val, tol=1e-8):
    w, U = np.linalg.eigh((A + A.T) / 2)
    S = U[:, np.abs(w - val) < tol]
    return S @ S.T


def channel_projectors():
    P = {}
    P4 = {v: spectral_projector(C4op, v) for v in (0.0, 4.0, 2.5, 4.5)}
    PL = {v: spectral_projector(C2Lop, v) for v in (0.0, 2.0)}
    PR = {v: spectral_projector(C2Rop, v) for v in (0.0, 2.0)}
    P['L15'] = PLLop @ P4[4.0] @ PL[0.0]
    P['L3'] = PLLop @ P4[0.0] @ PL[2.0]
    P['L153'] = PLLop @ P4[4.0] @ PL[2.0]
    P['R15'] = PRRop @ P4[4.0] @ PR[0.0]
    P['R3'] = PRRop @ P4[0.0] @ PR[2.0]
    P['R153'] = PRRop @ P4[4.0] @ PR[2.0]
    P['X6'] = PLRop @ P4[2.5]
    P['X10'] = PLRop @ P4[4.5]
    one = np.eye(16) / 4.0
    chi = blk(np.eye(8), -np.eye(8)) / 4.0
    vs, vm = vec(one), vec(chi)
    P['Sp'] = np.outer(vs, vs)
    P['Sm'] = np.outer(vm, vm)
    return P


PROJ = channel_projectors()


def check_projectors():
    tot = sum(PROJ.values())
    dims = {k: int(round(np.trace(v))) for k, v in PROJ.items()}
    err_sum = np.abs(tot - np.eye(256)).max()
    err_orth = max(np.abs(PROJ[a] @ PROJ[b]).max() for a in CH for b in CH if a != b)
    err_idem = max(np.abs(PROJ[a] @ PROJ[a] - PROJ[a]).max() for a in CH)
    cas = {k: float(np.trace(CPSop @ PROJ[k]) / max(np.trace(PROJ[k]), 1)) for k in CH}
    return dims, err_sum, err_orth, err_idem, cas


# ---- the arena
def M_from(Y, F):
    O = np.kron(I4, F)
    M = np.zeros((16, 16), complex)
    M[:8, 8:] = O; M[8:, :8] = O.T; M[8:, 8:] = Y
    return M


def channel_norms(M):
    """|Pi_r P|^2 for each channel (vector over CH)."""
    P = M.conj().T @ M
    v = vec(P)
    return np.array([v @ PROJ[k] @ v for k in CH])


def V4(M, c):
    """c: dict or array over CH (exchange couplings), b = 1."""
    if isinstance(c, dict):
        c = np.array([c.get(k, 0.0) for k in CH])
    return float((1.0 - np.asarray(c)) @ channel_norms(M))


# ---- special states (own construction; record's definitions of the states)
def e8(a, s):
    v = np.zeros(8); v[2 * a + s] = 1.0; return v


def Y_state(kind):
    if kind == 'D5':
        v = e8(3, 0); return np.outer(v, v).astype(complex)
    if kind == 'E':
        v = (e8(3, 0) + e8(2, 1)) / np.sqrt(2); return np.outer(v, v).astype(complex)
    if kind == 'S':        # S-invertible decuplet: colour 4 (x) 1_2
        return np.kron(np.outer(I4[3], I4[3]), I2).astype(complex) / np.sqrt(2)
    if kind == 'T':        # rank-two colour, r = 1 fixed
        Pc = np.diag([0, 0, 1, 1.0])
        return np.kron(Pc, np.outer(I2[0], I2[0])).astype(complex) / np.sqrt(2)
    raise ValueError(kind)


def F_state(kind):
    """|M|^2_HS = 1 normalisation: |M|^2 = 2*4*|F|^2."""
    F = np.zeros((2, 2), complex)
    if kind == 'u':
        F[0, 0] = 1.0
    elif kind == 'd':
        F[1, 1] = 1.0
    elif kind == 'unit':
        F[0, 0] = F[1, 1] = 1 / np.sqrt(2)
    return F / np.sqrt(8.0)


def hs2(M):
    return float(np.real(np.vdot(M, M)))
