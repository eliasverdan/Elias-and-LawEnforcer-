"""r_common.py -- referee's INDEPENDENT construction for TWR (31 Oct 2026). numpy only. Not copied from twr_common.py.

Finite space in an explicit label basis (not the Cl(6,4) module): e_(p,c,I,t), p = 0 particle / 1 antiparticle,
c = 0 L / 1 R (chirality sector), I = colour 0..3 (I = 3 the lepton), t = weak 0..1 (t = 0 the up/nu entry).
  gamma_F = +1 on particle L and antiparticle R, -1 on particle R and antiparticle L (KO-dim 6: J_F gamma_F = -gamma_F J_F).
  J_F = (swap p) o complex conjugation, J_F^2 = +1.
  A_PS = H_L + H_R + M_4(C) (CCvS): quaternions on the particle weak index (q_L on c = L, q_R on c = R), M_4(C) on the
  antiparticle colour index (both c).
  D(H) = M + M^dag, M = sum_ab H_ab |J r_a><r_b|, r_a = e_(0,R,I,t), a = 2I + t.
Spinors: Euclidean gammas in the DIRAC basis (gamma^4 = diag(1,1,-1,-1), gamma^k = [[0,-i s_k],[i s_k,0]]), gamma5 =
  gamma^1 gamma^2 gamma^3 gamma^4 (off-diagonal in this basis). J_M = C_M o conj solved from the linear conditions.
Twist by grading with Gamma = gamma5 (x) gamma_F; R = gamma^4 (x) 1 (time direction = gamma^4, a different choice of
  label from the test's gamma^0).
"""
import numpy as np

s0 = np.eye(2, dtype=complex)
sx = np.array([[0, 1], [1, 0]], complex)
sy = np.array([[0, -1j], [1j, 0]], complex)
sz = np.array([[1, 0], [0, -1]], complex)
Z2 = np.zeros((2, 2), complex)

# ---------------- spinors (Dirac basis, Euclidean, Hermitian)
gk = [np.block([[Z2, -1j * s], [1j * s, Z2]]) for s in (sx, sy, sz)]
g4 = np.block([[s0, Z2], [Z2, -s0]])
GAM = gk + [g4]                     # GAM[0..2] = gamma^1..3, GAM[3] = gamma^4 ("time")
G5 = GAM[0] @ GAM[1] @ GAM[2] @ GAM[3]
assert np.allclose(G5, G5.conj().T) and np.allclose(G5 @ G5, np.eye(4))
I4 = np.eye(4, dtype=complex)


def solve_C(mats, signs):
    """C with C conj(m) C^-1 = sign m for all m: linear equations C conj(m) - sign m C = 0."""
    n = mats[0].shape[0]
    rows = []
    for m, s in zip(mats, signs):
        # vec(C conj(m)) - s vec(m C) = 0 ; vec(A X B) = (B^T (x) A) vec(X), row-major via kron
        A = np.kron(np.eye(n), np.conj(m).T) - s * np.kron(m, np.eye(n))
        rows.append(A)
    A = np.vstack(rows)
    u, sv, vh = np.linalg.svd(A)
    null = vh[np.abs(sv) < 1e-10] if np.any(np.abs(sv) < 1e-10) else vh[-1:]
    C = null[-1].conj().reshape(n, n)
    C = C / np.sqrt(np.abs(np.linalg.det(C)) ** (2.0 / n))
    return C


CM = solve_C(GAM + [G5], [-1, -1, -1, -1, +1])
assert all(np.allclose(CM @ np.conj(g) @ np.linalg.inv(CM), -g) for g in GAM)
assert np.allclose(CM @ np.conj(G5) @ np.linalg.inv(CM), G5)
CMCMbar = CM @ np.conj(CM)

# ---------------- finite space
NF = 32


def fidx(p, c, I, t):
    return ((p * 2 + c) * 4 + I) * 2 + t


gF = np.zeros((NF, NF), complex)
CF = np.zeros((NF, NF), complex)
for p in range(2):
    for c in range(2):
        for I in range(4):
            for t in range(2):
                i = fidx(p, c, I, t)
                gF[i, i] = (+1 if c == 0 else -1) * (+1 if p == 0 else -1)
                CF[fidx(1 - p, c, I, t), i] = 1.0


def JF_op(X):
    return CF @ np.conj(X) @ CF.T


def quat(v):
    """real 4-vector -> 2x2 complex quaternion matrix [[a, b], [-conj b, conj a]]."""
    a = v[0] + 1j * v[1]
    b = v[2] + 1j * v[3]
    return np.array([[a, b], [-np.conj(b), np.conj(a)]])


def piF(qL, qR, m):
    out = np.zeros((NF, NF), complex)
    QL, QR = quat(qL), quat(qR)
    for I in range(4):
        for t in range(2):
            for t2 in range(2):
                out[fidx(0, 0, I, t), fidx(0, 0, I, t2)] = QL[t, t2]
                out[fidx(0, 1, I, t), fidx(0, 1, I, t2)] = QR[t, t2]
    for c in range(2):
        for I in range(4):
            for I2 in range(4):
                for t in range(2):
                    out[fidx(1, c, I, t), fidx(1, c, I2, t)] = m[I, I2]
    return out


r_idx = [fidx(0, 1, I, t) for I in range(4) for t in range(2)]     # r_a, a = 2I + t
Jr_idx = [fidx(1, 1, I, t) for I in range(4) for t in range(2)]    # J r_a


def DmajF(H):
    M = np.zeros((NF, NF), complex)
    for a in range(8):
        for b in range(8):
            M[Jr_idx[a], r_idx[b]] = H[a, b]
    return M + M.conj().T


def Hread(DF):
    return DF[np.ix_(Jr_idx, r_idx)]


# ---------------- product, grading, J, R
NT = 4 * NF
Gamma = np.kron(G5, gF)
Pp, Pm = (np.eye(NT) + Gamma) / 2, (np.eye(NT) - Gamma) / 2
Cfull = np.kron(CM, CF)
Cfull_inv = np.linalg.inv(Cfull)


def Jop(X):
    return Cfull @ np.conj(X) @ Cfull_inv


Rop = np.kron(GAM[3], np.eye(NF))
PS_p, PS_m = (I4 + G5) / 2, (I4 - G5) / 2


def slash(xi):
    """xi = (xi_1, xi_2, xi_3, xi_4); xi_4 is the component along R's gamma."""
    return sum(xi[m] * GAM[m] for m in range(4))


def Dfull(xi, DF):
    return np.kron(slash(xi), np.eye(NF)) + np.kron(G5, DF)


def pi2(a, ap):
    return Pp @ np.kron(I4, piF(*a)) + Pm @ np.kron(I4, piF(*ap))


def rho(X):
    return Rop @ X @ Rop.conj().T


# ---------------- composites, reference points (lepton colour I = 3, nu weak t = 0)
def comp(X):
    return np.einsum('is,jt->itjs', X, X).reshape(8, 8)


def reshuffle(H):
    return H.reshape(4, 2, 4, 2).transpose(0, 3, 2, 1).reshape(8, 8)


def e(n, i):
    v = np.zeros(n, complex)
    v[i] = 1
    return v


X_D5 = np.outer(e(4, 3), e(2, 0))
H_D5 = comp(X_D5)
X_SP = (np.outer(e(4, 3), e(2, 0)) + np.outer(e(4, 0), e(2, 1))) / np.sqrt(2)
H_SP = comp(X_SP)
wE = (np.kron(e(4, 3), e(2, 0)) + np.kron(e(4, 0), e(2, 1))) / np.sqrt(2)
H_E = np.outer(wE, wE)
H_S8 = np.eye(8, dtype=complex) / np.sqrt(8)

FCUT = {'exp': lambda u: np.exp(-u), 'pow3': lambda u: (1.0 + u) ** -3.0}
FCUTp = {'exp': lambda u: -np.exp(-u), 'pow3': lambda u: -3.0 * (1.0 + u) ** -4.0}
FCUTpp = {'exp': lambda u: np.exp(-u), 'pow3': lambda u: 12.0 * (1.0 + u) ** -5.0}


def Fbig(x, name):
    """RS lem:density F(x) = int_x^inf (v - x) f(v) dv (closed forms)."""
    return np.exp(-x) if name == 'exp' else 0.5 / (1.0 + x)
