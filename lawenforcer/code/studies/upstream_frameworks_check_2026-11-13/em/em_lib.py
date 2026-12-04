"""Test EM library (13 Nov 2026). Complex (10,1,3) of SU(4) x SU(2)_L x SU(2)_R inside Sym^2(C^8), C^8 = C^4 (x) C^2,
index p = 2I + a (convention of vacuum_bit_loop_2026-10/working/o13_tilt_check.py and of
classicality_screen_2026-10-30/working/kirwan_check.py; gm() below is copied from the latter, not imported).
Everything here is new code in the em folder; no existing file is edited or imported.
"""
import numpy as np

D = 30
NAMES = ['(35,5)', '(35,1)', "(20',5)", "(20',1)", '(45,3)']        # irreps of Sym^2 of the (10,3), dims below
SYM_DIMS = [175, 35, 100, 20, 135]
ASYM_NAMES = ['(35,3)', "(20',3)", '(45,5)', '(45,1)']
ASYM_DIMS = [105, 60, 225, 45]
COS_GRID = [0.0, 0.3, -0.3, 0.6, -0.6, 0.9, -0.9]
G_POINTS = {'P1': (1.0, 1.0), 'P2': (0.568090, 0.540755)}            # (g4, gR); gL does not act on the (10,1,3)


def gm(n):                                                            # copied from kirwan_check.py l.10-18
    out = []
    for i in range(n):
        for j in range(i + 1, n):
            M = np.zeros((n, n), complex); M[i, j] = M[j, i] = .5; out.append(M)
            M = np.zeros((n, n), complex); M[i, j] = -.5j; M[j, i] = .5j; out.append(M)
    for k in range(1, n):
        d = np.zeros(n); d[:k] = 1; d[k] = -k; out.append(np.diag(d) / np.sqrt(2 * k * (k + 1)))
    return out


I4, I2 = np.eye(4), np.eye(2)
X4 = [np.kron(t, I2) for t in gm(4)]
X2 = [np.kron(I4, t) for t in gm(2)]


def decuplet_basis():
    """Frobenius-orthonormal basis B[i] (8x8 symmetric) of Sym^2(C^4) (x) Sym^2(C^2)."""
    B = []
    for I in range(4):
        for J in range(I, 4):
            C = np.zeros((4, 4)); C[I, J] = C[J, I] = 1.0; C /= np.linalg.norm(C)
            for a in range(2):
                for b in range(a, 2):
                    S = np.zeros((2, 2)); S[a, b] = S[b, a] = 1.0; S /= np.linalg.norm(S)
                    B.append(np.einsum('ij,ab->iajb', C, S).reshape(8, 8))
    return np.array(B, dtype=complex)


B = decuplet_basis()


def to_H(z):
    return np.einsum('i,ipq->pq', z, B)


def to_z(H):
    return np.einsum('ipq,pq->i', B.conj(), H)


def rep(X):
    """30x30 matrix of H -> X H + H X^T in the basis B."""
    XB = np.einsum('pr,irq->ipq', X, B) + np.einsum('ipr,qr->ipq', B, X)
    return np.einsum('kpq,ipq->ki', B.conj(), XB)


T4 = np.array([rep(X) for X in X4])
T2 = np.array([rep(X) for X in X2])


def pieces(G):                                                        # as o13_tilt_check.py l.45-56
    G4 = G.reshape(4, 2, 4, 2)
    t = np.trace(G).real
    A = np.einsum('iaja->ij', G4)
    Bm = np.einsum('iaib->ab', G4)
    A0 = A - t / 4 * np.eye(4)
    B0 = Bm - t / 2 * np.eye(2)
    G11 = t / 8 * np.eye(8)
    G151 = np.kron(A0, np.eye(2)) / 2
    G13 = np.kron(np.eye(4), B0) / 4
    G153 = G - G11 - G151 - G13
    return G11, G151, G13, G153


def n2(X):
    return float(np.real(np.vdot(X, X)))


def gfun(z):
    """(t^2, |G_(15,1)|^2, |G_(1,3)|^2, |G_(15,3)|^2, q) for H = sum z_i B_i, G = H H^dagger."""
    H = to_H(z)
    G = H @ H.conj().T
    _, G151, G13, G153 = pieces(G)
    t = np.trace(G).real
    return np.array([t * t, n2(G151), n2(G13), n2(G153), np.trace(G @ G).real])


def two_particle_projectors():
    """Projectors on the PS irreps of C^30 (x) C^30, split by exchange symmetry; identified by (swap, dim)."""
    E = np.eye(D)
    def cas(Ts):
        C = np.zeros((D * D, D * D), complex)
        for T in Ts:
            L = np.kron(T, E) + np.kron(E, T)
            C += L @ L
        return C
    C4, C2 = cas(T4), cas(T2)
    SW = np.zeros((D * D, D * D))
    for i in range(D):
        for j in range(D):
            SW[i * D + j, j * D + i] = 1.0
    K = C4 + np.pi * C2 + 100.0 * SW
    w, U = np.linalg.eigh((K + K.conj().T) / 2)
    groups = []
    start = 0
    for n in range(1, len(w) + 1):
        if n == len(w) or w[n] - w[n - 1] > 1e-6:
            groups.append((start, n)); start = n
    out = {}
    for (a, b) in groups:
        V = U[:, a:b]
        P = V @ V.conj().T
        sw = np.real(np.trace(P @ SW)) / (b - a)
        c4 = np.real(np.trace(P @ C4)) / (b - a)
        c2 = np.real(np.trace(P @ C2)) / (b - a)
        out[(int(round(sw)), b - a)] = (P, c4, c2)
    sym = [out[(1, d)] for d in SYM_DIMS]
    asym = [out[(-1, d)] for d in ASYM_DIMS]
    return sym, asym, SW


def haar_states(rng, n, d=D):
    x = rng.normal(size=(n, d)) + 1j * rng.normal(size=(n, d))
    return x / np.linalg.norm(x, axis=1, keepdims=True)


def e2_form(M, N, d=D):
    """Exact Haar average over product states of the leading-order linear entropy of (1 + i eps M)|psi1 psi2>,
    per eps^2, as a Hermitian form: E2(M) = e2_form(M, M). Includes the factor d/(d-1). M, N are (d,d,d,d) [k,l,i,j]."""
    M4 = M.reshape(d, d, d, d); N4 = N.reshape(d, d, d, d)
    ip = np.vdot(M4, N4)
    t1 = np.vdot(np.einsum('klkj->lj', M4), np.einsum('klkj->lj', N4))
    t2 = np.vdot(np.einsum('klil->ki', M4), np.einsum('klil->ki', N4))
    tr = np.conj(np.einsum('klkl->', M4)) * np.einsum('klkl->', N4)
    return 2.0 * d / (d - 1) * (d * d * ip - d * (t1 + t2) + tr) / (d * d * (d + 1) ** 2)


def lin_entropy_batch(A, d=None):
    """Normalised linear entropy (d/(d-1)) (1 - tr rho^2) of the normalised states A[s] (d x d coefficient matrices)."""
    d = d or A.shape[-1]
    AhA = np.einsum('ski,skj->sij', A.conj(), A)
    N2 = np.einsum('sii->s', AhA).real
    N4 = np.einsum('sij,sij->s', AhA.conj(), AhA).real
    return d / (d - 1.0) * (1.0 - N4 / N2 ** 2)


def e2_mc_batch(A, p1, p2, d=None):
    """Per-sample 2 (d/(d-1)) ||Q1 (x) Q2 M psi||^2 from A[s] = M psi_s (d x d), for cross-checking e2_form."""
    d = d or A.shape[-1]
    a1 = np.einsum('sk,skl->sl', p1.conj(), A)
    a2 = np.einsum('skl,sl->sk', A, p2.conj())
    a12 = np.einsum('sk,sk->s', p1.conj(), a2)
    R = A - p1[:, :, None] * a1[:, None, :] - a2[:, :, None] * p2[:, None, :] \
        + a12[:, None, None] * p1[:, :, None] * p2[:, None, :]
    return 2.0 * d / (d - 1.0) * np.einsum('skl,skl->s', R.conj(), R).real


class E1Engine:
    """Monte Carlo E1 with common random numbers. ops: list of (d^2 x d^2) operators; M = sum_m x_m ops[m]."""
    def __init__(self, ops, seed, n, d=D):
        rng = np.random.default_rng(seed)
        self.d = d
        self.p1 = haar_states(rng, n, d); self.p2 = haar_states(rng, n, d)
        psi = np.einsum('si,sj->sij', self.p1, self.p2).reshape(n, d * d)
        self.W = np.stack([(psi @ O.T).reshape(n, d, d) for O in ops], axis=1)      # (n, m, d, d)
        self.n = n

    def per_sample(self, x):
        A = np.einsum('m,smkl->skl', x, self.W)
        return lin_entropy_batch(A, self.d)

    def val_grad(self, x):
        d = self.d
        A = np.einsum('m,smkl->skl', x, self.W)
        AhA = np.einsum('ski,skj->sij', A.conj(), A)
        N2 = np.einsum('sii->s', AhA).real
        N4 = np.einsum('sij,sij->s', AhA.conj(), AhA).real
        C = np.einsum('ski,sij->skj', A, AhA)
        dN4 = 4.0 * np.einsum('skl,smkl->sm', C.conj(), self.W).real
        dN2 = 2.0 * np.einsum('skl,smkl->sm', A.conj(), self.W).real
        f = d / (d - 1.0) * (1.0 - N4 / N2 ** 2)
        g = -d / (d - 1.0) * (dN4 / (N2 ** 2)[:, None] - 2.0 * (N4 / N2 ** 3)[:, None] * dN2)
        return f.mean(), g.mean(axis=0)


def a_t(c):
    return (3.0 + c) / (1.0 - c)


def b_u(c):
    return (3.0 - c) / (1.0 + c)


def xvec(channel, c, g4, gR, lam):
    """Coefficients of [Tt4, Ts4|Tu4, TtR, TsR|TuR, contact_1..5]; lam in the pp basis, V4 = sum lam_R J_R."""
    if channel == 'C1':
        gpart = [g4 ** 2 * a_t(c), -g4 ** 2 * c, gR ** 2 * a_t(c), -gR ** 2 * c]
    else:
        gpart = [-g4 ** 2 * a_t(c), -g4 ** 2 * b_u(c), -gR ** 2 * a_t(c), -gR ** 2 * b_u(c)]
    return np.concatenate([gpart, -4.0 * np.asarray(lam, float)])


def build_ops(sym):
    """Operator lists (900x900, row (k,l), column (i,j)) for C1 and C2."""
    d = D
    P4s = [P.reshape(d, d, d, d) for (P, _, _) in sym]
    def tt(Ts, spec):
        return np.einsum(spec, Ts, Ts).reshape(d * d, d * d)
    ops1 = [tt(T4, 'aki,ajl->klij'), tt(T4, 'aji,akl->klij'), tt(T2, 'aki,ajl->klij'), tt(T2, 'aji,akl->klij')]
    ops1 += [P.transpose(1, 3, 2, 0).reshape(d * d, d * d) for P in P4s]          # M[k,l,i,j] = Y[j,k;i,l]
    ops2 = [tt(T4, 'aki,alj->klij'), tt(T4, 'ali,akj->klij'), tt(T2, 'aki,alj->klij'), tt(T2, 'ali,akj->klij')]
    ops2 += [P.reshape(d * d, d * d) for P in P4s]
    return {'C1': ops1, 'C2': ops2}


def jvec(z, sym):
    u = np.kron(z, z)
    return np.array([np.real(np.vdot(u, P @ u)) for (P, _, _) in sym])


V5 = np.kron(np.eye(4)[3], np.eye(2)[0])                                # e_nu = e_4 (x) e_up (TARGET.md l.26)
VE = (np.kron(np.eye(4)[0], np.eye(2)[0]) + np.kron(np.eye(4)[1], np.eye(2)[1])) / np.sqrt(2)
Z_D5 = to_z(np.outer(V5, V5))
_zE = to_z(np.outer(VE, VE))                                            # decuplet part of E (E itself has a sextet part)
E_DECUPLET_WEIGHT = float(np.real(np.vdot(_zE, _zE)))
Z_EHAT = _zE / np.linalg.norm(_zE)
Z_SINV = to_z(np.kron(np.outer(np.eye(4)[0], np.eye(4)[0]), np.eye(2))) # c c^T (x) 1: the "S-invertible decuplet"
Z_SINV = Z_SINV / np.linalg.norm(Z_SINV)
