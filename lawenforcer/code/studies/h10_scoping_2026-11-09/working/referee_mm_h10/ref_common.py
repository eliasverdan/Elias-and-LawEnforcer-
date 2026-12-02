"""Referee helpers (9 Nov 2026), written independently of h10_checks.py and norm_signs.py.

Construction choices that differ from the notes' scripts on purpose:
- Euclidean Cl(10) generators by a reversed Jordan-Wigner chain (Pauli X/Y at slot k, Z on the slots AFTER it),
  then conjugated by a fixed random unitary, so that nothing depends on a convenient basis;
- the four timelike (V4) directions are the scattered set {0, 3, 5, 8}; V6 is the rest;
- Lie closure by batched commutators with pivoted-QR rank revelation (absolute tolerance on unit-norm candidates).
"""
import itertools
import numpy as np
import scipy.linalg as sla

PX = np.array([[0, 1], [1, 0]], complex)
PY = np.array([[0, -1j], [1j, 0]], complex)
PZ = np.array([[1, 0], [0, -1]], complex)
P1 = np.eye(2, dtype=complex)

V4 = [0, 3, 5, 8]
V6 = [a for a in range(10) if a not in V4]
ETA = np.array([-1.0 if a in V4 else 1.0 for a in range(10)])


def kron_all(ms):
    out = np.array([[1.0 + 0j]])
    for m in ms:
        out = np.kron(out, m)
    return out


def euclid_gammas(seed=4127):
    E = []
    for k in range(5):
        for P in (PX, PY):
            E.append(kron_all([P1] * k + [P] + [PZ] * (4 - k)))
    rng = np.random.default_rng(seed)
    Z = rng.normal(size=(32, 32)) + 1j * rng.normal(size=(32, 32))
    U, _ = np.linalg.qr(Z)
    E = [U @ e @ U.conj().T for e in E]
    for a in range(10):
        for b in range(10):
            assert np.allclose(E[a] @ E[b] + E[b] @ E[a], 2.0 * (a == b) * np.eye(32))
    return E


class Clifford64:
    """Cl(6,4) on C^32 with V4 = {0,3,5,8}; Weyl 16; Krein form A; PS generators on the 16."""

    def __init__(self):
        self.E = euclid_gammas()
        self.G = [self.E[a] if ETA[a] > 0 else 1j * self.E[a] for a in range(10)]  # G_a^2 = eta_a
        for a in range(10):
            assert np.allclose(self.G[a] @ self.G[a], ETA[a] * np.eye(32))
        Om = np.linalg.multi_dot(self.E)  # E_0 ... E_9, squares to -1
        self.G11 = 1j * Om
        assert np.allclose(self.G11, self.G11.conj().T) and np.allclose(self.G11 @ self.G11, np.eye(32))
        w, U = np.linalg.eigh(self.G11)
        self.W = U[:, w > 0]          # Weyl 16 (G11 = +1)
        self.Wbar = U[:, w < 0]
        self.A32 = np.linalg.multi_dot([self.E[a] for a in V4])
        self.A = self.r16(self.A32)   # Krein form on the 16
        assert np.allclose(self.A, self.A.conj().T) and np.allclose(self.A @ self.A, np.eye(16))
        self.L32 = {(a, b): 0.5 * self.G[a] @ self.G[b] for a, b in itertools.combinations(range(10), 2)}
        self.L = {k: self.r16(v) for k, v in self.L32.items()}
        wa, Ua = np.linalg.eigh(self.A)
        self.Wp = Ua[:, wa > 0]       # A = +1 half (16-basis coordinates)
        self.Wm = Ua[:, wa < 0]       # A = -1 half
        self.Pp = self.Wp @ self.Wp.conj().T
        self.Pm = self.Wm @ self.Wm.conj().T

    def r16(self, M):
        return self.W.conj().T @ M @ self.W

    def prod(self, idx):
        M = np.eye(32, dtype=complex)
        for a in idx:
            M = M @ self.G[a]
        return M

    def level0(self):
        return [self.L[k] for k in sorted(self.L)]

    def ps_generators(self):
        su4 = [self.L[(a, b)] for a, b in itertools.combinations(V6, 2)]
        so4 = [self.L[(a, b)] for a, b in itertools.combinations(V4, 2)]
        tp = [g @ self.Pp for g in so4]   # acts on the A = +1 half only
        tm = [g @ self.Pm for g in so4]   # acts on the A = -1 half only
        for g in so4:
            assert np.allclose(g @ self.A, self.A @ g)
        return su4, tp, tm


def m4(idx):
    return sum(1 for a in idx if a in V4)


# ------------------------------------------------------------------ real spans and Lie closure of 16x16 matrices
def to_vec(Ms):
    Ms = np.asarray(Ms)
    n = Ms.shape[0]
    return np.concatenate([Ms.real.reshape(n, -1), Ms.imag.reshape(n, -1)], axis=1)


def to_mat(V, s=16):
    d = s * s
    return (V[:, :d] + 1j * V[:, d:]).reshape(-1, s, s)


class RealSpan:
    def __init__(self, dim):
        self.Q = np.zeros((0, dim))

    def add(self, V, tol=1e-8):
        V = np.asarray(V, float)
        if V.shape[0] == 0:
            return V[:0]
        nr = np.linalg.norm(V, axis=1)
        V = V[nr > 1e-12] / nr[nr > 1e-12, None]
        for _ in range(2):
            if self.Q.shape[0]:
                V = V - (V @ self.Q.T) @ self.Q
        V = V[np.linalg.norm(V, axis=1) > tol]
        if V.shape[0] == 0:
            return V
        Qr, Rr, _ = sla.qr(V.T, mode='economic', pivoting=True)
        r = int((np.abs(np.diag(Rr)) > tol).sum())
        new = Qr[:, :r].T
        if self.Q.shape[0]:
            new = new - (new @ self.Q.T) @ self.Q
            q2, _ = np.linalg.qr(new.T)
            new = q2.T
        self.Q = np.vstack([self.Q, new])
        return new

    def dim(self):
        return self.Q.shape[0]

    def residual(self, V):
        V = np.asarray(V, float)
        nr = np.linalg.norm(V, axis=1)
        R = V - (V @ self.Q.T) @ self.Q
        return np.linalg.norm(R, axis=1) / np.where(nr > 0, nr, 1.0)


def lie_closure(gens, maxdim=520, tol=1e-8, chunk=12):
    S = RealSpan(2 * gens[0].size)
    new = S.add(to_vec(gens), tol)
    while new.shape[0] and S.dim() < maxdim:
        Nm, Bm = to_mat(new), to_mat(S.Q)
        added = []
        for i in range(0, Nm.shape[0], chunk):
            Nc = Nm[i:i + chunk]
            C = np.einsum('aij,bjk->abik', Nc, Bm) - np.einsum('bij,ajk->abik', Bm, Nc)
            added.append(S.add(to_vec(C.reshape(-1, 16, 16)), tol))
            if S.dim() >= maxdim:
                break
        new = np.vstack(added) if added else np.zeros((0, S.Q.shape[1]))
    return S


def span_intersection_dim(SA, VB, tol=1e-8):
    """dim(span SA  cap  span VB), SA a RealSpan, VB rows spanning B (any)."""
    SB = RealSpan(SA.Q.shape[1])
    SB.add(VB, tol)
    SU = RealSpan(SA.Q.shape[1])
    SU.add(SA.Q, tol)
    SU.add(SB.Q, tol)
    return SA.dim() + SB.dim() - SU.dim()


def su_on_half(Wh):
    """63 anti-Hermitian traceless generators of su(8) acting on the half spanned by the columns of Wh (16 x 8)."""
    out = []
    n = Wh.shape[1]
    for i in range(n):
        for j in range(i + 1, n):
            e = np.zeros((n, n), complex)
            e[i, j], e[j, i] = 1, -1
            out.append(Wh @ e @ Wh.conj().T)
            e = np.zeros((n, n), complex)
            e[i, j], e[j, i] = 1j, 1j
            out.append(Wh @ e @ Wh.conj().T)
    for i in range(n - 1):
        e = np.zeros((n, n), complex)
        e[i, i], e[i + 1, i + 1] = 1j, -1j
        out.append(Wh @ e @ Wh.conj().T)
    return out


def invariant_hermitian_forms(gens):
    """Real dimension of {B Hermitian : X^dag B + B X = 0 for all X in gens}, and a basis."""
    basis = []
    n = 16
    for i in range(n):
        e = np.zeros((n, n), complex)
        e[i, i] = 1
        basis.append(e)
        for j in range(i + 1, n):
            e = np.zeros((n, n), complex)
            e[i, j] = e[j, i] = 1
            basis.append(e)
            e = np.zeros((n, n), complex)
            e[i, j], e[j, i] = 1j, -1j
            basis.append(e)
    cols = []
    for Bk in basis:
        cols.append(np.concatenate([to_vec([X.conj().T @ Bk + Bk @ X])[0] for X in gens]))
    Mx = np.array(cols).T                      # (len(gens)*512) x 256, tall
    u, s, vt = np.linalg.svd(Mx, full_matrices=False)   # vt is 256 x 256 (complete, since the matrix is tall)
    null = vt[np.sum(s > 1e-9):]
    return null.shape[0], [sum(c * Bk for c, Bk in zip(v, basis)) for v in null]


def signature(H, tol=1e-9):
    w = np.linalg.eigvalsh((H + H.conj().T) / 2)
    return int((w > tol).sum()), int((w < -tol).sum()), int((abs(w) <= tol).sum())
