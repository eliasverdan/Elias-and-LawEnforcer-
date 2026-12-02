"""Referee's own code, written from section 1 of PROOF_trM4_maximum.md only."""
import numpy as np

def su_generators(n):
    gens = []
    for a in range(n):
        for b in range(a + 1, n):
            S = np.zeros((n, n), complex); S[a, b] = S[b, a] = 0.5; gens.append(S)
            S = np.zeros((n, n), complex); S[a, b] = -0.5j; S[b, a] = 0.5j; gens.append(S)
    for k in range(1, n):
        D = np.zeros((n, n), complex)
        for j in range(k):
            D[j, j] = 1
        D[k, k] = -k
        D /= np.sqrt(2 * k * (k + 1)); gens.append(D)
    return gens

T4 = su_generators(4)
EPS = np.zeros((3, 3, 3))
for (i, j, k), s in {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1, (0, 2, 1): -1, (2, 1, 0): -1, (1, 0, 2): -1}.items():
    EPS[i, j, k] = s

def ip(H, K):
    return np.sum(np.conj(H) * K)

def deltas_W(H):
    """H shape (3,4,4). returns list of 18 variations (15 SU(4), 3 SU(2))."""
    out = []
    for T in T4:
        out.append(np.array([T @ A + A @ T.T for A in H]))
    for j in range(3):
        out.append(np.array([-1j * sum(EPS[j, i, k] * H[k] for k in range(3)) for i in range(3)]))
    return out

def F_brute(H, x, y):
    d = deltas_W(H)
    g = np.array([np.sqrt(x)] * 15 + [np.sqrt(y)] * 3)
    F = 0.0
    for a in range(18):
        for b in range(18):
            F += (g[a] * g[b] * ip(d[a], d[b]).real) ** 2
    return F

def invariants(H):
    """u2..u5 for H shape (k,m,n) (general)."""
    k = H.shape[0]
    G = np.array([[np.trace(H[i].conj().T @ H[j]) for j in range(k)] for i in range(k)])
    rho = sum(A @ A.conj().T for A in H)
    u2 = np.sum(np.abs(G) ** 2)
    u3 = np.sum(G ** 2)
    u4 = np.trace(rho @ rho).real
    u5 = sum(np.trace((H[i].conj().T @ H[j]) @ (H[i].conj().T @ H[j])) for i in range(k) for j in range(k))
    return u2, u3.real, u4, u5.real, abs(u3.imag) + abs(u5.imag)

def F_closed(H, x, y):
    u2, u3, u4, u5, _ = invariants(H)
    return x * x * (0.75 + u2 + 2 * u4) + y * y * (1 + 0.5 * u2 + 0.5 * u3) + 2 * x * y * (2 * u4 - 2 * u5 - 0.5 * u2 + 0.5 * u3)

def F_SM(x, t):
    return x * x * (15 / 4 + 3 * t + 1.5 * t * t)

def rand_H(rng):
    H = rng.normal(size=(3, 4, 4)) + 1j * rng.normal(size=(3, 4, 4))
    H = H + H.transpose(0, 2, 1)
    return H / np.sqrt(ip(H, H).real)

def sym_basis(n):
    B = []
    for a in range(n):
        E = np.zeros((n, n), complex); E[a, a] = 1; B.append(E)
    for a in range(n):
        for b in range(a + 1, n):
            E = np.zeros((n, n), complex); E[a, b] = E[b, a] = 1 / np.sqrt(2); B.append(E)
    return B

class Model:
    """Linear model: h in C^N, generators D_A (N x N), couplings g_A. F = sum (gA gB Re<DA h, DB h>)^2."""
    def __init__(self, D, nx, ny):
        self.D = np.array(D); self.nx = nx; self.ny = ny; self.N = self.D.shape[1]
    def set(self, x, y):
        self.g = np.array([np.sqrt(x)] * self.nx + [np.sqrt(y)] * self.ny)
    def F(self, h):
        V = self.g[:, None] * (self.D @ h)
        M = (V.conj() @ V.T).real
        return np.sum(M * M)
    def Fg(self, h):
        V = self.g[:, None] * (self.D @ h)
        M = (V.conj() @ V.T).real
        Wv = M @ V
        G = 4 * np.einsum('a,aij,ai->j', self.g, self.D.conj(), Wv)
        return np.sum(M * M), G
    def neg_sphere(self, r):
        """objective for minimiser: -F(h/|h|), real vector r of length 2N."""
        N = self.N
        h = r[:N] + 1j * r[N:]
        nr = np.linalg.norm(r)
        hh = h / nr
        F, G = self.Fg(hh)
        gr = np.concatenate([G.real, G.imag])
        rh = r / nr
        gr = (gr - (gr @ rh) * rh) / nr
        return -F, -gr

def model_W():
    B = sym_basis(4)  # 10
    N = 30
    def vec(H):
        return np.array([ip(B[m], H[i]) for i in range(3) for m in range(10)])
    def unvec(h):
        return np.array([sum(h[10 * i + m] * B[m] for m in range(10)) for i in range(3)])
    D = [np.zeros((N, N), complex) for _ in range(18)]
    for col in range(N):
        e = np.zeros(N, complex); e[col] = 1
        d = deltas_W(unvec(e))
        for a in range(18):
            D[a][:, col] = vec(d[a])
    return Model(D, 15, 3), vec, unvec

SIG = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]], complex), np.array([[1, 0], [0, -1]], complex)]

def model_S8():
    """Sym^2(C^8), C^8 = C^4 (x) C^2, H -> X H + H X^T."""
    B = sym_basis(8)  # 36
    N = 36
    X = [np.kron(T, np.eye(2)) for T in T4] + [np.kron(np.eye(4), s / 2) for s in SIG]
    def vec(H):
        return np.array([ip(B[m], H) for m in range(N)])
    def unvec(h):
        return sum(h[m] * B[m] for m in range(N))
    D = [np.zeros((N, N), complex) for _ in range(18)]
    for col in range(N):
        for a in range(18):
            D[a][:, col] = vec(X[a] @ B[col] + B[col] @ X[a].T)
    return Model(D, 15, 3), vec, unvec

def embed_W_in_S8(H):
    eps = np.array([[0, 1], [-1, 0]], complex)
    s = [SIG[i] @ eps / np.sqrt(2) for i in range(3)]
    return sum(np.kron(H[i], s[i]) for i in range(3))

def sm_point():
    e = np.zeros(4, complex); e[0] = 1
    c = np.array([1, 1j, 0]) / np.sqrt(2)
    return np.array([c[i] * np.outer(e, e) for i in range(3)])
