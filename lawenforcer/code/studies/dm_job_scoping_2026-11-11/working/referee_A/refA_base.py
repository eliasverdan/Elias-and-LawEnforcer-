# Referee A (DMJ scoping), own construction from scratch, 11 Nov 2026.
# Conventions: C^8 = C^4 (colour, index 3 = lepton) (x) C^2 (weak slot, 0 = up T3R=+1/2, 1 = down).
# su(4) generators T_a with tr(T_a T_b) = delta/2; su(2)_R generators R_i = sigma_i/2.
# H in Sym^2(C^8) acts as H -> W H W^T; G = H H^dagger.
import numpy as np
import itertools

def su_n_generators(n):
    """Generalised Gell-Mann matrices / 2: Hermitian, traceless, tr(T_a T_b) = delta_ab/2."""
    gens = []
    for i in range(n):
        for j in range(i + 1, n):
            m = np.zeros((n, n), complex); m[i, j] = m[j, i] = 0.5; gens.append(m)
            m = np.zeros((n, n), complex); m[i, j] = -0.5j; m[j, i] = 0.5j; gens.append(m)
    for k in range(1, n):
        m = np.zeros((n, n), complex)
        for l in range(k):
            m[l, l] = 1.0
        m[k, k] = -k
        m *= 1.0 / np.sqrt(2 * k * (k + 1))
        gens.append(m)
    return gens

T4 = su_n_generators(4)          # 15
R2 = su_n_generators(2)          # 3 (= sigma/2 up to ordering)
I4 = np.eye(4); I2 = np.eye(2); I8 = np.eye(8)
BL = np.diag([1/3, 1/3, 1/3, -1.0]).astype(complex)   # B-L on the 4 (lepton = index 3)
T3R = np.diag([0.5, -0.5]).astype(complex)

def check_gens():
    for G, n in ((T4, 4), (R2, 2)):
        M = np.array([[np.trace(a @ b) for b in G] for a in G])
        assert np.allclose(M, 0.5 * np.eye(len(G))), "normalisation"
        for a in G:
            assert np.allclose(a, a.conj().T) and abs(np.trace(a)) < 1e-14
check_gens()

# ---------- symmetric-power representations ----------
def sym_basis(n):
    """Orthonormal (Frobenius) basis of complex symmetric n x n matrices (real basis matrices)."""
    B = []
    labels = []
    for i in range(n):
        m = np.zeros((n, n)); m[i, i] = 1.0; B.append(m); labels.append((i, i))
    for i in range(n):
        for j in range(i + 1, n):
            m = np.zeros((n, n)); m[i, j] = m[j, i] = 1 / np.sqrt(2); B.append(m); labels.append((i, j))
    return B, labels

def sym2_rep(X, basis):
    """Matrix of A -> X A + A X^T on the symmetric-matrix basis."""
    d = len(basis)
    R = np.zeros((d, d), complex)
    for n, e in enumerate(basis):
        img = X @ e + e @ X.T
        for m, f in enumerate(basis):
            R[m, n] = np.sum(f.conj() * img)
    return R

B10, L10 = sym_basis(4)   # Sym^2(C^4) = 10
B3, L3 = sym_basis(2)     # Sym^2(C^2) = 3 of SU(2)_R
rho10 = [sym2_rep(t, B10) for t in T4]
rho3 = [sym2_rep(r, B3) for r in R2]
I10 = np.eye(10); I3 = np.eye(3)

# weights of the 10 x 3 basis states
bl4 = np.array([1/3, 1/3, 1/3, -1.0]); t2 = np.array([0.5, -0.5])
w10_bl = np.array([bl4[i] + bl4[j] for (i, j) in L10])
w10_col = [(i, j) for (i, j) in L10]
w3_t = np.array([t2[i] + t2[j] for (i, j) in L3])

def kron(*ms):
    out = np.array([[1.0 + 0j]])
    for m in ms:
        out = np.kron(out, m)
    return out

# operators on S = (10,1,3), ordering kron(10, 3)
RA = [kron(r, I3) for r in rho10]                    # rho(T_a)
RB = [kron(I10, r) for r in rho3]                    # rho(R_i)
RAB = [[kron(ra, rb) for rb in rho3] for ra in rho10]  # rho(T_a) rho(R_i)

# channel generators on C^8
XA = [kron(t, I2) for t in T4]
XB = [kron(I4, r) for r in R2]
XAB = [[kron(t, r) for r in R2] for t in T4]

def G_of(H):
    return H @ H.conj().T

def channel_coeffs(G):
    gA = np.array([np.trace(G @ x).real for x in XA])
    gB = np.array([np.trace(G @ x).real for x in XB])
    gAB = np.array([[np.trace(G @ x).real for x in row] for row in XAB])
    return np.trace(G).real, gA, gB, gAB

def M_of(G, lam):
    """Portal mass matrix (30x30) on the inert decuplet: lam = (l0, lA, lB, lAB)."""
    l0, lA, lB, lAB = lam
    tg, gA, gB, gAB = channel_coeffs(G)
    M = l0 * tg * np.eye(30, dtype=complex)
    if lA != 0:
        M = M + lA * sum(g * r for g, r in zip(gA, RA))
    if lB != 0:
        M = M + lB * sum(g * r for g, r in zip(gB, RB))
    if lAB != 0:
        M = M + lAB * sum(gAB[a, i] * RAB[a][i] for a in range(15) for i in range(3))
    return M

def hs_norms(G):
    """Hilbert-Schmidt channel norms of G: (1,1), (15,1), (1,3), (15,3)."""
    n = 8
    tg = np.trace(G)
    GA = np.trace(G.reshape(4, 2, 4, 2), axis1=1, axis2=3)   # colour marginal (4x4)
    GB = np.trace(G.reshape(4, 2, 4, 2), axis1=0, axis2=2)   # weak marginal (2x2)
    G11 = tg / 8 * I8
    G151 = kron(GA - tg / 4 * I4, I2) / 2
    G13 = kron(I4, GB - tg / 2 * I2) / 4
    G153 = G - G11 - G151 - G13
    nrm = lambda X: np.sum(np.abs(X) ** 2).real
    return nrm(G11), nrm(G151), nrm(G13), nrm(G153)

def rand_sym(rng, n=8):
    A = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    return (A + A.T) / 2

# ---------- test configurations (unit trace of G) ----------
def e_vec(i, a):
    v = np.zeros(8, complex); v[2 * i + a] = 1.0; return v

def cfg_D5():
    z = e_vec(3, 0); return np.outer(z, z)
def cfg_E():
    z = (e_vec(3, 0) + e_vec(0, 1)) / np.sqrt(2); return np.outer(z, z)
def cfg_S8():
    return np.eye(8, dtype=complex) / np.sqrt(8)
def cfg_Sinv():
    c = np.zeros(4); c[3] = 1
    return kron(np.outer(c, c), I2 / np.sqrt(2))
def cfg_rank2colour():
    c = np.zeros(4); c[3] = 1; cp = np.zeros(4); cp[0] = 1; u = np.array([1.0, 0.0])
    return kron(np.outer(c, c) + np.outer(cp, cp), np.outer(u, u)) / np.sqrt(2)

CONFIGS = {"D5": cfg_D5, "E": cfg_E, "S8": cfg_S8, "Sinv": cfg_Sinv, "rank2col": cfg_rank2colour}
