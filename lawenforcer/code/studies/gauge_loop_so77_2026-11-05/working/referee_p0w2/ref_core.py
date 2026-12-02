"""Referee's own core: carrier C^8 = C^4 (x) C^2 (kron ordering colour (x) SU(2)_R), Sym^2(C^8) = W10 + W6.
Generators: a RANDOMLY ROTATED orthonormal basis of su(4) and su(2) (tr T_a T_b = delta/2), to make sure nothing
depends on a particular Gell-Mann basis.  delta_A H = g_A (T_A H + H T_A^T);  M2_AB = 2 Re <delta_A H, delta_B H>.
"""
import os
os.environ.setdefault('OMP_NUM_THREADS', '1')
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('MKL_NUM_THREADS', '1')
import numpy as np

rng0 = np.random.default_rng(777)

def hermitian_basis(n):
    """Orthonormal basis (tr T_a T_b = delta_ab/2) of traceless Hermitian n x n, built from E_jk, then randomly rotated."""
    B = []
    for j in range(n):
        for k in range(j + 1, n):
            m = np.zeros((n, n), complex); m[j, k] = m[k, j] = 1; B.append(m)
            m = np.zeros((n, n), complex); m[j, k] = 1j; m[k, j] = -1j; B.append(m)
    # diagonal: orthonormalise traceless diagonals by QR
    D = []
    for l in range(n - 1):
        d = np.zeros(n); d[l] = 1; d[l + 1] = -1; D.append(d)
    D = np.array(D).T
    Q, _ = np.linalg.qr(D)
    for l in range(n - 1):
        B.append(np.diag(Q[:, l]).astype(complex))
    B = np.array(B)
    # normalise to tr = 1/2
    B = np.array([b / np.sqrt(2 * np.trace(b @ b).real) for b in B])
    d = len(B)
    O, _ = np.linalg.qr(rng0.normal(size=(d, d)))
    B = np.einsum('ab,bij->aij', O, B)
    G = np.einsum('aij,bji->ab', B, B)
    assert np.allclose(G, 0.5 * np.eye(d))
    return B

T4 = hermitian_basis(4)   # 15
T2 = hermitian_basis(2)   # 3
I2 = np.eye(2); I4 = np.eye(4)
GEN = np.concatenate([np.array([np.kron(t, I2) for t in T4]), np.array([np.kron(I4, t) for t in T2])])
FAC = np.array([0] * 15 + [1] * 3)

def struct_consts(B):
    """f_abc with [T_a, T_b] = i f_abc T_c (tr T T = 1/2)."""
    d = len(B)
    f = np.zeros((d, d, d))
    for a in range(d):
        for b in range(d):
            C = B[a] @ B[b] - B[b] @ B[a]
            for c in range(d):
                f[a, b, c] = (2 * np.trace(C @ B[c]) / 1j).real
    return f

def dH(H, g4=1.0, gR=1.0):
    g = np.where(FAC == 0, g4, gR)
    return np.array([g[A] * (GEN[A] @ H + H @ GEN[A].T) for A in range(18)])

def M2(H, g4=1.0, gR=1.0):
    D = dH(H, g4, gR).reshape(18, -1)
    return 2 * np.real(D.conj() @ D.T)

def traces(H, g4=1.0, gR=1.0):
    M = M2(H, g4, gR)
    return np.trace(M), np.trace(M @ M)

def sym_basis_mats(n):
    out = []
    for i in range(n):
        for j in range(i, n):
            m = np.zeros((n, n), complex)
            if i == j: m[i, i] = 1
            else: m[i, j] = m[j, i] = 1 / np.sqrt(2)
            out.append(m)
    return np.array(out)

def asym_basis_mats(n):
    out = []
    for i in range(n):
        for j in range(i + 1, n):
            m = np.zeros((n, n), complex); m[i, j] = 1 / np.sqrt(2); m[j, i] = -1 / np.sqrt(2); out.append(m)
    return np.array(out)

S4 = sym_basis_mats(4); S2 = sym_basis_mats(2); A4 = asym_basis_mats(4); A2 = asym_basis_mats(2)
# W10 basis: kron(A,s); W6 basis: kron(B, eps)
B10 = np.array([np.kron(a, s) for a in S4 for s in S2])      # 30
B6 = np.array([np.kron(b, e) for b in A4 for e in A2])        # 6
for Bs in (B10, B6):
    F = Bs.reshape(len(Bs), -1)
    assert np.allclose(F.conj() @ F.T, np.eye(len(Bs)))
assert np.allclose(B10.reshape(30, -1).conj() @ B6.reshape(6, -1).T, 0)

def coords(H, basis):
    return basis.reshape(len(basis), -1).conj() @ H.reshape(-1)

def rho(basis):
    """rho_A on span(basis): (rho_A)_{kl} = <B_k, T_A.B_l>  (Hermitian)."""
    N = len(basis); F = basis.reshape(N, -1)
    R = np.zeros((18, N, N), complex)
    for A in range(18):
        img = np.array([(GEN[A] @ b + b @ GEN[A].T).reshape(-1) for b in basis])
        R[A] = F.conj() @ img.T
    return R

def unit(H):
    return H / np.linalg.norm(H)

def e4(i):
    v = np.zeros(4, complex); v[i] = 1; return v
def e2(a):
    v = np.zeros(2, complex); v[a] = 1; return v
