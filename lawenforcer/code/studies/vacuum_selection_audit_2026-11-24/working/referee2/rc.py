"""Referee 2: own construction of the SO(10) 16 (fermionic Fock space), the ten symmetric matrices Gamma_a spanning
the 10 in Sym^2(16), and the 126 as the orthogonal complement of the 10 in Sym^2(16).  Nothing imported from the
authors' scripts."""
import itertools
import numpy as np

NM = 5
DIM = 2 ** NM


def _annihilator(k):
    a = np.zeros((DIM, DIM), complex)
    for n in range(DIM):
        if (n >> k) & 1:
            sign = (-1) ** bin(n & ((1 << k) - 1)).count('1')
            a[n & ~(1 << k), n] = sign
    return a


def build():
    a = [_annihilator(k) for k in range(NM)]
    gam = []
    for k in range(NM):
        gam.append(a[k] + a[k].conj().T)                 # real symmetric
        gam.append(1j * (a[k].conj().T - a[k]))          # imaginary antisymmetric
    for i in range(10):
        for j in range(10):
            assert np.allclose(gam[i] @ gam[j] + gam[j] @ gam[i], 2 * (i == j) * np.eye(DIM))
    even = [n for n in range(DIM) if bin(n).count('1') % 2 == 0]
    P = np.zeros((DIM, 16), complex)
    for c, n in enumerate(even):
        P[n, c] = 1
    pairs = list(itertools.combinations(range(10), 2))
    Sig32 = [(-0.5j) * gam[i] @ gam[j] for i, j in pairs]
    T16 = np.array([P.T @ S @ P for S in Sig32])
    # charge conjugation: product of the five real symmetric gammas
    C = np.eye(DIM, dtype=complex)
    for k in range(NM):
        C = C @ gam[2 * k]
    for g in gam:
        assert np.allclose(C @ g @ np.linalg.inv(C), g.T)
    B = [P.T @ (C @ g) @ P for g in gam]                 # bilinear forms psi^T B_a psi : a vector
    Gam = np.array([b.conj() for b in B])                # elements of Sym^2(16): S -> g S g^T
    weights = np.array([[0.5 - ((n >> k) & 1) for k in range(NM)] for n in even])
    return T16, Gam, weights, pairs


T16, Gam, WEIGHTS, PAIRS = build()
Gd = np.array([g.conj().T for g in Gam])                 # Gamma_a^dagger


def sym_basis():
    out = []
    for i in range(16):
        for j in range(i, 16):
            v = np.zeros((16, 16), complex)
            if i == j:
                v[i, i] = 1
            else:
                v[i, j] = v[j, i] = 1 / np.sqrt(2)
            out.append(v)
    return np.array(out)


def basis126():
    E = sym_basis()                                                      # (136,16,16) orthonormal
    Cm = np.array([[np.trace(e @ gd) for e in E] for gd in Gd])          # 10 x 136 : S -> tr(S Gamma_a^dag)
    u, s, vh = np.linalg.svd(Cm)
    assert np.sum(s > 1e-9) == 10
    null = vh[10:].conj().T                                              # 136 x 126
    N = np.einsum('km,kij->mij', null, E)                                # (126,16,16) orthonormal basis matrices
    return N


N126 = basis126()


def S_of(H):
    return np.einsum('m,mij->ij', H, N126)


def H_of(S):
    return np.einsum('mij,ij->m', N126.conj(), S)


def gens126():
    out = []
    for T in T16:
        act = np.einsum('ij,njk->nik', T, N126) + np.einsum('nij,kj->nik', N126, T)   # T N + N T^T
        out.append(np.einsum('mij,nij->mn', N126.conj(), act))
    return np.array(out)


T126 = gens126()


def F_direct(H):
    V = T126 @ H
    M = np.real(V.conj() @ V.T)
    return float(np.sum(M * M)), M


def F_matrix(S):
    """F directly on the 16x16 matrix, no 126 basis: v_a = T_a S + S T_a^T."""
    V = np.array([T @ S + S @ T.T for T in T16]).reshape(45, -1)
    M = np.real(V.conj() @ V.T)
    return float(np.sum(M * M)), M


def Tmat(S):
    A = np.einsum('ij,ajk->aik', S, Gd)
    return np.einsum('aij,bji->ab', A, A)


def invariants(S):
    rho = S @ S.conj().T
    Tm = Tmat(S)
    return float(np.real(np.trace(rho @ rho))), float(np.sum(np.abs(Tm) ** 2)), Tm, rho


def proj126(X):
    X = 0.5 * (X + X.T)
    c = np.einsum('ij,aji->a', X, Gd) / 16.0
    return X - np.einsum('a,aij->ij', c, Gam)


def lagrange_weights(op, X, eigs):
    out = []
    for j, w in enumerate(eigs):
        Y = X.copy()
        for i, w2 in enumerate(eigs):
            if i != j:
                Y = (op(Y) - w2 * Y) / (w - w2)
        out.append(float(np.real(np.vdot(Y, Y))))
    return np.array(out)


def om_s(Psi):
    return np.einsum('aij,jk,alk->il', T126, Psi, T126, optimize=True)


def om_t(Phi):
    return np.einsum('aij,jk,akl->il', T126, Phi, T126, optimize=True)


ES = np.array([-15.0, -7.0, -1.0, 5.0])
ET = np.array([-3.0, 3.0, 7.0, 13.0, 17.0, 25.0])


def pvec(H):
    return lagrange_weights(om_s, np.outer(H, H), ES)


def qvec(H):
    return lagrange_weights(om_t, np.outer(H, H.conj()), ET)


def hw_S():
    f = np.zeros(16, complex); f[0] = 1                  # Fock vacuum, weight (1/2)^5
    return np.outer(f, f)


def stabiliser(S, tol=1e-7):
    """Real Lie algebra of the stabiliser: real combinations x_a with sum_a x_a (T_a S + S T_a^T) = 0."""
    V = np.array([T @ S + S @ T.T for T in T16]).reshape(45, -1)
    A = np.concatenate([V.real, V.imag], axis=1)         # 45 x 512, rows = generators
    u, s, vh = np.linalg.svd(A.T, full_matrices=True)    # A^T x = 0
    rank = int(np.sum(s > tol))
    return vh[rank:].T                                   # 45 x k, columns span the stabiliser
