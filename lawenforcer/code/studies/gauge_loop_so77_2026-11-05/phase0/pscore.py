"""Core group theory for the right-handed carrier C^8 = C^4 (x) C^2 (colour x SU(2)_R slot).

Conventions (P0_PROTOCOL.txt): index (i,a) -> 2*i + a, i = colour 0..3 (3 = lepton), a = 0 (T3R = +1/2), 1.
Hermitian generators with tr(T_A T_B) = delta_AB/2 on the fundamentals; on C^8: T (x) 1_2 (su(4)), 1_4 (x) sigma/2
(su(2)_R). delta_A H = g_A (T_A H + H T_A^T); M^2_AB = 2 Re <delta_A H, delta_B H> (Frobenius).
"""
import numpy as np

def su_n_generators(n):
    """Hermitian generators of su(n) normalised tr(T_a T_b) = delta_ab / 2."""
    gens = []
    for j in range(n):
        for k in range(j + 1, n):
            m = np.zeros((n, n), complex); m[j, k] = m[k, j] = 0.5; gens.append(m)
            m = np.zeros((n, n), complex); m[j, k] = -0.5j; m[k, j] = 0.5j; gens.append(m)
    for l in range(1, n):
        m = np.zeros((n, n), complex)
        for j in range(l):
            m[j, j] = 1.0
        m[l, l] = -l
        m *= 1.0 / np.sqrt(2.0 * l * (l + 1))
        gens.append(m)
    gens = np.array(gens)
    # normalisation check
    G = np.einsum('aij,bji->ab', gens, gens).real
    assert np.allclose(G, 0.5 * np.eye(len(gens))), "normalisation"
    return gens

SU4 = su_n_generators(4)          # 15
SU2 = su_n_generators(2)          # 3 = sigma/2
I2 = np.eye(2); I4 = np.eye(4)
GEN4 = np.array([np.kron(t, I2) for t in SU4])   # on C^8
GEN2 = np.array([np.kron(I4, t) for t in SU2])
GENS = np.concatenate([GEN4, GEN2])               # 18 generators on C^8
FACTOR = np.array([0] * 15 + [1] * 3)             # 0 = su(4), 1 = su(2)_R

def idx(i, a):
    return 2 * i + a

def e8(i, a):
    v = np.zeros(8, complex); v[idx(i, a)] = 1.0; return v

def swap_colour(H):
    """(S_c H)[(i a),(j b)] = H[(j a),(i b)]."""
    T = H.reshape(4, 2, 4, 2)
    return T.transpose(2, 1, 0, 3).reshape(8, 8)

def P10(H):
    H = 0.5 * (H + H.T)
    return 0.5 * (H + swap_colour(H))

def P6(H):
    H = 0.5 * (H + H.T)
    return 0.5 * (H - swap_colour(H))

def sym_basis(which):
    """Orthonormal (Frobenius) basis of the decuplet ('10'), sextet ('6') or all of Sym^2(C^8) ('all')."""
    B = []
    for p in range(8):
        for q in range(p, 8):
            m = np.zeros((8, 8), complex)
            if p == q:
                m[p, p] = 1.0
            else:
                m[p, q] = m[q, p] = 1.0 / np.sqrt(2)
            B.append(m)
    B = np.array(B)  # 36 orthonormal symmetric matrices
    if which == 'all':
        return B
    proj = P10 if which == '10' else P6
    imgs = np.array([proj(b) for b in B]).reshape(len(B), -1)
    # orthonormal basis of the image (complex)
    u, s, vh = np.linalg.svd(imgs, full_matrices=False)
    r = int((s > 1e-10).sum())
    basis = vh[:r].conj()          # rows span the image (as flattened matrices)
    out = []
    for row in vh[:r]:
        m = row.conj().reshape(8, 8)
        m = 0.5 * (m + m.T)
        out.append(m)
    out = np.array(out)
    # re-orthonormalise
    flat = out.reshape(len(out), -1)
    q, _ = np.linalg.qr(flat.T)
    out = np.array([q[:, k].reshape(8, 8) for k in range(q.shape[1])])
    return out

def action(H, g4=1.0, gR=1.0):
    """delta_A H for the 18 generators, scaled by g_A."""
    g = np.where(FACTOR == 0, g4, gR)
    return np.array([g[A] * (GENS[A] @ H + H @ GENS[A].T) for A in range(18)])

def M2_complex(H, g4=1.0, gR=1.0):
    D = action(H, g4, gR).reshape(18, -1)
    return 2.0 * np.real(D.conj() @ D.T)

def trM2_trM4(H, g4=1.0, gR=1.0):
    M = M2_complex(H, g4, gR)
    return np.trace(M), np.sum(M * M)

# ---------- real representation ----------
def real_rep(basis):
    """Real coordinates phi in R^{2N}: H = sum_k z_k B_k, z_k = (x_k + i y_k)/sqrt2, phi = (x, y).
    Returns (to_H, to_phi, t) with t[A] the real antisymmetric generator of H -> i T_A.H in these coordinates."""
    N = len(basis)
    flatB = basis.reshape(N, -1)
    def to_H(phi):
        z = (phi[:N] + 1j * phi[N:]) / np.sqrt(2)
        return np.tensordot(z, basis, axes=1)
    def to_phi(H):
        z = flatB.conj() @ H.reshape(-1)
        return np.concatenate([np.sqrt(2) * z.real, np.sqrt(2) * z.imag])
    t = np.zeros((18, 2 * N, 2 * N))
    for A in range(18):
        for col in range(2 * N):
            e = np.zeros(2 * N); e[col] = 1.0
            H = to_H(e)
            dH = 1j * (GENS[A] @ H + H @ GENS[A].T)
            t[A][:, col] = to_phi(dH)
    return to_H, to_phi, t

def trM4_real(phi, t, g4=1.0, gR=1.0):
    g = np.where(FACTOR == 0, g4, gR)
    U = (t @ phi).T * g            # columns u_A = g_A t_A phi
    M = U.T @ U
    return np.sum(M * M), M

def trM4_real_grad(phi, t, g4=1.0, gR=1.0):
    g = np.where(FACTOR == 0, g4, gR)
    U = (t @ phi).T * g
    M = U.T @ U
    f = np.sum(M * M)
    UM = U @ M                      # n x 18
    grad = 4.0 * np.einsum('A,Aji,jA->i', g, t, UM)
    return f, grad

def stabiliser_dim(H, tol=1e-8):
    D = action(H).reshape(18, -1)
    Dr = np.concatenate([D.real, D.imag], axis=1)
    s = np.linalg.svd(Dr, compute_uv=False)
    return int((s < tol * max(1.0, s.max())).sum())

def takagi_values(H):
    return np.linalg.svd(H, compute_uv=False)
