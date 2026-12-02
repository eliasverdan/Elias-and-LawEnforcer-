"""Referee (iteration 4), O13 checks: shared machinery, built independently of o13_atlas_lib.py.

Differences from the draft's construction (on purpose):
 - the arena basis of Sym^2(C^8) is the natural one rotated by a random 36x36 unitary (basis-independence);
 - pp channels: Schur-Weyl projectors (central idempotents of S4 acting separately on the four colour slots and the
   four SU(2)_R slots of H (x) H in (C^8)^(x)4); no Casimirs, no highest-weight vectors;
 - ph channels: the arena split into its (10,3) and (6,1) parts by explicit (anti)symmetrisation, End(arena) split into
   its four blocks, and Casimirs of the adjoint action M -> [R, M] inside each block (multiplicity one per block);
   repeated channels are parametrised by natural contractions kappa(M) = sum M_jk B_j B_k^dagger into End(C^8);
 - Hessians at D5 are exact quadratic forms (polarisation of the t^2 coefficients), on the full 62-dimensional normal
   space (transverse to the PS orbit and to the radial direction), not per-direction finite differences.
Index convention as the record: p = 2 I + a (I colour, lepton I = 3; a = 0 up, 1 down).
"""
import os
import sys
import math
import itertools

HERE = os.path.dirname(os.path.abspath(__file__))
SR = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..'))
sys.path.insert(0, os.path.join(SR, 'scripts', '_deps'))
import numpy as np  # noqa: E402

LEP, UP, DN = 3, 0, 1


def e4(i):
    v = np.zeros(4, complex)
    v[i] = 1
    return v


def e2(i):
    v = np.zeros(2, complex)
    v[i] = 1
    return v


def e8(I, a):
    return np.kron(e4(I), e2(a))


def sym(u, v):
    return np.outer(u, v) + np.outer(v, u)


# ---------------------------------------------------------------- arena basis (random unitary rotation)
_rng = np.random.default_rng(20261017)
_nat = []
for p in range(8):
    for q in range(p, 8):
        E = np.zeros((8, 8), complex)
        if p == q:
            E[p, p] = 1.0
        else:
            E[p, q] = E[q, p] = 1 / math.sqrt(2)
        _nat.append(E)
_nat = np.array(_nat)
_Z = _rng.normal(size=(36, 36)) + 1j * _rng.normal(size=(36, 36))
UQ, _ = np.linalg.qr(_Z)
BAS = np.einsum('kj,kab->jab', UQ, _nat)          # B_j = sum_k UQ[k, j] nat_k, orthonormal


def to_vec(H):
    return np.einsum('jab,ab->j', BAS.conj(), H)


def to_mat(h):
    return np.einsum('j,jab->ab', h, BAS)


# ---------------------------------------------------------------- PS generators and the arena action
def herm_gens(n):
    out = []
    for i in range(n):
        for j in range(i + 1, n):
            M = np.zeros((n, n), complex)
            M[i, j] = M[j, i] = 0.5
            out.append(M)
            M = np.zeros((n, n), complex)
            M[i, j] = -0.5j
            M[j, i] = 0.5j
            out.append(M)
    for k in range(1, n):
        d = np.zeros(n)
        d[:k] = 1
        d[k] = -k
        out.append(np.diag(d).astype(complex) / math.sqrt(2 * k * (k + 1)))
    return out


G4 = herm_gens(4)
G2 = herm_gens(2)


def rho8(T8):
    """the arena action dH = T8 H + H T8^T as a 36 x 36 matrix in BAS."""
    return np.array([[np.vdot(BAS[j], T8 @ BAS[k] + BAS[k] @ T8.T) for k in range(36)] for j in range(36)])


R4 = [rho8(np.kron(T, np.eye(2))) for T in G4]
R2 = [rho8(np.kron(np.eye(4), T)) for T in G2]


def random_ps(rng):
    def su(n):
        Z = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
        Q, R = np.linalg.qr(Z)
        Q = Q @ np.diag(np.diag(R) / np.abs(np.diag(R)))
        return Q / np.linalg.det(Q) ** (1.0 / n)
    return np.kron(su(4), su(2))


def act(V, H):
    return V @ H @ V.T


# ---------------------------------------------------------------- the record's cone map, written from its definition
def composite(X):
    """H_(Ia),(Jb) = X_{J a} X_{I b} (RS prop:schur / TJ V_cone), index (I, a) -> 2 I + a."""
    H = np.zeros((8, 8), complex)
    for I in range(4):
        for a in range(2):
            for J in range(4):
                for b in range(2):
                    H[2 * I + a, 2 * J + b] = X[J, a] * X[I, b]
    return H


D5 = np.outer(e8(LEP, UP), e8(LEP, UP))
H0 = to_vec(D5)

# ---------------------------------------------------------------- pp channels by Schur-Weyl duality
S4 = list(itertools.permutations(range(4)))


def cycle_type(p):
    seen, out = set(), []
    for i in range(4):
        if i in seen:
            continue
        L, j = 0, i
        while j not in seen:
            seen.add(j)
            j = p[j]
            L += 1
        out.append(L)
    return tuple(sorted(out, reverse=True))


# S4 characters: classes (1111), (2,1,1), (2,2), (3,1), (4)
CHI = {
    (4,): {(1, 1, 1, 1): 1, (2, 1, 1): 1, (2, 2): 1, (3, 1): 1, (4,): 1},
    (3, 1): {(1, 1, 1, 1): 3, (2, 1, 1): 1, (2, 2): -1, (3, 1): 0, (4,): -1},
    (2, 2): {(1, 1, 1, 1): 2, (2, 1, 1): 0, (2, 2): 2, (3, 1): -1, (4,): 0},
    (2, 1, 1): {(1, 1, 1, 1): 3, (2, 1, 1): -1, (2, 2): -1, (3, 1): 0, (4,): 1},
    (1, 1, 1, 1): {(1, 1, 1, 1): 1, (2, 1, 1): -1, (2, 2): 1, (3, 1): 1, (4,): -1},
}
SU4_OF = {(4,): '35', (3, 1): '45', (2, 2): "20'", (2, 1, 1): '15', (1, 1, 1, 1): '1'}
SU2_OF = {(4,): 5, (3, 1): 3, (2, 2): 1}
DIM4 = {'35': 35, '45': 45, "20'": 20, '15': 15, '1': 1}


def _apply_idem(arr, lam, axes):
    """central idempotent e_lam of S4 acting on the tensor slots `axes` of arr (batch axis 0)."""
    dl = CHI[lam][(1, 1, 1, 1)]
    out = np.zeros_like(arr)
    for p in S4:
        c = CHI[lam][cycle_type(p)] * dl / 24.0
        if c == 0:
            continue
        perm = list(range(arr.ndim))
        for k in range(4):
            perm[axes[k]] = axes[p[k]]
        out += c * np.transpose(arr, perm)
    return out


def pp_projectors():
    """Pi_(lam, mu) on C^36 (x) C^36 (row-major kron index), the orthogonal projector onto the (SU(4) lam) x (SU(2) mu)
    isotypic part, built as e_lam(colour slots) e_mu(spin slots) on (C^8)^(x)4."""
    E = np.einsum('jpq,krs->jkpqrs', BAS, BAS).reshape(1296, 4, 2, 4, 2, 4, 2, 4, 2)
    cax, sax = [1, 3, 5, 7], [2, 4, 6, 8]
    out = {}
    for mu in SU2_OF:
        Es = _apply_idem(E, mu, sax)
        for lam in SU4_OF:
            P = _apply_idem(Es, lam, cax)
            Pi = E.reshape(1296, -1).conj() @ P.reshape(1296, -1).T
            if np.linalg.norm(Pi) < 1e-9:
                continue
            out[(lam, mu)] = (Pi + Pi.conj().T) / 2
    return out


# ---------------------------------------------------------------- ph channels: blocks of End(arena) and Casimirs
def p6_matrix():
    """the projector H -> S, S_(Ia),(Jb) = (H_(Ia),(Jb) - H_(Ib),(Ja))/2 (RA l.37-44), in BAS."""
    def S_of(H):
        S = np.zeros((8, 8), complex)
        for I in range(4):
            for a in range(2):
                for J in range(4):
                    for b in range(2):
                        S[2 * I + a, 2 * J + b] = (H[2 * I + a, 2 * J + b] - H[2 * I + b, 2 * J + a]) / 2
        return S
    return np.array([[np.vdot(BAS[j], S_of(BAS[k])) for k in range(36)] for j in range(36)])


P6 = p6_matrix()
_w, _U = np.linalg.eigh((P6 + P6.conj().T) / 2)
Q6 = _U[:, _w > 0.5]
Q10 = _U[:, _w < 0.5]


def ad_super(R):
    return np.kron(R, np.eye(36)) - np.kron(np.eye(36), R.T)


def casimir_ph():
    C4 = sum(ad_super(R) @ ad_super(R) for R in R4)
    C2 = sum(ad_super(R) @ ad_super(R) for R in R2)
    return C4, C2


SU4_CAS = {'1': 0.0, '15': 4.0, "20'": 6.0, '45': 8.0, '84': 10.0, '35': 12.0, '6': 2.5, '10': 4.5}


def ph_blocks(C4, C2):
    """returns {(block, name4, 2j+1): orthonormal basis (1296 x d) of that irreducible in vec(M) coordinates}."""
    Qs = {'10': Q10, '6': Q6}
    out = {}
    for X in ('10', '6'):
        for Y in ('10', '6'):
            # block vectors: vec(Q_X A Q_Y^dagger), A in C^{dX x dY}; orthonormal basis
            BX, BY = Qs[X], Qs[Y]
            cols = []
            for i in range(BX.shape[1]):
                for k in range(BY.shape[1]):
                    cols.append(np.outer(BX[:, i], BY[:, k].conj()).reshape(-1))
            Bb = np.array(cols).T
            c4 = Bb.conj().T @ C4 @ Bb
            c2 = Bb.conj().T @ C2 @ Bb
            w, U = np.linalg.eigh((c4 + c4.conj().T) / 2 + 0.01 * (c2 + c2.conj().T) / 2)
            vals = np.round(w, 5)
            for v in np.unique(vals):
                sel = np.abs(w - v) < 1e-4
                sub = Bb @ U[:, sel]
                cc4 = np.real(np.trace(sub.conj().T @ C4 @ sub)) / sub.shape[1]
                cc2 = np.real(np.trace(sub.conj().T @ C2 @ sub)) / sub.shape[1]
                j = (-1 + math.sqrt(1 + 4 * max(cc2, 0))) / 2
                n2 = int(round(2 * j + 1))
                nm = [k for k, c in SU4_CAS.items() if abs(c - cc4) < 1e-6]
                nm = nm[0] if nm else '?%.3f' % cc4
                key = (X + Y, nm, n2)
                out[key] = sub
    return out


# ---------------------------------------------------------------- natural contraction into End(C^8) for repeated ph channels
def kappa_matrix(X, Y):
    """kappa_XY: vec(M) (only the XY block) -> End(C^8) (64), kappa(M) = sum_jk M_jk B_j B_k^dagger restricted to XY."""
    Qs = {'10': Q10, '6': Q6}
    PX = Qs[X] @ Qs[X].conj().T
    PY = Qs[Y] @ Qs[Y].conj().T
    K = np.zeros((64, 1296), complex)
    for j in range(36):
        for k in range(36):
            K[:, j * 36 + k] = (BAS[j] @ BAS[k].conj().T).reshape(-1)
    # restrict the input to the block: M -> PX M PY
    blk = np.kron(PX, PY.T)          # vec(PX M PY) = (PX (x) PY^T) vec(M) for row-major vec
    return K @ blk


def end8_projector(name4, n2):
    """orthogonal projector on End(C^8) = (1 + 15) (x) (1 + 3) onto the (name4, n2) part."""
    A = [np.eye(4) / 2] if name4 == '1' else G4
    Bs = [np.eye(2) / math.sqrt(2)] if n2 == 1 else G2
    basis = []
    for a in A:
        for b in Bs:
            M = np.kron(a, b)
            basis.append(M.reshape(-1) / np.linalg.norm(M))
    Bm = np.array(basis).T
    return Bm @ Bm.conj().T


# ---------------------------------------------------------------- the normal space at D5 and exact Hessians
def real(z):
    return np.concatenate([z.real, z.imag])


def cplx(x):
    return x[:36] + 1j * x[36:]


def normal_space():
    tang = [1j * (R @ H0) for R in R4 + R2]
    T = np.array([real(t) for t in tang] + [real(H0)]).T
    u, s, vh = np.linalg.svd(T, full_matrices=True)
    rank = int(np.sum(s > 1e-9))
    Nb = u[:, rank:]
    return Nb, rank


def tangent_radial_basis():
    tang = [1j * (R @ H0) for R in R4 + R2]
    T = np.array([real(t) for t in tang] + [real(H0)]).T
    u, s, vh = np.linalg.svd(T, full_matrices=True)
    rank = int(np.sum(s > 1e-9))
    return u[:, :rank]


def quad_form_pp(Pi, Nb):
    """62 x 62 matrix of the t^2 coefficient F2(z) of F(h0 + t z) = <v, Pi v>, v = h (x) h, z = cplx(Nb col)."""
    Z = np.array([cplx(Nb[:, i]) for i in range(Nb.shape[1])])          # n x 36
    V1 = np.array([np.kron(H0, z) + np.kron(z, H0) for z in Z]).T        # 1296 x n
    A1 = np.real(V1.conj().T @ Pi @ V1)
    W0 = (Pi @ np.kron(H0, H0)).reshape(36, 36)
    T2 = Z @ W0.conj() @ Z.T                                             # z_i^T conj(W0) z_j
    A2 = np.real(T2 + T2.T)
    return (A1 + A1.T) / 2 + A2


def quad_form_ph(Pi, Nb):
    """same for the ph channel norm <v, Pi v>, v = h (x) conj(h)."""
    Z = np.array([cplx(Nb[:, i]) for i in range(Nb.shape[1])])
    V1 = np.array([np.kron(H0, z.conj()) + np.kron(z, H0.conj()) for z in Z]).T
    A1 = np.real(V1.conj().T @ Pi @ V1)
    W0 = (Pi @ np.kron(H0, H0.conj())).reshape(36, 36)
    T2 = Z @ W0.conj() @ Z.conj().T                                      # <W0, z_i (x) conj(z_j)>
    A2 = np.real(T2 + T2.T)
    return (A1 + A1.T) / 2 + A2


def F_pp(Pi, h):
    v = np.kron(h, h)
    return float(np.real(np.vdot(v, Pi @ v)))


def F_ph(Pi, h):
    v = np.kron(h, h.conj())
    return float(np.real(np.vdot(v, Pi @ v)))


def hess_normalised(F2mat, F0):
    """Hessian of F/|h|^4 at h0 on the normal space: 2 (F2 - 2 F0 1)."""
    return 2.0 * (F2mat - 2.0 * F0 * np.eye(F2mat.shape[0]))


def q_of(H):
    G = H @ H.conj().T
    return float(np.real(np.trace(G @ G)))


def quad_form_q(Nb):
    """t^2 coefficient of q(H0 + t Z): tr(G1^2) + 2 tr(G0 Z Z^dagger), polarised."""
    Zs = [to_mat(cplx(Nb[:, i])) for i in range(Nb.shape[1])]
    G0 = D5 @ D5.conj().T
    G1 = [D5 @ Z.conj().T + Z @ D5.conj().T for Z in Zs]
    n = len(Zs)
    A = np.zeros((n, n))
    for i in range(n):
        for k in range(i, n):
            v = np.real(np.trace(G1[i] @ G1[k])) + np.real(np.trace(G0 @ (Zs[i] @ Zs[k].conj().T + Zs[k] @ Zs[i].conj().T)))
            A[i, k] = A[k, i] = v
    return A
