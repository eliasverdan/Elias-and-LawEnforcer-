# c1_common.py -- shared constructions for Test CFO, question C1 (metric alone).
# No expectations here: this module only builds objects; every identity is asserted in c1_s1_setup.py.
#
# Conventions (fixed before the first run):
#  eta = diag(-1,1,1,1). Lorentz algebra element L (4x4, eta L antisymmetric) acts on vectors v -> L v,
#  on covectors xi -> -L^T xi, on covariant symmetric h -> -(L^T h + h L).
#  J_i rotations, K_i boosts, real matrices, [J_i,J_j]=eps J_k, [J_i,K_j]=eps K_k, [K_i,K_j]=-eps J_k.
#  A = (iJ - K)/2, B = (iJ + K)/2  (A = (j+ik)/2, B = (j-ik)/2 with j=iJ, k=iK): two commuting su(2).
#  Label (jA, jB).  Sigma_+ = (1/2,0): J=-i s/2, K=-s/2.  Sigma_- = (0,1/2): J=-i s/2, K=+s/2.
#  DeWitt form G(h,h') = tr(eta^-1 h eta^-1 h') - 1/2 tr(eta^-1 h) tr(eta^-1 h').
#  Clifford: Gam_a Gam_b + Gam_b Gam_a = 2 etahat_ab, etahat = diag(+1 x6, -1 x4) in a G-orthonormal basis.
#  Spin lift of A in so(6,4) (matrix A^a_b): s(A) = 1/4 sum_{a,b} (etahat A)_{ab} Gam^a Gam^b, Gam^a = etahat^aa Gam_a.
import numpy as np
import itertools

eta = np.diag([-1.0, 1, 1, 1])
s0 = np.eye(2, dtype=complex)
s1 = np.array([[0, 1], [1, 0]], dtype=complex)
s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
s3 = np.array([[1, 0], [0, -1]], dtype=complex)
pauli = [s1, s2, s3]


def lorentz_vector_generators():
    J, K = [], []
    eps = np.zeros((3, 3, 3))
    for i, j, k in itertools.permutations(range(3)):
        eps[i, j, k] = np.linalg.det(np.eye(3)[[i, j, k]])
    for i in range(3):
        Ji = np.zeros((4, 4))
        for j in range(3):
            for k in range(3):
                Ji[1 + j, 1 + k] = -eps[i, j, k]
        J.append(Ji)
        Ki = np.zeros((4, 4))
        Ki[0, 1 + i] = 1.0
        Ki[1 + i, 0] = 1.0
        K.append(Ki)
    return J, K, eps


def sym_basis():
    """basis of symmetric 4x4 matrices (covariant h), 10 elements"""
    bas = []
    for m in range(4):
        for n in range(m, 4):
            h = np.zeros((4, 4))
            h[m, n] = 1.0
            h[n, m] = 1.0
            bas.append(h)
    return bas


def dewitt(h, hp):
    ei = np.linalg.inv(eta)
    return np.trace(ei @ h @ ei @ hp) - 0.5 * np.trace(ei @ h) * np.trace(ei @ hp)


def orthonormal_sym_basis():
    """G-orthonormal basis of Sym^2, ordered 6 positive then 4 negative. Returns list of 4x4 and etahat."""
    bas = sym_basis()
    Gm = np.array([[dewitt(a, b) for b in bas] for a in bas])
    w, U = np.linalg.eigh(Gm)
    order = np.argsort(-w)
    w, U = w[order], U[:, order]
    vecs = []
    for a in range(10):
        c = U[:, a] / np.sqrt(abs(w[a]))
        vecs.append(sum(c[i] * bas[i] for i in range(10)))
    etahat = np.sign(w)
    return vecs, etahat, w


def rep_on_sym(L, vecs, etahat):
    """10x10 matrix of h -> -(L^T h + h L) in the orthonormal basis: (A)^a_b = etahat_a G(e_a, L.e_b)"""
    A = np.zeros((10, 10))
    for b in range(10):
        img = -(L.T @ vecs[b] + vecs[b] @ L)
        for a in range(10):
            A[a, b] = etahat[a] * dewitt(vecs[a], img)
    return A


def gammas_64(etahat):
    """ten 32x32 matrices with {Gam_a,Gam_b} = 2 etahat_ab"""
    def kron(*ms):
        out = np.array([[1.0 + 0j]])
        for m in ms:
            out = np.kron(out, m)
        return out
    herm = []
    for k in range(5):
        pre = [s3] * k
        post = [s0] * (4 - k)
        herm.append(kron(*pre, s1, *post))
        herm.append(kron(*pre, s2, *post))
    Gam = [herm[a] if etahat[a] > 0 else 1j * herm[a] for a in range(10)]
    chi = kron(s3, s3, s3, s3, s3)  # proportional to the product of all ten
    return Gam, chi, herm


def spin_lift(A, Gam, etahat):
    S = np.zeros((32, 32), dtype=complex)
    Al = np.diag(etahat) @ A  # lowered first index, antisymmetric
    for a in range(10):
        for b in range(10):
            if Al[a, b] != 0.0:
                S += 0.25 * Al[a, b] * (etahat[a] * Gam[a]) @ (etahat[b] * Gam[b])
    return S


def build_all():
    J, K, eps = lorentz_vector_generators()
    vecs, etahat, w = orthonormal_sym_basis()
    Gam, chi, herm = gammas_64(etahat)
    JE = [rep_on_sym(L, vecs, etahat) for L in J]
    KE = [rep_on_sym(L, vecs, etahat) for L in K]
    JS = [spin_lift(A, Gam, etahat) for A in JE]
    KS = [spin_lift(A, Gam, etahat) for A in KE]
    # chiral projections
    ev, U = np.linalg.eigh(chi)
    Up = U[:, ev > 0]
    Um = U[:, ev < 0]
    JSp = [Up.conj().T @ M @ Up for M in JS]
    KSp = [Up.conj().T @ M @ Up for M in KS]
    JSm = [Um.conj().T @ M @ Um for M in JS]
    KSm = [Um.conj().T @ M @ Um for M in KS]
    return dict(J=J, K=K, eps=eps, vecs=vecs, etahat=etahat, Gw=w, Gam=Gam, chi=chi, herm=herm, JE=JE, KE=KE,
                JS=JS, KS=KS, Up=Up, Um=Um, JSp=JSp, KSp=KSp, JSm=JSm, KSm=KSm)


def weyl_gens(sign):
    """sign=+1: Sigma_+ = (1/2,0); sign=-1: Sigma_- = (0,1/2)"""
    J = [-0.5j * s for s in pauli]
    K = [-0.5 * sign * s for s in pauli]
    return J, K


def casimirs(J, K):
    """returns (A^2, B^2) for generator lists J,K"""
    A = [(1j * J[i] - K[i]) / 2 for i in range(3)]
    B = [(1j * J[i] + K[i]) / 2 for i in range(3)]
    return sum(a @ a for a in A), sum(b @ b for b in B)


def content(J, K, tol=1e-8):
    """dict {(jA,jB): multiplicity} from the joint spectrum of the two Casimirs"""
    CA, CB = casimirs(J, K)
    n = CA.shape[0]
    # joint diagonalisation via a generic combination
    M = CA + np.pi * CB
    ev, V = np.linalg.eig(M)
    Vi = np.linalg.inv(V)
    da = np.real(np.diag(Vi @ CA @ V))
    db = np.real(np.diag(Vi @ CB @ V))
    out = {}
    for x, y in zip(da, db):
        ja = (-1 + np.sqrt(1 + 4 * x)) / 2
        jb = (-1 + np.sqrt(1 + 4 * y)) / 2
        key = (round(2 * ja) / 2, round(2 * jb) / 2)
        assert abs(ja - key[0]) < 1e-6 and abs(jb - key[1]) < 1e-6, (ja, jb)
        out[key] = out.get(key, 0) + 1
    res = {}
    for (ja, jb), cnt in out.items():
        d = int(round((2 * ja + 1) * (2 * jb + 1)))
        assert cnt % d == 0
        res[(ja, jb)] = cnt // d
    return res


def tensor_gens(J1, K1, J2, K2):
    n1, n2 = J1[0].shape[0], J2[0].shape[0]
    J = [np.kron(J1[i], np.eye(n2)) + np.kron(np.eye(n1), J2[i]) for i in range(3)]
    K = [np.kron(K1[i], np.eye(n2)) + np.kron(np.eye(n1), K2[i]) for i in range(3)]
    return J, K


def isotypic_projectors(J, K):
    """dict {(jA,jB): projector} (spectral projectors of the two Casimirs; assumes semisimple action)"""
    CA, CB = casimirs(J, K)
    n = CA.shape[0]
    M = CA + np.pi * CB
    ev, V = np.linalg.eig(M)
    Vi = np.linalg.inv(V)
    da = np.real(np.diag(Vi @ CA @ V))
    db = np.real(np.diag(Vi @ CB @ V))
    keys = {}
    for idx, (x, y) in enumerate(zip(da, db)):
        ja = round(-1 + np.sqrt(1 + 4 * x)) / 2
        jb = round(-1 + np.sqrt(1 + 4 * y)) / 2
        keys.setdefault((ja, jb), []).append(idx)
    P = {}
    for key, idxs in keys.items():
        P[key] = V[:, idxs] @ Vi[idxs, :]
    return P


def nullspace(M, tol=1e-9):
    # (implementation only, changed 20 Nov after script 1: skip the large U factor for tall matrices)
    u, s, vh = np.linalg.svd(M, full_matrices=(M.shape[0] < M.shape[1]))
    rank = int((s > tol * s[0]).sum())
    return vh[rank:].conj().T, s
