# g_common.py - shared code for Agent G, Scoping EMJ (15 Nov 2026).
# V = Sym^2(R^4), the fibre tangent at a metric; DeWitt form G_lam(h,k) = tr(g^-1 h g^-1 k) + lam tr(g^-1 h) tr(g^-1 k),
# lam = -1/2. Everything is written in LORENTZIAN components (eta = diag(-1,1,1,1)) on the complexification
# V_C = Sym^2(C^4) with the complex-BILINEAR G (tensorial, so it is the same form in Euclidean components).
# Real slices of V_C used throughout:
#   V_L : every Lorentzian component real                                    -> G is (6,4)
#   V_E : h_00, h_ij real, h_0i imaginary  (= real Euclidean tensors, t = -i tau) -> G is (9,1)
#   V_T : V+ (+) i V-  (tetrad end of the 13 Oct contour; = V_E with the conformal mode also rotated, GHP)
#         -> G is (10,0)
# u = e_0 is the time direction; V+(u) = g-traceless tensors with no shift part (5 traceless spatial + ell),
# V-(u) = shifts u.w (3) + the metric g itself (conformal mode).
import numpy as np

LAM = -0.5
IDX = [(a, b) for a in range(4) for b in range(a, 4)]           # 10 coefficient labels


def Emat(a, b):
    E = np.zeros((4, 4)); E[a, b] = 1.0; E[b, a] = 1.0
    return E


BASIS = [Emat(a, b) for (a, b) in IDX]                          # h = sum v_ab E_ab


def v2m(v):
    return sum(c * E for c, E in zip(v, BASIS))


def m2v(h):
    return np.array([h[a, b] for (a, b) in IDX])


ETA = np.diag([-1.0, 1, 1, 1])
DELTA = np.eye(4)


def dewitt_gram(g, lam=LAM):
    gi = np.linalg.inv(g)
    def G(h, k):
        return np.trace(gi @ h @ gi @ k) + lam * np.trace(gi @ h) * np.trace(gi @ k)
    return np.array([[G(x, y) for y in BASIS] for x in BASIS])


GL = dewitt_gram(ETA)                                           # complex-bilinear G in E-coordinates


def rho(X):
    """Action on symmetric forms induced by x -> X x (infinitesimal): dh = -(X^T h + h X)."""
    return np.array([m2v(-(X.T @ E + E @ X)) for E in BASIS]).T


def unit(i, j):
    M = np.zeros((4, 4)); M[i, j] = 1.0
    return M


ROT = [unit(3, 2) - unit(2, 3), unit(1, 3) - unit(3, 1), unit(2, 1) - unit(1, 2)]   # J_i: planes (23),(31),(12)
BOOST = [unit(0, i) + unit(i, 0) for i in (1, 2, 3)]                               # K_i in so(1,3)
KE = [-1j * K for K in BOOST]   # Euclidean rotations in the (tau, x_i) planes, written in Lorentzian components

# ---- adapted G-orthonormal basis b_1..b_10 (6 positive = V+, 4 negative = V-) ----
def _vec(entries):
    h = np.zeros((4, 4))
    for (a, b), c in entries.items():
        h[a, b] = c; h[b, a] = c
    return m2v(h)


VPLUS_RAW = [_vec({(1, 1): 1, (2, 2): -1}), _vec({(1, 1): 1, (2, 2): 1, (3, 3): -2}),
             _vec({(1, 2): 1}), _vec({(1, 3): 1}), _vec({(2, 3): 1}),
             _vec({(0, 0): 3, (1, 1): 1, (2, 2): 1, (3, 3): 1})]                     # last = ell
VMINUS_RAW = [_vec({(0, 1): 1}), _vec({(0, 2): 1}), _vec({(0, 3): 1}), m2v(ETA)]      # shifts, then g


def gram_schmidt(vecs, form, sign):
    out = []
    for v in vecs:
        w = v.astype(complex).copy()
        for b in out:
            w = w - (b @ form @ w) / (b @ form @ b) * b
        nrm = sign * (w @ form @ w)
        out.append(w / np.sqrt(nrm.real))
    return out


BPLUS = gram_schmidt(VPLUS_RAW, GL, +1)
BMINUS = gram_schmidt(VMINUS_RAW, GL, -1)
BMAT = np.array(BPLUS + BMINUS).T.real                          # columns = b_a in E-coordinates (real)
BINV = np.linalg.inv(BMAT)
ETA10 = np.diag([1.0] * 6 + [-1.0] * 4)
R_MAJ = BMAT @ ETA10 @ BINV                                     # majorant / Cartan involution of u = e_0
ELL_HAT = BMAT[:, 5]                                            # unit ell (V+)
G_HAT = BMAT[:, 9]                                              # unit conformal mode g/2 (V-)
S_E = np.diag([(-1.0 if (a == 0 and b > 0) else 1.0) for (a, b) in IDX])   # flips the shift components


def conj_L(N):
    return np.conj(N)


def conj_E(N):
    return S_E @ np.conj(N)


def conj_T(N):
    return R_MAJ @ np.conj(N)


def rank(M, tol=1e-8):
    if M.size == 0:
        return 0
    s = np.linalg.svd(M, compute_uv=False)
    return int(np.sum(s > tol * max(1.0, s[0])))


def nullspace(M, tol=1e-9):
    u, s, vh = np.linalg.svd(M)
    r = int(np.sum(s > tol * max(1.0, s[0] if s.size else 1.0)))
    return vh[r:].conj().T


def real_index(N, conj):
    """dim_C (N cap conj(N)) for a complex subspace N (columns) of V_C."""
    return 2 * N.shape[1] - rank(np.hstack([N, conj(N)]))


def signature(M, tol=1e-9):
    ev = np.linalg.eigvalsh((M + M.conj().T) / 2)
    return int(np.sum(ev > tol)), int(np.sum(ev < -tol)), int(np.sum(abs(ev) <= tol))


def real_basis(N, conj):
    """A basis of the real points of (N + conj N) for the real structure conj (columns, complex arrays)."""
    cols = []
    for k in range(N.shape[1]):
        n = N[:, k:k + 1]
        cols += [n + conj(n), 1j * (n - conj(n))]
    M = np.hstack(cols)                    # every column is conj-real
    return _real_points(M, conj, rank(M))


def _real_points(R, conj, r):
    # choose r independent columns of R (all of which are conj-real)
    out = []
    for k in range(R.shape[1]):
        c = R[:, k:k + 1]
        if np.linalg.norm(c) < 1e-10:
            continue
        trial = np.hstack(out + [c]) if out else c
        if rank(trial) > len(out):
            out.append(c)
        if len(out) == r:
            break
    return np.hstack(out)


def form_on(B, G=GL):
    return B.T @ G @ B          # bilinear (no conjugation)


# ---- Clifford algebra of (V_C, G) on C^32 ----
_s1 = np.array([[0, 1], [1, 0]], complex)
_s2 = np.array([[0, -1j], [1j, 0]])
_s3 = np.diag([1.0, -1.0]).astype(complex)
_I2 = np.eye(2)


def kron(*a):
    out = np.eye(1)
    for m in a:
        out = np.kron(out, m)
    return out


GAM = []
for _k in range(5):
    GAM.append(kron(*([_s3] * _k), _s1, *([_I2] * (4 - _k))))
    GAM.append(kron(*([_s3] * _k), _s2, *([_I2] * (4 - _k))))
GAMB = [GAM[a] if a < 6 else 1j * GAM[a] for a in range(10)]    # gamma(b_a); gamma(b_a)^2 = eta10[a,a]
CHI = (-1j) ** 5 * np.linalg.multi_dot(GAM)                     # chirality on C^32 (squares to 1)
C4 = GAM[6] @ GAM[7] @ GAM[8] @ GAM[9]                          # so(4)=so(V-) chirality: PS blocks
C6 = CHI @ C4                                                   # so(6)=so(V+) chirality (CHI = C6 C4)


def gamma(v):
    vb = BINV @ v
    return sum(vb[a] * GAMB[a] for a in range(10))


def spin_lift(X):
    """Spinor action of X in so(G_C) acting on V_C (E-coordinates): [S, gamma(v)] = gamma(X v)."""
    Xb = BINV @ X @ BMAT
    M = Xb @ ETA10
    return 0.25 * sum(M[a, b] * GAMB[a] @ GAMB[b] for a in range(10) for b in range(10))


def annihilator(s):
    A = np.array([GAMB[a] @ s for a in range(10)]).T             # 32 x 10, in b-coordinates
    Nb = nullspace(A)
    return BMAT @ Nb                                             # E-coordinates


def pure_spinor_of(N):
    """Common kernel of gamma(n), n in N (N maximal isotropic, 5 columns)."""
    A = np.vstack([gamma(N[:, k]) for k in range(N.shape[1])])
    return nullspace(A)


def J_from(N, conj):
    P = np.hstack([N, conj(N)])
    D = np.diag([1j] * N.shape[1] + [-1j] * N.shape[1])
    return P @ D @ np.linalg.inv(P)


def is_so(X, G=GL, tol=1e-9):
    return np.linalg.norm(X.T @ G + G @ X) < tol


def blocks_of_spinor(s):
    """(<CHI>, <C6>, <C4>) expectation values of a spinor (each +-1 for a PS-block spinor)."""
    s = s / np.linalg.norm(s)
    return tuple(np.round(np.real(np.vdot(s, M @ s)), 6) for M in (CHI, C6, C4))
