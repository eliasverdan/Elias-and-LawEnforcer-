# ref_common.py - Referee of Scoping EMJ (15 Nov 2026). Own conventions; written without importing working/G or working/H.
#
# Fibre tangent V = Sym^2(R^4) (lower-index symmetric tensors h_{mu nu}); coordinates x in R^10 w.r.t. the
# FROBENIUS-orthonormal basis S_ab (S_aa = E_aa, S_ab = (E_ab + E_ba)/sqrt2).  DeWitt form at a base metric g:
#     G_g(h,k) = tr(g^-1 h g^-1 k) + lam tr(g^-1 h) tr(g^-1 k),   lam = -1/2.
# The complexification V_C carries the complex-BILINEAR extension of G_eta (eta = diag(-1,1,1,1)).
# Real slices (x-coordinates):
#   L : x real                                  (Lorentzian fibre)
#   E : h_00, h_ij real, h_0i imaginary         (real Euclidean tensors, t = -i tau)
#   T : V+ (+) i V-                              (rotated tetrad end; = E with the conformal mode also rotated)
# u = e_0. V-(u) = span{shifts h_0i, eta}; V+(u) = its G-orthogonal complement = {traceless spatial} + ell,
# ell = diag(3,1,1,1).  Adapted G-orthonormal basis f_1..f_10 ("f-coordinates"): f1..f5 traceless spatial shears,
# f6 = ell^, f7..f9 = unit shifts along x,y,z, f10 = g^ = eta/2.  G = diag(1,1,1,1,1,1,-1,-1,-1,-1) in f-coordinates.
import numpy as np
from itertools import combinations

LAM = -0.5
PAIRS = [(a, b) for a in range(4) for b in range(a, 4)]


def _S(a, b):
    M = np.zeros((4, 4))
    if a == b:
        M[a, a] = 1.0
    else:
        M[a, b] = M[b, a] = 1 / np.sqrt(2)
    return M


SB = [_S(a, b) for (a, b) in PAIRS]


def m2x(h):
    return np.array([np.sum(h * S) for S in SB])


def x2m(x):
    return sum(c * S for c, S in zip(x, SB))


def dewitt(g, lam=LAM):
    gi = np.linalg.inv(g)
    return np.array([[np.trace(gi @ A @ gi @ B) + lam * np.trace(gi @ A) * np.trace(gi @ B) for B in SB] for A in SB])


def inertia(M, tol=1e-9):
    ev = np.linalg.eigvalsh((M + M.conj().T) / 2)
    return (int((ev > tol).sum()), int((ev < -tol).sum()), int((abs(ev) <= tol).sum()))


def rho(X):
    """Infinitesimal action on lower-index tensors induced by x -> X x: dh = -(X^T h + h X). x-coordinates."""
    return np.array([m2x(-(X.T @ S + S @ X)) for S in SB]).T


def E4(i, j):
    M = np.zeros((4, 4)); M[i, j] = 1.0
    return M


ETA = np.diag([-1.0, 1, 1, 1])
ROT = [E4(2, 3) - E4(3, 2), E4(3, 1) - E4(1, 3), E4(1, 2) - E4(2, 1)]     # rotations about x, y, z
BOOST = [E4(0, i) + E4(i, 0) for i in (1, 2, 3)]
KE = [-1j * K for K in BOOST]   # Euclidean (tau, x_i) rotations in Lorentzian components (t = -i tau)
GL_ = dewitt(ETA)

# ---------- adapted basis ----------
def _sym(entries):
    h = np.zeros((4, 4))
    for (a, b), c in entries.items():
        h[a, b] = c; h[b, a] = c
    return h


SHEAR_MATS = [_sym({(1, 1): 1 / np.sqrt(2), (2, 2): -1 / np.sqrt(2)}),
              _sym({(1, 1): 1 / np.sqrt(6), (2, 2): 1 / np.sqrt(6), (3, 3): -2 / np.sqrt(6)}),
              _sym({(1, 2): 1 / np.sqrt(2)}), _sym({(1, 3): 1 / np.sqrt(2)}), _sym({(2, 3): 1 / np.sqrt(2)})]
ELL = np.diag([3.0, 1, 1, 1])
SHIFT_MATS = [_sym({(0, i): 1 / np.sqrt(2)}) for i in (1, 2, 3)]
F = np.array([m2x(h) for h in SHEAR_MATS] + [m2x(ELL / np.sqrt(12))] + [m2x(h) for h in SHIFT_MATS]
             + [m2x(ETA / 2)]).T
FI = np.linalg.inv(F)
EPS = np.diag([1.0] * 6 + [-1.0] * 4)
RMAJ = F @ EPS @ FI                          # majorant of u = e_0 (x-coordinates)
SE = np.diag([(-1.0 if (a == 0 and b > 0) else 1.0) for (a, b) in PAIRS])


def to_f(Xx):
    return FI @ Xx @ F


def to_x(Xf):
    return F @ Xf @ FI


# real structures, f-coordinates (so they can be applied to f-coordinate subspaces)
SE_f = FI @ SE @ F          # in f-coords: flips the shift coordinates f7..f9


def cL(v):
    return np.conj(v)


def cE(v):
    return SE_f @ np.conj(v)


def cT(v):
    return EPS @ np.conj(v)


# ---------- linear algebra helpers ----------
def rank(M, tol=1e-8):
    if M.size == 0:
        return 0
    s = np.linalg.svd(M, compute_uv=False)
    return int((s > tol * max(1.0, s[0])).sum())


def nullspace(M, tol=1e-9):
    u, s, vh = np.linalg.svd(M)
    r = int((s > tol * max(1.0, s[0] if s.size else 1.0)).sum())
    return vh[r:].conj().T


def expm(A, terms=30):
    A = np.asarray(A, dtype=complex)
    nrm = np.linalg.norm(A, 1)
    k = max(0, int(np.ceil(np.log2(nrm))) + 2) if nrm > 0 else 0
    B = A / (2 ** k)
    out = np.eye(A.shape[0], dtype=complex); term = np.eye(A.shape[0], dtype=complex)
    for n in range(1, terms):
        term = term @ B / n
        out = out + term
    for _ in range(k):
        out = out @ out
    return out


def real_index(W, c):
    """dim_C (W cap c(W)) for a complex subspace W (columns, f-coordinates)."""
    return 2 * W.shape[1] - rank(np.hstack([W, c(W)]))


def J_of(W, c):
    P = np.hstack([W, c(W)])
    D = np.diag([1j] * W.shape[1] + [-1j] * W.shape[1])
    return P @ D @ np.linalg.inv(P)


# ---------- Clifford algebra of (C^10, G) in f-coordinates, own Jordan-Wigner ordering ----------
_X = np.array([[0, 1], [1, 0]], complex)
_Y = np.array([[0, -1j], [1j, 0]])
_Z = np.diag([1.0, -1.0]).astype(complex)
_I = np.eye(2, dtype=complex)


def _kron(ms):
    out = np.eye(1, dtype=complex)
    for m in ms:
        out = np.kron(out, m)
    return out


_gam = []
for k in range(5):
    left = [_I] * k
    right = [_Z] * (4 - k)
    _gam.append(_kron(left + [_X] + right))
    _gam.append(_kron(left + [_Y] + right))
GAM = [(_gam[a] if a < 6 else 1j * _gam[a]) for a in range(10)]   # GAM[a]^2 = EPS[a,a]
CHI = 1j * np.linalg.multi_dot(GAM)
C6 = 1j * np.linalg.multi_dot(GAM[:6])
C4 = np.linalg.multi_dot(GAM[6:])


def Gam(v):
    """Clifford image of v (f-coordinates)."""
    return sum(v[a] * GAM[a] for a in range(10))


def spin(Xf):
    """Spin lift of X in so(G) (f-coordinates): [S, Gam(v)] = Gam(X v)."""
    return 0.25 * sum(Xf[a, b] * EPS[b, b] * GAM[a] @ GAM[b] for a in range(10) for b in range(10) if abs(Xf[a, b]) > 0)


def pure_spinor(W):
    A = np.vstack([Gam(W[:, k]) for k in range(W.shape[1])])
    return nullspace(A)


def annihilator(s):
    A = np.array([GAM[a] @ s for a in range(10)]).T     # 32 x 10
    return nullspace(A)


def ev(M, s):
    s = s / np.linalg.norm(s)
    return float(np.real(np.vdot(s, M @ s)))


def classes(s):
    return tuple(round(ev(M, s), 6) for M in (CHI, C6, C4))


def plus_i_space(Jf):
    w, V = np.linalg.eig(Jf)
    return V[:, np.abs(w - 1j) < 1e-6]


# ---------- the reference D5-class J (own pairing, f-coordinates) ----------
def J_pairs(pairs, n=10):
    J = np.zeros((n, n))
    for a, b in pairs:
        J[b, a] = 1.0; J[a, b] = -1.0      # J f_a = f_b, J f_b = -f_a
    return J


J6REF = J_pairs([(0, 5), (1, 2), (3, 4)])          # (f1 f6)(f2 f3)(f4 f5) on V+
J4REF = J_pairs([(9, 6), (7, 8)])                  # (f10 f7)(f8 f9) on V-
JREF = J6REF + J4REF


def rand_so(n, rng, scale=1.0):
    A = rng.normal(size=(n, n)) * scale
    return A - A.T


def rand_K(rng):
    """Random element of SO(6) x SO(4) (f-coordinates)."""
    K = np.zeros((10, 10))
    K[:6, :6] = np.real(expm(rand_so(6, rng)))
    K[6:, 6:] = np.real(expm(rand_so(4, rng)))
    return K


REFL6 = np.diag([-1.0] + [1.0] * 9)          # reflection in V+ (flips f1)
REFL4 = np.diag([1.0] * 9 + [-1.0])          # reflection in V- (flips f10)


def is_orth(J, Gf=EPS, tol=1e-9):
    return np.linalg.norm(J.T @ Gf @ J - Gf) < tol


def chk(name, ok, extra=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name} {extra}")
    return ok
