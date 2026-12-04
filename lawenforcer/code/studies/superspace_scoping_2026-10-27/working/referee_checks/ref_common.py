"""Referee helpers for the superspace scoping note (27 Oct 2026). Written independently of superspace_checks.py.

Conventions
- Sym^2(R^4) is coordinatised by the FROBENIUS-orthonormal basis E_aa, (E_ab + E_ba)/sqrt2 (a < b), not by the
  elementary basis used in the author's script.
- so(G) is parametrised as {G^{-1} A : A antisymmetric}, and further linear conditions are imposed on A
  (the author solved for all n x n matrices X instead).
"""
import itertools

import numpy as np

TOL = 1e-9


def orth_null(M, tol=1e-9):
    """Orthonormal basis (columns) of the null space of M, via SVD with a relative tolerance."""
    M = np.atleast_2d(M)
    if M.shape[0] == 0:
        return np.eye(M.shape[1])
    u, s, vh = np.linalg.svd(M, full_matrices=True)
    smax = s[0] if s.size else 0.0
    rank = int(np.sum(s > tol * max(1.0, smax)))
    return vh[rank:].conj().T


def inertia(S, tol=1e-9):
    S = (S + S.conj().T) / 2
    e = np.linalg.eigvalsh(S)
    sc = max(1.0, np.max(np.abs(e)))
    return int(np.sum(e > tol * sc)), int(np.sum(e < -tol * sc)), int(np.sum(np.abs(e) <= tol * sc))


def span_dim(mats, tol=1e-8):
    if len(mats) == 0:
        return 0
    A = np.array([np.ravel(m) for m in mats])
    s = np.linalg.svd(A, compute_uv=False)
    return int(np.sum(s > tol * max(1.0, s[0])))


# ------------------------------------------------------------------ the fibre V = Sym^2(R^{1,3})
ETA = np.diag([-1.0, 1.0, 1.0, 1.0])
PAIRS = [(a, b) for a in range(4) for b in range(a, 4)]           # 10 index pairs


def frob_basis():
    B = []
    for a, b in PAIRS:
        h = np.zeros((4, 4))
        if a == b:
            h[a, a] = 1.0
        else:
            h[a, b] = h[b, a] = 1.0 / np.sqrt(2.0)
        B.append(h)
    return B


BASIS = frob_basis()


def to_vec(h):
    """coordinates of a symmetric 4x4 matrix in the Frobenius-orthonormal basis"""
    return np.array([np.sum(h * b) for b in BASIS])


def to_mat(v):
    return sum(c * b for c, b in zip(v, BASIS))


def dewitt(g=ETA, lam=-0.5):
    gi = np.linalg.inv(g)
    n = len(BASIS)
    G = np.zeros((n, n), dtype=complex if np.iscomplexobj(g) else float)
    for i, p in enumerate(BASIS):
        for j, q in enumerate(BASIS):
            G[i, j] = np.trace(gi @ p @ gi @ q) + lam * np.trace(gi @ p) * np.trace(gi @ q)
    return G


def idx_pairs(cond):
    return [i for i, (a, b) in enumerate(PAIRS) if cond(a, b)]


I3 = idx_pairs(lambda a, b: a > 0)                 # spatial h_ij: 6 coordinates
ILS = idx_pairs(lambda a, b: a == 0)               # h_00 and h_0i: 4 coordinates
I00 = PAIRS.index((0, 0))
ISH = [PAIRS.index((0, i)) for i in (1, 2, 3)]


def coord_projector(idx, n=10):
    P = np.zeros((n, n))
    for i in idx:
        P[i, i] = 1.0
    return P


# ------------------------------------------------------------------ Lie algebra utilities
def so_G_basis(G):
    """basis of so(G) = {G^{-1} A, A antisymmetric}"""
    n = G.shape[0]
    Gi = np.linalg.inv(G)
    out = []
    for i in range(n):
        for j in range(i + 1, n):
            A = np.zeros((n, n))
            A[i, j], A[j, i] = 1.0, -1.0
            out.append(Gi @ A)
    return out


def subalgebra(basis, conditions, tol=1e-9):
    """elements of span(basis) satisfying linear conditions c(X) = 0 (each c returns an array)."""
    cols = []
    for X in basis:
        cols.append(np.concatenate([np.ravel(c(X)) for c in conditions]) if conditions else np.zeros(1))
    M = np.array(cols).T
    N = orth_null(M, tol)
    return [sum(N[k, j] * basis[k] for k in range(len(basis))) for j in range(N.shape[1])]


def orthonormalise(mats):
    A = np.array([np.ravel(m) for m in mats]).T
    q, r = np.linalg.qr(A)
    rank = int(np.sum(np.abs(np.diag(r)) > 1e-10))
    shape = mats[0].shape
    return [q[:, j].reshape(shape) for j in range(rank)]


def structure_coords(alg):
    A = np.array([np.ravel(X) for X in alg]).T

    def coords(Y):
        c, *_ = np.linalg.lstsq(A, np.ravel(Y), rcond=None)
        return c
    return coords


def is_closed(alg, tol=1e-8):
    coords = structure_coords(alg)
    A = np.array([np.ravel(X) for X in alg]).T
    worst = 0.0
    for X, Y in itertools.combinations(alg, 2):
        Z = X @ Y - Y @ X
        c = coords(Z)
        worst = max(worst, np.linalg.norm(A @ c - np.ravel(Z)))
    return worst


def killing_form(alg):
    coords = structure_coords(alg)
    ad = [np.array([coords(X @ Y - Y @ X) for Y in alg]).T for X in alg]
    n = len(alg)
    return np.array([[np.trace(ad[i] @ ad[j]) for j in range(n)] for i in range(n)])


def trace_form(alg):
    n = len(alg)
    return np.array([[np.trace(alg[i] @ alg[j]).real for j in range(n)] for i in range(n)])


def derived_dim(alg):
    return span_dim([X @ Y - Y @ X for X, Y in itertools.combinations(alg, 2)])


def centre_dim(alg):
    coords = structure_coords(alg)
    n = len(alg)
    # Z = sum c_i X_i central iff [Z, X_j] = 0 for all j
    rows = []
    for j in range(n):
        rows.append(np.array([np.ravel(alg[i] @ alg[j] - alg[j] @ alg[i]) for i in range(n)]).T)
    M = np.vstack(rows)
    return orth_null(M).shape[1]


def fixed_space(alg, U=None):
    """common kernel of the algebra acting on V (or on the column span of U)"""
    n = alg[0].shape[0]
    if U is None:
        U = np.eye(n)
    M = np.vstack([X @ U for X in alg])
    N = orth_null(M)
    return U @ N


def casimir(alg):
    """C = sum B^{-1}_{ij} X_i X_j with B the (non-degenerate) trace form; commutes with the algebra"""
    B = trace_form(alg)
    Bi = np.linalg.inv(B)
    n = len(alg)
    return sum(Bi[i, j] * alg[i] @ alg[j] for i in range(n) for j in range(n))


def commutant_dim(alg, n):
    """dim of {M in gl(n) : [M, X] = 0 for all X in alg}"""
    rows = []
    I = np.eye(n)
    for X in alg:
        # vec(MX - XM) = (X^T kron I - I kron X) vec(M)  (column-major vec)
        rows.append(np.kron(X.T, I) - np.kron(I, X))
    return orth_null(np.vstack(rows)).shape[1]


def subspace_equal(U, W, tol=1e-8):
    """True if column spans of U and W coincide"""
    r1 = np.linalg.matrix_rank(U, tol)
    r2 = np.linalg.matrix_rank(W, tol)
    r12 = np.linalg.matrix_rank(np.hstack([U, W]), tol)
    return r1 == r2 == r12


def say(*a):
    print(*a, flush=True)


# ------------------------------------------------------------------ the record's observer polarisation R = tau o T
def op_matrix(f):
    """10x10 matrix (Frobenius coordinates) of a linear map f on symmetric 4x4 matrices"""
    return np.column_stack([to_vec(f(b)) for b in BASIS])


def trace_rev(h, g=ETA):
    return h - 0.5 * np.trace(np.linalg.inv(g) @ h) * g


def tau_n(n, g=ETA):
    """time reflection along the unit timelike n, acting on covariant h by pull-back"""
    L = np.eye(4) + 2.0 * np.outer(n, g @ n) / (-(n @ g @ n))
    return lambda h: L.T @ h @ L


def theta_record(n=None):
    n = np.array([1.0, 0, 0, 0]) if n is None else n
    t = tau_n(n)
    return op_matrix(lambda h: t(trace_rev(h)))
