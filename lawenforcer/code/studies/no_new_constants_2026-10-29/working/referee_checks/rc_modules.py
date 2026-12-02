"""rc_modules.py -- the referee's own module builder (independent of nnc_common.py), 29 Oct 2026.

Differences from the note's construction, on purpose:
- every action is defined at the GROUP level (GL(4) matrices A, including det A < 0), in non-orthonormal bases;
- the Lie action rho(X) is obtained by a 4th-order central difference of rho(exp(tX)), not by a formula;
- invariance of forms and vectors is imposed for random elements of SO+(1,3) (exponentials) and for P and T,
  not for Lie-algebra generators;
- second-order modules are G^2_4-modules built from the jet-group law (A, beta) (see jet2_* below).
"""
import itertools
import numpy as np

ETA = np.diag([-1.0, 1.0, 1.0, 1.0])
P_REF = np.diag([1.0, -1.0, 1.0, 1.0])
T_REF = np.diag([-1.0, 1.0, 1.0, 1.0])


def expm(X, terms=30):
    nrm = max(np.linalg.norm(X, 1), 1e-300)
    k = max(0, int(np.ceil(np.log2(nrm))) + 2)
    Y = X / 2 ** k
    out, term = np.eye(X.shape[0]), np.eye(X.shape[0])
    for n in range(1, terms):
        term = term @ Y / n
        out = out + term
    for _ in range(k):
        out = out @ out
    return out


def so13_gens():
    out = []
    for i, j in itertools.combinations(range(4), 2):
        A = np.zeros((4, 4))
        A[i, j], A[j, i] = 1.0, -1.0
        out.append(ETA @ A)
    return out


def lorentz_elements(n=4, seed=11):
    rng = np.random.default_rng(seed)
    gens = so13_gens()
    return [expm(sum(rng.normal() * 0.7 * g for g in gens)) for _ in range(n)]


def gl4_elements(n=5, seed=12):
    rng = np.random.default_rng(seed)
    out = []
    for i in range(n):
        A = np.eye(4) + 0.6 * rng.normal(size=(4, 4))
        if (i % 2 == 1) != (np.linalg.det(A) < 0):
            A[:, 0] *= -1.0
        out.append(A)
    return out


# ---- bases (non-orthonormal on purpose)
PAIRS_LT = list(itertools.combinations(range(4), 2))          # i<j
PAIRS_LE = [(i, j) for i in range(4) for j in range(i, 4)]       # i<=j


def alt_from(c):
    M = np.zeros((4, 4))
    for v, (i, j) in zip(c, PAIRS_LT):
        M[i, j], M[j, i] = v, -v
    return M


def alt_coords(M):
    return np.array([M[i, j] for i, j in PAIRS_LT])


def sym_from(c):
    M = np.zeros((4, 4))
    for v, (i, j) in zip(c, PAIRS_LE):
        M[i, j] = M[j, i] = v
    return M


def sym_coords(M):
    return np.array([M[i, j] for i, j in PAIRS_LE])


def _mat(act, frm, crd, dim):
    return np.array([crd(act(frm(np.eye(dim)[k]))) for k in range(dim)]).T


def V_action(v, A):
    Ai = np.linalg.inv(A)
    if v == 'triv':
        return np.ones((1, 1))
    if v == 'T':
        return A.copy()
    if v == 'Ts':
        return Ai.T.copy()
    if v == 'L2':
        return _mat(lambda w: A @ w @ A.T, alt_from, alt_coords, 6)
    if v == 'L2s':
        return _mat(lambda w: Ai.T @ w @ Ai, alt_from, alt_coords, 6)
    if v == 'L3s':    # Lambda^3 T*, as 3-forms: coordinates on i<j<k
        trip = list(itertools.combinations(range(4), 3))
        def act(c):
            F = np.zeros((4, 4, 4))
            for val, (i, j, k) in zip(c, trip):
                for perm, sg in ((( i, j, k), 1), ((j, k, i), 1), ((k, i, j), 1), ((j, i, k), -1), ((i, k, j), -1),
                                 ((k, j, i), -1)):
                    F[perm] = sg * val
            G = np.einsum('ai,bj,ck,abc->ijk', Ai, Ai, Ai, F)      # F(A^-1 ., A^-1 ., A^-1 .)
            return np.array([G[i, j, k] for i, j, k in trip])
        return np.array([act(np.eye(4)[n]) for n in range(4)]).T
    if v == 'S2':
        return _mat(lambda u: A @ u @ A.T, sym_from, sym_coords, 10)
    if v == 'S2s':
        return _mat(lambda h: Ai.T @ h @ Ai, sym_from, sym_coords, 10)
    raise ValueError(v)


VDIM = {'triv': 1, 'T': 4, 'Ts': 4, 'L2': 6, 'L2s': 6, 'L3s': 4, 'S2': 10, 'S2s': 10}


class FirstOrder:
    """blocks: (vtype, M, eps). rho(A) = rho_V(A) (x) exp(M log|det A|) * sgn(det A)^eps."""

    def __init__(self, blocks, name=''):
        self.blocks = [(v, np.atleast_2d(np.array(M, dtype=float)), int(e)) for v, M, e in blocks]
        self.name = name
        self.dims = [VDIM[v] * M.shape[0] for v, M, _ in self.blocks]
        self.dim = sum(self.dims)

    def rho(self, A):
        d = np.linalg.det(A)
        out = np.zeros((self.dim, self.dim))
        k = 0
        for (v, M, e), n in zip(self.blocks, self.dims):
            blk = np.kron(V_action(v, A), expm(M * np.log(abs(d)))) * np.sign(d) ** e
            out[k:k + n, k:k + n] = blk
            k += n
        return out

    def lie(self, X, t=1e-3):
        f = lambda u: self.rho(expm(u * X))
        return (-f(2 * t) + 8 * f(t) - 8 * f(-t) + f(-2 * t)) / (12 * t)


# ---- linear algebra
def nullspace(A, tol=1e-8):
    if A.size == 0:
        return np.eye(A.shape[1])
    u, sv, vt = np.linalg.svd(A)
    r = int(np.sum(sv > tol * max(sv[0], 1.0)))
    return vt[r:].T


def symmetric_basis(n):
    out = []
    for i in range(n):
        for j in range(i, n):
            S = np.zeros((n, n))
            S[i, j] = S[j, i] = 1.0
            out.append(S)
    return out


def inv_forms(mats_group, n, mats_lie=()):
    """symmetric B with G^T B G = B for G in mats_group and R^T B + B R = 0 for R in mats_lie."""
    basis = symmetric_basis(n)
    rows = [np.array([(G.T @ S @ G - S).ravel() for S in basis]).T for G in mats_group]
    rows += [np.array([(R.T @ S + S @ R).ravel() for S in basis]).T for R in mats_lie]
    ns = nullspace(np.vstack(rows))
    return [sum(c * S for c, S in zip(col, basis)) for col in ns.T]


def fixed_vectors(mats_group, n, mats_lie=()):
    rows = [G - np.eye(n) for G in mats_group] + list(mats_lie)
    return list(nullspace(np.vstack(rows)).T)


def null_covectors(n=6, seed=5):
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(n):
        v = rng.normal(size=3)
        out.append(np.concatenate([[1.0], v / np.linalg.norm(v)]))
    return out


def gauge_vectors(lie, s, k):
    return [lie(np.outer(np.eye(4)[i], k)) @ s for i in range(4)]


def n3a(forms, lie, s, ks):
    if not forms:
        return []
    rows = []
    for k in ks:
        vs = gauge_vectors(lie, s, k)
        for i in range(4):
            for j in range(i, 4):
                rows.append([vs[i] @ B @ vs[j] for B in forms])
    ns = nullspace(np.array(rows))
    return [sum(c * B for c, B in zip(col, forms)) for col in ns.T]


def inertia(B, tol=1e-8):
    ev = np.linalg.eigvalsh((B + B.T) / 2)
    sc = max(np.max(np.abs(ev)), 1e-300)
    return int(np.sum(ev > tol * sc)), int(np.sum(ev < -tol * sc)), int(np.sum(np.abs(ev) <= tol * sc))


def sample_sigs(forms, n=3000, seed=9):
    rng = np.random.default_rng(seed)
    out = set()
    for _ in range(n):
        c = rng.normal(size=len(forms)) * rng.choice([0.05, 1.0, 20.0], size=len(forms))
        out.add(inertia(sum(ci * F for ci, F in zip(c, forms))))
    return out


def span_rank(mats, tol=1e-8):
    if not mats:
        return 0
    A = np.array([m.ravel() for m in mats])
    sv = np.linalg.svd(A, compute_uv=False)
    return int(np.sum(sv > tol * max(sv[0], 1.0)))
