"""nnc_common.py -- building blocks for the no-new-constants check (29 Oct 2026).

A first-order natural vector bundle of a 4-manifold is a GL(4,R)-module. Every such module is a sum of blocks V (x) W:
V is an irreducible SL^±(4)-module with its natural tensor action, and W is a real module of the centre R+ (generator M:
a real weight w, a complex weight a+ib as [[a,-b],[b,a]], or a Jordan block). The Lie algebra acts by
    rho(X) = rho_V(X) (x) 1 + tr(X) (1 (x) M),
and a reflection R acts by rho_V(R) (x) sgn(det R)^eps. At the base metric eta the natural forms are the O(1,3)-invariant
symmetric forms (SO+ for the identity component), and a natural metric section is an invariant vector.
"""
import numpy as np

ETA = np.diag([-1.0, 1.0, 1.0, 1.0])
P_REF = np.diag([1.0, -1.0, 1.0, 1.0])   # a space reflection
T_REF = np.diag([-1.0, 1.0, 1.0, 1.0])   # time reversal
REFLECTIONS = (P_REF, T_REF)


def unit(i, j, n=4):
    E = np.zeros((n, n))
    E[i, j] = 1.0
    return E


def so13_basis():
    """X with X^T eta + eta X = 0, i.e. X = eta A with A antisymmetric (X acts on vectors)."""
    return [ETA @ (unit(i, j) - unit(j, i)) for i in range(4) for j in range(i + 1, 4)]


def _sym_basis():
    out = [unit(i, i) for i in range(4)]
    out += [(unit(i, j) + unit(j, i)) / np.sqrt(2) for i in range(4) for j in range(i + 1, 4)]
    return out


def _alt_basis():
    return [(unit(i, j) - unit(j, i)) / np.sqrt(2) for i in range(4) for j in range(i + 1, 4)]


def _matrix_rep(basis, act):
    """Matrix of h -> act(h) on the span of an orthonormal (Frobenius) basis of matrices."""
    return np.array([[np.sum(b * act(c)) for c in basis] for b in basis])


SYM, ALT = _sym_basis(), _alt_basis()

# Each type: (dimension, Lie action X -> matrix, group action A -> matrix), natural tensor actions.
VTYPES = {
    'triv': (1, lambda X: np.zeros((1, 1)), lambda A: np.ones((1, 1))),
    'T': (4, lambda X: X, lambda A: A),
    'Ts': (4, lambda X: -X.T, lambda A: np.linalg.inv(A).T),
    'L2': (6, lambda X: _matrix_rep(ALT, lambda w: X @ w + w @ X.T),
           lambda A: _matrix_rep(ALT, lambda w: A @ w @ A.T)),
    'S2': (10, lambda X: _matrix_rep(SYM, lambda h: X @ h + h @ X.T),
           lambda A: _matrix_rep(SYM, lambda h: A @ h @ A.T)),
    'S2s': (10, lambda X: _matrix_rep(SYM, lambda h: -X.T @ h - h @ X),
            lambda A: _matrix_rep(SYM, lambda h: np.linalg.inv(A).T @ h @ np.linalg.inv(A))),
}


class Module:
    """A first-order module: a list of blocks (vtype, M, eps), M the n x n weight generator on W."""

    def __init__(self, blocks, name=''):
        self.blocks = [(v, np.atleast_2d(np.array(M, dtype=float)), e) for v, M, e in blocks]
        self.name = name
        self.dim = sum(VTYPES[v][0] * M.shape[0] for v, M, _ in self.blocks)

    def _blockdiag(self, mats):
        out = np.zeros((self.dim, self.dim))
        k = 0
        for m in mats:
            d = m.shape[0]
            out[k:k + d, k:k + d] = m
            k += d
        return out

    def lie(self, X):
        mats = []
        for v, M, _ in self.blocks:
            dv, rl, _ = VTYPES[v]
            n = M.shape[0]
            mats.append(np.kron(rl(X), np.eye(n)) + np.trace(X) * np.kron(np.eye(dv), M))
        return self._blockdiag(mats)

    def grp(self, R):
        sgn = np.sign(np.linalg.det(R))
        mats = []
        for v, M, e in self.blocks:
            _, _, rg = VTYPES[v]
            mats.append(np.kron(rg(R), np.eye(M.shape[0])) * sgn ** e)
        return self._blockdiag(mats)


def nullspace(A, tol=1e-9):
    if A.shape[0] == 0:
        return np.eye(A.shape[1])
    _, s, vt = np.linalg.svd(A)
    scale = max(s[0], 1.0) if len(s) else 1.0
    r = int(np.sum(s > tol * scale))
    return vt[r:].T


def sym_basis(n):
    out = []
    for i in range(n):
        for j in range(i, n):
            S = np.zeros((n, n))
            S[i, j] = S[j, i] = 1.0
            out.append(S)
    return out


def invariant_forms(lie_gens, grp_gens, n):
    """Basis of symmetric B with B L + L^T B = 0 (Lie) and G^T B G = B (group)."""
    basis = sym_basis(n)
    rows = []
    for L in lie_gens:
        rows.append(np.array([(S @ L + L.T @ S).ravel() for S in basis]).T)
    for G in grp_gens:
        rows.append(np.array([(G.T @ S @ G - S).ravel() for S in basis]).T)
    A = np.vstack(rows) if rows else np.zeros((0, len(basis)))
    ns = nullspace(A)
    return [sum(c * S for c, S in zip(col, basis)) for col in ns.T]


def invariant_vectors(lie_gens, grp_gens, n):
    rows = [L for L in lie_gens] + [G - np.eye(n) for G in grp_gens]
    A = np.vstack(rows) if rows else np.zeros((0, n))
    return list(nullspace(A).T)


def null_covectors(count, seed=1):
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(count):
        v = rng.normal(size=3)
        v /= np.linalg.norm(v)
        out.append(np.concatenate([[1.0], v]))
    return out


def n3a_restrict(forms, symbol, section, covectors):
    """Forms (a basis) restricted by (N3a): B(v_i, v_j) = 0 on every gauge plane P_k = {symbol(xi k^T) s}."""
    if not forms:
        return []
    rows = []
    for k in covectors:
        vs = [symbol(np.outer(np.eye(4)[i], k)) @ section for i in range(4)]
        for i in range(4):
            for j in range(i, 4):
                rows.append([vs[i] @ B @ vs[j] for B in forms])
    ns = nullspace(np.array(rows))
    return [sum(c * B for c, B in zip(col, forms)) for col in ns.T]


def signatures(forms, samples=200, seed=2, tol=1e-7):
    """Inertias (n+, n-, n0) of random members of the span of forms; the nondegenerate ones are what matter."""
    rng = np.random.default_rng(seed)
    found = set()
    for _ in range(samples):
        c = rng.normal(size=len(forms))
        B = sum(ci * Bi for ci, Bi in zip(c, forms))
        ev = np.linalg.eigvalsh(B)
        scale = max(np.max(np.abs(ev)), 1e-300)
        found.add((int(np.sum(ev > tol * scale)), int(np.sum(ev < -tol * scale)),
                   int(np.sum(np.abs(ev) <= tol * scale))))
    return found
