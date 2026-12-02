"""Shared helpers for the K(E10) chirality kill test (7 Oct 2026; NOTE.md in this folder).

Conventions (NOTE.md section 1.2). Code indices are 0-based: node k of the note is index k-1, direction d is d-1.
  E10: nodes 0..8 = A9 chain, alpha_i = e_i - e_{i+1}; node 9 = e_7 + e_8 + e_9 (0-based), attached to node 6.
  Twisted involution theta = Ad(diag eps) o omega.  s_i = character of diag(eps) on alpha_i.
  Fixed-point generators x_i = e_i - s_i f_i.  Generalised Berman relations:
      [x_i, x_j] = 0                if A_ij = 0,
      [x_i, [x_i, x_j]] = -s_i x_j  if A_ij = -1.
  Level zero: x_i -> E_{i,i+1} - s_i E_{i+1,i} in so(eta), eta = diag(eps).
  Spin representation of Y in so(eta): S(Y) = (1/4) sum_ab (Y eta)_ab Gamma^a Gamma^b, {Gamma^a, Gamma^b} = 2 eta^ab.
  Level one on the 32: x_9 -> (1/2) Gamma^7 Gamma^8 Gamma^9 (0-based directions).
The programme's gamma matrices are read from scripts/fst_check2.py with ast, as scripts/core_model_II.py does.
"""
import ast
import itertools
import pathlib
import sys

import numpy as np
import scipy.sparse as sp

sys.stdout.reconfigure(newline="\n")  # logs are written with LF line endings on Windows too

HERE = pathlib.Path(__file__).resolve().parent
SCRIPTS = HERE.parents[1] / "scripts"

s1 = np.array([[0, 1], [1, 0]], complex)
s2 = np.array([[0, -1j], [1j, 0]], complex)
s3 = np.array([[1, 0], [0, -1]], complex)
I2 = np.eye(2, dtype=complex)


def kr(*ms):
    out = np.array([[1.0 + 0j]])
    for m in ms:
        out = np.kron(out, m)
    return out


def comm(a, b):
    return a @ b - b @ a


def nrm(a):
    return float(np.max(np.abs(a))) if np.size(a) else 0.0


# ----------------------------------------------------------------------------------------------------------------
# The programme's Clifford module
# ----------------------------------------------------------------------------------------------------------------
def programme_gammas():
    """g6, g4 exactly as declared in scripts/fst_check2.py; Gamma, chi_+, chi_-, gamma_F as in fst_check2.py / Reading A."""
    ctx = dict(np=np, kr=kr, s1=s1, s2=s2, s3=s3, I2=I2)
    src = (SCRIPTS / "fst_check2.py").read_text(encoding="utf-8-sig")
    found = []
    for node in ast.parse(src).body:
        if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id in ("g6", "g4") for t in node.targets):
            exec(compile(ast.Module(body=[node], type_ignores=[]), "fst_check2_declarations", "exec"), ctx)
            found.append(node.targets[0].id)
    assert sorted(found) == ["g4", "g6"], found
    g6 = [np.array(g, complex) for g in ctx["g6"]]
    g4 = [np.array(g, complex) for g in ctx["g4"]]
    chi6 = 1j * g6[0] @ g6[1] @ g6[2] @ g6[3] @ g6[4] @ g6[5]
    chi4 = g4[0] @ g4[1] @ g4[2] @ g4[3]
    Gam = [np.kron(g, np.eye(4)) for g in g6] + [np.kron(chi6, g) for g in g4]
    chi_p = np.kron(chi6, np.eye(4))
    chi_m = np.kron(np.eye(8), chi4)
    gF = chi_p @ chi_m
    G = np.array([1] * 6 + [-1] * 4)
    return dict(g6=g6, g4=g4, chi6=chi6, chi4=chi4, Gam=Gam, chi_p=chi_p, chi_m=chi_m, gF=gF, G=G)


# ----------------------------------------------------------------------------------------------------------------
# E10 and the twisted involution
# ----------------------------------------------------------------------------------------------------------------
def e10():
    roots = np.zeros((10, 10), int)
    for i in range(9):
        roots[i, i], roots[i, i + 1] = 1, -1
    roots[9, 7:10] = 1
    Ginv = np.eye(10) - 1.0 / 9.0
    Af = roots @ Ginv @ roots.T
    A = np.rint(Af).astype(int)
    assert np.allclose(Af, A)
    return roots, A


def sign_character(eps, roots):
    """s_i = prod_a eps_a^{m_a} for alpha_i = sum_a m_a e_a (simple roots have |m_a| <= 1)."""
    return np.array([int(np.prod([eps[a] for a in range(10) if r[a] != 0])) for r in roots])


def placement(neg):
    """E10 directions in `neg` (0-based, 4 of them) -> V- gammas 6..9 in order; the others -> V+ gammas 0..5 in order."""
    neg = sorted(neg)
    pos = [d for d in range(10) if d not in neg]
    pi = [None] * 10
    for k, d in enumerate(pos):
        pi[d] = k
    for k, d in enumerate(neg):
        pi[d] = 6 + k
    eps = np.array([1 if pi[d] <= 5 else -1 for d in range(10)])
    return pi, eps


def vec_level0(s):
    """x_i (i = 0..8) in the defining 10-dim representation of so(eta)."""
    out = []
    for i in range(9):
        m = np.zeros((10, 10), complex)
        m[i, i + 1] = 1.0
        m[i + 1, i] = -s[i]
        out.append(m)
    return out


def K(a, b, eps):
    """Basis element K_ab = E_ab - eps_a eps_b E_ba of so(eta) (a rotation generator J_ab when eps_a = eps_b)."""
    m = np.zeros((10, 10), complex)
    m[a, b] = 1.0
    m[b, a] = -eps[a] * eps[b]
    return m


def spin(Y, Gp, eps):
    """S(Y) = (1/4) sum_ab (Y eta)_ab Gamma^a Gamma^b, with Gp[a] = Gamma^a in E10 direction order."""
    Ye = Y * eps[None, :]
    n = Gp[0].shape[0]
    out = np.zeros((n, n), complex)
    for a in range(10):
        for b in range(10):
            if a != b and Ye[a, b] != 0:
                out += 0.25 * Ye[a, b] * (Gp[a] @ Gp[b])
    return out


def generators_32(Gam, pi, eps):
    """The twisted K(E10) generators on S = C^32: level zero by bivectors, level one by the three-form."""
    Gp = [Gam[p] for p in pi]
    X = [0.5 * eps[i + 1] * (Gp[i] @ Gp[i + 1]) for i in range(9)]
    X.append(0.5 * (Gp[7] @ Gp[8] @ Gp[9]))
    return X, Gp


def berman_residuals(X, A, s):
    """max |[x_i,x_j]| over A_ij = 0 and max |[x_i,[x_i,x_j]] + s_i x_j| over A_ij = -1."""
    adj, nonadj = 0.0, 0.0
    for i in range(len(X)):
        for j in range(len(X)):
            if i == j:
                continue
            if A[i, j] == 0:
                nonadj = max(nonadj, nrm(comm(X[i], X[j])))
            elif A[i, j] == -1:
                adj = max(adj, nrm(comm(X[i], comm(X[i], X[j])) + s[i] * X[j]))
            else:
                raise ValueError("not simply laced")
    return adj, nonadj


# ----------------------------------------------------------------------------------------------------------------
# Linear algebra: null spaces, commutants, generated algebras
# ----------------------------------------------------------------------------------------------------------------
def null_space(M, tol=1e-9):
    """Orthonormal basis (columns) of ker M, by SVD; returns (basis, singular values)."""
    if M.shape[0] == 0:
        return np.eye(M.shape[1], dtype=complex), np.array([])
    if M.shape[0] > 4 * M.shape[1]:  # tall: work with the Gram matrix's square root via QR
        M = np.linalg.qr(M, mode="r")
    sv_only_v = M.shape[0] >= M.shape[1]
    u, sv, vh = np.linalg.svd(M, full_matrices=not sv_only_v)
    rank = int(np.sum(sv > tol * max(1.0, sv[0] if len(sv) else 1.0)))
    return vh[rank:].conj().T, sv


def commutant_dense(mats, tol=1e-9):
    """Commutant {C : [C, X] = 0 for all X} on C^n, n small. Row-major vec: [X, C] -> A vec(C), A = X(x)I - I(x)X^T,
    and A^H A = (X^H X)(x)I - X^H(x)X^T - X(x)Xbar + I(x)(Xbar X^T). Null space of sum_X A^H A by eigh.
    Returns (basis, (largest null eigenvalue, smallest non-null eigenvalue)) of sum A^H A."""
    n = mats[0].shape[0]
    I = np.eye(n)
    MhM = np.zeros((n * n, n * n), complex)
    for X in mats:
        Xh, Xb = X.conj().T, X.conj()
        MhM += np.kron(Xh @ X, I) - np.kron(Xh, X.T) - np.kron(X, Xb) + np.kron(I, Xb @ X.T)
    ev, V = np.linalg.eigh((MhM + MhM.conj().T) / 2)
    scale = max(1.0, ev[-1])
    k = int(np.sum(ev < tol * scale))
    basis = [V[:, j].reshape(n, n) for j in range(k)]
    gap = (ev[k - 1] if k else np.nan, ev[k] if k < len(ev) else np.nan)
    return basis, gap


def span_closure(gens, op, maxdim, tol=1e-8, real=False, seed_with=None):
    """Dimension of the span closed under b -> op(g, b) for g in gens, starting from seed_with (default gens).
    real=True works over R (vectors (Re, Im)). Gram-Schmidt against a preallocated orthonormal array."""
    def vec(m):
        v = m.ravel()
        return np.concatenate([v.real, v.imag]) if real else v.astype(complex)

    N = len(vec(gens[0]))
    Bm = np.zeros((maxdim, N), float if real else complex)
    mats = []

    def add(m):
        k = len(mats)
        v = vec(m)
        n0 = np.linalg.norm(v)
        if n0 == 0:
            return False
        for _ in range(2):
            if k:
                v = v - Bm[:k].T @ (Bm[:k].conj() @ v)
        nv = np.linalg.norm(v)
        if nv > tol * max(1.0, n0):
            Bm[k] = v / nv
            mats.append(m)
            return True
        return False

    queue = []
    for g in (seed_with if seed_with is not None else gens):
        if len(mats) < maxdim and add(g):
            queue.append(mats[-1])
    while queue and len(mats) < maxdim:
        b = queue.pop(0)
        for g in gens:
            c = op(g, b)
            if add(c):
                queue.append(mats[-1])
                if len(mats) >= maxdim:
                    break
    return len(mats), mats


def lie_closure_dim(gens, maxdim, real=False):
    return span_closure(gens, comm, maxdim, real=real)


def assoc_closure_dim(gens, maxdim):
    n = gens[0].shape[0]
    return span_closure(gens, lambda g, b: g @ b, maxdim, seed_with=[np.eye(n, dtype=complex)] + list(gens))


# ----------------------------------------------------------------------------------------------------------------
# Commutants of large representations by the weight-space method
# ----------------------------------------------------------------------------------------------------------------
def weight_spaces(torus, tol=1e-7, seed=11):
    """Simultaneous eigenspaces of commuting anti-Hermitian matrices. Returns (U, clusters, weights), U unitary,
    clusters = list of index arrays into the columns of U, weights[c] = tuple of eigenvalues (-i * torus_k)."""
    rng = np.random.default_rng(seed)
    r = rng.normal(size=len(torus)) + 0.37
    Hgen = sum(rk * T for rk, T in zip(r, torus))
    herm = 1j * Hgen
    assert nrm(herm - herm.conj().T) < 1e-10, "torus element is not anti-Hermitian"
    w, U = np.linalg.eigh(herm)
    clusters, start = [], 0
    for k in range(1, len(w) + 1):
        if k == len(w) or abs(w[k] - w[start]) > tol:
            clusters.append(np.arange(start, k))
            start = k
    weights = []
    for c in clusters:
        Uc = U[:, c]
        wt = []
        for T in torus:
            Tc = Uc.conj().T @ (-1j * T) @ Uc
            val = np.trace(Tc).real / len(c)
            assert nrm(Tc - val * np.eye(len(c))) < 1e-7, "torus not scalar on a cluster: weights not separated"
            wt.append(round(val * 4) / 4)
        weights.append(tuple(wt))
    return U, clusters, weights


def torus_commutant(gens, torus, tol=1e-8, extra_linear=None):
    """Commutant of `gens` (which must commute with... be generated together with `torus`) inside the algebra of
    operators block-diagonal on the joint weight spaces of `torus`. Returns list of operators (n x n)."""
    n = gens[0].shape[0]
    U, clusters, weights = weight_spaces(torus)
    dims = [len(c) for c in clusters]
    offs = np.concatenate([[0], np.cumsum([d * d for d in dims])])
    nunk = int(offs[-1])
    blocks_rows = []
    r0 = 0
    for X in gens:
        Xt = U.conj().T @ X @ U
        for a, ca in enumerate(clusters):
            for b, cb in enumerate(clusters):
                B = Xt[np.ix_(ca, cb)]
                if nrm(B) < 1e-12:
                    continue
                da, db = len(ca), len(cb)
                # row-major vec over (p, q) of C_a B - B C_b:  (I_da (x) B^T) vec C_a  -  (B (x) I_db) vec C_b
                left = sp.kron(sp.identity(da), sp.csr_matrix(B.T)).tocoo()
                right = sp.kron(sp.csr_matrix(B), sp.identity(db)).tocoo()
                blocks_rows.append((r0, offs[a], left, 1.0))
                blocks_rows.append((r0, offs[b], right, -1.0))
                r0 += da * db
    rows = np.concatenate([blk.row + r for (r, c, blk, sg) in blocks_rows]) if blocks_rows else np.zeros(0, int)
    cols = np.concatenate([blk.col + c for (r, c, blk, sg) in blocks_rows]) if blocks_rows else np.zeros(0, int)
    vals = np.concatenate([sg * blk.data for (r, c, blk, sg) in blocks_rows]) if blocks_rows else np.zeros(0)
    M = sp.coo_matrix((vals, (rows, cols)), shape=(r0, nunk)).tocsr()
    MhM = (M.conj().T @ M).toarray()
    ev, V = np.linalg.eigh(MhM)
    scale = max(1.0, ev[-1])
    null = V[:, ev < tol * scale]
    gap = (ev[ev < tol * scale].max() if null.shape[1] else np.nan, ev[ev >= tol * scale].min() if null.shape[1] < nunk else np.nan)
    ops = []
    for k in range(null.shape[1]):
        Cfull = np.zeros((n, n), complex)
        for a, ca in enumerate(clusters):
            da = len(ca)
            Cfull[np.ix_(ca, ca)] = null[offs[a]:offs[a + 1], k].reshape(da, da)
        ops.append(U @ Cfull @ U.conj().T)
    return ops, dict(unknowns=nunk, equations=r0, gap=gap, nclusters=len(clusters), maxdim=max(dims))


# ----------------------------------------------------------------------------------------------------------------
# Highest weights (branching) for subalgebras of so(eta) spanned by compact-plane Cartan elements
# ----------------------------------------------------------------------------------------------------------------
def root_vectors(sub_basis, planes, eps):
    """Positive root vectors (10x10, complexified) of the subalgebra spanned by sub_basis (10x10 matrices in so(eta)),
    with Cartan h_k = -i K_{plane k} (planes must be compact). Ordering: zeta = (2^-k), i.e. standard e_i +- e_j."""
    h = [-1j * K(a, b, eps) for (a, b) in planes]
    L = np.array([m.ravel() for m in sub_basis]).T  # columns
    pinv = np.linalg.pinv(L)
    ad = [pinv @ np.array([comm(hk, m).ravel() for m in sub_basis]).T for hk in h]
    rng = np.random.default_rng(5)
    r = rng.normal(size=len(h))
    w, V = np.linalg.eig(sum(rk * a for rk, a in zip(r, ad)))
    zeta = np.array([2.0 ** (-k) for k in range(len(h))])
    pos = []
    for k in range(V.shape[1]):
        Y = (L @ V[:, k]).reshape(10, 10)
        if nrm(Y) < 1e-12:
            continue
        alpha = []
        for hk in h:
            c = comm(hk, Y)
            idx = np.argmax(np.abs(Y))
            alpha.append((c.ravel()[idx] / Y.ravel()[idx]).real)
        alpha = np.array(alpha)
        if np.allclose(alpha, 0, atol=1e-8):
            continue
        assert all(nrm(comm(hk, Y) - ak * Y) < 1e-8 for hk, ak in zip(h, alpha)), "not a root vector"
        if alpha @ zeta > 0:
            pos.append((np.round(alpha, 6), Y))
    return h, pos


def highest_weights(rep, Q, sub_basis, planes, eps, tol=1e-8):
    """Highest weights (with multiplicities) of the subalgebra on the invariant subspace spanned by the orthonormal
    columns of Q. rep(Y) maps a 10x10 so(eta) element to the representation matrix."""
    h, pos = root_vectors(sub_basis, planes, eps)
    Ms = [Q.conj().T @ rep(Y) @ Q for (_, Y) in pos]
    M = np.vstack(Ms) if Ms else np.zeros((0, Q.shape[1]))
    N, _ = null_space(M, tol)
    if N.shape[1] == 0:
        return {}
    Hs = [N.conj().T @ (Q.conj().T @ rep(hk) @ Q) @ N for hk in h]
    rng = np.random.default_rng(7)
    r = rng.normal(size=len(Hs))
    w, V = np.linalg.eig(sum(rk * Hk for rk, Hk in zip(r, Hs)))
    out = {}
    for k in range(V.shape[1]):
        v = V[:, k]
        wt = tuple(round((np.vdot(v, Hk @ v) / np.vdot(v, v)).real * 2) / 2 for Hk in Hs)
        out[wt] = out.get(wt, 0) + 1
    return out


def weyl_dim_D(lam):
    n = len(lam)
    rho = np.arange(n - 1, -1, -1, dtype=float)
    a = np.array(lam, float) + rho
    num, den = 1.0, 1.0
    for i in range(n):
        for j in range(i + 1, n):
            num *= (a[i] ** 2 - a[j] ** 2)
            den *= (rho[i] ** 2 - rho[j] ** 2)
    return int(round(num / den))


def su4_label(m):
    """so(6) highest weight (m1,m2,m3) -> su(4) Dynkin labels [m2-m3, m1-m2, m2+m3]."""
    return (int(round(m[1] - m[2])), int(round(m[0] - m[1])), int(round(m[1] + m[2])))


def su4_dim(l):
    a, b, c = l
    return (a + 1) * (b + 1) * (c + 1) * (a + b + 2) * (b + c + 2) * (a + b + c + 3) // 12
