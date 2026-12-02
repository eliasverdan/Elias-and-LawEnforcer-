"""cen_lie.py -- irreducible representations of simple Lie algebras from the Cartan matrix and a dominant highest weight.

Conventions (Bourbaki numbering, 0-based in the code):
  A[i][j] = <alpha_i, alpha_j^vee> = 2 (alpha_i, alpha_j)/(alpha_j, alpha_j);  long roots have (alpha, alpha) = 2.
  Weights are tuples of Dynkin labels  mu_i = <mu, alpha_i^vee>;  alpha_i has Dynkin labels A[i][:].
  Chevalley generators  [e_i, f_j] = delta_ij h_i,  f_i = e_i^dagger (unitary matrices, real entries).
Construction: weight spaces by depth; the Gram matrix of the vectors f_i u (u in the previous level) follows from
  <f_i u, f_j w> = <u, f_j e_i w> + delta_ij <u, h_i w>;  eigen-decomposition gives an orthonormal basis of each weight space.
The Hermitian generators T_a are orthonormal in the trace form, tr T_a T_b = kappa delta_ab with
  kappa = dim V * C_V / dim G,  C_V = (lambda, lambda + 2 rho),  so that  sum_a T_a T_a = C_V  and  C_A = (theta, theta + 2 rho) = 2 h^vee.
"""
from fractions import Fraction
import numpy as np
import scipy.sparse as sp


def cartan(typ, n):
    A = [[2 if i == j else 0 for j in range(n)] for i in range(n)]

    def link(i, j, aij=-1, aji=-1):
        A[i][j] = aij
        A[j][i] = aji
    if typ == 'A':
        for i in range(n - 1):
            link(i, i + 1)
    elif typ == 'B':
        for i in range(n - 1):
            link(i, i + 1)
        if n >= 2:
            link(n - 2, n - 1, -2, -1)
    elif typ == 'C':
        for i in range(n - 1):
            link(i, i + 1)
        if n >= 2:
            link(n - 2, n - 1, -1, -2)
    elif typ == 'D':
        for i in range(n - 2):
            link(i, i + 1)
        link(n - 3, n - 1)
    elif typ == 'E':
        assert n in (6, 7, 8)
        link(0, 2); link(1, 3)
        for i in range(2, n - 1):
            link(i, i + 1)
    elif typ == 'F':
        assert n == 4
        link(0, 1); link(1, 2, -2, -1); link(2, 3)
    elif typ == 'G':
        assert n == 2
        link(0, 1, -1, -3)
    else:
        raise ValueError(typ)
    return A


class RootSystem:
    def __init__(self, typ, n):
        self.typ, self.n = typ, n
        self.A = cartan(typ, n)
        A = self.A
        # D_j = (alpha_j, alpha_j)/2 from A_ij D_j = A_ji D_i
        D = [None] * n
        D[0] = Fraction(1)
        todo = [0]
        while todo:
            i = todo.pop()
            for j in range(n):
                if i != j and A[i][j] != 0 and D[j] is None:
                    D[j] = D[i] * Fraction(A[j][i], A[i][j])
                    todo.append(j)
        mx = max(D)
        self.D = [x / mx for x in D]
        # (omega_i, omega_k) = [D A^{-T}]_ik : solve exactly
        Af = [[Fraction(A[i][j]) for j in range(n)] for i in range(n)]
        self.Ainv = _inv(Af)
        # G = D * Ainv^T  -> G[i][k] = D_i * Ainv[k][i]
        self.G = [[self.D[i] * self.Ainv[k][i] for k in range(n)] for i in range(n)]
        self.posroots = self._positive_roots()
        self.npos = len(self.posroots)
        self.dimG = n + 2 * self.npos
        self.rho = tuple([1] * n)
        self.theta_coef = self.posroots[-1]                       # highest root (simple-root coordinates)
        self.theta = tuple(sum(self.theta_coef[i] * A[i][j] for i in range(n)) for j in range(n))
        self.CA = self.casimir(self.theta)
        assert self.ip(self.theta, self.theta) == 2

    def _positive_roots(self):
        n, A = self.n, self.A
        roots = [tuple(1 if i == j else 0 for j in range(n)) for i in range(n)]
        rset = set(roots)
        k = 0
        while k < len(roots):
            b = roots[k]
            k += 1
            for i in range(n):
                # p = largest integer with b - p alpha_i a root (or zero)
                p = 0
                c = list(b)
                while True:
                    c[i] -= 1
                    if tuple(c) in rset:
                        p += 1
                    else:
                        break
                pairing = sum(b[j] * A[j][i] for j in range(n))
                q = p - pairing
                if q > 0:
                    new = list(b); new[i] += 1; new = tuple(new)
                    if new not in rset:
                        rset.add(new); roots.append(new)
        roots.sort(key=lambda r: (sum(r), r))
        return roots

    def ip(self, lam, mu):
        """inner product of two weights given by Dynkin labels"""
        n = self.n
        return sum(Fraction(lam[i]) * self.G[i][k] * Fraction(mu[k]) for i in range(n) for k in range(n))

    def casimir(self, lam):
        lp = tuple(l + 2 for l in lam)
        return self.ip(lam, lp)

    def weyl_dim(self, lam):
        num, den = Fraction(1), Fraction(1)
        for b in self.posroots:
            num *= sum((lam[j] + 1) * b[j] * self.D[j] for j in range(self.n))
            den *= sum(b[j] * self.D[j] for j in range(self.n))
        r = num / den
        assert r.denominator == 1
        return int(r)


def _inv(M):
    n = len(M)
    a = [row[:] + [Fraction(int(i == j)) for j in range(n)] for i, row in enumerate(M)]
    for c in range(n):
        piv = next(r for r in range(c, n) if a[r][c] != 0)
        a[c], a[piv] = a[piv], a[c]
        pv = a[c][c]
        a[c] = [x / pv for x in a[c]]
        for r in range(n):
            if r != c and a[r][c] != 0:
                fac = a[r][c]
                a[r] = [x - fac * y for x, y in zip(a[r], a[c])]
    return [row[n:] for row in a]


def build_rep(rs, lam, tol=1e-8, verbose=False):
    """Returns dict with sparse Chevalley generators and Hermitian basis of the irrep with highest weight lam."""
    A, n = rs.A, rs.n
    lam = tuple(int(x) for x in lam)
    wts = {lam: (0, 1)}
    order = [lam]
    Fb = {}
    level = [lam]
    dim = 1
    depth = 0
    while level:
        cand = {}
        for nu in level:
            for i in range(n):
                if True:
                    mu = tuple(nu[j] - A[i][j] for j in range(n))
                    cand.setdefault(mu, []).append((i, nu))
        newlevel = []
        for mu, lst in cand.items():
            sizes = [wts[nu][1] for (_, nu) in lst]
            offs = np.concatenate([[0], np.cumsum(sizes)])
            tot = int(offs[-1])
            G = np.zeros((tot, tot))
            for a, (i, nu) in enumerate(lst):
                for b, (j, nup) in enumerate(lst):
                    up = tuple(nup[k] + A[i][k] for k in range(n))
                    blk = None
                    if (j, up) in Fb and (i, up) in Fb:
                        blk = Fb[(j, up)] @ Fb[(i, up)].T
                    if a == b:
                        e = nu[i] * np.eye(sizes[a])
                        blk = e if blk is None else blk + e
                    if blk is not None:
                        G[offs[a]:offs[a + 1], offs[b]:offs[b + 1]] = blk
            G = 0.5 * (G + G.T)
            w, U = np.linalg.eigh(G)
            keep = w > tol
            if w.min() < -1e-7:
                raise RuntimeError(f'negative Gram eigenvalue {w.min()} at weight {mu}')
            if not keep.any():
                continue
            m = int(keep.sum())
            wts[mu] = (dim, m)
            dim += m
            order.append(mu)
            newlevel.append(mu)
            B = np.sqrt(w[keep])[:, None] * U[:, keep].T               # (m, tot)
            for a, (i, nu) in enumerate(lst):
                Fb[(i, nu)] = B[:, offs[a]:offs[a + 1]]
        level = newlevel
        if level:
            depth += 1
    d = dim
    dW = rs.weyl_dim(lam)
    if d != dW:
        raise RuntimeError(f'dimension {d} != Weyl dimension {dW}')
    # global sparse matrices
    F = []
    for i in range(n):
        rows, cols, vals = [], [], []
        for (ii, nu), blk in Fb.items():
            if ii != i:
                continue
            mu = tuple(nu[j] - A[i][j] for j in range(n))
            r0, c0 = wts[mu][0], wts[nu][0]
            rr, cc = np.nonzero(np.abs(blk) > 1e-13)
            rows += list(r0 + rr); cols += list(c0 + cc); vals += list(blk[rr, cc])
        F.append(sp.csr_matrix((vals, (rows, cols)), shape=(d, d)))
    E = [f.T.tocsr() for f in F]
    wvec = np.zeros((d, n), dtype=int)
    for mu, (o, m) in wts.items():
        wvec[o:o + m] = mu
    # Chevalley check: [e_i, f_j] = delta_ij h_i
    err = 0.0
    for i in range(n):
        for j in range(n):
            C = (E[i] @ F[j] - F[j] @ E[i])
            if i == j:
                C = C - sp.diags(wvec[:, i].astype(float))
            if C.nnz:
                err = max(err, np.abs(C.data).max())
    # root vectors
    idx = {r: k for k, r in enumerate(rs.posroots)}
    Eb = [None] * rs.npos
    for k, b in enumerate(rs.posroots):
        if sum(b) == 1:
            Eb[k] = E[b.index(1)]
            continue
        for i in range(n):
            c = list(b); c[i] -= 1; c = tuple(c)
            if c in idx:
                Eb[k] = (E[i] @ Eb[idx[c]] - Eb[idx[c]] @ E[i]).tocsr()
                break
        assert Eb[k] is not None and Eb[k].nnz > 0
    CV = rs.casimir(lam)
    kappa = float(d * CV / rs.dimG)
    Ts = []
    # Cartan part: orthonormalise h_i in the trace form
    Hm = wvec.astype(float)                                        # (d, n)
    K = Hm.T @ Hm
    L = np.linalg.cholesky(K)
    Hc = np.linalg.solve(L, Hm.T) * np.sqrt(kappa)                 # rows: orthonormal Cartan generators (diagonals)
    for r in range(n):
        Ts.append(sp.diags(Hc[r]).astype(complex).tocsr())
    for k in range(rs.npos):
        e = Eb[k]
        nrm2 = float((e.multiply(e)).sum())
        s = np.sqrt(kappa / (2 * nrm2))
        Ts.append(((e + e.T) * s).astype(complex).tocsr())
        Ts.append(((e - e.T) * (-1j * s)).tocsr())
    hw = np.zeros(d, complex); hw[0] = 1.0
    low = order[-1]
    selfconj = (tuple(-x for x in lam) == low)
    reality = 'complex'
    if selfconj:
        reality = 'real' if depth % 2 == 0 else 'pseudoreal'
    return dict(rs=rs, lam=lam, d=d, Ts=Ts, hw=hw, wvec=wvec, CV=CV, CA=rs.CA, kappa=kappa, lam2=rs.ip(lam, lam),
                chev_err=err, depth=depth, reality=reality, E=E, F=F, cartan_diag=Hc)


def check_rep(rep, npairs=6, seed=0):
    """Casimir check and commutator closure (with the dimension of the algebra)."""
    Ts, d = rep['Ts'], rep['d']
    kappa = rep['kappa']
    Cas = sum((T @ T) for T in Ts)
    cas_err = abs(Cas - float(rep['CV']) * sp.identity(d)).max()
    nG = len(Ts)
    R = sp.vstack([sp.csr_matrix(T.T.reshape((1, d * d))) for T in Ts]).tocsr()        # rows vec(T_c^T)
    gram = (R @ R.conj().T).toarray() if False else None
    rng = np.random.default_rng(seed)
    clo = 0.0
    CAnum = None
    for t in range(npairs):
        a, b = rng.choice(nG, 2, replace=False)
        C = (Ts[a] @ Ts[b] - Ts[b] @ Ts[a]).tocsr()
        # coefficients f_abc = -i tr(C T_c)/kappa
        fc = np.array([(-1j) * (C.multiply(T.T)).sum() / kappa for T in Ts])
        rec = sum((1j * fc[c]) * Ts[c] for c in range(nG) if abs(fc[c]) > 1e-12)
        diff = C - rec if not np.isscalar(rec) else C
        clo = max(clo, abs(diff).max() if diff.nnz else 0.0)
    return dict(cas_err=float(cas_err), closure_err=float(clo), nG=nG)


def structure_constants(Ts, kappa):
    """f_abc with [T_a, T_b] = i f_abc T_c (dense array nG^3)."""
    nG = len(Ts)
    d = Ts[0].shape[0]
    R = sp.vstack([sp.csr_matrix(T.T.reshape((1, d * d))) for T in Ts]).tocsr()
    f = np.zeros((nG, nG, nG))
    for a in range(nG):
        for b in range(a + 1, nG):
            C = (Ts[a] @ Ts[b] - Ts[b] @ Ts[a]).tocsr()
            if C.nnz == 0:
                continue
            v = R @ C.reshape((d * d, 1)).tocsc()
            fab = np.real(-1j * np.asarray(v.todense()).ravel()) / kappa
            f[a, b] = fab
            f[b, a] = -fab
    return f


GROUPS = {}


def group(typ, n):
    key = (typ, n)
    if key not in GROUPS:
        GROUPS[key] = RootSystem(typ, n)
    return GROUPS[key]


if __name__ == '__main__':
    import time
    tests = [('A', 1, (2,)), ('A', 2, (1, 1)), ('A', 4, (0, 1, 0, 0)), ('A', 4, (1, 0, 1, 0)), ('A', 4, (0, 1, 1, 0)),
             ('B', 3, (0, 0, 1)), ('C', 2, (1, 1)), ('C', 3, (0, 0, 1)), ('G', 2, (1, 0)), ('G', 2, (0, 1)), ('G', 2, (2, 0)),
             ('D', 5, (0, 0, 0, 0, 1)), ('D', 5, (0, 0, 0, 0, 2)), ('D', 5, (1, 0, 0, 1, 0)), ('D', 5, (0, 0, 0, 1, 1)),
             ('E', 6, (1, 0, 0, 0, 0, 0)), ('E', 6, (0, 1, 0, 0, 0, 0)), ('F', 4, (0, 0, 0, 1))]
    for typ, n, lam in tests:
        t0 = time.time()
        rs = group(typ, n)
        rep = build_rep(rs, lam)
        ck = check_rep(rep)
        print(f'{typ}{n} {lam}: dim {rep["d"]} dimG {rs.dimG} C_V {rep["CV"]} C_A {rs.CA} |lam|^2 {rep["lam2"]} {rep["reality"]} '
              f'chev {rep["chev_err"]:.1e} cas {ck["cas_err"]:.1e} clo {ck["closure_err"]:.1e}  ({time.time() - t0:.1f}s)')
