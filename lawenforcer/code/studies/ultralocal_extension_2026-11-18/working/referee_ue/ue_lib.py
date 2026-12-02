# Referee of Test UE: independent library.  py -3.11
# Module constructions written from scratch (light-cone frame k, l, e1, e2; exact rational matrices).
# The span / kernel computation is NOT the one of ue_test.py: here the kernel side is computed,
#   K = largest L-invariant subspace of  P (x) T + T (x) P   (s = n^2 - dim K),
# by the descending iteration K_{i+1} = { w in K_i : X w in K_i for the six generators X }, exact over QQ,
# and cross-checked in floating point by an orbit method with group elements exp(random Lie element).
import itertools
import numpy as np
import sympy as sp
from sympy import QQ
from sympy.polys.matrices import DomainMatrix

# ---------------------------------------------------------------- exact linear algebra helpers (QQ)
def dm(M):
    return DomainMatrix.from_Matrix(sp.Matrix(M)).convert_to(QQ)

def nullspace(M):
    """columns: basis of {x : M x = 0}; M a sympy Matrix (rational)."""
    M = sp.Matrix(M)
    if M.rows == 0:
        return sp.eye(M.cols)
    ns = dm(M).nullspace()            # rows span the nullspace
    out = ns.to_Matrix().T
    if out.cols == 0:
        return sp.zeros(M.cols, 0)
    return out

def colbasis(M):
    """columns: basis of the column space of M."""
    M = sp.Matrix(M)
    if M.cols == 0:
        return M
    r, piv = dm(M).rref()
    return M[:, list(piv)]

def rank(M):
    M = sp.Matrix(M)
    if M.cols == 0 or M.rows == 0:
        return 0
    return dm(M).rank()

def left_ann(M):
    """rows: basis of {y : y M = 0}."""
    return nullspace(sp.Matrix(M).T).T

def insub(v, M):
    """is every column of v in the column space of M?"""
    return rank(sp.Matrix.hstack(M, v)) == rank(M)

# ---------------------------------------------------------------- so(1,3) on V_1 in the frame k, l, e1, e2
eta = sp.Matrix([[0, 1, 0, 0], [1, 0, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]])
K_, L_, E1, E2 = 0, 1, 2, 3
def Xuv(u, v):
    M = sp.zeros(4, 4)
    for w in range(4):
        M[u, w] += eta[v, w]
        M[v, w] -= eta[u, w]
    return M
# order: H, J, N1, N2, Nbar1, Nbar2
PAIRS = [(K_, L_), (E1, E2), (K_, E1), (K_, E2), (L_, E1), (L_, E2)]
V1 = [Xuv(u, v) for (u, v) in PAIRS]

def structure_constants(G):
    n = len(G)
    A = sp.Matrix.hstack(*[g.reshape(g.rows * g.cols, 1) for g in G])
    c = {}
    for i in range(n):
        for j in range(n):
            com = (G[i] * G[j] - G[j] * G[i]).reshape(G[i].rows * G[i].cols, 1)
            sol = (A.T * A).inv() * A.T * com
            assert A * sol == com
            c[(i, j)] = sol
    return c
SC = structure_constants(V1)
def is_rep(G):
    for i in range(6):
        for j in range(6):
            com = G[i] * G[j] - G[j] * G[i]
            if com != sum((SC[(i, j)][m] * G[m] for m in range(6)), sp.zeros(*com.shape)):
                return False
    return True

# Sym^2 and Lambda^2: tensors as 4x4 component matrices t = sum t^{ab} f_a (x) f_b ; X.t = X t + t X^T
SPAIRS = [(a, b) for a in range(4) for b in range(a, 4)]
LPAIRS = [(a, b) for a in range(4) for b in range(a + 1, 4)]
def s_mat(c):
    m = sp.zeros(4, 4)
    for x, (a, b) in zip(c, SPAIRS):
        if a == b: m[a, a] += x
        else: m[a, b] += x; m[b, a] += x
    return m
def s_vec(m):
    return sp.Matrix([m[a, b] for (a, b) in SPAIRS])
def l_mat(c):
    m = sp.zeros(4, 4)
    for x, (a, b) in zip(c, LPAIRS):
        m[a, b] += x; m[b, a] -= x
    return m
def l_vec(m):
    return sp.Matrix([m[a, b] for (a, b) in LPAIRS])
def induced(G, tomat, tovec, d):
    out = []
    for Xm in G:
        cols = []
        for i in range(d):
            e = [0] * d; e[i] = 1
            t = tomat(e)
            cols.append(tovec(Xm * t + t * Xm.T))
        out.append(sp.Matrix.hstack(*cols))
    return out
S2 = induced(V1, s_mat, s_vec, 10)
L2 = induced(V1, l_mat, l_vec, 6)

# Majorana module: real 4x4 Gamma matrices with {Gamma_a, Gamma_b} = -2 eta_ab ; X_uv -> -(1/4)[Gamma_u, Gamma_v]
s1 = sp.Matrix([[0, 1], [1, 0]]); s3 = sp.Matrix([[1, 0], [0, -1]]); ep = sp.Matrix([[0, 1], [-1, 0]]); I2 = sp.eye(2)
kron = sp.kronecker_product
Gx, Gy, Gz, Gt = kron(s1, I2), kron(s3, I2), kron(ep, ep), kron(ep, s1)
GAM = [Gt + Gz, (Gt - Gz) / 2, Gx, Gy]
for a in range(4):
    for b in range(4):
        assert GAM[a] * GAM[b] + GAM[b] * GAM[a] == -2 * eta[a, b] * sp.eye(4)
MJ = [-(GAM[u] * GAM[v] - GAM[v] * GAM[u]) / 4 for (u, v) in PAIRS]
ONE = [sp.zeros(1, 1) for _ in range(6)]
assert is_rep(V1) and is_rep(S2) and is_rep(L2) and is_rep(MJ)

def dsum(*Gs):
    return [sp.diag(*[G[a] for G in Gs]) for a in range(6)]

class Module:
    def __init__(self, name, parts):
        # parts: list of (label, gens)
        self.name = name
        self.parts = parts
        self.G = dsum(*[g for _, g in parts])
        self.n = self.G[0].rows
        self.off = {}
        o = 0
        for lab, g in parts:
            self.off[lab] = (o, g[0].rows); o += g[0].rows
        self.Gf = [np.array(g.tolist(), dtype=float) for g in self.G]
    def emb(self, lab, v):
        o, d = self.off[lab]
        out = sp.zeros(self.n, 1)
        v = sp.Matrix(v)
        for i in range(d): out[o + i] = v[i]
        return out
    def weights(self):
        H = self.G[0]
        out = {}
        for a in [-2, sp.Rational(-3, 2), -1, sp.Rational(-1, 2), 0, sp.Rational(1, 2), 1, sp.Rational(3, 2), 2]:
            ns = nullspace(H - a * sp.eye(self.n))
            if ns.cols: out[sp.nsimplify(a)] = ns
        assert sum(m.cols for m in out.values()) == self.n
        return out
    def inv_sym_forms(self):
        n = self.n
        idx = [(i, j) for i in range(n) for j in range(i, n)]
        rows = []
        for Xm in self.G:
            for a in range(n):
                for b in range(n):
                    # (X^T B + B X)_{ab} = sum_c X[c,a] B[c,b] + B[a,c] X[c,b]
                    row = {}
                    for c in range(n):
                        if Xm[c, a] != 0:
                            key = (min(c, b), max(c, b)); row[key] = row.get(key, 0) + Xm[c, a]
                        if Xm[c, b] != 0:
                            key = (min(a, c), max(a, c)); row[key] = row.get(key, 0) + Xm[c, b]
                    if row: rows.append([row.get(k, 0) for k in idx])
        ns = nullspace(sp.Matrix(rows))
        out = []
        for j in range(ns.cols):
            B = sp.zeros(n, n)
            for x, (a, b) in zip(ns[:, j], idx):
                B[a, b] = x; B[b, a] = x
            out.append(B)
        return out
    def commutant(self):
        n = self.n
        rows = []
        for Xm in self.G:
            # X A - A X = 0 ; vec row-major A[i,j] -> i*n+j
            Mx = sp.kronecker_product(Xm, sp.eye(n)) - sp.kronecker_product(sp.eye(n), Xm.T)
            rows.append(Mx)
        ns = nullspace(sp.Matrix.vstack(*rows))
        return [ns[:, j].reshape(n, n) for j in range(ns.cols)]

def vS(m):   # symmetric tensor from component matrix (must be symmetric)
    m = sp.Matrix(m); assert m == m.T
    return s_vec(m)
def vL(m):
    m = sp.Matrix(m); assert m == -m.T
    return l_vec(m)
def f(a):
    v = sp.zeros(4, 1); v[a] = 1; return v
def odot(u, v):   # u (.) v = u (x) v + v (x) u
    return vS(u * v.T + v * u.T)
def wedge(u, v):
    return vL(u * v.T - v * u.T)
gS = vS(eta)      # the metric g = k(.)l - e1 e1 - e2 e2 as an element of Sym^2 (components eta^{ab} in the frame)

def G_lambda(lam):
    """Gram matrix of G_lambda(h,h') = tr(g^-1 h g^-1 h') + lam tr(g^-1 h) tr(g^-1 h') on Sym^2 in the basis SPAIRS."""
    B = sp.zeros(10, 10)
    bas = [s_mat([1 if i == j else 0 for i in range(10)]) for j in range(10)]
    for i in range(10):
        for j in range(10):
            B[i, j] = (bas[i] * eta * bas[j] * eta).trace() + lam * (bas[i] * eta).trace() * (bas[j] * eta).trace()
    return B
def L_metric():
    B = sp.zeros(6, 6)
    bas = [l_mat([1 if i == j else 0 for i in range(6)]) for j in range(6)]
    for i in range(6):
        for j in range(6):
            B[i, j] = sp.Rational(1, 2) * (bas[i] * eta * bas[j].T * eta).trace()
    return B
def L_hodge():
    B = sp.zeros(6, 6)
    bas = [l_mat([1 if i == j else 0 for i in range(6)]) for j in range(6)]
    for i in range(6):
        for j in range(6):
            x = 0
            for p in itertools.permutations(range(4)):
                x += sp.LeviCivita(*p) * bas[i][p[0], p[1]] * bas[j][p[2], p[3]]
            B[i, j] = sp.Rational(1, 4) * x
    return B

# ---------------------------------------------------------------- the kernel K and s
def second_tensor_gens(G):
    n = G[0].rows
    I = sp.eye(n)
    return [sp.kronecker_product(Xm, I) + sp.kronecker_product(I, Xm) for Xm in G]

_T2cache = {}
def T2(mod):
    if mod.name not in _T2cache:
        _T2cache[mod.name] = [DomainMatrix.from_Matrix(x).convert_to(QQ) for x in second_tensor_gens(mod.G)]
    return _T2cache[mod.name]

def W_of(P, n):
    """column basis of P (x) T + T (x) P inside T (x) T (index i*n+j)."""
    I = sp.eye(n)
    return colbasis(sp.Matrix.hstack(sp.kronecker_product(P, I), sp.kronecker_product(I, P)))

def kernel_exact(mod, P, gens=None, trace=False):
    """largest subspace of P(x)T + T(x)P invariant under the six generators (exact, QQ). Returns column basis."""
    n = mod.n
    X2 = T2(mod) if gens is None else gens
    Kb = dm(W_of(P, n))                      # n^2 x d
    dims = [Kb.shape[1]]
    while True:
        d = Kb.shape[1]
        if d == 0: break
        Ann = Kb.transpose().nullspace()      # rows y with y Kb = 0   ((n^2 - d) x n^2)
        blocks = [Ann * X * Kb for X in X2]
        M = blocks[0]
        for b in blocks[1:]:
            M = M.vstack(b)
        ns = M.nullspace()                    # rows c with M c = 0
        if ns.shape[0] == d: break
        if ns.shape[0] == 0:
            Kb = DomainMatrix.zeros((n * n, 0), QQ); dims.append(0); break
        Kb = Kb * ns.transpose()
        dims.append(Kb.shape[1])
    if trace: print('      descending dims:', dims)
    return Kb.to_Matrix()

def split_sym(Kb, n):
    """dims of the symmetric and antisymmetric parts of K (K is invariant under the flip iff they add up)."""
    if Kb.cols == 0: return 0, 0
    flip = sp.zeros(n * n, n * n)
    for i in range(n):
        for j in range(n):
            flip[j * n + i, i * n + j] = 1
    sym = nullspace((flip - sp.eye(n * n)) * Kb)
    asym = nullspace((flip + sp.eye(n * n)) * Kb)
    return sym.cols, asym.cols

def invariant_part(mod, Kb):
    """subspace of K killed by the six generators: returns column basis (in T (x) T)."""
    if Kb.cols == 0: return Kb
    X2 = second_tensor_gens(mod.G)
    ns = nullspace(sp.Matrix.vstack(*[x * Kb for x in X2]))
    return Kb * ns if ns.cols else sp.zeros(Kb.rows, 0)

# ---------------------------------------------------------------- floating point: orbit method
def expm(A):
    # scaling and squaring with Taylor (small matrices)
    nrm = np.linalg.norm(A, 2)
    j = max(0, int(np.ceil(np.log2(max(nrm, 1e-16)))) + 4)
    Bm = A / (2 ** j)
    out = np.eye(A.shape[0]); term = np.eye(A.shape[0])
    for i in range(1, 20):
        term = term @ Bm / i
        out = out + term
    for _ in range(j):
        out = out @ out
    return out

def s_orbit_float(mod, P, rng, nk=70, scale=0.9, sym=False):
    """rank of span{ c (x) c' : c, c' in Ann(g P) } over nk random group elements g. Returns (s, gap ratio pair)."""
    n = mod.n
    Pf = np.array(sp.Matrix(P).tolist(), dtype=float) if not isinstance(P, np.ndarray) else P
    rows = []
    for t in range(nk):
        co = rng.normal(size=6) * scale
        g = expm(sum(c * Xm for c, Xm in zip(co, mod.Gf)))
        Pg = g @ Pf
        u, sv, vt = np.linalg.svd(Pg.T)
        r = int((sv > 1e-10 * sv[0]).sum())
        C = vt[r:]                      # covectors annihilating g P
        C = C / np.linalg.norm(C, axis=1)[:, None]
        for a in range(C.shape[0]):
            for b in range(C.shape[0]):
                rows.append(np.outer(C[a], C[b]).ravel())
    A = np.array(rows)
    sv = np.linalg.svd(A, compute_uv=False)
    sv = sv / sv[0]
    # largest gap
    logs = np.log10(np.maximum(sv, 1e-300))
    gaps = logs[:-1] - logs[1:]
    cand = [i for i in range(len(sv) - 1) if sv[i + 1] < 1e-9]
    if not cand:
        return len(sv), (sv[-1], 0.0)
    i = cand[0]
    return i + 1, (sv[i], sv[i + 1])

def kernel_float(mod, Pf, tol=1e-8):
    """float version of the descending iteration; returns dim K and an orthonormal basis."""
    n = mod.n
    I = np.eye(n)
    W = np.hstack([np.kron(Pf, I), np.kron(I, Pf)])
    u, sv, vt = np.linalg.svd(W, full_matrices=False)
    Kb = u[:, sv > tol * sv[0]]
    X2 = [np.kron(Xm, I) + np.kron(I, Xm) for Xm in mod.Gf[4:]]   # only the two lowering generators can fail
    X2 += [np.kron(Xm, I) + np.kron(I, Xm) for Xm in mod.Gf[:4]]
    while Kb.shape[1] > 0:
        d = Kb.shape[1]
        proj = np.eye(n * n) - Kb @ Kb.T
        M = np.vstack([proj @ (Xm @ Kb) for Xm in X2])
        u, sv, vt = np.linalg.svd(M, full_matrices=True)
        r = int((sv > tol * max(1.0, sv[0])).sum()) if sv.size else 0
        if r == 0: break
        Kb = Kb @ vt[r:].T
        if Kb.shape[1] == 0: break
        q, _ = np.linalg.qr(Kb); Kb = q
    return Kb.shape[1], Kb

def tofloat(M):
    return np.array(sp.Matrix(M).tolist(), dtype=float)

def sig(Mx, tol=1e-9):
    ev = np.linalg.eigvalsh((Mx + Mx.T) / 2)
    sc = max(1.0, np.abs(ev).max())
    return int((ev > tol * sc).sum()), int((ev < -tol * sc).sum())

def admissible_float(mod, Bf, Pf, tol=1e-8):
    """returns dict: dim, p-invariant, null, quotient signature, signature of B."""
    r = np.linalg.matrix_rank(Pf, tol=1e-9)
    inv = all(np.linalg.matrix_rank(np.hstack([Pf, Xm @ Pf]), tol=1e-7) == r for Xm in mod.Gf[:4])
    null = np.abs(Pf.T @ Bf @ Pf).max() < tol * max(1.0, np.abs(Bf).max()) * max(1.0, np.abs(Pf).max()) ** 2
    u, sv, vt = np.linalg.svd(Pf.T @ Bf)
    rr = int((sv > 1e-10 * sv[0]).sum())
    Pperp = vt[rr:].T
    q = sig(Pperp.T @ Bf @ Pperp, 1e-7)
    return dict(dim=r, inv=inv, null=bool(null), quot=q, sigB=sig(Bf))
