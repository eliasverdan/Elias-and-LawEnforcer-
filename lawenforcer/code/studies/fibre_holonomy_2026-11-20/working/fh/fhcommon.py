# Scoping FH: shared infrastructure (own code; nothing imported from Test MAS).
# Conventions (fixed here, before any run):
#   F = nondegenerate symmetric n x n matrices g of a given signature; chart coordinates = entries g_ij, i <= j.
#   Tangent vector h (symmetric matrix); A = g^-1 h.  At the base point g = eta, m = {A : eta A symmetric}.
#   G_lam(h,h') = tr(A A') + lam trA trA'  (S8 Def. dewitt);  densitised metric  |det g|^s G_lam.
#   (a ^ b) w = G(b,w) a - G(a,w) b ;  R0(A,B) = A ^ B  (curvature +1:  R0(A,B)C = G(B,C)A - G(A,C)B).
#   Riemann:  R(X,Y)Z = nabla_X nabla_Y Z - nabla_Y nabla_X Z - nabla_[X,Y] Z.
#   Algebraic (Nomizu) formula at the base point, in A-labels (tangent h = eta A corresponds to X = -A/2 in m):
#     R(A,B) = [Lam(A), Lam(B)] - (1/4) ad[A,B],
#     Lam(A)B = (s/2) ( trA B + trB A - G(A,B) 1/(1+n lam) )   (conformal change e^{2f}, f = (s/2) log|det g|).
import itertools
import numpy as np


def sym_basis(n):
    out, idx = [], []
    for i in range(n):
        for j in range(i, n):
            s = np.zeros((n, n))
            s[i, j] = s[j, i] = 1.0
            out.append(s)
            idx.append((i, j))
    return out, idx


class Fibre:
    """algebra at a point g (default eta) of the space of metrics on R^n"""

    def __init__(self, g, lam):
        self.g = np.array(g, dtype=float)
        self.n = self.g.shape[0]
        self.gi = np.linalg.inv(self.g)
        self.lam = lam
        self.SB, self.IDX = sym_basis(self.n)
        self.N = len(self.SB)
        self.GM = np.array([[self.G(a, b) for b in self.SB] for a in self.SB])
        self.unit = self.vec(self.g)  # the homothety / conformal direction h = g (A = 1)

    def vec(self, h):
        return np.array([h[i, j] for (i, j) in self.IDX])

    def mat(self, v):
        h = np.zeros((self.n, self.n))
        for c, (i, j) in zip(v, self.IDX):
            h[i, j] = c
            h[j, i] = c
        return h

    def G(self, h, k):
        A, B = self.gi @ h, self.gi @ k
        return np.trace(A @ B) + self.lam * np.trace(A) * np.trace(B)

    def tr(self, v):
        return np.trace(self.gi @ self.mat(v))

    def traceless(self, v):
        return v - (self.tr(v) / self.n) * self.unit

    def wedge(self, a, b):
        return np.outer(a, self.GM @ b) - np.outer(b, self.GM @ a)

    def op_from_A(self, f):
        """matrix on coordinates of the map h -> g f(g^-1 h)"""
        return np.array([self.vec(self.g @ f(self.gi @ s)) for s in self.SB]).T

    def ad(self, X):
        """X in gl(n) acting on A = g^-1 h by commutator"""
        return self.op_from_A(lambda A: X @ A - A @ X)

    def Lam(self, a, s):
        """LC(|det g|^s G_lam) minus canonical connection, as a matrix; a = coordinates of h"""
        tra = self.tr(a)
        M = (s / 2.0) * tra * np.eye(self.N)
        M += (s / 2.0) * np.outer(a, [self.tr(self.vec(sb)) for sb in self.SB])
        M -= (s / 2.0) / (1.0 + self.n * self.lam) * np.outer(self.unit, self.GM @ a)
        return M

    def Rsym(self, a, b):
        A, B = self.gi @ self.mat(a), self.gi @ self.mat(b)
        return -0.25 * self.ad(A @ B - B @ A)

    def R(self, a, b, s):
        La, Lb = self.Lam(a, s), self.Lam(b, s)
        return La @ Lb - Lb @ La + self.Rsym(a, b)

    def kappa(self, s):
        return -self.n * s * s / (4.0 * (1.0 + self.n * self.lam))

    def Rformula(self, a, b, s):
        return self.Rsym(a, b) + self.kappa(s) * self.wedge(self.traceless(a), self.traceless(b))


def span_basis(mats, tol=1e-8):
    M = np.array([np.asarray(m).ravel() for m in mats])
    if M.size == 0:
        return np.zeros((0, 1))
    u, sv, vt = np.linalg.svd(M, full_matrices=False)
    if sv.size == 0 or sv[0] < 1e-300:
        return np.zeros((0, M.shape[1]))
    r = int((sv > tol * sv[0]).sum())
    return vt[:r]


def lie_closure(mats, tol=1e-8, derivs=None, maxdim=None):
    n = mats[0].shape[0]
    B = span_basis(mats, tol)
    while True:
        cur = [b.reshape(n, n) for b in B]
        new = list(cur)
        for a, b in itertools.combinations(cur, 2):
            new.append(a @ b - b @ a)
        if derivs:
            for D in derivs:
                for a in cur:
                    new.append(D @ a - a @ D)
        B2 = span_basis(new, tol)
        if B2.shape[0] == B.shape[0] or (maxdim and B2.shape[0] >= maxdim):
            return B2.shape[0], [b.reshape(n, n) for b in B2]
        B = B2


def dim_span(mats, tol=1e-8):
    return span_basis(mats, tol).shape[0]


# ---------------- chart geometry (independent of the algebraic formula) ----------------
def chart_metric_and_d(x, n, lam, s):
    """densitised DeWitt metric in the chart g_ij and its exact first derivatives"""
    SB, IDX = sym_basis(n)
    N = len(SB)
    g = np.zeros((n, n))
    for c, (i, j) in zip(x, IDX):
        g[i, j] = c
        g[j, i] = c
    gi = np.linalg.inv(g)
    D = abs(np.linalg.det(g)) ** s
    Ms = [gi @ sb for sb in SB]
    t1 = np.array([np.trace(m) for m in Ms])
    T2 = np.array([[np.trace(a @ b) for b in Ms] for a in Ms])
    G0 = T2 + lam * np.outer(t1, t1)
    T3 = np.einsum('kab,ibc,jca->kij', np.array(Ms), np.array(Ms), np.array(Ms))  # tr(Mk Mi Mj)
    dG = np.zeros((N, N, N))  # dG[k,i,j] = d_k G_ij
    for k in range(N):
        dG[k] = D * (s * t1[k] * G0 - T3[k] - T3[k].T - lam * (np.outer(T2[k], t1) + np.outer(t1, T2[k])))
    return D * G0, dG


def christoffel(G, dG):
    Gi = np.linalg.inv(G)
    # Gamma^l_ij = 1/2 G^lm (d_i G_mj + d_j G_mi - d_m G_ij)
    t = np.einsum('imj->mij', dG) + np.einsum('jmi->mij', dG) - dG
    return 0.5 * np.einsum('lm,mij->lij', Gi, t)


def riemann_from_gamma(gamma_fn, x, eps=2e-3):
    """R[l,k,i,j] = (R(d_i,d_j) d_k)^l ; d Gamma by 4th-order central differences"""
    x = np.array(x, dtype=float)
    N = x.size
    Gm = gamma_fn(x)
    dGm = np.zeros((N,) + Gm.shape)
    for i in range(N):
        e = np.zeros(N)
        e[i] = eps
        dGm[i] = (-gamma_fn(x + 2 * e) + 8 * gamma_fn(x + e) - 8 * gamma_fn(x - e) + gamma_fn(x - 2 * e)) / (12 * eps)
    R = (np.einsum('iljk->lkij', dGm) - np.einsum('jlik->lkij', dGm)
         + np.einsum('lim,mjk->lkij', Gm, Gm) - np.einsum('ljm,mik->lkij', Gm, Gm))
    return R


def gamma_generic(metric_fn, x, eps=1e-4):
    x = np.array(x, dtype=float)
    N = x.size
    dG = np.zeros((N, N, N))
    for k in range(N):
        e = np.zeros(N)
        e[k] = eps
        dG[k] = (-metric_fn(x + 2 * e) + 8 * metric_fn(x + e) - 8 * metric_fn(x - e) + metric_fn(x - 2 * e)) / (12 * eps)
    return christoffel(metric_fn(x), dG)


def lorentz_gens(eta):
    n = eta.shape[0]
    gens = []
    for i in range(n):
        for j in range(i + 1, n):
            a = np.zeros((n, n))
            a[i, j] = 1.0
            a[j, i] = -1.0
            gens.append(eta @ a)  # eta X antisymmetric
    return gens
