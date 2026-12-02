# oc_common.py  (Scoping OC, 20 Nov 2026, main session) -- shared definitions; no output of its own.
# Conventions: signature (+,-,-,-), eta = diag(1,-1,-1,-1); u unit timelike, g(u,u) = +1; w = g(u,.) (covector).
# V = Sym^2 T*: symmetric 4x4 matrices W (covariant). Basis E_A, A = 0..9: E_aa = e_a e_a^T, E_ab = e_a e_b^T + e_b e_a^T.
# An endomorphism X of TX, (X)^c_a, acts on covariant 2-tensors by rho(X) W = -(X^T W + W X).
# Fibre metric G^{(s,lam)}_g(h,k) = |det g|^s [tr(g^-1 h g^-1 k) + lam tr(g^-1 h) tr(g^-1 k)].
# The pulled-back connection along the section g(x), for a torsion-free background connection nabla-bar on TX:
#     D_mu W = nabla-bar_mu W + Gamma^F_{g(x)}(nabla-bar_mu g, W)                                   (DEFINITION)
# Claimed closed form, with nabla = LC(g), nabla-bar = LC(g - c w (x) w):
#     D_mu = nabla_mu + rho(Omega_mu) + t (nabla-bar_mu g ^ g),  Omega = g-antisymmetric part of S = Gbar - Gamma,
#     t = s/(2(1+4 lam)), (a ^ b) W = G_lam(b,W) a - G_lam(a,W) b, nabla-bar_mu g = c (w (x) nb_mu w + nb_mu w (x) w).
import itertools
import numpy as np

ETA = np.diag([1.0, -1.0, -1.0, -1.0])
PAIRS = [(a, a) for a in range(4)] + [(a, b) for a in range(4) for b in range(a + 1, 4)]


def Ebasis():
    out = []
    for (a, b) in PAIRS:
        m = np.zeros((4, 4))
        if a == b:
            m[a, a] = 1.0
        else:
            m[a, b] = m[b, a] = 1.0
        out.append(m)
    return out


EB = Ebasis()


def vec(W):
    """coordinates of a symmetric matrix in the basis EB"""
    return np.array([W[a, b] for (a, b) in PAIRS])


def mat(c):
    return sum(ci * Ei for ci, Ei in zip(c, EB))


def opmat(f):
    """10x10 matrix (column convention) of a linear map f on symmetric matrices"""
    return np.array([vec(f(E)) for E in EB]).T


def Gform(g, h, k, lam, s=0.0):
    gi = np.linalg.inv(g)
    A = gi @ h
    B = gi @ k
    val = np.trace(A @ B) + lam * np.trace(A) * np.trace(B)
    if s != 0.0:
        val = val * (-np.linalg.det(g)) ** s       # det g < 0 for a Lorentzian g
    return val


def Gmatrix(g, lam, s=0.0):
    return np.array([[Gform(g, Ea, Eb, lam, s) for Eb in EB] for Ea in EB])


def christoffel_fibre_numeric(g, lam, s, d=1e-4):
    """Gamma^A_{BC} of the fibre metric at g, Koszul formula, 4th-order finite differences in the 10 coordinates.
    Independent of the closed form below."""
    def Gm(c):
        return Gmatrix(mat(c), lam, s)
    c0 = vec(g)
    dG = np.zeros((10, 10, 10))   # dG[D] = d G_{..} / d c_D
    for D in range(10):
        e = np.zeros(10)
        e[D] = d
        dG[D] = (-Gm(c0 + 2 * e) + 8 * Gm(c0 + e) - 8 * Gm(c0 - e) + Gm(c0 - 2 * e)) / (12 * d)
    Gi = np.linalg.inv(Gm(c0))
    Gam = np.zeros((10, 10, 10))
    for A in range(10):
        for B in range(10):
            for C in range(10):
                Gam[A, B, C] = 0.5 * sum(Gi[A, D] * (dG[B][D, C] + dG[C][D, B] - dG[D][B, C]) for D in range(10))
    return Gam


def christoffel_fibre_closed(g, h, k, lam, s):
    """closed form: Gamma(h,k) = -1/2 (h g^-1 k + k g^-1 h) + (s/2)[tr(g^-1 h) k + tr(g^-1 k) h]
    - s/(2(1+4 lam)) G_lam(h,k) g"""
    gi = np.linalg.inv(g)
    out = -0.5 * (h @ gi @ k + k @ gi @ h)
    if s != 0.0:
        out = out + 0.5 * s * (np.trace(gi @ h) * k + np.trace(gi @ k) * h)
        out = out - s / (2 * (1 + 4 * lam)) * Gform(g, h, k, lam) * g
    return out


def rho(X):
    return opmat(lambda W: -(X.T @ W + W @ X))


def wedge(a, b, g, lam):
    return opmat(lambda W: Gform(g, b, W, lam) * a - Gform(g, a, W, lam) * b)


def lc_christoffel(g, dg):
    """Gamma[mu] = matrix (Gamma^c_{mu a})_{c,a}; dg[m] = d_m g_ab"""
    gi = np.linalg.inv(g)
    cplx = np.iscomplexobj(g) or np.iscomplexobj(dg)
    Gam = np.zeros((4, 4, 4), dtype=complex if cplx else float)   # Gam[c, m, a]
    for c, m, a in itertools.product(range(4), repeat=3):
        Gam[c, m, a] = 0.5 * sum(gi[c, d] * (dg[m][a, d] + dg[a][m, d] - dg[d][m, a]) for d in range(4))
    return [Gam[:, m, :] for m in range(4)]


# ---------------- fields and finite differences ----------------
def fd1(f, x, d=1e-3):
    """first derivatives of f (array-valued) at x, 4th order central"""
    out = []
    for m in range(4):
        e = np.zeros(4)
        e[m] = d
        out.append((-f(x + 2 * e) + 8 * f(x + e) - 8 * f(x - e) + f(x - 2 * e)) / (12 * d))
    return np.array(out)


def make_fields(gfun, Ufun):
    """g(x) and the unit future observer u(x) = U/sqrt(g(U,U)); returns functions g, u, w"""
    def u(x):
        U = Ufun(x)
        g = gfun(x)
        return U / np.sqrt(U @ g @ U)

    def w(x):
        return gfun(x) @ u(x)
    return gfun, u, w


def connection_definition(x, gfun, wfun, lam, s, c=2.0, d=1e-3, Gam_fibre=None):
    """N_mu (10x10) of D = d + N at x, from the DEFINITION, with nabla-bar = LC(g - c w w)."""
    g = gfun(x)
    w = wfun(x)
    gbar_fun = lambda y: gfun(y) - c * np.outer(wfun(y), wfun(y))
    gb = gbar_fun(x)
    dgb = fd1(gbar_fun, x, d)
    dg = fd1(gfun, x, d)
    Gb = lc_christoffel(gb, dgb)
    if Gam_fibre is None:
        Gam_fibre = christoffel_fibre_numeric(g, lam, s)
    Ns = []
    for m in range(4):
        hb = dg[m] - (Gb[m].T @ g + g @ Gb[m])            # nabla-bar_m g
        hv = vec(hb)
        N = rho(Gb[m]) + np.einsum('abc,b->ac', Gam_fibre, hv)
        Ns.append(N)
    return np.array(Ns)


def connection_closed(x, gfun, wfun, lam, s, c=2.0, d=1e-3):
    """N_mu from the CLOSED FORMULA D = nabla + rho(Omega) + t (nabla-bar g ^ g)."""
    g = gfun(x)
    gi = np.linalg.inv(g)
    w = wfun(x)
    gbar_fun = lambda y: gfun(y) - c * np.outer(wfun(y), wfun(y))
    dg = fd1(gfun, x, d)
    dgb = fd1(gbar_fun, x, d)
    dw = fd1(wfun, x, d)
    G = lc_christoffel(g, dg)
    Gb = lc_christoffel(gbar_fun(x), dgb)
    t = s / (2 * (1 + 4 * lam))
    Ns = []
    for m in range(4):
        S = Gb[m] - G[m]
        Om = 0.5 * (S - gi @ S.T @ g)
        nbw = dw[m] - Gb[m].T @ w                          # nabla-bar_m w_a = d_m w_a - Gbar^c_{m a} w_c
        hb = c * (np.outer(w, nbw) + np.outer(nbw, w))     # nabla-bar_m g
        N = rho(G[m]) + rho(Om) + t * wedge(hb, g, g, lam)
        Ns.append(N)
    return np.array(Ns)


def curvature(Nfun, x, d=1e-3):
    N = Nfun(x)
    dN = fd1(Nfun, x, d)
    F = {}
    for m, n in itertools.combinations(range(4), 2):
        F[(m, n)] = dN[m][n] - dN[n][m] + N[m] @ N[n] - N[n] @ N[m]
    return F


# ---------------- the observer's polarisation ----------------
def tetrad(g, u):
    """g-orthonormal frame e_0 = u, e_1..e_3 spatial (Gram-Schmidt on the coordinate vectors); columns are e_a^mu."""
    E = [u / np.sqrt(u @ g @ u)]
    for k in range(1, 4):
        v = np.eye(4)[k].astype(u.dtype)
        for e in E:
            v = v - (v @ g @ e) / (e @ g @ e) * e
        nrm = -(v @ g @ v)
        E.append(v / np.sqrt(nrm))
    return np.array(E).T


def pol_basis(g, u, lam=-0.5):
    """columns: G_lam-orthonormal basis of V adapted to the observer's polarisation: 6 positive, then 4 negative.
    Built in the dual coframe of the tetrad, as in BIG Sec. 5: V_+ = 5 traceless spatial + lapse-like, V_- = 3 shifts +
    conformal mode."""
    Et = tetrad(g, u)
    th = np.linalg.inv(Et)          # rows: coframe theta^a
    def sym(i, j):
        H = np.zeros((4, 4))
        H[i, j] += 1
        H[j, i] += 1
        return H
    Vp = [np.diag([0, 1., -1, 0]), sym(1, 2), sym(1, 3), sym(2, 3), np.diag([0, 1., 1, -2]),
          np.diag([1, 1 / 3, 1 / 3, 1 / 3])]
    Vm = [sym(0, 1), sym(0, 2), sym(0, 3), ETA.copy()]
    cols = []
    for H in Vp + Vm:
        Hc = th.T @ H @ th          # components in the coordinate basis
        cols.append(Hc)
    # Gram-Schmidt inside each block (the raw elements are orthogonal up to the traceless pair; normalise)
    out = []
    for block, sign in ((cols[:6], 1), (cols[6:], -1)):
        bb = []
        for v in block:
            for o in bb:
                v = v - sign * Gform(g, v, o, lam) * o
            nrm = sign * Gform(g, v, v, lam)
            bb.append(v / np.sqrt(nrm))
        out += bb
    return np.array([vec(H) for H in out]).T


SIG = np.diag([1.0] * 6 + [-1.0] * 4)


def Rpol(g, u, lam=-0.5):
    B = pol_basis(g, u, lam)
    return B @ SIG @ np.linalg.inv(B)


def adapted(X, g, u, lam=-0.5):
    B = pol_basis(g, u, lam)
    return np.linalg.inv(B) @ X @ B


# ---------------- reference generators in the adapted basis (at g = eta, u = e_0) ----------------
def rotation_endos():
    J = []
    for (i, j) in [(2, 3), (3, 1), (1, 2)]:
        X = np.zeros((4, 4))
        X[i, j] = -1.0
        X[j, i] = 1.0
        J.append(X)
    return J


def reference_algebra(lam=-0.5):
    """in the adapted orthonormal basis at (eta, e_0): rotation image rho(J_k), its V_+ and V_- blocks, the T_k, and
    so(V_-), all as 10x10 matrices"""
    u0 = np.array([1.0, 0, 0, 0])
    B = pol_basis(ETA, u0, lam)
    Bi = np.linalg.inv(B)
    rot = [Bi @ rho(X) @ B for X in rotation_endos()]
    Jp, Jm = [], []
    for R in rot:
        A = np.zeros_like(R)
        A[:6, :6] = R[:6, :6]
        Jp.append(A)
        A = np.zeros_like(R)
        A[6:, 6:] = R[6:, 6:]
        Jm.append(A)
    # T_k: shift_k ^ conformal, in the adapted basis: the e_{6+k} ^ e_9 rotation of the negative block
    T = []
    for k in range(3):
        A = np.zeros((10, 10))
        # (a ^ b) W = G(b,W) a - G(a,W) b with G = diag(+1 x6, -1 x4) in this basis
        a = np.zeros(10)
        a[6 + k] = 1
        b = np.zeros(10)
        b[9] = 1
        Gd = np.diag([1.0] * 6 + [-1.0] * 4)
        A = np.outer(a, Gd @ b) - np.outer(b, Gd @ a)
        T.append(A)
    return rot, Jp, Jm, T


def span(mats, tol=1e-7):
    A = np.array([m.ravel() for m in mats])
    if len(A) == 0:
        return []
    u_, s_, vt = np.linalg.svd(A, full_matrices=False)
    if s_[0] == 0:
        return []
    r = int((s_ > tol * s_[0]).sum())
    return [v.reshape(mats[0].shape) for v in vt[:r]]


def lie_closure(mats, tol=1e-7, maxit=10):
    basis = span(mats, tol)
    for _ in range(maxit):
        new = [a @ b - b @ a for a, b in itertools.combinations(basis, 2)]
        nb = span(basis + new, tol)
        if len(nb) == len(basis):
            return basis
        basis = nb
    return basis


def residual_outside(X, gens):
    """norm of the part of X outside span(gens) (least squares), relative to |X|"""
    A = np.array([gg.ravel() for gg in gens]).T
    coef, *_ = np.linalg.lstsq(A, X.ravel(), rcond=None)
    r = X.ravel() - A @ coef
    nx = np.linalg.norm(X)
    return np.linalg.norm(r) / nx if nx > 0 else 0.0
