# rc_common.py  (referee OC, 20 Nov 2026) -- the referee's own numeric machinery; written from scratch, does NOT import
# oc_common.py.  No output of its own.
# Conventions: signature (+,-,-,-), ETA = diag(1,-1,-1,-1); u unit timelike, g(u,u) = +1; w = g(u,.).
# V = Sym^2 T*: symmetric 4x4 matrices; basis E_A (A = 0..9), E_aa = e_a e_a^T, E_ab = e_a e_b^T + e_b e_a^T (a < b);
# a symmetric W has coordinates W[a,b] over PAIRS.  Linear maps on V are 10x10 matrices acting on coordinate COLUMNS.
# An endomorphism X of TX (X^c_a) acts on covariant 2-tensors by rho(X) W = -(X^T W + W X).
# Fibre metric G^{(s,lam)}_g(h,k) = (-det g)^s [tr(g^-1 h g^-1 k) + lam tr(g^-1 h) tr(g^-1 k)];  G0 = the s = 0 form.
# Derivatives in x: fields are explicit polynomials, first derivatives analytic, second derivatives by complex step
# (exact to rounding: every function used is analytic, no abs/conj).
import itertools
import numpy as np

ETA = np.diag([1.0, -1.0, -1.0, -1.0])
PAIRS = [(a, a) for a in range(4)] + [(a, b) for a in range(4) for b in range(a + 1, 4)]


def Emat(A):
    a, b = PAIRS[A]
    M = np.zeros((4, 4))
    M[a, b] = 1.0
    M[b, a] = 1.0
    return M


EB = [Emat(A) for A in range(10)]


def coords(W):
    return np.array([W[a, b] for (a, b) in PAIRS])


def from_coords(cv):
    out = np.zeros((4, 4), dtype=np.result_type(cv, float))
    for A in range(10):
        out = out + cv[A] * EB[A]
    return out


def opmat(f):
    """10x10 matrix of the linear map f on symmetric matrices (column A = coords of f(E_A))."""
    return np.array([coords(f(E)) for E in EB]).T


def G0(g, h, k, lam):
    gi = np.linalg.inv(g)
    A = gi @ h
    B = gi @ k
    return np.trace(A @ B) + lam * np.trace(A) * np.trace(B)


def Gs(g, h, k, lam, s):
    return (-np.linalg.det(g)) ** s * G0(g, h, k, lam)


def Gram(g, lam, s=0.0):
    return np.array([[Gs(g, Ea, Eb, lam, s) for Eb in EB] for Ea in EB])


def fibre_gamma_koszul(g, lam, s, d=1e-30):
    """Gam[A,B,C], Christoffel symbols of |det g|^s G_lam on the fibre at the real point g, by the Koszul formula with
    complex-step derivatives of the fibre metric in the 10 coordinates.  Uses no closed form."""
    GM = Gram(g, lam, s).real
    dG = np.array([Gram(g + 1j * d * EB[D], lam, s).imag / d for D in range(10)])   # dG[D,B,C] = d_D G_BC
    X = dG.transpose(1, 0, 2) + dG.transpose(1, 2, 0) - dG                            # X[D,B,C]
    return 0.5 * np.einsum('ad,dbc->abc', np.linalg.inv(GM), X)


def fibre_apply(Gam, h, k):
    return from_coords(np.einsum('abc,b,c->a', Gam, coords(h), coords(k)))


def fibre_gamma_closed(g, h, k, lam, s):
    """The report's closed form (to be tested)."""
    gi = np.linalg.inv(g)
    out = -0.5 * (h @ gi @ k + k @ gi @ h)
    out = out + 0.5 * s * (np.trace(gi @ h) * k + np.trace(gi @ k) * h)
    out = out - s / (2 * (1 + 4 * lam)) * G0(g, h, k, lam) * g
    return out


def rho(X):
    return opmat(lambda W: -(X.T @ W + W @ X))


def wedge(a, b, g, lam):
    """(a ^ b) W = G0(b,W) a - G0(a,W) b"""
    return opmat(lambda W: G0(g, b, W, lam) * a - G0(g, a, W, lam) * b)


def lc(g, dg):
    """Levi-Civita: list over m of matrices Gam_m[e,a] = Gamma^e_{m a}; dg[m] = d_m g."""
    gi = np.linalg.inv(g)
    out = []
    for m in range(4):
        # Gamma^e_{ma} = 1/2 g^{ed} (d_m g_ad + d_a g_md - d_d g_ma)
        T = np.array([[dg[m][a, d] + dg[a][m, d] - dg[d][m, a] for d in range(4)] for a in range(4)])  # T[a,d]
        out.append(0.5 * gi @ T.T)
    return out


def sym(i, j):
    H = np.zeros((4, 4))
    H[i, j] += 1.0
    H[j, i] += 1.0
    return H


# ---------------------------------------------------------------- fields (explicit polynomials)
class Fields:
    """g(x) = g0 + A_m x^m + 1/2 C_mn x^m x^n ;  U(x) = U0 + a x + 1/2 b(x,x) ;  u = U / sqrt(g(U,U)) ;  w = g u."""

    def __init__(self, g0, A, C, U0, a, b):
        self.g0, self.A, self.C, self.U0, self.a, self.b = g0, A, C, U0, a, b

    def g(self, x):
        return self.g0 + np.einsum('mab,m->ab', self.A, x) + 0.5 * np.einsum('mnab,m,n->ab', self.C, x, x)

    def dg(self, x):
        return self.A + np.einsum('mnab,n->mab', self.C, x)

    def U(self, x):
        return self.U0 + self.a @ x + 0.5 * np.einsum('imn,m,n->i', self.b, x, x)

    def dU(self, x):                      # dU[m, i] = d_m U^i
        return self.a.T + np.einsum('imn,n->mi', self.b, x)

    def u_du(self, x):
        g, dg, U, dU = self.g(x), self.dg(x), self.U(x), self.dU(x)
        n2 = U @ g @ U
        dn2 = np.array([U @ dg[m] @ U + 2 * dU[m] @ g @ U for m in range(4)])
        u = U * n2 ** -0.5
        du = np.array([dU[m] * n2 ** -0.5 - 0.5 * U * n2 ** -1.5 * dn2[m] for m in range(4)])
        return u, du

    def all(self, x):
        g, dg = self.g(x), self.dg(x)
        u, du = self.u_du(x)
        w = g @ u
        dw = np.array([dg[m] @ u + g @ du[m] for m in range(4)])
        return g, dg, u, du, w, dw


def random_fields(rng, amp=0.25, U0=(1.0, 0.1, -0.2, 0.15)):
    A = rng.normal(size=(4, 4, 4)) * amp
    A = 0.5 * (A + A.transpose(0, 2, 1))
    C = rng.normal(size=(4, 4, 4, 4)) * amp * 0.5
    C = 0.5 * (C + C.transpose(0, 1, 3, 2))
    C = 0.5 * (C + C.transpose(1, 0, 2, 3))
    a = rng.normal(size=(4, 4)) * amp
    b = rng.normal(size=(4, 4, 4)) * amp * 0.5
    b = 0.5 * (b + b.transpose(0, 2, 1))
    return Fields(ETA.copy(), A, C, np.array(U0), a, b)


# ---------------------------------------------------------------- the pulled-back connection
def N_definition(F, x, lam, s, c, Gam_fibre=None):
    """N_mu (10x10) of D = d + N at the REAL point x, from the definition
       D_mu W = nabla-bar_mu W + Gamma^F_g(nabla-bar_mu g, W),  nabla-bar = LC(g - c w w)."""
    g, dg, u, du, w, dw = F.all(x)
    gc = g - c * np.outer(w, w)
    dgc = np.array([dg[m] - c * (np.outer(dw[m], w) + np.outer(w, dw[m])) for m in range(4)])
    Gb = lc(gc, dgc)
    if Gam_fibre is None:
        Gam_fibre = fibre_gamma_koszul(g, lam, s)
    Ns, nbg = [], []
    for m in range(4):
        hb = dg[m] - (Gb[m].T @ g + g @ Gb[m])                  # nabla-bar_m g
        Ns.append(rho(Gb[m]) + np.einsum('abc,b->ac', Gam_fibre, coords(hb)))
        nbg.append(hb)
    return np.array(Ns), np.array(nbg)


def N_closed(F, x, lam, s, c):
    """The report's closed formula, D = nabla + rho(Omega) + t (nabla-bar g ^ g), with nabla-bar g = c(w (.) nb w).
    Works at complex x (for complex-step derivatives)."""
    g, dg, u, du, w, dw = F.all(x)
    gi = np.linalg.inv(g)
    gc = g - c * np.outer(w, w)
    dgc = np.array([dg[m] - c * (np.outer(dw[m], w) + np.outer(w, dw[m])) for m in range(4)])
    G = lc(g, dg)
    Gb = lc(gc, dgc)
    t = s / (2 * (1 + 4 * lam))
    Ns = []
    for m in range(4):
        S = Gb[m] - G[m]
        Om = 0.5 * (S - gi @ S.T @ g)
        nbw = dw[m] - Gb[m].T @ w                                 # nabla-bar_m w_a = d_m w_a - Gbar^e_{ma} w_e
        hb = c * (np.outer(w, nbw) + np.outer(nbw, w))
        Ns.append(rho(G[m]) + rho(Om) + t * wedge(hb, g, g, lam))
    return np.array(Ns)


def d_complex(fun, x, d=1e-20):
    """first derivatives of an analytic array-valued fun at real x by complex step: out[m] = d_m fun."""
    out = []
    for m in range(4):
        e = np.zeros(4, dtype=complex)
        e[m] = 1j * d
        out.append(fun(x.astype(complex) + e).imag / d)
    return np.array(out)


def curvature(Nfun, x):
    N = Nfun(x.astype(complex)).real
    dN = d_complex(Nfun, x)
    return {(m, n): dN[m][n] - dN[n][m] + N[m] @ N[n] - N[n] @ N[m] for m, n in itertools.combinations(range(4), 2)}


# ---------------------------------------------------------------- the observer's polarisation and adapted bases
def Rpol(g, u, w):
    """Involution of the observer's polarisation, closed form (lambda-independent):
       R W = W - 2 P_-(W),  P_-(W) = w (.) sigma + (tr(g^-1 W)/4) g,  sigma_b = W_ab u^a - W(u,u) w_b."""
    gi = np.linalg.inv(g)

    def f(W):
        sig = W @ u - (u @ W @ u) * w
        return W - 2 * (np.outer(w, sig) + np.outer(sig, w) + 0.25 * np.trace(gi @ W) * g)
    return opmat(f)


def tetrad(g, u):
    E = [u]
    for k in range(1, 4):
        v = np.eye(4)[k] + 0 * u
        for e in E:
            v = v - (v @ g @ e) / (e @ g @ e) * e
        E.append(v / np.sqrt(-(v @ g @ v)))
    return np.array(E).T                      # columns e_a^mu


def frame_list(lam):
    Vp = [np.diag([0, 1., -1, 0]) / np.sqrt(2), sym(1, 2) / np.sqrt(2), sym(1, 3) / np.sqrt(2), sym(2, 3) / np.sqrt(2),
          np.diag([0, 1., 1, -2]) / np.sqrt(6), np.diag([1, 1 / 3, 1 / 3, 1 / 3]) / np.sqrt(4 / 3)]
    Vm = [sym(0, 1) / np.sqrt(2), sym(0, 2) / np.sqrt(2), sym(0, 3) / np.sqrt(2), ETA / (2 * np.sqrt(-(1 + 4 * lam)))]
    return Vp + Vm


def adapted(g, u, lam):
    """columns: coordinates of a G0-orthonormal basis adapted to the observer (6 positive, then 4 negative);
    also returns the basis tensors and the tetrad."""
    E = tetrad(g, u)
    th = np.linalg.inv(E)                     # rows: coframe
    Hs = [th.T @ H @ th for H in frame_list(lam)]
    return np.array([coords(H) for H in Hs]).T, Hs, E


def generators(g, u, lam):
    """10x10 (coordinate) generators at (g,u): rotation image rho(J_k), T_k = M_k ^ M_4, Jm_k = M_i ^ M_j."""
    B, Hs, E = adapted(g, u, lam)
    Ei = np.linalg.inv(E)
    rot = []
    for (i, j) in [(2, 3), (3, 1), (1, 2)]:
        Jf = np.zeros((4, 4))
        Jf[i, j] = -1.0
        Jf[j, i] = 1.0
        rot.append(rho(E @ Jf @ Ei))
    M = Hs[6:]
    T = [wedge(M[k], M[3], g, lam) for k in range(3)]
    Jm = [wedge(M[i], M[j], g, lam) for (i, j) in [(1, 2), (2, 0), (0, 1)]]
    return rot, T, Jm, B


# ---------------------------------------------------------------- linear algebra helpers
def span(mats, tol=1e-8):
    A = np.array([np.asarray(m).ravel() for m in mats])
    u_, s_, vt = np.linalg.svd(A, full_matrices=False)
    if s_[0] == 0:
        return []
    r = int((s_ > tol * s_[0]).sum())
    return [v.reshape(np.asarray(mats[0]).shape) for v in vt[:r]]


def lie_closure(mats, tol=1e-8, maxit=12):
    basis = span(mats, tol)
    for _ in range(maxit):
        new = [a @ b - b @ a for a, b in itertools.combinations(basis, 2)]
        nb = span(basis + new, tol)
        if len(nb) == len(basis):
            return basis
        basis = nb
    return basis


def resid(X, gens):
    """|part of X outside span(gens)| / |X| (least squares)"""
    A = np.array([np.asarray(gg).ravel() for gg in gens]).T
    coef, *_ = np.linalg.lstsq(A, np.asarray(X).ravel(), rcond=None)
    nx = np.linalg.norm(X)
    return (np.linalg.norm(np.asarray(X).ravel() - A @ coef) / nx if nx > 0 else 0.0), coef


def rel(a, b):
    n = max(np.abs(a).max(), np.abs(b).max())
    return np.abs(a - b).max() / n if n > 0 else 0.0
