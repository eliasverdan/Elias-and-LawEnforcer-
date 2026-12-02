"""Referee library (UNSTABLE / FIRST_PRINCIPLES): own solvers, no use of the authors' integrator.

TT system (PROOF.md sec. 1), multiplied through so that nothing is singular:
    f r b' + (f + u) b + Delta c = 0
    r Delta c' - (mu r^2 - 2 f) b + 2 (Delta + 1) c = 0
solved by Chebyshev collocation on [r_h, R] in one piece (the solution is analytic at r*, so collocation does not
care about the apparent singularity).  At the bolt node the first equation reads u (b + c) = 0: regularity.
Null vector of the 2(N+1) x 2(N+1) collocation matrix, normalised b(r_h) = 1.
Scalar: r f phi'' + (2 f + r f') phi' + L r phi = 0, phi(r_h) = 1 (the bolt node equation is the regularity condition).
"""
import numpy as np
import scipy.linalg as sla


def cheb(N):
    x = np.cos(np.pi * np.arange(N + 1) / N)
    c = np.hstack([2, np.ones(N - 1), 2]) * (-1) ** np.arange(N + 1)
    X = np.tile(x, (N + 1, 1)).T
    dX = X - X.T
    D = np.outer(c, 1 / c) / (dX + np.eye(N + 1))
    return x, D - np.diag(D.sum(axis=1))


def geom(s, rh):
    m = rh * (1 + s * rh ** 2)
    f = lambda x: 1 + s * x ** 2 - m / x
    f1 = lambda x: 2 * s * x + m / x ** 2
    return m, f, f1


def bary_eval(xn, vals, xq):
    N = len(xn) - 1
    w = np.ones(N + 1); w[0] = w[-1] = 0.5
    w = w * (-1) ** np.arange(N + 1)
    out = np.empty(len(xq), dtype=vals.dtype)
    for i, x in enumerate(xq):
        d = x - xn
        k = np.where(np.abs(d) < 1e-14)[0]
        if len(k):
            out[i] = vals[k[0]]
        else:
            t = w / d
            out[i] = (t @ vals) / t.sum()
    return out


def tt_solve(mu, s, rh, R, N=96):
    """Regular TT solution on [r_h, R]: returns nodes r (descending from R to r_h), b, c with b(r_h) = 1."""
    m, f, f1 = geom(s, rh)
    x, Dm = cheb(N)
    rr = rh + (x + 1) * (R - rh) / 2          # x = 1 -> R (index 0), x = -1 -> r_h (index N)
    Dr = Dm * 2 / (R - rh)
    fv = f(rr); fv[-1] = 0.0
    u = 1 + 3 * s * rr ** 2
    De = 3 * m / rr - 2
    I = np.eye(N + 1)
    cplx = isinstance(mu, complex)
    A = np.zeros((2 * (N + 1), 2 * (N + 1)), dtype=complex if cplx else float)
    A[:N + 1, :N + 1] = (fv * rr)[:, None] * Dr + np.diag(fv + u)
    A[:N + 1, N + 1:] = np.diag(De)
    A[N + 1:, :N + 1] = -np.diag(mu * rr ** 2 - 2 * fv)
    A[N + 1:, N + 1:] = (rr * De)[:, None] * Dr + np.diag(2 * (De + 1))
    # row scaling, then null vector by SVD
    A = A / np.abs(A).max(axis=1)[:, None]
    U, S, Vh = sla.svd(A)
    v = Vh[-1].conj()
    b, c = v[:N + 1], v[N + 1:]
    sc = b[-1]
    return rr, b / sc, c / sc, S[-1] / S[0], S[-2] / S[0]


def tt_wall(mu, s, rh, R, N=96):
    rr, b, c, s1, s2 = tt_solve(mu, s, rh, R, N)
    return b[0], c[0]


def scalar_solve(L, s, rh, R, N=96):
    """phi with phi(r_h) = 1; returns phi(R), phi'(R)."""
    m, f, f1 = geom(s, rh)
    x, Dm = cheb(N)
    rr = rh + (x + 1) * (R - rh) / 2
    Dr = Dm * 2 / (R - rh)
    fv = f(rr); fv[-1] = 0.0
    A = (rr * fv)[:, None] * (Dr @ Dr) + (2 * fv + rr * f1(rr))[:, None] * Dr + L * np.diag(rr)
    A = np.asarray(A, dtype=complex if isinstance(L, complex) else float)
    # the bolt-node row is the regularity condition; add normalisation phi(r_h) = 1 by least squares
    rowsc = np.abs(A).max(axis=1)[:, None]
    A = A / rowsc
    e = np.zeros((1, N + 1), dtype=A.dtype); e[0, -1] = 1
    AA = np.vstack([A, e])
    rhs = np.zeros(N + 2, dtype=A.dtype); rhs[-1] = 1
    phi = sla.lstsq(AA, rhs)[0]
    return phi[0], (Dr @ phi)[0]


def secular(mu, alpha, s, rh, R, N=96):
    """S(mu) = mu R (b + 3c) phi - 2 phi' (f b + q c), b(r_h) = 1, phi(r_h) = 1 (n = 4)."""
    m, f, f1 = geom(s, rh)
    lam = alpha / 2
    L = (-3.0 * s + mu * (-(1 + 4 * lam) / 2)) / (1 + lam)
    b, c = tt_wall(mu, s, rh, R, N)
    ph, dph = scalar_solve(L, s, rh, R, N)
    fR = f(R); q = R * f1(R) / 2 + 2 * fR
    return mu * R * (b + 3 * c) * ph - 2 * dph * (fR * b + q * c)


def Rz(s, rh):
    """zero-mode radius (ADS2 Theorem B); None if 3 s rh^2 >= 1; flat: 1.5 rh."""
    from scipy.optimize import brentq
    if s == 0:
        return 1.5 * rh
    y = 3 * s * rh ** 2
    if y >= 1:
        return None
    m, f, f1 = geom(s, rh)
    target = rh * (1 + y) ** 2 / (2 * (1 - y))
    return brentq(lambda x: x * f(x) - target, rh * (1 + 1e-12), 1e6)


def d2I_sign(s, rh, R):
    """sign of I'' via d/dm of the local temperature at the wall: I'' > 0 iff 2B < 1/(R f(R))."""
    m, f, f1 = geom(s, rh)
    B = (1 - 3 * s * rh ** 2) / (rh * (1 + 3 * s * rh ** 2) ** 2)
    return np.sign(1 / (R * f(R)) - 2 * B)
