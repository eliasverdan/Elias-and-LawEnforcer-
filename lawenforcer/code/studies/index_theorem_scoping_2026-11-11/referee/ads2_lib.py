"""Referee, ADS2.md: an independent solver.  Chebyshev collocation on [r_h, R] of the TT system in the
multiplied (polynomial-coefficient) form

    f r b' + (f + u) b + Delta c = 0,        r Delta c' - (mu r^2 - 2 f) b + 2 (Delta + 1) c = 0,

with the single normalisation b(r_h) = 1.  The only solution analytic on the whole interval is the one regular at
the bolt (the row at r_h reads c = -b), and every solution is analytic at r* (no logarithm; ads2_sym.py S3), so no
contour around r* and no series is needed.  Nothing of the authors' code is used here.
The scalar side phi (-Lap phi = L phi) is solved the same way.
"""
import numpy as np
import scipy.linalg as _sla


def cheb(N):
    x = np.cos(np.pi * np.arange(N + 1) / N)
    c = np.hstack([2.0, np.ones(N - 1), 2.0]) * (-1.0) ** np.arange(N + 1)
    X = np.tile(x, (N + 1, 1)).T
    dX = X - X.T
    D = np.outer(c, 1.0 / c) / (dX + np.eye(N + 1))
    D -= np.diag(D.sum(axis=1))
    return D, x


def cc_weights(N):
    """Clenshaw-Curtis weights on the N+1 Chebyshev points of [-1, 1]."""
    theta = np.pi * np.arange(N + 1) / N
    w = np.zeros(N + 1)
    v = np.ones(N - 1)
    if N % 2 == 0:
        w[0] = w[N] = 1.0 / (N ** 2 - 1)
        for kk in range(1, N // 2):
            v -= 2 * np.cos(2 * kk * theta[1:-1]) / (4 * kk ** 2 - 1)
        v -= np.cos(N * theta[1:-1]) / (N ** 2 - 1)
    else:
        w[0] = w[N] = 1.0 / N ** 2
        for kk in range(1, (N - 1) // 2 + 1):
            v -= 2 * np.cos(2 * kk * theta[1:-1]) / (4 * kk ** 2 - 1)
    w[1:-1] = 2 * v / N
    return w


class Geo:
    def __init__(self, s, rh, R, N=80):
        self.s, self.rh, self.R, self.N = s, rh, R, N
        self.M = rh * (1 + s * rh ** 2)
        self.rs = 1.5 * self.M
        D, x = cheb(N)
        self.r = rh + (R - rh) * (1 - x) / 2          # r[0] = rh, r[N] = R
        self.D = D * (-2.0 / (R - rh))
        self.w = cc_weights(N) * (R - rh) / 2
        r = self.r
        self.f = 1 + s * r ** 2 - self.M / r
        self.f[0] = 0.0
        self.u = 1 + 3 * s * r ** 2
        self.Dl = self.u - 3 * self.f
        self.fR = self.f[-1]
        self.q = self.Dl[-1] / 2 + 3 * self.fR
        self.mp = -self.fR / self.q
        self.kR = R ** 3 * self.fR / self.Dl[-1]
        self.f1 = 2 * s * r + self.M / r ** 2

    def solve(self, mu):
        N, r, f, u, Dl, D = self.N, self.r, self.f, self.u, self.Dl, self.D
        n1 = N + 1
        is_real = np.isrealobj(mu) or (isinstance(mu, complex) and mu.imag == 0)
        dt = float if is_real else complex
        if is_real:
            mu = float(np.real(mu))
        A = np.zeros((2 * n1 + 1, 2 * n1), dtype=dt)
        A[:n1, :n1] = (f * r)[:, None] * D + np.diag(f + u)
        A[:n1, n1:] = np.diag(Dl)
        A[n1:2 * n1, :n1] = -np.diag(mu * r ** 2 - 2 * f)
        A[n1:2 * n1, n1:] = (r * Dl)[:, None] * D + np.diag(2 * (Dl + 1))
        # row scaling so that no row dominates
        sc = np.abs(A[:2 * n1]).max(axis=1)
        A[:2 * n1] /= sc[:, None]
        A[2 * n1, 0] = 1.0
        rhs = np.zeros(2 * n1 + 1, dtype=dt)
        rhs[-1] = 1.0
        y = _sla.lstsq(A, rhs, lapack_driver='gelsy')[0]
        resid = np.linalg.norm(A @ y - rhs) / np.linalg.norm(y)
        b, c = y[:n1], y[n1:]
        return b, c, resid

    def W(self, b, c):
        return self.R * (b[-1] + 3 * c[-1]) / (self.fR * b[-1] + self.q * c[-1])

    def phi(self, L):
        """regular solution of (r^2 f phi')' + L r^2 phi = 0, phi(r_h) = 1; returns phi(R), phi'(R), residual."""
        N, r, f, D = self.N, self.r, self.f, self.D
        n1 = N + 1
        A = np.zeros((n1 + 1, n1), dtype=complex)
        A[:n1] = (r ** 2 * f)[:, None] * (D @ D) + (2 * r * f + r ** 2 * self.f1)[:, None] * D + L * np.diag(r ** 2)
        sc = np.abs(A[:n1]).max(axis=1)
        A[:n1] /= sc[:, None]
        A[n1, 0] = 1.0
        rhs = np.zeros(n1 + 1, dtype=complex)
        rhs[-1] = 1.0
        y, *_ = np.linalg.lstsq(A, rhs, rcond=None)
        resid = np.linalg.norm(A @ y - rhs) / np.linalg.norm(y)
        return y[-1], (D @ y)[-1], resid

    def Lof(self, mu, alpha):
        lam = alpha / 2
        return (-3.0 * self.s + mu * (-(1 + 4 * lam) / 2)) / (1 + lam)

    def x_lam(self, mu, alpha):
        p, dp, _ = self.phi(self.Lof(mu, alpha))
        return 2 * (dp / p) / (-mu)

    def secular_entire(self, mu, alpha):
        """D(mu) = mu R (b + 3c) phi(R) - 2 phi'(R) (f b + q c): entire in mu, zeros = eigenvalues."""
        b, c, _ = self.solve(complex(mu))
        p, dp, _ = self.phi(self.Lof(complex(mu), alpha))
        return mu * self.R * (b[-1] + 3 * c[-1]) * p - 2 * dp * (self.fR * b[-1] + self.q * c[-1])

    def interp(self, v, x):
        """barycentric interpolation of nodal values v at points x."""
        N = self.N
        wts = (-1.0) ** np.arange(N + 1)
        wts[0] *= 0.5
        wts[-1] *= 0.5
        x = np.atleast_1d(x)
        out = np.empty(len(x), dtype=v.dtype)
        for i, xx in enumerate(x):
            d = xx - self.r
            j = np.argmin(np.abs(d))
            if abs(d[j]) < 1e-14:
                out[i] = v[j]
            else:
                t = wts / d
                out[i] = np.sum(t * v) / np.sum(t)
        return out


def stable_thermo(s, rh, R):
    Tw = lambda x: (2 * s * x + (1 + s * x ** 2) / x) / np.sqrt(1 + s * R ** 2 - x * (1 + s * x ** 2) / R)
    return Tw(rh * 1.0001) > Tw(rh * 0.9999)


# ---------------------------------------------------------------- additions (after the first B3 run was too slow
# and the collocated phi proved unresolved for |L| > ~5000): vectorised interpolation, Phi by a Riccati IVP.
from scipy.integrate import solve_ivp as _ivp


def interp_matrix(g, x):
    """matrix taking nodal values on g.r to values at the points x (barycentric)."""
    N = g.N
    wts = (-1.0) ** np.arange(N + 1)
    wts[0] *= 0.5
    wts[-1] *= 0.5
    d = np.asarray(x)[:, None] - g.r[None, :]
    d[np.abs(d) < 1e-15] = 1e-15
    t = wts[None, :] / d
    return t / t.sum(axis=1)[:, None]


def Phi_ivp(g, L):
    """Phi = phi'(R)/phi(R), regular phi, from P' = -P^2 - (2/r + f'/f) P - L/f, P(r_h) = -L/f'(r_h).
    Real L: Radau.  Complex L: DOP853 in complex arithmetic."""
    s, M, rh, R = g.s, g.M, g.rh, g.R
    f = lambda x: 1 + s * x ** 2 - M / x
    f1 = lambda x: 2 * s * x + M / x ** 2
    f2 = 2 * s - 2 * M / rh ** 3
    e = 1e-6 * rh
    P0 = -L / f1(rh)
    # second-order start: P = P0 + P1 (r - rh), from the equation at order (r - rh)^0
    P1 = (-P0 ** 2 - 2 * P0 / rh - P0 * f2 / (2 * f1(rh)) + L * f2 / (2 * f1(rh) ** 2)) / 2
    F = lambda x, y: [-y[0] ** 2 - (2 / x + f1(x) / f(x)) * y[0] - L / f(x)]
    if np.iscomplexobj(L) or isinstance(L, complex):
        sol = _ivp(F, (rh + e, R), [complex(P0 + P1 * e)], method='DOP853', rtol=1e-10, atol=1e-12)
    else:
        sol = _ivp(F, (rh + e, R), [P0 + P1 * e], method='LSODA', rtol=1e-10, atol=1e-12)
    assert sol.success
    return sol.y[0, -1]


def x_lam_ivp(g, mu, alpha):
    return 2 * Phi_ivp(g, g.Lof(mu, alpha)) / (-mu)


def H_sec(g, mu, alpha):
    """H(mu) = mu R (b + 3c) - 2 Phi (f b + q c), b(r_h) = 1: analytic for Re mu <= 0; zeros = eigenvalues."""
    b, c, _ = g.solve(complex(mu))
    return mu * g.R * (b[-1] + 3 * c[-1]) - 2 * Phi_ivp(g, g.Lof(complex(mu), alpha)) * (g.fR * b[-1] + g.q * c[-1])
