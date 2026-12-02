"""Referee IVP solver for the TT system and the scalar equation, robust for strongly growing solutions.
Real-axis integration from a two-term Frobenius start at the bolt (coefficients re-derived by the referee), a local
Chebyshev-collocation patch across the apparent singularity r* (no complex detour, unlike the authors' ads_beyond.py),
then real-axis integration to R.  Works for real or complex mu."""
import numpy as np
import scipy.linalg as sla
from scipy.integrate import solve_ivp
from ufp_lib import cheb, geom


def _rhs(mu, s, m):
    def F(x, y):
        fx = 1 + s * x * x - m / x
        u = 1 + 3 * s * x * x
        D = u - 3 * fx
        return [-((fx + u) * y[0] + D * y[1]) / (fx * x), ((mu * x * x - 2 * fx) * y[0] - 2 * (D + 1) * y[1]) / (x * D)]
    return F


def _patch(mu, s, m, rl, rr_, yl, N=26):
    """collocation IVP on [rl, rr_] containing r*: data at rl, ODE (cleared of denominators) at all other nodes."""
    x, Dm = cheb(N)
    r = rl + (x + 1) * (rr_ - rl) / 2          # r[0] = rr_, r[N] = rl
    Dr = Dm * 2 / (rr_ - rl)
    f = 1 + s * r ** 2 - m / r
    u = 1 + 3 * s * r ** 2
    De = 3 * m / r - 2
    n1 = N + 1
    A = np.zeros((2 * n1, 2 * n1), dtype=complex)
    A[:n1, :n1] = (f * r)[:, None] * Dr + np.diag(f + u)
    A[:n1, n1:] = np.diag(De)
    A[n1:, :n1] = -np.diag(mu * r ** 2 - 2 * f)
    A[n1:, n1:] = (r * De)[:, None] * Dr + np.diag(2 * (De + 1))
    rhs = np.zeros(2 * n1, dtype=complex)
    A[N, :] = 0; A[N, N] = 1; rhs[N] = yl[0]
    A[2 * n1 - 1, :] = 0; A[2 * n1 - 1, 2 * n1 - 1] = 1; rhs[2 * n1 - 1] = yl[1]
    A = A / np.abs(A).max(axis=1)[:, None] if False else A
    sc = np.abs(A).max(axis=1)
    sol = sla.solve(A / sc[:, None], rhs / sc)
    return r, sol[:n1], sol[n1:]


class TT:
    """regular TT solution, b(r_h) = 1 up to POSITIVE piecewise rescalings (so c/b and the sign of b are exact
    in meaning).  .wall() -> (b(R), c(R)); .at(r) -> (b, c) at radii in (r_h, R]."""

    def __init__(self, mu, s, rh, R, rtol=1e-10, dense=False):
        m, f, f1 = geom(s, rh)
        self.m_, self.f, self.rh, self.R, self.s, self.mu = m, f, rh, R, s, mu
        rs = 1.5 * m
        self.rs = rs
        F = _rhs(mu, s, m)
        uh = 1 + 3 * s * rh ** 2
        c1 = (mu * rh ** 2 + 2 * uh + 2) / (rh * uh)
        b1 = (-4 / rh - c1) / 2
        x0 = 1e-5 * rh / (1 + abs(mu) * rh ** 2)
        y0 = np.array([1 + b1 * x0, -1 + c1 * x0], dtype=complex)
        kw = dict(rtol=rtol, atol=1e-300, method='DOP853', dense_output=dense)
        self.pieces = []
        self.x0 = x0
        kap0 = np.sqrt(abs(mu) + 1.0)
        def march(a, b_, y):
            # integrate in segments, renormalising by a POSITIVE factor after each (m = c/b and sign(b) unaffected)
            nseg = int(np.ceil(kap0 * (b_ - a) * 3.0 / 150.0)) + 1
            edges = np.linspace(a, b_, nseg + 1)
            for i in range(nseg):
                sol_ = solve_ivp(F, (edges[i], edges[i + 1]), y, **kw)
                self.pieces.append(('ivp', edges[i], edges[i + 1], sol_))
                y = sol_.y[:, -1]
                y = y / (abs(y[0]) + abs(y[1]))
            return y
        if R <= rs * (1 - 1e-12):
            self.yR = march(rh + x0, R, y0)
            return
        kap = np.sqrt(abs(mu) + 1.0)
        dl = min(0.15 * (rs - rh), 2.0 / kap, 0.2 * rs)
        dr = min(dl, R - rs) if R > rs else 0.0
        if R - rs < 1e-9 * rs:
            dr = 0.0
        yl = march(rh + x0, rs - dl, y0)
        scale = abs(yl[0]) + abs(yl[1])
        if dr == 0.0:
            # wall at r*: patch on [r* - dl, r*]
            r, b, c = _patch(mu, s, m, rs - dl, rs, yl / scale)
            self.pieces.append(('patch', rs - dl, rs, (r, b * scale, c * scale)))
            self.yR = np.array([b[0], c[0]]) * scale
            return
        r, b, c = _patch(mu, s, m, rs - dl, rs + dr, yl / scale)
        self.pieces.append(('patch', rs - dl, rs + dr, (r, b * scale, c * scale)))
        yp = np.array([b[0], c[0]]) * scale
        if R - (rs + dr) < 1e-13 * rs:
            self.yR = yp
            return
        self.yR = march(rs + dr, R, yp / (abs(yp[0]) + abs(yp[1])))

    def wall(self):
        return self.yR[0], self.yR[1]

    def at(self, rq):
        rq = np.atleast_1d(rq)
        out = np.empty((2, len(rq)), dtype=complex)
        for i, x in enumerate(rq):
            for (kind, lo, hi, dat) in self.pieces:
                if lo - 1e-15 <= x <= hi + 1e-15:
                    if kind == 'ivp':
                        out[:, i] = dat.sol(min(max(x, lo), hi))
                    else:
                        r, b, c = dat
                        N = len(r) - 1
                        w = np.ones(N + 1); w[0] = w[-1] = 0.5; w = w * (-1) ** np.arange(N + 1)
                        d = x - r
                        k = np.where(np.abs(d) < 1e-15)[0]
                        if len(k):
                            out[:, i] = (b[k[0]], c[k[0]])
                        else:
                            t = w / d
                            out[:, i] = ((t @ b) / t.sum(), (t @ c) / t.sum())
                    break
            else:
                raise ValueError('radius outside range: %r' % x)
        return out[0], out[1]


def scalar_Phi(L, s, rh, R, rtol=1e-10):
    """Phi = phi'(R)/phi(R) for the regular solution of r f phi'' + (2 f + r f') phi' + L r phi = 0."""
    m, f, f1 = geom(s, rh)
    f1h = f1(rh)
    f2h = 2 * s - 2 * m / rh ** 3
    p1 = -L / f1h
    # second coefficient: phi = 1 + p1 x + p2 x^2; order x of the equation:
    # r f phi'' -> rh f1 x * 2 p2 ; (2f + r f') phi' -> (rh f1) * 2 p2 x + (2 f1 + f1 + rh f2) x p1 ; L r phi -> L (x + rh p1 x)
    p2 = -((3 * f1h + rh * f2h) * p1 + L * (1 + rh * p1)) / (4 * rh * f1h)
    x0 = 1e-4 * rh / (1 + np.sqrt(abs(L)) * rh)
    y0 = np.array([1 + p1 * x0 + p2 * x0 ** 2, p1 + 2 * p2 * x0], dtype=complex)
    def F(x, y):
        fx = 1 + s * x * x - m / x
        fpx = 2 * s * x + m / (x * x)
        return [y[1], -((2 * fx + x * fpx) * y[1] + L * x * y[0]) / (x * fx)]
    nseg = int(np.ceil(np.sqrt(abs(L) + 1.0) * (R - rh) * 3.0 / 150.0)) + 1
    edges = np.linspace(rh + x0, R, nseg + 1)
    y = y0
    for i in range(nseg):
        sol = solve_ivp(F, (edges[i], edges[i + 1]), y, rtol=rtol, atol=1e-300, method='DOP853')
        y = sol.y[:, -1]
        y = y / (abs(y[0]) + abs(y[1]))
    return y[1] / y[0]


def Ttilde_parts(mu, s, rh, R, rtol=1e-10):
    """alpha-independent part: m(R; mu) = c/b and b(R) (b(r_h) = 1)."""
    b, c = TT(mu, s, rh, R, rtol=rtol).wall()
    return c / b, b


def Ttilde(mu, alpha, s, rh, R, mwall=None, rtol=1e-10):
    m, f, f1 = geom(s, rh)
    lam = alpha / 2
    Lv = (-3.0 * s + mu * (-(1 + 4 * lam) / 2)) / (1 + lam)
    if mwall is None:
        mwall = Ttilde_parts(mu, s, rh, R, rtol)[0]
    Phi = scalar_Phi(Lv, s, rh, R, rtol)
    fR = f(R); q = R * f1(R) / 2 + 2 * fR
    return (mu * R * (1 + 3 * mwall) - 2 * Phi * (fR + q * mwall)) / (mu - 2 * s)
