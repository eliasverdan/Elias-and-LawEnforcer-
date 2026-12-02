"""Referee library for DET.md.  Own integrators (no code shared with ads_beyond.py / det_checks.py):
the regular TT solution and the regular scalar solution are integrated along ONE smooth complex arc
r(t) = r0 + (R - r0) (t + i eta t (1 - t)), which avoids r* = 3m/2 without a separate semicircle."""
import os
import sys
import numpy as np
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', 'lms_positive_lambda_2026-10-15'))
n = 4


def geom(s, rh):
    m = rh * (1 + s * rh ** 2)
    f = lambda x: 1 + s * x ** 2 - m / x
    f1 = lambda x: 2 * s * x + m / x ** 2
    return m, f, f1


def _path(r0, R, eta):
    z = lambda t: r0 + (R - r0) * (t + 1j * eta * t * (1 - t))
    dz = lambda t: (R - r0) * (1 + 1j * eta * (1 - 2 * t))
    return z, dz


def bc(mu, s, rh, R, eta=None, e0=1e-6, rtol=1e-11):
    """(b, c) at R, regular at the bolt, b(r_h) = 1."""
    m, f, f1 = geom(s, rh)
    uh = 1 + 3 * s * rh ** 2
    # first-order Frobenius data, derived by the referee: b = 1 + b1 x, c = -1 + c1 x
    # O(x^0) of the c-equation: c1 = [(mu rh^2) + 2 (uh + 1)]/(rh uh);  O(x^1) of the b-equation gives b1.
    c1 = (mu * rh ** 2 + 2 * (uh + 1)) / (rh * uh)
    b1 = -(c1 + 4 / rh) / 2
    x0 = rh * e0
    y0 = np.array([1 + b1 * x0, -1 + c1 * x0], dtype=complex)
    if eta is None:
        eta = 0.35 if R > 1.5 * m - 1e-9 else 0.0
    z, dz = _path(rh + x0, R, eta)

    def F(t, y):
        x = z(t)
        fx = 1 + s * x ** 2 - m / x
        u = 1 + 3 * s * x ** 2
        D = u - 3 * fx
        return np.array([-((fx + u) * y[0] + D * y[1]) / (fx * x),
                         ((mu * x ** 2 - 2 * fx) * y[0] - 2 * (D + 1) * y[1]) / (x * D)]) * dz(t)
    sol = solve_ivp(F, (0, 1), y0, rtol=rtol, atol=1e-300, method='DOP853')
    return sol.y[0, -1], sol.y[1, -1]


def phi(L, s, rh, R, eta=0.0, e0=1e-6, rtol=1e-11):
    """(phi, phi') at R for -box phi = L phi, regular at the bolt, phi(r_h) = 1."""
    m, f, f1 = geom(s, rh)
    p1 = -L / f1(rh)
    x0 = rh * e0
    y0 = np.array([1 + p1 * x0, p1], dtype=complex)
    z, dz = _path(rh + x0, R, eta)

    def F(t, y):
        x = z(t)
        fx = 1 + s * x ** 2 - m / x
        f1x = 2 * s * x + m / x ** 2
        return np.array([y[1], -(2 / x + f1x / fx) * y[1] - L / fx * y[0]]) * dz(t)
    sol = solve_ivp(F, (0, 1), y0, rtol=rtol, atol=1e-300, method='DOP853')
    return sol.y[0, -1], sol.y[1, -1]


def consts(alpha, s):
    lam = alpha / 2
    kappa = -3.0 * s
    sigma = -(1 + n * lam) / (n - 2)
    return lam, kappa, sigma


def S(mu, alpha, s, rh, R):
    lam, kappa, sigma = consts(alpha, s)
    L = (kappa + mu * sigma) / (1 + lam)
    m, f, f1 = geom(s, rh)
    b, c = bc(mu, s, rh, R)
    fR = f(R)
    q = R * f1(R) / 2 + 2 * fR
    p, dp = phi(L, s, rh, R)
    return -(mu / 2) * (b + 3 * c) * p + dp * (fR * b + q * c) / R


def Cg(g, alpha, s, rh, R):
    lam, kappa, sigma = consts(alpha, s)
    L = (g / 4 + kappa) / (1 + lam)
    return phi(L, s, rh, R)[1] / L


def d2I(s, rh, R):
    """York I''(r_h) at the regular period, closed form (det_ref1_sym.py)."""
    num = 6 * R ** 3 * rh ** 2 * s ** 2 - 2 * R ** 3 * s + 6 * R * rh ** 2 * s - 2 * R + 3 * rh ** 5 * s ** 2 + 2 * rh ** 3 * s + 3 * rh
    return num / (4 * (R - rh) * (3 * rh ** 2 * s + 1) * (R ** 2 * s + R * rh * s + rh ** 2 * s + 1))


def engine(s, rh, R, alpha, N=56):
    import lms_lambda_positive_checks as eng
    sec = eng.sector(n, 'sph')
    mu0 = rh * (1 + s * rh ** 2)
    fnum, Lam = eng.background(n, s, mu0)
    dom = eng.Domain(rh, R, N, kind='r')
    M = sec.build(dom, alpha, Lam, fnum, horizon=0, wall=1)
    res = eng.analyze(M)
    return np.array([mm['mu'] for mm in res['phys']]), np.sort(res['gev'])


def converged(s, rh, R, alpha, N1=44, N2=56, tol=1e-6):
    """Engine eigenvalues that agree between two resolutions (relative tol)."""
    m1, g1 = engine(s, rh, R, alpha, N1)
    m2, g2 = engine(s, rh, R, alpha, N2)
    mk = np.array([w for w in m2 if np.min(np.abs(m1 - w)) < tol * max(1, abs(w))])
    gk = np.array([w for w in g2 if np.min(np.abs(g1 - w)) < tol * max(1, abs(w))])
    return mk[np.argsort(np.abs(mk))], np.sort(gk)


def newton(fun, z0, h=1e-5, it=40, tol=1e-12):
    z = complex(z0)
    for _ in range(it):
        hh = h * max(1.0, abs(z))
        f0 = fun(z)
        d = (fun(z + hh) - fun(z - hh)) / (2 * hh)
        dz = f0 / d
        z = z - dz
        if abs(dz) < tol * max(1.0, abs(z)):
            break
    return z


def count_zeros(fun, centre, rad, K=400):
    """argument principle on a circle"""
    t = 2 * np.pi * np.arange(K + 1) / K
    v = np.array([fun(centre + rad * np.exp(1j * tt)) for tt in t[:-1]])
    ph = np.unwrap(np.angle(np.append(v, v[0])))
    return (ph[-1] - ph[0]) / (2 * np.pi), np.max(np.abs(np.diff(ph)))
