"""Poles of W (zeros of f b + q c at the wall) for the flat Schwarzschild cavity, compared with Gregory-Ross.

Written 13 Nov 2026 for the S2 referee round (referee item S10).  Units r_h = 1 (m = 1, M = 1/2, r* = 3/2).
The regular TT solution of (eq:TT) is integrated from the bolt along a path that leaves the real axis in a
half-circle around the apparent singularity at r* (every solution is analytic there, so the path does not matter).
For each wall radius R > r* we find the real mu < 0 with (f b + q c)(R; mu) = 0, the Gregory-Ross isothermal
boundary condition (Remark rem:GR), and print mu M^2.  Gregory and Ross report: a negative mode only for r_b > 3M
(their Fig. 2), and the infinite-cavity value lambda = -0.19/M^2 (GPY) as the large-cavity limit.
Run: python s2_gr_poles.py
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

m = 1.0
rh = 1.0
rs = 1.5 * m


def rhs_r(r, y, mu):
    b, c = y
    f = 1 - m / r
    u = 1.0
    D = 3 * m / r - 2
    db = -((f + u) * b + D * c) / (f * r)
    dc = ((mu * r**2 - 2 * f) * b - 2 * (D + 1) * c) / (r * D)
    return np.array([db, dc])


def integrate(mu, R, eps=1e-7):
    """Regular TT solution, b(r_h) = 1, evaluated at R (real)."""
    opts = dict(rtol=1e-11, atol=1e-13)
    y0 = np.array([1.0 + 0j, -1.0 + 0j])
    r0 = rh + eps
    if R < rs:
        sol = solve_ivp(lambda r, y: rhs_r(r, y, mu), (r0, R), y0, **opts)
        return sol.y[:, -1]
    rad = min(0.25, (R - rs) / 2)
    r1 = rs - rad
    sol = solve_ivp(lambda r, y: rhs_r(r, y, mu), (r0, r1), y0, **opts)
    y = sol.y[:, -1]
    # half circle r = rs + rad e^{i(pi - t)}, t in [0, pi]
    def rhs_t(t, y):
        r = rs + rad * np.exp(1j * (np.pi - t))
        drdt = -1j * rad * np.exp(1j * (np.pi - t))
        return rhs_r(r, y, mu) * drdt
    sol = solve_ivp(rhs_t, (0, np.pi), y.astype(complex), **opts)
    y = sol.y[:, -1]
    sol = solve_ivp(lambda r, y: rhs_r(r, y, mu), (rs + rad, R), y, **opts)
    return sol.y[:, -1]


def wallfun(mu, R):
    b, c = integrate(mu, R)
    f = 1 - m / R
    q = (m / R) / 2 * 1.0 + 2 * f       # q = r f'/2 + 2 f, r f' = m/r
    v = f * b + q * c
    return v.real, abs(v.imag)


def main():
    # check: mu = 0, R = r* = 3M is a zero of f b + q c (Cor. cor:Rz, flat)
    vi, _ = wallfun(0.0, 0.99 * rs)
    vo, _ = wallfun(0.0, 1.01 * rs)
    print('mu = 0: (f b + q c)(R) at R = 0.99 r*: %+.4e, at 1.01 r*: %+.4e  (sign change at 3M)' % (vi, vo))
    for R in (1.6, 2.0, 2.5, 3.0, 5.0, 10.0, 20.0):
        grid = -np.geomspace(1e-4, 3.0, 120)[::-1]
        vals = [wallfun(mu, R)[0] for mu in grid]
        roots = []
        for i in range(len(grid) - 1):
            if vals[i] * vals[i + 1] < 0:
                roots.append(brentq(lambda z: wallfun(z, R)[0], grid[i], grid[i + 1], xtol=1e-12))
        # keep roots that are true zeros (not poles of the solution)
        roots = [z for z in roots if abs(wallfun(z, R)[0]) < 1e-6]
        print('R/M = %6.2f: negative zeros of f b + q c: %s   (mu M^2 = %s)' % (
            2 * R, ['%.5f' % z for z in roots], ['%.5f' % (z * 0.25) for z in roots]))
    print('Gregory-Ross / GPY infinite-cavity value: mu M^2 = -0.19 (mu r_h^2 = -0.76)')


if __name__ == '__main__':
    main()
