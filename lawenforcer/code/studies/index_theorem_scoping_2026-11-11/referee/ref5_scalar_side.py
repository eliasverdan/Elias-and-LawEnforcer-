"""Referee script 5. The scalar side with a Riccati integration (own code): y = r^2 f phi'/phi,
    y' = -L r^2 - y^2/(r^2 f),  y ~ -L r_h^2 (r - r_h) at the bolt;   Phi = y(R)/(R^2 f(R)).
Checks, for alpha in the window and Lambda <= 0, on the closed second quadrant of mu (and the negative axis):
    Re x_lam > 0   and   0 <= arg x_lam <= pi - arg mu,      x_lam = (n-2) Phi(L(mu))/(-mu).
Also the Neumann expansion itself: 1/Phi(L) against  sum_k w_k/(nu_k - L)  built from a collocation Neumann spectrum.
"""
import numpy as np
from ref_util import csolve
import scipy.linalg as sla
import ref3_numerics as r3


def Phi(L, s, rh, R, e0=1e-6):
    m, f = r3.geom(s, rh)
    x0 = rh * e0
    fp = 2 * s * rh + m / rh ** 2
    # second-order start: phi = 1 + p1 x, p1 = -L/f'(rh);  y = r^2 f phi'/phi ~ -L rh^2 x
    y0 = np.array([-L * rh ** 2 * x0], dtype=complex)
    F = lambda x, y: [-L * x * x - y[0] ** 2 / (x * x * f(x))]
    y = csolve(F, (rh + x0, R), y0)
    return y[0] / (R * R * f(R))


def x_lam(mu, alpha, s, rh, R, n=4):
    lam = alpha / 2
    kappa = -3.0 * s
    sigma = -(1 + n * lam) / (n - 2)
    L = (kappa + mu * sigma) / (1 + lam)
    return (n - 2) * Phi(L, s, rh, R) / (-mu)


if __name__ == '__main__':
    tot = bad = 0
    worst = None
    for (s, rh, R) in [(0, 1.0, 1.3), (0, 1.0, 1.48), (1, 1.0, 2.5), (1, 0.3, 0.45), (1, 3.0, 20.0), (0, 1.0, 4.0), (1, 0.3, 3.0)]:
        for al in (-0.51, -0.7, -1.0, -1.5, -1.99):
            for re in np.concatenate([[0.0], np.logspace(-2, 2, 7)]):
                for im in np.logspace(-3, 2, 7):
                    mu = complex(-re, im)
                    x = x_lam(mu, al, s, rh, R)
                    ax = np.angle(x)
                    tot += 1
                    ok = (x.real > 0 and -1e-9 <= ax <= np.pi - np.angle(mu) + 1e-9)
                    if not ok:
                        bad += 1
                        worst = (s, rh, R, al, mu, x)
            for re in np.logspace(-2, 3, 12):
                x = x_lam(-re, al, s, rh, R)
                tot += 1
                if not (x.real > 0 and abs(x.imag) < 1e-8 * abs(x)):
                    bad += 1
                    worst = (s, rh, R, al, -re, x)
    print('inside the window: points %d, failures %d %s' % (tot, bad, worst if worst else ''))
    tot = bad = 0
    for al in (-0.3, -2.3):
        for (s, rh, R) in [(0, 1.0, 1.3), (1, 1.0, 2.5)]:
            for re in np.concatenate([[0.0], np.logspace(-2, 1, 5)]):
                for im in np.logspace(-2, 1, 5):
                    try:
                        x = x_lam(complex(-re, im), al, s, rh, R)
                    except Exception:
                        continue
                    tot += 1
                    bad += not (x.real > 0)
    print('outside the window (alpha = -0.3, -2.3): Re x > 0 fails at %d of %d points' % (bad, tot))

    # Neumann expansion: Neumann eigenpairs of -(1/r^2)(r^2 f psi')' = nu psi on [rh, R], weight r^2, psi'(R) = 0
    print('Neumann expansion 1/Phi(L) = R^2 f(R) * sum_k psi_k(R)^2/(nu_k - L)   (psi_k normalised with weight r^2):')
    from numpy.polynomial import legendre as Lg
    for (s, rh, R) in [(0, 1.0, 1.3), (1, 1.0, 2.5)]:
        m, f = r3.geom(s, rh)
        N = 120
        # Galerkin with Legendre polynomials on [rh, R] (natural boundary conditions: Neumann at R, regular at rh)
        xg, wg = Lg.leggauss(2 * N)
        rq = rh + (R - rh) * (xg + 1) / 2
        wq = wg * (R - rh) / 2
        V = Lg.legvander(xg, N)
        Vd = np.array([Lg.legval(xg, Lg.legder(np.eye(N + 1)[k])) for k in range(N + 1)]).T * 2 / (R - rh)
        K = Vd.T @ ((wq * rq ** 2 * f(rq))[:, None] * Vd)
        Mm = V.T @ ((wq * rq ** 2)[:, None] * V)
        nu, U = sla.eigh(K, Mm)
        psiR = Lg.legvander(np.array([1.0]), N) @ U
        psiR = psiR[0]
        print('   s=%g rh=%g R=%g: lowest Neumann eigenvalues %s' % (s, rh, R, np.round(nu[:4], 5)))
        for L in (-2.0, -0.3 + 0.4j, -30 + 5j, 1j, -0.01):
            ser = np.cumsum(psiR ** 2 / (nu - L))
            lhs = 1 / Phi(L, s, rh, R)
            print('      L=%-12s 1/Phi = %-30s  series (10, 40, %d terms) x R^2 f: %s' % (
                L, np.round(lhs, 7), N + 1, [np.round(R * R * f(R) * ser[k], 5) for k in (9, 39, N)]))
