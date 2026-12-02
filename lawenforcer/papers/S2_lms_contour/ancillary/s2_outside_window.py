"""Outside the window x_lambda takes negative values on the negative real axis (Remark rem:outside, referee item M4).

Written 13 Nov 2026 for the S2 referee round.  The proof in the paper: for alpha outside [-2, -1/2],
L(mu) = (kappa + mu sigma)/(1 + lam) -> +infinity as mu -> -infinity; at each Dirichlet eigenvalue L_k > max(L(0), 0)
of the scalar problem -(r^2 f phi')' = L r^2 phi (regular at the bolt, phi(R) = 0) the function
x_lambda = 2 Phi/(-mu), Phi = phi'(R)/phi(R), has a simple pole at a real mu_k < 0 and changes sign there.
This script checks the statement numerically: it finds the first Dirichlet eigenvalue L_1, the corresponding mu_1,
(the first one above max(L(0), 0)), and evaluates x_lambda just above and just below mu_1, for alpha = -0.3, -0.45, -2.3, -3 in a flat and an AdS cavity;
as a control it shows that inside the window x_lambda > 0 at the same points.
Run: python s2_outside_window.py
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def phi_R(L, s, rh, R, eps=1e-8):
    m = rh * (1 + s * rh**2)
    f = lambda r: 1 + s * r**2 - m / r
    fp_h = (1 + 3 * s * rh**2) / rh
    # y = r^2 f phi'; y' = -L r^2 phi; phi' = y/(r^2 f)
    def rhs(r, z):
        ph, y = z
        return [y / (r**2 * f(r)), -L * r**2 * ph]
    z0 = [1 - L * eps / fp_h, -L * rh**2 * eps]
    sol = solve_ivp(rhs, (rh + eps, R), z0, rtol=1e-11, atol=1e-13)
    ph, y = sol.y[:, -1]
    return ph, y / (R**2 * f(R))


def x_lam(mu, alpha, s, rh, R):
    lam = alpha / 2
    kappa = -3 * s
    sigma = -(1 + 4 * lam) / 2
    L = (kappa + mu * sigma) / (1 + lam)
    ph, dph = phi_R(L, s, rh, R)
    return 2 * (dph / ph) / (-mu)


def dirichlet_above(s, rh, R, Lmin):
    """First Dirichlet eigenvalue L_k > Lmin (the proof needs L_k > max(L(0), 0))."""
    Ls = np.linspace(max(Lmin, 0.0) + 1e-3, max(Lmin, 0.0) + 400, 1600)
    v = [phi_R(L, s, rh, R)[0] for L in Ls]
    for i in range(len(Ls) - 1):
        if v[i] * v[i + 1] < 0:
            return brentq(lambda L: phi_R(L, s, rh, R)[0], Ls[i], Ls[i + 1], xtol=1e-13)
    raise RuntimeError('no Dirichlet eigenvalue found')


def main():
    ok = True
    for tag, s, rh, R in (('flat r_h=1 R=1.2', 0.0, 1.0, 1.2), ('AdS s=1 r_h=1 R=4', 1.0, 1.0, 4.0)):
        print('%s:' % tag)
        for alpha in (-0.3, -0.45, -2.3, -3.0):
            lam = alpha / 2
            kappa = -3 * s
            sigma = -(1 + 4 * lam) / 2
            L0 = kappa / (1 + lam)
            L1 = dirichlet_above(s, rh, R, L0)
            mu1 = ((1 + lam) * L1 - kappa) / sigma
            print('   alpha = %5.2f: L(0) = %.4f, Dirichlet eigenvalue used L_k = %.6f' % (alpha, L0, L1))
            d = 1e-6 * abs(mu1)
            xa, xb = x_lam(mu1 + d, alpha, s, rh, R), x_lam(mu1 - d, alpha, s, rh, R)
            good = mu1 < 0 and xa * xb < 0 and min(xa, xb) < 0
            ok &= good
            print('   alpha = %5.2f: mu_1 = %12.5f; x_lambda(mu_1 + d) = %+.3e, x_lambda(mu_1 - d) = %+.3e  %s' % (
                alpha, mu1, xa, xb, 'sign change, negative values: yes' if good else 'FAIL'))
        for alpha in (-0.6, -1.0, -1.9):
            mus = -np.geomspace(1e-3, 1e4, 60)
            xs = [x_lam(mu, alpha, s, rh, R) for mu in mus]
            good = min(xs) > 0
            ok &= good
            print('   control alpha = %5.2f (window): min x_lambda over 60 points of (-1e4, -1e-3) = %+.3e  %s' % (
                alpha, min(xs), 'positive' if good else 'FAIL'))
    print('ALL PASS' if ok else 'SOME FAIL')


if __name__ == '__main__':
    main()
