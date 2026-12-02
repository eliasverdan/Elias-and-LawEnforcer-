"""Referee script 3 (12 Nov 2026). Independent numerics; no use of the authors' integrators except to compare.

 N  normalisation: the 2x2 system on the static patch of S^4 (s = -1, m = 0) must give mu = l(l+3), l = 2, 4, ...
 W  W(mu) from a Chebyshev collocation solve of the 2x2 system (boundary-value form, regularity built in),
    compared with the authors' ads_beyond.solve_bc and secular.theta_TT at complex mu
 P  properties claimed in the proofs: Im W < 0 (upper half-plane), Re W >= W(0), 0 < W < 3R/q on mu <= 0,
    a1 > 0, j > 1/3, P > 0 -- with my W
 E  the 15 Oct engine: lowest eigenvalues for cavities with R < 3m/2 (AdS r_h = 1, R = 2.5 etc), several alpha;
    and the secular equation -W = x_lam at the engine eigenvalues with my own W and Phi
"""
import os
import sys
import numpy as np
import scipy.linalg as sla

HERE = os.path.dirname(os.path.abspath(__file__))
UP = os.path.dirname(HERE)
sys.path.insert(0, UP)
sys.path.insert(0, os.path.join(os.path.dirname(UP), 'lms_positive_lambda_2026-10-15'))


def cheb(N, a, b):
    x = np.cos(np.pi * np.arange(N + 1) / N)
    c = np.hstack([2, np.ones(N - 1), 2]) * (-1) ** np.arange(N + 1)
    X = np.tile(x, (N + 1, 1)).T
    dX = X - X.T
    D = np.outer(c, 1 / c) / (dX + np.eye(N + 1))
    D = D - np.diag(D.sum(axis=1))
    rr = a + (b - a) * (x + 1) / 2          # rr[0] = b (outer), rr[-1] = a (inner)
    return rr, D * 2 / (b - a)


def geom(s, rh):
    m = rh * (1 + s * rh ** 2)
    f = lambda x: 1 + s * x ** 2 - m / x
    return m, f


def tt_ops(s, m, rr, D):
    """Collocation matrices of   f r b' + (f+u) b + Delta c = 0 ,   r Delta c' + 2 f b + 2(Delta+1) c = mu r^2 b."""
    f = 1 + s * rr ** 2 - (m / rr if m != 0 else 0 * rr)
    u = 1 + 3 * s * rr ** 2
    Dl = u - 3 * f
    N1 = len(rr)
    I = np.eye(N1)
    A = np.zeros((2 * N1, 2 * N1))
    B = np.zeros((2 * N1, 2 * N1))
    A[:N1, :N1] = (f * rr)[:, None] * D + np.diag(f + u)
    A[:N1, N1:] = np.diag(Dl)
    A[N1:, :N1] = np.diag(2 * f)
    A[N1:, N1:] = (rr * Dl)[:, None] * D + np.diag(2 * (Dl + 1))
    B[N1:, :N1] = np.diag(rr ** 2)
    return A, B, f


def solve_bc_colloc(mu, s, rh, R, N=60):
    """regular solution of the TT system on [rh, R] normalised by b(rh) = 1; returns (b(R), c(R), residual)."""
    m, _ = geom(s, rh)
    rr, D = cheb(N, rh, R)
    A, B, f = tt_ops(s, m, rr, D)
    N1 = N + 1
    Mx = (A - mu * B).astype(complex)
    row = np.zeros((1, 2 * N1), dtype=complex)
    row[0, N1 - 1] = 1.0                      # b at rr[-1] = rh
    Mfull = np.vstack([Mx, row])
    rhs = np.zeros(2 * N1 + 1, dtype=complex)
    rhs[-1] = 1.0
    sol, *_ = np.linalg.lstsq(Mfull, rhs, rcond=None)
    res = np.linalg.norm(Mfull @ sol - rhs)
    return sol[0], sol[N1], res, (rr, sol[:N1], sol[N1:])


def W_of(mu, s, rh, R, N=60):
    m, f = geom(s, rh)
    b, c, res, _ = solve_bc_colloc(mu, s, rh, R, N)
    fR = f(R)
    p = R * (2 * s * R + m / R ** 2)
    q = p / 2 + 2 * fR
    return R * (b + 3 * c) / (fR * b + q * c), c / b, res, (fR, q)


def phi_colloc(L, s, rh, R, N=60):
    """Phi = phi'(R)/phi(R), regular solution of (r^2 f phi')' + L r^2 phi = 0."""
    m, _ = geom(s, rh)
    rr, D = cheb(N, rh, R)
    f = 1 + s * rr ** 2 - m / rr
    Op = D @ (np.diag(rr ** 2 * f) @ D) + L * np.diag(rr ** 2)
    N1 = N + 1
    row = np.zeros((1, N1), dtype=complex)
    row[0, -1] = 1.0
    Mfull = np.vstack([Op.astype(complex), row])
    rhs = np.zeros(N1 + 1, dtype=complex)
    rhs[-1] = 1.0
    sol, *_ = np.linalg.lstsq(Mfull, rhs, rcond=None)
    return (D @ sol)[0] / sol[0]


def run_N():
    print('== N: normalisation on S^4 (static patch, f = 1 - r^2): eigenvalues of the 2x2 system regular at both ends')
    # Both ends are regular singular points (pole r = 0: b = c; horizon r = 1: c = -b). Expand b, c in Chebyshev
    # polynomials of degree N and collocate at the N+1 interior Gauss nodes: regularity is enforced by the ansatz.
    from numpy.polynomial import chebyshev as C
    N = 40
    N1 = N + 1
    xg = np.cos(np.pi * (np.arange(N1) + 0.5) / N1)
    rr = (xg + 1) / 2
    V = C.chebvander(xg, N)
    Vd = np.array([C.chebval(xg, C.chebder(np.eye(N1)[k])) for k in range(N1)]).T * 2.0
    s, m = -1.0, 0.0
    f = 1 + s * rr ** 2
    u = 1 + 3 * s * rr ** 2
    Dl = u - 3 * f
    A2 = np.zeros((2 * N1, 2 * N1)); B2 = np.zeros((2 * N1, 2 * N1))
    A2[:N1, :N1] = (f * rr)[:, None] * Vd + (f + u)[:, None] * V
    A2[:N1, N1:] = Dl[:, None] * V
    A2[N1:, :N1] = (2 * f)[:, None] * V
    A2[N1:, N1:] = (rr * Dl)[:, None] * Vd + (2 * (Dl + 1))[:, None] * V
    B2[N1:, :N1] = (rr ** 2)[:, None] * V
    w = sla.eig(A2, B2, right=False)
    w = w[np.isfinite(w)]
    w = np.sort(w[(np.abs(w.imag) < 1e-6) & (w.real > 0.5) & (w.real < 200)].real)
    print('   lowest eigenvalues:', np.round(w[:6], 6), ' expected l(l+3), even l: 10, 28, 54, 88, 130')


def run_W():
    import ads_beyond as ab
    import secular as sc
    print('== W: my collocation W(mu) against the authors\' two integrators')
    worst = 0
    for (s, rh, R) in [(0, 1.0, 1.2), (0, 1.0, 1.45), (1, 1.0, 1.5), (1, 1.0, 2.5), (1, 0.3, 0.45), (1, 3.0, 20.0)]:
        m, f = geom(s, rh)
        for mu in (-3.0, -0.2 + 0.7j, -5 + 5j, 0.0 + 2j, 1.5 + 0.3j, -40 + 1j):
            W, mm, res, (fR, q) = W_of(mu, s, rh, R, N=70)
            b2, c2 = ab.solve_bc(mu, s, rh, R)
            W2 = R * (b2 + 3 * c2) / (fR * b2 + q * c2)
            Th, (a3, b3, c3) = sc.theta_TT(complex(mu), s, rh, R)
            W3 = R * (b3 + 3 * c3) / (fR * b3 + q * c3)
            e2, e3 = abs(W - W2) / abs(W), abs(W - W3) / abs(W)
            worst = max(worst, e2)
            print('   s=%d rh=%.1f R=%-5.2f mu=%-12s W=%-28s rel.diff ads_beyond %.1e  secular %.1e  (colloc resid %.0e)' % (
                s, rh, R, mu, np.round(W, 8), e2, e3, res))
    print('   worst relative difference to ads_beyond.solve_bc: %.2e' % worst)


def run_P():
    print('== P: the claimed properties, with my W (R < r* = 3m/2)')
    geoms = [(0, 1.0, 1.05), (0, 1.0, 1.3), (0, 1.0, 1.48), (1, 1.0, 1.2), (1, 1.0, 2.5), (1, 1.0, 2.95),
             (1, 0.3, 0.4), (1, 0.3, 0.485), (1, 3.0, 10.0), (1, 3.0, 44.0), (0.01, 1.0, 1.5), (25.0, 1.0, 30.0)]
    res_ = np.concatenate([[0.0], np.logspace(-3, 2.7, 16)])
    ims = np.logspace(-4, 2.7, 16)
    tot = 0
    bad = dict(ImW=0, ReW=0, a1=0, j=0, P=0, axis=0, argx=0)
    jmin = 9
    margin = 9
    for (s, rh, R) in geoms:
        m, f = geom(s, rh)
        assert R < 1.5 * m
        W0, m0, _, (fR, q) = W_of(0.0, s, rh, R)
        W0 = W0.real
        for x in np.concatenate([[0.0], np.logspace(-3, 3.5, 40)]):
            Wx, mx, _, _ = W_of(-x, s, rh, R)
            ok = (0 < Wx.real < 3 * R / q) and abs(Wx.imag) < 1e-8 and mx.real < -1 / 3
            bad['axis'] += not ok
        for re in res_:
            for im in ims:
                mu = complex(-re, im)
                W, mm, _, _ = W_of(mu, s, rh, R)
                a1 = mm.imag / im
                j = -re * a1 - mm.real
                P = fR + 3 * q * abs(mm) ** 2 - (q + 3 * fR) * j + 6 * fR * (-re) * a1
                tot += 1
                bad['ImW'] += not W.imag < 0
                bad['ReW'] += not W.real >= W0 * (1 - 1e-7)
                bad['a1'] += not a1 > 0
                bad['j'] += not j > 1 / 3
                bad['P'] += not ((mu * W).imag > 0 and P > 0)
                jmin = min(jmin, j)
                margin = min(margin, W.real / W0 - 1)
        # also the first quadrant: Im W < 0 there too (Nevanlinna), away from the poles
        for re in np.logspace(-2, 2, 9):
            for im in ims[4:]:
                W, mm, _, _ = W_of(complex(re, im), s, rh, R)
                tot += 1
                bad['ImW'] += not W.imag < 0
    print('   points %d ; failures %s ; min j %.4f ; min (Re W/W(0) - 1) %.2e' % (tot, bad, jmin, margin))


def x_lam(mu, alpha, s, rh, R, n=4):
    lam = alpha / 2
    kappa = -3.0 * s
    sigma = -(1 + n * lam) / (n - 2)
    L = (kappa + mu * sigma) / (1 + lam)
    return (n - 2) * phi_colloc(L, s, rh, R) / (-mu)


def run_X():
    print('== X: the scalar side with my own Phi: Re x > 0 and 0 <= arg x <= pi - arg mu on the closed second quadrant')
    tot = bad = 0
    for (s, rh, R) in [(0, 1.0, 1.3), (0, 1.0, 1.48), (1, 1.0, 2.5), (1, 0.3, 0.45), (1, 3.0, 20.0)]:
        for al in (-0.51, -0.7, -1.0, -1.5, -1.99):
            for re in np.concatenate([[0.0], np.logspace(-2, 2, 7)]):
                for im in np.logspace(-3, 2, 7):
                    mu = complex(-re, im)
                    x = x_lam(mu, al, s, rh, R)
                    ax = np.angle(x)
                    tot += 1
                    bad += not (x.real > 0 and -1e-9 <= ax <= np.pi - np.angle(mu) + 1e-9)
            for re in np.logspace(-2, 3, 12):
                x = x_lam(-re, al, s, rh, R)
                tot += 1
                bad += not (x.real > 0 and abs(x.imag) < 1e-8 * abs(x))
    print('   points %d, failures %d' % (tot, bad))
    tot = bad = 0
    for al in (-0.3, -2.3):
        for (s, rh, R) in [(0, 1.0, 1.3), (1, 1.0, 2.5)]:
            for re in np.concatenate([[0.0], np.logspace(-2, 2, 7)]):
                for im in np.logspace(-3, 2, 7):
                    x = x_lam(complex(-re, im), al, s, rh, R)
                    tot += 1
                    bad += not (x.real > 0)
    print('   outside the window (alpha = -0.3, -2.3): Re x > 0 fails at %d of %d points (expected to fail somewhere)' % (bad, tot))


def run_E():
    import lms_lambda_positive_checks as eng
    print('== E: 15 Oct engine, cavities with R < 3m/2: lowest physical eigenvalues, and my secular equation at them')
    cases = [(1, 1.0, 2.5), (1, 1.0, 2.9), (1, 1.0, 1.3), (1, 0.3, 0.45), (1, 3.0, 12.0), (0, 1.0, 1.25), (0, 1.0, 1.45)]
    worst = 0
    for (s, rh, R) in cases:
        m, f = geom(s, rh)
        for al in (-0.55, -0.8, -1.0, -1.4, -1.9):
            out = {}
            for N in (36, 48):
                res, dom, fnum, Lam = eng.run_case(4, 'sph', 'b', al, rh, R, N=N, s=s)
                out[N] = res
            ph = out[48]['phys']
            low = [(p['mu'], p['ns']) for p in ph[:5]]
            minre = min(p['mu'].real for p in ph)
            minre36 = min(p['mu'].real for p in out[36]['phys'])
            resid = []
            for p in ph[:5]:
                w = complex(p['mu'])
                if abs(w) > 400:
                    continue
                W, _, _, _ = W_of(w, s, rh, R, N=70)
                x = x_lam(w, al, s, rh, R)
                resid.append(abs(W + x) / max(abs(W), abs(x)))
            worst = max(worst, max(resid) if resid else 0)
            print('   s=%d rh=%.1f R=%-5.2f (r*=%.3f) alpha=%+.2f  n_lms=%d  min Re mu = %.6g (N=36: %.6g)  lowest: %s  secular resid max %.1e' % (
                s, rh, R, 1.5 * m, al, out[48]['n_lms'], minre, minre36,
                ' '.join(('%.4g%+.3gi' % (w.real, w.imag) if n_ == 0 else '%.5g%s' % (w.real, '+' if n_ > 0 else '-')) for (w, n_) in low),
                max(resid) if resid else float('nan')))
    print('   worst secular residual |W + x|/max: %.2e' % worst)


if __name__ == '__main__':
    which = sys.argv[1:] or ['N', 'W', 'P', 'X', 'E']
    for k in which:
        globals()['run_' + k]()
