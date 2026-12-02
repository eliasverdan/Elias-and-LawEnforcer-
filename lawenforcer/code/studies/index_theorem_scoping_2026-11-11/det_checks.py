"""One-loop determinant of the static spherical sector (n = 4, AdS s = 1 and flat s = 0).

Claims:
 D1  ghost: the eigenvalues g of the LMS gauge operator P^dag P on radial vector fields are g = 4[(1+lam) L - kappa]
     with L the non-zero Neumann eigenvalues of the radial scalar Laplacian (xi = grad psi).
 D2  the entire function
        S(mu) = -(mu/2) (b + 3c) phi(R) + phi'(R) (f b + q c)/R ,   L = L(mu),  b(r_h) = phi(r_h) = 1,
     divided by its one spurious zero (mu - 2s), has exactly the LMS eigenvalues as zeros:
        - d/dmu log[S/(mu - 2s)] at 0  =  sum over eigenvalues of 1/mu_i.
 D3  the ghost function  Cg(g) = phi'_{L(g)}(R)/L(g)  likewise:  - d/dg log Cg at 0 = sum 1/g_k.
 D4  at mu = 0:  S(0) = phi'_{L0}(R) D_TT/R,  L0 = kappa/(1+lam),  D_TT = -2 f(R) I''_York(r_h)  (closed form),
     and the ghost function at 0 is phi'_{L0}(R)/L0:  the scalar factor is common.
"""
import os
import sys
import numpy as np
import scipy.linalg as sla
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ads_beyond as ab
import probe_spectrum as ps
eng = ps.eng
n = 4
NP = NF = 0


def report(name, ok, detail=''):
    global NP, NF
    NP += ok
    NF += (not ok)
    print('[%s] %s %s' % ('PASS' if ok else 'FAIL', name, detail))
    sys.stdout.flush()


def phi_at(L, s, rh, R, e0=1e-6):
    m_, f = ab.setup(s, rh)
    f1 = lambda x: 2 * s * x + m_ / x ** 2
    p1 = -L / f1(rh)
    x0 = rh * e0
    y0 = np.array([1.0 + p1 * x0, p1], dtype=complex)
    rhs = lambda x, y: [y[1], -(2 * x * f(x) + x ** 2 * f1(x)) / (x ** 2 * f(x)) * y[1] - L / f(x) * y[0]]
    sol = solve_ivp(rhs, (rh + x0, R), y0, rtol=1e-11, atol=1e-13, method='DOP853')
    return sol.y[0, -1], sol.y[1, -1]


def S_fun(mu, alpha, s, rh, R):
    lam = alpha / 2
    kappa = -3.0 * s
    sigma = -(1 + n * lam) / (n - 2)
    L = (kappa + mu * sigma) / (1 + lam)
    m_, f = ab.setup(s, rh)
    b, c = ab.solve_bc(mu, s, rh, R)
    fR = f(R)
    q = R * (2 * s * R + m_ / R ** 2) / 2 + 2 * fR
    ph, dph = phi_at(L, s, rh, R)
    return -(mu / 2) * (b + 3 * c) * ph + dph * (fR * b + q * c) / R


def dlog(fun, h=1e-4):
    """d/dx log fun at 0 by a 4-point complex-circle rule"""
    pts = [h, 1j * h, -h, -1j * h]
    v = [fun(z) for z in pts]
    d = sum(vv / z for vv, z in zip(v, pts)) / 4
    return (d / fun(0.0)).real


def engine(s, rh, R, alpha, N=56):
    sec = eng.sector(n, 'sph')
    mu0 = rh * (1 + s * rh ** 2)
    fnum, Lam = eng.background(n, s, mu0)
    dom = eng.Domain(rh, R, N, kind='r')
    M = sec.build(dom, alpha, Lam, fnum, horizon=0, wall=1)
    res = eng.analyze(M)
    return np.array([m['mu'] for m in res['phys']]), np.sort(res['gev'])


cases = [(1, 1.0, 2.0), (1, 1.0, 4.0), (1, 0.3, 0.45), (1, 0.3, 0.8), (1, 0.6, 2.5)]
alphas = (-0.7, -1.0, -1.4)

# D1
worst = 0
for (s, rh, R) in cases[:3]:
    for al in alphas:
        lam = al / 2
        mus, gev = engine(s, rh, R, al)
        for g in gev[:6]:
            L = (g / 4 + (-3.0 * s)) / (1 + lam)
            ph, dph = phi_at(L, s, rh, R)
            worst = max(worst, abs(dph) / (abs(ph) * max(1.0, abs(L)) ** 0.5))
report('D1 gauge eigenvalues are 4[(1+lam)L - kappa] on the Neumann spectrum', worst < 1e-5, 'worst |phi\'/phi| at the predicted L: %.1e' % worst)

# D2, D3
rows = []
ok2 = ok3 = True
for (s, rh, R) in cases:
    for al in alphas:
        lam = al / 2
        kappa = -3.0 * s
        sums = []
        gs = []
        for N in (40, 56):
            mus, gev = engine(s, rh, R, al, N=N)
            keep = mus[np.abs(mus) < 0.25 * np.max(np.abs(mus))]
            sums.append((np.sum(1 / keep).real, len(keep), np.max(np.abs(keep))))
            gk = gev[: int(0.6 * len(gev))]
            gs.append((np.sum(1 / gk), len(gk), gk[-1]))
        lhs = -dlog(lambda z: S_fun(z, al, s, rh, R) / (z - 2 * s))
        Cg = lambda g: (lambda L: phi_at(L, s, rh, R)[1] / L)((g / 4 + kappa) / (1 + lam))
        lhs_g = -dlog(Cg)
        # tails: eigenvalues grow like n^2, so the omitted tail is about (number kept)/(largest kept) * const
        tail = lambda t: 2.0 * t[1] / abs(t[2])
        e2 = abs(lhs - sums[1][0])
        e3 = abs(lhs_g - gs[1][0])
        ok2 &= e2 < 3 * tail(sums[1])
        ok3 &= e3 < 3 * tail(gs[1])
        rows.append('s=%d rh=%.1f R=%.2f a=%+.1f | LMS: -dlogS %.5f, sum 1/mu %.5f (%d modes; tail scale %.1e) | ghost: -dlogC %.5f, sum 1/g %.5f (%d; tail %.1e)'
                    % (s, rh, R, al, lhs, sums[1][0], sums[1][1], tail(sums[1]), lhs_g, gs[1][0], gs[1][1], tail(gs[1])))
report('D2 zeros of S/(mu - 2s) are the LMS eigenvalues (first trace)', ok2, '')
report('D3 zeros of the ghost function are the gauge eigenvalues (first trace)', ok3, '')
for line in rows:
    print('      ' + line)

# D4
worst = 0
for (s, rh, R) in cases:
    m_, f = ab.setup(s, rh)
    fR = f(R)
    q = R * (2 * s * R + m_ / R ** 2) / 2 + 2 * fR
    b, c = ab.solve_bc(0.0, s, rh, R)
    DTT = (fR * b + q * c).real
    Tw = lambda x: None
    # York: I(r_h) = -beta R sqrt(f_R)/(4 pi) - r_h^2/4 at fixed beta = beta_reg; second derivative by differences
    def I(x, beta):
        return -beta * R * np.sqrt(1 + s * R ** 2 - x * (1 + s * x ** 2) / R) / (4 * np.pi) - x ** 2 / 4
    beta = 4 * np.pi * np.sqrt(fR) / ((1 + 3 * s * rh ** 2) / rh)
    h = 1e-4 * rh
    d2 = (I(rh + h, beta) - 2 * I(rh, beta) + I(rh - h, beta)) / h ** 2
    worst = max(worst, abs(DTT + 2 * fR * d2) / abs(DTT))
report("D4 D_TT = -2 f(R) I''_York(r_h)", worst < 1e-5, 'worst rel. diff %.1e (closed form exact in zero_mode_closed.py)' % worst)
print('%d passed, %d failed' % (NP, NF))
