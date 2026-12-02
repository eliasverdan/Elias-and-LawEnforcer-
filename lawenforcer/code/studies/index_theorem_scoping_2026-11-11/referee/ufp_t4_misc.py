"""Referee: miscellaneous checks for UNSTABLE.md sections 2-3 and the Corollary.
 M1  real-mu identity at mu = 2s = 0 (flat): m + 1/3 = K3/(|k| b^2), K3 = int r^2 (c + b/3)^2 + (2/9) r^2 b^2
 M2  flat: x_lambda -> 2 sigma (R^3 - r_h^3)/(3 (1+lam) R^2 f(R)) as mu -> 0-; AdS: x_lambda -> +infinity like 1/|mu|
 M3  sign of I'' (own sympy, York action) against R < R_z, on a grid of (s, r_h, R)
 M4  the marginal radius: engine spectrum at R = R_z (AdS) and R = r* (flat): one eigenvalue ~ 0, none negative
 M5  Z - Z_lambda strictly decreasing on (theta, 0) and Z(mu) -> -inf (flat) at 0-: sampled
"""
import os, sys
import numpy as np
from scipy.integrate import quad
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..'))
import ufp_lib as L
import ufp_ivp as V

print('M1 flat, mu = 0: m + 1/3 against K3/(|k| b^2) (closed-form b, c)')
rh = 1.0
for R in (1.51, 1.6, 2.0, 5.0, 30.0):
    xi = lambda r: (-(r ** 3 - 1) + 3) / (3 * r ** 2)
    xip = lambda r: -1.0 - 2 * xi(r) / r
    f = lambda r: 1 - 1 / r
    b = lambda r: 2 * xip(r) - xi(r) / (r ** 2 * f(r)) + 1 / (r * f(r))
    c = lambda r: 2 * xi(r) / r
    K3 = quad(lambda r: r ** 2 * (c(r) + b(r) / 3) ** 2 + (2 / 9) * r ** 2 * b(r) ** 2, 1 + 1e-12, R, epsabs=1e-13, epsrel=1e-13, limit=400, points=[1.5])[0]
    k = R ** 3 * f(R) / (3 / R - 2)
    print('   R=%5.2f: m+1/3 = %.10f   K3/(|k| b^2) = %.10f   (ivp solver: %.10f)' % (R, c(R) / b(R) + 1 / 3, K3 / (abs(k) * b(R) ** 2),
                                                                                (V.Ttilde_parts(0.0, 0, 1.0, R)[0].real + 1 / 3)))

print('M2 x_lambda = -2 Phi/mu as mu -> 0-')
for alpha in (-0.55, -1.0, -1.95):
    lam = alpha / 2; sig = -(1 + 4 * lam) / 2
    for (s, rh, R) in [(0, 1.0, 2.0), (0, 1.0, 6.0), (1, 0.3, 1.0)]:
        m, f, f1 = L.geom(s, rh)
        row = []
        for mu in (-1e-1, -1e-2, -1e-3, -1e-4):
            Lv = (-3.0 * s + mu * sig) / (1 + lam)
            row.append(-2 * V.scalar_Phi(Lv, s, rh, R).real / mu)
        lim = 2 * sig * (R ** 3 - rh ** 3) / (3 * (1 + lam) * R ** 2 * f(R)) if s == 0 else np.inf
        print('   a=%+.2f s=%g rh=%.1f R=%.1f: x_lambda at mu=-1e-1..-1e-4: %s ; predicted limit %s' % (alpha, s, rh, R, ' '.join('%.6g' % v for v in row), '%.6g' % lim))

print('M3 sign of I\'\' (sympy, I = beta E - S at fixed proper wall period) against R < R_z')
import sympy as sp
x, bb, Rr, ss = sp.symbols('x b R s', positive=True)
fR = 1 + ss * Rr ** 2 - x * (1 + ss * x ** 2) / Rr
I = bb * (-Rr * sp.sqrt(fR) / (4 * sp.pi)) - x ** 2 / 4
fp = 2 * ss * x + (1 + ss * x ** 2) / x
d2 = sp.lambdify((ss, x, Rr), sp.diff(I, x, 2).subs(bb, 4 * sp.pi * sp.sqrt(fR) / fp), 'numpy')
bad = tot = 0
for s in (0.0, 0.01, 1.0, 25.0):
    for rh_ in (0.02, 0.05, 0.1, 0.3, 0.45, 0.55, 0.6, 1.0, 2.0):
        rz = L.Rz(s, rh_) if s > 0 else 1.5 * rh_
        for R in rh_ * np.concatenate([np.linspace(1.01, 3, 40), np.logspace(0.5, 3, 30)]):
            if rz is not None and abs(R / rz - 1) < 1e-6:
                continue
            want = +1 if (rz is None or R < rz) else -1
            tot += 1
            bad += (np.sign(d2(s, rh_, R)) != want)
print('   %d of %d grid points disagree' % (bad, tot))

print('M4 marginal radius: engine spectrum (N=48), lowest three eigenvalues by real part')
import probe_spectrum as ps
for (s, rh_, R, tag) in [(0, 1.0, 1.5, 'flat R=r*'), (1, 0.3, L.Rz(1, 0.3), 'AdS R=R_z'), (1, 0.45, L.Rz(1, 0.45), 'AdS R=R_z'), (1, 0.3, 1.5 * 0.3 * 1.09, 'AdS R=r* (<R_z)')]:
    for alpha in (-0.55, -1.95):
        modes = [mm['mu'] for mm in ps.case(4, s, rh_, R, alpha, N=48) if abs(mm['mu']) < 300]
        modes = sorted(modes, key=lambda z: z.real)[:3]
        print('   %s s=%g rh=%.2f R=%.6f a=%+.2f: %s' % (tag, s, rh_, R, alpha, ' '.join('%.3e%+.0ei' % (z.real, z.imag) for z in modes)))
        sys.stdout.flush()

print('M5 monotonicity of Z - Z_lambda on (theta, 0) (400 points), limits')
from scipy.optimize import brentq
for (s, rh_, R) in [(0, 1.0, 1.6), (0, 1.0, 4.0), (1, 0.3, 1.0), (1, 0.3, 2.5), (1, 0.45, 1.2)]:
    m, f, f1 = L.geom(s, rh_)
    fRv = f(R); q = R * f1(R) / 2 + 2 * fRv; aD = abs(3 * m / R - 2)
    bR = lambda mu: V.Ttilde_parts(mu, s, rh_, R)[1].real
    g = -np.logspace(3, -6, 200)
    v = np.array([bR(z) for z in g]); i = np.where(np.sign(v[:-1]) != np.sign(v[1:]))[0]
    th = brentq(bR, g[i[0]], g[i[0] + 1], xtol=1e-13)
    mus = th + (0 - th) * np.linspace(1e-4, 1 - 1e-5, 400)
    Zs = np.array([(V.Ttilde_parts(z, s, rh_, R)[0].real + 1 / 3) / (z - 2 * s) for z in mus])
    for alpha in (-0.55, -1.95):
        lam = alpha / 2; sig = -(1 + 4 * lam) / 2
        xl = np.array([-2 * V.scalar_Phi((-3.0 * s + z * sig) / (1 + lam), s, rh_, R).real / z for z in mus])
        Zl = aD * xl / ((18 * R + 6 * q * xl) * (2 * s - mus))
        dd = Zs - Zl
        print('   s=%g rh=%.2f R=%.2f a=%+.2f theta=%.5f: Z decreasing %s, Z_lam increasing %s, x_lam increasing %s, sign changes of Z-Z_lam: %d ; Z-Z_lam at ends: %.3g, %.3g'
              % (s, rh_, R, alpha, th, bool(np.all(np.diff(Zs) < 0)), bool(np.all(np.diff(Zl) > 0)), bool(np.all(np.diff(xl) > 0)),
                 int(np.sum(np.sign(dd[1:]) != np.sign(dd[:-1]))), dd[0], dd[-1]))
        sys.stdout.flush()
