"""Referee, ADS2.md, numerics part (c): the 15 Oct engine (via probe_spectrum.case, engine unchanged) on AdS
cavities beyond r*, looking for a counterexample to Theorems A and B; and my own zero-mode radius against the
thermodynamic transition radius.

C0  zero-mode radius (zero of f b + q c at mu = 0, my collocation) vs zero of dT_loc/dr_h (analytic derivative)
C1  engine spectra: lowest eigenvalues, count with Re mu <= 0, complex ones among them
"""
import os
import sys
import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..'))
from ads2_lib import Geo


def den0(R, s, rh):
    g = Geo(s, rh, R, 90)
    b, c, _ = g.solve(0.0)
    return (g.fR * b[-1] + g.q * c[-1]) / np.hypot(b[-1], c[-1])


def dT(R, s, rh):
    """d/dr_h of ln T_loc at fixed R, T_loc = f'(r_h)/(4 pi sqrt(f(R))), analytic."""
    M1 = 1 + 3 * s * rh ** 2                      # dM/dr_h
    fp = (1 + 3 * s * rh ** 2) / rh               # f'(r_h)
    dfp = (3 * s * rh ** 2 - 1) / rh ** 2
    fR = 1 + s * R ** 2 - rh * (1 + s * rh ** 2) / R
    return dfp / fp + M1 / (2 * R * fR)


def first_zero(fun, a, b, args, n=300):
    xs = np.linspace(a, b, n)
    v = [fun(x, *args) for x in xs]
    for i in range(n - 1):
        if np.sign(v[i]) != np.sign(v[i + 1]):
            return brentq(fun, xs[i], xs[i + 1], args=args, xtol=1e-13)
    return None


print('== C0 zero-mode radius vs thermodynamic transition radius (s = 1)')
RZ = {}
for rh in (0.1, 0.2, 0.3, 0.4, 0.45, 0.5, 0.55, 0.57, 0.6, 1.0, 2.0):
    rs = 1.5 * rh * (1 + rh ** 2)
    hi = 60 if rh >= 0.5 else 3
    Rz = first_zero(den0, rs * 1.0005, rs * hi, (1, rh))
    Rt = first_zero(dT, rs * 0.7, rs * hi, (1, rh))
    RZ[rh] = Rz
    print('   rh=%.2f r*=%.6f zero-mode radius %s  thermodynamic radius %s  rel. diff %s' % (
        rh, rs, Rz, Rt, ('%.1e' % (abs(Rz - Rt) / Rt)) if (Rz and Rt) else '-'))
for (s, rh) in ((0.05, 1.0), (4, 0.2), (4, 0.25)):
    rs = 1.5 * rh * (1 + s * rh ** 2)
    Rz = first_zero(den0, rs * 1.0005, rs * 6, (s, rh))
    Rt = first_zero(dT, rs * 0.7, rs * 6, (s, rh))
    print('   s=%g rh=%.2f r*=%.6f zero-mode radius %s  thermodynamic radius %s' % (s, rh, rs, Rz, Rt))
sys.stdout.flush()

if 'C0only' in sys.argv:
    sys.exit(0)
import probe_spectrum as ps

print('== C1 engine')
Rz45 = RZ[0.45]
cases = [(0.6, R) for R in (1.3, 1.6, 2.4, 4.0, 8.0)] + [(1.0, R) for R in (3.1, 4.0, 6.0, 12.0)] + \
        [(0.45, Rz45 * 0.97), (0.45, Rz45 * 0.995), (0.45, Rz45 * 1.005), (0.45, Rz45 * 1.03), (0.45, 2.0)] + \
        [(0.3, 0.495), (0.3, 0.6), (0.57, 1.5), (0.57, 4.0)]
alphas = (-0.55, -1.0, -1.5, -1.95)
nbad = 0
for (rh, R) in cases:
    rs = 1.5 * rh * (1 + rh ** 2)
    Rz = RZ.get(rh)
    expect = 0 if (Rz is None or R < Rz) else 1
    for al in alphas:
        out = []
        for N in (40, 52):
            modes = [m for m in ps.case(4, 1, rh, R, al, N=N) if abs(m['mu']) < 300]
            w = np.array([m['mu'] for m in modes])
            out.append(w)
        w = out[1]
        left = w[w.real <= 0]
        ncl = int(np.sum(np.abs(left.imag) > 1e-7))
        low = sorted(w, key=lambda z: z.real)[:3]
        low40 = sorted(out[0], key=lambda z: z.real)[:1]
        flag = '' if (len(left) == expect and ncl == 0) else '   <-- UNEXPECTED'
        nbad += bool(flag)
        print('   rh=%.2f R=%7.4f R/r*=%.3f alpha=%+.2f: Re mu <= 0: %d (expected %d), complex among them %d; lowest (N=52) %s ; lowest at N=40 %s%s'
              % (rh, R, R / rs, al, len(left), expect, ncl, np.round(low, 5), np.round(low40, 5), flag))
        sys.stdout.flush()
print('   unexpected: %d of %d runs' % (nbad, len(cases) * len(alphas)))
