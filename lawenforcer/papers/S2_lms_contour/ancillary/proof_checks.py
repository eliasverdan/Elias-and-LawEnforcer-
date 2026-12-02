"""Checks of the proof of the cavity converse for walls inside r* = 3m/2 (n = 4, static spherical, Lambda <= 0).

Regular TT solutions obey the 2x2 system (u = 1 + 3 s r^2, Delta = u - 3 f = 3m/r - 2):
    b' = -[(f+u) b + Delta c]/(f r),      c' = [(mu r^2 - 2 f) b - 2 (Delta+1) c]/(r Delta),      a = -b - 2c.
P1  the system reproduces Theta = a/c of the independent third-order integration (secular.py)
P2  Green identity:  k (b1 c2 - c1 b2)|_R = (mu2 - mu1) int rho b1 b2,  k = r^4 f/(3m-2r), rho = r^6 f/(3m-2r)^2
P3  for real mu <= 0 and r < r*:  m = c/b stays in (-inf, -1/3)   [so 0 < W < inf]
P4  Im W < 0 on the upper half-plane (both quadrants);  Re W >= W(0) > 0 on Re mu <= 0
"""
import sys
import numpy as np
from scipy.integrate import solve_ivp, quad
import secular as sc

NPASS = NFAIL = 0
def report(name, ok, detail=''):
    global NPASS, NFAIL
    NPASS += ok; NFAIL += (not ok)
    print('[%s] %s %s' % ('PASS' if ok else 'FAIL', name, detail)); sys.stdout.flush()

def solve(mu, s, rh, R, dense=False, e0=1e-5):
    m = rh * (1 + s * rh ** 2)
    f = lambda x: 1 + s * x ** 2 - m / x
    cplx = isinstance(mu, complex)
    def rhs(x, y):
        fx = f(x); u = 1 + 3 * s * x ** 2; D = u - 3 * fx
        return [-((fx + u) * y[0] + D * y[1]) / (fx * x), ((mu * x ** 2 - 2 * fx) * y[0] - 2 * (D + 1) * y[1]) / (x * D)]
    # regular start: b = 1 + b1 x, c = -1 + c1 x  (x = r - r_h), from the two equations at first order
    ph = 1 + 3 * s * rh ** 2
    c1 = (mu * rh ** 2 + 2 * ph + 2) / (rh * ph)
    b1 = (-4 / rh - c1) / 2
    x0 = rh * e0
    r0 = rh + x0
    y0 = np.array([1.0 + b1 * x0, -1.0 + c1 * x0], dtype=complex if cplx else float)
    return solve_ivp(rhs, (r0, R), y0, rtol=1e-10, atol=1e-13, method='DOP853', dense_output=dense), m, f

def Wfun(mu, s, rh, R):
    sol, m, f = solve(mu, s, rh, R)
    b, c = sol.y[0, -1], sol.y[1, -1]
    fR = f(R); p = R * (2 * s * R + m / R ** 2)
    return R * (b + 3 * c) / (fR * b + (p / 2 + 2 * fR) * c), b, c

geoms = [(0, 1.0, 1.1), (0, 1.0, 1.3), (0, 1.0, 1.45), (0, 1.0, 1.49),
         (1, 0.3, 0.36), (1, 0.3, 0.48), (1, 1.0, 1.5), (1, 1.0, 2.9), (1, 3.0, 6.0), (1, 3.0, 30.0)]
for (s, rh, R) in geoms:
    assert R < 1.5 * rh * (1 + s * rh ** 2)

# P1
worst = 0
for (s, rh, R) in geoms[:7]:
    for mu in (-3.0, -0.2, 2.5, complex(-1, 2), complex(3, 0.7)):
        _, b, c = Wfun(mu, s, rh, R)
        th = (-b - 2 * c) / c
        th0 = sc.theta_TT(mu, s, rh, R, e0=1e-6)[0]
        worst = max(worst, abs(th - th0) / abs(th0))
report('P1 2x2 system = third-order integration', worst < 1e-3, 'worst rel. diff %.1e' % worst)

# P2
worst = 0
for (s, rh, R) in geoms[:7]:
    for (m1, m2) in ((complex(-1, 2), complex(-1, -2)), (complex(2, 1), complex(2, -1)), (-0.5, -3.0), (complex(-4, .3), 1.5)):
        s1, m, f = solve(m1, s, rh, R, dense=True); s2, _, _ = solve(m2, s, rh, R, dense=True)
        k = R ** 4 * f(R) / (3 * m - 2 * R)
        lhs = k * (s1.y[0, -1] * s2.y[1, -1] - s1.y[1, -1] * s2.y[0, -1])
        g = lambda x: x ** 6 * f(x) / (3 * m - 2 * x) ** 2 * s1.sol(x)[0] * s2.sol(x)[0]
        re = quad(lambda x: np.real(g(x)), rh * (1 + 1e-5), R, limit=400)[0]
        im = quad(lambda x: np.imag(g(x)), rh * (1 + 1e-5), R, limit=400)[0]
        rhs = (m2 - m1) * (re + 1j * im)
        worst = max(worst, abs(lhs - rhs) / max(abs(lhs), abs(rhs)))
report('P2 Green identity with positive weight', worst < 1e-4, 'worst rel. diff %.1e' % worst)

# P3
mmax = -np.inf; wmin = np.inf; bad = 0
for (s, rh, R) in geoms:
    for mu in -np.concatenate([[0.0], np.logspace(-3, 3.5, 60)]):
        sol, m, f = solve(mu, s, rh, R, dense=True)
        rr = np.linspace(rh * (1 + 2e-5), R, 400)
        y = sol.sol(rr)
        mm = y[1] / y[0]
        if np.any(y[0] <= 0) or np.any(mm >= -1 / 3):
            bad += 1
        mmax = max(mmax, mm.max())
        wmin = min(wmin, Wfun(mu, s, rh, R)[0])
report('P3 b > 0 and m < -1/3 for mu <= 0, r < r*', bad == 0, 'max m = %.4f (bound -0.3333), min W = %.4g, %d geometries x 61 mu' % (mmax, wmin, len(geoms)))

# P4
res = np.concatenate([[0.0], np.logspace(-3, 2.5, 24)]); ims = np.logspace(-5, 2.5, 26)
badim = badre = tot = 0; worstgap = np.inf
for (s, rh, R) in geoms:
    W0 = Wfun(0.0, s, rh, R)[0]
    for re in res:
        for im in ims:
            for sg in (-1, 1):
                if sg == 1 and re == 0: continue
                W = Wfun(complex(sg * re, im), s, rh, R)[0]
                tot += 1
                badim += not (W.imag < 0)
                if sg == -1:
                    gap = (W.real - W0) / W0
                    worstgap = min(worstgap, gap)
                    badre += not (gap > -1e-7)
report('P4a Im W < 0 on the upper half-plane', badim == 0, '%d of %d points violate' % (badim, tot))
report('P4b Re W >= W(0) on Re mu <= 0', badre == 0, 'min (Re W - W(0))/W(0) = %.2e' % worstgap)
print('%d passed, %d failed' % (NPASS, NFAIL))
