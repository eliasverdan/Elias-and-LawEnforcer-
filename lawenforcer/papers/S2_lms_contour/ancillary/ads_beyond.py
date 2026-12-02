"""AdS cavities with the wall beyond r* = 3m/2: accurate integration through r* and the sign structure of W.

The 2x2 system has an apparent singularity at r*.  Integrate on the real axis to r* - d, around r* on a semicircle
in the complex r-plane, then on the real axis to R.  Upper and lower semicircles must agree (no logarithm)."""
import sys
import numpy as np
from scipy.integrate import solve_ivp

def setup(s, rh):
    m = rh * (1 + s * rh ** 2)
    f = lambda x: 1 + s * x ** 2 - m / x
    return m, f

def rhs_factory(mu, s, m):
    def F(x, y):
        fx = 1 + s * x ** 2 - m / x; u = 1 + 3 * s * x ** 2; D = u - 3 * fx
        return np.array([-((fx + u) * y[0] + D * y[1]) / (fx * x), ((mu * x ** 2 - 2 * fx) * y[0] - 2 * (D + 1) * y[1]) / (x * D)])
    return F

def solve_bc(mu, s, rh, R, e0=1e-5, side=+1, dfrac=0.08):
    """(b, c) at R for the regular solution; complex arithmetic throughout."""
    m, f = setup(s, rh)
    F = rhs_factory(mu, s, m)
    ph = 1 + 3 * s * rh ** 2
    c1 = (mu * rh ** 2 + 2 * ph + 2) / (rh * ph); b1 = (-4 / rh - c1) / 2
    x0 = rh * e0
    y = np.array([1.0 + b1 * x0, -1.0 + c1 * x0], dtype=complex)
    rs = 1.5 * m
    kw = dict(rtol=1e-11, atol=1e-14, method='DOP853')
    if R < rs:
        return solve_ivp(F, (rh + x0, R), y, **kw).y[:, -1]
    d = dfrac * min(rs - rh, R - rs, rs)
    if R - rs < 1e-9: raise ValueError
    y = solve_ivp(F, (rh + x0, rs - d), y, **kw).y[:, -1]
    # semicircle r = rs - d e^{-i side t}, t in [0, pi]
    G = lambda t, y: F(rs - d * np.exp(-1j * side * t), y) * (1j * side * d * np.exp(-1j * side * t))
    y = solve_ivp(G, (0, np.pi), y, **kw).y[:, -1]
    return solve_ivp(F, (rs + d, R), y, **kw).y[:, -1]

def W_of(mu, s, rh, R, **k):
    m, f = setup(s, rh)
    b, c = solve_bc(mu, s, rh, R, **k)
    fR = f(R); p = R * (2 * s * R + m / R ** 2)
    W = R * (b + 3 * c) / (fR * b + (p / 2 + 2 * fR) * c)
    return W, b, c

def stable(s, rh, R):
    Tw = lambda x: (2 * s * x + (x * (1 + s * x ** 2)) / x ** 2) / np.sqrt(1 + s * R ** 2 - x * (1 + s * x ** 2) / R)
    return Tw(rh * 1.0001) > Tw(rh * 0.9999)

if __name__ == '__main__':
    geoms = [(1, 0.3, 0.55), (1, 0.3, 1.0), (1, 0.55, 1.1), (1, 0.55, 2.2), (1, 0.6, 1.3), (1, 0.6, 2.4), (1, 0.6, 6.0),
             (1, 1.0, 3.2), (1, 1.0, 4.0), (1, 1.0, 10.0), (1, 2.0, 16.0), (1, 2.0, 40.0), (0, 1.0, 1.6), (0, 1.0, 3.0)]
    # single-valuedness
    worst = 0
    for (s, rh, R) in geoms[:8]:
        for mu in (-2.0, complex(-1, 1.5), complex(2, 0.5)):
            Wp = W_of(mu, s, rh, R, side=+1)[0]; Wm = W_of(mu, s, rh, R, side=-1)[0]
            worst = max(worst, abs(Wp - Wm) / abs(Wp))
    print('upper vs lower semicircle, worst rel. diff: %.1e' % worst)
    res = np.concatenate([[0.0], np.logspace(-3, 2.5, 22)]); ims = np.logspace(-4, 2.5, 22)
    neg = -np.concatenate([[0.0], np.logspace(-4, 3.5, 160)])
    for (s, rh, R) in geoms:
        rs = 1.5 * rh * (1 + s * rh ** 2)
        Wn = np.array([W_of(x, s, rh, R)[0].real for x in neg])
        W0 = Wn[0]
        q2 = np.array([[W_of(complex(-re, im), s, rh, R)[0] for im in ims] for re in res])
        q1 = np.array([[W_of(complex(re, im), s, rh, R)[0] for im in ims] for re in res[1:]])
        print('%-4s rh=%.2f R=%5.2f r*=%5.2f C%s0 | neg axis: W in [%.4g, %.4g], W(0)=%.4g, monotone %s | Q2: min ReW %.4g, min(ReW-W0)/W0 %.1e, frac ImW<0 %.2f | Q1: frac ImW<0 %.2f'
              % ('flat' if s == 0 else 'AdS', rh, R, rs, '>' if stable(s, rh, R) else '<', Wn.min(), Wn.max(), W0,
                 'decr-in-mu' if np.all(np.diff(Wn[::-1]) < 0) else ('incr-in-mu' if np.all(np.diff(Wn[::-1]) > 0) else 'NO'),
                 q2.real.min(), ((q2.real - W0) / abs(W0)).min(), np.mean(q2.imag < 0), np.mean(q1.imag < 0)))
        sys.stdout.flush()
