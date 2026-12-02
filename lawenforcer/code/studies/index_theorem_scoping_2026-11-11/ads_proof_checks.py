"""Checks for the AdS extension beyond r* = 3m/2 (n = 4, static spherical, s >= 0).

Lemma Xi.  For Im mu != 0 and any R != r*:
    Xi(R) := -Re(k c conj b) - k |b|^2/3 + (Re mu - 2 s) Im(k c conj b)/Im mu  =  K3(R) > 0,
    K3 = int_{r_h}^{R} [ r^2 |c + b/3|^2 + (2/9) r^2 |b|^2 ] dr,     k = r^3 f/Delta.
  The integrand is regular at r*; Xi itself has no pole there.

X1  the identity Xi = K3 on both sides of r* (integral continued around r* with the reflected solution)
X2  consequence beyond r*, Re mu <= 0 < Im mu:  either Im m > 0, or Re m > -1/3   (so no root of -W = x_lam)
X3  real mu < 0 beyond r*:  Z = (m + 1/3)/(mu - 2 s) is strictly decreasing between poles; at most one pole
X4  zero-mode radius (pole of W at mu = 0) against the thermodynamic transition radius
X5  engine: number of eigenvalues with Re mu <= 0 on both sides of the zero-mode radius, and for large black holes
"""
import os
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ads_beyond as ab

NP = NF = 0


def report(name, ok, detail=''):
    global NP, NF
    NP += ok
    NF += (not ok)
    print('[%s] %s %s' % ('PASS' if ok else 'FAIL', name, detail))
    sys.stdout.flush()


def xi_and_k3(mu, s, rh, R, e0=1e-7, dfrac=0.08):
    """Integrate the solution at mu, the solution at conj(mu) and the running integral K3 along the contour."""
    m_, f = ab.setup(s, rh)
    F1 = ab.rhs_factory(mu, s, m_)
    F2 = ab.rhs_factory(np.conj(mu), s, m_)

    def F(x, y):
        d1 = F1(x, y[0:2])
        d2 = F2(x, y[2:4])
        dI = x ** 2 * (y[1] + y[0] / 3) * (y[3] + y[2] / 3) + (2.0 / 9.0) * x ** 2 * y[0] * y[2]
        return np.array([d1[0], d1[1], d2[0], d2[1], dI])

    ph = 1 + 3 * s * rh ** 2
    x0 = rh * e0
    y0 = []
    for w in (mu, np.conj(mu)):
        c1 = (w * rh ** 2 + 2 * ph + 2) / (rh * ph)
        b1 = (-4 / rh - c1) / 2
        y0 += [1.0 + b1 * x0, -1.0 + c1 * x0]
    # the integral over [r_h, r_h + x0]: integrand at the bolt is r_h^2 (4/9 + 2/9) for b = 1, c = -1
    y = np.array(y0 + [2.0 * rh ** 2 * x0 / 3.0], dtype=complex)
    rs = 1.5 * m_
    kw = dict(rtol=1e-11, atol=1e-14, method='DOP853')
    if R < rs:
        y = solve_ivp(F, (rh + x0, R), y, **kw).y[:, -1]
    else:
        d = dfrac * min(rs - rh, R - rs, rs)
        y = solve_ivp(F, (rh + x0, rs - d), y, **kw).y[:, -1]
        G = lambda t, y: F(rs - d * np.exp(-1j * t), y) * (1j * d * np.exp(-1j * t))
        y = solve_ivp(G, (0, np.pi), y, **kw).y[:, -1]
        y = solve_ivp(F, (rs + d, R), y, **kw).y[:, -1]
    b, c, bt, ct, K3 = y
    fR = f(R)
    D = 3 * m_ / R - 2
    k = R ** 3 * fR / D
    kcb = k * c * np.conj(b)
    Xi = -kcb.real - k * abs(b) ** 2 / 3 + (mu.real - 2 * s) * kcb.imag / mu.imag
    refl = abs(bt - np.conj(b)) / abs(b)
    return Xi, K3, refl, b, c


inside = [(0, 1.0, 1.3), (1, 1.0, 2.5), (1, 0.3, 0.45)]
beyond = [(1, 0.3, 0.55), (1, 0.3, 1.0), (1, 0.6, 1.3), (1, 0.6, 2.4), (1, 0.6, 6.0), (1, 1.0, 3.2), (1, 1.0, 4.0),
          (1, 1.0, 10.0), (1, 2.0, 16.0), (1, 2.0, 40.0), (0, 1.0, 1.6), (0, 1.0, 3.0)]

# X1
worst = 0
worst_refl = 0
kmin = np.inf
for (s, rh, R) in inside + beyond:
    for mu in (complex(-1, 2), complex(0, 0.5), complex(-5, 0.2), complex(-0.1, 7), complex(1.5, 1.0)):
        Xi, K3, refl, b, c = xi_and_k3(mu, s, rh, R)
        worst = max(worst, abs(Xi - K3) / abs(K3))
        worst_refl = max(worst_refl, refl)
        worst = max(worst, abs(K3.imag) / abs(K3))
        kmin = min(kmin, K3.real / abs(b) ** 2)
report('X1 Xi = K3 > 0 on both sides of r*', worst < 1e-7 and kmin > 0,
       'worst rel. diff %.1e; reflection check %.1e; min K3/|b|^2 = %.3g; %d cases' % (worst, worst_refl, kmin, 5 * len(inside + beyond)))

if 'X1only' in sys.argv:
    sys.exit(0)
SKIP = 'X45' in sys.argv

if not SKIP:
    # X2
    res = np.concatenate([[0.0], np.logspace(-3, 2.5, 18)])
    ims = np.logspace(-4, 2.5, 18)
    bad = tot = 0
    nIm = nRe = 0
    for (s, rh, R) in beyond:
        for re in res:
            for im in ims:
                b, c = ab.solve_bc(complex(-re, im), s, rh, R)
                m = c / b
                tot += 1
                A = m.imag > 0
                B = m.real > -1 / 3
                nIm += A
                nRe += (B and not A)
                bad += not (A or B)
    report('X2 beyond r*: Im m > 0 or Re m > -1/3 on the closed second quadrant', bad == 0,
           '%d points, %d geometries (stable and unstable): Im m > 0 at %d, else Re m > -1/3 at %d, neither at %d' % (tot, len(beyond), nIm, nRe, bad))

    # X3
    mus = -np.concatenate([np.logspace(3.3, -4, 500), [0.0]])
    okmono = True
    maxpoles = 0
    summary = []
    for (s, rh, R) in beyond:
        m_, f = ab.setup(s, rh)
        fR = f(R)
        p = R * (2 * s * R + m_ / R ** 2)
        q = p / 2 + 2 * fR
        mp = -fR / q
        mm = np.array([(lambda bc: (bc[1] / bc[0]).real)(ab.solve_bc(x, s, rh, R)) for x in mus])
        bb = np.array([ab.solve_bc(x, s, rh, R)[0].real for x in mus])
        poles = int(np.sum(np.diff(np.sign(bb)) != 0))
        maxpoles = max(maxpoles, poles)
        den = mus - 2 * s
        with np.errstate(divide='ignore', invalid='ignore'):
            Z = (mm + 1 / 3) / den
        dZ = np.diff(Z)
        jump = np.diff(np.sign(bb)) != 0
        fin = np.isfinite(dZ) & ~jump
        mono = np.all(dZ[fin] < 0)
        okmono &= bool(mono)
        inwin = int(np.sum((mm > mp) & (mm < -1 / 3)))
        summary.append('%s rh=%.1f R=%.2f: poles %d, monotone %s, m(0)=%.3g (m_p=%.3f), grid points with W<0: %d' % (
            'AdS' if s else 'flat', rh, R, poles, mono, mm[-1], mp, inwin))
    report('X3 Z decreasing between poles and at most one pole on mu < 0', okmono and maxpoles <= 1, 'max poles %d' % maxpoles)
    for line in summary:
        print('      ' + line)


# X4
def den0(R, s, rh):
    """f + q m at mu = 0: its zero beyond r* is the pole of W(0; R), the zero-mode radius."""
    m_, f = ab.setup(s, rh)
    b, c = ab.solve_bc(0.0, s, rh, R)
    fR = f(R)
    p = R * (2 * s * R + m_ / R ** 2)
    # f b + q c, not divided by b: a sign change of f + q m through a zero of b is not a pole of W
    return (fR * b + (p / 2 + 2 * fR) * c).real / np.hypot(abs(b), abs(c))


def dT(R, s, rh):
    Tw = lambda x: (2 * s * x + (x * (1 + s * x ** 2)) / x ** 2) / np.sqrt(1 + s * R ** 2 - x * (1 + s * x ** 2) / R)
    return Tw(rh * 1.00001) - Tw(rh * 0.99999)


def first_zero(fun, a, b, args, n=400):
    xs = np.linspace(a, b, n)
    v = [fun(x, *args) for x in xs]
    for i in range(n - 1):
        if np.sign(v[i]) != np.sign(v[i + 1]):
            return brentq(fun, xs[i], xs[i + 1], args=args, xtol=1e-12)
    return None


rows = []
ok4 = True
for rh in (0.2, 0.3, 0.4, 0.5):
    rs = 1.5 * rh * (1 + rh ** 2)
    Rt = first_zero(dT, rs * 0.8, rs * 1.5, (1, rh))
    Rz = first_zero(den0, rs * 1.0005, rs * 1.5, (1, rh))
    rows.append('rh=%.1f r*=%.5f zero-mode radius %s thermodynamic radius %s' % (rh, rs, Rz, Rt))
    ok4 &= (Rz is not None and Rt is not None and abs(Rz - Rt) < 1e-5 * Rt)
for rh in (0.6, 1.0, 2.0):          # large black holes: neither should exist
    rs = 1.5 * rh * (1 + rh ** 2)
    Rt = first_zero(dT, rs * 0.5, rs * 30, (1, rh), n=300)
    Rz = first_zero(den0, rs * 1.0005, rs * 30, (1, rh), n=300)
    rows.append('rh=%.1f r*=%.5f zero-mode radius %s thermodynamic radius %s' % (rh, rs, Rz, Rt))
    ok4 &= (Rz is None and Rt is None)
report('X4 pole of W(0; R) = thermodynamic transition radius; none for large black holes', ok4, '')
for line in rows:
    print('      ' + line)

if 'X4only' in sys.argv:
    sys.exit(0)
# X5
sys.path.insert(0, os.path.join(HERE))
import probe_spectrum as ps
ok5 = True
lines = []
cases = [(1, 0.3, 0.47, 0), (1, 0.3, 0.495, 0), (1, 0.3, 0.52, 1), (1, 0.3, 0.8, 1), (1, 0.3, 2.0, 1),
         (1, 0.6, 1.5, 0), (1, 0.6, 3.0, 0), (1, 1.0, 3.5, 0), (1, 1.0, 6.0, 0), (1, 2.0, 16.0, 0)]
for (s, rh, R, expect) in cases:
    for al in (-0.6, -1.0, -1.5, -1.9):
        modes = [m for m in ps.case(4, s, rh, R, al, N=44) if abs(m['mu']) < 300]
        nneg = sum(1 for m in modes if m['mu'].real <= 0)
        ncplx_left = sum(1 for m in modes if m['mu'].real <= 0 and abs(m['mu'].imag) > 1e-7)
        ok5 &= (nneg == expect and ncplx_left == 0)
        lines.append('rh=%.1f R=%.3f alpha=%+.1f: Re mu <= 0 count %d (expected %d), complex among them %d, lowest %.4g' % (
            rh, R, al, nneg, expect, ncplx_left, modes[0]['mu'].real))
report('X5 engine counts beyond r*', ok5, '%d runs' % len(lines))
for line in lines[::4]:
    print('      ' + line)
print('%d passed, %d failed' % (NP, NF))
