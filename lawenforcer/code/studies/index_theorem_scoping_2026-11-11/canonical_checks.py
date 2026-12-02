"""Checks for the canonical (lapse-imaginary) contour, static spherical sector, n = 4, Lambda <= 0.

K1  lapse-linearity: the lapse-lapse block of the engine Hessian vanishes on smooth lapse perturbations
K2  the York tangent h (mass variation at fixed wall data and fixed period, smooth at the bolt, with an ARBITRARY
    smooth lapse profile and an ARBITRARY radial diffeomorphism) satisfies the linearised Hamiltonian constraint:
    Hess(h, (a', 0, 0)) = 0 for every lapse perturbation a' vanishing at bolt and wall
K3  Hess(h, h) = 32 pi I''_York / P  (engine units; P the coordinate period), independent of the lapse profile and
    of the diffeomorphism:  the action on the constraint surface is York's reduced action
K4  finite-dimensional statement behind "every admissible contour gives the same Gaussian integral":
    random complex symmetric Q, random maximal positive planes of Re Q, the integral computed plane by plane
Uses the 15 Oct engine unchanged.
"""
import os
import sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'lms_positive_lambda_2026-10-15'))
import lms_lambda_positive_checks as eng  # noqa: E402

NP = NF = 0


def report(name, ok, detail=''):
    global NP, NF
    NP += ok
    NF += (not ok)
    print('[%s] %s %s' % ('PASS' if ok else 'FAIL', name, detail))
    sys.stdout.flush()


def setup(s, rh, R, N=48):
    n = 4
    sec = eng.sector(n, 'sph')
    m = rh * (1 + s * rh ** 2)
    fnum, Lam = eng.background(n, s, m)
    dom = eng.Domain(rh, R, N, kind='r')
    M = sec.build(dom, -1.0, Lam, fnum, horizon=0, wall=1)
    rn = dom.u1 + (dom.x + 1) * (dom.u2 - dom.u1) / 2          # nodes, from R down to r_h
    return M['hess'], rn, fnum, m


def york_tangent(s, rh, R, rn, fnum, p=1, qd=1):
    """Tangent at the saddle of the family of smooth metrics on the Hamiltonian constraint surface, labelled by the
    horizon radius (unit variation), with wall radius, wall proper period and coordinate period fixed.
       a = eps(r) - dm/(r f) + xi f'/f,   b = dm/(r f) + 2 xi' - xi f'/f,   c = 2 xi/r
    eps: twice the variation of log(lapse/sqrt f): fixed at the bolt by smoothness, at the wall by the wall data,
    arbitrary in between (profile exponent p).  xi: radial diffeomorphism, 1 at the bolt (the horizon moves),
    0 at the wall, arbitrary in between (exponent qd)."""
    f, f1, f2 = fnum
    dm = 1 + 3 * s * rh ** 2
    eps_h = -2 * (3 * s * rh ** 2 - 1) / (rh * (1 + 3 * s * rh ** 2))
    eps_R = dm / (R * f(R))
    t = (rn - rh) / (R - rh)
    eps = eps_h + (eps_R - eps_h) * t ** p
    xi = (1 - t) ** qd
    xip = -qd * (1 - t) ** (qd - 1) / (R - rh)
    a = np.empty_like(rn)
    b = np.empty_like(rn)
    for i, x in enumerate(rn):
        if abs(x - rh) < 1e-13:
            lim = xip[i] + f2(rh) / f1(rh) + dm / (rh ** 2 * f1(rh))      # limit of (xi f' - dm/r)/f at the bolt
            a[i] = eps[i] + lim
            b[i] = 2 * xip[i] - lim
        else:
            core = (xi[i] * f1(x) - dm / x) / f(x)
            a[i] = eps[i] + core
            b[i] = 2 * xip[i] - core
    c = 2 * xi / rn
    return np.concatenate([a, b, c])


def lapse_only(rn, rh, R, kind):
    t = (rn - rh) / (R - rh)
    shapes = [t * (1 - t), t ** 2 * (1 - t), t * (1 - t) ** 3, np.sin(np.pi * t) ** 2, t * (1 - t) * np.cos(3 * t)]
    a = shapes[kind]
    return np.concatenate([a, 0 * a, 0 * a])


geoms = [(0, 1.0, 1.2), (0, 1.0, 1.45), (0, 1.0, 2.0), (0, 1.0, 3.0), (1, 0.3, 0.45), (1, 0.3, 0.8), (1, 0.6, 1.5),
         (1, 1.0, 2.0), (1, 1.0, 4.0), (1, 2.0, 5.0)]

w_k1 = w_k2 = 0.0
rows = []
ratios = []
spread = 0.0
for (s, rh, R) in geoms:
    H, rn, fnum, m = setup(s, rh, R)
    f, f1, f2 = fnum
    P = 4 * np.pi / f1(rh)
    hs = {(p, q): york_tangent(s, rh, R, rn, fnum, p, q) for p in (1, 2, 3) for q in (1, 2, 3)}
    h0 = hs[(1, 1)]
    scale = abs(h0 @ H @ h0) + 1e-300
    lap = [lapse_only(rn, rh, R, k) for k in range(5)]
    # K1
    for u in lap:
        for v in lap:
            w_k1 = max(w_k1, abs(u @ H @ v) / (np.sqrt(abs(u @ u) * abs(v @ v)) * np.abs(H).max()))
    # K2
    for h in hs.values():
        for u in lap:
            w_k2 = max(w_k2, abs(h @ H @ u) / (np.linalg.norm(h) * np.linalg.norm(u) * np.abs(H).max()))
    # K3
    vals = np.array([h @ H @ h for h in hs.values()])
    d2 = eng.d2I(4, s, 'b', rh, R)
    pred = 32 * np.pi * d2 / P
    spread = max(spread, (vals.max() - vals.min()) / abs(vals.mean()))
    ratios.append(vals.mean() / pred)
    rows.append('%s rh=%.1f R=%.2f: Hess(h,h) = %.8g (9 profiles, spread %.1e); 32 pi I\'\'/P = %.8g; ratio %.8f; I\'\' %s 0' % (
        'flat' if s == 0 else 'AdS', rh, R, vals.mean(), (vals.max() - vals.min()) / abs(vals.mean()), pred,
        vals.mean() / pred, '>' if d2 > 0 else '<'))
ratios = np.array(ratios)
report('K1 lapse-lapse block of the Hessian vanishes', w_k1 < 1e-9, 'largest relative entry %.1e (25 pairs x %d geometries)' % (w_k1, len(geoms)))
report('K2 York tangent satisfies the Hamiltonian constraint', w_k2 < 1e-7, 'largest relative pairing %.1e (9 tangents x 5 lapses x %d)' % (w_k2, len(geoms)))
report('K3 Hess(h,h) = 32 pi I\'\'_York/P, any lapse profile, any diffeomorphism', spread < 1e-6 and np.max(np.abs(ratios - 1)) < 1e-6,
       'profile spread %.1e; ratio in [%.8f, %.8f]' % (spread, ratios.min(), ratios.max()))
for line in rows:
    print('      ' + line)

# K5: the constraint surface modulo gauge is one-dimensional, and the lapse is arbitrary on it
#   linearised Hamiltonian constraint:  (r f b)' = c + r^2 f c'' + (3 r f + r^2 f'/2) c'
from scipy.integrate import quad
rng5 = np.random.default_rng(11)
w5 = 0.0
w5c = 0.0
n5 = 0
for (s_, rh, R) in geoms:
    H, rn, fnum, m = setup(s_, rh, R)
    f, f1, f2 = fnum
    P = 4 * np.pi / f1(rh)
    pred1 = 32 * np.pi * eng.d2I(4, s_, 'b', rh, R) / P
    lap = [lapse_only(rn, rh, R, k) for k in range(5)]
    for trial in range(4):
        gam = rng5.normal()
        co = rng5.normal(size=3)
        qd = 1 + trial % 3
        L_ = R - rh
        def cfun(x, d=0):
            t = (x - rh) / L_
            base = [(1 - t) ** qd, -qd * (1 - t) ** (qd - 1) / L_, qd * (qd - 1) * (1 - t) ** max(qd - 2, 0) / L_ ** 2 if qd > 1 else 0.0][d]
            bump = [t * (1 - t), (1 - 2 * t) / L_, -2 / L_ ** 2][d]
            poly = [co[0] + co[1] * t + co[2] * t ** 2, (co[1] + 2 * co[2] * t) / L_, 2 * co[2] / L_ ** 2]
            if d == 0:
                extra = bump * poly[0]
            elif d == 1:
                extra = [(1 - 2 * t) / L_][0] * poly[0] + t * (1 - t) * poly[1]
            else:
                extra = -2 / L_ ** 2 * poly[0] + 2 * (1 - 2 * t) / L_ * poly[1] + t * (1 - t) * poly[2]
            return gam * base + extra
        S = lambda x: cfun(x) + x ** 2 * f(x) * cfun(x, 2) + (3 * x * f(x) + x ** 2 * f1(x) / 2) * cfun(x, 1)
        b = np.array([S(rh) / (rh * f1(rh)) if abs(x - rh) < 1e-13 else quad(S, rh, x, epsabs=1e-13, epsrel=1e-13)[0] / (x * f(x)) for x in rn])
        c = np.array([cfun(x) for x in rn])
        t = (rn - rh) / L_
        a = b[-1] * (1 - t) ** (1 + trial % 2) + t * (1 - t) * rng5.normal(size=1)[0] * (1 + rng5.normal() * t)
        h = np.concatenate([a, b, c])
        val = h @ H @ h
        pred = pred1 * (gam * rh / 2) ** 2
        w5 = max(w5, abs(val - pred) / max(abs(pred1), 1e-12))
        for u in lap:
            w5c = max(w5c, abs(h @ H @ u) / (np.linalg.norm(h) * np.linalg.norm(u) * np.abs(H).max()))
        n5 += 1
report('K5 on the constraint surface the Hessian is I''_York times (variation of the horizon radius)^2, for any c and any lapse',
       w5 < 1e-6 and w5c < 1e-7, '%d random (c, lapse); largest error %.1e of 32 pi I''/P; constraint residual %.1e' % (n5, w5, w5c))

# K4
rng = np.random.default_rng(7)
worst = 0.0
flips = 0
trials = 0
for n in (2, 3, 5, 8):
    for _ in range(40):
        A = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
        Q = (A + A.T) / 2
        # real form of Re Q on R^{2n}: z = x + i y
        Qr, Qi = Q.real, Q.imag
        S = np.block([[Qr, -Qi], [-Qi, -Qr]])
        w, V = np.linalg.eigh(S)
        pos = V[:, w > 0]
        assert pos.shape[1] == n
        vals = []
        for _ in range(6):
            # a random maximal positive plane: graph of a contraction from the positive to the negative eigenspace
            neg = V[:, w < 0]
            C = rng.normal(size=(n, n))
            C *= 0.9 * rng.random() / np.linalg.norm(C, 2)
            dp = np.sqrt(w[w > 0])
            dn = np.sqrt(-w[w < 0])
            basis = pos / dp + (neg / dn) @ C
            T = rng.normal(size=(n, n))
            if np.linalg.det(T) < 0:
                T[:, 0] *= -1
            basis = basis @ T                                   # same plane, same orientation class as `pos`
            B = basis[:n] + 1j * basis[n:]
            G = B.T @ Q @ B
            assert np.all(np.linalg.eigvalsh((G + G.conj().T) / 2) > 0)
            ev = np.linalg.eigvals(G)
            root = np.prod(np.sqrt(ev))                         # principal roots: eigenvalues in the right half-plane
            vals.append(np.pi ** (n / 2) * np.linalg.det(B) / root)
        vals = np.array(vals)
        # orientation: frames were built from `pos` with det T > 0 and a contraction, so all are in one class
        worst = max(worst, np.max(np.abs(vals - vals[0])) / abs(vals[0]))
        trials += 1
report('K4 the Gaussian integral is the same on every maximal positive plane of Re Q', worst < 1e-8,
       '%d random complex symmetric forms, 6 planes each, n = 2..8; largest relative difference %.1e' % (trials, worst))
print('%d passed, %d failed' % (NP, NF))
