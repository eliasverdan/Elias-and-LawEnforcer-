"""Why the LMS count is off by one for alpha < -1 when the cone angle is free (n = 4, static spherical, Lambda <= 0).

Only the DeWitt metric G is needed.  Low-resolution fields E0 = {(a,0,0)} + {(0,phi,phi)} + York's tangent, a, phi in
S = (r - R) P_n (the referee's family); gauge directions W from xi = r x (r - R) w, x = r - r_h, with
  poly:  w = T_k,                      k < M
  log :  w = ln(x/L)^j T_k,  j = 1, 2, k < Mlog      (not smooth at the bolt: allowed only with the cone angle free)
Reduced form  G_red = G|E0 - G(E0,W) G(W,W)^{-1} G(W,E0);  when G > 0 on W its negative index is that of G on the
slice G-orthogonal to W.

Local prediction at the bolt (x -> 0, f'/f ~ 1/x, xi = x g):  a gauge direction is (g, g + u, 0), u = 2 x g', with
G = (1 + lam) int u^2;  its pairing with low-resolution data (a0, phi0, phi0) is theta int g, theta = a0 - phi0 the
cone angle.  The minimiser is g = -theta ln x/(4(1 + lam)), and the reduced norm of a pure lapse a0 per unit length is
a0^2 [(1 + lam) - 1/(4(1 + lam))]:  negative iff lam < -1/2, i.e. alpha < -1.

A1  G is positive on the gauge directions (poly and log) across the window
A2  threshold alpha* below which the negative index of G_red exceeds n + 1: polynomial gauge sets of growing M,
    and log-enriched sets
A3  tied (theta = 0, polynomial gauge only): index n + 1 for every alpha
A4  the reduced norm of one pure lapse direction, and the log slope of the dressed lapse (crossing: cone_alpha2.py)
"""
import sys
import numpy as np
from numpy.polynomial import Chebyshev as Ch
from numpy.polynomial.legendre import leggauss

NP = NF = 0


def report(name, ok, detail=''):
    global NP, NF
    NP += bool(ok)
    NF += (not ok)
    print('[%s] %s %s' % ('PASS' if ok else 'FAIL', name, detail))
    sys.stdout.flush()


class Geo:
    def __init__(self, s, rh, R, nq=600, power=5):
        self.s, self.rh, self.R = s, rh, R
        self.m = rh + s * rh ** 3
        self.L = R - rh
        t, w = leggauss(nq)
        t = (t + 1) / 2
        w = w / 2
        self.x = self.L * t ** power                       # nodes crowd toward the bolt: resolves logarithms
        self.wr = w * self.L * power * t ** (power - 1)
        self.r = rh + self.x
        self.q = 1 + s * (self.r ** 2 + self.r * rh + rh ** 2)
        self.F = 2 * s * self.r ** 3 + self.m              # r^2 f'
        self.dom = [rh, R]
        self.lnx = np.log(self.x / self.L)

    def T(self, k, d=0):
        c = Ch.basis(k, domain=self.dom)
        return (c.deriv(d) if d else c)(self.r)

    def low(self, n):
        r, R, rh, s, m, L, x = self.r, self.R, self.rh, self.s, self.m, self.L, self.x
        z = 0 * r
        vecs, theta = [], []
        for k in range(n + 1):
            S = (r - R) * self.T(k)
            Sh = (rh - R) * Ch.basis(k, domain=self.dom)(rh)
            vecs.append((S, z, z)); theta.append(Sh)       # lapse
        for k in range(n + 1):
            S = (r - R) * self.T(k)
            Sh = (rh - R) * Ch.basis(k, domain=self.dom)(rh)
            vecs.append((z, S, S)); theta.append(-Sh)      # trace-like, gauge b = c
        # York's tangent: c = (R - r)/L, r f b = int_{r_h}^r [R - 4 r' - 4 s r'^3 + 5 m/2] dr' / L
        I = (R * x - 2 * (r ** 2 - rh ** 2) - s * (r ** 4 - rh ** 4) + 2.5 * m * x) / L
        b = I / (x * self.q)
        bh = (R - 4 * rh - 4 * s * rh ** 3 + 2.5 * m) / (L * (1 + 3 * s * rh ** 2))
        vecs.append((z, b, (R - r) / L)); theta.append(-bh)
        return vecs, np.array(theta)

    def gauge(self, w, xdw):
        """xi = r x (r - R) w;  xdw = x w'.  Returns (a, b, c) = (xi f'/f, 2 xi' - xi f'/f, 2 xi/r)."""
        r, R, x = self.r, self.R, self.x
        a = self.F * (r - R) * w / self.q
        xip = (x * (r - R) + r * (r - R) + r * x) * w + r * (r - R) * xdw
        return (a, 2 * xip - a, 2 * x * (r - R) * w)

    def gauges(self, M, Mlog=0, jmax=2):
        out = []
        for k in range(M):
            out.append(self.gauge(self.T(k), self.x * self.T(k, 1)))
        for j in range(1, jmax + 1):
            for k in range(Mlog):
                w = self.lnx ** j * self.T(k)
                xdw = j * self.lnx ** (j - 1) * self.T(k) + self.x * self.lnx ** j * self.T(k, 1)
                out.append(self.gauge(w, xdw))
        return out

    def gram(self, U, V, lam):
        wr = self.wr * self.r ** 2
        A = np.array([u[0] for u in U]); B = np.array([u[1] for u in U]); C = np.array([u[2] for u in U])
        A2 = np.array([u[0] for u in V]); B2 = np.array([u[1] for u in V]); C2 = np.array([u[2] for u in V])
        tr, tr2 = A + B + 2 * C, A2 + B2 + 2 * C2
        return (A * wr) @ A2.T + (B * wr) @ B2.T + 2 * (C * wr) @ C2.T + lam * (tr * wr) @ tr2.T


def orthonormalise(geo, W):
    """Replace W by an L2-orthonormal basis of its span (keeps conditioning under control)."""
    G0 = geo.gram(W, W, 0.0)
    w, V = np.linalg.eigh(G0)
    keep = w > 1e-11 * w.max()
    Tm = V[:, keep] / np.sqrt(w[keep])
    out = []
    for j in range(Tm.shape[1]):
        out.append(tuple(sum(Tm[i, j] * W[i][c] for i in range(len(W))) for c in range(3)))
    return out


def reduced(geo, E0, W, lam):
    Gee = geo.gram(E0, E0, lam)
    if not W:
        return Gee, np.inf
    Gww = geo.gram(W, W, lam)
    Gew = geo.gram(E0, W, lam)
    wmin = np.linalg.eigvalsh((Gww + Gww.T) / 2).min()
    return Gee - Gew @ np.linalg.solve(Gww, Gew.T), wmin


def negindex(Mat, tol=1e-9):
    w = np.linalg.eigvalsh((Mat + Mat.T) / 2)
    return int(np.sum(w < -tol * np.abs(w).max()))


def threshold(geo, E0, W, nexp, grid):
    """Largest alpha on the grid at which the negative index of G_red exceeds nexp (None if never)."""
    first = None
    wworst = np.inf
    for al in grid:
        Gr, wmin = reduced(geo, E0, W, al / 2)
        wworst = min(wworst, wmin)
        if negindex(Gr) > nexp and first is None:
            first = al
    return first, wworst


geoms = [(0, 1.0, 1.2), (0, 1.0, 1.45), (0, 1.0, 2.0), (1, 1.0, 4.0), (1, 0.3, 0.45), (1, 0.3, 1.0)]
grid = -np.round(np.arange(0.52, 1.99, 0.01), 2)            # from -0.52 down to -1.98
n = 6
rowsA2, rowsA3, rowsA4 = [], [], []
wpos = np.inf
okA2 = okA3 = okA4 = True
for (s, rh, R) in geoms:
    geo = Geo(s, rh, R)
    tag = '%s rh=%.2f R=%.2f' % ('AdS ' if s else 'flat', rh, R)
    E0, theta = geo.low(n)
    res = []
    for (M, Mlog) in ((6, 0), (12, 0), (24, 0), (48, 0), (6, 2), (6, 4), (12, 4), (12, 8)):
        W = orthonormalise(geo, geo.gauges(M, Mlog))
        th, wmin = threshold(geo, E0, W, n + 1, grid)
        wpos = min(wpos, wmin)
        res.append((M, Mlog, len(W), th))
    rowsA2.append('%s n=%d: threshold alpha* (poly M, log Mlog, rank): %s' % (
        tag, n, '  '.join('(%d, %d, %d): %s' % (a_, b_, c_, 'none' if d_ is None else '%.2f' % d_) for a_, b_, c_, d_ in res)))
    best = [d_ for a_, b_, c_, d_ in res if b_ >= 4 and d_ is not None]
    okA2 &= (len(best) > 0 and all(-1.06 <= d_ <= -1.0 for d_ in best))
    # A3 tied: theta = 0 subspace of E0, polynomial gauge only
    u, sv, vt = np.linalg.svd(theta[None, :])
    Nt = vt[1:].T
    tied_bad = 0
    for M in (6, 24, 48):
        W = orthonormalise(geo, geo.gauges(M, 0))
        for al in grid[::6]:
            Gr, _ = reduced(geo, E0, W, al / 2)
            tied_bad += (negindex(Nt.T @ Gr @ Nt) != n + 1)
    okA3 &= (tied_bad == 0)
    rowsA3.append('%s: tied, polynomial gauge M = 6, 24, 48, %d alpha: index differs from n + 1 in %d cases' % (tag, len(grid[::6]), tied_bad))
    # A4 one pure lapse direction a = (R - r)/L (theta = 1), dressed by log-enriched gauge
    a0 = (geo.R - geo.r) / geo.L
    h0 = [(a0, 0 * a0, 0 * a0)]
    W = orthonormalise(geo, geo.gauges(12, 8))
    vals, slopes = [], []
    for al in (-0.6, -0.8, -0.95, -1.05, -1.2, -1.5, -1.9):
        lam = al / 2
        Gww = geo.gram(W, W, lam)
        Ghw = geo.gram(h0, W, lam)
        co = np.linalg.solve(Gww, Ghw[0])
        red = geo.gram(h0, h0, lam)[0, 0] - Ghw[0] @ co
        ad = a0 - sum(co[i] * W[i][0] for i in range(len(W)))       # lapse of the dressed vector
        sel = (geo.x / geo.L > 1e-7) & (geo.x / geo.L < 1e-3)
        slope = np.polyfit(geo.lnx[sel], ad[sel], 1)[0]
        vals.append((al, red))
        slopes.append((al, slope * 4 * (1 + lam)))
    sign_ok = all(v > 0 for al, v in vals if al >= -0.95) and vals[-1][1] < 0       # where it crosses: cone_alpha2.py
    slope_ok = all(abs(sl - 1) < 0.1 for al, sl in slopes)
    okA4 &= (sign_ok and slope_ok)
    rowsA4.append('%s: reduced norm of the lapse (R - r)/L: %s; log slope of its dressed lapse times 4(1 + lam) (prediction 1): %s' % (
        tag, '  '.join('%.2f: %+.3e' % v for v in vals), '  '.join('%.2f: %.3f' % v for v in slopes)))

report('A1 G is positive on every gauge set used (polynomial and logarithmic), alpha from -0.52 to -1.98', wpos > 0, 'smallest eigenvalue of G on an L2-orthonormal gauge basis: %.2e' % wpos)
report('A2 with logarithmic gauge directions the extra G-negative direction appears between alpha = -1.00 and -1.06', okA2)
for l in rowsA2:
    print('      ' + l)
report('A3 tied (no cone angle, smooth gauge only): negative index n + 1 at every alpha', okA3)
for l in rowsA3:
    print('      ' + l)
report('A4 a pure lapse, dressed by gauge: reduced norm positive for alpha >= -0.95, negative at -1.9; log slope as predicted', okA4)
for l in rowsA4:
    print('      ' + l)
print('%d passed, %d failed' % (NP, NF))
