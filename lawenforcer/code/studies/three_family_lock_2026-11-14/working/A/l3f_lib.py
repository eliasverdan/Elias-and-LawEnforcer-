"""l3f_lib.py -- Test L3F, Agent A (14 Nov 2026). Self-contained numpy library, written from my own derivation.
No record script is imported.

Conventions (agree with BIG lem:density, sign:admissible, thm:lock; Lambda = 1):
  F(m)   = int_m^inf (v - m) f(v) dv,        V(m) = sum_k F(m_k)                   (BIG l.3497-3501)
  Ft(m)  = F(m) - F(0) - F'(0) m = int_0^m (m - v) f(v) dv   (cancellation-free; sum Ft differs from sum F by a
           constant at fixed sum(m) and fixed number of entries, so V-differences at equal norm are sum Ft differences)
  pi_f(q) = 4 int_0^1 xi(1-xi) f(xi(1-xi) q) dxi = int_0^1 (1 - t^2) f(q (1-t^2)/4) dt   (BIG l.3551)
  Kernel identity: V(t) - V(m') = int_0^inf f(u) K(u) du,  K(u) = sum (t_k - u)_+ - sum (m'_k - u)_+   (equal sums)
  Abel form:      K(u) = int_u^Mx mu(s) k_{4s}(u) ds,  k_{4s}(u) = (u/2) s^{-3/2} (s-u)^{-1/2},
                  mu(s) = (2/pi) s^{3/2} int_s^Mx alpha(u) u^{-2} (u-s)^{-1/2} du,
                  alpha(u) = sum_{t_k > u} t_k - sum_{m'_k > u} m'_k   (K = alpha - beta u piecewise)
                  closed form: s^{3/2} int u^{-2} (u-s)^{-1/2} du = sqrt(s(u-s))/u + arctan sqrt((u-s)/s) =: G_s(u)
  So V(t) - V(m') = int_0^Mx mu(s) pi_f(4s) ds  (Fubini), and mu >= 0 whenever alpha >= 0 (tail domination).
"""
import math
import numpy as np
from numpy.polynomial.legendre import leggauss

PI = math.pi
_GL = {}


def gl(n):
    if n not in _GL:
        x, w = leggauss(n)
        _GL[n] = (x, w)
    return _GL[n]


# ----------------------------------------------------------------------------------------- stable special functions
def phi1(x):
    """(1 - e^{-x})/x, complex-safe, stable at small |x|."""
    x = np.asarray(x, complex)
    out = np.empty_like(x)
    small = np.abs(x) < 0.25
    xs = x[small]
    # series: 1 - x/2 + x^2/6 - x^3/24 + ...
    term = np.ones_like(xs); acc = np.ones_like(xs)
    for k in range(1, 18):
        term = term * (-xs) / (k + 1)
        acc = acc + term
    out[small] = acc
    xl = x[~small]
    out[~small] = -np.expm1(-xl) / xl
    return out


def phi2(x):
    """(e^{-x} - 1 + x)/x^2, complex-safe, stable at small |x|."""
    x = np.asarray(x, complex)
    out = np.empty_like(x)
    small = np.abs(x) < 0.25
    xs = x[small]
    # series: 1/2 - x/6 + x^2/24 - ...  = sum_{k>=0} (-x)^k/(k+2)!
    term = np.full_like(xs, 0.5); acc = term.copy()
    for k in range(1, 18):
        term = term * (-xs) / (k + 2)
        acc = acc + term
    out[small] = acc
    xl = x[~small]
    out[~small] = (np.expm1(-xl) + xl) / (xl * xl)
    return out


# ----------------------------------------------------------------------------------------- cutoff atoms
class Exp:
    """c e^{-tau u}, tau > 0 (completely monotone if c > 0)."""
    def __init__(self, c, tau):
        self.c, self.tau = float(c), float(tau)

    def f(self, u):
        return self.c * np.exp(-self.tau * np.asarray(u, float))

    def Ft(self, m):
        m = np.asarray(m, float)
        return self.c * (m * m * phi2(self.tau * m)).real

    def I1(self, m):          # int_0^m f
        m = np.asarray(m, float)
        return self.c * (m * phi1(self.tau * m)).real

    def F_mp(self, m, mp):    # exact F at high precision (mpmath)
        return mp.mpf(self.c) * mp.exp(-mp.mpf(self.tau) * m) / mp.mpf(self.tau) ** 2

    def breaks(self):
        return []

    def desc(self):
        return "%+.4g e^{-%.4g u}" % (self.c, self.tau)


class DampOsc:
    """c e^{-a u} cos(om u + ph) = Re c e^{i ph} e^{-z u}, z = a - i om (admissible: Re z = a > 0)."""
    def __init__(self, c, a, om, ph=0.0):
        self.c, self.a, self.om, self.ph = float(c), float(a), float(om), float(ph)
        self.z = complex(self.a, -self.om)

    def f(self, u):
        u = np.asarray(u, float)
        return self.c * np.exp(-self.a * u) * np.cos(self.om * u + self.ph)

    def Ft(self, m):
        m = np.asarray(m, float)
        return (self.c * np.exp(1j * self.ph) * m * m * phi2(self.z * m)).real

    def I1(self, m):
        m = np.asarray(m, float)
        return (self.c * np.exp(1j * self.ph) * m * phi1(self.z * m)).real

    def F_mp(self, m, mp):
        z = mp.mpc(self.a, -self.om)
        return mp.re(mp.mpf(self.c) * mp.expj(mp.mpf(self.ph)) * mp.exp(-z * m) / z ** 2)

    def breaks(self):
        return []

    def desc(self):
        return "%+.4g e^{-%.4g u} cos(%.4g u%+.3g)" % (self.c, self.a, self.om, self.ph)


class Power:
    """c (1 + u/s)^{-n}, n > 2 (completely monotone if c > 0)."""
    def __init__(self, c, s, n):
        self.c, self.s, self.n = float(c), float(s), float(n)

    def f(self, u):
        return self.c * (1.0 + np.asarray(u, float) / self.s) ** (-self.n)

    def Ft(self, m):
        m = np.atleast_1d(np.asarray(m, float))
        x, w = gl(40)
        half = 0.5 * m[:, None]
        v = half * (x[None, :] + 1.0)
        val = np.sum(w[None, :] * (m[:, None] - v) * self.f(v), axis=1) * half[:, 0]
        return val

    def I1(self, m):
        m = np.asarray(m, float)
        return self.c * self.s / (self.n - 1.0) * (-np.expm1((1.0 - self.n) * np.log1p(m / self.s)))

    def F_mp(self, m, mp):
        s, n = mp.mpf(self.s), mp.mpf(self.n)
        return mp.mpf(self.c) * s ** 2 * (1 + m / s) ** (2 - n) / ((n - 1) * (n - 2))

    def breaks(self):
        return []

    def desc(self):
        return "%+.4g (1+u/%.4g)^{-%.3g}" % (self.c, self.s, self.n)


def _P0(x):  # int (1-x^2)^3 dx
    return x - x ** 3 + 0.6 * x ** 5 - x ** 7 / 7.0


def _P1(x):  # int x (1-x^2)^3 dx
    return 0.5 * x ** 2 - 0.75 * x ** 4 + 0.5 * x ** 6 - 0.125 * x ** 8


class Bump:
    """c (1 - x^2)^3 on |x| < 1, x = (u - u0)/w: C^2, compact support (admissible by BIG l.3556-3558)."""
    def __init__(self, c, u0, w):
        self.c, self.u0, self.w = float(c), float(u0), float(w)

    def f(self, u):
        x = (np.asarray(u, float) - self.u0) / self.w
        return np.where(np.abs(x) < 1.0, self.c * (1.0 - x * x) ** 3, 0.0)

    def _xab(self, m):
        m = np.asarray(m, float)
        lo = max(0.0, self.u0 - self.w)
        hi = np.minimum(m, self.u0 + self.w)
        xa = (lo - self.u0) / self.w
        xb = (hi - self.u0) / self.w
        ok = hi > lo
        return xa, np.where(ok, xb, xa), ok

    def _lohi(self, m):
        m = np.atleast_1d(np.asarray(m, float))
        lo = max(0.0, self.u0 - self.w)
        hi = np.minimum(m, self.u0 + self.w)
        return m, lo, hi

    def Ft(self, m):
        """int_lo^hi (m - v) f(v) dv by 8-point Gauss-Legendre: exact (degree-7 polynomial), no cancellation."""
        m, lo, hi = self._lohi(m)
        x, w = gl(8)
        ok = hi > lo
        half = np.where(ok, 0.5 * (hi - lo), 0.0)[:, None]
        mid = (0.5 * (hi + lo))[:, None]
        v = half * x[None, :] + mid
        val = np.sum(w[None, :] * (m[:, None] - v) * self.f(v), axis=1) * half[:, 0]
        return np.where(ok, val, 0.0)

    def I1(self, m):
        m, lo, hi = self._lohi(m)
        x, w = gl(8)
        ok = hi > lo
        half = np.where(ok, 0.5 * (hi - lo), 0.0)[:, None]
        mid = (0.5 * (hi + lo))[:, None]
        v = half * x[None, :] + mid
        val = np.sum(w[None, :] * self.f(v), axis=1) * half[:, 0]
        return np.where(ok, val, 0.0)

    def F_mp(self, m, mp):
        lo = max(mp.mpf(self.u0 - self.w), m, mp.mpf(0))
        hi = mp.mpf(self.u0 + self.w)
        if hi <= lo:
            return mp.mpf(0)
        u0, w, c = mp.mpf(self.u0), mp.mpf(self.w), mp.mpf(self.c)
        g = lambda v: (v - m) * c * (1 - ((v - u0) / w) ** 2) ** 3
        return mp.quad(g, [lo, hi])

    def breaks(self):
        return [self.u0 - self.w, self.u0 + self.w]

    def desc(self):
        return "%+.4g bump(%.4g,%.4g)" % (self.c, self.u0, self.w)


class PolyStep:
    """c (1 - u/L)^3 for 0 <= u < L, 0 beyond: C^2 at u = L, compact support (admissible)."""
    def __init__(self, c, L):
        self.c, self.L = float(c), float(L)

    def f(self, u):
        y = np.asarray(u, float) / self.L
        return np.where(y < 1.0, self.c * (1.0 - y) ** 3, 0.0)

    def Ft(self, m):
        m = np.asarray(m, float)
        yb = np.minimum(m / self.L, 1.0)
        Q0 = yb - 1.5 * yb ** 2 + yb ** 3 - 0.25 * yb ** 4
        Q1 = 0.5 * yb ** 2 - yb ** 3 + 0.75 * yb ** 4 - 0.2 * yb ** 5
        return self.c * self.L * (m * Q0 - self.L * Q1)

    def I1(self, m):
        yb = np.minimum(np.asarray(m, float) / self.L, 1.0)
        return self.c * self.L * (yb - 1.5 * yb ** 2 + yb ** 3 - 0.25 * yb ** 4)

    def F_mp(self, m, mp):
        L, c = mp.mpf(self.L), mp.mpf(self.c)
        if m >= L:
            return mp.mpf(0)
        return mp.quad(lambda v: (v - m) * c * (1 - v / L) ** 3, [m, L])

    def breaks(self):
        return [self.L]

    def desc(self):
        return "%+.4g (1-u/%.4g)^3_+" % (self.c, self.L)


class Cutoff:
    def __init__(self, atoms, label, kind=""):
        self.atoms = list(atoms)
        self.label = label
        self.kind = kind

    def f(self, u):
        u = np.asarray(u, float)
        out = np.zeros(u.shape)
        for a in self.atoms:
            out = out + a.f(u)
        return out

    def Ft(self, m):
        m = np.asarray(m, float)
        out = np.zeros(m.shape)
        for a in self.atoms:
            out = out + a.Ft(m).reshape(m.shape)
        return out

    def I1(self, m):
        m = np.asarray(m, float)
        out = np.zeros(m.shape)
        for a in self.atoms:
            out = out + a.I1(m).reshape(m.shape)
        return out

    def F_mp(self, m, mp):
        return sum(a.F_mp(m, mp) for a in self.atoms)

    def breaks(self):
        b = []
        for a in self.atoms:
            b += a.breaks()
        return sorted(set(x for x in b if x > 0))

    def desc(self):
        return " ".join(a.desc() for a in self.atoms)

    def is_positive(self):
        """f >= 0 on [0, inf) by construction (all atoms nonnegative and non-oscillating)."""
        for a in self.atoms:
            if isinstance(a, DampOsc):
                return False
            if a.c < 0:
                return False
        return True

    # ---------------- gauge form factor
    def pi(self, q, n=600):
        """pi_f(q) = int_0^1 (1 - t^2) f(q (1 - t^2)/4) dt, Gauss-Legendre split at the t-images of f's breakpoints."""
        q = np.atleast_1d(np.asarray(q, float))
        out = np.zeros(q.shape)
        br = self.breaks()
        x, w = gl(n)
        for iq, qq in enumerate(q):
            cuts = [0.0, 1.0]
            if qq > 0:
                for vb in br:
                    r = 1.0 - 4.0 * vb / qq
                    if 0.0 < r < 1.0:
                        cuts.append(math.sqrt(r))
            cuts = sorted(set(cuts))
            tot = 0.0
            for a, b in zip(cuts[:-1], cuts[1:]):
                t = 0.5 * (b - a) * x + 0.5 * (a + b)
                tot += 0.5 * (b - a) * np.sum(w * (1.0 - t * t) * self.f(qq * (1.0 - t * t) / 4.0))
            out[iq] = tot
        return out

    def min_pi(self, qmax, nlin=1200, nlog=200, refine=True):
        """min of pi_f on [0, qmax] (grid + golden-section refinement); returns (min, argmin q)."""
        if qmax <= 0:
            v = float(self.pi([0.0])[0]); return v, 0.0
        qs = np.unique(np.concatenate([np.linspace(0.0, qmax, nlin), qmax * np.logspace(-8, 0, nlog)]))
        ps = self.pi(qs, n=300)
        j = int(np.argmin(ps))
        best, qbest = float(ps[j]), float(qs[j])
        if refine and 0 < j < len(qs) - 1:
            a, b = qs[j - 1], qs[j + 1]
            g = (math.sqrt(5) - 1) / 2
            c, d = b - g * (b - a), a + g * (b - a)
            fc, fd = float(self.pi([c], n=600)[0]), float(self.pi([d], n=600)[0])
            for _ in range(40):
                if fc < fd:
                    b, d, fd = d, c, fc
                    c = b - g * (b - a); fc = float(self.pi([c], n=600)[0])
                else:
                    a, c, fc = c, d, fd
                    d = a + g * (b - a); fd = float(self.pi([d], n=600)[0])
            if min(fc, fd) < best:
                best = min(fc, fd); qbest = c if fc < fd else d
        # endpoint values at high resolution
        for qq in (0.0, qmax):
            v = float(self.pi([qq], n=600)[0])
            if v < best:
                best, qbest = v, qq
        return best, qbest


# ----------------------------------------------------------------------------------------- V, kernel, Abel weight
def V_t(C, m):
    """sum_k Ft(m_k): V up to a constant at fixed norm and fixed number of entries."""
    m = np.asarray(m, float)
    return float(np.sum(C.Ft(m)))


def dV_direct(C, top, mp):
    """V(top) - V(mp) at equal sum, from Ft (no cancellation against F(0))."""
    return V_t(C, top) - V_t(C, mp)


def K_of_u(u, top, mp):
    u = np.atleast_1d(np.asarray(u, float)).ravel()
    top = np.asarray(top, float); mp = np.asarray(mp, float)
    return (np.clip(top[None, :] - u[:, None], 0, None).sum(1)
            - np.clip(mp[None, :] - u[:, None], 0, None).sum(1))


def _bps(top, mp, extra=()):
    top = np.asarray(top, float); mp = np.asarray(mp, float)
    Mx = max(top.max(), mp.max())
    b = np.concatenate([[0.0, Mx], top[top > 0], mp[mp > 0], [x for x in extra if 0 < x < Mx]])
    return np.unique(b), Mx


def dV_kernel(C, top, mp, n=120):
    """int_0^Mx f(u) K(u) du, Gauss-Legendre per piece (K piecewise linear)."""
    bps, Mx = _bps(top, mp, C.breaks())
    x, w = gl(n)
    tot = 0.0
    for a, b in zip(bps[:-1], bps[1:]):
        if b <= a:
            continue
        us = 0.5 * (b - a) * x + 0.5 * (a + b)
        tot += 0.5 * (b - a) * np.sum(w * C.f(us) * K_of_u(us, top, mp))
    return float(tot)


def alpha_of_u(u, top, mp):
    u = np.atleast_1d(np.asarray(u, float)).ravel()
    top = np.asarray(top, float); mp = np.asarray(mp, float)
    return (np.where(top[None, :] > u[:, None], top[None, :], 0.0).sum(1)
            - np.where(mp[None, :] > u[:, None], mp[None, :], 0.0).sum(1))


def abel_mu(s, top, mp):
    """mu(s) = (2/pi) sum_pieces alpha_j [G_s(b_j) - G_s(max(a_j, s))],  G_s(u) = sqrt(s(u-s))/u + arctan sqrt((u-s)/s)."""
    s = np.atleast_1d(np.asarray(s, float)).ravel()
    bps, Mx = _bps(top, mp)
    top = np.asarray(top, float); mp = np.asarray(mp, float)

    def G(u, s):
        d = np.maximum(u - s, 0.0)
        with np.errstate(divide="ignore", invalid="ignore"):
            val = np.sqrt(s * d) / u + np.arctan(np.sqrt(d / s))
        return np.where((u > 0) & (s > 0), val, 0.0)

    tot = np.zeros_like(s)
    for a, b in zip(bps[:-1], bps[1:]):
        mid = 0.5 * (a + b)
        al = float(np.sum(top[top > mid]) - np.sum(mp[mp > mid]))
        if al == 0.0:
            continue
        lo = np.maximum(a, s)
        tot += np.where(b > s, al * (G(np.full_like(s, b), s) - G(lo, s)), 0.0)
    return 2.0 / PI * tot


def dV_lock(C, top, mp, scale=4.0, n=48):
    """int_0^Mx mu(s) pi_f(scale * s) ds; smoothstep substitution on each piece (sqrt behaviour at breakpoints);
    pieces split at the spectra's values and at the s where pi_f(scale s) crosses a breakpoint of f (s = 4 v_b/scale)."""
    bps, Mx = _bps(top, mp, [4.0 * b / scale for b in C.breaks()])
    x, w = gl(n)
    y = 0.5 * (x + 1.0); wy = 0.5 * w
    sm = 3 * y * y - 2 * y ** 3; dsm = 6 * y - 6 * y * y
    tot = 0.0
    for a, b in zip(bps[:-1], bps[1:]):
        # split each piece in two, smoothstep on each half
        for aa, bb in ((a, 0.5 * (a + b)), (0.5 * (a + b), b)):
            ss = aa + (bb - aa) * sm
            jac = (bb - aa) * dsm
            mu = abel_mu(ss, top, mp)
            tot += float(np.sum(wy * jac * mu * C.pi(scale * ss, n=300)))
    return tot


def abel_residual(top, mp, us):
    """check K(u) = int_u^Mx mu(s) k_{4s}(u) ds at points us (substitution s = u + T y^2 removes (s-u)^{-1/2})."""
    top = np.asarray(top, float); mp = np.asarray(mp, float)
    Mx = max(top.max(), mp.max())
    worst = 0.0
    bps, _ = _bps(top, mp)
    for u in np.atleast_1d(us):
        # integrate over s in [u, Mx] split at breakpoints above u: s = a + (b-a) y ... use sqrt-substitution on first piece
        pts = [u] + [b for b in bps if b > u]
        val = 0.0
        x, w = gl(200)
        for k, (a, b) in enumerate(zip(pts[:-1], pts[1:])):
            if k == 0:
                T = math.sqrt(b - a)
                yy = 0.5 * T * (x + 1); wy = 0.5 * T * w
                s = a + yy ** 2
                # (s-u)^{-1/2} ds = 2 dy  (with a = u)
                val += np.sum(wy * 2.0 * abel_mu(s, top, mp) * 0.5 * u * s ** -1.5)
            else:
                y = 0.5 * (x + 1.0); wy2 = 0.5 * w
                sm = 3 * y * y - 2 * y ** 3; dsm = 6 * y - 6 * y * y
                s = a + (b - a) * sm
                val += np.sum(wy2 * (b - a) * dsm * abel_mu(s, top, mp) * 0.5 * u * s ** -1.5 / np.sqrt(s - u))
        Ku = float(K_of_u(u, top, mp)[0])
        worst = max(worst, abs(val - Ku) / max(abs(Ku), 1e-14 * Mx))
    return worst


# ----------------------------------------------------------------------------------------- orders on spectra
def tail_mass(x, u):
    x = np.asarray(x, float)
    return float(np.sum(x[x > u]))


def tail_dominated(mp, top, rtol=1e-12):
    """T_mp(u) <= T_top(u) for all u >= 0 (enough to test u at the breakpoints and just above them)."""
    mp = np.asarray(mp, float); top = np.asarray(top, float)
    pts = np.unique(np.concatenate([[0.0], mp, top]))
    scale = max(top.sum(), 1e-300)
    for u in pts:
        for uu in (u, u * (1 + 1e-12) + 1e-300):
            if tail_mass(mp, uu) > tail_mass(top, uu) + rtol * scale:
                return False
    return True


def majorises(a, b, rtol=1e-12):
    a = np.sort(np.asarray(a, float))[::-1]; b = np.sort(np.asarray(b, float))[::-1]
    n = max(len(a), len(b))
    a = np.r_[a, np.zeros(n - len(a))]; b = np.r_[b, np.zeros(n - len(b))]
    return bool(np.all(np.cumsum(a) >= np.cumsum(b) - rtol * max(a.sum(), 1e-300)))


# ----------------------------------------------------------------------------------------- DP global minimiser
def minplus(G, H):
    """(G (+) H)[j] = min_{i<=j} G[i] + H[j-i]; returns values and argmin i."""
    N = len(G)
    idx = np.arange(N)
    J = idx[None, :] - idx[:, None]          # j - i, rows i, cols j
    M = G[:, None] + np.where(J >= 0, H[np.clip(J, 0, None)], np.inf)
    arg = np.argmin(M, axis=0)
    return M[arg, idx], arg


def dp_min(C, Mtot, ncoord, N=1681):
    """min over the grid {k h} of sum_{i<ncoord} Ft(m_i), sum m_i = Mtot.  Doubling: 1,2,4,8,16 (+8 for 24)."""
    h = Mtot / (N - 1)
    grid = np.arange(N) * h
    G1 = C.Ft(grid)
    tables = {1: (G1, None, None)}
    G = {1: G1}
    order = []
    k = 1
    while 2 * k <= ncoord:
        val, arg = minplus(G[k], G[k])
        G[2 * k] = val; tables[2 * k] = (val, arg, (k, k)); k *= 2
    # combine powers of two to reach ncoord
    parts = []
    rem = ncoord; p = k
    while rem > 0:
        if p <= rem:
            parts.append(p); rem -= p
        p //= 2
    cur = parts[0]; Gc = G[cur]; comp = [(cur, None)]
    combos = []
    for p in parts[1:]:
        val, arg = minplus(Gc, G[p])
        combos.append((cur, p, arg))
        Gc = val; cur = cur + p
    best = Gc[-1]

    def recon_pow(k, j):
        if k == 1:
            return [j * h]
        val, arg, (k1, k2) = tables[k]
        i = arg[j]
        return recon_pow(k1, i) + recon_pow(k2, j - i)

    def recon(j):
        # unwind combos from the last
        out = []
        jj = j
        for (c1, p, arg) in reversed(combos):
            i = arg[jj]
            out += recon_pow(p, jj - i)
            jj = i
        out += recon_pow(parts[0], jj)
        return out

    cfg = np.array(sorted(recon(N - 1), reverse=True))
    return float(best), cfg


def polish(C, m, iters=400):
    """local minimisation of sum Ft(m_k) on the simplex face (sum fixed, m >= 0) by pairwise exchange (SMO-like)."""
    m = np.array(m, float)
    M = m.sum()
    for it in range(iters):
        g = C.I1(m)                  # dFt/dm
        act = m > 1e-15 * M
        if act.sum() == 0:
            break
        # most negative gradient (receiver) and most positive among active (donor)
        i_recv = int(np.argmin(g))
        cand = np.where(act)[0]
        i_don = int(cand[np.argmax(g[cand])])
        if g[i_don] - g[i_recv] <= 1e-14 * (abs(g).max() + 1e-300):
            break
        # 1-D minimisation over delta in [0, m_don] of Ft(m_don - d) + Ft(m_recv + d)
        a, b = 0.0, m[i_don]
        md, mr = m[i_don], m[i_recv]
        def phi(d):
            return float(C.Ft(np.array([md - d]))[0] + C.Ft(np.array([mr + d]))[0])
        ds = np.linspace(a, b, 41)
        vals = [phi(d) for d in ds]
        j = int(np.argmin(vals))
        lo, hi = ds[max(j - 1, 0)], ds[min(j + 1, 40)]
        g_ = (math.sqrt(5) - 1) / 2
        c_, d_ = hi - g_ * (hi - lo), lo + g_ * (hi - lo)
        fc, fd = phi(c_), phi(d_)
        for _ in range(60):
            if fc < fd:
                hi, d_, fd = d_, c_, fc; c_ = hi - g_ * (hi - lo); fc = phi(c_)
            else:
                lo, c_, fc = c_, d_, fd; d_ = lo + g_ * (hi - lo); fd = phi(d_)
        dbest = c_ if fc < fd else d_
        if min(fc, fd) > vals[j]:
            dbest = ds[j]
        if phi(dbest) >= phi(0.0) - 1e-16 * (abs(phi(0.0)) + 1e-300):
            break
        m[i_don] -= dbest; m[i_recv] += dbest
        m[m < 1e-15 * M] = 0.0
    return m


def rank_of(m, rel=1e-9):
    m = np.asarray(m, float)
    return int(np.sum(m > rel * m.sum()))


# ----------------------------------------------------------------------------------------- three-family matrices
def takagi_vals(H):
    return np.sort(np.linalg.svd(H, compute_uv=False))[::-1]


def haar_unitary(rng, n):
    Z = rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n))
    Q, R = np.linalg.qr(Z)
    return Q * (np.diag(R) / np.abs(np.diag(R)))


def F_matrices():
    """the brief's three Majorana family matrices (sec. 2 / sec. 4 A3), plus a rotated (non-diagonal) seesaw."""
    rngF = np.random.default_rng(777)            # REF_A's construction (r2_box.py l.20-24)
    Zr = rngF.standard_normal((3, 3)) + 1j * rngF.standard_normal((3, 3))
    Qh, Rh = np.linalg.qr(Zr)
    Wh = Qh * (np.diag(Rh) / np.abs(np.diag(Rh)))
    F_rand = Wh @ np.diag([0.03, 0.2, 0.9]) @ Wh.T
    U = haar_unitary(np.random.default_rng(1114), 3)
    F_rot = U @ np.diag([0.01, 0.1, 1.0]) @ U.T
    return [('seesaw diag(0.01,0.1,1)', np.diag([0.01, 0.1, 1.0]).astype(complex)),
            ('random F (seed 777)', F_rand),
            ('quasi-degenerate diag(0.8,0.9,1)', np.diag([0.8, 0.9, 1.0]).astype(complex)),
            ('rotated seesaw U diag U^T (seed 1114)', F_rot)]


NU_R_SLOT = 6     # slot index 2*I + a with lepton colour I = 3, weak up a = 0


def H_D5(F, w=1.0):
    z = np.zeros(8); z[NU_R_SLOT] = 1.0
    return w * np.kron(np.outer(z, z), F)          # (slot x family) ordering: index slot*3 + family


def H_fact(F, w=1.0):
    return w * np.kron(np.eye(8) / math.sqrt(8.0), F)


# ----------------------------------------------------------------------------------------- three-family D_E
def DE3(H, Phi_by_colour=None):
    """Three-family finite Euclidean operator, the audit's one-family D_E (L_lock_check.py l.204-214, BIG
    sec:finite) tensored with C^3:  particle index ((4 I + j) * 3 + f), I colour (3 = lepton), j = 0,1 L (up, down),
    j = 2,3 R (up, down), f family;  R slot index ((2 I + a) * 3 + f).  D_E = [[A, Mm], [Mm^dag, conj A]],
    A = sum_I e_II (x) [[0, Phi_I], [Phi_I^dag, 0]] with Phi_I the 6x6 Dirac matrix (L-weak x fam, R-weak x fam)
    of colour I, Mm = T H T^T (H the 24x24 complex symmetric Majorana block)."""
    n = 48
    A = np.zeros((n, n), complex)
    if Phi_by_colour is not None:
        for I in range(4):
            blk = np.zeros((12, 12), complex)
            blk[0:6, 6:12] = Phi_by_colour[I]
            blk[6:12, 0:6] = Phi_by_colour[I].conj().T
            A[12 * I:12 * I + 12, 12 * I:12 * I + 12] = blk
    T = np.zeros((48, 24))
    for I in range(4):
        for a in range(2):
            for f in range(3):
                T[(4 * I + 2 + a) * 3 + f, (2 * I + a) * 3 + f] = 1.0
    Mm = T @ H @ T.T
    return np.block([[A, Mm], [Mm.conj().T, A.conj()]])
