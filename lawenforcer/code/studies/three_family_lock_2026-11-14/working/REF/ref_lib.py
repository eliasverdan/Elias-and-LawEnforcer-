"""ref_lib.py -- Test L3F, REFEREE's own library (14 Nov 2026). Written from BIG's definitions; no code of Agent A
or of the record is imported or copied.

Conventions (BIG lem:density l.3493-3503, sign:admissible l.3550-3554, thm:lock l.3575-3615; Lambda = 1):
  F(m)  = int_m^inf (v - m) f(v) dv ;  V(m) = sum_k F(m_k)  (24 Takagi values at three families).
  Every V-difference here is between vectors of EQUAL length and EQUAL sum, so (F = c1 - c0 m + Ft)
      V(t) - V(m') = sum_k Ft(t_k) - sum_k Ft(m'_k),   Ft(m) = int_0^m (m - v) f(v) dv.
  Ft is computed GENERICALLY from f by composite Gauss-Legendre quadrature (panels split at the breakpoints of f);
  no closed forms are used, so the cutoff atoms only need f(u).
  pi_f(q) = 4 int_0^1 xi (1 - xi) f(xi (1 - xi) q) dxi, computed as 8 int_0^{1/2} (...) dxi by composite GL in xi,
  split where xi(1-xi) q crosses a breakpoint of f.
  Abel weight of thm:lock, for a top t and a comparison m' (equal sums, equal lengths):
      alpha(u) = T_t(u) - T_m'(u),  T_x(u) = sum_{x_k > u} x_k,
      mu(s) = s^{3/2} (2/pi) int_s^X alpha(u) u^{-2} (u - s)^{-1/2} du,  X = max(t u m'),
  computed with u = s + r^2 (removes the endpoint singularity) and panels split at the jumps of alpha.
  Identity to check: V(t) - V(m') = int_0^X mu(s) pi_f(4 s) ds.
"""
import math
import numpy as np

PI = math.pi
_GLC = {}


def gl(n):
    if n not in _GLC:
        _GLC[n] = np.polynomial.legendre.leggauss(n)
    return _GLC[n]


def gl_int(func, a, b, n=20, panels=1):
    """composite GL of func on [a, b] (func vectorised)."""
    if b <= a:
        return 0.0
    x, w = gl(n)
    edges = np.linspace(a, b, panels + 1)
    tot = 0.0
    for lo, hi in zip(edges[:-1], edges[1:]):
        h = 0.5 * (hi - lo)
        v = h * x + 0.5 * (hi + lo)
        tot += h * np.dot(w, func(v))
    return tot


# ------------------------------------------------------------------------------------------------ cutoff atoms
class Exp:
    """Re[c e^{-tau u}], tau complex with Re tau > 0 (admissible). e^{-a u} cos(om u + ph) = Exp(e^{i ph}, a - i om)."""
    def __init__(self, c, tau):
        self.c, self.tau = complex(c), complex(tau)

    def f(self, u):
        return (self.c * np.exp(-self.tau * np.asarray(u, float))).real

    def bps(self):
        return []

    def osc(self):
        return abs(self.tau.imag)

    def __repr__(self):
        if self.tau.imag == 0 and self.c.imag == 0:
            return "%+g e^{-%g u}" % (self.c.real, self.tau.real)
        return "Re[%s e^{-(%s) u}]" % (self.c, self.tau)


class Pow:
    """c (1 + u/s)^{-n}: completely monotone for c > 0."""
    def __init__(self, c, s, n):
        self.c, self.s, self.n = float(c), float(s), float(n)

    def f(self, u):
        return self.c * (1.0 + np.asarray(u, float) / self.s) ** (-self.n)

    def bps(self):
        return []

    def osc(self):
        return 0.0

    def __repr__(self):
        return "%+g (1+u/%g)^-%g" % (self.c, self.s, self.n)


class Step3:
    """c (1 - u/L)^3 on [0, L), 0 beyond: C^2, compact support."""
    def __init__(self, c, L):
        self.c, self.L = float(c), float(L)

    def f(self, u):
        y = np.asarray(u, float) / self.L
        return np.where(y < 1.0, self.c * np.clip(1.0 - y, 0, None) ** 3, 0.0)

    def bps(self):
        return [self.L]

    def osc(self):
        return 0.0

    def __repr__(self):
        return "%+g (1-u/%g)^3_+" % (self.c, self.L)


class Bump:
    """c (1 - x^2)^3 on |x| < 1, x = (u - u0)/w: C^2, compact support."""
    def __init__(self, c, u0, w):
        self.c, self.u0, self.w = float(c), float(u0), float(w)

    def f(self, u):
        x = (np.asarray(u, float) - self.u0) / self.w
        return np.where(np.abs(x) < 1.0, self.c * np.clip(1.0 - x * x, 0, None) ** 3, 0.0)

    def bps(self):
        return [b for b in (self.u0 - self.w, self.u0 + self.w) if b > 0]

    def osc(self):
        return 1.0 / self.w

    def __repr__(self):
        return "%+g bump(%g,%g)" % (self.c, self.u0, self.w)


class Cut:
    def __init__(self, atoms, name):
        self.atoms, self.name = list(atoms), name
        self._bp = sorted(set(b for a in self.atoms for b in a.bps()))
        # panel width: resolve the fastest oscillation / narrowest bump
        om = max([a.osc() for a in self.atoms] + [1.0])
        self.h = min(0.05, 0.6 / om)

    def f(self, u):
        u = np.asarray(u, float)
        return sum(a.f(u) for a in self.atoms)

    def _edges(self, a, b):
        pts = [a] + [p for p in self._bp if a < p < b] + [b]
        out = [pts[0]]
        for lo, hi in zip(pts[:-1], pts[1:]):
            k = max(1, int(math.ceil((hi - lo) / self.h)))
            out += list(np.linspace(lo, hi, k + 1)[1:])
        return np.array(out)

    def Ft(self, m, n=16):
        """Ft(m) = int_0^m (m - v) f(v) dv, generic quadrature, for scalar or array m."""
        ms = np.atleast_1d(np.asarray(m, float))
        x, w = gl(n)
        res = np.empty(len(ms))
        for i, mm in enumerate(ms):
            if mm <= 0:
                res[i] = 0.0
                continue
            e = self._edges(0.0, mm)
            lo, hi = e[:-1], e[1:]
            h = 0.5 * (hi - lo)
            v = h[:, None] * x[None, :] + (0.5 * (hi + lo))[:, None]
            res[i] = np.sum(h[:, None] * w[None, :] * (mm - v) * self.f(v))
        return res if np.ndim(m) else float(res[0])

    def int_f(self, a, b, n=16):
        if b <= a:
            return 0.0
        x, w = gl(n)
        e = self._edges(a, b)
        lo, hi = e[:-1], e[1:]
        h = 0.5 * (hi - lo)
        v = h[:, None] * x[None, :] + (0.5 * (hi + lo))[:, None]
        return float(np.sum(h[:, None] * w[None, :] * self.f(v)))

    def Ft_grid(self, X, N, n=12):
        """Ft on the uniform grid x_j = j X / N (j = 0..N) by cumulative cell integration: Ft = x I0 - I1."""
        xs = np.linspace(0.0, X, N + 1)
        gx, gw = gl(n)
        I0 = np.zeros(N + 1)
        I1 = np.zeros(N + 1)
        lo, hi = xs[:-1], xs[1:]
        # cells may contain breakpoints: refine each cell into sub-panels at the breakpoints inside it
        c0 = np.zeros(N)
        c1 = np.zeros(N)
        sub = max(1, int(math.ceil((X / N) / self.h)))
        for j in range(N):
            e = [lo[j]] + [p for p in self._bp if lo[j] < p < hi[j]] + [hi[j]]
            for a, b in zip(e[:-1], e[1:]):
                ee = np.linspace(a, b, sub + 1)
                for aa, bb in zip(ee[:-1], ee[1:]):
                    hh = 0.5 * (bb - aa)
                    v = hh * gx + 0.5 * (aa + bb)
                    fv = self.f(v)
                    c0[j] += hh * np.dot(gw, fv)
                    c1[j] += hh * np.dot(gw, v * fv)
        I0[1:] = np.cumsum(c0)
        I1[1:] = np.cumsum(c1)
        return xs, xs * I0 - I1

    def pi(self, q, n=16):
        """pi_f(q) = 8 int_0^{1/2} xi(1-xi) f(xi(1-xi) q) dxi (generic quadrature), scalar or array q."""
        qs = np.atleast_1d(np.asarray(q, float))
        x, w = gl(n)
        res = np.empty(len(qs))
        for i, qq in enumerate(qs):
            if qq <= 0:
                res[i] = (2.0 / 3.0) * float(self.f(np.array([0.0]))[0])
                continue
            # xi-breakpoints where xi(1-xi) qq = b
            xb = [0.5 * (1 - math.sqrt(1 - 4 * b / qq)) for b in self._bp if b < qq / 4]
            pts = [0.0] + sorted(xb) + [0.5]
            # panel width in xi: argument range qq/4 over xi in [0,1/2]; resolve self.h in u
            hx = max(1e-4, min(0.02, self.h / max(qq, 1e-12)))
            edges = [0.0]
            for lo, hi in zip(pts[:-1], pts[1:]):
                k = max(1, int(math.ceil((hi - lo) / hx)))
                edges += list(np.linspace(lo, hi, k + 1)[1:])
            edges = np.array(edges)
            lo, hi = edges[:-1], edges[1:]
            h = 0.5 * (hi - lo)
            xi = h[:, None] * x[None, :] + (0.5 * (hi + lo))[:, None]
            g = xi * (1 - xi)
            res[i] = 8.0 * np.sum(h[:, None] * w[None, :] * g * self.f(g * qq))
        return res if np.ndim(q) else float(res[0])

    def min_pi(self, Q, ngrid=1500):
        """min of pi_f on [0, Q]: dense grid + local refinement (dense sub-grid around the best point)."""
        if Q <= 0:
            v = self.pi(0.0)
            return v, 0.0
        qs = np.unique(np.concatenate([np.linspace(0, Q, ngrid), Q * np.logspace(-8, 0, 200)]))
        ps = self.pi(qs)
        j = int(np.argmin(ps))
        qb, pb = qs[j], ps[j]
        for _ in range(3):
            a = qs[max(j - 1, 0)]
            b = qs[min(j + 1, len(qs) - 1)]
            qs2 = np.linspace(a, b, 41)
            ps2 = self.pi(qs2)
            k = int(np.argmin(ps2))
            if ps2[k] < pb:
                qb, pb = qs2[k], ps2[k]
            qs, ps, j = qs2, ps2, k
        return float(pb), float(qb)

    def __repr__(self):
        return self.name


# ------------------------------------------------------------------------------------------------ V and the lock
def dV(C, t, mp):
    """V(t) - V(m') via Ft sums (equal sums and lengths assumed and checked)."""
    t = np.asarray(t, float)
    mp = np.asarray(mp, float)
    assert len(t) == len(mp)
    assert abs(t.sum() - mp.sum()) <= 1e-12 * max(1.0, t.sum()), (t.sum(), mp.sum())
    return float(np.sum(C.Ft(t)) - np.sum(C.Ft(mp)))


def kernel_K(u, t, mp):
    u = np.asarray(u, float)[..., None]
    return np.sum(np.clip(np.asarray(t)[None, :] - u, 0, None), axis=-1) - \
        np.sum(np.clip(np.asarray(mp)[None, :] - u, 0, None), axis=-1)


def dV_kernel(C, t, mp, n=16):
    """int_0^X f(u) K(u) du with panels split at all entries and breakpoints."""
    X = max(np.max(t), np.max(mp))
    pts = sorted(set([0.0, X] + [float(v) for v in np.r_[t, mp] if 0 < v < X] + [b for b in C._bp if 0 < b < X]))
    x, w = gl(n)
    tot = 0.0
    for lo, hi in zip(pts[:-1], pts[1:]):
        k = max(1, int(math.ceil((hi - lo) / C.h)))
        e = np.linspace(lo, hi, k + 1)
        a, b = e[:-1], e[1:]
        h = 0.5 * (b - a)
        v = h[:, None] * x[None, :] + (0.5 * (a + b))[:, None]
        tot += np.sum(h[:, None] * w[None, :] * C.f(v) * kernel_K(v.ravel(), t, mp).reshape(v.shape))
    return float(tot)


def T_of(x, u):
    x = np.asarray(x, float)
    u = np.asarray(u, float)[..., None]
    return np.sum(np.where(x[None, :] > u, x[None, :], 0.0), axis=-1)


def alpha(u, t, mp):
    return T_of(t, u) - T_of(mp, u)


def abel_mu(s, t, mp, n=24):
    """mu(s) = s^{3/2} (2/pi) int_s^X alpha(u) u^{-2} (u-s)^{-1/2} du, with u = s + r^2."""
    t = np.asarray(t, float)
    mp = np.asarray(mp, float)
    X = max(t.max(), mp.max())
    jumps = sorted(set(float(v) for v in np.r_[t, mp] if v > 0))
    x, w = gl(n)
    out = []
    for ss in np.atleast_1d(s):
        if ss <= 0 or ss >= X:
            out.append(0.0)
            continue
        rb = [0.0] + [math.sqrt(b - ss) for b in jumps if b > ss]
        rb = sorted(set(rb))
        tot = 0.0
        for lo, hi in zip(rb[:-1], rb[1:]):
            h = 0.5 * (hi - lo)
            r = h * x + 0.5 * (hi + lo)
            u = ss + r * r
            tot += h * np.dot(w, 2.0 * alpha(u, t, mp) / (u * u))
        out.append(ss ** 1.5 * (2.0 / PI) * tot)
    return np.array(out)


def lock_integral(C, t, mp, n=24, panels_per=6):
    """int_0^X mu(s) pi_f(4 s) ds, panels split at the entries (mu has square-root kinks there)."""
    t = np.asarray(t, float)
    mp = np.asarray(mp, float)
    X = max(t.max(), mp.max())
    pts = sorted(set([0.0, X] + [float(v) for v in np.r_[t, mp] if 0 < v < X]))
    x, w = gl(n)
    tot = 0.0
    for lo, hi in zip(pts[:-1], pts[1:]):
        # graded panels towards both ends (sqrt behaviour of mu at the jumps)
        e = lo + (hi - lo) * (0.5 - 0.5 * np.cos(np.linspace(0, PI, panels_per + 1)))
        for a, b in zip(e[:-1], e[1:]):
            h = 0.5 * (b - a)
            s = h * x + 0.5 * (a + b)
            tot += h * np.dot(w, abel_mu(s, t, mp) * C.pi(4.0 * s))
    return float(tot)


def K_from_mu(u, t, mp, n=24):
    """int_u^X mu(s) k_{4s}(u) ds, k_{4s}(u) = (u/2) s^{-3/2} (s-u)^{-1/2}; s = u + r^2."""
    t = np.asarray(t, float)
    mp = np.asarray(mp, float)
    X = max(t.max(), mp.max())
    jumps = sorted(set(float(v) for v in np.r_[t, mp] if v > u))
    rb = sorted(set([0.0, math.sqrt(X - u)] + [math.sqrt(b - u) for b in jumps if b < X]))
    x, w = gl(n)
    tot = 0.0
    for lo, hi in zip(rb[:-1], rb[1:]):
        e = np.linspace(lo, hi, 5)
        for a, b in zip(e[:-1], e[1:]):
            h = 0.5 * (b - a)
            r = h * x + 0.5 * (a + b)
            s = u + r * r
            tot += h * np.dot(w, abel_mu(s, t, mp) * (u / 2.0) * s ** -1.5 * 2.0)
    return float(tot)


def tail_dominated(mp, t, tol=1e-13):
    pts = np.unique(np.r_[0.0, np.asarray(t, float), np.asarray(mp, float)])
    us = np.unique(np.r_[pts, 0.5 * (pts[:-1] + pts[1:])])
    return bool(np.all(T_of(mp, us) <= T_of(t, us) + tol))


def majorises(a, b, tol=1e-13):
    a = np.sort(np.asarray(a, float))[::-1]
    b = np.sort(np.asarray(b, float))[::-1]
    n = max(len(a), len(b))
    a = np.r_[a, np.zeros(n - len(a))]
    b = np.r_[b, np.zeros(n - len(b))]
    return bool(np.all(np.cumsum(a) >= np.cumsum(b) - tol))


# ------------------------------------------------------------------------------------------------ matrices
def takagi(H):
    """Takagi values of a complex symmetric matrix = its singular values (descending)."""
    return np.sort(np.linalg.svd(H, compute_uv=False))[::-1]


def haar(rng, n):
    Z = (rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n))) / math.sqrt(2)
    Q, R = np.linalg.qr(Z)
    d = np.diag(R)
    return Q * (d / np.abs(d))


SEESAW = np.diag([0.01, 0.1, 1.0]).astype(complex)
QDEG = np.diag([0.8, 0.9, 1.0]).astype(complex)
NUR = 6   # slot index of nu_R in an 8-slot ordering 2*colour + weak (lepton colour 3, weak up 0): any fixed slot works


def H_D5(F, w=1.0, slot=NUR):
    z = np.zeros(8)
    z[slot] = 1.0
    return w * np.kron(np.outer(z, z), F)


def H_spread(F, S, w=1.0):
    """product configuration S (x) w F, S symmetric 8x8 slot shape."""
    return w * np.kron(S, F)


def m_vec_from_H(H, Lam=1.0):
    s = takagi(H)
    return (s / Lam) ** 2


def mSM(F, M1):
    s = takagi(F)
    return M1 * (s / s[0]) ** 2


def pad(v, n=24):
    v = np.asarray(v, float)
    return np.r_[v, np.zeros(n - len(v))]


def m_fact(Ms):
    return np.concatenate([np.full(8, M / 8.0) for M in Ms])


# ------------------------------------------------------------------------------------------------ minimisation
def minplus(A, B):
    """W(j) = min_{i<=j} A[i] + B[j-i]; returns W, argmin i."""
    N = len(A) - 1
    W = np.full(N + 1, np.inf)
    arg = np.zeros(N + 1, int)
    Brev = B
    for j in range(N + 1):
        vals = A[:j + 1] + Brev[j::-1]
        k = int(np.argmin(vals))
        W[j] = vals[k]
        arg[j] = k
    return W, arg


def dp_min(G, n):
    """global min of sum_{k=1}^n G(x_k) over grid configurations with sum = last grid point.
    G: values on the grid 0..N. Returns (min value, list of grid indices of the n entries)."""
    # binary decomposition of n with stored tables
    tables = {1: (G, None)}
    def get(k):
        if k in tables:
            return tables[k][0]
        a = k // 2
        b = k - a
        A = get(a)
        B = get(b)
        W, arg = minplus(A, B)
        tables[k] = (W, (a, b, arg))
        return W
    W = get(n)
    N = len(G) - 1

    def rec(k, j):
        if k == 1:
            return [j]
        a, b, arg = tables[k][1]
        i = arg[j]
        return rec(a, i) + rec(b, j - i)
    idx = rec(n, N)
    return float(W[N]), idx


def polish(C, m, iters=6):
    """pairwise local polish of sum Ft(m_k) at fixed sum: golden-section on each pair (a, b), a + b fixed."""
    m = np.array(m, float)
    gr = (math.sqrt(5) - 1) / 2
    n = len(m)
    for _ in range(iters):
        changed = False
        for i in range(n):
            for j in range(i + 1, n):
                s = m[i] + m[j]
                if s <= 0:
                    continue
                g = lambda a: C.Ft(a) + C.Ft(s - a)
                cur = g(m[i])
                lo, hi = 0.0, s
                c, d = hi - gr * (hi - lo), lo + gr * (hi - lo)
                fc, fd = g(c), g(d)
                for _k in range(40):
                    if fc < fd:
                        hi, d, fd = d, c, fc
                        c = hi - gr * (hi - lo)
                        fc = g(c)
                    else:
                        lo, c, fc = c, d, fd
                        d = lo + gr * (hi - lo)
                        fd = g(d)
                cands = [(cur, m[i]), (fc, c), (fd, d), (g(0.0), 0.0), (g(s), s)]
                best = min(cands)
                if best[0] < cur - 1e-15 * max(1.0, abs(cur)):
                    m[i], m[j] = best[1], s - best[1]
                    changed = True
        if not changed:
            break
    return m
