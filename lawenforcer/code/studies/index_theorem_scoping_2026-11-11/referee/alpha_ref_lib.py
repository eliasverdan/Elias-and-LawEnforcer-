"""Referee library for ALPHA.md.  Own code; nothing imported from the author's scripts.

Geometry f = 1 + s r^2 - m/r, bolt r_h, wall R.  Perturbations N^2 = f(1+a), h^2 = (1+b)/f, rho^2 = r^2(1+c).
A field is a dict of arrays on the quadrature nodes: a, b, c, bp (b'), cp (c'), cpp (c''), plus the wall values
bR, cpR and the bolt values (only used for the first-order check).
DeWitt metric G = int r^2 [a^2 + b^2 + 2c^2 + lam (a+b+2c)^2] dr = G0 + lam G1.
Q: second-order part of the cone-inclusive action of CONE.md section 1, derived here symbolically from
   I = -pi rho(r_h)^2 - (P/4) int N H dr - P [N rho rho'/h]_R.
"""
import os
import pickle
import numpy as np
import sympy as sp
from numpy.polynomial import legendre as Lg
from numpy.polynomial.legendre import leggauss

HERE = os.path.dirname(os.path.abspath(__file__))
JET = ('a', 'b', 'c', 'bp', 'cp', 'cpp')


def second_order_density():
    """Returns (L1 coefficients, K matrix) as lambdified functions of (r, s, f, f'): the first- and second-order parts
    of N*H in the jet (a, b, c, b', c', c'')."""
    cache = os.path.join(HERE, 'alpha_ref_sym_cache.pkl')
    r, s, e = sp.symbols('r s epsilon')
    F0, F1 = sp.symbols('F0 F1', positive=True)          # f and f' as independent positive symbols
    js = sp.symbols('a b c bp cp cpp')
    if os.path.exists(cache):
        with open(cache, 'rb') as fh:
            L1, K = pickle.load(fh)
    else:
        a = sp.Function('a')(r); b = sp.Function('b')(r); c = sp.Function('c')(r)
        f = sp.Function('f')(r)
        N = sp.sqrt(f * (1 + e * a))
        h = sp.sqrt((1 + e * b) / f)
        rho = r * sp.sqrt(1 + e * c)
        H = (-4 * rho * sp.diff(rho, r, 2) / h + 4 * sp.diff(h, r) * rho * sp.diff(rho, r) / h ** 2
             - 2 * sp.diff(rho, r) ** 2 / h + 2 * h + 6 * s * h * rho ** 2)
        dens = N * H
        rep = [(sp.diff(c, r, 2), js[5]), (sp.diff(c, r), js[4]), (sp.diff(b, r), js[3]), (a, js[0]), (b, js[1]), (c, js[2]),
               (sp.diff(f, r), F1), (f, F0)]
        d0 = sp.simplify(dens.subs(e, 0).doit().subs(rep))
        # background: N H = 2 [1 + 3 s r^2 - f - r f'], zero on f = 1 + s r^2 - m/r
        assert sp.simplify(d0 - 2 * (1 + 3 * s * r ** 2 - F0 - r * F1)) == 0, d0
        d1 = sp.diff(dens, e).subs(e, 0).doit().subs(rep)
        d2 = (sp.diff(dens, e, 2).subs(e, 0).doit() / 2).subs(rep)
        d1 = sp.expand(sp.simplify(d1)); d2 = sp.expand(sp.simplify(d2))
        L1 = [sp.simplify(sp.diff(d1, j)) for j in js]
        K = sp.zeros(6, 6)
        for i in range(6):
            for j in range(6):
                K[i, j] = sp.simplify(sp.diff(d2, js[i], js[j]) / 2)
        assert sp.simplify(sp.expand(d2 - sum(K[i, j] * js[i] * js[j] for i in range(6) for j in range(6)))) == 0
        with open(cache, 'wb') as fh:
            pickle.dump((L1, K), fh)
    L1f = [sp.lambdify((r, s, F0, F1), x_, 'numpy') for x_ in L1]
    Kf = [[sp.lambdify((r, s, F0, F1), K[i, j], 'numpy') for j in range(6)] for i in range(6)]
    return (L1, K), (L1f, Kf)


class Geo:
    def __init__(self, s, rh, R, nq=700, power=5):
        self.s, self.rh, self.R = float(s), float(rh), float(R)
        self.m = rh + s * rh ** 3
        self.L = R - rh
        t, w = leggauss(nq)
        t = (t + 1) / 2; w = w / 2
        self.t = t
        self.x = self.L * t ** power
        self.wr = w * self.L * power * t ** (power - 1)
        self.r = rh + self.x
        r = self.r
        self.q = 1 + s * (r ** 2 + r * rh + rh ** 2)
        self.f = self.x * self.q / r                          # no cancellation at the bolt
        self.fp = 2 * s * r + self.m / r ** 2
        self.fpp = 2 * s - 2 * self.m / r ** 3
        self.F = self.fp / self.f
        self.Fp = self.fpp / self.f - self.F ** 2
        self.kappa = (1 + 3 * s * rh ** 2) / rh               # f'(r_h)
        self.P = 4 * np.pi / self.kappa
        self.fR = 1 + s * R ** 2 - self.m / R
        self.lnx = np.log(self.x / self.L)
        self.stable = None

    # ---- function families on the nodes: value, first and second r-derivative --------------------------------
    def leg(self, k):
        c = np.zeros(k + 1); c[k] = 1
        z = (2 * self.r - self.rh - self.R) / self.L
        j = 2 / self.L
        return Lg.legval(z, c), j * Lg.legval(z, Lg.legder(c)), j * j * Lg.legval(z, Lg.legder(c, 2))

    def leg_at(self, k, rr):
        c = np.zeros(k + 1); c[k] = 1
        z = (2 * rr - self.rh - self.R) / self.L
        j = 2 / self.L
        return Lg.legval(z, c), j * Lg.legval(z, Lg.legder(c))

    def wfun(self, kind, k, par=None):
        """gauge profile w and w', w''.  kinds: 'poly' (Legendre k), 'log' (ln(x/L)^j * Legendre k, par = j),
        'pow' ((x/L)^sigma * Legendre k, par = sigma)."""
        T, T1, T2 = self.leg(k)
        x, l = self.x, self.lnx
        if kind == 'poly':
            return T, T1, T2
        if kind == 'log':
            j = par
            e0 = l ** j
            e1 = j * l ** (j - 1) / x
            e2 = (j * (j - 1) * l ** (j - 2) if j >= 2 else 0.0) / x ** 2 - j * l ** (j - 1) / x ** 2
        elif kind == 'pow':
            sg = par
            e0 = (x / self.L) ** sg
            e1 = sg * e0 / x
            e2 = sg * (sg - 1) * e0 / x ** 2
        else:
            raise ValueError(kind)
        return e0 * T, e1 * T + e0 * T1, e2 * T + 2 * e1 * T1 + e0 * T2

    # ---- fields -------------------------------------------------------------------------------------------------
    def field(self, a=None, b=None, c=None, bp=None, cp=None, cpp=None, bR=0.0, cpR=0.0, ch=0.0):
        z = np.zeros_like(self.r)
        return dict(a=z if a is None else a, b=z if b is None else b, c=z if c is None else c,
                    bp=z if bp is None else bp, cp=z if cp is None else cp, cpp=z if cpp is None else cpp,
                    bR=bR, cpR=cpR, ch=ch)

    def S(self, n, extra=()):
        """S = (r - R) * Legendre_k, k <= n, as triples (S, S', S'') with wall slope and bolt value;
        extra: list of eps -> (r - R) exp(-x/(eps L))."""
        out = []
        r, R = self.r, self.R
        for k in range(n + 1):
            T, T1, T2 = self.leg(k)
            TR, _ = self.leg_at(k, R)
            Th, _ = self.leg_at(k, self.rh)
            out.append(((r - R) * T, T + (r - R) * T1, 2 * T1 + (r - R) * T2, TR, (self.rh - R) * Th))
        for eps in extra:
            d = 1 / (eps * self.L)
            E = np.exp(-self.x * d)
            out.append(((r - R) * E, E - d * (r - R) * E, -2 * d * E + d * d * (r - R) * E, np.exp(-self.L * d), self.rh - R))
        return out

    def orthS(self, Sx, cut=1e-12):
        """L2(r^2 dr)-orthonormal basis of span S (same linear map applied to derivatives and end values)."""
        A = np.array([sx[0] for sx in Sx])
        Gm = (A * (self.wr * self.r ** 2)) @ A.T
        dd = np.sqrt(np.diag(Gm))
        w, V = np.linalg.eigh(Gm / np.outer(dd, dd))
        keep = w > cut * w.max()
        Tm = (V[:, keep] / np.sqrt(w[keep])) / dd[:, None]
        out = []
        for j in range(Tm.shape[1]):
            out.append(tuple(sum(Tm[i, j] * Sx[i][c] for i in range(len(Sx))) for c in range(5)))
        return out

    def low(self, n, extra=(), york=True, orth=False, Sx=None):
        """ISO family: {(a,0,0)} + {(0,phi,phi)} + York's tangent.  Returns fields and theta = (a - b)(r_h)."""
        vecs, theta = [], []
        if Sx is None:
            Sx = self.S(n, extra)
        if orth:
            Sx = self.orthS(Sx)
        for (S0, S1, S2, sR, Sh) in Sx:
            vecs.append(self.field(a=S0)); theta.append(Sh)
        for (S0, S1, S2, sR, Sh) in Sx:
            vecs.append(self.field(b=S0, c=S0, bp=S1, cp=S1, cpp=S2, bR=0.0, cpR=sR, ch=Sh)); theta.append(-Sh)
        if york:
            v, bh = self.york()
            vecs.append(v); theta.append(-bh)
        return vecs, np.array(theta)

    def york(self):
        """c = (R - r)/L and b the regular solution of the constraint: r f b = int_{r_h}^r [R - 4r' - 4 s r'^3 + 5m/2] dr'/L
        (the form is checked against the symbolic constraint in alpha_ref_2_Q.py, not assumed)."""
        r, R, rh, s, m, L, x = self.r, self.R, self.rh, self.s, self.m, self.L, self.x
        # (r^2 - rh^2) = x (r + rh), (r^4 - rh^4) = x (r + rh)(r^2 + rh^2): divide by x analytically
        Iox = (R - 2 * (r + rh) - s * (r + rh) * (r ** 2 + rh ** 2) + 2.5 * m) / L
        b = Iox / self.q
        # derivative of b: b = I/(r f), (r f)' = f + r f'
        dI = (R - 4 * r - 4 * s * r ** 3 + 2.5 * m) / L
        bp = (dI - b * (self.f + r * self.fp)) / (r * self.f)
        # near the bolt the last line loses digits; replace by the analytic derivative of Iox/q
        dIox = (-2 - s * ((r ** 2 + rh ** 2) + (r + rh) * 2 * r)) / L
        dq = s * (2 * r + rh)
        bp = (dIox - b * dq) / self.q
        bh = (R - 4 * rh - 4 * s * rh ** 3 + 2.5 * m) / (L * (1 + 3 * s * rh ** 2))
        qR = 1 + s * (R ** 2 + R * rh + rh ** 2)
        bR = (R - 2 * (R + rh) - s * (R + rh) * (R ** 2 + rh ** 2) + 2.5 * m) / L / qR
        c = (R - r) / L
        return self.field(b=b, c=c, bp=bp, cp=-np.ones_like(r) / L, bR=bR, cpR=-1 / L, ch=1.0), bh

    def gauge(self, kind, k, par=None):
        """xi = r (r - r_h)(r - R) w :  (a, b, c) = (xi f'/f, 2 xi' - xi f'/f, 2 xi/r)."""
        r, R, rh = self.r, self.R, self.rh
        w, w1, w2 = self.wfun(kind, k, par)
        x = self.x                                            # never r - rh: it is zero in floating point near the bolt
        p = r * x * (r - R)
        p1 = x * (r - R) + r * (r - R) + r * x
        p2 = 2 * (r - R) + 2 * x + 2 * r
        xi = p * w
        xi1 = p1 * w + p * w1
        xi2 = p2 * w + 2 * p1 * w1 + p * w2
        # xi F with F = f'/f = fp r /(x q):  xi F = r (r - R) w fp r / q   (regular form)
        xiF = r * (r - R) * w * self.fp * r / self.q
        a = xiF
        b = 2 * xi1 - xiF
        c = 2 * xi / r
        bp = 2 * xi2 - xi1 * self.F - xi * self.Fp
        cp = 2 * xi1 / r - 2 * xi / r ** 2
        cpp = 2 * xi2 / r - 4 * xi1 / r ** 2 + 4 * xi / r ** 3
        # wall: xi(R) = 0, xi'(R) = R (R - rh) w(R); b(R) = 2 xi'(R), c'(R) = 2 xi'(R)/R
        if kind == 'poly':
            wR = self.leg_at(k, R)[0]
        elif kind == 'log':
            wR = 0.0
        else:
            wR = self.leg_at(k, R)[0]
        x1R = R * (R - rh) * wR
        return self.field(a=a, b=b, c=c, bp=bp, cp=cp, cpp=cpp, bR=2 * x1R, cpR=2 * x1R / R, ch=0.0)

    def gauges(self, M=0, logs=(), pows=()):
        """logs: list of (j, K) -> ln^j * Legendre_k, k < K;  pows: list of (sigma, K)."""
        out = [self.gauge('poly', k) for k in range(M)]
        for (j, K) in logs:
            out += [self.gauge('log', k, j) for k in range(K)]
        for (sg, K) in pows:
            out += [self.gauge('pow', k, sg) for k in range(K)]
        return out

    # ---- forms ---------------------------------------------------------------------------------------------------
    def gram01(self, U, V):
        wr = self.wr * self.r ** 2
        A = np.array([u['a'] for u in U]); B = np.array([u['b'] for u in U]); C = np.array([u['c'] for u in U])
        A2 = np.array([u['a'] for u in V]); B2 = np.array([u['b'] for u in V]); C2 = np.array([u['c'] for u in V])
        G0 = (A * wr) @ A2.T + (B * wr) @ B2.T + 2 * (C * wr) @ C2.T
        tr, tr2 = A + B + 2 * C, A2 + B2 + 2 * C2
        return G0, (tr * wr) @ tr2.T

    def Qform(self, U, V, Kf):
        """Q(u, v) = -(P/4) int J_u^T K J_v dr - P f(R) R [ (3/8) b_u b_v - (R/8)(c'_u b_v + c'_v b_u) ]_R."""
        r, s, m = self.r, self.s, self.m
        JU = [np.array([u[j] for u in U]) for j in JET]
        JV = [np.array([v[j] for v in V]) for j in JET]
        out = np.zeros((len(U), len(V)))
        for i in range(6):
            for j in range(6):
                kij = Kf[i][j](r, s, self.f, self.fp)
                if np.isscalar(kij):
                    if kij == 0:
                        continue
                    kij = kij * np.ones_like(r)
                out += (JU[i] * (kij * self.wr)) @ JV[j].T
        out *= -self.P / 4
        bU = np.array([u['bR'] for u in U]); bV = np.array([v['bR'] for v in V])
        cU = np.array([u['cpR'] for u in U]); cV = np.array([v['cpR'] for v in V])
        R = self.R
        out += -self.P * self.fR * R * (0.375 * np.outer(bU, bV) - (R / 8) * (np.outer(cU, bV) + np.outer(bU, cV)))
        return out

    def first_order(self, U, L1f):
        r, s, m = self.r, self.s, self.m
        out = np.zeros(len(U))
        for j, name in enumerate(JET):
            cj = L1f[j](r, s, self.f, self.fp)
            if np.isscalar(cj):
                cj = cj * np.ones_like(r)
            out += np.array([u[name] for u in U]) @ (cj * self.wr)
        out *= -self.P / 4
        R = self.R
        out += -self.P * self.fR * R * np.array([R * u['cpR'] / 2 - u['bR'] / 2 for u in U])
        out += -np.pi * self.rh ** 2 * np.array([u['ch'] for u in U])
        return out


def combine(W, Tm):
    keys = list(JET) + ['bR', 'cpR', 'ch']
    out = []
    for j in range(Tm.shape[1]):
        out.append({k: sum(Tm[i, j] * W[i][k] for i in range(len(W))) for k in keys})
    return out


def orthonormalise(geo, W, cut=1e-11, lam=None):
    """Basis of span W orthonormal for the L2 form G0 (lam None) or for G at the given lam; directions with relative
    eigenvalue below cut dropped."""
    G0, G1 = geo.gram01(W, W)
    Gm = G0 if lam is None else G0 + lam * G1
    d = np.sqrt(np.diag(Gm))
    w, V = np.linalg.eigh(Gm / np.outer(d, d))
    keep = w > cut * w.max()
    Tm = (V[:, keep] / np.sqrt(w[keep])) / d[:, None]
    return combine(W, Tm)


def inertia(Mat, tol=1e-9):
    w = np.linalg.eigvalsh((Mat + Mat.T) / 2)
    sc = np.abs(w).max()
    return int(np.sum(w < -tol * sc)), int(np.sum(np.abs(w) <= tol * sc)), int(np.sum(w > tol * sc)), w


class Reducer:
    """G_red(lam) = Gee - Gew Gww^{-1} Gwe with all Gram blocks precomputed as G0 + lam G1."""
    def __init__(self, geo, E0, W):
        self.ee = geo.gram01(E0, E0)
        self.have = len(W) > 0
        if self.have:
            self.ww = geo.gram01(W, W)
            self.ew = geo.gram01(E0, W)

    def red(self, lam):
        Gee = self.ee[0] + lam * self.ee[1]
        if not self.have:
            return Gee, np.inf
        Gww = self.ww[0] + lam * self.ww[1]
        Gew = self.ew[0] + lam * self.ew[1]
        Gww = (Gww + Gww.T) / 2
        wmin = np.linalg.eigvalsh(Gww).min()
        return Gee - Gew @ np.linalg.solve(Gww, Gew.T), wmin


GEOMS = [(0, 1.0, 1.2), (0, 1.0, 2.0), (1, 1.0, 4.0), (1, 0.3, 1.0)]


def tag(g):
    return '%s rh=%.2f R=%.2f' % ('AdS ' if g[0] else 'flat', g[1], g[2])
