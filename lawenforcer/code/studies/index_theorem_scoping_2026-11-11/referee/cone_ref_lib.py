"""Referee library for CONE.md.  Own construction: a truncation is a list of VECTORS, each a triple of functions
(a, b, c) given by its jets at Gauss nodes.  Product spaces, tied spaces, gauge-fixed spaces and spaces with extra
exact gauge directions are all handled the same way.  Nothing is imported from cone_repair.py.

Scalar functions are rational:  p(r) / q(r)^k  with p a Chebyshev series on [r_h, R]  (class RF, exact derivatives).
"""
import os
import pickle
import numpy as np
import scipy.linalg as sla
import sympy as sp
from numpy.polynomial import Chebyshev as Ch
from numpy.polynomial.legendre import leggauss

HERE = os.path.dirname(os.path.abspath(__file__))
_r, _s, _m = sp.symbols('r s m', positive=True)
_A, _B, _B1, _C, _C1, _C2 = sp.symbols('A B B1 C C1 C2')
with open(os.path.join(HERE, 'cone_ref_sym_cache.pkl'), 'rb') as fh:
    _c = pickle.load(fh)
_ns = dict(vars(sp))
_ns.update({'Symbol': lambda n, **k: {'r': _r, 's': _s, 'm': _m, 'A': _A, 'B': _B, 'B1': _B1, 'C': _C, 'C1': _C1, 'C2': _C2}[n]})
K6 = eval(_c['K6'], _ns)
G1 = eval(_c['g1'], _ns)
W2 = eval(_c['W2'], _ns)
WG = eval(_c['wg'], _ns)
K_num = sp.lambdify((_r, _s, _m), K6, 'numpy')
g1_num = sp.lambdify((_r, _s, _m), G1, 'numpy')
W_num = sp.lambdify((_r, _s, _m), W2, 'numpy')
wg_num = sp.lambdify((_r, _s, _m), WG, 'numpy')


class Geom:
    def __init__(self, s, rh, R, nq=240):
        self.s, self.rh, self.R = float(s), float(rh), float(R)
        self.m = rh + s * rh ** 3
        self.P = 4 * np.pi * rh / (1 + 3 * s * rh ** 2)
        self.dom = [rh, R]
        x, w = leggauss(nq)
        self.x = rh + (x + 1) * (R - rh) / 2
        self.w = w * (R - rh) / 2
        self.r = Ch.identity(domain=self.dom)
        self.one = Ch([1.0], domain=self.dom)
        self.q = self.one + s * (self.r ** 2 + self.r * rh + rh ** 2)       # r f = (r - r_h) q
        self.F = 2 * s * self.r ** 3 + self.m                                # r^2 f'
        self.Kx = np.array([np.array(K_num(xx, self.s, self.m), float) for xx in self.x])
        self.Kx = (self.Kx + self.Kx.transpose(0, 2, 1)) / 2
        self.g1x = np.array([np.array(g1_num(xx, self.s, self.m), float) for xx in self.x])
        self.WR = np.array(W_num(self.R, self.s, self.m), float)
        self.WR = (self.WR + self.WR.T) / 2
        self.wgR = np.array(wg_num(self.R, self.s, self.m), float)

    def f(self, x):
        return 1 + self.s * x ** 2 - self.m / x

    def d2I(self):
        """I''_York (G = 1) at the saddle: I(x) = -pi x^2 - P N(R) R sqrt(f_x(R))."""
        xh = sp.symbols('x', positive=True)
        s, rh, R = sp.nsimplify(self.s), sp.nsimplify(self.rh), sp.nsimplify(self.R)
        P = 4 * sp.pi * rh / (1 + 3 * s * rh ** 2)
        NR = sp.sqrt(1 + s * R ** 2 - (rh + s * rh ** 3) / R)
        I = -sp.pi * xh ** 2 - P * NR * R * sp.sqrt(1 + s * R ** 2 - (xh + s * xh ** 3) / R)
        return float(sp.diff(I, xh).subs(xh, rh)), float(sp.diff(I, xh, 2).subs(xh, rh))

    def poly(self, k):
        return Ch.basis(k, domain=self.dom)


class RF:
    """p / q^k."""

    def __init__(self, g, p, k=0):
        self.g, self.p, self.k = g, p, k

    def __call__(self, x):
        return self.p(x) / self.g.q(x) ** self.k

    def deriv(self):
        if self.k == 0:
            return RF(self.g, self.p.deriv(), 0)
        return RF(self.g, self.p.deriv() * self.g.q - self.k * self.p * self.g.q.deriv(), self.k + 1)


def zero(g):
    return RF(g, Ch([0.0], domain=g.dom), 0)


class Gen:
    """A general scalar function given by callables for the value and first two derivatives."""

    def __init__(self, f0, f1, f2):
        self.fs = (f0, f1, f2)

    def __call__(self, x):
        return self.fs[0](x)

    def deriv(self):
        return Gen(self.fs[1], self.fs[2], None)


class Space:
    """A list of vectors (a, b, c)."""

    def __init__(self, g):
        self.g = g
        self.cols = {k: [] for k in ('a', 'b', 'b1', 'c', 'c1', 'c2')}
        self.end = {k: [] for k in ('bR', 'c1R', 'ah', 'bh', 'ch', 'aR', 'cR')}
        self.kind = []

    def add(self, a, b, c, kind=''):
        g = self.g
        x = g.x
        b1 = b.deriv()
        c1 = c.deriv()
        c2 = c1.deriv()
        for k, fn in (('a', a), ('b', b), ('b1', b1), ('c', c), ('c1', c1), ('c2', c2)):
            self.cols[k].append(np.asarray(fn(x), float) * np.ones_like(x))
        R, rh = np.array([g.R]), np.array([g.rh])
        self.end['bR'].append(float(b(R)[0] if np.ndim(b(R)) else b(R)))
        self.end['c1R'].append(float(np.ravel(c1(R))[0]))
        self.end['ah'].append(float(np.ravel(a(rh))[0]))
        self.end['bh'].append(float(np.ravel(b(rh))[0]))
        self.end['ch'].append(float(np.ravel(c(rh))[0]))
        self.end['aR'].append(float(np.ravel(a(R))[0]))
        self.end['cR'].append(float(np.ravel(c(R))[0]))
        self.kind.append(kind)

    def gauge(self, eta, kind='w', wall2=False):
        """xi = r (r - r_h)(r - R) eta  (times (r - R) again if wall2):  a = xi f'/f, b = 2 xi' - xi f'/f, c = 2 xi/r."""
        g = self.g
        e = eta * (g.r - g.R) if wall2 else eta
        xi = g.r * (g.r - g.rh) * (g.r - g.R) * e
        a = RF(g, (g.r - g.R) * e * g.F, 1)
        b = RF(g, 2 * xi.deriv() * g.q - (g.r - g.R) * e * g.F, 1)
        c = RF(g, 2 * (g.r - g.rh) * (g.r - g.R) * e, 0)
        self.add(a, b, c, kind)

    def finish(self):
        self.J = [np.array(self.cols[k]).T for k in ('a', 'b', 'b1', 'c', 'c1', 'c2')]
        self.E = {k: np.array(v) for k, v in self.end.items()}
        self.n = self.J[0].shape[1]
        self.kind = np.array(self.kind)
        assert np.max(np.abs(self.E['aR'])) < 1e-9 and np.max(np.abs(self.E['cR'])) < 1e-9, 'Dirichlet data violated'
        return self

    def Q(self):
        g = self.g
        Q = np.zeros((self.n, self.n))
        for i in range(6):
            for j in range(6):
                if np.any(g.Kx[:, i, j]):
                    Q += self.J[i].T @ ((g.w * g.Kx[:, i, j])[:, None] * self.J[j])
        rows = [self.E['bR'], self.E['c1R']]
        for i in range(2):
            for j in range(2):
                Q += g.WR[i, j] * np.outer(rows[i], rows[j])
        return g.P * (Q + Q.T) / 2

    def lin(self):
        """First-order part of the action: (bulk + wall, bolt)."""
        g = self.g
        l = sum((g.w * g.g1x[:, i]) @ self.J[i] for i in range(6)) + g.wgR[0] * self.E['bR'] + g.wgR[1] * self.E['c1R']
        return g.P * l, -np.pi * g.rh ** 2 * self.E['ch']

    def G(self, alpha):
        lam = alpha / 2
        a, b, c = self.J[0], self.J[1], self.J[3]
        tr = a + b + 2 * c
        wr = (self.g.w * self.g.x ** 2)[:, None]
        return a.T @ (wr * a) + b.T @ (wr * b) + 2 * c.T @ (wr * c) + lam * tr.T @ (wr * tr)

    def idx(self, *kinds):
        return np.array([i for i, k in enumerate(self.kind) if k in kinds], int)


def inertia(M, tol=1e-9):
    w = np.linalg.eigvalsh((M + M.T) / 2)
    sc = np.max(np.abs(w)) if len(w) else 1.0
    return int(np.sum(w > tol * sc)), int(np.sum(w < -tol * sc)), int(np.sum(np.abs(w) <= tol * sc))


def orth(M, rcond=1e-11):
    return sla.orth(M, rcond=rcond)


def analyse(S, alphas=(-0.55, -1.2, -1.9), tied=False, verbose=False, tol=1e-9, extra_constraint=None):
    """S: finished Space with kinds 'a' (pure lapse), 'y' (anything else), 'w' (exact gauge directions).
    tied: restrict to a_h = b_h.  Returns the canonical data and the LMS data.

    Canonical contour (lapse imaginary):  A = pure-lapse vectors of the (possibly tied) space.  Admissible iff
    the form on A^perp_Q (the constraint surface) is positive definite modulo (A + W + radical):  equivalently
    neg(Q) = rank Q(A, .) and null(Q) = dim W.
    LMS: slice = G-orthogonal complement of W in the space; pencil (Q, G) on it."""
    Q = S.Q()
    n = S.n
    iw = S.idx('w')
    ia = S.idx('a')
    Bsp = np.eye(n)
    if tied:
        t = (S.E['ah'] - S.E['bh'])[None, :]
        Bsp = sla.null_space(t)
    if extra_constraint is not None:
        Bsp = Bsp @ sla.null_space(extra_constraint @ Bsp)
    Wm = np.eye(n)[:, iw]
    gres = np.linalg.norm(Q @ Wm, 2) / (np.linalg.norm(Q, 2) * max(np.linalg.norm(Wm, 2), 1e-300)) if len(iw) else 0.0
    # pure-lapse subspace of the space: combos of 'a' vectors lying in Bsp
    Am = np.eye(n)[:, ia]
    if tied:
        Am = Am @ sla.null_space((S.E['ah'][ia])[None, :])
    Qs = Bsp.T @ Q @ Bsp
    pQ, nQ, zQ = inertia(Qs, tol)
    # coordinates of A and W in Bsp
    cA = np.linalg.lstsq(Bsp, Am, rcond=None)[0]
    cW = np.linalg.lstsq(Bsp, Wm, rcond=None)[0] if len(iw) else np.zeros((Bsp.shape[1], 0))
    QA = cA.T @ Qs
    rankC = np.linalg.matrix_rank(QA, tol=1e-10 * np.linalg.norm(Qs, 2) * max(np.linalg.norm(cA, 2), 1e-300))
    lapse_block = np.abs(cA.T @ Qs @ cA).max() / np.abs(Qs).max()
    # constraint surface modulo (A + W): eigenvalues of the form against the L2 norm (G at alpha = 0) of the y-parts
    Z = sla.null_space(QA, rcond=1e-10)                      # A^perp in Bsp coordinates
    G0 = Bsp.T @ S.G(0.0) @ Bsp
    b_, c_ = S.J[1] @ Bsp, S.J[3] @ Bsp
    wr = (S.g.w * S.g.x ** 2)[:, None]
    G0y = b_.T @ (wr * b_) + 2 * c_.T @ (wr * c_)            # L2 norm of the (b, c) part
    Zc = Z @ sla.null_space((cA.T @ G0) @ Z, rcond=1e-10) if cA.shape[1] else Z      # Z / A
    St = sla.null_space((cW.T @ G0y) @ Zc, rcond=1e-10) if cW.shape[1] else np.eye(Zc.shape[1])
    Zs = Zc @ St
    ev = np.sort(sla.eigh(Zs.T @ Qs @ Zs, Zs.T @ G0y @ Zs, eigvals_only=True)) if Zs.shape[1] else np.array([])
    can_ok = bool(len(ev) > 0 and ev.min() > 1e-8 * max(1.0, np.abs(ev).max())) and rankC == cA.shape[1]   # judged on V/W: all lapse directions pair, form > 0 on the constraint surface
    out = dict(n=Bsp.shape[1], nW=len(iw), nA=cA.shape[1], gres=gres, inertiaQ=(pQ, nQ, zQ), rankC=rankC, ker=Zs.shape[1],
               ev=ev, can_ok=can_ok, lapse_block=lapse_block, lms=[], Zs=Bsp @ Zs)
    for alpha in alphas:
        Gm = Bsp.T @ S.G(alpha) @ Bsp
        Sb = sla.null_space(cW.T @ Gm, rcond=1e-12) if len(iw) else np.eye(Bsp.shape[1])
        Qv, Gv = Sb.T @ Qs @ Sb, Sb.T @ Gm @ Sb
        gp, gn, gz = inertia(Gv, tol)
        qp, qn, qz = inertia(Qv, tol)
        mu = sla.eig(Qv, Gv, right=False)
        fin = np.isfinite(mu)
        ninf = int(np.sum(~fin))
        mu = mu[fin]
        sc = np.median(np.abs(mu)) if len(mu) else 1.0
        nbad = int(np.sum(mu.real <= 1e-9 * sc))
        ncplx = int(np.sum(np.abs(mu.imag) > 1e-7 * np.abs(mu)))
        gWn = inertia(cW.T @ Gm @ cW, tol) if len(iw) else (0, 0, 0)
        out['lms'].append(dict(alpha=alpha, nbad=nbad, ncplx=ncplx, gneg=gn, gzero=gz, qneg=qn, qzero=qz, ninf=ninf,
                               low=np.sort(mu.real)[:3], GW=gWn, mu=mu, dim=Sb.shape[1]))
    return out


def line(tag, o):
    return '%s dim %d (A %d, W %d); gauge res %.0e; inertia Q %s; rank C %d; constraint surface mod (A+W): dim %d, eig [%s]; canonical %s | LMS ' % (
        tag, o['n'], o['nA'], o['nW'], o['gres'], o['inertiaQ'], o['rankC'], o['ker'], ' '.join('%.4g' % v for v in o['ev'][:6]),
        'ADMISSIBLE' if o['can_ok'] else 'no') + '  '.join(
        '[%.2f: bad %d cplx %d Gneg %d Qneg %d Gzero %d GW %s low %s]' % (
            l['alpha'], l['nbad'], l['ncplx'], l['gneg'], l['qneg'], l['gzero'], l['GW'][:2], ' '.join('%.4g' % v for v in l['low'][:2])) for l in o['lms'])


# ------------------------------------------------------------------ standard constructions
def product_space(g, da, db, dc, bwall=False, aq=True, bq=True, n_gauge=None, deg_gauge=None, wall2=None):
    """a = (r-R) p_a / q,  b = p_b/q  (or (r-R) p_b/q if bwall),  c = (r-R) p_c;  exact gauge directions that fit.
    Gauge directions are expressed inside the product basis (so the space stays a product)."""
    S = Space(g)
    z = zero(g)
    for k in range(da + 1):
        S.add(RF(g, (g.r - g.R) * g.poly(k), 1 if aq else 0), z, z, 'a')
    for k in range(db + 1):
        p = g.poly(k) * ((g.r - g.R) if bwall else g.one)
        S.add(z, RF(g, p, 1 if bq else 0), z, 'y')
    for k in range(dc + 1):
        S.add(z, z, RF(g, (g.r - g.R) * g.poly(k), 0), 'y')
    return S.finish()


def gauge_coeffs_in_product(g, S, da, db, dc, bwall=False, kmax=60):
    """Coefficient vectors (in the product basis of product_space with aq = bq = True) of the gauge directions that fit."""
    out = []
    for k in range(kmax):
        et = g.poly(k)
        e = et * (g.r - g.R) if bwall else et
        xi = g.r * (g.r - g.rh) * (g.r - g.R) * e
        pa = e * g.F                                     # a = (r-R) pa / q
        pb = 2 * xi.deriv() * g.q - (g.r - g.R) * e * g.F
        if bwall:
            pb, rem = divmod(pb, g.r - g.R)
            if np.max(np.abs(rem.coef)) > 1e-9 * np.max(np.abs(pb.coef)):
                break
        pc = 2 * (g.r - g.rh) * e
        v = []
        ok = True
        for d, pp in ((da, pa), (db, pb), (dc, pc)):
            co = np.zeros(d + 1)
            cc = pp.coef
            if len(cc) > d + 1 and np.max(np.abs(cc[d + 1:])) > 1e-11 * np.max(np.abs(cc)):
                ok = False
                break
            cc = cc[:d + 1]
            co[:len(cc)] = cc
            v.append(co)
        if not ok:
            break
        out.append(np.concatenate(v))
    return np.array(out).T if out else np.zeros((da + db + dc + 3, 0))


class Wrapped:
    """A Space-like object: a linear image  basis = S-basis @ T  with kinds given."""

    def __init__(self, S, T, kinds):
        self.g = S.g
        self.J = [j @ T for j in S.J]
        self.E = {k: v @ T for k, v in S.E.items()}
        self.n = T.shape[1]
        self.kind = np.array(kinds)
        self._S, self._T = S, T

    def Q(self):
        return self._T.T @ self._S.Q() @ self._T

    def G(self, alpha):
        return self._T.T @ self._S.G(alpha) @ self._T

    def lin(self):
        a, b = self._S.lin()
        return a @ self._T, b @ self._T

    def idx(self, *kinds):
        return np.array([i for i, k in enumerate(self.kind) if k in kinds], int)


def product_with_gauge(g, da, db, dc, bwall=False):
    """The note's kind of truncation: product space, with a basis change so that the exact gauge directions that fit
    are explicit basis vectors of kind 'w'."""
    S = product_space(g, da, db, dc, bwall=bwall)
    Wc = gauge_coeffs_in_product(g, S, da, db, dc, bwall=bwall)
    n = S.n
    nw = Wc.shape[1]
    # complement: keep all 'a' vectors, complete the y block
    ia = S.idx('a')
    T = [np.eye(n)[:, ia]]
    kinds = ['a'] * len(ia)
    if nw:
        T.append(Wc)
        kinds += ['w'] * nw
        comp = sla.null_space(np.hstack([np.eye(n)[:, ia], Wc]).T)
    else:
        comp = sla.null_space(np.eye(n)[:, ia].T)
    T.append(comp)
    kinds += ['y'] * comp.shape[1]
    return Wrapped(S, np.hstack(T), kinds), S, Wc
