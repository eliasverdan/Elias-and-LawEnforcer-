"""The Liu-Marolf-Santos (LMS) rule of thumb for Lambda > 0 (15 Oct 2026).

Extends LMS (arXiv:2310.08555) to positive cosmological constant: the round sphere S^n mode by mode, and Euclidean
de Sitter / Schwarzschild-de Sitter static-patch cavities with Dirichlet walls. Run
    python lms_lambda_positive_checks.py            (all sections)
    python lms_lambda_positive_checks.py S V        (selected sections: S sphere, V validation, C cavities, A l=1 sector)
Every check prints PASS or FAIL and a tag: [symbolic], [exact], [numerical].

Conventions.
  G_lam(h,h') = tr(g^-1 h g^-1 h') + lam tr(g^-1 h) tr(g^-1 h'); LMS use alpha = 2 lam and d = n.
  Units 32 pi G = 1. Norm N(h) = int sqrt(g) G_lam(h,h). Hessian Hess(h) = second variation of
  I_E = -(1/16 pi G) int sqrt(g)(R - 2 Lambda) - (1/8 pi G) oint K, i.e. 2 x the second-order term; Hess = (h, L h)_lam
  defines the LMS fluctuation operator L (their normalisation: AdS d = 4 at alpha = -2 gives 2 y_+^2, see V4).
  LMS gauge term K(h) = int |P^dag h|^2 with P^dag h = -2(div h + lam d tr h); slice W^perp: P^dag h = 0.
  Gauge operator G = P^dag P, (xi, G xi) = N(L_xi g). Physical modes: eigenvalues of (Hess + beta K, N) that do not
  move with beta. Rule (LMS Sec. 2.2): rotate negative-norm modes; a mode is unstable iff Re mu < 0.
  Index Delta_I = #{mu < 0, N > 0} - #{mu < 0, N < 0} - n_-(W) (complex pairs contribute 0): the number of
  negative directions of the gauge-invariant real Hessian relative to the ultralocal rotation of the trace
  (Ivo-Maldacena-Sun's procedure I); Z ~ (-i)^Delta_I |Z| with 1/G -> (1 - i eps)/|G| (IMS convention).
  Background f = 1 + s r^2/ell^2 - mu/r^(n-3) (s = -1 de Sitter, +1 AdS, 0 flat), ell = 1 unless stated.
"""
import itertools
import math
import sys
import time
from fractions import Fraction as Fr

import numpy as np
import scipy.linalg as sla
import scipy.optimize as so
import sympy as sp

RESULTS = []
SECTION_COUNTS = {}
_CURRENT = ["-"]


def report(name, ok, detail=""):
    RESULTS.append(bool(ok))
    SECTION_COUNTS.setdefault(_CURRENT[0], [0, 0])
    SECTION_COUNTS[_CURRENT[0]][0 if ok else 1] += 1
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   {detail}" if detail else ""), flush=True)


def section(tag, title):
    _CURRENT[0] = tag
    print("\n" + "=" * 110 + f"\n{tag}. {title}\n" + "=" * 110, flush=True)


def note(text):
    print("       " + text, flush=True)


# =============================================================================================== symbolic engine

r = sp.Symbol('r', positive=True)
tau = sp.Symbol('tau', real=True)
fF = sp.Function('f')
lam_s, Lam_s = sp.symbols('lam Lam')


def sphere_coords(k):
    th = sp.symbols(f'th0:{k}', real=True)
    gs, w = [], sp.Integer(1)
    for i in range(k):
        gs.append(w)
        w = w * sp.sin(th[i]) ** 2
    return list(th), gs


def christoffel(g, X):
    n = len(X)
    gi = g.inv()
    return [[[sp.simplify(sum(gi[a, e] * (sp.diff(g[e, b], X[c]) + sp.diff(g[e, c], X[b]) - sp.diff(g[b, c], X[e]))
                              for e in range(n)) / 2) for c in range(n)] for b in range(n)] for a in range(n)]


def ricci(G0, G1, X, n):
    """Ricci tensor; with G1 given, its first-order part around G0."""
    d = lambda e, i: sp.diff(e, X[i])
    if G1 is None:
        return sp.Matrix(n, n, lambda b, dd: sum(d(G0[a][dd][b], a) - d(G0[a][a][b], dd)
                                                 + sum(G0[a][a][e] * G0[e][dd][b] - G0[a][dd][e] * G0[e][a][b]
                                                       for e in range(n)) for a in range(n)))
    return sp.Matrix(n, n, lambda b, dd: sum(d(G1[a][dd][b], a) - d(G1[a][a][b], dd)
                                             + sum(G0[a][a][e] * G1[e][dd][b] + G1[a][a][e] * G0[e][dd][b]
                                                   - G0[a][dd][e] * G1[e][a][b] - G1[a][dd][e] * G0[e][a][b]
                                                   for e in range(n)) for a in range(n)))


class Reduction:
    """Static metric diag(f, 1/f, r^2 dOmega_{n-2}) with f(r) undetermined (on-shell f is supplied numerically)."""

    def __init__(self, n, f=None):
        self.n = n
        self.f = fF(r) if f is None else f
        self.th, gs = sphere_coords(n - 2)
        self.X = [tau, r] + self.th
        self.g = sp.diag(*([self.f, 1 / self.f] + [r ** 2 * s for s in gs]))
        self.gi = self.g.inv()
        self.G0 = christoffel(self.g, self.X)
        self.Ric0 = sp.simplify(ricci(self.G0, None, self.X, n))
        self.R0 = sp.simplify(sum(self.gi[a, b] * self.Ric0[a, b] for a in range(n) for b in range(n)))
        self.sqrtg = sp.simplify(sp.powdenest(sp.sqrt(sp.simplify(self.g.det())), force=True))

    def cov_h(self, h):
        n, X, G0 = self.n, self.X, self.G0
        return [[[sp.diff(h[a, b], X[c]) - sum(G0[e][c][a] * h[e, b] + G0[e][c][b] * h[a, e] for e in range(n))
                  for b in range(n)] for a in range(n)] for c in range(n)]

    def einstein_lin(self, h, Lam):
        """E_ab = d/de [G_ab + Lam g_ab](g + e h) at e = 0, directly from first-order Christoffel symbols."""
        n, X, G0, gi = self.n, self.X, self.G0, self.gi
        d = lambda e, i: sp.diff(e, X[i])
        G1 = [[[sum(gi[a, dd] * (sp.Rational(1, 2) * (d(h[dd, c], b) + d(h[dd, b], c) - d(h[b, c], dd))
                                 - sum(h[dd, e] * G0[e][b][c] for e in range(n))) for dd in range(n))
                for c in range(n)] for b in range(n)] for a in range(n)]
        Ric1 = ricci(G0, G1, X, n)
        hup = gi * h * gi
        R1 = (-sum(hup[a, b] * self.Ric0[a, b] for a in range(n) for b in range(n))
              + sum(gi[a, b] * Ric1[a, b] for a in range(n) for b in range(n)))
        return Ric1 - h * self.R0 / 2 - self.g * R1 / 2 + Lam * h

    def trace(self, h):
        return sum(self.gi[a, b] * h[a, b] for a in range(self.n) for b in range(self.n))

    def div_h(self, h):
        Dh = self.cov_h(h)
        n, gi = self.n, self.gi
        return [sum(gi[c, a] * Dh[c][a][b] for c in range(n) for a in range(n)) for b in range(n)]

    def div_covector(self, v):
        n, X, G0, gi = self.n, self.X, self.G0, self.gi
        return sum(gi[a, b] * (sp.diff(v[b], X[a]) - sum(G0[e][a][b] * v[e] for e in range(n)))
                   for a in range(n) for b in range(n))

    def densities(self, h, lam, Lam):
        n, gi = self.n, self.gi
        E = self.einstein_lin(h, Lam)
        hup = gi * h * gi
        hess = 2 * self.sqrtg * sum(hup[a, b] * E[a, b] for a in range(n) for b in range(n))
        trh = self.trace(h)
        norm = self.sqrtg * (sum(hup[a, b] * h[a, b] for a in range(n) for b in range(n)) + lam * trh ** 2)
        divh = self.div_h(h)
        Pd = [-2 * (divh[b] + lam * sp.diff(trh, self.X[b])) for b in range(n)]
        gauge = self.sqrtg * sum(gi[a, b] * Pd[a] * Pd[b] for a in range(n) for b in range(n))
        return hess, norm, gauge, Pd

    def lie(self, xi):
        n, X, G0 = self.n, self.X, self.G0
        D = sp.Matrix(n, n, lambda a, b: sp.diff(xi[b], X[a]) - sum(G0[e][a][b] * xi[e] for e in range(n)))
        return D + D.T

    def gauge_op_densities(self, xi, lam):
        h = self.lie(xi)
        n, gi = self.n, self.gi
        hup = gi * h * gi
        trh = self.trace(h)
        normP = self.sqrtg * (sum(hup[a, b] * h[a, b] for a in range(n) for b in range(n)) + lam * trh ** 2)
        xx = self.sqrtg * sum(gi[a, b] * xi[a] * xi[b] for a in range(n) for b in range(n))
        return normP, xx


def to_bilinear(expr, funcs, integrate_over=(), ranges=None):
    """Quadratic density in F_k(r) and derivatives up to 2 -> list of (i, p, j, q, coef(r))."""
    syms = {}
    e = expr
    for p in (2, 1, 0):
        for k, F in enumerate(funcs):
            s = sp.Symbol(f'F{k}_{p}')
            syms[(k, p)] = s
            e = e.subs(sp.diff(F, r, p) if p else F, s)
    e = sp.expand(e)
    allsyms = list(syms.values())
    inv = {v: k for k, v in syms.items()}
    out = []
    for monom, coef in sp.Poly(e, *allsyms).terms():
        idx = [i for i, m in enumerate(monom) for _ in range(m)]
        if len(idx) != 2:
            if sp.simplify(coef) != 0:
                raise ValueError(f'non-quadratic term {monom}')
            continue
        (i, p), (j, q) = inv[allsyms[idx[0]]], inv[allsyms[idx[1]]]
        c = coef
        for x in integrate_over:
            c = sp.integrate(c, (x, ranges[x][0], ranges[x][1]))
        c = sp.simplify(c)
        if c != 0:
            out.append((i, p, j, q, c))
    return out


def linear_rows(expr, funcs):
    e = sp.expand(expr)
    syms = {}
    for p in (2, 1, 0):
        for k, F in enumerate(funcs):
            s = sp.Symbol(f'L{k}_{p}')
            syms[s] = (k, p)
            e = e.subs(sp.diff(F, r, p) if p else F, s)
    e = sp.expand(e)
    out = []
    for s, (k, p) in syms.items():
        c = sp.simplify(e.coeff(s))
        if c != 0:
            out.append((k, p, c))
    assert sp.simplify(e.subs({s: 0 for s in syms})) == 0
    return out


_FORMS = {}


def spherical_forms(n):
    """tau-independent, SO(n-1)-invariant sector: h = a f dtau^2 + b dr^2/f + c r^2 dOmega^2; gauge xi = Xi(r) dr."""
    if ('sph', n) in _FORMS:
        return _FORMS[('sph', n)]
    t0 = time.time()
    red = Reduction(n)
    f = red.f
    a, b, c = [sp.Function(s)(r) for s in 'abc']
    g = red.g
    h = sp.diag(*([a * f, b / f] + [c * g[i, i] for i in range(2, n)]))
    hess, norm, gauge, Pd = red.densities(h, lam_s, Lam_s)
    at_pt = {x: sp.pi / 3 for x in red.th}                    # spherically symmetric: angular factor is common
    ang0 = sp.nsimplify(sp.simplify((red.sqrtg / r ** (n - 2)).subs(at_pt)))
    strip = lambda e: sp.expand(e.subs(at_pt) / ang0)
    F = dict(n=n, nf=3, ng=1,
             hess=to_bilinear(strip(hess), [a, b, c]), norm=to_bilinear(strip(norm), [a, b, c]),
             gauge=to_bilinear(strip(gauge), [a, b, c]),
             gbc=[linear_rows(sp.simplify(Pd[1] * r * f), [a, b, c])])
    Xi = sp.Function('Xi')(r)
    normP, xx = red.gauge_op_densities([0, Xi] + [0] * (n - 2), lam_s)
    F['G'] = to_bilinear(strip(normP), [Xi])
    F['W'] = to_bilinear(strip(xx), [Xi])
    F['time'] = time.time() - t0
    _FORMS[('sph', n)] = F
    return F


def l1_forms(n):
    """tau-independent, tau-even sector with S^{n-2} angular momentum 1 (Y = cos th0): h_tautau = A f Y,
    h_rr = B Y/f, h_r th0 = C dY, h_ij = D r^2 gamma_ij Y; gauge xi = P Y dr + Q dY dth0. Contains n-1 of the n+1
    conformal Killing vectors of S^n (grad of X_i = r omega_i)."""
    if ('l1', n) in _FORMS:
        return _FORMS[('l1', n)]
    t0 = time.time()
    red = Reduction(n)
    f = red.f
    th = red.th
    g = red.g
    Y = sp.cos(th[0])
    dY = sp.diff(Y, th[0])
    A, B, C, D = [sp.Function(s)(r) for s in 'ABCD']
    h = sp.zeros(n, n)
    h[0, 0] = A * f * Y
    h[1, 1] = B * Y / f
    h[1, 2] = h[2, 1] = C * dY
    for i in range(2, n):
        h[i, i] = D * g[i, i] * Y
    hess, norm, gauge, Pd = red.densities(h, lam_s, Lam_s)
    rest = {x: sp.pi / 3 for x in th[1:]}
    ranges = {th[0]: (0, sp.pi)}
    prep = lambda e: e.subs(rest)
    Pr, Pt = sp.simplify(Pd[1] / Y), sp.simplify(Pd[2] / dY)
    assert not Pr.has(th[0]) and not Pt.has(th[0])
    F = dict(n=n, nf=4, ng=2,
             hess=to_bilinear(prep(hess), [A, B, C, D], [th[0]], ranges),
             norm=to_bilinear(prep(norm), [A, B, C, D], [th[0]], ranges),
             gauge=to_bilinear(prep(gauge), [A, B, C, D], [th[0]], ranges),
             gbc=[linear_rows(sp.simplify(Pr * r * f), [A, B, C, D]), linear_rows(sp.simplify(Pt * r * f), [A, B, C, D])])
    Pf, Qf = sp.Function('P')(r), sp.Function('Q')(r)
    normP, xx = red.gauge_op_densities([0, Pf * Y, Qf * dY] + [0] * (n - 3), lam_s)
    F['G'] = to_bilinear(prep(normP), [Pf, Qf], [th[0]], ranges)
    F['W'] = to_bilinear(prep(xx), [Pf, Qf], [th[0]], ranges)
    F['time'] = time.time() - t0
    _FORMS[('l1', n)] = F
    return F


# =============================================================================================== numerics

def cheb(N):
    x = np.cos(np.pi * np.arange(N + 1) / N)
    c = np.hstack([2, np.ones(N - 1), 2]) * (-1) ** np.arange(N + 1)
    X = np.tile(x, (N + 1, 1)).T
    dX = X - X.T
    D = np.outer(c, 1 / c) / (dX + np.eye(N + 1))
    return x, D - np.diag(D.sum(axis=1))


def bary_matrix(xn, xq):
    N = len(xn) - 1
    w = np.ones(N + 1)
    w[0] = w[-1] = 0.5
    w = w * (-1) ** np.arange(N + 1)
    M = np.zeros((len(xq), N + 1))
    for i, x in enumerate(xq):
        d = x - xn
        k = np.where(np.abs(d) < 1e-15)[0]
        if len(k):
            M[i, k[0]] = 1.0
        else:
            t = w / d
            M[i] = t / t.sum()
    return M


class Domain:
    """Radial interval with Chebyshev collocation in u and Gauss-Legendre quadrature.
    kind 'r': u = r. 'log': u = log r (resolves a small inner wall). 's': r in [0, r2], u = r^2 (pole at r = 0),
    fields F = r^p P(u) with parity p."""

    def __init__(self, r1, r2, N, kind='r', nq=None):
        self.r1, self.r2, self.N, self.kind = r1, r2, N, kind
        x, D = cheb(N)
        self.x = x
        nq = nq or (2 * N + 20)
        xg, wg = np.polynomial.legendre.leggauss(nq)
        if kind == 'r':
            self.u1, self.u2 = r1, r2
            self.rq = r1 + (r2 - r1) * (xg + 1) / 2
            self.wq = wg * (r2 - r1) / 2
            self.uq = self.rq
        elif kind == 'log':
            self.u1, self.u2 = np.log(r1), np.log(r2)
            self.uq = self.u1 + (self.u2 - self.u1) * (xg + 1) / 2
            self.rq = np.exp(self.uq)
            self.wq = wg * (self.u2 - self.u1) / 2 * self.rq
        else:
            assert r1 == 0
            th = (xg + 1) * np.pi / 4
            self.rq = r2 * np.sin(th)
            self.wq = wg * np.pi / 4 * r2 * np.cos(th)
            self.u1, self.u2 = 0.0, r2 ** 2
            self.uq = self.rq ** 2
        self.Du = D * 2 / (self.u2 - self.u1)
        self.I = bary_matrix(x, 2 * (self.uq - self.u1) / (self.u2 - self.u1) - 1)

    def _uprime(self, rq):
        if self.kind == 'r':
            return np.ones_like(rq), np.zeros_like(rq)
        if self.kind == 'log':
            return 1 / rq, -1 / rq ** 2
        return 2 * rq, 2 * np.ones_like(rq)

    def rows(self, parity, rq, Iv):
        """Rows evaluating F, F', F'' (r-derivatives) at the points rq."""
        I0, I1, I2 = Iv, Iv @ self.Du, Iv @ self.Du @ self.Du
        up, upp = self._uprime(rq)
        p = parity
        if p == 0:
            return [I0, up[:, None] * I1, (up ** 2)[:, None] * I2 + upp[:, None] * I1]
        rp = rq ** p
        R0 = rp[:, None] * I0
        R1 = (p * rq ** (p - 1))[:, None] * I0 + (rp * up)[:, None] * I1
        R2 = ((p * (p - 1) * rq ** (p - 2))[:, None] * I0 + (2 * p * rq ** (p - 1) * up)[:, None] * I1
              + (rp * up ** 2)[:, None] * I2 + (rp * upp)[:, None] * I1)
        return [R0, R1, R2]

    def endpoint(self, parity, which):
        rr = self.r1 if which == 0 else self.r2
        xq = np.array([-1.0 if which == 0 else 1.0])
        return [row[0] for row in self.rows(parity, np.array([rr]), bary_matrix(self.x, xq))]


def background(n, s, mu, ell=1.0):
    """f = 1 + s r^2/ell^2 - mu/r^(n-3) and its derivatives; Lambda = -s (n-1)(n-2)/(2 ell^2)."""
    k = n - 3
    f = lambda x: 1 + s * x ** 2 / ell ** 2 - mu / x ** k
    f1 = lambda x: 2 * s * x / ell ** 2 + k * mu / x ** (k + 1)
    f2 = lambda x: 2 * s / ell ** 2 - k * (k + 1) * mu / x ** (k + 2)
    return (f, f1, f2), -s * (n - 1) * (n - 2) / (2 * ell ** 2)


_F0, _F1, _F2 = sp.symbols('F0 F1 F2')


def _lamb(c):
    e = c.subs(sp.Derivative(fF(r), (r, 2)), _F2).subs(sp.Derivative(fF(r), r), _F1).subs(fF(r), _F0)
    return sp.lambdify((r, _F0, _F1, _F2, lam_s, Lam_s), e, 'numpy')


class Sector:
    """Numerical quadratic forms for one angular sector ('sph' or 'l1') in dimension n."""

    def __init__(self, n, which):
        F = spherical_forms(n) if which == 'sph' else l1_forms(n)
        self.which, self.n, self.nf, self.ng = which, n, F['nf'], F['ng']
        self.terms = {key: [(i, p, j, q, _lamb(c)) for (i, p, j, q, c) in F[key]]
                      for key in ('hess', 'norm', 'gauge', 'G', 'W')}
        self.gbc = [[(k, p, _lamb(c)) for (k, p, c) in comp] for comp in F['gbc']]

    def _assemble(self, dom, key, nfield, parities, fv, lam, Lam):
        N1 = dom.N + 1
        A = np.zeros((nfield * N1, nfield * N1))
        rows = [dom.rows(parities[k], dom.rq, dom.I) for k in range(nfield)]
        for (i, p, j, q, fn) in self.terms[key]:
            cv = fn(dom.rq, fv[0], fv[1], fv[2], lam, Lam) * np.ones_like(dom.rq)
            A[i * N1:(i + 1) * N1, j * N1:(j + 1) * N1] += rows[i][p].T @ ((dom.wq * cv)[:, None] * rows[j][q])
        return (A + A.T) / 2

    def build(self, dom, alpha, Lam, fnum, horizon=None, wall=None, pole=None):
        lam = alpha / 2
        fv = (fnum[0](dom.rq), fnum[1](dom.rq), fnum[2](dom.rq))
        nf, ng, N1 = self.nf, self.ng, dom.N + 1
        hp = [0] * nf
        gp = [1] * ng if dom.kind == 's' else [0] * ng
        M = {key: self._assemble(dom, key, nf, hp, fv, lam, Lam) for key in ('hess', 'norm', 'gauge')}
        M['G'] = self._assemble(dom, 'G', ng, gp, fv, lam, Lam)
        M['W'] = self._assemble(dom, 'W', ng, gp, fv, lam, Lam)

        def e(k, p, end, coef=1.0, nfield=nf, par=0):
            v = np.zeros(nfield * N1)
            v[k * N1:(k + 1) * N1] = coef * dom.endpoint(par, end)[p]
            return v
        rows, grows = [], []
        if horizon is not None:
            rows.append(e(0, 0, horizon) - e(1, 0, horizon))          # no conical defect: a = b (A = B)
        if pole is not None:
            rows.append(e(1, 0, pole) - e(2, 0, pole))                # smooth pole: b = c
        if wall is not None:
            rw = dom.r1 if wall == 0 else dom.r2
            fw = (fnum[0](rw), fnum[1](rw), fnum[2](rw))
            rows.append(e(0, 0, wall))                                # Dirichlet: h_tautau = 0
            rows.append(e(nf - 1, 0, wall))                           # Dirichlet: angular trace = 0
            for comp in self.gbc:                                     # LMS: P^dag h = 0 at the wall
                row = np.zeros(nf * N1)
                for (k, p, fn) in comp:
                    row += e(k, p, wall, float(fn(rw, fw[0], fw[1], fw[2], lam, Lam)))
                rows.append(row)
            for k in range(ng):                                       # gauge parameters vanish at the wall
                grows.append(e(k, 0, wall, nfield=ng, par=gp[k]))
        M['C'] = np.array(rows) if rows else None
        M['Cg'] = np.array(grows) if grows else None
        return M


def analyze(M, betas=(1.0, 2.7), keep_vectors=False):
    """Physical spectrum of the LMS fluctuation operator, gauge-operator spectrum, LMS count and index."""
    Z = sla.null_space(M['C']) if M['C'] is not None else np.eye(M['hess'].shape[0])
    Hr, Nr, Kr = Z.T @ M['hess'] @ Z, Z.T @ M['norm'] @ Z, Z.T @ M['gauge'] @ Z
    w1, V1 = sla.eig(Hr + betas[0] * Kr, Nr)
    w2 = sla.eig(Hr + betas[1] * Kr, Nr, right=False)
    w2 = w2[np.isfinite(w2)]
    phys = []
    for k, w in enumerate(w1):
        if not np.isfinite(w):
            continue
        if np.min(np.abs(w2 - w)) / max(1.0, abs(w)) < 1e-6:
            v = V1[:, k]
            if abs(w.imag) > 1e-8 * max(1.0, abs(w)):
                ns, vec = 0, None
            else:
                vr = np.real(v * np.exp(-1j * np.angle(v[np.argmax(np.abs(v))])))
                ns = int(np.sign(vr @ Nr @ vr))
                vec = Z @ vr if keep_vectors else None
            phys.append(dict(mu=w, ns=ns, vec=vec))
    phys.sort(key=lambda m: m['mu'].real)
    Zg = sla.null_space(M['Cg']) if M['Cg'] is not None else np.eye(M['G'].shape[0])
    gev = sla.eigh(Zg.T @ M['G'] @ Zg, Zg.T @ M['W'] @ Zg, eigvals_only=True)
    nW = int(np.sum(gev < 0))
    n_lms = sum(1 for m in phys if m['mu'].real < 0)
    delta = (sum(1 for m in phys if m['ns'] > 0 and m['mu'].real < 0)
             - sum(1 for m in phys if m['ns'] < 0 and m['mu'].real < 0) - nW)
    return dict(phys=phys, gev=gev, nW=nW, n_lms=n_lms, delta=delta)


def fmt(phys, k=4):
    out = []
    for m in phys[:k]:
        w = m['mu']
        out.append('(%.4g%+.3gi)' % (w.real, w.imag) if m['ns'] == 0 else '%.4g%s' % (w.real, '+' if m['ns'] > 0 else '-'))
    return ' '.join(out)


_SECTORS = {}


def sector(n, which):
    if (n, which) not in _SECTORS:
        _SECTORS[(n, which)] = Sector(n, which)
    return _SECTORS[(n, which)]


def horizon_radius(n, s, mu, kind):
    """Black-hole (kind 'b') or cosmological ('c') horizon of f = 1 + s r^2 - mu/r^(n-3) (ell = 1)."""
    k = n - 3
    g = lambda x: 1 + s * x ** 2 - mu / x ** k
    xs = np.linspace(1e-4, 20, 200001)
    vals = g(xs)
    roots = [so.brentq(g, xs[i], xs[i + 1]) for i in np.where(np.diff(np.sign(vals)))[0]]
    return min(roots) if kind == 'b' else max(roots)


def run_case(n, which, geom, alpha, rh, R, N=36, s=-1, grid=None, keep_vectors=False):
    """geom 'b': region [r_h, R] (horizon inside the wall); 'c': [R, r_c] (cosmological cap); 'sphere': [0, 1]."""
    sec = sector(n, which)
    if geom == 'sphere':
        fnum, Lam = background(n, -1, 0.0)
        dom = Domain(0.0, 1.0, N, kind='s')
        return analyze(sec.build(dom, alpha, Lam, fnum, horizon=1, pole=0), keep_vectors=keep_vectors), dom, fnum, Lam
    mu = rh ** (n - 3) * (1 + s * rh ** 2)
    fnum, Lam = background(n, s, mu)
    if geom == 'c':
        dom = Domain(R, rh, N, kind=grid or 'log')
        M = sec.build(dom, alpha, Lam, fnum, horizon=1, wall=0)
    else:
        dom = Domain(rh, R, N, kind=grid or 'r')
        M = sec.build(dom, alpha, Lam, fnum, horizon=0, wall=1)
    return analyze(M, keep_vectors=keep_vectors), dom, fnum, Lam


# =============================================================================================== thermodynamics

rh_s, R_s, beta_s = sp.symbols('r_h R beta', positive=True)


def reduced_action(n, s, kind):
    """York / Brown-York canonical reduced action (G = 1, Omega_{n-2} divided out), over constrained static
    spherical configurations labelled by the horizon radius: I = beta E_BY - S, E_BY = -/+ (n-2) R^(n-3) sqrt(f(R))/8pi
    (minus for a horizon inside the wall, plus for a cosmological horizon outside it), S = r_h^(n-2)/4."""
    mu = rh_s ** (n - 3) * (1 + s * rh_s ** 2)
    fR = 1 + s * R_s ** 2 - mu / R_s ** (n - 3)
    sign = -1 if kind == 'b' else 1
    return beta_s * sign * (n - 2) * R_s ** (n - 3) * sp.sqrt(fR) / (8 * sp.pi) - rh_s ** (n - 2) / 4, fR, mu


_THERMO = {}


def thermo(n, s, kind):
    if (n, s, kind) not in _THERMO:
        I, fR, mu = reduced_action(n, s, kind)
        x = sp.Symbol('x', positive=True)
        fp = sp.diff(1 + s * x ** 2 - mu / x ** (n - 3), x).subs(x, rh_s)
        breg = 4 * sp.pi * sp.sqrt(fR) / sp.Abs(fp)
        d2 = sp.diff(I, rh_s, 2)
        _THERMO[(n, s, kind)] = (sp.lambdify((rh_s, R_s), breg, 'numpy'),
                                 sp.lambdify((rh_s, R_s, beta_s), d2, 'numpy'))
    return _THERMO[(n, s, kind)]


def d2I(n, s, kind, rh, R):
    breg, d2 = thermo(n, s, kind)
    return float(d2(rh, R, breg(rh, R)))


def transitions_b(n, rb, s=-1):
    """Wall radii at which the black-hole-in-a-cavity saddle changes thermodynamic stability (fixed r_b)."""
    mu = rb ** (n - 3) * (1 + s * rb ** 2)
    rc = horizon_radius(n, s, mu, 'c') if s < 0 else 50 * rb
    Rs = np.linspace(rb * 1.005, rc * 0.999, 1500)
    vals = np.array([d2I(n, s, 'b', rb, R) for R in Rs])
    out = [so.brentq(lambda R: d2I(n, s, 'b', rb, R), Rs[i], Rs[i + 1], xtol=1e-13)
           for i in np.where(np.diff(np.sign(vals)))[0]]
    return out, rc


# =============================================================================================== S: exact sphere

lamv, Lv, muv, betav = sp.symbols('lam L mu beta')


def scalar_block(n):
    """(Hess, N, K) on h = ph g Y + ch (nabla nabla - g nabla^2/n) Y with -nabla^2 Y = L Y, int Y^2 = 1, radius 1.
    The gauge-invariant trace is phi = ph + (L/n) ch; Hess from Ivo-Maldacena-Sun eq. ActDec (times 2, 32 pi G = 1)."""
    ph, ch = sp.symbols('ph ch')
    v = [ph, ch]
    phi = ph + Lv * ch / n
    hess = -(n - 1) * (n - 2) * (Lv - n) * phi ** 2
    norm = n * (1 + n * lamv) * ph ** 2 + sp.Rational(n - 1, n) * Lv * (Lv - n) * ch ** 2
    gauge = 4 * Lv * ((1 + n * lamv) * ph - sp.Rational(n - 1, n) * (Lv - n) * ch) ** 2
    q = lambda e: sp.Matrix(2, 2, lambda i, j: sp.diff(e, v[i], v[j]) / 2)
    return q(hess), q(norm), q(gauge)


def Ll(n, l):
    return l * (l + n - 1)


def mult(n, l):
    return int(sp.binomial(l + n, n) - sp.binomial(l + n - 2, n))


def mode_rows(n, lv):
    """Signs (norm, mu) of every scalar-sector mode at lam = lv, l = 0 .. l_max (beyond which nothing changes)."""
    lv = sp.Rational(lv)
    lmax = 4
    if lv > -1:
        while (1 + lv) * Ll(n, lmax) <= n - 1:
            lmax += 1
    lmax += 3
    rows = []
    for l in range(lmax + 1):
        D, L = mult(n, l), Ll(n, l)
        g = 4 * ((1 + lv) * L - (n - 1))
        if l == 0:
            rows.append((l, D, [(sp.sign(1 + n * lv), sp.sign(sp.Rational((n - 1) * (n - 2)) / (1 + n * lv)))], []))
        elif l == 1:
            rows.append((l, D, [], [sp.sign(g)]))
        else:
            mp = -(n - 2) * ((1 + lv) * L - (n - 1)) / (1 + n * lv)
            rows.append((l, D, [(sp.sign((1 + n * lv) * ((1 + lv) * L - (n - 1))), sp.sign(mp))], [sp.sign(g)]))
    return rows


def sphere_rule(n, lv, variant):
    """R0: LMS verbatim. R1: the l = 0 mode on its real contour (its action is positive), else LMS.
    Returns converges, number of divergent directions (or 'inf'), phase exponent e (Z ~ (-i)^e |Z|), n_-(W)."""
    rows = mode_rows(n, lv)
    e_tot = ndiv = nW = 0
    for (l, D, phys, gauge) in rows:
        for (nrm, sg) in phys:
            if l == 0 and variant == 'R1':
                rotated, div = False, False
            else:
                rotated, div = bool(nrm < 0), bool(sg < 0)
            e_tot += D * (int(rotated) + int(div))
            ndiv += D * int(div)
        nW += D * sum(int(bool(sg < 0)) for sg in gauge)
        e_tot -= D                    # reference: ultralocal rotation of the trace, one direction per scalar harmonic
    l, D, phys, gauge = rows[-1]
    tail = sum(int(bool(nrm < 0)) + int(bool(sg < 0)) for (nrm, sg) in phys) - 1
    assert tail == 0
    infinite = any(bool(sg < 0) for (nrm, sg) in phys)
    return dict(converges=(ndiv == 0 and not infinite), ndiv='inf' if infinite else ndiv, e=e_tot % 4, nW=nW)


PHASE = {0: '1', 1: '-i', 2: '-1', 3: 'i'}


def run_S():
    section("S", "Exact mode-by-mode analysis on the round sphere S^n (radius 1)")
    # S1 the scalar (trace + longitudinal) pencil, harmonic by harmonic
    for n in (3, 4, 5, 6):
        Hm, Nm, Km = scalar_block(n)
        roots = sp.solve(sp.factor((Hm + betav * Km - muv * Nm).det()), muv)
        mu_phys = -(n - 2) * ((1 + lamv) * Lv - (n - 1)) / (1 + n * lamv)
        g_grad = 4 * ((1 + lamv) * Lv - (n - 1))
        ok = len(roots) == 2 and sorted(sp.simplify(x - mu_phys) == 0 for x in roots) == [False, True] and \
            any(sp.simplify(x - betav * g_grad) == 0 for x in roots)
        # physical eigenvector (ph, ch) = ((n-1)(L-n), n(1+n lam)): satisfies the slice condition, K = 0 on it
        vph = sp.Matrix([(n - 1) * (Lv - n), n * (1 + n * lamv)])
        okv = sp.simplify((Hm - mu_phys * Nm) * vph) == sp.zeros(2, 1) and sp.simplify((Km * vph)) == sp.zeros(2, 1)
        nrm = sp.expand((vph.T * Nm * vph)[0])
        okn = sp.expand(nrm - n ** 2 * (n - 1) * (Lv - n) * (1 + n * lamv) * ((1 + lamv) * Lv - (n - 1))) == 0
        # gauge eigenvector (h = P grad Y = 2 nabla nabla Y): (ph, ch) = (-2L/n, 2); its norm is (xi, G xi) = L g(L)
        vg = sp.Matrix([-2 * Lv / n, 2])
        okg = sp.expand((vg.T * Nm * vg)[0] - Lv * g_grad) == 0 and sp.simplify((Hm * vg)) == sp.zeros(2, 1)
        report(f"S1 n={n}: on each scalar harmonic (l >= 2, -lap Y = L Y) the pencil (Hess + beta K, N) has the physical "
               f"eigenvalue mu = -(n-2)[(1+lam)L - (n-1)]/(1+n lam) (beta-independent; its eigenvector lies in the LMS "
               f"slice, K = 0) with norm n^2(n-1)(L-n)(1+n lam)[(1+lam)L-(n-1)], and the gauge eigenvalue "
               f"4 beta[(1+lam)L - (n-1)] on h = 2 nabla nabla Y (zero action, norm L g(L)) [symbolic]",
               ok and okv and okn and okg)
    # S2 exceptional harmonics
    for n in (3, 4, 5, 6):
        mu0 = sp.Rational((n - 1) * (n - 2)) / (1 + n * lamv)
        hess0 = n * (n - 1) * (n - 2)                     # Hess on h = g (l = 0): -(n-1)(n-2)(0 - n)
        norm0 = n * (1 + n * lamv)
        ok0 = sp.simplify(hess0 / norm0 - mu0) == 0 and hess0 > 0
        # l = 1: H_1 = span(g Y_1); P(grad Y_1) = 2 nabla nabla Y_1 = -2 g Y_1, so it is pure gauge with zero action;
        # G-eigenvalue N(P xi)/(xi, xi) = 4 n (1 + n lam)/n
        okl1 = sp.simplify(-(n - 1) * (n - 2) * (Ll(n, 1) - n)) == 0 and \
            sp.simplify(4 * n * (1 + n * lamv) / Ll(n, 1) - 4 * ((1 + lamv) * Ll(n, 1) - (n - 1))) == 0
        report(f"S2 n={n}: l=0 (constant trace) has positive action and mu_0 = (n-1)(n-2)/(1+n lam), norm sign 1+n lam; "
               f"the l=1 trace modes are the conformal-Killing gauge directions (zero action, G-eigenvalue 4(1+n lam)). "
               f"TT modes have mu = l(l+n-1) > 0 and transverse gauge modes 2[l(l+n-1)-n] > 0 (standard spectra; the "
               f"invariant TT tower is reproduced numerically in V1) [symbolic]", ok0 and okl1)
    # S3 thresholds
    for n in (3, 4, 5, 6):
        th = [sp.Rational(n - 1, Ll(n, l)) - 1 for l in range(1, 9)]
        ok = th[0] == sp.Rational(-1, n) and th[1] == -sp.Rational(n + 3, 2 * (n + 1)) and \
            all(th[i] > th[i + 1] > -1 for i in range(len(th) - 1))
        report(f"S3 n={n}: the gradient gauge modes of degree l change norm sign at lam_l = (n-1)/L_l - 1, decreasing to -1: "
               f"lam_1 = -1/n, lam_2 = -(n+3)/(2(n+1)) = {th[1]} (alpha_2 = {2 * th[1]}); there the degree-l physical scalar "
               f"passes through mu = 0 with null norm [exact]", ok, "lam_l = " + ", ".join(str(x) for x in th[:5]))
    # S4 the rules as functions of alpha
    grid = [Fr(-29, 10), Fr(-21, 10), Fr(-19, 10), Fr(-17, 10), Fr(-3, 2) + Fr(1, 97), Fr(-13, 10), Fr(-6, 5),
            Fr(-11, 10), Fr(-1), Fr(-9, 10), Fr(-4, 5), Fr(-7, 10), Fr(-3, 5), Fr(-11, 20), Fr(-1, 2) + Fr(1, 101),
            Fr(-9, 20), Fr(-2, 5) + Fr(1, 103), Fr(-1, 3), Fr(-1, 4), Fr(0), Fr(1, 2)]
    for n in (3, 4, 5):
        a2 = Fr(-(n + 3), n + 1)
        thr = [Fr(2 * (n - 1), Ll(n, l)) - 2 for l in range(1, 40)]
        rows, ok = [], True
        for al in grid:
            if any(al == t for t in thr):
                continue
            lv = al / 2
            v0, v1 = sphere_rule(n, lv, 'R0'), sphere_rule(n, lv, 'R1')
            window = (-2 < al < Fr(-2, n))
            ok &= (v0['converges'] is False)
            ok &= (v1['converges'] == (a2 < al < Fr(-2, n)))
            ok &= (v1['e'] == (-(n + 2)) % 4)
            ok &= (v0['e'] == ((-n) % 4 if al < Fr(-2, n) else (-(n + 2)) % 4))
            if a2 < al < Fr(-2, n):
                ok &= v1['nW'] == n + 1 and v0['ndiv'] == 1
            rows.append(f"{float(al):+.3f}:{'C' if v1['converges'] else 'D'}{PHASE[v1['e']]}/{PHASE[v0['e']]}")
        report(f"S4 n={n}: LMS rule verbatim (R0) never converges on S^n (in (alpha_2,-2/n) its only divergent direction is "
               f"the l=0 mode); with l=0 on its real contour (R1) the contour converges iff alpha in "
               f"({a2}, {Fr(-2, n)}). Phase (IMS convention): R1 gives i^(n+2) = {PHASE[(-(n + 2)) % 4]} for every alpha "
               f"(analytically continued where divergent); R0 gives i^n = {PHASE[(-n) % 4]} for alpha < -2/n. In "
               f"(alpha_2,-2/n) exactly n+1 = {n + 1} gauge directions (the CKVs) have negative norm [exact]", ok,
               "alpha:conv(R1) phase R1/R0 -> " + " ".join(rows))
    # S5 trace lemma (symbolic, direct linearisation) on Schwarzschild-de Sitter, two angular sectors
    for n in (3, 4, 5):
        mu_b = sp.Symbol('m', positive=True)
        fexpl = 1 - r ** 2 - mu_b / r ** (n - 3)
        red = Reduction(n, fexpl)
        Lam = sp.Rational((n - 1) * (n - 2), 2)
        kap = n - 1
        ok = sp.simplify(red.Ric0 - kap * red.g) == sp.zeros(n, n)
        ansatze = []
        rng = np.random.default_rng(7 + n)
        poly = lambda: sum(sp.Rational(int(rng.integers(-5, 6)), int(rng.integers(1, 4))) * r ** k for k in range(4))
        a, b, c = poly(), poly(), poly()
        g = red.g
        ansatze.append(sp.diag(*([a * fexpl, b / fexpl] + [c * g[i, i] for i in range(2, n)])))
        if n == 4:
            Y = sp.cos(red.th[0])
            A, B, C, D = poly(), poly(), poly(), poly()
            h = sp.zeros(n, n)
            h[0, 0], h[1, 1] = A * fexpl * Y, B * Y / fexpl
            h[1, 2] = h[2, 1] = C * sp.diff(Y, red.th[0])
            for i in range(2, n):
                h[i, i] = D * g[i, i] * Y
            ansatze.append(h)
        for h in ansatze:
            E = red.einstein_lin(h, Lam)
            trE = red.trace(E)
            t = red.trace(h)
            lap_t = red.div_covector([sp.diff(t, x) for x in red.X])
            ddh = red.div_covector(red.div_h(h))
            # angles pi/3, pi/4 keep sin and cos algebraic, so the comparison is exact
            for (rv, mv, av) in ((sp.Rational(3, 7), sp.Rational(1, 9), sp.pi / 3),
                                 (sp.Rational(1, 2), sp.Rational(1, 20), sp.pi / 4)):
                pt = {r: rv, mu_b: mv}
                pt.update({x: av for x in red.th})
                diff = sp.nsimplify(sp.radsimp(sp.expand((trE - sp.Rational(n - 2, 2) * (lap_t - ddh + kap * t)).subs(pt))))
                ok &= sp.simplify(diff) == 0
        report(f"S5 n={n}: trace lemma on Schwarzschild-de Sitter (direct linearisation, generic radial profiles"
               f"{', spherical and l=1 sectors' if n == 4 else ''}): tr E(h) = ((n-2)/2)[lap t - div div h + kappa t]. "
               f"On the LMS slice div div h = -lam lap t, so every physical eigenmode with t != 0 obeys "
               f"(1+lam)(-lap t) = [kappa - mu (1+n lam)/(n-2)] t; at alpha = -2 all of them sit at mu = -2 Lambda/(n-1) "
               f"[symbolic at rational points]", ok)
    # S6 Ivo-Maldacena-Sun App. D.2 cross-check
    D_, c_, at_ = sp.symbols('D c alphat')
    p_ = 1 + c_ * D_
    lam0 = (D_ - 1) * (D_ - 2) / (p_ * D_) * D_          # their eq. coupeigen at lambda_n = 0 (no chi mode)
    ok = sp.simplify(lam0 - ((D_ - 1) * (D_ - 2) / (1 + D_ * lamv)).subs(lamv, c_)) == 0
    # recount their p < 0, alphat < 0 bookkeeping with the l = 0 mode included (each negative eigenvalue gives -i)
    S_, V_, TV_, ISO_, NTT_ = sp.symbols('S V TV ISO NTT')
    expo_theirs = -(TV_ + S_ - 1 - ISO_) + (TV_ - ISO_) + NTT_ + (S_ - 1)          # i^{V-ISO} -> (-i)^{-(V-ISO)}
    expo_with_l0 = expo_theirs + 1
    ok &= sp.simplify(expo_theirs - NTT_) == 0 and sp.simplify(expo_with_l0 - NTT_ - 1) == 0
    report("S6 Ivo-Maldacena-Sun App. D.2: their l=0 eigenvalue (D-1)(D-2)/p equals mu_0 above (p = 1 + n lam), so it is "
           "negative for every indefinite norm p < 0; their p<0, alphat<0 count lists S-1 negative scalar modes, which "
           "omits it: with it the phase is (-i)^(N_TT+1), i.e. -i on S^D instead of 'no phase' [symbolic]", ok)


# =============================================================================================== V: validation

def run_V():
    section("V", "Validation of the radial engine (direct linearisation, spectral collocation)")
    # V1 full sphere in static coordinates (pole + horizon): exact invariant spectrum
    for n, alphas in ((3, (-1.3, -0.9)), (4, (-1.0, -1.3, -0.6)), (5, (-1.0, -1.3, -0.6))):
        ok, rows = True, []
        for al in alphas:
            lam = al / 2
            res, dom, fnum, Lam = run_case(n, 'sph', 'sphere', al, None, None, N=30)
            got = sorted(m['mu'].real for m in res['phys'] if m['ns'] != 0)[:7]
            ex = sorted([(n - 1) * (n - 2) / (1 + n * lam)]
                        + [-(n - 2) * ((1 + lam) * Ll(n, l) - (n - 1)) / (1 + n * lam) for l in range(2, 20, 2)]
                        + [float(Ll(n, l)) for l in range(2, 20, 2)])[:7]
            exg = [4 * ((1 + lam) * Ll(n, l) - (n - 1)) for l in (2, 4, 6)]
            err = max(abs(x - y) for x, y in zip(got, ex))
            errg = max(abs(x - y) for x, y in zip(res['gev'][:3], exg))
            ok &= err < 1e-7 and errg < 1e-7
            rows.append(f"alpha={al}: err {err:.1e}/{errg:.1e}")
        report(f"V1 n={n}: radial engine on the whole S^n (static patch, pole and horizon regular, no wall) reproduces the "
               f"exact U(1)xSO(n-1)-invariant spectrum: scalar tower mu_l (l = 0,2,4,..), TT tower l(l+n-1) (even l), "
               f"gradient gauge tower 4[(1+lam)L_l-(n-1)] [numerical, tol 1e-7]", ok, "; ".join(rows))
    # V2 LMS d = 4, Lambda <= 0: lowest physical eigenvalue changes sign at the York / LMS transition
    n = 4
    for label, s, yp, y0 in (("flat", 0, 0.0, 1.5), ("AdS y+=sqrt(3/11)", 1, math.sqrt(3 / 11), 3.0)):
        ok, rows = True, []
        for al in (-0.6, -1.0, -1.5, -1.9):
            sgn = []
            for fac in (0.99, 1.01):
                # units r_+ = 1, ell = 1/y_+ (flat: ell irrelevant)
                ell = 1.0 / yp if yp else 1.0
                mu = 1.0 + (1.0 / ell ** 2 if s else 0.0)
                fnum, Lam = background(n, s, mu, ell)
                dom = Domain(1.0, y0 * fac, 36)
                res = analyze(sector(n, 'sph').build(dom, al, Lam, fnum, horizon=0, wall=1))
                low = min((m for m in res['phys'] if m['ns'] != 0), key=lambda m: m['mu'].real)
                sgn.append((np.sign(low['mu'].real), low['ns']))
            ok &= sgn[0] == (1.0, 1) and sgn[1] == (-1.0, 1)
            rows.append(f"{al}:{sgn}")
        report(f"V2 LMS reproduction, d=4 {label}: for alpha in (-0.6,-1,-1.5,-1.9) the lowest physical mode has positive "
               f"norm and changes sign between y0 = {0.99 * y0:.3f} and {1.01 * y0:.3f} (thermodynamic transition "
               f"y0 = {y0}) [numerical]", ok, " ".join(rows))
    # V3 trace lemma pointwise on computed eigenmodes
    ok, rows = True, []
    for (geom, s, rh, R, al) in (('b', 1, 1.0, 3.0, -1.2), ('c', -1, 1.0, 0.3, -1.0), ('b', -1, 0.3, 0.6, -0.8)):
        res, dom, fnum, Lam = run_case(4, 'sph', geom, al, rh, R, N=40, s=s, grid='r', keep_vectors=True)
        lam, kap = al / 2, 2 * Lam / (n - 2)
        N1 = dom.N + 1
        worst = 0.0
        for m in res['phys'][:8]:
            if m['vec'] is None:
                continue
            v = m['vec']
            rws = dom.rows(0, dom.rq, dom.I)
            t = sum(c * (rws[0] @ v[k * N1:(k + 1) * N1]) for k, c in ((0, 1), (1, 1), (2, n - 2)))
            t1 = sum(c * (rws[1] @ v[k * N1:(k + 1) * N1]) for k, c in ((0, 1), (1, 1), (2, n - 2)))
            t2 = sum(c * (rws[2] @ v[k * N1:(k + 1) * N1]) for k, c in ((0, 1), (1, 1), (2, n - 2)))
            f0, f1 = fnum[0](dom.rq), fnum[1](dom.rq)
            mlap = -(f0 * t2 + (f1 + (n - 2) * f0 / dom.rq) * t1)
            resid = (1 + lam) * mlap - (kap - m['mu'].real * (1 + n * lam) / (n - 2)) * t
            scale = max(np.max(np.abs(t)), 1e-300) * max(1.0, abs(m['mu'].real), kap)
            if np.max(np.abs(t)) > 1e-6 * np.max(np.abs(v)):
                worst = max(worst, np.max(np.abs(resid)) / scale)
        ok &= worst < 1e-5
        rows.append(f"{geom} s={s}: {worst:.1e}")
    report("V3 trace lemma, pointwise on computed physical eigenmodes (AdS cavity, dS cap, SdS cavity; d=4): "
           "(1+lam)(-lap t) = [kappa - mu(1+n lam)/(n-2)] t [numerical, tol 1e-5]", ok, "; ".join(rows))
    # V4 alpha = -2: every trace-carrying physical mode at -2 Lambda/(d-1) (LMS's d=4 AdS observation 2 y_+^2)
    ok, rows = True, []
    for (geom, s, rh, R, target) in (('b', 1, 1.0, 10.0, 2.0), ('c', -1, 1.0, 0.4, -2.0), ('b', -1, 0.3, 0.6, -2.0)):
        res, dom, fnum, Lam = run_case(4, 'sph', geom, -2.0, rh, R, N=36, s=s, grid='r', keep_vectors=True)
        assert abs(-2 * Lam / 3 - target) < 1e-12
        # the trace-carrying modes form one hugely degenerate eigenvalue; individual eigenvectors inside or next to
        # such a cluster are not reliable, so only eigenvalue and basis-independent sign statements are tested
        tol = 1e-4
        cluster = [m for m in res['phys'] if abs(m['mu'] - target) < tol]
        negs = [m for m in res['phys'] if m['ns'] < 0]
        cplx = [m for m in res['phys'] if m['ns'] == 0]
        ok &= len(cluster) >= 20 and all(abs(m['mu'] - target) < tol for m in cplx)
        ok &= (len(negs) >= 5 and all(abs(m['mu'] - target) < tol for m in negs)) if s > 0 else len(negs) == 0
        rows.append(f"{geom} s={s}: {len(cluster)} eigenvalues at {target}, {len(negs)} negative-norm modes")
    # approach from alpha = -2 + eps: the lowest trace-carrying (negative-norm, AdS) eigenvalues converge to the target
    devs = []
    for eps in (0.1, 0.01, 0.001):
        res, *_ = run_case(4, 'sph', 'b', -2.0 + eps, 1.0, 10.0, N=36, s=1, grid='r')
        negs = sorted(m['mu'].real for m in res['phys'] if m['ns'] < 0)[:3]
        devs.append(max(abs(x - 2.0) for x in negs))
    ok &= devs[0] > devs[1] > devs[2] and devs[2] < 0.01
    rows.append("AdS approach alpha = -2 + (0.1, 0.01, 0.001): max deviation of the three lowest negative-norm modes "
                + ", ".join(f"{d:.2e}" for d in devs))
    report("V4 at alpha = -2 the trace-carrying physical modes collapse onto mu = -2 Lambda/(d-1) (corollary of S5): for "
           "AdS d=4 (y_+ = 1) every negative-norm mode sits at 2 = 2 y_+^2 (LMS's numerical observation); for "
           "Lambda > 0 the gauge block is negative there and no physical mode has negative norm, so all of them are "
           "positive-norm modes at -2: unstable [numerical]", ok, "; ".join(rows))


# =============================================================================================== C: cavities

def run_C():
    section("C", "de Sitter static-patch cavities (spherical sector) against thermodynamic stability")
    # C1 thermodynamics
    ok = True
    for n in (4, 5):
        for kind in ('b', 'c'):
            I, fR, mu = reduced_action(n, -1, kind)
            bsol = sp.solve(sp.Eq(sp.diff(I, rh_s), 0), beta_s)
            x = sp.Symbol('x', positive=True)
            fp = sp.diff(1 - x ** 2 - mu / x ** (n - 3), x).subs(x, rh_s)
            breg = 4 * sp.pi * sp.sqrt(fR) / (fp if kind == 'b' else -fp)
            ok &= len(bsol) == 1 and sp.simplify(bsol[0] - breg) == 0
    report("C1a reduced Brown-York action: stationary points in r_h are exactly the regular saddles "
           "(beta = 4 pi sqrt(f(R))/|f'(r_h)|), n = 4, 5, horizon inside or outside the wall [symbolic]", ok)
    ok, worst = True, -np.inf
    for n in (3, 4, 5):
        rN = math.sqrt((n - 3) / (n - 1)) if n > 3 else 0.0
        for rc in (rN + 0.03, 0.8, 1.0, 1.3, 2.0, 4.0):
            mu = rc ** (n - 3) * (1 - rc ** 2)
            for R in np.linspace(0.05, 0.95, 10) * rc:
                fR = 1 - R ** 2 - mu / R ** (n - 3)
                if fR <= 0 or (n > 3 and mu > 0 and R < horizon_radius(n, -1, mu, 'b')):
                    continue
                v = d2I(n, -1, 'c', rc, R)
                worst = max(worst, v)
                ok &= v < 0
    report("C1b every cosmological-horizon cap (region between the wall and r_c, any mass parameter including M < 0) is a "
           "local maximum of the reduced action: negative heat capacity, one thermodynamic negative mode, n = 3, 4, 5 "
           "(Banihashemi-Jacobson's d=4 result, extended) [numerical]", ok, f"max d2I = {worst:.3g}")
    trans = {}
    for n, rbs in ((4, (0.1, 0.3, 0.45)), (5, (0.2, 0.4))):
        for rb in rbs:
            t, rc = transitions_b(n, rb)
            trans[(n, rb)] = (t, rc)
    ok = all(len(t) == 2 for (t, rc) in trans.values())
    report("C1c a de Sitter black hole in a cavity (fixed r_b) is thermodynamically stable for R < R_1, unstable for "
           "R_1 < R < R_2 and stable again for R_2 < R < r_c: R_1 is the black-hole (York) transition, R_2 sits near the "
           "cosmological horizon [numerical]", ok,
           "; ".join(f"n={n} r_b={rb}: R1={t[0]:.5f} R2={t[1]:.5f} r_c={rc:.4f}" for (n, rb), (t, rc) in trans.items()))
    # C2 transition R_1: agreement
    ok, rows = True, []
    for (n, rb), (t, rc) in trans.items():
        for al in ((-0.6, -1.0, -1.4, -1.8) if n == 4 else (-0.5, -1.0, -1.3)):
            cnt = []
            for fac in (0.995, 1.005):
                res, *_ = run_case(n, 'sph', 'b', al, rb, t[0] * fac, N=36)
                cnt.append(res['n_lms'])
                thermo_n = 1 if d2I(n, -1, 'b', rb, t[0] * fac) < 0 else 0
                ok &= res['n_lms'] == thermo_n and res['delta'] == thermo_n and res['nW'] == 0
                if thermo_n:
                    neg = [m for m in res['phys'] if m['mu'].real < 0]
                    ok &= len(neg) == 1 and neg[0]['ns'] == 1
            rows.append(f"n{n} r_b{rb} a{al}:{cnt[0]}->{cnt[1]}")
    report("C2 at the black-hole transition R_1 the LMS rule agrees with thermodynamics for every alpha tested: the count "
           "goes 0 -> 1 across R_1(1 +- 0.5%), the new negative mode is real with positive norm, the spherical gauge "
           "block is positive, and the index agrees [numerical]", ok, " ".join(rows))
    # C3 transition R_2: an exact zero mode for every alpha, but reversed / polluted counts
    ok_zero, ok_rev, ok_idx, ok_gpy, rows = True, True, True, True, []
    for (n, rb), (t, rc) in trans.items():
        if n != 4:
            continue
        for al in (-0.7, -0.9, -1.1, -1.3, -1.5, -1.7):
            res0, *_ = run_case(4, 'sph', 'b', al, rb, t[1], N=40)
            z = min(res0['phys'], key=lambda m: abs(m['mu']))
            ok_zero &= abs(z['mu']) < 1e-6
            before, *_ = run_case(4, 'sph', 'b', al, rb, t[1] * 0.998, N=40)
            after, *_ = run_case(4, 'sph', 'b', al, rb, t[1] * 1.002, N=40)
            # the zero mode's norm flips exactly when a spherical gauge mode does: sign = -(-1)^{n_-(W)}
            ok_rev &= z['ns'] * (-1) ** res0['nW'] == -1
            if res0['nW'] == 0:
                ok_rev &= after['n_lms'] == before['n_lms'] + 1
            ok_idx &= before['delta'] == 1 and after['delta'] == 0
            gp = [m for m in after['phys'] if m['ns'] > 0 and m['mu'].real < 0]
            ok_gpy &= len(gp) >= 1 and after['n_lms'] >= 1
            rows.append(f"r_b{rb} a{al}: zero-mode norm {z['ns']:+d} nW {res0['nW']} LMS {before['n_lms']}->"
                        f"{after['n_lms']} index {before['delta']}->{after['delta']}")
    report("C3a at the cosmological-side transition R_2 the LMS operator has an exact zero mode for every alpha (zero modes "
           "are alpha-independent) [numerical, tol 1e-6]", ok_zero)
    report("C3b ... but while the spherical gauge block is positive the zero mode has NEGATIVE norm, so the LMS count rises "
           "by one across R_2 (thermodynamics: the instability disappears); its norm flips each time a spherical gauge "
           "mode does (sign = -(-1)^{n_-(W)}), so a positive-norm zero mode comes with a negative gauge direction "
           "(alpha = -0.7 .. -1.7) [numerical]", ok_rev)
    # the edge of the window: at alpha = -0.55 (r_b = 0.1) the zero mode has positive norm with a positive gauge block,
    # but extra negative-norm negative modes are present on both sides
    t, rc = trans[(4, 0.1)]
    z0, *_ = run_case(4, 'sph', 'b', -0.55, 0.1, t[1], N=40)
    zb, *_ = run_case(4, 'sph', 'b', -0.55, 0.1, t[1] * 0.998, N=40)
    za, *_ = run_case(4, 'sph', 'b', -0.55, 0.1, t[1] * 1.002, N=40)
    zz = min(z0['phys'], key=lambda m: abs(m['mu']))
    ok = zz['ns'] > 0 and z0['nW'] == 0 and za['n_lms'] == zb['n_lms'] - 1 and za['n_lms'] >= 2 and \
        zb['delta'] == 1 and za['delta'] == 0
    report("C3e near the top of the window (alpha = -0.55, r_b = 0.1) the zero mode at R_2 has positive norm and the "
           "count does fall by one, but from 3 to 2 (thermodynamics: 1 -> 0): negative-norm negative modes pollute it; "
           "the index still gives 1 -> 0 [numerical]", ok,
           f"LMS {zb['n_lms']}->{za['n_lms']}, index {zb['delta']}->{za['delta']}; below: {fmt(zb['phys'], 3)}")
    report("C3c ... a positive-norm, nearly alpha-independent negative mode (the Gross-Perry-Yaffe-type mode of the black "
           "hole) survives beyond R_2 for every alpha, so the LMS count is >= 1 where thermodynamics says stable: no "
           "alpha in the window reproduces R_2 [numerical]", ok_gpy)
    report("C3d the alpha-independent index Delta_I = #(mu<0, N>0) - #(mu<0, N<0) - n_-(W) (procedure I) equals the "
           "thermodynamic count on both sides of R_2: 1 -> 0 [numerical]", ok_idx, " | ".join(rows))
    # C4 cosmological caps
    table, ok_never, ok_idx = [], True, True
    for n, als in ((3, (-0.75, -1.0, -1.25, -1.6)), (4, (-0.6, -1.0, -1.3, -1.6, -1.9)), (5, (-0.5, -1.0, -1.25, -1.6))):
        a2 = -(n + 3) / (n + 1)
        for al in als:
            row = []
            for R in (0.02, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9):
                # the wall mode deepens as alpha -> -2 (R^2 mu ~ -47 at alpha = -1.9): resolve it at the smallest R
                res, *_ = run_case(n, 'sph', 'c', al, 1.0, R, N=60 if R < 0.05 else 36)
                row.append(f"{res['n_lms']}/{res['delta']}")
                clean = min(abs(m['mu'].real) for m in res['phys']) > 1e-3
                if a2 < al and clean and res['nW'] == 0:
                    ok_never &= res['n_lms'] in (0, 2)
                if clean:
                    ok_idx &= res['delta'] == 0
            table.append(f"n={n} alpha={al:+.2f}{' (below alpha_2)' if al <= a2 else ''}: " + " ".join(row))
    report("C4a pure de Sitter caps (region between a wall at R and the cosmological horizon, R = 0.02..0.9, n = 3, 4, 5): "
           "thermodynamics says one negative mode everywhere; for alpha in (alpha_2, -2/n) the LMS count is always 0 or 2, "
           "never 1 (below alpha_2 extra l=2-type modes add more) [numerical]", ok_never)
    report("C4b ... and the alpha-independent index is Delta_I = 0 for every cap and every alpha sampled, including "
           "alpha below alpha_2 where the gauge block has negative directions: even procedure I misses the "
           "cosmological-horizon instability [numerical]", ok_idx)
    for line in table:
        note(line + "   (entries: LMS count / Delta_I at R = 0.02 0.1 ... 0.9)")
    # C4c anatomy at small R: a wall mode with mu ~ -c/R^2 and the sphere's l = 0 mode
    ok, rows = True, []
    for al in (-0.6, -1.0, -1.3):
        lam = al / 2
        mu0 = 6 / (1 + 4 * lam)
        res, *_ = run_case(4, 'sph', 'c', al, 1.0, 0.005, N=40)
        res2, *_ = run_case(4, 'sph', 'c', al, 1.0, 0.0025, N=40)
        wall = [m['mu'].real for m in res['phys'] if m['ns'] > 0 and m['mu'].real < -100]
        wall2 = [m['mu'].real for m in res2['phys'] if m['ns'] > 0 and m['mu'].real < -100]
        l0 = [m['mu'].real for m in res['phys'] if m['ns'] < 0 and m['mu'].real < 0]
        c1, c2 = wall[0] * 0.005 ** 2, wall2[0] * 0.0025 ** 2
        ok &= len(wall) == 1 and len(l0) == 1 and abs(l0[0] - mu0) < 0.02 * abs(mu0) and abs(c1 - c2) < 0.01 * abs(c1)
        rows.append(f"alpha={al}: R^2 mu_wall = {c1:.4f} ({c2:.4f} at R/2), l0-like {l0[0]:.4f} vs mu_0(S^4) {mu0:.4f}")
    report("C4c at small R the two LMS negative modes of a d=4 cap are a positive-norm mode localised at the wall, with "
           "R^2 mu -> const, and a negative-norm mode converging to the sphere's l=0 mode mu_0 = 6/(1+4 lam): the cap "
           "inherits the S^n defect of S4; in the index the two cancel [numerical]", ok, "; ".join(rows))
    # C4d the two merge into a complex pair whose real part crosses zero: a change of count by 2 with no zero mode
    ok, rows = True, []
    for al in (-0.6, -1.0, -1.3):
        Rs = np.linspace(0.12, 0.8, 35)
        prev = None
        cross = None
        for R in Rs:
            res, *_ = run_case(4, 'sph', 'c', al, 1.0, R, N=36)
            pair = [m for m in res['phys'] if m['ns'] == 0]
            low = min(pair, key=lambda m: m['mu'].real) if pair else None
            if low is not None and prev is not None and prev < 0 <= low['mu'].real:
                cross = R
                break
            prev = low['mu'].real if low is not None else prev
        ok &= cross is not None
        rows.append(f"alpha={al}: Re mu of the complex pair crosses 0 near R = {cross}")
    report("C4d in d=4 caps the two modes collide (complex bubble) and the real part of the complex pair crosses zero at "
           "R ~ 0.5-0.6: the LMS count drops 2 -> 0 without any zero mode, outside LMS's marginal-stability argument "
           "[numerical]", ok, "; ".join(rows))


# =============================================================================================== A: l = 1 sector

def run_A():
    section("A", "The angular-momentum-one sector (n = 4): conformal-Killing directions in a cavity")
    t0 = time.time()
    l1_forms(4)
    note(f"l=1 reduced forms built in {time.time() - t0:.0f} s")
    n = 4
    # A1 near-CKV gauge modes: G_min -> 4(1 + n lam) as R -> 0 and negative below R_*(alpha)
    ok, rows, Rstar = True, [], {}
    for al in (-0.6, -1.0, -1.4):
        lam = al / 2
        ckv = 4 * (1 + n * lam)
        g1 = run_case(n, 'l1', 'c', al, 1.0, 0.01, N=36)[0]['gev'][0]
        g2 = run_case(n, 'l1', 'c', al, 1.0, 0.02, N=36)[0]['gev'][0]
        extrap = 2 * g1 - g2                                   # G_min(R) = ckv + O(R): linear extrapolation to R = 0
        ok &= g1 < 0 and abs(extrap - ckv) < 0.03 * abs(ckv)
        res = dict(gev=[g1])
        g = lambda R: run_case(n, 'l1', 'c', al, 1.0, R, N=30)[0]['gev'][0]
        Rs = np.linspace(0.02, 0.95, 48)
        vals = [g(R) for R in Rs]
        i = next(k for k in range(len(Rs) - 1) if vals[k] < 0 <= vals[k + 1])
        Rstar[al] = so.brentq(g, Rs[i], Rs[i + 1], xtol=1e-6)
        ok &= all(v > 0 for v in vals[i + 1:])
        rows.append(f"alpha={al}: G_min(R=0.01) = {g1:.3f}, extrapolated {extrap:.3f} (CKV value {ckv:.2f}), "
                    f"R_* = {Rstar[al]:.4f}")
    report("A1 d=4 de Sitter caps, l=1 sector: the lowest gauge-operator eigenvalue tends to the conformal-Killing value "
           "4(1+n lam) < 0 as R -> 0 and is negative for R < R_*(alpha), positive above: LMS's gauge-positivity "
           "condition fails for small caps at every alpha in the window [numerical]", ok, "; ".join(rows))
    # A2 at R_* a physical mode is forced through zero (signature conservation)
    ok, rows = True, []
    for al, Rs_ in Rstar.items():
        lo, *_ = run_case(n, 'l1', 'c', al, 1.0, Rs_ * 0.997, N=36)
        hi, *_ = run_case(n, 'l1', 'c', al, 1.0, Rs_ * 1.003, N=36)
        near_lo = min(lo['phys'], key=lambda m: abs(m['mu']))
        near_hi = min(hi['phys'], key=lambda m: abs(m['mu']))
        flip = near_lo['ns'] * near_hi['ns'] < 0 and np.sign(near_lo['mu'].real) != np.sign(near_hi['mu'].real)
        ok &= flip and abs(hi['n_lms'] - lo['n_lms']) == 1
        rows.append(f"alpha={al}: {near_lo['mu'].real:+.4f}{'+' if near_lo['ns'] > 0 else '-'} -> "
                    f"{near_hi['mu'].real:+.4f}{'+' if near_hi['ns'] > 0 else '-'}, count {lo['n_lms']}->{hi['n_lms']}")
    report("A2 ... and across R_*(alpha) (bracket +-0.3%) a physical l=1 mode passes through zero while its norm flips "
           "sign: an alpha-dependent, non-thermodynamic change of the LMS count (the E5 mechanism realised in a cavity) "
           "[numerical]", ok, "; ".join(rows))
    # A4 the index does not see it
    ok, rows = True, []
    for al in (-0.6, -1.0, -1.4):
        cnts, idx = [], []
        for R in (0.01, 0.03, 0.08, 0.15, 0.3, 0.45, 0.6, 0.8):
            res, *_ = run_case(n, 'l1', 'c', al, 1.0, R, N=40)
            cnts.append(res['n_lms'])
            idx.append(res['delta'])
        ok &= all(d == 0 for d in idx)
        rows.append(f"alpha={al}: LMS {cnts}, index {idx}")
    report("A4 in the l=1 sector of the caps the index Delta_I is 0 at every R and alpha (alpha-independent), while the LMS "
           "count takes the values 0, 1, 2 depending on alpha and R [numerical]", ok, "; ".join(rows))
    # A3 controls: flat black-hole cavities (no negative l=1 mode) vs de Sitter black holes in large cavities (dipole)
    ok, rows = True, []
    for y0 in (1.3, 1.8, 3.0, 6.0):
        fnum, Lam = background(n, 0, 1.0)
        dom = Domain(1.0, y0, 36)
        res = analyze(sector(n, 'l1').build(dom, -1.0, Lam, fnum, horizon=0, wall=1))
        ok &= res['n_lms'] == 0 and res['nW'] == 0
    rows.append("flat: no negative l=1 mode for y0 = 1.3..6")
    for (rb, R, expect) in ((0.1, 0.14, 0), (0.1, 0.5, 1), (0.1, 0.9, 1), (0.3, 0.78, 1)):
        res, *_ = run_case(n, 'l1', 'b', -1.0, rb, R, N=36)
        ok &= res['n_lms'] == expect and (expect == 0 or res['phys'][0]['ns'] > 0)
        rows.append(f"dS r_b={rb} R={R}: {res['n_lms']} ({fmt(res['phys'], 1)})")
    report("A3 controls (alpha = -1): flat-space black-hole cavities have no negative l=1 mode; a de Sitter black hole in "
           "a large cavity has one positive-norm l=1 negative mode (the static-patch centre is a maximum of the "
           "potential: a dynamical dipole instability, not a thermodynamic one) [numerical]", ok, "; ".join(rows))


# =============================================================================================== main

def main(argv):
    t0 = time.time()
    print(f"lms_lambda_positive_checks.py  python {sys.version.split()[0]}  numpy {np.__version__}  "
          f"scipy {__import__('scipy').__version__}  sympy {sp.__version__}")
    sections = [a.upper() for a in argv] or ['S', 'V', 'C', 'A']
    for s in sections:
        {'S': run_S, 'V': run_V, 'C': run_C, 'A': run_A}[s]()
    print()
    for k, (p, f) in SECTION_COUNTS.items():
        print(f"section {k}: {p} passed, {f} failed")
    print(f"TOTAL: {sum(RESULTS)}/{len(RESULTS)} checks passed   ({time.time() - t0:.1f} s)")
    return 0 if all(RESULTS) else 1


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
