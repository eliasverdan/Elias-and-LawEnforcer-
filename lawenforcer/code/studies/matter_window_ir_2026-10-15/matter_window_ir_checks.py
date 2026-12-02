"""Infrared test of the corrected LMS matter conjecture (15 Oct 2026).

Einstein + non-minimally coupled scalar, S_E = int sqrt(g)[-F(phi)R/2 + Z(dphi)^2/2 + U(phi)] - oint sqrt(gamma) F K,
linearised about Euclidean Schwarzschild-AdS_4 with a constant scalar phi0, in a spherical Dirichlet cavity (canonical
ensemble, Liu-Marolf-Santos arXiv:2310.08555 Sec. 3). Field-space metric
    G(h, p) = G_lam(h, h) + 2 beta p tr h + c p^2,   G_lam(h, h') = tr(hh') + lam tr h tr h'   (LMS: alpha = 2 lam).
The LMS rule (rotate negative-norm modes; a mode is unstable iff Re mu < 0) is applied to the static spherically
symmetric (l = 0) sector, and the count of unstable modes is compared with thermodynamics (sign of the specific heat).
Run
    python matter_window_ir_checks.py              (all sections)
    python matter_window_ir_checks.py A B          (selected sections)
Sections: A symbolic, B validation, C the thermodynamic mode, D the (lam, beta, c, J) grid, E the infrared criterion.
Every check prints PASS or FAIL and a tag: [symbolic], [exact], [numerical], [numerical, sampled].

Conventions (those of ../matter_window_2026-10-15/NOTE.md): n = 4, F0 = F(phi0) = 2, Z = 1, J = -F'(phi0)/2 (= xi phi0
for F = M^2 - xi phi^2). Hess = second variation of S_E (with GHY; Dirichlet data h_ij = 0, p = 0 on the wall), so
Hess = int [h^ab dE_ab + p dE_phi]; N = int sqrt(g) G. Physical modes: eigenvalues of (Hess + w K, N) that do not move
with w, K = int |P^dag v|^2, P^dag v = -2(div h + lam d tr h + beta dp). With F0 = 2 the eigenvalues are 1/2 of LMS's
(their 1/16 pi G = 2). AdS radius ell = 1; cavity wall r0 = 3 sqrt(3/11), so the thermodynamic transition is at
r+ = sqrt(3/11) (LMS's y+ = sqrt(3/11), y0 = 3).
Einstein-frame data: K0 = Z + 4(n-1)J^2/((n-2)F0), a_S = -4J/((n-2)F0), h_E = h + a_S p g, kappa = 2 Lambda/(n-2),
m^2 = Einstein-frame scalar mass, beta_E = beta - a_S(1+n lam), C = c - 2n beta a_S + n(1+n lam) a_S^2 (the norm of
the Einstein-frame scalar direction (h, p) = (-a_S g, 1)).
"""
import itertools
import math
import sys
import time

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
lam_s, Lam_s, beta_s, c_s, F0_s, J_s, Z_s, mu2_s = sp.symbols('lam Lam beta c F0 J Z mu2')
PARAMS = (lam_s, Lam_s, beta_s, c_s, F0_s, J_s, Z_s, mu2_s)
N_DIM = 4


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
    """Static metric diag(f, 1/f, r^2 dOmega_{n-2}); f undetermined unless given (on-shell f is supplied numerically)."""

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

    def lin_curv(self, h):
        """First-order Ricci tensor and scalar curvature, directly from first-order Christoffel symbols."""
        n, X, G0, gi = self.n, self.X, self.G0, self.gi
        d = lambda e, i: sp.diff(e, X[i])
        G1 = [[[sum(gi[a, dd] * (sp.Rational(1, 2) * (d(h[dd, c], b) + d(h[dd, b], c) - d(h[b, c], dd))
                                 - sum(h[dd, e] * G0[e][b][c] for e in range(n))) for dd in range(n))
                for c in range(n)] for b in range(n)] for a in range(n)]
        Ric1 = ricci(G0, G1, X, n)
        hup = gi * h * gi
        R1 = (-sum(hup[a, b] * self.Ric0[a, b] for a in range(n) for b in range(n))
              + sum(gi[a, b] * Ric1[a, b] for a in range(n) for b in range(n)))
        return Ric1, R1

    def scalar_hessian(self, p):
        n, X, G0 = self.n, self.X, self.G0
        H = sp.Matrix(n, n, lambda a, b: sp.diff(p, X[a], X[b]) - sum(G0[e][a][b] * sp.diff(p, X[e]) for e in range(n)))
        return H, sum(self.gi[a, b] * H[a, b] for a in range(n) for b in range(n))

    def lin_eom(self, h, p, Lam, F0, J, Z, mu2):
        """First-order E_ab = (1/sqrt g) dS/dg^ab-dual (lower indices) and E_phi at (g, phi0) with G_ab + Lam g_ab = 0
        and U'(phi0) = -J Rbar:  dE_ab = (F0/2) d[G_ab + Lam g_ab] + J (nabla_a nabla_b p - g_ab box p - kappa p g_ab),
        dE_phi = J dR + mu2 p - Z box p, mu2 = U''(phi0) - F''(phi0) Rbar/2, kappa = 2 Lam/(n-2)."""
        n = self.n
        Ric1, R1 = self.lin_curv(h)
        EGR = Ric1 - h * self.R0 / 2 - self.g * R1 / 2 + Lam * h
        Hp, boxp = self.scalar_hessian(p)
        kap = 2 * Lam / (n - 2)
        Eab = F0 / 2 * EGR + J * (Hp - self.g * boxp - kap * p * self.g)
        Ephi = J * R1 + mu2 * p - Z * boxp
        return Eab, Ephi, R1

    def trace(self, h):
        return sum(self.gi[a, b] * h[a, b] for a in range(self.n) for b in range(self.n))

    def cov_h(self, h):
        n, X, G0 = self.n, self.X, self.G0
        return [[[sp.diff(h[a, b], X[c]) - sum(G0[e][c][a] * h[e, b] + G0[e][c][b] * h[a, e] for e in range(n))
                  for b in range(n)] for a in range(n)] for c in range(n)]

    def div_h(self, h):
        Dh = self.cov_h(h)
        n, gi = self.n, self.gi
        return [sum(gi[c, a] * Dh[c][a][b] for c in range(n) for a in range(n)) for b in range(n)]

    def div_covector(self, v):
        n, X, G0, gi = self.n, self.X, self.G0, self.gi
        return sum(gi[a, b] * (sp.diff(v[b], X[a]) - sum(G0[e][a][b] * v[e] for e in range(n)))
                   for a in range(n) for b in range(n))

    def div_sym2(self, T):
        """nabla^a T_ab for a symmetric covariant 2-tensor."""
        return self.div_h(T)


def l0_fields(red):
    """tau-independent, SO(n-1)-invariant sector: h = a f dtau^2 + b dr^2/f + c r^2 dOmega^2, scalar p(r)."""
    a, b, c, p = [sp.Function(s)(r) for s in ('a', 'b', 'c', 'p')]
    g = red.g
    h = sp.diag(*([a * red.f, b / red.f] + [c * g[i, i] for i in range(2, red.n)]))
    return h, p, (a, b, c, p)


def to_bilinear(expr, funcs):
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
        c = sp.simplify(coef)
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


def l0_forms(n):
    """Hess, norm, gauge-breaking term and wall gauge row on (a, b, c, p); gauge operator forms on xi = Xi(r) dr."""
    if n in _FORMS:
        return _FORMS[n]
    t0 = time.time()
    red = Reduction(n)
    h, p, F = l0_fields(red)
    gi, sg = red.gi, red.sqrtg
    Eab, Ephi, _ = red.lin_eom(h, p, Lam_s, F0_s, J_s, Z_s, mu2_s)
    hup = gi * h * gi
    hess = sg * (sum(hup[a, b] * Eab[a, b] for a in range(n) for b in range(n)) + p * Ephi)
    trh = red.trace(h)
    norm = sg * (sum(hup[a, b] * h[a, b] for a in range(n) for b in range(n)) + lam_s * trh ** 2
                 + 2 * beta_s * p * trh + c_s * p ** 2)
    divh = red.div_h(h)
    Pd = [-2 * (divh[b] + lam_s * sp.diff(trh, red.X[b]) + beta_s * sp.diff(p, red.X[b])) for b in range(n)]
    gauge = sg * sum(gi[a, b] * Pd[a] * Pd[b] for a in range(n) for b in range(n))
    at_pt = {x: sp.pi / 3 for x in red.th}                    # spherically symmetric: angular factor is common
    ang0 = sp.nsimplify(sp.simplify((sg / r ** (n - 2)).subs(at_pt)))
    strip = lambda e: sp.expand(e.subs(at_pt) / ang0)
    out = dict(hess=to_bilinear(strip(hess), list(F)), norm=to_bilinear(strip(norm), list(F)),
               gauge=to_bilinear(strip(gauge), list(F)), gbc=linear_rows(sp.simplify(Pd[1] * r * red.f), list(F)))
    Xi = sp.Function('Xi')(r)
    xi = [0, Xi] + [0] * (n - 2)
    X, G0 = red.X, red.G0
    D = sp.Matrix(n, n, lambda a, b: sp.diff(xi[b], X[a]) - sum(G0[e][a][b] * xi[e] for e in range(n)))
    hl = D + D.T                                              # L_xi g; its scalar part is xi.grad(phi0) = 0
    hlu = gi * hl * gi
    trl = red.trace(hl)
    normP = sg * (sum(hlu[a, b] * hl[a, b] for a in range(n) for b in range(n)) + lam_s * trl ** 2)
    xx = sg * sum(gi[a, b] * xi[a] * xi[b] for a in range(n) for b in range(n))
    out['G'] = to_bilinear(strip(normP), [Xi])
    out['W'] = to_bilinear(strip(xx), [Xi])
    out['time'] = time.time() - t0
    _FORMS[n] = out
    return out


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
    """[r+, r0] with Chebyshev collocation in r and Gauss-Legendre quadrature (horizon at r1, wall at r2)."""

    def __init__(self, r1, r2, N, nq=None):
        self.r1, self.r2, self.N = r1, r2, N
        x, D = cheb(N)
        self.x = x
        nq = nq or (2 * N + 20)
        xg, wg = np.polynomial.legendre.leggauss(nq)
        self.rq = r1 + (r2 - r1) * (xg + 1) / 2
        self.wq = wg * (r2 - r1) / 2
        self.Du = D * 2 / (r2 - r1)
        I = bary_matrix(x, xg)
        self.rows_q = [I, I @ self.Du, I @ self.Du @ self.Du]

    def endpoint(self, which):
        I = bary_matrix(self.x, np.array([-1.0 if which == 0 else 1.0]))
        return [I[0], (I @ self.Du)[0], (I @ self.Du @ self.Du)[0]]


_F0n, _F1n, _F2n = sp.symbols('f0 f1 f2')


def _lamb(c):
    e = c.subs(sp.Derivative(fF(r), (r, 2)), _F2n).subs(sp.Derivative(fF(r), r), _F1n).subs(fF(r), _F0n)
    return sp.lambdify((r, _F0n, _F1n, _F2n) + PARAMS, e, 'numpy')


class Engine:
    """Numerical quadratic forms of the l = 0 sector (fields a, b, c, p), dimension n."""

    def __init__(self, n=N_DIM):
        F = l0_forms(n)
        self.n, self.nf = n, 4
        self.terms = {key: [(i, p, j, q, _lamb(c)) for (i, p, j, q, c) in F[key]]
                      for key in ('hess', 'norm', 'gauge', 'G', 'W')}
        self.gbc = [(k, p, _lamb(c)) for (k, p, c) in F['gbc']]
        self.forms = F

    def _assemble(self, dom, key, nfield, fv, pars):
        N1 = dom.N + 1
        A = np.zeros((nfield * N1, nfield * N1))
        rows = dom.rows_q
        for (i, p, j, q, fn) in self.terms[key]:
            cv = fn(dom.rq, fv[0], fv[1], fv[2], *pars) * np.ones_like(dom.rq)
            A[i * N1:(i + 1) * N1, j * N1:(j + 1) * N1] += rows[p].T @ ((dom.wq * cv)[:, None] * rows[q])
        return A

    def build(self, dom, fnum, pars):
        """pars = (lam, Lam, beta, c, F0, J, Z, mu2)."""
        fv = (fnum[0](dom.rq), fnum[1](dom.rq), fnum[2](dom.rq))
        nf, N1 = self.nf, dom.N + 1
        M = {}
        for key in ('hess', 'norm', 'gauge'):
            A = self._assemble(dom, key, nf, fv, pars)
            M[key + '_asym'] = np.max(np.abs(A - A.T)) / max(np.max(np.abs(A)), 1e-300)
            M[key] = (A + A.T) / 2
        M['G'] = self._assemble(dom, 'G', 1, fv, pars)
        M['W'] = self._assemble(dom, 'W', 1, fv, pars)
        M['G'], M['W'] = (M['G'] + M['G'].T) / 2, (M['W'] + M['W'].T) / 2
        e0, e1 = dom.endpoint(0), dom.endpoint(1)

        def e(k, p, end, coef=1.0, nfield=nf):
            v = np.zeros(nfield * N1)
            v[k * N1:(k + 1) * N1] = coef * (e0 if end == 0 else e1)[p]
            return v
        rw = dom.r2
        fw = (fnum[0](rw), fnum[1](rw), fnum[2](rw))
        rows = [e(0, 0, 0) - e(1, 0, 0),                    # no conical defect at the horizon: a = b
                e(0, 0, 1), e(2, 0, 1), e(3, 0, 1)]           # Dirichlet wall: h_tautau = angular part = p = 0
        row = np.zeros(nf * N1)
        for (k, p, fn) in self.gbc:
            row += e(k, p, 1, float(fn(rw, fw[0], fw[1], fw[2], *pars)))
        rows.append(row)                                      # LMS: P^dag v = 0 at the wall (now with beta p')
        M['C'] = np.array(rows)
        M['Cg'] = np.array([e(0, 0, 1, nfield=1)])            # gauge parameters vanish on the wall
        M['dom'] = dom
        return M


def analyze(M, betas=(1.0, 2.7), keep_vectors=False):
    """Physical spectrum, gauge-operator spectrum, LMS count, index Delta_I, inertia of the norm."""
    Z = sla.null_space(M['C'])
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
                ns = 0
                vec = Z @ v if keep_vectors else None
            else:
                vr = np.real(v * np.exp(-1j * np.angle(v[np.argmax(np.abs(v))])))
                ns = int(np.sign(vr @ Nr @ vr))
                vec = Z @ vr if keep_vectors else None
            phys.append(dict(mu=w, ns=ns, vec=vec))
    phys.sort(key=lambda m: m['mu'].real)
    Zg = sla.null_space(M['Cg'])
    gev = sla.eigh(Zg.T @ M['G'] @ Zg, Zg.T @ M['W'] @ Zg, eigvals_only=True)
    nW = int(np.sum(gev < 0))
    neg = [m for m in phys if m['mu'].real < 0]
    n_lms = len(neg)
    delta = sum(1 for m in neg if m['ns'] > 0) - sum(1 for m in neg if m['ns'] < 0) - nW
    nneg_N = int(np.sum(np.linalg.eigvalsh(Nr) < 0))
    # Hess + w K = Hess|slice (+) w K|gauge with K|gauge >= 0, so n_-(Hess + w K) = n_-(Hess|slice): metric-independent;
    # Delta_I = n_-(Hess|slice) - n_-(N) by Haynsworth additivity, without identifying eigenvectors
    nneg_HK = int(np.sum(np.linalg.eigvalsh(Hr + betas[0] * Kr) < 0))
    return dict(phys=phys, gev=gev, nW=nW, n_lms=n_lms, delta=delta, n_negnorm=sum(1 for m in neg if m['ns'] < 0),
                n_cplx=sum(1 for m in neg if m['ns'] == 0), nneg_N=nneg_N, nneg_HK=nneg_HK,
                delta_inertia=nneg_HK - nneg_N, Z=Z)


def fmt(phys, k=4):
    out = []
    for m in phys[:k]:
        w = m['mu']
        out.append('(%.4g%+.3gi)' % (w.real, w.imag) if m['ns'] == 0 else '%.4g%s' % (w.real, '+' if m['ns'] > 0 else '-'))
    return ' '.join(out)


# =============================================================================================== model and parameters

n = N_DIM
F0V, ZV = 2.0, 1.0                                 # NOTE.md normalisation: F0 = 2, Z = 1
ELL = 1.0
R_WALL = 3 * math.sqrt(3 / 11)                     # cavity radius; thermodynamic transition at r+ = sqrt(3/11)
R_STAR = math.sqrt(3 / 11)
_ENGINE = []


def engine():
    if not _ENGINE:
        _ENGINE.append(Engine(n))
    return _ENGINE[0]


def background(rp, s=1, ell=ELL):
    """f = 1 + s r^2/ell^2 - mu/r^(n-3) with f(r+) = 0 (s = 1 AdS, s = 0 flat); Lambda = -s(n-1)(n-2)/(2 ell^2)."""
    k = n - 3
    mu = rp ** k * (1 + s * rp ** 2 / ell ** 2)
    f = lambda x: 1 + s * x ** 2 / ell ** 2 - mu / x ** k
    f1 = lambda x: 2 * s * x / ell ** 2 + k * mu / x ** (k + 1)
    f2 = lambda x: 2 * s / ell ** 2 - k * (k + 1) * mu / x ** (k + 2)
    return (f, f1, f2), -s * (n - 1) * (n - 2) / (2 * ell ** 2)


def derived(lam, beta, c, J, m2, Lam, F0=F0V, Z=ZV):
    kap = 2 * Lam / (n - 2)
    K0 = Z + 4 * (n - 1) * J ** 2 / ((n - 2) * F0)
    aS = -4 * J / ((n - 2) * F0)
    mu2 = K0 * m2 + 4 * J ** 2 * (n * kap) / ((n - 2) * F0)       # Jordan-frame U'' - F'' Rbar/2
    betaE = beta - aS * (1 + n * lam)
    C = c - 2 * n * beta * aS + n * (1 + n * lam) * aS ** 2
    cE = c - n * beta ** 2 / (1 + n * lam) if abs(1 + n * lam) > 1e-14 else float('nan')
    return dict(K0=K0, aS=aS, mu2=mu2, betaE=betaE, C=C, cE=cE, kap=kap)


def W1_expr(lam, beta, c):
    return (1 + n * lam) * c - n * beta ** 2


def W2_expr(lam, beta, c, J, F0=F0V, Z=ZV):
    return 4 * Z * (1 + n * lam) - (n - 2) * F0 * (c * (1 + lam) - beta ** 2) - 8 * (n - 1) * beta * J


def in_window(lam, beta, c, J):
    return lam > -1 and W1_expr(lam, beta, c) < 0 and W2_expr(lam, beta, c, J) < 0


def K_IR(lam, beta, c, J, m2, Lam, F0=F0V, Z=ZV):
    """4 tr(adj(R) A(L)) = L W2 + K_IR for the per-level trace-scalar pencil (A(L), R)."""
    d = derived(lam, beta, c, J, m2, Lam, F0, Z)
    return (n - 2) * F0 * d['C'] * d['kap'] + 4 * (1 + n * lam) * d['K0'] * m2


def per_level_pencil(lam, beta, c, J, m2, Lam, L, F0=F0V, Z=ZV):
    """Einstein-frame trace-scalar system on a common Laplace level -box = L (Sec. E): A(L) x = mu R x, x = (t, p)."""
    d = derived(lam, beta, c, J, m2, Lam, F0, Z)
    g = F0 * (n - 2) / 4
    A = np.array([[g * (d['kap'] - (1 + lam) * L), -g * d['betaE'] * L], [0.0, d['K0'] * (L + m2)]])
    R = np.array([[1 + n * lam, n * d['betaE']], [d['betaE'], d['C']]])
    return A, R


def per_level_unstable(lam, beta, c, J, m2, Lam, levels):
    """Number of per-level eigenvalues with Re mu < 0, summed over the given Laplace levels."""
    tot = 0
    for L in levels:
        A, R = per_level_pencil(lam, beta, c, J, m2, Lam, L)
        w = sla.eig(A, R, right=False)
        tot += int(np.sum(np.real(w) < 0))
    return tot


def pars_jordan(lam, beta, c, J, m2, Lam):
    d = derived(lam, beta, c, J, m2, Lam)
    return (lam, Lam, beta, c, F0V, J, ZV, d['mu2'])


def pars_einstein(lam, beta, c, J, m2, Lam):
    d = derived(lam, beta, c, J, m2, Lam)
    return (lam, Lam, d['betaE'], d['C'], F0V, 0.0, d['K0'], d['K0'] * m2)


def run(rp, lam, beta, c, J, m2=0.0, N=36, frame='J', s=1, r0=None, keep_vectors=False):
    fnum, Lam = background(rp, s)
    pars = pars_jordan(lam, beta, c, J, m2, Lam) if frame == 'J' else pars_einstein(lam, beta, c, J, m2, Lam)
    dom = Domain(rp, r0 or R_WALL, N)
    M = engine().build(dom, fnum, pars)
    res = analyze(M, keep_vectors=keep_vectors)
    res['M'], res['fnum'], res['Lam'] = M, fnum, Lam
    return res


_LEVELS = {}


def dirichlet_levels(rp, s=1, r0=None, N=48, k=14):
    """Dirichlet spectrum of -box on static l = 0 scalars in the cavity (regular at the horizon)."""
    key = (round(rp, 12), s, r0, N)
    if key not in _LEVELS:
        fnum, Lam = background(rp, s)
        dom = Domain(rp, r0 or R_WALL, N)
        M = engine().build(dom, fnum, (-0.5, Lam, 0.0, 1.0, F0V, 0.0, 1.0, 0.0))
        N1 = dom.N + 1
        sl = slice(3 * N1, 4 * N1)
        Zc = sla.null_space(dom.endpoint(1)[0][None, :])
        w = sla.eigh(Zc.T @ M['hess'][sl, sl] @ Zc, Zc.T @ M['norm'][sl, sl] @ Zc, eigvals_only=True)
        _LEVELS[key] = w[:k]
    return _LEVELS[key]


def predicted_count(rp, lam, beta, c, J, m2=0.0, s=1, r0=None):
    """Thermodynamic count + per-level count (Sec. E) over the cavity's Dirichlet levels."""
    Lam = background(rp, s)[1]
    return thermo_count(rp, s, r0) + per_level_unstable(lam, beta, c, J, m2, Lam, dirichlet_levels(rp, s, r0))


# =============================================================================================== thermodynamics

rp_s, r0_s, x_s = sp.symbols('r_p r_0 x', positive=True)


def T_wall_expr(s=1):
    """Local temperature at the wall: f'(r+)/(4 pi sqrt f(r0)), ell = 1."""
    mu = rp_s ** (n - 3) * (1 + s * rp_s ** 2)
    f = 1 + s * x_s ** 2 - mu / x_s ** (n - 3)
    return sp.diff(f, x_s).subs(x_s, rp_s) / (4 * sp.pi * sp.sqrt(f.subs(x_s, r0_s)))


_DT = {}


def dTdr(rp, s=1, r0=None):
    if s not in _DT:
        _DT[s] = sp.lambdify((rp_s, r0_s), sp.diff(T_wall_expr(s), rp_s), 'mpmath')
    return float(_DT[s](rp, r0 or R_WALL))


def thermo_count(rp, s=1, r0=None):
    """Thermodynamic negative modes of the canonical ensemble: 1 if the specific heat at the wall is negative."""
    return 1 if dTdr(rp, s, r0) < 0 else 0


def lms_ystar(y0, d=4):
    """LMS Sec. 3.1 (eq. ypstar of the arXiv source): y+* as a function of y0 = r0/r+."""
    A = sp.Rational(d - 3, 2 * (d - 1)) - (3 * d - 11 + 2 * y0 ** (d - 3)) / (2 * (d - 3 + 2 * y0 ** (d - 1)))
    B = sp.Rational(d - 3, d - 1) / y0 ** 2 * ((d - 3 + (d - 1) * y0 ** 2) / (d - 3 + 2 * y0 ** (d - 1)) - 1)
    return sp.sqrt(A + sp.sqrt(A ** 2 - B))


# =============================================================================================== A: symbolic

def run_A():
    section("A", "Symbolic: the l = 0 Einstein-scalar fluctuation problem on Schwarzschild-AdS_4")
    ell, m0 = sp.symbols('ell m0', positive=True)
    fon = 1 + r ** 2 / ell ** 2 - m0 / r
    Lam_on = -sp.Rational((n - 1) * (n - 2), 2) / ell ** 2
    kap_on = 2 * Lam_on / (n - 2)
    Rbar = n * kap_on
    t0 = time.time()
    red = Reduction(n, f=fon)
    ok_bg = sp.simplify(red.Ric0 - red.R0 * red.g / 2 + Lam_on * red.g) == sp.zeros(n, n)
    h, p, (a, b, c, ph) = l0_fields(red)
    th = red.th
    # A1 direct expansion of the action to second order versus the linearised field equations
    eps, F2, U2 = sp.symbols('eps F2 U2')
    gfull = sp.diag(fon * (1 + eps * a), (1 + eps * b) / fon, r ** 2 * (1 + eps * c),
                    r ** 2 * sp.sin(th[0]) ** 2 * (1 + eps * c))
    Gf = christoffel(gfull, red.X)
    Ricf = ricci(Gf, None, red.X, n)
    gif = gfull.inv()
    Rf = sum(gif[i, j] * Ricf[i, j] for i in range(n) for j in range(n))
    sqrtgf = sp.sqrt((1 + eps * a) * (1 + eps * b)) * r ** 2 * (1 + eps * c) * sp.sin(th[0])
    U0, U1 = F0_s * Lam_on, -J_s * Rbar
    phi = eps * ph
    Lf = sqrtgf * (-(F0_s - 2 * J_s * phi + F2 * phi ** 2 / 2) * Rf / 2 + Z_s * gif[1, 1] * sp.diff(phi, r) ** 2 / 2
                   + U0 + U1 * phi + U2 * phi ** 2 / 2)
    at = {th[0]: sp.pi / 3}
    L1 = sp.simplify((sp.diff(Lf, eps).subs(eps, 0) / sp.sin(th[0])).subs(at))
    L2 = sp.simplify((sp.diff(Lf, eps, 2).subs(eps, 0) / 2 / sp.sin(th[0])).subs(at))

    def EL(L, q):
        return sp.diff(L, q) - sp.diff(sp.diff(L, sp.diff(q, r)), r) + sp.diff(sp.diff(L, sp.diff(q, r, 2)), r, 2)

    Eab, Ephi, R1 = red.lin_eom(h, ph, Lam_on, F0_s, J_s, Z_s, mu2_s)
    sg = sp.simplify((red.sqrtg / sp.sin(th[0])).subs(at))
    claims = {a: sg * Eab[0, 0] / fon, b: sg * fon * Eab[1, 1], c: sg * (n - 2) * Eab[2, 2] / r ** 2, ph: sg * Ephi}
    ok1 = all(sp.simplify(EL(L1, q)) == 0 for q in (a, b, c, ph))
    ok2 = all(sp.simplify((EL(L2, q) - claims[q].subs(at)).subs(U2, mu2_s + F2 * Rbar / 2)) == 0
              for q in (a, b, c, ph))
    report("A1 d=4 SAdS (f = 1 + r^2/ell^2 - m0/r, symbolic ell, m0): expanding sqrt(g)[-F R/2 + Z(dphi)^2/2 + U] "
           "directly to O(eps^2) on h = a f dtau^2 + b dr^2/f + c r^2 dOmega^2, phi = phi0 + eps p, the O(eps) part has "
           "zero Euler-Lagrange derivative (background on shell: G + Lam g = 0, U'(phi0) = -J Rbar) and the O(eps^2) "
           "part's Euler-Lagrange derivatives are the linearised equations dE_ab = (F0/2)d(G + Lam g)_ab + J(nabla "
           "nabla p - g box p - kappa p g), dE_phi = J dR + mu2 p - Z box p; U'' and F'' enter only through "
           "mu2 = U'' - F'' Rbar/2 [symbolic]", ok_bg and ok1 and ok2, f"{time.time() - t0:.0f} s")
    # A2 the background condition and the Einstein-frame mass
    ok = True
    for nn in (3, 4, 5):
        phis, Ui = sp.symbols('phi U_i')
        q = sp.Rational(nn, nn - 2)
        Fp = sp.Function('F')(phis)
        Up = sp.Function('U')(phis)
        VE = Up / Fp ** q
        subs = {sp.Derivative(Up, (phis, 2)): sp.Symbol('U2'), sp.Derivative(Up, phis): sp.Symbol('U1'), Up: sp.Symbol('U0'),
                sp.Derivative(Fp, (phis, 2)): sp.Symbol('F2'), sp.Derivative(Fp, phis): -2 * J_s, Fp: F0_s}
        dV = sp.diff(VE, phis).subs(subs)
        LamE = sp.Symbol('LamE')
        RbarE = 2 * nn * LamE / (nn - 2)
        on = {sp.Symbol('U0'): F0_s * LamE, sp.Symbol('U1'): -J_s * RbarE}
        ok &= sp.simplify(dV.subs(on)) == 0
        ok &= sp.simplify(dV.subs(sp.Symbol('U0'), F0_s * LamE).subs(sp.Symbol('U1'), 0)) != 0
        d2V = sp.diff(VE, phis, 2).subs(subs).subs(on) * F0_s ** q
        mu2e = sp.Symbol('U2') - sp.Symbol('F2') * RbarE / 2
        ok &= sp.simplify(d2V - (mu2e - 4 * J_s ** 2 * RbarE / ((nn - 2) * F0_s))) == 0
    report("A2 n=3,4,5: a constant phi0 is a saddle iff U'(phi0) = -J Rbar, i.e. iff phi0 extremises the Einstein-frame "
           "potential V_E = U F^(-n/(n-2)) (NOT U itself, unless J = 0 or Lambda = 0); the Einstein-frame mass is "
           "K0 m^2 = F0^(n/(n-2)) V_E''(phi0) = mu2 - 4 J^2 Rbar/((n-2) F0) [symbolic]", ok)
    # A3 frame map
    t0 = time.time()
    m2_s = sp.Symbol('m2')
    aS = -4 * J_s / ((n - 2) * F0_s)
    K0 = Z_s + 4 * (n - 1) * J_s ** 2 / ((n - 2) * F0_s)
    EJ, EJp, _ = red.lin_eom(h, ph, Lam_on, F0_s, J_s, Z_s, K0 * m2_s + 4 * J_s ** 2 * Rbar / ((n - 2) * F0_s))
    EE, EEp, _ = red.lin_eom(h + aS * ph * red.g, ph, Lam_on, F0_s, 0, K0, K0 * m2_s)
    ok = all(sp.simplify(EJ[i, i] - EE[i, i]) == 0 for i in range(n))
    ok &= sp.simplify(EJp - (EEp + aS * red.trace(EE))) == 0
    report("A3 frame map: with a_S = -4J/((n-2)F0), K0 = Z + 4(n-1)J^2/((n-2)F0), the Jordan-frame linearised equations "
           "are A^T E_Einstein(A v), A(h, p) = (h + a_S p g, p), where the Einstein-frame theory has J = 0, kinetic "
           "coefficient K0 and mass m^2. The Einstein-frame action is block diagonal: pure gravity plus a decoupled "
           "massive scalar [symbolic in F0, J, Z, m^2, ell, m0]", ok, f"{time.time() - t0:.0f} s")
    # A4 matter-free gauge block; linearised Bianchi identity with matter
    t0 = time.time()
    F = l0_forms(n)
    matter = {beta_s, c_s, F0_s, J_s, Z_s, mu2_s}
    ok_g = all(not (sp.sympify(cf).free_symbols & matter) for (_, _, _, _, cf) in F['G'] + F['W'])
    hE = h
    Eab_div = red.div_sym2(Eab)
    ok_b = all(sp.simplify(x) == 0 for x in Eab_div)
    report("A4 (i) the gauge operator G = P^dag P on xi = Xi(r) dr is matter-free (no beta, c, F0, J, Z, mu2): the "
           "pure-gauge directions are (L_xi g, 0) for constant phi0, so LMS's gauge-mode ODE (their Sec. 3.2) carries "
           "over; (ii) the linearised Bianchi identity holds with matter, nabla^a dE_ab = 0 for every (h, p) in the "
           "sector, so physical modes with mu != 0 satisfy the G-orthogonality condition div h + lam d tr h + beta dp "
           "= 0 by themselves [symbolic]", ok_g and ok_b, f"{time.time() - t0:.0f} s")
    # A5 trace lemma with matter (Einstein frame)
    t0 = time.time()
    bE = sp.Symbol('beta_E')
    EE0, EEp0, _ = red.lin_eom(h, ph, Lam_on, F0_s, 0, K0, K0 * m2_s)
    trh = red.trace(h)
    divh = red.div_h(h)
    Dv = [divh[k] + lam_s * sp.diff(trh, red.X[k]) + bE * sp.diff(ph, red.X[k]) for k in range(n)]
    divD = red.div_covector(Dv)
    _, boxt = red.scalar_hessian(trh)
    _, boxp = red.scalar_hessian(ph)
    lhs = red.trace(EE0)
    rhs = F0_s * (n - 2) / 4 * (kap_on * trh + (1 + lam_s) * boxt + bE * boxp - divD)
    ok = sp.simplify(lhs - rhs) == 0 and sp.simplify(EEp0 - K0 * (-boxp + m2_s * ph)) == 0
    report("A5 trace lemma with matter (Einstein frame): g^ab dE_ab = (F0(n-2)/4)[kappa t + (1+lam) box t + beta_E box p "
           "- div D], D = div h + lam d t + beta_E dp, and dE_phi = K0(-box + m^2) p. On physical modes (D = 0, "
           "dE = mu N v) the trace t and the scalar p obey the closed system (F0(n-2)/4)[kappa t + (1+lam) box t + "
           "beta_E box p] = mu[(1+n lam) t + n beta_E p], K0(-box + m^2) p = mu[beta_E t + C p] [symbolic]", ok,
           f"{time.time() - t0:.0f} s")
    # A6 the per-level pencil
    Ls, kp, m2p, lamp, bEp, Cp, K0p, F0p, Jp, betap, cp, Zp = sp.symbols('L kappa m2 lam beta_E C K0 F0 J beta c Z')
    g = F0p * (n - 2) / 4
    A = sp.Matrix([[g * (kp - (1 + lamp) * Ls), -g * bEp * Ls], [0, K0p * (Ls + m2p)]])
    R = sp.Matrix([[1 + n * lamp, n * bEp], [bEp, Cp]])
    aSp = -4 * Jp / ((n - 2) * F0p)
    jord = {K0p: Zp + 4 * (n - 1) * Jp ** 2 / ((n - 2) * F0p), bEp: betap - aSp * (1 + n * lamp),
            Cp: cp - 2 * n * betap * aSp + n * (1 + n * lamp) * aSp ** 2}
    W2J = 4 * Zp * (1 + n * lamp) - (n - 2) * F0p * (cp * (1 + lamp) - betap ** 2) - 8 * (n - 1) * betap * Jp
    W1J = (1 + n * lamp) * cp - n * betap ** 2
    KIR = (n - 2) * F0p * Cp * kp + 4 * (1 + n * lamp) * K0p * m2p
    tr4 = sp.expand(4 * (R.adjugate() * A).trace())
    ok = sp.simplify((tr4 - (Ls * W2J + KIR)).subs(jord)) == 0
    ok &= sp.simplify(R.det().subs(jord) - W1J) == 0
    ok &= sp.simplify(A.det() + g * K0p * ((1 + lamp) * Ls - kp) * (Ls + m2p)) == 0
    report("A6 per-level pencil (A(L), R), -box = L on both t and p: 4 tr(adj(R) A(L)) = L W2 + K_IR with W2 = "
           "4Z(1+n lam) - (n-2)F0(c(1+lam) - beta^2) - 8(n-1) beta J (exactly NOTE.md's W2 in Jordan variables) and "
           "K_IR = (n-2) F0 C kappa + 4(1+n lam) K0 m^2; det R = (1+n lam)c - n beta^2 (NOTE.md's W1); det A(L) = "
           "-(n-2)F0 K0 [(1+lam)L - kappa](L + m^2)/4 < 0 for AdS, m^2 >= 0. Hence, inside the per-wave window, level "
           "L is stable iff L W2 + K_IR < 0: the per-wave W2 is the L -> infinity end, and since the condition is "
           "linear in L it holds at every level iff it holds at both ends (W2 < 0 and K_IR <= 0) [symbolic]", ok)


# =============================================================================================== B: validation

def run_B():
    section("B", "Validation: thermodynamics, LMS reproduction, frame equivalence, decoupling, convergence")
    # B1 thermodynamic transition, exact
    T = T_wall_expr(1)
    dT = sp.diff(T, rp_s)
    rs = sp.sqrt(sp.Rational(3, 11))
    ok = sp.simplify(dT.subs({rp_s: rs, r0_s: 3 * rs})) == 0
    ok &= sp.simplify(lms_ystar(sp.Integer(3)) - rs) == 0
    sgn = [sp.sign(sp.N(dT.subs({rp_s: v, r0_s: 3 * rs}), 30)) for v in (sp.Rational(3, 10), sp.Rational(9, 10))]
    ok &= sgn == [-1, 1]
    dTf = sp.diff(T_wall_expr(0), rp_s)
    okf = sp.simplify(dTf.subs({rp_s: sp.Rational(2, 3), r0_s: 1})) == 0 and sp.simplify(lms_ystar(sp.Rational(3, 2))) == 0
    report("B1 thermodynamics (canonical ensemble, wall temperature T = f'(r+)/(4 pi sqrt f(r0)), ell = 1): for the "
           "cavity r0 = 3 sqrt(3/11), dT/dr+ = 0 exactly at r+ = sqrt(3/11), LMS's Sec. 3.1 formula gives y+*(y0 = 3) = "
           "sqrt(3/11) exactly, and dT/dr+ < 0 (negative specific heat, one thermodynamic negative mode) for small "
           "r+, > 0 for large; flat cavity r0 = 1: dT/dr+ = 0 at r+ = 2/3 (y0 = 3/2) [exact]", ok and okf,
           f"sign(dT/dr+) at r+ = 0.3, 0.9: {sgn}")
    # B2 LMS reproduction (scalar decoupled)
    ok, rows = True, []
    for al in (-0.6, -1.0, -1.5, -1.9):
        sg = []
        for fac in (0.99, 1.01):
            res = run(R_STAR * fac, al / 2, 0.0, 1.0, 0.0)
            low = min((m for m in res['phys'] if m['ns'] != 0), key=lambda m: m['mu'].real)
            sg.append((int(np.sign(low['mu'].real)), low['ns']))
        ok &= sg == [(-1, 1), (1, 1)]
        rows.append(f"{al}:{sg}")
    report("B2 LMS reproduction (beta = J = 0, c = 1: scalar decoupled): for alpha = -0.6, -1, -1.5, -1.9 the lowest "
           "physical mode has positive norm and changes sign between r+ = 0.99 r* and 1.01 r* (r* = sqrt(3/11)) "
           "[numerical]", ok, " ".join(rows))
    # B3 frame equivalence
    rng = np.random.default_rng(20261015)
    worst, rows = 0.0, []
    pts = [(-0.5, 0.7, 2.0, 1.0, 3.0), (0.0, 1.0, 3.0, 0.5, 1.0), (-0.3, -0.4, 1.5, -1.2, 0.0)]
    for _ in range(3):
        pts.append((rng.uniform(-0.9, 0.4), rng.uniform(-1.5, 1.5), rng.uniform(0.2, 4), rng.uniform(-1.5, 1.5),
                    rng.uniform(0, 5)))
    for (lam, beta, c, J, m2) in pts:
        if abs(1 + n * lam) < 0.05:
            continue
        rJ = run(0.4, lam, beta, c, J, m2, frame='J')
        rE = run(0.4, lam, beta, c, J, m2, frame='E')
        a = sorted(rJ['phys'], key=lambda m: (round(m['mu'].real, 6), m['mu'].imag))
        b = sorted(rE['phys'], key=lambda m: (round(m['mu'].real, 6), m['mu'].imag))
        k = min(8, len(a), len(b))
        dev = max(abs(x['mu'] - y['mu']) / max(1.0, abs(x['mu'])) for x, y in zip(a[:k], b[:k]))
        worst = max(worst, dev)
        rows.append(f"{dev:.1e}")
    report("B3 frame equivalence: the physical spectra computed in Jordan variables (lam, beta, c, J, Z, mu2) and in "
           "Einstein variables (lam, beta_E, C, 0, K0, K0 m^2) agree for 6 metric points (lowest 8 eigenvalues, "
           "relative) [numerical, tol 1e-7]", worst < 1e-7, "deviations " + ", ".join(rows))
    # B4 decoupled limit: Einstein block-diagonal metric
    ok, rows = True, []
    for (lam, J, cEv, m2) in [(-0.5, 1.0, 1.0, 0.0), (-0.3, -0.7, 2.5, 4.0), (-0.8, 0.4, 0.6, 1.0)]:
        aS = -4 * J / ((n - 2) * F0V)
        beta = (1 + n * lam) * aS                       # delta = 0
        c = cEv + n * beta ** 2 / (1 + n * lam)
        d = derived(lam, beta, c, J, m2, -3.0)
        res = run(0.4, lam, beta, c, J, m2)
        Ld = dirichlet_levels(0.4)
        dec = run(0.4, lam, 0.0, 1.0, 0.0)              # J = beta = 0, c = Z = 1: gravity plus the levels L_j
        g_ev = [m['mu'] for m in dec['phys'] if np.min(np.abs(Ld - m['mu'])) > 1e-6 * max(1, abs(m['mu']))]
        want = g_ev + list(d['K0'] * (Ld + m2) / d['C'])
        want = [w for w in want if w.real < 150]
        got = [m['mu'] for m in res['phys'] if m['mu'].real < 150]
        dev = max(max(np.min(np.abs(np.array(got) - w)) / max(1, abs(w)) for w in want),
                  max(np.min(np.abs(np.array(want) - w)) / max(1, abs(w)) for w in got))
        ok &= dev < 1e-6 and abs(d['betaE']) < 1e-12 and len(got) == len(want)
        rows.append(f"{dev:.1e} ({len(got)} modes)")
    report("B4 decoupled limit: for the Einstein block-diagonal metric (delta = 0, beta_E = 0) the physical spectrum is "
           "the pure-gravity LMS spectrum together with the scalar's K0(L_j + m^2)/C, L_j the Dirichlet levels of "
           "-box (every mode with Re mu < 150, matched both ways, relative) [numerical, tol 1e-6]", ok, "deviations " + ", ".join(rows))
    # B5 convergence of the low spectrum, including the infrared pairs found in Sec. E
    ok, rows = True, []
    for (name, lam, beta, c, J, m2) in [("isotropic J=1/2", -0.5, 0.5, 2.5, 0.5, 0.0),
                                        ("Jordan-bd J=1 c=0.1", -0.5, 0.0, 0.1, 1.0, 0.0),
                                        ("NOTE (c) m2=30", 0.0, 1.0, 3.0, 0.0, 30.0)]:
        specs = []
        for N in (32, 44, 56):
            res = run(0.3, lam, beta, c, J, m2, N=N)
            specs.append(np.array([m['mu'] for m in res['phys']]))
        low = specs[0][np.argsort(specs[0].real)][:6]
        dev = max(np.min(np.abs(s1 - w)) / max(1, abs(w)) for s1 in specs[1:] for w in low)
        ok &= dev < 1e-7
        rows.append(f"{name}: {dev:.1e}")
    report("B5 convergence: lowest 6 physical eigenvalues at N = 32, 44, 56 agree (r+ = 0.3) [numerical, tol 1e-7]", ok,
           "; ".join(rows))
    # B6 the closed trace-scalar system pointwise on computed modes (Einstein frame, beta_E != 0)
    ok, rows = True, []
    for (lam, beta, c, J, m2) in [(-0.5, 0.0, 0.1, 1.0, 0.0), (0.0, 1.0, 3.0, 0.0, 30.0), (-0.3, 0.6, 2.0, 0.8, 2.0)]:
        res = run(0.3, lam, beta, c, J, m2, N=44, frame='E', keep_vectors=True)
        d = derived(lam, beta, c, J, m2, res['Lam'])
        dom = res['M']['dom']
        N1 = dom.N + 1
        f0, f1 = res['fnum'][0](dom.rq), res['fnum'][1](dom.rq)
        worst = 0.0
        for m in res['phys'][:8]:
            v = m['vec']
            if v is None:
                continue
            comp = lambda k, p: dom.rows_q[p] @ v[k * N1:(k + 1) * N1]
            t = [comp(0, p) + comp(1, p) + (n - 2) * comp(2, p) for p in range(3)]
            q = [comp(3, p) for p in range(3)]
            box = lambda u: f0 * u[2] + (f1 + (n - 2) * f0 / dom.rq) * u[1]
            g = F0V * (n - 2) / 4
            mu = m['mu']
            rT = g * (d['kap'] * t[0] + (1 + lam) * box(t) + d['betaE'] * box(q)) - mu * ((1 + n * lam) * t[0] + n * d['betaE'] * q[0])
            rP = d['K0'] * (-box(q) + m2 * q[0]) - mu * (d['betaE'] * t[0] + d['C'] * q[0])
            scale = (np.max(np.abs(t[0])) + np.max(np.abs(q[0]))) * max(1.0, abs(mu), abs(d['kap']), m2)
            if scale > 1e-8 * np.max(np.abs(v)):
                worst = max(worst, np.max(np.abs(rT)) / scale, np.max(np.abs(rP)) / scale)
        ok &= worst < 1e-5
        rows.append(f"{worst:.1e}")
    report("B6 the closed trace-scalar system of A5 holds pointwise on computed physical modes (lowest 8, complex pairs "
           "included; Einstein frame, beta_E != 0, r+ = 0.3) [numerical, tol 1e-5]", ok, "residuals " + ", ".join(rows))


# =============================================================================================== C: thermodynamic mode

NAMED = [("pure gravity + decoupled scalar", -0.5, 0.0, 1.0, 0.0, 0.0),
         ("Jordan block-diagonal, J = 1/2", -0.5, 0.0, 1.0, 0.5, 0.0),
         ("isotropic point, J = 1/2", -0.5, 0.5, 2.5, 0.5, 0.0),             # (-1/2, 2J/F0, 4Z/F0 + 8J^2/F0^2)
         ("Einstein block-diagonal, J = 1, c_E = 1", -0.5, 1.0, -3.0, 1.0, 0.0),  # delta = 0: beta = (1+n lam) a_S
         ("region II: NOTE (c), m^2 = 0", 0.0, 1.0, 3.0, 0.0, 0.0),
         ("region II: M1.10d lam = 1/2, m^2 = 0", 0.5, None, None, 0.0, 0.0),
         ("NOTE (a) [outside]", -0.5, 2.0, 1.0, 0.0, 0.0),
         ("NOTE (b) [outside]", 0.0, 0.0, -1.0, 0.5, 0.0)]


def m110d(lam):
    """NOTE.md M1.10d region-II metric (J = 0, F0 = 2, Z = 1): delta = 2, c-hat at half its bound."""
    dl = 2
    dhat = (n - 1) * (n - 2) / 4 * 2 * dl ** 2
    chat = -(1 + n * lam) * (dhat - 1) / (2 * (n - 2) * (1 + lam))
    return dl * (1 + n * lam), 2 * chat + n * dl ** 2 * (1 + n * lam)


def named_metrics():
    out = []
    for (name, lam, beta, c, J, m2) in NAMED:
        if name.startswith("region II: M1.10d"):
            beta, c = m110d(lam)
        out.append((name, lam, beta, c, J, m2))
    return out


def run_C():
    section("C", "The thermodynamic mode is the same for every metric")
    # C1 zero mode at the transition
    ok, rows = True, []
    for (name, lam, beta, c, J, m2) in named_metrics():
        res = run(R_STAR, lam, beta, c, J, m2, N=44, keep_vectors=True)
        z = min(res['phys'], key=lambda m: abs(m['mu']))
        v = z['vec']
        N1 = res['M']['dom'].N + 1
        pv = np.max(np.abs(v[3 * N1:]))
        hv = np.max(np.abs(v[:3 * N1]))
        okz = abs(z['mu']) < 1e-7 and pv < 1e-6 * hv and z['ns'] == 1
        ok &= okz
        rows.append(f"{name}: |mu| = {abs(z['mu']):.1e}, |p|/|h| = {pv / hv:.1e}, norm {'+' if z['ns'] > 0 else '-'}")
    report("C1 at the thermodynamic transition r+ = sqrt(3/11) every metric, inside or outside the per-wave window, "
           "has an exact physical zero mode (zero modes do not depend on G); its scalar component vanishes (in both "
           "frames, since the Einstein-frame scalar operator is invertible) and its norm is the pure-gravity one, "
           "positive: the rule reads the transition in the thermodynamic direction for every metric [numerical, "
           "tol 1e-7]", ok)
    for x in rows:
        note(x)
    # C2 the thermodynamic eigenvalue away from the transition
    ok, rows = True, []
    for rp in (0.3, 0.9):
        vals = []
        for (name, lam, beta, c, J, m2) in named_metrics()[:6]:
            res = run(rp, lam, beta, c, J, m2)
            cand = [m for m in res['phys'] if m['ns'] == 1]
            ref = run(rp, -0.5, 0.0, 1.0, 0.0)['phys']
            mref = min((m for m in ref if m['ns'] == 1), key=lambda m: m['mu'].real)['mu'].real
            near = min(cand, key=lambda m: abs(m['mu'].real - mref))['mu'].real
            vals.append(near)
        spread = (max(vals) - min(vals)) / max(1.0, abs(np.mean(vals)))
        ok &= spread < 0.05 and all(np.sign(v) == np.sign(vals[0]) for v in vals)
        rows.append(f"r+={rp}: " + ", ".join(f"{v:.4f}" for v in vals))
    report("C2 away from the transition the thermodynamic mode (positive norm) moves by < 5% between the six in-window "
           "named metrics, with the sign fixed by the specific heat [numerical]", ok, "; ".join(rows))


# =============================================================================================== D: grid

def run_D():
    section("D", "The (lam, beta, c, J) grid of NOTE.md M1.8 on the saddle: counts versus thermodynamics")
    lams = [-1.2, -0.9, -0.75, -0.5, -0.3, -0.2, 0.0, 0.5]
    betas = [0.0, 1 / 3, -1.0, 2.0, 3.5]
    cs = [-3.0, -0.25, 0.5, 2.0, 9.0]
    Js = [0.0, 0.5, -2.0]
    rps = [0.3, 0.45, 0.6, 0.9]
    t0 = time.time()
    rows = []                                    # one record per (metric, r+)
    for lam, beta, c, J in itertools.product(lams, betas, cs, Js):
        for rp in rps:
            r36 = run(rp, lam, beta, c, J, N=36)
            r48 = run(rp, lam, beta, c, J, N=48)
            win = in_window(lam, beta, c, J)
            rows.append(dict(lam=lam, beta=beta, c=c, J=J, rp=rp, th=thermo_count(rp), n36=r36['n_lms'],
                             n48=r48['n_lms'], win=win, nW=r48['nW'], negnorm=r48['n_negnorm'], cplx=r48['n_cplx'],
                             delta=r48['delta'], dI36=r36['delta_inertia'], dI48=r48['delta_inertia'],
                             HK36=r36['nneg_HK'], HK48=r48['nneg_HK'], nN36=r36['nneg_N'], nN48=r48['nneg_N'],
                             pred=predicted_count(rp, lam, beta, c, J) if win else None,
                             W1=W1_expr(lam, beta, c), W2=W2_expr(lam, beta, c, J),
                             C=derived(lam, beta, c, J, 0.0, -3.0)['C']))
    nmet = len(lams) * len(betas) * len(cs) * len(Js)
    note(f"grid: {len(lams)} lam x {len(betas)} beta x {len(cs)} c x {len(Js)} J = {nmet} metrics x {len(rps)} radii "
         f"(F0 = 2, Z = 1, m^2 = 0), N = 36 and 48; {time.time() - t0:.0f} s")
    key = lambda x: (x['lam'], x['beta'], x['c'], x['J'])
    bnd = [x for x in rows if x['lam'] > -1 and (abs(x['W1']) < 1e-9 or (x['W1'] < 0 and abs(x['W2']) < 1e-9))]
    bkeys = {key(x) for x in bnd}
    out = [x for x in rows if x['lam'] > -1 and not x['win'] and key(x) not in bkeys]
    low = [x for x in rows if x['lam'] < -1]
    win = [x for x in rows if x['win']]
    # D1 strictly outside, lam > -1
    grow = [x for x in out if x['n48'] > x['n36'] and x['n48'] > x['th'] + 2]
    report("D1 strictly outside the per-wave window with lam > -1 (W1 or W2 violated; NOTE (a), (b) are of this kind) the "
           "count is unbounded at every grid point: it exceeds the thermodynamic count by more than 2 and grows from "
           "N = 36 to N = 48 [numerical, sampled]", len(grow) == len(out), f"{len(grow)}/{len(out)}")
    for (lab, k) in (("(a)", (-0.5, 2.0, 1.0, 0.0)), ("(b)", (0.0, 0.0, -1.0, 0.5))):
        seq = [run(0.3, *k, N=N)['n_lms'] for N in (24, 36, 48, 60)]
        note(f"NOTE {lab} lam={k[0]:g} beta={k[1]:g} c={k[2]:g} J={k[3]:g} at r+ = 0.3: count {seq} for N = 24, 36, 48, 60 "
             f"(thermo 1)")
    for k in sorted(bkeys):
        sel = [y for y in bnd if key(y) == k]
        kb = K_IR(*k, 0.0, -3.0)
        note("boundary metric (W1 = 0, or W1 < 0 with W2 = 0: per-wave marginal), not classified: lam=%g beta=%.3g c=%g "
             "J=%g: counts %s, thermo %s; K_IR = %.3g%s"
             % (*k, [y['n48'] for y in sel], [y['th'] for y in sel], kb,
                " < 0, so with W2 = 0 every level L > 0 is stable in the per-level model" if kb < 0 else ""))
    # D1b lam < -1: LMS's alpha < -2 regime, now with matter
    wrong = [x for x in low if x['n48'] != x['th']]
    grow_l = [x for x in low if x['n48'] > x['n36']]
    report("D1b lam = -1.2 (alpha = -2.4): the matter-free gauge block has n_-(W) ~ N negative directions at every grid "
           "point, and the count disagrees with thermodynamics at every point [numerical, sampled]",
           len(wrong) == len(low) and all(x['nW'] > 20 for x in low),
           f"disagree {len(wrong)}/{len(low)}, growing with N {len(grow_l)}/{len(low)}")
    for k in sorted({key(x) for x in low if x['n48'] <= x['n36']}):
        sel = [y for y in low if key(y) == k]
        note("lam=-1.2 metric with a finite count: beta=%.3g c=%g J=%g: counts %s vs thermo %s (W1 = %.3g > 0: two "
             "negative directions per point)" % (k[1], k[2], k[3], [y['n48'] for y in sel], [y['th'] for y in sel],
                                                  sel[0]['W1']))
    # D2 inside: finite
    fin = [x for x in win if x['n36'] == x['n48']]
    report("D2 inside the per-wave window the count is finite (identical at N = 36 and 48) at every grid point "
           "[numerical, sampled]", len(fin) == len(win), f"{len(fin)}/{len(win)}")
    # D3 index by inertia, all points; mode decomposition inside
    hk = [x for x in rows if x['HK36'] == 36 + x['th'] and x['HK48'] == 48 + x['th']]
    one = [x for x in rows if x['nN36'] == 36 and x['nN48'] == 48]
    one_ok = [x for x in one if x['dI36'] == x['th'] and x['dI48'] == x['th']]
    dec = [x for x in win if x['delta'] == x['th'] and (x['n48'] - x['th']) == 2 * x['negnorm'] + x['cplx']]
    report("D3 index. (i) n_-(Hess + w K) = N + (thermodynamic count) at every grid point, whatever the metric: the "
           "gauge-invariant Hessian has one negative direction per collocation interval (the conformal factor) plus "
           "the thermodynamic mode; (ii) hence Delta_I = n_-(Hess + w K) - n_-(N) equals the thermodynamic count "
           "exactly for the metrics with one negative direction per point (n_-(N) = N), inside or outside the window, "
           "lam = -1.2 included; (iii) inside the window the mode bookkeeping agrees: Delta_I from the modes = thermo "
           "and count - thermo = 2 #(negative-norm unstable) + #(unstable complex), so extra unstable modes come in "
           "pairs [numerical, sampled]", len(hk) == len(rows) and len(one_ok) == len(one) and len(dec) == len(win),
           f"(i) {len(hk)}/{len(rows)}; (ii) {len(one_ok)}/{len(one)}; (iii) {len(dec)}/{len(win)}")
    # D4 disagreements inside the window
    dis = [x for x in win if x['n48'] != x['th']]
    regI = [x for x in win if x['lam'] < -1 / n]
    regII = [x for x in win if x['lam'] > -1 / n]
    report("D4 inside the per-wave window the rule does NOT always agree with thermodynamics: it over-counts, by an even "
           "number, at some in-window points; every such point has C < 0 (region I, AdS), and region II (here m^2 = 0) "
           "always agrees [numerical, sampled]",
           len(dis) > 0 and all(x['C'] < 0 and x['n48'] > x['th'] for x in dis) and all(x['n48'] == x['th'] for x in regII),
           f"agree {len(win) - len(dis)}/{len(win)}; region I {sum(x['n48'] == x['th'] for x in regI)}/{len(regI)}, "
           f"region II {sum(x['n48'] == x['th'] for x in regII)}/{len(regII)}")
    for k in sorted({key(x) for x in dis}):
        sel = [y for y in win if key(y) == k]
        Lst = K_IR(*k, 0.0, -3.0) / abs(sel[0]['W2'])
        note("in-window disagreement lam=%g beta=%.3g c=%g J=%g (C = %.3g, L* = %.2f): rule %s, per-level %s, thermo %s"
             % (*k, sel[0]['C'], Lst, [y['n48'] for y in sel], [y['pred'] for y in sel], [y['th'] for y in sel]))
    # D5 the per-level criterion
    kneg = [x for x in win if K_IR(x['lam'], x['beta'], x['c'], x['J'], 0.0, -3.0) <= 0]
    verdict = [x for x in win if (x['n48'] == x['th']) == (x['pred'] == x['th'])]
    exact = [x for x in win if x['pred'] == x['n48']]
    over = [x for x in win if x['pred'] != x['n48']]
    report("D5 the per-level criterion (A6 with the cavity's Dirichlet levels L_j): (i) every in-window point with "
           "K_IR <= 0 agrees with thermodynamics; (ii) the agree/disagree verdict is predicted at every in-window "
           "point (disagreement iff L* = K_IR/|W2| exceeds L_1); (iii) the number of extra modes is predicted exactly "
           "at most points, and where it is not the model over-counts [numerical, sampled]",
           all(x['n48'] == x['th'] for x in kneg) and len(verdict) == len(win) and all(x['pred'] > x['n48'] for x in over),
           f"(i) {sum(x['n48'] == x['th'] for x in kneg)}/{len(kneg)}; (ii) {len(verdict)}/{len(win)}; (iii) exact "
           f"{len(exact)}/{len(win)}, over-counts at {len(over)} (all with J = -2: {all(x['J'] == -2.0 for x in over)})")
    for x in over:
        note("per-level over-count: lam=%g beta=%.3g c=%g J=%g r+=%g: rule %d, per-level %d, thermo %d"
             % (x['lam'], x['beta'], x['c'], x['J'], x['rp'], x['n48'], x['pred'], x['th']))


# =============================================================================================== E: infrared criterion

def bisect_count_change(fun, a, b, tol=1e-5):
    """fun(x) integer; returns the point where fun changes between a and b."""
    fa = fun(a)
    while b - a > tol:
        mid = (a + b) / 2
        if fun(mid) == fa:
            a = mid
        else:
            b = mid
    return (a + b) / 2


def run_E():
    section("E", "The infrared criterion: horizon-radius scans, scalar mass, flat contrast, tachyonic scalar")
    rps = [0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.515, 0.53, 0.55, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5]
    fams = named_metrics()[:6] + [("Jordan block-diagonal, J = 1, c = 1 (C = -3)", -0.5, 0.0, 1.0, 1.0, 0.0),
                                  ("Jordan block-diagonal, J = 1, c = 0.1 (C = -3.9)", -0.5, 0.0, 0.1, 1.0, 0.0),
                                  ("Jordan block-diagonal, J = 3/2, c = 0.1 (C = -8.9)", -0.5, 0.0, 0.1, 1.5, 0.0),
                                  ("region II: NOTE (c), m^2 = 30", 0.0, 1.0, 3.0, 0.0, 30.0),
                                  ("region II: NOTE (c), m^2 = 100", 0.0, 1.0, 3.0, 0.0, 100.0)]
    note("count of unstable l = 0 modes versus r+ (r0 = 3 sqrt(3/11) = %.5f, ell = 1); 'T' = thermodynamic count" % R_WALL)
    note("r+       : " + " ".join(f"{x:5.3g}" for x in rps))
    note("T        : " + " ".join(f"{thermo_count(x):5d}" for x in rps))
    note("L_1     : " + " ".join(f"{dirichlet_levels(x)[0]:5.1f}" for x in rps) + "   (lowest Dirichlet level of -box)")
    ok_kneg, ok_over, ok_extra = True, True, True
    n_exact = n_verdict = n_tot = 0
    vmiss = []
    for (name, lam, beta, c, J, m2) in fams:
        cnt = [run(x, lam, beta, c, J, m2)['n_lms'] for x in rps]
        pred = [predicted_count(x, lam, beta, c, J, m2) for x in rps]
        th = [thermo_count(x) for x in rps]
        Lam = -3.0
        kir = K_IR(lam, beta, c, J, m2, Lam)
        Lst = kir / abs(W2_expr(lam, beta, c, J))
        agree = cnt == th
        if kir <= 0:
            ok_kneg &= agree
        if Lst > min(dirichlet_levels(x)[0] for x in rps):
            ok_extra &= not agree
        ok_over &= all(p >= a >= t and (a - t) % 2 == 0 for a, p, t in zip(cnt, pred, th))
        n_exact += sum(a == p for a, p in zip(cnt, pred))
        n_verdict += sum((a == t) == (p == t) for a, p, t in zip(cnt, pred, th))
        vmiss += [(name, x) for a, p, t, x in zip(cnt, pred, th, rps) if (a == t) != (p == t)]
        n_tot += len(rps)
        note(f"{name[:46]:46s}: " + " ".join(f"{x:5d}" for x in cnt)
             + f"   K_IR = {kir:7.2f}, L* = {Lst:6.2f}, agrees with T: {agree}")
        if cnt != pred:
            note(f"{'   per-level prediction':46s}: " + " ".join(f"{x:5d}" for x in pred))
    report("E1 horizon-radius scans (21 radii, 11 in-window metrics): every metric with K_IR <= 0 agrees with "
           "thermodynamics at every radius; every metric whose L* = K_IR/|W2| exceeds the lowest Dirichlet level of the "
           "scan over-counts at some radius; the rule's excess over thermodynamics is always even, and the per-level "
           "count is never below the rule's (the model is conservative) [numerical]", ok_kneg and ok_extra and ok_over,
           f"per-level count exact at {n_exact}/{n_tot}; agree/disagree verdict right at {n_verdict}/{n_tot}, the "
           f"misses lying between the true and the per-level threshold (E2): {vmiss}")
    # E2 the non-thermodynamic transitions: complex pair crossing Re = 0 without a zero mode
    rows, ok = [], True
    for (name, lam, beta, c, J, m2) in [("Jordan-bd J=1 c=0.1", -0.5, 0.0, 0.1, 1.0, 0.0),
                                        ("NOTE (c) m2=30", 0.0, 1.0, 3.0, 0.0, 30.0)]:
        cnt = lambda x: run(x, lam, beta, c, J, m2)['n_lms'] - thermo_count(x)
        grid = [0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5]
        vals = [cnt(x) for x in grid]
        idx = [i for i in range(len(grid) - 1) if vals[i] != vals[i + 1]]
        if not idx:
            rows.append(f"{name}: no transition in [0.6, 1.5]")
            continue
        i = idx[0]
        xr = bisect_count_change(cnt, grid[i], grid[i + 1])
        res_a = run(xr - 2e-4, lam, beta, c, J, m2)
        res_b = run(xr + 2e-4, lam, beta, c, J, m2)
        pair = [m for m in res_a['phys'] + res_b['phys'] if m['ns'] == 0 and abs(m['mu'].real) < 1.0]
        zero = min(abs(m['mu']) for m in res_a['phys'])
        Lam = -3.0
        Lst = K_IR(lam, beta, c, J, m2, Lam) / abs(W2_expr(lam, beta, c, J))
        xp = bisect_count_change(lambda x: int(dirichlet_levels(x)[0] < Lst), grid[i], grid[i + 1])
        A, R = per_level_pencil(lam, beta, c, J, m2, Lam, Lst)
        im_pred = math.sqrt(np.linalg.det(A) / np.linalg.det(R))   # at L = L*: tr = 0, eigenvalues +-i sqrt(det)
        ok &= len(pair) >= 2 and zero > 0.5 and abs(xp - xr) < 0.1
        rows.append(f"{name}: rule count drops by 2 at r+ = {xr:.4f} through a complex pair (Im mu = "
                    f"{abs(pair[0]['mu'].imag) if pair else float('nan'):.1f}), smallest |mu| there {zero:.2f}; "
                    f"per-level model: L_1(r+) = L* at r+ = {xp:.4f}, pair at +-{im_pred:.1f} i")
    report("E2 the extra pairs disappear at a radius with no thermodynamic counterpart: a complex pair crosses Re mu "
           "= 0 with no zero mode (outside LMS's marginal-stability argument), near where the lowest Dirichlet level "
           "crosses L* [numerical]", ok, "; ".join(rows))
    # E3 region II mass scan
    rows, ok = [], True
    for rp in (0.3, 0.9):
        Lv = dirichlet_levels(rp)
        m2s = np.arange(0, 131, 2.5)
        cnts = [run(rp, 0.0, 1.0, 3.0, 0.0, float(m2))['n_lms'] - thermo_count(rp) for m2 in m2s]
        jumps = [float(m2s[i + 1]) for i in range(len(m2s) - 1) if cnts[i + 1] != cnts[i]]
        th_pred = [9 + L for L in Lv if 9 + L < 131]           # NOTE (c): L* = m^2 - 9
        okk = len(jumps) == len(th_pred) and all(t <= j < t + 6 for j, t in zip(jumps, th_pred))
        ok &= okk and max(cnts) > 0 and cnts[0] == 0 and all(x % 2 == 0 for x in cnts)
        rows.append(f"r+={rp}: extra modes jump (by 2) at m^2 ~ {', '.join(f'{j:g}' for j in jumps)} (grid 2.5); "
                    f"per-level thresholds 9 + L_j = {', '.join(f'{t:.1f}' for t in th_pred)}")
    report("E3 region II (NOTE (c): lam = 0, beta = 1, c = 3, J = 0), scalar mass scan m^2 = 0..130: the count agrees "
           "with thermodynamics up to m^2 ~ 9 + L_1 (K_IR <= 0 for m^2 <= 9 = (n-2)F0 C|kappa|/(4(1+n lam)K0)) and then "
           "gains one pair per Dirichlet level L_j below m^2 - 9; each jump lies within 6 above its per-level threshold "
           "9 + L_j [numerical]", ok, "; ".join(rows))
    # E4 flat cavity contrast
    rows, ok = [], True
    for (name, lam, beta, c, J, m2, expect_extra) in [("Jordan-bd J=3/2 c=0.1 (C<0)", -0.5, 0.0, 0.1, 1.5, 0.0, False),
                                                      ("NOTE (c), m^2 = 0", 0.0, 1.0, 3.0, 0.0, 0.0, False),
                                                      ("NOTE (c), m^2 = 60", 0.0, 1.0, 3.0, 0.0, 60.0, True)]:
        cnt, th = [], []
        for rp in (0.3, 0.5, 0.8):
            cnt.append(run(rp, lam, beta, c, J, m2, s=0, r0=1.0)['n_lms'])
            th.append(thermo_count(rp, s=0, r0=1.0))
        extra = any(x != y for x, y in zip(cnt, th))
        ok &= extra == expect_extra
        rows.append(f"{name}: rule {cnt}, thermo {th}")
    report("E4 flat cavity (Lambda = 0, r0 = 1, transition r+ = 2/3): kappa = 0 removes the curvature term of K_IR, so "
           "the C < 0 Jordan-block-diagonal metric that fails in AdS agrees with thermodynamics, while the region-II "
           "metric fails as soon as the scalar is massive enough (K_IR = 4(1+n lam)K0 m^2 > 0) [numerical]", ok,
           "; ".join(rows))
    # E5 tachyonic scalar: a genuine matter instability is counted
    rows, ok = [], True
    for rp in (0.3, 0.9):
        L1 = dirichlet_levels(rp)[0]
        m2 = -(L1 + 2.0)
        for (name, lam, beta, c, J) in [("Einstein-bd", -0.5, 1.0, -3.0, 1.0), ("isotropic", -0.5, 0.5, 2.5, 0.5),
                                        ("NOTE (c)", 0.0, 1.0, 3.0, 0.0), ("Jordan-bd J=1 c=1", -0.5, 0.0, 1.0, 1.0)]:
            res = run(rp, lam, beta, c, J, m2)
            want = thermo_count(rp) + int(np.sum(dirichlet_levels(rp) + m2 < 0))
            pc = predicted_count(rp, lam, beta, c, J, m2)
            kir = K_IR(lam, beta, c, J, m2, -3.0)
            ok &= res['n_lms'] == pc and res['n_lms'] >= want and (res['n_lms'] == want or kir > 0)
            rows.append(f"r+={rp} {name}: rule {res['n_lms']}, thermo + scalar {want}, per-level {pc}, K_IR {kir:.0f}")
    report("E5 with m^2 = -(L_1 + 2) the Einstein-frame scalar has one Dirichlet negative mode (a hair instability of "
           "the saddle). The rule always counts it (the tachyonic level has det(R^-1 A) < 0: one real negative "
           "eigenvalue), and the count equals the per-level prediction in every case. A negative m^2 raises K_IR in "
           "region I, so the C < 0 Jordan-block-diagonal metric also gains an IR pair at r+ = 0.3 [numerical]", ok,
           "; ".join(rows))
    # E6 larger cavities: the verdict of a metric with 0 < L* depends on the saddle
    rows, ok = [], True
    l1 = [dirichlet_levels(0.3, r0=r0, N=64)[0] for r0 in (R_WALL, 3.0, 6.0, 12.0, 24.0)]
    ok &= all(a > b for a, b in zip(l1, l1[1:])) and l1[-1] > (n - 1) ** 2 / 4
    rows.append("L_1(r+ = 0.3) for r0 = 1.567, 3, 6, 12, 24: " + ", ".join(f"{x:.3f}" for x in l1))
    for r0 in (3.0, 6.0):
        for (name, lam, beta, c, J, expect) in [("Jordan-bd J=1 c=1 (L* = 6)", -0.5, 0.0, 1.0, 1.0, None),
                                                ("isotropic J=1/2", -0.5, 0.5, 2.5, 0.5, True),
                                                ("pure gravity + scalar", -0.5, 0.0, 1.0, 0.0, True)]:
            got = []
            for rp in (0.3, 1.0):
                c48 = run(rp, lam, beta, c, J, N=48, r0=r0)['n_lms']
                c64 = run(rp, lam, beta, c, J, N=64, r0=r0)['n_lms']
                th = thermo_count(rp, r0=r0)
                ok &= c48 == c64
                got.append((c64, th))
            if expect:
                ok &= all(a == t for a, t in got)
            else:
                ok &= got[0][0] == got[0][1] + 2
            rows.append(f"r0={r0:g} {name}: (rule, thermo) at r+ = 0.3, 1.0: {got}")
    report("E6 larger AdS cavities (N = 48 and 64 agree): L_1 falls with the wall radius towards the Euclidean-AdS "
           "spectral bottom (n-1)^2/4 = 9/4, so a metric with 0 < L* agrees with thermodynamics on some saddles and "
           "not on others: Jordan-bd J = 1, c = 1 (L* = 6) agrees in the r0 = 1.567 cavity (E1) but over-counts by a "
           "pair at r+ = 0.3 for r0 = 3 and 6; the K_IR < 0 metrics agree throughout [numerical]", ok, "; ".join(rows))


# =============================================================================================== main

def main(argv):
    t0 = time.time()
    sel = [s.upper() for s in argv] or ['A', 'B', 'C', 'D', 'E']
    if 'A' in sel:
        run_A()
    if 'B' in sel:
        run_B()
    if 'C' in sel:
        run_C()
    if 'D' in sel:
        run_D()
    if 'E' in sel:
        run_E()
    print("\n" + "=" * 110)
    for k, (p, f) in SECTION_COUNTS.items():
        print(f"section {k}: {p} pass, {f} fail")
    print(f"TOTAL: {sum(RESULTS)}/{len(RESULTS)} checks pass, {time.time() - t0:.0f} s")


if __name__ == '__main__':
    main(sys.argv[1:])
