"""The LMS matter rule on hairy saddles: Einstein-scalar black holes with a scalar profile in AdS cavities (15 Oct 2026).

Follow-up of ../matter_window_ir_2026-10-15/ (constant-scalar Schwarzschild-AdS_4 cavities). The saddle here is the hairy
branch that bifurcates from Schwarzschild-AdS_4 in LMS's Dirichlet cavity when the Einstein-frame scalar is tachyonic
enough to have a Dirichlet negative mode. Euclidean Einstein frame:
    S_E = int sqrt(g)[-F0 R/2 + (d phi)^2/2 + V(phi)] - oint sqrt(gamma) F0 K,   V = 2 Lam + m2 phi^2/2 + g4 phi^4/4,
ds^2 = sigma^2 V dtau^2 + dr^2/V + r^2 dOmega^2, V = 1 - 2m/r, phi(r0) = 0 on the wall, smooth horizon.
Fluctuations: static l = 0 sector h = a g_tt dtau^2 + b g_rr dr^2 + c r^2 dOmega^2 and p. Field-space metric (Jordan
variables of the exponential coupling F = F0 exp(-2 J phi/F0), Z = Z0 F/F0, NOTE section A5)
    G(h, p) = G_lam(h, h) + 2 beta p tr h + c p^2,
which pulls back to the Einstein frame as omega(r) [G_lam + 2 beta_E p tr h + C p^2] with omega = (F0/F(phibar))^2 and
the constant-scalar (beta_E, C, K0) of the IR note. The LMS rule (rotate negative-norm modes; a mode is unstable iff
Re mu < 0) is compared with the canonical-ensemble count: the negative directions of the reduced action
I(r+, phi(.)) = beta_w E_BY - A/4G on the Hamiltonian-constraint surface.
Run
    python matter_window_hairy_checks.py              (all sections)
    python matter_window_hairy_checks.py A B          (selected sections)
Sections: A symbolic, B background and thermodynamics, C engine validation, D the (lam, beta, c, J) grid on the branch,
E the infrared criterion (local analogues of K_IR, phase diagrams, safe families, gauge block, second potential).
Every check prints PASS or FAIL and a method tag: [symbolic], [exact], [numerical], [numerical, sampled].
Conventions (those of the IR note): n = 4, F0 = 2, Z0 = 1, Lam = -3 (ell = 1), r0 = 3 sqrt(3/11), alpha_LMS = 2 lam.
"""
import itertools
import math
import sys
import time

import numpy as np
import numpy.polynomial.chebyshev as Cheb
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
# Static spherical background g = e^{2 chi}(sigma^2 V dtau^2 + dr^2/V + r^2 dOmega^2) with a scalar phib(r); chi = 0 is
# the Einstein frame, chi = J phib/F0 the Jordan frame of the exponential coupling. Truncated eps-series arithmetic.

n = 4
r = sp.Symbol('r', positive=True)
tau = sp.Symbol('tau', real=True)
th0, th1 = sp.symbols('th0 th1', real=True)
XC = [tau, r, th0, th1]
chi, phb = [sp.Function(s)(r) for s in ('chi', 'phib')]
sig = sp.Function('sigma', positive=True)(r)
Vf = sp.Function('V', positive=True)(r)
U0, U1, U2, U3, U4 = [sp.Function(s)(r) for s in ('U0', 'U1', 'U2', 'U3', 'U4')]
om, be, ce = [sp.Function(s)(r) for s in ('om', 'be', 'ce')]
lam_s, F0_s, Z_s, J_s = sp.symbols('lam F0 Z J')
FLUCT = ('a', 'b', 'c', 'p')


class Ser:
    """Truncated series c0 + c1 eps + ... + cK eps^K."""
    K = 1

    def __init__(self, c):
        c = list(c) + [sp.Integer(0)] * (Ser.K + 1 - len(c))
        self.c = c[:Ser.K + 1]

    @staticmethod
    def lift(x):
        return x if isinstance(x, Ser) else Ser([sp.sympify(x)])

    def __add__(self, o):
        o = Ser.lift(o)
        return Ser([a + b for a, b in zip(self.c, o.c)])
    __radd__ = __add__

    def __neg__(self):
        return Ser([-a for a in self.c])

    def __sub__(self, o):
        return self + (-Ser.lift(o))

    def __rsub__(self, o):
        return Ser.lift(o) - self

    def __mul__(self, o):
        o = Ser.lift(o)
        return Ser([sum(self.c[i] * o.c[k - i] for i in range(k + 1)) for k in range(Ser.K + 1)])
    __rmul__ = __mul__

    def d(self, x):
        return Ser([sp.diff(a, x) for a in self.c])

    def fn(self, derivs):
        """f(c0 + delta), derivs = [f(c0), f'(c0), f''(c0), ...]."""
        delta = Ser([0] + self.c[1:])
        out, pw, fact = Ser([derivs[0]]), Ser([1]), 1
        for k in range(1, Ser.K + 1):
            pw = pw * delta
            fact *= k
            out = out + pw * (derivs[k] / fact)
        return out

    def inv(self):
        c0 = self.c[0]
        return self.fn([(-1) ** k * sp.factorial(k) / c0 ** (k + 1) for k in range(Ser.K + 1)])


def build(theory, K=1):
    """Field equations of S = int sqrt(g)[-F(phi) R/2 + Z(phi)(dphi)^2/2 + U(phi)] on g = gbar + eps h (l = 0 ansatz),
    phi = phib + eps p, to order eps^K. theory['F'], theory['Z']: callables of the field (None: constants F0, Z).
    U enters through its Taylor coefficients U0..U4 along phib. Returns E_ab (lower indices), E_phi, Ricci, R, ...
      E_ab = F G_ab/2 + (g_ab box F - nabla_a nabla_b F)/2 - Z(d_a phi d_b phi - g_ab (dphi)^2/2)/2 + g_ab U/2,
      E_phi = -F' R/2 - Z box phi - Z' (dphi)^2/2 + U'."""
    Ser.K = K
    e2 = sp.exp(2 * chi)
    gbar = [e2 * sig ** 2 * Vf, e2 / Vf, e2 * r ** 2, e2 * r ** 2 * sp.sin(th0) ** 2]
    a, b, c, p = [sp.Function(s)(r) for s in FLUCT]
    rel = [a, b, c, c]
    g = [Ser([gbar[i], gbar[i] * rel[i]]) for i in range(n)]
    gi = [gg.inv() for gg in g]
    Z0 = Ser([0])
    Gam = [[[Z0 for _ in range(n)] for _ in range(n)] for _ in range(n)]
    for A in range(n):
        for B in range(n):
            for C in range(n):
                t = Z0
                if A == C:
                    t = t + g[A].d(XC[B])
                if A == B:
                    t = t + g[A].d(XC[C])
                if B == C:
                    t = t - g[B].d(XC[A])
                if any(x != 0 for x in t.c):
                    Gam[A][B][C] = gi[A] * t * sp.Rational(1, 2)
    Ric = [[None] * n for _ in range(n)]
    for B in range(n):
        for D in range(n):
            t = Z0
            for A in range(n):
                t = t + Gam[A][D][B].d(XC[A]) - Gam[A][A][B].d(XC[D])
                for E in range(n):
                    t = t + Gam[A][A][E] * Gam[E][D][B] - Gam[A][D][E] * Gam[E][A][B]
            Ric[B][D] = t
    R = Z0
    for A in range(n):
        R = R + gi[A] * Ric[A][A]
    Phi = Ser([phb, p])
    x = sp.Symbol('x_')

    def composite(key, const):
        if theory.get(key) is None:
            return Ser([const]), Ser([0])
        fx = theory[key](x)
        f0 = Phi.fn([fx.subs(x, phb)] + [sp.diff(fx, x, k).subs(x, phb) for k in range(1, K + 1)])
        f1 = Phi.fn([sp.diff(fx, x).subs(x, phb)] + [sp.diff(fx, x, k + 1).subs(x, phb) for k in range(1, K + 1)])
        return f0, f1
    Fs, F1s = composite('F', F0_s)
    Zs, Z1s = composite('Z', Z_s)
    Us = Phi.fn([U0, U1, U2, U3][:K + 1])
    U1s = Phi.fn([U1, U2, U3, U4][:K + 1])

    def hess_scalar(S):
        H = [[None] * n for _ in range(n)]
        for A in range(n):
            for B in range(n):
                t = S.d(XC[A]).d(XC[B])
                for E in range(n):
                    t = t - Gam[E][A][B] * S.d(XC[E])
                H[A][B] = t
        box = Z0
        for A in range(n):
            box = box + gi[A] * H[A][A]
        return H, box
    HF, boxF = hess_scalar(Fs)
    HP, boxP = hess_scalar(Phi)
    dPhi = [Phi.d(xx) for xx in XC]
    dP2 = Z0
    for A in range(n):
        dP2 = dP2 + gi[A] * dPhi[A] * dPhi[A]
    half = sp.Rational(1, 2)
    E = [[None] * n for _ in range(n)]
    for A in range(n):
        for B in range(n):
            gab = g[A] if A == B else Z0
            Gab = Ric[A][B] - gab * R * half
            E[A][B] = (Fs * Gab * half + (gab * boxF - HF[A][B]) * half
                       - Zs * (dPhi[A] * dPhi[B] - gab * dP2 * half) * half + gab * Us * half)
    Ephi = -F1s * R * half - Zs * boxP - Z1s * dP2 * half + U1s
    sqrtg = sp.exp(4 * chi) * sig * r ** 2 * sp.sin(th0)
    return dict(g=g, gi=gi, Gam=Gam, Ric=Ric, R=R, E=E, Ephi=Ephi, fields=(a, b, c, p), gbar=gbar, sqrtg=sqrtg,
                Phi=Phi, HP=HP, boxP=boxP)


def to_bilinear(expr, funcs, simp=sp.cancel):
    """Quadratic density in F_k(r) and derivatives up to 2 -> list of (i, p, j, q, coef(r))."""
    syms, e = {}, expr
    for pp in (2, 1, 0):
        for k, F in enumerate(funcs):
            s = sp.Symbol(f'F{k}_{pp}')
            syms[(k, pp)] = s
            e = e.subs(sp.diff(F, r, pp) if pp else F, s)
    e = sp.expand(e)
    allsyms = list(syms.values())
    inv = {v: k for k, v in syms.items()}
    out = []
    for monom, coef in sp.Poly(e, *allsyms).terms():
        idx = [i for i, m in enumerate(monom) for _ in range(m)]
        if len(idx) != 2:
            if simp(coef) != 0:
                raise ValueError(f'non-quadratic term {monom}')
            continue
        (i, pi), (j, qj) = inv[allsyms[idx[0]]], inv[allsyms[idx[1]]]
        cc = simp(coef)
        if cc != 0:
            out.append((i, pi, j, qj, cc))
    return out


def linear_rows(expr, funcs, simp=sp.cancel):
    e = sp.expand(expr)
    syms = {}
    for pp in (2, 1, 0):
        for k, F in enumerate(funcs):
            s = sp.Symbol(f'L{k}_{pp}')
            syms[s] = (k, pp)
            e = e.subs(sp.diff(F, r, pp) if pp else F, s)
    e = sp.expand(e)
    out = []
    for s, (k, pp) in syms.items():
        cc = simp(e.coeff(s))
        if cc != 0:
            out.append((k, pp, cc))
    assert simp(e.subs({s: 0 for s in syms})) == 0
    return out


_FORMS = {}


def l0_forms(frame):
    """Quadratic forms of the l = 0 problem. frame 'E': Einstein frame (chi = 0, F = F0, Z constant); frame 'J': Jordan
    frame of the exponential coupling F = F0 exp(-2 J phi/F0), Z = Z exp(-2 J phi/F0). Forms: hess = sqrt(g)(h^ab dE_ab
    + p dE_phi); norm = sqrt(g) om [h.h + lam t^2 + 2 be p t + ce p^2]; gauge = int |P^dag v|^2 with
    P^dag v = -2 nabla^a(om (h_ab + (lam t + be p) g_ab)) + om (be t + ce p) d_b phib; G, W: gauge operator on
    xi = Xi(r) dr, gauge direction (L_xi g, xi.grad phib); gbc: (P^dag v)_r at the wall."""
    if frame in _FORMS:
        return _FORMS[frame]
    t0 = time.time()
    theory = {} if frame == 'E' else {'F': lambda x: F0_s * sp.exp(-2 * J_s * x / F0_s),
                                       'Z': lambda x: Z_s * sp.exp(-2 * J_s * x / F0_s)}
    B = build(theory, K=1)
    g, Gam, E, Ephi = B['g'], B['Gam'], B['E'], B['Ephi']
    a, b, c, p = B['fields']
    gb = [g[i].c[0] for i in range(n)]
    h = [g[i].c[1] for i in range(n)]
    sg = B['sqrtg']
    rel = [h[i] / gb[i] for i in range(n)]
    t = sum(rel)
    hess = sg * (sum(rel[i] * E[i][i].c[1] / gb[i] for i in range(n)) + p * Ephi.c[1])
    norm = sg * om * (sum(xx ** 2 for xx in rel) + lam_s * t ** 2 + 2 * be * p * t + ce * p ** 2)
    G0 = [[[Gam[A][B_][C].c[0] for C in range(n)] for B_ in range(n)] for A in range(n)]
    T = [[(h[A] + (lam_s * t + be * p) * gb[A]) * om if A == B_ else 0 for B_ in range(n)] for A in range(n)]
    Pd = []
    for B_ in range(n):
        s = 0
        for A in range(n):
            s += (sp.diff(T[A][B_], XC[A]) - sum(G0[Ee][A][A] * T[Ee][B_] + G0[Ee][A][B_] * T[A][Ee]
                                                  for Ee in range(n))) / gb[A]
        s = -2 * s + (om * (be * t + ce * p) * sp.diff(phb, XC[B_]) if B_ == 1 else 0)
        Pd.append(s)
    gauge = sg * sum(Pd[A] ** 2 / gb[A] for A in range(n))
    Xi = sp.Function('Xi')(r)
    xi = [0, Xi, 0, 0]
    Dx = [[sp.diff(xi[B_], XC[A]) - sum(G0[Ee][A][B_] * xi[Ee] for Ee in range(n)) for B_ in range(n)] for A in range(n)]
    hl = [[Dx[A][B_] + Dx[B_][A] for B_ in range(n)] for A in range(n)]
    trl = sum(hl[A][A] / gb[A] for A in range(n))
    pxi = Xi * phb.diff(r) / gb[1]
    normP = sg * om * (sum(hl[A][B_] ** 2 / (gb[A] * gb[B_]) for A in range(n) for B_ in range(n)) + lam_s * trl ** 2
                       + 2 * be * pxi * trl + ce * pxi ** 2)
    W = sg * Xi ** 2 / gb[1]
    at, ang = {th0: sp.pi / 3}, sp.sin(sp.pi / 3)

    def strip(e):
        e = e.subs(at) / ang
        if frame == 'E':
            e = e.subs(chi, 0).doit()
        return sp.expand(e)
    F = [a, b, c, p]
    out = dict(hess=to_bilinear(strip(hess), F), norm=to_bilinear(strip(norm), F), gauge=to_bilinear(strip(gauge), F),
               G=to_bilinear(strip(normP), [Xi]), W=to_bilinear(strip(W), [Xi]),
               gbc=linear_rows(strip(Pd[1] * r * Vf), F))
    out['time'] = time.time() - t0
    out['normP_sym'] = strip(normP)
    _FORMS[frame] = out
    return out


# =============================================================================================== numerics: grids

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


def cheb_ops(N):
    """Lobatto nodes x_j = cos(pi j/N), s = (x+1)/2 in [0, 1] (s = 1 is index 0). Returns x, d/ds, the cumulative matrix
    Q with (Q g)_j = int_{s_j}^1 g ds and Clenshaw-Curtis weights w (exact for the degree-N interpolant)."""
    x, D = cheb(N)
    Vi = np.linalg.inv(Cheb.chebvander(x, N))
    Q = np.zeros((N + 1, N + 1))
    w = np.zeros(N + 1)
    for j in range(N + 1):
        e = np.zeros(N + 1)
        e[j] = 1.0
        ic = Cheb.chebint(Vi @ e, lbnd=1.0)
        Q[:, j] = -Cheb.chebval(x, ic) / 2
        w[j] = -Cheb.chebval(-1.0, ic) / 2
    return x, 2 * D, Q, w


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


# =============================================================================================== background

F0V, LAM = 2.0, -3.0
R_WALL = 3 * math.sqrt(3 / 11)
R_STAR = math.sqrt(3 / 11)


class Pot:
    """Einstein-frame potential V = 2 Lam + m2 phi^2/2 + g4 phi^4/4 (F0 Lam = 2 Lam)."""

    def __init__(self, m2, g4):
        self.m2, self.g4 = m2, g4

    def V(self, p):
        return F0V * LAM + 0.5 * self.m2 * p ** 2 + 0.25 * self.g4 * p ** 4

    def V1(self, p):
        return self.m2 * p + self.g4 * p ** 3

    def V2(self, p):
        return self.m2 + 3 * self.g4 * p ** 2


class BGSolver:
    """Chebyshev collocation on s in [0, 1], r = r+ + (r0 - r+) s, unknowns (phi, m, ln sigma) at the nodes:
    m' = (r^2/4)(V phi'^2/2 + V(phi)), (ln sigma)' = r phi'^2/4, (r^2 V phi')' + (ln sigma)' r^2 V phi' = r^2 V'(phi),
    m(r+) = r+/2 (V(r+) = 0), sigma(r0) = 1, phi(r0) = 0; the scalar equation at the horizon node is the regularity
    condition. With phih given, r+ is an unknown and phi(r+) = phih is imposed."""

    def __init__(self, N, r0=R_WALL):
        self.N, self.r0 = N, r0
        x, D = cheb(N)
        self.x, self.s, self.Ds = x, (x + 1) / 2, 2 * D

    def residual(self, u, rp, pot, phih=None):
        N1 = self.N + 1
        ph, m, ell = u[:N1], u[N1:2 * N1], u[2 * N1:3 * N1]
        if phih is not None:
            rp = u[3 * N1]
        Dl = self.r0 - rp
        rr = rp + Dl * self.s
        Dr = self.Ds / Dl
        php, mp, ellp = Dr @ ph, Dr @ m, Dr @ ell
        V = 1 - 2 * m / rr
        Rm = mp - (rr ** 2 / 4) * (0.5 * V * php ** 2 + pot.V(ph))
        Rl = ellp - rr * php ** 2 / 4
        Rp = Dr @ (rr ** 2 * V * php) + ellp * rr ** 2 * V * php - rr ** 2 * pot.V1(ph)
        Rm[-1] = m[-1] - rp / 2
        Rl[0] = ell[0]
        Rp[0] = ph[0]
        out = [Rp, Rm, Rl]
        if phih is not None:
            out.append(np.array([ph[-1] - phih]))
        return np.concatenate(out)

    def newton(self, u, rp, pot, phih=None, tol=1e-13, maxit=40):
        for _ in range(maxit):
            F = self.residual(u, rp, pot, phih)
            J = np.empty((len(F), len(u)))
            for k in range(len(u)):
                uc = u.astype(complex)
                uc[k] += 1e-30j
                J[:, k] = self.residual(uc, rp, pot, phih).imag / 1e-30
            du = np.linalg.solve(J, -F)
            u = u + du
            if np.max(np.abs(du)) < tol:
                break
        return u, float(np.max(np.abs(self.residual(u, rp, pot, phih))))

    def sads(self, rp, pot):
        rr = rp + (self.r0 - rp) * self.s
        m = rp * (1 + rp ** 2) / 2 - rr ** 3 / 2
        N1 = self.N + 1
        return self.newton(np.concatenate([np.zeros(N1), m, np.zeros(N1)]), rp, pot)[0]


class Saddle:
    """A solved background: nodal values, spectral derivatives, interpolation to arbitrary r."""

    def __init__(self, slv, u, rp, pot, res=None):
        N1 = slv.N + 1
        self.slv, self.u, self.rp, self.r0, self.pot, self.res = slv, u[:3 * N1].copy(), rp, slv.r0, pot, res
        Dl = slv.r0 - rp
        self.rn = rp + Dl * slv.s
        self.Dr = Dr = slv.Ds / Dl
        ph, m, ell = u[:N1], u[N1:2 * N1], u[2 * N1:3 * N1]
        V = 1 - 2 * m / self.rn
        S = np.exp(ell)
        self.nodal = {'ph': [ph, Dr @ ph, Dr @ Dr @ ph, Dr @ Dr @ Dr @ ph], 'V': [V, Dr @ V, Dr @ Dr @ V],
                      'sig': [S, Dr @ S, Dr @ Dr @ S]}
        self.phih = ph[-1]
        self.T = S[-1] * (Dr @ V)[-1] / (4 * math.pi)
        self.Tw = self.T / (S[0] * math.sqrt(V[0]))
        self.bw = 1 / self.Tw
        self.E = -16 * math.pi * self.r0 * math.sqrt(V[0])          # Brown-York energy up to a constant

    def at(self, rq):
        M = bary_matrix(self.slv.x, 2 * (rq - self.rp) / (self.r0 - self.rp) - 1)
        return {k: [M @ v for v in vs] for k, vs in self.nodal.items()}


def lowest_levels(sd, k=3):
    """Dirichlet levels of -box (Chebyshev collocation, regular at the horizon) on the saddle."""
    N1 = sd.slv.N + 1
    S, V = sd.nodal['sig'][0], sd.nodal['V'][0]
    Op = -np.diag(1 / (S * sd.rn ** 2)) @ sd.Dr @ np.diag(S * sd.rn ** 2 * V) @ sd.Dr
    keep = np.arange(1, N1)
    w, v = np.linalg.eig(Op[np.ix_(keep, keep)])
    i = np.argsort(w.real)
    vec = np.zeros(N1)
    vec[keep] = v[:, i[0]].real
    return w.real[i[:k]], vec / vec[-1]


def bifurcation(pot, slv):
    def L1(rp):
        return lowest_levels(Saddle(slv, slv.sads(rp, pot), rp, pot))[0][0]
    return so.brentq(lambda x: L1(x) + pot.m2, 0.5, 1.3, xtol=1e-14)


class Branch:
    """Hairy branch from the bifurcation r_b (lowest Dirichlet level of -box equal to -m2), continued in phih."""

    def __init__(self, pot, NBG=80):
        self.pot, self.slv = pot, BGSolver(NBG)
        self.rb = bifurcation(pot, self.slv)
        sd = Saddle(self.slv, self.slv.sads(self.rb, pot), self.rb, pot)
        self.trivial_b = sd
        _, vec = lowest_levels(sd)
        N1 = NBG + 1
        self.u = np.concatenate([0.01 * vec, sd.u[N1:], [self.rb]])
        self.ph = 0.01

    def at_phih(self, target, step=0.05):
        while self.ph < target - 1e-13:
            self.ph = min(target, self.ph + step)
            self.u, res = self.slv.newton(self.u, None, self.pot, phih=self.ph)
        u, res = self.slv.newton(self.u.copy(), None, self.pot, phih=target)
        return Saddle(self.slv, u, u[-1], self.pot, res)

    def at_rp(self, rp):
        """continue from the current point at fixed r+ (below the last phih reached)"""
        u, res = self.slv.newton(self.u[:-1].copy(), rp, self.pot)
        self.u = np.concatenate([u, [rp]])
        return Saddle(self.slv, u, rp, self.pot, res)


# =============================================================================================== reduced canonical action

class Jet:
    """Value, gradient and Hessian w.r.t. nv variables (forward-mode second-order differentiation)."""

    def __init__(self, v, g, h):
        self.v, self.g, self.h = v, g, h

    @staticmethod
    def const(v, nv):
        v = np.asarray(v, dtype=float)
        return Jet(v, np.zeros(v.shape + (nv,)), np.zeros(v.shape + (nv, nv)))

    @staticmethod
    def var(v, k, nv):
        J = Jet.const(v, nv)
        J.g[..., k] = 1.0
        return J

    def _c(self, o):
        return o if isinstance(o, Jet) else Jet.const(o, self.g.shape[-1])

    def __add__(self, o):
        o = self._c(o)
        return Jet(self.v + o.v, self.g + o.g, self.h + o.h)
    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.v, -self.g, -self.h)

    def __sub__(self, o):
        return self + (-self._c(o))

    def __rsub__(self, o):
        return self._c(o) - self

    def __mul__(self, o):
        if not isinstance(o, Jet):
            o = np.asarray(o, dtype=float)
            return Jet(self.v * o, self.g * o[..., None], self.h * o[..., None, None])
        return Jet(self.v * o.v, self.v[..., None] * o.g + o.v[..., None] * self.g,
                   self.v[..., None, None] * o.h + o.v[..., None, None] * self.h
                   + self.g[..., :, None] * o.g[..., None, :] + o.g[..., :, None] * self.g[..., None, :])
    __rmul__ = __mul__

    def fn(self, f0, f1, f2):
        a, b, c = f0(self.v), f1(self.v), f2(self.v)
        return Jet(a, b[..., None] * self.g,
                   b[..., None, None] * self.h + c[..., None, None] * self.g[..., :, None] * self.g[..., None, :])

    def __truediv__(self, o):
        if isinstance(o, Jet):
            return self * o.fn(lambda x: 1 / x, lambda x: -1 / x ** 2, lambda x: 2 / x ** 3)
        return self * (1.0 / np.asarray(o, dtype=float))

    def exp(self):
        return self.fn(np.exp, np.exp, np.exp)

    def sqrt(self):
        return self.fn(np.sqrt, lambda x: 0.5 / np.sqrt(x), lambda x: -0.25 / x ** 1.5)

    def mat(self, M):
        return Jet(M @ self.v, np.einsum('ij,j...->i...', M, self.g), np.einsum('ij,j...->i...', M, self.h))

    def dot(self, w):
        return Jet(w @ self.v, np.einsum('j,j...->...', w, self.g), np.einsum('j,j...->...', w, self.h))

    def __getitem__(self, k):
        return Jet(self.v[k], self.g[k], self.h[k])


class Reduced:
    """Reduced canonical action on the Hamiltonian-constraint surface (Whiting-York form, 1/16 pi G = F0/2 = 1):
        I(r+, phi(.)) = -16 pi beta_w r0 sqrt(1 - 2 m(r0)/r0) - 16 pi^2 r+^2,
        m(r0) = mu(r+) r+/2 + int_{r+}^{r0} mu (r^2/4)(V phi'^2/2 + V(phi)) dr,  mu(r) = exp(-int_r^{r0} s phi'^2/4 ds),
    the solution of the (linear in m) constraint with m(r+) = r+/2. Variables: r+ and phi at the N Lobatto nodes other
    than the wall (phi(r0) = 0). phi is the degree-N interpolant; all integrals on a fine Lobatto grid (M = 3N)."""

    def __init__(self, N, pot, r0=R_WALL, M=None):
        self.N, self.pot, self.r0 = N, pot, r0
        M = M or 3 * N
        x, D = cheb(N)
        xf, _, Qf, wf = cheb_ops(M)
        self.P = Cheb.chebvander(xf, N) @ np.linalg.inv(Cheb.chebvander(x, N))
        self.PD = self.P @ (2 * D)
        self.Q, self.w, self.s, self.M = Qf, wf, (xf + 1) / 2, M

    def action(self, rp, ph, beta_w):
        pot, r0 = self.pot, self.r0
        Dl = r0 - rp
        rr = rp + Dl * self.s
        phf, phs = ph.mat(self.P), ph.mat(self.PD)
        mu = (-(rr * phs * phs / (Dl * 4.0)).mat(self.Q)).exp()
        Vp = F0V * LAM + 0.5 * pot.m2 * phf * phf + 0.25 * pot.g4 * phf * phf * phf * phf
        dens = mu * rr * rr * 0.25 * (phs * phs * 0.5 / (Dl * Dl) + Vp) * Dl
        m0 = mu[self.M] * rp * 0.5 + dens.dot(self.w)
        return (1 - m0 * (2.0 / r0)).sqrt() * (-16 * math.pi * beta_w * r0) - rp * rp * (16 * math.pi ** 2)

    def hessian(self, rp, phv, beta_w):
        nv = self.N + 1
        g = np.zeros((self.N + 1, nv))
        for j in range(1, self.N + 1):
            g[j, j] = 1.0
        I = self.action(Jet.var(rp, 0, nv), Jet(np.asarray(phv, dtype=float), g, np.zeros((self.N + 1, nv, nv))), beta_w)
        return I.v, I.g, I.h


def reduced_info(sd):
    """(count, max |grad|, eigenvalues) of the reduced canonical action's Hessian at the saddle sd."""
    I, g, H = Reduced(sd.slv.N, sd.pot).hessian(sd.rp, sd.u[:sd.slv.N + 1], sd.bw)
    ev = np.linalg.eigvalsh((H + H.T) / 2)
    return int(np.sum(ev < 0)), float(np.max(np.abs(g))), ev


# =============================================================================================== numerics: l = 0 engine

JS = dict(chi=sp.symbols('chi_0:3'), sig=sp.symbols('sig_0:3'), V=sp.symbols('V_0:3'), ph=sp.symbols('ph_0:4'),
          U=sp.symbols('u_0:3'), om=sp.symbols('om_0:2'), be=sp.symbols('be_0:2'), ce=sp.symbols('ce_0:1'))
ARGS = (r,) + JS['chi'] + JS['sig'] + JS['V'] + JS['ph'] + JS['U'] + JS['om'] + JS['be'] + JS['ce'] + \
    (lam_s, F0_s, Z_s, J_s)


def jetify(e):
    rep = {}
    for k in (3, 2, 1):
        if k <= 2:
            rep[sp.Derivative(chi, (r, k))] = JS['chi'][k]
            rep[sp.Derivative(sig, (r, k))] = JS['sig'][k]
            rep[sp.Derivative(Vf, (r, k))] = JS['V'][k]
        rep[sp.Derivative(phb, (r, k))] = JS['ph'][k]
    rep[sp.Derivative(om, r)] = JS['om'][1]
    rep[sp.Derivative(be, r)] = JS['be'][1]
    e = e.subs(rep).subs({chi: JS['chi'][0], sig: JS['sig'][0], Vf: JS['V'][0], phb: JS['ph'][0], U0: JS['U'][0],
                          U1: JS['U'][1], U2: JS['U'][2], om: JS['om'][0], be: JS['be'][0], ce: JS['ce'][0]})
    left = [x for x in e.atoms(sp.Function, sp.Derivative) if not isinstance(x, (sp.exp, sp.sin, sp.cos))]
    if left:
        raise ValueError(f'unconverted {left}')
    return e


def lamb(e):
    return sp.lambdify(ARGS, jetify(e), 'numpy')


class Engine:
    def __init__(self, frame):
        F = l0_forms(frame)
        self.frame = frame
        self.terms = {k: [(i, p, j, q, lamb(c)) for (i, p, j, q, c) in F[k]] for k in ('hess', 'norm', 'gauge', 'G', 'W')}
        self.gbc = [(k, p, lamb(c)) for (k, p, c) in F['gbc']]

    @staticmethod
    def _args(bgv, met, rr, consts):
        z = np.zeros_like(rr)
        return ((rr,) + tuple(bgv.get('chi', [z, z, z])) + tuple(bgv['sig']) + tuple(bgv['V']) + tuple(bgv['ph'])
                + tuple(bgv['U']) + (met['om'][0], met['om'][1], met['be'][0], met['be'][1], met['ce'][0]) + consts)

    def build(self, dom, bgv_q, met_q, bgv_w, met_w, consts):
        N1 = dom.N + 1
        args = self._args(bgv_q, met_q, dom.rq, consts)
        M = {}
        for key in ('hess', 'norm', 'gauge', 'G', 'W'):
            nf = 1 if key in ('G', 'W') else 4
            A = np.zeros((nf * N1, nf * N1))
            for (i, p, j, q, fn) in self.terms[key]:
                cv = fn(*args) * np.ones_like(dom.rq)
                A[i * N1:(i + 1) * N1, j * N1:(j + 1) * N1] += dom.rows_q[p].T @ ((dom.wq * cv)[:, None] * dom.rows_q[q])
            M[key + '_raw'] = A
            M[key] = (A + A.T) / 2
        e0, e1 = dom.endpoint(0), dom.endpoint(1)

        def e(k, p, end, coef=1.0, nfield=4):
            v = np.zeros(nfield * N1)
            v[k * N1:(k + 1) * N1] = coef * (e0 if end == 0 else e1)[p]
            return v
        argw = self._args(bgv_w, met_w, np.array([dom.r2]), consts)
        rows = [e(0, 0, 0) - e(1, 0, 0),                         # no conical defect at the horizon: a = b
                e(0, 0, 1), e(2, 0, 1), e(3, 0, 1)]                # Dirichlet wall: h_tautau = angular part = p = 0
        row = np.zeros(4 * N1)
        for (k, p, fn) in self.gbc:
            row += e(k, p, 1, float(np.asarray(fn(*argw)).ravel()[0]))
        rows.append(row)                                           # LMS: P^dag v = 0 at the wall
        M['C'] = np.array(rows)
        M['Cg'] = np.array([e(0, 0, 1, nfield=1)])                 # gauge parameters vanish on the wall
        M['dom'] = dom
        return M


def analyze(M, betas=(1.0, 2.7), keep_vectors=False):
    """Physical spectrum (eigenvalues of (Hess + w K, N) that do not move with w), gauge-operator spectrum, LMS count,
    mode index Delta_I = #(+) - #(-) - n_W, inertia of N, and inertia of Hess + w K at w = 1 and w = 10 (in the
    continuum it does not depend on w; a w-dependent discrete count flags a numerically null direction)."""
    Zc = sla.null_space(M['C'])
    Hr, Nr, Kr = Zc.T @ M['hess'] @ Zc, Zc.T @ M['norm'] @ Zc, Zc.T @ M['gauge'] @ Zc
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
                ns, vec = 0, (Zc @ v if keep_vectors else None)
            else:
                vr = np.real(v * np.exp(-1j * np.angle(v[np.argmax(np.abs(v))])))
                ns, vec = int(np.sign(vr @ Nr @ vr)), (Zc @ vr if keep_vectors else None)
            phys.append(dict(mu=w, ns=ns, vec=vec))
    phys.sort(key=lambda m: m['mu'].real)
    Zg = sla.null_space(M['Cg'])
    gev = sla.eigh(Zg.T @ M['G'] @ Zg, Zg.T @ M['W'] @ Zg, eigvals_only=True)
    nW = int(np.sum(gev < 0))
    neg = [m for m in phys if m['mu'].real < 0]
    eN = np.linalg.eigvalsh(Nr)
    return dict(phys=phys, gev=gev, nW=nW, n_lms=len(neg),
                delta=sum(1 for m in neg if m['ns'] > 0) - sum(1 for m in neg if m['ns'] < 0) - nW,
                n_negnorm=sum(1 for m in neg if m['ns'] < 0), n_cplx=sum(1 for m in neg if m['ns'] == 0),
                nneg_N=int(np.sum(eN < 0)), nneg_HK=int(np.sum(np.linalg.eigvalsh(Hr + betas[0] * Kr) < 0)),
                nneg_HK10=int(np.sum(np.linalg.eigvalsh(Hr + 10.0 * Kr) < 0)), Z=Zc, M=M)


_ENG = {}


def engine(frame='E'):
    if frame not in _ENG:
        _ENG[frame] = Engine(frame)
    return _ENG[frame]


# =============================================================================================== metrics and runs

def jordan_to_E(lam, beta, c, J, Z0=1.0):
    """Constant-scalar Einstein data of the Jordan metric (lam, beta, c) for coupling J (F0 = 2, n = 4)."""
    K0 = Z0 + 4 * (n - 1) * J ** 2 / ((n - 2) * F0V)
    aS = -4 * J / ((n - 2) * F0V)
    return K0, beta - aS * (1 + n * lam), c - 2 * n * beta * aS + n * (1 + n * lam) * aS ** 2


def W1E(lam, bE, C):
    return (1 + n * lam) * C - n * bE ** 2


def W2E(lam, bE, C, K0):
    """NOTE.md's W2 in Einstein variables: 4 K0 (1+n lam) - (n-2) F0 (C(1+lam) - bE^2)."""
    return 4 * K0 * (1 + n * lam) - (n - 2) * F0V * (C * (1 + lam) - bE ** 2)


def in_window_E(lam, bE, C, K0):
    return lam > -1 and W1E(lam, bE, C) < 0 and W2E(lam, bE, C, K0) < 0


def run(sd, lam, bE, C, K0=1.0, J=0.0, omega=True, N=40, keep_vectors=False, cfun=None):
    """LMS analysis on saddle sd for the Einstein-frame metric omega(r)[G_lam + 2 bE p tr h + C p^2], p in units with
    kinetic coefficient K0 (the Jordan scalar of the exponential coupling), omega = exp(2 J phib_p) (F0 = 2).
    cfun(rr, phib_canonical) -> C(r) replaces the constant C if given."""
    pot = sd.pot
    dom = Domain(sd.rp, sd.r0, N)
    sK = math.sqrt(K0)

    def bgv(rr):
        v = sd.at(rr)
        phE = v['ph']
        return dict(sig=v['sig'], V=v['V'], ph=[x / sK for x in phE],
                    U=[pot.V(phE[0]), sK * pot.V1(phE[0]), K0 * pot.V2(phE[0])])

    def met(rr):
        v = sd.at(rr)
        php, php1 = v['ph'][0] / sK, v['ph'][1] / sK
        o, z = np.ones_like(rr), np.zeros_like(rr)
        w = np.exp(2 * J * php) if (omega and J) else o
        w1 = 2 * J * php1 * w if (omega and J) else z
        cc = cfun(rr, v['ph'][0]) if cfun is not None else C * o
        return dict(om=[w, w1], be=[bE * o, z], ce=[cc])
    rw = np.array([sd.r0])
    M = engine('E').build(dom, bgv(dom.rq), met(dom.rq), bgv(rw), met(rw), (lam, F0V, K0, 0.0))
    return analyze(M, keep_vectors=keep_vectors)


def run_J(sd, lam, beta, c, J, N=40, omega=True, keep_vectors=False):
    """Jordan metric (lam, beta, c) of the exponential coupling J, computed in the Einstein frame."""
    K0, bE, C = jordan_to_E(lam, beta, c, J)
    return run(sd, lam, bE, C, K0=K0, J=J, omega=omega, N=N, keep_vectors=keep_vectors)


def run_jordan_frame(sd, lam, beta, c, J, N=40):
    """The same problem computed directly in Jordan variables: background g_J = exp(2 chi) g_E, chi = J phib/F0, Jordan
    scalar phib = phib_E/sqrt(K0), potential U = exp(-4 J phi/F0) V(sqrt(K0) phi), metric (lam, beta, c), omega = 1."""
    pot = sd.pot
    K0 = 1 + 3 * J ** 2
    sK = math.sqrt(K0)
    dom = Domain(sd.rp, sd.r0, N)

    def bgv(rr):
        v = sd.at(rr)
        phE = v['ph']
        ph = [x / sK for x in phE]
        e = np.exp(-2 * J * ph[0])
        Vv, V1, V2 = pot.V(phE[0]), pot.V1(phE[0]), pot.V2(phE[0])
        return dict(chi=[J * x / F0V for x in ph[:3]], sig=v['sig'], V=v['V'], ph=ph,
                    U=[e * Vv, e * (-2 * J * Vv + sK * V1), e * (4 * J ** 2 * Vv - 4 * J * sK * V1 + K0 * V2)])

    def met(rr):
        o, z = np.ones_like(rr), np.zeros_like(rr)
        return dict(om=[o, z], be=[beta * o, z], ce=[c * o])
    rw = np.array([sd.r0])
    M = engine('J').build(dom, bgv(dom.rq), met(dom.rq), bgv(rw), met(rw), (lam, F0V, 1.0, J))
    return analyze(M)


def spectrum_dev(ra, rb, k=10):
    a = sorted(ra['phys'], key=lambda m: (round(m['mu'].real, 6), m['mu'].imag))
    b = sorted(rb['phys'], key=lambda m: (round(m['mu'].real, 6), m['mu'].imag))
    k = min(k, len(a), len(b))
    return max(abs(x['mu'] - y['mu']) / max(1.0, abs(x['mu'])) for x, y in zip(a[:k], b[:k]))


def K_IR_const(lam, bE, C, K0, kap, m2):
    """The constant-scalar infrared combination (IR note): (n-2) F0 C kappa + 4(1+n lam) K0 m^2."""
    return (n - 2) * F0V * C * kap + 4 * (1 + n * lam) * K0 * m2


# =============================================================================================== level-wise model

def scalar_levels(sd, k=12):
    """Bare Einstein-frame scalar operator -box + V''(phib) (Dirichlet, regular at the horizon): eigenvalues nu_j with
    level averages L_j = <-box>_j, kappa_j = <2 V/((n-2)F0)>_j and m_j^2 = <V''>_j in the measure sigma r^2 dr."""
    N1 = sd.slv.N + 1
    rr, S, V, ph = sd.rn, sd.nodal['sig'][0], sd.nodal['V'][0], sd.nodal['ph'][0]
    box = -np.diag(1 / (S * rr ** 2)) @ sd.Dr @ np.diag(S * rr ** 2 * V) @ sd.Dr
    Op = box + np.diag(sd.pot.V2(ph))
    keep = np.arange(1, N1)
    w, v = np.linalg.eig(Op[np.ix_(keep, keep)])
    i = np.argsort(w.real)
    w, v = w.real[i], v[:, i].real
    wcc = cheb_ops(sd.slv.N)[3]
    wr = wcc * (sd.r0 - sd.rp) * S * rr ** 2
    kap = 2 * sd.pot.V(ph) / ((n - 2) * F0V)
    out = []
    for j in range(min(k, len(w))):
        u = np.zeros(N1)
        u[keep] = v[:, j]
        nrm = np.sum(wr * u * u)
        out.append(dict(nu=w[j], L=np.sum(wr * u * (box @ u)) / nrm, kap=np.sum(wr * u * kap * u) / nrm,
                        m2=np.sum(wr * u * sd.pot.V2(ph) * u) / nrm))
    return out


def dressed_levels(sd, k=12):
    """Constraint-dressed scalar operator: the phi-phi block of the reduced canonical action at fixed r+, normalised
    to equal -box + V'' at phib = 0 (measure sigma r^2 dr, sigma(r0) = 1)."""
    I, g, H = Reduced(sd.slv.N, sd.pot).hessian(sd.rp, sd.u[:sd.slv.N + 1], sd.bw)
    S, V = sd.nodal['sig'][0], sd.nodal['V'][0]
    wcc = cheb_ops(sd.slv.N)[3]
    Mw = (wcc * (sd.r0 - sd.rp) * S * sd.rn ** 2)[1:]
    P = 16 * math.pi * sd.bw / math.sqrt(V[0])
    return sla.eigh(H[1:, 1:] / (P / 4), np.diag(Mw), eigvals_only=True)[:k]


def per_level_pred(levels, lam, bE, C, K0, nus=None):
    """Per-level pencil of the IR note with the level averages of a hairy saddle:
    A_j = [[g(kap_j - (1+lam)L_j), -g bE L_j], [0, K0 nu_j]], R = [[1+n lam, n bE], [bE, C]], g = (n-2)F0/4.
    Returns the number of eigenvalues with Re < 0 over the levels with nu_j >= 0."""
    g = F0V * (n - 2) / 4
    tot = 0
    for j, lv in enumerate(levels):
        nu = lv['nu'] if nus is None else nus[j]
        if nu < 0:
            continue
        A = np.array([[g * (lv['kap'] - (1 + lam) * lv['L']), -g * bE * lv['L']], [0.0, K0 * nu]])
        R = np.array([[1 + n * lam, n * bE], [bE, C]])
        tot += int(np.sum(np.real(sla.eig(A, R, right=False)) < 0))
    return tot


# =============================================================================================== A: symbolic

KMAX = 5
_JV = sp.symbols(f'V_0:{KMAX + 1}')
_JS = sp.symbols(f'S_0:{KMAX + 1}')
_JP = sp.symbols(f'P_0:{KMAX + 2}')
_Ju = sp.symbols('u_0:6')
_JV = (sp.Symbol('V_0', positive=True),) + _JV[1:]
_JS = (sp.Symbol('S_0', positive=True),) + _JS[1:]


def to_jet(e, fl=None):
    rep = {}
    for k in range(KMAX, 0, -1):
        rep[sp.Derivative(Vf, (r, k))] = _JV[k]
        rep[sp.Derivative(sig, (r, k))] = _JS[k]
        rep[sp.Derivative(phb, (r, k))] = _JP[k]
    e = e.subs(rep).subs({Vf: _JV[0], sig: _JS[0], phb: _JP[0], U0: _Ju[0], U1: _Ju[1], U2: _Ju[2], U3: _Ju[3]})
    if fl is not None:
        rep2 = {}
        for name, F in zip(FLUCT, fl):
            for k in range(6, 0, -1):
                rep2[sp.Derivative(F, (r, k))] = sp.Symbol(f'{name}_{k}')
        e = e.subs(rep2).subs({F: sp.Symbol(f'{name}_0') for name, F in zip(FLUCT, fl)})
    return e


def bg_rules(B1):
    """Einstein-frame background equations solved for V', sigma', phib'' (and their derivatives): E_tt = 0 (Hamiltonian
    constraint), E_rr = 0, E_phi = 0; derivatives of U0, U1, ... by the chain rule."""
    at = {th0: sp.pi / 3}
    Ett = to_jet(B1['E'][0][0].c[0].subs(chi, 0).doit().subs(at))
    Err = to_jet(B1['E'][1][1].c[0].subs(chi, 0).doit().subs(at))
    Ep = to_jet(B1['Ephi'].c[0].subs(chi, 0).doit())
    V1r = sp.solve(Ett, _JV[1])[0]
    S1r = sp.solve(Err.subs(_JV[1], V1r), _JS[1])[0]
    P2r = sp.solve(Ep.subs({_JV[1]: V1r, _JS[1]: S1r}), _JP[2])[0]
    base = {_JV[0]: V1r, _JS[0]: S1r, _JP[0]: _JP[1], _JP[1]: P2r, _Ju[0]: _Ju[1] * _JP[1], _Ju[1]: _Ju[2] * _JP[1],
            _Ju[2]: _Ju[3] * _JP[1], _Ju[3]: _Ju[4] * _JP[1]}

    def D(e):
        return sp.diff(e, r) + sum(sp.diff(e, s) * v for s, v in base.items())
    rules = {_JV[1]: V1r, _JS[1]: S1r, _JP[2]: P2r}
    cur = [V1r, S1r, P2r]
    for k in range(2, KMAX):
        cur = [sp.cancel(D(x)) for x in cur]
        rules[_JV[k]], rules[_JS[k]], rules[_JP[k + 1]] = cur
    return rules, (Ett, Err, Ep)


def run_A():
    section("A", "Symbolic: the l = 0 Einstein-scalar fluctuation problem on a general static hairy background")
    # A1 direct linearisation versus the directly expanded action
    t0 = time.time()
    B2 = build({}, K=2)
    a, b, c, p = B2['fields']
    g, gi, Phi = B2['g'], B2['gi'], B2['Phi']
    prod = g[0] * g[1] * g[2] * g[3]
    p0 = prod.c[0]
    sqrtS = prod.fn([sp.sqrt(p0), 1 / (2 * sp.sqrt(p0)), -1 / (4 * p0 ** sp.Rational(3, 2))])
    L = sqrtS * (B2['R'] * (-F0_s / 2) + gi[1] * Phi.d(r) * Phi.d(r) * (Z_s / 2) + Phi.fn([U0, U1, U2]))
    at, ang = {th0: sp.pi / 3}, sp.sin(sp.pi / 3)
    L1 = sp.expand(L.c[1].subs(chi, 0).doit().subs(at) / ang)
    L2 = sp.expand(L.c[2].subs(chi, 0).doit().subs(at) / ang)

    def EL(Lx, q):
        return sp.diff(Lx, q) - sp.diff(sp.diff(Lx, sp.diff(q, r)), r) + sp.diff(sp.diff(Lx, sp.diff(q, r, 2)), r, 2)
    B1 = build({}, K=1)
    E, Ephi = B1['E'], B1['Ephi']
    gb = [B1['g'][i].c[0] for i in range(n)]
    sg = B1['sqrtg']
    claims = {a: sg * E[0][0].c[1] / gb[0], b: sg * E[1][1].c[1] / gb[1],
              c: sg * (E[2][2].c[1] / gb[2] + E[3][3].c[1] / gb[3]), p: sg * Ephi.c[1]}
    rules, (Ett, Err, Ep) = bg_rules(B1)
    ok1 = ok2 = True
    for q in (a, b, c, p):
        ok1 &= sp.simplify(to_jet(EL(L1, q), (a, b, c, p)).subs(rules)) == 0
        d = EL(L2, q) - claims[q].subs(chi, 0).doit().subs(at) / ang
        ok2 &= sp.simplify(sp.together(to_jet(sp.expand(d), (a, b, c, p)).subs(rules))) == 0
    note("background equations used: " + f"V' = {sp.simplify(rules[_JV[1]])},  sigma'/sigma = "
         f"{sp.simplify(rules[_JS[1]] / _JS[0])},  E_phi: {sp.simplify(Ep)}")
    report("A1 general static hairy background (sigma, V, phibar arbitrary functions, general potential U; Einstein "
           "frame, F0, Z symbolic): expanding sqrt(g)[-F0 R/2 + Z(dphi)^2/2 + U] directly to O(eps^2) on h = a g_tt "
           "dtau^2 + b g_rr dr^2 + c r^2 dOmega^2, phi = phibar + eps p, the O(eps) Euler-Lagrange derivatives vanish on "
           "the background equations, and the O(eps^2) Euler-Lagrange derivatives equal the directly linearised field "
           "equations sqrt(g)(dE_tt/g_tt, dE_rr/g_rr, dE_thth/g_thth + dE_phph/g_phph, dE_phi) modulo the background "
           "equations (solved for V', sigma', phibar'' and differentiated) [symbolic]", ok1 and ok2,
           f"{time.time() - t0:.0f} s")
    # A2 gauge directions (L_xi g, xi.grad phibar) are null directions of the linearised equations
    t0 = time.time()
    Xi = sp.Function('Xi')(r)
    gauge_sub = {a: sp.diff(sig ** 2 * Vf, r) * Xi / sig ** 2, b: 2 * Vf * sp.diff(Xi, r) + sp.diff(Vf, r) * Xi,
                 c: 2 * Vf * Xi / r, p: Vf * Xi * sp.diff(phb, r)}
    ok = True
    for expr in [E[i][i].c[1] for i in range(3)] + [Ephi.c[1]]:
        e = expr.subs(chi, 0).doit().subs(at).subs(gauge_sub).doit()
        e = to_jet(sp.expand(e))
        rep = {sp.Derivative(Xi, (r, k)): sp.Symbol(f'X_{k}') for k in range(4, 0, -1)}
        e = e.subs(rep).subs(Xi, sp.Symbol('X_0'))
        ok &= sp.simplify(sp.together(e.subs(rules))) == 0
    report("A2 the pure-gauge directions on a hairy background are (L_xi g, xi.grad phibar) = (a, b, c, p) = "
           "((sigma^2 V)' Xi/sigma^2, 2 V Xi' + V' Xi, 2 V Xi/r, V Xi phibar') for xi = Xi(r) dr; the linearised field "
           "equations vanish on them modulo the background equations (Bianchi identity with matter), so Hess(gauge, .) = 0 "
           "[symbolic]", ok, f"{time.time() - t0:.0f} s")
    # A3 the gauge block depends on the matter metric; pointwise structure
    t0 = time.time()
    FE = l0_forms('E')
    mat = {be, ce}
    has_matter = [any(sp.sympify(cf).has(x) for x in mat) for (_, _, _, _, cf) in FE['G']]
    free_at_const = all(not sp.sympify(cf).subs(sp.Derivative(phb, r), 0).has(be) and
                        not sp.sympify(cf).subs(sp.Derivative(phb, r), 0).has(ce) for (_, _, _, _, cf) in FE['G'])
    # pointwise: traceless part + (T, s) form; det of the (T, s) form = W1/n; longitudinal waves: [[1+lam, beta],[beta, c]]
    lam_, b_, c_, T_, s_ = sp.symbols('lam beta c T s')
    Q = (1 + n * lam_) / n * T_ ** 2 + 2 * b_ * s_ * T_ + c_ * s_ ** 2
    detQ = sp.Matrix([[(1 + n * lam_) / n, b_], [b_, c_]]).det()
    okQ = sp.simplify(detQ - ((1 + n * lam_) * c_ - n * b_ ** 2) / n) == 0
    kx = sp.symbols('k0:4')
    k2 = sum(x ** 2 for x in kx)
    Hl = sp.Matrix(4, 4, lambda i, j: 2 * kx[i] * kx[j])           # L_xi g for xi parallel to k (|xi| = 1, k.xi = |k|)
    longit = sp.simplify(sum(Hl[i, j] ** 2 for i in range(4) for j in range(4)) / 4 + lam_ * (Hl.trace() / 2) ** 2
                         - (1 + lam_) * k2 ** 2)
    okL = longit == 0
    report("A3 the gauge block depends on the matter metric: G(L_xi g, xi.grad phibar) = om sqrt(g)[|L_xi g|^2 + "
           "lam (tr L_xi g)^2 + 2 beta (xi.grad phibar) tr L_xi g + c (xi.grad phibar)^2]; every beta, c term carries "
           "phibar' and drops out for constant phibar (the IR note's matter-free block). Pointwise, with T = tr L_xi g "
           "and s = xi.grad phibar, G = |traceless part|^2 + Q(T, s), det Q = W1/n < 0 inside the window, so gauge "
           "positivity is not pointwise; for longitudinal waves |L_xi g|^2/4 + lam (T/2)^2 = (1+lam)|k|^4, i.e. the "
           "(T, s) form [[1+lam, beta],[beta, c]] [symbolic]",
           any(has_matter) and free_at_const and okQ and okL, f"{time.time() - t0:.0f} s")
    # A4 the hairy trace lemma and the scalar equation
    t0 = time.time()
    a1, b1, c1, p1 = B1['fields']
    gbs = [x.subs(chi, 0).doit() for x in gb]
    hrel = [a1, b1, c1, c1]
    hlow = [hrel[i] * gbs[i] for i in range(n)]
    Gam0 = [[[sp.sympify(B1['Gam'][A][B_][C].c[0]).subs(chi, 0).doit() for C in range(n)] for B_ in range(n)] for A in range(n)]
    trE = sum(E[i][i].c[1].subs(chi, 0).doit() / gbs[i] for i in range(n))
    tt = sum(hrel)

    def box_s(f):
        return sum((sp.diff(f, XC[A], 2) - sum(Gam0[Ee][A][A] * sp.diff(f, XC[Ee]) for Ee in range(n))) / gbs[A]
                   for A in range(n))
    divh = [sum((sp.diff(hlow[B_] if A == B_ else 0, XC[A]) - sum(Gam0[Ee][A][A] * (hlow[B_] if Ee == B_ else 0)
                                                                  + Gam0[Ee][A][B_] * (hlow[A] if A == Ee else 0)
                                                                  for Ee in range(n))) / gbs[A] for A in range(n))
            for B_ in range(n)]
    ddh = sum((sp.diff(divh[B_], XC[B_]) - sum(Gam0[Ee][B_][B_] * divh[Ee] for Ee in range(n))) / gbs[B_]
              for B_ in range(n))
    kap = 2 * U0 / ((n - 2) * F0_s)
    gradgrad = Vf * sp.diff(phb, r) * sp.diff(p1, r)
    rhs = (n - 2) * F0_s / 4 * (box_s(tt) - ddh + kap * tt) + (n - 2) / 2 * Z_s * gradgrad + sp.Rational(n, 2) * U1 * p1
    okT = sp.simplify(sp.together(to_jet(sp.expand((trE - rhs).subs(at)), (a1, b1, c1, p1)).subs(rules))) == 0
    # scalar equation: dE_phi = -Z box p + U2 p + Z h^ab nabla_a nabla_b phibar + Z (div h - dt/2).grad phibar
    hup = [hrel[i] / gbs[i] for i in range(n)]
    nnphi = [sp.diff(phb, XC[A], 2) * (1 if A == 1 else 0) - sum(Gam0[Ee][A][A] * (sp.diff(phb, r) if Ee == 1 else 0)
                                                                for Ee in range(n)) for A in range(n)]
    hnn = sum(hup[A] * nnphi[A] for A in range(n))
    claimP = -Z_s * box_s(p1) + U2 * p1 + Z_s * hnn + Z_s * (divh[1] - sp.diff(tt, r) / 2) * Vf * sp.diff(phb, r)
    okP = sp.simplify(sp.together(to_jet(sp.expand(Ephi.c[1].subs(chi, 0).doit() - claimP), (a1, b1, c1, p1)).subs(rules))) == 0
    hnn_j = sp.expand(to_jet(hnn, (a1, b1, c1, p1)).subs(rules))
    ca, cb, cc = [hnn_j.coeff(sp.Symbol(f'{x}_0')) for x in ('a', 'b', 'c')]
    not_trace = sp.simplify(ca - cb) != 0 or sp.simplify(2 * ca - cc) != 0
    note(f"h^ab nabla_a nabla_b phibar on the l = 0 sector: coefficients of (a, b, c) = ({sp.simplify(ca)}, "
         f"{sp.simplify(cb)}, {sp.simplify(cc)}) (not proportional to (1, 1, 2))")
    report("A4 hairy trace lemma (Einstein frame, any static Einstein-scalar background): g^ab dE_ab = ((n-2)F0/4)[box t "
           "- nabla^a nabla^b h_ab + kappa(r) t] + ((n-2)/2) Z grad phibar.grad p + (n/2) U'(phibar) p with kappa(r) = "
           "2 U(phibar)/((n-2)F0); the h(grad phibar, grad phibar) terms of the curvature and of the stress tensor cancel. "
           "So on physical modes, with a constant Einstein-frame metric, the trace equation closes in (t, p). The scalar "
           "equation does not: dE_phi = -Z box p + U'' p + Z (div h - dt/2).grad phibar + Z h^ab nabla_a nabla_b phibar, "
           "and the last term is not a function of t. The IR note's per-level (t, p) pencil is therefore not exact on a "
           "hairy saddle [symbolic]", okT and okP and not_trace, f"{time.time() - t0:.0f} s")
    # A5 the J family: exponential coupling, frame map of the metric
    t0 = time.time()
    phs, Js, F0s, Z0s, lam5, beta5, c5, nn = sp.symbols('phi J F0 Z0 lam beta c n', real=True)
    Ff = F0s * sp.exp(-2 * Js * phs / F0s)
    Zf = Z0s * Ff / F0s
    # Einstein-frame kinetic coefficient for g_E = (F/F0)^(2/(n-2)) g_J: K = (F0/F)[Z + (n-1)/(n-2) F'^2/F]
    Kf = (F0s / Ff) * (Zf + sp.Rational(n - 1, n - 2) * sp.diff(Ff, phs) ** 2 / Ff)
    okK = sp.simplify(Kf - (Z0s + 4 * (n - 1) * Js ** 2 / ((n - 2) * F0s))) == 0
    a_map = -sp.Rational(2, n - 2) * sp.diff(Ff, phs) / Ff               # h_J = Omega^-2 (h_E + a p g_E)
    ok_a = sp.simplify(a_map - 4 * Js / ((n - 2) * F0s)) == 0
    # pointwise pull-back of G_J: with h_J = Omega^-2 (h + a p g), |h_J|^2_J = |h + a p g|^2, tr_J h_J = tr(h + a p g)
    hs = sp.symbols('h0:4')
    pp = sp.Symbol('p')
    hJ = [x + a_map * pp for x in hs]
    GJ = sum(x ** 2 for x in hJ) + lam5 * sum(hJ) ** 2 + 2 * beta5 * pp * sum(hJ) + c5 * pp ** 2
    aS = -4 * Js / ((n - 2) * F0s)
    bE5 = beta5 - aS * (1 + n * lam5)
    C5 = c5 - 2 * n * beta5 * aS + n * (1 + n * lam5) * aS ** 2
    GE = sum(x ** 2 for x in hs) + lam5 * sum(hs) ** 2 + 2 * bE5 * pp * sum(hs) + C5 * pp ** 2
    okG = sp.simplify(sp.expand(GJ - GE)) == 0
    report("A5 the J family. For F = F0 exp(-2 J phi/F0), Z = Z0 F/F0 the Einstein-frame kinetic coefficient is the "
           "constant K0 = Z0 + 4(n-1)J^2/((n-2)F0) (so the Einstein frame is minimally coupled, the theory is the IR "
           "note's at phi0 = 0, and the hairy branch is J-independent in canonical variables); the linearised frame map "
           "h_J = Omega^-2 (h_E - a_S p g_E) has the constant a_S = -4J/((n-2)F0); and the Jordan metric (lam, beta, c) "
           "pulls back to omega(r) [G_lam + 2 beta_E p tr h + C p^2] with the constant-scalar beta_E, C and the weight "
           "omega = (F0/F(phibar))^(n/(n-2)) (pointwise identity on diagonal h) [symbolic]", okK and ok_a and okG,
           f"{time.time() - t0:.0f} s")
    FJ = l0_forms('J')
    note(f"l = 0 forms: Einstein frame {len(FE['hess'])} Hessian terms ({FE['time']:.0f} s), Jordan frame "
         f"{len(FJ['hess'])} ({FJ['time']:.0f} s)")


# =============================================================================================== branches (cached)

BRANCHES = {}
SUPER_PHIH = [0.1, 0.3, 0.5, 0.7, 0.9, 1.0, 1.1, 1.2, 1.3]
SUPER_RP = [0.3, 0.2, 0.1]
SUB_PHIH = [0.1, 0.3, 0.5, 0.7, 0.9, 1.1, 1.3]


def branch_points(kind):
    """'super': m2 = -10, g4 = 1 (supercritical, from r_b down to r+ = 0.1); 'sub': m2 = -10, g4 = -3 (subcritical);
    'second': m2 = -15, g4 = 2 (supercritical, a second potential)."""
    if kind in BRANCHES:
        return BRANCHES[kind]
    t0 = time.time()
    if kind == 'super':
        br = Branch(Pot(-10.0, 1.0))
        pts = [br.at_phih(x) for x in SUPER_PHIH]
        pts += [br.at_rp(x) for x in SUPER_RP]
    elif kind == 'sub':
        br = Branch(Pot(-10.0, -3.0))
        pts = [br.at_phih(x) for x in SUB_PHIH]
    else:
        br = Branch(Pot(-15.0, 2.0))
        pts = [br.at_phih(x) for x in (0.2, 0.5, 0.8, 1.1, 1.3, 1.5)]
        pts += [br.at_rp(x) for x in (0.45, 0.3, 0.2)]
    for sd in pts:
        sd.red = reduced_info(sd)[0]
    BRANCHES[kind] = (br, pts)
    note(f"branch '{kind}' (m2 = {br.pot.m2:g}, g4 = {br.pot.g4:g}): r_b = {br.rb:.12f}; {len(pts)} saddles in "
         f"{time.time() - t0:.0f} s")
    return br, pts


def ir_module():
    """The IR note's engine (constant-scalar saddles), used for cross-checks only."""
    import os
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'matter_window_ir_2026-10-15'))
    import matter_window_ir_checks
    return matter_window_ir_checks


_TURN = {}


def turning():
    """The supercritical branch at the minimum of the wall temperature, located twice: as the minimum of T_wall(phih)
    and as the zero of the lowest eigenvalue of the reduced Hessian."""
    if not _TURN:
        br, _ = branch_points('super')
        slv, pot = br.slv, br.pot
        bt = Branch(pot)
        bt.at_phih(1.10)

        def solve(phh):
            u, _ = slv.newton(bt.u.copy(), None, pot, phih=phh)
            return Saddle(slv, u, u[-1], pot)
        rmin = so.minimize_scalar(lambda x: solve(x).Tw, bracket=(1.08, 1.13, 1.18), tol=1e-12)
        ph_H = so.brentq(lambda x: reduced_info(solve(x))[2][0], 1.10, 1.17, xtol=1e-13)
        _TURN.update(phT=rmin.x, Tmin=rmin.fun, phH=ph_H, sdH=solve(ph_H), sdT=solve(rmin.x))
    return _TURN


def label(sd):
    return f"r+={sd.rp:.3f}/phih={sd.phih:.2f}"


# =============================================================================================== B: background

def run_B():
    section("B", "The hairy branch, its precision, and the canonical-ensemble (reduced-action) count")
    br, pts = branch_points('super')
    brs, pts_s = branch_points('sub')
    # B1 bifurcation
    Lb = lowest_levels(br.trivial_b)[0][0]
    ir_ok, ir_val = True, float('nan')
    try:
        ir = ir_module()
        ir_val = float(ir.dirichlet_levels(br.rb, N=56)[0])
        ir_ok = abs(ir_val - 10.0) < 1e-8
    except Exception as exc:                                       # the comparison is optional
        note(f"IR engine not importable ({exc}); comparison skipped")
    Tb = br.trivial_b.Tw
    sup = [sd.Tw for sd in pts[:3]]
    sub = [sd.Tw for sd in pts_s[:3]]
    ok = abs(Lb - 10.0) < 1e-9 and ir_ok and all(x < Tb for x in sup) and sup[0] > sup[1] > sup[2] \
        and all(x > Tb for x in sub) and sub[0] < sub[1] < sub[2]
    report("B1 the hair bifurcation: for m2 = -10 the lowest Dirichlet level of -box on the Schwarzschild-AdS cavity "
           "saddle equals -m2 = 10 at r_b; a scalar profile branches off there. With g4 = +1 it exists below the "
           "bifurcation temperature and the wall temperature falls along it (supercritical); with g4 = -3 above it and "
           "rising (subcritical) [numerical]", ok,
           f"r_b = {br.rb:.12f}, L_1(r_b) = {Lb:.12f} (collocation), {ir_val:.10f} (IR engine, Galerkin N = 56); "
           f"T_b = {Tb:.8f}; T_w super {', '.join(f'{x:.6f}' for x in sup)}; sub {', '.join(f'{x:.6f}' for x in sub)}")
    # B2 precision
    res = max(sd.res for sd in pts + pts_s)
    br2 = Branch(Pot(-10.0, 1.0), NBG=110)
    sd110 = br2.at_phih(1.2)
    sd80 = pts[SUPER_PHIH.index(1.2)]
    dev = max(abs(sd110.Tw - sd80.Tw), abs(sd110.rp - sd80.rp), abs(sd110.E - sd80.E) / abs(sd80.E),
              abs(np.max(np.abs(sd110.nodal['ph'][1])) - np.max(np.abs(sd80.nodal['ph'][1]))))
    report("B2 background precision: collocation residuals at every saddle of both branches, and agreement of N_bg = 80 "
           "with N_bg = 110 at phih = 1.2 (r+, T_wall, E_BY, max |phibar'|) [numerical, tol 1e-9]", res < 1e-9 and dev < 1e-9,
           f"max residual {res:.1e}; N_bg deviation {dev:.1e}")
    # B3 reduced action: trivial saddles reproduce the IR benchmark; hairy saddles are critical points
    ok, rows = True, []
    for m2, want in ((-10.0, [2, 1, 0]), (-5.0, [1, 0, 0])):
        pot = Pot(m2, 0.0)
        got = []
        for rp in (0.3, 0.6, 0.9):
            sd = Saddle(br.slv, br.slv.sads(rp, pot), rp, pot)
            got.append(reduced_info(sd)[0])
        ok &= got == want
        rows.append(f"m2={m2:g}: {got}")
    grads = [reduced_info(sd)[1] for sd in pts + pts_s]
    ok &= max(grads) < 1e-8
    report("B3 the reduced canonical action I(r+, phi(.)) = beta_w E_BY - A/4G on the Hamiltonian-constraint surface: on "
           "Schwarzschild-AdS saddles its Hessian is (specific heat) + (scalar Dirichlet operator), so its count is the IR "
           "note's benchmark thermo + #(L_j < -m2) at r+ = 0.3, 0.6, 0.9; every hairy saddle of both branches is a "
           "critical point of it [numerical, tol 1e-8 on the gradient]", ok,
           "; ".join(rows) + f"; max |grad I| on the hairy saddles {max(grads):.1e}")
    # B4 along the branch: Katz turning point and the specific heat
    tp = turning()
    CT = [((s2.E - s1.E) / (s2.Tw - s1.Tw), s1.red, s2.red) for s1, s2 in zip(pts, pts[1:])]
    okC = all((c_ < 0) == (r1 == 1) for (c_, r1, r2) in CT if r1 == r2)
    reds = [sd.red for sd in pts]
    CS = [(s2.E - s1.E) / (s2.Tw - s1.Tw) for s1, s2 in zip(pts_s, pts_s[1:])]
    sub_ok = all(sd.red == 1 for sd in pts_s) and all(x < 0 for x in CS)
    okT = abs(tp['phT'] - tp['phH']) < 1e-6 and reds == [0] * 7 + [1] * 5 and okC and sub_ok
    report("B4 along the supercritical branch the canonical count is 0 from the bifurcation to the minimum of the wall "
           "temperature and 1 beyond it; the lowest eigenvalue of the reduced Hessian vanishes exactly at that minimum "
           "(Poincare-Katz turning point), and between consecutive saddles with equal counts the count is [C_wall < 0], "
           "C_wall = dE_BY/dT_wall. Along the subcritical branch the count is 1 and C_wall < 0 throughout: these hairy "
           "saddles carry one genuine negative mode [numerical]", okT,
           f"T_wall minimum at phih = {tp['phT']:.9f} (r+ = {tp['sdT'].rp:.6f}, T_w = {tp['Tmin']:.10f}); reduced-Hessian "
           f"zero at phih = {tp['phH']:.9f}; counts {reds}; C_wall signs super "
           + "".join('-' if c_ < 0 else '+' for c_, _, _ in CT) + ", sub " + "".join('-' if c_ < 0 else '+' for c_ in CS))


# =============================================================================================== C: engine validation

NAMED = [("pure gravity + decoupled scalar", -0.5, 0.0, 1.0, 0.0),
         ("isotropic point, J = 1/2", -0.5, 0.5, 2.5, 0.5),
         ("Einstein block-diagonal, J = 1, c_E = 1", -0.5, 1.0, -3.0, 1.0),
         ("region II: NOTE (c)", 0.0, 1.0, 3.0, 0.0),
         ("region II: M1.10d lam = 1/2", 0.5, 6.0, 37.0, 0.0),
         ("Jordan block-diagonal, J = 1, c = 1 (C = -3)", -0.5, 0.0, 1.0, 1.0),
         ("Jordan block-diagonal, J = 1, c = 0.1 (C = -3.9)", -0.5, 0.0, 0.1, 1.0),
         ("NOTE (a) [outside]", -0.5, 2.0, 1.0, 0.0),
         ("NOTE (b) [outside]", 0.0, 0.0, -1.0, 0.5)]


def run_C():
    section("C", "Engine validation: constant-scalar limit, convergence, frame equivalence, the two zero modes")
    br, pts = branch_points('super')
    # C1 phibar = 0: the hairy engine reproduces the IR engine
    ok, rows = True, []
    try:
        ir = ir_module()
        for (lam, beta, c, J, m2) in [(-0.5, 0.0, 1.0, 0.0, 0.0), (-0.5, 0.7, 2.0, 1.0, 3.0), (0.0, 1.0, 3.0, 0.5, 1.0),
                                      (-0.3, -0.4, 1.5, -1.2, 0.0)]:
            for rp in (0.3, 0.9):
                pot = Pot(m2, 0.0)
                sd = Saddle(br.slv, br.slv.sads(rp, pot), rp, pot)
                rh = run_J(sd, lam, beta, c, J, N=36)
                ri = ir.run(rp, lam, beta, c, J, m2, N=36)
                d = spectrum_dev(rh, ri)
                ok &= d < 1e-8 and rh['n_lms'] == ri['n_lms']
                rows.append(f"{d:.0e}")
    except ImportError as exc:
        ok, rows = False, [str(exc)]
    report("C1 constant-scalar limit: on Schwarzschild-AdS saddles (phibar = 0) the new engine (general background, "
           "Einstein frame with (beta_E, C, K0)) reproduces the IR note's engine (Jordan frame) for 4 metrics, J != 0 "
           "included, at r+ = 0.3 and 0.9 (lowest 10 eigenvalues, relative) [numerical, tol 1e-8]", ok,
           "deviations " + ", ".join(rows))
    # C2 convergence on hairy saddles
    sd = pts[SUPER_PHIH.index(1.2)]
    ok, rows = True, []
    for (name, lam, beta, c, J) in [NAMED[1], NAMED[5], NAMED[6]]:
        specs = [np.array([m['mu'] for m in run_J(sd, lam, beta, c, J, N=N)['phys']]) for N in (36, 48, 60)]
        low = specs[0][np.argsort(specs[0].real)][:6]
        d = max(np.min(np.abs(s1 - w)) / max(1, abs(w)) for s1 in specs[1:] for w in low)
        ok &= d < 1e-7
        rows.append(f"{name[:24]}: {d:.0e}")
    br2 = Branch(Pot(-10.0, 1.0), NBG=110)
    sdb = br2.at_phih(1.2)
    for (name, lam, beta, c, J) in [NAMED[0], NAMED[6]]:
        d = spectrum_dev(run_J(sd, lam, beta, c, J, N=48), run_J(sdb, lam, beta, c, J, N=48))
        ok &= d < 1e-7
        rows.append(f"N_bg 80/110 {name[:20]}: {d:.0e}")
    report("C2 convergence on the hairy saddle phih = 1.2: the lowest 6 physical eigenvalues agree for N = 36, 48, 60, "
           "complex pairs included, and between background resolutions N_bg = 80 and 110 [numerical, tol 1e-7]", ok,
           "; ".join(rows))
    # C3 frame equivalence on hairy saddles
    ok, rows = True, []
    for sd in (pts[SUPER_PHIH.index(0.7)], pts[SUPER_PHIH.index(1.2)]):
        for (lam, beta, c, J) in [(-0.5, 0.0, 1.0, 1.0), (-0.5, 0.5, 2.5, 0.5), (0.0, 1.0, 3.0, 0.5),
                                  (-0.3, -0.4, 1.5, -1.2), (-0.5, 0.0, 0.1, 1.0)]:
            rj = run_jordan_frame(sd, lam, beta, c, J)
            re_ = run_J(sd, lam, beta, c, J)
            d = spectrum_dev(rj, re_)
            ok &= d < 1e-8 and rj['n_lms'] == re_['n_lms'] and rj['nW'] == re_['nW']
            rows.append(f"{d:.0e}")
    report("C3 frame equivalence on hairy saddles: the Jordan-frame computation (independent linearisation with F = F0 "
           "exp(-2 J phi/F0), Z = Z0 F/F0 and the conformally related background, chi = J phibar/F0) and the Einstein-frame "
           "computation with the pulled-back metric omega [G_lam + 2 beta_E p tr h + C p^2] give the same physical spectrum, "
           "count and n_W (5 metrics, J = 1/2, 1, -1.2, at phih = 0.7 and 1.2) [numerical, tol 1e-8]", ok,
           "deviations " + ", ".join(rows))
    # C4 the thermodynamic zero mode at the turning point
    sdT = turning()['sdH']
    ok, rows, signs = True, [], []
    extra = ("lam=-0.9 beta=2 c=-0.25 J=1/2 (strong mixing next to lam = -1)", -0.9, 2.0, -0.25, 0.5)
    for (name, lam, beta, c, J) in NAMED + [extra]:
        R = run_J(sdT, lam, beta, c, J, N=48, keep_vectors=True)
        z = min(R['phys'], key=lambda m: abs(m['mu']))
        N1 = 49
        pv, hv = np.max(np.abs(z['vec'][3 * N1:])), np.max(np.abs(z['vec'][:3 * N1]))
        ok &= abs(z['mu']) < 1e-7 and pv / hv > 0.05
        signs.append(z['ns'])
        rows.append(f"{name}: |mu| = {abs(z['mu']):.0e}, norm {'+' if z['ns'] > 0 else '-'}, n_W = {R['nW']}, lowest "
                    f"gauge eigenvalue {np.min(R['gev']):.3g}, |p|/|h| = {pv / hv:.2f}")
    after = run_J(branch_points('super')[1][SUPER_PHIH.index(1.2)], *extra[1:], N=48)
    ok &= all(x == 1 for x in signs[:-1]) and signs[-1] == -1 and after['nW'] > 0
    report("C4 at the turning point every metric, inside or outside the window, has an exact physical zero mode (zero modes "
           "do not depend on G). On the hairy saddle it is a mixed gravity-scalar mode (|p|/|h| = 0.2-0.4). Its norm is "
           "positive for every named metric, the counterexamples (a), (b) and the C < 0 metrics included. A metric with "
           "strong mixing next to lam = -1 has a negative-norm zero mode, i.e. reads the thermodynamic transition "
           "backwards: its gauge block is still positive there but nearly degenerate, and turns indefinite just past the "
           "turning point (n_W = %d at phih = 1.2) [numerical, tol 1e-7]" % after['nW'], ok)
    for x in rows:
        note(x)
    # C5 the hair zero mode at the bifurcation
    ok, rows = True, []
    for (lam, C) in [(-0.5, 1.0), (-0.75, 0.3), (-0.3, 5.0), (-0.5, -0.5), (-0.75, -3.0)]:
        R = run(br.trivial_b, lam, 0.0, C, N=44)
        z = min(R['phys'], key=lambda m: abs(m['mu']))
        ok &= abs(z['mu']) < 1e-8 and z['ns'] == int(np.sign(C))
        rows.append(f"lam={lam} C={C}: |mu| = {abs(z['mu']):.0e}, norm {z['ns']:+d}")
    report("C5 the hair zero mode at the bifurcation (Schwarzschild-AdS at r_b, Einstein block-diagonal metrics beta_E = 0): "
           "exact zero mode, pure Einstein-frame scalar, norm = C int u^2, so the rule reads the hair transition "
           "forwards for C > 0 and backwards for C < 0 [numerical, tol 1e-8]", ok, "; ".join(rows))


# =============================================================================================== D: grid

GRID_LAMS = [-1.2, -0.9, -0.75, -0.5, -0.3, -0.2, 0.0, 0.5]
GRID_BETAS = [0.0, 1 / 3, -1.0, 2.0, 3.5]
GRID_CS = [-3.0, -0.25, 0.5, 2.0, 9.0]
GRID_JS = [0.0, 0.5, -2.0]
GRID = {}


def grid_points():
    _, pts = branch_points('super')
    _, pts_s = branch_points('sub')
    return [pts[SUPER_PHIH.index(0.5)], pts[SUPER_PHIH.index(1.0)], pts[SUPER_PHIH.index(1.2)],
            pts[len(SUPER_PHIH) + SUPER_RP.index(0.3)], pts_s[SUB_PHIH.index(0.9)]]


def grid_records():
    if GRID:
        return GRID['recs']
    t0 = time.time()
    recs = []
    for ip, sd in enumerate(grid_points()):
        lv = scalar_levels(sd)
        dl = dressed_levels(sd)
        ph = sd.nodal['ph'][0]
        kap_r = 2 * sd.pot.V(ph) / ((n - 2) * F0V)
        m2_r = sd.pot.V2(ph)
        for lam, beta, c, J in itertools.product(GRID_LAMS, GRID_BETAS, GRID_CS, GRID_JS):
            K0, bE, C = jordan_to_E(lam, beta, c, J)
            R36 = run_J(sd, lam, beta, c, J, N=36)
            R48 = run_J(sd, lam, beta, c, J, N=48)
            W1, W2 = W1E(lam, bE, C), W2E(lam, bE, C, K0)
            win = in_window_E(lam, bE, C, K0)
            rec = dict(ip=ip, rp=sd.rp, phih=sd.phih, red=sd.red, lam=lam, beta=beta, c=c, J=J, K0=K0, bE=bE, C=C,
                       W1=W1, W2=W2, win=win, n36=R36['n_lms'], n48=R48['n_lms'], nW=R48['nW'], negn=R48['n_negnorm'],
                       cplx=R48['n_cplx'], delta=R48['delta'], HK=R48['nneg_HK'] - 48, HK10=R48['nneg_HK10'] - 48,
                       nN=R48['nneg_N'] - 48, HK36=R36['nneg_HK'] - 36, gmin=float(np.min(R48['gev'])))
            if win:
                rec['n_noom'] = run_J(sd, lam, beta, c, J, N=48, omega=False)['n_lms'] if J else rec['n48']
                rec['pl_bare'] = per_level_pred(lv, lam, bE, C, K0)
                rec['pl_dressed'] = per_level_pred(lv, lam, bE, C, K0, nus=dl)
                Kr = K_IR_const(lam, bE, C, K0, kap_r, m2_r)
                rec['KIR_max'] = float(np.max(Kr))
                rec['KIR_trivial'] = K_IR_const(lam, bE, C, K0, LAM, sd.pot.m2)
                Qr = Kr + np.maximum(0.0, -m2_r) * W2
                rec['Q_max'] = float(np.max(Qr))
            recs.append(rec)
        note(f"grid at {label(sd)} (canonical count {sd.red}): {time.time() - t0:.0f} s")
    GRID['recs'] = recs
    return recs


def run_D():
    section("D", "The (lam, beta, c, J) grid of NOTE.md M1.8 on five hairy saddles: counts versus the canonical count")
    recs = grid_records()
    npts = len(grid_points())
    note(f"grid: {len(GRID_LAMS)} lam x {len(GRID_BETAS)} beta x {len(GRID_CS)} c x {len(GRID_JS)} J = "
         f"{len(recs) // npts} metrics x {npts} saddles (supercritical phih = 0.5, 1.0, 1.2, r+ = 0.3; subcritical "
         f"phih = 0.9), F0 = 2, Z0 = 1, N = 36 and 48")
    bnd = lambda x: abs(x['W1']) < 1e-9 or (x['W1'] < 0 and abs(x['W2']) < 1e-9)
    out = [x for x in recs if x['lam'] > -1 and not x['win'] and not bnd(x)]
    low = [x for x in recs if x['lam'] < -1]
    win = [x for x in recs if x['win']]
    grow = [x for x in out if x['n48'] > x['n36'] and x['n48'] > x['red'] + 2]
    report("D1 strictly outside the per-wave window with lam > -1 (NOTE (a), (b) included) the count is unbounded at every "
           "hairy saddle: it exceeds the canonical count by more than 2 and grows from N = 36 to N = 48 [numerical, sampled]",
           len(grow) == len(out), f"{len(grow)}/{len(out)}")
    wrong = [x for x in low if x['n48'] != x['red']]
    report("D1b lam = -1.2: the gauge block has n_W ~ N negative directions at every saddle and the count disagrees with "
           "the canonical count at every point [numerical, sampled]",
           len(wrong) == len(low) and all(x['nW'] > 20 for x in low), f"disagree {len(wrong)}/{len(low)}")
    fin = [x for x in win if x['n36'] == x['n48']]
    late, rows = [x for x in win if x['n36'] != x['n48']], []
    sdl = {i: sd for i, sd in enumerate(grid_points())}
    for x in late:
        hi = [run_J(sdl[x['ip']], x['lam'], x['beta'], x['c'], x['J'], N=N)['n_lms'] for N in (60, 72, 90)]
        x['late'] = hi
        rows.append(f"lam={x['lam']} beta={x['beta']:.3g} c={x['c']} J={x['J']} (W2 = {x['W2']:.2f}, C = {x['C']:.1f}) at "
                    f"{label_rec(x)}: N = 36, 48, 60, 72, 90 -> {x['n36']}, {x['n48']}, {', '.join(map(str, hi))}")
    report("D2 inside the per-wave window the count is finite: identical at N = 36 and 48, except for one metric next to "
           "the W2 = 0 edge whose infrared instability reaches high levels; its count settles from N = 48 on (checked up to "
           "N = 90) [numerical, sampled]",
           len(fin) + len(late) == len(win) and all(x['n48'] == h for x in late for h in x['late']),
           f"{len(fin)}/{len(win)} at N = 36 vs 48; " + "; ".join(rows))
    # D3 index
    hi = [x for x in recs if x['lam'] >= -0.5]
    hk = [x for x in hi if x['HK'] == x['red'] and x['HK10'] == x['red'] and x['HK36'] == x['red']]
    lo = [x for x in recs if -1 < x['lam'] < -0.5]
    lo_ok = [x for x in lo if x['HK'] == x['red'] and x['HK10'] == x['red']]
    lo_bad = [x for x in lo if not (x['HK'] == x['red'] and x['HK10'] == x['red'])]
    one = [x for x in hk if x['nN'] == 0]
    dI = [x for x in one if x['HK'] - x['nN'] == x['red']]
    modes = [x for x in win if x['delta'] == x['red']]
    book = [x for x in win if (x['n48'] - x['red']) == x['nW'] + 2 * x['negn'] + x['cplx']
            and (x['n48'] - x['red']) % 2 == x['nW'] % 2]
    report("D3 index on hairy saddles. (i) for lam >= -1/2, n_-(Hess + w K) = N + (canonical count) at every point, whatever "
           "the metric, for w = 1 and w = 10 and N = 36, 48 (the continuum count is metric- and w-independent: Hess + w K = "
           "Hess|slice + w |P^dag P xi|^2, also when the gauge block is indefinite); for lam = -0.75, -0.9, where the gauge "
           "operator's principal coefficient 1 + lam is small, the discrete inertia is fragile at some points (one lower at "
           "w = 10, or a numerically null direction); (ii) hence Delta_I = n_-(Hess + w K) - n_-(N) equals the canonical "
           "count wherever G has one negative direction per point; (iii) inside the window the mode index #(+) - #(-) - n_W "
           "equals the canonical count everywhere, so excess = n_W + 2 #(negative-norm unstable) + #(unstable complex) and "
           "the excess has the parity of n_W [numerical, sampled]",
           len(hk) == len(hi) and len(dI) == len(one) and len(modes) == len(win) and len(book) == len(win),
           f"(i) lam >= -1/2: {len(hk)}/{len(hi)}; lam = -0.75, -0.9: {len(lo_ok)}/{len(lo)} (fragile: "
           f"{sum(1 for x in lo_bad if x['lam'] == -0.75)} at -0.75, {sum(1 for x in lo_bad if x['lam'] == -0.9)} at -0.9); "
           f"(ii) {len(dI)}/{len(one)}; (iii) mode index {len(modes)}/{len(win)}, bookkeeping {len(book)}/{len(win)}")
    # D4 inside the window
    dis = [x for x in win if x['n48'] != x['red']]
    agree_frac = 1 - len(dis) / len(win)
    nWp = [x for x in win if x['nW'] > 0]
    c_neg = [x for x in dis if x['nW'] == 0 and x['C'] < 0]
    b_dr = [x for x in dis if x['nW'] == 0 and x['C'] >= 0]
    per_pt = [sum(1 for x in win if x['ip'] == i and x['n48'] == x['red']) for i in range(npts)]
    tot_pt = [sum(1 for x in win if x['ip'] == i) for i in range(npts)]
    report("D4 inside the window the rule agrees with the canonical count at fewer points than on constant-scalar saddles "
           "(IR note: 632/676), and only by over-counting. Disagreements are of three kinds: an indefinite gauge block "
           "(n_W > 0, always a disagreement, odd excess when n_W is odd), C < 0 (the constant-scalar infrared failure), "
           "and C >= 0 with large trace-scalar mixing beta_E (new) [numerical, sampled]",
           len(dis) > 0 and all(x['n48'] > x['red'] for x in dis) and all(x['n48'] != x['red'] for x in nWp),
           f"agree {len(win) - len(dis)}/{len(win)} ({100 * agree_frac:.0f}%), per saddle {per_pt} of {tot_pt}; "
           f"disagreements: n_W > 0 {len([x for x in dis if x['nW'] > 0])}, C < 0 {len(c_neg)}, C >= 0 {len(b_dr)}")
    for x in sorted(nWp, key=lambda y: (y['ip'], y['lam'], y['beta'], y['c'])):
        note("n_W > 0 inside the window: %s lam=%g beta=%.3g c=%g J=%g (beta_E = %.2f, C = %.2f, (1+lam)C - beta_E^2 = "
             "%.2f): n_W = %d, rule %d, canonical %d" % (f"{x['rp']:.3f}", x['lam'], x['beta'], x['c'], x['J'], x['bE'],
                                                          x['C'], (1 + x['lam']) * x['C'] - x['bE'] ** 2, x['nW'],
                                                          x['n48'], x['red']))
    # D5 named metrics along both branches
    _, pts = branch_points('super')
    _, pts_s = branch_points('sub')
    allp = pts + pts_s
    note("named metrics along the branches (columns: supercritical phih = " + ", ".join(f"{x:g}" for x in SUPER_PHIH)
         + ", r+ = " + ", ".join(f"{x:g}" for x in SUPER_RP) + "; subcritical phih = " + ", ".join(f"{x:g}" for x in SUB_PHIH) + ")")
    note(f"{'canonical count':52s}: " + " ".join(f"{sd.red:2d}" for sd in allp))
    ok = True
    rows = {}
    for (name, lam, beta, c, J) in NAMED:
        cnt = [run_J(sd, lam, beta, c, J, N=40)['n_lms'] for sd in allp]
        rows[name] = cnt
        K0, bE, C = jordan_to_E(lam, beta, c, J)
        note(f"{name:52s}: " + " ".join(f"{x:2d}" for x in cnt) + f"   (beta_E = {bE:.2f}, C = {C:.2f}, K_IR at the "
             f"trivial saddle = {K_IR_const(lam, bE, C, K0, LAM, -10.0):.0f})")
    agree = lambda nm: rows[nm] == [sd.red for sd in allp]
    ok = all(agree(nm) for nm in [NAMED[i][0] for i in (0, 1, 2, 3, 4)]) and not agree(NAMED[5][0]) and not agree(NAMED[6][0]) \
        and all(x > sd.red + 20 for nm in (NAMED[7][0], NAMED[8][0]) for x, sd in zip(rows[nm], allp))
    report("D5 along both branches (12 supercritical saddles, 7 subcritical saddles with a genuine negative mode): the "
           "pure-gravity + decoupled-scalar metric, the isotropic point, the Einstein block-diagonal metric and the "
           "region-II metrics NOTE (c) and M1.10d agree with the canonical count everywhere; the C < 0 Jordan "
           "block-diagonal metrics (K_IR > 0) over-count; the counterexamples (a), (b) are unbounded everywhere "
           "[numerical]", ok)


# =============================================================================================== E: infrared criterion

def run_E():
    section("E", "The infrared criterion on hairy saddles: local analogues of K_IR, phase diagrams, safe families")
    recs = grid_records()
    win = [x for x in recs if x['win']]
    agree = lambda x: x['n48'] == x['red']
    # E1 pointwise analogue
    nec = [x for x in win if x['KIR_max'] > 0 and agree(x)]
    suf = [x for x in win if x['KIR_max'] <= 0 and not agree(x)]
    necQ = [x for x in win if x['Q_max'] > 0 and agree(x)]
    sufQ = [x for x in win if x['Q_max'] <= 0 and not agree(x)]
    ex1 = next(x for x in nec if x['lam'] == -0.5 and x['beta'] == 0 and x['c'] == 0.5 and x['J'] == 0)
    note("pointwise K_IR(r) = (n-2) F0 C kappa(r) + 4(1+n lam) K0 V''(phibar(r)), kappa(r) = 2 V(phibar)/((n-2)F0); "
         "Q(r) = K_IR(r) + max(0, -V''(phibar(r))) W2 (the per-level condition at the lowest stable level)")
    note(f"example: lam=-0.5 beta=0 c=0.5 J=0 (Einstein block-diagonal, C = 0.5): max_r K_IR(r) = {ex1['KIR_max']:.1f} > 0, "
         f"agrees at {label_rec(ex1)}")
    for x in suf[:4]:
        note(f"example: lam={x['lam']} beta={x['beta']:.3g} c={x['c']} J={x['J']} (beta_E = {x['bE']:.2f}, C = {x['C']:.2f}): "
             f"max_r K_IR(r) = {x['KIR_max']:.1f} <= 0, rule {x['n48']} vs canonical {x['red']} at {label_rec(x)}")
    _, ptsE = branch_points('super')
    sdd = ptsE[len(SUPER_PHIH) + SUPER_RP.index(0.3)]
    phd = sdd.nodal['ph'][0]
    kmax = float(np.max(K_IR_const(-0.3, 0.6, 1.0, 1.0, 2 * sdd.pot.V(phd) / ((n - 2) * F0V), sdd.pot.V2(phd))))
    cnt = run(sdd, -0.3, 0.6, 1.0, N=40)['n_lms']
    note(f"example (Einstein-frame metric): lam=-0.3 beta_E=0.6 C=1 at {label(sdd)}: max_r K_IR(r) = {kmax:.1f}, rule {cnt}, "
         f"canonical {sdd.red}")
    if kmax <= 0 and cnt != sdd.red:
        suf.append(dict(example=True))
    report("E1 no pointwise analogue: the frozen-coefficient K_IR(r) <= 0 for all r is neither necessary (in-window "
           "points with max_r K_IR(r) > 0 that agree: the tachyonic wall region makes it positive for every region-I "
           "metric with small C) nor sufficient (points with K_IR(r) < 0 everywhere that over-count); the same holds for "
           "its tachyon-corrected form Q(r) [numerical, sampled]",
           len(nec) > 0 and len(suf) > 0 and len(necQ) > 0 and len(sufQ) > 0,
           f"K_IR: not necessary at {len(nec)}, not sufficient at {len(suf)} of {len(win)} in-window points; Q: "
           f"{len(necQ)}, {len(sufQ)}")
    # E2 level-wise analogue
    pred = lambda x: x['red'] + x['pl_dressed'] + x['nW']
    verdict = sum(1 for x in win if agree(x) == (x['pl_dressed'] == 0 and x['nW'] == 0))
    under = [x for x in win if x['n48'] > pred(x)]
    over = [x for x in win if x['n48'] < pred(x)]
    exact_b = sum(1 for x in win if x['n48'] == x['red'] + x['pl_bare'] + x['nW'])
    exact_d = sum(1 for x in win if x['n48'] == pred(x))
    miss = [x for x in under if x['pl_dressed'] == 0 and x['nW'] == 0]
    report("E2 the level-wise analogue (the IR note's per-level pencil with the hairy saddle's scalar levels nu_j, bare or "
           "constraint-dressed, the level averages L_j, kappa_j, and n_W added) is a model, not a criterion: unlike on "
           "constant-scalar saddles (exact at 669/676 and never below the rule) it errs in both directions, and at some "
           "in-window points it predicts agreement where the rule has extra unstable pairs [numerical, sampled]",
           len(under) > 0 and len(over) > 0 and len(miss) > 0,
           f"verdict right at {verdict}/{len(win)}; exact count {exact_b} (bare levels), {exact_d} (dressed) of {len(win)}; "
           f"rule above the model at {len(under)} points ({len(miss)} of them predicted to agree), below at {len(over)}")
    # E3 phase diagrams in beta_E along the branch
    _, pts = branch_points('super')
    lines, ok = [], True
    for (lam, C) in [(-0.5, 1.0), (-0.3, 1.0), (-0.75, 1.0), (-0.5, 4.0)]:
        bw = math.sqrt((1 + lam) * C - (1 + 4 * lam))           # W2 = 0 for K0 = 1
        bEs = np.linspace(0, 0.98 * bw, 15)
        thr = []
        for sd in pts:
            ex = [run(sd, lam, b_, C, N=40)['n_lms'] - sd.red for b_ in bEs]
            first = next((b_ for b_, e in zip(bEs, ex) if e > 0), None)
            thr.append(first)
            ok &= all(e % 2 == 0 for e in ex)
        lv0 = scalar_levels(pts[0])
        pl = next((b_ for b_ in np.linspace(0, 0.98 * bw, 99) if per_level_pred(lv0, lam, b_, C, 1.0) > 0), None)
        gir = math.sqrt((1 + lam) * C)
        deep = [t for t in thr[-5:] if t is not None]
        fmt_t = lambda t: '-' if t is None else f'{t:.2f}'
        lines.append(f"lam={lam} C={C}: W2 = 0 at beta_E = {bw:.2f}, (1+lam)C = beta_E^2 at {gir:.2f}, per-level threshold "
                     f"near the bifurcation {fmt_t(pl)}; observed thresholds along the branch: "
                     + " ".join(fmt_t(t) for t in thr))
        seen = [t for t in thr if t is not None]
        ok &= all(a_ >= b_ - 1e-12 for a_, b_ in zip(seen, seen[1:]))          # the threshold only falls along the branch
        if C == 1.0:
            ok &= len(deep) == 5 and (pl is None or max(deep) < pl)
            ok &= (max(deep) < gir) if lam in (-0.5, -0.3) else (min(deep) > gir)
    report("E3 phase diagrams in the trace-scalar mixing beta_E (Einstein-frame metrics, constant C > 0, so K_IR < 0 on "
           "every constant-scalar saddle with m_E^2 >= 0; 12 supercritical saddles): the excess is even and appears above "
           "a threshold beta_E*(saddle) that only falls as the hair grows. For C = 1 the deep thresholds lie below the "
           "per-level threshold at the bifurcation, and the line (1+lam)C = beta_E^2 does not mark them either (below it "
           "for lam = -0.5, -0.3, above it for lam = -0.75) [numerical]", ok)
    for x in lines:
        note(x)
    # E3b region II
    ok, lines = True, []
    fails = {}
    for (lam, bE, lo, hi) in [(0.0, 1.0, 2.0, 4.0), (0.5, 3.0, 8.0, 12.0), (-0.2, 0.5, 0.5625, 5.0)]:
        Cs = np.linspace(lo + 0.01 * (hi - lo), hi - 0.02 * (hi - lo), 7)
        bad = []
        for C in Cs:
            for sd in pts:
                R = run(sd, lam, bE, C, N=40)
                if R['n_lms'] != sd.red:
                    bad.append((round(float(C), 2), round(sd.phih, 2), R['n_lms'] - sd.red))
        fails[(lam, bE)] = bad
        lines.append(f"lam={lam} beta_E={bE}: window {lo:g} < C < {hi:g}; C = " + ", ".join(f"{c_:.2f}" for c_ in Cs)
                     + f"; disagreements (C, phih, excess): {bad if bad else 'none'}")
    ok = not fails[(0.0, 1.0)] and not fails[(0.5, 3.0)] and fails[(-0.2, 0.5)] and \
        all(f[0] == min(f2[0] for f2 in fails[(-0.2, 0.5)]) for f in fails[(-0.2, 0.5)])
    report("E3b region II (lam > -1/n, where the window needs strong mixing): NOTE (c)'s line lam = 0, beta_E = 1 and the "
           "line lam = 1/2, beta_E = 3 agree across their whole windows at all 12 saddles; at lam = -0.2, beta_E = 1/2 only "
           "the metric next to the W2 = 0 edge fails, deep in the branch [numerical]", ok)
    for x in lines:
        note(x)
    # E4 safe families
    _, pts_s = branch_points('sub')
    allp = pts + pts_s
    fams = []
    for lam in (-0.95, -0.75, -0.5, -0.3, -0.26):
        for C in (0.02, 0.3, 1.0, 5.0):
            fams.append((lam, 0.0, C, 1.0, 0.0))
    for J in (0.5, 1.0, -2.0):
        K0 = 1 + 3 * J ** 2
        fams.append((-0.5, 0.0, 2 * K0, K0, J))                  # isotropic point, with its omega
        fams.append((-0.5, 0.0, 0.3, K0, J))                     # Einstein block-diagonal, C = 0.3, with omega
    fams += [(0.0, 1.0, 3.0, 1.0, 0.0), (0.5, 6.0, 37.0, 1.0, 0.0)]
    bad = []
    for (lam, bE, C, K0, J) in fams:
        for sd in allp:
            R = run(sd, lam, bE, C, K0=K0, J=J, N=40)
            if R['n_lms'] != sd.red or R['nW'] > 0:
                bad.append((lam, bE, C, J, label(sd), R['n_lms'], sd.red))
    corner = []
    sdd = pts_s[-1]
    for lam in (-0.95, -0.75, -0.5, -0.3, -0.26):
        for C in (0.005, 0.02, 0.05):
            R40, R56 = run(sdd, lam, 0.0, C, N=40), run(sdd, lam, 0.0, C, N=56)
            low = min(R56['phys'], key=lambda m: m['mu'].real if m['ns'] == 0 else np.inf) if any(m['ns'] == 0 for m in R56['phys']) else None
            corner.append((lam, C, R40['n_lms'], R56['n_lms'], low['mu'] if low is not None else None))
    fail_c = [(lam, C) for (lam, C, a_, b_, _) in corner if b_ != sdd.red]
    ok = len(bad) == 1 and bad[0][:4] == (-0.3, 0.0, 0.02, 0.0) and all(a_ == b_ for (_, _, a_, b_, _) in corner) \
        and set(fail_c) == {(-0.3, 0.005), (-0.3, 0.02), (-0.26, 0.005)}
    report("E4 safe families: Einstein block-diagonal metrics with C > 0 (beta_E = 0; lam = -0.95 ... -0.26, C = 0.02 ... "
           "5, with or without the J-weight omega), the isotropic points (J = 1/2, 1, -2) and the region-II metrics NOTE (c) "
           "and M1.10d agree with the canonical count at all 19 saddles of both branches, with a positive gauge block, with "
           "one exception: lam = -0.3, C = 0.02 at the deepest subcritical saddle. That is a corner where both the "
           "conformal-mode norm |1+n lam| and the scalar norm C are small; there a complex pair crosses Re mu = 0 "
           "(converged in N). So no family is safe unconditionally [numerical]", ok,
           f"{len(fams)} metrics x {len(allp)} saddles; failures {bad}")
    for (lam, C, a_, b_, mu) in corner:
        note(f"corner scan at {label(sdd)} (canonical 1): lam={lam} C={C}: count {a_} (N = 40), {b_} (N = 56)"
             + (f", lowest complex pair {mu.real:.3f} +- {abs(mu.imag):.2f} i" if mu is not None else ""))
    # E5 the gauge block
    nWp = [x for x in win if x['nW'] > 0]
    by_pt = [sum(1 for x in recs if x['ip'] == i and x['nW'] > 0 and x['lam'] > -1) for i in range(len(grid_points()))]
    odd = all((x['n48'] - x['red']) % 2 == x['nW'] % 2 and x['n48'] - x['red'] >= x['nW'] for x in nWp)
    big_beta = all(abs(x['beta']) >= 2 for x in nWp)
    report("E5 the matter-dependent gauge block becomes indefinite on hairy saddles: inside the window it happens only "
           "for large Jordan mixing (|beta| >= 2, here with lam = -0.9, -0.75), more often deeper in the branch; every such "
           "point disagrees, with excess >= n_W of the parity of n_W [numerical, sampled]", len(nWp) > 0 and odd and big_beta,
           f"in-window points with n_W > 0: {len(nWp)}; lam > -1 points with n_W > 0 per saddle: {by_pt}")
    # E6 J enters through omega
    jn = [x for x in win if x['J'] != 0]
    chg = [x for x in jn if x['n_noom'] != x['n48']]
    report("E6 on hairy saddles J enters through more than (beta_E, C, K0): replacing the weight omega = (F0/F(phibar))^2 "
           "by 1 changes the count of some in-window J != 0 metrics, so the Jordan-frame metric and the Einstein-frame "
           "metric with the same constant-scalar data are different rules there [numerical, sampled]", len(chg) > 0,
           f"{len(chg)}/{len(jn)} in-window J != 0 points change")
    # E7 second potential
    br2, pts2 = branch_points('second')
    reds = [sd.red for sd in pts2]
    ok, rows = True, []
    for (lam, bE, C, K0, J) in [(-0.5, 0.0, 1.0, 1.0, 0.0), (-0.3, 0.0, 0.3, 1.0, 0.0), (-0.5, 0.0, 8.0, 4.0, 1.0),
                                (0.0, 1.0, 3.0, 1.0, 0.0)]:
        cnt = [run(sd, lam, bE, C, K0=K0, J=J, N=40)['n_lms'] for sd in pts2]
        ok &= cnt == reds
        rows.append(f"safe {lam},{bE},{C},J={J}: {cnt}")
    ex = [run(sd, -0.5, 0.9, 1.0, N=40)['n_lms'] - sd.red for sd in pts2]
    ok &= max(ex) > 0 and ex[0] <= ex[-1]
    ou = [run(sd, -0.5, 2.0, 1.0, N=48)['n_lms'] - sd.red for sd in pts2]
    ok &= min(ou) > 20
    report("E7 a second potential (m2 = -15, g4 = 2; bifurcation at larger r+, stronger hair): the safe families agree "
           "with the canonical count at every saddle, a beta_E-mixed metric with K_IR < 0 at the trivial saddle over-counts "
           "deep in the branch, and NOTE (a) is unbounded [numerical]", ok,
           f"r_b = {br2.rb:.6f}, canonical counts {reds}; " + "; ".join(rows) + f"; lam=-0.5 beta_E=0.9 C=1 excess {ex}; "
           f"NOTE (a) excess {ou}")


def label_rec(x):
    return f"r+={x['rp']:.3f}/phih={x['phih']:.2f}"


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
