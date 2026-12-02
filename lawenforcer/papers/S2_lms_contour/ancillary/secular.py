"""The secular equation of the LMS cavity problem (static spherical sector, n = 4), 11 Nov 2026.

Claim to test.  Every physical eigenmode is  h = h_c[phi] + h_TT  with
    h_c[phi] = [(1+lam) L - kappa] phi g + (1+n lam) Hess(phi),      -Lap(phi) = L phi  (regular at the bolt),
    h_TT     = regular TT solution of (Delta_L - 2 kappa) h = mu h,
    L = L(mu) = [kappa + mu sigma]/(1+lam),   sigma = -(1+n lam)/(n-2),
and the wall conditions a = c = 0 give ONE scalar equation

    mu (1 - Theta(mu)) = (n-2) Phi(L(mu)) [ f'(R)/2 - Theta(mu) f(R)/R ],

with Theta(mu) = a_TT(R)/c_TT(R)  (independent of lam) and Phi(L) = phi'(R)/phi(R).

Sections:  D  derive the TT system symbolically;  V  compare the roots with the engine's eigenvalues;
           C  the curves Theta(mu) and T_lam(mu) on the negative axis.
"""
import os
import sys

import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
n = 4

# ------------------------------------------------------------------------------------------------ D: TT system
r, th, tau, ph = sp.symbols('r theta tau phi_')
X = [tau, r, th, ph]
s_, m_, mu_ = sp.symbols('s m mu')
F = 1 + s_ * r ** 2 - m_ / r
gdn = sp.diag(F, 1 / F, r ** 2, r ** 2 * sp.sin(th) ** 2)
gup = gdn.inv()


def christoffel():
    G = [[[0] * 4 for _ in range(4)] for _ in range(4)]
    for a in range(4):
        for b in range(4):
            for c in range(4):
                G[a][b][c] = sp.simplify(sum(gup[a, d] * (sp.diff(gdn[d, b], X[c]) + sp.diff(gdn[d, c], X[b])
                                                          - sp.diff(gdn[b, c], X[d])) for d in range(4)) / 2)
    return G


Gam = christoffel()


def riemann():
    R = [[[[0] * 4 for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for a in range(4):
        for b in range(4):
            for c in range(4):
                for d in range(4):
                    R[a][b][c][d] = sp.simplify(
                        sp.diff(Gam[a][b][d], X[c]) - sp.diff(Gam[a][b][c], X[d])
                        + sum(Gam[a][c][e] * Gam[e][b][d] - Gam[a][d][e] * Gam[e][b][c] for e in range(4)))
    return R


Riem = riemann()                      # R^a_{bcd}
A_, B_, C_ = [sp.Function(k)(r) for k in 'abc']
H = sp.diag(A_, B_, C_, C_)           # mixed components h^a_b


def cov1(T):                          # nabla_c T^a_b  ->  D[c][a][b]
    return [[[sp.diff(T[a, b], X[c]) + sum(Gam[a][c][e] * T[e, b] - Gam[e][c][b] * T[a, e] for e in range(4))
              for b in range(4)] for a in range(4)] for c in range(4)]


def cov2(D):                          # nabla_d nabla_c T^a_b
    return [[[[sp.diff(D[c][a][b], X[d])
               + sum(Gam[a][d][e] * D[c][e][b] - Gam[e][d][b] * D[c][a][e] - Gam[e][d][c] * D[e][a][b] for e in range(4))
               for b in range(4)] for a in range(4)] for c in range(4)] for d in range(4)]


D1 = cov1(H)
D2 = cov2(D1)
lap = sp.Matrix(4, 4, lambda a, b: sum(gup[c, d] * D2[d][c][a][b] for c in range(4) for d in range(4)))
# (Riem h)^a_b = R^a_{c b e} g^{e d} h^c_d
rh_ = sp.Matrix(4, 4, lambda a, b: sum(Riem[a][c][b][e] * gup[e, d] * H[c, d]
                                       for c in range(4) for d in range(4) for e in range(4)))
Lich = (-lap - 2 * rh_).applyfunc(sp.simplify)       # Delta_L - 2 kappa on an Einstein background
div_r = sp.simplify(sum(D1[c][c][1] for c in range(4)))    # nabla_c h^c_r
EQ_c = sp.simplify(Lich[2, 2] - mu_ * C_)             # theta-theta equation
EQ_b = sp.simplify(Lich[1, 1] - mu_ * B_)

# first-order system for TT: a = -b - 2c;  b' from div = 0;  c'' from the theta-theta equation
subsA = {A_: -B_ - 2 * C_}
bp = sp.solve(div_r.subs(subsA).doit(), sp.diff(B_, r))[0]
cpp = sp.solve(EQ_c.subs(subsA).doit(), sp.diff(C_, r, 2))[0]
cpp = sp.simplify(cpp.subs(sp.diff(B_, r), bp))
bs, cs, c1s = sp.symbols('b_ c_ c1_')
rep = {sp.diff(C_, r): c1s, B_: bs, C_: cs}
bp_f = sp.lambdify((r, bs, cs, s_, m_), bp.subs(rep), 'numpy')
cpp_f = sp.lambdify((r, bs, cs, c1s, s_, m_, mu_), cpp.subs(rep), 'numpy')
# regular start at the bolt: a = b  =>  c = -b ;  c'(r_h) from the theta-theta equation at f = 0
eps = sp.Symbol('epsilon')
rh_s = sp.Symbol('r_h', positive=True)
num = sp.together(cpp.subs(rep))
numer, denom = sp.fraction(num)
# cpp = numer/denom with denom ~ F: regularity <=> numer = 0 at r = r_h
c1_reg = sp.solve(sp.simplify(numer.subs({bs: 1, cs: -1}).subs(m_, rh_s * (1 + s_ * rh_s ** 2)).subs(r, rh_s)), c1s)
c1_reg_f = sp.lambdify((rh_s, s_, mu_), c1_reg[0], 'numpy')


def f_num(s, rh):
    m = rh * (1 + s * rh ** 2)
    return (lambda x: 1 + s * x ** 2 - m / x), (lambda x: 2 * s * x + m / x ** 2), m


def theta_TT(mu, s, rh, R, e0=1e-5):
    """Theta = a/c at the wall for the regular TT solution; also returns (a, b, c) there."""
    f, f1, m = f_num(s, rh)
    cplx = np.iscomplexobj(mu) or isinstance(mu, complex)
    c1 = c1_reg_f(rh, s, mu)
    r0 = rh * (1 + e0)
    y0 = np.array([1.0, -1.0 + c1 * (r0 - rh), c1], dtype=complex if cplx else float)
    # first-order correction for b: use b' from the divergence equation with the regular data is singular at r_h;
    # start slightly off and let the regular branch dominate (the singular branch has b + c ~ 1/(r - r_h); it decays outward)
    def rhs(x, y):
        return [bp_f(x, y[0], y[1], s, m), y[2], cpp_f(x, y[0], y[1], y[2], s, m, mu)]
    sol = solve_ivp(rhs, (r0, R), y0, rtol=1e-10, atol=1e-12, method='DOP853')
    b, c = sol.y[0, -1], sol.y[1, -1]
    a = -b - 2 * c
    return a / c, (a, b, c)


def phi_log(L, s, rh, R, e0=1e-5):
    """Phi = phi'(R)/phi(R) for the regular solution of -Lap phi = L phi (static, spherical)."""
    f, f1, m = f_num(s, rh)
    cplx = np.iscomplexobj(L) or isinstance(L, complex)
    # (r^2 f phi')' + L r^2 phi = 0 ; regular: phi'(r_h) = -L/f'(r_h)
    p1 = -L / f1(rh)
    r0 = rh * (1 + e0)
    y0 = np.array([1.0 + p1 * (r0 - rh), p1], dtype=complex if cplx else float)
    def rhs(x, y):
        return [y[1], -(2 * x * f(x) + x ** 2 * f1(x)) / (x ** 2 * f(x)) * y[1] - L / f(x) * y[0]]
    sol = solve_ivp(rhs, (r0, R), y0, rtol=1e-10, atol=1e-12, method='DOP853')
    return sol.y[1, -1] / sol.y[0, -1]


def secular(mu, alpha, s, rh, R):
    lam = alpha / 2
    kappa = -3.0 * s
    sigma = -(1 + n * lam) / (n - 2)
    L = (kappa + mu * sigma) / (1 + lam)
    f, f1, m = f_num(s, rh)
    Th, _ = theta_TT(mu, s, rh, R)
    Ph = phi_log(L, s, rh, R)
    return mu * (1 - Th) - (n - 2) * Ph * (f1(R) / 2 - Th * f(R) / R)


def T_band(mu, alpha, s, rh, R):
    """T_lam(mu) = (g f'/2 - mu)/(g f/R - mu), g = (n-2) Phi(L(mu)): the value Theta must take at a root."""
    lam = alpha / 2
    kappa = -3.0 * s
    sigma = -(1 + n * lam) / (n - 2)
    f, f1, m = f_num(s, rh)
    g = (n - 2) * phi_log((kappa + mu * sigma) / (1 + lam), s, rh, R)
    return (g * f1(R) / 2 - mu) / (g * f(R) / R - mu)


def run_V():
    sys.path.insert(0, HERE)
    import probe_spectrum as ps
    print('== V: residual of the secular equation at the engine eigenvalues (relative to the size of its two sides)')
    worst = 0.0
    for (name, s, rh, R) in [('flat', 0, 1.0, 1.2), ('flat', 0, 1.0, 2.0), ('AdS', 1, 1.0, 1.5), ('AdS', 1, 0.3, 1.0)]:
        for al in (-0.7, -1.0, -1.3, -1.6):
            res = [m for m in ps.case(n, s, rh, R, al, N=44) if abs(m['mu']) < 60]
            for m in res[:6]:
                w = m['mu']
                w = w.real if abs(w.imag) < 1e-9 else complex(w)
                lam = al / 2
                f, f1, mm = f_num(s, rh)
                Th, _ = theta_TT(w, s, rh, R)
                Ph = phi_log((-3.0 * s + w * (-(1 + n * lam) / (n - 2))) / (1 + lam), s, rh, R)
                lhs = w * (1 - Th)
                rhs = (n - 2) * Ph * (f1(R) / 2 - Th * f(R) / R)
                rel = abs(lhs - rhs) / max(abs(lhs), abs(rhs), 1e-12)
                worst = max(worst, rel)
                print('%-4s R=%.1f a=%+.1f  mu=%-28s Theta=%-26s rel.resid %.1e' % (
                    name, R, al, np.round(w, 5), np.round(Th, 5), rel))
    print('worst relative residual: %.2e' % worst)


def run_C():
    print('== C: Theta(mu) on the negative axis against the band between 1 and tau_inf = R f\'/(2 f)')
    for (name, s, rh, R) in [('flat', 0, 1.0, 1.2), ('flat', 0, 1.0, 1.45), ('flat', 0, 1.0, 1.55), ('flat', 0, 1.0, 2.0),
                             ('flat', 0, 1.0, 3.0), ('AdS', 1, 1.0, 1.5), ('AdS', 1, 1.0, 4.0), ('AdS', 1, 0.3, 1.0),
                             ('AdS', 1, 0.3, 3.0), ('AdS', 1, 0.5, 0.8), ('AdS', 1, 0.5, 2.0)]:
        f, f1, m = f_num(s, rh)
        tinf = R * f1(R) / (2 * f(R))
        mus = -np.concatenate([np.logspace(-3, 3, 25)])[::-1]
        Th = np.array([theta_TT(x, s, rh, R)[0] for x in mus])
        print('%-4s rh=%.1f R=%.2f  tau_inf=%.4f  Theta(0-)=%.4f  Theta(-1e3)=%.4f  min %.4f max %.4f  monotone %s' % (
            name, rh, R, tinf, Th[-1], Th[0], Th.min(), Th.max(),
            'incr' if np.all(np.diff(Th) > 0) else ('decr' if np.all(np.diff(Th) < 0) else 'NO')))
        for al in (-0.6, -1.0, -1.9):
            Tb = np.array([T_band(x, al, s, rh, R) for x in mus])
            d = Th - Tb
            nroots = int(np.sum(np.diff(np.sign(d)) != 0))
            print('      a=%+.1f  T_lam: at -1e3 %.4f, at 0- %.4f, monotone %s ; sign changes of Theta - T_lam on mu<0: %d' % (
                al, Tb[0], Tb[-1], 'incr' if np.all(np.diff(Tb) > 0) else ('decr' if np.all(np.diff(Tb) < 0) else 'NO'), nroots))


if __name__ == '__main__':
    which = sys.argv[1:] or ['V', 'C']
    if 'V' in which:
        run_V()
    if 'C' in which:
        run_C()
