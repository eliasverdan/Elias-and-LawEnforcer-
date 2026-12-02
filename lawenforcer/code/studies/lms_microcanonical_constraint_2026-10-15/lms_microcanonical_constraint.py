"""Is the 15 Oct microcanonical "constraint mode" physical, or an artefact of the sharp point condition? (15 Oct 2026)

Follow-up to ../lms_microcanonical_caps_2026-10-15 (NOTE.md Secs. 1.1, 1.4, 3.3). That script, and through it the radial
engine of ../lms_positive_lambda_2026-10-15, are imported unchanged.
Run
    python lms_microcanonical_constraint.py               (all sections)
    python lms_microcanonical_constraint.py X T W S A G   (selected sections)
Sections: X exact action with the conical (beta) direction kept; T the T-explicit construction (period integrated first);
W the wall-type mode; S smeared area constraint; A anatomy and closed forms; G the comparison grid (task 3).
Every check prints PASS or FAIL and a tag: [symbolic], [numerical].

Conventions as on 15 Oct: 32 pi G = 1; Omega_{n-2} and the tau-period divided out; alpha = 2 lam; physical modes are the
beta-independent eigenvalues of (Hess + beta K, N); LMS count = number with Re mu < 0; index
Delta_I = #(mu<0, N>0) - #(mu<0, N<0) - n_-(W). Static spherical sector h = a f dtau^2 + b dr^2/f + c r^2 dOmega^2; r_t is
the Euclidean horizon tip (bolt), R the wall, s_n = +1 for a black hole (wall above), -1 for a cap.

Spaces (all with c(R) = 0 and the LMS condition P^dag h = 0 at the wall):
  U     no tip condition (conical perturbations a(r_t) != b(r_t) allowed), wall period a(R) free
  V     U + a(r_t) = b(r_t) (smooth): the 15 Oct space; V0 = V + a(R) = 0 (smooth, period fixed): the canonical space
  ensembles  'can' = V0,  'V' = V,  'mic' = V + area fixed (the 15 Oct point constraint),  'canA' = V0 + area fixed
Exact structure (X1-X2): with kappa_c = (2, 0, 0), the cone "beta at fixed smooth metric" (Marolf-Santos' Psi_beta), and
u = t kappa_c + v (v smooth),
    Q_U(u, u) = 2 t l_A(v) + Q_V(v, v),   l_A(v) = |f'(r_t)| (n-2) r_t^(n-2) c(r_t) = delta A / (4 G beta),   Q_U(kappa_c, .) = l_A.
So J = beta (H - E) - A/4G is linear in T (beta = beta_0 + i T) and the T-integral on its imaginary contour is delta(l_A):
exactly the point condition c(r_t) = 0. With T kept at fixed smooth g~ in V0 (the T-explicit construction) the remaining
Gaussian problem is 'canA'; with the smooth representative of g~ (Marolf-Santos' Psi~, period carried by g~) it is 'mic'.
"""
import json
import os
import sys
import time
import warnings

import mpmath as mp
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, os.pardir, 'lms_microcanonical_caps_2026-10-15'))
import lms_microcanonical_caps as MC     # noqa: E402  (15 Oct microcanonical script, imported unchanged)
E = MC.E                                  # the 15 Oct radial engine (imported unchanged by MC)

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


r = E.r
ALPHAS5 = (-0.6, -0.9, -1.0, -1.1, -1.3)

# =============================================================================================== engine extension
# a case is (n, geom, r_t, wall, s, ell): geom 'b' black hole [r_t, R], 'c' cap [R, r_t]; f = 1 + s r^2/ell^2 - m/r^(n-3)

FLAT3, FLAT6, ADS4 = (4, 'b', 1.0, 3.0, 0, 1.0), (4, 'b', 1.0, 6.0, 0, 1.0), (4, 'b', 1.0, 4.0, 1, 1.0)


def cap(R, n=4):
    return (n, 'c', 1.0, R, -1, 1.0)


def label(case):
    n, geom, rt, w, s, ell = case
    kind = {0: 'flat', 1: 'AdS', -1: 'dS'}[s]
    return (f"cap R={w}" if geom == 'c' else f"BH {kind} y0={w}") + (f" n={n}" if n != 4 else "") + \
        (f" r_t={rt}" if rt != 1.0 else "") + (f" ell={ell}" if ell != 1.0 else "")


def setup(case, N):
    n, geom, rt, w, s, ell = case
    if n not in MC._SEC:
        MC._SEC[n] = E.sector(n, 'sph')
    mu = rt ** (n - 3) * (1 + s * rt ** 2 / ell ** 2)
    fnum, Lam = E.background(n, s, mu, ell)
    if geom == 'c':
        dom = E.Domain(w, rt, N, kind='log', nq=3 * N + 40)
        return MC._SEC[n], fnum, Lam, dom, 1, 0
    dom = E.Domain(rt, w, N, kind='r', nq=3 * N + 40)
    return MC._SEC[n], fnum, Lam, dom, 0, 1


def chebx(dom, rq):
    u = rq if dom.kind == 'r' else np.log(rq)
    return 2 * (u - dom.u1) / (dom.u2 - dom.u1) - 1


def area_row(dom, n, hor, eps=0.0, profile='hat'):
    """Row on the c block: c(r_t) for eps = 0, else the weighted average of the area variation r^(n-2) c over a
    neighbourhood of the tip of coordinate size eps (the 2D area element of the cigar is d tau dr, so 'hat' is a disk
    average, 'gauss' ~ exp(-rho^2/rho_eps^2), 'annulus' the ring eps < r - r_t < 2 eps that excludes the tip)."""
    if eps == 0:
        return dom.endpoint(0, hor)[0]
    rt = dom.r1 if hor == 0 else dom.r2
    sgn = 1.0 if hor == 0 else -1.0
    if profile == 'gauss':
        xs, ws = np.polynomial.legendre.leggauss(120)
        L = min(40 * eps, 0.9 * (dom.r2 - dom.r1))
        t, wt = (xs + 1) / 2 * L, ws / 2 * L
        wf = np.exp(-t / eps)
    else:
        xs, ws = np.polynomial.legendre.leggauss(60)
        t0 = eps if profile == 'annulus' else 0.0
        t, wt = t0 + (xs + 1) / 2 * eps, ws / 2 * eps
        wf = np.ones_like(t)
    rq = rt + sgn * t
    assert np.all((rq >= dom.r1) & (rq <= dom.r2))
    w = wt * wf * rq ** (n - 2)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        row = (w @ E.bary_matrix(dom.x, chebx(dom, rq))) / w.sum()
    assert np.all(np.isfinite(row))
    return row


def lA_row(dom, n, hor, fnum):
    rt = dom.r1 if hor == 0 else dom.r2
    N1 = dom.N + 1
    v = np.zeros(3 * N1)
    v[2 * N1:] = abs(fnum[1](rt)) * (n - 2) * rt ** (n - 2) * dom.endpoint(0, hor)[0]
    return v


def build_ens(case, alpha, ens, N, eps=0.0, profile='hat', k=None, wall_term='W'):
    """ens in can, canA, V, mic. canA/mic add the area constraint: point (eps = 0) or smeared (eps > 0) row, or, with k,
    Marolf-Santos' regulated T-integral: the penalty k l_A (x) l_A (k = G/sigma^2) instead of the row."""
    sec, fnum, Lam, dom, hor, we = setup(case, N)
    M = MC.build(sec, dom, alpha, Lam, fnum, 'can' if ens in ('can', 'canA') else 'V', hor, we, wall_term)
    if ens in ('canA', 'mic'):
        if k is None:
            row = np.zeros(3 * (N + 1))
            row[2 * (N + 1):] = area_row(dom, case[0], hor, eps, profile)
            M['C'] = np.vstack([M['C'], row])
        else:
            l = lA_row(dom, case[0], hor, fnum)
            M['hess'] = M['hess'] + k * np.outer(l, l)
    return M, dom, fnum, hor


def spec(case, alpha, ens, N, keep_vectors=False, **kw):
    M, dom, fnum, hor = build_ens(case, alpha, ens, N, **kw)
    return MC.analyze_mc(M, keep_vectors=keep_vectors), dom, fnum, hor


def joint_spec(case, alpha, N, nu):
    """The beta direction kept in the pencil with an explicit norm nu: variables (eta, v), v in V0, Q = [[0, l_A],[l_A,
    Hess]], N = diag(nu, N), gauge term on v only (eta is gauge invariant)."""
    M, dom, fnum, hor = build_ens(case, alpha, 'can', N)
    l = lA_row(dom, case[0], hor, fnum)
    d = M['hess'].shape[0]

    def aug(A, corner, row=None):
        B = np.zeros((d + 1, d + 1))
        B[1:, 1:], B[0, 0] = A, corner
        if row is not None:
            B[0, 1:], B[1:, 0] = row, row
        return B
    M2 = dict(M, hess=aug(M['hess'], 0.0, l), norm=aug(M['norm'], nu), gauge=aug(M['gauge'], 0.0))
    M2['C'] = np.hstack([np.zeros((M['C'].shape[0], 1)), M['C']])
    return MC.analyze_mc(M2)


def geo(case):
    n, geom, rt, w, s, ell = case
    mu = rt ** (n - 3) * (1 + s * rt ** 2 / ell ** 2)
    fnum, Lam = E.background(n, s, mu, ell)
    return n, rt, fnum[1](rt), w, fnum[0](w), (1 if geom == 'b' else -1)


def mu_tip(case, alpha):
    """-(n-2) f'(r_t)/(r_t (1 + 2 lam)): the Rayleigh quotient of the cigar's 2D conformal mode at the bolt (X3)."""
    n, rt, fpt, R, fR, sn = geo(case)
    if abs(1 + alpha) < 1e-12:
        return float('inf')                          # DeWitt-null at alpha = -1: no finite tip eigenvalue
    return -(n - 2) * fpt / (rt * (1 + alpha))


def mu_wall(case, alpha):
    """-(n-2)^2 f(R)/(R^2 (1 + 2 lam)^2) = -k_wall^2/(1 + 2 lam)^2, k_wall the mean curvature of the wall sphere."""
    n, rt, fpt, R, fR, sn = geo(case)
    return -(n - 2) ** 2 * fR / (R ** 2 * (1 + alpha) ** 2)


def tip_mode(res, case, alpha, rel=0.3):
    mf = mu_tip(case, alpha)
    if mf >= 0:
        return None
    sg = 1 if alpha > -1 else -1
    c = [m for m in res['phys'] if m['ns'] == sg and m['mu'].real < 0 and abs(m['mu'].real / mf - 1) < rel]
    return min(c, key=lambda m: abs(m['mu'].real / mf - 1)) if c else None


def neg_str(res, case, alpha):
    t = tip_mode(res, case, alpha)
    out = []
    for m in [m for m in res['phys'] if m['mu'].real < 0]:
        tag = 'T' if m is t else ('s' if abs(m['mu']) < 0.05 else '')
        out.append(('(%.4g%+.3gi)' % (m['mu'].real, m['mu'].imag)) if m['ns'] == 0 else
                   ('%.4g%s%s' % (m['mu'].real, '+' if m['ns'] > 0 else '-', tag)))
    return '[' + ' '.join(out) + ']'


def counts(res, skip_small=False, small=0.05):
    neg = [m for m in res['phys'] if m['mu'].real < 0 and not (skip_small and abs(m['mu']) < small)]
    delta = sum(1 for m in neg if m['ns'] > 0) - sum(1 for m in neg if m['ns'] < 0) - res['nW']
    return len(neg), delta


def nodes_r(dom):
    if dom.kind == 'r':
        return dom.r1 + (dom.r2 - dom.r1) * (dom.x + 1) / 2
    return np.exp(dom.u1 + (dom.u2 - dom.u1) * (dom.x + 1) / 2)


def Nfor(case):
    return 200 if (case[1] == 'c' and case[3] < 0.07) else 140


# =============================================================================================== X: exact structure

eps_s = sp.Symbol('eps')


def J_derivs(n, fexpr, Lam, r1, r2, wall_end, a, b, c):
    """J(eps) = I_reg + I_tip - E beta along g + eps (a f, b/f, c r^2) with a conical tip allowed (engine units):
    I_reg the EH + GHY action of the smooth part (as in the 15 Oct D1 check), I_tip = -(2 pi - Theta) A/(8 pi G) the
    delta-function curvature of the cone, Theta = 2 pi sqrt((1 + eps a)/(1 + eps b)) at r_t, E beta the background
    Brown-York energy times the proper wall period. Returns J'(0), J''(0) and the bordered formula 2 t l_A(v) + Q_V(v,v)."""
    if n not in MC._RS:
        MC._RS[n] = MC.ricci_scalar_FGH(n)
    Rsc, Fs, Gs, Hs = MC._RS[n]
    k = n - 2
    sn = 1 if wall_end == 1 else -1
    Rw, rt = (r2, r1) if wall_end == 1 else (r1, r2)
    F, G, H = fexpr * (1 + eps_s * a), (1 + eps_s * b) / fexpr, r * sp.sqrt(1 + eps_s * c)
    Rsub = Rsc
    for (S, X_) in ((Fs, F), (Gs, G), (Hs, H)):
        Rsub = Rsub.subs({sp.Derivative(S, (r, 2)): sp.diff(X_, r, 2)}).subs({sp.Derivative(S, r): sp.diff(X_, r)}).subs({S: X_})
    dens = -2 * sp.sqrt(F * G) * H ** k * (Rsub - 2 * Lam)
    ghy = -4 * sn * sp.sqrt(F) * H ** k / sp.sqrt(G) * (sp.diff(F, r) / (2 * F) + k * sp.diff(H, r) / H)
    afp = sp.Abs(sp.diff(fexpr, r).subs(r, rt))
    at, bt, ct = a.subs(r, rt), b.subs(r, rt), c.subs(r, rt)
    I_tip = -2 * afp * (1 - sp.sqrt((1 + eps_s * at) / (1 + eps_s * bt))) * rt ** k * (1 + eps_s * ct) ** sp.Rational(k, 2)
    fR = fexpr.subs(r, Rw)
    Ebeta = -4 * sn * (n - 2) * Rw ** (n - 3) * fR * sp.sqrt(1 + eps_s * a.subs(r, Rw))
    out = []
    for order in (1, 2):
        dd = sp.diff(dens, eps_s, order).subs(eps_s, 0)
        val = mp.quad(sp.lambdify(r, dd, 'mpmath'), [r1, (r1 + r2) / 2, r2])
        val += sp.N(sp.diff(ghy, eps_s, order).subs(eps_s, 0).subs(r, Rw), 40)
        val += sp.N(sp.diff(I_tip, eps_s, order).subs(eps_s, 0), 40) - sp.N(sp.diff(Ebeta, eps_s, order).subs(eps_s, 0), 40)
        out.append(mp.mpf(val))
    t = (at - bt) / 2
    av = a - 2 * t
    Fm = E.spherical_forms(n)
    funcs = [av, b, c]
    bulk = mp.mpf(0)
    for (i, p, j, q, coef) in Fm['hess']:
        cc = coef.subs(sp.Derivative(E.fF(r), (r, 2)), sp.diff(fexpr, r, 2)).subs(
            sp.Derivative(E.fF(r), r), sp.diff(fexpr, r)).subs(E.fF(r), fexpr).subs(E.Lam_s, Lam)
        bulk += mp.quad(sp.lambdify(r, cc * sp.diff(funcs[i], r, p) * sp.diff(funcs[j], r, q), 'mpmath'),
                        [r1, (r1 + r2) / 2, r2])
    W = sp.N(sn * (n - 2) * Rw ** (n - 3) * fR * av.subs(r, Rw) * (b.subs(r, Rw) - Rw * sp.diff(c, r).subs(r, Rw)), 40)
    lA = sp.N(afp * (n - 2) * rt ** k * ct, 40)
    return out[0], out[1], mp.mpf(2 * sp.N(t, 40) * lA) + bulk + mp.mpf(W), mp.mpf(sp.N(t, 40)), mp.mpf(lA)


def run_X():
    section("X", "Exact action with the conical (beta at fixed smooth metric) direction kept: the T-integral IS the point "
                 "condition")
    R3 = sp.Rational
    cone = [("n=4 Schwarzschild [1,5/2]", 4, 1 - 1 / r, 0, sp.Integer(1), R3(5, 2), 1),
            ("n=4 dS cap [2/5,1]", 4, 1 - r ** 2, 3, R3(2, 5), sp.Integer(1), 0),
            ("n=5 dS cap [1/3,1]", 5, 1 - r ** 2, 6, R3(1, 3), sp.Integer(1), 0)]
    ok, rows = True, []
    for (lab, n, fx, Lam, r1, r2, we) in cone:
        d1, d2, form, t, lA = J_derivs(n, fx, Lam, r1, r2, we, sp.Integer(2) + 0 * r, 0 * r, 0 * r)
        ok &= abs(d1) < mp.mpf('1e-30') and abs(d2) < mp.mpf('1e-30')
        rows.append(f"{lab}: J' = {mp.nstr(d1, 3)}, J'' = {mp.nstr(d2, 3)}")
    report("X1 along the pure cone kappa_c = (2,0,0) (beta varied at fixed smooth g~, Marolf-Santos' Psi_beta) the exact "
           "action including the tip delta-function satisfies J' = J'' = 0: J = beta (H - E) - A/4G is constant on this "
           "line, so Q_U(kappa_c, kappa_c) = 0 [numerical, mpmath 40 digits]", ok, "; ".join(rows))
    gen = []
    Rw = R3(2, 5)
    gen.append(("n=4 dS cap [2/5,1]", 4, 1 - r ** 2, 3, Rw, sp.Integer(1), 0, 1 + R3(1, 3) * r - R3(2, 7) * r ** 2,
                R3(1, 4) - R3(1, 5) * r + R3(1, 3) * r ** 2, (r - Rw) * (R3(1, 2) + R3(2, 3) * r)))
    Rw = R3(5, 2)
    gen.append(("n=4 Schwarzschild [1,5/2]", 4, 1 - 1 / r, 0, sp.Integer(1), Rw, 1, R3(1, 2) - R3(1, 3) * r + R3(1, 9) * r ** 2,
                R3(-1, 3) + R3(1, 7) * r, (r - Rw) * (R3(1, 4) - R3(1, 7) * r)))
    Rw = R3(1, 3)
    gen.append(("n=5 dS cap [1/3,1]", 5, 1 - r ** 2, 6, Rw, sp.Integer(1), 0, R3(2, 3) - R3(1, 4) * r + R3(1, 2) * r ** 3,
                R3(1, 5) + r ** 2, (r - Rw) * (1 - R3(1, 3) * r)))
    ok1, ok2, rows1, rows2 = True, True, [], []
    for (lab, n, fx, Lam, r1, r2, we, a, b, c) in gen:
        d1, d2, form, t, lA = J_derivs(n, fx, Lam, r1, r2, we, a, b, c)
        e2 = abs(d2 - form) / max(1, abs(d2))
        ok1 &= abs(d1) < mp.mpf('1e-30')
        ok2 &= e2 < mp.mpf('1e-30') and abs(t) > mp.mpf('0.1') and abs(lA) > mp.mpf('0.1')
        rows1.append(f"{lab}: J' = {mp.nstr(d1, 3)} (cone angle t = {mp.nstr(t, 5)})")
        rows2.append(f"{lab}: J'' = {mp.nstr(d2, 18)} vs 2 t l_A + Q_V = {mp.nstr(form, 18)} (rel {mp.nstr(e2, 2)}; "
                     f"l_A = {mp.nstr(lA, 6)})")
    report("X2a the background is stationary also in the conical directions: J' = 0 for perturbations with "
           "a(r_t) != b(r_t) (the conical angle is conjugate to the area and smoothness is its equation of motion) "
           "[numerical, mpmath 40 digits]", ok1, "; ".join(rows1))
    report("X2b for u = t kappa_c + v (v smooth, t = (a(r_t) - b(r_t))/2) the exact second variation is the bordered form "
           "J'' = 2 t l_A(v) + Q_V(v, v), l_A(v) = |f'(r_t)|(n-2) r_t^(n-2) c(r_t) = delta A/(4 G beta): the beta direction "
           "couples to the rest of the metric ONLY through the horizon area. With T on its imaginary contour the "
           "T-integral is therefore exactly delta(c(r_t)): the sharp point condition is Marolf-Santos' own, not an "
           "implementation artefact [numerical, mpmath 40 digits]", ok2, "; ".join(rows2))
    # X3 the cigar's 2D conformal direction (a, b, c) = (phi, phi, 0)
    ok, rows = True, []
    for n in (4, 5):
        Fm = E.spherical_forms(n)
        m_, L_ = sp.symbols('m Lam')
        fon = 1 - m_ / r ** (n - 3) - 2 * L_ * r ** 2 / ((n - 1) * (n - 2))
        phi = sp.Function('phi')(r)
        fun = [phi, phi, sp.Integer(0)]
        dens, nd = 0, 0
        for key in ('hess', 'norm'):
            for (i, p, j, q, coef) in Fm[key]:
                if i == 2 or j == 2:
                    continue
                cc = coef.subs(sp.Derivative(E.fF(r), (r, 2)), sp.diff(fon, r, 2)).subs(
                    sp.Derivative(E.fF(r), r), sp.diff(fon, r)).subs(E.fF(r), fon).subs(E.Lam_s, L_)
                term = cc * sp.diff(fun[i], r, p) * sp.diff(fun[j], r, q)
                if key == 'hess':
                    dens += term
                else:
                    nd += term
        U = (n - 2) * sp.diff(fon * r ** (n - 3), r)
        ok &= sp.simplify(sp.expand(dens + 2 * U * phi ** 2)) == 0
        ok &= sp.simplify(nd - 2 * (1 + 2 * E.lam_s) * r ** (n - 2) * phi ** 2) == 0
        ok &= sp.simplify(U - ((n - 2) * (n - 3) * r ** (n - 4) - 2 * L_ * r ** (n - 2))) == 0
        rows.append(f"n={n}: Hess density = -2 U phi^2 exactly, U = {sp.factor(sp.expand(U))}; norm density = "
                    f"2(1+2 lam) r^{n - 2} phi^2")
    report("X3 on the 2D conformal direction of the (tau, r) cigar, (a, b, c) = (phi, phi, 0), the bulk Hessian density is "
           "EXACTLY -2 U(r) phi^2 with no derivative terms (2D gravity is topological), U = (n-2)(f r^(n-3))' = "
           "lap_2D(r^(n-2)) on shell, and the DeWitt norm density is 2(1+2 lam) r^(n-2) phi^2. Its Rayleigh quotient at "
           "the bolt is -U/((1+2 lam) r^(n-2)) = -(n-2) f'(r_t)/(r_t (1+2 lam)): null DeWitt norm exactly at alpha = -1 "
           "[symbolic, on-shell f = 1 - m/r^(n-3) - 2 Lam r^2/((n-1)(n-2))]", ok, "; ".join(rows))


# =============================================================================================== T: T-explicit construction


def run_T():
    section("T", "The T-explicit construction: beta at fixed smooth g~ (conical) kept as T, integrated first on its "
                 "imaginary contour")
    note("canA = V0 + area: g~ smooth at the reference period, the period carried only by T (exact Fourier integral). "
         "mic = V + area: the 15 Oct space (smooth representative, period in g~). Entries: LMS count/Delta_I [negative "
         "modes; T = tip mode, s = |mu| < 0.05].")
    cases = [FLAT3, FLAT6, ADS4, cap(0.3), cap(0.5), cap(0.9)]
    ok_side, ok_same, ok_bh, rows = True, True, True, []
    for al in (-0.6, -0.9, -1.1, -1.3):
        for case in cases:
            N = Nfor(case)
            rA, *_ = spec(case, al, 'canA', N)
            rM, *_ = spec(case, al, 'mic', N)
            tA, tM = tip_mode(rA, case, al), tip_mode(rM, case, al)
            expect = mu_tip(case, al) < 0                    # f'(r_t)(1 + 2 lam) > 0
            ok_side &= (tA is not None) == expect and (tM is not None) == expect
            if expect and tA is not None and tM is not None:
                rel = abs(tA['mu'].real / tM['mu'].real - 1)
                ok_same &= rel < 0.15 * abs(1 + al)
            if case[1] == 'b' and al < -1:
                ok_bh &= counts(rA) == (0, 0)
            rows.append(f"a{al} {label(case)}: canA {counts(rA)[0]}/{counts(rA)[1]:+d}{neg_str(rA, case, al)} | mic "
                        f"{counts(rM)[0]}/{counts(rM)[1]:+d}{neg_str(rM, case, al)}")
    for row in rows:
        note(row)
    report("T1a the tip constraint mode survives the T-explicit construction: in canA it is present exactly where "
           "f'(r_t)(1 + 2 lam) > 0 (black holes above alpha = -1, caps below) and absent otherwise, as in mic [numerical]",
           ok_side)
    report("T1b ... and it has the same eigenvalue in canA and mic (rel. difference < 0.15 |1 + 2 lam|): the tip mode does "
           "not care how the period is treated [numerical]", ok_same)
    report("T1c in the T-explicit construction black holes have NO LMS-negative mode for alpha < -1 (flat y0 = 3, 6; AdS "
           "y0 = 4; alpha = -1.1, -1.3), whereas mic has one there (the wall-type mode, Sec. W) [numerical]", ok_bh)
    # T2 no marginal spike, nothing set aside
    ok, rows = True, []
    for case in (FLAT3, ADS4, cap(0.3), cap(0.9)):
        for al in (-0.9, -1.0, -1.1):
            r_hi, *_ = spec(case, al, 'canA', 140)
            r_lo, *_ = spec(case, al, 'canA', 100)
            spk = MC.marginal(r_hi, r_lo)
            ok &= len(spk) == 0 and r_hi['inf_neg'] == 0
            rows.append(f"{label(case)} a{al}: spikes {len(spk)}, set aside {r_hi['n_inf']} (negative {r_hi['inf_neg']})")
    report("T2 canA has no marginal spike (no |mu| < 0.05 mode shrinking like 1/N^2) and no negative eigenvalue set aside "
           "at |mu| > 1e9, also at alpha = -1: T is not double counted. In mic the spike is T's smooth shadow, kept as a "
           "zero mode (15 Oct V5c) [numerical, N = 100, 140]", ok, "; ".join(rows))
    # T3 Marolf-Santos' regulator
    ok_conv, ok_run, rows = True, True, []
    for (case, al) in ((FLAT3, -0.9), (FLAT3, -1.1), (cap(0.9), -0.9), (cap(0.9), -1.1)):
        for (base, target) in (('canA', 'canA'), ('mic', 'mic')):
            ref, *_ = spec(case, al, target, 140)
            refmu = np.array([m['mu'] for m in ref['phys'] if abs(m['mu']) < 1e3])
            devs = []
            for k in (1e2, 1e4, 1e6, 1e8):
                rk, *_ = spec(case, al, base, 140, k=k)
                fin = sorted([m['mu'] for m in rk['phys'] if abs(m['mu']) < 1e3], key=lambda z: z.real)[:6]
                devs.append(max(np.min(np.abs(refmu - z)) / max(1.0, abs(z)) for z in fin))
            ok_conv &= devs[-1] < 1e-3 and devs[-1] <= devs[0] + 1e-12
            rows.append(f"{label(case)} a{al} {target}: max rel dev of the 6 lowest finite eigenvalues "
                        + ", ".join(f"{d:.1e}" for d in devs) + " (k = 1e2, 1e4, 1e6, 1e8)")
    runs = []
    for N in (80, 120, 160, 220):
        rk, *_ = spec(FLAT3, -0.9, 'canA', N, k=100.0)
        big = [m for m in rk['phys'] + [dict(mu=w, ns=0) for w in rk['inf']] if m['mu'].real < -1e3]
        runs.append(min(m['mu'].real for m in big) if big else np.nan)
    ratios = [runs[i] / runs[0] / (N / 80) ** 2 for i, N in enumerate((80, 120, 160, 220))]
    ok_run &= all(abs(x - 1) < 0.1 for x in ratios)
    report("T3a Marolf-Santos' own regulator f_E(T) = exp(-i E T - sigma^2 T^2/2G) makes the T-integral Gaussian: it "
           "adds the penalty k l_A (x) l_A, k = G/sigma^2. As k -> infinity every finite eigenvalue converges to the "
           "point-constraint spectrum (canA on V0, mic on V), tip mode included [numerical]", ok_conv, "; ".join(rows))
    report("T3b ... plus one runaway eigenvalue (the regulated T direction), negative with negative norm for alpha > -1, "
           "~ -k N^2: it diverges with the grid at fixed k (point covector), i.e. it sits at infinity in the continuum and "
           "is set aside as on 15 Oct [numerical]", ok_run,
           f"k = 100, alpha = -0.9, flat y0 = 3: runaway at N = 80, 120, 160, 220: {['%.4g' % x for x in runs]}; "
           f"/ (N/80)^2: {['%.3f' % x for x in ratios]}")
    # T4 the beta direction in the pencil with an explicit norm
    ok, rows = True, []
    seq = {}
    for al in (-0.9, -1.1):
        vals = []
        for nu in (1e3, 1e1, 1e-1, 1e-3, 1e-5, 1e-8):
            rj = joint_spec(FLAT3, al, 140, nu)
            neg = [m for m in rj['phys'] if m['mu'].real < 0]
            vals.append((nu, [(float(round(m['mu'].real, 4)), int(m['ns'])) for m in neg]))
        seq[al] = vals
        rows.append(f"alpha={al}: " + "; ".join(f"nu={nu:g}: {v}" for nu, v in vals))
    can_gpy = counts(spec(FLAT3, -0.9, 'can', 140)[0])
    a09 = [v for nu, v in seq[-0.9]]
    a11 = [v for nu, v in seq[-1.1]]
    ok &= all(len(v) == 1 and v[0][1] == 1 for v in a09)
    ok &= abs(a09[0][0][0] + 0.754) < 0.02 and abs(a09[-1][0][0] / tip_mode(spec(FLAT3, -0.9, 'canA', 140)[0], FLAT3,
                                                                            -0.9)['mu'].real - 1) < 1e-3
    ok &= all(len(v) == 1 and v[0][1] == 1 for v in a11) and a11[-1][0][0] < 100 * a11[-3][0][0] < 0
    report("T4 keeping the beta direction in the LMS pencil with an explicit norm nu interpolates between the canonical "
           "spectrum (nu -> infinity: the Gross-Perry-Yaffe mode -0.754) and the constrained one (nu -> 0). For "
           "alpha = -0.9 the GPY mode turns continuously into the tip mode; for alpha = -1.1 it becomes a positive-norm "
           "runaway, LMS-negative at every finite nu, sent to -infinity only as nu -> 0. Applying LMS's rule to T itself "
           "therefore manufactures spurious modes: T must be integrated exactly on its prescribed contour (T1) "
           "[numerical]", ok, " | ".join(rows) + f" | can: {can_gpy}")


# =============================================================================================== W: the wall-type mode


def wall_mode(res, case, alpha):
    """Non-tip, non-marginal real negative mode with norm sign sign(1 + 2 lam) (the 15 Oct 'wall constraint mode')."""
    sg = 1 if alpha > -1 else -1
    t = tip_mode(res, case, alpha)
    c = [m for m in res['phys'] if m['ns'] == sg and m['mu'].real < 0 and m is not t and abs(m['mu']) >= 0.05]
    return min(c, key=lambda m: m['mu'].real) if c else None


def run_W():
    section("W", "The 15 Oct wall-type 'constraint mode' is not created by the constraint: it is a free-period mode of V")
    sets = [(FLAT3, (-1.03, -1.1, -1.3)), (FLAT6, (-1.03, -1.1, -1.3)), (ADS4, (-1.03, -1.1, -1.3)),
            (cap(0.3), (-0.97, -0.9, -0.6)), (cap(0.5), (-0.97, -0.9))]
    ok1, ok3, rows = True, True, []
    for case, als in sets:
        for al in als:
            N = Nfor(case)
            rM, *_ = spec(case, al, 'mic', N)
            rV, *_ = spec(case, al, 'V', N)
            rC, *_ = spec(case, al, 'can', N)
            rA, *_ = spec(case, al, 'canA', N)
            wm = wall_mode(rM, case, al)
            ok1 &= wm is not None
            if wm is None:
                rows.append(f"{label(case)} a{al}: no wall mode in mic")
                continue
            vmu = np.array([m['mu'] for m in rV['phys']])
            rel = float(np.min(np.abs(vmu - wm['mu'])) / abs(wm['mu']))
            ok1 &= rel < 0.05 * abs(1 + al)
            near = lambda res: [m for m in res['phys'] if m['mu'].real < 0 and m['ns'] == wm['ns']
                                and abs(m['mu'].real / wm['mu'].real - 1) < 0.5]
            ok3 &= not near(rC) and not near(rA)
            rows.append(f"{label(case)} a{al}: mic {wm['mu'].real:.5g}{'+' if wm['ns'] > 0 else '-'}, nearest V eigenvalue "
                        f"rel {rel:.1e}; can/canA within 50%: {len(near(rC))}/{len(near(rA))}")
    report("W1 every 15 Oct wall-type mode (black holes alpha < -1, caps alpha > -1) is already an eigenvalue of V, the "
           "free-period space with NO area constraint (rel. difference < 0.05 |1 + 2 lam|); fixing the area leaves it in "
           "place (for black holes it removes only V's Brown-York (Allen) mode next to it) [numerical]", ok1,
           "; ".join(rows))
    report("W3 ... and it is absent whenever the period is fixed (can and canA have no negative eigenvalue of the same "
           "norm sign within 50% of it) [numerical]", ok3)
    # W2 insensitive to the constraint: smearing scale and regulator
    ok, rows = True, []
    for (case, al) in ((FLAT3, -1.1), (cap(0.3), -0.9)):
        vals = []
        for eps in (0.1, 0.03, 0.01, 0.001):
            rM, *_ = spec(case, al, 'mic', 160, eps=eps)
            vals.append(wall_mode(rM, case, al)['mu'].real)
        for k in (1e2, 1e4, 1e8):
            rM, *_ = spec(case, al, 'mic', 160, k=k)
            vals.append(wall_mode(rM, case, al)['mu'].real)
        rM, *_ = spec(case, al, 'V', 160)
        vals.append(wall_mode(rM, case, al)['mu'].real)
        spread = (max(vals) - min(vals)) / abs(np.mean(vals))
        ok &= spread < 1e-4
        rows.append(f"{label(case)} a{al}: {['%.7g' % v for v in vals]} (spread {spread:.1e})")
    report("W2 the wall-type mode does not see the area constraint at all: its eigenvalue is the same (rel. spread < 1e-4) "
           "for the area averaged over eps = 0.1 .. 0.001, for the regulated penalty k = 1e2 .. 1e8, and with no "
           "constraint (V) [numerical, N = 160]", ok, "; ".join(rows))
    # W4 anatomy
    ok, rows = True, []
    for (case, al) in ((FLAT3, -1.03), (FLAT6, -1.03), (ADS4, -1.01), (cap(0.3), -0.97), (cap(0.5), -0.97)):
        rV, dom, fnum, hor = spec(case, al, 'V', 200, keep_vectors=True)
        wm = wall_mode(rV, case, al)
        n, rt, fpt, R, fR, sn = geo(case)
        ratio = wm['mu'].real / mu_wall(case, al)
        v = wm['vec']
        N1 = dom.N + 1
        a, b = v[:N1], v[N1:2 * N1]
        rn = nodes_r(dom)
        dist = np.abs(rn - R)
        wpred = R * abs(1 + al) / (n - 2)
        sel = np.where((dist > 0.3 * wpred) & (dist < 2.0 * wpred))[0]
        slope = np.polyfit(dist[sel], np.log(np.abs(a[sel]) + 1e-300), 1)[0]
        iw = int(np.argmin(dist))
        ok &= abs(ratio - 1) < 0.06 and abs(-1 / slope / wpred - 1) < 0.15 and abs(a[iw] / b[iw] - 1) < 0.02
        rows.append(f"{label(case)} a{al}: mu (1+2lam)^2 / (-k_wall^2) = {ratio:.4f}, decay length / (R|1+2lam|/(n-2)) = "
                    f"{-1 / slope / wpred:.3f}, a(R)/b(R) = {a[iw] / b[iw]:.4f}")
    report("W4 anatomy: the wall-type mode is the cigar's 2D conformal mode (a = b) at the WALL, freed by the free period "
           "a(R) and confined by the LMS slice condition to a layer of width R|1+2 lam|/(n-2); its action is the "
           "Brown-York wall term, so mu (1+2 lam)^2 -> -k_wall^2 = -(n-2)^2 f(R)/R^2 [numerical, N = 200]", ok,
           "; ".join(rows))


# =============================================================================================== S: smearing


def run_S():
    section("S", "Smeared area constraint: the area averaged over a shrinking neighbourhood of the tip")
    cases = [(FLAT3, -0.9), (ADS4, -0.9), (cap(0.5), -1.1)]
    ok_conv, ok_cnt, ok_N, rows = True, True, True, []
    for (case, al) in cases:
        for ens in ('canA', 'mic'):
            r0, *_ = spec(case, al, ens, 240)
            mu0 = tip_mode(r0, case, al)['mu'].real
            cnt_of = lambda res: counts(res, skip_small=(ens == 'mic'), small=0.1)   # mic: the 15 Oct spike set aside
            c0 = cnt_of(r0)
            for profile in ('hat', 'gauss', 'annulus'):
                devs, cnts = [], []
                for eps in (0.003, 0.001, 0.0003):
                    re, *_ = spec(case, al, ens, 240, eps=eps, profile=profile)
                    tm = tip_mode(re, case, al)
                    devs.append(abs(tm['mu'].real / mu0 - 1) if tm is not None else np.inf)
                    cnts.append(cnt_of(re))
                ok_conv &= devs[1] < 0.01 and devs[2] < 0.003
                ok_cnt &= all(c == c0 for c in cnts[1:])
                rows.append(f"{label(case)} a{al} {ens} {profile}: |mu_eps/mu_0 - 1| = " + ", ".join(f"{d:.1e}" for d in devs)
                            + f" (eps = 3e-3, 1e-3, 3e-4; mu_0 = {mu0:.5g}); counts {cnts} vs {c0}")
            r160, *_ = spec(case, al, ens, 160, eps=0.001)
            r240, *_ = spec(case, al, ens, 240, eps=0.001)
            d = abs(tip_mode(r160, case, al)['mu'].real / tip_mode(r240, case, al)['mu'].real - 1)
            ok_N &= d < 1e-3
            rows.append(f"   N-check {ens}: eps = 1e-3, N = 160 vs 240: rel {d:.1e}")
    for row in rows:
        note(row)
    report("S1 the tip constraint mode survives smearing: for a disk average ('hat'), a Gaussian weight and an annulus "
           "that excludes the tip, mu(eps) -> mu(point) as eps -> 0 (within 1% at eps = 1e-3 and 0.3% at 3e-4), in canA "
           "and in mic, for black holes (flat, AdS) and caps [numerical, N = 240]", ok_conv)
    report("S2 ... with the same LMS count and index as the point constraint for eps <= 1e-3 (canA: all modes; mic: the "
           "15 Oct marginal spike, |mu| < 0.1, set aside) [numerical]", ok_cnt)
    report("S3 ... resolution: the smeared eigenvalue at eps = 1e-3 is the same at N = 160 and 240 (rel < 1e-3) "
           "[numerical]", ok_N)

    # S4 threshold eps*(alpha): a fixed smearing protects a shrinking window around alpha = -1
    def has_tip(case, al, eps):
        re, *_ = spec(case, al, 'canA', 200, eps=eps)
        return tip_mode(re, case, al) is not None
    ok, rows, th = True, [], {}
    for (case, als) in ((FLAT3, (-0.8, -0.9, -0.95, -0.97)), (cap(0.5), (-1.1, -1.05, -1.03))):
        th[label(case)] = []
        for al in als:
            lo, hi = 1e-5, 0.3
            ok &= has_tip(case, al, lo) and not has_tip(case, al, hi)
            for _ in range(11):
                mid = np.sqrt(lo * hi)
                lo, hi = (mid, hi) if has_tip(case, al, mid) else (lo, mid)
            th[label(case)].append((abs(1 + al), np.sqrt(lo * hi)))
        e = th[label(case)]
        ok &= all(e[i][1] > e[i + 1][1] for i in range(len(e) - 1))
        ok &= e[-1][1] < 0.75 * [x for x in e if abs(x[0] - 0.1) < 1e-9][0][1]
        slope = np.polyfit(np.log([x[0] for x in e]), np.log([x[1] for x in e]), 1)[0]
        rows.append(f"{label(case)}: " + ", ".join(f"|1+2lam| = {x0:g}: eps* = {x1:.3g}" for x0, x1 in e)
                    + f" (log-log slope {slope:.2f})")
    report("S4 the smearing must be finer than eps*(alpha), which shrinks as alpha -> -1 (log-log slopes 0.3-0.6 in "
           "|1 + 2 lam|): a FIXED smearing removes the tip mode only inside a window around alpha = -1 that closes as "
           "eps -> 0 [numerical, top-hat, canA, N = 200]", ok, "; ".join(rows))


# =============================================================================================== A: anatomy of the tip mode


def run_A():
    section("A", "Anatomy of the tip mode: the cigar's 2D conformal mode at the bolt, a cone in LMS-slice form")
    cases = [FLAT3, (4, 'b', 2.0, 6.0, 0, 1.0), (4, 'b', 0.5, 1.5, 0, 1.0), (5, 'b', 1.0, 3.0, 0, 1.0),
             (5, 'b', 2.0, 6.0, 0, 1.0), ADS4, (4, 'b', 1.0, 4.0, 1, 3.0), cap(0.5), (4, 'c', 2.0, 1.0, -1, 2.0), cap(0.5, n=5)]
    ok, rows = True, []
    for case in cases:
        n, rt, fpt, R, fR, sn = geo(case)
        devs = []
        for d in (0.1, 0.03):
            al = -1 + d if fpt > 0 else -1 - d
            res, *_ = spec(case, al, 'canA', 160)
            tm = tip_mode(res, case, al)
            devs.append(abs(tm['mu'].real / mu_tip(case, al) - 1) if tm is not None else np.inf)
        ok &= devs[1] < 0.02 and devs[1] < devs[0]
        rows.append(f"{label(case)} (f'(r_t) = {fpt:+.3g}): |mu/mu_tip - 1| = {devs[0]:.2e} (|1+2lam| = 0.1), "
                    f"{devs[1]:.2e} (0.03)")
    report("A1 the tip mode's eigenvalue approaches mu_tip = -(n-2) f'(r_t)/(r_t (1 + 2 lam)) = -lap_2D(A)/A at the bolt "
           "/ (1 + 2 lam), the Rayleigh quotient of the conformal direction (X3), for n = 4, 5, flat, AdS (ell = 1, 3) "
           "and de Sitter (r_c = 1, 2), r_t = 0.5, 1, 2 (within 2% at |1+2 lam| = 0.03, improving towards alpha = -1) "
           "[numerical, canA, N = 160]", ok, "; ".join(rows))
    ok, rows = True, []
    for (case, al) in ((FLAT3, -0.9), (FLAT3, -0.95), (ADS4, -0.9), (cap(0.5), -1.1), (cap(0.5), -1.05)):
        sg = 1 if al > -1 else -1
        devs = []
        for N in (160, 240):
            res, dom, fnum, hor = spec(case, al, 'canA', N, keep_vectors=True)
            tm = tip_mode(res, case, al)
            v = tm['vec']
            N1 = N + 1
            a, b, c = v[:N1], v[N1:2 * N1], v[2 * N1:]
            rn = nodes_r(dom)
            x = np.abs(rn - (dom.r1 if hor == 0 else dom.r2))
            idx = np.argsort(x)
            sel = idx[2:10]
            Clog = np.linalg.lstsq(np.vstack([np.ones(len(sel)), np.log(x[sel])]).T, a[sel], rcond=None)[0][1]
            ratio = np.mean((a - b)[idx[1:5]]) / Clog
            devs.append(abs(ratio / (2 * (1 + al)) - 1))
            csmall = abs(c[idx[5]] / a[idx[5]])
        ok &= devs[1] < 0.15 and devs[1] < devs[0] and csmall < 1e-3
        rows.append(f"{label(case)} a{al}: (a-b)(0+)/C_log vs 2(1+2lam): dev {devs[0]:.3f} (N=160), {devs[1]:.3f} (N=240); "
                    f"|c/a| near tip {csmall:.1e}")
    report_A2 = (ok, rows)
    # A3 the area multiplier is the conical angle (Carlip-Teitelboim pair), from the KKT system of the constrained pencil
    ok3, rows3 = True, []
    for (case, al, ens) in ((FLAT3, -0.9, 'canA'), (cap(0.5), -1.1, 'canA'), (FLAT3, -0.9, 'mic')):
        n, rt, fpt, R, fR, sn = geo(case)
        ratios = []
        for N in (160, 240, 320, 420):
            M, dom, fnum, hor = build_ens(case, al, ens, N)
            res = MC.analyze_mc(M, keep_vectors=True)
            tm = tip_mode(res, case, al)
            v, mu = tm['vec'], tm['mu'].real
            y = np.linalg.lstsq(M['C'].T, (M['hess'] + M['gauge'] - mu * M['norm']) @ v, rcond=None)[0]
            t_s = y[-1] / (abs(fpt) * (n - 2) * rt ** (n - 2))          # the area row is the last constraint row
            a = v[:N + 1]
            x = np.abs(nodes_r(dom) - (dom.r1 if hor == 0 else dom.r2))
            sel = np.argsort(x)[2:10]
            Clog = np.linalg.lstsq(np.vstack([np.ones(len(sel)), np.log(x[sel])]).T, a[sel], rcond=None)[0][1]
            ratios.append(t_s / (2 * (1 + al / 2) * Clog))
        ok3 &= all(abs(ratios[i + 1] - 1) < abs(ratios[i] - 1) for i in range(3)) and abs(ratios[-1] - 1) < 0.1
        rows3.append(f"{label(case)} a{al} {ens}: multiplier/(|f'|(n-2) r_t^(n-2)) / cone angle 2(1+lam)C_log = "
                     + ", ".join(f"{x:.4f}" for x in ratios) + " (N = 160, 240, 320, 420)")
    ok, rows = report_A2
    report("A2 the tip mode's eigenvector is a cone at the bolt: c ~ 0, a ~ b ~ C_log log(r - r_t) (a log conformal factor "
           "= a conical excess 2 pi * 2(1+lam) C_log), with the jump (a - b)(0+) = 2(1 + 2 lam) C_log that the LMS slice "
           "condition imposes on any log term; the engine's a(r_t) = b(r_t) holds only inside the first grid cell: "
           "smoothness at the tip is a point condition the quadratic form does not see [numerical]", ok, "; ".join(rows))
    report("A3 the Lagrange multiplier of the area row (from the KKT system of the constrained pencil) equals the "
           "eigenvector's conical angle 2(1+lam) C_log times the bordered coupling |f'(r_t)|(n-2) r_t^(n-2) of X2, the "
           "ratio converging to 1 with N: the tip mode is the area constraint balanced by a conical excess at the bolt, "
           "the Carlip-Teitelboim pair (cone angle, area) [numerical, N = 160 .. 420]", ok3, "; ".join(rows3))


# =============================================================================================== G: comparison grid


GRID = [('flat', (4, 'b', 1.0, y, 0, 1.0)) for y in (1.2, 2.0, 3.0, 6.0)] + \
       [('AdS1', (4, 'b', 1.0, y, 1, 1.0)) for y in (1.5, 2.0, 4.0)] + [('cap', cap(R)) for R in (0.05, 0.1, 0.3, 0.5, 0.7, 0.9)]
ENS = (('can', {}), ('V', {}), ('mic', {}), ('mic-s', dict(eps=1e-3)), ('canA', {}), ('canA-s', dict(eps=1e-3)))


def run_G():
    section("G", "Comparison grid (d = 4): flat and AdS Schwarzschild cavities, pure de Sitter caps; alpha = -0.6, -0.9, "
                 "-1, -1.1, -1.3")
    note("entries: LMS count/Delta_I [negative modes; T tip mode, s |mu| < 0.05 (the 15 Oct marginal spike, counted by "
         "its sign)]; -s = area averaged over the disk r - r_t < 1e-3 (top-hat). Thermodynamics (reduced action): "
         "microcanonical 0 for every geometry.")
    table = {}
    for al in ALPHAS5:
        for (kind, case) in GRID:
            N = Nfor(case)
            row = {}
            for (ens, kw) in ENS:
                res, *_ = spec(case, al, ens.split('-')[0], N, **kw)
                cnt, idx = counts(res)
                cnt2, idx2 = counts(res, skip_small=ens.startswith('mic'), small=0.1)
                tm = tip_mode(res, case, al)
                row[ens] = dict(count=cnt, index=idx, count_wo_spike=cnt2, index_wo_spike=idx2,
                                tip=None if tm is None else round(tm['mu'].real, 5),
                                neg=[(round(m['mu'].real, 5), round(m['mu'].imag, 5), m['ns']) for m in res['phys']
                                     if m['mu'].real < 0],
                                V_eigs=None)
                if ens == 'V':
                    row[ens]['V_eigs'] = [complex(m['mu']) for m in res['phys'] if abs(m['mu']) < 1e6]
                row[ens]['str'] = f"{cnt}/{idx:+d}{neg_str(res, case, al)}"
            table[(al, label(case))] = row
            note(f"a{al:+.1f} {label(case):14s} " + " | ".join(f"{e}: {row[e]['str']}" for e, _ in ENS))
    sgn = lambda al: 0 if abs(al + 1) < 1e-9 else (1 if al > -1 else -1)
    ok1 = ok2 = ok3 = ok4 = True
    dev1, dev2, dev3, g4far = [], [], [], []
    for (al, lab), row in table.items():
        isbh = lab.startswith('BH')
        expect_tip = (al > -1) if isbh else (al < -1)
        a = row['canA']
        good = (a['tip'] is not None) == expect_tip
        if isbh:
            good &= (a['count'], a['index']) == ((1, 1) if expect_tip else (0, 0))
        else:
            good &= a['index'] == (-1 if expect_tip else 0)
        ok1 &= good
        if not good:
            dev1.append((al, lab))
        m = row['mic']
        g2 = m['index'] == sgn(al)
        ok2 &= g2
        if not g2:
            dev2.append((al, lab, m['index']))
        for e in ('mic', 'canA'):
            p_, s_ = row[e], row[e + '-s']
            if e == 'canA':
                g3 = (p_['count'], p_['index']) == (s_['count'], s_['index'])
            else:                                   # mic: the spike counted by its sign; counts may differ by pairs
                g3 = p_['index'] == s_['index'] and (p_['count'] - s_['count']) % 2 == 0
            g3 &= (p_['tip'] is None) == (s_['tip'] is None)
            ok3 &= g3
            if not g3:
                dev3.append((al, lab, e))
        # mic negative modes absent from canA: wall-type, i.e. eigenvalues of V
        veigs = np.array(row['V']['V_eigs'])
        for (re_, im_, ns) in row['mic']['neg']:
            if ns != sgn(al) or ns == 0 or abs(re_) < 0.1 or (m['tip'] is not None and abs(re_ - m['tip']) < 1e-9):
                continue
            if any(abs(re_ - x[0]) < 1e-3 * max(1, abs(re_)) for x in row['canA']['neg']):
                continue
            rel = float(np.min(np.abs(veigs - re_)) / abs(re_)) if len(veigs) else np.inf
            if abs(1 + al) <= 0.1 + 1e-9:
                ok4 &= rel < 0.02
                if rel >= 0.02:
                    dev3.append((al, lab, 'G4', float(re_)))
            else:
                g4far.append(f"a{al} {lab}: mic {re_:.4g}, nearest V eigenvalue rel {rel:.1e}")
    report("G1 T-explicit construction (canA): black holes 1/+1 (the tip mode) for alpha > -1 and 0/0 for alpha <= -1; "
           "caps Delta_I = -1 with the tip mode for alpha < -1 and Delta_I = 0 without it for alpha >= -1 (small caps keep "
           "the canonical index-neutral pair). MS's black-hole stability holds on alpha <= -1, not only at -1 [numerical]",
           ok1, f"deviations: {dev1}")
    report("G2 the 15 Oct mic table is reproduced: Delta_I = sign(1 + 2 lam) for every cap and black hole (0 at alpha = -1) "
           "[numerical]", ok2, f"deviations: {dev2}")
    report("G3 the area averaged over r - r_t < 1e-3 reproduces the point constraint in every entry: the tip mode is "
           "present in the same entries; canA has identical counts and indices; mic has identical indices, with the "
           "15 Oct marginal spike counted by its sign at the point constraint (smearing turns it into a finite mode of "
           "the same sign) and counts differing only by index-neutral pairs [numerical]", ok3,
           f"deviations: {[d for d in dev3 if d[2] != 'G4']}")
    report("G4 for |1 + 2 lam| <= 0.1 every real negative mode of mic with norm sign sign(1 + 2 lam) that canA lacks (tip "
           "mode and spike aside) is an eigenvalue of V within 2%: the index difference between the two constructions is "
           "V's free-period (wall-type) mode. Further from alpha = -1 the same modes are listed; in the smallest cavities V "
           "pairs its wall mode with its Allen mode, which the area constraint removes [numerical]", ok4,
           f"deviations: {[d for d in dev3 if d[2] == 'G4']} | |1+2lam| > 0.1: " + "; ".join(g4far))
    json.dump({f"{k[0]}|{k[1]}": {e: {kk: vv for kk, vv in v.items() if kk not in ('V_eigs',)} for e, v in row.items()}
               for k, row in table.items()}, open(os.path.join(HERE, 'grid.json'), 'w'), indent=0)
    # G5 the black-hole window in the T-explicit construction
    ok, rows = True, []
    bhs = [(4, 'b', 1.0, y, 0, 1.0) for y in (1.2, 2.0, 3.0, 6.0)] + [(4, 'b', 1.0, y, 1, 1.0) for y in (1.5, 2.0, 4.0)] + \
          [(5, 'b', 1.0, y, 0, 1.0) for y in (1.5, 4.0)] + [(5, 'b', 1.0, y, 1, 1.0) for y in (2.0,)]
    for al in (-1.38, -1.3, -1.2, -1.1, -1.05, -1.0, -0.95, -0.9, -0.8, -0.7, -0.6, -0.52):
        got = []
        for case in bhs:
            res, *_ = spec(case, al, 'canA', 140)
            cnt, idx = counts(res)
            got.append(f"{cnt}/{idx:+d}")
            ok &= (cnt, idx) == ((1, 1) if al > -1 else (0, 0)) and (al <= -1 or tip_mode(res, case, al) is not None)
        rows.append(f"alpha={al:+.2f}: " + " ".join(got))
    report("G5 over the whole 15 Oct window (alpha = -1.38 .. -0.52), black holes in the T-explicit construction (d = 4 flat "
           "y0 = 1.2 .. 6 and AdS y0 = 1.5 .. 4, d = 5 flat and AdS) are LMS-stable exactly for alpha <= -1; above -1 their "
           "only negative mode is the tip mode [numerical]", ok, " | ".join(rows))


# =============================================================================================== main


def main(argv):
    t0 = time.time()
    print(f"lms_microcanonical_constraint.py  python {sys.version.split()[0]}  numpy {np.__version__}  "
          f"scipy {__import__('scipy').__version__}  sympy {sp.__version__}  mpmath {mp.__version__}")
    mp.mp.dps = 40
    sections = [a.upper() for a in argv] or ['X', 'T', 'W', 'S', 'A', 'G']
    for s in sections:
        {'X': run_X, 'T': run_T, 'W': run_W, 'S': run_S, 'A': run_A, 'G': run_G}[s]()
    print()
    for k, (p, f) in SECTION_COUNTS.items():
        print(f"section {k}: {p} passed, {f} failed")
    print(f"TOTAL: {sum(RESULTS)}/{len(RESULTS)} checks passed   ({time.time() - t0:.1f} s)")
    return 0 if all(RESULTS) else 1


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
