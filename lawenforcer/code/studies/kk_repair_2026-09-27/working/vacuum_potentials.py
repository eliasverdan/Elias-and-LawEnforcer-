# vacuum_potentials.py -- exploratory (not pre-registered), 27 Sep 2026
# Stabilisers of S^5(a) x S^3(b) (x Z2) that could FIX the ratio a/b, with 4D Minkowski (Lambda tuned) or AdS.
# Conventions follow scripts/fsk_run.py exactly:
#   2 kappa4^2 V = U(s) = sum_c c exp(-e.s),  s = (s5, s3) = (ln a, ln b),
#   curvature  -20 e^{-7s5-3s3} - 6 e^{-5s5-5s3};  Lambda: 2 Lam e^{-5s5-3s3};
#   fluxes     n5^2/2 e^{-15s5-3s3}, n3^2/2 e^{-5s5-9s3}, n8^2/2 e^{-15s5-9s3};
#   kinetic    K = diag(5,3) + n n^T/2;  m^2 = eig(K^-1 Hess U_ref)/2, U_ref = e^{5s5+3s3} U;  AdS: L^2 = -6/U_ref.
# Curvature-squared terms: L12 = (1/2k^2)[R - 2Lam + al_R R^2 + al_Ric Ric^2 + al_Riem Riem^2]; on the product
#   R_int = 20A + 6B, Ric^2 = 80A^2 + 12B^2, Riem^2 = 40A^2 + 12B^2, E4 = 120A^2 + 240AB (A = 1/a^2, B = 1/b^2).
# Minkowski condition: P(A,B) = -R_int + 2Lam - (al.I)(A,B) = 0 and grad_AB P = 0; stability <=> Hess_AB P > 0
#   (Hess_s = J Hess_AB J at a critical point, J = diag(-2A,-2B); kinetic matrix positive => same signature).
# 4D Planck factor: R4 * [1 + 2 al_R R_int + 2 al_GB R_int] (R^2 and E4 are the only invariants with R4*R_int).
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys, math
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
import sympy as sp

NVEC = np.array([5.0, 3.0])
KIN = np.diag(NVEC) + 0.5 * np.outer(NVEC, NVEC)
BF = -9.0 / 4.0


def terms(lam=0.0, n5=0.0, n3=0.0, n8=0.0, extra=()):
    T = [(-20.0, (7, 3)), (-6.0, (5, 5)), (2.0 * lam, (5, 3)),
         (0.5 * n5 ** 2, (15, 3)), (0.5 * n3 ** 2, (5, 9)), (0.5 * n8 ** 2, (15, 9))]
    T += list(extra)
    return [(float(c), np.array(e, float)) for c, e in T if c != 0.0]


def U(T, s):
    return sum(c * math.exp(-(e @ s)) for c, e in T)


def grad(T, s):
    return sum(-c * e * math.exp(-(e @ s)) for c, e in T)


def hess(T, s):
    return sum(c * np.outer(e, e) * math.exp(-(e @ s)) for c, e in T)


def moduli(T, s):
    w = math.exp(5 * s[0] + 3 * s[1])
    Hr = w * hess(T, s); Ur = w * U(T, s)
    ev, vec = np.linalg.eig(np.linalg.solve(KIN, Hr))
    o = np.argsort(ev.real)
    return ev.real[o] / 2, vec.real[:, o], Ur


def size_g(T, s):
    return sum(abs(c) * np.max(e) * math.exp(-(e @ s)) for c, e in T)


def newton(F, J, x, it=200):
    for _ in range(it):
        st = np.linalg.solve(J(x), -F(x))
        m = np.max(np.abs(st))
        if m > 0.3:
            st *= 0.3 / m
        x = x + st
        if m < 1e-14:
            break
    return x, float(np.max(np.abs(F(x))))


def crit_ads(mk, s0):
    """Critical point of U at fixed parameters (AdS if U<0)."""
    T = mk()
    s, r = newton(lambda s: grad(T, s), lambda s: hess(T, s), np.array(s0, float))
    return s, float(np.max(np.abs(grad(T, s))) / size_g(T, s))


def crit_mink(mk_lam, s0, lam0):
    """Minkowski: grad U = 0 and U = 0 in (s5, s3, Lam)."""
    def F(x):
        T = mk_lam(x[2]); s = x[:2]
        return np.array([*grad(T, s), U(T, s)])

    def J(x, h=1e-7):
        f0 = F(x); Jm = np.zeros((3, 3))
        for j in range(3):
            d = np.zeros(3); d[j] = h * max(1, abs(x[j]))
            Jm[:, j] = (F(x + d) - F(x - d)) / (2 * d[j])
        return Jm
    x, r = newton(F, J, np.array([*s0, lam0], float))
    T = mk_lam(x[2])
    return x[:2], x[2], float(np.max(np.abs(F(x))) / size_g(T, x[:2]))


def say(*a):
    print(*a, flush=True)


# ------------------------------------------------------------------------------------------------------------
say("=" * 100)
say("A. Controls: reproduce the flux test (fsk_run) numbers")
# Freund-Rubin (F8, Lam = 0): a/b = sqrt2, m^2 L^2 = 18, -18/7
n8 = math.sqrt(80 / 3) * (1 / math.sqrt(2)) ** 3     # fsk normalisation: vacuum at a = 1, b = 1/sqrt2
s, r = crit_ads(lambda: terms(n8=n8), [0.05, -0.30])
m2, vec, Ur = moduli(terms(n8=n8), s)
L2 = -6 / Ur
say("  FR: a/b = %.12f (sqrt2 %.12f); m^2L^2 = %s ; L/a = %.4f ; res %.1e"
    % (math.exp(s[0] - s[1]), math.sqrt(2), np.round(m2 * L2, 6), math.sqrt(L2) / math.exp(s[0]), r))
# option (i) at q3/q5 = 0.9347: masses m^2 a^2 = 4.13, 21.65
# a^2 = 8/q5^2, b^2 = 4/q3^2 ; q5 = n5 / a^5 (vol normalisation irrelevant for ratios)
a, b = 1.0, 1.0 / 1.3219063
q5 = math.sqrt(8) / a; q3 = 2 / b
n5 = q5 * a ** 5; n3 = q3 * b ** 3
lam = q5 ** 2 + q3 ** 2 / 2
T = terms(lam=lam, n5=n5, n3=n3)
s = np.log([a, b])
m2, vec, Ur = moduli(T, s)
say("  option (i) at a/b = 1.3219: |grad| %.1e, U %.1e, m^2 a^2 = %s (flux test: 4.13, 21.65)"
    % (np.max(np.abs(grad(T, s))), U(T, s), np.round(m2 * a ** 2, 3)))

# ------------------------------------------------------------------------------------------------------------
say("=" * 100)
say("B. F8 + Lambda (Minkowski): ratio and relative mode")
for n8 in (0.5, 1.0, 3.0):
    A0 = (1.0 / n8 ** 2) ** (1 / 7); a0 = A0 ** -0.5; b0 = a0 / math.sqrt(2)
    lam0 = 0.5 * (20 * A0 + 6 * 2 * A0 - 0.5 * n8 ** 2 * A0 ** 5 * (2 * A0) ** 3)
    s, lam, r = crit_mink(lambda L: terms(lam=L, n8=n8), [math.log(a0) + 0.05, math.log(b0) - 0.03], lam0 * 1.1)
    T = terms(lam=lam, n8=n8)
    m2, vec, Ur = moduli(T, s)
    a = math.exp(s[0])
    say("  n8 %.1f: a/b = %.10f  Lam a^2 = %.5f  m^2 a^2 = %s  (res %.1e)"
        % (n8, math.exp(s[0] - s[1]), lam * a * a, np.round(m2 * a * a, 5), r))
say("  analytic: on 5 ds5 + 3 ds3 = 0 the Lambda and F8 terms are constant, the curvature term -R_int is concave,")
say("  so the fixed-volume (relative) mode is tachyonic at ANY Minkowski/dS point sourced only by volume-type terms.")

# ------------------------------------------------------------------------------------------------------------
say("=" * 100)
say("C. Flux mixtures (inverse method: fix the vacuum (a, b) = (1, 1/rho), solve the LINEAR equations for the")
say("   flux coefficients N_p = n_p^2/2 >= 0 and Lam; one free admixture parameter remains)")
E = {'cur5': (7, 3), 'cur3': (5, 5), 'lam': (5, 3), 'N5': (15, 3), 'N3': (5, 9), 'N8': (15, 9)}


def lin_solve(rho, mode, t):
    """mode 'mink': unknowns (N5, N3, Lam') with N8 = t; eqs grad U = 0, U = 0.
       mode 'ads' : Lam = 0, unknowns (N5, N3) with N8 = t; eqs grad U = 0."""
    s = np.array([0.0, -math.log(rho)])
    ex = lambda k: math.exp(-(np.array(E[k], float) @ s))
    ev = lambda k: np.array(E[k], float)
    # U = -20 ex(cur5) - 6 ex(cur3) + Lp ex(lam) + N5 ex(N5) + N3 ex(N3) + N8 ex(N8)
    # grad U = sum -c e ex
    g_fixed = -(-20 * ev('cur5') * ex('cur5') - 6 * ev('cur3') * ex('cur3') + t * ev('N8') * ex('N8'))
    u_fixed = -20 * ex('cur5') - 6 * ex('cur3') + t * ex('N8')
    cols = [('N5', ev('N5') * ex('N5'), ex('N5')), ('N3', ev('N3') * ex('N3'), ex('N3'))]
    if mode == 'mink':
        known = [(-20.0, 'cur5'), (-6.0, 'cur3'), (t, 'N8')]
        kg = sum(c * ev(k) * ex(k) for c, k in known); ku = sum(c * ex(k) for c, k in known)
        M = np.array([[ev(k)[0] * ex(k) for k in ('N5', 'N3', 'lam')],
                      [ev(k)[1] * ex(k) for k in ('N5', 'N3', 'lam')],
                      [ex(k) for k in ('N5', 'N3', 'lam')]])
        N5, N3, Lp = np.linalg.solve(M, -np.array([kg[0], kg[1], ku]))
        lam = Lp / 2
    else:
        M = np.array([[-cols[0][1][0], -cols[1][1][0]], [-cols[0][1][1], -cols[1][1][1]]])
        rhs = -np.array([20 * ev('cur5')[0] * ex('cur5') + 6 * ev('cur3')[0] * ex('cur3') - t * ev('N8')[0] * ex('N8'),
                         20 * ev('cur5')[1] * ex('cur5') + 6 * ev('cur3')[1] * ex('cur3') - t * ev('N8')[1] * ex('N8')])
        N5, N3 = np.linalg.solve(M, rhs)
        lam = 0.0
    if min(N5, N3, t) < -1e-12:
        return None
    n5, n3, n8 = (math.sqrt(max(2 * x, 0)) for x in (N5, N3, t))
    T = terms(lam=lam, n5=n5, n3=n3, n8=n8)
    gres = float(np.max(np.abs(grad(T, s))) / size_g(T, s))
    m2, vec, Ur = moduli(T, s)
    return dict(N5=N5, N3=N3, N8=t, lam=lam, U=Ur, m2=m2, gres=gres)


say("  C1. AdS (Lam = 0), F5 + F3 + F8.  At each rho the admixture t = N8 is scanned over its allowed range.")
say("      rho = a/b | t range (N5,N3 >= 0) | fraction of t with both moduli above BF | min m^2L^2 over t")
for rho in (1.0, 1.1, 1.2, 1.24, 1.29, 1.327, 1.36, 1.414, 1.5, 1.7):
    ts = np.linspace(0.0, 40.0, 4001)
    okt, bft, mins = [], [], []
    for t in ts:
        r = lin_solve(rho, 'ads', t)
        if r is None or r['U'] >= 0:
            continue
        assert r['gres'] < 1e-12, r['gres']
        L2 = -6 / r['U']
        okt.append(t); mins.append(r['m2'].min() * L2); bft.append(r['m2'].min() * L2 >= BF)
    if okt:
        say("      %.3f | [%.3f, %.3f] | %.2f | %.4f" % (rho, min(okt), max(okt), np.mean(bft), min(mins)))
    else:
        say("      %.3f | none" % rho)

say("  C2. Minkowski (Lam tuned), F5 + F3 + F8.  Stability = both m^2 > 0.")
say("      rho = a/b | t range | fraction stable | m^2 a^2 at t = 0 (pure option (i))")
for rho in (1.0, 1.2, 1.24, 1.29, 1.327, 1.414, 1.6, 2.0):
    ts = np.linspace(0.0, 40.0, 4001)
    okt, st = [], []
    m0 = None
    for t in ts:
        r = lin_solve(rho, 'mink', t)
        if r is None:
            continue
        assert r['gres'] < 1e-12 and abs(r['U']) < 1e-10, (r['gres'], r['U'])
        okt.append(t); st.append(r['m2'].min() > 0)
        if t == 0.0:
            m0 = r['m2']
    say("      %.3f | [%.3f, %.3f] | %.2f | %s" % (rho, min(okt), max(okt), np.mean(st), np.round(m0, 3)))
say("  -> with two or more fluxes every rho is a vacuum for some quanta: the ratio is an input (FREE).")

# ------------------------------------------------------------------------------------------------------------
say("=" * 100)
say("D. Curvature-squared stabilisers with Lambda tuned (single invariant = 'two-source' vacua, ratio is a number)")
A, B, lam_ = sp.symbols('A B Lam', real=True)
al = sp.symbols('alpha', real=True)
Rint = 20 * A + 6 * B
INV = {'R2': Rint ** 2, 'Ric2': 80 * A ** 2 + 12 * B ** 2, 'Riem2': 40 * A ** 2 + 12 * B ** 2}
INV['GB'] = sp.expand(INV['R2'] - 4 * INV['Ric2'] + INV['Riem2'])
D = 12
INV['Weyl2'] = sp.expand(INV['Riem2'] - sp.Rational(4, D - 2) * INV['Ric2']
                         + sp.Rational(2, (D - 1) * (D - 2)) * INV['R2'])
# spectral action a4 of D^2 (per spinor component): (1/360)[(5/4)R^2 - 2 Ric^2 - (7/4) Riem^2]; Euclidean S_E gets
# +f a4 with f > 0, so the Lorentzian Lagrangian gets -c*(...), i.e. alpha_eff*I with alpha = -k < 0 for k > 0.
INV['a4spec'] = sp.expand(sp.Rational(5, 4) * INV['R2'] - 2 * INV['Ric2'] - sp.Rational(7, 4) * INV['Riem2'])
say("  check: E4 = %s (expected 120A^2 + 240AB)" % INV['GB'])
say("  spectral a4 shape Q4 = %s" % INV['a4spec'])
planck_cross = {'R2': 2, 'GB': 2, 'Weyl2': 2 * sp.Rational(2, (D - 1) * (D - 2)), 'a4spec': 2 * sp.Rational(5, 4),
                'Ric2': 0, 'Riem2': 0}
for name, I in INV.items():
    P = -Rint + 2 * lam_ - al * I
    sol = sp.solve([sp.diff(P, A), sp.diff(P, B)], [A, B], dict=True)
    if not sol:
        # degenerate (R^2): report
        say("  %-7s: no isolated critical point (grad equations: %s)" % (name, [sp.factor(sp.diff(P, v)) for v in (A, B)]))
        continue
    for so in sol:
        if A not in so or B not in so:
            say("  %-7s: degenerate -- only %s fixed; a flat direction (ratio FREE, massless modulus)" % (name, so))
            continue
        Av, Bv = sp.simplify(so[A]), sp.simplify(so[B])
        H = sp.hessian(P, (A, B)).subs(so)
        Hn = np.array(sp.Matrix(H).subs(al, -1 if sp.simplify(Av.subs(al, -1)) > 0 else 1), dtype=float)
        alsign = -1 if sp.simplify(Av.subs(al, -1)) > 0 else 1
        Avn, Bvn = float(Av.subs(al, alsign)), float(Bv.subs(al, alsign))
        ok_pos = Avn > 0 and Bvn > 0
        ev = np.linalg.eigvalsh(Hn)
        ratio = math.sqrt(Bvn / Avn) if ok_pos else float('nan')      # a/b = sqrt(B/A)
        planck = float(1 + planck_cross[name] * alsign * float((20 * Av + 6 * Bv).subs(al, alsign)))
        lamv = float(sp.solve(P.subs(so).subs(al, alsign), lam_)[0]) if ok_pos else float('nan')
        r_kk = 1.5 / ratio ** 2 if ok_pos else float('nan')
        say("  %-7s: sign(alpha) %+d, A|alpha| = %s, B|alpha| = %s, a/b = %.6f (r = g4^2/gL^2 = %.4f), "
            "Hess_AB eig %s -> %s, 4D Planck factor %.3f, Lam|alpha| = %.4f"
            % (name, alsign, sp.nsimplify(Avn), sp.nsimplify(Bvn), ratio, r_kk, np.round(ev, 2),
               'STABLE' if ev.min() > 0 else ('SADDLE' if ev.max() > 0 else 'MAXIMUM'), planck, lamv))

say("  Ric^2 + Riem^2 family (beta Ric^2 + gamma Riem^2, both < 0): a/b^2 = (2 beta + gamma)/(beta + gamma) in [1, 2];")
g_over_b = sp.symbols('g')
need = 1.32716 ** 2
say("   data a/b = 1.32716 needs gamma/beta = %.4f" % float(sp.solve(sp.Eq((2 + g_over_b) / (1 + g_over_b), need), g_over_b)[0]))

# with PS broken at M_KK the data need a/b ~ 1.24 (see vacuum_couplings.py)
say("done")
