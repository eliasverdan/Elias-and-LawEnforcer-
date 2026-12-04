"""Exploratory checks for the 10 Oct 2026 cosmology brainstorm (NOT a frozen protocol).

A. The cosmological term on the fibre.  Expand sqrt(-det(eta + t h)) to second order: the linear term is
   (1/2) tr(eta^-1 h), the quadratic term is -(1/4) G_{-1/2}(h, h), where
   G_lam(h, h) = tr(H H) + lam (tr H)^2, H = eta^-1 h.  More generally the Hessian of |det g|^p is -p G_{-p}.
B. Inertia and stabilisers at lambda = -1/2: G is (6,4); the trace direction eta has G(eta, eta) = -4 and lies in
   V-; its orthogonal complement is (6,3); dim stab_{so(6,4)}(eta) = 36 = dim so(6,3); with the e0 majorant,
   K = so(6)+so(4) (21) and K cap stab(eta) = so(6)+so(3) (18).
C. Reduction over the lapse.  Zero shift, H^0_0 = 2a, spatial block s:  G_lam = 4(1+lam)(a + lam t / (2(1+lam)))^2
   + tr s^2 + (lam/(1+lam)) t^2 with t = tr s.  At lam = -1/2 the spatial part is the ADM (Wheeler-DeWitt) form
   (lam_3 = -1) and the lapse part is 2(a - t/2)^2, which vanishes in harmonic time (N proportional to sqrt(h)).
   Shifts add -2|v|^2 for every lam.
D. Kasner in harmonic time, g(tau) = eta exp(tau H), H = diag(2, 2p_1, 2p_2, 2p_3): a geodesic of the fibre for
   every lam (diagonal Euler-Lagrange check), null exactly at lam = -1/2 on the Kasner constraints.
E. Unimodular fibre: the traceless subspace has inertia (6,3) for every lam (re-check of minimal_rep NOTE 1.5).
F. Spin-PS admissibility and R-parity bookkeeping: admissible iff (-1)^(2s) c = +1, with c = (-1)^(SU(4) quadrality);
   matter parity P_M = exp(3 pi i (B-L)) = c, so R = P_M (-1)^(2s) = +1 on every admissible field.
G. Species scale M_bar / sqrt(N) for the programme's contents, against the M-Sigma window 10^15.25 - 10^17.2 GeV.

Run with the Codex 3.12 runtime; numpy, scipy and sympy are vendored in spectral_route_2026-09/scripts/_deps.
"""
import itertools
import math
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve()
DEPS = HERE.parents[3] / 'scripts' / '_deps'
if DEPS.exists():
    sys.path.insert(0, str(DEPS))

import numpy as np
import sympy as sp

ETA = sp.diag(-1, 1, 1, 1)
ETA_N = np.diag([-1.0, 1.0, 1.0, 1.0])


def sym_h(prefix='h'):
    s = sp.symbols(' '.join('%s%d%d' % (prefix, i, j) for i in range(4) for j in range(i, 4)))
    it = iter(s)
    M = sp.zeros(4, 4)
    for i in range(4):
        for j in range(i, 4):
            v = next(it)
            M[i, j] = v
            M[j, i] = v
    return M


def G_sym(h, k, lam, g=ETA):
    gi = g.inv()
    H, K = gi * h, gi * k
    return sp.expand((H * K).trace() + lam * H.trace() * K.trace())


def part_a():
    print('A. The cosmological term sqrt(-det g) expanded about eta')
    h = sym_h()
    t = sp.symbols('t')
    lam = sp.Rational(-1, 2)
    detg = (ETA + t * h).det()
    vol = sp.sqrt(-detg)
    ser = sp.series(vol, t, 0, 3).removeO()
    c1 = sp.expand(ser.coeff(t, 1))
    c2 = sp.expand(ser.coeff(t, 2))
    H = ETA.inv() * h
    ok1 = sp.simplify(c1 - H.trace() / 2) == 0
    ok2 = sp.simplify(c2 + G_sym(h, h, lam) / 4) == 0
    print('   linear term  = (1/2) tr(eta^-1 h)            : %s' % ok1)
    print('   quadratic    = -(1/4) G_{-1/2}(h, h)          : %s' % ok2)
    # Hessian of |det g|^p is -p G_{-p}(h, h) (second derivative in t at t = 0)
    p = sp.symbols('p')
    f = sp.exp(p * sp.log(-detg))
    d2 = sp.diff(f, t, 2).subs(t, 0)
    ok3 = sp.simplify(sp.expand(d2) + p * G_sym(h, h, -p)) == 0
    print('   d^2/dt^2 |det(eta+th)|^p at 0 = -p G_{-p}(h,h) : %s  (so the volume density, p = 1/2, gives lam = -1/2)' % ok3)
    # Fierz-Pauli comparison
    print('   (Fierz-Pauli mass term h.h - (tr h)^2 is G_{-1}; the cosmological term gives G_{-1/2}, not Fierz-Pauli)')


def gram_numeric(lam):
    """Gram matrix of G_lam on Sym^2(R^4), lower-index components, in the basis that is orthonormal for the
    e0-frame Frobenius form sum_{mu nu} h_{mu nu} k_{mu nu}: E_ii and (e_ij + e_ji)/sqrt2."""
    basis = []
    for i in range(4):
        for j in range(i, 4):
            E = np.zeros((4, 4))
            if i == j:
                E[i, i] = 1.0
            else:
                E[i, j] = E[j, i] = 1.0 / math.sqrt(2.0)
            basis.append(E)
    n = len(basis)
    Gm = np.zeros((n, n))
    Ei = np.linalg.inv(ETA_N)
    for a in range(n):
        for b in range(n):
            Ha, Hb = Ei @ basis[a], Ei @ basis[b]
            Gm[a, b] = np.trace(Ha @ Hb) + lam * np.trace(Ha) * np.trace(Hb)
    return Gm, basis


def coords(M, basis):
    # coordinates of a symmetric matrix in the Frobenius-orthonormal basis
    return np.array([np.trace(E @ M) for E in basis])


def inertia(Gm, tol=1e-10):
    w = np.linalg.eigvalsh((Gm + Gm.T) / 2)
    return int((w > tol).sum()), int((w < -tol).sum()), int((abs(w) <= tol).sum())


def nullspace(A, tol=1e-9):
    u, s, vt = np.linalg.svd(A)
    rank = int((s > tol * max(1.0, s[0] if len(s) else 1.0)).sum())
    return vt[rank:].T


def so_of(Gm):
    """Basis of so(G) = {X : X^T G + G X = 0} as 10x10 matrices."""
    n = Gm.shape[0]
    rows = []
    for a in range(n):
        for b in range(n):
            row = np.zeros(n * n)
            for c in range(n):
                # (X^T G)_{ab} = sum_c X_{ca} G_{cb};  (G X)_{ab} = sum_c G_{ac} X_{cb}
                row[c * n + a] += Gm[c, b]
                row[c * n + b] += Gm[a, c]
            rows.append(row)
    N = nullspace(np.array(rows))
    return [N[:, k].reshape(n, n) for k in range(N.shape[1])]


def part_b():
    print('B. Inertia and stabilisers at lambda = -1/2')
    Gm, basis = gram_numeric(-0.5)
    print('   inertia of G_{-1/2} on Sym^2 (pos, neg, zero): %s' % (inertia(Gm),))
    eta_c = coords(ETA_N, basis)
    print('   G(eta, eta) = %.6f' % (eta_c @ Gm @ eta_c))
    # orthogonal complement of eta
    perp = nullspace((Gm @ eta_c).reshape(1, -1))
    print('   inertia on eta-perp: %s' % (inertia(perp.T @ Gm @ perp),))
    # In the Frobenius-orthonormal e0-frame basis the Gram matrix S is the operator of G relative to the e0
    # majorant; at lam = -1/2 it is an involution (S^2 = 1, the observer polarisation of the 18 Sep Q1 test).
    print('   |S^2 - 1| at lam = -1/2 (observer polarisation is an involution): %.2e'
          % np.linalg.norm(Gm @ Gm - np.eye(Gm.shape[0])))
    w, V = np.linalg.eigh(Gm)
    print('   eigenvalues of S: %s' % np.round(w, 12))
    Vminus = V[:, w < 0]
    proj = Vminus @ (Vminus.T @ eta_c)
    print('   |eta - P_{V-} eta| = %.2e  (eta, the conformal direction, lies in V- = shifts + conformal mode)'
          % np.linalg.norm(eta_c - proj))
    # majorant Q = |S| (here the identity)
    Q = V @ np.diag(abs(w)) @ V.T
    L = so_of(Gm)
    print('   dim so(G) = %d' % len(L))
    # stabiliser of eta in so(G)
    A = np.array([(X @ eta_c) for X in L]).T
    St = nullspace(A)
    print('   dim stab_{so(6,4)}(eta) = %d  (so(6,3) has dim 36)' % St.shape[1])
    # K = so(G) cap so(Q)
    rowsK = np.array([(X.T @ Q + Q @ X).ravel() for X in L]).T
    Kc = nullspace(rowsK)
    print('   dim K = so(G) cap so(Q) = %d  (so(6)+so(4) = 21)' % Kc.shape[1])
    # K cap stab(eta)
    Kmats = [sum(Kc[i, k] * L[i] for i in range(len(L))) for k in range(Kc.shape[1])]
    A2 = np.array([(X @ eta_c) for X in Kmats]).T
    KS = nullspace(A2)
    print('   dim K cap stab(eta) = %d  (so(6)+so(3) = 18)' % KS.shape[1])


def part_c():
    print('C. Reduction over the lapse (zero shift, homogeneous)')
    a, lam = sp.symbols('a lam')
    s = sp.Matrix(3, 3, lambda i, j: sp.Symbol('s%d%d' % (min(i, j), max(i, j))))
    H = sp.zeros(4, 4)
    H[0, 0] = 2 * a
    H[1:, 1:] = s
    t = s.trace()
    G = sp.expand((H * H).trace() + lam * H.trace() ** 2)
    target = 4 * (1 + lam) * (a + lam * t / (2 * (1 + lam))) ** 2 + (s * s).trace() + lam / (1 + lam) * t ** 2
    print('   G_lam = 4(1+lam)(a + lam t/(2(1+lam)))^2 + tr s^2 + lam/(1+lam) t^2 : %s'
          % (sp.simplify(G - target) == 0))
    l3 = sp.Rational(-1, 2) / (1 + sp.Rational(-1, 2))
    print('   reduced spatial parameter lam_3 = lam/(1+lam) at lam = -1/2: %s (ADM / Wheeler-DeWitt value -1)' % l3)
    G12 = sp.expand(G.subs(lam, sp.Rational(-1, 2)))
    adm = sp.expand((s * s).trace() - t ** 2)
    print('   at lam = -1/2: G = ADM(s) + 2 (a - t/2)^2 : %s' % (sp.simplify(G12 - adm - 2 * (a - t / 2) ** 2) == 0))
    # harmonic time: d/dt (sqrt(h)/N) = 0 for a homogeneous zero-shift metric; with N ~ t^alpha, sqrt(h) ~ t^(t/2)...
    print('   lapse mismatch vanishes iff a = t/2, i.e. d ln N = (1/2) d ln det(h_ij): harmonic time, N proportional to sqrt(h)')
    # shifts: H with H^0_i = v_i (lower h_0i = v_i), check the contribution
    v = sp.symbols('v1:4')
    h = sp.zeros(4, 4)
    for i in range(3):
        h[0, i + 1] = v[i]
        h[i + 1, 0] = v[i]
    Hs = ETA.inv() * h
    Gs = sp.expand((Hs * Hs).trace() + lam * Hs.trace() ** 2)
    print('   pure shift h_0i = v_i: G = %s for every lam' % sp.factor(Gs))


def part_d():
    print('D. Kasner in harmonic time')
    p1, p2, p3, a, lam, tau = sp.symbols('p1 p2 p3 a lam tau')
    H = sp.diag(2 * a, 2 * p1, 2 * p2, 2 * p3)
    G = sp.expand((H * H).trace() + lam * H.trace() ** 2)
    # impose Kasner constraints: p3 = 1 - p1 - p2 and sum p^2 = 1
    Gk = sp.expand(G.subs(p3, 1 - p1 - p2))
    sumsq = sp.expand(p1 ** 2 + p2 ** 2 + (1 - p1 - p2) ** 2)
    # replace p1^2 + p2^2 + p3^2 by 1: G = 4a^2 + 4*sumsq + lam(2a+2)^2
    Gred = sp.expand(4 * a ** 2 + 4 * 1 + lam * (2 * a + 2) ** 2)
    print('   on the Kasner constraints G = 4a^2 + 4 + 4 lam (a+1)^2 : %s' % (sp.simplify(Gk - (4 * a ** 2 + 4 * sumsq + lam * (2 * a + 2) ** 2)) == 0))
    print('   at lam = -1/2: G = %s ; null iff a = 1 (lapse N = t, harmonic time tau = ln t)' % sp.factor(Gred.subs(lam, sp.Rational(-1, 2))))
    disc = sp.discriminant(sp.Poly(sp.expand(Gred / 4), a), a)
    print('   discriminant in a: %s  -> a null lapse exists iff lam <= -1/2; lam = -1/2 is the double root' % sp.factor(disc))
    # diagonal geodesic check: L = sum (g_i'/g_i)^2 + lam (sum g_i'/g_i)^2 with g_i = eps_i exp(c_i tau)
    c = sp.symbols('c0:4')
    eps = (-1, 1, 1, 1)
    g = [sp.Function('g%d' % i)(tau) for i in range(4)]
    Lg = sum((sp.diff(gi, tau) / gi) ** 2 for gi in g) + lam * sum(sp.diff(gi, tau) / gi for gi in g) ** 2
    ok = True
    for i in range(4):
        el = sp.diff(sp.diff(Lg, sp.diff(g[i], tau)), tau) - sp.diff(Lg, g[i])
        sub = {g[j]: eps[j] * sp.exp(c[j] * tau) for j in range(4)}
        val = sp.simplify(el.subs({sp.diff(g[j], tau, 2): eps[j] * c[j] ** 2 * sp.exp(c[j] * tau) for j in range(4)})
                          .subs({sp.diff(g[j], tau): eps[j] * c[j] * sp.exp(c[j] * tau) for j in range(4)}).subs(sub))
        ok = ok and (val == 0)
    print('   g(tau) = eta exp(tau diag(c_i)) solves the Euler-Lagrange equations of the fibre metric for every lam: %s' % ok)
    # Schwarzschild interior and generic Kasner exponents
    for ps in ((Fraction(-1, 3), Fraction(2, 3), Fraction(2, 3)), (Fraction(-2, 7), Fraction(3, 7), Fraction(6, 7))):
        print('   Kasner (%s, %s, %s): sum = %s, sum of squares = %s, exactly one negative exponent'
              % (ps + (sum(ps), sum(q * q for q in ps))))


def part_e():
    print('E. Unimodular (traceless) subspace')
    for lam in (-1.0, -0.5, -0.3, 0.0, 1.0):
        Gm, basis = gram_numeric(lam)
        eta_c = coords(ETA_N, basis)
        # traceless: tr(eta^-1 h) = 0  <=>  <eta, h>_{G_0}-type linear functional
        Ei = np.linalg.inv(ETA_N)
        trf = np.array([np.trace(Ei @ E) for E in basis]).reshape(1, -1)
        T = nullspace(trf)
        print('   lam = %+5.2f : full %s, traceless %s' % (lam, inertia(Gm), inertia(T.T @ Gm @ T)))


def part_f():
    print('F. Spin-PS admissibility (G_F = (Spin(1,3) x PS)/<(-1, c)>) and R-parity')
    # (name, 2s, SU(4) quadrality mod 2 [number of fundamental indices mod 2])
    rows = [
        ('quark/lepton (4,2,1), (4bar,1,2) fermions', 1, 1),
        ('gauge bosons (15,1,1), (1,3,1), (1,1,3)', 2, 0),
        ('graviton', 4, 0),
        ('bidoublet (1,2,2) scalar', 0, 0),
        ('(15,2,2), (10,1,3), (6,1,1) scalars (NCG menu)', 0, 0),
        ('elementary (4bar,1,2) scalar (16_H-type)', 0, 1),
        ('squark / slepton (scalar in (4,2,1))', 0, 1),
        ('gaugino (fermion in adjoint)', 1, 0),
        ('higgsino (fermion in (1,2,2))', 1, 0),
        ('gravitino (PS-singlet spin 3/2)', 3, 0),
        ('KKR / Frigerio-Hambye scalar DM (in a 16)', 0, 1),
        ('fermion DM in 10 / 45 / 54 of SO(10)', 1, 0),
    ]
    print('   %-46s %-6s %-4s %-12s %s' % ('field', '(-1)^2s', 'c', 'admissible', 'R = P_M (-1)^2s'))
    for name, two_s, q in rows:
        sgn_s = (-1) ** two_s
        c = (-1) ** q
        adm = (sgn_s * c == 1)
        print('   %-46s %+d     %+d   %-12s %+d' % (name, sgn_s, c, adm, c * sgn_s))
    print('   -> every admissible field has R = +1; every superpartner of an admissible field is inadmissible,')
    print('      as is every R-odd dark-matter candidate of the matter-parity mechanism.')


def part_g():
    print('G. Species scale for the programme contents (Mbar = 2.435e18 GeV)')
    MBAR = 2.435e18
    fermions = 3 * 16 * 2          # 48 Weyl fermions x 2 helicity states
    gauge = 21 * 2                 # PS gauge bosons, 2 polarisations each above m_R
    graviton = 2
    scal = {
        'bidoublet only (real, 4)': 4,
        'bidoublet complex (8) + (10,1,3)+(10,3,1) complex (120)': 128,
        'K2 = MENU-LR, (15,2,2) real (60), others complex': 8 + 60 + 120 + 24,
        'full menu Sym^2(16) complex (272 real)': 272,
    }
    lo, hi = 10 ** 15.25, 10 ** 17.2
    for name, ns in scal.items():
        N = fermions + gauge + graviton + ns
        Lsp = MBAR / math.sqrt(N)
        print('   %-58s N = %3d  Lambda_sp = %.2e GeV (10^%.2f)  in M-Sigma window: %s'
              % (name, N, Lsp, math.log10(Lsp), lo <= Lsp <= hi))
    print('   M-Sigma window for k_tr: 10^15.25 - 10^17.20 GeV; with the non-reduced M_Pl the scale is x4.9 higher.')


if __name__ == '__main__':
    part_a()
    part_b()
    part_c()
    part_d()
    part_e()
    part_f()
    part_g()
