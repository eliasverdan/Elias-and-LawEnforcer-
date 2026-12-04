"""Small sanity calculations for the QG-bundle scoping note (20 Oct 2026).

Nothing here decides a verdict: these are algebraic identities and order-of-magnitude estimates that the note quotes.
Run with the system Python (3.11, sympy 1.14):
    python qg_sanity_checks.py > qg_sanity_checks_run<k>_output.txt

Conventions.
- Four dimensions. C2 = Weyl squared, E = Gauss-Bonnet density, Ric2 = R_mn R^mn, R2 = R^2.
- Agravity (Salvio-Strumia, arXiv:1403.4226): L contains R2/(6 f0^2) + (R2/3 - Ric2)/f2^2.
- Theorem D of gauge_metric_paper/extension_2026-10-15/REPORT.md (l.242-247): for a Ric2 + b R2 the minimal-gauge
  fibre metric is G_lambda with lambda = -(a + 4b)/(4b), in every dimension.
- Mostly-plus signature for the explicit spin-0 computation (S3).
"""
import math
import sympy as sp

MBAR = 2.435e18          # reduced Planck mass, GeV
LAMBDA_MU0 = 9.766e14    # matching scale mu0 = Lambda of the GW test (Test M's Lambda), GeV


def hdr(title):
    print('\n' + '=' * 110)
    print(title)
    print('=' * 110)


# ------------------------------------------------------------------------------------------------------------------
hdr('S1. The R6 combination in the {C2, E, R2} basis (n = 4)')
Riem2, Ric2, R2 = sp.symbols('Riem2 Ric2 R2')
C2 = Riem2 - 2 * Ric2 + R2 / 3
E = Riem2 - 4 * Ric2 + R2
x, y, z = sp.symbols('x y z')
expr = sp.expand(x * C2 + y * E + z * R2 - (Ric2 - R2 / 2))
sol = sp.solve([expr.coeff(v) for v in (Riem2, Ric2, R2)], [x, y, z], dict=True)[0]
print('Ric2 - R2/2 = %s*C2 + %s*E + %s*R2' % (sol[x], sol[y], sol[z]))
print('R6 ratio c(R2)/c(C2) =', sp.nsimplify(sol[z] / sol[x]))
# general a Ric2 + b R2
a, b = sp.symbols('a b')
expr2 = sp.expand(x * C2 + y * E + z * R2 - (a * Ric2 + b * R2))
sol2 = sp.solve([expr2.coeff(v) for v in (Riem2, Ric2, R2)], [x, y, z], dict=True)[0]
print('a Ric2 + b R2 = (%s) C2 + (%s) E + (%s) R2' % (sol2[x], sol2[y], sp.simplify(sol2[z])))
print('so c(R2)/c(C2) = %s; equals -1/3 iff %s' % (sp.simplify(sol2[z] / sol2[x]),
                                                  sp.solve(sp.Eq(sol2[z] / sol2[x], sp.Rational(-1, 3)), b)))

# ------------------------------------------------------------------------------------------------------------------
hdr('S2. Theorem D on the agravity parametrisation (identity only: R6 <=> r = f0^2/f2^2 = 1)')
# Run 4 (20 Oct, after the referee's S2): the family range and the monotonicity table printed in runs 1-3 were removed;
# only the parametrisation identity and Theorem D's own stated special cases (EXT REPORT l.246) are kept.
f0, f2, r = sp.symbols('f0 f2 r', positive=True)
a_ag = -1 / f2**2
b_ag = 1 / (6 * f0**2) + 1 / (3 * f2**2)
lam = sp.simplify(-(a_ag + 4 * b_ag) / (4 * b_ag))
lam_r = sp.simplify(lam.subs(f0, sp.sqrt(r) * f2))
print('Theorem D (lambda = -(a + 4b)/(4b)) in agravity variables: lambda_eff(r) =', lam_r)
print('R6 (lambda_eff = -1/2) iff r =', sp.solve(sp.Eq(lam_r, sp.Rational(-1, 2)), r))
print("Theorem D's special cases (EXT l.246): pure R^2 (r -> 0):", sp.limit(lam_r, r, 0),
      '; pure Weyl^2 (r -> oo, the spectral action a4):', sp.limit(lam_r, r, sp.oo))
print('Avramidi omega = f2^2/(2 f0^2) = 1/(2r): R6 iff omega = 1/2 (record literature_D_report.txt l.133-134).')

# ------------------------------------------------------------------------------------------------------------------
hdr('S3. Spin-0 mass when the Planck mass is (partly) induced: m0^2 = f0^2 (Mbar^2 + 6 sum xi_a^2 v_a^2)/2 ?')
# L_J = (1/2) F R - (1/2) sum (d s_a)^2 - V,  F = M0^2 + sum xi_a s_a^2 + X,  R2/(6 f0^2) = (1/2) X R - (3 f0^2/8) X^2
# (extremising over X gives back R2/(6 f0^2)). Einstein frame at the vacuum (F = Mbar^2): kinetic matrix
# K = G + (3/(2 Mbar^2)) dF dF^T, potential Hessian only in X: U_XX = 3 f0^2/4. Masses: eigenvalues of K^-1 U.
M0sq, xi1, xi2, v1, v2 = sp.symbols('M0sq xi1 xi2 v1 v2', real=True)
Mbsq = M0sq + xi1 * v1**2 + xi2 * v2**2
dF = sp.Matrix([1, 2 * xi1 * v1, 2 * xi2 * v2])            # d F / d(X, s1, s2) at the vacuum
G = sp.diag(0, 1, 1)
K = G + sp.Rational(3, 2) / Mbsq * dF * dF.T
U = sp.diag(sp.Rational(3, 4) * f0**2, 0, 0)
evals = (K.inv() * U).eigenvals()
nonzero = [sp.simplify(e) for e in evals if sp.simplify(e) != 0]
print('nonzero eigenvalue(s) of K^-1 U:', nonzero)
claim = f0**2 / 2 * (Mbsq + 6 * (xi1**2 * v1**2 + xi2**2 * v2**2))
print('equals f0^2 (Mbar^2 + 6 sum xi^2 v^2)/2 ?', [sp.simplify(e - claim) == 0 for e in nonzero])
print('spin-2 mass is m2^2 = f2^2 Mbar^2/2 (no scalar mixing in the spin-2 sector).')
print('=> at f0 = f2 (R6):  m0^2/m2^2 = 1 + 6 sum_a xi_a^2 v_a^2 / Mbar^2.')
print('   fundamental Einstein-Hilbert term, no non-minimal vev:  m0 = m2 (the record\'s statement).')
xi = sp.symbols('xi', positive=True)
print('   Planck mass wholly induced by one scalar (M0 = 0, Mbar^2 = xi v^2):  m0^2/m2^2 =',
      sp.simplify(1 + 6 * xi**2 * v1**2 / (xi * v1**2)))
# single-scalar cross-check by the Jordan-frame conformal-mode computation:
# L2 = 3 Mbar^2 (d w)^2 + 6 xi v (d s)(d w) - (1/2)(d s)^2 + (6/f0^2)(Box w)^2 ; diagonalise the two-derivative part
k2 = sp.symbols('k2')
v = sp.symbols('v', positive=True)
coef = 3 * xi * v**2 + 18 * xi**2 * v**2          # (d w)^2 coefficient after s' = s - 6 xi v w
pole = sp.solve(sp.Eq(coef * k2 + 6 / f0**2 * k2**2, 0), k2)
print('   cross-check (conformal mode, one scalar): poles of the spin-0 sector at k^2 =', pole,
      ' -> m0^2 =', sp.simplify(-[p for p in pole if p != 0][0]))
for xv in [1e-3, 0.1, 1, 2.5, 10, 100]:
    print('   xi_s = %-6g  m0/m2 at f0 = f2 (wholly induced) = %.3f' % (xv, math.sqrt(1 + 6 * xv)))
print('   PS-breaking field with xi_PS ~ 1 and v ~ 1.5e14 GeV beside a Planck-size M: 6 xi^2 v^2/Mbar^2 = %.1e'
      % (6 * (1.5e14 / MBAR)**2))
# S3b: with a dilaton potential (Einstein-frame curvature mu^2 along s), the 2 x 2 problem should reproduce
# agravity eq. (47) (Salvio-Strumia 1403.4226, as transcribed in B_literature l.75-78), M0 = 0, one scalar:
#   M_pm^2 = (m_s^2 + m_chi^2)/2 +- sqrt((m_s^2 + m_chi^2)^2 - 4 m_s^2 m_chi^2/(1 + 6 xi))/2,  m_chi^2 = f0^2 Mbar^2 (1+6xi)/2
mu2 = sp.symbols('mu2', positive=True)
v_ = sp.symbols('v_', positive=True)
Mb2 = xi * v_**2
dF1 = sp.Matrix([1, 2 * xi * v_])
K1 = sp.diag(0, 1) + sp.Rational(3, 2) / Mb2 * dF1 * dF1.T
U1 = sp.diag(sp.Rational(3, 4) * f0**2, mu2)
A = K1.inv() * U1
mchi2 = f0**2 * Mb2 * (1 + 6 * xi) / 2
print('S3b. (notation: m_sc^2 = f0^2 Mbar^2 (1+6xi)/2 is agravity eq. (47)\'s spin-0 parameter, called m_chi there;')
print('      here m_chi is reserved for ABP\'s spin-2 mass.)')
print('     with dilaton curvature mu^2: tr(K^-1 U) - (m_sc^2 + mu^2) =', sp.simplify(A.trace() - (mchi2 + mu2)),
      '; det(K^-1 U) - m_sc^2 mu^2/(1+6xi) =', sp.simplify(A.det() - mchi2 * mu2 / (1 + 6 * xi)),
      ' -> agravity eq. (47) with m_s = mu')
lo = sp.limit(sp.Rational(1, 2) * (mchi2 + mu2) - sp.Rational(1, 2) * sp.sqrt((mchi2 + mu2)**2 - 4 * mchi2 * mu2 / (1 + 6 * xi)),
              mu2, sp.oo)
print('     heavy dilaton (mu -> oo): lighter spin-0 mass^2 ->', sp.simplify(lo), '= f0^2 Mbar^2/2, so m0 = m2 is recovered;')
print('     light dilaton (mu -> 0): heavier spin-0 mass^2 -> m_sc^2 = f0^2 Mbar^2 (1 + 6 xi)/2, so m0/m2 = sqrt(1+6xi).')

# ------------------------------------------------------------------------------------------------------------------
hdr('S4. Matter one-loop divergences against the R6 ratio')
# Heat-kernel a2 per field, {C2, E, R2} basis (Birrell-Davies / Vassilevich; xi = 1/6 conformal in the
# convention -Box + xi R):
#   real scalar:   (1/120) C2 - (1/360) E + (1/2)(xi - 1/6)^2 R2
#   Weyl fermion:  (1/40)  C2 - (11/720) E          (half a Dirac fermion: (1/20) C2 - (11/360) E)
#   gauge vector:  (1/10)  C2 - (31/180) E          (with its ghosts)
print('Per field, c(C2) > 0 and c(R2) >= 0, so every matter loop adds a counterterm with c(R2)/c(C2) >= 0.')
print('R6 needs c(R2)/c(C2) = -1/3 (S1). A sum of terms with ratio >= 0 added to a ratio -1/3 moves it toward 0:')
print('no matter content preserves R6 at one loop. (The gravitational loops are separate: see S5.)')
NV, NW, NS = 21, 48, 128 + 1   # PS vectors 15+3+3; 3 x 16 Weyl; scalars: (1,2,2) 8 + Delta_R 60 + Delta_L 60 real; + 1
cC = sp.Rational(NS, 120) + sp.Rational(NW, 40) + sp.Rational(NV, 10)
print('Example, a PS content (N_V = %d, N_Weyl = %d, N_s = %d real): c(C2) = %s = %.3f per (16 pi^2); '
      'c(R2) = (1/2) sum (xi - 1/6)^2 >= 0.' % (NV, NW, NS, cC, float(cC)))

# ------------------------------------------------------------------------------------------------------------------
hdr('S5. Agravity one-loop running at f0 = f2: the drift of r = f0^2/f2^2 (coefficients: see AGRAVITY_RGE below)')
# AGRAVITY_RGE: Salvio-Strumia arXiv:1403.4226, as transcribed in B_literature_quadratic_gravity.txt (B2/B3):
#   (4 pi)^2 d f2^2/d ln mu = -f2^4 (133/10 + N_V/5 + N_f/20 + N_s/60)            N_f: Weyl fermions, N_s: real scalars
#   (4 pi)^2 d f0^2/d ln mu = 5/3 f2^4 + 5 f2^2 f0^2 + 5/6 f0^4 + (f0^4/12) sum_ab (delta_ab + 6 xi_ab)^2
# (xi = -1/6 conformal). At f0 = f2 = f:
#   (4 pi)^2 d ln r / d ln mu = f^2 [ (5/3 + 5 + 5/6 + X/12) + (133/10 + N_V/5 + N_f/20 + N_s/60) ],  X = sum (1 + 6 xi)^2
AGRAVITY_RGE = dict(c2_grav=sp.Rational(133, 10), c2_V=sp.Rational(1, 5), c2_f=sp.Rational(1, 20),
                    c2_s=sp.Rational(1, 60), c0_22=sp.Rational(5, 3), c0_20=5, c0_00=sp.Rational(5, 6),
                    c0_xi=sp.Rational(1, 12))
fs, Xs, NVs, Nfs, Nss = sp.symbols('f X N_V N_f N_s', positive=True)
g = AGRAVITY_RGE
bracket = (g['c0_22'] + g['c0_20'] + g['c0_00'] + g['c0_xi'] * Xs) + (g['c2_grav'] + g['c2_V'] * NVs + g['c2_f'] * Nfs
                                                                       + g['c2_s'] * Nss)
print('(4 pi)^2 d ln r/d ln mu at r = 1  =  f^2 x [', sp.simplify(bracket), ']')
print('positive for every content: f0^2 - f2^2 grows toward the ultraviolet; r = 1 is crossed, not fixed.')
for lab, NV_, Nf_, Ns_ in [('SM', 12, 45, 4),
                           ('PS, GW declared sector (3 x 16, 21 vectors, H 72 + bidoublet 8, + dilaton)', 21, 48, 81),
                           ('PS with an L-partner of H (72 more real scalars)', 21, 48, 153)]:
    for xi_lab, Xv in [('all conformal (X = 0)', 0), ('all minimal (X = N_s)', Ns_)]:
        val = float(bracket.subs({Xs: Xv, NVs: NV_, Nfs: Nf_, Nss: Ns_}))
        print('   %s, %s: d ln r/d ln mu = %.3f f^2  (f = 1.8e-5: %.1e per e-fold; f = 1e-2: %.1e; f = 1: %.2f)'
              % (lab, xi_lab, val / (16 * math.pi**2), val / (16 * math.pi**2) * 1.8e-5**2,
                 val / (16 * math.pi**2) * 1e-4, val / (16 * math.pi**2)))

# ------------------------------------------------------------------------------------------------------------------
hdr('S8. The residue at the massive pole when m0 = m2: the DeWitt form with the opposite sign')
import numpy as np
# Rest frame of a massive pole: transverse tensors are spatial symmetric h_ij (6 dims). The degenerate propagator is
# (P2 - P0/2) [1/k^2 - 1/(k^2 + m^2)] / Mbar^2, so the massive residue is -(P2 - P0/2), and on spatial tensors
# P2 - P0/2 acts as h -> h - (1/2) delta tr h, i.e. the restriction of G_{-1/2}.
basis = []
for i in range(3):
    for j in range(i, 3):
        h = np.zeros((3, 3))
        h[i, j] = h[j, i] = 1.0 if i == j else 1 / math.sqrt(2)
        basis.append(h)
Gm = np.array([[np.trace(A @ B) - 0.5 * np.trace(A) * np.trace(B) for B in basis] for A in basis])
ev = np.linalg.eigvalsh(Gm)
print('eigenvalues of G_{-1/2} on spatial Sym^2(R^3):', np.round(ev, 6), '-> signature (5,1)')
print('massive residue = -G_{-1/2}|: five negative-norm (spin-2 ghost) states and one positive (spin-0 scalaron).')
print('For m0 != m2 the two massive residues are -P2 (at m2) and +P0/2 (at m0) separately, not one form.')

# ------------------------------------------------------------------------------------------------------------------
hdr('S9. Static potentials of Stelle gravity (Stelle 1978; confirmed in B1 of the literature report: 1506.00270 eq. (7), '
    '1809.05907 Sec. 2)')
rr, m0s, m2s = sp.symbols('r m0 m2', positive=True)
Phi = 1 - sp.Rational(4, 3) * sp.exp(-m2s * rr) + sp.Rational(1, 3) * sp.exp(-m0s * rr)
Psi = 1 - sp.Rational(2, 3) * sp.exp(-m2s * rr) - sp.Rational(1, 3) * sp.exp(-m0s * rr)
mm = sp.symbols('m', positive=True)
print('(-r/GM) Phi =', Phi, ';  (-r/GM) Psi =', Psi)
print('at m0 = m2 = m: Phi - Psi =', sp.simplify((Phi - Psi).subs({m0s: mm, m2s: mm})),
      '; both equal', sp.simplify(Phi.subs({m0s: mm, m2s: mm})), '(no gravitational slip at any r)')
print('slip Phi - Psi in general =', sp.simplify(Phi - Psi))

# ------------------------------------------------------------------------------------------------------------------
hdr('S10. Scales: Starobinsky scalaron, R6 spin-2 partner, Test M window, protection bound')
As, Nef = 2.1e-9, 55
m_over_M = math.sqrt(24 * math.pi**2 * As) / Nef
print('Starobinsky scalaron from A_s = %.2g, N = %d: m_phi/Mbar = %.3e, m_phi = %.2e GeV, f0 = sqrt2 m/Mbar = %.2e'
      % (As, Nef, m_over_M, m_over_M * MBAR, math.sqrt(2) * m_over_M))
print('With R6 and a fundamental EH term: m2 = m0, the spin-2 partner at the same %.1e GeV (f2 = f0).'
      % (m_over_M * MBAR))
for lo, hi in [(10**16.12, 10**17.77)]:
    print('Test M (k_tr, n) window 10^16.12-10^17.77 GeV read as k_tr = M2 = f Mbar/sqrt2: f in [%.2e, %.2e]'
          % (math.sqrt(2) * lo / MBAR, math.sqrt(2) * hi / MBAR))
print()
print('Protection (gravity side). Model: delta m^2 = c_g * M^4 / (16 pi^2 Mbar^2) * L, with M the scale of the new')
print('gravitational states (M2 = f Mbar/sqrt2 or the non-locality scale), c_g an O(xi) coefficient (S5 refines it),')
print('L = 1 (threshold) or 10 (log-enhanced, ln(Mbar/mu*) ~ 10). GW premise: delta m^2 <= eps * mu*^2.')
print('mu* values (vacuum_gw NOTE): T2 at kappa_ref 7.2e13 GeV; T1 at kappa_ref 1.06e14 GeV.')
print('%-8s %-6s %-6s %-6s %-12s %-10s' % ('mu*', 'eps', 'c_g', 'L', 'M_max(GeV)', 'f_max'))
for mus in [7.2e13, 1.06e14]:
    for eps in [0.1, 1.0]:
        for cg in [1.0, 10.0]:
            for L in [1.0, 10.0]:
                Mmax = (16 * math.pi**2 * eps / (cg * L))**0.25 * math.sqrt(mus * MBAR)
                print('%-8.2g %-6g %-6g %-6g %-12.2e %-10.2e' % (mus, eps, cg, L, Mmax, math.sqrt(2) * Mmax / MBAR))

# ------------------------------------------------------------------------------------------------------------------
hdr('S12. Protection bound from the GW referee\'s tolerance (vacuum_gw referee S5: m_H^2 < 5.0e-4 mu0^2 at kappa_ref, T2)')
tol = 5.0e-4 * LAMBDA_MU0**2
print('tolerance = %.3e GeV^2 (m_H < %.2e GeV)' % (tol, math.sqrt(tol)))
for cgL in [1.0, 10.0, 100.0]:
    Mmax = (16 * math.pi**2 * tol * MBAR**2 / cgL)**0.25
    print('   c_g L = %-5g  M_max = %.2e GeV  f_max = sqrt2 M_max/Mbar = %.2e' % (cgL, Mmax, math.sqrt(2) * Mmax / MBAR))
m_inf = m_over_M * MBAR
print('At the inflationary value (M = %.2e GeV): delta m^2 ~ c_g L x %.1e GeV^2, i.e. %.0e of the tolerance per unit c_g L'
      % (m_inf, m_inf**4 / (16 * math.pi**2 * MBAR**2), m_inf**4 / (16 * math.pi**2 * MBAR**2) / tol))
print('Dilaton portal: lambda_Phi_s <s>^2 <= tolerance with <s>^2 = Mbar^2/xi_s  =>  lambda_Phi_s <= %.1e xi_s'
      % (tol / MBAR**2))
# Agravity's own estimate (1403.4226 eq. (61), induced Mbar; eq. (58), fundamental Mbar; B_literature l.121-124):
#   delta m^2 ~ (xi_Phi l Mbar^2/(16 pi^2)) [5 f2^4 + f0^4 (1 + 6 xi_s)(1 + 6 xi_Phi)]   (induced, eq. (61))
#   delta m^2 ~ (xi_Phi l Mbar^2/(16 pi^2)) [5 f2^4 + f0^4 (1 + 6 xi_Phi)]               (fundamental, eq. (58))
# Run 4 (20 Oct, after the referee's M4): runs 1-3 kept only the 5 f2^4 (spin-2) term. At f0 = f2 = f the scalaron term
# is f^4 (1 + 6 xi_s)(1 + 6 xi_Phi): it GROWS with xi_s at fixed f (the earlier comment "small when xi_S is large" held
# only at fixed scalaron mass). For xi_Phi < 0 the f2 term makes delta m^2 negative; the GW tolerance is for a positive
# mass, so a negative one is compared with the GW depth: |delta m^2| rho*^2/2 against |V_GW| = 8.0e-6 mu0^4 (T2,
# kappa_ref; rho* = 0.1538 mu0), i.e. |delta m^2| <= 2 x 8.0e-6/0.1538^2 mu0^2 = 6.8e-4 mu0^2.
print('Agravity eqs. (61)/(58) at f0 = f2 = f, both terms: f_max and M2_max = f_max Mbar/sqrt2')
print('%-8s %-5s %-22s %-22s %-22s %-22s' % ('xi_Phi', 'l', 'fundamental Mbar', 'induced xi_s = 0.1',
                                              'induced xi_s = 1', 'induced xi_s = 10'))
allf = []
for xiP in [0.01, 0.1, 1.0]:
    for ell in [1.0, 10.0]:
        cells = []
        for brack in [5 + (1 + 6 * xiP)] + [5 + (1 + 6 * xs) * (1 + 6 * xiP) for xs in (0.1, 1.0, 10.0)]:
            fmax = (16 * math.pi**2 * tol / (xiP * ell * MBAR**2 * brack))**0.25
            allf.append(fmax)
            cells.append('f<%.1e M2<%.1e' % (fmax, fmax * MBAR / math.sqrt(2)))
        print('%-8g %-5g %-22s %-22s %-22s %-22s' % (xiP, ell, *cells))
print('range over the table: f_max = %.1e to %.1e (M2_max = %.1e to %.1e GeV)'
      % (min(allf), max(allf), min(allf) * MBAR / math.sqrt(2), max(allf) * MBAR / math.sqrt(2)))
tol_neg = 2 * 8.0e-6 / 0.1538**2 * LAMBDA_MU0**2
for fv, ell in [(0.01, 1.0), (0.01, 10.0)]:
    dm2 = (-1.0 / 6) * ell * MBAR**2 / (16 * math.pi**2) * fv**4 * 5     # xi_Phi = -1/6 (conformal): scalaron term drops
    print('sign rule: xi_Phi = -1/6 (conformal, agravity sign), f = %g, l = %g: delta m^2 = %.2e GeV^2 (negative);'
          ' |delta m^2|/(depth bound %.2e) = %.2f' % (fv, ell, dm2, tol_neg, abs(dm2) / tol_neg))

# ------------------------------------------------------------------------------------------------------------------
hdr('S13. Einstein-frame flatness when a field induces the Planck mass (agravity eqs. (42)-(44))')
t = sp.symbols('t')
lam_t = sp.Function('lam')(t)
xi_t = sp.Function('xi')(t)
VE = lam_t / (4 * xi_t**2)            # V_E = Mbar^4 lambda/(4 xi^2), t = ln(field)
dVE = sp.diff(VE, t)
print('dV_E/dt (units Mbar^4) =', sp.simplify(dVE))
print('at lambda = 0 this is beta_lambda/(4 xi^2): a Minkowski vacuum needs lambda = beta_lambda = 0 at the vev (a double')
print('zero), and a minimum needs d beta_lambda/dt > 0. A Gildener-Weinberg crossing (lambda = 0 with beta = 2B > 0) is not')
print('a stationary point of V_E when the same field induces Mbar: V_E falls monotonically toward smaller fields.')
print('GW test at kappa_ref (T2): 2B = 0.0572 at the crossing (vacuum_gw NOTE l.218, version of 01:29 on 20 Oct), so B != 0.')
print('Premises of this closure: (i) the field is the only source of Mbar (no fundamental EH term, no other xi-coupled')
print('field); (ii) a Minkowski vacuum; (iii) classical scale invariance elsewhere. xi running drops out at lambda = 0, and')
print('the gravitational terms in beta_lambda at lambda = 0, (xi^2/2)(5 f2^4 + f0^4 (1+6xi)^2), are >= 0, so they cannot cancel 2B.')
print('A xi = 0 sector of constant energy C would restore the flat-space GW condition only for C = beta rho*^4/16 > 0,')
print('and a classically scale-invariant sector has no stationary point with V > 0. The escape is a second xi-coupled field.')

# ------------------------------------------------------------------------------------------------------------------
hdr('S14. Route QG-I numbers (ABP 2005.10293 eq. (7.3): r = 24/(N^2 (2 + alpha)), n_T = -3/(N^2 (2 + alpha)), alpha = m_phi^2/m_chi^2)')
for Nv in [50, 55, 60]:
    print('   N = %d: R6 with a fundamental EH term (alpha = 1): r = %.3e, n_T = %.2e, n_s = %.4f;  Starobinsky 12/N^2 = %.3e'
          % (Nv, 24 / (Nv**2 * 3), -3 / (Nv**2 * 3), 1 - 2 / Nv, 12 / Nv**2))
print('Scale-free variant with a light dilaton (S3b): alpha = 1 + 6 xi_s (single-field formula used only as an indication):')
for xs in [0.1, 1.0, 2.5, 10.0, 300.0]:
    al = 1 + 6 * xs
    print('   xi_s = %-6g alpha = %-7g r(N=55) = %.2e   ABP bound m_chi > m_phi/4 (alpha < 16): %s'
          % (xs, al, 24 / (55**2 * (2 + al)), 'holds' if al < 16 else 'VIOLATED'))
print('In terms of n_s = 1 - 2/N: R6 gives r = 2 (1 - n_s)^2, Starobinsky 3 (1 - n_s)^2; the difference (1 - n_s)^2 = 4/N^2.')
for Nv in [50, 55, 60]:
    print('   N = %d: r(R6) - r(Starobinsky) = %.2e; a 3-sigma separation needs sigma(r) <~ %.1e' % (Nv, 4 / Nv**2, 4 / Nv**2 / 3))
print('Data (B_literature B7): r < 0.036 (BK18); n_s: P-ACT-LB 0.9743 +- 0.0034 (2503.14452 abstract: 0.974 +- 0.003),')
print('CMB-SPA 0.9679 +- 0.0033 (2506.20707 v2 Table 1). Pulls below are naive 1D Gaussian pulls, not the 2D likelihood.')
for lab, ns0, sig in [('P-ACT-LB', 0.9743, 0.0034), ('P-ACT', 0.9709, 0.0038), ('CMB-SPA', 0.9679, 0.0033)]:
    print('   %-8s naive pull of n_s = 1 - 2/N: N=50 %.1f, N=55 %.1f, N=60 %.1f sigma'
          % (lab, (ns0 - (1 - 2 / 50)) / sig, (ns0 - (1 - 2 / 55)) / sig, (ns0 - (1 - 2 / 60)) / sig))

# ------------------------------------------------------------------------------------------------------------------
hdr('S11. Reheating by scalaron decay (route QG-I history check; textbook estimate, not a record number)')
# Gamma(scalaron -> 4 real Higgs components) = (1 + 6 xi_H)^2 m^3/(48 pi Mbar^2) in the convention where xi = -1/6 is
# conformal (Gorbunov-Panin type estimate); T_RH = (90/(pi^2 g*))^(1/4) sqrt(Gamma Mbar), g* = 106.75.
gstar = 106.75
for xiH in [0.0, 1.0, 10.0, 34.0, 120.0]:
    Gam = (1 + 6 * xiH)**2 * m_inf**3 / (48 * math.pi * MBAR**2)
    TRH = (90 / (math.pi**2 * gstar))**0.25 * math.sqrt(Gam * MBAR)
    print('   xi_H = %-6g  Gamma = %.2e GeV  T_RH ~ %.1e GeV' % (xiH, Gam, TRH))
print('Record histories: H2 has T_RH = 1e12 GeV; H1 starts thermal at T_g = 3.48e12 GeV (testBAU l.115-117, 262-267).')
print('At the conformal value xi_H = -1/6 (agravity sign) the tree-level decay vanishes; T_RH then falls far below 5e9 GeV.')
# Run 4 (referee S4): the record's no-restoration criterion, T_max = c (T_RH^2 H M_Pl)^(1/4), c = 0.449 (TCS l.355-365),
# against T_c ~ m_R = 4.52e13 GeV (TCS l.92), with H at the end of inflation; and the inflationary mass 2H^2 of a
# conformally coupled PS scalar against the GW tolerance (5.0e-4 mu0^2) and TCS's H < M_s/2 (M_s = 7.2e13 GeV, the GW
# radial curvature 5.4e-3 mu0^2).
H_plateau = m_inf / 2
H_end = 8.4e12
c_tm = (3 / 8)**0.4 * (40 / math.pi**2)**0.125 * gstar**-0.125
print('c = %.3f; H on the plateau = m_phi/2 = %.2e GeV; H_end ~ %.1e GeV (referee rc1 R8)' % (c_tm, H_plateau, H_end))
for TRH in [1e12, 3.6e12]:
    Tmax = c_tm * (TRH**2 * H_end * MBAR)**0.25
    print('   T_RH = %.1e GeV: T_max = %.2e GeV = %.2f m_R' % (TRH, Tmax, Tmax / 4.52e13))
print('   2 H^2 (plateau) / GW tolerance = %.2f; H/(M_s/2) = %.2f' % (2 * H_plateau**2 / tol, H_plateau / (7.2e13 / 2)))

# ------------------------------------------------------------------------------------------------------------------
hdr('S7. Route D numbers: the PS-breaking field as the source of the Planck mass')
for lab, rho in [('T2 at kappa_ref', 0.1538 * LAMBDA_MU0), ('T1 at kappa_ref', 0.2949 * LAMBDA_MU0)]:
    print('%s: rho* = %.3e GeV -> xi_PS ~ Mbar^2/rho*^2 = %.2e (factor-2 normalisation ambiguity)'
          % (lab, rho, (MBAR / rho)**2))
print('Gravitational term in the PS quartic running: for one real scalar (lambda phi^4/4!) agravity eq. (23) gives')
print('(4 pi)^2 dlambda/dln mu > 3 xi^2 [5 f2^4 + f0^4 (1 + 6 xi)^2] ~ 108 xi^4 f^4 at large xi (B_literature l.110-111).')
print('Against the matter running 16 pi^2 dQ_D5/dt ~ 10 (vacuum_gw GW_FROZEN R7), keeping it below 10 % needs')
print('f <~ (1/(108 xi^4))^(1/4) (normalisations between Q and lambda differ by O(1); a fourth root absorbs them):')
for xv in [7.1e7, 2.6e8]:
    fmax = (1.0 / (108 * xv**4))**0.25
    print('   xi = %.1e: f <~ %.1e, M2 = f Mbar/sqrt2 <~ %.1e GeV, m0 = M2 sqrt(1 + 6 xi) ~ %.1e GeV'
          % (xv, fmax, fmax * MBAR / math.sqrt(2), fmax * MBAR / math.sqrt(2) * math.sqrt(1 + 6 * xv)))
