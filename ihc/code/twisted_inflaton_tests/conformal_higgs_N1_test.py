"""The conformal Higgs (xi_H = -1/6) examined further: what it does to the Weyl vector, the dark matter and reheating.

Conventions (notes/weyl_note_2026-10-03.md): R~ = R - 3 div(omega) - (3/2) omega^2, D = d - omega/2 on weight -1
scalars, L > (1/2) c X^2 R~ - (1/2) (D X)^2 for a scalar X with R~-coupling c (inflaton: c = eta; Higgs: c = xi_H in
paper 3's convention, conformal value -1/6, inflaton width ~ (1 + 6 xi_H)^2).

A. Symbolic: the omega-dependent part of (1/2) c X^2 R~ - (1/2)(D X)^2, after integrating by parts, for any c.
B. Consequence for the dark matter: kinetic mixing omega_{mu nu} B^{mu nu} under the gauged reflection.
C. Reheating at xi_H = -1/6 when N1's mass comes from Phi_v (paper 4, Section 8): phi -> N1 N1 -> SM, with the
   baryon asymmetry fixing M1, and with or without the trace-anomaly channel (regulator dependent).
D. Higgs safety at xi_H = -1/6 with that width (the mode evolution of higgs_window_refined.py).
"""
import runpy, numpy as np, sympy as sp
from scipy.optimize import brentq

print("=" * 100)
print("A. Weyl-vector couplings of a scalar with R~-coupling c")
print("=" * 100)
c, X2, dX2, wdX, w2, divw = sp.symbols('c X2 dX2 wdX w2 divw')
# monomials: X2 = X^2, dX2 = (dX)^2, wdX = omega.X dX, w2 = omega^2, divw = div(omega)
# (D X)^2 = (dX - omega X/2)^2 = dX2 - wdX + w2 X2/4
# L = (1/2) c X^2 (R - 3 div(omega) - (3/2) omega^2) - (1/2)(dX2 - wdX + omega^2 X^2/4);
# integrate by parts: X^2 div(omega) -> -omega.d(X^2) = -2 wdX
Lw = sp.expand(sp.Rational(1, 2) * c * (-3) * (-2 * wdX) + sp.Rational(1, 2) * wdX)       # linear in omega
Lww = sp.expand(sp.Rational(1, 2) * c * X2 * (-sp.Rational(3, 2) * w2) - sp.Rational(1, 2) * w2 * X2 / 4)  # quadratic
print("  linear:    ", sp.factor(Lw), "   (wdX = omega . X dX = omega . d(X^2)/2: a pure gradient current)")
print("  quadratic: ", sp.factor(Lww))
print("  Both are proportional to (6c + 1). At c = -1/6 the scalar does not couple to omega at all, and")
print("  (1/2)(-1/6) X^2 R - (1/2)(dX)^2 is the Riemannian conformally coupled scalar.")
print("  Inflaton: c = eta, couples with (1 + 6 eta). Higgs: c = xi_H, couples with (1 + 6 xi_H): the same factor as")
print("  its decay amplitude. Fermions and gauge fields never couple to omega (Weyl geometry, 4D).")
print("  => At xi_H = -1/6 the whole Standard Model is blind to the Weyl vector; at any other value the Higgs is the")
print("     only SM field that sees it, and only through a gradient current (plus omega^2 |H|^2).\n")

print("=" * 100)
print("B. Dark-matter stability does not depend on xi_H")
print("=" * 100)
print("  * For every xi_H the Higgs couples to omega linearly only through omega . d|H|^2 (A): on shell eps.p = 0,")
print("    so it cannot make omega decay, at any order (as in dm_note D1). xi_H changes only the strength (1 + 6 xi_H).")
print("  * The only renormalisable decay route is kinetic mixing eps omega_{mu nu} B^{mu nu}. Under the gauged reflection")
print("    (paper 4: acts on the SM as CP): omega -> +P omega (neutral geometric 1-form, couples to the even |H|^2 and")
print("    Phi^2), B -> -P B (C-odd). So omega.B is reflection-odd: forbidden.")
print("  * With the reflection-odd Phi: (Phi/rho) omega.B is reflection-even, but it needs a field in the denominator")
print("    (dimension 5), which Principle S (dimensionless couplings, no inverse powers) excludes.")
print("  * Radiatively: every omega vertex is a gradient current or quadratic in omega, so no loop produces the")
print("    transverse omega.B two-point function.")
print("  => DM stability follows from the gauged reflection = CP (paper 4) plus Principle S, not from minimal")
print("     coupling. The dm note's 'stability rests on the same minimal-coupling rule as xi_H = 0' is too strong:")
print("     any xi_H is compatible with a stable Weyl-vector dark matter. (If the reflection acted as P instead of")
print("     CP, omega.B would be allowed: paper 4's result is what protects paper 3's dark matter.)\n")

print("=" * 100)
print("C. Reheating at xi_H = -1/6 through phi -> N1 N1 (N1 mass from Phi_v), with the asymmetry fixing M1")
print("=" * 100)
MP, m = 2.435e18, 3.2e13
gstar = 106.75
m_atm, v = 0.05e-9, 174.0
YBL_obs = 79 / 28 * 8.7e-11
G_HH0 = m ** 3 / (48 * np.pi * MP ** 2)
G_ANOM = 0.0349                                   # higgs_xi_robustness_test.log
def G_NN(M1):
    b = np.sqrt(max(1 - 4 * M1 ** 2 / m ** 2, 0.0))
    return (M1 / (np.sqrt(6) * MP)) ** 2 * m * b / (16 * np.pi)
def Trh(G): return (90 / (np.pi ** 2 * gstar)) ** 0.25 * np.sqrt(G * MP)
def Nst(G): return 51.2 + np.log(G / G_HH0) / 6
def ns(G): return 1 - 2 / (Nst(G) + 1.95)
def r(G): return 4.1e-3 * ((51.2 + 1.95) / (Nst(G) + 1.95)) ** 2
def eps_DI(M1): return 3 * M1 * m_atm / (16 * np.pi * v ** 2)
def YBL(M1, kap, anom):
    G = G_NN(M1) + (G_ANOM if anom else 0.0)
    BR = G_NN(M1) / G
    return 1.5 * BR * kap * eps_DI(M1) * Trh(G) / m, G, BR

print("  Y_BL = (3/2) BR eps T_rh / m (N1 decay out of equilibrium, M1 >> T_rh); eps = kappa eps_DI(M1).")
print("  Paper 4: the CP phase is maximal (baryon_phase_test); kappa < 1 from the light-neutrino structure.")
print(f"  {'anomaly':<9}{'kappa':>6}{'M1 [GeV]':>11}{'Gamma':>10}{'BR(NN)':>8}{'T_rh':>10}{'M1/T_rh':>9}{'N*':>7}{'n_s':>8}{'r':>9}")
rows = {}
for anom in (False, True):
    for kap in (1.0, 0.5, 0.3, 0.1):
        f = lambda lM: np.log(YBL(10 ** lM, kap, anom)[0] / YBL_obs)
        try:
            lM = brentq(f, 9, np.log10(m / 2) - 1e-6)
        except ValueError:
            print(f"  {str(anom):<9}{kap:>6.1f}   no solution below m/2"); continue
        M1 = 10 ** lM
        y, G, BR = YBL(M1, kap, anom)
        rows[(anom, kap)] = (M1, G)
        print(f"  {str(anom):<9}{kap:>6.1f}{M1:>11.2e}{G:>10.2e}{BR:>8.2f}{Trh(G):>10.2e}{M1 / Trh(G):>9.0f}"
              f"{Nst(G):>7.2f}{ns(G):>8.4f}{r(G):>9.2e}")
print("  (published point, xi_H = 0 or -1/3: Gamma = 37 GeV, N* = 51.2, n_s = 0.9624, r = 4.1e-3)")
M1a, Ga = rows[(False, 1.0)]
print(f"  Dark matter: Omega ~ T_rh at fixed q/sqrt(eta) and Omega ~ (q/sqrt eta)^-14 (dm_note), so at "
      f"T_rh = {Trh(Ga):.1e} GeV the Weyl-vector")
print(f"  mass becomes {9.3e13 * (Trh(Ga) / 5.13e9) ** (1 / 14):.1e} GeV = {9.3e13 * (Trh(Ga) / 5.13e9) ** (1 / 14) / m:.1f} m_phi"
      f" (was 9.3e13 = 2.9 m_phi); phi -> omega omega stays closed.\n")

print("=" * 100)
print("D. Higgs safety at xi_H = -1/6 with the N1 width (kappa = 1, no anomaly)")
print("=" * 100)
g = runpy.run_path('higgs_xi_robustness_test.py', run_name='lib')
g['GAM'] = lambda xi: G_HH0 * (1 + 6 * xi) ** 2 + Ga
V = g['variance'](-1 / 6)
mm = g['mt_max'](V)
mm_p = g['mt_max'](V, a3=0.1189); mm_m = g['mt_max'](V, a3=0.1171)
print(f"  Gamma = {Ga:.2e} GeV: largest safe m_t = {mm:.2f} GeV (alpha_s +-: {mm_p:.2f} / {mm_m:.2f});"
      f" pull {(172.57 - mm) / np.sqrt(0.29 ** 2 + (0.5 * abs(mm_p - mm_m)) ** 2 + 0.06 ** 2 + 0.2 ** 2):.1f} sigma")
print("""
Reading.
 * At xi_H = -1/6 the Higgs drops out of the Weyl-vector sector exactly, like every other SM field. The rule
   'the Standard Model is blind to the Weyl connection' is uniform; minimal coupling (xi_H = 0) instead makes the
   Higgs the one SM field that sees omega. Neither is derived, but the conformal rule needs no exception.
 * Dark-matter stability holds for any xi_H (B): it comes from the gauged reflection acting as CP and Principle S.
 * With the conformal Higgs the inflaton reaches the SM only through N1 (and possibly the anomaly). If N1's mass
   comes from Phi_v, as paper 4's maximal-phase result assumes, reheating and leptogenesis are one process:
   phi -> N1 N1, N1 -> l H. The observed asymmetry then fixes M1 (~7e11 GeV at the maximal eps), hence T_rh
   (~8e7 GeV), N* (49.8) and n_s (0.9614). One fewer free mass; a sharper prediction.
 * Costs: n_s drops by ~0.001 (the P-ACT tension grows by ~0.3 sigma); N1 is massless on the RP^4 saddle, the
   l-odd case of paper 4 (RP^4 survives only for some counterterms K); and the anomaly channel, if present,
   competes and pushes M1 up.
""")
