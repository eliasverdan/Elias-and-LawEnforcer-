"""Referee check r3 (outside search, sec. 1 T1 and sec. 3.2). Arithmetic only.

(a) e-folds: ln 12, ln 22; W1's one-loop pole t_pole = 8 pi^2 / ((n + 8) lambda_N) for n = 128 (W1, B2) and n = 248
    (GL-W, B2 + Sigma); the hierarchy that readmission would need at the GL-W strong limit; the product-form
    start-scale ceiling (cone/K2 B, about 4e16 GeV) against 12-22 times the GL-W window.
(b) The static sign of an integrated-out sector coupled linearly to a source J:
    - heavy real scalar, L = -1/2 (d phi)^2 - 1/2 M^2 phi^2 + g phi J  ->  V = -g^2 J^2 / (2 M^2)   (concave);
    - Proca vector coupled to a static charge density rho, A_0 a constraint  ->  V = +g^2 rho^2 / (2 M^2)  (convex);
    - a composite portal of dimension 2 (O = phi^2/2 of a free scalar of mass m): the zero-momentum susceptibility
      chi = int d^4k_E/(2 pi)^4 1/(k^2 + m^2)^2 is log-divergent. Cutoff: chi = (ln(1 + L^2/m^2) - L^2/(L^2 + m^2))/(16 pi^2)
      > 0; MS-bar: chi = ln(mu^2/m^2)/(16 pi^2), negative for mu < m. V = -g^2 chi J^2 / 2 changes sign with the scheme.
"""
import numpy as np

print("(a) e-folds")
print("  ln 12 = %.4f, ln 22 = %.4f" % (np.log(12), np.log(22)))
for n in (128, 248):
    for lam in (0.62, 1.0):
        t = 8 * np.pi ** 2 / ((n + 8) * lam)
        print("  n = %3d, lambda_N = %.2f: one-loop pole %.3f e-folds above (factor %.2f)" % (n, lam, t, np.exp(t)))
lo, hi = 28.9, 33.7  # GL-W strong-limit Lambda_b / M_WR (B2 + Sigma)
print("  GL-W strong limit Lambda_b/M_WR = %.1f-%.1f; readmission x12-22 needs %.0f-%.0f (B2 strong limit: 163-201)" % (
    lo, hi, 12 * lo, 22 * hi))
print("  12-22 x the GL-W window 1.52-2.52e15 GeV = %.2e - %.2e GeV (product-form ceiling ~4e16 GeV)" % (
    12 * 1.52e15, 22 * 2.52e15))

print("(b) static signs (g = 1, M = 1, J = rho = 1)")
print("  heavy scalar exchange: V = %+.3f (concave in J)" % (-0.5))
print("  Proca A_0 exchange with a charge density: V = %+.3f (convex, the Coulomb / D-term sign)" % (+0.5))
m = 1.0
for L in (3.0, 10.0, 100.0):
    chi = (np.log(1 + L ** 2 / m ** 2) - L ** 2 / (L ** 2 + m ** 2)) / (16 * np.pi ** 2)
    print("  dimension-2 portal, cutoff L/m = %6.1f: chi = %+.5f -> V = %+.5f" % (L, chi, -0.5 * chi))
for mu in (0.3, 1.0, 3.0):
    chi = np.log(mu ** 2 / m ** 2) / (16 * np.pi ** 2)
    print("  dimension-2 portal, MS-bar mu/m = %4.1f: chi = %+.5f -> V = %+.5f" % (mu, chi, -0.5 * chi))
# numerical check of the cutoff formula
from scipy.integrate import quad
for L in (3.0, 10.0):
    val, _ = quad(lambda k: k ** 3 / (k ** 2 + m ** 2) ** 2, 0, L)
    print("  check L/m = %.0f: (2 pi^2/(2 pi)^4) int k^3/(k^2+m^2)^2 = %.6f vs formula %.6f" % (
        L, 2 * np.pi ** 2 / (2 * np.pi) ** 4 * val, (np.log(1 + L ** 2) - L ** 2 / (L ** 2 + 1)) / (16 * np.pi ** 2)))
