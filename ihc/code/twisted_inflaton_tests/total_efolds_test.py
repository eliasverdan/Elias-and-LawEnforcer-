"""How many e-folds does the RP^4 creation event give?  (step 1 of the twist / large-scale-power test)

The twist forces the inflaton to vanish on the RP^4 saddle (paper 1; paper 3, Prop. 2): the universe is created
with Phi = 0, at the top of the hill U = U0 (1 - 6 eta sinh^2(phi/sqrt6))^2 (M_P = 1, canonical phi). Near the top
U ~ U0 (1 - 2 eta phi^2): the field leaves the top by quantum diffusion. Per e-fold:
    classical drift   dphi/dN = -U'/U ~ 4 eta phi,       quantum kick   H/(2 pi),   H^2 = U0/3,
so the region |phi| < phi_q = H/(8 pi eta) inflates eternally (kicks win). Every observable region leaves it at
phi ~ phi_q and then inflates classically for N_cl(phi_q) e-folds (exact potential below). Stochastic spread
adds e-folds, never removes them, so N_cl(phi_q) is a lower bound on the total for every observer.

The curvature (and the throat, the one RP^3 slice; later slices are S^3) is visible only if the curvature radius is not far beyond
today's horizon, i.e. if the total exceeds the e-folds since the largest observable scale left the horizon by at
most a few. The largest scale (k ~ a0 H0) left about ln(0.05 / 2.3e-4) = 5.4 e-folds before the pivot, so the
threshold is N_total ~ N* + 5.4 + O(1) ~ 57 (N* = 50.0 conformal, 51.2 window).
Planck's curvature bound |Omega_k| < 2e-3 corresponds to N_total - N_threshold > ~3.
"""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

U0, s6 = 1.30e-10, np.sqrt(6)
H = np.sqrt(U0 / 3)
print(f"H = {H:.2e} M_P = {H * 2.435e18:.2e} GeV, quantum kick per e-fold H/2pi = {H / (2 * np.pi):.2e} M_P\n")
print(f"{'eta':>8}{'phi_q':>11}{'phi_end':>10}{'phi_*(N*=50)':>14}{'N_cl from phi_q':>17}{'beyond threshold':>18}{'curvature radius / horizon':>28}")
for eta in [1e-5, 3e-5, 1e-4, 3e-4, 1e-3, 2e-3]:
    U = lambda p: U0 * (1 - 6 * eta * np.sinh(p / s6) ** 2) ** 2
    dU = lambda p: U0 * 2 * (1 - 6 * eta * np.sinh(p / s6) ** 2) * (-12 * eta * np.sinh(p / s6) * np.cosh(p / s6) / s6)
    pv = s6 * np.arcsinh(1 / np.sqrt(6 * eta))
    eps = lambda p: 0.5 * (dU(p) / U(p)) ** 2
    p_end = brentq(lambda p: eps(p) - 1, 1e-8, pv - 1e-9)
    Nof = lambda p0: quad(lambda p: -U(p) / dU(p), p0, p_end, limit=1000)[0]
    phi_q = H / (8 * np.pi * eta)
    Ncl = Nof(phi_q)
    p_star = brentq(lambda p0: Nof(p0) - 50.0, 1e-12, p_end - 1e-9)
    excess = Ncl - 57
    ratio = f"e^{excess:.0f}" if excess < 700 else f"e^{excess:.3g}"
    print(f"{eta:>8.0e}{phi_q:>11.2e}{p_end:>10.2f}{p_star:>14.3f}{Ncl:>17.0f}{excess:>18.0f}{ratio:>28}")
print("""
Reading.
 * The twist puts the universe at the top of the hill, so inflation is eternal there and every observable region
   then rolls down classically for at least 1,200 (eta = 2e-3) to 110,000 (eta = 1e-5) e-folds (about (1/4 eta) ln(phi_*/phi_q)),
   against about 57 needed to see the curvature. The flatness of the plateau (small eta) that gives n_s and r also
   guarantees this.
 * Consequence: the curvature radius of the S^3 slices lies at least e^1000 beyond today's horizon. The
   identification acts on a slice only at the throat (it maps the slice at t to the one at -t), so it leaves no
   imprint on the largest observable scales: Omega_k = 0 to any measurable precision, no topology signal. The low-l deficit is not explained by the twist.
 * This is a prediction, not a gap: a detected Omega_k != 0 or a topology signal would count
   against the framework.
""")
