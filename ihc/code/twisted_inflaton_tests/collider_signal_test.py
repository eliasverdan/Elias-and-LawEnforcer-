"""Cosmological-collider ('clock') signals of the framework: frequencies and amplitudes.

A field of mass m ~ H during inflation leaves an oscillation ~ (k_long/k_short)^(3/2 +- i mu) in the squeezed
bispectrum of zeta, with mu = sqrt(m^2/H^2 - 9/4) (spin 0) or sqrt(m^2/H^2 - 1/4) (spin 1). Its amplitude depends on
how the field couples to the inflaton:
  * single exchange (needs a linear mixing zeta-sigma):  f_NL ~ (mixing)^2 x e^(-pi mu)
  * double exchange / loop (cubic zeta-sigma-sigma only): f_NL ~ g^3/(16 pi^2) x e^(-2 pi mu)
Paper 2, Lemma (exact decoupling): the Weyl vector splits into omega_bar (built from the scalars, gives K(Phi)) plus a
FREE massive vector, with no linear mixing with Phi at any momentum. The Higgs enters only as |H|^2. So there is no
single-exchange signal in the framework: only loops, through cubic couplings.

Cubic couplings to the canonical inflaton (M_P = 1), from paper 3's action:
  Weyl vector:  mass m^2(Phi) = q^2 (3/2 + Phi^2/4) (canonical omega_c = omega/q)  ->  (1/2) (dm^2/dphi) dphi omega_c^2
  Higgs:        cross term (Phi dPhi)(h dh)/(6 + Phi^2) = (tanh u / sqrt6) dphi . h dh  ->  derivative dphi-h-h vertex
                with coefficient tanh(u)/(2 sqrt6), plus the curvature mass -12 xi_H H^2 modulated through H(t).
Estimate (squeezed, order of magnitude): with dphi = -sqrt(2 eps) zeta (M_P = 1) and a vertex lambda dphi sigma^2
of effective strength lambda (mass dimension 1; derivative vertices count ~ one power of H per derivative),
  f_NL ~ (phidot/H^2) (lambda/H)^3 / (16 pi^2),   oscillating part x e^(-2 pi mu).
The numbers below are generous (O(1) factors set to 1); the point is the order of magnitude.
"""
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad

MPg = 2.435e18
U0, eta = 1.30e-10, 1e-3
s6 = np.sqrt(6)
def U(p): return U0 * (1 - 6 * eta * np.sinh(p / s6) ** 2) ** 2
def dU(p): return U0 * 2 * (1 - 6 * eta * np.sinh(p / s6) ** 2) * (-12 * eta * np.sinh(p / s6) * np.cosh(p / s6) / s6)
pv = s6 * np.arcsinh(1 / np.sqrt(6 * eta))
eps_sr = lambda p: 0.5 * (dU(p) / U(p)) ** 2
p_end = brentq(lambda p: eps_sr(p) - 1, 0.5, pv - 1e-6)
Nstar = 51.2
p_star = brentq(lambda p0: quad(lambda p: -U(p) / dU(p), p0, p_end, limit=500)[0] - Nstar, 1e-3, p_end - 1e-6)
H = np.sqrt(U(p_star) / 3); eps = eps_sr(p_star); u = p_star / s6; Phi = s6 * np.sinh(u)
phidot = np.sqrt(2 * eps) * H
print(f"Horizon exit of the CMB pivot (N* = {Nstar}): H* = {H * MPg:.2e} GeV, eps = {eps:.2e}, Phi* = {Phi:.1f} M_P,"
      f" Phi_v = {s6 * np.sinh(pv / s6):.1f} M_P")
print(f"  phidot/H^2 = {phidot / H ** 2:.2e}   (H/M_P = {H:.2e})\n")

def fnl(lam, mu):
    base = (phidot / H ** 2) * (lam / H) ** 3 / (16 * np.pi ** 2)
    return base, base * np.exp(-2 * np.pi * mu)

print("=== Weyl vector (the dark matter) ===")
# the dark-matter value q/sqrt(eta) = 7.6e-5 (paper 3), at this background's eta
q = 7.6e-5 * np.sqrt(eta)
m2 = q ** 2 * (1.5 + Phi ** 2 / 4)
dm2dphi = q ** 2 * Phi / 2 * np.cosh(u)             # dm^2/dPhi * dPhi/dphi, dPhi/dphi = cosh(u)
mu_w = np.sqrt(max(m2 / H ** 2 - 0.25, 0))
b, osc = fnl(dm2dphi, mu_w)
print(f"  q = {q:.2e} (q/sqrt(eta) = 7.6e-5): m/H* = {np.sqrt(m2) / H:.2f} at the CMB pivot, clock frequency mu = {mu_w:.2f} (spin 1)")
print("  NOTE: m < H when the CMB scales leave the horizon (m/H = 0.7-0.8 for any eta); m > 3H/2 only in the last")
print("  ~10 e-folds. Paper 3's 'm_omega > 3H/2 during inflation' holds only there (see the reading).")
print(f"  linear mixing with zeta: 0 exactly (paper 2, decoupling lemma)")
print(f"  cubic coupling lambda = dm^2/dphi = {dm2dphi:.2e} M_P (lambda/H = {dm2dphi / H:.1e})")
print(f"  f_NL (loop) ~ {b:.0e}, oscillating part ~ {osc:.0e}\n")

print("=== Higgs, in the stability window ===")
for xi in [-0.3, -0.4, -0.5, -0.6]:
    mH2 = -12 * xi * H ** 2
    mu_h = np.sqrt(max(mH2 / H ** 2 - 2.25, 0))
    lam_deriv = np.tanh(u) / (2 * s6) * H ** 2       # derivative vertex ~ coefficient x (one H per derivative)^2
    lam_mass = abs(12 * xi) * 2 * H ** 2 * np.sqrt(eps / 2)   # d(m_H^2)/dphi through H(t): dH/dphi = -sqrt(eps/2) H
    lam = lam_deriv + lam_mass
    b, osc = fnl(lam, mu_h)
    print(f"  xi_H = {xi:+.1f}: m_H/H* = {np.sqrt(mH2) / H:.2f}, mu = {mu_h:.2f};  lambda/H = {lam / H:.1e};  "
          f"f_NL (loop) ~ {b:.0e}, oscillating ~ {osc:.0e}")
print()
print("=== For comparison ===")
print("  Planck 2018 bounds: |f_NL| ~ 5-50 depending on shape; the best foreseeable surveys (21-cm, SPHEREx,")
print("  CMB-S4-era) reach sigma(f_NL) ~ 0.01-1. Cosmic variance of the CMB and galaxies sets a floor near 0.01.")
print("""
Reading.
 * Frequencies: in the Higgs window the Higgs has m_H/H = 1.9-2.7 (mu = 1.2-2.2), in the clock range. The Weyl
   vector has m/H ~ 0.76 when the CMB scales exit: above the spin-1 threshold H/2, so a slow clock (mu ~ 0.6).
 * Weyl vector and isocurvature: paper 3 says m_omega > 3H/2 during inflation. That is true only in the last ~10
   e-folds. The conclusion (no isocurvature) still holds, for a different reason: the vector is a free field
   (decoupling lemma), so its density on CMB scales is a quadratic, white-noise-like convolution of short modes,
   and long-wavelength longitudinal power from the light phase dilutes as matter (a^-3) once m > H, over the
   remaining 10-40 e-folds. Its abundance is unaffected: the production spectrum k^3|beta_k|^2 peaks at
   k ~ 0.1 a_end m_end and falls as ~k^1.7 to lower k (weyl_tests/dm_production_*.json).
 * The amplitudes are not observable: the decoupling lemma removes every linear mixing, so only loops remain, and
   every cubic coupling to the inflaton is of gravitational strength (lambda/H ~ H/M_P). f_NL comes out ~1e-13
   or smaller, more than ten orders of magnitude below any foreseeable survey.
 * Consequence: the framework predicts no detectable primordial non-Gaussianity of any shape from these fields;
   with single-field inflation (Maldacena's consistency relation) its squeezed f_NL is effectively zero. A
   detected cosmological-collider signal, or local f_NL of order 1, would count against it.
""")
