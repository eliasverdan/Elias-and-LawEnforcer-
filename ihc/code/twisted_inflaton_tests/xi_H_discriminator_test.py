"""Window (xi_H ~ -0.3 to -0.5) or conformal (xi_H = -1/6)?  Three discriminators.

A. Quantum stability of the choice. One-loop running of xi_H on the SM couplings (as in
   higgs_xi_robustness_test.py): 16 pi^2 d(xi + 1/6)/d ln mu = (xi + 1/6)(12 lambda + 6 y_t^2 - 9/2 g2^2 - 3/2 g1^2).
   A rule that fixes xi_H must say at which scale unless its value is a fixed point.
B. The CMB data. Gaussian approximation to each full-covariance n_s profile (cmb_full_covariance/summary.json):
   delta chi^2 between n_s = 0.9624 (window; paper 3's point) and 0.9615 (conformal with N1 reheating).
C. A later-universe signature: the reheating temperature sets the frequency above which the primordial
   gravitational-wave background is suppressed (modes that re-entered during the matter-like reheating era).
   f_rh = 2.65e-8 Hz x T_rh/GeV (g* = 106.75), Omega_GW on the plateau ~ Omega_r P_t / 24 x (g* factor ~0.39).
"""
import json, os, runpy, numpy as np
from scipy.integrate import quad

g = runpy.run_path('higgs_xi_robustness_test.py', run_name='lib')
s, _ = g['couplings_at'](1e13)
def gam(lnmu):
    g1, g2, g3, yt, lam = s.sol(lnmu)
    return (12 * lam + 6 * yt ** 2 - 4.5 * g2 ** 2 - 1.5 * g1 ** 2) / (16 * np.pi ** 2)
def R(mu1, mu2): return np.exp(quad(gam, np.log(mu1), np.log(mu2), limit=200)[0])
def run_xi(xi, mu1, mu2): return -1 / 6 + (xi + 1 / 6) * R(mu1, mu2)

print("=" * 100)
print("A. Is the value stable under running?")
print("=" * 100)
MU_INF = 1e13
print("  'Minimal coupling' xi_H = 0, imposed at different scales, seen at the inflation scale (1e13 GeV):")
for mu0, lab in [(172.57, 'm_t'), (1e6, '1e6 GeV'), (1e10, '1e10 GeV'), (1e13, '1e13 GeV'), (2.4e18, 'M_P')]:
    print(f"    xi_H = 0 at {lab:<9} ->  xi_H(1e13) = {run_xi(0.0, mu0, MU_INF):+.4f},"
          f"  xi_H(m_t) = {run_xi(0.0, mu0, 172.57):+.4f}")
print("  Window values (defined at 1e13 GeV) at other scales:")
for xi in (-0.3, -0.4, -0.5):
    print(f"    xi_H = {xi:+.2f} at 1e13 ->  {run_xi(xi, MU_INF, 172.57):+.3f} at m_t, {run_xi(xi, MU_INF, 2.4e18):+.3f} at M_P")
print(f"  Conformal: xi_H = -1/6 at any scale -> {run_xi(-1/6, 172.57, 2.4e18):+.6f} at M_P (fixed point)")
print("  Why: at -1/6 the Higgs action has no omega and is the Riemannian conformal scalar (conformal_higgs_N1_test A);")
print("  SM loops then cannot generate an omega coupling (nothing in the SM sector couples to omega). It is broken only")
print("  through the N1 portal (y ~ M1/Phi_v ~ 1e-8 times a neutrino Yukawa, two loops) and at high loop order in pure")
print("  scalar theory (Collins 1976), both negligible. Minimal coupling and the window are not fixed points.\n")

print("=" * 100)
print("B. What the CMB data say about n_s = 0.9624 versus 0.9615")
print("=" * 100)
S = json.load(open(os.path.join('..', 'cmb_full_covariance', 'summary.json')))
names = {'PR4': 'Planck PR4', 'ACT': 'ACT DR6', 'PR4_DESI': 'PR4 + DESI DR2', 'PR4A_DESI': 'PR4 + ACT lens + DESI',
         'PACT': 'P-ACT', 'PACT_LB': 'P-ACT + DESI DR2'}
print(f"  {'data':<24}{'n_s (data)':>18}{'pull 0.9624':>13}{'pull 0.9615':>13}{'dchi2 (conf - win)':>21}")
for k, lab in names.items():
    d = S[k]; m, sd = d['profile_ns'], d['profile_sigma']
    p1, p2 = (m - 0.9624) / sd, (m - 0.9615) / sd
    print(f"  {lab:<24}{m:>11.4f} +- {sd:.4f}{p1:>10.1f}sig{p2:>10.1f}sig{p2 ** 2 - p1 ** 2:>18.2f}")
print("  Future: Simons Observatory sigma(n_s) ~ 0.002 and LiteBIRD + SO ~ 0.0015 separate the two by < 0.6 sigma.\n")

print("=" * 100)
print("C. The gravitational-wave break frequency")
print("=" * 100)
Om_r, Pt = 9.1e-5, 0.0041 * 2.1e-9
Om_gw = Om_r * Pt / 24 * 0.39
for lab, T in [('window xi_H = -0.3', 4.1e9), ('window xi_H = -1/3 (paper 3)', 5.13e9), ('window xi_H = -0.5', 1.03e10),
               ('conformal + N1 (kappa 1 - 0.1)', 7.7e7), ('', 2.4e8), ('conformal + anomaly', 1.9e8)]:
    print(f"  {lab:<32} T_rh = {T:.1e} GeV  ->  f_rh = {2.65e-8 * T:7.1f} Hz")
print(f"  Plateau Omega_GW ~ {Om_gw:.0e} below f_rh, falling as ~f^-2 above it. DECIGO/BBO-class detectors (0.1-10 Hz,")
print("  design Omega ~ 1e-17 to 1e-18; ultimate DECIGO ~ 1e-20) would see the plateau, and in the conformal case the")
print("  break inside their band; in the window it lies at ~100-300 Hz, above it (and below Einstein Telescope's reach).")
print("""
Reading.
 * Theory: only xi_H = -1/6 is a statement that holds at every scale. 'Minimal coupling' needs a scale (xi_H = 0 at
   m_t is +0.03 at 1e13 GeV) and the window is a range read off from stability, not a value of any principle.
   A rule that fixes xi_H without reference to a scale can only give the conformal value.
 * Data: the CMB prefers the window's n_s mildly, by delta chi^2 = 0.1 (Planck) to 1-2 (with ACT and DESI).
   This is the same direction as the framework's existing n_s tension, and it is not decisive.
 * Test: n_s alone cannot separate them in the next decade; the gravitational-wave break frequency can, in principle,
   with a DECIGO-class mission (a few Hz for the conformal case, ~100 Hz or more for the window).
""")
