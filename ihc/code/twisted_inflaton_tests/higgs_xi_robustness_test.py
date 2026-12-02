"""Robustness of the xi_H decision (follow-up to higgs_xi_decision_test.py). Three checks a referee would ask for.

1. Uncertainties on the safe top mass. For each xi_H, the largest m_t with n_safe >= 17 is found by bisection
   (0.01 GeV), and recomputed with
     alpha_s(m_Z) = 0.1180 +- 0.0009 (PDG 2024), m_h = 125.20 +- 0.11 GeV (PDG 2024),
     theory: the calibration of the truncated running to Buttazzo et al. (CAL = 0.31 GeV) moved by +-0.2 GeV
       (their NNLO theory error on the stability bound is 0.15 GeV; 0.2 allows for our truncation),
     thermalisation: the 'no T' column drops the thermal mass from the safety condition only. This turned out
       NOT to be a valid check (the thermal mass acts through the mode evolution after inflation); see the note
       at the end of the log and higgs_thermalisation_test.log for the real thermalisation systematic.
   The distance to the measured m_t = 172.57 +- 0.29 GeV is quoted with all parametric and theory errors in
   quadrature, and separately with a further 0.5 GeV for the interpretation of the measured mass as the pole
   mass (the 'Monte Carlo mass' ambiguity, Hoang et al.).
2. Reheating at the conformal value. The tree-level width through the Weyl vector, Gamma_hh ~ (1 + 6 xi_H)^2,
   vanishes at xi_H = -1/6. Two channels remain:
   (i) the trace anomaly. The inflaton couples to the trace of the matter stress tensor through the conformal
       factor (Omega^2 = exp(sqrt(2/3) phi / M_P) in the eta -> 0 limit, where Gamma_hh reduces to Starobinsky's
       scalaron width). Gauge fields are classically conformal but T^mu_mu = (beta(g)/2g) F^2, so
       L = (c_i/4) phi F_i F_i with c_i = (2/sqrt6) (b_i alpha_i / 4 pi) / M_P, and
       Gamma_anom = sum_i N_i (b_i alpha_i / 4 pi)^2 m^3 / (96 pi M_P^2)      (Gamma(phi -> VV) = c^2 m^3/64 pi),
       with the SM one-loop coefficients b_3 = 7, b_2 = 19/6, b_1 = 41/6 (hypercharge) and couplings run to
       mu = m/2. All SM fields are massless during reheating (no Higgs vev), so the full b_i apply. This assumes
       the regulator does not track the inflaton; with a Weyl-covariant regulator (mu built from the field the
       Weyl vector eats) the leading anomaly coupling can vanish and the width is smaller still.
   (ii) phi -> N1 N1, if N1's mass comes from Phi_v (paper 4, Section 8; nonthermal_N_test.py):
       Gamma_NN = (M1 / sqrt6 M_P)^2 m beta / 16 pi, independent of xi_H.
   The anomaly width is added to the Higgs width at every xi_H (different final states, no interference).
3. Running of xi_H. One loop, paper 3 convention (conformal value -1/6):
       16 pi^2 d(xi_H + 1/6)/d ln mu = (xi_H + 1/6) (12 lambda + 6 y_t^2 - 9/2 g_2^2 - 3/2 g_1^2),
   integrated on the same SM running. The conformal value is a fixed point at this order.
"""
import io, os, sys, time, contextlib, numpy as np
from multiprocessing import Pool
from scipy.integrate import solve_ivp

MT_OBS, MT_ERR = 172.57, 0.29
AS, AS_ERR = 0.1180, 0.0009
MH, MH_ERR = 125.20, 0.11
CAL0, CAL_ERR = 0.31, 0.20
POLE_ERR = 0.5

# --------------------------------------------------------------- machinery from higgs_window_refined.py
src = open('higgs_window_refined.py').read().split('print("=== Higgs variance from the mode evolution')[0]
src = src.replace("Gam = 37.0 * (1 + 6 * xi) ** 2 / MPg", "Gam = GAM(xi) / MPg")
assert "GAM(xi)" in src
src = src.replace("def run_lambda(mt, mh=125.2, a3=0.1180, cal=True):\n    mt = mt - CAL if cal else mt",
                  "def run_lambda(mt, mh=125.2, a3=0.1180, cal=True, calv=None):\n    mt = mt - (CAL if calv is None else calv) if cal else mt")
assert "calv=None" in src

def GAM(xi):                     # filled in below (needs the anomaly width); placeholder so exec works
    return 37.0 * (1 + 6 * xi) ** 2
with contextlib.redirect_stdout(io.StringIO()):
    exec(src)

MPGeV, m_inf = 2.435e18, 3.2e13

# --------------------------------------------------------------- 2. anomaly width
def couplings_at(mu, mt=MT_OBS, mh=MH, a3=AS):
    mtc = mt - CAL0
    y0 = [0.35830 + 0.00011 * (mtc - 173.10), 0.64779 + 0.00004 * (mtc - 173.10),
          1.1666 + 0.00314 * (a3 - 0.1184) / 0.0007 - 0.00046 * (mtc - 173.10),
          0.93690 + 0.00556 * (mtc - 173.10) - 0.00042 * (a3 - 0.1184) / 0.0007,
          0.12604 + 0.00206 * (mh - 125.15) - 0.00004 * (mtc - 173.10)]
    s = solve_ivp(beta, (np.log(mtc), np.log(2.4e18)), y0, dense_output=True, rtol=1e-9, atol=1e-12)
    return s, s.sol(np.log(mu))

_, cpl = couplings_at(m_inf / 2)
g1, g2, g3 = cpl[:3]
alph = {'SU(3)': (g3 ** 2 / (4 * np.pi), 7.0, 8), 'SU(2)': (g2 ** 2 / (4 * np.pi), 19 / 6, 3),
        'U(1)_Y': (g1 ** 2 / (4 * np.pi), 41 / 6, 1)}
unit = m_inf ** 3 / (96 * np.pi * MPGeV ** 2)
G_ANOM = sum(N * (b * a / (4 * np.pi)) ** 2 for a, b, N in alph.values()) * unit
G_HH0 = (m_inf ** 3 / (48 * np.pi * MPGeV ** 2))          # = 37 GeV at xi_H = 0

def GAM(xi):
    return G_HH0 * (1 + 6 * xi) ** 2 + G_ANOM

gstar = 106.75
def Trh(G): return (90 / (np.pi ** 2 * gstar)) ** 0.25 * np.sqrt(G * MPGeV)
def Nstar(G): return 51.2 + np.log(G / G_HH0) / 6
def ns(G): return 1 - 2 / (Nstar(G) + 1.95)
def G_NN(M1):
    b = np.sqrt(max(1 - 4 * M1 ** 2 / m_inf ** 2, 0.0))
    return (M1 / (np.sqrt(6) * MPGeV)) ** 2 * m_inf * b / (16 * np.pi)

# --------------------------------------------------------------- 1. safe top mass with uncertainties
XIS = [0.0, -0.06, -0.15, -1 / 6, -0.30, -1 / 3, -0.40, -0.50, -0.60, -0.70]
CACHE = 'higgs_xi_robustness_cache.npz'

def variance(xi):
    t, sig2, Hs, Ts, M2, H_end, P_end, xs = mode_variance(xi)
    w = max(int(2 * np.pi / mphi / (t[1] - t[0])), 1)
    avg = np.array([M2[max(0, i - w // 2): i + w // 2 + 1].mean() for i in range(len(M2))])
    return np.sqrt(sig2), Hs, Ts, avg

def mt_max(V, a3=AS, mh=MH, calv=CAL0, thermal=True, need=17.0, lo=169.0, hi=174.5):
    sig, Hs, Ts, avg = V
    Tuse = Ts if thermal else 0 * Ts
    f = lambda mt: n_safe_run(sig, Hs, Tuse, avg, run_lambda(mt, mh, a3, calv=calv)) - need
    if f(lo) < 0: return -np.inf
    if f(hi) >= 0: return np.inf
    while hi - lo > 0.01:
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if f(mid) >= 0 else (lo, mid)
    return lo

def analyse(xi):
    V = variance(xi)
    r = {'c': mt_max(V)}
    r['as+'], r['as-'] = mt_max(V, a3=AS + AS_ERR), mt_max(V, a3=AS - AS_ERR)
    r['mh+'], r['mh-'] = mt_max(V, mh=MH + MH_ERR), mt_max(V, mh=MH - MH_ERR)
    r['th+'], r['th-'] = mt_max(V, calv=CAL0 + CAL_ERR), mt_max(V, calv=CAL0 - CAL_ERR)
    r['noT'] = mt_max(V, thermal=False)
    return xi, r

if __name__ == '__main__':
    print("=" * 110)
    print("2. Reheating at the conformal value")
    print("=" * 110)
    for k, (a, b, N) in alph.items():
        print(f"  {k:<7} alpha(m/2) = {a:.4f}, b = {b:.3f}, N = {N}: width {N * (b * a / (4 * np.pi)) ** 2 * unit:.2e} GeV")
    print(f"  Gamma_anom = {G_ANOM:.3f} GeV  (Higgs channel at xi_H = 0: {G_HH0:.1f} GeV; ratio {G_ANOM / G_HH0:.1e})")
    print(f"  xi_H = -1/6, anomaly only:   T_rh = {Trh(G_ANOM):.2e} GeV, N* = {Nstar(G_ANOM):.2f}, n_s = {ns(G_ANOM):.4f}"
          f"  (paper 3's estimate: N* ~ 49.8)")
    print(f"     shift of n_s from the published 0.9624: {ns(G_ANOM) - 0.9624:+.4f}; thermal leptogenesis margin"
          f" ~ {Trh(G_ANOM) / 4.6e9:.2f} (scaled from T_rh, needs >= 1)")
    for M1 in [3e12, 5e12, 1e13]:
        G = G_ANOM + G_NN(M1)
        print(f"  xi_H = -1/6 with phi -> N1 N1 (M1 = {M1:.0e}, mass from Phi_v): Gamma_NN = {G_NN(M1):.2f} GeV,"
              f" BR(NN) = {G_NN(M1) / G:.2f}, T_rh = {Trh(G):.1e}, N* = {Nstar(G):.2f}, n_s = {ns(G):.4f}")
    print("  The anomaly coupling assumes a regulator that does not track the inflaton; a Weyl-covariant regulator can")
    print("  remove it, leaving the conformal point with no reheating unless N1 couples to Phi.\n")

    print("=" * 110)
    print("3. Running of xi_H (one loop, conformal value -1/6 is a fixed point)")
    print("=" * 110)
    s, _ = couplings_at(m_inf)
    def gam(lnmu):
        g1, g2, g3, yt, lam = s.sol(lnmu)
        return (12 * lam + 6 * yt ** 2 - 4.5 * g2 ** 2 - 1.5 * g1 ** 2) / (16 * np.pi ** 2)
    from scipy.integrate import quad
    def R(mu1, mu2): return np.exp(quad(gam, np.log(mu1), np.log(mu2), limit=200)[0])
    print("  (xi_H + 1/6) at mu2 / (xi_H + 1/6) at mu1:")
    for mu1, mu2, lab in [(MT_OBS, 1e13, 'm_t -> 1e13 GeV (electroweak to inflation)'),
                          (1e10, 3e13, '1e10 -> 3e13 GeV (Higgs field values and inflaton mass after inflation)'),
                          (1e11, 1e13, '1e11 -> 1e13 GeV'), (1e13, 2.4e18, '1e13 GeV -> M_P')]:
        print(f"    {lab:<75} {R(mu1, mu2):.3f}")
    Rew = R(MT_OBS, 1e13)
    for xi_inf in [-0.30, -1 / 3, -0.40, -0.50, -0.60]:
        print(f"    xi_H = {xi_inf:+.3f} at 1e13 GeV  <->  {-1 / 6 + (xi_inf + 1 / 6) / Rew:+.3f} at m_t")
    print()

    print("=" * 110)
    print("1. Largest safe top mass (n_safe >= 17), with uncertainties")
    print("=" * 110)
    t0 = time.time()
    with Pool(2) as pool:
        res = dict(pool.map(analyse, XIS))
    print(f"  (computed in {(time.time() - t0) / 60:.0f} min)")
    hdr = (f"  {'xi_H':>7}{'Gamma':>9}{'m_t max':>9}{'d(as)':>8}{'d(mh)':>8}{'d(th)':>8}{'sig_tot':>9}"
           f"{'pull':>7}{'pull+pole':>11}{'no T: m_t max':>15}{'pull':>7}")
    print(hdr)
    for xi in XIS:
        r = res[xi]
        c = r['c']
        da = 0.5 * abs(r['as+'] - r['as-']); dm = 0.5 * abs(r['mh+'] - r['mh-']); dt = 0.5 * abs(r['th+'] - r['th-'])
        st = np.sqrt(MT_ERR ** 2 + da ** 2 + dm ** 2 + dt ** 2)
        sp = np.sqrt(st ** 2 + POLE_ERR ** 2)
        pull = (MT_OBS - c) / st; pullp = (MT_OBS - c) / sp; pn = (MT_OBS - r['noT']) / st
        print(f"  {xi:>+7.3f}{GAM(xi):>9.2f}{c:>9.2f}{da:>8.2f}{dm:>8.2f}{dt:>8.2f}{st:>9.2f}{pull:>7.1f}{pullp:>11.1f}"
              f"{r['noT']:>15.2f}{pn:>7.1f}")
    print("  pull = (172.57 - m_t max) / sqrt(0.29^2 + d(as)^2 + d(mh)^2 + d(th)^2); pull+pole adds 0.5 GeV in quadrature.")
    print("  'no T' drops the thermal mass entirely (most pessimistic thermalisation).")
