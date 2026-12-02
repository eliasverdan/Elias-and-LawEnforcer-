"""The Higgs after inflation: does the oscillating inflaton destabilise it?  (papers 3 and 4; the
check left open by higgs_stability_xi_test.py)

Effective Higgs mass. Paper 3's Einstein-gauge Lagrangian with the Higgs (Prop. 6; xi_H per real component,
higgs_normalisation_check.py) is, in Lorentzian signature and canonical inflaton phi (M = 1 = reduced M_P),
  L = 1/2 phidot^2 + 1/2 hdot^2 - (Phi Phidot + h hdot)^2 / (2 (6 + Phi^2 + h^2)) - U(Phi, h),
  Phi = sqrt6 sinh(u), u = phi/sqrt6,  U = (1 - eta Phi^2 - xi_H h^2)^2 / (16 beta).
To quadratic order in h (one real component), integrating the h hdot cross term by parts in time:
  m_eff^2 = -phidot^2/6 + tanh(u) U'(phi)/sqrt6 - 4 xi_H U0 (1 - 6 eta sinh^2 u),   U0 = 1/(16 beta).
Checks: on the plateau (phidot = 0, U' ~ 0) this is -12 xi_H H^2 (paper 4); near the vacuum the part linear
in the oscillation is proportional to (1 + 6 xi_H), the same combination as the decay width (checked below).
Averaged over an oscillation the -phidot^2/6 term gives about -H^2/2: the Higgs is slightly tachyonic on
average after inflation for any xi_H near zero, and its oscillating part is tachyonic half of each period.

What is computed.
 (1) Background phi(t), a(t), radiation from the perturbative width (paper 3) and T(t), from a few e-folds
     before the end of inflation through 300 inflaton oscillations.
 (2) Higgs modes: long-wavelength modes (k = 0.1-3 a_end H_end) seeded at the end of inflation with the
     inflationary variance, and sub-horizon modes (k ~ 0.3-2 a_end m) in their vacuum, to look for
     parametric or tachyonic resonance. A thermal mass c_T T^2, c_T = 0.11 (SM gauge + top + quartic at
     ~1e12 GeV), is added once the decay products thermalise (assumed instantaneous: optimistic, see note).
 (3) Stability. Variance at the end of inflation sigma^2 = 3 H^4/(8 pi^2 m^2) for m^2 = -12 xi_H H^2 > 0
     (equilibrium); for xi_H = 0, sigma^2 = H^2 N/(4 pi^2) with N = 51 (no equilibrium). The Higgs is
     unsafe when the destabilising quartic at 17 sigma (enough for the ~e^150 patches of our universe)
     beats the stabilising mass by more than Hubble friction:  3|lambda|(17 sigma)^2 - m_stab^2 > (3H/2)^2,
     with m_stab^2 = <m_eff^2>_osc + c_T T^2 and lambda = -0.01 (SM at 1e12-1e13 GeV, central m_t).
"""
import numpy as np
from scipy.integrate import solve_ivp

MPg = 2.435e18
U0 = 1.30e-10
eta = 1e-3
m2 = 4.0 / 3.0 * U0 * (1 + 6 * eta)
mphi = np.sqrt(m2)
gstar, cT, lam = 106.75, 0.11, -0.01
s6 = np.sqrt(6.0)
u_v = np.arcsinh(1 / np.sqrt(6 * eta)); phi_v = s6 * u_v

def U(p): return U0 * (1 - 6 * eta * np.sinh(p / s6) ** 2) ** 2
def dU(p):
    u = p / s6
    return U0 * 2 * (1 - 6 * eta * np.sinh(u) ** 2) * (-6 * eta * 2 * np.sinh(u) * np.cosh(u) / s6)
def meff2(p, pd, xi):
    u = p / s6
    return -pd ** 2 / 6 + np.tanh(u) * dU(p) / s6 - 4 * xi * U0 * (1 - 6 * eta * np.sinh(u) ** 2)

# linear check near the vacuum: coefficient of delta phi in meff2 (at phidot -> on-shell) ~ (1 + 6 xi)
def lin_coeff(xi, d=1e-4):
    # on shell, phidot^2 is second order; the derivative piece tanh U'/sqrt6 plus the xi piece
    return (meff2(phi_v + d, 0.0, xi) - meff2(phi_v - d, 0.0, xi)) / (2 * d)
c0 = lin_coeff(0.0)
print("=== Check: oscillating part of m_eff^2 near the vacuum, relative to xi_H = 0 ===")
for xi in [-1 / 6, -0.15, -0.06, 0.0, 0.1]:
    print("  xi_H = %+.3f: ratio %.4f   (1 + 6 xi_H) = %.4f" % (xi, lin_coeff(xi) / c0, 1 + 6 * xi))
print()

def T_of(rr): return (30 * max(rr, 0) / (np.pi ** 2 * gstar)) ** 0.25

def background_and_modes(xi, n_osc=300):
    Gam = 37.0 * (1 + 6 * xi) ** 2 / MPg                      # in units of M_P
    # start in slow roll ~4 e-folds before the end
    p0 = phi_v - 2.2
    H0 = np.sqrt(U(p0) / 3); pd0 = -dU(p0) / (3 * H0)
    # find the end of inflation first
    def bg(t, y):
        p, pd, la, rr = y
        H = np.sqrt((0.5 * pd ** 2 + U(p) + rr) / 3)
        return [pd, -(3 * H + Gam) * pd - dU(p), H, -4 * H * rr + Gam * pd ** 2]
    def end_ev(t, y):
        p, pd, la, rr = y
        H2 = (0.5 * pd ** 2 + U(p) + rr) / 3
        return pd ** 2 / 2 - H2                           # eps_H = 1  <=>  phidot^2/2 = H^2
    end_ev.terminal = True; end_ev.direction = 1
    s = solve_ivp(bg, (0, 1e8), [p0, pd0, 0.0, 0.0], events=end_ev, rtol=1e-10, atol=1e-16, max_step=1e4)
    t_end = s.t_events[0][0]; y_end = s.y_events[0][0]
    p_e, pd_e, la_e, rr_e = y_end
    H_e = np.sqrt((0.5 * pd_e ** 2 + U(p_e) + rr_e) / 3)
    a_e = np.exp(la_e)
    # Higgs variance at the end of inflation
    if xi < 0:
        mH2 = -12 * xi * H_e ** 2
        sig2 = 3 * H_e ** 4 / (8 * np.pi ** 2 * mH2)
    else:
        sig2 = H_e ** 2 * 51 / (4 * np.pi ** 2)
    # modes
    kIR = [0.1, 0.3, 1.0, 3.0]                              # in units of a_e H_e
    kUV = [0.3, 0.5, 0.7, 1.0, 1.5, 2.0]                     # in units of a_e m
    ks = [k * a_e * H_e for k in kIR] + [k * a_e * mphi for k in kUV]
    y0 = list(y_end)
    for i, k in enumerate(ks):
        if i < len(kIR):
            y0 += [1.0, 0.0, 0.0, 0.0]                       # real amplitude 1 (rescaled), frozen
        else:
            w = np.sqrt(k ** 2 / a_e ** 2 + max(meff2(p_e, pd_e, xi), 0) + 1e-30)
            amp = 1 / np.sqrt(2 * w * a_e ** 3)
            y0 += [amp, 0.0, 0.0, -w * amp]                  # Re h, Re hdot, Im h, Im hdot
    def full(t, y):
        p, pd, la, rr = y[:4]
        H = np.sqrt((0.5 * pd ** 2 + U(p) + rr) / 3)
        a = np.exp(la)
        T = T_of(rr)
        M2 = meff2(p, pd, xi) + cT * T ** 2
        out = [pd, -(3 * H + Gam) * pd - dU(p), H, -4 * H * rr + Gam * pd ** 2]
        for i, k in enumerate(ks):
            hr, hrd, hi, hid = y[4 + 4 * i: 8 + 4 * i]
            w2 = k ** 2 / a ** 2 + M2
            out += [hrd, -3 * H * hrd - w2 * hr, hid, -3 * H * hid - w2 * hi]
        return out
    t_max = t_end + 2 * np.pi / mphi * n_osc
    ts = np.linspace(t_end, t_max, 30 * n_osc)
    sol = solve_ivp(full, (t_end, t_max), y0, t_eval=ts, rtol=1e-8, atol=1e-30, method='DOP853')
    return sol, t_end, H_e, a_e, sig2, ks, len(kIR)

def n_safe(sig, H, T, avg, lamv):
    """Largest n such that a fluctuation n*sigma is never driven over by the quartic:
    3|lam| h^2 < max(m_stab^2(h), 0) + (3H/2)^2 at all t, with the thermal mass acting only for h < T
    (heavier particles are Boltzmann suppressed). The linear (mass-driven) growth of sigma is already in the
    mode evolution, so a negative average mass is not counted twice."""
    ns = np.linspace(0.2, 30, 300)
    best = 0.0
    for n in ns:
        h = n * sig
        mst = avg + np.where(h < T, cT * T ** 2, 0.0)
        if np.any(3 * abs(lamv) * h ** 2 - np.maximum(mst, 0) > (1.5 * H) ** 2):
            break
        best = n
    return best

print("=== Results (300 oscillations after inflation) ===")
print("Safety needs n_safe >~ 17 (no patch of our universe rolls).")
for xi in [0.0, -0.06, -0.15, -0.5, -1.0]:
    sol, t_end, H_e, a_e, sig2, ks, nIR = background_and_modes(xi, n_osc=300)
    p, pd, la, rr = sol.y[:4]
    H = np.sqrt((0.5 * pd ** 2 + U(p) + rr) / 3)
    T = np.array([T_of(r) for r in rr])
    M2osc = np.array([meff2(pp, qq, xi) for pp, qq in zip(p, pd)])
    nper = 30
    avg = np.array([M2osc[max(0, i - nper // 2): i + nper // 2 + 1].mean() for i in range(len(M2osc))])
    A_IR = np.max([sol.y[4 + 4 * i] ** 2 for i in range(nIR)], axis=0)
    sig = np.sqrt(sig2 * A_IR)
    nmax = 0.0
    for i in range(nIR, len(ks)):
        k = ks[i]
        hr, hrd, hi, hid = sol.y[4 + 4 * i: 8 + 4 * i]
        a = np.exp(la)
        w2 = k ** 2 / a ** 2 + M2osc + cT * T ** 2
        ok = w2 > 0
        w = np.sqrt(np.where(ok, w2, 1))
        n = a ** 3 * ((hrd ** 2 + hid ** 2) + w2 * (hr ** 2 + hi ** 2)) / (2 * w) - 0.5
        nmax = max(nmax, np.max(np.where(ok, n, 0)))
    j10 = np.argmin(abs((sol.t - t_end) * mphi / (2 * np.pi) - 10))
    print("xi_H = %+.2f: H_end = %.2e GeV, T_max = %.2e GeV, sigma_end = %.3f H_end = %.2e GeV"
          % (xi, H_e * MPg, T.max() * MPg, np.sqrt(sig2) / H_e, np.sqrt(sig2) * MPg))
    print("   <m_eff^2>/H^2, oscillations 1-10: %+.2f;  IR variance growth max x%.2f, after 300 osc x%.3f;"
          " sub-horizon occupation max %.2g" % (np.median((avg / H ** 2)[nper:nper * 10]), A_IR.max(), A_IR[-1], nmax))
    print("   at 10 oscillations: sigma = %.2e GeV, T = %.2e GeV, H = %.2e GeV" % (sig[j10] * MPg, T[j10] * MPg, H[j10] * MPg))
    print("   n_safe for lambda = -0.01: %.1f,  -0.005: %.1f,  -0.002: %.1f,  -0.0005: %.1f" % tuple(
        n_safe(sig, H, T, avg, l) for l in [-0.01, -0.005, -0.002, -0.0005]))
print("""
Reading. xi_H = 0 and xi_H = -0.06 fail after inflation: the inflationary fluctuations (~1e12 GeV) stay
frozen while the curvature mass averages to slightly negative values, and gravitational reheating
(T_max ~ 2e12 GeV) cannot protect field values above T, so only ~1-2 sigma fluctuations are safe.
Beyond the conformal value the picture changes: for xi_H ~ -0.3 to -0.6 the averaged mass after inflation
is positive (+1.3 to +3.2 H^2), sigma is smaller and the hotter plasma (width ~ (1+6 xi_H)^2) helps;
n_safe reaches 10-16 at lambda = -0.01 and 13-22 at -0.005 (higgs_postinflation_scan.py). Beyond ~ -0.7
the oscillating mass drives a tachyonic resonance. sigma uses the light-field formula, which overestimates
the variance for xi_H < -0.19 (Higgs heavier than 3H/2 during inflation): n_safe there is conservative.""")
