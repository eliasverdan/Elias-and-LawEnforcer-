"""When does CP break, relative to inflation? (paper 4; open item of MEMO 4g)

Setting. Principle O needs a CP-symmetric action, so CP violation must be
spontaneous. Take the minimal breaking sector: a real CP-odd scalar sigma.
CP is the gauged reflection, so sigma is TWISTED, like the inflaton Phi of
paper 3. Weyl weight -1. The Weyl-invariant terms with dimensionless couplings
give, in the Einstein gauge (F = M^2, M = 1 = reduced Planck mass), the same
structure paper 3 uses for the Higgs:

  U(Phi, sigma) = (M^2 - eta Phi^2 - xi sigma^2)^2 / (16 beta)
                  + lam sigma^4 / 4 + (kap / 2) Phi^2 sigma^2 .

xi is sigma's curvature coupling, kap a Weyl-covariant portal, lam its quartic.
Paper 3's "equal energy" rule is xi = kap = 0 (sigma couples only through D).

Checks.
 A. Equal energy: does CP break at all?
 B. The start: sigma is twisted, so sigma = 0 on the throat (paper 3, Prop. 3).
    CP is unbroken when the universe begins, and breaks during inflation.
    Walls stay out of our patch iff sigma leaves 0 well before the observable
    e-folds and never returns (effective mass^2 < 0 all along the path).
 C. Hilltop phase: sigma's tachyonic mass there is mu^2 = 12 xi (same algebra as
    Phi's 12 eta); compare the e-folds sigma needs to leave 0 with Phi's.
 D. Portal only (xi = 0): at how many e-folds before the end does sigma become
    tachyonic with |m| > H? Must exceed N* + margin.
 E. The breaking scale today, v_CP, against T_max (thermal restoration), H_inf.
 F. sigma's mass at its minimum during observable inflation (single-field needs
    m > 3H/2), and its vacuum energy (-kap^2 Phi_v^4 / 4 lam).
"""
import numpy as np
from scipy.integrate import solve_ivp

GeV = 2.435e18          # reduced Planck mass in GeV
beta = 4.8e8
H_inf_GeV, T_max_GeV, T_rh_GeV = 1.6e13, 2e12, 5e9
Nstar = 51.2

def bg(eta):
    """Slow-roll background of paper 3 in the canonical field (M = 1): returns
    arrays (N_before_end, Phi) from the plateau to the end of inflation."""
    s6 = np.sqrt(6)
    U = lambda p: (1 - 6 * eta * np.sinh(p / s6) ** 2) ** 2 / (16 * beta)
    dU = lambda p: 2 * (1 - 6 * eta * np.sinh(p / s6) ** 2) * (-6 * eta * 2 * np.sinh(p / s6) * np.cosh(p / s6) / s6) / (16 * beta)
    phv = s6 * np.arcsinh(1 / np.sqrt(6 * eta))
    ph = np.linspace(1e-3 * phv, phv * 0.9999, 400000)
    eps = 0.5 * (dU(ph) / U(ph)) ** 2
    iend = np.argmax(eps >= 1)
    ph = ph[:iend + 1]
    integrand = U(ph) / np.abs(dU(ph))
    N = np.concatenate([[0], np.cumsum(0.5 * (integrand[1:] + integrand[:-1]) * np.diff(ph))])
    N = N[-1] - N                      # e-folds before the end
    Phi = s6 * np.sinh(ph / s6)
    H2 = U(ph) / 3
    return N, Phi, H2

def m2_sigma0(Phi, xi, kap):
    """mass^2 of sigma at sigma = 0 for given Phi (M = 1)."""
    return -xi * (1 - eta_g * Phi ** 2) / (4 * beta) + kap * Phi ** 2

print("=== A. Equal energy (xi = kap = 0) ===")
print("U = (M^2 - eta Phi^2)^2/16 beta + lam sigma^4/4: sigma = 0 is the minimum at every Phi.")
print("-> CP never breaks. Observed CP violation needs a departure in the CP sector,")
print("   with the same status as eta (and as the Higgs portal of paper 3).\n")

print("=== C/D. When is CP broken classically in our patch? ===")
print("Criterion: from some N_b e-folds before the end onwards, sigma's minimum is tachyonic with")
print("|m| > H AND lies well outside the quantum spread, sigma_min > 5 H/2pi. Walls are absent")
print("from our patch iff N_b > N* + 10 (the observable universe then sits in one domain).\n")
lam = 0.1
def onset(eta, xi, kap):
    global eta_g
    eta_g = eta
    N, Phi, H2 = bg(eta)
    m2 = m2_sigma0(Phi, xi, kap)
    smin2 = np.where(m2 < 0, -m2 / (lam + xi ** 2 / (4 * beta)), 0.0)
    good = (-m2 > H2) & (smin2 > (5 * np.sqrt(H2) / (2 * np.pi)) ** 2)
    # last index where the criterion FAILS; onset is just after it (good all the way to the end)
    bad = np.where(~good)[0]
    if len(bad) == 0:
        return N[0], True      # good from the start of the plateau grid
    j = bad[-1]
    return (N[j + 1] if j + 1 < len(N) else 0.0), False
print("%-7s %-7s %-8s | %-12s %-12s" % ("eta", "xi", "kap", "N_b", "walls?"))
for eta in [1e-4, 1e-3]:
    for xi in [0.0, 1e-2]:
        for kap in [-1e-13, -1e-12, -1e-11, -1e-10]:
            Nb, full = onset(eta, xi, kap)
            print("%-7.0e %-7.0e %-8.0e | %-12s %-12s" % (eta, xi, kap,
                  (">%.0f (whole plateau)" % Nb) if full else "%.1f" % Nb,
                  "no" if Nb > Nstar + 10 else "YES, in our patch"))
print()
print("Threshold on the breaking scale today (kap scanned; v_CP = sqrt(|kap|/lam) Phi_v):")
for eta in [1e-5, 1e-4, 1e-3, 2e-3]:
    ks = -np.logspace(-16, -8, 161)
    thr = None
    for k in ks:
        Nb, full = onset(eta, 0.0, k)
        if Nb > Nstar + 10:
            thr = k; break
    v = np.sqrt(-thr / eta / lam) * GeV
    print("  eta=%.0e: walls absent iff kap <~ %.1e, i.e. v_CP >~ %.1e GeV  (%.0f x H_inf)" % (eta, thr, v, v / H_inf_GeV))
print("The threshold in v_CP is nearly independent of eta: both kap Phi_*^2 and v_CP^2 scale as kap/eta.")
print("(A curvature coupling xi > 0 alone breaks CP at the hilltop only if xi/lam >~ 1/(48 pi^2) x 25,")
print(" and its tachyon switches off in the vacuum, so it never replaces the portal.)\n")

print("=== E/F. Today's breaking scale and checks (lam = 0.1) ===")
print("%-7s %-8s %-8s | %-10s %-10s %-10s | %-11s %-12s" % ("eta", "kap", "xi", "v_CP GeV", "v/T_max", "v/H_inf", "m*/(1.5H)", "Vvac/U0"))
for eta in [1e-4, 1e-3]:
    eta_g = eta
    N, Phi, H2 = bg(eta)
    i = np.argmin(abs(N - Nstar)); Phis, H2s = Phi[i], H2[i]
    Phiv2 = 1 / eta
    for kap in [-1e-12, -1e-10, -1e-8, -1e-6]:
        for xi in [0.0, 1e-3]:
            lam = 0.1
            lam_eff = lam + xi ** 2 / (4 * beta)
            v2 = -kap * Phiv2 / lam_eff                       # leading order at Phi_v
            v = np.sqrt(v2) * GeV
            # sigma at its minimum during observable inflation: m^2 = 2|m2(sigma=0)|
            m2s = 2 * abs(m2_sigma0(Phis, xi, kap))
            ratio = np.sqrt(m2s / (2.25 * H2s))
            Vvac = kap ** 2 * Phiv2 ** 2 / (4 * lam_eff)
            U0 = 1 / (16 * beta)
            print("%-7.0e %-8.0e %-8.0e | %-10.2e %-10.1e %-10.1e | %-11.2g %-12.2g"
                  % (eta, kap, xi, v, v / T_max_GeV, v / H_inf_GeV, ratio, Vvac / U0))
print("""
Reading the table:
- v_CP ~ sqrt(|kap|/lam) Phi_v with Phi_v = M/sqrt(eta) >= 22 M_P: with no small
  numbers the natural breaking scale is near or above the Planck mass. v_CP falls
  below T_max = 2e12 GeV only for |kap|/lam <~ 1e-16 (eta = 1e-4).
- m*/(1.5H) > 1: sigma sits at its minimum and inflation stays single-field.
- Vvac/U0: the breaking adds a negative vacuum energy that must cancel to ~1e-110 of
  U0. This is the cosmological-constant problem again (as for the Higgs), not a new one;
  in paper 5 the vacuum energy is the integration constant.
""")

print("=== G. Upper bound: the plateau must be left as paper 3 has it ===")
print("Integrating sigma out at its minimum adds -kap^2 Phi^4/(4 lam) to U: a negative Phi quartic.")
print("Paper 3 needs |lambda_Phi| << eta^2/(4 beta)  <=>  lam v_CP^4/4 << U0  <=>  v_CP << (4 U0/lam)^(1/4).")
U0 = 1 / (16 * beta)
for lam in [0.01, 0.1, 1.0]:
    vmax = (4 * U0 / lam) ** 0.25 * GeV
    print("  lam = %-5g: v_CP << %.1e GeV" % (lam, vmax))
print("Window (lam = 0.1): ~5e14 GeV (no walls in our patch; sigma heavier than ~1.5 H) < v_CP << ~2e16 GeV.")
print("At the lower edge m*/(1.5H) ~ 1, so the isocurvature condition and the wall condition coincide;")
print("a factor ~2 above it clears both. Thermal restoration (T_max = 2e12 GeV) is irrelevant in this window.")
