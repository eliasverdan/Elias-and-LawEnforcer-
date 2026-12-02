"""
Script 461: second-tranche consolidated retrodictions / null tests.

Verifies the numbers entering the new fourth table block of the
consolidated prediction tables (sec:prediction-inventory):

  T1. Jarlskog invariant J from the four committed CKM outputs
      (|V_us| anchored 0.22552, |V_cb| 0.04107, |V_ub| 0.00376,
      delta = 1.231 rad) vs measured (3.08 +0.15/-0.13) e-5.
  T2. GJ-9 down-mixing relation tan(theta_d) = 3 sqrt(m_e/m_mu)
      vs the Cabibbo-scale target (retrodiction consistency).
  T3. Higgs-coupling SM-likeness: two-sector mixing suppression
      (v/w)^2 with w at the PS scale 5.6e9 GeV -> kappa_lambda
      deviation unobservable (HL-LHC ~50%, FCC-hh ~5%).
  T4. Charged LFV: BR(mu -> e gamma) from (a) light-nu GIM loop and
      (b) heavy-N contribution with y_D ~ 3e-3, M_R ~ 1e9-1e10 GeV;
      both must be < 1e-40 (null prediction vs MEG-II 3e-13 reach).
  T5. Delta N_eff = 0: no relativistic relics below M_KK
      (conformal-desert corollary; bookkeeping check only).

All inputs are committed outputs of the monolith; no new fits.
"""

import math

PASS = True
def check(name, cond, detail):
    global PASS
    tag = "PASS" if cond else "FAIL"
    if not cond:
        PASS = False
    print(f"[{tag}] {name}: {detail}")

# ---- T1: Jarlskog ----------------------------------------------------
Vus, Vcb, Vub, delta = 0.22552, 0.04107, 0.00376, 1.231
# Wolfenstein-exact leading form: J = |Vus||Vcb||Vub| sin(delta) * (1 + O(lambda^2) corr.)
# c12 c23 c13^2 correction factor:
s12 = Vus
s23 = Vcb / math.sqrt(1 - Vub**2)
s13 = Vub
c12 = math.sqrt(1 - s12**2); c23 = math.sqrt(1 - s23**2); c13 = math.sqrt(1 - s13**2)
J = c12 * s12 * c23 * s23 * c13**2 * s13 * math.sin(delta)
J_meas, J_err = 3.08e-5, 0.15e-5
pull = (J - J_meas) / J_err
check("T1 Jarlskog", abs(pull) < 2.0,
      f"J_pred = {J:.3e} vs measured {J_meas:.2e} +- {J_err:.2e} "
      f"(pull {pull:+.1f} sigma)")

# ---- T2: GJ-9 down mixing --------------------------------------------
me, mmu = 0.51099895e-3, 105.6583755e-3  # GeV
tan_theta_d = 3 * math.sqrt(me / mmu)
theta_d = math.atan(tan_theta_d)
# Cabibbo-scale consistency: the committed chain places the down-sector
# rotation at tan(theta_d) with |V_us| assembled from theta_d plus the
# ledger-determined residual up cell (sc.142-144). Here we only verify
# the raw GJ-9 number sits at the Cabibbo scale.
check("T2 GJ-9", 0.15 < tan_theta_d < 0.30,
      f"tan(theta_d) = 3 sqrt(m_e/m_mu) = {tan_theta_d:.5f} "
      f"(theta_d = {math.degrees(theta_d):.2f} deg; Cabibbo-scale)")

# ---- T3: Higgs SM-likeness -------------------------------------------
v, w = 246.0, 5.6e9  # GeV
eps = (v / w) ** 2
check("T3 kappa_lambda", eps < 1e-10,
      f"two-sector mixing suppression (v/w)^2 = {eps:.2e} "
      f"-> kappa_lambda deviation unobservable (FCC-hh reach ~5e-2)")

# ---- T4: charged LFV --------------------------------------------------
alpha_em = 1 / 137.036
GF = 1.1663787e-5
MW = 80.377
# (a) light-nu GIM: BR ~ (3 alpha/32 pi) |sum U*U dm2/MW^2|^2
dm2_atm = 2.5e-3 * 1e-18  # eV^2 -> GeV^2
Ue3Umu3 = math.sqrt(0.022) * math.sqrt(0.47)
BR_light = (3 * alpha_em / (32 * math.pi)) * (Ue3Umu3 * dm2_atm / MW**2) ** 2
# (b) heavy N: mixing angle theta ~ y_D v / (sqrt2 M_R); BR ~ (3 alpha/32 pi) (theta_e theta_mu)^2 (loop fn ~ O(1))
yD, MR = 3e-3, 1e9
theta_mix = yD * v / (math.sqrt(2) * MR)
BR_heavy = (3 * alpha_em / (32 * math.pi)) * (theta_mix ** 2) ** 2
check("T4 mu->e gamma", max(BR_light, BR_heavy) < 1e-40,
      f"BR_light = {BR_light:.1e}, BR_heavy = {BR_heavy:.1e} "
      f"(MEG-II reach ~3e-13: null prediction safe by >27 orders)")

# ---- T5: Delta N_eff ---------------------------------------------------
# Conformal desert: no states below M_KK^(R3) ~ 1e9-1e10 GeV beyond SM;
# rho_3 at 1.96e10 GeV is non-relativistic at BBN/CMB; nu_R at M_R
# decoupled far above the QCD transition -> Delta N_eff contribution
# from any residual thermalized relic diluted by g_*(T_dec)~O(100):
dNeff_bound = 4 / 7 * (10.75 / 106.75) ** (4 / 3)
check("T5 Delta N_eff", dNeff_bound < 0.06,
      f"worst-case single fully-thermalized early relic gives "
      f"Delta N_eff = {dNeff_bound:.3f}; framework has NONE below M_KK "
      f"-> prediction Delta N_eff = 0 (CMB-S4 sensitivity 0.06)")

print()
print("OVERALL:", "PASS 5/5" if PASS else "FAIL")
