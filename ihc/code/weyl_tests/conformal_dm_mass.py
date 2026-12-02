"""Weyl-vector dark-matter mass at the conformal Higgs benchmark (paper 5, Section 9).

Input: the mode calculation of paper 3 (dm_production.py, dm_scan.log), Omega h^2 (transverse + longitudinal) at
T_rh = 5.06e9 GeV for a range of q (eta = 1e-4), with the vector mass in the vacuum and m_omega/H during inflation.
The abundance is produced before reheating ends and diluted by the matter-like phase, so Omega is proportional to T_rh.
Here: the mass that gives Omega h^2 = 0.12 for the conformal benchmark's T_rh (N1 reheating, conformal_higgs_N1_test).
"""
import numpy as np
# from dm_scan.log: q, m_vac [GeV], m_infl/H, Omega_T, Omega_L
rows = [(5.0e-7, 6.09e13, 1.14, 13.36, 8.703), (6.0e-7, 7.31e13, 1.37, 1.807, 1.109), (7.0e-7, 8.53e13, 1.60, 0.2565, 0.1519),
        (7.64e-7, 9.30e13, 1.75, 0.07536, 0.04392), (8.0e-7, 9.74e13, 1.83, 0.03818, 0.02203)]
q, m, mH, OT, OL = map(np.array, zip(*rows)); Om = OT + OL
T0 = 5.06e9
lm, lO = np.log(m), np.log(Om)
for lab, T in [('paper 3 (xi_H = 0)', 5.06e9), ('conformal, N1, kappa = 1', 7.74e7), ('conformal, N1, kappa = 0.1', 2.44e8),
               ('conformal + anomaly, kappa = 1', 1.89e8), ('conformal + anomaly, kappa = 0.1', 3.07e8)]:
    target = np.log(0.12 * T0 / T)                   # Omega at T0 needed so that Omega(T) = 0.12
    mm = np.exp(np.interp(-target, -lO, lm))        # lO decreasing in m
    r = np.interp(np.log(mm), lm, mH)
    print(f"{lab:<34} T_rh = {T:.2e} GeV: m_omega = {mm:.2e} GeV, m_omega/H 6.8 e-folds before the end = {r:.2f},"
          f" at the CMB pivot = {0.76 * mm / 9.30e13:.2f}")
print("""
Reading. At the conformal benchmark the Weyl vector has m_omega = 6.7-7.5e13 GeV, inside the scanned range (no
extrapolation). At the CMB pivot m_omega/H = 0.76 (q/sqrt eta)/7.6e-5 (collider_signal_test: 0.76 at paper 3's point,
proportional to q/sqrt(eta), which is proportional to the vacuum mass), i.e. 0.55-0.6 here. Paper 3's no-isocurvature
argument (m > 3H/2) fails at both points; the conclusion holds because the Weyl vector is a free field (decoupling
lemma, white-noise density on large scales) and its longitudinal power falls as k^2 below k ~ a m (Graham, Mardon &
Rajendran 2016).""")
