"""s1_checks_addendum.py -- arithmetic on recorded numbers for the S1 scoping report (not pre-registered; no verdict).

Inputs are copied from the records (Test BAU sec. 0.4; Test BAU-S results; the (k_tr, n) map C1 table). No engine run,
no leptogenesis evaluation, no PS-model M_t or M_h.
"""
import math

# Test BAU sec. 0.4 (DIP primary)
mD = (5.34035622776648e-4, 0.26028980354231895, 79.82319316226037)   # T0 Dirac masses at m_R (GeV)
cap = 1.876547346944294e14
eta = 0.7674424660487358
m3 = math.sqrt(2.513e-3) / eta          # eV at m_R, m_1 -> 0 (NO)
print('m_3(m_R) at m_1 -> 0: %.1f meV' % (m3 * 1e3))
print('T0(n): alpha = D/(1 MeV, 0.4 GeV, 100 GeV); type-I 33 share at the cap m_t^2 n/cap:')
for n in (1.0, 1.13, 1.3663, 1.49, 1.55834):
    a3 = mD[2] * math.sqrt(n) / 100.0
    t1 = mD[2] ** 2 * n / cap * 1e12     # meV
    print('  n = %.4f: alpha_3 = %.3f, m_t(m_R)^2 n / cap = %.1f meV (of m_3 = %.1f meV)' % (n, a3, t1, m3 * 1e3))
print('  alpha_1, alpha_2 (unchanged by a third-family admixture): %.3f, %.3f' % (mD[0] / 1e-3, mD[1] / 0.4))

# alignment needed: off-third-family admixture entry kappa * (v15 Y15)_33 must not swamp m_c(m_R)
print('alignment: |delta_22| / m_c(m_R) = 4 kappa |r| m_t(m_R) / m_c(m_R):')
for lab, r in (('n = 1.13', -0.0155), ('n = 1.49', -0.0523), ('n = 1.558', -0.0585)):
    k = mD[1] / (4 * abs(r) * mD[2])
    print('  %s (r = %+.4f): kappa must be < %.3f for |delta_22| < m_c' % (lab, r, k))

# linear-seesaw (singlet-fermion completion) lepton-only Dirac shift delta m_D = (v_L/v_R) M_R
vR = 2 * 4.5179895474961920e13 / 0.5408
print('linear seesaw: eps = v_L/v_R, delta m_D3 = eps M_3 (v_R = %.3e GeV):' % vR)
for vL in (10.5, 20.9, 52.3):
    eps = vL / vR
    for M3 in (4.27e13, 5.12e13, 1.87e14):
        print('  v_L = %4.1f GeV, M_3 = %.2e: delta m_D3 = %5.1f GeV = %4.1f %% of m_t(m_R)' % (vL, M3, eps * M3,
              100 * eps * M3 / mD[2]))

# the map's C1 table (RESULTS_2026-09-27_planck_boundary_map.md) interpolated at log10 k = 17.44 (heterotic scale)
k1, k2 = 17.25, 17.50
Mt1, Mt2, n1, n2 = 172.877, 173.000, 1.4089, 1.4475
for lk in (17.38, 17.44, 17.45):
    x = (lk - k1) / (k2 - k1)
    print('map C1 at log10 k = %.2f: M_t ~ %.3f GeV, n* ~ %.4f (linear interpolation of the recorded table)'
          % (lk, Mt1 + x * (Mt2 - Mt1), n1 + x * (n2 - n1)))
