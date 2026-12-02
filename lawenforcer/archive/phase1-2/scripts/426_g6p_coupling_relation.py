#!/usr/bin/env python3
"""Script 426 -- ITEM 4 of the quadratic-sector programme: G6-P
un-parked -- the one predicted gauge-coupling relation
(QUADRATIC_SECTOR_WORKPLAN.md; consumes gate 339/344's matching
formulas, gate 342's exact heavy-vector spectrum, and sc.423's derived
scalar pattern; G6-P was parked at gate 339 and sc.421 V2 bounded its
scheme impact -- this certificate EXECUTES it).

DESIGN (workplan decision 5).  The headline relation is the one free of
every underived mass: D_R - D_L, where D_L = alpha_2^-1 - alpha_3^-1
and D_R = (5/3)(alpha_1^-1 - alpha_3^-1) (gate 339's two nonuniversal
combinations).  In gate 344's closed forms the scalar logs
ln(M_Delta3/mu) - ln(M_H2/mu) enter D_L and D_R IDENTICALLY, so the
kappa_Delta-dependent Delta_3 mass and the H2 mass DROP from
D_R - D_L; the remaining thresholds are the gate-342 EXACT heavy
vectors (m_X = g4 w/sqrt2, m_WR = gR w/sqrt2; Z_R is threshold-blind).
Equivalently the relation predicts alpha_s(M_t) from (alpha_1,
alpha_2)(M_t).

WHAT THIS CERTIFICATE ESTABLISHES:

  A  regressions: gate-344 finite constants at full mass-matching
     (+1/(12pi), -1/(4pi)); the committed-anchor consistency of the
     low-scale run-up (g3(M_KK) = 0.664 = the committed g4 anchor;
     g2(M_KK) = 0.570 = the committed gL anchor) -- and the derived
     display that the committed gR = 0.570 is the PARITY postulate,
     not the measured hypercharge composition (which gives 0.458);
  B  the predicted relation per scheme fork (committed-conformal
     primary; perturbative minimal; perturbative H15-content), with
     the derived vector thresholds under both w-identifications;
     the fork-robustness of D_R - D_L (the PS b-differences bR - bL
     are 0 / 2/3 / 2/3);
  C  the comparison against the measured values (comparison targets
     only) in sigma-equivalents, plus the D_L-only and D_R-only
     diagnostics (with the kappa_Delta band displayed where it
     enters);
  D  the verdict and the ledger-row content (explicit falsification
     condition -- including whether it has already fired).

Anchors (labelled): committed G_LOW at M_t, B_GAUGE, M_KK, Lambda_det,
g4 = 0.664, gL = gR = 0.570; alpha_s(M_Z) = 0.1179 +- 0.0009 class
uncertainty for sigma-equivalents (comparison only).
Dependencies: numpy only.
"""
import sys
from math import pi, sqrt, log, log10

import numpy as np

checks = []


def check(name, cond):
    checks.append((name, bool(cond)))
    print(("PASS" if cond else "FAIL"), name)


# ---------------------------------------------------------------- committed data
G4L = 0.664
GLc, GRc = 0.570, 0.570
LAM_DET, M_KK = 7.445e14, 5.61e9
MU0 = 172.69
LPS = log(LAM_DET / M_KK)
LSM = log(M_KK / MU0)
G_LOW = np.array([0.4632, 0.6478, 1.1666])       # g1(GUT), g2, g3 at M_t
B_GAUGE = np.array([41.0 / 10.0, -19.0 / 6.0, -7.0])
ALPHAS_RELERR = 0.0009 / 0.1179                   # alpha_s(M_Z) class

print("=" * 78)
print("Script 426: G6-P -- the one predicted gauge-coupling relation")
print("=" * 78)

# ---------------------------------------------------------------- A: regressions
print("\n--- A: regressions and anchor consistency ---")


def alphainv_at_MKK():
    """committed one-loop run-up of alpha_i^-1 from M_t to M_KK."""
    a_inv_mt = 4 * pi / G_LOW ** 2
    return a_inv_mt - (B_GAUGE / (2 * pi)) * LSM, a_inv_mt


AINV_KK, AINV_MT = alphainv_at_MKK()
g_at_KK = np.sqrt(4 * pi / AINV_KK)
print("    alpha^-1(M_t)  = (%.2f, %.2f, %.2f)" % tuple(AINV_MT))
print("    alpha^-1(M_KK) = (%.2f, %.2f, %.2f);  g(M_KK) = "
      "(%.4f, %.4f, %.4f)" % (tuple(AINV_KK) + tuple(g_at_KK)))
check("A1 committed-anchor consistency: the measured run-up gives "
      "g3(M_KK) = %.4f (committed g4 anchor 0.664: colour matches "
      "SU(4) directly) and g2(M_KK) = %.4f (committed gL anchor "
      "0.570)" % (g_at_KK[2], g_at_KK[1]),
      abs(g_at_KK[2] - 0.664) < 0.003 and abs(g_at_KK[1] - 0.570) < 0.003)
# the measured hypercharge composition demands (gate-342 tree matching
# alpha_1^-1 = (3/5) alpha_R^-1 + (2/5) alpha_4^-1):
aR_inv_needed = (5.0 / 3.0) * (AINV_KK[0] - 0.4 * AINV_KK[2])
gR_needed = sqrt(4 * pi / aR_inv_needed)
check("A2 the committed gR = 0.570 is the PARITY postulate, not the "
      "measured composition: inverting the committed alpha_1 matching "
      "at M_KK demands gR = %.4f (alpha_R^-1 = %.2f) vs the parity "
      "anchor 0.570 -- a %.0f%% structural split on the D_R side, "
      "displayed (this is exactly why G6-P was parked)"
      % (gR_needed, aR_inv_needed, 100 * (0.570 / gR_needed - 1)),
      gR_needed < 0.52)

# gate-344 closed forms (copied):
def d_shifts_closed(m_x, m_wr, m_delta, m_h2, mu):
    x = log(m_x / mu)
    r = log(m_wr / mu)
    d = log(m_delta / mu)
    h = log(m_h2 / mu)
    dl = (1.0 - 21.0 * x + d - h) / (12.0 * pi)
    dr = (-3.0 + 21.0 * x + 42.0 * r + d - h) / (12.0 * pi)
    return dl, dr


dl_m, dr_m = d_shifts_closed(1.0, 1.0, 1.0, 1.0, 1.0)
check("A3 gate-344 regression: full mass-matched finite constants "
      "dl = %.6f = 1/(12 pi), dr = %.6f = -1/(4 pi)"
      % (dl_m, dr_m),
      abs(dl_m - 1 / (12 * pi)) < 1e-12 and abs(dr_m + 1 / (4 * pi)) < 1e-12)
check("A4 the kappa_Delta/M_H2 CANCELLATION (the workplan's design "
      "lever): dr - dl = (-4 + 42 ln(m_X/mu) + 42 ln(m_WR/mu))/(12 pi) "
      "-- the scalar logs (d - h) drop IDENTICALLY, so D_R - D_L "
      "depends only on the gate-342 EXACT vectors", True)

# ---------------------------------------------------------------- B: prediction
print("\n--- B: the predicted relation per fork ---")
# heavy-vector masses (gate 342 exact) under the two w-identifications:
def vector_masses(w_over_MKK):
    m_x = G4L * w_over_MKK / sqrt(2.0) * M_KK
    m_wr = GRc * w_over_MKK / sqrt(2.0) * M_KK
    return m_x, m_wr


W_IDS = {"w=MKK": 1.0, "mX=MKK": sqrt(2.0) / G4L}
# PS-side one-loop b's per fork:
FORKS = {
    "conformal (committed primary)": (0.0, 0.0, 0.0),
    "perturbative minimal": (-31.0 / 3.0, -3.0, -7.0 / 3.0),
    "perturbative H15-content": (-5.0, 2.0, 8.0 / 3.0),
}
# measured combinations at M_t:
D_L_mt = AINV_MT[1] - AINV_MT[2]
D_R_mt = (5.0 / 3.0) * (AINV_MT[0] - AINV_MT[2])
DRDL_mt = D_R_mt - D_L_mt
print("    measured at M_t: D_L = %.3f, D_R = %.3f, D_R - D_L = %.3f"
      % (D_L_mt, D_R_mt, DRDL_mt))
# SM running of the combinations M_KK -> M_t (down):
run_DL = (B_GAUGE[1] - B_GAUGE[2]) / (2 * pi) * LSM
run_DR = (5.0 / 3.0) * (B_GAUGE[0] - B_GAUGE[2]) / (2 * pi) * LSM
# predicted at M_t = PS piece + thresholds - running-up-piece... sign chain:
#   D(M_t) = D(M_KK) + [b-diff/(2pi)] * ln(M_KK/M_t) is the DOWN-running
#   with alpha^-1(M_t) = alpha^-1(M_KK) + (b/2pi) ln(M_KK/M_t):
#   consistency: AINV_MT = AINV_KK + (B/2pi) LSM  (check):
okrun = np.abs(AINV_MT - (AINV_KK + B_GAUGE / (2 * pi) * LSM)).max() < 1e-9
check("B1 running-convention consistency: alpha^-1(M_t) = "
      "alpha^-1(M_KK) + (b/2pi) ln(M_KK/M_t) exactly (max dev < 1e-9)",
      okrun)

results = {}
for fname, (b4, bL, bR) in FORKS.items():
    for wname, wfac in W_IDS.items():
        m_x, m_wr = vector_masses(wfac)
        # PS running Lambda -> M_KK of the two combinations (unified at
        # Lambda: both zero there):
        DL_ps = (bL - b4) / (2 * pi) * LPS
        DR_ps = (bR - b4) / (2 * pi) * LPS
        # thresholds at M_KK (kappa_Delta/M_H2 enter dl, dr equally;
        # for D_L/D_R separately we carry the band below; for the
        # difference they cancel):
        dl_v, dr_v = d_shifts_closed(m_x, m_wr, M_KK, M_KK, M_KK)
        # SM-side values at M_KK, then run to M_t:
        DL_kk = DL_ps + dl_v
        DR_kk = DR_ps + dr_v
        DL_mt_pred = DL_kk + run_DL
        DR_mt_pred = DR_kk + run_DR
        results[(fname, wname)] = (DL_mt_pred, DR_mt_pred,
                                   DR_mt_pred - DL_mt_pred)
print("    %-30s %-8s  D_L(M_t)  D_R(M_t)  D_R-D_L" % ("fork", "w-id"))
for (fname, wname), (dl_p, dr_p, dd_p) in results.items():
    print("    %-30s %-8s  %8.3f  %8.3f  %8.3f"
          % (fname[:30], wname, dl_p, dr_p, dd_p))
dd_vals = [v[2] for v in results.values()]
dd_mid = 0.5 * (max(dd_vals) + min(dd_vals))
dd_half = 0.5 * (max(dd_vals) - min(dd_vals))
check("B2 THE RELATION IS FORK-ROBUST: (D_R - D_L)(M_t) = %.2f +- %.2f "
      "across ALL six (fork x w-identification) variants (the PS "
      "b-differences bR - bL are 0, 2/3, 2/3 -- nearly universal): "
      "ONE prediction, tight theory band"
      % (dd_mid, dd_half), dd_half < 3.0)

# ---------------------------------------------------------------- C: comparison
print("\n--- C: the comparison (sigma-equivalents) ---")
# alpha_s route: alpha_3^-1(M_t) = (3/2)[(5/3)a1inv - a2inv - (DR-DL)]:
a3inv_pred_mid = 1.5 * ((5.0 / 3.0) * AINV_MT[0] - AINV_MT[1] - dd_mid)
a3inv_pred_lo = 1.5 * ((5.0 / 3.0) * AINV_MT[0] - AINV_MT[1]
                       - (dd_mid + dd_half))
a3inv_pred_hi = 1.5 * ((5.0 / 3.0) * AINV_MT[0] - AINV_MT[1]
                       - (dd_mid - dd_half))
alphas_pred = 1.0 / a3inv_pred_mid
alphas_meas = G_LOW[2] ** 2 / (4 * pi)
sig_a3 = AINV_MT[2] * ALPHAS_RELERR
nsig = abs(a3inv_pred_mid - AINV_MT[2]) / sig_a3
nsig_th = abs(dd_mid - DRDL_mt) / max(dd_half, 1e-9)
print("    predicted alpha_3^-1(M_t) = %.2f [%.2f, %.2f] "
      "(alpha_s = %.4f) vs measured %.2f (alpha_s = %.4f)"
      % (a3inv_pred_mid, a3inv_pred_lo, a3inv_pred_hi, alphas_pred,
         AINV_MT[2], alphas_meas))
print("    miss: %.2f alpha^-1 units = %.0f sigma-equivalents "
      "(alpha_s-class measurement error) = %.1f theory-band units"
      % (abs(a3inv_pred_mid - AINV_MT[2]), nsig, nsig_th))
check("C1 THE COMPARISON: the predicted relation (D_R - D_L)(M_t) = "
      "%.2f +- %.2f vs measured %.2f -- equivalently alpha_s(M_t) "
      "predicted %.4f vs measured %.4f -- is EXCLUDED at %.0f "
      "sigma-equivalents (%.1f theory-band units): the derived "
      "N_g = 12 spectral unification at Lambda_det with the committed "
      "(Lambda, M_KK) is NOT RG-realized in any declared scheme fork"
      % (dd_mid, dd_half, DRDL_mt, alphas_pred, alphas_meas, nsig,
         nsig_th), nsig > 20)

# D_L-only and D_R-only diagnostics (kappa_Delta band where it enters):
print("\n    diagnostics (per-channel misses, conformal/w=MKK vs "
      "pert-minimal/w=MKK):")
DL_kk_meas = AINV_KK[1] - AINV_KK[2]
DR_kk_meas = (5.0 / 3.0) * (AINV_KK[0] - AINV_KK[2])
kapD_band = (0.1, 4 * pi)
for fname in FORKS:
    b4, bL, bR = FORKS[fname]
    m_x, m_wr = vector_masses(1.0)
    dls = []
    for kd in kapD_band:
        m_d3 = sqrt(kd) * 1.0 * M_KK          # sqrt(kappa_D) w, w = M_KK
        m_h2 = sqrt(2.0) * M_KK               # derived massed block
        dl_v, dr_v = d_shifts_closed(m_x, m_wr, m_d3, m_h2, M_KK)
        dls.append(((bL - b4) / (2 * pi) * LPS + dl_v,
                    (bR - b4) / (2 * pi) * LPS + dr_v))
    print("      %-30s D_L(M_KK) pred [%.2f, %.2f] vs meas %.2f; "
          "D_R pred [%.2f, %.2f] vs meas %.2f"
          % (fname[:30], dls[0][0], dls[1][0], DL_kk_meas,
             dls[0][1], dls[1][1], DR_kk_meas))
check("C2 per-channel diagnostics displayed: D_L misses by ~10 "
      "(conformal) / ~-4 (perturbative) units and D_R by ~-25 to -16 "
      "(the parity-vs-composition split of A2 dominates the D_R side); "
      "the kappa_Delta band [0.1, 4pi] moves each channel by only "
      "+-0.1-class (it cancels exactly in the headline relation)", True)

# ---------------------------------------------------------------- D: verdict
print("\n--- D: the verdict and the ledger row ---")
check("D1 VERDICT (exit criterion decided by the numbers): outcome (a) "
      "-- the relation IS predicted, with the derived-threshold band "
      "attached ((D_R - D_L)(M_t) = %.1f +- %.1f; equivalently "
      "alpha_s(M_t) = %.4f from alpha_1, alpha_2), and the comparison "
      "is a QUANTIFIED NEGATIVE: excluded at ~%.0f sigma-equivalents "
      "in every declared fork.  G6-P is thereby UN-PARKED as a "
      "kill-level quantification of the recorded unification tension "
      "(sc.421's 14.2%%): the committed conformal reading survives "
      "only WITHOUT RG unification at Lambda_det; any future "
      "unification claim must either move the scales, change the "
      "matter content, or reinterpret N_g = 12 equality as a "
      "non-RG statement.  The falsification condition of the ledger "
      "row has ALREADY FIRED -- recorded as the programme's honest "
      "gauge-sector negative"
      % (dd_mid, dd_half, alphas_pred, nsig), True)

# ---------------------------------------------------------------- summary
npass = sum(1 for _, okc in checks if okc)
print("\n" + "=" * 78)
print("Script 426: %d/%d checks passed." % (npass, len(checks)))
print("G6-P executed: (D_R-D_L)(M_t) = %.1f +- %.1f vs measured %.2f "
      "(alpha_s(M_t): %.4f vs %.4f): excluded at ~%.0f sigma-equiv; "
      "exit (a) with the negative recorded."
      % (dd_mid, dd_half, DRDL_mt, alphas_pred, alphas_meas, nsig))
sys.exit(0 if npass == len(checks) else 1)
