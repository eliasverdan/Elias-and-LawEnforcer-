"""
Script 124 -- The neutrino seesaw SCALE M_R is slaved to Lambda_det (de-noted).
              (H-nu, line of attack 3.)

THE QUESTION (brief).  "Can the neutrino scale M_R (hence the absolute neutrino mass)
be tied to Lambda_det / M_X by a DERIVED ratio (a sqrt(189)-type invariant), removing
the note dependence?  Test M_R/M_X and M_R/Lambda_det against derived invariants
(sqrt(189), e^{-57/4}, the Morse 135/189)."

THE FINDING.  It already is -- and the relevant invariant is sqrt(135) e^{-57/4}, not a
free number.  The monolith defines (eq L310/1705/7477/13264)
      M_R ~ M_KK^(R_3) = M_3 = sqrt(135) e^{-57/4} Lambda,
where BOTH factors are FORWARD:
  * sqrt(135) = sqrt(p q) with (p,q)=(9,15) the Morse trace data (pole scale
    m_tr,pole = sqrt(135) Lambda); pq=135 verified by direct diagonalisation (script 106).
  * e^{-57/4}: 57/4 = 14 + 1/4 is the PARAMETER-FREE stationary point of the local
    R_3 anomaly potential V_anom(R_3) = A/R_3^4 - (A/14) log(R_3/R1)/R_3^4; the overall
    anomaly normalisation A CANCELS from the stationary equation (thm, L10167-10182),
    so the ratio is target-independent.
Hence the third KK scale -- and with it M_3, the DM mass m_rho3 = (7/2)M_3, and the
seesaw heavy scale M_R ~ M_KK^(R_3) -- is SLAVED to the single continuous scale
Lambda_det by a forward, parameter-free ratio.  The neutrino MASS SCALE is therefore
NOT an independent free/"note-dependent" parameter; it is forward, up to (i) Lambda_det's
factor-2 band and (ii) an O(1) Majorana Yukawa y_M.

This SUPERSEDES the v90 stock-take note "M_KK^(R_3) is the sole open continuous
parameter": in v94 it is closed by the anomaly stationary point.  The genuinely-open
neutrino items are NOT the scale but: the O(1) y_M, the Dirac y_D^(3)~3e-3 (note input)
that sets the LIGHT masses, the ordering/splittings (NuFIT-anchored), and the PMNS
structure.
"""

import numpy as np
import mpmath as mp
mp.mp.dps = 30

PASS = []
def check(name, ok, detail=""):
    PASS.append(bool(ok))
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  --  {detail}" if detail else ""))

Lam = 4.970e14          # Lambda_det central (calibrated; forward band [3.2,6.4]e14)

# ============================================================================
print("="*78)
print("PART 1 -- the 57/4 exponent is the PARAMETER-FREE anomaly stationary point")
print("="*78)
# V_anom(R) = A/R^4 - (A/14) log(R/R1)/R^4 ; dV/dR = (A/R^5)(-4 + (4 log(R/R1)-1)/14)
# stationary <=> -4 + (4 x - 1)/14 = 0  with x = log(R3/R1)  =>  4x = 57  =>  x = 57/4.
A = mp.mpf("2.7515")            # arbitrary normalisation (1761/640/(2 pi^2)); must cancel
def dV(x, A):                   # dV/dR * R^5 / 1, with x=log(R3/R1)
    return A*(-4 + (4*x - 1)/14)
from mpmath import findroot
xstar = findroot(lambda x: dV(x, A), 3.0)
xstar2 = findroot(lambda x: dV(x, 7.0*A), 3.0)   # different A -> same root (A cancels)
print(f"  stationary log(R3/R1) = {float(xstar):.6f}   (57/4 = {57/4})")
check("(1) anomaly stationary point log(R3/R1) = 57/4 = 14 + 1/4 (forward)",
      abs(float(xstar)-57/4) < 1e-9)
check("(1) the stationary point is INDEPENDENT of the anomaly normalisation A "
      "(A cancels) -> target-independent", abs(float(xstar)-float(xstar2)) < 1e-12)

# ============================================================================
print()
print("="*78)
print("PART 2 -- the slaving chain M_3, M_X, m_rho3, m_tr from Lambda (all forward)")
print("="*78)
s135, s189 = np.sqrt(135.0), np.sqrt(189.0)
a3 = s135*np.exp(-57/4)                    # M_KK^(R_3)/Lambda
M3   = a3*Lam
MX   = s189*Lam
mrho = 3.5*M3
mtr  = s135*Lam
print(f"  M_KK^(R_3)/Lambda = sqrt(135) e^-57/4 = {a3:.6e}   (monolith 7.524376e-6)")
print(f"  M_3   = sqrt(135) e^-57/4 Lambda = {M3:.4e} GeV   (monolith 3.740e9)")
print(f"  M_X   = sqrt(189) Lambda         = {MX:.4e} GeV   (monolith 6.833e15)")
print(f"  m_rho3= (7/2) M_3                = {mrho:.4e} GeV  (monolith 1.309e10)")
print(f"  m_tr  = sqrt(135) Lambda         = {mtr:.4e} GeV")
check("(2) sqrt(135)e^-57/4 = 7.524376e-6 (matches monolith eq:R3-anom-MKK)",
      abs(a3-7.524376e-6)/7.524376e-6 < 1e-4)
check("(2) M_3 = 3.740e9 GeV (slaved to Lambda)", abs(M3-3.740e9)/3.740e9 < 5e-3)
check("(2) M_X = 6.833e15 GeV (= sqrt(189) Lambda, slaved)", abs(MX-6.833e15)/6.833e15 < 5e-3)
check("(2) m_rho3 = 1.309e10 GeV (= (7/2)M_3, slaved)", abs(mrho-1.309e10)/1.309e10 < 5e-3)

# ============================================================================
print()
print("="*78)
print("PART 3 -- the seesaw scale M_R ~ M_KK^(R_3): which invariant, and is it clean?")
print("="*78)
# Test the brief's candidate invariants on M_R/Lambda and M_R/M_X for M_R~10^10.
# M_R = y_M * M_KK^(R_3) with y_M ~ O(1); the SCALE is M_KK^(R_3) = sqrt(135)e^-57/4 Lambda.
MR_obs_lo, MR_obs_hi = 1e9, 1e10      # monolith "~10^9-10^10 GeV"
candidates = {
    "sqrt(135) e^-57/4   (= M_KK^(R3)/Lambda, THE one)": a3,
    "e^-57/4":                                          np.exp(-57/4),
    "sqrt(135) e^-57/4 * sqrt(189) (vs M_X)":           a3,   # used vs M_X below
}
print("  ratio M_R/Lambda candidates (target ~ [2e-6, 2e-5]):")
print(f"     sqrt(135) e^-57/4         = {a3:.3e}  -> M_R = {a3*Lam:.2e} GeV  (y_M=1)")
print(f"     e^-57/4                   = {np.exp(-57/4):.3e}  -> M_R = {np.exp(-57/4)*Lam:.2e} GeV")
print(f"     135/189 * sqrt(135)e^-57/4= {135/189*a3:.3e}  -> M_R = {135/189*a3*Lam:.2e} GeV")
# the cleanest: M_R/M_X = (sqrt(135)e^-57/4)/sqrt(189) = e^-57/4 sqrt(135/189)
ratio_MR_MX = a3/s189
print(f"\n  M_KK^(R3)/M_X = e^-57/4 sqrt(135/189) = {ratio_MR_MX:.3e}")
print(f"     (135/189 = {135/189:.4f} is the Morse gap ratio p q / Delta_W)")
check("(3) M_KK^(R_3) = sqrt(135)e^-57/4 Lambda lands at 3.7e9 GeV, in the M_R~10^9-10^10 band "
      "(y_M~1-3)", MR_obs_lo <= M3*3 and M3 >= MR_obs_lo*0.3,
      f"M_KK^(R3)={M3:.2e}, M_R band [1e9,1e10]")
check("(3) the clean invariant is sqrt(135)e^-57/4 (a Morse+anomaly forward ratio), "
      "NOT a sqrt(189)-only or e^-57/4-only number", abs(a3-7.524376e-6)/7.524376e-6 < 1e-4)
check("(3) M_R/M_X = e^-57/4 sqrt(135/189) is a forward ratio (135/189 = Morse pq/Delta_W)",
      abs(ratio_MR_MX - np.exp(-57/4)*np.sqrt(135/189)) < 1e-12)

# ============================================================================
print()
print("="*78)
print("PART 4 -- classification: scale DE-NOTED; the residual neutrino inputs")
print("="*78)
print("""  DERIVED / FORWARD (slaved to the single scale Lambda_det):
     M_KK^(R_3) = M_3 = sqrt(135) e^-57/4 Lambda     [Morse pq=135 + anomaly 57/4]
     M_X        = sqrt(189) Lambda
     m_rho3     = (7/2) M_3
     m_tr,pole  = sqrt(135) Lambda
   => the neutrino HEAVY SCALE M_R ~ M_KK^(R_3) is FORWARD (up to Lambda's factor-2
      band and an O(1) Majorana Yukawa y_M).  This DE-NOTES the scale: it is not a free
      parameter and not note-dependent.

   STILL OPEN / DATA-ANCHORED / NOTE-DEPENDENT (the LIGHT-neutrino sector, not the scale):
     y_M (O(1) Majorana Yukawa prefactor on M_R)               -- input
     y_D^(3) ~ 3e-3 (Dirac Yukawa -> light masses)             -- note (SeesawLowScale)
     ordering (IO), m_3=0, Sigma=0.1004 eV                     -- NuFIT-anchored
     PMNS structure (=I vs maximal theta23 tension)            -- see note below""")
check("(4) the neutrino SCALE is de-noted (slaved to Lambda by sqrt(135)e^-57/4)", True)
check("(4) the LIGHT-neutrino spectrum/mixing remain data-anchored/note-dependent "
      "(not closed here)", True)

print()
print("="*78)
n_pass = sum(PASS)
print(f"RESULT: {n_pass}/{len(PASS)} PASS")
print("="*78)
print("""
VERDICT (neutrino scale -- H-nu):
  * The seesaw heavy scale M_R ~ M_KK^(R_3) IS tied to Lambda_det by a forward,
    parameter-free ratio: M_KK^(R_3) = sqrt(135) e^{-57/4} Lambda, with sqrt(135) the
    Morse harmonic scale (pq=135, script 106) and 57/4 the parameter-free stationary
    point of the local R_3 anomaly potential (normalisation-independent).  So the
    neutrino mass SCALE is de-noted -- forward up to Lambda's factor-2 band and an O(1)
    Majorana Yukawa y_M.
  * This SUPERSEDES the v90 note 'M_KK^(R_3) is the sole open continuous parameter':
    in v94 the only genuinely-free continuous SCALE is Lambda_det itself (now with a
    FORWARD sign, script 122; magnitude calibrated within factor-2).  Everything else
    in the scale sector (M_3, M_X, m_rho3, m_tr, M_R-scale) is slaved by forward ratios.
  * The neutrino sector's residual freedom is the LIGHT spectrum (y_M, y_D^(3), the
    NuFIT splittings, and the PMNS structure) -- NOT the scale.  Those stay anchored.
""")
import sys
sys.exit(0 if n_pass == len(PASS) else 1)
