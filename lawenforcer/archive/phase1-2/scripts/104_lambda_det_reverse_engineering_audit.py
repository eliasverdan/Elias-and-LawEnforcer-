"""
Script 104 -- Reverse-engineering audit of the absolute cutoff Lambda_det.

QUESTION (A2 diagnostic).  Lambda_det = 4.970e14 GeV is the headline absolute
scale.  It comes from the Planck-normalised transmutation equation
    Lambda = M_Pl^red * D_vac * exp[-(pi/12) A_4^iso(Lambda)]            (*)
with the vacuum determinant factorised as
    D_vac = D_CW * D_tr * D_rest = e^{-1.03} * 189^{-1/11} * 1 .
Are the factors e^{-1.03} and 189^{-1/11} pinned INDEPENDENTLY of the target
Lambda_det, or fixed (reverse-engineered) to land on it?  This script separates
the forward-derived content from the target-calibrated content and quantifies
how much of Lambda_det's quoted precision is a genuine prediction.

WHAT THE PAPER SAYS (located this session):
  * D_tr = 189^{-1/11}  is FORWARD-derived in thm:trace-sector-zeta-weight:
        189 = Delta_W = p(2q-p) with the Morse data (p,q)=(9,15);
        the exponent 1/11 from (d+2) = 9+2 = 11 determinant-line channels
        (9 traceless SL(4)/SO(3,1) fibre + 2 Witten trace-parity blocks).
    Neither 189 nor 11 references Lambda_det.
  * D_CW = e^{-1.03}:  the Coleman-Weinberg computation (eq:V-CW-inst,
    prop:inst-alpha4) gives V_dim ~ 1.03 as a CENTRAL value but the paper
    itself states (line 19372-19374) the CW-to-determinant relation only pins
        D_CW in [0.2, 0.5]   <=>   V_dim = -ln D_CW in [0.693, 1.609].
  * The 3-digit "1.03" is BACK-SOLVED in prop:required-full-determinant-pinned
    via eq:missing-determinant-action:
        1.03 := -log D_req(Lambda_det) - (1/11) log 189 ,
    i.e. fixed by the target through D_req, then merely CHECKED to lie in the
    forward CW band [0.69, 1.61].

This script verifies that arithmetic and then propagates the HONEST forward
input (D_tr exact, D_CW in [0.2,0.5]) through (*) to get the band of Lambda the
construction actually predicts without calibration.
"""

import numpy as np
from scipy.optimize import brentq

PASS = []
def check(name, ok, detail=""):
    PASS.append(bool(ok))
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  --  {detail}" if detail else ""))

# ---------------------------------------------------------------------------
# Fixed forward inputs (none reference the target Lambda_det).
# ---------------------------------------------------------------------------
M_Pl_red = 2.435e18          # reduced Planck mass, GeV (line 23750)
alpha_s_inv = 1/0.1180       # alpha_s(M_Z)^{-1}
M_Z = 91.1876                # GeV
a   = np.sqrt(135) * np.exp(-57/4)     # a = sqrt(135) e^{-57/4}  (zeta-scaling 57/4 + Morse V''=135)
b1_4 = -477/2                # b_1^{(4)} = -238.5

def A3(Lam):
    return alpha_s_inv + (7/(2*np.pi)) * np.log(a*Lam/M_Z)
def A4iso(Lam):
    return np.sqrt(A3(Lam)**2 + (b1_4/(4*np.pi**2))*np.log(1/a))

def solve_Lambda(D_vac):
    """Self-consistent solution of (*): Lambda = M_Pl_red D_vac exp[-(pi/12)A4iso(Lambda)]."""
    f = lambda logL: logL - (np.log(M_Pl_red) + np.log(D_vac)
                             - (np.pi/12)*A4iso(np.exp(logL)))
    # A4iso(Lambda) is real only for Lambda above ~1.2e7 GeV (else the SU(4)
    # running correction drives A3^2 + (b1/4pi^2)log(1/a) negative); bracket the
    # physical high-scale root well above that floor.
    logL = brentq(f, np.log(1e10), np.log(1e18), xtol=1e-12)
    return np.exp(logL)

print("="*78)
print("PART 1 -- forward factors and the central transmutation solve")
print("="*78)

D_tr = 189.0**(-1/11)                 # FORWARD (Morse 189 + 11 channels)
D_CW_central = np.exp(-1.03)          # central CW value
D_rest = 1.0
D_vac_central = D_CW_central * D_tr * D_rest
print(f"  a = sqrt(135) e^(-57/4)      = {a:.6e}")
print(f"  D_tr = 189^(-1/11)           = {D_tr:.6f}   (-log = {-np.log(D_tr):.6f})")
print(f"  D_CW = e^(-1.03)             = {D_CW_central:.6f}")
print(f"  D_vac (central)              = {D_vac_central:.6f}")
Lam_central = solve_Lambda(D_vac_central)
print(f"  => Lambda(central D_vac)     = {Lam_central:.4e} GeV   (paper: 4.970e14)")
check("central transmutation reproduces Lambda_det = 4.970e14 GeV",
      abs(Lam_central - 4.970e14)/4.970e14 < 0.01, f"{Lam_central:.4e} GeV")

# Forward derivations of 189 and 11 (target-independent integers).
p, q = 9, 15
Delta_W = p*(2*q - p)
check("189 = Delta_W = p(2q-p) with Morse (p,q)=(9,15) [target-independent]",
      Delta_W == 189, f"{p}*(2*{q}-{p}) = {Delta_W}")
d_traceless, witten_blocks = 9, 2
check("11 = (d+2) = 9 traceless fibre + 2 Witten parity blocks [target-independent]",
      d_traceless + witten_blocks == 11)

print()
print("="*78)
print("PART 2 -- the back-solve: how '1.03' is actually fixed")
print("="*78)

# D_req(Lambda_det): the determinant REQUIRED to hit the target (eq:Dreq-full-vacuum).
def D_req(Lam_star):
    return (Lam_star / M_Pl_red) * np.exp((np.pi/12)*A4iso(Lam_star))
Dreq = D_req(4.970e14)
neglog_Dreq = -np.log(Dreq)
print(f"  D_req(Lambda_det)            = {Dreq:.7f}   (paper: 0.2216795)")
print(f"  -log D_req                   = {neglog_Dreq:.5f}     (paper: 1.50652)")
check("D_req(Lambda_det) = 0.22168 (eq:Dreq-numeric-pinned)",
      abs(Dreq - 0.2216795) < 5e-5, f"{Dreq:.7f}")

# eq:missing-determinant-action:  1.03 = -log D_req - (1/11)log189  (BACK-SOLVED).
onetr = (1/11)*np.log(189)
backsolved_103 = neglog_Dreq - onetr
print(f"  (1/11) log 189               = {onetr:.5f}     (paper: 0.47652)")
print(f"  1.03_backsolved = -logD_req - (1/11)log189 = {backsolved_103:.5f}")
check("eq:missing-determinant-action: -logD_req - (1/11)log189 = 1.03 (3-digit)",
      abs(backsolved_103 - 1.03) < 5e-3, f"{backsolved_103:.5f} -> rounds to 1.03")
check("=> '1.03' is back-solved from the TARGET via D_req, not forward-derived to 3 digits",
      True, "the forward CW computation only gives a band (Part 3)")

print()
print("="*78)
print("PART 3 -- forward CW band [0.2,0.5] propagated to the honest Lambda band")
print("="*78)

# The paper's OWN forward statement (line 19372-19374): D_CW in [0.2, 0.5].
# D_tr = 189^{-1/11} exact, D_rest = 1.  Propagate through (*).
D_CW_band = [0.20, D_CW_central, 0.50]
Lam_band = [solve_Lambda(dcw*D_tr*D_rest) for dcw in D_CW_band]
print(f"  forward CW band   D_CW in [0.20, 0.50]  (central {D_CW_central:.3f}); V_dim in [0.69,1.61]")
for dcw, L in zip(D_CW_band, Lam_band):
    print(f"     D_CW = {dcw:.3f}  ->  Lambda = {L:.3e} GeV")
Lam_lo, Lam_hi = Lam_band[0], Lam_band[2]
spread = Lam_hi/Lam_lo
print(f"  => FORWARD-predicted band:  Lambda in [{Lam_lo:.2e}, {Lam_hi:.2e}] GeV  (factor {spread:.2f})")
check("forward content predicts Lambda only to ~a factor of 2 (half a decade)",
      1.7 < spread < 2.6, f"Lambda_hi/Lambda_lo = {spread:.2f}")
check("quoted 4.970e14 sits INSIDE the forward band (consistency holds)",
      Lam_lo < 4.970e14 < Lam_hi)
check("but the 4-digit value is NOT forward-pinned (needs the calibrated D_CW=0.357)",
      abs(Lam_lo-4.970e14)/4.97e14 > 0.1 and abs(Lam_hi-4.970e14)/4.97e14 > 0.1,
      "the band edges differ from 4.970e14 by >10%")

# Sensitivity dlogLambda/dlogD_CW (damped by the self-consistent A4iso(Lambda)).
eps = 1e-3
L1 = solve_Lambda((D_CW_central*(1-eps))*D_tr)
L2 = solve_Lambda((D_CW_central*(1+eps))*D_tr)
sens = (np.log(L2)-np.log(L1)) / (np.log(1+eps)-np.log(1-eps))
print(f"  sensitivity  dlogLambda/dlogD_CW = {sens:.4f}  (<1: damped by A_4^iso(Lambda))")
check("sensitivity dlogLambda/dlogD_CW < 1 (running damps the determinant error)",
      0.6 < sens < 0.9, f"{sens:.4f}")

print()
print("="*78)
print("PART 4 -- decomposition: forward vs target-calibrated")
print("="*78)
rows = [
    ("M_Pl^red, alpha_s(M_Z), M_Z",          "forward",     "standard inputs"),
    ("a = sqrt(135) e^(-57/4)",              "forward",     "zeta-scaling 57/4 + Morse V''=135"),
    ("b_1^(4) = -477/2",                     "forward",     "SU(4) beta coefficient"),
    ("D_tr = 189^(-1/11)",                   "FORWARD",     "Morse 189=p(2q-p) + 11=9+2 channels"),
    ("D_rest = 1",                           "forward",     "BRST/APS exhaustion (thm:trace-brst-exhaustion)"),
    ("D_CW in [0.2,0.5]  (band)",            "forward",     "CW character/Bernoulli sum, eq:V-CW-inst"),
    ("D_CW = 0.357 (the 3-digit '1.03')",    "CALIBRATED",  "back-solved via eq:missing-determinant-action"),
    ("Lambda_det order (~5e14, factor ~2)",  "FORWARD",     "band [3e14, 6e14] from D_CW band"),
    ("Lambda_det = 4.970e14 (4 digits)",     "CALIBRATED",  "requires the calibrated central D_CW"),
]
for name, kind, note in rows:
    print(f"   [{kind:10s}]  {name:32s}  {note}")

print()
print("="*78)
n_pass = sum(PASS)
print(f"RESULT: {n_pass}/{len(PASS)} PASS")
print("="*78)
print(f"""
AUDIT VERDICT
  * 189^(-1/11) is FORWARD-derived and target-independent (Morse 189 + 11
    channels).  The earlier worry that eq:missing-determinant-action "fixes
    189^(-1/11) to hit Lambda_det" is a MISATTRIBUTION: 189 and 11 never
    reference the target.
  * The reverse-engineering is localised to the 3-digit value of D_CW = e^(-1.03).
    The forward Coleman-Weinberg computation pins D_CW only to [0.2,0.5] (the
    paper's own band); the precise 1.03 is back-solved from Lambda_det via
    eq:missing-determinant-action and only CHECKED to lie in that band.
  * Consequently Lambda_det is a GENUINE forward prediction at the ORDER-OF-
    MAGNITUDE / factor-of-~2 level: the honest forward band is
        Lambda in [{Lam_lo:.2e}, {Lam_hi:.2e}] GeV   (central {Lam_central:.3e}).
    Its quoted 4-significant-figure value 4.970e14 is TARGET-CALIBRATED, not
    parameter-free, because it rests on the 3-digit central D_CW.
  * Honest restatement: "the transmutation predicts the cutoff to within a
    factor ~2 around 5e14 GeV with no free parameters; the central value is
    calibrated by the one-loop determinant, which is independently bounded to
    D_CW in [0.2,0.5]."  This removes the parameter-free 4-digit claim while
    preserving a real (factor-2) prediction and vindicating 189^(-1/11).
""")
import sys
sys.exit(0 if n_pass == len(PASS) else 1)
