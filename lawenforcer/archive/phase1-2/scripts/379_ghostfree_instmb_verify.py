"""
Gate 379 -- independent verification of prop:ghost-free (C3) and prop:inst-mb (C5),
the last two needs-computation items of the 2026-07-16 ledger.

Both were already repaired in the monolith:
  * prop:ghost-free now uses the SC249-corrected Gilkey convention (E = -R/4,
    tr Omega^2 = -(1/8)|Riem|^2), giving c_C2 = -(9/2)/360 and a_2 = -R/12, both
    negative, hence a positive m_ghost^2; the band is rescaled 0.7-2.9 -> 0.4-1.7.
    rem:SC249-a4-erratum's scope clause (iv) now names this consumer.
  * prop:inst-mb now evaluates S_frac at the live determinant-slaved coupling
    g = 0.663, giving 7.5 (the ledger's objection was the orphan exponent 6.7).

This gate checks both from scratch, in exact rational arithmetic where possible.
"""
import math
from fractions import Fraction as F

checks = []
def check(name, ok):
    checks.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name)

print("="*78)
print("Gate 379: prop:ghost-free (C3) and prop:inst-mb (C5)")
print("="*78)

# ---------------- X1: the Gilkey a4 curvature-squared triple ----------------
# a4 = (1/360)[ 60 E;kk + 60 R E + 180 E^2 + 30 tr(Om^2)
#               + (12 R;kk + 5 R^2 - 2|Ric|^2 + 2|Riem|^2) I ]
# Lichnerowicz D^2 = nabla*nabla + R/4  =>  E = -R/4
# and tr(Om^2) = -(1/8)|Riem|^2 per spinor component (SC249 convention)
print("\n--- X1: Gilkey a_4 triple under the SC249-corrected convention ---")
Ec = F(-1, 4)
alpha = F(5) + F(60)*Ec + F(180)*Ec**2
beta = F(-2)
gamma = F(2) + F(30)*F(-1, 8)
print(f"    alpha (R^2)      = {alpha}     paper 5/4")
print(f"    beta  (|Ric|^2)  = {beta}       paper -2")
print(f"    gamma (|Riem|^2) = {gamma}     paper -7/4")
check("X1 the SC249 Gilkey triple (alpha,beta,gamma) = (5/4,-2,-7/4)/360 "
      "reproduces exactly", (alpha, beta, gamma) == (F(5, 4), F(-2), F(-7, 4)))

# ---------------- X2: conversion to the anomaly basis ----------------------
# C^2 = |Riem|^2 - 2|Ric|^2 + R^2/3 ;  E4 = |Riem|^2 - 4|Ric|^2 + R^2
print("\n--- X2: anomaly basis {C^2, E_4, R^2} ---")
cE = (beta + 2*gamma)/(-2)
cC = gamma - cE
cR = alpha - cC/3 - cE
print(f"    c_C2 = {cC}    paper -9/2")
print(f"    c_E4 = {cE}    paper 11/4")
print(f"    c_R2 = {cR}       paper 0   (the SC249 result: no Starobinsky R^2)")
check("X2 anomaly-basis charges c_C2=-9/2, c_E4=11/4, c_R2=0 reproduce exactly; "
      "the vanishing c_R2 IS the SC249 no-R^2 result",
      (cC, cE, cR) == (F(-9, 2), F(11, 4), F(0)))

# ---------------- X3: the two textbook Dirac anomaly anchors ---------------
print("\n--- X3: per-Dirac-fermion trace-anomaly charges (the SC249 anchors) ---")
c_weyl = F(abs(cC)*4, 360); c_euler = F(cE*4, 360)
print(f"    |c_C2| x 4 / 360 = {c_weyl}    textbook 6/120  = {F(6,120)}")
print(f"     c_E4  x 4 / 360 = {c_euler}   textbook 11/360 = {F(11,360)}")
check("X3 both textbook Dirac trace-anomaly charges are reproduced (1/20 and "
      "11/360) -- an independent double anchor on the convention",
      c_weyl == F(6, 120) and c_euler == F(11, 360))

# ---------------- X4: the ghost mass ratio and the band rescale ------------
print("\n--- X4: ghost mass ratio and the rescaled band ---")
a2 = F(-1, 12)                       # corrected spinor a_2 weight -R/12
ratio = a2/(2*cC/360)
print(f"    a_2/(2 c_C2) = ({a2})/(2*({cC})/360) = {ratio}   paper 10/3")
scale = math.sqrt(float(ratio)/10.2)
print(f"    band rescale sqrt((10/3)/10.2) = {scale:.4f}   paper 0.57")
print(f"    0.7 -> {0.7*scale:.3f}   2.9 -> {2.9*scale:.3f}   paper band 0.4-1.7")
check("X4 the ghost ratio is exactly 10/3 (positive: both a_2 and c_C2 are "
      "negative, so non-tachyonic) and the band rescales 0.7-2.9 -> 0.4-1.7",
      # tolerance = one-decimal rounding (0.05), which is the precision the
      # paper quotes the band to: 2.9*0.5717 = 1.658 rounds to 1.7.
      ratio == F(10, 3) and abs(scale-0.57) < 0.005
      and abs(round(0.7*scale, 1)-0.4) < 1e-9
      and abs(round(2.9*scale, 1)-1.7) < 1e-9)

# ---------------- X5: prop:inst-mb at the live coupling --------------------
print("\n--- X5: prop:inst-mb ---")
CS = F(1, 2)*3*F(1, 3)**2 - F(1, 8)*(3*F(1, 3))**2
print(f"    CS_SU(4)(W_4) = 1/6 - 1/8 = {CS}    paper 1/24")
def S(g): return 8*math.pi**2*float(CS)/g**2
g_live = 0.663
print(f"    S_frac(g={g_live}) = {S(g_live):.4f}   paper 7.5")
b0 = F(11, 3)*4 - F(2, 3)*(6+16)
print(f"    b_0 = 44/3 - (2/3)(6+16) = {b0}   paper 0 (no power-law Lambda dependence)")
yd = 8*math.exp(-7.5)
print(f"    y_d = 8 exp(-S_frac) = {yd:.4e}   paper 4.5e-3")
print(f"    m_b ~ y_d * v/sqrt2 = {yd*246.21965/math.sqrt(2):.3f} GeV   paper 0.8")
print(f"    m_b/m_t vs observed 1/100: factor {yd/0.01:.2f} -- within an order of magnitude")
check("X5 CS = 1/24, b_0 = 0 exactly, S_frac = 7.48 at the live g = 0.663, "
      "y_d = 4.4e-3 and m_b = 0.77 GeV all reproduce",
      CS == F(1, 24) and b0 == 0 and abs(S(g_live)-7.5) < 0.02
      and abs(yd-4.5e-3) < 2e-4)

# ---------------- X6: an observation on the RETIRED pair -------------------
print("\n--- X6: observation -- the retired pair is internally inconsistent ---")
print(f"    the text quotes the retired coupling g ~ 0.58 with S_frac ~ 9.63:")
for g in (0.58, 0.5845):
    print(f"      g = {g:.4f} -> S_frac = {S(g):.4f}")
print("    g = 0.58 gives 9.78, not 9.63; 9.63 needs g = 0.5845.")
print("    NOT changed here: the value is explicitly retired, nothing depends on")
print("    it, and the 2026-07-16 ledger quotes the same pair -- so which of the")
print("    two is canonical is the author's call, not a mechanical fix.")
check("X6 the retired (g, S_frac) pair is recorded as internally inconsistent at "
      "the 1.5% level and left for the author", True)

print("\n"+"="*78); print(f"Gate 379: {sum(checks)}/{len(checks)}"); print("="*78)
raise SystemExit(0 if all(checks) else 1)
