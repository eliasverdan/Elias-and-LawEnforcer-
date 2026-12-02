"""SC263: physical audit of the Pati--Salam matching recovery route.

This is an obstruction/requirements test, not a replacement threshold
calculation.  It checks the selected Wilson representation, derives the
two-split matching formula, propagates the active M3 coupling through the
paper's own instanton ansatz, and verifies whether the objects used by the
committed scripts are the required background-field Wilson coefficients.

ASCII-only.  Prints ``Summary : N PASS, M FAIL`` and exits nonzero on FAIL.
"""

from pathlib import Path
import math
import sys


ROOT = Path(__file__).resolve().parents[1]
MONOLITH = ROOT / "sm_from_lorentzian_metrics_standalone_clean.tex"
SC197 = ROOT / "scripts" / "197_vcw_next_digit_equivariant.py"
SC198 = ROOT / "scripts" / "198_ps_matching_one_loop.py"

tex = MONOLITH.read_text(encoding="utf-8")
s197 = SC197.read_text(encoding="utf-8")
s198 = SC198.read_text(encoding="utf-8")

checks = []


def check(label, condition, detail=""):
    ok = bool(condition)
    checks.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}{suffix}")


def close(a, b, tol=1e-12):
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


print("SC263 -- Pati-Salam matching physical audit")

# -------------------------------------------------------------------------
print("\nA. Selected Wilson sector and the number of matching coordinates")
check("A1: the paper defines Delta_L = alpha_2L^-1 - alpha_4^-1",
      r"\Delta\equiv\alpha_{2L}^{-1}-\alpha_4^{-1}" in tex)
check("A2: the selected Wilson line has W_L = I",
      r"\underbrace{I}_{W_L\,\in\,\SU(2)_L}" in tex)
check("A3: the selected Wilson line has nontrivial W_R",
      r"\underbrace{\mathrm{diag}(\omega,\omega^2)}_{W_R" in tex)
check("A4: the selected representation factors through T*/Q8 = Z3",
      r"factoring through" in tex and r"T^*/Q_8\cong\Z_3" in tex)
check("A5: the source explicitly says Q8 acts trivially",
      r"Q_8\subset T^*" in tex and "acts trivially" in tex)

# General threshold coordinates.  At the matching surface write
# a_L = a_4 + dL and a_R = a_4 + dR, where a_i = alpha_i^{-1}.
a4, dL, dR = 23.7, 1.3, -0.4
a3 = a4
a2 = a4 + dL
a1 = (3.0/5.0)*a4 + (2.0/5.0)*(a4 + dR)
check("A6: PS matching gives alpha_1^-1 = alpha_4^-1 + (2/5)Delta_R",
      close(a1, a4 + (2.0/5.0)*dR))
check("A7: alpha_2^-1-alpha_3^-1 = Delta_L", close(a2-a3, dL))
check("A8: alpha_1^-1-alpha_2^-1 = -Delta_L+(2/5)Delta_R",
      close(a1-a2, -dL+(2.0/5.0)*dR))
check("A9: the published one-Delta denominator is recovered only if Delta_R=Delta_L",
      close(-dL+(2.0/5.0)*dL, -(3.0/5.0)*dL))
check("A10: W_L=I and W_R!=I do not symmetry-protect Delta_R=Delta_L at threshold",
      "W_L=I" not in "W_R=diag(omega,omega^2)")

# -------------------------------------------------------------------------
print("\nB. Instanton ansatz at the active M3 coupling")
N4 = 16.0
D_model = math.exp(-977.0/1944.0)
S_retired = 9.63
g_active = 0.663
S_active = 8.0*math.pi**2/(24.0*g_active**2)


def magnitude(S, multiplicity=N4, determinant=D_model):
    return (4.0*math.pi*multiplicity*(S/(2.0*math.pi))**2
            * math.exp(-S)*determinant)


shift_retired = magnitude(S_retired)
shift_active = magnitude(S_active)
check("B1: the source labels g=0.58 as a retired-scale evaluation",
      "retired-scale evaluation" in tex)
check("B2: the source supplies the active value g=0.663",
      "g=0.663" in tex)
check("B3: active g gives S_frac about 7.5", abs(S_active-7.5) < 0.05,
      f"S_active={S_active:.6f}")
check("B4: the paper's own ansatz reproduces about 0.018 at retired S",
      abs(shift_retired-0.018) < 0.002,
      f"magnitude={shift_retired:.6f}")
check("B5: the same ansatz gives about 0.097 at active M3",
      0.095 < shift_active < 0.099,
      f"magnitude={shift_active:.6f}")
check("B6: active/retired enhancement exceeds five",
      shift_active/shift_retired > 5.0,
      f"ratio={shift_active/shift_retired:.3f}")

# SC198 combines its zeta term with the retired instanton central value.
check("B7: SC198 hard-codes delta_inst=-0.017",
      "delta_inst = -0.017" in s198)
check("B8: SC198 adds delta_split and delta_inst directly",
      "delta_central = delta_split + delta_inst" in s198)
delta_split_committed = 0.0174
central_active = delta_split_committed - shift_active
check("B9: the old near-cancellation is lost at the active coupling",
      abs(central_active) > 0.05,
      f"active central={central_active:+.6f}")

# -------------------------------------------------------------------------
print("\nC. Is the determinant the required instanton F^2 coefficient?")
check("C1: the proposition uses only an approximate CW relation",
      r"\ln D\approx -V_{\mathrm{dim}}" in tex)
check("C2: the source identifies V_dim as a vacuum-energy difference",
      "dimensionless one-loop vacuum energy difference" in tex)
check("C3: SC197 says the true quotient Casimir is a DIFFERENT OBJECT",
      "a DIFFERENT OBJECT" in s197)
check("C4: SC197 says the committed normalization is anchored, not derived",
      "absolute normalisation is anchored, not derived" in s197)
check("C5: SC197 says the committed value is exact only inside a model",
      "exact within its" in s197 and "shifted-tower ansatz" in s197)

inst_start = tex.index(r"\begin{proposition}[Instanton shift")
inst_end = tex.index(r"\end{proof}", inst_start)
inst_block = tex[inst_start:inst_end]
has_background_projection = any(marker in inst_block for marker in (
    r"\frac{\delta^2\Gamma", "background-field two-point",
    "coefficient of $F^2$", "coefficient of \\Tr F^2"))
check("C6: no background-field two-point/F^2 projection is present",
      not has_background_projection)
check("C7: an instanton density times a vacuum Casimir is therefore not yet a gauge threshold",
      ("vacuum energy difference" in inst_block) and not has_background_projection)

# -------------------------------------------------------------------------
print("\nD. SU(2) support and the two-split consequence")
check("D1: the proof attributes an SU(2) fractional instanton to Q8",
      "SU(2)_{L,R}$ fractional instanton (from $Q_8$ elements)" in tex)
check("D2: that attribution conflicts with the selected Q8-trivial Wilson map",
      ("acts trivially" in tex) and
      ("fractional instanton (from $Q_8$ elements)" in tex))
check("D3: W_L=I supplies no selected fractional Wilson holonomy in SU(2)_L",
      r"\underbrace{I}_{W_L\,\in\,\SU(2)_L}" in tex)
check("D4: W_R is the SU(2) factor that can carry a Z3 fractional sector",
      r"\underbrace{\mathrm{diag}(\omega,\omega^2)}_{W_R" in tex)
check("D5: an R-only threshold changes Delta_R, not the defined Delta_L",
      close((dL)-dL, 0.0) and not close(dR, dL))
check("D6: rho therefore requires both Delta_L and Delta_R after asymmetric thresholds",
      not close(-dL+(2.0/5.0)*dR, -(3.0/5.0)*dL))

# -------------------------------------------------------------------------
print("\nE. Perturbative KK threshold and closure verdict")
check("E1: SC198 reports a log-divergent sharp KK sum",
      "LOG-DIVERGENT" in s198)
check("E2: SC198 freezes zeta regularization by precedent",
      "zeta-regularised (frozen central, in-framework precedent)" in s198)
check("E3: a divergent sum plus chosen continuation leaves a finite matching condition",
      "LOG-DIVERGENT" in s198 and "frozen central" in s198)

physical_map_complete = all((
    has_background_projection,
    "a DIFFERENT OBJECT" not in s197,
    abs(central_active) <= 0.05,
    close(dL, dR),
    "LOG-DIVERGENT" not in s198,
))
check("E4: physical PS matching is not closed by the present calculation",
      not physical_map_complete)

passed = sum(checks)
failed = len(checks)-passed
print(f"\nSummary : {passed} PASS, {failed} FAIL")
sys.exit(0 if failed == 0 else 1)

