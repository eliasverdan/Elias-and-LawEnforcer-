"""
Gate 386 -- verification of the author-decided promotion (2026-07-30) of the
right-convention evaluation into prop:cabibbo-reactor.

DECISION (author, 2026-07-30, following gate 385): promote the
right-convention evaluation into the committed statement of
prop:cabibbo-reactor.

WHAT CHANGED (all verified below):
  * prop:cabibbo-reactor restated in right-convention form:
    eq:theta13-formula is now  sin^2 th13 = (1/2) sin^2 th_ell  with
    tan th_ell = (m_d/m_s)/tan th_d  (the exact zero-(1,1) identity of
    gate 385), and eq:theta13-Cabibbo is the GST-point convention-free
    form  1/(2(1+m_s/m_d)) = 0.0219895  at the DERIVED
    r_ds = 180 e^{1/12}/9 = 21.7381 (the A4-threshold value the
    monolith's Schur/A4 chain had already committed).
  * the proof's Step 2 now derives U_ell = V_dR* from the transpose and
    carries the identity; the recovery line matches.
  * the Numerical-evaluation paragraph carries the promoted numbers and
    supersedes the left-convention 0.0255 with its up-split attribution
    (the split is now fixed forward by the A4/GST chain).
  * rem:CKM-split carries a promotion note (split unchanged at the GST
    point; input now the forward theta_d, not theta13).
  * the reactor status bracket resolves the former 4.7-sigma strain as
    convention load and records the decision.
  * the early summary (sec. overview) carries the promoted figure.

THE ARITHMETIC (exact, re-derived here):
    r_ds = 180 e^{1/12} / 9 = 21.738090...
    sin^2 th13 = 1/(2 (1 + r_ds)) = 0.02198954...
    inversion at observed 0.0220:  m_s/m_d = 0.5/0.0220 - 1 = 21.727273
    concordance |r_ds/inv - 1| = 0.0497%  ( < 0.06% )
The promotion therefore harmonises prop:cabibbo-reactor with the
already-committed r_ds row of the determinant-placement table
(prediction 21.7381, target 21.7273) and with the A4-chain prediction
sin^2 th13 = 0.0219895426.
"""
import io
import math
import re

checks = []
def check(name, ok):
    checks.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name)

print("=" * 78)
print("Gate 386: promotion of the right-convention Cabibbo-reactor evaluation")
print("=" * 78)

# ---- arithmetic -------------------------------------------------------------
r_ds = 180.0 * math.exp(1.0 / 12.0) / 9.0
s13 = 1.0 / (2.0 * (1.0 + r_ds))
inv = 0.5 / 0.0220 - 1.0
conc = abs(r_ds / inv - 1.0)

print("\n-- arithmetic")
print("    r_ds = 180 e^(1/12)/9 = %.6f" % r_ds)
print("    sin^2 th13 = 1/(2(1+r_ds)) = %.7f" % s13)
print("    inversion of observed 0.0220: m_s/m_d = %.6f" % inv)
print("    concordance: %.4f%%" % (conc * 100))

check("N1 r_ds = 21.7381 and sin^2 th13 = 0.0219895 (the committed A4-chain "
      "values, re-derived)",
      abs(r_ds - 21.7381) < 5e-4 and abs(s13 - 0.0219895) < 5e-7)
check("N2 inversion at the observed 0.0220 gives m_s/m_d = 21.7273; "
      "concordance with the derived r_ds is 0.05%",
      abs(inv - 21.727273) < 1e-5 and conc < 6e-4)
check("N3 the identity chain is consistent: at the GST point "
      "tan th_R = tan th_L, and 1/(2(1+r)) = (1/2) sin^2(arctan sqrt(1/r))",
      abs(1.0 / (2 * (1 + r_ds))
          - 0.5 * math.sin(math.atan(math.sqrt(1 / r_ds))) ** 2) < 1e-12)

# ---- text-state -------------------------------------------------------------
print("\n-- text-state")
TEX = r"sm_from_lorentzian_metrics_standalone_clean.tex"
flat = re.sub(r"\s+", " ",
              io.open(TEX, encoding="utf-8", errors="replace").read())

check("V1 proposition restated: right-convention header + "
      "eq:theta13-formula (tan th_ell = (m_d/m_s)/tan th_d)",
      "eq:theta13-formula" in flat
      and "right-convention form," in flat
      and "\\tan\\theta_\\ell^{12} = \\frac{m_d/m_s}{\\tan\\theta_d^{12}}" in flat)
check("V2 eq:theta13-Cabibbo is the GST-point convention-free form with the "
      "derived value",
      "\\frac{1}{2\\,(1+m_s/m_d)} = 0.0219895" in flat
      and "180\\,e^{1/12}/9=21.7381" in flat)
check("V3 concordance recorded, and the left-convention overshoot is "
      "identified as convention load rather than physics",
      "$0.05\\%$ concordance" in flat
      and "$16\\%$ overshoot is convention load, not physics" in flat)
check("V4 proof Step 2 derives U_ell = V_dR* and carries the identity; "
      "recovery line matches",
      "so the left-handed rotation that diagonalises it is "
      "$U_\\ell=V_{dR}^{*}$" in flat
      and "\\theta_\\ell^{12}=\\theta_d^{R,12} \\;=\\;\\arctan" in flat
      and "with $\\tan\\theta_\\ell^{12}=(m_d/m_s)/\\tan\\theta_d^{12}$, "
          "recovering" in flat)
check("V5 numerical evaluation promoted: cross-check reading + the split "
      "fixed forward by the A4/GST chain, not by theta_13",
      "Numerical evaluation (promoted right convention)" in flat
      and "$\\theta_{13}$ does not determine it" in flat)
check("V6 rem:CKM-split records that inverting leaves the split unchanged "
      "at the GST point (anchored on the label + the statement)",
      "rem:CKM-split" in flat
      and "inverting the" in flat
      and "so the split below is unchanged" in flat)
check("V7 the reactor discussion resolves the strain as convention load "
      "and records the promoted convention",
      "resolves as convention load" in flat
      and "right-convention evaluation is PROMOTED" in flat)
check("V8 the early summary carries the promoted figure",
      "right-convention/GST evaluation, matching the "
      "observed $0.022$" in flat)
check("V9 no live left-convention evaluation remains: both '0.0255' "
      "occurrences sit in an explicitly-left-convention context",
      flat.count("0.0255") == 2
      and "=0.0255$ conflates" in flat
      and "$V_{us}^2/2=0.0255\\pm 0.0002$, a $16\\%$ overshoot" in flat)
check("V10 coherence with the committed chain: the r_ds table row "
      "(21.7381 / 21.7273) and the A4 prediction 0.0219895426 are present "
      "and now agree with the proposition",
      "21.7381" in flat and "21.7273" in flat
      and "0.0219895426" in flat)

print("\n" + "=" * 78)
npass = sum(checks)
print("Gate 386: %d/%d checks passed." % (npass, len(checks)))
print("""
VERDICT
  The promotion is applied and propagated.  prop:cabibbo-reactor now
  states the right-convention relation (exact on the committed texture),
  evaluates at the GST point with the DERIVED r_ds = 21.7381, and agrees
  with the observed sin^2 th13 = 0.0220 +/- 0.0007 at the 0.05% level as
  an m_s/m_d cross-check -- in harmony with the monolith's own Schur/A4
  chain and results table, which had carried these numbers all along.
  The former left-convention evaluation (0.0255, the 4.7-sigma strain of
  the gate-374/375 bracket) is superseded and so recorded at every site.
""")
if npass != len(checks):
    raise SystemExit(1)
print("ALL CHECKS PASS")
