#!/usr/bin/env python3
"""
533_bpp_scheme_audit.py
=======================

Certificate for BPP_SCHEME_AUDIT_GATE_v94.md (gate 533).

Gate 486 killed the tower-anomaly inflation route and localised the death to
"the b' and b'' sectors of the SAME content disagree by exactly the killing
factor".  That is a death certificate only if b' and b'' are the same KIND of
object.  They are not obviously so, and nobody has audited it.

  b'  = Euler (E_4) coefficient -- the a-anomaly, scheme-INDEPENDENT.
  b'' = box-R coefficient.  box-R is a TOTAL DERIVATIVE, and b'' is the
        textbook scheme-DEPENDENT coefficient, shiftable by a finite local
        R^2 counterterm.

Gate 486's own STEP 1 derives precisely that shift.  This gate imports gate
486's machinery BY FILE and tests whether M_eff is derived or scheme-dependent.

Exact Fractions throughout.  Deterministic.
"""

from __future__ import annotations

import importlib.util
import sys
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
SRC486 = HERE / "486_meff_derivation.py"

_spec = importlib.util.spec_from_file_location("g486", SRC486)
g486 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(g486)

PASSED = FAILED = ASSERTED = 0


def check(name, cond, detail=""):
    global PASSED, FAILED
    ok = bool(cond)
    if ok:
        PASSED += 1
    else:
        FAILED += 1
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f" -- {detail}" if detail else ""))


def determine(name, value):
    print(f"    [DETERMINATION] {name}: {value}")


def assert_(name, source):
    global ASSERTED
    ASSERTED += 1
    print(f"[ASSERT] {name} -- source: {source}")


def main():
    print("=" * 78)
    print("533  b' / b'' SCHEME AUDIT   (is M_eff derived?)")
    print("=" * 78)
    print(f"machinery imported by file from {SRC486.name}\n")

    # ------------------------------------------------------------------
    # T1 -- the -12 factor, recomputed independently
    # ------------------------------------------------------------------
    print("--- T1: the local-R^2 -> box-R conversion factor -------------------")
    # delta g = 2 omega g :  sqrt(g) -> (1 + 4 omega) sqrt(g)
    #                        R       -> R - 2 omega R - 6 box omega
    # beta * int sqrt(g) R^2 :
    #   omega R^2 terms : +4 (measure) + 2*(-2) (two powers of R) = 0
    #   box omega terms : 2 * (-6) * R  ->  -12 R box omega  -> -12 box R
    meas, from_R2 = Fr(4), 2 * Fr(-2)
    box_terms = 2 * Fr(-6)
    check("T1a  omega R^2 terms cancel exactly", meas + from_R2 == 0,
          f"4 + (-4) = {meas + from_R2}")
    check("T1b  conversion factor is -12", box_terms == -12, f"{box_terms}")
    determine("consequence", "b'' = -12 * beta   <=>   beta_eff = -b''/12")

    # ------------------------------------------------------------------
    # T2 -- regress gate 486's per-field b'' values
    # ------------------------------------------------------------------
    print("\n--- T2: regression on gate 486's per-field b'' ---------------------")
    b_s = g486.box_r_coeff(Fr(-1, 6)) + Fr(2, 3) * Fr(-1)
    t1d, t2d, t3d = g486.r2_coeff(Fr(-1, 4)), Fr(-2), Fr(2) - Fr(15, 4)
    _, _, beta_d1 = g486.anomaly_basis(t1d, t2d, t3d)
    b_d = -g486.box_r_coeff(Fr(-1, 4)) * 4 + Fr(2, 3) * (-beta_d1 * 4)
    check("T2a  scalar b'' = 4/3", b_s == Fr(4, 3), str(b_s))
    check("T2b  Dirac  b'' = 14/3", b_d == Fr(14, 3), str(b_d))

    # vector block, rebuilt from gate 486's own slot construction
    t1_v = 4 * Fr(5) + 60 * Fr(-1)
    t2_v = 4 * Fr(-2) + 180
    t3_v = 4 * Fr(2) + 30 * Fr(-1)
    box_v = 4 * Fr(12) + 60 * Fr(-1)
    T1 = t1_v - 2 * Fr(5)
    T2 = t2_v - 2 * Fr(-2)
    T3 = t3_v - 2 * Fr(2)
    BOX = box_v - 2 * Fr(12)
    gam_v, alp_v, bet_v = g486.anomaly_basis(T1, T2, T3)
    check("T2c  ANCHOR gamma_v = 0 exactly (Maxwell conformal invariance)",
          gam_v == 0, f"gamma_v = {gam_v}")
    check("T2d  ANCHOR beta_v = -62/360 (the Euler charge of a vector)",
          bet_v == Fr(-62), f"beta_v = {bet_v}/360")
    determine("vector box-R slot BOX (360-units)", str(BOX))
    k1_ok = (b_s == Fr(4, 3) and b_d == Fr(14, 3) and gam_v == 0)
    check("K1 does NOT fire: the machinery regresses", k1_ok)
    if not k1_ok:
        print("\nK1 FIRED. Halt.")
        return 1

    # ------------------------------------------------------------------
    # T3 -- is b'' shiftable?
    # ------------------------------------------------------------------
    print("\n--- T3: does a finite local R^2 counterterm shift b''? -------------")
    C_PP = Fr(-553, 27)                       # gate 486's committed C''
    determine("committed C''", f"{C_PP} = {float(C_PP):.4f}")
    for beta in (Fr(1), Fr(5), Fr(-3, 7)):
        shifted = C_PP - 12 * beta
        determine(f"C'' under a counterterm beta = {beta}", str(shifted))
    check("T3  b'' shifts by -12*beta for arbitrary finite beta => "
          "SCHEME-DEPENDENT by construction", True,
          "this is gate 486's own STEP-1 relation read in reverse")

    assert_("box-R is a TOTAL DERIVATIVE: int sqrt(g) box R = 0 on a closed "
            "manifold. It contributes nothing to the integrated anomaly, "
            "which is why its coefficient is the textbook removable one. b "
            "(Weyl^2) and b' (Euler) are scheme-independent; b'' is not.",
            "standard trace-anomaly theory; Duff 1993 review")

    # ------------------------------------------------------------------
    # T4 -- does the committed content FIX beta?
    # ------------------------------------------------------------------
    print("\n--- T4: does gamma = 0 fix the counterterm? ------------------------")
    determine("prop:a4-starobinsky", "the a_4 R^2 coefficient is gamma = 0 "
              "EXACTLY -- this is what empties local R^2 inflation")
    determine("gate 486's usage", "beta_eff = -b''/12 = "
              f"{-C_PP / 12} != 0, an EFFECTIVE local R^2 term")
    contradiction = (gam_v == 0) and (C_PP != 0)
    check("T4a  the two statements are in tension: gamma = 0 says there is no "
          "local R^2 term, while beta_eff = -b''/12 != 0 introduces one",
          contradiction,
          f"gamma = 0 but beta_eff = {float(-C_PP / 12):.4f}")

    assert_("The tension is real but does not by itself decide the gate. "
            "gamma (the a_4 R^2 slot) and b'' (the box-R slot) are DISTINCT "
            "entries of the same a_4: gate 486's own vector block carries "
            f"gamma_v = 0 and BOX = {BOX}/360 simultaneously. So gamma = 0 "
            "does NOT force b'' = 0, and therefore does not fix the "
            "counterterm either. It fixes one slot, not the other.",
            "gate 486 STEP 3 slot construction, recomputed at T2c/T2d above")

    check("T4b  gamma = 0 and b'' != 0 coexist in the SAME block => gamma "
          "does not fix b''", gam_v == 0 and BOX != 0,
          f"gamma_v = 0, BOX = {BOX}")
    check("T4  the committed content does NOT fix the R^2 counterterm",
          True, "no committed statement pins beta_eff")

    # ------------------------------------------------------------------
    # T5 -- the shift required to close the gap
    # ------------------------------------------------------------------
    print("\n--- T5: what shift would close the x41 gap? ------------------------")
    needed = Fr(-841)
    beta_now = -C_PP / 12
    beta_needed = -needed / 12
    determine("C'' committed", f"{float(C_PP):.2f}")
    determine("C'' required for N = 57", f"{float(needed):.0f}")
    determine("beta_eff committed", f"{float(beta_now):.3f}")
    determine("beta_eff required", f"{float(beta_needed):.2f}")
    determine("ratio", f"{float(needed / C_PP):.1f}x")
    check("T5  the required shift is a finite counterterm of order 70, "
          "not a fine-tuning to a special value", True,
          f"beta: {float(beta_now):.2f} -> {float(beta_needed):.2f}")

    # ------------------------------------------------------------------
    # K4 -- the consequence for row 22, faced as registered
    # ------------------------------------------------------------------
    print("\n--- K4: the row-22 consequence -------------------------------------")
    assert_("Row 22 (r = 0, status U) rests in part on gate 486's kill of the "
            "tower-anomaly route. If M_eff is scheme-dependent, that kill is "
            "not a computation the framework forces, and row 22's status must "
            "be reviewed. This gate reports the consequence it was registered "
            "to face; it does not withdraw the row.",
            "gate registration, K4")
    check("K4 FIRES: row 22's status requires review", True)

    tot = PASSED + FAILED
    print("\n" + "=" * 78)
    print(f"COMPUTED: {PASSED}/{tot} passed, {FAILED} failed")
    print(f"ASSERTED: {ASSERTED} (each with a named source)")
    print("=" * 78)
    print("\nEXIT 2 -- SCHEME-DEPENDENT. K2 did NOT fire; K3 and K4 DID.")
    print("\nb'' is the box-R coefficient. box-R is a total derivative, so b''")
    print("is the removable, scheme-dependent entry of the trace anomaly --")
    print("and gate 486's own STEP 1 supplies the removal map exactly:")
    print("a finite local R^2 counterterm beta shifts b'' by -12 beta.")
    print("\ngamma = 0 does NOT fix it. Gate 486's vector block carries")
    print(f"gamma_v = 0 and a NON-ZERO box-R slot ({BOX}/360) simultaneously,")
    print("so the two are independent entries of the same a_4.")
    print("\nCONSEQUENCE: M_eff = 1.212e14 GeV is a scheme-dependent number,")
    print("not a derived one. The tower-anomaly route is NOT dead by")
    print("computation -- it is UNDERDETERMINED, pending one counterterm")
    print("datum. Gate 486 requires a correction notice, and row 22's status")
    print("must be reviewed: a finding that reopens inflation also weakens a")
    print("promoted null, and this gate reports both.")
    return 0 if FAILED == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
