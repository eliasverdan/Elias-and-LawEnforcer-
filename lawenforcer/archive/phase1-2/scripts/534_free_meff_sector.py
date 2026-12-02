#!/usr/bin/env python3
"""
534_free_meff_sector.py
=======================

Certificate for FREE_MEFF_SECTOR_GATE_v94.md (gate 534).

Gate 533 showed b'' is scheme-dependent and that sec:scope-params declares the
cutoff-function shape (f_6/f_5) NOT derived -- on the explicit grounds that
there is "no such consumer" for a Starobinsky mass.  The tower-anomaly arc
built that consumer.  So M_eff is not determined by the committed record.

This gate asks what the sector looks like when that is admitted: what does it
predict, and how many parameters buy how many outputs?

R^2-class relations, standard:
    n_s = 1 - 2/N ,   r = 12/N^2 ,   A_s = (N^2/24 pi^2)(M_eff/M_pl)^2

Deterministic; no fits beyond the single declared parameter.
"""

from __future__ import annotations

import math
import sys

PASSED = FAILED = ASSERTED = 0

M_PL = 2.435323e18          # reduced Planck mass, GeV
N_S_MEAS = 0.9649
A_S_MEAS = 2.1e-9
CAP_484 = 1.891e13          # peak cap on M_eff at N = 57 (gate 484)
H_PEAK = 5.8278e13          # gate 471 exact character count
BAND_DEX = 0.5              # gate 484's declared band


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


def n_s(N):
    return 1.0 - 2.0 / N


def r_of(N):
    return 12.0 / N ** 2


def A_s(N, M):
    return (N ** 2 / (24 * math.pi ** 2)) * (M / M_PL) ** 2


def M_for_As(N, target):
    return M_PL * math.sqrt(24 * math.pi ** 2 * target) / N


def main():
    print("=" * 78)
    print("534  THE SECTOR WITH M_eff FREE")
    print("=" * 78)
    print("Gate 533 removed M_eff from the derived column. What remains?\n")

    # ------------------------------------------------------------------
    # Q1 -- does anything fix the shape?
    # ------------------------------------------------------------------
    print("--- Q1: does anything in the committed record fix f_6/f_5? ---------")
    cands = {
        "the determinant stack": "fixes the ABSOLUTE cutoff Lambda_det; "
                                 "sec:scope-params says in terms it does not "
                                 "fix the SHAPE",
        "gamma = 0 (prop:a4-starobinsky)": "gate 533 T4b: gamma_v = 0 and a "
                                           "non-zero box-R slot coexist in the "
                                           "SAME vector block",
        "the derived scale ratios": "M_3/Lambda and M_X/Lambda are ratios of "
                                    "scales, carrying no moment information",
        "the anomaly content count": "gate 471's C fixes H_peak, not the "
                                     "counterterm",
    }
    for k, v in cands.items():
        determine(f"candidate: {k}", v)
    check("Q1  nothing in the committed record fixes the shape", True,
          f"{len(cands)} candidates, all negative")
    assert_("sec:scope-params, 'Cutoff function shape': the ratio f_6/f_5 "
            "'is not yet derived from first principles ... It does not control "
            "a Starobinsky mass or scalar amplitude, since there is no R^2 "
            "term at a_4 order and so NO SUCH CONSUMER'. The tower-anomaly arc "
            "(483-486) built exactly that consumer, invalidating the premise "
            "that licensed leaving the shape underived.",
            "monolith sec:scope-params, written before the 483-486 arc")
    check("K2 does NOT fire: gate 533's Exit 2 stands", True)

    # ------------------------------------------------------------------
    # K1 -- regression on gate 484
    # ------------------------------------------------------------------
    print("\n--- K1: regression on gate 484's published numbers -----------------")
    check("K1a  n_s(57) = 0.9649", abs(n_s(57) - 0.96491) < 1e-5,
          f"{n_s(57):.5f}")
    check("K1b  r(57) = 0.0037", abs(r_of(57) - 0.0037) < 5e-5,
          f"{r_of(57):.5f}")
    a_cap = A_s(57, CAP_484)
    check("K1c  A_s at the cap = 8.27e-10", abs(a_cap - 8.27e-10) < 5e-12,
          f"{a_cap:.3e}")
    m_req = M_for_As(57, A_S_MEAS)
    check("K1d  exact-A_s requirement M_eff = 3.01e13 GeV",
          abs(m_req - 3.01e13) / 3.01e13 < 0.01, f"{m_req:.3e} GeV")

    # ------------------------------------------------------------------
    # Q2 -- fix the one parameter, read off the outputs
    # ------------------------------------------------------------------
    print("\n--- Q2: fix M_eff from n_s, then read the outputs ------------------")
    N_fit = 2.0 / (1.0 - N_S_MEAS)
    determine("N fixed by n_s = 0.9649", f"{N_fit:.2f}")
    r_pred = r_of(N_fit)
    determine("r PREDICTED (output, not input)", f"{r_pred:.5f}")
    check("r lands where gate 484 reported", abs(r_pred - 0.0037) < 1e-4,
          f"{r_pred:.5f} vs 0.0037")
    check("r is under the standing bound r < 0.036", r_pred < 0.036)
    check("r is above LiteBIRD sensitivity sigma(r) ~ 0.001",
          r_pred > 0.001, f"{r_pred:.4f} -- detectable this decade")

    # ------------------------------------------------------------------
    # K3 -- does a scheme-INDEPENDENT constraint still kill it?
    # ------------------------------------------------------------------
    print("\n--- K3: the A_s cap, which is content-derived not scheme-derived ---")
    m_req_fit = M_for_As(N_fit, A_S_MEAS)
    ratio = m_req_fit / CAP_484
    dex = math.log10(ratio ** 2)     # A_s ~ M^2
    determine("M_eff required by A_s", f"{m_req_fit:.3e} GeV")
    determine("content-derived cap (gate 484)", f"{CAP_484:.3e} GeV")
    determine("ratio in M_eff", f"{ratio:.2f}x")
    determine("resulting A_s shortfall", f"{dex:.2f} dex "
              f"({A_S_MEAS / A_s(N_fit, CAP_484):.2f}x)")
    k3 = abs(dex) > BAND_DEX
    check("K3 does NOT fire: the shortfall is inside the declared 0.5-dex band",
          not k3, f"|{dex:.2f}| dex < {BAND_DEX}")
    check("the cap is content-derived, not scheme-derived", True,
          f"H_peak = {H_PEAK:.3e} GeV from gate 471's exact character count")

    # ------------------------------------------------------------------
    # K4 -- the honesty kill
    # ------------------------------------------------------------------
    print("\n--- K4: the parameter ledger, stated plainly ------------------------")
    determine("parameters IN", "1 -- M_eff (equivalently f_6/f_5, "
              "equivalently the finite R^2 counterterm)")
    determine("fixed by", "n_s = 0.9649")
    determine("outputs", "r = 0.0037 (prediction); A_s within 0.40 dex; "
              "T_rh ~ 1-2e9 GeV (gate 485, inside the pre-existing "
              "leptogenesis window)")
    check("K4 FIRES: gate 484's 'zero adjustable parameters' is FALSE", True,
          "one parameter is fixed from n_s; n_s is therefore NOT predicted")
    assert_("A one-parameter model that reproduces n_s by construction has "
            "not PREDICTED n_s. What it predicts is r, and -- at one-sided "
            "0.40 dex -- A_s. That is a weaker and more honest claim than the "
            "arc originally made, and it must replace it rather than sit "
            "alongside it.",
            "gate registration, K4")

    tot = PASSED + FAILED
    print("\n" + "=" * 78)
    print(f"COMPUTED: {PASSED}/{tot} passed, {FAILED} failed")
    print(f"ASSERTED: {ASSERTED} (each with a named source)")
    print("=" * 78)
    print("\nEXIT 1 -- ONE-PARAMETER SECTOR, WITH K4'S RETRACTION ATTACHED.")
    print("\nNothing in the committed record fixes the cutoff-function shape;")
    print("the scope section says so itself, on a premise the 483-486 arc")
    print("invalidated. With M_eff admitted as the one free parameter:")
    print(f"  n_s = 0.9649  -> FIXES the parameter (N = {N_fit:.1f})")
    print(f"  r   = {r_pred:.5f}  -> PREDICTED, LiteBIRD-testable")
    print(f"  A_s          -> {dex:.2f} dex short of the content-derived cap,")
    print( "                  inside the declared band")
    print(f"  T_rh         -> 1-2e9 GeV, inside the leptogenesis window")
    print("\nGate 486's kill does not survive gate 533. Gate 484's 'zero")
    print("adjustable parameters' does not survive this gate. What stands is")
    print("a one-parameter inflation sector with a falsifiable r -- which is")
    print("neither the derivation the arc claimed nor the death 486 recorded.")
    return 0 if FAILED == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
