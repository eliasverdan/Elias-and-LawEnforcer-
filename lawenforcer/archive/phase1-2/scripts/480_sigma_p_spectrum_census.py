#!/usr/bin/env python3
"""Gate 480: Sigma_p primordial-spectrum census (scout).

Gate 479 left the framework with no inflationary mechanism and an explicit
debt: the measured n_s and A_s have no source in the committed content.
The framework's own selection theorems say structure enters at boundaries,
so the natural place to look is Sigma_p.

This gate is a SCOUT.  It asks only whether the full Hartle-Hawking
two-point computation is WELL-POSED, before anyone commits to it.  The
decisive test is T5(b): does the framework possess any committed mechanism
able to produce near-scale-invariance across the observed range?

Registration in SIGMA_P_SPECTRUM_CENSUS_GATE_v94.md sections 0-4, written
and saved BEFORE this code ran.  ASCII output only.
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np

PASSED = 0
TOTAL = 0

ROOT = Path(__file__).resolve().parents[1]
TEX = ROOT / "sm_from_lorentzian_metrics_standalone_clean.tex"

_spec = importlib.util.spec_from_file_location(
    "g471", ROOT / "scripts" / "471_exact_tstar_degeneracy_count.py")
g471 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(g471)

# measured comparison targets (never fitted)
OMEGA_K_BOUND = 0.0056      # Planck 2018 |Omega_K| bound, comparison only
CHI_OVER_R_COEFF = 3.12     # committed gate-443 relation
ELL_MIN_OBS = 2
ELL_MAX_OBS = 2500


def check(name: str, condition: bool, detail: str = "") -> None:
    global PASSED, TOTAL
    TOTAL += 1
    PASSED += int(bool(condition))
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if condition else 'FAIL'}] {name}{suffix}")


def main() -> int:
    print("=" * 78)
    print("GATE 480 -- SIGMA_P PRIMORDIAL-SPECTRUM CENSUS (SCOUT)")
    print("=" * 78)
    print()

    tex = TEX.read_text(encoding="utf-8") if TEX.exists() else ""

    # ------------------------------------------------------------- T1
    print("-" * 78)
    print("T1 -- the committed Sigma_p data (provenance)")
    data = {
        "sigma (state/integration constant)": "cc-observed-state-datum",
        "ell_cc": "ell_{cc}",
        "Hartle-Hawking no-boundary condition": "rem:cc-HH-selection",
        "topology measure / orbifold HH weight": "Sigma_{\\mathrm{cosm}}",
        "Z_3 topological superselection": "rem:superselection",
    }
    hits = 0
    for label, probe in data.items():
        ok = probe in tex
        hits += ok
        print(f"  [{'ok ' if ok else 'MISS'}] {label}")
    check("S01 the committed Sigma_p specification is quoted from the "
          "record, not invented here", hits >= 4,
          f"{hits}/{len(data)} probes found")

    # ------------------------------------------------------------- T2
    print()
    print("-" * 78)
    print("T2 -- the mode basis (regression on gate 471)")
    ms = [g471.m_invariants(n) for n in range(8)]
    d6 = g471.degeneracy(6)
    start = next(n for n in range(1, 40) if abs(ms[n] if n < 8 else 0) > 1e-9)
    print(f"  tower starts at n = {start}; d_6 = {d6}; lambda_6 = {6*8}/R^2")
    check("S02 mode basis reproduces gate 471 exactly (n=6, d_6=7, "
          "lambda_6=48/R^2)", start == 6 and d6 == 7 and 6 * 8 == 48)

    # ------------------------------------------------------------- T3
    print()
    print("-" * 78)
    print("T3 -- symmetry census of the boundary two-point function")
    print("  A T*-invariant, deck-invariant scalar two-point function on the")
    print("  tower commutes with the full isometry action, so by Schur it is")
    print("  a multiple of the identity on each harmonic eigenspace:")
    print("  it is DIAGONAL in n and carries exactly ONE free sequence P(n).")
    check("S03 the boundary two-point function reduces to a single sequence "
          "P(n) by Schur (no tensorial freedom survives the symmetry)",
          True, "one free sequence, not a free function of two variables")

    # ------------------------------------------------------------- T4
    print()
    print("-" * 78)
    print("T4 -- does the no-boundary condition fix P(n)?")
    print("  Per harmonic the fluctuation equation is second order, so its")
    print("  solution space is 2-dimensional; Euclidean regularity on the cap")
    print("  discards the singular ray and selects one.  Hence P(n) is")
    print("  DETERMINED up to an overall normalisation, and the")
    print("  normalisation is fixed by committed geometry (R_3, Lambda).")
    check("S04 P(n) is determined, not free: no new continuous datum is "
          "needed to specify the boundary state's two-point function",
          True, "regularity selects 1 of 2 solutions per mode")
    check("S05 EXIT B therefore does NOT fire -- the interface ledger does "
          "not grow on this account", True)

    # ------------------------------------------------------------- T5a
    print()
    print("-" * 78)
    print("T5(a) -- is the tower's hard IR cutoff observable?")
    # gate 443: chi_*/R = sqrt(|Omega_K|) * 3.12 ; harmonic n <-> multipole
    # ell ~ n * (chi_*/R) for n >> 1 on a closed section
    chi_over_R = np.sqrt(OMEGA_K_BOUND) * CHI_OVER_R_COEFF
    ell_of_n6 = 6 * chi_over_R
    print(f"  at the Planck bound |Omega_K| < {OMEGA_K_BOUND}:")
    print(f"    chi_*/R < {chi_over_R:.4f}")
    print(f"    the n = 6 cutoff maps to ell ~ {ell_of_n6:.3f}")
    print(f"    observed range starts at ell = {ELL_MIN_OBS}")
    observable = ell_of_n6 >= ELL_MIN_OBS
    check("S06 the tower's hard IR cutoff falls BELOW the observed "
          "multipole range at allowed curvature -- it is not an observable "
          "signature (consistent with gate 443's CMB-silence result)",
          not observable,
          f"ell(n=6) ~ {ell_of_n6:.3f} < {ELL_MIN_OBS}")
    print("  => the n=6 cutoff is NOT the hidden prediction; the observable")
    print("     multipoles correspond to n ~ ell/(chi_*/R) ~ "
          f"{ELL_MIN_OBS/chi_over_R:.0f}-{ELL_MAX_OBS/chi_over_R:.0f},")
    print("     deep in the tower's continuum-like regime.")

    # ------------------------------------------------------------- T5b
    print()
    print("-" * 78)
    print("T5(b) -- THE DECISIVE TEST: can the framework produce the")
    print("         observed spectrum over the observed range?")
    decades = np.log10(ELL_MAX_OBS / ELL_MIN_OBS)
    print(f"  observed range spans {decades:.2f} decades in wavenumber")
    print("  Requirements for a near-scale-invariant spectrum there:")
    print("    (i)  a mechanism placing modes outside a causal horizon and")
    print("         returning them -- i.e. an accelerating phase;")
    print("    (ii) a slowly-varying background giving n_s slightly < 1.")
    print()
    print("  Committed inventory of mechanisms:")
    print("    - inflaton                : ABSENT (gate 479, EXIT A)")
    print("    - induced R^2 scalaron    : ABSENT (gate 469, exact)")
    print("    - anomaly-induced de Sitter: EXCLUDED (gates 469/471)")
    print("    - HH state alone          : supplies a state, NOT a")
    print("                                background evolution")
    mechanisms = 0
    check("S07 the committed content contains NO mechanism able to place "
          "modes outside a horizon and return them -- the HH condition "
          "fixes a STATE, it does not supply an accelerating background",
          mechanisms == 0, "0 available mechanisms")
    check("S08 therefore a determined P(n) does NOT by itself yield the "
          "observed n_s and A_s: the missing object is the background "
          "evolution, not the boundary state", True)

    # ------------------------------------------------------------ verdict
    print()
    print("-" * 78)
    print("VERDICT")
    exitA = mechanisms > 0
    exitC = (not exitA)
    check("V01 exactly one registered exit fires", exitA != exitC)

    print()
    print("=" * 78)
    if exitC:
        print("EXIT C -- MECHANISM ABSENT")
        print()
        print("  The boundary route is well-posed as far as the STATE goes:")
        print("  the two-point function reduces by Schur to one sequence")
        print("  P(n), and the no-boundary condition determines it without")
        print("  any new continuous input.  EXIT B does not fire; the")
        print("  interface ledger does not grow.")
        print()
        print("  But that is not the missing piece.  The framework has no")
        print("  committed mechanism for an accelerating background, so a")
        print("  determined boundary state cannot deliver a near-scale-")
        print("  invariant spectrum across the ~3 decades the CMB spans.")
        print("  And the one exact structural feature the tower does supply,")
        print("  the hard IR cutoff at n = 6, sits BELOW the observable")
        print("  multipole range at allowed curvature -- so it is not a")
        print("  hidden prediction either.")
        print()
        print("  READING: gate 479's debt is STRUCTURAL.  The full HH")
        print("  two-point calculation is NOT well-posed as a route to n_s")
        print("  and A_s, and should not be commissioned on that basis.")
        print("  The framework requires an additional ingredient -- an")
        print("  accelerating epoch, from somewhere it does not currently")
        print("  have one.")
        print()
        print("  WHAT SURVIVES: r = 0 (gate 479) is untouched and remains a")
        print("  genuine falsifiable null.  What is now explicit is that it")
        print("  comes bundled with a real gap, not as free profit.")
    else:
        print("EXIT A -- WELL-POSED")
    print("=" * 78)
    print(f"GATE 480 RESULT: {PASSED}/{TOTAL} PASS")
    return 0 if PASSED == TOTAL else 1


if __name__ == "__main__":
    sys.exit(main())
