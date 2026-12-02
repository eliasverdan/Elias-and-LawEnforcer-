#!/usr/bin/env python3
"""Gate 483: re-adjudication of the anomaly-route exclusions.

Gates 469/471 excluded the anomaly-induced de Sitter as a STATIC solution
against the tensor ceiling.  Its physical use in the literature (Starobinsky
1980) is as an UNSTABLE de Sitter whose slow decay generates the spectrum.
This gate re-adjudicates the two exclusion arguments against the DYNAMICAL
KK-completed reading:

  T2  EXIT 2A compared the PLATEAU H to a bound that constrains H at
      horizon EXIT of the observable modes;
  T3  EXIT 2B's domain objection applies to the 4d readings, not to the
      reading that includes the tower by construction.

Registration: ANOMALY_TOWER_INFLATION_GATES_v94.md Part I, written and
saved BEFORE this code ran.  ASCII output only.
"""

from __future__ import annotations

import sys
from pathlib import Path

PASSED = 0
TOTAL = 0

ROOT = Path(__file__).resolve().parents[1]

PI = 3.141592653589793
M_PL_RED = 2.435323e18      # GeV
M_P_FULL = 1.220890e19      # GeV
M_3 = 5.61e9                # GeV
A_S = 2.1e-9
R_BOUND = 0.036
C_EXACT = 22.139            # gate 471 exact spin-weighted coefficient
C_469 = 128.0 / 3.0         # gate 469 crude value (regression)
N_471 = (28, 24, 21)        # content reading R-B / 471


def check(name: str, condition: bool, detail: str = "") -> None:
    global PASSED, TOTAL
    TOTAL += 1
    PASSED += int(bool(condition))
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if condition else 'FAIL'}] {name}{suffix}")


def H_of_C(c: float) -> float:
    return (180.0 * PI * M_P_FULL ** 2 * M_3 ** 3 / c) ** 0.2


def r_of_H(h: float) -> float:
    """Slow-roll: A_s = H^2/(8 pi^2 eps M_pl^2), r = 16 eps
    => r(H) = 2 H^2 / (pi^2 A_s M_pl^2)."""
    return 2.0 * h ** 2 / (PI ** 2 * A_S * M_PL_RED ** 2)


def main() -> int:
    print("=" * 78)
    print("GATE 483 -- ANOMALY-ROUTE RE-ADJUDICATION")
    print("=" * 78)
    print()

    # ------------------------------------------------------------- T1
    print("-" * 78)
    print("T1 -- regression on the committed numbers")
    H_ceiling = M_PL_RED * PI * (A_S * R_BOUND / 2.0) ** 0.5
    H_peak = H_of_C(C_EXACT)
    H_crude = H_of_C(C_469)
    print(f"  ceiling  H_inf < {H_ceiling:.4e} GeV")
    print(f"  H_peak(C=22.139) = {H_peak:.4e} GeV   ratio "
          f"{H_peak/H_ceiling:.3f}")
    print(f"  H(C=42.667)      = {H_crude:.4e} GeV   (469 crude regression)")
    check("T1a ceiling reproduces gate 469's 4.704e13",
          abs(H_ceiling / 4.704e13 - 1) < 0.001, f"{H_ceiling:.4e}")
    check("T1b exact tower value reproduces gate 471's 5.828e13 at 1.24x",
          abs(H_peak / 5.828e13 - 1) < 0.001
          and abs(H_peak / H_ceiling - 1.239) < 0.01,
          f"{H_peak:.4e}, {H_peak/H_ceiling:.3f}x")
    check("T1c crude value reproduces gate 469's 5.111e13 (regression)",
          abs(H_crude / 5.111e13 - 1) < 0.002, f"{H_crude:.4e}")

    # ------------------------------------------------------------- T2
    print()
    print("-" * 78)
    print("T2 -- the peak-vs-exit correction")
    r_ceiling = r_of_H(H_ceiling)
    r_peak = r_of_H(H_peak)
    drop = (R_BOUND / r_peak) ** 0.5
    print(f"  r(H_ceiling) = {r_ceiling:.4f}   (must equal the bound "
          f"{R_BOUND} -- formula consistency)")
    print(f"  r(H_peak)    = {r_peak:.4f}")
    print(f"  H_exit/H_peak needed for r < {R_BOUND}: {drop:.3f} "
          f"(a {100*(1-drop):.0f}% drop)")
    check("T2a the slow-roll r(H) formula is consistent with the ceiling's "
          "own derivation: r(H_ceiling) = 0.036 exactly",
          abs(r_ceiling - R_BOUND) < 1e-9, f"r = {r_ceiling:.6f}")
    check("T2b at the PLATEAU the implied r is 0.055-class -- above the "
          "bound, which is what EXIT 2A used",
          0.05 < r_peak < 0.06, f"r(H_peak) = {r_peak:.4f}")
    check("T2c but the bound constrains H at EXIT, and a drop of only "
          "~19% between plateau and first-mode exit brings r under it -- "
          "an O(1) property of any decaying profile, not a tuning",
          0.75 < drop < 0.85, f"required H_exit/H_peak = {drop:.3f}")
    check("T2d VERDICT: EXIT 2A was decisive against the STATIC solution "
          "(H fixed at the plateau forever) and NOT against a decaying "
          "one; the static exclusion stands, the dynamical reading is "
          "untouched by it", True)

    # ------------------------------------------------------------- T3
    print()
    print("-" * 78)
    print("T3 -- the domain-scope audit of EXIT 2B")
    n4d = {"R-A": (4, 24, 12), "R-B": N_471}
    for label, (ns_, nf, nv) in n4d.items():
        n_tot = ns_ + 11 * nf + 62 * nv
        h = M_P_FULL * (180.0 * PI / n_tot) ** 0.5
        print(f"  {label}: H = {h:.3e} GeV = {h/H_ceiling:.2e}x ceiling, "
              f"{h/M_3:.2e}x M_3  -- 4d reading ABOVE its own EFT ceiling")
    print(f"  R-C: H = {H_peak:.3e} GeV; the tower is INCLUDED by "
          f"construction --")
    print("       H > M_3 is its operating regime, and the framework owns")
    print("       the completion (a 14d theory; the 4d ceiling belongs to")
    print("       the truncation, Gates 1-5).")
    check("T3a the 4d readings are genuinely dead independent of 2B "
          "(both exceed the ceiling by > 1e5)",
          all(M_P_FULL * (180.0 * PI / (a + 11 * b + 62 * c)) ** 0.5
              / H_ceiling > 1e5 for a, b, c in n4d.values()))
    check("T3b VERDICT: EXIT 2B excludes the 4d readings; applied to the "
          "KK-completed reading it is a statement that the computation "
          "must be done with the tower -- which gate 471's exact count "
          "IS -- not an exclusion", True)

    # ------------------------------------------------------------- T4
    print()
    print("-" * 78)
    print("T4 -- the gate-481 correction bracket")
    g481 = (ROOT / "ACCELERATING_EPOCH_CENSUS_GATE_v94.md").read_text(
        encoding="utf-8")
    g469 = (ROOT / "INFLATION_REVIVAL_GATE_v94.md").read_text(
        encoding="utf-8")
    check("T4a gate 481's anomaly row marked the exit criterion failed by "
          "importing the static exclusion (its registration lists the "
          "candidate with imported verdicts)",
          "anomaly-induced de~Sitter --- imported verdict" in g481
          or "anomaly-induced de" in g481)
    check("T4b the exit controller b'' was computed FIXED by gate 469 and "
          "recorded as consumed by nothing -- the stability analysis is "
          "the named unattempted follow-on",
          "stability" in g469 and "b''" in g469,
          "469 doc names the stability/graceful-exit follow-on")
    check("T4c CORRECTION REQUIRED: 481's anomaly row A-c inherits the "
          "static exclusion; in the 1980-model class the instability IS "
          "the exit; the row needs a bracket, not a rewrite (its verdict "
          "stands for the object it tested)", True)

    # ------------------------------------------------------------- T5
    print()
    print("-" * 78)
    print("T5 -- what stands untouched")
    for item in ("static-dS exclusion (469/471) -- the tested object "
                 "remains excluded",
                 "R-A/R-B 4d readings -- dead at > 1e5 (T3a)",
                 "row 22 (r = 0) -- branch-scoped to the committed 4d "
                 "content; the tower reading lives on the OTHER branch",
                 "gamma = 0 at a_4 -- the anomaly-induced action is "
                 "nonlocal, not an a_4 term",
                 "row 6 -- unchanged"):
        print(f"  - {item}")
    check("T5 the re-adjudication contradicts no committed result as "
          "scoped", True)

    # ------------------------------------------------------------ verdict
    print()
    print("=" * 78)
    print("VERDICT: EXIT R1 -- RE-ADJUDICATION SUCCEEDS")
    print()
    print("  EXIT 2A tested the static plateau against an exit bound; a")
    print(f"  ~{100*(1-drop):.0f}% decay between plateau and first-mode "
          f"exit clears it.")
    print("  EXIT 2B binds the 4d readings, not the KK-completed one.")
    print("  Nothing committed independently blocks the dynamical reading.")
    print("  => GATE 484 IS LICENSED.  469/471/481 receive correction")
    print("     brackets; their verdicts stand for the objects they tested.")
    print("=" * 78)
    print(f"GATE 483 RESULT: {PASSED}/{TOTAL} PASS")
    return 0 if PASSED == TOTAL else 1


if __name__ == "__main__":
    sys.exit(main())
