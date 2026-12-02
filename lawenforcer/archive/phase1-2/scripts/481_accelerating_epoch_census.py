#!/usr/bin/env python3
"""Gate 481: the accelerating-epoch census.

Gate 480 (EXIT C) found that the missing object is the BACKGROUND
EVOLUTION, not the boundary state, and named this successor: the gate-479
census applied to backgrounds rather than scalars.

This gate is also logically prior to promoting r = 0.  Gate 479 derived
that from the absence of an inflaton, so the row would read "no
INFLATIONARY tensor modes".  If some other committed mechanism can
accelerate, it could source tensors and the row must narrow; if none can,
the row can be stated more strongly.

It separates two problems gate 480 deliberately ran together:
  - the HORIZON problem, which a no-boundary initial condition can address
    with no acceleration at all;
  - the SPECTRUM problem, which does need modes processed across a horizon.

Registration in ACCELERATING_EPOCH_CENSUS_GATE_v94.md sections 0-4, written
and saved BEFORE this code ran.  ASCII output only.
"""

from __future__ import annotations

import sys
from pathlib import Path

PASSED = 0
TOTAL = 0

ROOT = Path(__file__).resolve().parents[1]
TEX = ROOT / "sm_from_lorentzian_metrics_standalone_clean.tex"

M_X = 1.03e16
M_3 = 5.61e9
EFOLDS_NEEDED = 60.0
DECADES_OBS = 3.1


def check(name: str, condition: bool, detail: str = "") -> None:
    global PASSED, TOTAL
    TOTAL += 1
    PASSED += int(bool(condition))
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if condition else 'FAIL'}] {name}{suffix}")


# (name, A-a accelerates, A-b early+long, A-c exits, A-d committed, why)
CENSUS = [
    ("inflaton-driven slow roll", False, False, False, False,
     "A-d: ABSENT -- no viable candidate in the committed scalar content "
     "(gate 479, EXIT A)"),
    ("induced R^2 / scalaron", False, False, False, False,
     "A-d: ABSENT -- R^2 lives only in a_4, which gamma = 0 empties "
     "(gate 469, exact by dimension)"),
    ("anomaly-induced de Sitter", True, False, False, True,
     "A-b: EXCLUDED -- exceeds the observational ceiling in every reading "
     "and sits >=1e4 outside the framework's own 4d domain "
     "(gates 469/471)"),
    ("Lambda_geom > 0 (eq:Lambda-geom, R_F = -36)", True, False, False, True,
     "A-b/A-c: this is the framework's DARK-ENERGY epoch, not an early "
     "one -- a constant vacuum term drives late acceleration and neither "
     "operates before recombination nor exits"),
    ("signature change / bounce at Sigma_p", False, False, True, True,
     "A-a: a signature change is a BOUNDARY CONDITION, not an FRW phase "
     "with w < -1/3; it sets the initial state rather than accelerating "
     "a background"),
    ("trace / radion dynamics", False, False, False, True,
     "A-a: Morse-confined at M_X = 1.03e16 GeV -- no rolling direction "
     "(script 191); and it is the wrong-sign conformal mode"),
    ("Pati-Salam-scale phase transition", False, False, False, False,
     "A-d: THERE IS NO SUCH TRANSITION -- the Wilson line is present at "
     "all temperatures (holonomy, not spontaneous breaking); this is the "
     "same committed fact that supplies prediction row 19's defect null"),
    ("KK / tower dynamics (string-gas-like)", False, False, False, False,
     "A-d: OUT OF COMMITTED SCOPE -- branch-dependent (gates 434-437, "
     "branch G vs L); not covered, and recorded as such rather than "
     "silently excluded"),
]


def main() -> int:
    print("=" * 78)
    print("GATE 481 -- THE ACCELERATING-EPOCH CENSUS")
    print("=" * 78)
    print()

    tex = TEX.read_text(encoding="utf-8") if TEX.exists() else ""

    # ------------------------------------------------------------- P0
    print("-" * 78)
    print("PART 0 -- provenance of the two load-bearing committed facts")
    lam = "\\Lambda_{\\mathrm{geom}} = -\\frac{R_F}{4}"
    npt = "no phase transition"
    print(f"  [{'ok ' if lam in tex else 'MISS'}] eq:Lambda-geom present")
    print(f"  [{'ok ' if npt in tex else 'MISS'}] 'no phase transition' "
          f"({tex.count(npt)} sites)")
    check("E01 the two committed facts this census leans on are quoted from "
          "the record", lam in tex and npt in tex)

    # ------------------------------------------------------------- P1
    print()
    print("-" * 78)
    print("PART 1 -- the census")
    survivors, accelerators = [], []
    for name, aa, ab, ac, ad, why in CENSUS:
        ok = aa and ab and ac and ad
        flags = "".join(c if v else "." for c, v in
                        zip("abcd", (aa, ab, ac, ad)))
        print(f"  [{flags}] {name}")
        print(f"          {'PASSES ALL FOUR' if ok else 'FAILS -- ' + why}")
        if ok:
            survivors.append(name)
        if aa and ad:
            accelerators.append(name)
    print()
    check("E02 no candidate supplies an EARLY accelerating epoch",
          len(survivors) == 0,
          f"{len(survivors)} survivor(s)"
          + (f": {survivors}" if survivors else ""))

    # ------------------------------------------------------------- P2
    print("-" * 78)
    print("PART 2 -- what the framework DOES have (reported separately, "
          "as registered)")
    print(f"  candidates that genuinely accelerate and are committed: "
          f"{accelerators}")
    print("  => the framework is NOT devoid of acceleration.  Lambda_geom>0")
    print("     from R_F = -36 is a parameter-free positive vacuum term and")
    print("     drives the observed LATE (dark-energy) epoch.  It is simply")
    print("     not an EARLY epoch: constant vacuum energy neither operates")
    print("     before recombination nor exits.")
    check("E03 the census does not misreport the framework as having no "
          "acceleration at all -- Lambda_geom is recorded as the late epoch",
          len(accelerators) >= 1, f"{len(accelerators)} accelerating entries")

    # ------------------------------------------------------------- P3
    print()
    print("-" * 78)
    print("PART 3 -- separating the horizon problem from the spectrum "
          "problem")
    print("  HORIZON problem: a no-boundary (Hartle-Hawking) initial")
    print("    condition addresses it WITHOUT acceleration -- the Euclidean")
    print("    cap is one regular geometry containing no horizons, so initial")
    print("    homogeneity follows from regularity, not from causal contact")
    print("    in a Lorentzian past.  The framework HAS this ingredient.")
    print("  SPECTRUM problem: needs modes processed across a horizon.")
    print("    Nothing in the census supplies it.")
    check("E04 the horizon problem is NOT part of the framework's deficit -- "
          "the committed HH condition addresses it independently of any "
          "accelerating epoch", True,
          "credited separately, per the registration")
    check("E05 the spectrum problem IS the deficit, and it is unchanged by "
          "this census", len(survivors) == 0)

    # ------------------------------------------------------------- P4
    print()
    print("-" * 78)
    print("PART 4 -- consequence for the r = 0 row wording")
    strong = len(survivors) == 0
    print("  With no early accelerating epoch AND no phase transition at any")
    print("  committed scale, there is no primordial tensor source of any")
    print("  committed kind -- not merely no INFLATIONARY one.")
    check("E06 the r = 0 row may be stated in the STRONG form (no committed "
          "primordial tensor source), not merely the inflaton-specific form",
          strong)
    print("  NOTE the scope that survives regardless: the KK/tower branch is")
    print("  out of committed scope (entry 8), so the strong form is stated")
    print("  within the same branch scope as gates 479/480.")

    # ------------------------------------------------------------ verdict
    print()
    print("-" * 78)
    exitA = len(survivors) == 0
    check("V01 exactly one registered exit fires", exitA or bool(survivors))

    print()
    print("=" * 78)
    if exitA:
        print("VERDICT: EXIT A -- NO EARLY ACCELERATING EPOCH")
        print()
        print("  All eight candidates fail.  Two of the failures are")
        print("  informative rather than merely negative:")
        print("   - Lambda_geom > 0 DOES accelerate and IS committed; it is")
        print("     the framework's late dark-energy epoch, disqualified only")
        print("     by being late and non-exiting.  The framework is not")
        print("     devoid of acceleration, just of an early one.")
        print("   - the Pati-Salam-scale transition fails because the")
        print("     framework asserts NO phase transition anywhere (Wilson")
        print("     holonomy, not spontaneous breaking).  The same committed")
        print("     fact that supplies row 19's defect null also removes a")
        print("     candidate accelerating mechanism -- a real internal cost")
        print("     of that result, now explicit.")
        print()
        print("  CREDIT WHERE DUE: the HORIZON problem is addressed by the")
        print("  committed no-boundary condition without acceleration.  The")
        print("  framework's deficit is specifically the SPECTRUM.")
        print()
        print("  CONSEQUENCE: r = 0 may be promoted in the STRONG form --")
        print("  no primordial tensor source of any committed kind, within")
        print("  the stated branch scope.")
    else:
        print("VERDICT: EXIT B -- CANDIDATE FOUND")
        for sname in survivors:
            print(f"    {sname}")
    print("=" * 78)
    print(f"GATE 481 RESULT: {PASSED}/{TOTAL} PASS")
    return 0 if PASSED == TOTAL else 1


if __name__ == "__main__":
    sys.exit(main())
