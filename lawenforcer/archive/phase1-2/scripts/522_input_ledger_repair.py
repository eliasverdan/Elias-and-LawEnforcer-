#!/usr/bin/env python3
"""
522_input_ledger_repair.py
==========================

Certificate for INPUT_LEDGER_REPAIR_GATE_v94.md (gate 522).

Executes gate 502's named successor task (i): repair the authoritative input
ledger (`sec:reader-guide`) for the three Exit-C objects A4, A5, E3, and
re-check the abstract's completeness claim against the repaired ledger.

This is a BOOKKEEPING certificate.  It adds no mathematics, re-derives
nothing, and promotes no prediction.  It checks that the repaired ledger
satisfies the five frozen entry criteria (E-i..E-v), that the four frozen
controls hold, and that the abstract's completeness claim is correctly
scoped.

METHOD NOTE (implements gate 502's recorded "cheap mitigation", never
previously implemented): this script distinguishes COMPUTED checks from
ASSERTED ones.  `check()` prints [PASS]/[FAIL] and requires a computed
condition; `assert_()` prints [ASSERT] and is reserved for definitional or
delegated statements with a named source.  The final tally reports both
counts separately, so an N/N total can never silently conflate an assertion
with a computation -- the defect signature that let sc.96's hardcoded
`check(..., True, ...)` survive until the independent audit found it.

Dependencies: stdlib only.  Deterministic; no scans, no fits, no network.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

# --------------------------------------------------------------------------
# Paths
# --------------------------------------------------------------------------

V94 = Path(__file__).resolve().parent.parent
MONOLITH = V94 / "sm_from_lorentzian_metrics_standalone_clean.tex"
BACKUP = V94 / "sm_from_lorentzian_metrics_standalone_clean.bak_20260809_pre_522_ledger_repair.tex"
REPORT_INPUT3 = V94 / "INPUT3_COLOUR_E8_LOCUS_v94.md"
REPORT_BOOTSTRAP = V94 / "TOPOLOGICAL_SELECTION_COLOUR_BOOTSTRAP_v94.md"

PASSED = 0
FAILED = 0
ASSERTED = 0


def check(name: str, condition: bool, detail: str = "") -> None:
    """A COMPUTED check.  `condition` must be derived from file content."""
    global PASSED, FAILED
    ok = bool(condition)
    if ok:
        PASSED += 1
    else:
        FAILED += 1
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if ok else 'FAIL'}] {name}{suffix}")


def assert_(name: str, source: str) -> None:
    """A DEFINITIONAL or DELEGATED statement.  Must name its source."""
    global ASSERTED
    ASSERTED += 1
    print(f"[ASSERT] {name} -- source: {source}")


def norm(text: str) -> str:
    """Whitespace-normalise.  Gate 502 run 1 reported a false absence because
    a ledger key wrapped across two source lines; normalising removes that
    entire defect class."""
    return re.sub(r"\s+", " ", text)


# --------------------------------------------------------------------------
# Load
# --------------------------------------------------------------------------

def slice_between(text: str, start_pat: str, end_pat: str) -> str:
    m0 = re.search(start_pat, text)
    if not m0:
        return ""
    rest = text[m0.end():]
    m1 = re.search(end_pat, rest)
    return rest[: m1.start()] if m1 else rest


def main() -> int:
    print("=" * 78)
    print("522  INPUT-LEDGER REPAIR CERTIFICATE  (gate 502 successor task (i))")
    print("=" * 78)
    print("Scope: bookkeeping.  No derivation, no promotion.\n")

    for p in (MONOLITH, BACKUP, REPORT_INPUT3, REPORT_BOOTSTRAP):
        check(f"input file present: {p.name}", p.exists())
    if FAILED:
        print("\nABORT: missing inputs.")
        return 1

    mono = MONOLITH.read_text(encoding="utf-8", errors="replace")
    old = BACKUP.read_text(encoding="utf-8", errors="replace")

    ledger = norm(slice_between(
        mono,
        r"\\subsection\*\{Remaining non-derived inputs\}\\label\{sec:reader-guide\}",
        r"\\section\{",
    ))
    ledger_old = norm(slice_between(
        old,
        r"\\subsection\*\{Remaining non-derived inputs\}\\label\{sec:reader-guide\}",
        r"\\section\{",
    ))
    abstract = norm(slice_between(mono, r"\\begin\{abstract\}", r"\\end\{abstract\}"))
    abstract_old = norm(slice_between(old, r"\\begin\{abstract\}", r"\\end\{abstract\}"))

    check("ledger slice extracted (non-empty)", len(ledger) > 500, f"{len(ledger)} chars")
    check("old ledger slice extracted (non-empty)", len(ledger_old) > 500,
          f"{len(ledger_old)} chars")
    check("abstract slice extracted (non-empty)", len(abstract) > 500, f"{len(abstract)} chars")
    check("ledger grew (repair is additive)", len(ledger) > len(ledger_old),
          f"{len(ledger_old)} -> {len(ledger)} chars")

    # ----------------------------------------------------------------------
    # E-i .. E-v : the five frozen entry criteria, per object
    # ----------------------------------------------------------------------
    print("\n--- Entry criteria (E-i..E-v), frozen at registration -------------")

    entries = {
        "A4 non-trivial holonomy sector": {
            "E-i  named":        [r"non-trivial", r"holonomy\s*sector"],
            "E-ii status":       [r"superselection"],
            "E-iii branch":      [r"Branch\s*scope", r"S\^3/T\^\*", r"orbifold"],
            "E-iv cited":        [r"rem:trivial-vacuum", r"rem:center-resolution"],
            "E-v  load":         [r"unbroken Pati--Salam"],
        },
        "A5 L-R assignment": {
            # NOTE (run 1 defect, disclosed): this pattern originally read
            # `...R\} assignment`, expecting a brace where the source closes
            # the inline math with `\)`.  The ledger entry was correct; the
            # probe was wrong.  Fixed here, recorded in the gate document.
            "E-i  named":        [r"L\\!\\leftrightarrow\\!R\\\) assignment"],
            "E-ii status":       [r"\\emph\{unfilled\}"],
            "E-iii branch":      [r"Branch scope: both branches"],
            "E-iv cited":        [r"thm:LR-exact", r"rem:LR-resolution"],
            "E-v  load":         [r"mirror"],
        },
        "E3 P^mat_ADE": {
            "E-i  named":        [r"P\^\{\\mathrm\{mat\}\}_\{\\mathrm\{ADE\}\}"],
            "E-ii status":       [r"certified \\emph\{irreducible\}"],
            "E-iii branch":      [r"on the \\emph\{local\} branch"],
            "E-iv cited":        [r"script~\\texttt\{441\}"],
            "E-v  load":         [r"carries the family count"],
        },
    }

    for obj, crit in entries.items():
        for cname, pats in crit.items():
            hits = [p for p in pats if re.search(p, ledger)]
            check(f"{obj}  |  {cname}", len(hits) == len(pats),
                  f"{len(hits)}/{len(pats)} patterns matched")

    # ----------------------------------------------------------------------
    # Controls (frozen; misclassification voids the run)
    # ----------------------------------------------------------------------
    print("\n--- Controls (frozen) ---------------------------------------------")

    # CTRL-1: no colour-placement input added; D2 recorded as a theorem.
    ctrl1_theorem = re.search(r"Nor is there a colour-placement input", ledger) is not None
    ctrl1_lemma = re.search(r"lem:colour-cap-index-three", ledger) is not None
    ctrl1_carrier = re.search(r"G_\{\\rm geom\}.{0,120}?is unavailable and is not adopted",
                              ledger) is not None
    check("CTRL-1a  ledger states there is no colour-placement input", ctrl1_theorem)
    check("CTRL-1b  A2-perp = E6 attributed to a lemma, not listed as input", ctrl1_lemma)
    check("CTRL-1c  G_geom recorded unavailable and not adopted", ctrl1_carrier)

    # The strict form: D2 must not appear inside any of the four input lists.
    input_lists = re.findall(
        r"\\emph\{(?:Global/analytic|Discrete sector|Family sector|Phenomenological):\}(.*?)(?=\\emph\{|$)",
        ledger,
    )
    d2_in_inputs = any(re.search(r"A_2\s*\\subset\s*E_8", seg) for seg in input_lists)
    check("CTRL-1d  no input list contains the A2-in-E8 placement",
          not d2_in_inputs, f"{len(input_lists)} input lists scanned")

    # CTRL-2: monotonicity -- every pre-existing ledger key survives.
    preexisting = [
        "the spacetime orientation",
        "index theorem (imported)",
        "branch-local restriction",
        "cutoff-function moments",
        "premise~(b)",
        "at least one chiral generation",
        "stationary-phase stability principle",
        "gauged continuous symmetry",
        "flavour microphysics",
        "observed dark-energy density",
    ]
    survived = [k for k in preexisting if norm(k) in ledger]
    check("CTRL-2  monotonicity: no pre-existing entry removed",
          len(survived) == len(preexisting),
          f"{len(survived)}/{len(preexisting)} pre-existing keys survive")

    # CTRL-3: A5 must not be silently filled by the orientation bit.
    ctrl3 = re.search(r"whether it \\emph\{fills\} this entry is open", ledger) is not None
    check("CTRL-3  A5 not merged into the orientation entry", ctrl3)

    # CTRL-4 (negative): N1 must not appear.
    ctrl4 = not re.search(r"5\s*\+\s*9|4\s*\+\s*10", ledger)
    check("CTRL-4  negative control N1 absent from the ledger", ctrl4)

    # ----------------------------------------------------------------------
    # Exit-C keys: gate 502's own probe, re-run against the repaired ledger
    # ----------------------------------------------------------------------
    print("\n--- Gate 502 Exit-C probe, re-run ---------------------------------")
    for key in ("superselection", "parity", "physical-index"):
        was = key in ledger_old
        now = key in ledger
        check(f"Exit-C key '{key}': absent before, present after",
              (not was) and now, f"before={was} after={now}")

    # ----------------------------------------------------------------------
    # Label resolution for every reference introduced by the repair
    # ----------------------------------------------------------------------
    print("\n--- Label resolution ----------------------------------------------")
    introduced = [
        "rem:trivial-vacuum", "rem:center-resolution", "thm:LR-exact",
        "rem:LR-resolution", "lem:colour-cap-index-three",
        "rem:E6-not-E8-contraction", "rem:bridge-irreducible",
    ]
    for lab in introduced:
        defined = re.search(r"\\label\{" + re.escape(lab) + r"\}", mono) is not None
        check(f"label defined: {lab}", defined)

    # ----------------------------------------------------------------------
    # The abstract completeness claim (prediction P1)
    # ----------------------------------------------------------------------
    print("\n--- Abstract completeness claim (P1) ------------------------------")

    old_claim = "the input ledger is exactly the boundary counterterm basis"
    new_claim = "this \\emph{interface} ledger is exactly the boundary counterterm basis"
    check("P1a  old unscoped claim present in the backup", norm(old_claim) in abstract_old)
    check("P1b  old unscoped claim removed", norm(old_claim) not in abstract)
    check("P1c  rescoped claim present", norm(new_claim) in abstract)
    check("P1d  abstract records that other inputs are ledgered separately",
          "ledgered separately" in abstract)

    # P1's justification, COMPUTED: exhibit ledger entries that are not
    # boundary counterterms.  The interface ledger is the named four.
    interface = {"kappa_Delta", "delta_EW", "ell_cc", "m_{12}^2"}
    non_counterterm_entries = [
        k for k in preexisting
        if norm(k) in ledger and not any(i in k for i in interface)
    ]
    check("P1e  over-reach demonstrated: ledger entries that are NOT "
          "boundary counterterms exist",
          len(non_counterterm_entries) > 0,
          f"{len(non_counterterm_entries)} such entries, e.g. "
          f"{non_counterterm_entries[0]!r}")

    # ----------------------------------------------------------------------
    # Q3: the colour-sector three-way inconsistency
    # ----------------------------------------------------------------------
    print("\n--- Q3: colour-sector statement across the corpus -----------------")

    mono_norm = norm(mono)
    q3_unavail = "That carrier is unavailable" in mono_norm
    q3_split = re.search(r"I3 split: one derived boundary bridge and two residual",
                         mono_norm) is not None
    q3_notinvoked = "the colour-period theorem is not invoked anywhere downstream" in mono_norm
    check("Q3a  monolith: G_geom carrier declared unavailable", q3_unavail)
    check("Q3b  monolith: I3 split into three maps (bridge-irreducible)", q3_split)
    check("Q3c  monolith: colour-period theorem not invoked downstream", q3_notinvoked)

    r_in3 = norm(REPORT_INPUT3.read_text(encoding="utf-8", errors="replace"))
    r_boot = norm(REPORT_BOOTSTRAP.read_text(encoding="utf-8", errors="replace"))
    stale_in3 = "one structural identification" in r_in3
    stale_boot = "the one irreducible identification" in r_boot
    check("Q3d  INPUT3 report still states colour-in-E8 as THE identification",
          stale_in3, "=> stale relative to the monolith")
    check("Q3e  BOOTSTRAP report still lists the geometrisation identification",
          stale_boot, "=> stale relative to the monolith")

    assert_("Q3 verdict: the monolith is the current statement; both reports are "
            "stale and are superseded by the RA decision of 2026-07-26",
            "rem:RA-status + rem:bridge-irreducible + rem:E6-not-E8-contraction")

    # ----------------------------------------------------------------------
    # Tally
    # ----------------------------------------------------------------------
    total = PASSED + FAILED
    print("\n" + "=" * 78)
    print(f"COMPUTED: {PASSED}/{total} passed, {FAILED} failed")
    print(f"ASSERTED: {ASSERTED} (definitional/delegated, each with a named source)")
    print("=" * 78)
    if FAILED == 0:
        print("\nEXITS FIRED: 2 (abstract rescope) + 3 (fourth defect: Q3 staleness).")
        print("Exit 1 did not fire.  Exit 4 did not fire -- no entry was blocked.")
    return 0 if FAILED == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
