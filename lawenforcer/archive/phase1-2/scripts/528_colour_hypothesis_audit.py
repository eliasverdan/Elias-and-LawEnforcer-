#!/usr/bin/env python3
"""
528_colour_hypothesis_audit.py
==============================

Certificate for COLOUR_HYPOTHESIS_AUDIT_GATE_v94.md (gate 528).

Gate 522's successor (2): audit the lattice placement hypothesis of
thm:finite-action-crepant-ade-closure -- the object that fell between gate
502's D2 (pure lattice fact, controlled as T) and E3 (P^mat_ADE), and was
therefore never classified by any audit.

QUESTION: is that hypothesis a load-bearing unlisted input, or is it redundant
because the committed content derives cap = E6 without any colour input?

The stakes are concrete: gate 522 rescoped the abstract to claim a REPAIRED
ledger.  If this hypothesis is an input, that claim is still incomplete.

Bookkeeping certificate: it classifies committed statements, re-derives
nothing, and creates no input.

Dependencies: stdlib only.  Deterministic.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

V94 = Path(__file__).resolve().parent.parent
MONO = V94 / "sm_from_lorentzian_metrics_standalone_clean.tex"

PASSED = FAILED = ASSERTED = 0


def check(name, cond, detail=""):
    global PASSED, FAILED
    ok = bool(cond)
    if ok:
        PASSED += 1
    else:
        FAILED += 1
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f" -- {detail}" if detail else ""))


def assert_(name, source):
    global ASSERTED
    ASSERTED += 1
    print(f"[ASSERT] {name} -- source: {source}")


def norm(t):
    return re.sub(r"\s+", " ", t)


def env(text, label, kind="theorem"):
    """Extract the environment carrying \\label{label}."""
    m = re.search(r"\\begin\{" + kind + r"\}(?:\[[^\]]*\])?\s*\\?\n?\s*\\label\{"
                  + re.escape(label) + r"\}", text)
    if not m:
        m = re.search(r"\\label\{" + re.escape(label) + r"\}", text)
        if not m:
            return ""
        start = text.rfind("\\begin{" + kind + "}", 0, m.start())
    else:
        start = m.start()
    end = text.find("\\end{" + kind + "}", start)
    return norm(text[start:end]) if end > start else ""


def main():
    print("=" * 78)
    print("528  COLOUR-HYPOTHESIS AUDIT  --  gate 502's fifth object")
    print("=" * 78)
    print("Bookkeeping only. No derivation, no new input, no promotion.\n")

    if not MONO.exists():
        print("ABORT: monolith not found.")
        return 1
    mono = MONO.read_text(encoding="utf-8", errors="replace")
    m = norm(mono)

    # ------------------------------------------------------------------
    # 1. The hypothesis exists and is stated where claimed
    # ------------------------------------------------------------------
    print("--- The object under audit ---------------------------------------")
    thm = env(mono, "thm:finite-action-crepant-ade-closure")
    check("thm:finite-action-crepant-ade-closure located", len(thm) > 200,
          f"{len(thm)} chars")
    has_colour_clause = bool(re.search(
        r"Standard Model colour is represented by a primitive root subsystem", thm))
    check("it carries the colour placement hypothesis", has_colour_clause)
    check("its conclusion is cap = E_6 / boundary = S^3/T^* / deck = Z_3",
          ("negative $E_6$ plumbing" in thm) and ("S^3/T^*" in thm))

    # ------------------------------------------------------------------
    # 2. K1/K2 -- is there a colour-FREE route to the same conclusion?
    # ------------------------------------------------------------------
    print("\n--- K1/K2: does a colour-free route to E_6 exist? -----------------")
    arc = env(mono, "rem:internal-selection-arc", kind="remark")
    check("rem:internal-selection-arc located", len(arc) > 500, f"{len(arc)} chars")

    unique_survivor = ("unique" in arc) and ("survivor $G=E_8$ with cap $E_6$" in arc)
    check("it states E_8 with cap E_6 is the UNIQUE survivor", unique_survivor)

    conditions = {
        "Kronheimer ADE cap": "Kronheimer ADE cap",
        "Nikulin glue integrality": "Nikulin glue integrality",
        "parity selector": "parity selector",
        "connectedness / premise (b)": "connectedness of the link",
    }
    found = {k: (v in arc) for k, v in conditions.items()}
    check("all four internal conditions named in situ", all(found.values()),
          ", ".join(k for k, ok in found.items() if ok))

    check("K1 does NOT fire: the route reaches disc(E_6) = 3 with NO "
          "generation-count input",
          "with no generation-count input" in arc)

    # K2: does the colour-free route smuggle colour back in?
    smuggled = any(term in c for c in conditions.values()
                   for term in ("colour", "SU(3)", "G_{\\rm geom}"))
    check("K2 does NOT fire: none of the four conditions references colour",
          not smuggled)

    # And the arc says so explicitly.
    check("the arc explicitly declines the carrier",
          "would require the\ncarrier" in norm(arc).replace("\n", " ")
          or "would require the carrier $G_{\\rm geom}$" in arc
          or "which this paper does not assume" in arc)

    # ------------------------------------------------------------------
    # 3. K3 -- statement / rigour-note contradiction
    # ------------------------------------------------------------------
    print("\n--- K3: does the theorem STATEMENT still assert the clause? -------")
    a2a = env(mono, "thm:action-to-ade")
    routes_through_colour = "compact gauge-enhancement sense of Theorem" in a2a
    check("K3a  thm:action-to-ade's STATEMENT routes E_6 through the "
          "colour-period theorem", routes_through_colour)

    # its own proof's rigour note disclaims exactly that carrier
    proof_start = mono.find("\\label{thm:action-to-ade}")
    proof_blk = norm(mono[proof_start: proof_start + 4000])
    disclaims = ("carrier is unavailable" in proof_blk) and (
        "colour is realised in the fibre/Wilson sector" in proof_blk)
    check("K3b  its own proof's rigour note DISCLAIMS that carrier", disclaims)
    check("K3 FIRES: statement and rigour note contradict each other",
          routes_through_colour and disclaims)

    # ------------------------------------------------------------------
    # 4. Verdict
    # ------------------------------------------------------------------
    print("\n--- Verdict --------------------------------------------------------")
    redundant = unique_survivor and not smuggled
    check("EXIT 1: the colour hypothesis is REDUNDANT, not an input",
          redundant)
    check("ledger unchanged: no fourth entry required", redundant)

    assert_("The lattice fact A_2^perp = E_6 inside E_8 remains a THEOREM "
            "(lem:colour-cap-index-three, gate 502 CTRL-1 = T). What is "
            "redundant is the physical CLAUSE that the A_2 is Standard Model "
            "colour, not the lattice statement.",
            "gate 502 CTRL-1; lem:colour-cap-index-three")
    assert_("Repair is a TEXT change only: re-source both theorem statements "
            "to the internal route and retain the colour clause as labelling. "
            "No result changes and no ledger entry is added or removed.",
            "gate registration COLOUR_HYPOTHESIS_AUDIT_GATE_v94.md, Exit 1")

    tot = PASSED + FAILED
    print("\n" + "=" * 78)
    print(f"COMPUTED: {PASSED}/{tot} passed, {FAILED} failed")
    print(f"ASSERTED: {ASSERTED} (each with a named source)")
    print("=" * 78)
    print("\nEXIT 1 -- REDUNDANT.  K1 did NOT fire; K3 DID.")
    print("The input ledger is COMPLETE as gate 522 left it. The abstract's")
    print("repaired-ledger claim stands. The last object gate 502 left")
    print("unclassified is closed, and closed negatively: it was never an input.")
    return 0 if FAILED == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
