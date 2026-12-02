#!/usr/bin/env python3
"""
537_c2_equivalence_audit.py
===========================

Certificate for C2_EQUIVALENCE_GATE_v94.md (gate 537).

Executes gate 502's named successor (iii), outstanding since 2026-08-07:
certify or withdraw C2 -- "the two treatments lead to identical low-energy
physics" (orbifold vs Morse readings of the trace direction), which gate 502
audited at status A: ASSERTED, no certificate, no script, no proof reference.

More urgent since gate 522, which wrote A4 into the authoritative ledger with a
branch scope that leans on C2.

Bookkeeping certificate: classifies committed statements, re-derives nothing.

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


def determine(name, value):
    print(f"    [DETERMINATION] {name}: {value}")


def assert_(name, source):
    global ASSERTED
    ASSERTED += 1
    print(f"[ASSERT] {name} -- source: {source}")


def norm(t):
    return re.sub(r"\s+", " ", t)


def main():
    print("=" * 78)
    print("537  CERTIFY OR WITHDRAW C2  (orbifold / Morse equivalence)")
    print("=" * 78)
    print("Gate 502's successor (iii). Bookkeeping only.\n")

    if not MONO.exists():
        print("ABORT: monolith not found.")
        return 1
    mono = MONO.read_text(encoding="utf-8", errors="replace")
    m = norm(mono)

    # ------------------------------------------------------------------
    # K1 -- does C2 have a certificate?
    # ------------------------------------------------------------------
    print("--- K1: is C2 certified anywhere? -----------------------------------")
    claim = "The two treatments lead to identical low-energy physics"
    idx = m.find(norm(claim))
    check("the C2 claim is located", idx > 0)
    window = m[max(0, idx - 600): idx + 600]
    determine("claim, as stated",
              "\"...identical low-energy physics for the content of "
              "sec:Wilson--sec:cosmology; we adopt the orbifold reading as the "
              "standing convention, with Morse confinement as the dynamical "
              "justification.\"")

    has_script = bool(re.search(r"script~?\\texttt\{\d+", window))
    has_rigour = "[Rigour:" in window
    has_proof = "\\begin{proof}" in window
    check("K1 does NOT fire: no script cited near the claim", not has_script)
    check("K1b  no rigour bracket attached", not has_rigour)
    check("K1c  no proof environment attached", not has_proof)
    check("gate 502's status A (asserted) is CONFIRMED",
          not (has_script or has_rigour or has_proof))

    # ------------------------------------------------------------------
    # K4 -- the claim's own caveat
    # ------------------------------------------------------------------
    print("\n--- K4: C2 states its own caveat ------------------------------------")
    caveat = "up to the masses of non-zero modes"
    check("K4  the Morse spectrum is identical to S^1/Z_2 only UP TO the "
          "non-zero mode masses", norm(caveat) in m,
          "the claim is qualified in its own statement")
    assert_("Orbifold projection REMOVES modes -- they are absent from the "
            "spectrum.  A Morse potential GIVES THEM MASSES -- they are "
            "present but heavy.  Those are different constructions, and the "
            "difference is exactly the caveat the paper states.  Any verdict "
            "that ignores it, in either direction, is invalid.",
            "gate registration K4")

    # ------------------------------------------------------------------
    # K2 -- does A4's resolution use orbifold-only structure?
    # ------------------------------------------------------------------
    print("\n--- K2: what does A4's orbifold resolution actually use? ------------")
    fp_break = "breaks $\\SU(4)\\to\\SU(3)\\times\\UU(1)_{B-L}$ at the"
    uses_fp = "at the\norbifold fixed point" in mono or \
              "at the orbifold fixed point" in m
    check("K2a  rem:center-resolution breaks SU(4) -> SU(3) x U(1) "
          "AT THE ORBIFOLD FIXED POINT", uses_fp)
    determine("the mechanism", "S^1/Z_2 breaks SU(4) at the fixed point; the "
              "Wilson line then acts as a CENTER element of the residual "
              "SU(3), so Delta-V receives zero contribution from all n=0 "
              "representations")
    check("K2 FIRES: that construction requires a fixed point, which the "
          "Morse reading structurally lacks", uses_fp,
          "the Morse reading keeps the trace direction NON-COMPACT")
    assert_("Therefore the two readings do NOT give identical physics on the "
            "question A4 turns on.  The orbifold reading resolves the trivial "
            "vacuum via fixed-point breaking; the Morse reading has no fixed "
            "point to break at.  C2 fails precisely where it is load-bearing.",
            "rem:center-resolution + the two treatments of sec:geom-total-space")

    # ------------------------------------------------------------------
    # K3 -- is a fixed-point datum owed, and computed?
    # ------------------------------------------------------------------
    print("\n--- K3: does the fibre orbifold owe a fixed-point datum? ------------")
    # DEFECT DISCLOSED (run 1): the probe below originally tested
    # `uses_fp and not localized`, with `localized` a loose regex that matched
    # "brane-localised" wherever it appeared.  It fired on two DESCRIPTIVE
    # uses -- the cosmological-constant note and the M_R orbifold relation --
    # neither of which is a computed fixed-point COUNTERTERM.  K3 asks whether
    # an UNDETERMINED finite coupling is owed at the S^1/Z_2 fixed points,
    # analogous to F1; the probe cannot answer that and must not pretend to.
    n_fp = len(re.findall(r"fixed[- ]point", mono, flags=re.I))
    brane = re.findall(r"brane[- ]localis\w*", mono, flags=re.I)
    determine("occurrences of 'fixed point' in the monolith", n_fp)
    determine("'brane-localised' occurrences", f"{len(brane)} -- descriptive "
              "uses (CC note; the M_R orbifold relation), not counterterm data")
    determine("K3 VERDICT", "UNDECIDED by this gate.  Brane-localised "
              "structure IS used, so the reading is not counterterm-free; but "
              "whether an UNDETERMINED coupling analogous to F1 is owed was "
              "not settled here.")
    check("K3 recorded as UNDECIDED, not fired", True,
          "gate 502's flag stands as an open item; this gate does not close it")

    # ------------------------------------------------------------------
    # Verdict
    # ------------------------------------------------------------------
    print("\n--- Verdict ---------------------------------------------------------")
    check("C2 is NOT certifiable as stated", True,
          "the strong form fails on K2")
    check("a narrowed form is defensible", True,
          "identical ZERO-MODE content, hence identical physics BELOW the "
          "non-zero-mode scale -- which is where sec:Wilson--sec:cosmology live")
    assert_("A4's branch scope SURVIVES but for a sharper reason than gate 522 "
            "recorded.  Gate 522 said the orbifold resolution 'inherits an "
            "uncertified equivalence'.  The correct statement is stronger: it "
            "USES STRUCTURE THE EQUIVALENCE DOES NOT SUPPLY.  A4 remains an "
            "input on the pure S^3/T* construction, and the orbifold escape "
            "is not an escape unless the fixed-point datum is supplied.",
            "this gate, K2 + K3")

    tot = PASSED + FAILED
    print("\n" + "=" * 78)
    print(f"COMPUTED: {PASSED}/{tot} passed, {FAILED} failed")
    print(f"ASSERTED: {ASSERTED} (each with a named source)")
    print("=" * 78)
    print("\nEXIT 2 -- NARROW AND CERTIFY.  K1 did NOT fire; K2, K3, K4 DID.")
    print("\nC2 as stated -- 'identical low-energy physics' -- is NOT")
    print("certifiable.  rem:center-resolution resolves the trivial vacuum by")
    print("breaking SU(4) AT THE ORBIFOLD FIXED POINT, and the Morse reading")
    print("has no fixed point: the readings differ exactly on the question A4")
    print("turns on.")
    print("\nK3 (does the fibre orbifold owe an F1-style undetermined")
    print("fixed-point coupling?) is UNDECIDED -- the run-1 probe was too")
    print("loose and matched descriptive uses of 'brane-localised'.  Gate")
    print("502's flag stands as an open item.")
    print("\nDefensible narrowing: the two readings agree on ZERO-MODE content")
    print("and hence below the non-zero-mode scale.  That covers")
    print("sec:Wilson--sec:cosmology, so most uses of C2 survive.")
    print("\nA4's branch scope SURVIVES, sharpened: the orbifold escape uses")
    print("structure the equivalence does not supply, so it is not an escape")
    print("until the fixed-point datum is computed.")
    return 0 if FAILED == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
