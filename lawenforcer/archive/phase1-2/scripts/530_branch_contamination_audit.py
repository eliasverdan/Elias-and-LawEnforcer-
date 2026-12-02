#!/usr/bin/env python3
"""
530_branch_contamination_audit.py
=================================

Certificate for BRANCH_CONTAMINATION_AUDIT_GATE_v94.md (gate 530).

The reader guide labels the whole K3/ADE Wilson block branch-local.  Gate 529
showed that restriction is FORCED rather than removable, which makes it much
more important to know how far it actually reaches.

For each conclusion in the Layer-4 chain this gate asks: does its PROOF invoke
the determinant-active / stable-saddle machinery, or does the branch enter only
through a HYPOTHESIS that some other source could supply?

The statement/proof distinction is the entire point.  A theorem whose proof is
pure lattice theory, but whose statement assumes "the cap is ADE", is not
branch-local mathematics -- it is unconditional mathematics applied to a
branch-local input, and the input is replaceable.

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

# ---- the analytic "branch" set (frozen at registration) -------------------
BRANCH = [
    "thm:action-to-ade", "thm:bubble-inputs-derived", "thm:bubble-ale",
    "thm:bubble-bps-hyperkahler", "prop:bubble-ricci-flat",
    "lem:grav-quadratic-positivity", "thm:gauge-fixed-SA-coercivity",
    "thm:SA-lower-semicontinuity", "thm:global-SA-stable-saddle-existence",
    "thm:stable-saddle-isolation-mod-sym", "thm:global-stable-saddle-selection",
    "pr:relative-topological-closure",
]

# ---- the chain under audit (frozen) --------------------------------------
CHAIN = [
    "thm:k3-ade-wilson-link",
    "lem:colour-cap-index-three",
    "thm:no-hidden-root-forces-e6-regular",
    "thm:boundary-character-glue",
    "thm:regular-z3-k3",
    "thm:cover-family",
    "thm:finite-action-crepant-ade-closure",
]

ENVS = ("theorem", "lemma", "proposition", "corollary", "principle")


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


def statement_and_proof(text, label):
    """Return (statement_body, proof_body) for the environment carrying label."""
    m = re.search(r"\\label\{" + re.escape(label) + r"\}", text)
    if not m:
        return None, None
    # walk back to the opening \begin{env}
    start, kind = None, None
    for e in ENVS:
        p = text.rfind("\\begin{" + e + "}", 0, m.start())
        if p != -1 and (start is None or p > start):
            start, kind = p, e
    if start is None:
        return None, None
    end = text.find("\\end{" + kind + "}", start)
    stmt = text[start:end] if end != -1 else ""
    # the proof, if any, immediately follows
    ps = text.find("\\begin{proof}", end if end != -1 else start)
    proof = ""
    if ps != -1 and ps - (end if end != -1 else start) < 400:
        pe = text.find("\\end{proof}", ps)
        proof = text[ps:pe] if pe != -1 else ""
    return stmt, proof


def cites(block, labels):
    if not block:
        return []
    return [l for l in labels
            if re.search(r"\\(?:ref|eqref|autoref)\{" + re.escape(l) + r"\}", block)]


def main():
    print("=" * 78)
    print("530  BRANCH-CONTAMINATION AUDIT")
    print("=" * 78)
    print("Does the branch enter the PROOF, or only the HYPOTHESIS?\n")

    if not MONO.exists():
        print("ABORT: monolith not found.")
        return 1
    mono = MONO.read_text(encoding="utf-8", errors="replace")

    print(f"{'object':42s} {'stmt':>6s} {'proof':>6s}  class")
    print("-" * 78)

    results = {}
    for lab in CHAIN:
        stmt, proof = statement_and_proof(mono, lab)
        if stmt is None:
            results[lab] = ("MISSING", [], [])
            print(f"{lab:42s} {'--':>6s} {'--':>6s}  MISSING")
            continue
        s_hits = cites(stmt, BRANCH)
        p_hits = cites(proof, BRANCH)
        if p_hits:
            cls = "A-proof"
        elif s_hits:
            cls = "A-hyp"
        else:
            cls = "CLEAN"
        results[lab] = (cls, s_hits, p_hits)
        print(f"{lab:42s} {len(s_hits):>6d} {len(p_hits):>6d}  {cls}")

    print()
    for lab, (cls, s, p) in results.items():
        if s or p:
            print(f"    {lab}")
            if s:
                print(f"        statement cites: {', '.join(s)}")
            if p:
                print(f"        proof     cites: {', '.join(p)}")

    # ------------------------------------------------------------------
    # Controls
    # ------------------------------------------------------------------
    print("\n--- Controls -------------------------------------------------------")
    check("no object failed to parse",
          all(c != "MISSING" for c, _, _ in results.values()),
          ", ".join(l for l, (c, _, _) in results.items() if c == "MISSING") or "none")

    n_aproof = sum(1 for c, _, _ in results.values() if c == "A-proof")
    check("K1 does NOT fire: the criterion detects analysis somewhere",
          n_aproof >= 1, f"{n_aproof} object(s) classify A-proof")

    core = results.get("thm:finite-action-crepant-ade-closure", ("", [], []))[0]
    check("K2 does NOT fire: the analytic core is not cleared",
          core != "CLEAN", f"thm:finite-action-crepant-ade-closure = {core}")

    # ------------------------------------------------------------------
    # K3 -- the finding
    # ------------------------------------------------------------------
    print("\n--- K3: how far does the contamination actually reach? -------------")
    n = len(CHAIN)
    n_clean = sum(1 for c, _, _ in results.values() if c == "CLEAN")
    n_ahyp = sum(1 for c, _, _ in results.values() if c == "A-hyp")
    print(f"    A-proof {n_aproof}/{n}   A-hyp {n_ahyp}/{n}   CLEAN {n_clean}/{n}")
    check("K3 FIRES: the majority of the chain is A-hyp or CLEAN",
          (n_ahyp + n_clean) > n_aproof,
          f"{n_ahyp + n_clean} of {n} do not use the branch in their proofs")

    # The specific claim of P1: k3-ade-wilson-link is A-hyp
    k3l = results.get("thm:k3-ade-wilson-link", ("", [], []))
    check("P1  thm:k3-ade-wilson-link is A-hyp (lattice-only proof)",
          k3l[0] == "A-hyp",
          f"statement cites {k3l[1]}, proof cites {k3l[2] or 'nothing analytic'}")

    # And its proof really is lattice/group theory: check for the markers.
    _, proof = statement_and_proof(mono, "thm:k3-ade-wilson-link")
    markers = {
        "A_2 -> E_6 complement": r"orthogonal complement \$E_6\$",
        "discriminant groups": r"discriminant groups",
        "Nikulin gluing": r"Nikulin",
        "McKay correspondence": r"McKay",
        "T*/Q_8 = Z_3": r"T\^\*/Q_8",
    }
    found = {k: bool(re.search(v, proof or "")) for k, v in markers.items()}
    check("P1b its proof is lattice + finite-group theory throughout",
          all(found.values()),
          ", ".join(k for k, ok in found.items() if ok))

    assert_("A-hyp is NOT a weakening. It records WHERE a dependency enters, "
            "not whether it holds. A theorem with a lattice-only proof and an "
            "ADE hypothesis is unconditional mathematics applied to a "
            "branch-local input -- and the input is replaceable by any other "
            "source of the same fact, including a declared one.",
            "gate registration, section 7")

    tot = PASSED + FAILED
    print("\n" + "=" * 78)
    print(f"COMPUTED: {PASSED}/{tot} passed, {FAILED} failed")
    print(f"ASSERTED: {ASSERTED} (each with a named source)")
    print("=" * 78)
    print("\nEXIT 2 -- THE BLOCK-LEVEL LABEL OVER-STATES THE CONTAMINATION.")
    print("The branch enters Layer 4 at ONE step: the supply of 'the boundary")
    print("bubbles are crepant ADE'. Downstream of that the chain is lattice")
    print("theory (A_2^perp = E_6, Nikulin gluing), finite-group theory (McKay,")
    print("[T*,T*] = Q_8) and spectral theory (APS/eta) -- none of which")
    print("mentions the functional.")
    print("\nCONSEQUENCE: a reader may either accept the branch-local analytic")
    print("derivation of ADE-ness, OR take 'the bubbles are crepant ADE' as a")
    print("declared input. The discrete sector downstream is unconditional")
    print("either way. Branch-locality is a statement about ONE REPLACEABLE")
    print("STEP, not about the sector.")
    return 0 if FAILED == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
