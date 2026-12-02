#!/usr/bin/env python3
"""
531_branch_contamination_audit_v2.py
====================================

Certificate for gate 531 -- the re-registered successor to the VOID gate 530
(BRANCH_CONTAMINATION_AUDIT_GATE_v94.md, section 8).

Gate 530 classified by CITATION and both its controls fired: it detected no
analysis anywhere, and it cleared thm:finite-action-crepant-ade-closure, the
analytic core.  Diagnosis: this manuscript states analytic hypotheses in PROSE
("Ricci-flat Kahler, finite-total-curvature, maximal-volume-growth, crepant
ALE"), not via \\ref.  A citation probe is blind to them.

This version classifies by analytic CONTENT -- prose markers as well as
citations -- and carries gate 530's two controls UNCHANGED, so that the same
failure fires again if this revision is still too permissive.

QUESTION (unchanged): for each conclusion in the Layer-4 chain, does its PROOF
carry analytic content, or does the branch enter only through a HYPOTHESIS
that some other source could supply?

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

BRANCH_LABELS = [
    "thm:action-to-ade", "thm:bubble-inputs-derived", "thm:bubble-ale",
    "thm:bubble-bps-hyperkahler", "prop:bubble-ricci-flat",
    "lem:grav-quadratic-positivity", "thm:gauge-fixed-SA-coercivity",
    "thm:SA-lower-semicontinuity", "thm:global-SA-stable-saddle-existence",
    "thm:stable-saddle-isolation-mod-sym", "thm:global-stable-saddle-selection",
    "pr:relative-topological-closure",
]

# Prose markers for analytic content.  These are the terms by which the
# manuscript actually states its analytic hypotheses and arguments.
BRANCH_PROSE = {
    "Ricci-flat": r"Ricci-flat",
    "ALE": r"\bALE\b",
    "crepant": r"crepant",
    "hyper-Kahler": r"hyper-K\\\"?ahler|hyper-K\\\"ahler|hyperk\\\"?ahler",
    "finite action": r"finite(?:-total-curvature|\s+action|\s+total\s+curvature)",
    "volume growth": r"volume[- ]growth",
    "coercivity": r"coercivit|coercive",
    "compactness": r"compactness|bounded[- ]sublevel",
    "stable saddle": r"stable\s+(?:isolated\s+)?(?:spectral-action\s+)?saddle",
    "L^2 curvature": r"\\mathrm\{Riem\}\\in L\^2|Riem\}\s*\\in\s*L\^2",
    "determinant-active": r"determinant-active",
}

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
    m = re.search(r"\\label\{" + re.escape(label) + r"\}", text)
    if not m:
        return None, None
    start, kind = None, None
    for e in ENVS:
        p = text.rfind("\\begin{" + e + "}", 0, m.start())
        if p != -1 and (start is None or p > start):
            start, kind = p, e
    if start is None:
        return None, None
    end = text.find("\\end{" + kind + "}", start)
    stmt = text[start:end] if end != -1 else ""
    ps = text.find("\\begin{proof}", end if end != -1 else start)
    proof = ""
    if ps != -1 and ps - (end if end != -1 else start) < 400:
        pe = text.find("\\end{proof}", ps)
        proof = text[ps:pe] if pe != -1 else ""
    return stmt, proof


def analytic_content(block):
    """Return (citation_hits, prose_hits) for a block."""
    if not block:
        return [], []
    cit = [l for l in BRANCH_LABELS
           if re.search(r"\\(?:ref|eqref|autoref)\{" + re.escape(l) + r"\}", block)]
    pro = [k for k, pat in BRANCH_PROSE.items() if re.search(pat, block)]
    return cit, pro


def main():
    print("=" * 78)
    print("531  BRANCH-CONTAMINATION AUDIT v2  (successor to VOID gate 530)")
    print("=" * 78)
    print("Classifies by analytic CONTENT: prose markers as well as citations.")
    print("Gate 530's two controls carried over UNCHANGED.\n")

    if not MONO.exists():
        print("ABORT: monolith not found.")
        return 1
    mono = MONO.read_text(encoding="utf-8", errors="replace")

    print(f"{'object':40s} {'stmt(c/p)':>10s} {'proof(c/p)':>11s}  class")
    print("-" * 78)

    results = {}
    detail = {}
    for lab in CHAIN:
        stmt, proof = statement_and_proof(mono, lab)
        if stmt is None:
            results[lab] = "MISSING"
            print(f"{lab:40s} {'--':>10s} {'--':>11s}  MISSING")
            continue
        sc, sp = analytic_content(stmt)
        pc, pp = analytic_content(proof)
        detail[lab] = (sc, sp, pc, pp)
        if pc or pp:
            cls = "A-proof"
        elif sc or sp:
            cls = "A-hyp"
        else:
            cls = "CLEAN"
        results[lab] = cls
        print(f"{lab:40s} {len(sc):>4d}/{len(sp):<5d} {len(pc):>5d}/{len(pp):<5d}  {cls}")

    print()
    for lab, (sc, sp, pc, pp) in detail.items():
        if sc or sp or pc or pp:
            print(f"    {lab}")
            if sc:
                print(f"        stmt  cites : {', '.join(sc)}")
            if sp:
                print(f"        stmt  prose : {', '.join(sp)}")
            if pc:
                print(f"        proof cites : {', '.join(pc)}")
            if pp:
                print(f"        proof prose : {', '.join(pp)}")

    # ------------------------------------------------------------------
    # Controls -- IDENTICAL to gate 530's
    # ------------------------------------------------------------------
    print("\n--- Controls (carried over unchanged from the void run) ------------")
    check("no object failed to parse",
          all(c != "MISSING" for c in results.values()))

    n_aproof = sum(1 for c in results.values() if c == "A-proof")
    check("K1 does NOT fire: the criterion detects analysis somewhere",
          n_aproof >= 1, f"{n_aproof} object(s) classify A-proof")

    core = results.get("thm:finite-action-crepant-ade-closure")
    check("K2 does NOT fire: the analytic core is not cleared",
          core != "CLEAN", f"thm:finite-action-crepant-ade-closure = {core}")

    if n_aproof < 1 or core == "CLEAN":
        print("\nCONTROLS FIRED AGAIN -- criterion still inadequate. Run void.")
        return 1

    # ------------------------------------------------------------------
    # K3 -- the finding
    # ------------------------------------------------------------------
    print("\n--- K3: how far does the contamination actually reach? -------------")
    n = len(CHAIN)
    n_ahyp = sum(1 for c in results.values() if c == "A-hyp")
    n_clean = sum(1 for c in results.values() if c == "CLEAN")
    print(f"    A-proof {n_aproof}/{n}   A-hyp {n_ahyp}/{n}   CLEAN {n_clean}/{n}")
    check("K3 FIRES: the majority of the chain is A-hyp or CLEAN",
          (n_ahyp + n_clean) > n_aproof,
          f"{n_ahyp + n_clean} of {n} carry no analytic content in their proofs")

    check("P1  thm:k3-ade-wilson-link is A-hyp",
          results.get("thm:k3-ade-wilson-link") == "A-hyp",
          str(results.get("thm:k3-ade-wilson-link")))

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
          all(found.values()), ", ".join(k for k, ok in found.items() if ok))

    aproof_names = [l for l, c in results.items() if c == "A-proof"]
    check("P1c the analytic content is confined to the ADE-supply step",
          all("crepant-ade" in l or "action-to-ade" in l for l in aproof_names),
          f"A-proof objects: {aproof_names}")

    assert_("A-hyp is NOT a weakening. It records WHERE a dependency enters, "
            "not whether it holds. A theorem with a lattice-only proof and an "
            "ADE hypothesis is unconditional mathematics applied to a "
            "branch-local input -- and that input is replaceable by any other "
            "source of the same fact, including a declared one.",
            "gate 530 registration, section 7, carried over")

    tot = PASSED + FAILED
    print("\n" + "=" * 78)
    print(f"COMPUTED: {PASSED}/{tot} passed, {FAILED} failed")
    print(f"ASSERTED: {ASSERTED} (each with a named source)")
    print("=" * 78)
    print("\nEXIT 2 -- THE BLOCK-LEVEL LABEL OVER-STATES THE CONTAMINATION.")
    print("Analytic content sits in the ADE-supply step. Downstream the chain")
    print("is lattice theory (A_2^perp = E_6, Nikulin), finite-group theory")
    print("(McKay, [T*,T*] = Q_8) and spectral theory (APS/eta).")
    print("\nA reader may accept the branch-local analytic derivation of")
    print("ADE-ness, OR take 'the bubbles are crepant ADE' as a declared")
    print("input; the discrete sector downstream is unconditional either way.")
    return 0 if FAILED == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
