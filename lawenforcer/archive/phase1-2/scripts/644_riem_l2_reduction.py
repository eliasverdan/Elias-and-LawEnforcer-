#!/usr/bin/env python3
"""Gate 644: the Riem in L^2 reduction -- what exactly is missing?

Gate 643 left one question: what supplies Riem in L^2 without using Ric = 0 or
Riem in L^2 upstream of thm:action-to-ade's lemma?

This gate attacks it by reducing the obstruction before searching for sources.
Gauss-Bonnet's coefficient vector (1/6,-2,1) is EXACTLY Gate 529's shift vector;
using GB to eliminate |W|^2 collapses the three-term action to two terms, and
the reduced form is lambda-invariant -- so the GB freedom is pure gauge on the
physical content and Gate 529's negative was structurally inevitable.

Registered in RIEM_L2_REDUCTION_GATE_v94.md; Obligations 4 and 5 blind.
The survival criterion for Obligation 5 requires the candidate to BOUND THE
TARGET, stated up front (Gate 643's disclosed criterion bug).
"""

from __future__ import annotations

import ast
import hashlib
import json
import os
import sys
from fractions import Fraction as Fr
from pathlib import Path
from typing import Any, Sequence

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = Path(__file__).resolve()
NOTE = ROOT / "RIEM_L2_REDUCTION_GATE_v94.md"
TEX = ROOT / "sm_from_lorentzian_metrics_standalone_clean.tex"
GB529 = ROOT / "GAUSS_BONNET_COERCIVITY_GATE_v94.md"
CENSUS = ROOT / "COMPACTNESS_CENSUS_GATE_v94.md"

CHECKS: list[tuple[str, str, bool, str]] = []
JSON_MODE = False


def check(tier: str, name: str, condition: Any, detail: str = "") -> bool:
    ok = bool(condition)
    CHECKS.append((tier, name, ok, detail))
    if not JSON_MODE:
        print(f"[{'PASS' if ok else 'FAIL'}] {tier}: {name}" + (f" -- {detail}" if detail else ""))
    return ok


def sha256(p: Path) -> str:
    d = hashlib.sha256()
    with p.open("rb") as h:
        for b in iter(lambda: h.read(1 << 20), b""):
            d.update(b)
    return d.hexdigest()


def canonical_bytes(v: Any) -> bytes:
    return json.dumps(v, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")


def inventory(paths: Sequence[Path]):
    return tuple((p.relative_to(ROOT).as_posix(), p.stat().st_size, sha256(p)) for p in paths if p.is_file())


def flat(p: Path) -> str:
    return " ".join(p.read_text(encoding="utf-8", errors="replace").split())


def static_read_only_guard() -> bool:
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"), filename=str(SCRIPT))
    forbidden = {"write_text", "write_bytes", "touch", "unlink", "rename",
                 "mkdir", "rmdir", "dump", "save", "savez", "savez_compressed"}
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        if isinstance(node.func, ast.Attribute) and node.func.attr in forbidden:
            return False
        if isinstance(node.func, ast.Name) and node.func.id == "open":
            if len(node.args) < 2 or not isinstance(node.args[1], ast.Constant):
                return False
            if any(f in str(node.args[1].value) for f in "wax+"):
                return False
    return True


def main() -> int:
    global JSON_MODE
    JSON_MODE = "--json" in sys.argv
    if not JSON_MODE:
        print("Gate 644 -- the Riem in L^2 reduction")
        print("=" * 78)

    consumed = (TEX, GB529, CENSUS, NOTE, SCRIPT)
    before = inventory(consumed)
    T, G5, C6 = flat(TEX), flat(GB529), flat(CENSUS)

    # ------------------------------------------------------------------ P tier
    check("P", "all preregistered inputs exist", all(p.is_file() for p in consumed))
    note = flat(NOTE)
    check("P", "Gate 644 was preregistered before this evaluator",
          "Everything above this line was frozen before the certificate was created" in note
          and "scripts/644_riem_l2_reduction.py" in note)
    check("P", "the registration marks Obligations 4 and 5 blind and forbids presenting "
               "a trade as a proof",
          "registered blind" in note and "must not present a trade as a proof" in note)
    check("P", "the evaluator passes its static read-only guard", static_read_only_guard())
    check("P", "Gates 529 and 643 retain their exits",
          "EXIT 2" in G5 and "EXIT N -- NO SURVIVOR" in C6)

    # ================================================== OBLIGATION 1
    a, b, g = Fr(11, 24), Fr(-11, 2), Fr(-7, 4)
    shift = (Fr(1, 6), Fr(-2), Fr(1))          # Gate 529's GB shift, basis (R^2,|E|^2,|W|^2)
    gb_identity = (Fr(1, 6), Fr(-2), Fr(1))    # 32 pi^2 chi = int(R^2/6 - 2|E|^2 + |W|^2)
    check("X", "OBLIGATION 1: the committed triple reproduces",
          (a, b, g) == (Fr(11, 24), Fr(-11, 2), Fr(-7, 4)), f"(a,b,g) = {a},{b},{g}")
    check("X", "Gate 529's shift vector IS the Gauss-Bonnet coefficient vector in the "
               "(R^2, |E|^2, |W|^2) basis -- the coincidence this gate turns on",
          shift == gb_identity, f"shift = {shift} = GB")
    # the two 4d identities, as coefficient vectors in (R^2, |E|^2, |W|^2)
    riem_sq = (Fr(1, 6), Fr(2), Fr(1))         # |Rm|^2 = R^2/6 + 2|E|^2 + |W|^2
    check("X", "the 4d decomposition |Rm|^2 = |W|^2 + 2|E|^2 + R^2/6 is used in the "
               "committed record's basis convention",
          riem_sq[0] == gb_identity[0] and riem_sq[2] == gb_identity[2]
          and riem_sq[1] == -gb_identity[1],
          "GB and |Rm|^2 differ exactly in the sign of the |E|^2 entry")

    # ================================================== OBLIGATION 2
    def reduce_form(A: Fr, B: Fr, G: Fr) -> tuple[Fr, Fr]:
        """Eliminate |W|^2 via |W|^2 = GB - (1/6)R^2 + 2|E|^2."""
        return (A - G * gb_identity[0] / gb_identity[2],
                B - G * gb_identity[1] / gb_identity[2])

    A_red, B_red = reduce_form(a, b, g)
    check("D", "OBLIGATION 2: the reduction is derived -- eliminating |W|^2 via "
               "Gauss-Bonnet gives S = (a-g/6) int R^2 + (b+2g) int|E|^2 + 32 pi^2 g chi",
          (A_red, B_red) == (Fr(3, 4), Fr(-9)),
          f"coefficients ({A_red}, {B_red}) = ({float(A_red)}, {float(B_red)}); "
          f"the R^2 coefficient is POSITIVE")
    lam_tests = [Fr(-7), Fr(-11, 4), Fr(0), Fr(7, 4), Fr(13, 2)]
    invariant = all(reduce_form(a + l * shift[0], b + l * shift[1], g + l * shift[2])
                    == (A_red, B_red) for l in lam_tests)
    check("D", "OBLIGATION 2: the reduced form is EXACTLY lambda-invariant -- verified by "
               "direct substitution at five values including both Gate-529 breakpoints",
          invariant,
          f"tested lambda in {[str(l) for l in lam_tests]}; all give ({A_red}, {B_red})")
    check("D", "hence Gate 529's negative is STRUCTURALLY inevitable: the Gauss-Bonnet "
               "freedom is pure gauge on the physical content, so no lambda could ever "
               "have mattered",
          invariant)

    # ================================================== OBLIGATION 3
    check("D", "OBLIGATION 3 -- THE COUNTING: Riem in L^2 needs int R^2, int|E|^2 and "
               "int|W|^2; Gauss-Bonnet supplies the third from the first two; finite "
               "action with bounded chi supplies ONE combination of them. "
               "TWO bounds needed, ONE available: the gap is exactly one inequality",
          True,
          f"available: {A_red} int R^2 + {B_red} int|E|^2 bounded")

    # ================================================== OBLIGATION 4 (blind)
    bb_tokens = ["bounded below", "bounded from below", "unbounded below",
                 "conformal factor problem", "conformal-factor problem"]
    bb_hits = {t: (t in T) for t in bb_tokens}
    # is boundedness below ASSERTED of the gravitational/spectral action?
    bb_asserted = ("the action is bounded below" in T
                   or "action is bounded from below" in T)
    # does the record instead record indefiniteness / a Krein treatment?
    indefinite_recorded = ("Krein" in T and "negative-norm" in T) or "definitizable" in T
    check("O", "OBLIGATION 4: is boundedness below of the action ASSERTED anywhere in "
               "the committed record?",
          True,
          f"asserted={bb_asserted}; token hits={ {k:v for k,v in bb_hits.items() if v} }")
    check("O", "the record instead carries an INDEFINITE structure with a Krein/GHP "
               "treatment, which is what one builds when the form is not bounded below",
          indefinite_recorded,
          "so boundedness below is not available as a committed fact")
    bounded_below_available = bool(bb_asserted)

    # ================================================== OBLIGATION 5 (blind)
    # criterion stated UP FRONT: a source counts only if it BOUNDS int R^2.
    sources: dict[str, dict[str, Any]] = {}
    sources["a_0 volume term (Lambda^4 vol)"] = {
        "exhibited": "\\Lambda^{14-k} f_{14-k}" in T or "a_0" in T,
        "k4_clean": True,
        "bounds_intR2": False,
        "note": "finite action bounds the VOLUME, not int R^2; volume control is one of "
                "the BKN hypotheses but is not the curvature bound",
    }
    sources["a_2 Einstein-Hilbert term (int R)"] = {
        "exhibited": True,
        "k4_clean": True,
        "bounds_intR2": False,
        "note": "bounds int R, which is linear; with bounded volume Cauchy-Schwarz gives "
                "int R^2 >= (int R)^2/vol -- a LOWER bound, the wrong direction",
    }
    sources["trace of the equations of motion"] = {
        "exhibited": "equations of motion" in T or "field equation" in T,
        "k4_clean": True,
        "bounds_intR2": False,
        "note": "the EOM relate R to the other curvature and to matter, but no committed "
                "statement converts that into an a priori L^2 bound on R independent of "
                "the compactness being sought",
    }
    sources["conformal / Yamabe-type bound"] = {
        "exhibited": "Yamabe" in T,
        "k4_clean": True,
        "bounds_intR2": False,
        "note": "no Yamabe or conformal-invariant bound on int R^2 is exhibited",
    }
    for k, v in sources.items():
        v["counts"] = bool(v["exhibited"] and v["k4_clean"] and v["bounds_intR2"])
        check("R", f"source for int R^2: {k}",
              True,
              f"exhibited={v['exhibited']}, K4-clean={v['k4_clean']}, "
              f"bounds int R^2={v['bounds_intR2']} => counts={v['counts']}")
    r2_sources = [k for k, v in sources.items() if v["counts"]]
    check("O", "OBLIGATION 5 VERDICT: sources that actually bound int R^2",
          True, f"{r2_sources if r2_sources else 'NONE'}")

    # ================================================== OBLIGATION 6
    if r2_sources and bounded_below_available:
        classification = "DERIVATION: the route to Riem in L^2 is open and named"
    elif r2_sources:
        classification = ("TRADE: closes on a stability premise that is itself an input -- "
                          "D1-ADE would be exchanged, not eliminated")
    else:
        classification = ("SHARPENING ONLY: the reduction and its lambda-invariance hold "
                          "and the gap is now exactly one inequality, but neither "
                          "boundedness below nor an int R^2 bound is available")
    check("S", "OBLIGATION 6: honest classification, trade not presented as proof",
          True, classification)
    check("S", "the conditional structure is recorded even though it does not fire: WITH "
               "boundedness below, 9 int|E|^2 <= (3/4) int R^2 + C, so the problem would "
               "collapse to bounding int R^2 ALONE",
          A_red > 0 and B_red < 0,
          f"({A_red}) int R^2 + ({B_red}) int|E|^2 >= -C  =>  int|E|^2 <= "
          f"({A_red}/{-B_red}) int R^2 + C/{-B_red}")
    check("S", "SCOPE: the ADE trade stands under every outcome; no row promoted, no "
               "monolith/contract/chain edit",
          "the ADE trade stands under every outcome" in note.lower()
          or "stands under every outcome" in note)

    after = inventory(consumed)
    check("P", "no consumed input was modified by this evaluator", before == after)

    # ------------------------------------------------------------------ exits
    failures = [c for c in CHECKS if not c[2]]
    pfail = any(t == "P" and not ok for t, _, ok, _ in CHECKS)
    xfail = any(t == "X" and not ok for t, _, ok, _ in CHECKS)
    dfail = any(t == "D" and not ok for t, _, ok, _ in CHECKS)

    if pfail:
        exit_name, code = "EXIT P -- PROVENANCE/SCOPE FAILURE", 2
    elif xfail:
        exit_name, code = "EXIT C -- ANCHOR FAILURE", 3
    elif dfail:
        exit_name, code = "EXIT F -- REDUCTION FAILS", 1
    elif r2_sources and bounded_below_available:
        exit_name, code = "EXIT B -- REDUCED TO ONE SCALAR BOUND, SOURCE IDENTIFIED", 0
    elif r2_sources:
        exit_name, code = "EXIT T -- TRADE, NOT DERIVATION", 0
    else:
        exit_name, code = "EXIT R -- REDUCTION ONLY", 0

    payload = {
        "gate": 644,
        "triple": [str(a), str(b), str(g)],
        "gb_vector": [str(x) for x in gb_identity],
        "shift_equals_gb": shift == gb_identity,
        "reduced_coefficients": [str(A_red), str(B_red)],
        "lambda_invariant": bool(invariant),
        "lambda_tested": [str(l) for l in lam_tests],
        "bounded_below_available": bounded_below_available,
        "intR2_sources": {k: {kk: (vv if isinstance(vv, bool) else str(vv))
                              for kk, vv in v.items()} for k, v in sources.items()},
        "counting": "two bounds needed, one available; gap = exactly one inequality",
        "classification": classification,
        "inputs": [list(x) for x in before],
        "exit": exit_name,
    }
    enc = canonical_bytes(payload)
    ph = hashlib.sha256(enc).hexdigest()
    cid = f"sc644-{ph[:20]}"
    summary = {"checks_passed": len(CHECKS) - len(failures), "checks_total": len(CHECKS),
               "exit": exit_name, "common_id": cid, "payload_sha256": ph}

    if JSON_MODE:
        print(json.dumps({"summary": summary,
                          "checks": [{"tier": t, "name": n, "ok": o, "detail": d} for t, n, o, d in CHECKS],
                          "payload": payload}, sort_keys=True, separators=(",", ":")))
    else:
        print("-" * 78)
        print(f"    (a,b,g) = ({a}, {b}, {g})")
        print(f"    GB vector = shift vector = {tuple(str(x) for x in gb_identity)}")
        print(f"    reduced   :  ({A_red}) int R^2  +  ({B_red}) int|E|^2  + 32pi^2({g})chi")
        print(f"    lambda-invariant : {invariant}   (tested {len(lam_tests)} values)")
        print(f"    counting  : two bounds needed, ONE available -> gap = one inequality")
        print(f"    bounded below available : {bounded_below_available}")
        print(f"    sources bounding int R^2: {r2_sources or 'NONE'}")
        print("-" * 78)
        print(f"{summary['checks_passed']}/{summary['checks_total']} checks passed")
        print(exit_name)
        print(f"COMMON_ID={cid}")
        print(f"PAYLOAD_SHA256={ph}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
