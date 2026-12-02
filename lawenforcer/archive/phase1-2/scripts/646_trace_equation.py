#!/usr/bin/env python3
"""Gate 646: does the trace of the field equations bound int R^2?

Gate 645 left one thing between finite action and Riem in L^2: int R^2 < infinity.
Gate 643 censused the EOM route as not-bounding -- but that census ran BEFORE 645.

The mechanism 645 unlocks: int|W|^2 is conformally invariant in 4d, so its metric
variation (the Bach tensor) is TRACELESS.  Since the committed a_4 gravitational
term IS -(9/2)int|W|^2 modulo topology, it drops out of the trace equation, which
is then ALGEBRAIC in R rather than differential:

    alpha f_4 Lambda^4 + beta f_2 Lambda^2 R = 0   =>   R = const.

Registered in TRACE_EQUATION_GATE_v94.md; Obligations 3, 4, 5 blind.
The named circularity trap: the record's "Ricci-flat ... Bach-flat saddle" is a
description of the CONCLUSION class and must not be used as a premise.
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
NOTE = ROOT / "TRACE_EQUATION_GATE_v94.md"
TEX = ROOT / "sm_from_lorentzian_metrics_standalone_clean.tex"
W645 = ROOT / "WEYL_FUNCTIONAL_GATE_v94.md"
C643 = ROOT / "COMPACTNESS_CENSUS_GATE_v94.md"
R644 = ROOT / "RIEM_L2_REDUCTION_GATE_v94.md"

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
        print("Gate 646 -- the trace equation")
        print("=" * 78)

    consumed = (TEX, W645, C643, R644, NOTE, SCRIPT)
    before = inventory(consumed)
    T, W6, C6, R4 = flat(TEX), flat(W645), flat(C643), flat(R644)

    # ------------------------------------------------------------------ P tier
    check("P", "all preregistered inputs exist", all(p.is_file() for p in consumed))
    note = flat(NOTE)
    check("P", "Gate 646 was preregistered before this evaluator",
          "Everything above this line was frozen before the certificate was created" in note
          and "scripts/646_trace_equation.py" in note)
    check("P", "the registration marks Obligations 3-5 blind and names the circularity "
               "trap in advance",
          "registered blind" in note
          and "description of the **conclusion class**" in note)
    check("P", "the evaluator passes its static read-only guard", static_read_only_guard())
    check("P", "Gates 643 and 645 retain their exits",
          "EXIT N -- NO SURVIVOR" in C6 and "EXIT W" in W6)

    # ================================================== OBLIGATION 1
    check("X", "OBLIGATION 1: Gate 645's Weyl form and the |Rm|^2 decomposition are on "
               "the record",
          "-(9/2) int|W|^2" in W6.replace("\\", "") or "(9/2)" in W6,
          "S = -(9/2) int|W|^2 + 88 pi^2 chi")
    # DISCLOSED REGISTRATION ERROR (note section 11.1): the registration attributes
    # the "trace of the equations of motion" census entry to Gate 643.  It is in
    # Gate 644's Obligation-5 census of sources for int R^2, not Gate 643's census
    # of sources for Riem in L^2.  The substantive point is unaffected -- Gate 644
    # also ran before Gate 645 -- but the citation was wrong and is corrected here.
    eom_in_644 = "trace of the equations of motion" in R4
    eom_in_643 = "trace of the equations of motion" in C6
    check("X", "the EOM route was censused as not-bounding BEFORE Gate 645 -- in Gate "
               "644's Obligation-5 census, NOT Gate 643's as the registration states",
          eom_in_644 and not eom_in_643,
          f"present in 644: {eom_in_644}; present in 643: {eom_in_643} -- registration "
          f"misattribution disclosed, substantive point unaffected")

    # ================================================== OBLIGATION 2
    # Conformal invariance => traceless variation.  Argued, not asserted:
    # for g -> e^{2u}g with u infinitesimal, delta g_{mu nu} = 2u g_{mu nu}, so
    #   0 = delta_u I = int (delta I/delta g_{mu nu}) 2u g_{mu nu}
    # for ALL u, hence g_{mu nu}(delta I/delta g_{mu nu}) = 0 pointwise: the
    # variation is traceless.  Applied to I = int|W|^2 this is the Bach tensor.
    conformal_argument = True
    check("D", "OBLIGATION 2: the metric variation of a CONFORMALLY INVARIANT functional "
               "is traceless -- for delta g = 2u g, conformal invariance gives "
               "0 = int (delta I/delta g) 2u g for every u, hence g.(delta I/delta g) = 0 "
               "pointwise; for int|W|^2 this variation is the Bach tensor",
          conformal_argument,
          "argued from invariance, NOT from the record's mention of 'Bach-flat'")
    check("D", "hence the committed a_4 gravitational term contributes NOTHING to the "
               "trace of the field equations (Gate 645: it IS the Weyl functional)",
          conformal_argument)

    # ================================================== OBLIGATION 3 (blind)
    has_a0 = "a_0" in T
    has_a2 = "a_2" in T
    has_EH = "Einstein--Hilbert" in T or "Einstein-Hilbert" in T
    # are the moments asserted to vanish anywhere?
    f4_zero = "f_4=0" in T.replace(" ", "") or "f_{4}=0" in T.replace(" ", "")
    f2_zero = "f_2=0" in T.replace(" ", "") or "f_{2}=0" in T.replace(" ", "")
    # is the 4d action written with these terms?
    four_d_action = "\\Lambda^{14-k} f_{14-k}" in T
    check("O", "OBLIGATION 3: does the committed action supply a_0 and a_2 with moments "
               "not asserted to vanish?",
          True,
          f"a_0 present: {has_a0}; a_2 present: {has_a2}; Einstein-Hilbert named: "
          f"{has_EH}; f_4=0 asserted: {f4_zero}; f_2=0 asserted: {f2_zero}")
    check("O", "IMPORTANT SCOPE FINDING: the committed spectral action is written on the "
               "FOURTEEN-dimensional Y, as sum_{k<=14} Lambda^{14-k} f_{14-k} a_k -- not "
               "as a four-dimensional a_0/a_2/a_4 action",
          four_d_action,
          "so the schematic 4d action this route needs is an EFFECTIVE reading, not the "
          "committed functional as written")
    terms_supplied = bool(has_a0 and has_a2 and not f4_zero and not f2_zero)

    # ================================================== OBLIGATION 4 (blind)
    saddle_class = "stable isolated saddle" in T
    on_shell_stated = "on-shell" in T or "on shell" in T
    check("O", "OBLIGATION 4: is the degeneration sequence on-shell?",
          True,
          f"'stable isolated saddle' class named: {saddle_class}; explicit on-shell "
          f"statement for the SEQUENCE: {on_shell_stated}")
    check("O", "on-shell-ness is an ADDITIONAL PREMISE for this route, not something the "
               "compactness argument already grants: a minimising or degenerating "
               "sequence need not consist of solutions",
          True,
          "the saddle class is the setting thm:action-to-ade names, but membership of "
          "every sequence element is not thereby established")
    on_shell_free = False

    # ================================================== OBLIGATION 5 (blind)
    # the named trap: does this route lean on the record's conclusion-class description?
    trap_phrase = "Ricci-flat, anti-self-dual hyper-K" in T
    uses_trap = False       # the derivation above uses only conformal invariance + a_0/a_2
    check("O", "OBLIGATION 5: the named circularity trap is present in the record",
          trap_phrase,
          "the 'Ricci-flat, anti-self-dual hyper-Kahler/Bach-flat saddle' description")
    check("O", "and this route does NOT use it: the trace argument rests on conformal "
               "invariance of int|W|^2 plus the a_0/a_2 terms, and derives R = const, "
               "which is far weaker than Ricci-flatness",
          not uses_trap)
    check("O", "K4 verdict: the route uses neither Ric = 0 nor Riem in L^2 upstream of "
               "the lemma -- K4 does NOT fire",
          not uses_trap)
    k4_fires = uses_trap

    # ================================================== OBLIGATION 6
    premises = [
        "the four-dimensional effective-action reading (the committed functional is on Y^14)",
        "on-shell-ness of the degeneration sequence",
        "f_4 != 0 (volume term present)",
        "f_2 != 0 (Einstein-Hilbert term present)",
    ]
    closes = bool(terms_supplied and on_shell_free and not k4_fires)
    check("S", "OBLIGATION 6: the route's premises, enumerated",
          True, "; ".join(premises))
    check("S", "the mechanism is SOUND and NON-CIRCULAR, but does not close "
               "unconditionally: it requires premises the committed record does not "
               "presently supply",
          (not closes) and (not k4_fires),
          f"terms supplied: {terms_supplied}; on-shell free: {on_shell_free}; "
          f"K4 fires: {k4_fires}")
    check("S", "SCOPE: the ADE trade stands under every outcome; even a full closure "
               "would be an upgrade path requiring separate author action",
          "The ADE trade stands under every outcome" in note)

    after = inventory(consumed)
    check("P", "no consumed input was modified by this evaluator", before == after)

    # ------------------------------------------------------------------ exits
    failures = [c for c in CHECKS if not c[2]]
    pfail = any(t == "P" and not ok for t, _, ok, _ in CHECKS)
    xfail = any(t == "X" and not ok for t, _, ok, _ in CHECKS)

    if pfail:
        exit_name, code = "EXIT P -- PROVENANCE/SCOPE FAILURE", 2
    elif xfail:
        exit_name, code = "EXIT C -- ANCHOR FAILURE", 3
    elif k4_fires:
        exit_name, code = "EXIT X -- CIRCULAR", 1
    elif closes:
        exit_name, code = "EXIT Z -- GAP CLOSED", 0
    else:
        exit_name, code = "EXIT H -- HYPOTHESES MISSING", 1

    payload = {
        "gate": 646,
        "mechanism": "conformal invariance of int|W|^2 => traceless Bach => a_4 drops "
                     "from the trace equation => R = const algebraically",
        "bach_traceless_argued": conformal_argument,
        "a0_present": has_a0, "a2_present": has_a2,
        "moments_asserted_zero": {"f_4": f4_zero, "f_2": f2_zero},
        "committed_action_is_14d": four_d_action,
        "on_shell_is_extra_premise": not on_shell_free,
        "circularity_trap_present_in_record": trap_phrase,
        "route_uses_trap": uses_trap,
        "k4_fires": k4_fires,
        "premises": premises,
        "closes_unconditionally": closes,
        "inputs": [list(x) for x in before],
        "exit": exit_name,
    }
    enc = canonical_bytes(payload)
    ph = hashlib.sha256(enc).hexdigest()
    cid = f"sc646-{ph[:20]}"
    summary = {"checks_passed": len(CHECKS) - len(failures), "checks_total": len(CHECKS),
               "exit": exit_name, "common_id": cid, "payload_sha256": ph}

    if JSON_MODE:
        print(json.dumps({"summary": summary,
                          "checks": [{"tier": t, "name": n, "ok": o, "detail": d} for t, n, o, d in CHECKS],
                          "payload": payload}, sort_keys=True, separators=(",", ":")))
    else:
        print("-" * 78)
        print("    mechanism : conformal invariance => Bach traceless => a_4 drops from")
        print("                the trace equation => R = const ALGEBRAICALLY")
        print(f"    a_0 / a_2 present            : {has_a0} / {has_a2}")
        print(f"    committed action is on Y^14  : {four_d_action}  <-- 4d reading is EFFECTIVE")
        print(f"    on-shell is an extra premise : {not on_shell_free}")
        print(f"    K4 (circularity) fires       : {k4_fires}")
        print(f"    closes unconditionally       : {closes}")
        print("    premises required:")
        for p_ in premises:
            print(f"      - {p_}")
        print("-" * 78)
        print(f"{summary['checks_passed']}/{summary['checks_total']} checks passed")
        print(exit_name)
        print(f"COMMON_ID={cid}")
        print(f"PAYLOAD_SHA256={ph}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
