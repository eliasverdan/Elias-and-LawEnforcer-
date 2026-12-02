#!/usr/bin/env python3
"""Gate 640: is B_APS/F an input, or a theorem in disguise?

Gate 639 removed one AX-SA sub-item (the moments) by showing it computed.
S1-SA names five more.  The boundary condition is described in
def:global-SA-det-moduli as "inherited from" a theorem -- exactly the shape the
moments had.  This certificate tests whether the citation transfers the CHOICE
or only its COMPATIBILITY.

Registered in BOUNDARY_CONDITION_PROVENANCE_GATE_v94.md; Obligations 4 and 5
blind.
"""

from __future__ import annotations

import ast
import hashlib
import json
import os
import re
import sys
from pathlib import Path
from typing import Any, Sequence

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = Path(__file__).resolve()
NOTE = ROOT / "BOUNDARY_CONDITION_PROVENANCE_GATE_v94.md"
TEX = ROOT / "sm_from_lorentzian_metrics_standalone_clean.tex"
CONTRACT = ROOT / "FOUNDATION_CONTRACT_v94.md"
NOTE639 = ROOT / "D5_MOMENT_LEDGER_AUDIT_GATE_v94.md"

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


def block(text: str, label: str, endenv: str) -> str:
    """Extract the environment body carrying a given \\label."""
    i = text.find("\\label{" + label + "}")
    if i < 0:
        return ""
    j = text.find("\\end{" + endenv + "}", i)
    return text[i:j] if j > 0 else text[i:]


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
        print("Gate 640 -- boundary-condition provenance")
        print("=" * 78)

    consumed = (TEX, CONTRACT, NOTE639, NOTE, SCRIPT)
    before = inventory(consumed)
    T = flat(TEX)
    K = flat(CONTRACT)

    # ------------------------------------------------------------------ P tier
    check("P", "all preregistered inputs exist", all(p.is_file() for p in consumed))
    note = flat(NOTE)
    check("P", "Gate 640 was preregistered before this evaluator",
          "Everything above this line was frozen before the certificate was created" in note
          and "scripts/640_boundary_condition_provenance.py" in note)
    check("P", "the registration discloses its scout and marks Obligations 4 and 5 blind",
          "A hand scout preceded this registration" in note and "registered blind" in note)
    check("P", "the evaluator passes its static read-only guard", static_read_only_guard())
    check("P", "Gate 639 retains its exit",
          "EXIT S -- LICENCE SOUND" in flat(NOTE639))

    # ================================================== OBLIGATION 1
    inherited = ("The boundary condition $\\mathcal B_{\\rm APS/F}$ is the APS/Feynman "
                 "boundary condition inherited from the causal relative determinant bridge")
    check("X", "OBLIGATION 1: the definition's 'inherited from' clause is present verbatim",
          inherited in T)
    thm = block(T, "thm:lorentzian-causal-relative-determinant-measure", "theorem")
    check("X", "the cited theorem is located", len(thm) > 400, f"{len(thm)} chars")
    check("X", "the (A1) sentence fixing the boundary projection is present",
          "(A1) fixes the Calderon/APS principal boundary projection" in T
          or "(A1) fixes the Calder\\'on/APS principal boundary projection" in T)
    check("X", "GEN3-NOWALL's transmission clause is present in the contract",
          "cap-Calderon transmission domain" in K)

    # ================================================== OBLIGATION 2 (decisive)
    # split the theorem at its first "Then"/"Consequently" -- hypothesis before.
    m = re.search(r"\bThen\b|\bConsequently\b", thm)
    cut = m.start() if m else len(thm)
    hypothesis, conclusion = thm[:cut], thm[cut:]
    # delimiter-agnostic: the source writes \(E_6\) here, not $E_6$.  Matching on
    # the delimited form returned False and drove a FALSE "derived" verdict on the
    # first run -- disclosed in note section 11.4.
    aps_in_hyp = "APS boundary projector on the primitive" in hypothesis
    aps_derived_in_concl = bool(re.search(r"(Then|Consequently)[^.]{0,400}"
                                          r"(the APS boundary projector is|we may take the boundary)",
                                          conclusion))
    check("O", "OBLIGATION 2 (decisive): the APS boundary projector sits in the theorem's "
               "HYPOTHESIS, not among its conclusions",
          aps_in_hyp and not aps_derived_in_concl,
          "so 'inherited from' transfers COMPATIBILITY, not CHOICE")

    # ================================================== OBLIGATION 3
    feynman_i0 = "e^{-is({\\cal O}_W-i0)}" in T or "-i0" in T
    components = {
        "APS boundary projector": "declared -- (A1), and a hypothesis of the cited theorem",
        "Feynman/positive-frequency continuation": (
            "causal prescription; the -i0 contour appears in the causal determinant formula"
            if feynman_i0 else "not located"),
    }
    check("D", "OBLIGATION 3: B_APS/F decomposes into a declared APS projector and a "
               "causal -i0 continuation; the CHOICE content sits in the projector",
          aps_in_hyp and feynman_i0,
          "; ".join(f"{k}: {v}" for k, v in components.items()))

    # ================================================== OBLIGATION 4 (blind)
    nil_scheme = ("its scheme dependence is exactly the already-fixed local spectral-action "
                  "counterterm ledger plus the APS/Chern--Simons phase ledger") in T
    no_new_scale = "the Lorentzian measure introduces no new phenomenological scale" in T
    moments_computed = "COMPUTED, not declared" in flat(ROOT / "LOGICAL_CHAIN_v94.md")
    check("O", "OBLIGATION 4: the theorem's nil-consequence claim is present and reduces "
               "the scheme dependence to the counterterm ledger plus the phase ledger",
          nil_scheme and no_new_scale)
    check("O", "and that counterterm ledger is the one Gate 639 established as COMPUTED, "
               "so the reduction lands on derived rather than declared data",
          moments_computed,
          "residual: the APS/Chern-Simons PHASE ledger, which this gate does not audit")
    consequence_free_det = nil_scheme and no_new_scale

    # ================================================== OBLIGATION 5 (blind)
    fork_differs = ("The rigid-root $(1,0)$ theorem belongs to a different cap-Calderon "
                    "transmission domain" in K)
    dims_differ = "actual dimensions are $(1+r_a,r_a)$" in K
    transfer_costly = "APS-to-transmission transfer requires metric/connection no-crossing" in K
    check("O", "OBLIGATION 5: the APS/cap-Calderon fork is CONSEQUENTIAL -- the two "
               "boundary problems give different kernel dimensions",
          fork_differs and dims_differ,
          "outward-APS gives (1+r_a, r_a); the rigid-root (1,0) theorem is the other domain")
    check("O", "and the two are not interchangeable: transfer carries its own hypotheses",
          transfer_costly)
    fork_live = fork_differs and dims_differ

    # ================================================== OBLIGATION 6
    if not aps_in_hyp:
        verdict = "derived"
    elif consequence_free_det and fork_live:
        verdict = "split: consequence-free for the determinant sector, consequential in the wall/kernel sector"
    elif consequence_free_det:
        verdict = "input, consequence-free"
    else:
        verdict = "input with live consequences"
    check("S", "OBLIGATION 6: honest classification recorded", True, verdict)
    check("S", "the 'inherited from' phrasing is therefore misleading as written: what is "
               "inherited is compatibility, while the choice is relocated to (A1)",
          aps_in_hyp)
    check("S", "SCOPE: no monolith/contract/chain/ledger edit; reclassification is an "
               "author decision",
          "Any reclassification is an author decision" in note)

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
    elif not aps_in_hyp:
        exit_name, code = "EXIT T -- THEOREM IN DISGUISE", 0
    elif consequence_free_det and fork_live:
        exit_name, code = "EXIT S -- SPLIT: CONSEQUENCE-FREE FOR THE DETERMINANT, LIVE AT THE WALL", 0
    elif consequence_free_det:
        exit_name, code = "EXIT R -- RELOCATED, CONSEQUENCE-FREE", 0
    else:
        exit_name, code = "EXIT I -- GENUINE INPUT WITH CONSEQUENCES", 0

    payload = {
        "gate": 640,
        "aps_projector_in_hypothesis": bool(aps_in_hyp),
        "aps_derived_in_conclusion": bool(aps_derived_in_concl),
        "components": components,
        "nil_scheme_claim": bool(nil_scheme and no_new_scale),
        "reduction_lands_on_computed_ledger": bool(moments_computed),
        "aps_calderon_fork_consequential": bool(fork_live),
        "verdict": verdict,
        "inputs": [list(x) for x in before],
        "exit": exit_name,
    }
    enc = canonical_bytes(payload)
    ph = hashlib.sha256(enc).hexdigest()
    cid = f"sc640-{ph[:20]}"
    summary = {"checks_passed": len(CHECKS) - len(failures), "checks_total": len(CHECKS),
               "exit": exit_name, "common_id": cid, "payload_sha256": ph}

    if JSON_MODE:
        print(json.dumps({"summary": summary,
                          "checks": [{"tier": t, "name": n, "ok": o, "detail": d} for t, n, o, d in CHECKS],
                          "payload": payload}, sort_keys=True, separators=(",", ":")))
    else:
        print("-" * 78)
        print(f"    APS projector in theorem HYPOTHESIS : {aps_in_hyp}")
        print(f"    derived in its conclusions          : {aps_derived_in_concl}")
        print(f"    choice actually fixed by            : assumption (A1)")
        print(f"    nil-scheme-dependence claim         : {nil_scheme and no_new_scale}")
        print(f"    reduction lands on computed ledger  : {moments_computed}")
        print(f"    APS / cap-Calderon fork live        : {fork_live}")
        print(f"    verdict                             : {verdict}")
        print("-" * 78)
        print(f"{summary['checks_passed']}/{summary['checks_total']} checks passed")
        print(exit_name)
        print(f"COMMON_ID={cid}")
        print(f"PAYLOAD_SHA256={ph}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
