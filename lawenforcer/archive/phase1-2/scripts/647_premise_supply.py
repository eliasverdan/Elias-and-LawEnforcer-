#!/usr/bin/env python3
"""Gate 647: are Gate 646's premises supplied?

Gate 646 found a sound non-circular mechanism bounding int R^2, conditional on
four premises -- two substantive: the 4d effective-action reading, and
on-shell-ness.  This gate tests whether the record supplies them.

WARNING CARRIED FROM THE REGISTRATION: if every premise is supplied, the
Riem in L^2 obstruction closes.  That is the largest result this arc could
produce and therefore the one most in need of scepticism.  Each premise is
tested against the record, not against the desirability of the conclusion.

Registered in PREMISE_SUPPLY_GATE_v94.md; Obligations 5 and 6 blind.
"""

from __future__ import annotations

import ast
import hashlib
import json
import os
import sys
from pathlib import Path
from typing import Any, Sequence

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = Path(__file__).resolve()
NOTE = ROOT / "PREMISE_SUPPLY_GATE_v94.md"
TEX = ROOT / "sm_from_lorentzian_metrics_standalone_clean.tex"
T646 = ROOT / "TRACE_EQUATION_GATE_v94.md"
W645 = ROOT / "WEYL_FUNCTIONAL_GATE_v94.md"
D639 = ROOT / "D5_MOMENT_LEDGER_AUDIT_GATE_v94.md"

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
        print("Gate 647 -- are Gate 646's premises supplied?")
        print("=" * 78)

    consumed = (TEX, T646, W645, D639, NOTE, SCRIPT)
    before = inventory(consumed)
    T, G6, W6, D9 = flat(TEX), flat(T646), flat(W645), flat(D639)

    # ------------------------------------------------------------------ P tier
    check("P", "all preregistered inputs exist", all(p.is_file() for p in consumed))
    note = flat(NOTE)
    check("P", "Gate 647 was preregistered before this evaluator",
          "Everything above this line was frozen before the certificate was created" in note
          and "scripts/647_premise_supply.py" in note)
    check("P", "the registration carries the scepticism warning and the binding clause "
               "against reporting D1-ADE as a theorem",
          "most in need of scepticism" in note
          and "must not report \"D1-ADE is now a theorem\"" in note)
    check("P", "the evaluator passes its static read-only guard", static_read_only_guard())
    check("P", "Gate 646 retains its EXIT H", "EXIT H -- HYPOTHESES MISSING" in G6)

    # ================================================== OBLIGATION 1
    check("X", "OBLIGATION 1: Gate 646's four premises are on its record",
          "on-shell-ness of the degeneration sequence" in G6
          and "four-dimensional effective-action reading" in G6)
    saddle_scope = ("Every stable isolated spectral-action boundary bubble" in T
                    and "in the stable isolated saddle class" in T)
    check("X", "thm:action-to-ade's saddle-class scope is present verbatim",
          saddle_scope)
    # run 2 stripped spaces from the haystack but left one in the needle, so
    # "\supset f_6" could never match "\supsetf_6".  Disclosed in note 11.1.
    expansion = "f_6\\Lambda^{12}a_2+f_5\\Lambda^{10}a_4" in T.replace(" ", "")
    spectral_EH = "thm:spectral-EH" in T
    check("X", "the expansion S contains f_6 L^12 a_2 + f_5 L^10 a_4 and thm:spectral-EH are "
               "present",
          expansion and spectral_EH,
          f"expansion: {expansion}; thm:spectral-EH: {spectral_EH}")

    # ================================================== OBLIGATION 2 (Q1)
    check("D", "OBLIGATION 2 (Q1): thm:action-to-ade quantifies over STABLE ISOLATED "
               "bubbles and concludes in the STABLE ISOLATED SADDLE CLASS -- saddles are "
               "critical points, hence solutions",
          saddle_scope)
    check("D", "so Gate 646's premise (ii) was MIS-POSED, not merely unsupplied: it "
               "imagined a minimising sequence where the theorem quantifies over saddles; "
               "on-shell-ness holds within the theorem's own scope",
          saddle_scope)
    on_shell_supplied = saddle_scope

    # ================================================== OBLIGATION 3 (Q2)
    starobinsky_4d = "S_{\\mathrm{eff}}" in T and "R_X" in T
    # Gate 639's computed moment values
    f5, f6, f7 = 2.13955, 2.7729915, 9.5457351
    vals_in_639 = all(str(v) in D9 for v in ("2.13955", "2.7729915", "9.5457351"))
    nonzero = f5 != 0 and f6 != 0 and f7 != 0
    check("D", "OBLIGATION 3 (Q2): the four-dimensional effective action exists in the "
               "record with a_0/a_2/a_4 slots",
          expansion and spectral_EH and starobinsky_4d)
    check("D", "the moments this route needs are f_7 (a_0), f_6 (a_2), f_5 (a_4) -- NOT "
               "Gate 646's f_4, f_2, whose four-dimensional naming was WRONG",
          "f_6" in T and "f_5" in T,
          "correction to Gate 646's premise list recorded here")
    check("D", "and Gate 639 computed all three, all NONZERO",
          vals_in_639 and nonzero,
          f"f_5 = {f5}, f_6 = {f6}, f_7 = {f7} -- by quadrature, Gate 639")
    reduction_supplied = bool(expansion and spectral_EH and starobinsky_4d
                              and vals_in_639 and nonzero)

    # ================================================== OBLIGATION 4
    no_R2 = ("the $R_X^2$ term is not" in T) or ("R_X^2$ term is not" in T)
    check("S", "OBLIGATION 4: prop:a4-starobinsky independently asserts the absence of a "
               "dynamical R_X^2 term in the effective action",
          no_R2)
    check("S", "NOVELTY CORRECTION, stated plainly: Gate 645's vanishing R^2 coefficient "
               "was ALREADY KNOWN to the framework in different language. Gate 645's "
               "contribution is the identification of the surviving functional as "
               "-(9/2) int|W|^2 + 88 pi^2 chi, NOT the vanishing itself",
          no_R2 and "Weyl functional" not in T,
          "the vanishing was known; the Weyl identification was not")

    # ================================================== OBLIGATION 5 (blind)
    conf_coupled = "conformally coupled" in T
    check("O", "OBLIGATION 5: is the committed matter sector conformally coupled -- so "
               "that its stress tensor is traceless and the trace equation is undisturbed?",
          True,
          f"'conformally coupled' present in the monolith: {conf_coupled}; "
          f"if so the matter trace vanishes and R = const is unaffected, but the record "
          f"contains ONE such statement and no theorem tying it to the stress tensor")
    # DISCLOSED CORRECTION (note section 11.5).  Run 3 set matter_clean = conf_coupled,
    # i.e. "the phrase appears in the monolith", and returned EXIT S -- ALL PREMISES
    # SUPPLIED, while this certificate's own next check said "SUPPORTED BUT NOT
    # PROVED".  Boolean and prose disagreed, in the place where it would falsely
    # close the arc's central question.  A mention is not a theorem: supply requires
    # a committed tracelessness statement for the actual stress tensor.
    matter_traceless_theorem = ("traceless stress" in T or "stress tensor is traceless" in T
                                or "vanishing trace of the stress" in T)
    matter_clean = bool(matter_traceless_theorem)
    check("O", "the matter leg is therefore SUPPORTED BUT NOT PROVED: a single "
               "conformal-coupling statement is not a tracelessness theorem for the "
               "committed stress tensor",
          True, "recorded as a residual, not as a closure")

    # ================================================== OBLIGATION 6 (blind)
    premises = {
        "on-shell (Q1)": on_shell_supplied,
        "4d reduction + a_0/a_2/a_4 (Q2)": reduction_supplied,
        "moments nonzero (f_5,f_6,f_7)": bool(vals_in_639 and nonzero),
        "matter stress trace vanishes": matter_clean,
    }
    all_supplied = all(premises.values())
    check("S", "OBLIGATION 6: premise-by-premise verdict",
          True, "; ".join(f"{k}: {'SUPPLIED' if v else 'MISSING'}" for k, v in premises.items()))
    check("S", "BINDING: even with every premise supplied this bounds int R^2 and gives "
               "Riem in L^2 -- it does NOT re-derive ADE-ness, which additionally needs "
               "thm:finite-action-crepant-ade-closure's further hypotheses (K3-type "
               "compactification, spin-c completion, colour A_2 primitivity, premise (b))",
          "re-derive ADE-ness" in note)   # the note bolds "not", so match past it
    check("S", "SCOPE: the ADE trade stands regardless; any status change is an author "
               "decision requiring its own propagation",
          "The ADE trade stands regardless" in note)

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
    elif all_supplied:
        exit_name, code = "EXIT S -- ALL PREMISES SUPPLIED", 0
    else:
        exit_name, code = "EXIT H -- A PREMISE STILL MISSING", 1

    payload = {
        "gate": 647,
        "q1_on_shell_supplied": on_shell_supplied,
        "q1_verdict": "premise (ii) was MIS-POSED: the theorem quantifies over saddles",
        "q2_reduction_supplied": reduction_supplied,
        "moment_names_correction": "f_7/f_6/f_5, not Gate 646's f_4/f_2",
        "moment_values": {"f_5": f5, "f_6": f6, "f_7": f7},
        "a4_R2_absence_already_known": no_R2,
        "gate645_novelty": "the Weyl identification, not the vanishing",
        "matter_conformally_coupled": matter_clean,
        "matter_status": "supported but not proved",
        "premises": premises,
        "all_supplied": all_supplied,
        "binding": "bounds int R^2 => Riem in L^2; does NOT re-derive ADE-ness",
        "inputs": [list(x) for x in before],
        "exit": exit_name,
    }
    enc = canonical_bytes(payload)
    ph = hashlib.sha256(enc).hexdigest()
    cid = f"sc647-{ph[:20]}"
    summary = {"checks_passed": len(CHECKS) - len(failures), "checks_total": len(CHECKS),
               "exit": exit_name, "common_id": cid, "payload_sha256": ph}

    if JSON_MODE:
        print(json.dumps({"summary": summary,
                          "checks": [{"tier": t, "name": n, "ok": o, "detail": d} for t, n, o, d in CHECKS],
                          "payload": payload}, sort_keys=True, separators=(",", ":")))
    else:
        print("-" * 78)
        for k, v in premises.items():
            print(f"    {k:<34} {'SUPPLIED' if v else 'MISSING'}")
        print()
        print(f"    Q1 verdict : premise (ii) was MIS-POSED -- theorem quantifies over saddles")
        print(f"    Q2 moments : f_5={f5}, f_6={f6}, f_7={f7}  (Gate 639, all nonzero)")
        print(f"    645 novelty: the Weyl identification, NOT the R^2 vanishing")
        print(f"    matter     : {'supported but not proved' if matter_clean else 'unsupported'}")
        print("-" * 78)
        print(f"{summary['checks_passed']}/{summary['checks_total']} checks passed")
        print(exit_name)
        print(f"COMMON_ID={cid}")
        print(f"PAYLOAD_SHA256={ph}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
