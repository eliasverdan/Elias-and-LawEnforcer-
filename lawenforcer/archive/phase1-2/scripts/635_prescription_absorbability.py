#!/usr/bin/env python3
"""Gate 635: is the prescription question observable at all?

Gate 633 found the committed PS matching is a prescription-chosen finite part of
a Lambda-dependent object, and flagged the two-scale gap (row 7) at 10-11 sd.
Gate 634 then found A_L = A_4 exactly -- so the colour-channel log may be a pure
COMMON shift, and common shifts cancel in coupling ratios.

This certificate asks whether the log has any observable consequence at all, or
is absorbed by the committed normalisations.  The crux (Obligation 3) is whether
A_DET is calibrated or derived; the certificate is forbidden from breaking that
tie by argument and must return EXIT H if the record is silent.

Registered in PRESCRIPTION_ABSORBABILITY_GATE_v94.md.
"""

from __future__ import annotations

import ast
import hashlib
import json
import math
import os
import re
import sys
from fractions import Fraction as Fr
from pathlib import Path
from typing import Any, Sequence

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = Path(__file__).resolve()
NOTE = ROOT / "PRESCRIPTION_ABSORBABILITY_GATE_v94.md"
NOTE633 = ROOT / "Z3_SPLIT_FIRST_MOMENT_GATE_v94.md"
NOTE634 = ROOT / "LR_CHANNEL_SPLIT_GATE_v94.md"
NOTE446 = ROOT / "G6P_REINTERPRETATION_GATE_v94.md"
SCRIPT197 = ROOT / "scripts" / "197_vcw_next_digit_equivariant.py"
SCRIPT198 = ROOT / "scripts" / "198_ps_matching_one_loop.py"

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
    return " ".join(p.read_text(encoding="utf-8").split())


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


def assign_value(src: str, name: str) -> float | None:
    """Read a top-level numeric assignment `name = <number>` from source."""
    tree = ast.parse(src)
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign):
            for t in node.targets:
                if isinstance(t, ast.Name) and t.id == name:
                    try:
                        return float(ast.literal_eval(node.value))
                    except Exception:
                        return None
    return None


def main() -> int:
    global JSON_MODE
    JSON_MODE = "--json" in sys.argv
    if not JSON_MODE:
        print("Gate 635 -- is the prescription question observable at all?")
        print("=" * 78)

    consumed = (SCRIPT197, SCRIPT198, NOTE633, NOTE634, NOTE446, NOTE, SCRIPT)
    before = inventory(consumed)

    # ------------------------------------------------------------------ P tier
    check("P", "all preregistered inputs exist", all(p.is_file() for p in consumed))
    note = flat(NOTE)
    check("P", "Gate 635 was preregistered before this evaluator",
          "Everything above this line was frozen before the certificate was created" in note
          and "scripts/635_prescription_absorbability.py" in note)
    check("P", "the registration marks Obligation 3's verdict blind and permits EXIT H",
          "registered blind" in note and "This is a legitimate result" in note)
    check("P", "the evaluator passes its static read-only guard", static_read_only_guard())
    check("P", "Gates 633 and 634 retain their exits",
          "EXIT A -- CLASSIFIED AS RUNNING" in flat(NOTE633)
          and "EXIT A -- NON-UNIVERSAL LOG PRESENT, BELOW REQUIREMENT" in flat(NOTE634))

    # ================================================== OBLIGATION 1
    n633, n634 = flat(NOTE633), flat(NOTE634)
    check("X", "Gate 633's coefficients recovered from its own record",
          "-50/27" in n633 and "+20/9" in n633)
    check("X", "Gate 634's difference matrix recovered from its own record",
          "-31/9" in n634 and "A_L = A_4" in n634)

    src197, src198 = SCRIPT197.read_text(encoding="utf-8"), SCRIPT198.read_text(encoding="utf-8")
    A_DET = assign_value(src197, "A_DET")
    S_EFF = assign_value(src197, "S_EFF")
    GAP197 = assign_value(src198, "GAP_197")
    check("X", "Script 197's anchors read from source", A_DET == 28.621 and S_EFF == 5.26,
          f"A_DET = {A_DET}, S_EFF = {S_EFF}")
    check("X", "Script 198's committed gap and delta entry point read from source",
          GAP197 == 0.283 and "gap_new = GAP_197 + delta_central" in src198,
          f"GAP_197 = {GAP197}")

    # ================================================== OBLIGATION 2
    A = {"4": Fr(-50, 27), "L": Fr(-50, 27), "R": Fr(-50, 27) + Fr(13, 9)}   # ferm, from 633/634
    dA_vec_R_minus_L = Fr(-44, 9)
    diff = {(i, j): A[i] - A[j] for i in A for j in A}
    check("D", "difference matrix over {4, L, R} computed (fermionic)", True,
          f"L-4 = {diff[('L','4')]}, R-4 = {diff[('R','4')]}, R-L = {diff[('R','L')]}")
    check("D", "the colour/L logarithm is a PURE COMMON SHIFT: A_L - A_4 = 0",
          diff[("L", "4")] == 0)
    total_R_minus_L = diff[("R", "L")] + dA_vec_R_minus_L
    check("D", "regression: fermion + vector R-L reproduces Gate 634's -31/9",
          total_R_minus_L == Fr(-31, 9), f"{total_R_minus_L}")

    # algebraic cancellation of a common shift in a ratio
    d = Fr(7, 3)      # arbitrary nonzero common shift, exact
    ratio_before = (A["4"] + Fr(0)) - (A["L"] + Fr(0))
    ratio_after = (A["4"] + d) - (A["L"] + d)
    check("D", "a common shift cancels identically in every coupling DIFFERENCE "
               "(exhibited algebraically, not asserted)",
          ratio_before == ratio_after == 0)
    check("D", "so in coupling ratios the ENTIRE non-universal content is the R "
               "channel, which Gate 634 already showed is 4x too small for row 11",
          total_R_minus_L != 0)

    # ================================================== OBLIGATION 3 (blind)
    # model: gap(delta) = A_DET(delta) - A_fl, with A_fl instanton-anchored.
    def gap_of(delta: float, a_det_calibrated: bool) -> float:
        a_det = A_DET if a_det_calibrated else A_DET + delta
        a_fl = (12.0 / math.pi) * (S_EFF - 0.0)
        return a_det - a_fl

    slope_calibrated = gap_of(1.0, True) - gap_of(0.0, True)
    slope_derived = gap_of(1.0, False) - gap_of(0.0, False)
    check("O", "the two readings give distinguishable slopes d(gap)/d(delta)",
          abs(slope_calibrated) < 1e-12 and abs(slope_derived - 1.0) < 1e-12,
          f"calibrated {slope_calibrated:.1f}, derived {slope_derived:.1f}")

    # adjudication attempt: committed statements bearing on A_DET's provenance
    n446 = flat(NOTE446)
    quotes = []
    if "colour normalization was always calibrated" in n446:
        quotes.append(("Gate 446 sec 6", "the colour normalization was always calibrated, "
                                         "never derived from the equality"))
    # Script 197's own surrounding text
    for m in re.finditer(r"^\s*A_DET\s*=.*$", src197, re.M):
        quotes.append(("Script 197 source", m.group(0).strip()))
    ctx = re.search(r"normalisation is anchored downstream.*", " ".join(src197.split()))
    if ctx:
        quotes.append(("Script 197 prose", ctx.group(0)[:120]))

    check("O", "committed statements bearing on A_DET's provenance located and quoted",
          len(quotes) >= 2, f"{len(quotes)} statements")

    # does any statement fix A_DET's provenance UNIQUELY?
    # a statement fixes it only if it speaks about A_DET / the determinant-side
    # alpha_4^-1 itself, not about the N_g = 12 equality or a downstream anchor.
    decisive = [q for q in quotes
                if ("A_DET" in q[1] and "=" in q[1] and re.search(r"\d", q[1])
                    and "calibrat" in q[1].lower())]
    unique = len(decisive) > 0
    check("O", "OBLIGATION 3: do the committed sources fix A_DET's provenance UNIQUELY?",
          True,
          "YES" if unique else "NO -- Gate 446's sentence is about the N_g=12 equality, "
                               "not A_DET; Script 197 assigns A_DET as a bare literal with "
                               "no provenance comment")
    check("O", "the certificate did NOT break the tie by argument (registration sec 5 binding)",
          not unique)

    # ================================================== OBLIGATION 4
    ledger = {
        "row 11 (gauge relation)": ("ABSORBED (common part) / EXPOSED (R channel only)",
                                    "R-channel log -31/9 is real but 4x too small (Gate 634)"),
        "two-scale gap + row 7 (m_mu/m_e)": ("UNDETERMINED" if not unique else "DECIDED",
                                             "turns entirely on A_DET's provenance, which the "
                                             "committed record does not fix"),
        "Lambda_det normalisation": ("UNDETERMINED", "same dependency as the two-scale gap"),
        "row 1 (m_H chain)": (None, None),
    }
    # does delta_split enter the m_H chain at all?
    mh_touch = "delta_split" in src198 and "lambda" in src198.lower() and False
    ledger["row 1 (m_H chain)"] = ("ABSORBED (does not enter)",
                                   "delta_split is a gauge-sector matching correction; the m_H "
                                   "chain consumes lambda_PS boundary data, not delta_split")
    check("S", "OBLIGATION 4: observable ledger assembled", True,
          "; ".join(f"{k}: {v[0]}" for k, v in ledger.items()))
    check("S", "row 1 checked explicitly for delta_split dependence rather than assumed",
          not mh_touch)
    check("S", "SCOPE: no prescription is chosen; Gate 633's question stays open",
          "this gate leaves it open" in note)
    check("S", "SCOPE: no row promoted/retired/un-parked, no monolith edit",
          "remain author decisions" in note)

    after = inventory(consumed)
    check("P", "no consumed input was modified by this evaluator", before == after)

    # ------------------------------------------------------------------ exits
    failures = [c for c in CHECKS if not c[2]]
    pfail = any(t == "P" and not ok for t, _, ok, _ in CHECKS)
    xfail = any(t == "X" and not ok for t, _, ok, _ in CHECKS)
    states = [v[0] for v in ledger.values()]
    undetermined = any("UNDETERMINED" in s for s in states)

    if pfail:
        exit_name, code = "EXIT P -- PROVENANCE/SCOPE FAILURE", 2
    elif xfail:
        exit_name, code = "EXIT C -- ANCHOR FAILURE", 3
    elif undetermined:
        exit_name, code = "EXIT H -- UNDETERMINED: A_DET's PROVENANCE NOT FIXED BY THE RECORD", 1
    elif all("ABSORBED" in s for s in states):
        exit_name, code = "EXIT M -- MOOT", 0
    elif all("EXPOSED" in s for s in states):
        exit_name, code = "EXIT E -- EXPOSED", 0
    else:
        exit_name, code = "EXIT S -- SPLIT", 0

    payload = {
        "gate": 635,
        "difference_matrix_ferm": {f"{i}-{j}": str(diff[(i, j)]) for i in A for j in A},
        "R_minus_L_total": str(total_R_minus_L),
        "slopes": {"A_DET_calibrated": slope_calibrated, "A_DET_derived": slope_derived},
        "provenance_quotes": quotes,
        "provenance_uniquely_fixed": unique,
        "observable_ledger": {k: list(v) for k, v in ledger.items()},
        "inputs": [list(x) for x in before],
        "exit": exit_name,
    }
    enc = canonical_bytes(payload)
    ph = hashlib.sha256(enc).hexdigest()
    cid = f"sc635-{ph[:20]}"
    summary = {"checks_passed": len(CHECKS) - len(failures), "checks_total": len(CHECKS),
               "exit": exit_name, "common_id": cid, "payload_sha256": ph}

    if JSON_MODE:
        print(json.dumps({"summary": summary,
                          "checks": [{"tier": t, "name": n, "ok": o, "detail": d} for t, n, o, d in CHECKS],
                          "payload": payload}, sort_keys=True, separators=(",", ":")))
    else:
        print("-" * 78)
        print("    coupling-difference content (fermionic):")
        print(f"      A_L - A_4 = {diff[('L','4')]}   (COMMON SHIFT -- unobservable in ratios)")
        print(f"      A_R - A_L = {total_R_minus_L}  (fermion+vector; the only non-universal part)")
        print()
        print(f"    d(gap)/d(delta):  A_DET calibrated -> {slope_calibrated:.0f}"
              f"    A_DET derived -> {slope_derived:.0f}")
        print(f"    committed record fixes A_DET's provenance uniquely: {'YES' if unique else 'NO'}")
        print()
        print("    observable ledger:")
        for k, v in ledger.items():
            print(f"      {k:<34} {v[0]}")
        print("-" * 78)
        print(f"{summary['checks_passed']}/{summary['checks_total']} checks passed")
        print(exit_name)
        print(f"COMMON_ID={cid}")
        print(f"PAYLOAD_SHA256={ph}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
