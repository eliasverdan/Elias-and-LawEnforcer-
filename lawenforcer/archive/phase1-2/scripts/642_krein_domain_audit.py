#!/usr/bin/env python3
"""Gate 642: the Krein/domain item -- input, consequence, and Pi_1 vs Pi_infty.

The last untested S1-SA sub-item.  Expected outcome: a genuine input (S0-KREIN
is a proved canonicity obstruction).  Unexpected question found by the scout:
thm:krein-jtrace's definitizability leg is qualified "automatic in Pi_1" while
Gate 576 recorded K_- = L^2(M,E_-) infinite-rank, hence Pi_infty, as "the
committed foundational correction".  Langer definitizability is for finite kappa.

thm:krein-jtrace(3) is what carries every local Seeley-DeWitt coefficient in the
programme through the Krein structure, so this is not a cosmetic question.

Registered in KREIN_DOMAIN_AUDIT_GATE_v94.md; Obligation 4 blind.
Delimiter-free substring matching throughout (g.640/641 lessons).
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
NOTE = ROOT / "KREIN_DOMAIN_AUDIT_GATE_v94.md"
TEX = ROOT / "sm_from_lorentzian_metrics_standalone_clean.tex"
CONTRACT = ROOT / "FOUNDATION_CONTRACT_v94.md"
LED5 = ROOT / "ledger" / "500-599.md"
NOTE641 = ROOT / "PHASE_LEDGER_AUDIT_GATE_v94.md"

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
        print("Gate 642 -- the Krein/domain item; Pi_1 vs Pi_infty")
        print("=" * 78)

    consumed = (TEX, CONTRACT, LED5, NOTE641, NOTE, SCRIPT)
    before = inventory(consumed)
    T, K, L5 = flat(TEX), flat(CONTRACT), flat(LED5)

    # ------------------------------------------------------------------ P tier
    check("P", "all preregistered inputs exist", all(p.is_file() for p in consumed))
    note = flat(NOTE)
    check("P", "Gate 642 was preregistered before this evaluator",
          "Everything above this line was frozen before the certificate was created" in note
          and "scripts/642_krein_domain_audit.py" in note)
    check("P", "the registration marks Obligation 4 blind and forbids both softening "
               "and manufacturing a gap",
          "registered blind" in note
          and "must not soften a `gap` finding" in note and "must not manufacture" in note)
    check("P", "the evaluator passes its static read-only guard", static_read_only_guard())
    check("P", "Gate 641 retains its exit", "EXIT F -- FIXED, NOT CHOSEN" in flat(NOTE641))

    # ================================================== OBLIGATION 1
    s0 = "does not determine a $GL^+(4,\\mathbb R)$-invariant positive Hilbert majorant"
    s0_alt = "no full-$GL^+(4,\\mathbb R)$-invariant positive majorant does"
    check("X", "OBLIGATION 1a: S0-KREIN's obstruction is stated",
          s0 in K or s0_alt in T)
    thm = block(T, "thm:krein-jtrace", "theorem")
    h1 = "the negative-norm defect is the single conformal sector" in thm
    h1_noprolif = "no proliferation across Kaluza--Klein levels" in thm
    pi1 = "automatic in $\\Pi_1$" in thm
    same_a2n = "carries the \\emph{same} local Seeley--DeWitt coefficients" in thm
    expsupp = "exponentially-$\\Lambda$-suppressed correction with no new positive power" in thm
    check("X", "OBLIGATION 1b: thm:krein-jtrace's (H1) and its Pi_1 qualifier are present",
          h1 and h1_noprolif and pi1, f"theorem block {len(thm)} chars")
    check("X", "OBLIGATION 1c: its conclusion (3) -- SAME local a_2n, exponentially "
               "suppressed correction -- is present",
          same_a2n and expsupp)
    g576_piinf = "K₋ = L²(M, E₋) infinite-rank ⟹ Π_∞" in L5 \
                 or "infinite-rank" in L5 and "Π_∞" in L5
    g576_committed = "the committed foundational correction" in L5
    check("X", "OBLIGATION 1d: Gate 576's Pi_infty finding is recorded in the ledger as "
               "'the committed foundational correction'",
          g576_piinf and g576_committed)

    # ================================================== OBLIGATION 2
    canonicity_not_existence = "This is a canonicity obstruction, not nonexistence" in K
    check("D", "OBLIGATION 2: the Krein/domain item is a GENUINE INPUT -- a proved "
               "obstruction, and to CANONICITY not existence (an invariant majorant "
               "cannot exist; a non-invariant one does)",
          canonicity_not_existence)

    # ================================================== OBLIGATION 3
    conditional = h1 and pi1
    check("D", "OBLIGATION 3: the consequence-freeness claim (same local a_2n) is "
               "CONDITIONAL on (H1)-(H3), not unconditional",
          conditional,
          "so the item is consequence-free only in the regime those hypotheses describe")

    # ================================================== OBLIGATION 4 (blind)
    # TIGHTENED after the first run: both booleans below originally passed through
    # loose disjuncts ("infinite-rank" and "Krein" appearing anywhere in a 463pp
    # document).  Verified by hand and replaced with precise tests naming the
    # objects.  Disclosed in note section 10.4.
    tex_records_piinf = T.count("\\Pi_\\infty") >= 2
    correction_remark = "\\label{rem:conformal-index-correction}" in T
    correction_says_not_pi1 = "the global index is countably infinite, not $\\Pi_1$" in T
    langer_scope_stated = "Langer's automatic definitisability holds \\emph{only} for finite index" in T
    thm_cites_correction = "rem:conformal-index-correction" in thm
    # the resolution the correction supplies: mode-wise rotation, not finite kappa
    modewise = "each mode rotates and the rotated trace converges" in T
    indep_definitizability = bool(correction_remark and correction_says_not_pi1
                                  and langer_scope_stated and modewise)

    if tex_records_piinf and indep_definitizability:
        obl4 = "reconciled"
    elif indep_definitizability:
        obl4 = "stale qualifier"
    else:
        obl4 = "gap"

    check("O", "OBLIGATION 4a: the MONOLITH records the Pi_infty correction explicitly, "
               "and states Langer's automatic definitisability holds ONLY for finite index",
          tex_records_piinf and langer_scope_stated,
          "the exact concern this gate registered is stated in the paper itself")
    check("O", "OBLIGATION 4b: rem:conformal-index-correction supplies the resolution -- "
               "the global index is countably infinite, NOT Pi_1, but each mode rotates "
               "and the rotated trace converges (mode-wise, not finite-kappa)",
          indep_definitizability)
    check("O", "OBLIGATION 4c: and thm:krein-jtrace CITES its own correction, so a reader "
               "of the theorem is not left with the bare Pi_1 qualifier",
          thm_cites_correction,
          "the Pi_1 phrase remains in place but is explicitly superseded at the point of use")
    check("O", "OBLIGATION 4 VERDICT (blind; softening and manufacturing both forbidden)",
          True, obl4.upper())

    # ================================================== OBLIGATION 5
    if obl4 == "gap":
        classification = ("input; consequence-freeness rests on a Pi_1 claim the committed "
                          "content contradicts -- FOUNDATIONAL FINDING")
    elif obl4 == "stale qualifier":
        classification = ("input; consequence-free, but the Pi_1 parenthetical does not "
                          "cover the physical Pi_infty space and is owed a correction")
    else:
        classification = "input; consequence-free and internally consistent"
    check("S", "OBLIGATION 5: classification recorded", True, classification)
    check("S", "downstream scope stated: thm:krein-jtrace(3) is what carries EVERY local "
               "Seeley-DeWitt coefficient through the Krein structure",
          same_a2n)
    check("S", "SCOPE: this gate does not attempt to prove or disprove definitizability "
               "in Pi_infty; it audits the committed statements for consistency",
          "does not attempt to prove or disprove" in note)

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
    elif obl4 == "gap":
        exit_name, code = "EXIT G -- DEFINITIZABILITY GAP", 1
    elif obl4 == "stale qualifier":
        exit_name, code = "EXIT Q -- STALE QUALIFIER", 0
    else:
        exit_name, code = "EXIT K -- INPUT, CONSEQUENCE-FREE, CONSISTENT", 0

    payload = {
        "gate": 642,
        "input_status": "genuine input (canonicity obstruction, not existence)",
        "H1_present": bool(h1 and h1_noprolif),
        "pi1_qualifier_present": bool(pi1),
        "conclusion3_same_a2n": bool(same_a2n and expsupp),
        "g576_pi_infty_recorded_in_ledger": bool(g576_piinf and g576_committed),
        "monolith_records_pi_infty": bool(tex_records_piinf),
        "independent_definitizability_route": bool(indep_definitizability),
        "obligation4_verdict": obl4,
        "classification": classification,
        "inputs": [list(x) for x in before],
        "exit": exit_name,
    }
    enc = canonical_bytes(payload)
    ph = hashlib.sha256(enc).hexdigest()
    cid = f"sc642-{ph[:20]}"
    summary = {"checks_passed": len(CHECKS) - len(failures), "checks_total": len(CHECKS),
               "exit": exit_name, "common_id": cid, "payload_sha256": ph}

    if JSON_MODE:
        print(json.dumps({"summary": summary,
                          "checks": [{"tier": t, "name": n, "ok": o, "detail": d} for t, n, o, d in CHECKS],
                          "payload": payload}, sort_keys=True, separators=(",", ":")))
    else:
        print("-" * 78)
        print(f"    input status              : genuine (canonicity obstruction)")
        print(f"    (H1) single conformal sec : {h1 and h1_noprolif}")
        print(f"    'automatic in Pi_1'       : {pi1}")
        print(f"    conclusion (3) same a_2n  : {same_a2n and expsupp}")
        print(f"    g576 Pi_infty in ledger   : {g576_piinf and g576_committed}")
        print(f"    Pi_infty in the MONOLITH  : {tex_records_piinf}")
        print(f"    independent definitizab.  : {indep_definitizability}")
        print(f"    Obligation 4 verdict      : {obl4.upper()}")
        print("-" * 78)
        print(f"{summary['checks_passed']}/{summary['checks_total']} checks passed")
        print(exit_name)
        print(f"COMMON_ID={cid}")
        print(f"PAYLOAD_SHA256={ph}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
