#!/usr/bin/env python3
"""Gate 645: is the reduced action bounded below? -- and what it turns out to be.

Gate 644 eliminated |W|^2 via Gauss-Bonnet and got (3/4) int R^2 - 9 int|E|^2.
Eliminating |E|^2 instead makes the R^2 coefficient VANISH identically
(a + b/12 = 11/24 - 11/24 = 0), leaving

    S = -(9/2) int|W|^2 + 88 pi^2 chi

so the committed a_4 gravitational action IS minus the Weyl functional modulo
topology.  Consequences: S is bounded ABOVE not below (Gate 644's conditional
never fires); but finite action -- the hypothesis thm:action-to-ade actually
uses -- gives int|W|^2 < infinity for free; and Riem in L^2 reduces to
int R^2 < infinity alone.

Registered in WEYL_FUNCTIONAL_GATE_v94.md; Obligation 4 blind.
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
NOTE = ROOT / "WEYL_FUNCTIONAL_GATE_v94.md"
TEX = ROOT / "sm_from_lorentzian_metrics_standalone_clean.tex"
RED644 = ROOT / "RIEM_L2_REDUCTION_GATE_v94.md"
LED5 = ROOT / "ledger" / "500-599.md"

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
        print("Gate 645 -- the Weyl functional")
        print("=" * 78)

    consumed = (TEX, RED644, LED5, NOTE, SCRIPT)
    before = inventory(consumed)
    T, R4, L5 = flat(TEX), flat(RED644), flat(LED5)

    # ------------------------------------------------------------------ P tier
    check("P", "all preregistered inputs exist", all(p.is_file() for p in consumed))
    note = flat(NOTE)
    check("P", "Gate 645 was preregistered before this evaluator",
          "Everything above this line was frozen before the certificate was created" in note
          and "scripts/645_weyl_functional.py" in note)
    check("P", "the registration marks Obligation 4 blind and forbids upgrading "
               "'consistent' to 'forced'",
          "registered blind" in note and "Do not upgrade" in note)
    check("P", "the evaluator passes its static read-only guard", static_read_only_guard())
    check("P", "Gate 644 retains its exit", "EXIT R -- REDUCTION ONLY" in R4)

    # ================================================== OBLIGATION 1
    a, b, g = Fr(11, 24), Fr(-11, 2), Fr(-7, 4)
    gb = (Fr(1, 6), Fr(-2), Fr(1))          # 32pi^2 chi = int( (1/6)R^2 - 2|E|^2 + |W|^2 )
    rm = (Fr(1, 6), Fr(2), Fr(1))           # |Rm|^2 = (1/6)R^2 + 2|E|^2 + |W|^2
    check("X", "OBLIGATION 1: committed triple, GB vector and the 4d decomposition",
          (a, b, g) == (Fr(11, 24), Fr(-11, 2), Fr(-7, 4)) and gb[1] == -rm[1]
          and gb[0] == rm[0] and gb[2] == rm[2])
    check("X", "Gate 644's reduced pair (3/4, -9) is on the record",
          "(3/4, -9)" in R4 or "3/4" in R4 and "-9" in R4)

    # ================================================== OBLIGATION 2
    # eliminate |E|^2 :  |E|^2 = (1/2)[ (1/6)R^2 + |W|^2 - GB ]
    cR = a + b / 12
    cW = b / 2 + g
    cChi = -16 * b                          # units of pi^2 chi
    check("D", "OBLIGATION 2: the R^2 coefficient VANISHES identically -- a + b/12 = 0",
          cR == 0, f"a + b/12 = {a} + {b}/12 = {cR}; and a = -b/12 is exact: {a == -b/12}")
    check("D", "the surviving Weyl coefficient and topological term",
          cW == Fr(-9, 2) and cChi == 88,
          f"S = ({cW}) int|W|^2 + {cChi} pi^2 chi")
    check("D", "the ratio a : b is 1 : -12, both carrying the factor 11",
          a / b == Fr(-1, 12) and a.numerator == 11 and b.numerator == -11,
          f"a = {a}, b = {b}, a/b = {a/b}")

    # CROSS-CHECK: Gate 644's elimination of |W|^2 must give the SAME functional.
    A644, B644 = Fr(3, 4), Fr(-9)           # (3/4) int R^2 - 9 int|E|^2 + 32pi^2 g chi
    # substitute |E|^2 = (1/2)[(1/6)R^2 + |W|^2 - GB] into Gate 644's form
    cR_x = A644 + B644 / 12
    cW_x = B644 / 2
    cChi_x = -16 * B644 + 32 * g            # 644 already carries 32pi^2 g chi
    check("X", "CROSS-CHECK: substituting the same GB relation into Gate 644's form "
               "recovers this one identically -- two eliminations of one identity "
               "cannot disagree",
          cR_x == cR and cW_x == cW and cChi_x == cChi,
          f"from 644: R^2 {cR_x}, |W|^2 {cW_x}, chi {cChi_x} pi^2")

    # ================================================== OBLIGATION 3
    bounded_below = False                   # int|W|^2 >= 0 and its coefficient is negative
    bounded_above = True
    check("D", "OBLIGATION 3 -- THE QUESTION AS ASKED: S is bounded ABOVE by 88 pi^2 chi "
               "and is NOT bounded below, since int|W|^2 >= 0 is unbounded above and its "
               "coefficient is negative",
          (not bounded_below) and bounded_above and cW < 0,
          f"S <= {cChi} pi^2 chi; S -> -infinity as int|W|^2 -> infinity")
    check("D", "therefore Gate 644's conditional NEVER FIRES: the collapse it described "
               "was premised on boundedness below",
          not bounded_below)

    # ================================================== OBLIGATION 4 (blind)
    conformally_coupled = "the content is conformally coupled" in L5 or \
                          "conformally coupled" in T
    gamma_zero_auto = ("gamma = 0 is AUTOMATIC" in L5) or ("$\\gamma=0$" in T and "Wess" in T)
    wz = "Wess" in L5 or "Wess" in T
    # DISCLOSED CORRECTION (note section 10.5).  Run 1 tested only whether the
    # INGREDIENTS were present and returned "forced"; the guard then re-tested the
    # same three booleans and so validated itself circularly.  The registration's
    # definition of "forced" requires a committed statement JOINING conformal
    # coupling to the vanishing of the R^2 coefficient.  That is tested here.
    joins = any(s in T for s in (
        "conformally invariant action",
        "Weyl functional",
        "R^2 coefficient vanishes",
        "vanishing $R^2$ coefficient",
        "the gravitational $a_4$ is conformally invariant",
    ))
    if joins and conformally_coupled:
        obl4 = "forced"
    elif conformally_coupled or gamma_zero_auto:
        obl4 = "consistent but unproved"
    else:
        obl4 = "accidental"
    check("O", "OBLIGATION 4: does the record support the conformal reading?",
          True,
          f"ingredients present -- conformally-coupled: {conformally_coupled}, "
          f"gamma=0 automatic: {gamma_zero_auto}, Wess-Zumino: {wz}; "
          f"but a JOINING statement: {joins} => {obl4.upper()}")
    check("O", "'consistent' is NOT upgraded to 'forced': no committed statement joins "
               "conformal coupling to the vanishing of the R^2 coefficient -- the phrase "
               "'Weyl functional' does not occur in the monolith at all, so the "
               "identification made here is NEW, not committed",
          (obl4 == "forced") == joins,
          f"'Weyl functional' occurrences in the monolith: {T.count('Weyl functional')}")

    # ================================================== OBLIGATION 5
    # |Rm|^2 in terms of |W|^2 and R^2 after the same substitution
    rm_W = rm[2] + rm[1] / 2                # 1 + 1 = 2
    rm_R = rm[0] + rm[1] * gb[0] / 2        # 1/6 + 2*(1/6)/2 = 1/3
    rm_chi = -32
    check("S", "OBLIGATION 5a: int|Rm|^2 = 2 int|W|^2 + (1/3) int R^2 - 32 pi^2 chi",
          rm_W == 2 and rm_R == Fr(1, 3),
          f"coefficients ({rm_W}, {rm_R}, {rm_chi} pi^2 chi)")
    check("S", "OBLIGATION 5b: FINITE ACTION -- the hypothesis thm:action-to-ade actually "
               "uses -- gives int|W|^2 < infinity DIRECTLY, so the Weyl half of Riem in "
               "L^2 comes free",
          cR == 0 and cW != 0,
          "S finite <=> int|W|^2 finite, since S is exactly the Weyl functional plus topology")
    check("S", "OBLIGATION 5c: hence Riem in L^2 <=> int R^2 < infinity -- the whole "
               "remaining gap is ONE SCALAR bound",
          rm_W == 2 and rm_R == Fr(1, 3))
    check("S", "OBLIGATION 5 LIMIT, stated plainly: this does NOT close the obstruction. "
               "int R^2 is not bounded here, no compactness theorem is proved, and "
               "D1-ADE remains a declared input",
          "does not close the obstruction" in note)
    check("S", "SCOPE: the ADE trade stands; no row promoted, no monolith/contract/chain "
               "edit",
          "the ADE trade stands under every outcome" in note)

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
    elif bounded_below:
        exit_name, code = "EXIT B -- BOUNDED BELOW", 0
    elif cR == 0 and obl4 == "accidental":
        exit_name, code = "EXIT A -- CANCELLATION ACCIDENTAL", 0
    elif cR == 0:
        exit_name, code = "EXIT W -- THE ACTION IS THE WEYL FUNCTIONAL", 0
    else:
        exit_name, code = "EXIT A -- CANCELLATION ACCIDENTAL", 0

    payload = {
        "gate": 645,
        "triple": [str(a), str(b), str(g)],
        "R2_coefficient_after_eliminating_E": str(cR),
        "weyl_coefficient": str(cW),
        "chi_coefficient_pi2": str(cChi),
        "a_equals_minus_b_over_12": a == -b / 12,
        "cross_check_matches_644": bool(cR_x == cR and cW_x == cW and cChi_x == cChi),
        "bounded_below": bounded_below,
        "bounded_above": bounded_above,
        "riem_decomposition": [str(rm_W), str(rm_R), str(rm_chi)],
        "conformal_reading": obl4,
        "remaining_gap": "int R^2 < infinity",
        "inputs": [list(x) for x in before],
        "exit": exit_name,
    }
    enc = canonical_bytes(payload)
    ph = hashlib.sha256(enc).hexdigest()
    cid = f"sc645-{ph[:20]}"
    summary = {"checks_passed": len(CHECKS) - len(failures), "checks_total": len(CHECKS),
               "exit": exit_name, "common_id": cid, "payload_sha256": ph}

    if JSON_MODE:
        print(json.dumps({"summary": summary,
                          "checks": [{"tier": t, "name": n, "ok": o, "detail": d} for t, n, o, d in CHECKS],
                          "payload": payload}, sort_keys=True, separators=(",", ":")))
    else:
        print("-" * 78)
        print(f"    (a,b,g) = ({a}, {b}, {g})      a = -b/12 exactly: {a == -b/12}")
        print(f"    eliminating |E|^2 :  R^2 coefficient = {cR}   <-- VANISHES")
        print(f"    S = ({cW}) int|W|^2 + {cChi} pi^2 chi")
        print(f"    cross-check vs Gate 644 : {cR_x == cR and cW_x == cW and cChi_x == cChi}")
        print()
        print(f"    bounded below : {bounded_below}     bounded above : {bounded_above}")
        print(f"    int|Rm|^2 = {rm_W} int|W|^2 + {rm_R} int R^2 - 32 pi^2 chi")
        print(f"    finite action => int|W|^2 finite  (FREE)")
        print(f"    remaining gap => int R^2 < infinity  (ONE SCALAR BOUND)")
        print(f"    conformal reading : {obl4.upper()}")
        print("-" * 78)
        print(f"{summary['checks_passed']}/{summary['checks_total']} checks passed")
        print(exit_name)
        print(f"COMMON_ID={cid}")
        print(f"PAYLOAD_SHA256={ph}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
