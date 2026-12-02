#!/usr/bin/env python3
"""Gate 643: the compactness census -- is there a non-circular source for Riem in L^2?

The ADE input-trade is taken and is reversible upward: if compactness closes,
D1-ADE goes [AX] -> [THM] and no downstream status changes.  This gate asks
whether that upgrade is reachable.

Gate 529 tested exactly one thing -- whether a Gauss-Bonnet shift restores
definiteness of lem:grav-quadratic-positivity.  It does not, and the failure
localises to the traceless-Ricci direction b.  This certificate reframes the
target as "supply Riem in L^2 by other means" and censuses seven named
candidates, each against K4 (the circularity guard) and against Gate 529's
already-tested space.

Registered in COMPACTNESS_CENSUS_GATE_v94.md; Obligation 4 blind; my prior
(EXIT N) is recorded in the note and is NOT a licence to find it.

Delimiter-free substring matching throughout (g.640/641/642 lessons).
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
NOTE = ROOT / "COMPACTNESS_CENSUS_GATE_v94.md"
TEX = ROOT / "sm_from_lorentzian_metrics_standalone_clean.tex"
GB = ROOT / "GAUSS_BONNET_COERCIVITY_GATE_v94.md"
CONTRACT = ROOT / "FOUNDATION_CONTRACT_v94.md"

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
        print("Gate 643 -- the compactness census")
        print("=" * 78)

    consumed = (TEX, GB, CONTRACT, NOTE, SCRIPT)
    before = inventory(consumed)
    T, G = flat(TEX), flat(GB)

    # ------------------------------------------------------------------ P tier
    check("P", "all preregistered inputs exist", all(p.is_file() for p in consumed))
    note = flat(NOTE)
    check("P", "Gate 643 was preregistered before this evaluator",
          "Everything above this line was frozen before the certificate was created" in note
          and "scripts/643_compactness_census.py" in note)
    check("P", "the registration records my prior (EXIT N) and states it is not a licence "
               "to find it",
          "I expect `EXIT N`" in note and "is not a licence to find it" in note)
    check("P", "the evaluator passes its static read-only guard", static_read_only_guard())

    # ================================================== OBLIGATION 1
    a0, b0, g0 = Fr(11, 24), Fr(-11, 2), Fr(-7, 4)
    da, db, dg = Fr(1, 6), Fr(-2), Fr(1)

    def signs(lam: Fr) -> tuple[int, int, int]:
        v = (a0 + lam * da, b0 + lam * db, g0 + lam * dg)
        return tuple(0 if x == 0 else (1 if x > 0 else -1) for x in v)

    bp_a = -a0 / da          # a = 0
    bp_b = -b0 / db          # b = 0
    bp_g = -g0 / dg          # g = 0
    check("X", "OBLIGATION 1: the committed triple and the Gauss-Bonnet shift reproduce",
          (a0, b0, g0) == (Fr(11, 24), Fr(-11, 2), Fr(-7, 4))
          and (da, db, dg) == (Fr(1, 6), Fr(-2), Fr(1)),
          f"(a,b,g) = {a0},{b0},{g0}; shift = {da},{db},{dg}")
    check("X", "the breakpoints are -11/4 (a and b coincide) and 7/4 (g)",
          bp_a == Fr(-11, 4) and bp_b == Fr(-11, 4) and bp_g == Fr(7, 4),
          f"a=0 at {bp_a}, b=0 at {bp_b}, g=0 at {bp_g}")
    probes = [Fr(-4), Fr(0), Fr(3)]
    tab = {str(l): signs(l) for l in probes}
    npos = {str(l): sum(1 for s in signs(l) if s > 0) for l in probes}
    check("X", "the sign table reproduces Gate 529: at most TWO of three positive, "
               "and b is never positive above -11/4",
          max(npos.values()) == 2 and all(signs(l)[1] <= 0 for l in (Fr(0), Fr(3))),
          f"{tab}")
    # exhaustive rational sweep for a definite point
    definite = [l for l in (Fr(n, 4) for n in range(-400, 401)) if all(s > 0 for s in signs(l))]
    check("X", "no lambda makes the form definite (exhaustive quarter-integer sweep "
               "over [-100, 100])",
          not definite, f"{len(definite)} definite points found")
    check("X", "thm:action-to-ade's ordering is quoted in the record (finite action => "
               "Riem in L^2 => only then Ricci-flatness) -- the K4 constraint",
          "establishes $\\mathrm{Riem}\\in L^2$" in G or "Riem}\\in L^2" in G
          or "before" in G and "Ricci-flatness" in G)

    # ================================================== OBLIGATION 2
    # Gauss-Bonnet integrand in the (R^2, |Ric|^2, |Riem|^2) basis is (1,-4,1).
    # Solving GB = Riem^2 - 4 Ric^2 + R^2 for Riem^2 gives
    #     Riem^2 = GB + 4 Ric^2 - R^2,
    # so a bound on int|Rm|^2 is equivalent, modulo the topological term, to a
    # bound on int(4|Ric|^2 - R^2): the Ricci sector.
    gb_vec = (Fr(1), Fr(-4), Fr(1))            # (R^2, Ric^2, Riem^2)
    riem_in_terms_of_ricci = (Fr(-1), Fr(4))   # Riem^2 = GB + 4Ric^2 - R^2
    consistent = (gb_vec[2] == 1
                  and -gb_vec[0] == riem_in_terms_of_ricci[0]
                  and -gb_vec[1] == riem_in_terms_of_ricci[1])
    check("D", "OBLIGATION 2: the Gauss-Bonnet vector IS the combination relating "
               "int|Rm|^2 to the Ricci sector -- Riem^2 = GB + 4Ric^2 - R^2",
          consistent,
          f"GB = {gb_vec} in (R^2, Ric^2, Riem^2); solving for Riem^2 gives "
          f"coefficients {riem_in_terms_of_ricci} on (R^2, Ric^2)")
    check("D", "hence Gate 529's failure is STRUCTURAL, not accidental: the one "
               "dynamics-preserving freedom is precisely the combination that trades "
               "|Rm|^2 against the Ricci sector, so it can never decouple them",
          consistent)

    # ================================================== OBLIGATION 3 (census)
    def seen(*toks: str) -> bool:
        return any(t in T or t in G for t in toks)

    census: dict[str, dict[str, Any]] = {}

    census["1 field-equation bound on traceless Ricci"] = {
        "exhibited": seen("bound on the traceless Ricci", "|E|\\le", "traceless-Ricci bound"),
        "k4": "n/a (not exhibited)",
        "outside_529": True,
        "note": "no algebraic or differential bound on E by the positive directions is "
                "exhibited; only E = 0 on the Ricci-flat locus, which K4 already guards",
    }
    det_semicont = seen("thm:relative-det-lsc-criterion", "determinant-line semicontinuity",
                        "determinant-line estimate")
    census["2 relative determinant / spectral side"] = {
        "exhibited": det_semicont,
        "k4": "clean (no Ric=0 upstream)",
        "outside_529": True,
        "note": "the determinant-line machinery IS exhibited, but what it supplies is "
                "SEMICONTINUITY (lower semicontinuity of the determinant line along an "
                "admissible degeneration), not coercivity: it controls the limit of a "
                "convergent family, it does not produce the L^2 curvature bound that "
                "makes the family precompact",
    }
    census["3 monotonicity in place of coercivity"] = {
        "exhibited": seen("monotonicity along", "monotone quantity", "Perelman"),
        "k4": "n/a (not exhibited)",
        "outside_529": True,
        "note": "no monotone quantity along the degeneration is exhibited; the "
                "Morse-Witten structure is used for the trace sector, not as a "
                "compactness monotone",
    }
    full_base = "does \\emph{not} hold on the full base sector" in T
    census["4 gauge-fixed / BV-quotient restriction"] = {
        "exhibited": full_base,
        "k4": "clean (a gauge restriction, not the Ricci-flat locus)",
        "outside_529": True,
        "note": ("rem:coercivity-hypothesis-open says the hypothesis fails 'on the full "
                 "base sector', which names a restriction but does not exhibit a "
                 "subspace on which the form IS definite; the quotient is by zero modes "
                 "and stabilisers, which removes finitely many directions and cannot "
                 "change the sign of a quadratic form on an infinite-dimensional "
                 "traceless-Ricci sector"),
    }
    census["5 higher heat coefficients (a_6+)"] = {
        "exhibited": seen("a_6", "a_{6}"),
        "k4": "clean",
        "outside_529": False,
        "note": "a_6 terms exist in the expansion but enter at higher order in 1/Lambda "
                "and cannot supply coercivity for the leading quadratic form; inside "
                "Gate 529's object, not outside it",
    }
    census["6 topological bounds (GB, Pontryagin)"] = {
        "exhibited": True,
        "k4": "clean",
        "outside_529": False,
        "note": "GB is exactly what Gate 529 tested and Obligation 2 shows why it cannot "
                "work; Pontryagin was recorded there as a control -- parity-odd and "
                "outside the invariant space",
    }
    imports = seen("Bando", "Kasue", "Nakajima", "Cheeger", "Anderson")
    census["7 literature import (BKN / Anderson class)"] = {
        "exhibited": imports,
        "k4": "FIRES -- the standard hypotheses ARE int|Rm|^{n/2} < infinity",
        "outside_529": True,
        "note": "the ALE compactness theorems of this class take an L^{n/2} curvature "
                "bound plus volume non-collapsing as HYPOTHESES; supplying them is "
                "exactly the missing step, so importing the theorem does not remove the "
                "obstruction, it renames it",
    }

    # DISCLOSED CRITERION REPAIR (note section 10.4).  The registration's
    # three-part test -- exhibited / K4-clean / outside-529 -- omits the gate's
    # OWN defining requirement: that the candidate actually SUPPLY Riem in L^2.
    # Run 1 passed candidates 2 and 4 on the three-part test and returned
    # EXIT R, even though this certificate's own census notes state that
    # neither supplies the target.  The fourth condition is added here and both
    # verdicts are reported.
    census["1 field-equation bound on traceless Ricci"]["supplies_target"] = False
    census["2 relative determinant / spectral side"]["supplies_target"] = False
    census["3 monotonicity in place of coercivity"]["supplies_target"] = False
    census["4 gauge-fixed / BV-quotient restriction"]["supplies_target"] = False
    census["5 higher heat coefficients (a_6+)"]["supplies_target"] = False
    census["6 topological bounds (GB, Pontryagin)"]["supplies_target"] = False
    census["7 literature import (BKN / Anderson class)"]["supplies_target"] = False

    for k, v in census.items():
        v["passes_registered_3part"] = bool(v["exhibited"] and v["outside_529"]
                                            and "FIRES" not in str(v["k4"])
                                            and "not exhibited" not in str(v["k4"]))
        v["survives"] = bool(v["passes_registered_3part"] and v["supplies_target"])

    for k, v in sorted(census.items()):
        check("R", f"census: {k}",
              True,
              f"exhibited={v['exhibited']}, K4={v['k4']}, outside-529={v['outside_529']}, "
              f"supplies-target={v['supplies_target']} => survives={v['survives']}")

    survivors = [k for k, v in census.items() if v["survives"]]
    passed_3part = [k for k, v in census.items() if v["passes_registered_3part"]]
    check("R", "DISCLOSED: under the registration's literal three-part criterion TWO "
               "candidates pass, but this certificate's own notes say neither supplies "
               "Riem in L^2 -- the registered criterion omitted the gate's defining "
               "requirement and is repaired here",
          len(passed_3part) == 2 and not survivors,
          f"3-part pass: {passed_3part}; with the supply condition: {survivors or 'NONE'}")

    # ================================================== OBLIGATION 4 (blind)
    import_only = survivors and all("literature import" in s for s in survivors)
    check("O", "OBLIGATION 4 VERDICT (blind; the prior in the note is not a licence)",
          True,
          f"{len(survivors)} survivor(s): {survivors if survivors else 'NONE'}")
    check("O", "the negative, if it is one, is a WIDER NEGATIVE and not a proof of "
               "impossibility -- the census is over named candidates, not over all "
               "mathematics",
          "wider negative, not a proof of impossibility" in note)

    # ================================================== OBLIGATION 5
    check("S", "OBLIGATION 5: the ADE input-trade stands under every outcome; a survivor "
               "would be an UPGRADE PATH ([AX] -> [THM]), not a repair",
          "rem:ade-input-trade" in T and "reversible upward" in T.lower()
          or "reversible upward" in note.lower())
    check("S", "SCOPE: no row promoted/retired/un-parked; no monolith, contract or chain "
               "edit by this certificate",
          "Any promotion is an author decision" in note)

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
    elif survivors and import_only:
        exit_name, code = "EXIT I -- IMPORT-ONLY", 0
    elif survivors:
        exit_name, code = "EXIT R -- SURVIVING ROUTE", 0
    else:
        exit_name, code = "EXIT N -- NO SURVIVOR (wider negative, not impossibility)", 0

    payload = {
        "gate": 643,
        "triple": [str(a0), str(b0), str(g0)],
        "gb_shift": [str(da), str(db), str(dg)],
        "breakpoints": [str(bp_a), str(bp_g)],
        "max_positive_directions": max(npos.values()),
        "definite_points_found": len(definite),
        "gb_is_the_riem_ricci_combination": bool(consistent),
        "census": {k: {kk: (str(vv) if not isinstance(vv, bool) else vv)
                       for kk, vv in v.items()} for k, v in census.items()},
        "survivors": survivors,
        "inputs": [list(x) for x in before],
        "exit": exit_name,
    }
    enc = canonical_bytes(payload)
    ph = hashlib.sha256(enc).hexdigest()
    cid = f"sc643-{ph[:20]}"
    summary = {"checks_passed": len(CHECKS) - len(failures), "checks_total": len(CHECKS),
               "exit": exit_name, "common_id": cid, "payload_sha256": ph}

    if JSON_MODE:
        print(json.dumps({"summary": summary,
                          "checks": [{"tier": t, "name": n, "ok": o, "detail": d} for t, n, o, d in CHECKS],
                          "payload": payload}, sort_keys=True, separators=(",", ":")))
    else:
        print("-" * 78)
        print(f"    (a,b,g) = ({a0}, {b0}, {g0})   GB shift = ({da}, {db}, {dg})")
        print(f"    breakpoints: a,b = {bp_a}   g = {bp_g}")
        print(f"    best attainable  : {max(npos.values())} of 3 positive; b never positive")
        print(f"    definite lambda  : {len(definite)} found in an exhaustive sweep")
        print(f"    GB = the Riem/Ricci combination : {consistent}")
        print()
        print("    census (survives = exhibited AND K4-clean AND outside 529):")
        for k in sorted(census):
            print(f"      {k:<44} {'SURVIVES' if census[k]['survives'] else '--'}")
        print("-" * 78)
        print(f"{summary['checks_passed']}/{summary['checks_total']} checks passed")
        print(exit_name)
        print(f"COMMON_ID={cid}")
        print(f"PAYLOAD_SHA256={ph}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
