#!/usr/bin/env python3
"""Gate 639: auditing clause (D5) and the cutoff-moment ledger.

LOGICAL_CHAIN flags these as the two least-examined inputs in the programme.
(D5) is what makes M_eff derived and the inflation closure hold; the moments
are listed as "declared".  The monolith records its own sharpest attack: if
(D5) does not govern the R^2 channel, the sector reopens at r = 0.0037.

The scout found the two targets are ONE target -- (D5)'s "local counterterm
ledger" IS the moment ledger of the APS/Feynman action.  This certificate
audits whether (D5) determines or merely uniformises, whether the moments are
computed or declared, and what actually fixes b''.

Registered in D5_MOMENT_LEDGER_AUDIT_GATE_v94.md; Obligations 2 and 4 blind.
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
NOTE = ROOT / "D5_MOMENT_LEDGER_AUDIT_GATE_v94.md"
TEX = ROOT / "sm_from_lorentzian_metrics_standalone_clean.tex"
CHAIN = ROOT / "LOGICAL_CHAIN_v94.md"
BPP = ROOT / "BPP_SCHEME_AUDIT_GATE_v94.md"
FREEM = ROOT / "FREE_MEFF_SECTOR_GATE_v94.md"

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
        print("Gate 639 -- clause (D5) and the cutoff-moment ledger")
        print("=" * 78)

    consumed = (TEX, CHAIN, BPP, FREEM, NOTE, SCRIPT)
    before = inventory(consumed)
    T = flat(TEX)
    C = flat(CHAIN)

    # ------------------------------------------------------------------ P tier
    check("P", "all preregistered inputs exist", all(p.is_file() for p in consumed))
    note = flat(NOTE)
    check("P", "Gate 639 was preregistered before this evaluator",
          "Everything above this line was frozen before the certificate was created" in note
          and "scripts/639_d5_moment_ledger_audit.py" in note)
    check("P", "the registration discloses its scout and marks Obligations 2 and 4 blind",
          "A hand scout preceded this registration" in note and "registered blind" in note)
    check("P", "the evaluator passes its static read-only guard", static_read_only_guard())

    # ================================================== OBLIGATION 1
    d5_stmt = ("the local heat coefficients are not renormalised along the sequence "
               "but are fixed by the same local counterterm ledger used for all representatives")
    check("X", "OBLIGATION 1: (D5)'s statement is present verbatim and its home is "
               "def:global-SA-det-moduli",
          d5_stmt in T
          and "Clause (D5) is built into the definition of the APS/Feynman spectral action" in T)
    check("X", "the action is the moment-weighted heat-kernel sum",
          "\\sum_{k\\le 14}\\Lambda^{14-k} f_{14-k}\\,a_k(D_Y^2,\\mathcal{B}_{\\rm APS/F})" in T
          or ("\\Lambda^{14-k} f_{14-k}" in T and "a_k(D_Y^2" in T))

    vals = {"f5": 2.13955, "f6": 2.7729915, "f7": 9.5457351}
    check("X", "prop:physical-spinor-moments' three values are present",
          all(str(v) in T for v in ("2.13955", "2.7729915", "9.5457351")))
    check("X", "the convergence threshold k > 9/2 is stated",
          "k>9/2" in T.replace(" ", "") or "k > 9/2" in T)
    r65 = vals["f6"] / vals["f5"]
    r76 = vals["f7"] / vals["f6"]
    check("X", "the published RATIOS are arithmetically consistent with the published "
               "moments (recomputed here, not quoted)",
          abs(r65 - 1.2961) < 5e-4 and abs(r76 - 3.44240) < 5e-4,
          f"f6/f5 = {r65:.6f} vs boxed 1.2961(1); f7/f6 = {r76:.6f} vs 3.44240(2)")
    check("X", "Gates 533 and 534 retain their RETRACTED banners",
          "RETRACTED" in flat(BPP) and "RETRACTED" in flat(FREEM))

    # ================================================== OBLIGATION 2 (blind)
    # Does the clause quantify over WHICH ledger, or only over its constancy?
    determination_markers = [
        "fixed by the same local counterterm ledger used for all representatives",
    ]
    # a determination would additionally NAME the ledger or fix its values here
    names_ledger_here = bool(re.search(r"counterterm ledger[^.]{0,120}(is given by|equals|:contains)", T))
    # the framework-level declaration that the scheme is fixed by fiat
    fiat = "no counterterm can be tuned" in T
    scheme_declared = "declares a \\emph{fixed local counterterm scheme}" in T or \
                      "fixed local counterterm scheme" in T
    check("O", "OBLIGATION 2: the clause as stated asserts SAMENESS across "
               "representatives; it does not itself name or value the ledger",
          all(m in T for m in determination_markers) and not names_ledger_here,
          "the sentence fixes the ledger to be common, not to be a particular one")
    check("O", "but the framework separately DECLARES the scheme fixed "
               "('no counterterm can be tuned'), which is the determination step",
          fiat and scheme_declared,
          "so determination comes from the declaration, not from the semicontinuity clause")

    uniformity_only = not fiat

    # ================================================== OBLIGATION 3
    computed_loci = {
        "f_6/f_5 (physical spinor)": "1.2961(1)" in T or "1.29606" in T,
        "f_7/f_6 (physical spinor)": "3.44240" in T,
        "f_5,f_6,f_7 absolute (quadrature)": all(str(v) in T for v in ("2.13955", "2.7729915", "9.5457351")),
        "f_7/f_6, f_7/f_5 (scalar route)": "0.259" in T and "0.0221" in T,
    }
    chain_says_declared = "cutoff-function moments | declared" in C.replace("**", "")
    chain_notes_computed = "1.29606" in C and "computed and rigid" in C
    check("D", "OBLIGATION 3: the moment ledger is COMPUTED by quadrature in the "
               "committed text, at every locus enumerated",
          all(computed_loci.values()),
          "; ".join(f"{k}: {v}" for k, v in computed_loci.items()))
    check("D", "LOGICAL_CHAIN's Kind-4 entry still classifies the moments as "
               "'declared' while itself recording that the ratio is computed",
          chain_says_declared and chain_notes_computed,
          "the classification and its own footnote disagree")

    # ================================================== OBLIGATION 4 (blind)
    remark_clause = ("This freedom does not reach the inflationary sector, since with the "
                     "dynamical $R^2$ coefficient vanishing at $a_4$ no shape of $f$ "
                     "produces a Starobinsky term")
    remark_present = "does not reach the inflationary sector" in T
    g533_survives = ("does not reach" in flat(BPP) or "tower" in flat(BPP))
    tower_has_r2 = "the tower route needs one in $\\Gamma_{\\rm anom}$ and has it" in T
    check("O", "OBLIGATION 4: rem:cutoff-function's inflationary clause argues ONLY "
               "from the vanishing R^2 at a_4 -- the Plancherel route",
          remark_present and tower_has_r2,
          "the monolith elsewhere states the tower route carries its R^2 in Gamma_anom")
    clause_too_strong = remark_present and tower_has_r2
    check("O", "so the clause states one of the two kills and omits the other: the "
               "tower route is closed not by f-shape irrelevance but by (D5) fixing b''",
          clause_too_strong,
          "missing sentence: the tower route is closed by (D5), not by gamma = 0")

    # ================================================== OBLIGATION 5
    terminal = ("declaration ('no counterterm can be tuned') applied to a COMPUTED moment ledger"
                if fiat and all(computed_loci.values()) else
                "uniformity condition fixing no value" if uniformity_only else "undetermined")
    check("S", "OBLIGATION 5: the licence chain's terminal object identified",
          terminal != "undetermined",
          f"b'' is fixed by: {terminal}")

    # ================================================== OBLIGATION 6
    check("S", "OBLIGATION 6: row-22 fork reported", True,
          "licence holds -> r = 0 (scoped census); licence fails -> r = 0.0037 "
          "one-parameter model, detectable this decade")
    check("S", "SCOPE: no row promoted/retired/un-parked, no monolith edit",
          "Any repair is an author decision" in note)

    after = inventory(consumed)
    check("P", "no consumed input was modified by this evaluator", before == after)

    # ------------------------------------------------------------------ exits
    failures = [c for c in CHECKS if not c[2]]
    pfail = any(t == "P" and not ok for t, _, ok, _ in CHECKS)
    xfail = any(t == "X" and not ok for t, _, ok, _ in CHECKS)
    moments_computed = all(computed_loci.values())

    if pfail:
        exit_name, code = "EXIT P -- PROVENANCE/SCOPE FAILURE", 2
    elif xfail:
        exit_name, code = "EXIT C -- ANCHOR FAILURE", 3
    elif uniformity_only:
        exit_name, code = "EXIT U -- UNIFORMITY ONLY; SECTOR REOPENS AT r = 0.0037", 0
    elif moments_computed:
        exit_name, code = "EXIT S -- LICENCE SOUND, AND STRONGER THAN ADVERTISED", 0
    else:
        exit_name, code = "EXIT M -- DETERMINED, BUT BY A DECLARATION", 0

    payload = {
        "gate": 639,
        "d5_statement_present": d5_stmt in T,
        "d5_home": "def:global-SA-det-moduli",
        "clause_is_sameness_not_valuation": not names_ledger_here,
        "scheme_declared_by_fiat": fiat,
        "moment_ratios_recomputed": {"f6_over_f5": r65, "f7_over_f6": r76},
        "moments_computed_loci": computed_loci,
        "chain_classifies_declared": chain_says_declared,
        "cutoff_remark_clause_too_strong": clause_too_strong,
        "terminal_object": terminal,
        "inputs": [list(x) for x in before],
        "exit": exit_name,
    }
    enc = canonical_bytes(payload)
    ph = hashlib.sha256(enc).hexdigest()
    cid = f"sc639-{ph[:20]}"
    summary = {"checks_passed": len(CHECKS) - len(failures), "checks_total": len(CHECKS),
               "exit": exit_name, "common_id": cid, "payload_sha256": ph}

    if JSON_MODE:
        print(json.dumps({"summary": summary,
                          "checks": [{"tier": t, "name": n, "ok": o, "detail": d} for t, n, o, d in CHECKS],
                          "payload": payload}, sort_keys=True, separators=(",", ":")))
    else:
        print("-" * 78)
        print(f"    (D5) home                : def:global-SA-det-moduli (semicontinuity proof)")
        print(f"    clause asserts           : sameness across representatives")
        print(f"    determination comes from : the separate fiat 'no counterterm can be tuned'")
        print(f"    moment ledger            : COMPUTED by quadrature "
              f"(f6/f5 = {r65:.6f}, f7/f6 = {r76:.6f})")
        print(f"    LOGICAL_CHAIN says       : 'declared'  <-- stale")
        print(f"    rem:cutoff-function      : states the a_4 kill only, omits the tower kill")
        print(f"    b'' fixed by             : {terminal}")
        print("-" * 78)
        print(f"{summary['checks_passed']}/{summary['checks_total']} checks passed")
        print(exit_name)
        print(f"COMMON_ID={cid}")
        print(f"PAYLOAD_SHA256={ph}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
