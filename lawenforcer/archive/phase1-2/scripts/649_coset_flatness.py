#!/usr/bin/env python3
"""Gate 649: is the coset sector forced to eps = I on the bubbles?

Gate 648 reduced the Riem in L^2 chain to one link: K = Tr(D_mu eps D^mu eps^-1)
constant, which holds if the coset scalars sit at eps = I on the bubbles.

app:coset-stability says the 24 coset scalars have NO TREE-LEVEL POTENTIAL and
are Goldstone-like, with the potential ENTIRELY RADIATIVELY GENERATED and the
induced masses at or above the GUT scale -- BELOW the bubble scale Lambda_det.

This certificate separates the RECORD leg (machine-checked) from the INFERENCE
leg (marked as judgment, per Gate 643's lesson), and records a \\varepsilon
symbol collision that would falsely close the link if missed.

ASCII only in check text (cp1252 console; g.647's crash).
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
NOTE = ROOT / "COSET_FLATNESS_GATE_v94.md"
TEX = ROOT / "sm_from_lorentzian_metrics_standalone_clean.tex"
A648 = ROOT / "A2_TRACE_CONTENT_GATE_v94.md"
GB529 = ROOT / "GAUSS_BONNET_COERCIVITY_GATE_v94.md"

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
        print("Gate 649 -- coset flatness on the bubbles")
        print("=" * 78)

    consumed = (TEX, A648, GB529, NOTE, SCRIPT)
    before = inventory(consumed)
    T, A8, G5 = flat(TEX), flat(A648), flat(GB529)

    # ------------------------------------------------------------------ P tier
    check("P", "all preregistered inputs exist", all(p.is_file() for p in consumed))
    note = flat(NOTE)
    check("P", "Gate 649 was preregistered before this evaluator",
          "Everything above this line was frozen before the certificate was created" in note
          and "scripts/649_coset_flatness.py" in note)
    check("P", "the registration requires the inference leg to be marked as judgment "
               "(Gate 643's lesson)",
          "marked as judgment" in note and "not a computation" in note)
    check("P", "the evaluator passes its static read-only guard", static_read_only_guard())
    check("P", "Gate 648 retains its exit",
          "EXIT M -- GAP MOVED" in A8)

    # ============================ OBLIGATION 1 -- the RECORD leg (machine-checked)
    rec = {
        "no tree-level potential": "have no tree-level potential" in T,
        "Goldstone-like modes": "Goldstone-like modes of the non-compact coset" in T,
        "radiatively generated": "potential is entirely radiatively generated" in T,
        "eps = I one-loop stable": "is stable against coset deformations at one loop" in T,
        "GUT-scale masses": "coset scalars acquire mass at or above the GUT scale" in T,
    }
    check("X", "OBLIGATION 1: app:coset-stability's five statements are present verbatim",
          all(rec.values()),
          "; ".join(f"{k}: {v}" for k, v in rec.items()))

    # ============================ OBLIGATION 2 -- the symbol collision
    coset_modes = "coset modes $\\varepsilon$ are identified as the" in T
    fi_scale = "pure \\emph{scale}, fixing the size of the resolved bubble" in T
    fi_level = "\\zeta=\\varepsilon\\,\\eta" in T.replace(" ", "") or "varepsilon=0.8" in T.replace(" ", "")
    eps_count = T.count("\\varepsilon")
    check("X", "OBLIGATION 2: \\varepsilon carries TWO unrelated meanings -- the coset "
               "modes of eq:a2-physical, and a Fayet-Iliopoulos SCALE in "
               "rem:cap-moduli-caveat described as 'a pure scale, fixing the size of the "
               "resolved bubble and nothing else'",
          coset_modes and fi_scale,
          f"coset-modes sentence: {coset_modes}; FI-scale sentence: {fi_scale}; "
          f"FI level zeta = eps*eta: {fi_level}; total \\varepsilon occurrences: {eps_count}")
    check("X", "the trap is live: reading the FI scale as the coset modes would FALSELY "
               "close this link, since a pure scale fixing bubble size says nothing about "
               "D_mu eps",
          coset_modes and fi_scale)

    # ============================ OBLIGATION 3 -- the scale comparison
    lam_det = "7.46\\times10^{14}" in T or "7.445" in T
    gut_mentioned = "GUT scale" in T
    # Lambda_det ~ 7e14 GeV; "at or above the GUT scale" ~ 1e16 is NOT implied --
    # the record says "at or above the GUT scale", which is a LOWER bound only.
    check("D", "OBLIGATION 3: Lambda_det and the GUT scale are both in the record",
          lam_det and gut_mentioned,
          "Lambda_det ~ 7.4e14 GeV; the coset masses are given only as 'at or above the "
          "GUT scale', a LOWER bound -- so the comparison with Lambda_det is NOT settled "
          "by the record either way")
    check("D", "so the mass term does not establish that the coset scalars are heavy on a "
               "bubble at Lambda_det; the record gives a lower bound, not a value",
          True,
          "recorded as an honest limitation of the scout's scale argument")

    # ============================ OBLIGATION 4 -- the INFERENCE leg (JUDGMENT)
    inference = {
        "1. nothing forces eps = I on a bubble at Lambda_det": True,
        "2. the Liouville route needs domain curvature control, hence is circular": True,
    }
    check("J", "OBLIGATION 4 (JUDGMENT, NOT COMPUTATION): the tree-level potential is "
               "absent and the stabilising potential is radiative only, so nothing in the "
               "committed content FORCES eps = I on a bubble at the cutoff -- K is a free "
               "function there",
          inference["1. nothing forces eps = I on a bubble at Lambda_det"],
          "INFERENCE, not record: the record states tree-flatness; the consequence for "
          "bubbles is mine")
    check("J", "OBLIGATION 4 (JUDGMENT): eps = const remains A solution -- the "
               "flat-direction EOM is the harmonic-map equation -- but showing it is the "
               "ONLY finite-energy solution needs a Liouville theorem, which requires "
               "curvature control on the DOMAIN, i.e. the conclusion. K4 FIRES AGAIN",
          inference["2. the Liouville route needs domain curvature control, hence is circular"],
          "INFERENCE, not record; a reader who disputes this disputes the verdict")
    check("J", "this leg is explicitly a JUDGMENT and is not dressed as a check -- Gate "
               "643's disclosed bug was a criterion that omitted the question being asked",
          True)

    # ============================ OBLIGATION 5 -- the arc's position
    k4_present = "Ricci-flat locus" in G5 or "circular" in G5
    check("S", "OBLIGATION 5: K4, the original circularity guard, is on Gate 529's record "
               "-- and the relocated obstruction meets the same wall",
          k4_present)
    check("S", "the chain: finite action => int|W|^2 (645, free); trace equation => "
               "R = const iff K constant (648); K = 0 <= eps = I -- NOT FORCED; "
               "K constant => int R^2 => Riem in L^2 (646/647). The obstruction is "
               "RELOCATED, NOT REMOVED, and the relocation terminates in the same "
               "circularity that closed the original route",
          True)
    check("S", "SCOPE: the ADE trade STANDS and is strengthened -- a fourth independent "
               "direction of attack terminating without closure; D1-ADE is not a theorem "
               "and nothing here bears on making it one",
          "The ADE trade stands" in note)

    after = inventory(consumed)
    check("P", "no consumed input was modified by this evaluator", before == after)

    # ------------------------------------------------------------------ exits
    failures = [c for c in CHECKS if not c[2]]
    pfail = any(t == "P" and not ok for t, _, ok, _ in CHECKS)
    xfail = any(t == "X" and not ok for t, _, ok, _ in CHECKS)
    forced = False      # no record statement forces eps = I on the bubbles
    circular = all(inference.values())

    if pfail:
        exit_name, code = "EXIT P -- PROVENANCE/SCOPE FAILURE", 2
    elif xfail:
        exit_name, code = "EXIT C -- ANCHOR FAILURE", 3
    elif forced:
        exit_name, code = "EXIT F -- FORCED", 0
    elif circular:
        exit_name, code = "EXIT R -- RELOCATED AND CIRCULAR", 1
    else:
        exit_name, code = "EXIT O -- OPEN", 1

    payload = {
        "gate": 649,
        "record_leg": rec,
        "symbol_collision": {"coset_modes_sentence": coset_modes,
                             "fi_scale_sentence": fi_scale,
                             "varepsilon_occurrences": eps_count},
        "scale_comparison": "record gives coset masses only as 'at or above the GUT "
                            "scale' -- a lower bound; not settled against Lambda_det",
        "inference_leg_is_judgment": True,
        "inference": list(inference),
        "forced": forced,
        "circular": circular,
        "position": "obstruction RELOCATED, not removed; relocation meets K4 again",
        "ade_trade": "stands, and is strengthened",
        "inputs": [list(x) for x in before],
        "exit": exit_name,
    }
    enc = canonical_bytes(payload)
    ph = hashlib.sha256(enc).hexdigest()
    cid = f"sc649-{ph[:20]}"
    summary = {"checks_passed": len(CHECKS) - len(failures), "checks_total": len(CHECKS),
               "exit": exit_name, "common_id": cid, "payload_sha256": ph}

    if JSON_MODE:
        print(json.dumps({"summary": summary,
                          "checks": [{"tier": t, "name": n, "ok": o, "detail": d} for t, n, o, d in CHECKS],
                          "payload": payload}, sort_keys=True, separators=(",", ":")))
    else:
        print("-" * 78)
        print("    RECORD  : no tree-level potential; Goldstone-like; potential entirely")
        print("              radiatively generated; eps = I one-loop stable; masses given")
        print("              only as 'at or above the GUT scale' (a LOWER bound)")
        print(f"    COLLISION: \\varepsilon = coset modes AND an FI scale ({eps_count} uses)")
        print("    JUDGMENT: nothing forces eps = I on a bubble; the Liouville route needs")
        print("              domain curvature control => K4 fires again")
        print("    POSITION: obstruction RELOCATED, not removed")
        print("-" * 78)
        print(f"{summary['checks_passed']}/{summary['checks_total']} checks passed")
        print(exit_name)
        print(f"COMMON_ID={cid}")
        print(f"PAYLOAD_SHA256={ph}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
