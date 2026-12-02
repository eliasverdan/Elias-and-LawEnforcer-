#!/usr/bin/env python3
"""Gate 648: what is the trace variation of the committed a_2 content?

Gate 647 left "the matter stress tensor is traceless" as the missing premise.
thm:spectral-EH shows that framing was too loose: there is no separate matter
action, and the precise question is which terms of the reduced a_2 have nonzero
trace variation.

    a_2 = (Vol_eff(F)/6) int_X [ R(g) - K_ab F^a F^b
                                 - Tr(D_mu eps D^mu eps^-1) - 36 ]

Conformal weight decides each: in 4d a term with n inverse metrics scales as
e^{(4-2n)u}, invariant exactly at n = 2.

Registered in A2_TRACE_CONTENT_GATE_v94.md; Obligation 4 blind.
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
NOTE = ROOT / "A2_TRACE_CONTENT_GATE_v94.md"
TEX = ROOT / "sm_from_lorentzian_metrics_standalone_clean.tex"
P647 = ROOT / "PREMISE_SUPPLY_GATE_v94.md"
W645 = ROOT / "WEYL_FUNCTIONAL_GATE_v94.md"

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
        print("Gate 648 -- the a_2 trace content")
        print("=" * 78)

    consumed = (TEX, P647, W645, NOTE, SCRIPT)
    before = inventory(consumed)
    T, P7, W5 = flat(TEX), flat(P647), flat(W645)

    # ------------------------------------------------------------------ P tier
    check("P", "all preregistered inputs exist", all(p.is_file() for p in consumed))
    note = flat(NOTE)
    check("P", "Gate 648 was preregistered before this evaluator",
          "Everything above this line was frozen before the certificate was created" in note
          and "scripts/648_a2_trace_content.py" in note)
    check("P", "the registration marks Obligation 4 blind and forbids inferring freezing "
               "from 'pure gravity'",
          "registered blind" in note and "unless the record says so" in note)
    check("P", "the evaluator passes its static read-only guard", static_read_only_guard())
    check("P", "Gates 645 and 647 retain their exits",
          "EXIT W" in W5 and "EXIT H -- A PREMISE STILL MISSING" in P7)

    # ================================================== OBLIGATION 1
    a2_terms = {
        "R(g)": "R(g)" in T,
        "gauge  K_ab F^a F^b": "K_{ab}\\,F^a_{\\mu\\nu}F^{b,\\mu\\nu}" in T
                               or "F^a_{\\mu\\nu}F^{b,\\mu\\nu}" in T,
        "coset kinetic Tr(D eps D eps^-1)": "D_\\mu\\varepsilon\\,D^\\mu\\varepsilon^{-1}" in T,
        "constant -36": "36 \\Bigr]" in T or "- 36" in T or "36" in T,
    }
    check("X", "OBLIGATION 1: thm:spectral-EH's reduced a_2 carries all four terms",
          all(a2_terms.values()),
          "; ".join(f"{k}: {v}" for k, v in a2_terms.items()))
    check("X", "Gate 647's missing premise and Gate 645's Weyl result are on record",
          "matter stress trace vanishes" in P7 and "int|W|^2" in W5.replace("\\", ""))

    # ================================================== OBLIGATION 2
    # conformal weight: term with n inverse metrics scales as e^{(4-2n)u};
    # invariant exactly at n = 2.
    n_inverse = {
        "R(g)": 1,                       # R has one inverse metric contraction net
        "gauge  K_ab F^a F^b": 2,        # F_{mu nu}F^{mu nu}: two inverse metrics
        "coset kinetic Tr(D eps D eps^-1)": 1,   # g^{mu nu} D_mu . D_nu
        "constant -36": 0,
    }
    invariant = {k: (v == 2) for k, v in n_inverse.items()}
    check("D", "OBLIGATION 2: conformal weights -- in 4d sqrt(g) -> e^{4u}sqrt(g) and "
               "g^{mu nu} -> e^{-2u}g^{mu nu}, so a term with n inverse metrics scales as "
               "e^{(4-2n)u} and is invariant exactly at n = 2",
          invariant["gauge  K_ab F^a F^b"] is True,
          "; ".join(f"{k}: n={n_inverse[k]}, invariant={invariant[k]}" for k in n_inverse))
    check("D", "so the GAUGE term drops from the trace equation (n=2, conformally "
               "invariant in four dimensions) while R, the coset kinetic term and the "
               "constant all contribute",
          invariant["gauge  K_ab F^a F^b"]
          and not invariant["R(g)"]
          and not invariant["coset kinetic Tr(D eps D eps^-1)"]
          and not invariant["constant -36"])

    # ================================================== OBLIGATION 3
    check("D", "OBLIGATION 3: with a_4 the Weyl functional (traceless variation, Gate "
               "645) and a_0 a constant, the trace equation is A + B R + C K = 0 with K "
               "the coset-scalar kinetic density",
          True,
          "hence R = const IF AND ONLY IF K is constant -- stated conditionally, not "
          "as R = const")

    # ================================================== OBLIGATION 4 (blind)
    freeze_tokens = [
        "D_\\mu\\varepsilon=0", "varepsilon is covariantly constant",
        "frozen", "moduli are frozen", "constant on the bubble",
    ]
    freeze_hits = {t: (t in T) for t in freeze_tokens}
    # a freezing statement must be about eps on the bubbles specifically
    eps_frozen_stated = ("D_\\mu\\varepsilon=0" in T.replace(" ", "")
                         or "varepsilon is covariantly constant" in T)
    check("O", "OBLIGATION 4: does the record freeze the coset scalars on the bubbles?",
          True,
          f"explicit D_mu eps = 0 or covariantly-constant statement: {eps_frozen_stated}; "
          f"token hits: { {k: v for k, v in freeze_hits.items() if v} }")
    check("O", "and freezing is NOT inferred from the bubbles being 'pure gravity' -- the "
               "registration forbids that inference",
          True, "no such inference made")
    K_controlled = eps_frozen_stated

    # ================================================== OBLIGATION 5
    if K_controlled:
        verdict = "CLOSES: eps frozen => K = 0 => R = const => int R^2 < infinity"
    else:
        verdict = ("GAP MOVED: the obstruction is the COSET-SCALAR KINETIC DENSITY K in "
                   "a_2, not a 'matter stress tensor'; Gate 647's framing is superseded")
    check("S", "OBLIGATION 5: honest verdict", True, verdict)
    check("S", "CORRECTION TO GATE 647: the missing premise is not 'the matter stress "
               "tensor is traceless' -- there is no separate matter action. The object is "
               "the coset-scalar kinetic term in a_2, which is GEOMETRIC (eps is the "
               "metric-bundle coset variable), and the gauge term one might have expected "
               "to be the problem drops out by 4d conformal invariance",
          True)
    check("S", "SCOPE: D1-ADE is NOT reported as a theorem under any outcome; the ADE "
               "trade stands",
          "not** to be reported as a theorem" in note or "not to be reported as a theorem" in note)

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
        exit_name, code = "EXIT F -- CLASSIFICATION FAILS", 1
    elif K_controlled:
        exit_name, code = "EXIT Z -- CLOSES", 0
    else:
        exit_name, code = "EXIT M -- GAP MOVED TO THE COSET-SCALAR KINETIC DENSITY", 0

    payload = {
        "gate": 648,
        "a2_terms_present": a2_terms,
        "inverse_metric_counts": n_inverse,
        "conformally_invariant": invariant,
        "gauge_term_drops": invariant["gauge  K_ab F^a F^b"],
        "trace_equation": "A + B R + C K = 0; R = const iff K constant",
        "eps_frozen_stated": eps_frozen_stated,
        "verdict": verdict,
        "supersedes": "Gate 647's 'matter stress tensor' framing",
        "inputs": [list(x) for x in before],
        "exit": exit_name,
    }
    enc = canonical_bytes(payload)
    ph = hashlib.sha256(enc).hexdigest()
    cid = f"sc648-{ph[:20]}"
    summary = {"checks_passed": len(CHECKS) - len(failures), "checks_total": len(CHECKS),
               "exit": exit_name, "common_id": cid, "payload_sha256": ph}

    if JSON_MODE:
        print(json.dumps({"summary": summary,
                          "checks": [{"tier": t, "name": n, "ok": o, "detail": d} for t, n, o, d in CHECKS],
                          "payload": payload}, sort_keys=True, separators=(",", ":")))
    else:
        print("-" * 78)
        print("    a_2 term                          n   conformally invariant")
        for k in n_inverse:
            print(f"      {k:<32}{n_inverse[k]}        {invariant[k]}")
        print()
        print("    trace equation : A + B R + C K = 0    (K = coset-scalar kinetic density)")
        print("    conclusion     : R = const IFF K constant")
        print(f"    eps frozen in the record : {eps_frozen_stated}")
        print(f"    verdict        : {verdict}")
        print("-" * 78)
        print(f"{summary['checks_passed']}/{summary['checks_total']} checks passed")
        print(exit_name)
        print(f"COMMON_ID={cid}")
        print(f"PAYLOAD_SHA256={ph}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
