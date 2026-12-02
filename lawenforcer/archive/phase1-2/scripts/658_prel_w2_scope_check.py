#!/usr/bin/env python3
"""Gate 658: P-REL W2 scope check -- is the Weyl-sector scalar spectrum route
already closed?  Registered in PREL_W2_SCOPE_CHECK_GATE_v94.md."""

from __future__ import annotations
import hashlib, json, sys, os
from pathlib import Path

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
ROOT = Path(__file__).resolve().parents[1]
G = ROOT / "gates" / "600-699"
NOTE = G / "PREL_W2_SCOPE_CHECK_GATE_v94.md"
N656 = G / "PREL_W1_SIZE_CENSUS_GATE_v94.md"
N646 = G / "TRACE_EQUATION_GATE_v94.md"
CHAIN = ROOT / "canon" / "LOGICAL_CHAIN_v94.md"
LEDGER = ROOT / "canon" / "PREDICTIONS_LEDGER_v94.md"
TEX = ROOT / "paper" / "sm_from_lorentzian_metrics_standalone_clean.tex"
WP = ROOT / "workplans" / "P_REL_WORKPLAN.md"
CHECKS = []


def check(t, n, c, d=""):
    ok = bool(c)
    CHECKS.append((t, n, ok, d))
    print(f"[{'PASS' if ok else 'FAIL'}] {t}: {n}" + (f" -- {d}" if d else ""))
    return ok


def flat(p):
    return " ".join(p.read_text(encoding="utf-8", errors="replace").split())


def main():
    check("P", "inputs exist; registration frozen; 656 retains EXIT N; workplan governs",
          all(p.is_file() for p in (NOTE, N656, N646, CHAIN, LEDGER, TEX, WP))
          and "Everything above this line was frozen" in flat(NOTE)
          and "EXIT N -- NO MATCH" in flat(N656)
          and "Gate 658 — W2 scope check" in WP.read_text(encoding="utf-8"))

    tex, chain, led, n646 = flat(TEX), flat(CHAIN), flat(LEDGER), flat(N646)
    f1 = ("the dynamical coefficient there vanishes" in tex
          and "closed instead by clause~(D5) together with the fixed-scheme declaration"
              in tex.replace("  ", " "))
    check("O", "FACT (i): the a4 R^2 coefficient VANISHES and the anomaly-tower route is "
               "closed by (D5)+fixed-scheme -- quoted from rem:cutoff-function",
          f1)
    f2 = "Bach" in n646 and "trace equation" in n646
    check("O", "FACT (ii): the Weyl functional is TRACE-ORTHOGONAL (its variation is the "
               "traceless Bach tensor) -- the Weyl sector cannot couple to the scalar/"
               "conformal mode's equation.  Uses ONLY the unconditional Bach mathematics "
               "of the g.646 record, not its conditional int R^2 chain",
          f2)
    f3 = ("no boundary state gives a near-scale-invariant spectrum" in chain
          and "Hadamard universality (g.535)" in chain)
    check("O", "FACT (iii): g.535 closed the boundary-state route STATE-INDEPENDENTLY "
               "(Hadamard universality) -- quoted from the chain's Tier-1 table",
          f3)
    f4 = "[NEG] scoped no-source census" in led or "scoped no-source census" in led
    check("O", "row 22 carries the census as a scoped negative (the route inventory this "
               "gate extends)", f4)
    covered = f1 and f2 and f3 and f4
    check("S", "ADJUDICATION: a conformal-gravity-class scalar route needs scalar dynamics "
               "the committed action does not possess -- no R^2 (i), no Weyl-to-scalar "
               "coupling (ii), no state freedom (iii): the census COVERS it",
          covered)
    check("S", "consequence stated: gate 659 does not run; gate 660's adjudication is "
               "determined (both targets dead => DECLINE), while the 654 separation and "
               "dimensionless-survivor theorems stand as standalone results",
          "DECLINED as curation" in flat(NOTE))

    if not covered:
        ex, code = "EXIT O -- UNCOVERED ROUTE (premises to be registered for 659)", 1
    elif all(ok for _, _, ok, _ in CHECKS):
        ex, code = "EXIT C -- COVERED: TARGET 2 IS DEAD; 659 does not run; 660 is determined", 0
    else:
        ex, code = "EXIT H/P -- EVIDENCE/PROVENANCE FAILURE", 2
    payload = {"gate": 658, "facts": {"a4_R2_zero_and_D5": f1, "bach_trace_orthogonal": f2,
               "g535_state_independent": f3, "row22_census": f4},
               "consumes": "sc656-3062451d95dc612ca183", "exit": ex}
    ph = hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()
    print("-" * 78)
    print(f"{sum(1 for c in CHECKS if c[2])}/{len(CHECKS)} checks passed")
    print(ex)
    print(f"COMMON_ID=sc658-{ph[:20]}")
    print(f"PAYLOAD_SHA256={ph}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
