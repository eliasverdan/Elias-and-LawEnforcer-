#!/usr/bin/env python3
"""Gate 660: P-REL adjudication -- apply the workplan's frozen rule.
Registered in PREL_ADJUDICATION_GATE_v94.md."""

from __future__ import annotations
import hashlib, json, sys, os
from pathlib import Path

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
ROOT = Path(__file__).resolve().parents[1]
G = ROOT / "gates" / "600-699"
NOTE = G / "PREL_ADJUDICATION_GATE_v94.md"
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
    n654 = flat(G / "RELATIVE_INVARIANTS_SCOPING_GATE_v94.md")
    n655 = flat(G / "PREL_W0_FROZEN_INVENTORY_GATE_v94.md")
    n656 = flat(G / "PREL_W1_SIZE_CENSUS_GATE_v94.md")
    n658 = flat(G / "PREL_W2_SCOPE_CHECK_GATE_v94.md")
    check("P", "registration frozen; the workplan's adjudication clause governs",
          "Everything above this line was frozen" in flat(NOTE)
          and "decline adoption" in flat(WP))
    c654 = "EXIT A -- LAW-CANDIDATE" in n654
    c655 = "EXIT Z -- INVENTORY FROZEN" in n655
    c656 = "EXIT N -- NO MATCH" in n656
    c658 = "EXIT C -- COVERED" in n658
    check("O", "O1: the chain verifies -- 654 A, 655 Z, 656 N (Target 1 dead), "
               "658 C (Target 2 dead)", c654 and c655 and c656 and c658)
    no_cond = (not list(G.glob("*657*")) and not list(G.glob("*659*"))
               and not list((ROOT / "scripts").glob("657_*"))
               and not list((ROOT / "scripts").glob("659_*")))
    check("O", "O1: gates 657 and 659 were never created -- their conditions never fired",
          no_cond)
    # audited-record spelling ("EXIT X --", ASCII) -- the registration lists
    # possible exits with an em-dash, which must not count as fired
    forcing = ("EXIT F --" in n656) or ("EXIT O --" in n658)
    verdict_decline = c654 and c655 and c656 and c658 and no_cond and not forcing
    check("O", "O2: the frozen rule applied -- no forcing exit exists on either target",
          verdict_decline)
    check("S", "O3: what STANDS -- Gate 654's zero-exception separation and the "
               "dimensionless-survivor theorem, as standalone results about the audit "
               "record; what CLOSES -- the P-REL workplan; monolith propagation of the "
               "arc is a separate author batch",
          "standalone results" in flat(NOTE))
    check("S", "the author decision is constituted by the instruction to run this gate, "
               "per the registration", "constitutes the author decision" in flat(NOTE))

    if verdict_decline and all(ok for _, _, ok, _ in CHECKS):
        ex, code = ("EXIT D -- P-REL ADOPTION DECLINED AS CURATION; "
                    "THE WORKPLAN IS CLOSED", 0)
    elif forcing:
        ex, code = "EXIT A -- ADOPTED", 0
    else:
        ex, code = "EXIT H/P -- CHAIN/PROVENANCE FAILURE", 2
    payload = {"gate": 660, "chain": {"654": c654, "655": c655, "656": c656, "658": c658},
               "conditional_gates_never_fired": no_cond, "verdict": ex,
               "stands": ["zero-exception separation (654)",
                          "dimensionless-survivor theorem (654)"],
               "closes": "P_REL_WORKPLAN", "exit": ex}
    ph = hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()
    print("-" * 78)
    print(f"{sum(1 for c in CHECKS if c[2])}/{len(CHECKS)} checks passed")
    print(ex)
    print(f"COMMON_ID=sc660-{ph[:20]}")
    print(f"PAYLOAD_SHA256={ph}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
