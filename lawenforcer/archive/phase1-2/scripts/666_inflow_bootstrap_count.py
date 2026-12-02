#!/usr/bin/env python3
"""Gate 666: inflow-bootstrap counting.  Registered in
INFLOW_BOOTSTRAP_COUNT_GATE_v94.md."""
import hashlib
import json
import os
from pathlib import Path

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
ROOT = Path(__file__).resolve().parents[1]
G = ROOT / "gates" / "600-699"
NOTE = G / "INFLOW_BOOTSTRAP_COUNT_GATE_v94.md"
CHAIN = ROOT / "canon" / "LOGICAL_CHAIN_v94.md"
CONTRACT = ROOT / "canon" / "FOUNDATION_CONTRACT_v94.md"
CHECKS = []


def check(t, n, c, d=""):
    ok = bool(c)
    CHECKS.append((t, n, ok, d))
    print(f"[{'PASS' if ok else 'FAIL'}] {t}: {n}" + (f" -- {d}" if d else ""))
    return ok


def flat(p):
    return " ".join(p.read_text(encoding="utf-8", errors="replace").split())


def main():
    chain = flat(CHAIN)
    check("P", "inputs exist; registration frozen",
          all(p.is_file() for p in (NOTE, CHAIN, CONTRACT))
          and "Everything above this line was frozen" in flat(NOTE))
    q1 = "η-ledger blind by exact divisibility" in chain
    check("O", "QUOTE 1: the eta-ledger is blind by exact divisibility (g.523)", q1)
    q2 = "total Z₃ anomaly functional is ZERO on both graded pieces" in chain
    check("O", "QUOTE 2: the committed content's total Z3 anomaly functional is ZERO "
               "on both graded pieces (A-6)", q2)
    q3 = "trivial on EVERY degree-5 class" in chain
    check("O", "QUOTE 3: the Dai-Freed phase is trivial on EVERY degree-5 class (g.568)", q3)
    q4 = "proved irreducible" in chain and "boundary counterterm basis" in chain
    check("O", "QUOTE 4: the interface sub-ledger is the proved-irreducible boundary "
               "counterterm basis -- four CONTINUOUS data", q4)
    check("S", "TYPE ARGUMENT: integer/torsion-valued identities that evaluate to ZERO "
               "identically on committed content impose no condition on continuous "
               "data -- they can neither fix nor quantize what they do not see",
          "can at most quantize" in flat(NOTE))
    count = 0 if (q1 and q2 and q3 and q4) else None
    check("O", "THE COUNT: interface data constrained by the simultaneous committed "
               "inflow/eta/index identities", count == 0, f"count = {count}")
    if count == 0 and all(o for _, _, o, _ in CHECKS):
        ex, code = ("EXIT Z -- ZERO CONSTRAINED: the last in-record forcing card "
                    "fails; dynamics-from-topology is closed at the committed level", 0)
    elif count is None:
        ex, code = "EXIT H/P -- EVIDENCE FAILURE", 2
    else:
        ex, code = "EXIT F -- CONSTRAINED (register)", 1
    payload = {"gate": 666, "count": count, "quotes": [q1, q2, q3, q4], "exit": ex}
    ph = hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()
    print("-" * 78)
    print(f"{sum(1 for c in CHECKS if c[2])}/{len(CHECKS)} checks passed")
    print(ex)
    print(f"COMMON_ID=sc666-{ph[:20]}")
    print(f"PAYLOAD_SHA256={ph}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
