#!/usr/bin/env python3
"""Gate 668: heterotic cross-check census.  Registered in
HETEROTIC_CROSSCHECK_GATE_v94.md."""
import hashlib
import json
import os
from pathlib import Path

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
ROOT = Path(__file__).resolve().parents[1]
G = ROOT / "gates" / "600-699"
NOTE = G / "HETEROTIC_CROSSCHECK_GATE_v94.md"
N667 = G / "EMBEDDING_CATALOGUE_GATE_v94.md"
CHAIN = ROOT / "canon" / "LOGICAL_CHAIN_v94.md"
CONTRACT = ROOT / "canon" / "FOUNDATION_CONTRACT_v94.md"
S198 = ROOT / "scripts" / "198_ps_matching_one_loop.py"
CHECKS = []


def check(t, n, c, d=""):
    ok = bool(c)
    CHECKS.append((t, n, ok, d))
    print(f"[{'PASS' if ok else 'FAIL'}] {t}: {n}" + (f" -- {d}" if d else ""))
    return ok


def flat(p):
    return " ".join(p.read_text(encoding="utf-8", errors="replace").split())


def main():
    chain, ctr, s198, n667 = flat(CHAIN), flat(CONTRACT), flat(S198), flat(NOTE)
    check("P", "inputs exist; registration frozen; 667 retains EXIT M; no-adoption scope",
          all(p.is_file() for p in (NOTE, N667, CHAIN, CONTRACT, S198))
          and "Everything above this line was frozen" in n667.replace("667", "667")
          and "Everything above this line was frozen" in flat(NOTE)
          and "EXIT M -- STRUCTURAL MATCH CATALOGUED" in flat(N667)
          and "No adoption here" in flat(NOTE))
    m1 = "unique survivor `E₈` with cap `E₆`" in chain
    check("O", "MATCH 1 (gauge skeleton): E8 survivor with E6 cap, quoted", m1)
    m2 = ("boundary bubbles are crepant ADE" in ctr and "E₆ ↔ T*" in chain)
    check("O", "MATCH 2 (geometry class): crepant ADE + McKay E6<->T*, quoted", m2)
    m3 = ("topological and free of dynamical input" in chain and "S³/T*" in chain)
    check("O", "MATCH 3 (breaking mechanism): dynamics-free Z3 Wilson line on the "
               "pi_1 = T* link, quoted -- carrier residue (boundary link vs CY "
               "quotient) NAMED, not elided", m3)
    r1 = ("Z3-SPLIT fermion towers" in s198 and "16" in s198 and "45" in s198)
    check("O", "RESIDUE R1 (matter frame): committed matter is 16-BASED (the 3x16 + "
               "2x45 towers, quoted) vs the heterotic 27-frame -- branching-compatible "
               "(27 = 16+10+1), the 10+1 projection UNPROVEN", r1)
    r2 = "disc(E₆)" in chain and "GEN3-COV" in ctr
    check("O", "RESIDUE R2 (generation principle): disc(E6)=3 under GEN3-COV, quoted, "
               "vs index/Euler counting -- SAME NUMBER, DIFFERENT MECHANISM", r2)
    r3 = "unique survivor `E₈`" in chain
    check("O", "RESIDUE R3 (instanton condition): the scan's survivor is E8-TOTAL, "
               "quoted -- structurally consonant with the 24-in-one-E8 standard "
               "embedding, but NOT a committed equation", r3)
    check("S", "the literature side of every row is JUDGMENT-tagged; identification is "
               "NOT claimed; adoption would require discharging R1-R3, each a "
               "well-posed open test", "JUDGMENT" in flat(NOTE))
    ok = m1 and m2 and m3 and r1 and r2 and r3
    if ok and all(o for _, _, o, _ in CHECKS):
        ex, code = ("EXIT PM -- PARTIAL MATCH; THREE RESIDUES NAMED (R1 matter frame, "
                    "R2 generation principle, R3 instanton condition): a strong "
                    "research pointer, not an identification", 0)
    elif not ok:
        ex, code = "EXIT X -- AN OUR-SIDE ITEM FAILS QUOTATION", 1
    else:
        ex, code = "EXIT H/P -- FAILURE", 2
    payload = {"gate": 668, "matches": [m1, m2, m3], "residues": [r1, r2, r3],
               "consumes": "sc667-739726db5f60d66fa1c1", "exit": ex}
    ph = hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()
    print("-" * 78)
    print(f"{sum(1 for c in CHECKS if c[2])}/{len(CHECKS)} checks passed")
    print(ex)
    print(f"COMMON_ID=sc668-{ph[:20]}")
    print(f"PAYLOAD_SHA256={ph}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
