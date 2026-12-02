#!/usr/bin/env python3
"""Gate 667: the embedding catalogue.  Registered in
EMBEDDING_CATALOGUE_GATE_v94.md."""
import hashlib
import json
import os
from pathlib import Path

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
ROOT = Path(__file__).resolve().parents[1]
G = ROOT / "gates" / "600-699"
NOTE = G / "EMBEDDING_CATALOGUE_GATE_v94.md"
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


ROWS = [
    ("E8 survivor with cap E6; A2-perp-E6",
     "STANDARD EMBEDDING: E8 -> E6 with SU(3)-structure bundle"),
    ("crepant ADE bubbles (D1-ADE); K3 apparatus",
     "heterotic/M-theory on ADE-degenerate K3"),
    ("McKay E6 <-> T*; link S3/T*; deck Z3",
     "ADE McKay correspondence at K3 singularities"),
    ("Z3 Wilson line breaking, NO dynamics",
     "Hosotani/Witten Z3 Wilson-line breaking of E6-class models"),
    ("disc(E6) = 3 generations under GEN3-COV",
     "index/Euler generation counting; Z3-orbifold 3-generation constructions"),
]


def main():
    chain, ctr = flat(CHAIN), flat(CONTRACT)
    check("P", "inputs exist; registration frozen; catalogue-only scope declared",
          all(p.is_file() for p in (NOTE, CHAIN, CONTRACT))
          and "Everything above this line was frozen" in flat(NOTE)
          and "NEW DECLARED INPUT" in flat(NOTE))
    q = {
        "E8/E6": "unique survivor `E₈` with cap `E₆`" in chain,
        "A2perp": "A₂^⊥=E₆" in chain.replace("$", "") or "A_2^\\perp=E_6" in chain,
        "ADE input": "boundary bubbles are crepant ADE" in ctr,
        "McKay/deck": "E₆ ↔ T*" in chain and "T*/Q₈ ≅ Z₃" in chain,
        "Wilson no-dynamics": "topological and free of dynamical input" in chain,
        "generations": "disc(E₆)=3" in chain.replace(" ", "") or "disc(E₆) = 3" in chain,
    }
    bad = [k for k, v in q.items() if not v]
    check("O", "OUR SIDE verified by quotation: E8/E6 survivor, A2-perp-E6, crepant-ADE "
               "input, McKay E6<->T* and deck Z3, dynamics-free Z3 Wilson breaking, "
               "disc(E6)=3", not bad, f"unverified: {bad or 'none'}")
    check("S", "LITERATURE SIDE recorded as JUDGMENT (five rows: standard embedding; "
               "ADE-degenerate K3; McKay; Hosotani/Witten Z3 Wilson; index-counted "
               "generations) -- external sources are NOT machine-verifiable from the "
               "repo; this is a research pointer, not a committed-content result",
          len(ROWS) == 5)
    check("S", "the consequence and the price stated: the kinematic skeleton is "
               "heterotic-shaped at every discrete joint; the dynamics question "
               "acquires a LITERATURE answer available only through the front door -- "
               "a declared embedding postulate, a new input with its own ledger cost",
          "front door" in flat(NOTE))
    ok = not bad and all(o for _, _, o, _ in CHECKS)
    if ok:
        ex, code = "EXIT M -- STRUCTURAL MATCH CATALOGUED (judgment-tagged)", 0
    elif bad:
        ex, code = "EXIT X -- AN OUR-SIDE ITEM FAILS QUOTATION", 1
    else:
        ex, code = "EXIT H/P -- FAILURE", 2
    payload = {"gate": 667, "rows": ROWS, "our_side_verified": q, "exit": ex}
    ph = hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()
    print("-" * 78)
    print(f"{sum(1 for c in CHECKS if c[2])}/{len(CHECKS)} checks passed")
    print(ex)
    print(f"COMMON_ID=sc667-{ph[:20]}")
    print(f"PAYLOAD_SHA256={ph}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
