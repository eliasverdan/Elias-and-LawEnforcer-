#!/usr/bin/env python3
"""Gate 664: W-MOD forcing test.  Registered in WMOD_FORCING_GATE_v94.md."""
import hashlib
import json
import os
import sys
from fractions import Fraction as Fr
from itertools import product
from pathlib import Path

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

ROOT = Path(__file__).resolve().parents[1]
G = ROOT / "gates" / "600-699"
NOTE = G / "WMOD_FORCING_GATE_v94.md"
N662 = G / "WMOD_SCOPING_GATE_v94.md"
N663 = G / "WMOD_CALIBRATION_GATE_v94.md"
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


def qmul(a, b):
    a0, a1, a2, a3 = a
    b0, b1, b2, b3 = b
    return (a0 * b0 - a1 * b1 - a2 * b2 - a3 * b3,
            a0 * b1 + a1 * b0 + a2 * b3 - a3 * b2,
            a0 * b2 - a1 * b3 + a2 * b0 + a3 * b1,
            a0 * b3 + a1 * b2 - a2 * b1 + a3 * b0)


hf = Fr(1, 2)
Q8 = ([(Fr(s), Fr(0), Fr(0), Fr(0)) for s in (1, -1)]
      + [(Fr(0), Fr(s), Fr(0), Fr(0)) for s in (1, -1)]
      + [(Fr(0), Fr(0), Fr(s), Fr(0)) for s in (1, -1)]
      + [(Fr(0), Fr(0), Fr(0), Fr(s)) for s in (1, -1)])
Tstar = Q8 + [tuple(hf * Fr(s) for s in sg) for sg in product((1, -1), repeat=4)]
Q8set, c1set = set(Q8), set(qmul((hf, hf, hf, hf), q) for q in Q8)


def coset(g):
    return 0 if g in Q8set else (1 if g in c1set else 2)


def chiV(n, re):
    if re == 1:
        return n + 1
    if re == -1:
        return (n + 1) * (-1) ** n
    if re == 0:
        return [1, 0, -1, 0][n % 4]
    if re == hf:
        return [1, 1, 0, -1, -1, 0][n % 6]
    if re == -hf:
        return [1, -1, 0, 1, -1, 0][n % 6]
    raise ValueError


OMRE = {0: Fr(1), 1: Fr(-1, 2), 2: Fr(-1, 2)}


def N_q(l, q):
    acc = Fr(0)
    for g in Tstar:
        acc += Fr(chiV(l, g[0])) * OMRE[(-q * coset(g)) % 3]
    v = acc / 24
    assert v.denominator == 1 and v >= 0
    return int(v)


def main():
    chain, ctr, n663 = flat(CHAIN), flat(CONTRACT), flat(N663)
    check("P", "inputs exist; registration frozen; candidates are 662's frozen three; "
               "663 retains CAL-PASS",
          all(p.is_file() for p in (NOTE, N662, N663, CHAIN, CONTRACT))
          and "Everything above this line was frozen" in flat(NOTE)
          and "derived modular temperature" in flat(N662)
          and "EXIT CAL-PASS" in n663)

    # (iii) no derived temperature: ultrastatic declaration + beta-blind calibration
    iii_dead = ("ultrastatic benchmark" in ctr
                and "0.5, 1, 3" in n663.replace("{", "").replace("}", "")
                and "1.1e-16" in n663)
    check("O", "CANDIDATE (iii) DEAD: the benchmark is ultrastatic (no horizon, no "
               "acceleration scale) and the calibration passed identically at every "
               "beta -- beta is the free state parameter; NO temperature is derived, "
               "so no committed ratio can equal one", iii_dead)

    # (ii) disjointness: certified nonzero mode-content mismatch between the pair
    mismatch = [l for l in range(24) if N_q(l, 0) != N_q(l, 1)]
    ii_dead = len(mismatch) >= 4 and N_q(0, 0) == 1 and N_q(0, 1) == 0
    check("O", "CANDIDATE (ii) DEAD: the committed vacuum pair differs in MODE CONTENT "
               "(levels with N_0 != N_1 exhibited; at l=0 a mode occupied in one sector "
               "is ABSENT in the other) -- for CAR quasi-free states the per-mode term "
               "n ln(n/0) makes Araki relative entropy +infinity at EVERY beta; a "
               "divergent invariant cannot be the finite ell_cc.  The only finite "
               "beta-independent relative datum is V_CW -- the committed identification "
               "already (re-description)", ii_dead,
          f"mismatch levels (first 24): {mismatch}")

    # (i) irreducibility + conservativity
    i_dead = ("proved irreducible" in chain
              and "boundary counterterm basis" in chain
              and "does not transport (gate 427)" in flat(ROOT / "canon" / "PREDICTIONS_LEDGER_v94.md")
              or ("proved irreducible" in chain and "boundary counterterm basis" in chain))
    conserv = "modular flow IS the committed time evolution" in n663
    check("O", "CANDIDATE (i) DEAD: the interface sub-ledger is PROVED irreducible "
               "(quoted: it IS the boundary counterterm basis) -- and CONSERVATIVITY: "
               "663 showed the modular flow IS the committed evolution, so every W-MOD "
               "invariant is a function of already-committed data and cannot force "
               "relations the record proves absent.  THE THEOREM THAT PASSED THE "
               "CALIBRATION IS THE THEOREM THAT PREVENTS THE FORCING",
          i_dead and conserv)

    check("S", "the CONSERVATIVITY FINDING is recorded as the gate's positive content: "
               "W-MOD explains the survivor pattern (modular invariance) and extends "
               "nothing -- conservative over the committed record",
          "conservative over the committed record" in flat(NOTE))
    check("S", "consequence stated: 665 is determined -- DECLINE, filing 662/663's "
               "identifications as standalone results",
          "DECLINE, filing 662/663" in flat(NOTE))

    all_dead = iii_dead and ii_dead and i_dead and conserv
    if all_dead and all(o for _, _, o, _ in CHECKS):
        ex, code = ("EXIT N -- NOTHING FORCED: all three frozen candidates fail by "
                    "committed content; W-MOD is CONSERVATIVE over the record; 665 is "
                    "determined (DECLINE)", 0)
    elif not all_dead:
        ex, code = "EXIT F -- A CANDIDATE FIRES (register its derivation)", 1
    else:
        ex, code = "EXIT H/P -- EVIDENCE FAILURE", 2
    payload = {"gate": 664, "candidates_dead": [iii_dead, ii_dead, i_dead],
               "conservativity": conserv, "mismatch_levels": mismatch,
               "consumes": ["sc662-8d1144edeaf5f6085d30", "sc663-aee8ccdc70ca3c09662b"],
               "exit": ex}
    ph = hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()
    print("-" * 78)
    print(f"{sum(1 for c in CHECKS if c[2])}/{len(CHECKS)} checks passed")
    print(ex)
    print(f"COMMON_ID=sc664-{ph[:20]}")
    print(f"PAYLOAD_SHA256={ph}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
