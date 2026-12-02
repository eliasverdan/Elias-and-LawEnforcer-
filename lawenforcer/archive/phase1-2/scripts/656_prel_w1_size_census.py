#!/usr/bin/env python3
"""Gate 656: P-REL W1 size census -- evaluate Gate 655's 77 frozen members
against T = ln(Lambda_det/v).  Registered in PREL_W1_SIZE_CENSUS_GATE_v94.md."""

from __future__ import annotations
import hashlib, json, math, sys, os
from fractions import Fraction as Fr
from pathlib import Path

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
ROOT = Path(__file__).resolve().parents[1]
G = ROOT / "gates" / "600-699"
NOTE = G / "PREL_W1_SIZE_CENSUS_GATE_v94.md"
N655 = G / "PREL_W0_FROZEN_INVENTORY_GATE_v94.md"
CHAIN = ROOT / "canon" / "LOGICAL_CHAIN_v94.md"
WP = ROOT / "workplans" / "P_REL_WORKPLAN.md"
CHECKS = []


def check(t, n, c, d=""):
    ok = bool(c)
    CHECKS.append((t, n, ok, d))
    print(f"[{'PASS' if ok else 'FAIL'}] {t}: {n}" + (f" -- {d}" if d else ""))
    return ok


def flat(p):
    return " ".join(p.read_text(encoding="utf-8", errors="replace").split())


# Gate 655's frozen inventory, reconstructed verbatim (checked vs commitment)
BASE = {"trace_gap_57_4": Fr(57, 4), "V_CW": Fr(977, 1944), "f_spin": Fr(25, 972),
        "f_vec": Fr(53, 486), "c_B": Fr(53, 1458), "r_hosotani": Fr(25, 106),
        "one_over_h_E6": Fr(1, 12), "CS_c": Fr(1, 3), "eta_defect": Fr(4, 3)}
S_EFF = 5.26
S_BAND = 0.07
K = [Fr(1), Fr(2), Fr(3), Fr(4), Fr(6), Fr(1, 2), Fr(1, 3), Fr(1, 4), Fr(3, 2), Fr(2, 3)]
LAMBDA_DET = 7.46e14
V_EW = 246.22
TOL = 0.002


def main():
    check("P", "inputs exist; registration frozen; the 655 commitment is retained",
          all(p.is_file() for p in (NOTE, N655, CHAIN, WP))
          and "Everything above this line was frozen" in flat(NOTE)
          and "EXIT Z -- INVENTORY FROZEN" in flat(N655)
          and "sc655-094beea3dcf7f68f8922" in flat(N655))
    check("P", "the workplan's kill clause governs additive combinations",
          "post-hoc combinations outside the frozen closure" in flat(WP))
    check("X", "the committed Lambda_det is quoted in the scales ledger",
          "7.46×10¹⁴" in flat(CHAIN))

    members = []
    for name, e in BASE.items():
        for k in K:
            members.append((f"{name} x {k}", float(e * k), 0.0))
    for k in K:
        members.append((f"S_eff x {k}", S_EFF * float(k), S_BAND * float(k)))
    exact = sorted({str(e * k) for e in BASE.values() for k in K})
    check("D", "the 655 universe reconstructs per its own listing convention: 77 distinct "
               "EXACT members (matching members_closed) plus the 10-member S_eff band "
               "family carried separately in the frozen payload",
          len(exact) == 77 and sum(1 for n, _, _ in members if n.startswith("S_eff")) == 10,
          f"{len(exact)} exact + 10 banded = {len(members)} evaluated products")

    T = math.log(LAMBDA_DET / V_EW)
    hits = [(n, v, b) for n, v, b in members if abs(v - T) <= max(TOL, b)]
    near = min(members, key=lambda m: abs(m[1] - T))
    check("O", "THE CENSUS: number of frozen members matching T within the registered "
               "tolerance", True,
          f"T = {T:.5f}; matches = {len(hits)}; nearest = {near[0]} = {near[1]:.4f} "
          f"(|Delta| = {abs(near[1]-T):.4f} = {abs(near[1]-T)/TOL:.0f}x tol)")
    scout = 2 * float(Fr(57, 4))
    check("S", "the disclosed scout observation 2x(57/4) = 28.5 is adjudicated by the "
               "registered criterion: NOT a match",
          abs(scout - T) > TOL, f"|28.5 - T| = {abs(scout-T):.4f}")

    # pre-registered transparency diagnostic: best additive pair, INADMISSIBLE
    best = None
    for i, (n1, v1, _) in enumerate(members):
        for n2, v2, _ in members[i:]:
            d = abs(v1 + v2 - T)
            if best is None or d < best[0]:
                best = (d, f"{n1} + {n2}", v1 + v2)
    check("S", "TRANSPARENCY DIAGNOSTIC (outside the frozen closure, INADMISSIBLE for "
               "any exit): the best two-member additive combination is reported so it "
               "cannot later pose as blind",
          best is not None,
          f"{best[1]} = {best[2]:.4f} (|Delta| = {best[0]:.4f}) -- post-hoc, excluded")

    n = len(hits)
    if not all(ok for t, _, ok, _ in CHECKS if t in "PXD"):
        ex, code = "EXIT H/C/P -- FAILURE", 2
    elif n == 1:
        ex, code = "EXIT F -- UNIQUE FORCED MATCH", 0
    elif n > 1:
        ex, code = "EXIT M -- MULTIPLE MATCHES (selection problem)", 1
    else:
        ex, code = ("EXIT N -- NO MATCH: TARGET 1 IS DEAD; gate 657 does not run; "
                    "P-REL adoption rests entirely on Target 2", 1)
    payload = {"gate": 656, "target": T, "tolerance": TOL, "matches": hits,
               "nearest": [near[0], near[1]], "additive_diagnostic_inadmissible":
               [best[1], best[2], best[0]], "consumes": "sc655-094beea3dcf7f68f8922",
               "exit": ex}
    ph = hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()
    print("-" * 78)
    print(f"{sum(1 for c in CHECKS if c[2])}/{len(CHECKS)} checks passed")
    print(ex)
    print(f"COMMON_ID=sc656-{ph[:20]}")
    print(f"PAYLOAD_SHA256={ph}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
