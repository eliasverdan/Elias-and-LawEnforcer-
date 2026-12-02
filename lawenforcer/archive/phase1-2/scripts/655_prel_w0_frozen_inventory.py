#!/usr/bin/env python3
"""Gate 655: P-REL W0 -- freeze the axioms, sector pairs, and exponent
inventory.  NO comparison to the Target-1 value is permitted here.
Registered in PREL_W0_FROZEN_INVENTORY_GATE_v94.md."""

from __future__ import annotations
import ast, hashlib, json, sys, os
from fractions import Fraction as Fr
from pathlib import Path

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = Path(__file__).resolve()
G = ROOT / "gates" / "600-699"
NOTE = G / "PREL_W0_FROZEN_INVENTORY_GATE_v94.md"
CHAIN = ROOT / "canon" / "LOGICAL_CHAIN_v94.md"
S197 = ROOT / "scripts" / "197_vcw_next_digit_equivariant.py"
S129 = ROOT / "scripts" / "129_dcw_magnitude_casimir_resolution.py"
WP = ROOT / "workplans" / "P_REL_WORKPLAN.md"
N654 = G / "RELATIVE_INVARIANTS_SCOPING_GATE_v94.md"
CHECKS = []


def check(t, n, c, d=""):
    ok = bool(c)
    CHECKS.append((t, n, ok, d))
    print(f"[{'PASS' if ok else 'FAIL'}] {t}: {n}" + (f" -- {d}" if d else ""))
    return ok


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def flat(p):
    return " ".join(p.read_text(encoding="utf-8", errors="replace").split())


def guard():
    for n in ast.walk(ast.parse(SCRIPT.read_text(encoding="utf-8"))):
        if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute) \
           and n.func.attr in {"write_text", "write_bytes", "unlink", "mkdir", "dump"}:
            return False
    return True


# ---------------- the frozen inventory (values as exact rationals/floats)
BASE = {
    "trace_gap_57_4": Fr(57, 4),
    "V_CW": Fr(977, 1944),
    "f_spin": Fr(25, 972),
    "f_vec": Fr(53, 486),
    "c_B": Fr(53, 1458),
    "r_hosotani": Fr(25, 106),
    "one_over_h_E6": Fr(1, 12),
    "CS_c": Fr(1, 3),
    "eta_defect": Fr(4, 3),
}
S_EFF = ("S_eff", 5.26, 0.07)          # float with extraction band
K_MULT = [Fr(1), Fr(2), Fr(3), Fr(4), Fr(6),
          Fr(1, 2), Fr(1, 3), Fr(1, 4), Fr(3, 2), Fr(2, 3)]
EXCLUDED = {"A_DET": "measured alpha_s run up (g.636) -- data-derived, not a "
                     "committed relative invariant; magnitude sits near the "
                     "Target-1 region, admitting it would be circular"}
SECTOR_PAIRS = ["Wilson-vs-trivial (D_CW/V_CW)", "deck q-vs-q' (eta/characters)",
                "fermionic-vs-bosonic towers (g.427+562)", "cap-vs-bulk (APS/CS c=1/3)",
                "Weyl-vs-topological (g.645)"]


def main():
    consumed = (NOTE, CHAIN, S197, S129, WP, N654, SCRIPT)
    before = tuple((p.name, sha(p)) for p in consumed)
    check("P", "inputs exist; registration frozen; guard passes",
          all(p.is_file() for p in consumed) and guard()
          and "Everything above this line was frozen" in flat(NOTE))
    check("P", "Gate 654 retains EXIT A and the workplan commissions W0",
          "EXIT A -- LAW-CANDIDATE" in flat(N654)
          and "Gate 655 — W0" in WP.read_text(encoding="utf-8"))

    # no-target self-guard: the evaluation logic must not reference the target
    src = SCRIPT.read_text(encoding="utf-8")
    body = chr(10).join(l for l in src.split("def main", 1)[1].splitlines()
                        if "NO-TARGET" not in l and "needle" not in l)
    needles = ["28" + ".7", "2" + "46", "Lambda_det" + "/v"]   # assembled, not literal
    check("P", "NO-TARGET GUARD: this certificate's evaluation logic contains no "
               "occurrence of the Target-1 value or its ingredients",
          all(n not in body for n in needles))

    chain, s197, s129 = flat(CHAIN), flat(S197), flat(S129)
    ev = {
        "trace_gap_57_4": "√135 · e^{−57/4}" in chain,
        "V_CW": "977/1944" in s197,
        "f_spin": "25/972" in s197,
        "f_vec": "53/486" in s197,
        "c_B": "53/1458" in s197,
        "r_hosotani": "25/106" in chain,
        "one_over_h_E6": "e^{1/12}" in flat(ROOT / "canon" / "PREDICTIONS_LEDGER_v94.md"),
        "CS_c": "CS_{S³/T*}" in chain,
        "eta_defect": "4/3" in chain,
        "S_eff_band": "S_EFF = 5.26" in flat(ROOT / "scripts" / "198_ps_matching_one_loop.py"),
        "Casimir_class_safe": "EXACT BERNOULLI POLYNOMIALS" in s129,
    }
    bad = [k for k, v in ev.items() if not v]
    check("D", "every base exponent (and the S_eff band, and the safe-class anchor) "
               "verifies by quoted committed text", not bad, f"unverified: {bad or 'none'}")
    check("S", "the exclusion of A_DET is recorded WITH its reason (data-derived; "
               "near-target magnitude makes admission circular)",
          "A_DET" in EXCLUDED and "circular" in EXCLUDED["A_DET"])
    check("S", "axioms A1-A3 and the five sector pairs are stated in the frozen note",
          all(s in flat(NOTE) for s in ("A1.", "A2.", "A3.", "P1", "P5"))
          and len(SECTOR_PAIRS) == 5)
    check("S", "the closure rule is FROZEN: members = E x K, |K| = 10; Gate 656 may "
               "not extend K after seeing the target",
          len(K_MULT) == 10 and "may not extend" in flat(NOTE).replace("may not extend `K`", "may not extend"))

    members = sorted({str(e * k) for e in BASE.values() for k in K_MULT})
    check("D", "the closed member set is finite and small enough to make a unique "
               "match meaningful", 60 <= len(members) <= 120, f"{len(members)} members")

    after = tuple((p.name, sha(p)) for p in consumed)
    check("P", "no consumed input was modified", before == after)

    fails = [c for c in CHECKS if not c[2]]
    pfail = any(t == "P" and not ok for t, _, ok, _ in CHECKS)
    dfail = any(t == "D" and not ok for t, _, ok, _ in CHECKS)
    if pfail:
        ex, code = "EXIT P -- PROVENANCE/SCOPE FAILURE", 2
    elif dfail:
        ex, code = "EXIT H -- BASE EXPONENT UNVERIFIED", 4
    elif fails:
        ex, code = "EXIT C -- STATEMENT FAILURE", 3
    else:
        ex, code = "EXIT Z -- INVENTORY FROZEN", 0
    payload = {"gate": 655, "axioms": ["A1", "A2", "A3"],
               "sector_pairs": SECTOR_PAIRS,
               "base_exponents": {k: str(v) for k, v in BASE.items()},
               "S_eff": list(S_EFF), "multipliers": [str(k) for k in K_MULT],
               "members_closed": members, "excluded": EXCLUDED,
               "inputs": [list(x) for x in before], "exit": ex}
    ph = hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()
    print("-" * 78)
    print(f"    frozen: {len(BASE)}+1 base exponents x {len(K_MULT)} multipliers "
          f"= {len(members)} closed members; A_DET excluded with reason")
    print(f"{len(CHECKS) - len(fails)}/{len(CHECKS)} checks passed")
    print(ex)
    print(f"COMMON_ID=sc655-{ph[:20]}")
    print(f"PAYLOAD_SHA256={ph}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
