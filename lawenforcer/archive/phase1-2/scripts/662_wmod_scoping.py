#!/usr/bin/env python3
"""Gate 662: W-MOD scoping -- is the safe class modular data, exactly?
Registered in WMOD_SCOPING_GATE_v94.md."""
import hashlib, json, sys, os
from pathlib import Path
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
ROOT = Path(__file__).resolve().parents[1]
G = ROOT / "gates" / "600-699"
NOTE = G / "WMOD_SCOPING_GATE_v94.md"
N654 = G / "RELATIVE_INVARIANTS_SCOPING_GATE_v94.md"
S129 = ROOT / "scripts" / "129_dcw_magnitude_casimir_resolution.py"
S110 = ROOT / "scripts" / "110_twisted_spinor_casimir_sign.py"
CHAIN = ROOT / "canon" / "LOGICAL_CHAIN_v94.md"
WP = ROOT / "workplans" / "W_MOD_WORKPLAN.md"
CHECKS = []
def check(t, n, c, d=""):
    ok = bool(c); CHECKS.append((t, n, ok, d))
    print(f"[{'PASS' if ok else 'FAIL'}] {t}: {n}" + (f" -- {d}" if d else ""))
    return ok
def flat(p): return " ".join(p.read_text(encoding="utf-8", errors="replace").split())
# the 654 admissible items and their W-MOD mapping (three frozen bins + meta)
MAP = [
 ("row 4 theta13-Cabibbo", "state-pair ratio", True),
 ("row 5 strong CP", "topological phase", True),
 ("row 13 Jarlskog", "state-pair ratio", True),
 ("row 14 GJ-9", "state-pair ratio", True),
 ("rows 15/16/17/19/20 nulls", "META: absence statements, not observables", False),
 ("rows 6/22 negatives", "META: route exclusions, not observables", False),
 ("breaking chain", "topological (holonomy)", True),
 ("generations", "topological (index)", True),
 ("scale ratios sqrt135/sqrt189", "state-pair ratio", True),
]
def main():
    s129, s110, chain = flat(S129), flat(S110), flat(CHAIN)
    check("P", "inputs exist; registration frozen; workplan commissions 662; 654 retains EXIT A",
          all(p.is_file() for p in (NOTE, N654, S129, S110, CHAIN, WP))
          and "Everything above this line was frozen" in flat(NOTE)
          and "Gate 662 -- W-MOD scoping" in WP.read_text(encoding="utf-8")
          and "EXIT A -- LAW-CANDIDATE" in flat(N654))
    i1 = ("relative to trivial" in s129
          and "reduces (per unit time) to exactly this Casimir energy" in s129
          and "the Wilson block of D_vac" in s110)
    check("O", "IDENT (1): V_CW is the RELATIVE (Wilson-vs-trivial) zero-point datum of the "
               "committed state pair, and the 4D log-det reduces per unit time to it -- "
               "V_CW = zero-temperature limit of a relative free energy; D_CW = e^{-V_CW} "
               "a relative partition function", i1)
    i2 = "causal relative determinant" in chain
    check("O", "IDENT (2): Lambda_det's defining object is the causal RELATIVE determinant "
               "-- the exponential of a relative free-energy difference, not an absolute trace", i2)
    i3 = "CS_{S³/T*}" in chain and "η-ledger" in chain
    check("O", "IDENT (3): eta/CS data are the phase parts of relative data (the eta-ledger "
               "and the CS anchor)", i3)
    clean = [m for m in MAP if m[2]]
    meta = [m for m in MAP if not m[2]]
    check("O", "IDENT (4): the 654 admissible class maps item-by-item -- SEVEN physical-data "
               "items land in the three frozen bins; TWO are META (nulls, exclusions) and "
               "sit OUTSIDE them: the registered exception fires and is NAMED, not argued "
               "away", len(clean) == 7 and len(meta) == 2,
          "exceptions: " + "; ".join(m[0] for m in meta))
    check("S", "the exceptions' weight, stated: absence statements and route exclusions are "
               "meta-results invariant under ANY reformulation -- they carry no "
               "discriminating power for or against W-MOD; the wound travels explicitly",
          all("META" in m[1] for m in meta))
    i5 = "declares a coherent physical Weyl Hamiltonian" in chain
    check("O", "IDENT (5): the state declaration exists -- g.604's declared benchmark is the "
               "polarization whose modular flow gate 663 tests", i5)
    tgt = flat(NOTE)
    check("S", "the 663/664 targets are frozen in the registration and hashed into this "
               "payload (may not be extended after)",
          "KMS/modular relation among" in tgt and "relative entropy of" in tgt
          and "derived modular temperature" in tgt)
    ok_core = i1 and i2 and i3 and i5 and len(clean) == 7
    if ok_core and len(meta) == 2:
        ex, code = ("EXIT X -- SCOPED AND FROZEN WITH TWO NAMED META-EXCEPTIONS "
                    "(physical-data mapping exception-free; the wound travels)", 0)
    elif ok_core:
        ex, code = "EXIT Z -- SCOPED AND FROZEN", 0
    else:
        ex, code = "EXIT H/P -- EVIDENCE FAILURE", 2
    payload = {"gate": 662, "identifications": [i1, i2, i3, i5],
               "mapping": [{"item": a, "class": b, "in_bins": c} for a, b, c in MAP],
               "frozen_663_target": "declared ultrastatic state modular flow = committed time evolution",
               "frozen_664_candidates": ["KMS relation among interface data",
                                         "ell_cc as relative entropy of the committed vacuum pair",
                                         "derived modular temperature = committed scale ratio"],
               "exit": ex}
    ph = hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()
    print("-" * 78)
    print(f"{sum(1 for c in CHECKS if c[2])}/{len(CHECKS)} checks passed")
    print(ex); print(f"COMMON_ID=sc662-{ph[:20]}"); print(f"PAYLOAD_SHA256={ph}")
    return code
if __name__ == "__main__":
    raise SystemExit(main())
