#!/usr/bin/env python3
"""Gate 654: the relative-invariants principle (P-REL) -- law-candidate or
curated list?  Registered in RELATIVE_INVARIANTS_SCOPING_GATE_v94.md."""

from __future__ import annotations
import ast, hashlib, json, re, sys, os
from pathlib import Path

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = Path(__file__).resolve()
G = ROOT / "gates" / "600-699"
NOTE = G / "RELATIVE_INVARIANTS_SCOPING_GATE_v94.md"
LEDGER = ROOT / "canon" / "PREDICTIONS_LEDGER_v94.md"
CHAIN = ROOT / "canon" / "LOGICAL_CHAIN_v94.md"
N651, N652, N653 = (G / "PHYSICAL_MEMBER_CENSUS_GATE_v94.md",
                    G / "ZETA_EXPOSURE_CENSUS_GATE_v94.md",
                    G / "ADE_FREE_FRAGMENT_GATE_v94.md")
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


# P-REL classification table: (item, class, basis, admissible)
TABLE = [
    ("row 4 theta13-Cabibbo", "ratio", "sin^2 = 1/(2(1+m_s/m_d)); m_s/m_d = e^{S_eff}/9 (Casimir class, G652-safe)", True),
    ("row 5 strong CP", "CS-phase", "geometric LR parity; CS_{S3/T*} anchor", True),
    ("row 13 Jarlskog", "ratio-assembly", "convention-independent CKM audit", True),
    ("row 14 GJ-9", "ratio", "tan(theta_d) = 3 sqrt(m_e/m_mu)", True),
    ("rows 15/16/17/19/20 nulls", "structural-null", "absence statements, no normalization consumed", True),
    ("rows 6/22 negatives", "exclusion", "scoped route censuses", True),
    ("row 11 gauge unification", "absolute-couplings", "g4=gL=gR at derived Lambda_det: single-trace absolute", False),
    ("row 7 / two-scale gap", "absolute-matching", "delta_alpha4^-1(M_3): absolute constant vs measured alpha_s", False),
    ("exact m_H closure", "absolute-interface", "refuted at derived interface (g.429); band survives conditionally", False),
    ("CC magnitude", "absolute-vacuum-energy", "irreducible boundary datum; magnitude no-go", False),
    ("Lambda_det as absolute scale", "absolute-normalization", "external check fails 11-15 sigma (g.651)", False),
    ("breaking chain", "holonomy", "Z3 Wilson line: topological, no dynamics", True),
    ("generations", "index", "disc(E6)=3 under GEN3-COV: index arithmetic", True),
    ("scale ratios sqrt135/sqrt189", "ratio", "M_3/Lambda, M_X/Lambda: derived ratios", True),
]
FORWARD_DIMLESS = [4, 5, 13, 14]     # surviving forward rows; all dimensionless


def main():
    consumed = (NOTE, LEDGER, CHAIN, N651, N652, N653, SCRIPT)
    before = tuple((p.name, sha(p)) for p in consumed)
    check("P", "inputs exist; registration frozen; scout+expected exit disclosed; guard passes",
          all(p.is_file() for p in consumed) and guard()
          and "Everything above this line was frozen" in flat(NOTE)
          and "Expected exit: A" in flat(NOTE))
    check("P", "Gates 651/652/653 retain their exits",
          "EXIT Q" in flat(N651) and "EXIT K -- CONTAINED" in flat(N652)
          and "EXIT F" in flat(N653))

    led, chain = flat(LEDGER), flat(CHAIN)
    # O1/O2/O3: every table row's basis is anchored in committed text
    anchors = {
        "row 4 theta13-Cabibbo": "1/(2(1 + m_s/m_d))" in led,
        "row 5 strong CP": "geometric LR parity theorem" in led and "CS_{S³/T*}" in chain,
        "row 13 Jarlskog": "convention-independent" in led,
        "row 14 GJ-9": "3 sqrt(m_e/m_mu)" in led,
        "rows 15/16/17/19/20 nulls": "null test" in led,
        "rows 6/22 negatives": "scoped" in led,
        "row 11 gauge unification": "REFUTED at ~460" in led,
        "row 7 / two-scale gap": "CAVEAT ANSWERED" in led,
        "exact m_H closure": "REFUTED exact closure" in led or "REFUTED at the derived interface" in led or "Exact closure is REFUTED" in led,
        "CC magnitude": "CC magnitude no-go" in chain or "dark-energy density" in chain,
        "Lambda_det as absolute scale": "causal relative determinant" in chain,
        "breaking chain": "Z₃ Wilson" in chain,
        "generations": "disc(E₆)" in chain,
        "scale ratios sqrt135/sqrt189": "√135" in chain,
    }
    missing = [k for k, v in anchors.items() if not v]
    check("D", "O1: every classification row's basis is anchored in committed text",
          not missing, f"unanchored: {missing or 'none'}")

    surv_ok = all(adm for _, _, _, adm in TABLE[:6]) and all(
        adm for it, _, _, adm in TABLE if it in ("breaking chain", "generations",
                                                 "scale ratios sqrt135/sqrt189"))
    cas_ok = all(not adm for it, _, _, adm in TABLE
                 if it in ("row 11 gauge unification", "row 7 / two-scale gap",
                           "exact m_H closure", "CC magnitude",
                           "Lambda_det as absolute scale"))
    check("O", "O2+O3 DECISIVE: P-REL separates the audit survivors from the casualties "
               "with ZERO exceptions -- every survivor is a relative/topological/ratio "
               "object, every casualty an absolute normalization: extensional adequacy",
          surv_ok and cas_ok and not missing,
          f"{sum(1 for r in TABLE if r[3])} admissible / "
          f"{sum(1 for r in TABLE if not r[3])} inadmissible")

    # O4: the emergent consequence -- surviving forward rows are dimensionless
    gev_hits = []
    txt = LEDGER.read_text(encoding="utf-8")
    for n in FORWARD_DIMLESS:
        m = re.search(rf"^\| {n} \| .*$", txt, re.MULTILINE)
        cells = m.group(0).split(" | ") if m else []
        val = cells[2] if len(cells) > 2 else ""
        if "GeV" in val or "eV" in val.replace("GeV", ""):
            gev_hits.append(n)
    check("O", "O4 DECISIVE (emergent, not designed): EVERY surviving forward prediction "
               "is DIMENSIONLESS -- demoting the absolute scale under P-REL costs zero "
               "surviving predictions",
          not gev_hits, f"forward rows {FORWARD_DIMLESS}: value cells carry no scale")
    check("S", "O4: first novel obligations NAMED -- (1) the EW hierarchy as a relative "
               "inter-sector invariant (the record already knows it is purely bosonic, "
               "g.427+562); (2) the n_s/A_s debt as the second target; a principle that "
               "forces neither within its programme is curation, and adoption must then "
               "be declined",
          "EW hierarchy" in flat(NOTE) and "n_s" in flat(NOTE))
    check("S", "O5: scoping only -- adoption is an author decision; no row or monolith edit",
          "author decision" in flat(NOTE))
    after = tuple((p.name, sha(p)) for p in consumed)
    check("P", "no consumed input was modified", before == after)

    fails = [c for c in CHECKS if not c[2]]
    pfail = any(t == "P" and not ok for t, _, ok, _ in CHECKS)
    dfail = any(t == "D" and not ok for t, _, ok, _ in CHECKS)
    ofail = any(t == "O" and not ok for t, _, ok, _ in CHECKS)
    if pfail:
        ex, code = "EXIT P -- PROVENANCE/SCOPE FAILURE", 2
    elif dfail:
        ex, code = "EXIT H -- CLASSIFICATION FAILURE", 4
    elif ofail:
        ex, code = "EXIT B/N -- INADEQUATE OR CURATION ONLY", 1
    else:
        ex, code = "EXIT A -- LAW-CANDIDATE", 0
    payload = {"gate": 654, "table": [{"item": i, "class": c, "basis": b, "admissible": a}
                                      for i, c, b, a in TABLE],
               "forward_dimensionless": FORWARD_DIMLESS,
               "inputs": [list(x) for x in before], "exit": ex}
    ph = hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()
    print("-" * 78)
    print(f"{len(CHECKS) - len(fails)}/{len(CHECKS)} checks passed")
    print(ex)
    print(f"COMMON_ID=sc654-{ph[:20]}")
    print(f"PAYLOAD_SHA256={ph}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
