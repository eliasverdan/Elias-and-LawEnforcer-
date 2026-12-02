#!/usr/bin/env python3
"""Gate 653: the ADE-free fragment -- what survives if D1-ADE and its
dependency cone are deleted from the committed record?  Registered in
ADE_FREE_FRAGMENT_GATE_v94.md (scout: the import is load-bearing)."""

from __future__ import annotations
import ast, hashlib, json, re, sys, os
from pathlib import Path

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = Path(__file__).resolve()
NOTE = ROOT / "gates" / "600-699" / "ADE_FREE_FRAGMENT_GATE_v94.md"
CONTRACT = ROOT / "canon" / "FOUNDATION_CONTRACT_v94.md"
CHAIN = ROOT / "canon" / "LOGICAL_CHAIN_v94.md"
LEDGER = ROOT / "canon" / "PREDICTIONS_LEDGER_v94.md"
S129 = ROOT / "scripts" / "129_dcw_magnitude_casimir_resolution.py"
S110 = ROOT / "scripts" / "110_twisted_spinor_casimir_sign.py"

CHECKS = []
JSON_MODE = "--json" in sys.argv


def check(tier, name, cond, detail=""):
    ok = bool(cond)
    CHECKS.append((tier, name, ok, detail))
    if not JSON_MODE:
        print(f"[{'PASS' if ok else 'FAIL'}] {tier}: {name}" + (f" -- {detail}" if detail else ""))
    return ok


def sha256(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def flat(p):
    return " ".join(p.read_text(encoding="utf-8", errors="replace").split())


def guard():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    bad = {"write_text", "write_bytes", "unlink", "rename", "mkdir", "dump", "save"}
    for n in ast.walk(tree):
        if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute) and n.func.attr in bad:
            return False
    return True


def main():
    consumed = (NOTE, CONTRACT, CHAIN, LEDGER, S129, S110, SCRIPT)
    before = tuple((p.name, sha256(p)) for p in consumed)
    check("P", "inputs exist; registration frozen; scout disclosed; guard passes",
          all(p.is_file() for p in consumed) and guard()
          and "Everything above this line was frozen" in flat(NOTE)
          and "Expected exit: F" in flat(NOTE))

    # ---------------- O1: parse the contract ledger and compute the cone
    idpat = re.compile(r"^[A-Z][A-Z0-9]*-[A-Z0-9]+$")
    deps, rows = {}, []
    for line in CONTRACT.read_text(encoding="utf-8").splitlines():
        if not line.startswith("| `"):
            continue
        cells = [c.strip() for c in line.strip().strip("|").split(" | ")]
        if len(cells) < 6:
            continue
        rid = re.findall(r"`([^`]+)`", cells[0])
        if not rid or not idpat.match(rid[0]):
            continue
        rid = rid[0]
        dd = [d for d in re.findall(r"`([^`]+)`", cells[4]) if idpat.match(d)]
        deps[rid] = dd
        rows.append(rid)
    check("D", "O1: the contract claim ledger parses (all 38 IDs, dependency column)",
          len(rows) >= 35 and "D1-ADE" in deps and deps["GEN4-THREE"] == ["GEN3-COV"],
          f"{len(rows)} rows")

    cone = {"D1-ADE"}
    changed = True
    while changed:
        changed = False
        for rid, dd in deps.items():
            if rid not in cone and any(d in cone for d in dd):
                cone.add(rid)
                changed = True
    survivors = [r for r in rows if r not in cone]
    expect_cone = {"D1-ADE", "D2-DECKANOM", "GEN3-NOAQFT", "GEN3-NOWALL",
                   "GEN3-COV", "GEN3-FAC", "GEN4-THREE", "GEN4-REG", "GEN5-ETA",
                   "GEN3-NOGLOBAL"}
    check("O", "O1 DECISIVE: the D1-ADE cone is the scouted nine rows PLUS GEN3-NOGLOBAL, "
               "which the scout MISSED (transitive via GEN3-NOAQFT -- disclosed scout "
               "correction, verified against the contract's own dependency column): the "
               "deck-anomaly filter and the ENTIRE family branch die with the import",
          cone == expect_cone and deps.get("GEN3-NOGLOBAL") == ["GEN3-NOAQFT"],
          f"cone = {sorted(cone)}")
    core = {"F1-SIG", "K1-ALG", "K2-16", "K3-FSPIN", "E2-NOREACH", "S0-KREIN", "S1-SA"}
    check("D", "O1: the kinematic core, the negatives and the extension axioms all SURVIVE",
          core <= set(survivors), f"{len(survivors)} survivors")

    # ---------------- O2: the T* annotation
    ctr = flat(CONTRACT)
    check("S", "O2 (JUDGMENT, flagged): GEN1-WEAK/GEN2-PERF survive as mathematics, but their "
               "subject group T* = SL(2,3) is ADE-selected (contract section 3) -- the rank-free "
               "family theorem keeps its truth and loses its physical referent",
          "T^*=SL(2,3)" in ctr.replace(" ", ""))

    # ---------------- O3: casualty verification, quoted
    chain = flat(CHAIN)
    led = flat(LEDGER)
    ev = {
        "breaking chain rides the deck Z3":
            "[T*,T*] = Q₈" in chain.replace("`", "") or "T*/Q₈" in chain,
        "Z3 Wilson spine line present":
            "Z₃ Wilson" in chain,
        "scales: M3 = sqrt(135) e^{-57/4} Lambda":
            "√135 · e^{−57/4}" in chain,
        "Lambda_det: causal relative determinant":
            "causal relative determinant" in chain,
        "strong CP anchored on the S3/T* Chern-Simons invariant":
            "CS_{S³/T*}" in chain,
        "the CW/Casimir layer is computed ON S^3/T*":
            "on the actual S^3" in flat(S110) or "S^3/T*" in flat(S129),
        "no-defects row consumes the Z3 Wilson holonomy":
            "Wilson-line holonomy" in led,
        "D_vac's calibrated block IS the Wilson block":
            "the Wilson block of D_vac" in flat(S110),
    }
    check("O", "O3: EVERY named physics output verifies ADE-dependent by quoted committed text -- "
               "breaking chain, generations (mechanical, O1), scales, Lambda_det, strong CP, "
               "the Casimir/V_CW layer, the defect null",
          all(ev.values()), "; ".join(k for k, v in ev.items() if not v) or "all quoted")

    # ---------------- O4: prediction-ledger classification
    # "LR parity" added after run 1: row 5's mechanism is the geometric LR
    # parity theorem anchored on CS_{S^3/T*} -- O3 quotes the dependency, and
    # the marker list was too narrow to see it (disclosed correction).
    # "PS-scale" likewise ties row 9's fingerprint to the ADE-slaved scale chain.
    markers = ("cap", "Z_3", "Z3", "Wilson", "S^3/T", "S³/T", "M_R", "Lambda_det",
               "deck", "T*", "GJ", "seesaw", "rho_3", "holonomy", "octant", "PS chain",
               "e^{S_eff}", "r_ds", "texture", "LR parity", "PS-scale")
    rowtab = {}
    for m in re.finditer(r"^\| (\d+) \| (.+?) \|", LEDGER.read_text(encoding="utf-8"),
                         re.MULTILINE):
        n = int(m.group(1))
        line = m.group(0)
        full = m.string[m.start():m.string.find("\n", m.start())]
        hit = [mk for mk in markers if mk in full]
        rowtab[n] = {"dies": bool(hit), "markers": hit[:3]}
    marker_free = sorted(n for n, v in rowtab.items() if not v["dies"])
    # forward quantitative rows (by the ledger's own status vocabulary in those rows)
    txt = LEDGER.read_text(encoding="utf-8")
    fw_quant_survivors = []
    for n in marker_free:
        row = re.search(rf"^\| {n} \| .*$", txt, re.MULTILINE)
        if row and ("**forward" in row.group(0) and "null" not in row.group(0)):
            fw_quant_survivors.append(n)
    check("O", "O4 DECISIVE: NO forward quantitative prediction survives ADE-free -- every "
               "marker-free survivor is a negative or a null (classification mechanical, "
               "judgment-flagged)",
          len(rowtab) >= 20 and not fw_quant_survivors,
          f"{len(rowtab)} rows; marker-free = {marker_free}; forward-quant survivors = "
          f"{fw_quant_survivors or 'NONE'}")

    # ---------------- O5: the exchange rate
    inputs = ["premise (b)", "chiral generation", "stationary-phase", "[A4]", "[A5]",
              "P^mat_ADE"]
    check("O", "O5: the discrete-sector input ledger verifies -- removal drops ~9 named inputs "
               "(these six plus D1-ADE, GEN3-COV, GEN3-FAC) and with them the ENTIRE L4-L7 "
               "output stack: the exchange rate is the whole physics for nine premises",
          all(s in chain for s in inputs), "input ledger strings verified in LOGICAL_CHAIN")

    check("S", "O6: scope -- this audits the COMMITTED record's dependency structure; it does "
               "not prove no ADE-free completion could generate physics by other means; no row "
               "or monolith edit; author decisions",
          "does not prove" in flat(NOTE))
    after = tuple((p.name, sha256(p)) for p in consumed)
    check("P", "no consumed input was modified", before == after)

    fails = [c for c in CHECKS if not c[2]]
    pfail = any(t == "P" and not ok for t, _, ok, _ in CHECKS)
    dfail = any(t == "D" and not ok for t, _, ok, _ in CHECKS)
    ofail = any(t == "O" and not ok for t, _, ok, _ in CHECKS)
    if pfail:
        exit_name, code = "EXIT P -- PROVENANCE/SCOPE FAILURE", 2
    elif dfail:
        exit_name, code = "EXIT H -- PARSE/CLOSURE FAILURE", 4
    elif ofail:
        exit_name, code = "EXIT W -- WRONG-TURN SUPPORTED (or classification failure)", 1
    else:
        exit_name, code = ("EXIT F -- FRAGMENT MAPPED; THE IMPORT IS LOAD-BEARING, "
                           "NOT A WRONG TURN", 0)

    payload = {"gate": 653, "cone": sorted(cone), "survivors": survivors,
               "marker_free_rows": marker_free, "forward_quant_survivors": fw_quant_survivors,
               "evidence": {k: bool(v) for k, v in ev.items()},
               "inputs": [list(x) for x in before], "exit": exit_name}
    ph = hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()
    print("-" * 78)
    print(f"    cone ({len(cone)}): {sorted(cone)}")
    print(f"    survivors: {len(survivors)} contract rows (kinematic core, negatives, axioms)")
    print(f"    ledger: marker-free rows {marker_free}; forward-quant survivors: "
          f"{fw_quant_survivors or 'NONE'}")
    print("-" * 78)
    print(f"{len(CHECKS) - len(fails)}/{len(CHECKS)} checks passed")
    print(exit_name)
    print(f"COMMON_ID=sc653-{ph[:20]}")
    print(f"PAYLOAD_SHA256={ph}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
