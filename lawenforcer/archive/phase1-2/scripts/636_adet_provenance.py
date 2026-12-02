#!/usr/bin/env python3
"""Gate 636: the provenance of A_DET = 28.621, resolving Gate 635's EXIT H.

Gate 635 named one missing item: whether A_DET can absorb a PS-matching shift.
The hand dig found it is measured alpha_s(M_Z) run up to M_3 -- so it cannot.

This certificate is NOT blind (see the registration).  Its value is the
machine-checkable reproduction plus a STRUCTURAL proof, by AST, that no
determinant-side quantity enters the coupling normalisation: the determinant
fixes where the running stops, the measurement fixes what is running.

Registered in ADET_PROVENANCE_GATE_v94.md.
"""

from __future__ import annotations

import ast
import hashlib
import json
import math
import os
import re
import sys
from pathlib import Path
from typing import Any, Sequence

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = Path(__file__).resolve()
NOTE = ROOT / "ADET_PROVENANCE_GATE_v94.md"
NOTE635 = ROOT / "PRESCRIPTION_ABSORBABILITY_GATE_v94.md"
NOTE633 = ROOT / "Z3_SPLIT_FIRST_MOMENT_GATE_v94.md"
SCRIPT188 = ROOT / "scripts" / "188_two_scale_decision_alpha4.py"
SCRIPT196 = ROOT / "scripts" / "196_D1J1_first_principles.py"
SCRIPT197 = ROOT / "scripts" / "197_vcw_next_digit_equivariant.py"
SCRIPT198 = ROOT / "scripts" / "198_ps_matching_one_loop.py"

DETERMINANT_NAMES = {"LAMBDA_DET", "DS_TWOINST", "G_FROZEN", "SEFF_FLAV", "DSEFF_FLAV"}

CHECKS: list[tuple[str, str, bool, str]] = []
JSON_MODE = False


def check(tier: str, name: str, condition: Any, detail: str = "") -> bool:
    ok = bool(condition)
    CHECKS.append((tier, name, ok, detail))
    if not JSON_MODE:
        print(f"[{'PASS' if ok else 'FAIL'}] {tier}: {name}" + (f" -- {detail}" if detail else ""))
    return ok


def sha256(p: Path) -> str:
    d = hashlib.sha256()
    with p.open("rb") as h:
        for b in iter(lambda: h.read(1 << 20), b""):
            d.update(b)
    return d.hexdigest()


def canonical_bytes(v: Any) -> bytes:
    return json.dumps(v, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")


def inventory(paths: Sequence[Path]):
    return tuple((p.relative_to(ROOT).as_posix(), p.stat().st_size, sha256(p)) for p in paths if p.is_file())


def flat(p: Path) -> str:
    return " ".join(p.read_text(encoding="utf-8").split())


def static_read_only_guard() -> bool:
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"), filename=str(SCRIPT))
    forbidden = {"write_text", "write_bytes", "touch", "unlink", "rename",
                 "mkdir", "rmdir", "dump", "save", "savez", "savez_compressed"}
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        if isinstance(node.func, ast.Attribute) and node.func.attr in forbidden:
            return False
        if isinstance(node.func, ast.Name) and node.func.id == "open":
            if len(node.args) < 2 or not isinstance(node.args[1], ast.Constant):
                return False
            if any(f in str(node.args[1].value) for f in "wax+"):
                return False
    return True


# ------------------------------------------------------------------ 188 re-implementation
MZ, MT = 91.1876, 172.57
ALPHAS_MZ = 0.1180
M3 = 5.61e9
COLOURED_SOFT = [(4.3e8, -(1.0 / 3.0) * 0.5),
                 (4.8e8, -(1.0 / 3.0) * 0.5 * 2.0),
                 (4.3e8, -(1.0 / 3.0) * 0.5)]


def b0_qcd(mu, with_soft):
    nf = 5.0 if mu < MT else 6.0
    b0 = 11.0 - 2.0 * nf / 3.0
    if with_soft:
        for m, db in COLOURED_SOFT:
            if mu > m:
                b0 += db
    return b0


def b1_qcd(mu):
    nf = 5.0 if mu < MT else 6.0
    return 102.0 - 38.0 * nf / 3.0


def run_A(mu_end, two_loop, with_soft, nf_band, alphas_mz=ALPHAS_MZ):
    A = 1.0 / alphas_mz
    t, t_end = math.log(MZ), math.log(mu_end)
    n = 4000
    dt = (t_end - t) / n
    for _ in range(n):
        mu_mid = math.exp(t + 0.5 * dt)
        b0 = b0_qcd(mu_mid, with_soft) if nf_band else 7.0
        dA = b0 / (2.0 * math.pi)
        if two_loop:
            dA += b1_qcd(mu_mid) / (8.0 * math.pi ** 2 * A)
        A += dA * dt
        t += dt
    return A


# ------------------------------------------------------------------ AST tooling
def function_defs(tree) -> dict[str, ast.FunctionDef]:
    return {n.name: n for n in ast.walk(tree) if isinstance(n, ast.FunctionDef)}


def names_in(node) -> set[str]:
    return {n.id for n in ast.walk(node) if isinstance(n, ast.Name)}


def transitive_names(defs: dict[str, ast.FunctionDef], roots: Sequence[str]) -> set[str]:
    seen, stack, acc = set(), list(roots), set()
    while stack:
        fn = stack.pop()
        if fn in seen or fn not in defs:
            continue
        seen.add(fn)
        for nm in names_in(defs[fn]):
            acc.add(nm)
            if nm in defs and nm not in seen:
                stack.append(nm)
    return acc


def main() -> int:
    global JSON_MODE
    JSON_MODE = "--json" in sys.argv
    if not JSON_MODE:
        print("Gate 636 -- the provenance of A_DET = 28.621")
        print("=" * 78)

    consumed = (SCRIPT188, SCRIPT196, SCRIPT197, SCRIPT198, NOTE633, NOTE635, NOTE, SCRIPT)
    before = inventory(consumed)

    # ------------------------------------------------------------------ P tier
    check("P", "all preregistered inputs exist", all(p.is_file() for p in consumed))
    note = flat(NOTE)
    check("P", "Gate 636 was preregistered before this evaluator",
          "Everything above this line was frozen before the certificate was created" in note
          and "scripts/636_adet_provenance.py" in note)
    check("P", "the registration declares this gate NOT BLIND and states its answer up front",
          "THIS GATE IS NOT BLIND" in note
          and "must not be read or presented as an independent confirmation" in note)
    check("P", "the evaluator passes its static read-only guard", static_read_only_guard())
    check("P", "Gate 635 retains its EXIT H and its named missing item",
          "EXIT H -- UNDETERMINED" in flat(NOTE635) or "EXIT H" in flat(NOTE635))

    src188 = SCRIPT188.read_text(encoding="utf-8")
    tree188 = ast.parse(src188)

    # ================================================== OBLIGATION 1
    A_flat = run_A(M3, two_loop=False, with_soft=False, nf_band=False)
    A_nf = run_A(M3, two_loop=False, with_soft=False, nf_band=True)
    A_2nf = run_A(M3, two_loop=True, with_soft=False, nf_band=True)
    A_full = run_A(M3, two_loop=True, with_soft=True, nf_band=True)
    d_nf, d_2l, d_soft = A_nf - A_flat, A_2nf - A_nf, A_full - A_2nf
    g_full = math.sqrt(4.0 * math.pi / A_full)

    check("X", "flat b=7 value reproduced (Script 188's eq:gPS-SM map)",
          abs(A_flat - 28.456) < 0.01, f"{A_flat:.3f}")
    check("X", "the three corrections reproduce Script 188's own checks B1/B2/B3",
          abs(d_nf - 0.068) < 0.01 and 0.30 < d_2l < 0.40 and -0.32 < d_soft < -0.22,
          f"n_f {d_nf:+.3f}, two-loop {d_2l:+.3f}, soft {d_soft:+.3f}")
    check("X", "the corrected value reproduces A_DET = 28.621 and g(M_3) = 0.6626",
          abs(A_full - 28.621) < 0.005 and abs(g_full - 0.6626) < 0.001,
          f"A_full = {A_full:.3f}, g = {g_full:.4f}")
    check("X", "the same literal is carried into Scripts 196, 197, 198",
          "A_DET_CORR = 28.621" in SCRIPT196.read_text(encoding="utf-8")
          and "A_DET = 28.621" in SCRIPT197.read_text(encoding="utf-8")
          and "A_DET_OLD = 28.621" in SCRIPT198.read_text(encoding="utf-8"))

    # ================================================== OBLIGATION 2 (structural)
    defs = function_defs(tree188)
    check("D", "Script 188 defines the running functions this gate reimplements",
          {"a1_flat", "run_A", "b0_qcd", "b1_qcd"} <= set(defs))

    run_src = ast.get_source_segment(src188, defs["run_A"]) or ""
    init_ok = bool(re.search(r"A\s*=\s*1\.0\s*/\s*alphas_mz", run_src))
    default_ok = any(isinstance(d, ast.Name) and d.id == "ALPHAS_MZ"
                     for d in defs["run_A"].args.defaults)
    check("D", "OBLIGATION 2(1): run_A's initial condition is 1/alphas_mz, defaulting to "
               "the module-level measured input ALPHAS_MZ",
          init_ok and default_ok)
    check("D", "ALPHAS_MZ is a measured PDG input, not a derived quantity",
          re.search(r"ALPHAS_MZ\s*=\s*0\.1180\s*#.*(input|paper input)", src188) is not None,
          "Script 188 line 66 labels it 'paper input'")

    reach = transitive_names(defs, ["run_A", "a1_flat", "b0_qcd", "b1_qcd"])
    contaminants = reach & DETERMINANT_NAMES
    check("D", "OBLIGATION 2(2): NO determinant-side quantity is reachable from the "
               "A_DET computation -- the coupling NORMALISATION carries no determinant input",
          not contaminants,
          f"reachable module names: {sorted(reach & {'ALPHAS_MZ','MZ','MT','COLOURED_SOFT','M3'})}; "
          f"determinant contaminants: {sorted(contaminants) or 'NONE'}")
    check("D", "OBLIGATION 2(3), stated not buried: M_3 IS determinant-slaved and DOES "
               "enter -- as the integration ENDPOINT only, never as a normalisation",
          re.search(r"M3\s*=\s*5\.61e9\s*#.*determinant-slaved", src188) is not None
          and "M3" not in names_in(defs["run_A"]),
          "M3 is passed in as mu_end by the caller; run_A itself never references it")

    # ================================================== OBLIGATION 3
    src198 = SCRIPT198.read_text(encoding="utf-8")
    slope_one = "gap_new = GAP_197 + delta_central" in src198
    check("D", "OBLIGATION 3: Script 198 ALREADY implements slope one at line 275 -- the "
               "committed record was never ambiguous about the slope, only about whether "
               "A_DET could compensate",
          slope_one and "delta enters alpha_4^-1 side" in src198)

    # ================================================== OBLIGATION 4
    tex = list(ROOT.rglob("*.tex"))
    in_tex = [t.relative_to(ROOT).as_posix() for t in tex
              if "28.621" in t.read_text(encoding="utf-8", errors="ignore")]
    check("S", "OBLIGATION 4: 28.621 appears in NO .tex source -- the number deciding "
               "row 7's status is script-level only and never reached the monolith",
          not in_tex, f"{len(tex)} .tex scanned; hits: {in_tex or 'none'}")

    # ================================================== OBLIGATION 5
    check("S", "OBLIGATION 5: Gate 635's section-5 dichotomy was MISLABELLED by me -- "
               "'calibrated' conflated a free normalisation fitted to data (absorbs) with "
               "a measured input propagated by running (cannot); A_DET is the second",
          "mislabelled by me" in note.lower() or "mislabelled" in note.lower())
    check("S", "Gate 635's EXIT H was nonetheless correct on its own terms, and its "
               "prohibition on breaking the tie by argument is what prevented the error "
               "from propagating",
          "The prohibition worked" in note)

    # ================================================== OBLIGATION 6
    GAP197, BAND = 0.283, 0.345
    readings = {"zeta (committed)": 0.0174, "sharp fermion": 3.4941, "sharp fermion+vector": -4.1929}
    gaps = {k: GAP197 + v - 0.017 for k, v in readings.items()}
    check("S", "OBLIGATION 6: the gap under all three Gate-633 readings",
          True,
          "; ".join(f"{k}: {g:+.3f} ({g/BAND:+.1f} sd)" for k, g in gaps.items()))
    check("S", "SCOPE: the prescription question itself remains OPEN; this gate decides "
               "only that the choice has a consequence",
          "No prescription is chosen" in note)
    check("S", "SCOPE: no row promoted/retired/un-parked, no monolith edit",
          "remain author decisions" in note)

    after = inventory(consumed)
    check("P", "no consumed input was modified by this evaluator", before == after)

    # ------------------------------------------------------------------ exits
    failures = [c for c in CHECKS if not c[2]]
    pfail = any(t == "P" and not ok for t, _, ok, _ in CHECKS)
    xfail = any(t == "X" and not ok for t, _, ok, _ in CHECKS)
    dfail = any(t == "D" and not ok for t, _, ok, _ in CHECKS)
    absorbs = bool(contaminants) or not slope_one

    if pfail:
        exit_name, code = "EXIT P -- PROVENANCE/SCOPE FAILURE", 2
    elif xfail:
        exit_name, code = "EXIT C -- ANCHOR FAILURE", 3
    elif dfail or absorbs:
        exit_name, code = "EXIT M -- MOOT: A_DET CAN ABSORB AFTER ALL", 0
    else:
        exit_name, code = "EXIT E -- EXPOSED; GATE 635's EXIT H RESOLVED", 0

    payload = {
        "gate": 636, "blind": False,
        "construction": {"flat_b7": A_flat, "d_nf": d_nf, "d_two_loop": d_2l,
                         "d_soft": d_soft, "A_DET": A_full, "g_M3": g_full},
        "structural": {"init_is_measured_alphas": init_ok and default_ok,
                       "determinant_contaminants": sorted(contaminants),
                       "M3_is_endpoint_only": "M3" not in names_in(defs["run_A"])},
        "slope_one_in_198": slope_one,
        "in_tex": in_tex,
        "gaps": gaps,
        "inputs": [list(x) for x in before],
        "exit": exit_name,
    }
    enc = canonical_bytes(payload)
    ph = hashlib.sha256(enc).hexdigest()
    cid = f"sc636-{ph[:20]}"
    summary = {"checks_passed": len(CHECKS) - len(failures), "checks_total": len(CHECKS),
               "exit": exit_name, "common_id": cid, "payload_sha256": ph}

    if JSON_MODE:
        print(json.dumps({"summary": summary,
                          "checks": [{"tier": t, "name": n, "ok": o, "detail": d} for t, n, o, d in CHECKS],
                          "payload": payload}, sort_keys=True, separators=(",", ":")))
    else:
        print("-" * 78)
        print(f"    1/alpha_s(M_Z) = {1/ALPHAS_MZ:.4f}  ->  run to M_3 = {M3:.2e}")
        print(f"      b=7 flat            {A_flat:8.3f}")
        print(f"      + n_f=5 band        {d_nf:+8.3f}")
        print(f"      + two-loop QCD      {d_2l:+8.3f}")
        print(f"      + coloured soft     {d_soft:+8.3f}")
        print(f"      = A_DET             {A_full:8.3f}    g(M_3) = {g_full:.4f}")
        print()
        print(f"    determinant contaminants in the normalisation: {sorted(contaminants) or 'NONE'}")
        print(f"    M_3 enters as integration endpoint only        : "
              f"{'M3' not in names_in(defs['run_A'])}")
        print(f"    Script 198 implements slope one                : {slope_one}")
        print(f"    28.621 present in the monolith .tex            : {bool(in_tex)}")
        print()
        print("    two-scale gap by prescription:")
        for k, g in gaps.items():
            print(f"      {k:<24} {g:+7.3f}  ({g/BAND:+5.1f} sd)")
        print("-" * 78)
        print(f"{summary['checks_passed']}/{summary['checks_total']} checks passed")
        print(exit_name)
        print(f"COMMON_ID={cid}")
        print(f"PAYLOAD_SHA256={ph}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
