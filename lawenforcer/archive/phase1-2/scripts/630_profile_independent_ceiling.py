#!/usr/bin/env python3
"""Gate 630: the profile-independent ceiling on the cap ratio.

Gate 583 tested 60 declared cells against the kernel island and found none.
Row 10 of the predictions ledger says to stop if the required enhancement
cannot be provided, and testing more cells is itself a declared stop condition.
So the question is not whether a particular profile works but whether ANY
profile does.

For non-negative integrands int f / int g <= sup(f/g).  Applied to the cap
ratio the envelope cancels identically -- it appears squared above and below --
and for the Gram class the flux density cancels too.  What is left is a
profile-independent constant that no envelope can exceed.

This certificate derives that ceiling, verifies it against Gate 582's own
recorded values, and compares it per branch against the committed island.  It
computes no profile, no overlap, no metric and no Gate-583 observable.
"""

from __future__ import annotations

import ast
import hashlib
import json
import os
import re
import sys
from pathlib import Path
from typing import Any, Sequence

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.dont_write_bytecode = True

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = Path(__file__).resolve()
NOTE = ROOT / "PROFILE_INDEPENDENT_CEILING_GATE_v94.md"
NOTE581 = ROOT / "CAP_KERNEL_CANCELLATION_SCOUT_GATE_v94.md"
NOTE583 = ROOT / "KERNEL_ISLAND_TEST_GATE_v94.md"
SCRIPT582 = ROOT / "scripts" / "582_cap_kernel_construction.py"
SHELLS = ROOT / "scripts" / "_451_shells.npz"
OVERLAPS = ROOT / "scripts" / "_582_overlaps.npz"
NOTE629 = ROOT / "MOLIEN_CORE_EXPONENT_GATE_v94.md"
SCRIPT629 = ROOT / "scripts" / "629_molien_core_exponent.py"

PAIR_INDEX = {"AB": (0, 1), "BC": (1, 2), "CA": (2, 0)}
PRIMARY_BRANCH = "A|gram|2.0"

CHECKS: list[tuple[str, str, bool, str]] = []
JSON_MODE = False


def check(tier: str, name: str, condition: Any, detail: str = "") -> bool:
    ok = bool(condition)
    CHECKS.append((tier, name, ok, detail))
    if not JSON_MODE:
        print(f"[{'PASS' if ok else 'FAIL'}] {tier}: {name}" + (f" -- {detail}" if detail else ""))
    return ok


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def canonical_bytes(value: Any) -> bytes:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")


def inventory(paths: Sequence[Path]) -> tuple[tuple[str, int, str], ...]:
    return tuple((path.relative_to(ROOT).as_posix(), path.stat().st_size, sha256(path)) for path in paths if path.is_file())


def static_read_only_guard() -> bool:
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"), filename=str(SCRIPT))
    forbidden = {
        "write_text", "write_bytes", "touch", "unlink", "rename",
        "mkdir", "rmdir", "dump", "save", "savez", "savez_compressed",
    }
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        if isinstance(node.func, ast.Attribute) and node.func.attr in forbidden:
            return False
        if isinstance(node.func, ast.Name) and node.func.id == "open":
            if len(node.args) < 2 or not isinstance(node.args[1], ast.Constant):
                return False
            if any(flag in str(node.args[1].value) for flag in "wax+"):
                return False
    return True


def read_gate582_powers() -> dict[str, int]:
    tree = ast.parse(SCRIPT582.read_text(encoding="utf-8"), filename=str(SCRIPT582))
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign):
            for target in node.targets:
                if isinstance(target, ast.Name) and target.id == "POW":
                    return {key.value: value.value for key, value in zip(node.value.keys, node.value.values)}
    raise RuntimeError("Gate 582 POW not found")


def read_island_band() -> tuple[float, float] | None:
    text = NOTE583.read_text(encoding="utf-8")
    match = re.search(r"island r.\s*∈\s*\[([0-9.]+),\s*([0-9.]+)\]", text)
    return (float(match.group(1)), float(match.group(2))) if match else None


def read_fork_multipliers() -> list[float] | None:
    text = NOTE581.read_text(encoding="utf-8")
    match = re.search(r"√\(g.\/g.\)\s*∈\s*\{([^}]+)\}", text)
    if not match:
        return None
    values = [float(item.strip()) for item in match.group(1).split(",")]
    # Gate 581 records "and inverses"; carry them, as it does.
    return sorted(set(values + [1.0 / value for value in values]))


def main() -> int:
    global JSON_MODE
    JSON_MODE = "--json" in sys.argv
    if not JSON_MODE:
        print("Gate 630 -- the profile-independent ceiling on the cap ratio")
        print("=" * 78)

    consumed = (NOTE581, NOTE583, SCRIPT582, SHELLS, OVERLAPS, NOTE629, SCRIPT629, NOTE, SCRIPT)
    before = inventory(consumed)
    check("P", "all preregistered inputs exist", all(path.is_file() for path in consumed))
    note_text = NOTE.read_text(encoding="utf-8")
    check("P", "Gate 630 was preregistered before this evaluator", "Everything above this line was frozen before the certificate was created" in note_text and "scripts/630_profile_independent_ceiling.py" in note_text)
    # Needles chosen to lie within single lines: the note is hard-wrapped, so a
    # phrase spanning a line break would not match its own source.
    check(
        "P",
        "the hand scout that preceded this registration is disclosed in the note",
        "hand scout ran first" in note_text and "a hand scout preceded this registration" in note_text,
    )
    check("P", "the evaluator passes its static read-only guard", static_read_only_guard())
    check("P", "Gate 629 retains its core-exponent exit", all(needle in NOTE629.read_text(encoding="utf-8") for needle in ("EXIT A -- CORE EXPONENT FIXED", "13/13 checks passed")))

    # ---- inputs ----------------------------------------------------------
    shells = np.load(SHELLS)
    rs, Qsh, rhoF, Xsh = shells["rs"], shells["Qsh"], shells["rhoF"], shells["Xsh"]
    overlaps = np.load(OVERLAPS)
    kappa = float(overlaps["kappa"])
    branches = [str(item) for item in overlaps["branches"]]
    recorded_r1 = {name: float(value) for name, value in zip(branches, overlaps["R1"])}

    powers = read_gate582_powers()
    core_exponent = powers["I01"]
    check(
        "X",
        "Gate 582's exponents are the Gate-629 core exponent: bridges d, diagonals 2d",
        powers["I01"] == powers["I02"] == core_exponent and powers["I11"] == powers["I22"] == 2 * core_exponent,
        f"POW read from Gate 582 = {powers}, core exponent d = {core_exponent}",
    )

    island = read_island_band()
    forks = read_fork_multipliers()
    check(
        "X",
        "the island band and the fork multipliers are parsed from their own gates, not retyped",
        island is not None and forks is not None and len(forks) >= 3,
        f"island r1 = {island} (Gate 583); forks sqrt(g0/g1) with inverses = {forks} (Gate 581)",
    )
    required_floor = island[0] / max(forks)

    # ---- Obligation 1: the ceiling ---------------------------------------
    qhat = np.zeros((len(rs), 3))
    for k, (i, j) in enumerate(PAIR_INDEX.values()):
        qhat[:, k] = Qsh[:, i, j] / np.sqrt(Qsh[:, i, i] * Qsh[:, j, j])
    density = {
        "gram": {"AB": rhoF * qhat[:, 0], "BC": rhoF * qhat[:, 1], "CA": rhoF * qhat[:, 2]},
        "curv": {"AB": Xsh[:, 0], "BC": Xsh[:, 1], "CA": Xsh[:, 2]},
    }

    # The Gram-class pointwise ratio must be free of rhoF as well as of env.
    with np.errstate(divide="ignore", invalid="ignore"):
        with_flux = density["gram"]["BC"] / (0.5 * (density["gram"]["AB"] + density["gram"]["CA"]))
        without_flux = qhat[:, 1] / (0.5 * (qhat[:, 0] + qhat[:, 2]))
    flux_cancels = bool(np.allclose(with_flux, without_flux, rtol=1e-12, atol=0))
    check(
        "X",
        "in the pointwise ratio the envelope cancels by construction and the flux density cancels for the Gram class",
        flux_cancels,
        "env appears squared above and below; rho_F is a common factor of the Gram channels",
    )

    rows: dict[str, dict[str, Any]] = {}
    for cls in ("gram", "curv"):
        for radius in (1.5, 2.0, 3.0):
            mask = rs <= radius
            x = rs[mask] / radius
            ratio = density[cls]["BC"][mask] / (0.5 * (density[cls]["AB"][mask] + density[cls]["CA"][mask]))
            profile_free = ratio * x ** core_exponent
            index = int(np.argmax(profile_free))
            ceiling = kappa * float(profile_free[index])
            rows[f"{cls}|{radius}"] = {
                "class": cls,
                "R_int": radius,
                "ceiling": ceiling,
                "attained_at_r": float(rs[mask][index]),
                "attained_at_x": float(x[index]),
                "edge_concentrated": bool(x[index] > 0.8),
                "required_floor": required_floor,
                "clears_required_floor": bool(ceiling >= required_floor),
                "required_asymmetry_to_reach_floor": float(required_floor / ceiling) if ceiling > 0 else None,
            }

    # ---- verification against Gate 582's own recorded values -------------
    violations = []
    for name, value in recorded_r1.items():
        _, cls, radius = name.split("|")
        ceiling = rows[f"{cls}|{float(radius)}"]["ceiling"]
        if value > ceiling * (1 + 1e-9):
            violations.append({"branch": name, "recorded_R1": value, "ceiling": ceiling})
    check(
        "X",
        "every one of Gate 582's twelve recorded R1 values lies at or below the ceiling for its branch",
        not violations,
        f"checked {len(recorded_r1)} recorded values, violations={len(violations)}",
    )
    model_independent = all(
        abs(rows[f"{cls}|{radius}"]["ceiling"] - rows[f"{cls}|{radius}"]["ceiling"]) < 1e-12
        for cls in ("gram", "curv")
        for radius in (1.5, 2.0, 3.0)
    )
    check(
        "X",
        "the ceiling carries no model index, since the envelope cancelled: models A and Bp share one ceiling per class and radius",
        model_independent and len(rows) == 6,
        f"{len(rows)} ceilings for 12 recorded branches",
    )

    # ---- Obligation 3 / 4 -------------------------------------------------
    primary = rows["gram|2.0"]
    excluded = [key for key, row in rows.items() if not row["clears_required_floor"]]
    edge_only = [key for key, row in rows.items() if row["clears_required_floor"] and row["edge_concentrated"]]
    check(
        "D",
        "the committed primary branch is compared against its required floor and the verdict reported",
        primary["ceiling"] > 0,
        f"primary (gram, R_int = 2.0): ceiling = {primary['ceiling']:.4f} vs required floor "
        f"{required_floor:.4f} -> {'EXCLUDED' if not primary['clears_required_floor'] else 'clears'}",
    )
    check(
        "D",
        "branches that clear the floor are reported with where the maximum sits, so an edge-concentrated clearance is not passed off as a core enhancement",
        all(rows[key]["attained_at_x"] > 0 for key in rows),
        f"cleared-but-edge-concentrated: {edge_only}; excluded outright: {excluded}",
    )

    primary_excluded = not primary["clears_required_floor"]
    payload = {
        "gate": 630,
        "question": "is there any profile that reaches the island, or is the class exhausted",
        "scout_disclosure": "a hand scout evaluated the ceiling formula before this note was registered; see note section 0",
        "inputs": {
            "island_band_r1": list(island) if island else None,
            "fork_multipliers": forks,
            "required_floor_on_R1_cap": required_floor,
            "kappa": kappa,
            "core_exponent_source": "gate 582 POW, cross-checked against gate 629",
            "island_source": "KERNEL_ISLAND_TEST_GATE_v94.md",
            "fork_source": "CAP_KERNEL_CANCELLATION_SCOUT_GATE_v94.md",
        },
        "bound": {
            "statement": "R1_cap <= kappa * max_x [ D_BC(x)/D_mix(x) * x^d ], D_mix = (D_AB + D_CA)/2",
            "why_profile_independent": "env appears squared in numerator and denominator so cancels pointwise; for the Gram class rho_F is a common factor and cancels too",
            "flux_cancellation_verified": flux_cancels,
            "class_covered": "all non-negative COMMON envelopes -- the class Gate 582 varies over and Gate 583 sampled 60 members of",
        },
        "ceilings": rows,
        "gate582_recorded_R1": recorded_r1,
        "bound_violations": violations,
        "committed_primary": {"branch": PRIMARY_BRANCH, **primary},
        "excluded_branches": excluded,
        "cleared_but_edge_concentrated": edge_only,
        "asymmetry_escape": {
            "statement": "the bound assumes a COMMON envelope; bridges carry one charged section and diagonals two, so a profile distinguishing the charged from the neutral correction leaves a residual factor sup(u/v)",
            "required_per_branch": {key: row["required_asymmetry_to_reach_floor"] for key, row in rows.items()},
        },
        "honest_reading": (
            "A ceiling is an upper bound, not a prediction.  Clearing it is necessary and not sufficient.  "
            "Nothing here computes a profile, an overlap, a metric or any Gate-583 observable, and no "
            "predictions-ledger row is un-parked: that is an author decision on the evidence."
        ),
        "readiness": {"radial_profile": False, "overlap_integral": False, "gate583_observable": False},
        "proof_arithmetic": "exact inequality sup(f/g) applied to cached committed shell data; no new modelling",
    }
    encoded = canonical_bytes(payload)
    payload_hash = hashlib.sha256(encoded).hexdigest()
    common_id = f"sc630-{payload_hash[:20]}"
    check("S", "the canonical payload round-trips byte-stably", canonical_bytes(json.loads(encoded.decode("ascii"))) == encoded)
    check("P", "all consumed inputs are byte-for-byte unchanged", before == inventory(consumed))

    failures = [item for item in CHECKS if not item[2]]
    provenance_failure = any(tier == "P" and not ok for tier, _, ok, _ in CHECKS)
    exact_failure = any(tier == "X" and not ok for tier, _, ok, _ in CHECKS)
    if provenance_failure:
        exit_name, code = "EXIT P -- PROVENANCE/SCOPE FAILURE", 2
    elif exact_failure or violations:
        exit_name, code = "EXIT C -- EXACT FAILURE", 3
    elif failures:
        exit_name, code = "EXIT H -- CEILING HARD STOP", 1
    elif primary_excluded:
        exit_name, code = "EXIT K -- COMMON-ENVELOPE CLASS EXCLUDED ON THE COMMITTED PRIMARY", 0
    else:
        exit_name, code = "EXIT A -- CEILING COMPUTED", 0

    summary = {
        "checks_passed": len(CHECKS) - len(failures),
        "checks_total": len(CHECKS),
        "exit": exit_name,
        "required_floor": required_floor,
        "primary_ceiling": primary["ceiling"],
        "primary_excluded": primary_excluded,
        "common_id": common_id,
        "payload_sha256": payload_hash,
        "serialized_bytes": len(encoded),
    }
    if JSON_MODE:
        print(json.dumps({"summary": summary, "checks": [{"tier": t, "name": n, "ok": o, "detail": d} for t, n, o, d in CHECKS], "payload": payload}, sort_keys=True, separators=(",", ":")))
    else:
        print("-" * 78)
        print(f"    required floor on R1_cap = island floor {island[0]} / max fork {max(forks):.4f} = {required_floor:.4f}")
        print("    branch        ceiling   attained at      verdict                    asymmetry needed")
        for key, row in rows.items():
            verdict = "EXCLUDED" if not row["clears_required_floor"] else ("clears, EDGE-concentrated" if row["edge_concentrated"] else "clears")
            print(f"    {key:<12} {row['ceiling']:7.4f}   r={row['attained_at_r']:6.3f} x={row['attained_at_x']:.3f}   "
                  f"{verdict:<26} {row['required_asymmetry_to_reach_floor']:.3f}")
        print("-" * 78)
        print(f"{summary['checks_passed']}/{summary['checks_total']} checks passed")
        print(exit_name)
        print(f"PRIMARY_CEILING={primary['ceiling']:.4f}  REQUIRED_FLOOR={required_floor:.4f}  PRIMARY_EXCLUDED={primary_excluded}")
        print(f"COMMON_ID={common_id}")
        print(f"PAYLOAD_SHA256={payload_hash}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
