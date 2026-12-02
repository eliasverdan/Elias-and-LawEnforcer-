#!/usr/bin/env python3
"""Gate 631: the admissible-envelope ceiling.

Gate 630's supremum is taken over ALL non-negative envelopes, and every branch
that cleared the required floor did so with all its weight at the cap edge and
none in the core.  Gate 629 fixed the core behaviour as x^4, and a boundary
shell is not a mode, so that supremum is loose.

This certificate constrains the envelope by a single declared parameter -- the
factor C by which it may vary across the domain -- derives the constrained
supremum exactly as a maximum over threshold sets, and reports the whole curve
plus the critical concentration per branch.  C is declared, not derived, so the
deliverable is a family of conditional bounds and the reader picks C.

It computes no profile, no overlap, no metric and no Gate-583 observable.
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
NOTE = ROOT / "ADMISSIBLE_ENVELOPE_CEILING_GATE_v94.md"
NOTE581 = ROOT / "CAP_KERNEL_CANCELLATION_SCOUT_GATE_v94.md"
NOTE583 = ROOT / "KERNEL_ISLAND_TEST_GATE_v94.md"
SCRIPT582 = ROOT / "scripts" / "582_cap_kernel_construction.py"
SHELLS = ROOT / "scripts" / "_451_shells.npz"
OVERLAPS = ROOT / "scripts" / "_582_overlaps.npz"
NOTE629 = ROOT / "MOLIEN_CORE_EXPONENT_GATE_v94.md"
NOTE630 = ROOT / "PROFILE_INDEPENDENT_CEILING_GATE_v94.md"
SCRIPT630 = ROOT / "scripts" / "630_profile_independent_ceiling.py"

PAIR_INDEX = {"AB": (0, 1), "BC": (1, 2), "CA": (2, 0)}
C_LADDER = (1.0, 1.5, 2.0, 3.0, 5.0, 10.0, 30.0, 100.0, 1000.0)
ANCHOR_TOL = 1e-9
PRIMARY = "gram|2.0"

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


def constrained_supremum(a: np.ndarray, b: np.ndarray, kappa: float, concentration: float) -> tuple[float, int]:
    """Max of kappa*sum(a w)/sum(b w) over w_i in [m, M] with M/m = C^2.

    Linear-fractional in w, so the maximum sits at a vertex, and the optimal
    vertex is a superlevel set of a/b.  Sorting by that ratio, every candidate
    vertex is a suffix of the sorted order, so the maximum over all N+1
    threshold sets is exact.  Only M/m enters.
    """

    low, high = 1.0, concentration ** 2
    order = np.argsort(a / b)
    a_sorted, b_sorted = a[order], b[order]
    suffix_a = np.concatenate([np.cumsum(a_sorted[::-1])[::-1], [0.0]])
    suffix_b = np.concatenate([np.cumsum(b_sorted[::-1])[::-1], [0.0]])
    total_a, total_b = a_sorted.sum(), b_sorted.sum()
    best, best_k = -np.inf, -1
    for k in range(len(a_sorted) + 1):
        numerator = high * suffix_a[k] + low * (total_a - suffix_a[k])
        denominator = high * suffix_b[k] + low * (total_b - suffix_b[k])
        if denominator <= 0:
            continue
        value = kappa * numerator / denominator
        if value > best:
            best, best_k = value, k
    return float(best), int(best_k)


def main() -> int:
    global JSON_MODE
    JSON_MODE = "--json" in sys.argv
    if not JSON_MODE:
        print("Gate 631 -- the admissible-envelope ceiling")
        print("=" * 78)

    consumed = (NOTE581, NOTE583, SCRIPT582, SHELLS, OVERLAPS, NOTE629, NOTE630, SCRIPT630, NOTE, SCRIPT)
    before = inventory(consumed)
    check("P", "all preregistered inputs exist", all(path.is_file() for path in consumed))
    note_text = NOTE.read_text(encoding="utf-8")
    check("P", "Gate 631 was preregistered before this evaluator", "Everything above this line was frozen before the certificate was created" in note_text and "scripts/631_admissible_envelope_ceiling.py" in note_text)
    check("P", "this gate records that it was registered blind, unlike Gate 630", "No scout preceded this registration" in note_text)
    check("P", "the evaluator passes its static read-only guard", static_read_only_guard())
    check("P", "Gates 629 and 630 retain their exits", "EXIT A -- CORE EXPONENT FIXED" in NOTE629.read_text(encoding="utf-8") and "EXIT K -- COMMON-ENVELOPE CLASS EXCLUDED ON THE COMMITTED PRIMARY" in NOTE630.read_text(encoding="utf-8"))

    gate630 = __import__("importlib.util", fromlist=["util"])
    spec = gate630.spec_from_file_location("gate630_for_gate631", SCRIPT630)
    module = gate630.module_from_spec(spec)
    sys.modules["gate630_for_gate631"] = module
    spec.loader.exec_module(module)

    shells = np.load(SHELLS)
    rs, Qsh, rhoF, Xsh = shells["rs"], shells["Qsh"], shells["rhoF"], shells["Xsh"]
    overlaps = np.load(OVERLAPS)
    kappa = float(overlaps["kappa"])
    recorded = {str(name): float(value) for name, value in zip(overlaps["branches"], overlaps["R1"])}

    powers = read_gate582_powers()
    exponent = powers["I01"]
    island = module.read_island_band()
    forks = module.read_fork_multipliers()
    required_floor = island[0] / max(forks)
    check(
        "X",
        "the required floor is recomputed here and agrees with Gate 630",
        island is not None and forks is not None and abs(required_floor - 0.6191) < 5e-4,
        f"island {island} / max fork {max(forks):.4f} = {required_floor:.4f}",
    )

    qhat = np.zeros((len(rs), 3))
    for k, (i, j) in enumerate(PAIR_INDEX.values()):
        qhat[:, k] = Qsh[:, i, j] / np.sqrt(Qsh[:, i, i] * Qsh[:, j, j])
    density = {
        "gram": {"AB": rhoF * qhat[:, 0], "BC": rhoF * qhat[:, 1], "CA": rhoF * qhat[:, 2]},
        "curv": {"AB": Xsh[:, 0], "BC": Xsh[:, 1], "CA": Xsh[:, 2]},
    }

    curves: dict[str, dict[str, Any]] = {}
    anchor_one: list[dict[str, Any]] = []
    anchor_inf: list[dict[str, Any]] = []
    for cls in ("gram", "curv"):
        for radius in (1.5, 2.0, 3.0):
            mask = rs <= radius
            x = rs[mask] / radius
            a = density[cls]["BC"][mask] * x ** (2 * exponent)
            b = 0.5 * (density[cls]["AB"][mask] + density[cls]["CA"][mask]) * x ** exponent
            values = {}
            for concentration in C_LADDER:
                value, _ = constrained_supremum(a, b, kappa, concentration)
                values[concentration] = value

            # anchor 1: C = 1 must reproduce Gate 582's model-A recorded value
            recorded_key = f"A|{cls}|{radius}"
            anchor_one.append(
                {
                    "branch": f"{cls}|{radius}",
                    "C1_value": values[1.0],
                    "gate582_model_A": recorded.get(recorded_key),
                    "agrees": abs(values[1.0] - recorded.get(recorded_key, np.nan)) < ANCHOR_TOL,
                }
            )
            # anchor 2: never exceed Gate 630's unconstrained ceiling
            unconstrained = kappa * float(
                np.max(density[cls]["BC"][mask] / (0.5 * (density[cls]["AB"][mask] + density[cls]["CA"][mask])) * x ** exponent)
            )
            anchor_inf.append(
                {
                    "branch": f"{cls}|{radius}",
                    "largest_C_value": values[C_LADDER[-1]],
                    "unconstrained_ceiling": unconstrained,
                    "within": values[C_LADDER[-1]] <= unconstrained * (1 + 1e-9),
                    "approaches": abs(values[C_LADDER[-1]] - unconstrained) < 0.02 * unconstrained,
                }
            )

            critical = next((c for c in C_LADDER if values[c] >= required_floor), None)
            curves[f"{cls}|{radius}"] = {
                "class": cls,
                "R_int": radius,
                "curve": {str(c): values[c] for c in C_LADDER},
                "unconstrained_ceiling": unconstrained,
                "critical_C": critical,
                "reaches_floor_on_ladder": critical is not None,
            }

    check(
        "X",
        "anchor 1: at C = 1 the constrained supremum reproduces Gate 582's own model-A value for every branch",
        all(row["agrees"] for row in anchor_one),
        f"tolerance {ANCHOR_TOL}; " + ", ".join(f"{row['branch']}:{row['C1_value']:.4f} vs {row['gate582_model_A']:.4f}" for row in anchor_one[:3]) + ", ...",
    )
    check(
        "X",
        "anchor 2: no constrained value exceeds Gate 630's unconstrained ceiling, and the largest C approaches it",
        all(row["within"] for row in anchor_inf) and all(row["approaches"] for row in anchor_inf),
        ", ".join(f"{row['branch']}:{row['largest_C_value']:.4f}<={row['unconstrained_ceiling']:.4f}" for row in anchor_inf[:3]) + ", ...",
    )
    primary = curves[PRIMARY]
    check(
        "X",
        "the committed primary stays below the floor at every C, consistent with Gate 630 excluding it outright",
        primary["critical_C"] is None,
        f"primary ceiling {primary['unconstrained_ceiling']:.4f} < floor {required_floor:.4f}, so no concentration helps",
    )

    reaching = [key for key, row in curves.items() if row["reaches_floor_on_ladder"]]
    check(
        "D",
        "the critical concentration is reported per branch, with C declared rather than chosen",
        len(curves) == 6,
        "critical C: " + ", ".join(f"{key}={row['critical_C']}" for key, row in curves.items()),
    )

    payload = {
        "gate": 631,
        "question": "how much must the envelope vary across the cap for a branch to reach the island",
        "registered_blind": True,
        "admissibility_parameter": {
            "definition": "C = max(env)/min(env) across the integration domain",
            "status": "DECLARED, not derived; the deliverable is the curve and the reader supplies C",
            "C_equals_one": "constant envelope, exactly Gate 582 model A",
            "C_to_infinity": "Gate 630's unconstrained supremum",
        },
        "derivation": "linear-fractional in the weights, so the max sits at a vertex; the optimal vertex is a superlevel set of a/b, so the max over all N+1 threshold sets is exact and only M/m enters",
        "required_floor": required_floor,
        "ladder": list(C_LADDER),
        "curves": curves,
        "anchor_C_equals_one": anchor_one,
        "anchor_large_C": anchor_inf,
        "branches_reaching_floor_on_ladder": reaching,
        "honest_reading": (
            "C is declared, so these are a FAMILY OF CONDITIONAL BOUNDS, not one derived number.  A large "
            "critical C is evidence and not proof: it says the branch survives only on a strongly varying "
            "envelope.  Nothing here computes a profile, an overlap, a metric or a Gate-583 observable, and "
            "NO predictions-ledger row is un-parked or retired -- that remains an author decision."
        ),
        "arithmetic": "floating point on the cached committed shell data, as in Gates 582, 583 and 630; not exact rationals",
        "readiness": {"radial_profile": False, "overlap_integral": False, "gate583_observable": False},
    }
    encoded = canonical_bytes(payload)
    payload_hash = hashlib.sha256(encoded).hexdigest()
    common_id = f"sc631-{payload_hash[:20]}"
    check("S", "the canonical payload round-trips byte-stably", canonical_bytes(json.loads(encoded.decode("ascii"))) == encoded)
    check("P", "all consumed inputs are byte-for-byte unchanged", before == inventory(consumed))

    failures = [item for item in CHECKS if not item[2]]
    provenance_failure = any(tier == "P" and not ok for tier, _, ok, _ in CHECKS)
    exact_failure = any(tier == "X" and not ok for tier, _, ok, _ in CHECKS)
    if provenance_failure:
        exit_name, code = "EXIT P -- PROVENANCE/SCOPE FAILURE", 2
    elif exact_failure:
        exit_name, code = "EXIT C -- ANCHOR FAILURE", 3
    elif failures:
        exit_name, code = "EXIT H -- CURVE HARD STOP", 1
    elif not reaching:
        exit_name, code = "EXIT K -- ALL BRANCHES EXCLUDED ON THE LADDER", 0
    else:
        exit_name, code = "EXIT A -- CEILING CURVE COMPUTED", 0

    summary = {
        "checks_passed": len(CHECKS) - len(failures),
        "checks_total": len(CHECKS),
        "exit": exit_name,
        "required_floor": required_floor,
        "critical_C": {key: row["critical_C"] for key, row in curves.items()},
        "common_id": common_id,
        "payload_sha256": payload_hash,
        "serialized_bytes": len(encoded),
    }
    if JSON_MODE:
        print(json.dumps({"summary": summary, "checks": [{"tier": t, "name": n, "ok": o, "detail": d} for t, n, o, d in CHECKS], "payload": payload}, sort_keys=True, separators=(",", ":")))
    else:
        print("-" * 78)
        header = "    branch     " + "".join(f"{c:>8g}" for c in C_LADDER) + "   critical C"
        print(f"    required floor on R1_cap = {required_floor:.4f}")
        print(header)
        for key, row in curves.items():
            line = "".join(f"{row['curve'][str(c)]:8.4f}" for c in C_LADDER)
            crit = row["critical_C"] if row["critical_C"] is not None else "none"
            print(f"    {key:<11}{line}   {crit}")
        print("-" * 78)
        print(f"{summary['checks_passed']}/{summary['checks_total']} checks passed")
        print(exit_name)
        print(f"COMMON_ID={common_id}")
        print(f"PAYLOAD_SHA256={payload_hash}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
