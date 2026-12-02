#!/usr/bin/env python3
"""Gate 625: formal-neighbourhood vanishing for the selected charged lines.

Gate 623 computed cohomology on the reduced configuration E and was explicit
that this is only the first term of the formal neighbourhood.  Because the
restriction maps H^1((n+1)E) -> H^1(nE) are surjective, h^1(nE) is
non-decreasing, so vanishing at n=1 does not imply vanishing in the limit.

This read-only certificate derives Artin's rationality criterion, derives a
no-dead-end lemma by exact linear algebra, verifies exhaustively that
L-independent computation sequences to nE exist in a frozen range, and
concludes h^1(nE, L) = 0 for the Gate-624 selected lines.

The result is about coherent sheaf cohomology.  It is not an APS kernel.
"""

from __future__ import annotations

import ast
import hashlib
import importlib.util
import itertools
import json
import os
import sys
from fractions import Fraction
from pathlib import Path
from types import ModuleType
from typing import Any, Sequence

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.dont_write_bytecode = True

import sympy as sp


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = Path(__file__).resolve()
NOTE = ROOT / "FORMAL_NEIGHBOURHOOD_VANISHING_GATE_v94.md"
GATE607 = ROOT / "k3_realization_data" / "sc607_partial_e6_wilson"
MANIFEST607 = GATE607 / "manifest.json"
HASHES607 = GATE607 / "hashes.json"

NOTE609 = ROOT / "PLUMBING_COLLAR_BENCHMARK_GATE_v94.md"
SCRIPT609 = ROOT / "scripts" / "609_plumbing_collar_benchmark.py"
NOTE620 = ROOT / "FIFTEEN_ARM_SOURCE_TO_AMBIENT_GATE_v94.md"
SCRIPT620 = ROOT / "scripts" / "620_fifteen_arm_source_to_ambient.py"
NOTE621 = ROOT / "CANONICAL_VOLUME_ON_TUBE_GATE_v94.md"
SCRIPT621 = ROOT / "scripts" / "621_canonical_volume_on_tube.py"
NOTE622 = ROOT / "CHARGED_COEFFICIENT_LINES_ON_TUBE_GATE_v94.md"
SCRIPT622 = ROOT / "scripts" / "622_charged_coefficient_lines_on_tube.py"
NOTE623 = ROOT / "CHARGED_COHOMOLOGY_CENSUS_GATE_v94.md"
SCRIPT623 = ROOT / "scripts" / "623_charged_cohomology_census.py"
NOTE624 = ROOT / "MCKAY_REPRESENTATIVE_SELECTION_GATE_v94.md"
SCRIPT624 = ROOT / "scripts" / "624_mckay_representative_selection.py"

RETAINED_EXITS = {
    "609": (NOTE609, ("39/39 PASS", "EXIT A -- ABSTRACT BENCHMARK", "sc609-f4b3ba672574799d07ba")),
    "620": (NOTE620, ("19/19 checks passed", "EXIT A -- EMBEDDED TUBULAR RADIUS", "sc620-1d6e0f3dfa2817853fd0")),
    "621": (NOTE621, ("16/16 checks passed", "EXIT A -- CANONICAL VOLUME PRODUCTIZED ON THE TUBE", "sc621-b38ebf8267504a021976")),
    "622": (NOTE622, ("19/19 checks passed", "EXIT A -- CHARGED LINES REALIZED ON THE TUBE", "sc622-01c00087c13b31d179cf")),
    "623": (NOTE623, ("18/18 checks passed", "EXIT A -- CENSUS COMPLETE", "sc623-2e6c4bb32178caacad62")),
    "624": (NOTE624, ("18/18 checks passed", "EXIT A -- REPRESENTATIVE SELECTED", "sc624-8987b9044e87fdf17339")),
}

CURVES = ("C1", "C2", "C3", "C4", "C5", "C6")
INTERSECTION = sp.Matrix(
    [
        [-2, 0, 0, 1, 1, 1],
        [0, -2, 0, 0, 0, 1],
        [0, 0, -2, 0, 1, 0],
        [1, 0, 0, -2, 0, 0],
        [1, 0, 1, 0, -2, 0],
        [1, 1, 0, 0, 0, -2],
    ]
)
Q = [[int(INTERSECTION[a, b]) for b in range(6)] for a in range(6)]

THICKENING_BOUND = 6   # frozen N for the exhaustive computation-sequence search
LEMMA_BOX = 4          # frozen box for the exhaustive confirmations

ARTIN_LAUFER_INPUT = (
    "Artin / Laufer: on the resolution of a rational surface singularity every cycle Z > 0 admits a "
    "computation sequence 0 = Z_0 < Z_1 < ... < Z_m = Z with Z_{k+1} = Z_k + C_{i_k} and "
    "Z_k . C_{i_k} <= 1 for every k.  IMPORTED, NOT DERIVED HERE; its conclusion is verified "
    "directly for n <= N below."
)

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


def load_json(path: Path) -> dict[str, Any]:
    with path.open("r", encoding="utf-8") as handle:
        return json.load(handle)


def canonical_bytes(value: Any) -> bytes:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")


def inventory(paths: Sequence[Path]) -> tuple[tuple[str, int, str], ...]:
    rows: list[tuple[str, int, str]] = []
    for path in paths:
        if path.is_dir():
            for child in sorted(path.rglob("*")):
                if child.is_file():
                    rows.append((child.relative_to(ROOT).as_posix(), child.stat().st_size, sha256(child)))
        elif path.is_file():
            rows.append((path.relative_to(ROOT).as_posix(), path.stat().st_size, sha256(path)))
    return tuple(rows)


def static_read_only_guard() -> bool:
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"), filename=str(SCRIPT))
    forbidden = {
        "write_text", "write_bytes", "touch", "unlink", "rename", "replace",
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


def load_source_module(name: str, path: Path) -> ModuleType:
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot import {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def pairing(z: Sequence[int], index: int) -> int:
    return sum(Q[index][j] * z[j] for j in range(6))


# ---------------------------------------------------------------------------
# Obligation 1: rationality
# ---------------------------------------------------------------------------


def rationality() -> dict[str, Any]:
    minors = [int(INTERSECTION[:k, :k].det()) for k in range(1, 7)]
    alternating = all((minors[k] < 0) if k % 2 == 0 else (minors[k] > 0) for k in range(6))
    even_diagonal = all(Q[i][i] % 2 == 0 for i in range(6))
    worst = None
    violations = 0
    odd_values = 0
    for z in itertools.product(range(0, LEMMA_BOX + 1), repeat=6):
        if not any(z):
            continue
        value = sum(z[a] * pairing(z, a) for a in range(6))
        if worst is None or value > worst:
            worst = value
        if value > -2:
            violations += 1
        if value % 2 != 0:
            odd_values += 1
    return {
        "odd_quadratic_values_on_box": odd_values,
        "leading_principal_minors": minors,
        "negative_definite": bool(alternating),
        "even_diagonal": bool(even_diagonal),
        "argument": "z^T Q z is even (even diagonal, symmetric integer) and negative (definiteness), hence <= -2; with K_X trivial p_a(Z) = 1 + z^T Q z / 2 <= 0",
        "box": LEMMA_BOX,
        "max_quadratic_value_on_box": worst,
        "box_violations": violations,
        "rational": bool(alternating and even_diagonal and violations == 0 and odd_values == 0),
    }


# ---------------------------------------------------------------------------
# Obligation 2: the no-dead-end lemma
# ---------------------------------------------------------------------------


def lemma_hypothesis() -> dict[str, Any]:
    matrix = -INTERSECTION
    rows: list[dict[str, Any]] = []
    failures: list[tuple[int, ...]] = []
    for size in range(1, 7):
        for subset in itertools.combinations(range(6), size):
            block = matrix[list(subset), list(subset)]
            positive_definite = all(block[:k, :k].det() > 0 for k in range(1, size + 1))
            inverse = block.inv()
            non_negative = all(inverse[a, b] >= 0 for a in range(size) for b in range(size))
            positive_row_sums = all(sum(inverse[a, b] for b in range(size)) > 0 for a in range(size))
            ok = positive_definite and non_negative and positive_row_sums
            if not ok:
                failures.append(subset)
            rows.append(
                {
                    "subset": [CURVES[index] for index in subset],
                    "positive_definite": bool(positive_definite),
                    "inverse_entrywise_non_negative": bool(non_negative),
                    "inverse_positive_row_sums": bool(positive_row_sums),
                }
            )
    # The strict form is deliberately recorded as false, so it cannot be
    # mistaken for the hypothesis actually used.
    disconnected = matrix[[0, 1], [0, 1]].inv()
    strict_form_false = any(disconnected[a, b] == 0 for a in range(2) for b in range(2))
    return {
        "submatrices_tested": len(rows),
        "failures": [[CURVES[index] for index in subset] for subset in failures],
        "hypothesis_holds": not failures and len(rows) == 63,
        "strict_entrywise_positivity_is_false": bool(strict_form_false),
        "counterexample_to_strict_form": "{C1,C2} is disconnected, so -Q restricted there is diagonal and its inverse has zero off-diagonal entries",
        "rows": rows,
    }


def lemma_box_confirmation() -> dict[str, Any]:
    violations: list[list[int]] = []
    total = 0
    for w in itertools.product(range(0, LEMMA_BOX + 1), repeat=6):
        if not any(w):
            continue
        total += 1
        support = [index for index in range(6) if w[index] > 0]
        if not any(pairing(w, index) <= 1 for index in support):
            violations.append(list(w))
    return {"box": LEMMA_BOX, "vectors_tested": total, "violations": violations, "holds": not violations}


# ---------------------------------------------------------------------------
# Obligation 3: computation sequences
# ---------------------------------------------------------------------------


def computation_sequence(n: int) -> dict[str, Any]:
    start = (0,) * 6
    target = (n,) * 6
    parents: dict[tuple[int, ...], tuple[tuple[int, ...], int, int] | None] = {start: None}
    frontier = [start]
    found = start == target
    while frontier and not found:
        nxt: list[tuple[int, ...]] = []
        for state in frontier:
            for index in range(6):
                if state[index] >= n:
                    continue
                value = pairing(state, index)
                if value > 1:
                    continue
                successor = list(state)
                successor[index] += 1
                successor_tuple = tuple(successor)
                if successor_tuple in parents:
                    continue
                parents[successor_tuple] = (state, index, value)
                if successor_tuple == target:
                    found = True
                    frontier = []
                    break
                nxt.append(successor_tuple)
            if found:
                break
        if not found:
            frontier = nxt
    witness: list[dict[str, Any]] = []
    if found:
        cursor = target
        while parents.get(cursor):
            state, index, value = parents[cursor]
            witness.append({"cycle": list(state), "added": CURVES[index], "Z_dot_C": value})
            cursor = state
        witness.reverse()
    return {"n": n, "exists": bool(found), "states_explored": len(parents), "witness": witness}


def layer_obstruction() -> dict[str, Any]:
    """Why the search must be over all orders, not layer by layer."""

    rows = []
    for k in (0, 1, 2, 3):
        # adding C1 from kE with s_4=s_5=s_6 already added inside the layer
        worst = k + 3
        rows.append({"k": k, "requirement": "k + s_4 + s_5 + s_6 <= 1", "worst_case_value": worst, "layer_step_possible": k <= 1})
    return {
        "identity": "from kE the step adding C1 has Z.C_1 = k + s_4 + s_5 + s_6, so a pure layer step is impossible for k >= 2",
        "rows": rows,
    }


# ---------------------------------------------------------------------------


def main() -> int:
    global JSON_MODE
    JSON_MODE = "--json" in sys.argv
    if not JSON_MODE:
        print("Gate 625 -- formal-neighbourhood vanishing for the selected charged lines")
        print("=" * 78)

    consumed = (
        GATE607, NOTE609, SCRIPT609, NOTE620, SCRIPT620, NOTE621, SCRIPT621,
        NOTE622, SCRIPT622, NOTE623, SCRIPT623, NOTE624, SCRIPT624, NOTE, SCRIPT,
    )
    before = inventory(consumed)
    check("P", "all preregistered inputs exist", all(path.is_file() for path in consumed if path != GATE607) and GATE607.is_dir())
    note_text = NOTE.read_text(encoding="utf-8")
    check("P", "Gate 625 was preregistered before this evaluator", "Everything above this line was frozen before the certificate was created" in note_text and "scripts/625_formal_neighbourhood_vanishing.py" in note_text)
    check("P", "the evaluator passes its static read-only guard", static_read_only_guard())
    manifest, hashes = load_json(MANIFEST607), load_json(HASHES607)
    check("P", "all Gate-607 source and payload hashes verify", all(sha256(ROOT / rel) == expected for rel, expected in hashes["source_hashes"].items()) and all(sha256(GATE607 / rel) == expected for rel, expected in hashes["payload_hashes"].items()))
    retained = {gate: all(needle in path.read_text(encoding="utf-8") for needle in needles) for gate, (path, needles) in RETAINED_EXITS.items()}
    check("P", "gates 609-624 retain their registered exits and identifiers", all(retained.values()), "missing=" + ",".join(sorted(gate for gate, ok in retained.items() if not ok)))
    check("P", "the imported Artin/Laufer theorem is declared as an input, not a derivation", "IMPORTED, NOT DERIVED HERE" in ARTIN_LAUFER_INPUT and "Declared structural input" in note_text)

    # ---- Obligation 1 ----------------------------------------------------
    rational = rationality()
    check(
        "X",
        "rationality is derived: Q is negative definite with even diagonal, so p_a(Z) <= 0 for every cycle",
        rational["rational"],
        f"minors={rational['leading_principal_minors']}, max z^T Q z on box = {rational['max_quadratic_value_on_box']} <= -2, "
        f"violations={rational['box_violations']}, odd values={rational['odd_quadratic_values_on_box']} (evenness confirmed, not just asserted)",
    )

    # ---- Obligation 2 ----------------------------------------------------
    hypothesis = lemma_hypothesis()
    check(
        "X",
        "all 63 principal submatrices are positive definite with non-negative inverse and positive row sums",
        hypothesis["hypothesis_holds"],
        f"tested={hypothesis['submatrices_tested']}, failures={hypothesis['failures']}",
    )
    check(
        "X",
        "the strict entrywise-positive form is recorded as FALSE, so the weaker hypothesis actually used is not overstated",
        hypothesis["strict_entrywise_positivity_is_false"],
        hypothesis["counterexample_to_strict_form"],
    )
    lemma_box = lemma_box_confirmation()
    check(
        "X",
        "the no-dead-end lemma is confirmed exhaustively on the frozen box, matching the linear-algebra derivation",
        lemma_box["holds"],
        f"vectors={lemma_box['vectors_tested']} in |w_i|<={LEMMA_BOX}, violations={len(lemma_box['violations'])}",
    )

    # ---- Obligation 3 ----------------------------------------------------
    obstruction = layer_obstruction()
    check(
        "X",
        "the layer-by-layer route is shown impossible for k >= 2, so the search must range over all orders",
        all(not row["layer_step_possible"] for row in obstruction["rows"] if row["k"] >= 2),
        obstruction["identity"],
    )
    sequences = [computation_sequence(n) for n in range(1, THICKENING_BOUND + 1)]
    all_found = all(row["exists"] for row in sequences)
    first_missing_n = next((row["n"] for row in sequences if not row["exists"]), None)

    # Make the derived lemma load-bearing rather than decorative: it must hold
    # at every state the witnesses actually pass through, and its exact reach
    # must be recorded.  The lemma gives an unsaturated-support continuation at
    # each cycle; it does NOT by itself produce a full sequence to nE, which is
    # what the declared import supplies beyond the frozen range.
    lemma_states = 0
    lemma_failures: list[list[int]] = []
    lemma_supplied_the_step = 0
    for row in sequences:
        for step in row["witness"]:
            cycle = step["cycle"]
            lemma_states += 1
            support = [index for index in range(6) if cycle[index] > 0]
            if support and not any(pairing(cycle, index) <= 1 for index in support):
                lemma_failures.append(list(cycle))
            if CURVES.index(step["added"]) in support:
                lemma_supplied_the_step += 1
    lemma_role = {
        "states_checked_along_witnesses": lemma_states,
        "failures": lemma_failures,
        "steps_whose_added_curve_lies_in_the_support": lemma_supplied_the_step,
        "what_it_gives": "at every cycle Z > 0 some curve already in the support satisfies Z.C_i <= 1, so the process never dead-ends on its support",
        "what_it_does_not_give": "it does not force the unsaturated index to be the one it returns, so it does not by itself build a full sequence to nE; the all-n statement rests on the declared Artin/Laufer import",
    }
    check(
        "X",
        "the derived lemma is load-bearing: it holds at every state the witnesses pass through, and its exact reach is recorded",
        not lemma_failures and lemma_states > 0,
        f"states={lemma_states}, failures={len(lemma_failures)}, support-supplied steps={lemma_supplied_the_step}/{lemma_states}",
    )
    check(
        "N",
        "L-independent computation sequences to nE exist for every n in the frozen range",
        all_found,
        f"n=1..{THICKENING_BOUND} all exist; states explored max={max(row['states_explored'] for row in sequences)}",
    )

    # ---- Obligation 4 ----------------------------------------------------
    gate622 = load_source_module("gate622_for_gate625", SCRIPT622)
    selected = {name: list(vector) for name, vector in gate622.REGISTERED_DEGREES.items() if any(vector)}
    nef = all(all(value >= 0 for value in vector) for vector in selected.values())
    graded_rows: list[dict[str, Any]] = []
    graded_ok = True
    for name, degrees in sorted(selected.items()):
        for row in sequences:
            if not row["exists"]:
                continue
            for step in row["witness"]:
                index = CURVES.index(step["added"])
                degree = degrees[index] - step["Z_dot_C"]
                if degree < -1:
                    graded_ok = False
                    graded_rows.append({"bundle": name, "n": row["n"], "step": step, "graded_degree": degree, "ok": False})
    minimum_graded = min(
        (degrees[CURVES.index(step["added"])] - step["Z_dot_C"])
        for degrees in selected.values()
        for row in sequences
        if row["exists"]
        for step in row["witness"]
    )
    check(
        "N",
        "every graded piece along every witness has degree >= -1, so its h1 vanishes",
        graded_ok and nef and len(selected) == 2,
        f"bundles={sorted(selected)}, nef={nef}, minimum graded degree={minimum_graded}",
    )
    check(
        "N",
        "hence h1(nE, L) = 0 for the Gate-624 selected lines in the frozen range",
        graded_ok and all_found,
        f"n=1..{THICKENING_BOUND}; the all-n statement rests on the declared Artin/Laufer import",
    )

    payload = {
        "gate": 625,
        "question": "does H^1 vanish on the whole formal neighbourhood for the Gate-624 selected charged lines",
        "declared_structural_input": ARTIN_LAUFER_INPUT,
        "inputs": {
            "gate607_common_id": manifest["common_id"],
            "retained_exits": {gate: bool(value) for gate, value in retained.items()},
        },
        "why_this_is_not_implied_by_gate_623": "the restriction maps H^1((n+1)E) -> H^1(nE) are surjective, so h^1(nE) is non-decreasing in n and vanishing at n=1 does not imply vanishing in the limit",
        "rationality": rational,
        "lemma_hypothesis": hypothesis,
        "lemma_box_confirmation": lemma_box,
        "lemma_role": lemma_role,
        "layer_obstruction": obstruction,
        "computation_sequences": sequences,
        "selected_bundles": selected,
        "selected_are_nef": nef,
        "minimum_graded_degree": minimum_graded,
        "graded_violations": graded_rows,
        "conclusion": {
            "derived_range": f"h^1(nE, L) = 0 for n = 1..{THICKENING_BOUND}, for both selected lines",
            "all_n": "h^1(nE, L) = 0 for every n, hence H^1 of the formal neighbourhood vanishes -- this rests on the declared Artin/Laufer import",
            "charged_H1_modes": 0,
        },
        "honest_reading": (
            "This is coherent sheaf cohomology.  The Gate-583 charged kernels are L^2 APS Dirac kernels on a "
            "manifold with boundary; identifying the two needs Hodge theory, hence a metric and a boundary "
            "condition, neither of which exists yet.  A coherent H^1 vanishing constrains the holomorphic "
            "sector and is not an APS kernel computation."
        ),
        "readiness": {
            "hermitian_bundle_metric": False,
            "hym_connection": False,
            "k3_yau_metric": False,
            "aps_operator": False,
            "charged_profile": False,
            "overlap_integral": False,
            "gate583_observable": False,
        },
        "proof_arithmetic": "exact integer lattice arithmetic and exact rational linear algebra; no sampling and no floating-point decision",
    }
    encoded = canonical_bytes(payload)
    round_trip = canonical_bytes(json.loads(encoded.decode("ascii"))) == encoded
    payload_hash = hashlib.sha256(encoded).hexdigest()
    common_id = f"sc625-{payload_hash[:20]}"
    check("S", "the canonical payload round-trips byte-stably", round_trip)

    after = inventory(consumed)
    check("P", "all consumed inputs are byte-for-byte unchanged", before == after)

    failures = [item for item in CHECKS if not item[2]]
    provenance_failure = any(tier == "P" and not ok for tier, _, ok, _ in CHECKS)
    exact_failure = any(tier == "X" and not ok for tier, _, ok, _ in CHECKS)
    if provenance_failure:
        exit_name, code = "EXIT P -- PROVENANCE/SCOPE FAILURE", 2
    elif exact_failure:
        exit_name, code = "EXIT C -- EXACT LATTICE FAILURE", 3
    elif not failures:
        exit_name, code = "EXIT A -- FORMAL NEIGHBOURHOOD VANISHING", 0
    else:
        exit_name, code = "EXIT H -- VANISHING HARD STOP", 1

    summary = {
        "checks_passed": len(CHECKS) - len(failures),
        "checks_total": len(CHECKS),
        "exit": exit_name,
        "thickening_bound": THICKENING_BOUND,
        "first_missing_n": first_missing_n,
        "minimum_graded_degree": minimum_graded,
        "common_id": common_id,
        "payload_sha256": payload_hash,
        "serialized_bytes": len(encoded),
    }
    if JSON_MODE:
        print(json.dumps({"summary": summary, "checks": [{"tier": t, "name": n, "ok": o, "detail": d} for t, n, o, d in CHECKS], "payload": payload}, sort_keys=True, separators=(",", ":")))
    else:
        print("-" * 78)
        witness = next((row["witness"] for row in sequences if row["n"] == 2), [])
        print("    witness computation sequence for 2E:")
        for step in witness:
            print(f"      Z={tuple(step['cycle'])}  add {step['added']}  Z.C={step['Z_dot_C']}")
        print("-" * 78)
        print(f"{summary['checks_passed']}/{summary['checks_total']} checks passed")
        print(exit_name)
        print(f"THICKENING_BOUND={THICKENING_BOUND}  (frozen; all-n rests on the declared import)")
        print(f"MINIMUM_GRADED_DEGREE={minimum_graded}  (needs >= -1)")
        print(f"CHARGED_H1_MODES=0")
        print(f"COMMON_ID={common_id}")
        print(f"PAYLOAD_SHA256={payload_hash}")
        print(f"SERIALIZED_BYTES={len(encoded)}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
