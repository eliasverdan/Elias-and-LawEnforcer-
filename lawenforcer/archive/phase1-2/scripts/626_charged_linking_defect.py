#!/usr/bin/env python3
"""Gate 626: the charged linking defect of the APS problem.

Gate 625 left the Kahler metric as the sole blocker.  Before conceding to the
PDE, one exactly-computable layer remains: the APS index is an integer, and for
a line bundle the A-hat factor does not depend on the bundle, so it cancels in
differences between sectors.  What survives is a mod-one congruence on the
relative boundary defect, fixed entirely by lattice data.

This read-only certificate computes the exact self-intersections, derives that
their halves modulo one depend only on the discriminant class, tests and
refutes the naive expectation that inverse classes give different fractional
parts, and states the resulting congruence.

It constructs no metric, connection, operator, mode, profile or overlap
integral, and computes no index value, no mode count and no Gate-583
observable.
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
NOTE = ROOT / "CHARGED_LINKING_DEFECT_GATE_v94.md"
GATE607 = ROOT / "k3_realization_data" / "sc607_partial_e6_wilson"
MANIFEST607 = GATE607 / "manifest.json"
HASHES607 = GATE607 / "hashes.json"

NOTE609 = ROOT / "PLUMBING_COLLAR_BENCHMARK_GATE_v94.md"
SCRIPT609 = ROOT / "scripts" / "609_plumbing_collar_benchmark.py"
NOTE622 = ROOT / "CHARGED_COEFFICIENT_LINES_ON_TUBE_GATE_v94.md"
SCRIPT622 = ROOT / "scripts" / "622_charged_coefficient_lines_on_tube.py"
NOTE623 = ROOT / "CHARGED_COHOMOLOGY_CENSUS_GATE_v94.md"
SCRIPT623 = ROOT / "scripts" / "623_charged_cohomology_census.py"
NOTE624 = ROOT / "MCKAY_REPRESENTATIVE_SELECTION_GATE_v94.md"
SCRIPT624 = ROOT / "scripts" / "624_mckay_representative_selection.py"
NOTE625 = ROOT / "FORMAL_NEIGHBOURHOOD_VANISHING_GATE_v94.md"
SCRIPT625 = ROOT / "scripts" / "625_formal_neighbourhood_vanishing.py"

RETAINED_EXITS = {
    "609": (NOTE609, ("39/39 PASS", "EXIT A -- ABSTRACT BENCHMARK", "sc609-f4b3ba672574799d07ba")),
    "622": (NOTE622, ("19/19 checks passed", "EXIT A -- CHARGED LINES REALIZED ON THE TUBE", "sc622-01c00087c13b31d179cf")),
    "623": (NOTE623, ("18/18 checks passed", "EXIT A -- CENSUS COMPLETE", "sc623-2e6c4bb32178caacad62")),
    "624": (NOTE624, ("18/18 checks passed", "EXIT A -- REPRESENTATIVE SELECTED", "sc624-8987b9044e87fdf17339")),
    "625": (NOTE625, ("17/17 checks passed", "EXIT A -- FORMAL NEIGHBOURHOOD VANISHING", "sc625-51a581b6f57939e26e7b")),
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
TWIST_BOX = 1
EVEN_BOX = 2

LINKING_INPUT = (
    "For a resolution with negative-definite exceptional lattice Q and boundary the associated "
    "spherical space form, the fractional part of the bulk self-intersection of a class with degree "
    "vector d is the boundary linking form on that class: int c_1(L)^2 = d^T Q^{-1} d (mod 1).  This "
    "is topological, an invariant of the boundary, not a metric statement.  IMPORTED, NOT DERIVED HERE."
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


def rational(value: sp.Expr) -> Fraction:
    ratio = sp.Rational(value)
    return Fraction(int(ratio.p), int(ratio.q))


def ftext(value: Fraction) -> str:
    return str(value.numerator) if value.denominator == 1 else f"{value.numerator}/{value.denominator}"


def self_intersection(degrees: Sequence[int], inverse_q: sp.Matrix) -> Fraction:
    vector = sp.Matrix(6, 1, [int(value) for value in degrees])
    return rational((vector.T * inverse_q * vector)[0])


def main() -> int:
    global JSON_MODE
    JSON_MODE = "--json" in sys.argv
    if not JSON_MODE:
        print("Gate 626 -- the charged linking defect of the APS problem")
        print("=" * 78)

    consumed = (
        GATE607, NOTE609, SCRIPT609, NOTE622, SCRIPT622, NOTE623, SCRIPT623,
        NOTE624, SCRIPT624, NOTE625, SCRIPT625, NOTE, SCRIPT,
    )
    before = inventory(consumed)
    check("P", "all preregistered inputs exist", all(path.is_file() for path in consumed if path != GATE607) and GATE607.is_dir())
    note_text = NOTE.read_text(encoding="utf-8")
    check("P", "Gate 626 was preregistered before this evaluator", "Everything above this line was frozen before the certificate was created" in note_text and "scripts/626_charged_linking_defect.py" in note_text)
    check("P", "the evaluator passes its static read-only guard", static_read_only_guard())
    manifest, hashes = load_json(MANIFEST607), load_json(HASHES607)
    check("P", "all Gate-607 source and payload hashes verify", all(sha256(ROOT / rel) == expected for rel, expected in hashes["source_hashes"].items()) and all(sha256(GATE607 / rel) == expected for rel, expected in hashes["payload_hashes"].items()))
    retained = {gate: all(needle in path.read_text(encoding="utf-8") for needle in needles) for gate, (path, needles) in RETAINED_EXITS.items()}
    check("P", "gates 609-625 retain their registered exits and identifiers", all(retained.values()), "missing=" + ",".join(sorted(gate for gate, ok in retained.items() if not ok)))
    check("P", "the imported linking-form statement is declared as an input, not a derivation", "IMPORTED, NOT DERIVED HERE" in LINKING_INPUT and "Declared structural input" in note_text)

    gate622 = load_source_module("gate622_for_gate626", SCRIPT622)
    gate623 = load_source_module("gate623_for_gate626", SCRIPT623)
    inverse_q = INTERSECTION.inv()
    inverse_minus_q = (-INTERSECTION).inv()

    # Selected degree vectors and the class rule both come from their own gates.
    selected = {name: list(vector) for name, vector in gate622.REGISTERED_DEGREES.items() if any(vector)}
    classify = lambda degrees: gate623.discriminant_class(tuple(degrees), inverse_minus_q)
    selected_classes = {name: classify(vector) for name, vector in sorted(selected.items())}
    check(
        "X",
        "the selected degree vectors are read from Gate 622 and classified by Gate 623's own function",
        len(selected) == 2 and sorted(selected_classes.values()) == [1, 2],
        f"selected={selected}, classes={selected_classes}",
    )

    # ---- Obligation 1: the table -----------------------------------------
    entries: list[dict[str, Any]] = []
    basis = {f"e_{index + 1}": [1 if k == index else 0 for k in range(6)] for index in range(6)}
    extras = dict(selected)
    extras["e_2_plus_e_3"] = [0, 1, 1, 0, 0, 0]
    for name, degrees in list(basis.items()) + sorted(extras.items()):
        value = self_intersection(degrees, inverse_q)
        half = value / 2
        entries.append(
            {
                "name": name,
                "degrees": list(degrees),
                "c1_squared": ftext(value),
                "half": ftext(half),
                "fractional_part_of_half": ftext(half % 1),
                "discriminant_class": classify(degrees),
            }
        )
    check(
        "X",
        "exact self-intersections are computed for the basis, the selected pair and their sum",
        len(entries) == 9 and all(entry["c1_squared"] for entry in entries),
        ", ".join(f"{entry['name']}:{entry['c1_squared']}" for entry in entries[:6]),
    )

    # ---- Obligation 2: the class-dependence theorem ----------------------
    odd_forms = 0
    for m in itertools.product(range(-EVEN_BOX, EVEN_BOX + 1), repeat=6):
        vector = sp.Matrix(6, 1, list(m))
        if int((vector.T * INTERSECTION * vector)[0]) % 2 != 0:
            odd_forms += 1
    invariance_failures: list[dict[str, Any]] = []
    twists = 0
    for name, degrees in sorted(extras.items()):
        base_half = self_intersection(degrees, inverse_q) / 2
        base_class = classify(degrees)
        for m in itertools.product(range(-TWIST_BOX, TWIST_BOX + 1), repeat=6):
            shifted = [degrees[k] + int((INTERSECTION * sp.Matrix(6, 1, list(m)))[k]) for k in range(6)]
            twists += 1
            half = self_intersection(shifted, inverse_q) / 2
            if (half - base_half).denominator != 1 or classify(shifted) != base_class:
                invariance_failures.append({"base": name, "twist": list(m), "shifted": shifted})
    check(
        "X",
        "m^T Q m is even on the frozen box, which is the step the theorem needs and is confirmed rather than asserted",
        odd_forms == 0,
        f"vectors={(2 * EVEN_BOX + 1) ** 6}, odd values={odd_forms}",
    )
    check(
        "X",
        "half the self-intersection modulo one is invariant under every twist by the image of Q",
        not invariance_failures,
        f"twists tested={twists}, failures={len(invariance_failures)}; identity (d+Qm)^T Q^-1 (d+Qm) = d^T Q^-1 d + 2 d.m + m^T Q m",
    )

    # ---- Obligation 3: the value table and the naive expectation ---------
    by_class: dict[int, set[str]] = {}
    for entry in entries:
        by_class.setdefault(entry["discriminant_class"], set()).add(entry["fractional_part_of_half"])
    well_defined = all(len(values) == 1 for values in by_class.values())
    fractional_by_class = {str(key): sorted(values)[0] for key, values in sorted(by_class.items())}
    naive_expectation = {"1": "1/3", "2": "2/3"}
    naive_holds = all(fractional_by_class.get(key) == value for key, value in naive_expectation.items())
    symmetry_failures = []
    for name, degrees in list(basis.items()) + sorted(extras.items()):
        negated = [-value for value in degrees]
        if self_intersection(degrees, inverse_q) != self_intersection(negated, inverse_q):
            symmetry_failures.append(name)
    check(
        "X",
        "the fractional part is well defined on each discriminant class",
        well_defined,
        f"class -> fractional part: {fractional_by_class}",
    )
    check(
        "X",
        "the naive expectation that inverse classes give 1/3 and 2/3 is REFUTED, because the form is quadratic so q(-d)=q(d)",
        (not naive_holds) and not symmetry_failures and fractional_by_class.get("1") == fractional_by_class.get("2") == "1/3",
        f"naive={naive_expectation} but actual={fractional_by_class}; q(-d)=q(d) verified on {len(basis) + len(extras)} vectors, failures={len(symmetry_failures)}",
    )

    # ---- Obligation 4: the relative-defect corollary ---------------------
    congruence = {
        name: ftext((self_intersection(degrees, inverse_q) / 2) % 1)
        for name, degrees in sorted(selected.items())
    }
    trivial_half = self_intersection([0] * 6, inverse_q) / 2
    corollary_ok = all(value == "1/3" for value in congruence.values()) and trivial_half % 1 == 0
    check(
        "D",
        "the relative boundary defect between each charged sector and the trivial one is congruent to 1/3 modulo one",
        corollary_ok,
        f"congruence={congruence}; A-hat cancels because it is bundle-independent at rank one; both indices are integers",
    )

    payload = {
        "gate": 626,
        "question": "what does integrality of the APS index force about the relative boundary defect, using lattice data alone",
        "declared_structural_input": LINKING_INPUT,
        "inputs": {
            "gate607_common_id": manifest["common_id"],
            "retained_exits": {gate: bool(value) for gate, value in retained.items()},
            "selected_degree_vectors_source": "gate622.REGISTERED_DEGREES",
            "discriminant_class_source": "gate623.discriminant_class",
        },
        "self_intersection_table": entries,
        "class_dependence_theorem": {
            "identity": "(d+Qm)^T Q^-1 (d+Qm) = d^T Q^-1 d + 2 d.m + m^T Q m",
            "why_half_changes_by_an_integer": "d.m is an integer and m^T Q m is even because Q has even diagonal",
            "even_form_box": EVEN_BOX,
            "odd_values_found": odd_forms,
            "twists_tested": twists,
            "invariance_failures": invariance_failures,
        },
        "fractional_part_by_class": fractional_by_class,
        "naive_expectation_refuted": {
            "expected": naive_expectation,
            "actual": fractional_by_class,
            "reason": "d -> d^T Q^-1 d is quadratic, so q(-d) = q(d); inverse classes cannot be separated by it",
            "symmetry_failures": symmetry_failures,
        },
        "relative_defect_congruence": congruence,
        "honest_reading": (
            "This is a mod-one congruence on a RELATIVE boundary defect.  It is not an index, not a mode "
            "count, not an eta-invariant value and not a profile.  It needs no metric and supplies none.  "
            "Its use is as an exact constraint that any later APS computation on this cap must satisfy."
        ),
        "readiness": {
            "hermitian_bundle_metric": False,
            "hym_connection": False,
            "k3_yau_metric": False,
            "aps_operator": False,
            "eta_invariant": False,
            "charged_profile": False,
            "overlap_integral": False,
            "gate583_observable": False,
        },
        "proof_arithmetic": "exact rational lattice arithmetic; no sampling and no floating-point decision",
    }
    encoded = canonical_bytes(payload)
    round_trip = canonical_bytes(json.loads(encoded.decode("ascii"))) == encoded
    payload_hash = hashlib.sha256(encoded).hexdigest()
    common_id = f"sc626-{payload_hash[:20]}"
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
        exit_name, code = "EXIT A -- LINKING DEFECT FIXED", 0
    else:
        exit_name, code = "EXIT H -- LINKING DEFECT HARD STOP", 1

    summary = {
        "checks_passed": len(CHECKS) - len(failures),
        "checks_total": len(CHECKS),
        "exit": exit_name,
        "fractional_part_by_class": fractional_by_class,
        "relative_defect_congruence": congruence,
        "common_id": common_id,
        "payload_sha256": payload_hash,
        "serialized_bytes": len(encoded),
    }
    if JSON_MODE:
        print(json.dumps({"summary": summary, "checks": [{"tier": t, "name": n, "ok": o, "detail": d} for t, n, o, d in CHECKS], "payload": payload}, sort_keys=True, separators=(",", ":")))
    else:
        print("-" * 78)
        print("    class   c1^2        c1^2/2      frac      degrees")
        for entry in entries:
            print(f"    {entry['discriminant_class']}       {entry['c1_squared']:>7}     {entry['half']:>7}     {entry['fractional_part_of_half']:>4}      {entry['name']}")
        print("-" * 78)
        print(f"{summary['checks_passed']}/{summary['checks_total']} checks passed")
        print(exit_name)
        print(f"FRACTIONAL_PART_BY_CLASS={fractional_by_class}")
        print(f"RELATIVE_DEFECT_CONGRUENCE={congruence}  (mod 1)")
        print(f"COMMON_ID={common_id}")
        print(f"PAYLOAD_SHA256={payload_hash}")
        print(f"SERIALIZED_BYTES={len(encoded)}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
