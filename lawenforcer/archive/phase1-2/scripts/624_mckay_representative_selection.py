#!/usr/bin/env python3
"""Gate 624: McKay selection of the charged representative.

Gate 622 showed the discriminant class does not determine the bundle; Gate 623
showed it does not determine the cohomology either, and named the gap: nothing
selected the representative.  This read-only certificate closes that gap.

Everything is computed from the Gate-609 graph and the Gate-622/623 data except
one declared structural input, the Gonzalez-Sprinberg--Verdier /
Kronheimer--Nakajima form of the McKay correspondence: the tautological bundle
at affine node `i` has rank equal to the affine mark `m_i` and
`c_1(R_i).C_j = delta_ij`, with the affine node carrying the trivial
representation.  That dictionary is imported, not derived here.

The gate constructs no metric, connection, operator, mode, profile or overlap
integral, and computes no Gate-583 observable.
"""

from __future__ import annotations

import ast
import hashlib
import importlib.util
import json
import os
import sys
from fractions import Fraction
from pathlib import Path
from types import ModuleType
from typing import Any, Mapping, Sequence

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.dont_write_bytecode = True

import sympy as sp
from sympy.matrices.normalforms import smith_normal_form


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = Path(__file__).resolve()
NOTE = ROOT / "MCKAY_REPRESENTATIVE_SELECTION_GATE_v94.md"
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

RETAINED_EXITS = {
    "609": (NOTE609, ("39/39 PASS", "EXIT A -- ABSTRACT BENCHMARK", "sc609-f4b3ba672574799d07ba")),
    "620": (NOTE620, ("19/19 checks passed", "EXIT A -- EMBEDDED TUBULAR RADIUS", "sc620-1d6e0f3dfa2817853fd0")),
    "621": (NOTE621, ("16/16 checks passed", "EXIT A -- CANONICAL VOLUME PRODUCTIZED ON THE TUBE", "sc621-b38ebf8267504a021976")),
    "622": (NOTE622, ("19/19 checks passed", "EXIT A -- CHARGED LINES REALIZED ON THE TUBE", "sc622-01c00087c13b31d179cf")),
    "623": (NOTE623, ("18/18 checks passed", "EXIT A -- CENSUS COMPLETE", "sc623-2e6c4bb32178caacad62")),
}

CURVES = ("C1", "C2", "C3", "C4", "C5", "C6")
MARKING = {"C1": "D0", "C2": "E3", "C3": "E2", "C4": "Bd", "C5": "Bu", "C6": "Bv"}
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
EDGES = ((0, 3), (0, 4), (0, 5), (2, 4), (1, 5))

MCKAY_INPUT = (
    "Gonzalez-Sprinberg--Verdier / Kronheimer--Nakajima: for the minimal resolution of "
    "C^2/Gamma with Gamma < SU(2), irreducible representations of Gamma correspond to affine "
    "Dynkin nodes; the tautological bundle R_i has rank equal to the affine mark m_i and "
    "c_1(R_i).C_j = delta_ij; the affine node carries the trivial representation.  IMPORTED, "
    "NOT DERIVED HERE."
)

ROOT_BOX = 3  # the E6 highest root has coefficient 3; nothing larger can occur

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


# ---------------------------------------------------------------------------
# Obligation 1: Dynkin identification
# ---------------------------------------------------------------------------


def dynkin_identification() -> dict[str, Any]:
    adjacency: dict[int, set[int]] = {index: set() for index in range(6)}
    for a, b in EDGES:
        adjacency[a].add(b)
        adjacency[b].add(a)
    valences = [len(adjacency[index]) for index in range(6)]
    trivalent = [index for index in range(6) if valences[index] == 3]

    legs: list[dict[str, Any]] = []
    if len(trivalent) == 1:
        centre = trivalent[0]
        for start in sorted(adjacency[centre]):
            length, previous, current = 1, centre, start
            chain = [start]
            while True:
                onward = [node for node in sorted(adjacency[current]) if node != previous]
                if not onward:
                    break
                previous, current = current, onward[0]
                chain.append(current)
                length += 1
            legs.append({"first": CURVES[start], "length": length, "end": CURVES[current], "chain": [CURVES[node] for node in chain]})

    # -Q must be the Cartan matrix of that diagram.
    cartan = -INTERSECTION
    cartan_ok = all(cartan[index, index] == 2 for index in range(6)) and all(
        cartan[a, b] == (-1 if tuple(sorted((a, b))) in {tuple(sorted(edge)) for edge in EDGES} else 0)
        for a in range(6)
        for b in range(6)
        if a != b
    )
    leg_lengths = sorted(leg["length"] for leg in legs)
    return {
        "valences": valences,
        "trivalent_nodes": [CURVES[index] for index in trivalent],
        "legs": legs,
        "leg_lengths": leg_lengths,
        "is_E6_profile": len(trivalent) == 1 and leg_lengths == [1, 2, 2],
        "minus_Q_is_the_cartan_matrix": bool(cartan_ok),
    }


# ---------------------------------------------------------------------------
# Obligation 2: the affine extension, by search
# ---------------------------------------------------------------------------


def coxeter_number() -> dict[str, Any]:
    """h = (number of roots)/rank, with the roots enumerated exactly.

    Roots are the norm-two vectors of the root lattice; in the simple-root
    basis the Gram matrix is the Cartan matrix -Q.  This derives the Coxeter
    number instead of quoting it.
    """

    cartan = [[int(-INTERSECTION[a, b]) for b in range(6)] for a in range(6)]
    roots = 0
    span = range(-ROOT_BOX, ROOT_BOX + 1)
    for x0 in span:
        for x1 in span:
            for x2 in span:
                for x3 in span:
                    for x4 in span:
                        for x5 in span:
                            x = (x0, x1, x2, x3, x4, x5)
                            total = 0
                            for a in range(6):
                                if x[a] == 0:
                                    continue
                                row = cartan[a]
                                total += x[a] * sum(row[b] * x[b] for b in range(6))
                            if total == 2:
                                roots += 1
    return {
        "root_box": ROOT_BOX,
        "root_count": roots,
        "rank": 6,
        "coxeter_number": Fraction(roots, 6),
        "is_integral": roots % 6 == 0,
    }


def quaternion_product(left: tuple[Fraction, ...], right: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    a1, b1, c1, d1 = left
    a2, b2, c2, d2 = right
    return (
        a1 * a2 - b1 * b2 - c1 * c2 - d1 * d2,
        a1 * b2 + b1 * a2 + c1 * d2 - d1 * c2,
        a1 * c2 - b1 * d2 + c1 * a2 + d1 * b2,
        a1 * d2 + b1 * c2 - c1 * b2 + d1 * a2,
    )


def binary_tetrahedral_group() -> dict[str, Any]:
    """Build T* as the unit Hurwitz quaternions and derive its abelianization.

    This makes |T*| and |T*_ab| computed facts rather than quoted constants,
    and it exhibits the commutator subgroup, which the committed programme
    knows as the Q8 inside T*.
    """

    half = Fraction(1, 2)
    elements: set[tuple[Fraction, ...]] = set()
    for index in range(4):
        for sign in (Fraction(1), Fraction(-1)):
            element = [Fraction(0)] * 4
            element[index] = sign
            elements.add(tuple(element))
    for s0 in (half, -half):
        for s1 in (half, -half):
            for s2 in (half, -half):
                for s3 in (half, -half):
                    elements.add((s0, s1, s2, s3))
    group = sorted(elements)
    closed = all(quaternion_product(a, b) in elements for a in group for b in group)

    def inverse(element: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
        norm = sum(value * value for value in element)
        return tuple(value / norm for value in (element[0], -element[1], -element[2], -element[3]))

    commutators: set[tuple[Fraction, ...]] = set()
    for a in group:
        for b in group:
            commutators.add(quaternion_product(quaternion_product(a, b), quaternion_product(inverse(a), inverse(b))))
    # Close the generated subgroup.
    derived = set(commutators)
    frontier = set(commutators)
    while frontier:
        fresh: set[tuple[Fraction, ...]] = set()
        for a in frontier:
            for b in derived:
                for product in (quaternion_product(a, b), quaternion_product(b, a)):
                    if product not in derived:
                        fresh.add(product)
        derived |= fresh
        frontier = fresh
    return {
        "order": len(group),
        "closed_under_multiplication": bool(closed),
        "commutator_subgroup_order": len(derived),
        "abelianization_order": len(group) // len(derived) if derived else None,
        "commutator_subgroup_is_Q8": len(derived) == 8,
    }


def affine_search() -> tuple[list[dict[str, Any]], dict[str, Any] | None]:
    rows: list[dict[str, Any]] = []
    surviving: dict[str, Any] | None = None
    for attach in range(6):
        matrix = sp.zeros(7, 7)
        for index in range(7):
            matrix[index, index] = 2
        for a, b in list(EDGES) + [(6, attach)]:
            matrix[a, b] = -1
            matrix[b, a] = -1
        kernel = matrix.nullspace()
        one_dimensional = len(kernel) == 1
        positive = False
        marks: list[int] | None = None
        if one_dimensional:
            vector = kernel[0]
            if vector[6] != 0:
                normalized = vector / vector[6]
                entries = [sp.nsimplify(value) for value in normalized]
                positive = all(value > 0 for value in entries) and all(sp.Rational(value).q == 1 for value in entries)
                if positive:
                    marks = [int(value) for value in entries]
        row = {
            "attachment": CURVES[attach],
            "kernel_dimension": len(kernel),
            "one_dimensional": one_dimensional,
            "positive_integral_kernel": bool(positive),
            "marks": marks,
        }
        rows.append(row)
        if positive:
            surviving = row
    return rows, surviving


# ---------------------------------------------------------------------------


def main() -> int:
    global JSON_MODE
    JSON_MODE = "--json" in sys.argv
    if not JSON_MODE:
        print("Gate 624 -- McKay selection of the charged representative")
        print("=" * 78)

    consumed = (
        GATE607, NOTE609, SCRIPT609, NOTE620, SCRIPT620, NOTE621, SCRIPT621,
        NOTE622, SCRIPT622, NOTE623, SCRIPT623, NOTE, SCRIPT,
    )
    before = inventory(consumed)
    check("P", "all preregistered inputs exist", all(path.is_file() for path in consumed if path != GATE607) and GATE607.is_dir())
    note_text = NOTE.read_text(encoding="utf-8")
    check("P", "Gate 624 was preregistered before this evaluator", "Everything above this line was frozen before the certificate was created" in note_text and "scripts/624_mckay_representative_selection.py" in note_text)
    check("P", "the evaluator passes its static read-only guard", static_read_only_guard())
    manifest, hashes = load_json(MANIFEST607), load_json(HASHES607)
    check("P", "all Gate-607 source and payload hashes verify", all(sha256(ROOT / rel) == expected for rel, expected in hashes["source_hashes"].items()) and all(sha256(GATE607 / rel) == expected for rel, expected in hashes["payload_hashes"].items()))
    retained = {gate: all(needle in path.read_text(encoding="utf-8") for needle in needles) for gate, (path, needles) in RETAINED_EXITS.items()}
    check("P", "gates 609-623 retain their registered exits and identifiers", all(retained.values()), "missing=" + ",".join(sorted(gate for gate, ok in retained.items() if not ok)))
    check("P", "the imported McKay dictionary is declared as an input, not a derivation", "IMPORTED, NOT DERIVED HERE" in MCKAY_INPUT and "Declared structural input" in note_text)

    # ---- Obligation 1 ----------------------------------------------------
    dynkin = dynkin_identification()
    check(
        "X",
        "the Gate-609 graph is derived to have the E6 profile and -Q is its Cartan matrix",
        dynkin["is_E6_profile"] and dynkin["minus_Q_is_the_cartan_matrix"],
        f"valences={dynkin['valences']}, trivalent={dynkin['trivalent_nodes']}, legs={dynkin['leg_lengths']}",
    )

    # ---- Obligation 2 ----------------------------------------------------
    search, surviving = affine_search()
    unique_attachment = sum(1 for row in search if row["positive_integral_kernel"]) == 1
    short_leg_end = next((leg["end"] for leg in dynkin["legs"] if leg["length"] == 1), None)
    check(
        "X",
        "the affine node is found by search, not declared: exactly one attachment has a positive integral kernel",
        unique_attachment and surviving is not None and surviving["attachment"] == short_leg_end,
        f"survivor={surviving['attachment'] if surviving else None}, short_leg_end={short_leg_end}, "
        + ", ".join(f"{row['attachment']}:dim{row['kernel_dimension']}{'+' if row['positive_integral_kernel'] else '-'}" for row in search),
    )

    marks = surviving["marks"] if surviving else None
    mark_map = {CURVES[index]: marks[index] for index in range(6)} if marks else {}
    affine_mark = marks[6] if marks else None
    mark_sum = sum(marks) if marks else None
    mark_square_sum = sum(value**2 for value in marks) if marks else None

    # Both comparison targets are derived, not quoted.
    coxeter = coxeter_number()
    group = binary_tetrahedral_group()
    # The finite marks are the highest-root coefficients, so the enumeration
    # box is justified by the computed data rather than declared.
    finite_marks = [marks[index] for index in range(6)] if marks else []
    box_justified = bool(finite_marks) and max(finite_marks) == ROOT_BOX
    check(
        "X",
        "the Coxeter number is derived from an exact root count, in a box justified by the computed highest-root coefficients",
        coxeter["is_integral"] and coxeter["root_count"] == 72 and coxeter["coxeter_number"] == 12 and box_justified,
        f"roots={coxeter['root_count']}, rank=6, h={coxeter['coxeter_number']}; box |x_i|<={ROOT_BOX} = max finite mark {max(finite_marks) if finite_marks else None}",
    )
    check(
        "X",
        "T* is constructed as the unit Hurwitz quaternions, giving its order and abelianization",
        group["closed_under_multiplication"] and group["order"] == 24 and group["commutator_subgroup_is_Q8"] and group["abelianization_order"] == 3,
        f"|T*|={group['order']}, |[T*,T*]|={group['commutator_subgroup_order']} (Q8), |T*_ab|={group['abelianization_order']}",
    )
    check(
        "X",
        "the marks are positive integers whose sum is the derived Coxeter number and whose squares sum to the derived |T*|",
        marks is not None and all(value > 0 for value in marks) and mark_sum == coxeter["coxeter_number"] and mark_square_sum == group["order"],
        f"marks={mark_map}, affine={affine_mark}, sum={mark_sum}=h, sum_of_squares={mark_square_sum}=|T*|",
    )

    # ---- Obligation 3: the three-way agreement ---------------------------
    mark_one_nodes = [CURVES[index] for index in range(6) if marks and marks[index] == 1]
    mark_one_count = len(mark_one_nodes) + (1 if affine_mark == 1 else 0)
    invariants = [int(smith_normal_form(sp.Matrix(-INTERSECTION))[index, index]) for index in range(6)]
    cokernel_order = 1
    for value in invariants:
        cokernel_order *= value
    check(
        "X",
        "three independently computed routes agree on the number three: mark-one nodes, |coker(-Q)|, and |T*_ab|",
        mark_one_count == cokernel_order == group["abelianization_order"],
        f"mark_one_nodes={mark_one_count} (affine kernel), |coker(-Q)|={cokernel_order} (Smith {invariants}), |T*_ab|={group['abelianization_order']} (quaternion construction)",
    )

    # ---- Obligation 4: the selection theorem -----------------------------
    inverse = (-INTERSECTION).inv()

    def discriminant_class(index: int) -> int:
        vector = sp.zeros(6, 1)
        vector[index] = 1
        label = sp.Rational((inverse * vector)[1])
        return int((Fraction(int(label.p), int(label.q)) * 3) % 3)

    core_table = [
        {
            "curve": CURVES[index],
            "marking": MARKING[CURVES[index]],
            "mark": mark_map.get(CURVES[index]),
            "tautological_rank": mark_map.get(CURVES[index]),
            "discriminant_class": discriminant_class(index),
            "is_rank_one": mark_map.get(CURVES[index]) == 1,
            "is_charged": discriminant_class(index) != 0,
        }
        for index in range(6)
    ]
    charged_cores = [row["curve"] for row in core_table if row["is_charged"]]
    selected = [row["curve"] for row in core_table if row["is_charged"] and row["is_rank_one"]]
    rejected = [(row["curve"], row["mark"]) for row in core_table if row["is_charged"] and not row["is_rank_one"]]
    selected_degrees = {
        row["curve"]: [1 if index == CURVES.index(row["curve"]) else 0 for index in range(6)]
        for row in core_table
        if row["is_charged"] and row["is_rank_one"]
    }
    # The comparison target is read out of Gate 622 rather than retyped here.
    gate622 = load_source_module("gate622_for_gate624", SCRIPT622)
    gate622_charged = {
        name: list(vector)
        for name, vector in gate622.REGISTERED_DEGREES.items()
        if any(vector)
    }
    selected_vectors = sorted(selected_degrees.values())
    check(
        "S",
        "rank one plus nontrivial class selects exactly two cores, whose degree vectors are Gate 622's own registered charged bundles",
        selected == ["C2", "C3"] and selected_vectors == sorted(gate622_charged.values()) and len(gate622_charged) == 2,
        f"charged_cores={charged_cores} -> selected={selected}, gate622_registered={gate622_charged}, rejected_by_rank={rejected}",
    )
    check(
        "S",
        "the affine node is excluded by carrying the trivial representation, not by being left out of the enumeration",
        affine_mark == 1 and mark_one_count == 3 and len([row for row in core_table if row["is_rank_one"]]) == 2,
        f"mark-one nodes = 3 = {{C2, C3, affine}}; the affine node is not a curve of the resolution and carries class 0",
    )
    check(
        "S",
        "the selection is non-vacuous: the two rejected charged cores carry rank-two tautological bundles, so no line at all",
        len(rejected) == 2 and all(mark == 2 for _, mark in rejected),
        f"rejected={rejected} (marks two)",
    )

    # ---- Obligation 5: consequence for Gate 623 --------------------------
    gate623 = load_source_module("gate623_for_gate624", SCRIPT623)
    consequence = {}
    for curve, degrees in selected_degrees.items():
        row = gate623.cohomology(tuple(degrees))
        consequence[curve] = {"degrees": degrees, "h0": row["h0"], "h1": row["h1"], "chi": row["chi"]}
    check(
        "S",
        "the Gate-623 machinery gives h1 = 0 for the selected representatives, so that value is not an arbitrary choice",
        all(row["h1"] == 0 for row in consequence.values()) and len(consequence) == 2,
        ", ".join(f"{curve}:(h0={row['h0']},h1={row['h1']})" for curve, row in consequence.items()),
    )

    payload = {
        "gate": 624,
        "question": "does the McKay correspondence select the charged representative left open by Gate 623",
        "declared_structural_input": MCKAY_INPUT,
        "inputs": {
            "gate607_common_id": manifest["common_id"],
            "retained_exits": {gate: bool(value) for gate, value in retained.items()},
        },
        "marking": MARKING,
        "dynkin": dynkin,
        "affine_search": search,
        "marks": mark_map,
        "affine_mark": affine_mark,
        "coxeter_number_derivation": {**coxeter, "coxeter_number": str(coxeter["coxeter_number"])},
        "binary_tetrahedral_derivation": group,
        "mark_sum_is_coxeter_number": {"value": mark_sum, "derived_h": str(coxeter["coxeter_number"])},
        "mark_square_sum_is_group_order": {"value": mark_square_sum, "derived_order": group["order"]},
        "three_way_agreement": {
            "mark_one_node_count": mark_one_count,
            "cokernel_order": cokernel_order,
            "smith_invariants": invariants,
            "abelianization_order": group["abelianization_order"],
        },
        "core_table": core_table,
        "selected_cores": selected,
        "selected_degree_vectors": selected_degrees,
        "rejected_charged_cores_by_rank": rejected,
        "gate623_consequence": consequence,
        "what_this_closes": "The representative is selected: a charged coefficient line must sit at a mark-one node other than the affine one, which forces the degree vector to be e_2 or e_3.  The Gate-623 open item is closed at the level of the representative.",
        "what_remains_open": [
            "H^*(tube, L), of which Gate 623 computed only the first term H^*(E, L|_E)",
            "the Kahler metric, and with it the Laplacian, the Dirac operator and the HYM connection",
            "harmonic representatives and charged resolved-core profile shapes",
            "every Gate-583 observable",
        ],
        "readiness": {
            "hermitian_bundle_metric": False,
            "hym_connection": False,
            "k3_yau_metric": False,
            "aps_operator": False,
            "charged_profile": False,
            "overlap_integral": False,
            "gate583_observable": False,
        },
        "proof_arithmetic": "exact rational nullspaces, exact integer Smith normal form and exact lattice arithmetic; no sampling and no floating-point decision",
    }
    encoded = canonical_bytes(payload)
    round_trip = canonical_bytes(json.loads(encoded.decode("ascii"))) == encoded
    payload_hash = hashlib.sha256(encoded).hexdigest()
    common_id = f"sc624-{payload_hash[:20]}"
    check("S", "the canonical payload round-trips byte-stably", round_trip)

    after = inventory(consumed)
    check("P", "all consumed inputs are byte-for-byte unchanged", before == after)

    failures = [item for item in CHECKS if not item[2]]
    provenance_failure = any(tier == "P" and not ok for tier, _, ok, _ in CHECKS)
    exact_failure = any(tier == "X" and not ok for tier, _, ok, _ in CHECKS)
    if provenance_failure:
        exit_name, code = "EXIT P -- PROVENANCE/SCOPE FAILURE", 2
    elif exact_failure:
        exit_name, code = "EXIT C -- EXACT DYNKIN/MARK FAILURE", 3
    elif not failures:
        exit_name, code = "EXIT A -- REPRESENTATIVE SELECTED", 0
    else:
        exit_name, code = "EXIT H -- SELECTION HARD STOP", 1

    summary = {
        "checks_passed": len(CHECKS) - len(failures),
        "checks_total": len(CHECKS),
        "exit": exit_name,
        "marks": mark_map,
        "selected_cores": selected,
        "common_id": common_id,
        "payload_sha256": payload_hash,
        "serialized_bytes": len(encoded),
    }
    if JSON_MODE:
        print(json.dumps({"summary": summary, "checks": [{"tier": t, "name": n, "ok": o, "detail": d} for t, n, o, d in CHECKS], "payload": payload}, sort_keys=True, separators=(",", ":")))
    else:
        print("-" * 78)
        for row in core_table:
            flag = "SELECTED" if row["curve"] in selected else ("rejected: rank two" if row["is_charged"] else "uncharged")
            print(f"    {row['curve']} ({row['marking']:<2})  mark={row['mark']}  taut.rank={row['tautological_rank']}  class={row['discriminant_class']}  {flag}")
        print(f"    affine node        mark={affine_mark}  trivial representation")
        print("-" * 78)
        print(f"{summary['checks_passed']}/{summary['checks_total']} checks passed")
        print(exit_name)
        print(f"MARKS={mark_map} affine={affine_mark}")
        print(f"SELECTED_DEGREE_VECTORS={selected_degrees}")
        print(f"COMMON_ID={common_id}")
        print(f"PAYLOAD_SHA256={payload_hash}")
        print(f"SERIALIZED_BYTES={len(encoded)}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
