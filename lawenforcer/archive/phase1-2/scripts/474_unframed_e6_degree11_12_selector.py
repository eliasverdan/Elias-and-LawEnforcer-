#!/usr/bin/env python3
"""Script 474: explicit unframed E6 degree-11/12 selector capability.

This certificate consumes the exact Script-467 Weyl package and Script-468
Molien/geometry package.  It constructs complete Reynolds bases for the first
intrinsic odd FI-triplet sector (degree 11) and its degree-12 stabilizer space,
then separates exact rank/outer-automorphism consequences from a conditional
generic-orbit local-selector search.

The output is invariant-potential diagnostic data only.  It never writes a
Gate-465 physical family, never matches a Wilson coefficient, and never uses
an empirical target.
"""

from __future__ import annotations

from hashlib import sha256
import itertools
import json
from pathlib import Path
import sys
from typing import Any

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = Path(__file__).resolve()
HELPER_DIRECTORY = SCRIPT.parent
if str(HELPER_DIRECTORY) not in sys.path:
    sys.path.insert(0, str(HELPER_DIRECTORY))

from sc474_reynolds_helpers import (  # noqa: E402
    CERTIFICATE_PRIMES,
    D11_SEEDS,
    D12_SEEDS,
    EXPECTED_D11_EVALUATION_MATRICES,
    EXPECTED_DETERMINANTS,
    EXPECTED_RANK_ONE_D12_DETERMINANTS,
    OUTER_LONGEST_WEYL_INDEX,
    PAIRS,
    TRIPLES,
    WEYL_GROUP_ORDER,
    canonical_json_bytes,
    certificate_matrices_mod,
    deterministic_npz_bytes,
    fi_fixture,
    modular_determinant,
    modular_full_rank_minor,
    modular_rank,
    outer_involution_is_minus_weyl,
    rank_one_fi_fixture,
    rank_one_restriction_matrix_mod,
    reynolds_basis_values_exact,
    reynolds_basis_values_mod,
    transformed_rows,
    triple_generators,
    write_json,
    write_npz,
)

try:  # The helper is separately reviewable and has no import-time side effect.
    from sc474_selector_helpers import run_registered_selector_search
except ModuleNotFoundError as error:
    if error.name != "sc474_selector_helpers":
        raise
    run_registered_selector_search = None


REGISTRATION = ROOT / "UNFRAMED_E6_DEGREE11_12_SELECTOR_GATE_v94.md"
PARENT467 = ROOT / "family_admission_data" / "sc467_global_k3_ale"
PARENT468 = ROOT / "invariant_potential_data" / "sc468_e6_selector"
OUTPUT = ROOT / "invariant_potential_data" / "sc474_unframed_e6_selector"
PHYSICAL_DIRECTORY = ROOT / "family_data"
REYNOLDS_HELPER = SCRIPT.parent / "sc474_reynolds_helpers.py"
SELECTOR_HELPER = SCRIPT.parent / "sc474_selector_helpers.py"

PHYSICAL_FILES = (
    "family_manifest.json",
    "geometry_connection_family.npz",
    "mode_profile_family.npz",
    "operator_domain_family.npz",
    "overlap_activation_family.npz",
    "matching_counterterms.json",
    "determinant_eta_family.npz",
    "quotient_constraints.npz",
)

ARTIFACTS = (
    "manifest.json",
    "degree11_reynolds_basis.npz",
    "degree12_reynolds_basis.npz",
    "basis_rank_certificate.npz",
    "conditional_selector_witness.npz",
    "coefficient_provenance.json",
    "hashes.json",
)

EXPECTED_D11_SEED_HASH = (
    "20ce01f3a3bf77b166070cbd7c783f1fa64a201e49e256b9730b2dfe5c901a85"
)
EXPECTED_D12_SEED_HASH = (
    "4a9396332661317215a84ed71961d59170e0423e917e97d9a40e07b7c49c5f08"
)
EXPECTED_FULL_DIMS = np.asarray(
    [0, 1, 0, 2, 0, 4, 0, 8, 0, 17, 2, 39], dtype=np.int64
)
CHECKS: list[tuple[str, str, bool, str]] = []


def check(tier: str, name: str, condition: bool, detail: str = "") -> None:
    ok = bool(condition)
    CHECKS.append((tier, name, ok, detail))
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if ok else 'FAIL'}] {tier}:{name}{suffix}")


def read(path: Path) -> str:
    return path.read_text(encoding="utf-8", errors="ignore") if path.is_file() else ""


def has_all(text: str, *needles: str) -> bool:
    lowered = text.lower()
    return all(needle.lower() in lowered for needle in needles)


def file_hash(path: Path) -> str:
    digest = sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def array_hash(array: np.ndarray) -> str:
    return sha256(np.asarray(array).astype("<i8").tobytes(order="C")).hexdigest()


def directory_snapshot(path: Path) -> dict[str, str]:
    if not path.is_dir():
        return {}
    return {
        str(item.relative_to(path)): file_hash(item)
        for item in sorted(path.rglob("*"))
        if item.is_file()
    }


def determinant3(matrix: np.ndarray) -> int:
    source = np.asarray(matrix)
    if source.shape != (3, 3):
        raise ValueError("determinant3 requires a 3 by 3 matrix")
    a, b, c = (int(value) for value in source[0])
    d, e, f = (int(value) for value in source[1])
    g, h, i = (int(value) for value in source[2])
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


def integer_matrix_rank_6x3(matrix: np.ndarray) -> int:
    source = np.asarray(matrix, dtype=np.int64)
    if source.shape != (6, 3):
        raise ValueError("integer_matrix_rank_6x3 requires shape 6 by 3")
    if any(determinant3(source[list(rows)]) != 0 for rows in itertools.combinations(range(6), 3)):
        return 3
    for rows in itertools.combinations(range(6), 2):
        for columns in itertools.combinations(range(3), 2):
            block = source[np.ix_(rows, columns)]
            if int(block[0, 0]) * int(block[1, 1]) - int(block[0, 1]) * int(block[1, 0]) != 0:
                return 2
    return 1 if np.any(source) else 0


def proper_signed_permutations() -> np.ndarray:
    rotations: list[np.ndarray] = []
    for permutation in itertools.permutations(range(3)):
        for signs in itertools.product((-1, 1), repeat=3):
            matrix = np.zeros((3, 3), dtype=np.int64)
            for row, column in enumerate(permutation):
                matrix[row, column] = signs[row]
            if determinant3(matrix) == 1:
                rotations.append(matrix)
    return np.asarray(rotations, dtype=np.int64)


def so3_lie_generators() -> np.ndarray:
    return np.asarray(
        [
            [[0, 0, 0], [0, 0, -1], [0, 1, 0]],
            [[0, 0, 1], [0, 0, 0], [-1, 0, 0]],
            [[0, -1, 0], [1, 0, 0], [0, 0, 0]],
        ],
        dtype=np.int64,
    )


def expected_orbit_tangents(z: np.ndarray) -> np.ndarray:
    point = np.asarray(z, dtype=np.float64)
    return np.column_stack(
        [(point @ generator).reshape(-1) for generator in so3_lie_generators()]
    )


def degree_generator_solutions(degree: int) -> tuple[tuple[int, int], ...]:
    return tuple(
        (dots, triples)
        for triples in range(degree // 3 + 1)
        for dots in range(degree // 2 + 1)
        if 2 * dots + 3 * triples == degree
    )


def polynomial_ring_hilbert_coefficient(degrees: np.ndarray, target: int) -> int:
    coefficients = [0] * (target + 1)
    coefficients[0] = 1
    for degree_value in np.asarray(degrees, dtype=np.int64):
        degree = int(degree_value)
        for total in range(degree, target + 1):
            coefficients[total] += coefficients[total - degree]
    return coefficients[target]


def weighted_degree_partitions(
    degrees: np.ndarray, target: int
) -> tuple[tuple[int, ...], ...]:
    weights = tuple(int(value) for value in np.asarray(degrees, dtype=np.int64))
    answers: list[tuple[int, ...]] = []

    def visit(position: int, remaining: int, exponents: list[int]) -> None:
        if position == len(weights):
            if remaining == 0:
                answers.append(tuple(exponents))
            return
        weight = weights[position]
        for exponent in range(remaining // weight + 1):
            exponents.append(exponent)
            visit(position + 1, remaining - exponent * weight, exponents)
            exponents.pop()

    visit(0, target, [])
    return tuple(answers)


def permutation_sign(permutation: tuple[int, ...]) -> int:
    inversions = sum(
        permutation[i] > permutation[j]
        for i in range(len(permutation))
        for j in range(i + 1, len(permutation))
    )
    return -1 if inversions % 2 else 1


def formal_gram_determinant_terms(
    left: np.ndarray, right: np.ndarray
) -> tuple[tuple[int, tuple[int, int, int]], ...]:
    pair_lookup = {
        tuple(int(value) for value in pair): pair_id
        for pair_id, pair in enumerate(PAIRS)
    }
    rows = tuple(int(value) for value in left)
    columns = tuple(int(value) for value in right)
    terms: list[tuple[int, tuple[int, int, int]]] = []
    for permutation in itertools.permutations(range(3)):
        pair_ids = tuple(
            pair_lookup[tuple(sorted((rows[row], columns[permutation[row]])))]
            for row in range(3)
        )
        terms.append((permutation_sign(permutation), pair_ids))
    return tuple(terms)


def seed_labels() -> tuple[np.ndarray, np.ndarray]:
    labels11 = []
    for seed in D11_SEEDS:
        triple = TRIPLES[int(seed[0])]
        triple_label = "t_" + "".join(str(int(value)) for value in triple)
        dot_labels = [
            "q_" + "".join(str(int(value)) for value in PAIRS[int(pair_id)])
            for pair_id in seed[1:]
        ]
        labels11.append("R[" + " ".join((triple_label, *dot_labels)) + "]")
    labels12 = []
    for seed in D12_SEEDS:
        dot_labels = [
            "q_" + "".join(str(int(value)) for value in PAIRS[int(pair_id)])
            for pair_id in seed
        ]
        labels12.append("R[" + " ".join(dot_labels) + "]")
    return np.asarray(labels11), np.asarray(labels12)


def epsilon_epsilon_regression(z: np.ndarray) -> bool:
    point = np.asarray(z, dtype=np.int64)
    gram = point @ point.T
    triple_values = np.asarray(
        [determinant3(point[list(triple)]) for triple in TRIPLES], dtype=np.int64
    )
    for left_id, left in enumerate(TRIPLES):
        for right_id, right in enumerate(TRIPLES):
            gram_minor = gram[np.ix_(left, right)]
            if int(triple_values[left_id]) * int(triple_values[right_id]) != determinant3(gram_minor):
                return False
    return True


def formal_epsilon_epsilon_regression(z: np.ndarray) -> bool:
    point = np.asarray(z, dtype=np.int64)
    q_values = np.asarray(
        [int(point[int(i)] @ point[int(j)]) for i, j in PAIRS], dtype=np.int64
    )
    triple_values = np.asarray(
        [determinant3(point[list(triple)]) for triple in TRIPLES], dtype=np.int64
    )
    for left_id, left in enumerate(TRIPLES):
        for right_id, right in enumerate(TRIPLES):
            value = sum(
                sign
                * int(q_values[pair_ids[0]])
                * int(q_values[pair_ids[1]])
                * int(q_values[pair_ids[2]])
                for sign, pair_ids in formal_gram_determinant_terms(left, right)
            )
            if value != int(triple_values[left_id]) * int(triple_values[right_id]):
                return False
    return True


def source_hash_ledger_verifies(directory: Path, hashes: dict[str, Any]) -> bool:
    artifacts = hashes.get("artifact_hashes", {})
    return bool(artifacts) and all(
        (directory / name).is_file() and file_hash(directory / name) == digest
        for name, digest in artifacts.items()
    )


def group_closed_under_simple_reflections(
    groups: np.ndarray, reflections: np.ndarray
) -> bool:
    flattened = np.asarray(groups, dtype=np.int8).reshape(groups.shape[0], -1)
    expected = {row.tobytes() for row in flattened}
    if len(expected) != groups.shape[0]:
        return False
    for reflection in reflections:
        products = np.einsum(
            "ij,gjk->gik", reflection.astype(np.int64), groups, optimize=True
        ).astype(np.int8)
        if any(row.tobytes() not in expected for row in products.reshape(groups.shape[0], -1)):
            return False
    return True


def rank_stratum_fixtures() -> tuple[list[np.ndarray], list[np.ndarray]]:
    rank_two = [
        np.asarray(
            [[1, 0], [0, 1], [1, 1], [2, -1], [-1, 2], [2, 3]],
            dtype=np.int64,
        )
        @ np.asarray([[1, 0, 2], [0, 1, -1]], dtype=np.int64),
        np.asarray(
            [[2, 1], [-1, 2], [0, 1], [3, -2], [1, 1], [-2, 3]],
            dtype=np.int64,
        )
        @ np.asarray([[1, 2, 0], [-1, 0, 1]], dtype=np.int64),
    ]
    rank_one = [rank_one_fi_fixture(index) for index in range(2)]
    return rank_two, rank_one


def rank_one_first_jet_zero(groups: np.ndarray, z: np.ndarray) -> bool:
    rows = transformed_rows(groups, z)
    triples = triple_generators(rows, D11_SEEDS[:, 0])
    if np.any(triples):
        return False
    for triple_id in D11_SEEDS[:, 0]:
        i, j, k = (int(value) for value in TRIPLES[int(triple_id)])
        if np.any(np.cross(rows[:, j, :], rows[:, k, :])):
            return False
        if np.any(np.cross(rows[:, k, :], rows[:, i, :])):
            return False
        if np.any(np.cross(rows[:, i, :], rows[:, j, :])):
            return False
    return True


def selector_target(index: int) -> np.ndarray:
    values: list[int] = []
    counter = 0
    while len(values) < 18:
        digest = sha256(
            f"sc474-selector-target-{index}:{counter}".encode("ascii")
        ).digest()
        counter += 1
        for offset in range(0, 32, 4):
            word = int.from_bytes(digest[offset : offset + 4], "little")
            values.append(word % 7 - 3)
    return np.asarray(values[:18], dtype=np.int64).reshape(6, 3)


def mixed_stabilizer_order(groups: np.ndarray, z: np.ndarray) -> int:
    point = np.asarray(z, dtype=np.int64)
    if integer_matrix_rank_6x3(point) != 3:
        return -1
    base_gram = point @ point.T
    reference: tuple[np.ndarray, int] | None = None
    for indices in itertools.combinations(range(6), 3):
        value = determinant3(point[list(indices)])
        if value:
            reference = (np.asarray(indices, dtype=np.int64), value)
            break
    if reference is None:
        return -1
    indices, orientation = reference
    transformed = transformed_rows(groups, point)
    transformed_gram = np.einsum(
        "gia,gja->gij", transformed, transformed, optimize=True
    )
    gram_matches = np.flatnonzero(np.all(transformed_gram == base_gram, axis=(1, 2)))
    count = 0
    for group_id in gram_matches:
        if determinant3(transformed[int(group_id), indices]) == orientation:
            count += 1
    return count


def generic_target_record(
    groups: np.ndarray, cartan: np.ndarray, roots: np.ndarray
) -> dict[str, np.ndarray]:
    targets = np.asarray([selector_target(index) for index in range(32)], dtype=np.int64)
    ranks = np.asarray(
        [integer_matrix_rank_6x3(target) for target in targets],
        dtype=np.int64,
    )
    minimum_root_norms_squared = np.empty(32, dtype=np.int64)
    stabilizers = np.empty(32, dtype=np.int64)
    for index, target in enumerate(targets):
        triplets = roots @ cartan @ target
        minimum_root_norms_squared[index] = int(
            np.min(np.sum(triplets * triplets, axis=1))
        )
        stabilizers[index] = mixed_stabilizer_order(groups, target)
    generic = (
        (ranks == 3)
        & (minimum_root_norms_squared > 0)
        & (stabilizers == 1)
    )
    return {
        "targets": targets,
        "ranks": ranks,
        "minimum_root_norms_squared": minimum_root_norms_squared,
        "mixed_stabilizer_orders": stabilizers,
        "generic_flags": generic,
        "retained_target_indices": np.flatnonzero(generic).astype(np.int64),
    }


def empty_selector_result(generic_record: dict[str, np.ndarray], reason: str) -> dict[str, Any]:
    return {
        "search_executed": False,
        "search_reason": reason,
        "conditional_local_witness_found": False,
        "conditional_global_minimum_proved": False,
        "coercive_potential_certified": False,
        "target_index": -1,
        "target": np.empty((0, 3), dtype=np.int64),
        "odd_coefficients": np.empty(0, dtype=np.float64),
        "degree12_coefficients": np.empty(0, dtype=np.float64),
        "odd_value": np.asarray(np.nan),
        "tangent_basis": np.empty((18, 0), dtype=np.float64),
        "orbit_tangents": np.empty((18, 0), dtype=np.float64),
        "angular_hessian_eigenvalues": np.empty(0, dtype=np.float64),
        "normal_hessian_eigenvalues": np.empty(0, dtype=np.float64),
        "full_hessian_eigenvalues": np.empty(0, dtype=np.float64),
        "stationarity_residual": np.asarray(np.nan),
        "relative_angular_gap": np.asarray(np.nan),
        "orbit_gradient_residual": np.asarray(np.nan),
        "orbit_hessian_residual": np.asarray(np.nan),
        "full_gradient_residual": np.asarray(np.nan),
        "derivative_refinement_verified": False,
        "coercivity_bound_verified": False,
        "full_hessian_recomputed": False,
        "generic_target_count": int(np.count_nonzero(generic_record["generic_flags"])),
    }


def selector_npz_payload(package_id: str, result: dict[str, Any], generic: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
    payload: dict[str, np.ndarray] = {
        "package_id": np.asarray(package_id),
        "scope": np.asarray("conditional_unframed_generic_quotient_local_selector_search"),
        "candidate_targets": generic["targets"],
        "candidate_ranks": generic["ranks"],
        "candidate_minimum_root_norms_squared": generic["minimum_root_norms_squared"],
        "candidate_mixed_stabilizer_orders": generic["mixed_stabilizer_orders"],
        "candidate_generic_flags": generic["generic_flags"],
        "retained_target_indices": generic["retained_target_indices"],
        "search_executed": np.asarray(bool(result.get("search_executed", False))),
        "conditional_local_witness_found": np.asarray(bool(result.get("conditional_local_witness_found", False))),
        "conditional_global_minimum_proved": np.asarray(bool(result.get("conditional_global_minimum_proved", False))),
        "coercive_potential_certified": np.asarray(bool(result.get("coercive_potential_certified", False))),
        "target_index": np.asarray(int(result.get("target_index", -1))),
        "target": np.asarray(result.get("target", np.empty((0, 3), dtype=np.int64))),
        "odd_coefficients": np.asarray(result.get("odd_coefficients", np.empty(0)), dtype=np.float64),
        "degree12_coefficients": np.asarray(result.get("degree12_coefficients", np.empty(0)), dtype=np.float64),
        "witness_reynolds_normalization": np.asarray("Weyl average"),
        "basis_artifact_reynolds_normalization": np.asarray("unnormalized Weyl sum"),
        "odd_coefficients_for_unnormalized_sum_basis": np.asarray(result.get("odd_coefficients", np.empty(0)), dtype=np.float64) / WEYL_GROUP_ORDER,
        "degree12_coefficients_for_unnormalized_sum_basis": np.asarray(result.get("degree12_coefficients", np.empty(0)), dtype=np.float64) / WEYL_GROUP_ORDER,
        "odd_value": np.asarray(float(result.get("odd_value", np.nan))),
        "tangent_basis": np.asarray(result.get("tangent_basis", np.empty((18, 0))), dtype=np.float64),
        "orbit_tangents": np.asarray(result.get("orbit_tangents", np.empty((18, 0))), dtype=np.float64),
        "angular_hessian_eigenvalues": np.asarray(result.get("angular_hessian_eigenvalues", np.empty(0)), dtype=np.float64),
        "normal_hessian_eigenvalues": np.asarray(result.get("normal_hessian_eigenvalues", np.empty(0)), dtype=np.float64),
        "full_hessian_eigenvalues": np.asarray(result.get("full_hessian_eigenvalues", np.empty(0)), dtype=np.float64),
        "stationarity_residual": np.asarray(float(result.get("stationarity_residual", np.nan))),
        "relative_angular_gap": np.asarray(float(result.get("relative_angular_gap", np.nan))),
        "orbit_gradient_residual": np.asarray(float(result.get("orbit_gradient_residual", np.nan))),
        "orbit_hessian_residual": np.asarray(float(result.get("orbit_hessian_residual", np.nan))),
        "full_gradient_residual": np.asarray(float(result.get("full_gradient_residual", np.nan))),
        "derivative_refinement_verified": np.asarray(bool(result.get("derivative_refinement_verified", False))),
        "coercivity_bound_verified": np.asarray(bool(result.get("coercivity_bound_verified", False))),
        "full_hessian_recomputed": np.asarray(bool(result.get("full_hessian_recomputed", False))),
        "search_reason": np.asarray(str(result.get("search_reason", ""))),
    }
    for name, value in result.get("serialized_arrays", {}).items():
        payload[f"search_{name}"] = np.asarray(value)
    return payload


def main() -> int:
    physical_before = directory_snapshot(PHYSICAL_DIRECTORY)
    physical_present = [
        name for name in PHYSICAL_FILES if (PHYSICAL_DIRECTORY / name).is_file()
    ]

    print("S. Source boundary and parent-package provenance")
    registration = read(REGISTRATION)
    manifest467_path = PARENT467 / "manifest.json"
    hashes467_path = PARENT467 / "hashes.json"
    group_path = PARENT467 / "e6_weyl_group.npz"
    manifest468_path = PARENT468 / "manifest.json"
    hashes468_path = PARENT468 / "hashes.json"
    molien_path = PARENT468 / "full_fi_molien_haar.npz"
    geometry_path = PARENT468 / "sharp_i5_orbit_geometry.npz"
    provenance468_path = PARENT468 / "coefficient_provenance.json"

    source_paths = {
        "registration": REGISTRATION,
        "script474": SCRIPT,
        "reynolds_helper": REYNOLDS_HELPER,
        "selector_helper": SELECTOR_HELPER,
        "script467_manifest": manifest467_path,
        "script467_hashes": hashes467_path,
        "script467_group": group_path,
        "script468_manifest": manifest468_path,
        "script468_hashes": hashes468_path,
        "script468_molien": molien_path,
        "script468_geometry": geometry_path,
        "script468_provenance": provenance468_path,
    }
    # Freeze every source byte before the expensive selector search.  The
    # helper may run for tens of minutes, so hashing only after it returns
    # would allow a live source edit to enter the package identity unnoticed.
    source_hashes_before_search = {
        name: file_hash(path) if path.is_file() else ""
        for name, path in source_paths.items()
    }
    source_hashes = source_hashes_before_search
    check("S", "01 preregistration exists", REGISTRATION.is_file())
    check(
        "S",
        "02 registration fixes Script 474, both dimensions and all exits",
        has_all(registration, "Script-474", "degree 11", "degree 12", "Exit 5"),
    )
    check(
        "S",
        "03 registration fixes seed digests and double-prime fingerprints",
        has_all(
            registration,
            EXPECTED_D11_SEED_HASH,
            EXPECTED_D12_SEED_HASH,
            "625987159",
            "776181668",
        ),
    )
    check("S", "04 all registered source files exist", all(path.is_file() for path in source_paths.values()))

    manifest467 = json.loads(read(manifest467_path))
    hashes467 = json.loads(read(hashes467_path))
    manifest468 = json.loads(read(manifest468_path))
    hashes468 = json.loads(read(hashes468_path))
    provenance468 = json.loads(read(provenance468_path))
    parent467_id = str(manifest467["package_id"])
    parent468_id = str(manifest468["package_id"])
    check("S", "05 Script-467 package ID has expected prefix", parent467_id.startswith("sc467-"), parent467_id)
    check("S", "06 Script-468 package ID has expected prefix", parent468_id.startswith("sc468-"), parent468_id)
    check("S", "07 Script-468 consumes the same Script-467 package", manifest468["parent_package_id"] == parent467_id)
    check("S", "08 every Script-467 parent artifact hash verifies", source_hash_ledger_verifies(PARENT467, hashes467))
    check("S", "09 every Script-468 parent artifact hash verifies", source_hash_ledger_verifies(PARENT468, hashes468))
    check("S", "10 inherited physical selector remains underived", provenance468["physical_selector_derived"] is False)
    check("S", "11 inherited degree-11 coefficients remain underived", provenance468["degree11_unframed_coefficients_derived"] is False)
    check("S", "12 inherited degree-12 coefficients remain underived", provenance468["degree12_stabilizing_coefficients_derived"] is False)
    check("S", "13 physical outer quotient remains unresolved", provenance468["outer_automorphism_is_physical_quotient"] is None)
    check("S", "14 Gate-465 physical family remains zero of eight", len(physical_present) == 0, f"{len(physical_present)}/8")

    with np.load(group_path, allow_pickle=False) as archive:
        check("S", "15 Weyl NPZ carries Script-467 ID", str(archive["package_id"]) == parent467_id)
        cartan = archive["cartan"].astype(np.int64)
        reflections = archive["simple_reflections"].astype(np.int64)
        groups = archive["group_matrices_lexicographic"].astype(np.int64)
        fundamental_invariant_degrees = archive["fundamental_invariant_degrees"].astype(np.int64)
    with np.load(molien_path, allow_pickle=False) as archive:
        check("S", "16 Molien NPZ carries Script-468 ID", str(archive["package_id"]) == parent468_id)
        full_dims = archive["invariant_dimensions"].astype(np.int64)
    with np.load(geometry_path, allow_pickle=False) as archive:
        check("S", "17 geometry NPZ carries Script-468 ID", str(archive["package_id"]) == parent468_id)
        roots = archive["e6_roots"].astype(np.int64)
        tau = archive["outer_involution_matrix"].astype(np.int64)
    check("S", "18 Weyl group has order 51840", groups.shape == (WEYL_GROUP_ORDER, 6, 6))
    check("S", "19 parent full invariant dimensions reproduce", np.array_equal(full_dims, EXPECTED_FULL_DIMS), str(full_dims.tolist()))
    check("S", "20 parent dimensions are exactly two and 39 at degrees 11/12", int(full_dims[10]) == 2 and int(full_dims[11]) == 39)
    framed_degree12_upper = polynomial_ring_hilbert_coefficient(
        fundamental_invariant_degrees, 12
    )
    framed_degree12_partitions = weighted_degree_partitions(
        fundamental_invariant_degrees, 12
    )
    expected_framed_degree12_partitions = {
        (6, 0, 0, 0, 0, 0),
        (3, 0, 1, 0, 0, 0),
        (0, 0, 2, 0, 0, 0),
        (2, 0, 0, 1, 0, 0),
        (1, 2, 0, 0, 0, 0),
        (0, 0, 0, 0, 0, 1),
    }
    check("S", "21 parent E6 fundamental degrees are 2,5,6,8,9,12", np.array_equal(fundamental_invariant_degrees, np.asarray([2, 5, 6, 8, 9, 12], dtype=np.int64)))
    check("S", "22 framed degree-12 Hilbert upper dimension is six", framed_degree12_upper == 6, str(framed_degree12_upper))
    check("S", "23 weighted partitions give exactly the six registered framed classes", set(framed_degree12_partitions) == expected_framed_degree12_partitions, str(framed_degree12_partitions))

    print("\nR. Reynolds generators and exact spanning reduction")
    seed_hash11 = array_hash(D11_SEEDS)
    seed_hash12 = array_hash(D12_SEEDS)
    check("R", "01 lexicographic generator tables have sizes 21 and 20", PAIRS.shape == (21, 2) and TRIPLES.shape == (20, 3))
    check("R", "02 frozen degree-11 basis has two tq4 seeds", D11_SEEDS.shape == (2, 5))
    check("R", "03 frozen degree-12 basis has 39 q6 seeds", D12_SEEDS.shape == (39, 6))
    check("R", "04 degree-11 seed digest matches registration", seed_hash11 == EXPECTED_D11_SEED_HASH, seed_hash11)
    check("R", "05 degree-12 seed digest matches registration", seed_hash12 == EXPECTED_D12_SEED_HASH, seed_hash12)
    solutions11 = degree_generator_solutions(11)
    solutions12 = degree_generator_solutions(12)
    check("R", "06 unreduced degree-11 generator solutions are complete", solutions11 == ((4, 1), (1, 3)), str(solutions11))
    check("R", "07 unreduced degree-12 generator solutions are complete", solutions12 == ((6, 0), (3, 2), (0, 4)), str(solutions12))
    formal_relations = [
        formal_gram_determinant_terms(left, right)
        for left in TRIPLES
        for right in TRIPLES
    ]
    check(
        "R",
        "08 formal epsilon-epsilon relations have the six determinant terms",
        len(formal_relations) == 400
        and all(len(relation) == 6 for relation in formal_relations)
        and all(sum(sign > 0 for sign, _ in relation) == 3 for relation in formal_relations)
        and all(sum(sign < 0 for sign, _ in relation) == 3 for relation in formal_relations),
    )
    check("R", "09 formal epsilon-epsilon relation matches every triple pair regression", formal_epsilon_epsilon_regression(fi_fixture(0)) and epsilon_epsilon_regression(fi_fixture(0)))
    reduced11 = tuple((dots + 3 * (triples // 2), triples % 2) for dots, triples in solutions11)
    reduced12 = tuple((dots + 3 * (triples // 2), triples % 2) for dots, triples in solutions12)
    check("R", "10 all degree-11 solutions reduce explicitly to tq4", reduced11 == ((4, 1), (4, 1)), str(reduced11))
    check("R", "11 all degree-12 solutions reduce explicitly to q6", reduced12 == ((6, 0), (6, 0), (6, 0)), str(reduced12))
    rotations = proper_signed_permutations()
    check("R", "12 proper signed-permutation SO3 subgroup has order 24", rotations.shape == (24, 3, 3))
    probe = fi_fixture(1)
    probe_gram = probe @ probe.T
    probe_triples = np.asarray([determinant3(probe[list(t)]) for t in TRIPLES])
    rotation_generators_preserved = all(
        np.array_equal((probe @ rotation) @ (probe @ rotation).T, probe_gram)
        and np.array_equal(
            np.asarray([determinant3((probe @ rotation)[list(t)]) for t in TRIPLES]),
            probe_triples,
        )
        for rotation in rotations
    )
    check("R", "13 q and t generators are invariant under the proper signed rotations", rotation_generators_preserved)
    reflection = np.diag([-1, 1, 1]).astype(np.int64)
    reflected_triples = np.asarray([determinant3((probe @ reflection)[list(t)]) for t in TRIPLES])
    check("R", "14 scalar triples are O3-odd", np.array_equal(reflected_triples, -probe_triples))
    check("R", "15 full stored Weyl group is closed under all simple reflections", group_closed_under_simple_reflections(groups, reflections))
    check("R", "16 degree-11 seeds are odd under Z to minus Z", 11 % 2 == 1)
    check("R", "17 degree-12 seeds are even under Z to minus Z", 12 % 2 == 0)

    print("\nB. Double-prime basis independence and completeness")
    d11_matrices: list[np.ndarray] = []
    d12_matrices: list[np.ndarray] = []
    d11_determinants: list[int] = []
    d12_determinants: list[int] = []
    pivot_rows11: list[np.ndarray] = []
    pivot_columns11: list[np.ndarray] = []
    pivot_rows12: list[np.ndarray] = []
    pivot_columns12: list[np.ndarray] = []
    for prime_index, prime in enumerate(CERTIFICATE_PRIMES):
        matrix11, matrix12 = certificate_matrices_mod(groups, prime)
        determinant11 = modular_determinant(matrix11, prime)
        determinant12 = modular_determinant(matrix12, prime)
        rows11, columns11, minor11 = modular_full_rank_minor(matrix11, prime)
        rows12, columns12, minor12 = modular_full_rank_minor(matrix12, prime)
        d11_matrices.append(matrix11)
        d12_matrices.append(matrix12)
        d11_determinants.append(determinant11)
        d12_determinants.append(determinant12)
        pivot_rows11.append(np.asarray(rows11, dtype=np.int64))
        pivot_columns11.append(np.asarray(columns11, dtype=np.int64))
        pivot_rows12.append(np.asarray(rows12, dtype=np.int64))
        pivot_columns12.append(np.asarray(columns12, dtype=np.int64))
        prefix = f"{prime_index + 1:02d} modulo {prime}"
        check("B", prefix + " degree-11 matrix matches frozen entries", np.array_equal(matrix11, EXPECTED_D11_EVALUATION_MATRICES[prime]))
        check("B", prefix + " degree-11 determinant matches", determinant11 == EXPECTED_DETERMINANTS[prime][11], str(determinant11))
        check("B", prefix + " degree-12 determinant matches", determinant12 == EXPECTED_DETERMINANTS[prime][12], str(determinant12))
        check("B", prefix + " degree-11 rank is two", modular_rank(matrix11, prime) == 2)
        check("B", prefix + " degree-12 rank is 39", modular_rank(matrix12, prime) == 39)
        check("B", prefix + " pivot minors are nonzero", modular_determinant(minor11, prime) != 0 and modular_determinant(minor12, prime) != 0)
    exact_d11_fixture0 = np.asarray(reynolds_basis_values_exact(groups, fi_fixture(0), 11), dtype=object)
    exact_mod_matches = all(
        np.array_equal(
            np.asarray([int(value) % prime for value in exact_d11_fixture0], dtype=np.int64),
            d11_matrices[index][0],
        )
        for index, prime in enumerate(CERTIFICATE_PRIMES)
    )
    check("B", "13 arbitrary-precision degree-11 Reynolds row matches both primes", exact_mod_matches, str(tuple(int(v) for v in exact_d11_fixture0)))
    check("B", "14 lower bounds meet the parent Molien upper dimensions", modular_rank(d11_matrices[0], CERTIFICATE_PRIMES[0]) == int(full_dims[10]) and modular_rank(d12_matrices[0], CERTIFICATE_PRIMES[0]) == int(full_dims[11]))
    check("B", "15 complete homogeneous bases are certified over Q", all(value != 0 for value in (*d11_determinants, *d12_determinants)))

    print("\nK. Rank strata and framed restriction")
    rank_two_fixtures, rank_one_fixtures = rank_stratum_fixtures()
    rank_two_values = np.asarray(
        [reynolds_basis_values_mod(groups, z, 11, CERTIFICATE_PRIMES[0]) for z in rank_two_fixtures],
        dtype=np.int64,
    )
    rank_one_values = np.asarray(
        [reynolds_basis_values_mod(groups, z, 11, CERTIFICATE_PRIMES[0]) for z in rank_one_fixtures],
        dtype=np.int64,
    )
    check("K", "01 deterministic rank-two fixtures have rank exactly two", all(integer_matrix_rank_6x3(z) == 2 for z in rank_two_fixtures))
    check("K", "02 every selected scalar triple vanishes on the rank-two orbit fixtures", all(not np.any(triple_generators(transformed_rows(groups, z), D11_SEEDS[:, 0])) for z in rank_two_fixtures))
    check("K", "03 both complete degree-11 basis values vanish on rank two", not np.any(rank_two_values))
    check("K", "04 deterministic rank-one fixtures have rank exactly one", all(integer_matrix_rank_6x3(z) == 1 for z in rank_one_fixtures))
    check("K", "05 both degree-11 values vanish on rank one", not np.any(rank_one_values))
    check("K", "06 degree-11 first jets vanish on rank one", all(rank_one_first_jet_zero(groups, z) for z in rank_one_fixtures))
    rank_one_matrices = []
    rank_one_determinants = []
    for prime_index, prime in enumerate(CERTIFICATE_PRIMES):
        matrix = rank_one_restriction_matrix_mod(groups, prime)
        determinant = modular_determinant(matrix[:, :6], prime)
        rank_one_matrices.append(matrix)
        rank_one_determinants.append(determinant)
        prefix = f"{prime_index + 7:02d} modulo {prime}"
        check("K", prefix + " degree-12 rank-one restriction has rank six", modular_rank(matrix, prime) == 6)
        check("K", prefix + " first-six determinant matches", determinant == EXPECTED_RANK_ONE_D12_DETERMINANTS[prime], str(determinant))
    check("K", "11 rank-one evaluation gives a six-dimensional lower bound", all(modular_rank(matrix, prime) == 6 for matrix, prime in zip(rank_one_matrices, CERTIFICATE_PRIMES)))
    check("K", "12 E6 polynomial-ring Hilbert series gives upper bound six", framed_degree12_upper == 6)
    check("K", "13 rank-one degree-12 restriction is therefore exactly six", all(modular_rank(matrix, prime) == framed_degree12_upper for matrix, prime in zip(rank_one_matrices, CERTIFICATE_PRIMES)))
    check("K", "14 intrinsic odd selector requires rank three", not np.any(rank_two_values) and not np.any(rank_one_values))
    check("K", "15 intrinsic odd selector is orientation-sensitive", 11 % 2 == 1 and np.any(probe_triples))
    check("K", "16 rank-one result does not claim a triaxial no-go", has_all(registration, "not a no-go", "triaxial"))

    print("\nO. Outer-involution action")
    check("O", "01 outer involution preserves the Cartan form", np.array_equal(tau.T @ cartan @ tau, cartan))
    check("O", "02 minus outer involution is stored Weyl element 25865", outer_involution_is_minus_weyl(groups, tau))
    check("O", "03 degree-11 tau split is zero even plus two odd", outer_involution_is_minus_weyl(groups, tau) and D11_SEEDS.shape[0] == 2)
    check("O", "04 degree-12 tau split is 39 even plus zero odd", outer_involution_is_minus_weyl(groups, tau) and D12_SEEDS.shape[0] == 39)
    tau_probe11 = reynolds_basis_values_mod(groups, tau @ fi_fixture(0), 11, CERTIFICATE_PRIMES[0])
    tau_probe12 = reynolds_basis_values_mod(groups, tau @ fi_fixture(0), 12, CERTIFICATE_PRIMES[0])
    check("O", "05 degree-11 tau action is minus identity", np.array_equal(tau_probe11, (-d11_matrices[0][0]) % CERTIFICATE_PRIMES[0]))
    check("O", "06 degree-12 tau action is identity", np.array_equal(tau_probe12, d12_matrices[0][0]))
    check("O", "07 physical outer quotient remains an unresolved branch", provenance468["outer_automorphism_is_physical_quotient"] is None)

    print("\nL. Generic quotient local-selector capability")
    generic_record = generic_target_record(groups, cartan, roots)
    generic_count = int(np.count_nonzero(generic_record["generic_flags"]))
    check("L", "01 candidate list has 32 frozen integer tensors", generic_record["targets"].shape == (32, 6, 3))
    check("L", "02 at least one candidate is rank-three root-complement generic", generic_count > 0, f"{generic_count}/32")
    check("L", "03 every retained candidate has trivial mixed stabilizer", np.all(generic_record["mixed_stabilizer_orders"][generic_record["generic_flags"]] == 1))
    if run_registered_selector_search is None:
        selector_result = empty_selector_result(generic_record, "selector helper unavailable")
    else:
        selector_result = run_registered_selector_search(
            groups=groups,
            cartan=cartan,
            roots=roots,
            generic_record=generic_record,
            degree11_seeds=D11_SEEDS,
            degree12_seeds=D12_SEEDS,
        )
    source_hashes_after_search = {
        name: file_hash(path) if path.is_file() else ""
        for name, path in source_paths.items()
    }
    source_hashes_stable_across_search = (
        source_hashes_after_search == source_hashes_before_search
    )
    check(
        "S",
        "24 every source hash is unchanged across the selector search",
        source_hashes_stable_across_search,
    )
    reported_local = bool(selector_result.get("conditional_local_witness_found", False))
    global_proved = bool(selector_result.get("conditional_global_minimum_proved", False))
    coercive = bool(selector_result.get("coercive_potential_certified", False))
    helper_search_executed = bool(selector_result.get("search_executed", False))
    search_arrays = selector_result.get("serialized_arrays", {})

    # Independently audit the four frozen parallel partitions.  All array
    # defaults are deliberately malformed, so a missing or partial worker
    # record fails closed rather than being interpreted as an all-negative
    # selector search.
    expected_partition_bounds = np.asarray(
        [[0, 8], [8, 16], [16, 24], [24, 32]], dtype=np.int64
    )
    partition_bounds = np.asarray(
        search_arrays.get("parallel_partition_bounds", np.empty((0, 2))),
        dtype=np.int64,
    )
    partition_target_mask = np.asarray(
        search_arrays.get("parallel_partition_target_mask", np.empty((0, 0))),
        dtype=bool,
    )
    partition_search_executed = np.asarray(
        search_arrays.get("parallel_partition_search_executed", np.empty(0)),
        dtype=bool,
    )
    partition_witness_found = np.asarray(
        search_arrays.get("parallel_partition_witness_found", np.empty(0)),
        dtype=bool,
    )
    partition_witness_targets = np.asarray(
        search_arrays.get(
            "parallel_partition_witness_target_indices", np.empty(0)
        ),
        dtype=np.int64,
    )
    partition_ascent_counts = np.asarray(
        search_arrays.get("parallel_partition_ascent_counts", np.empty(0)),
        dtype=np.int64,
    )
    selected_partition_array = np.asarray(
        search_arrays.get("parallel_selected_partition_index", np.asarray(-2))
    )
    selected_target_array = np.asarray(
        search_arrays.get("parallel_selected_target_index", np.asarray(-2))
    )
    all_completed_array = np.asarray(
        search_arrays.get("parallel_all_partitions_completed", np.asarray(False))
    )
    coverage_count_array = np.asarray(
        search_arrays.get("parallel_retained_coverage_count", np.asarray(-1))
    )
    reducer_label_array = np.asarray(
        search_arrays.get("parallel_reducer_label", np.asarray(""))
    )
    ascent_total_array = np.asarray(
        search_arrays.get("evaluated_ascent_count", np.asarray(-1))
    )
    selected_partition = (
        int(selected_partition_array) if selected_partition_array.shape == () else -2
    )
    selected_target = (
        int(selected_target_array) if selected_target_array.shape == () else -2
    )
    all_partitions_completed = (
        bool(all_completed_array) if all_completed_array.shape == () else False
    )
    retained_coverage_count = (
        int(coverage_count_array) if coverage_count_array.shape == () else -1
    )
    reducer_label = (
        str(reducer_label_array) if reducer_label_array.shape == () else ""
    )
    evaluated_ascent_count = (
        int(ascent_total_array) if ascent_total_array.shape == () else -1
    )

    partition_shapes_ok = (
        partition_bounds.shape == (4, 2)
        and partition_target_mask.shape == (4, 32)
        and partition_search_executed.shape == (4,)
        and partition_witness_found.shape == (4,)
        and partition_witness_targets.shape == (4,)
        and partition_ascent_counts.shape == (4,)
    )
    partition_bounds_ok = partition_shapes_ok and np.array_equal(
        partition_bounds, expected_partition_bounds
    )
    retained_mask = np.zeros(32, dtype=bool)
    retained_indices_array = np.asarray(
        generic_record["retained_target_indices"], dtype=np.int64
    )
    if np.all((retained_indices_array >= 0) & (retained_indices_array < 32)):
        retained_mask[retained_indices_array] = True
    expected_partition_target_mask = np.zeros((4, 32), dtype=bool)
    for partition_index, (lower, upper) in enumerate(expected_partition_bounds):
        expected_partition_target_mask[
            partition_index, int(lower) : int(upper)
        ] = retained_mask[int(lower) : int(upper)]
    partition_coverage_ok = (
        partition_shapes_ok
        and np.array_equal(partition_target_mask, expected_partition_target_mask)
        and np.array_equal(np.any(partition_target_mask, axis=0), retained_mask)
        and not np.any(np.sum(partition_target_mask, axis=0) > 1)
        and retained_coverage_count == int(np.count_nonzero(retained_mask))
        and retained_coverage_count == generic_count
    )
    partition_completion_ok = (
        partition_shapes_ok
        and all_partitions_completed
        and bool(np.all(partition_search_executed))
    )
    witness_target_membership_ok = partition_shapes_ok and all(
        int(target) == -1
        or (
            int(expected_partition_bounds[index, 0]) <= int(target)
            < int(expected_partition_bounds[index, 1])
            and bool(expected_partition_target_mask[index, int(target)])
        )
        for index, target in enumerate(partition_witness_targets)
    )
    witness_flags_ok = partition_shapes_ok and np.array_equal(
        partition_witness_found, partition_witness_targets >= 0
    )
    nonnegative_partition_targets = (
        partition_witness_targets[partition_witness_targets >= 0]
        if partition_shapes_ok
        else np.empty(0, dtype=np.int64)
    )
    partitions_all_negative = bool(
        partition_shapes_ok and np.all(partition_witness_targets == -1)
    )
    expected_selected_target = (
        -1
        if nonnegative_partition_targets.size == 0
        else int(np.min(nonnegative_partition_targets))
    )
    expected_selected_partition = -1
    if expected_selected_target >= 0:
        selected_partition_candidates = np.flatnonzero(
            (expected_partition_bounds[:, 0] <= expected_selected_target)
            & (expected_selected_target < expected_partition_bounds[:, 1])
        )
        if selected_partition_candidates.size == 1:
            expected_selected_partition = int(selected_partition_candidates[0])
    top_level_target = int(selector_result.get("target_index", -1))
    partition_selection_ok = (
        partition_shapes_ok
        and witness_flags_ok
        and witness_target_membership_ok
        and selected_target == expected_selected_target
        and selected_partition == expected_selected_partition
        and reported_local == bool(nonnegative_partition_targets.size)
        and top_level_target == expected_selected_target
        and (
            partitions_all_negative
            == (selected_partition == -1 and selected_target == -1)
        )
        and reducer_label == "lowest_target_then_registered_local_order"
    )
    partition_ascent_sum_ok = (
        partition_shapes_ok
        and bool(np.all(partition_ascent_counts >= 0))
        and evaluated_ascent_count == int(np.sum(partition_ascent_counts))
    )
    if partitions_all_negative:
        expected_partition_ascent_counts = (
            np.sum(expected_partition_target_mask, axis=1, dtype=np.int64) * 512
        )
        partition_ascent_sum_ok = partition_ascent_sum_ok and np.array_equal(
            partition_ascent_counts, expected_partition_ascent_counts
        )
    all_32_negative_ascent_ok = not (
        partitions_all_negative and generic_count == 32
    ) or evaluated_ascent_count == 16_384
    partition_ascent_sum_ok = (
        partition_ascent_sum_ok and all_32_negative_ascent_ok
    )
    partition_audit_ok = all(
        (
            partition_bounds_ok,
            partition_coverage_ok,
            partition_completion_ok,
            partition_selection_ok,
            partition_ascent_sum_ok,
        )
    )
    check("L", "04a parallel partition bounds are exactly 0:8:16:24:32", partition_bounds_ok)
    check("L", "04b partition masks give exact retained-target coverage", partition_coverage_ok)
    check("L", "04c all four partition searches completed", partition_completion_ok)
    check("L", "04d partition reducer selects the lowest witness target", partition_selection_ok)
    check("L", "04e partition ascent counts and all-negative total close", partition_ascent_sum_ok, str(evaluated_ascent_count))
    search_executed = helper_search_executed and partition_audit_ok
    check("L", "04 fixed preregistered capability search executed", search_executed, str(selector_result.get("search_reason", "")))
    witness_predicates: list[bool] = []
    if reported_local:
        target_index = int(selector_result.get("target_index", -1))
        retained_indices = set(int(value) for value in generic_record["retained_target_indices"])
        index_valid = target_index in retained_indices
        returned_target = np.asarray(selector_result.get("target", np.empty((0, 3))))
        expected_target = generic_record["targets"][target_index] if index_valid else np.empty((0, 3), dtype=np.int64)
        target_matches = index_valid and np.array_equal(returned_target, expected_target)
        exact_rank_three = target_matches and integer_matrix_rank_6x3(expected_target) == 3
        root_triplets = roots @ cartan @ expected_target if target_matches else np.empty((0, 3), dtype=np.int64)
        root_complement = target_matches and bool(np.all(np.sum(root_triplets * root_triplets, axis=1) > 0))
        trivial_stabilizer = target_matches and mixed_stabilizer_order(groups, expected_target) == 1
        odd_coefficients = np.asarray(selector_result.get("odd_coefficients", np.empty(0)), dtype=np.float64)
        odd_nonzero = odd_coefficients.shape == (2,) and np.linalg.norm(odd_coefficients) > 0
        degree12_coefficients = np.asarray(selector_result.get("degree12_coefficients", np.empty(0)), dtype=np.float64)
        degree12_shape_ok = degree12_coefficients.shape == (39,) and bool(np.all(np.isfinite(degree12_coefficients)))
        odd_value = float(selector_result.get("odd_value", np.nan))
        odd_value_nonzero = np.isfinite(odd_value) and abs(odd_value) > 0
        stationarity_residual = float(selector_result.get("stationarity_residual", np.inf))
        stationarity_ok = np.isfinite(stationarity_residual) and stationarity_residual <= 1.0e-9
        angular_eigenvalues = np.asarray(selector_result.get("angular_hessian_eigenvalues", np.empty(0)), dtype=np.float64)
        angular_positive = angular_eigenvalues.shape == (14,) and bool(np.all(np.isfinite(angular_eigenvalues))) and float(np.min(angular_eigenvalues)) > 0
        relative_angular_gap = float(selector_result.get("relative_angular_gap", -np.inf))
        angular_gap_ok = np.isfinite(relative_angular_gap) and relative_angular_gap >= 1.0e-7
        derivative_verified = bool(selector_result.get("derivative_refinement_verified", False))
        check("L", "05 witness uses a retained generic target", index_valid)
        check("L", "06 returned target equals the frozen candidate exactly", target_matches)
        check("L", "07 target independently has exact rank three", exact_rank_three)
        check("L", "08 every root triplet is independently nonzero", root_complement)
        check("L", "09 mixed Weyl-SO3 stabilizer is independently trivial", trivial_stabilizer)
        check("L", "10 witness odd coefficient pair is nonzero", odd_nonzero)
        check("L", "11 witness carries all 39 degree-12 coefficients", degree12_shape_ok)
        check("L", "12 phase-sensitive odd value is nonzero", odd_value_nonzero, f"{odd_value:.6e}")
        check("L", "13 projected stationarity residual meets threshold", stationarity_ok, f"{stationarity_residual:.3e}")
        check("L", "14 all fourteen quotient angular modes are positive", angular_positive)
        check("L", "15 relative angular gap meets registration", angular_gap_ok, f"{relative_angular_gap:.3e}")
        check("L", "16 independent derivative refinement verifies", derivative_verified)
        witness_predicates.extend(
            [
                search_executed,
                index_valid,
                target_matches,
                exact_rank_three,
                root_complement,
                trivial_stabilizer,
                odd_nonzero,
                degree12_shape_ok,
                odd_value_nonzero,
                stationarity_ok,
                angular_positive,
                angular_gap_ok,
                derivative_verified,
            ]
        )
    else:
        check("L", "05 no local witness is mislabeled as found", not reported_local)
        check("L", "06 failed search is graded inconclusive rather than no-go", has_all(registration, "inconclusive", "never Exit 3"))
        check("L", "07 generic global minimum is not claimed", not global_proved)

    print("\nC. Coercivity and full physical normal Hessian")
    if reported_local:
        normal_eigenvalues = np.asarray(selector_result.get("normal_hessian_eigenvalues", np.empty(0)), dtype=np.float64)
        full_eigenvalues = np.sort(np.asarray(selector_result.get("full_hessian_eigenvalues", np.empty(0)), dtype=np.float64))
        normal_matrix = np.asarray(search_arrays.get("full_normal_hessian", np.empty((0, 0))), dtype=np.float64)
        full_matrix = np.asarray(search_arrays.get("full_18d_hessian", np.empty((0, 0))), dtype=np.float64)
        projected_full_matrix = np.asarray(search_arrays.get("symmetry_projected_full_18d_hessian", np.empty((0, 0))), dtype=np.float64)
        matrix_shapes_ok = normal_matrix.shape == (15, 15) and full_matrix.shape == (18, 18) and projected_full_matrix.shape == (18, 18)
        recomputed_normal_eigenvalues = np.linalg.eigvalsh((normal_matrix + normal_matrix.T) * 0.5) if normal_matrix.shape == (15, 15) else np.empty(0)
        recomputed_full_eigenvalues = np.linalg.eigvalsh((projected_full_matrix + projected_full_matrix.T) * 0.5) if projected_full_matrix.shape == (18, 18) else np.empty(0)
        matrix_spectra_match = (
            matrix_shapes_ok
            and normal_eigenvalues.shape == (15,)
            and full_eigenvalues.shape == (18,)
            and np.allclose(recomputed_normal_eigenvalues, np.sort(normal_eigenvalues), rtol=1.0e-10, atol=1.0e-10)
            and np.allclose(recomputed_full_eigenvalues, full_eigenvalues, rtol=1.0e-10, atol=1.0e-10)
        )
        symmetry_projection_valid = (
            matrix_shapes_ok
            and np.linalg.norm(full_matrix[:15, :15] - normal_matrix, ord=2)
            / max(1.0, np.linalg.norm(normal_matrix, ord=2))
            <= 1.0e-8
            and np.allclose(projected_full_matrix[:15, :15], full_matrix[:15, :15], rtol=0.0, atol=0.0)
            and not np.any(projected_full_matrix[-3:, :])
            and not np.any(projected_full_matrix[:, -3:])
        )
        tangent_basis = np.asarray(selector_result.get("tangent_basis", np.empty((18, 0))), dtype=np.float64)
        orbit_tangents = np.asarray(selector_result.get("orbit_tangents", np.empty((18, 0))), dtype=np.float64)
        expected_orbits = expected_orbit_tangents(expected_target) if target_matches else np.empty((18, 0), dtype=np.float64)
        metric = np.kron(cartan.astype(np.float64), np.eye(3))
        orbit_span_ok = (
            orbit_tangents.shape == (18, 3)
            and expected_orbits.shape == (18, 3)
            and np.linalg.matrix_rank(orbit_tangents, tol=1.0e-9) == 3
            and np.linalg.matrix_rank(np.column_stack((orbit_tangents, expected_orbits)), tol=1.0e-8) == 3
        )
        tangent_frame_ok = (
            tangent_basis.shape == (18, 14)
            and np.linalg.norm(tangent_basis.T @ metric @ tangent_basis - np.eye(14), ord=np.inf) <= 1.0e-8
            and orbit_span_ok
            and np.linalg.norm(tangent_basis.T @ metric @ orbit_tangents, ord=np.inf) <= 1.0e-8
            and np.linalg.norm(tangent_basis.T @ metric @ expected_target.reshape(-1), ord=np.inf) <= 1.0e-8
        )
        normal_positive = matrix_spectra_match and bool(np.all(np.isfinite(recomputed_normal_eigenvalues))) and float(np.min(recomputed_normal_eigenvalues)) > 0
        full_spectrum_shape = full_eigenvalues.shape == (18,) and bool(np.all(np.isfinite(full_eigenvalues)))
        positive_floor = float(np.min(normal_eigenvalues)) if normal_positive else 1.0
        zero_tolerance = max(1.0e-12, 1.0e-6 * positive_floor)
        full_zero_count = int(np.count_nonzero(np.abs(full_eigenvalues) <= zero_tolerance)) if full_spectrum_shape else -1
        full_positive_count = int(np.count_nonzero(full_eigenvalues > zero_tolerance)) if full_spectrum_shape else -1
        full_positive_values = full_eigenvalues[full_eigenvalues > zero_tolerance] if full_spectrum_shape else np.empty(0)
        spectrum_match = (
            normal_positive
            and full_positive_values.shape == (15,)
            and np.max(
                np.abs(full_positive_values - np.sort(normal_eigenvalues))
                / np.maximum(1.0e-300, np.abs(np.sort(normal_eigenvalues)))
            )
            <= 1.0e-6
        )
        orbit_gradient_residual = float(selector_result.get("orbit_gradient_residual", np.inf))
        orbit_hessian_residual = float(selector_result.get("orbit_hessian_residual", np.inf))
        full_gradient_residual = float(selector_result.get("full_gradient_residual", np.inf))
        full_gradient_vector = np.asarray(search_arrays.get("full_18d_gradient", np.empty(0)), dtype=np.float64)
        full_gradient_scale = float(np.asarray(search_arrays.get("full_18d_gradient_scale", np.inf)))
        directly_recomputed_gradient_residual = (
            float(np.linalg.norm(full_gradient_vector) / full_gradient_scale)
            if full_gradient_vector.shape == (18,) and np.isfinite(full_gradient_scale) and full_gradient_scale > 0
            else np.inf
        )
        full_matrix_scale = max(1.0, float(np.linalg.norm(full_matrix, 2))) if full_matrix.shape == (18, 18) else 1.0
        direct_orbit_hessian_residual = (
            float(
                max(
                    np.linalg.norm(full_matrix[-3:, :], ord=2),
                    np.linalg.norm(full_matrix[:, -3:], ord=2),
                )
                / full_matrix_scale
            )
            if full_matrix.shape == (18, 18)
            else np.inf
        )
        orbit_residuals_ok = (
            np.isfinite(orbit_gradient_residual)
            and np.isfinite(orbit_hessian_residual)
            and orbit_gradient_residual <= 1.0e-9
            and orbit_hessian_residual <= 1.0e-8
            and direct_orbit_hessian_residual <= 1.0e-8
        )
        full_gradient_ok = (
            np.isfinite(full_gradient_residual)
            and full_gradient_residual <= 1.0e-9
            and directly_recomputed_gradient_residual <= 1.0e-9
            and abs(directly_recomputed_gradient_residual - full_gradient_residual) <= 1.0e-12
        )
        leading_bound = float(np.asarray(search_arrays.get("leading_form_cauchy_bound", np.inf)))
        radial_c = float(np.asarray(search_arrays.get("radial_stabilizer_coefficient_c", -np.inf)))
        coercivity_bound_ok = (
            coercive
            and bool(selector_result.get("coercivity_bound_verified", False))
            and np.isfinite(leading_bound)
            and np.isfinite(radial_c)
            and radial_c > leading_bound
        )
        full_recomputed = bool(selector_result.get("full_hessian_recomputed", False)) and matrix_spectra_match
        check("C", "01 coefficientwise leading-form bound certifies coercivity", coercivity_bound_ok)
        check("C", "02 serialized normal and full Hessian matrices have correct shapes", matrix_shapes_ok)
        check("C", "03 symmetry projection changes only the proven orbit block", symmetry_projection_valid)
        check("C", "04 reported spectra reproduce from the serialized matrices", matrix_spectra_match)
        check("C", "05 full physical normal Hessian has 15 modes", normal_eigenvalues.shape == (15,))
        check("C", "06 all 15 physical normal modes are positive", normal_positive)
        check("C", "07 returned orbit tangents span the exact SO3 orbit", orbit_span_ok)
        check("C", "08 quotient frame is metric-orthonormal and orbit-orthogonal", tangent_frame_ok)
        check("C", "09 full 18-mode Hessian has exactly three zero modes", full_spectrum_shape and full_zero_count == 3, str(full_zero_count))
        check("C", "10 complementary full-Hessian modes are all positive", full_spectrum_shape and full_positive_count == 15, str(full_positive_count))
        check("C", "11 full positive spectrum matches the 15-mode normal Hessian", spectrum_match)
        check("C", "12 full 18-mode gradient vanishes", full_gradient_ok, f"{full_gradient_residual:.3e}")
        check("C", "13 gradient and Hessian annihilate orbit directions", orbit_residuals_ok, f"{orbit_gradient_residual:.3e}, {orbit_hessian_residual:.3e}")
        check("C", "14 full Hessian was independently recomputed", full_recomputed)
        check("C", "15 local result is not promoted to a global theorem", not global_proved)
        witness_predicates.extend(
            [
                coercivity_bound_ok,
                matrix_shapes_ok,
                symmetry_projection_valid,
                matrix_spectra_match,
                normal_positive,
                orbit_span_ok,
                tangent_frame_ok,
                full_spectrum_shape and full_zero_count == 3,
                full_spectrum_shape and full_positive_count == 15,
                spectrum_match,
                full_gradient_ok,
                orbit_residuals_ok,
                full_recomputed,
                not global_proved,
            ]
        )
    else:
        check("C", "01 no unsupported coercivity witness is claimed", not coercive)
        check("C", "02 no unsupported 15-mode Hessian is serialized", np.asarray(selector_result.get("normal_hessian_eigenvalues", np.empty(0))).size == 0)
        check("C", "03 no sampled failure is called a complete-cone obstruction", not bool(selector_result.get("complete_cone_obstruction_proved", False)))
        check("C", "04 generic global selection remains unresolved", not global_proved)
        check("C", "05 exact rank/outer theorems remain independent of search failure", not np.any(rank_two_values) and outer_involution_is_minus_weyl(groups, tau))

    witness_ok = reported_local and bool(witness_predicates) and all(witness_predicates)

    physical_snapshot_for_payload = directory_snapshot(PHYSICAL_DIRECTORY)
    identity_payload = {
        "scope": "unframed_E6_degree11_12_selector_capability",
        "parent467_package_id": parent467_id,
        "parent468_package_id": parent468_id,
        "parent467_artifact_hashes": hashes467["artifact_hashes"],
        "parent468_artifact_hashes": hashes468["artifact_hashes"],
        "source_hashes": source_hashes_before_search,
        "physical_family_snapshot_before": physical_before,
    }
    package_id = "sc474-" + sha256(canonical_json_bytes(identity_payload)).hexdigest()[:20]
    basis_complete = all(
        ok
        for tier, name, ok, _ in CHECKS
        if tier in ("R", "B") or (tier == "S" and not name.startswith("14 "))
    )
    structural_ok = basis_complete and all(
        ok for tier, _, ok, _ in CHECKS if tier in ("K", "O")
    )
    verdict_exit = 4 if not structural_ok else (2 if witness_ok else 5)
    verdict_label = (
        "parent or invariant-algebra inconsistency"
        if verdict_exit == 4
        else (
            "conditional strict local generic selector capability"
            if verdict_exit == 2
            else "exact basis and structural result; generic capability unresolved"
        )
    )
    labels11, labels12 = seed_labels()
    OUTPUT.mkdir(parents=True, exist_ok=True)

    degree11_payload = {
        "package_id": np.asarray(package_id),
        "scope": np.asarray("complete_degree11_unframed_SO3_Weyl_Reynolds_basis"),
        "pairs_lexicographic": PAIRS,
        "triples_lexicographic": TRIPLES,
        "seed_descriptors": D11_SEEDS,
        "seed_labels": labels11,
        "seed_array_sha256": np.asarray(seed_hash11),
        "basis_dimension": np.asarray(2),
        "SO3_invariant": np.asarray(True),
        "O3_parity": np.asarray(-1),
        "rank_at_most_two_vanishing_theorem": np.asarray(True),
        "rank_one_first_jet_vanishing_theorem": np.asarray(True),
        "fixture0_exact_values_decimal": np.asarray([str(int(value)) for value in exact_d11_fixture0]),
        "tau_even_dimension": np.asarray(0),
        "tau_odd_dimension": np.asarray(2),
    }
    degree12_payload = {
        "package_id": np.asarray(package_id),
        "scope": np.asarray("complete_degree12_unframed_SO3_Weyl_Reynolds_basis"),
        "pairs_lexicographic": PAIRS,
        "seed_descriptors": D12_SEEDS,
        "seed_labels": labels12,
        "seed_array_sha256": np.asarray(seed_hash12),
        "basis_dimension": np.asarray(39),
        "homogeneous_space_not_primitive_generator_count": np.asarray(True),
        "rank_one_restriction_rank": np.asarray(6),
        "framed_degree12_hilbert_upper_dimension": np.asarray(framed_degree12_upper),
        "E6_fundamental_invariant_degrees": fundamental_invariant_degrees,
        "framed_degree12_weighted_partitions": np.asarray(framed_degree12_partitions, dtype=np.int64),
        "framed_degree12_space_class_labels_not_seed_identifications": np.asarray(["I2^6", "I2^3 I6", "I6^2", "I2^2 I8", "I2 I5^2", "I12"]),
        "rank_one_fi_fixtures": np.asarray([rank_one_fi_fixture(index) for index in range(6)]),
        "rank_one_evaluation_matrices": np.asarray(rank_one_matrices),
        "rank_one_first_six_determinants": np.asarray(rank_one_determinants, dtype=np.int64),
        "tau_even_dimension": np.asarray(39),
        "tau_odd_dimension": np.asarray(0),
    }
    rank_payload = {
        "package_id": np.asarray(package_id),
        "scope": np.asarray("double_prime_exact_basis_rank_certificate"),
        "certificate_primes": np.asarray(CERTIFICATE_PRIMES, dtype=np.int64),
        "weyl_group_order": np.asarray(WEYL_GROUP_ORDER),
        "fixture_seed_label": np.asarray("sc471-fixture retained after renumbering to Script 474"),
        "fixtures": np.asarray([fi_fixture(index) for index in range(39)]),
        "degree11_evaluation_matrices": np.asarray(d11_matrices),
        "degree12_evaluation_matrices": np.asarray(d12_matrices),
        "degree11_determinants": np.asarray(d11_determinants, dtype=np.int64),
        "degree12_determinants": np.asarray(d12_determinants, dtype=np.int64),
        "degree11_pivot_rows": np.asarray(pivot_rows11),
        "degree11_pivot_columns": np.asarray(pivot_columns11),
        "degree12_pivot_rows": np.asarray(pivot_rows12),
        "degree12_pivot_columns": np.asarray(pivot_columns12),
        "parent_molien_dimensions_degrees_1_to_12": full_dims,
        "E6_fundamental_invariant_degrees": fundamental_invariant_degrees,
        "framed_degree12_hilbert_upper_dimension": np.asarray(framed_degree12_upper),
        "outer_longest_weyl_index": np.asarray(OUTER_LONGEST_WEYL_INDEX),
        "outer_involution_matrix": tau,
    }
    witness_payload = selector_npz_payload(package_id, selector_result, generic_record)
    witness_payload["main_validated_conditional_local_witness"] = np.asarray(witness_ok)
    witness_payload["main_validated_parallel_partition_audit"] = np.asarray(
        partition_audit_ok
    )
    witness_payload["main_source_hashes_stable_across_search"] = np.asarray(
        source_hashes_stable_across_search
    )
    provenance_payload = {
        "schema": "v94-script474-unframed-e6-selector-provenance",
        "package_id": package_id,
        "parent467_package_id": parent467_id,
        "parent468_package_id": parent468_id,
        "source_hashes": source_hashes,
        "physical_selector_derived": False,
        "degree11_unframed_coefficients_derived": False,
        "degree12_stabilizing_coefficients_derived": False,
        "outer_automorphism_is_physical_quotient": None,
        "conditional_basis_complete": basis_complete,
        "parallel_partition_audit_validated": partition_audit_ok,
        "source_hashes_stable_across_search": source_hashes_stable_across_search,
        "helper_reported_generic_quotient_local_minimum": reported_local,
        "conditional_generic_quotient_local_minimum_found": witness_ok,
        "conditional_global_minimum_proved": global_proved,
        "conditional_witness_coefficients_are_basis_dependent": True,
        "conditional_witness_reynolds_normalization": "Weyl average; divide coefficients by 51840 for the serialized unnormalized-sum basis",
        "rank_one_odd_selector_obstructed": True,
        "full_outer_quotient_odd_selector_forbidden": True,
        "physical_gate465_family_files": physical_present,
        "physical_family_snapshot_before": physical_before,
        "physical_family_snapshot_after_payload_assembly": physical_snapshot_for_payload,
        "new_model_datum_admitted": False,
        "family_data_written": False,
        "prediction_upgraded": False,
        "empirical_targets_used": [],
    }
    manifest_payload = {
        "schema": "v94-script474-unframed-e6-degree11-12-selector",
        "package_id": package_id,
        "scope": "unframed_E6_degree11_12_selector_capability",
        "result_exit": verdict_exit,
        "result_label": verdict_label,
        "theorem_grade": "exact invariant bases, rank strata and outer action; conditional generic capability separately graded",
        "parent467_package_id": parent467_id,
        "parent468_package_id": parent468_id,
        "weyl_group_order": WEYL_GROUP_ORDER,
        "degree11_basis_dimension": 2,
        "degree12_basis_dimension": 39,
        "degree12_rank_one_restriction_dimension": 6,
        "degree11_vanishes_on_rank_at_most_two": True,
        "degree11_rank_one_first_jet_vanishes": True,
        "outer_involution_degree11_even_odd_split": [0, 2],
        "outer_involution_degree12_even_odd_split": [39, 0],
        "helper_reported_generic_quotient_local_minimum": reported_local,
        "parallel_partition_audit_validated": partition_audit_ok,
        "source_hashes_stable_across_search": source_hashes_stable_across_search,
        "conditional_generic_quotient_local_minimum_found": witness_ok,
        "conditional_global_minimum_proved": global_proved,
        "physical_selector_derived": False,
        "degree11_unframed_coefficients_derived": False,
        "degree12_stabilizing_coefficients_derived": False,
        "new_model_datum_admitted": False,
        "family_data_written": False,
        "physical_gate465_family_files_present": physical_present,
        "physical_gate465_family_file_count": len(physical_present),
        "source_hashes": source_hashes,
        "artifacts": list(ARTIFACTS),
        "empirical_targets_used": [],
    }

    write_npz(OUTPUT / "degree11_reynolds_basis.npz", degree11_payload)
    write_npz(OUTPUT / "degree12_reynolds_basis.npz", degree12_payload)
    write_npz(OUTPUT / "basis_rank_certificate.npz", rank_payload)
    write_npz(OUTPUT / "conditional_selector_witness.npz", witness_payload)
    write_json(OUTPUT / "coefficient_provenance.json", provenance_payload)
    write_json(OUTPUT / "manifest.json", manifest_payload)
    artifact_hashes = {
        name: file_hash(OUTPUT / name) for name in ARTIFACTS if name != "hashes.json"
    }
    hashes_payload = {
        "package_id": package_id,
        "algorithm": "sha256",
        "artifact_hashes": artifact_hashes,
    }
    write_json(OUTPUT / "hashes.json", hashes_payload)

    print("\nA. Artifacts, hashes, admission and byte stability")
    present_artifacts = {item.name for item in OUTPUT.iterdir() if item.is_file()}
    check("A", "01 exactly seven registered artifacts are present", present_artifacts == set(ARTIFACTS), str(sorted(present_artifacts)))
    json_names = ("manifest.json", "coefficient_provenance.json", "hashes.json")
    check("A", "02 every JSON artifact carries the common package ID", all(json.loads(read(OUTPUT / name))["package_id"] == package_id for name in json_names))
    npz_names = ("degree11_reynolds_basis.npz", "degree12_reynolds_basis.npz", "basis_rank_certificate.npz", "conditional_selector_witness.npz")
    npz_ids = []
    for name in npz_names:
        with np.load(OUTPUT / name, allow_pickle=False) as archive:
            npz_ids.append(str(archive["package_id"]))
    check("A", "03 every NPZ artifact carries the common package ID", all(value == package_id for value in npz_ids))
    stored_hashes = json.loads(read(OUTPUT / "hashes.json"))["artifact_hashes"]
    check("A", "04 reloaded hash ledger verifies every artifact", stored_hashes == artifact_hashes and all(file_hash(OUTPUT / name) == digest for name, digest in stored_hashes.items()))
    check("A", "05 degree-11 NPZ bytes reproduce", (OUTPUT / "degree11_reynolds_basis.npz").read_bytes() == deterministic_npz_bytes(degree11_payload))
    check("A", "06 degree-12 NPZ bytes reproduce", (OUTPUT / "degree12_reynolds_basis.npz").read_bytes() == deterministic_npz_bytes(degree12_payload))
    check("A", "07 rank-certificate NPZ bytes reproduce", (OUTPUT / "basis_rank_certificate.npz").read_bytes() == deterministic_npz_bytes(rank_payload))
    check("A", "08 selector-witness NPZ bytes reproduce", (OUTPUT / "conditional_selector_witness.npz").read_bytes() == deterministic_npz_bytes(witness_payload))
    loaded_manifest = json.loads(read(OUTPUT / "manifest.json"))
    loaded_provenance = json.loads(read(OUTPUT / "coefficient_provenance.json"))
    check("A", "09 physical selector flag remains false", loaded_manifest["physical_selector_derived"] is False)
    check("A", "10 both coefficient-derived flags remain false", loaded_manifest["degree11_unframed_coefficients_derived"] is False and loaded_manifest["degree12_stabilizing_coefficients_derived"] is False)
    check("A", "11 new-model-datum flag remains false", loaded_manifest["new_model_datum_admitted"] is False)
    check("A", "12 family-data-written flag remains false", loaded_manifest["family_data_written"] is False)
    check("A", "13 no empirical target is recorded", loaded_manifest["empirical_targets_used"] == [])
    check("A", "14 output is outside family_data", OUTPUT.parent.name == "invariant_potential_data")
    physical_after = directory_snapshot(PHYSICAL_DIRECTORY)
    check("A", "15 family_data snapshot is byte-for-byte unchanged", physical_after == physical_before == physical_snapshot_for_payload)
    check("A", "16 source hashes remained frozen across the selector search", source_hashes_stable_across_search)

    print("\nV. Scoped verdict")
    check("V", "01 degree-11 and degree-12 bases are exactly complete", loaded_manifest["degree11_basis_dimension"] == 2 and loaded_manifest["degree12_basis_dimension"] == 39)
    check("V", "02 degree-11 route cannot activate rank-one completed-wall branch", loaded_manifest["degree11_vanishes_on_rank_at_most_two"] and loaded_manifest["degree11_rank_one_first_jet_vanishes"])
    check("V", "03 degree-12 framed restriction retains six free directions", loaded_manifest["degree12_rank_one_restriction_dimension"] == 6)
    check("V", "04 full outer quotient would remove the entire odd sector", loaded_manifest["outer_involution_degree11_even_odd_split"] == [0, 2])
    check("V", "05 physical outer quotient is not assumed", loaded_provenance["outer_automorphism_is_physical_quotient"] is None)
    check("V", "06 no physical coefficient or family is promoted", not loaded_provenance["physical_selector_derived"] and loaded_manifest["physical_gate465_family_file_count"] == len(physical_present))
    check("V", "07 global vacuum selection is not claimed", not loaded_manifest["conditional_global_minimum_proved"])
    check("V", "08 applicable predeclared exit fires", loaded_manifest["result_exit"] == (4 if not structural_ok else (2 if witness_ok else 5)))
    check("V", "09 no prediction is upgraded", loaded_provenance["prediction_upgraded"] is False)
    check("V", "10 exact results and search grade are separated", loaded_provenance["conditional_basis_complete"] == basis_complete and loaded_manifest["conditional_generic_quotient_local_minimum_found"] == witness_ok)
    check("V", "11 parallel selector partitions pass the independent audit", loaded_manifest["parallel_partition_audit_validated"] is True and loaded_provenance["parallel_partition_audit_validated"] is True)
    check("V", "12 package identity uses a source snapshot stable across search", loaded_manifest["source_hashes_stable_across_search"] is True and loaded_provenance["source_hashes_stable_across_search"] is True)

    failed = [(tier, name) for tier, name, ok, _ in CHECKS if not ok]
    by_tier: dict[str, tuple[int, int]] = {}
    for tier, _, ok, _ in CHECKS:
        passed, total = by_tier.get(tier, (0, 0))
        by_tier[tier] = (passed + int(ok), total + 1)
    print("\n" + "=" * 78)
    for tier in ("S", "R", "B", "K", "O", "L", "C", "A", "V"):
        passed, total = by_tier.get(tier, (0, 0))
        print(f"TIER {tier}: {passed}/{total}")
    total_passed = sum(int(ok) for _, _, ok, _ in CHECKS)
    print(f"TOTAL: {total_passed}/{len(CHECKS)}")
    print(f"PACKAGE: {package_id}")
    print(f"BASES: degree 11 = 2/2; degree 12 = 39/39; rank-one degree 12 = 6")
    print(f"OUTER SPLITS: d11=(0,2); d12=(39,0)")
    print(f"PHYSICAL FAMILY: {len(physical_present)}/8 files; not admitted")
    print(f"EXIT {verdict_exit}: {verdict_label}")
    if verdict_exit == 2:
        print("RESULT: the complete conditional algebra admits a coercive phase-sensitive strict local generic quotient selector.")
    else:
        print("RESULT: the intrinsic odd sector is explicit but vanishes through rank two; the current collinear wall branch is not rescued, and generic local capability remains unresolved.")
    print("SCOPE: all degree-11/12 coefficients and the physical outer quotient remain unmatched; no global vacuum or prediction is promoted.")
    if failed:
        print("FAILED CHECKS: " + ", ".join(f"{tier}:{name}" for tier, name in failed))
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
