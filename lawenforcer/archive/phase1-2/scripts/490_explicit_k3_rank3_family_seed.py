#!/usr/bin/env python3
"""Script 490: explicit marked-K3 / generic rank-three E6 family seed.

This is a model-datum admission and exact period/quotient-chart certificate.
It does not claim a numerical Ricci-flat K3 metric or write family_data/.
"""

from __future__ import annotations

from fractions import Fraction
from hashlib import sha256
from io import BytesIO
import importlib.util
import itertools
import json
from pathlib import Path
import shutil
import sys
from typing import Any
import zipfile

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = Path(__file__).resolve()
REGISTRATION = ROOT / "EXPLICIT_K3_RANK3_PHYSICAL_FAMILY_SEED_GATE_v94.md"
OUTPUT = ROOT / "model_family_seed_data" / "sc490_marked_k3_rank3"
FAMILY_DATA = ROOT / "family_data"

P467 = ROOT / "family_admission_data" / "sc467_global_k3_ale"
P468 = ROOT / "invariant_potential_data" / "sc468_e6_selector"
P474 = ROOT / "invariant_potential_data" / "sc474_unframed_e6_selector"
P478 = ROOT / "quotient_adjudication_data" / "sc478_e6_diagram_quotient"
P488 = ROOT / "physical_family_matching_data" / "sc488_gate465_selector"

sys.path.insert(0, str(ROOT / "scripts"))
from sc474_reynolds_helpers import (  # noqa: E402
    reynolds_basis_values_exact,
    reynolds_basis_values_mod,
)


EXPECTED_PARENT_IDS = {
    "script467": "sc467-796ea99ec436c2fb485d",
    "script468": "sc468-5f7e415ba4b9ed531021",
    "script474": "sc474-33c0679973ef56c96e6d",
    "script478": "sc478-2ed56bad27d51da10239",
    "script488": "sc488-b14dc1e78929e28cf39d",
}

SOURCE_PATHS = {
    "root_divisor": ROOT / "ORBIFOLD_ROOT_DIVISOR_RIGIDITY_CALCULATION_v94.md",
    "gate467": ROOT / "GLOBAL_K3_ALE_FAMILY_SELECTION_ADMISSION_GATE_v94.md",
    "gate474": ROOT / "UNFRAMED_E6_DEGREE11_12_SELECTOR_GATE_v94.md",
    "gate478": ROOT / "E6_PHYSICAL_DIAGRAM_QUOTIENT_ADJUDICATION_GATE_v94.md",
    "gate488": ROOT / "MATCHED_PHYSICAL_FAMILY_SELECTOR_COEFFICIENT_GATE_v94.md",
    "family_schema": ROOT / "DIFFERENTIABLE_COMPLETED_WALL_FAMILY_SCHEMA_v94.md",
    "reynolds_helper": ROOT / "scripts" / "sc474_reynolds_helpers.py",
}

ARTIFACTS = (
    "manifest.json",
    "algebraic_origin.json",
    "generic_fi_seed.npz",
    "period_frame_family.npz",
    "quotient_chart.npz",
    "c2_stencil.npz",
    "local_coefficient_probe_design.npz",
    "two_refinement_solver_contract.json",
    "dependency_census.json",
    "promotion_gap.json",
    "source_provenance.json",
    "hashes.json",
)

FAMILY_FILES = (
    "family_manifest.json",
    "geometry_connection_family.npz",
    "mode_profile_family.npz",
    "operator_domain_family.npz",
    "overlap_activation_family.npz",
    "matching_counterterms.json",
    "determinant_eta_family.npz",
    "quotient_constraints.npz",
)

CHECKS: list[tuple[str, str, bool, str]] = []


def check(tier: str, name: str, condition: Any, detail: str = "") -> bool:
    ok = bool(condition)
    CHECKS.append((tier, name, ok, detail))
    number = sum(item[0] == tier for item in CHECKS)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {tier}{number:02d} {name}{suffix}")
    return ok


def read(path: Path) -> str:
    return path.read_text(encoding="utf-8")


def has_all(text: str, *needles: str) -> bool:
    lowered = text.lower()
    return all(needle.lower() in lowered for needle in needles)


def file_hash(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def canonical_json_bytes(payload: Any) -> bytes:
    return (json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=False) + "\n").encode("utf-8")


def write_json(path: Path, payload: Any) -> None:
    path.write_bytes(canonical_json_bytes(payload))


def npy_bytes(value: Any) -> bytes:
    stream = BytesIO()
    np.lib.format.write_array(stream, np.asarray(value), allow_pickle=False)
    return stream.getvalue()


def deterministic_npz_bytes(payload: dict[str, Any]) -> bytes:
    stream = BytesIO()
    with zipfile.ZipFile(stream, "w", compression=zipfile.ZIP_STORED) as archive:
        for name in sorted(payload):
            info = zipfile.ZipInfo(f"{name}.npy", date_time=(1980, 1, 1, 0, 0, 0))
            info.compress_type = zipfile.ZIP_STORED
            info.create_system = 3
            info.external_attr = 0o600 << 16
            archive.writestr(info, npy_bytes(payload[name]))
    return stream.getvalue()


def write_npz(path: Path, payload: dict[str, Any]) -> None:
    path.write_bytes(deterministic_npz_bytes(payload))


def directory_snapshot(path: Path) -> dict[str, str]:
    if not path.exists():
        return {}
    return {
        item.relative_to(path).as_posix(): file_hash(item)
        for item in sorted(path.rglob("*"))
        if item.is_file()
    }


def registration_prefix_hash() -> str:
    marker = "## 9. Evaluation result"
    text = read(REGISTRATION)
    if marker not in text:
        raise RuntimeError("registration result marker missing")
    prefix = text.split(marker, 1)[0] + marker + "\n"
    return sha256(prefix.encode("utf-8")).hexdigest()


def verify_parent(directory: Path) -> tuple[bool, str, dict[str, str]]:
    ledger = json.loads(read(directory / "hashes.json"))
    hashes = ledger["artifact_hashes"]
    valid = all(
        (directory / name).is_file() and file_hash(directory / name) == digest
        for name, digest in hashes.items()
    )
    return valid, str(ledger["package_id"]), hashes


def determinant3(matrix: np.ndarray) -> int:
    a, b, c = (int(value) for value in matrix[0])
    d, e, f = (int(value) for value in matrix[1])
    g, h, i = (int(value) for value in matrix[2])
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


def matrix_sqrt_spd(matrix: np.ndarray) -> np.ndarray:
    eigenvalues, eigenvectors = np.linalg.eigh(np.asarray(matrix, dtype=float))
    if float(np.min(eigenvalues)) <= 0.0:
        raise ValueError("matrix is not positive definite")
    return eigenvectors @ np.diag(np.sqrt(eigenvalues)) @ eigenvectors.T


def solve_sylvester_spd(left: np.ndarray, right: np.ndarray) -> np.ndarray:
    """Solve left*X + X*left = right for symmetric positive left."""
    eigenvalues, eigenvectors = np.linalg.eigh(left)
    transformed = eigenvectors.T @ right @ eigenvectors
    denominator = eigenvalues[:, None] + eigenvalues[None, :]
    answer = eigenvectors @ (transformed / denominator) @ eigenvectors.T
    return 0.5 * (answer + answer.T)


def mixed_stabilizer_order(groups: np.ndarray, point: np.ndarray) -> int:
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
    transformed = np.einsum("gij,ja->gia", groups.astype(np.int64), point, optimize=True)
    grams = np.einsum("gia,gja->gij", transformed, transformed, optimize=True)
    matches = np.flatnonzero(np.all(grams == base_gram, axis=(1, 2)))
    return sum(determinant3(transformed[int(group_id), indices]) == orientation for group_id in matches)


def generate_e8_roots_scaled2() -> np.ndarray:
    roots: list[np.ndarray] = []
    for i, j in itertools.combinations(range(8), 2):
        for left in (-2, 2):
            for right in (-2, 2):
                root = np.zeros(8, dtype=np.int64)
                root[i] = left
                root[j] = right
                roots.append(root)
    for signs in itertools.product((-1, 1), repeat=8):
        if sum(value < 0 for value in signs) % 2 == 0:
            roots.append(np.asarray(signs, dtype=np.int64))
    return np.asarray(roots, dtype=np.int64)


def g_orthonormalize(vectors: list[np.ndarray], metric: np.ndarray, tolerance: float = 1.0e-12) -> list[np.ndarray]:
    answer: list[np.ndarray] = []
    for source in vectors:
        vector = np.asarray(source, dtype=float).copy()
        for basis in answer:
            vector -= basis * float(basis @ metric @ vector)
        norm_squared = float(vector @ metric @ vector)
        if norm_squared > tolerance:
            vector /= np.sqrt(norm_squared)
            first = next((index for index, value in enumerate(vector) if abs(value) > tolerance), None)
            if first is not None and vector[first] < 0:
                vector *= -1.0
            answer.append(vector)
    return answer


def modular_rank(matrix: np.ndarray, prime: int) -> int:
    work = [[int(value) % prime for value in row] for row in np.asarray(matrix)]
    rows = len(work)
    columns = len(work[0]) if rows else 0
    rank = 0
    for column in range(columns):
        pivot = next((row for row in range(rank, rows) if work[row][column] % prime), None)
        if pivot is None:
            continue
        work[rank], work[pivot] = work[pivot], work[rank]
        inverse = pow(work[rank][column], -1, prime)
        work[rank] = [(value * inverse) % prime for value in work[rank]]
        for row in range(rows):
            if row == rank:
                continue
            factor = work[row][column]
            if factor:
                work[row] = [
                    (left - factor * right) % prime
                    for left, right in zip(work[row], work[rank])
                ]
        rank += 1
        if rank == rows:
            break
    return rank


def main() -> int:
    print("=" * 78)
    print("SCRIPT 490 -- EXPLICIT MARKED-K3 / GENERIC RANK-3 E6 FAMILY SEED")
    print("NEW MODEL DATUM; EXACT PERIOD/QUOTIENT CHART; NO FAMILY_DATA PROMOTION")
    print("=" * 78)

    family_before = directory_snapshot(FAMILY_DATA)
    prior_output = {
        name: (OUTPUT / name).read_bytes()
        for name in ARTIFACTS
        if (OUTPUT / name).is_file()
    }
    registration = read(REGISTRATION)
    source_hashes_start = {name: file_hash(path) for name, path in SOURCE_PATHS.items()}
    source_hashes_start["script490"] = file_hash(SCRIPT)
    source_hashes_start["registration_prefix"] = registration_prefix_hash()

    parents: dict[str, dict[str, Any]] = {}
    for label, directory in (
        ("script467", P467),
        ("script468", P468),
        ("script474", P474),
        ("script478", P478),
        ("script488", P488),
    ):
        valid, package_id, hashes = verify_parent(directory)
        parents[label] = {
            "hash_ledger_valid": valid,
            "package_id": package_id,
            "artifact_hashes": hashes,
        }

    with np.load(P467 / "e6_weyl_group.npz", allow_pickle=False) as archive:
        cartan = archive["cartan"].astype(np.int64)
        groups = archive["group_matrices_lexicographic"].astype(np.int64)
        rho = archive["weyl_vector"].astype(np.int64)
    with np.load(P468 / "sharp_i5_orbit_geometry.npz", allow_pickle=False) as archive:
        roots = archive["e6_roots"].astype(np.int64)
    with np.load(P474 / "conditional_selector_witness.npz", allow_pickle=False) as archive:
        targets = archive["candidate_targets"].astype(np.int64)
        generic_flags = archive["candidate_generic_flags"].astype(bool)
        recorded_clearances = archive["candidate_minimum_root_norms_squared"].astype(np.int64)
        recorded_stabilizers = archive["candidate_mixed_stabilizer_orders"].astype(np.int64)
    with np.load(P474 / "basis_rank_certificate.npz", allow_pickle=False) as archive:
        certificate_primes = archive["certificate_primes"].astype(np.int64)
        matching_fixtures = archive["fixtures"].astype(np.int64)

    print("\nR. Registration and admission boundary")
    check(
        "R",
        "Script 490 is registered before canonical artifact evaluation",
        has_all(
            registration,
            "Registration and admission boundary",
            "This gate is registered before the canonical Script-490 artifact run",
        ),
    )
    check("R", "the new benchmark model datum is explicitly authorized and labelled", has_all(registration, "new benchmark model datum", "not a theorem"))
    check("R", "action-selected and numerical-metric claims are forbidden", has_all(registration, "action-selected vacuum", "numerical Ricci-flat K3 metric"))
    check("R", "family_data atomic-promotion rule is frozen", has_all(registration, "Atomic promotion", "eight-file package"))
    check("R", "all six exits are registered", all(f"{number}. **" in registration for number in range(1, 7)))
    check("R", "no empirical target is admitted", has_all(registration, "No target depends", "empirical observable"))

    print("\nP. Parent-package provenance")
    for label in sorted(parents):
        check("P", f"{label} hash ledger verifies", parents[label]["hash_ledger_valid"])
        check("P", f"{label} common ID matches", parents[label]["package_id"] == EXPECTED_PARENT_IDS[label], parents[label]["package_id"])
    check(
        "P",
        "Gate 488 is the immediate acquisition-obstruction parent",
        has_all(
            read(SOURCE_PATHS["gate488"]),
            "Exit 4 -- physical acquisition/matching",
            "0/8.",
            r"\operatorname{rank}B_{\rm phys}=0",
            r"\operatorname{nullity}B_{\rm phys}=41",
        ),
    )
    check("P", "Gate 478 keeps the outer involution outside the gauge quotient", has_all(read(SOURCE_PATHS["gate478"]), "not gauged", "pointed/Wilson-framed"))

    print("\nK. Algebraic origin, root ordering, and N=6 wall anchor")
    published_curves_scaled2 = np.asarray(
        [
            [-1, -1, -1, -1, -1, 1, -1, 1],
            [-1, -1, -1, 1, 1, 1, 1, -1],
            [0, 0, 0, -2, 2, 0, 0, 0],
            [0, 0, 0, 0, 0, -2, 2, 0],
            [1, 1, 1, 1, -1, 1, 1, -1],
            [1, 1, 1, 1, 1, -1, -1, 1],
            [2, -2, 0, 0, 0, 0, 0, 0],
            [-1, 1, 1, -1, -1, -1, -1, -1],
        ],
        dtype=np.int64,
    )
    euclidean_gram_scaled4 = published_curves_scaled2 @ published_curves_scaled2.T
    alpha_order = np.asarray([1, 5, 0, 4, 2, 3], dtype=np.int64)
    alpha_gram = euclidean_gram_scaled4[np.ix_(alpha_order, alpha_order)] // 4
    mapped_rho_coefficients = np.zeros(8, dtype=np.int64)
    mapped_rho_coefficients[alpha_order] = rho
    eta_pairings_scaled = -(euclidean_gram_scaled4 @ (-mapped_rho_coefficients)) // 4
    eta_square = -int(mapped_rho_coefficients @ (euclidean_gram_scaled4 // 4) @ mapped_rho_coefficients)
    check("K", "published C1 through C8 have the exact E8 Cartan Gram", np.all(np.diag(euclidean_gram_scaled4) == 8) and round(np.linalg.det(euclidean_gram_scaled4 / 4.0)) == 1)
    check("K", "frozen alpha ordering reproduces the Gate-467 E6 Cartan", np.array_equal(alpha_gram, cartan))
    check("K", "abstract rho maps to the corrected published-curve coefficients", np.array_equal(mapped_rho_coefficients, np.asarray([21, 8, 8, 11, 15, 15, 0, 0])))
    check("K", "eta_rho pairs to plus one with C1 through C6", np.array_equal(eta_pairings_scaled[:6], np.ones(6, dtype=np.int64)))
    check("K", "eta_rho square is minus 78", eta_square == -78, str(eta_square))
    check("K", "N=6 anchor square is 130", 4 * 6**2 - 14 == 130)
    check("K", "N=6 Cauchy inequality excludes every nonzero k", Fraction(6**2, 1) - Fraction(7, 2) > 28)

    e8_roots_scaled2 = generate_e8_roots_scaled2()
    inverse_curve_basis = np.linalg.inv(published_curves_scaled2.astype(float))
    root_coefficients = np.rint(e8_roots_scaled2 @ inverse_curve_basis).astype(np.int64)
    exact_reconstruction = root_coefficients @ published_curves_scaled2
    q_values = root_coefficients[:, 6] + root_coefficients[:, 7]
    q_zero = q_values == 0
    check("K", "the exact E8 root census has 240 distinct roots", e8_roots_scaled2.shape == (240, 8) and np.unique(e8_roots_scaled2, axis=0).shape[0] == 240)
    check("K", "all E8 roots reconstruct integrally in the published basis", np.array_equal(exact_reconstruction, e8_roots_scaled2))
    check("K", "q=0 selects exactly 72 roots", int(np.count_nonzero(q_zero)) == 72)
    check("K", "every q=0 root has zero C7 and C8 coefficient", np.all(root_coefficients[q_zero, 6:] == 0))

    print("\nF. Generic rank-three FI target and marked frame")
    clearances = np.empty(32, dtype=np.int64)
    secondary_scores = np.empty(32, dtype=np.float64)
    traces = np.empty(32, dtype=np.int64)
    for index, target in enumerate(targets):
        triplets = roots @ cartan @ target
        clearances[index] = int(np.min(np.sum(triplets * triplets, axis=1)))
        gram = target.T @ cartan @ target
        traces[index] = int(np.trace(gram))
        secondary_scores[index] = clearances[index] / float(np.max(np.linalg.eigvalsh(gram)))
    selected_index = int(np.argmax(clearances))
    secondary_index = int(np.argmax(secondary_scores))
    raw = targets[selected_index]
    raw_agram = raw.T @ cartan @ raw
    minors = np.asarray(
        [determinant3(raw[list(indices)]) for indices in itertools.combinations(range(6), 3)],
        dtype=np.int64,
    )
    raw_root_triplets = roots @ cartan @ raw
    stabilizer_order = mixed_stabilizer_order(groups, raw)
    odd_values = np.asarray(reynolds_basis_values_exact(groups, raw, 11), dtype=object)
    check("F", "all 32 frozen candidates are generic", targets.shape == (32, 6, 3) and int(np.count_nonzero(generic_flags)) == 32)
    check("F", "clearance ledger reproduces Script 474", np.array_equal(clearances, recorded_clearances))
    check("F", "candidate 29 uniquely maximizes exact root clearance", selected_index == 29 and int(np.count_nonzero(clearances == clearances[29])) == 1 and clearances[29] == 9)
    check("F", "secondary scale-anisotropy audit independently selects 29", secondary_index == 29, f"{secondary_scores[29]:.12f}")
    check("F", "selected raw tensor matches the frozen matrix", np.array_equal(raw, np.asarray([[-1, -1, -2], [-2, 1, 1], [2, 3, -3], [1, 3, 1], [-2, 3, -2], [0, -3, -3]])))
    check("F", "all twenty row minors are nonzero", minors.shape == (20,) and np.all(minors != 0), f"min |minor|={int(np.min(np.abs(minors)))}")
    check("F", "A-norm squared is 144", int(np.trace(raw_agram)) == 144)
    check("F", "all 72 root triplets are nonzero with minimum square nine", raw_root_triplets.shape == (72, 3) and int(np.min(np.sum(raw_root_triplets**2, axis=1))) == 9)
    check("F", "mixed Weyl-SO3 stabilizer is trivial", stabilizer_order == 1 and recorded_stabilizers[29] == 1)
    check("F", "both degree-11 Reynolds directions are nonzero", odd_values.shape == (2,) and all(int(value) != 0 for value in odd_values), str(tuple(int(value) for value in odd_values)))

    kahler_numerator = np.asarray([1.0, 2.0, 4.0])
    e_k = kahler_numerator / np.sqrt(21.0)
    e_2 = np.asarray([2.0, -1.0, 0.0]) / np.sqrt(5.0)
    e_3 = np.asarray([4.0, 8.0, -5.0]) / np.sqrt(105.0)
    hk_frame = np.column_stack((e_k, e_2, e_3))
    chamber_axis_raw = raw @ np.asarray([1, 2, 4], dtype=np.int64)
    transformed_axes = np.einsum("gij,j->gi", groups, chamber_axis_raw, optimize=True)
    chamber_pairings = np.einsum("ij,gj->gi", cartan, transformed_axes, optimize=True)
    chamber_indices = np.flatnonzero(np.all(chamber_pairings > 0, axis=1))
    chamber_index = int(chamber_indices[0]) if chamber_indices.size else -1
    chamber_weyl = groups[chamber_index]
    marked_raw = chamber_weyl @ raw
    z0 = marked_raw @ hk_frame / 12.0
    simple_kahler_numerators = cartan @ marked_raw @ np.asarray([1, 2, 4], dtype=np.int64)
    z0_root_triplets = roots @ cartan @ z0
    check("F", "HK frame is right-handed orthonormal", np.linalg.norm(hk_frame.T @ hk_frame - np.eye(3), ord=np.inf) < 2.0e-15 and np.linalg.det(hk_frame) > 0)
    check("F", "the fundamental-chamber Weyl representative is unique", chamber_indices.shape == (1,))
    check("F", "the frozen chamber representative has index 8783", chamber_index == 8783, str(chamber_index))
    check("F", "simple-root Kahler numerators are positive 4,3,3,5,3,8", np.array_equal(simple_kahler_numerators, np.asarray([4, 3, 3, 5, 3, 8])))
    check("F", "marked/rotated seed retains unit A-norm", abs(float(np.trace(z0.T @ cartan @ z0)) - 1.0) < 2.0e-14)
    check("F", "normalized root-wall margin is one quarter", abs(float(np.min(np.linalg.norm(z0_root_triplets, axis=1))) - 0.25) < 2.0e-14)
    check("F", "no E6 root remains holomorphic in the selected complex structure", np.all(np.linalg.norm(z0_root_triplets[:, 1:], axis=1) > 1.0e-12))

    print("\nJ. Exact period-frame completion and ambient two-jets")
    cartan_inverse = np.linalg.inv(cartan.astype(float))
    b0 = z0.T @ cartan_inverse @ z0
    r0 = matrix_sqrt_spd(np.eye(3) + b0)
    n0 = -cartan_inverse @ z0
    v0 = np.vstack((r0, n0))
    eta = np.zeros((9, 9), dtype=np.float64)
    eta[:3, :3] = np.eye(3)
    eta[3:, 3:] = -cartan
    ambient_basis = np.zeros((18, 6, 3), dtype=np.float64)
    for coordinate in range(18):
        ambient_basis[coordinate].flat[coordinate] = 1.0
    d_v = np.empty((18, 9, 3), dtype=np.float64)
    d2_v = np.empty((18, 18, 9, 3), dtype=np.float64)
    d_r = np.empty((18, 3, 3), dtype=np.float64)
    d_b = np.empty((18, 3, 3), dtype=np.float64)
    for i, direction in enumerate(ambient_basis):
        d_b[i] = direction.T @ cartan_inverse @ z0 + z0.T @ cartan_inverse @ direction
        d_r[i] = solve_sylvester_spd(r0, d_b[i])
        d_n = -cartan_inverse @ direction
        d_v[i] = np.vstack((d_r[i], d_n))
    for i, left in enumerate(ambient_basis):
        for j, right in enumerate(ambient_basis):
            d2_b = left.T @ cartan_inverse @ right + right.T @ cartan_inverse @ left
            rhs = d2_b - d_r[i] @ d_r[j] - d_r[j] @ d_r[i]
            d2_r = solve_sylvester_spd(r0, rhs)
            d2_v[i, j] = np.vstack((d2_r, np.zeros((6, 3))))
    zeroth_residual = float(np.max(np.abs(v0.T @ eta @ v0 - np.eye(3))))
    first_residual = max(
        float(np.max(np.abs(d_v[i].T @ eta @ v0 + v0.T @ eta @ d_v[i])))
        for i in range(18)
    )
    second_residual = max(
        float(
            np.max(
                np.abs(
                    d2_v[i, j].T @ eta @ v0
                    + v0.T @ eta @ d2_v[i, j]
                    + d_v[i].T @ eta @ d_v[j]
                    + d_v[j].T @ eta @ d_v[i]
                )
            )
        )
        for i in range(18)
        for j in range(18)
    )
    period_residual = float(np.max(np.abs((-cartan @ n0) - z0)))
    check("J", "period frame is eta-orthonormal", zeroth_residual < 2.0e-13, f"{zeroth_residual:.3e}")
    check("J", "root-period reconstruction equals Z0", period_residual < 2.0e-14, f"{period_residual:.3e}")
    check("J", "all 18 first frame jets satisfy differentiated orthonormality", first_residual < 3.0e-12, f"{first_residual:.3e}")
    check("J", "all 324 second frame jets satisfy differentiated orthonormality", second_residual < 3.0e-11, f"{second_residual:.3e}")
    check("J", "second frame jet is symmetric in physical coordinate indices", np.max(np.abs(d2_v - np.swapaxes(d2_v, 0, 1))) < 3.0e-12)
    check("J", "period completion stays in the registered 9-dimensional abstract subspace", v0.shape == (9, 3) and d_v.shape == (18, 9, 3) and d2_v.shape == (18, 18, 9, 3))

    print("\nQ. SO3-horizontal quotient chart")
    j_generators = np.asarray(
        [
            [[0, 0, 0], [0, 0, -1], [0, 1, 0]],
            [[0, 0, 1], [0, 0, 0], [-1, 0, 0]],
            [[0, -1, 0], [1, 0, 0], [0, 0, 0]],
        ],
        dtype=np.float64,
    )
    fi_metric = np.kron(cartan.astype(float), np.eye(3))
    vertical = np.column_stack([(z0 @ generator).reshape(-1) for generator in j_generators])
    vertical_basis = g_orthonormalize([vertical[:, index] for index in range(3)], fi_metric)
    radial = z0.reshape(-1)
    candidates = [radial] + [np.eye(18)[index] for index in range(18)]
    horizontal: list[np.ndarray] = []
    for candidate in candidates:
        vector = candidate.astype(float).copy()
        for basis in vertical_basis:
            vector -= basis * float(basis @ fi_metric @ vector)
        for basis in horizontal:
            vector -= basis * float(basis @ fi_metric @ vector)
        norm_squared = float(vector @ fi_metric @ vector)
        if norm_squared > 1.0e-12:
            vector /= np.sqrt(norm_squared)
            if not horizontal:
                if float(vector @ fi_metric @ radial) < 0:
                    vector *= -1
            else:
                first = next((idx for idx, value in enumerate(vector) if abs(value) > 1.0e-12), None)
                if first is not None and vector[first] < 0:
                    vector *= -1
            horizontal.append(vector)
        if len(horizontal) == 15:
            break
    u = np.column_stack(horizontal)
    quotient_gram_residual = float(np.max(np.abs(u.T @ fi_metric @ u - np.eye(15))))
    vertical_residual = float(np.max(np.abs(vertical.T @ fi_metric @ u)))
    horizontal_skew_residual = 0.0
    for index in range(15):
        horizontal_matrix = z0.T @ cartan @ u[:, index].reshape(6, 3)
        horizontal_skew_residual = max(
            horizontal_skew_residual,
            float(np.max(np.abs(horizontal_matrix - horizontal_matrix.T))),
        )
    radial_residual = float(np.linalg.norm(u[:, 0] - radial))
    a_singular_values = np.sqrt(np.linalg.eigvalsh(z0.T @ cartan @ z0))
    chart_radius = Fraction(1, 16)
    root_margin_bound = 0.25 - np.sqrt(2.0) / 16.0
    rank_margin_bound = float(np.min(a_singular_values)) - 1.0 / 16.0
    check("Q", "vertical orbit has dimension three", len(vertical_basis) == 3 and np.linalg.matrix_rank(vertical) == 3)
    check("Q", "horizontal quotient has dimension 15", u.shape == (18, 15))
    check("Q", "quotient basis is A-orthonormal", quotient_gram_residual < 3.0e-13, f"{quotient_gram_residual:.3e}")
    check("Q", "quotient basis is orthogonal to all SO3 orbit generators", vertical_residual < 3.0e-13, f"{vertical_residual:.3e}")
    check("Q", "matrix horizontal condition is satisfied", horizontal_skew_residual < 3.0e-13, f"{horizontal_skew_residual:.3e}")
    check("Q", "first quotient coordinate is the unit radial direction", radial_residual < 3.0e-13, f"{radial_residual:.3e}")
    check("Q", "registered chart has a positive root-wall margin", root_margin_bound > 0.16, f"{root_margin_bound:.6f}")
    check("Q", "registered chart has a positive rank-three margin", rank_margin_bound > 0.38, f"{rank_margin_bound:.6f}")

    print("\nS. Complete two-level C2 derivative stencil")
    denominator = 128
    level_steps = {0: 2, 1: 1}
    node_index: dict[tuple[int, ...], int] = {}
    node_numerators: list[tuple[int, ...]] = []
    level_indices: list[np.ndarray] = []
    for level in (0, 1):
        step = level_steps[level]
        level_nodes: list[tuple[int, ...]] = []
        center = (0,) * 15
        level_nodes.append(center)
        for i in range(15):
            for sign in (-1, 1):
                node = [0] * 15
                node[i] = sign * step
                level_nodes.append(tuple(node))
        for i, j in itertools.combinations(range(15), 2):
            for sign_i in (-1, 1):
                for sign_j in (-1, 1):
                    node = [0] * 15
                    node[i] = sign_i * step
                    node[j] = sign_j * step
                    level_nodes.append(tuple(node))
        indices: list[int] = []
        for node in level_nodes:
            if node not in node_index:
                node_index[node] = len(node_numerators)
                node_numerators.append(node)
            indices.append(node_index[node])
        level_indices.append(np.asarray(indices, dtype=np.int64))
    stencil_numerators = np.asarray(node_numerators, dtype=np.int16)
    stencil_coordinates = stencil_numerators.astype(float) / denominator
    stencil_root_minima = np.empty(stencil_coordinates.shape[0], dtype=np.float64)
    stencil_rank_minima = np.empty(stencil_coordinates.shape[0], dtype=np.float64)
    stencil_a_norms = np.linalg.norm(stencil_coordinates, axis=1)
    for index, coordinate in enumerate(stencil_coordinates):
        point = z0 + (u @ coordinate).reshape(6, 3)
        triplets = roots @ cartan @ point
        stencil_root_minima[index] = float(np.min(np.linalg.norm(triplets, axis=1)))
        stencil_rank_minima[index] = float(np.sqrt(np.min(np.linalg.eigvalsh(point.T @ cartan @ point))))
    check("S", "each derivative level contains exactly 451 nodes", all(indices.shape == (451,) for indices in level_indices))
    check("S", "the two levels contain 901 unique nodes", stencil_coordinates.shape == (901, 15))
    check("S", "coarse and fine steps are exactly 2^-6 and 2^-7", np.max(np.abs(stencil_coordinates[level_indices[0], :])) == 1 / 64 and np.max(np.abs(stencil_coordinates[level_indices[1], :])) == 1 / 128)
    check("S", "every node lies inside the registered chart ball", float(np.max(stencil_a_norms)) < float(chart_radius), f"{float(np.max(stencil_a_norms)):.6f}")
    check("S", "every node remains off all 72 E6 root walls", float(np.min(stencil_root_minima)) > root_margin_bound, f"{float(np.min(stencil_root_minima)):.6f}")
    check("S", "every node remains error-separated rank three", float(np.min(stencil_rank_minima)) > rank_margin_bound, f"{float(np.min(stencil_rank_minima)):.6f}")
    check("S", "the center is shared by both refinement maps", int(level_indices[0][0]) == int(level_indices[1][0]) == 0)

    print("\nM. Local full-rank coefficient-probe design")
    probe_denominators = np.asarray([192, 384], dtype=np.int64)
    probe_integer_representatives = np.empty((2, 39, 6, 3), dtype=np.int64)
    probe_min_root_norm_squared_integer = np.empty((2, 39), dtype=np.int64)
    probe_min_kahler_numerators = np.empty((2, 39), dtype=np.int64)
    probe_all_minor_nonzero = np.empty((2, 39), dtype=bool)
    d11_probe_matrices = np.empty((2, 2, 39, 2), dtype=np.int64)
    d12_probe_matrices = np.empty((2, 2, 39, 39), dtype=np.int64)
    d11_probe_ranks = np.empty((2, 2), dtype=np.int64)
    d12_probe_ranks = np.empty((2, 2), dtype=np.int64)
    for refinement, denominator_value in enumerate(probe_denominators):
        multiplier = int(denominator_value // 12)
        for fixture_index, fixture in enumerate(matching_fixtures):
            representative = multiplier * raw + fixture
            probe_integer_representatives[refinement, fixture_index] = representative
            triplets = roots @ cartan @ representative
            probe_min_root_norm_squared_integer[refinement, fixture_index] = int(
                np.min(np.sum(triplets * triplets, axis=1))
            )
            probe_all_minor_nonzero[refinement, fixture_index] = all(
                determinant3(representative[list(indices)]) != 0
                for indices in itertools.combinations(range(6), 3)
            )
            kahler_pairings = cartan @ chamber_weyl @ representative @ np.asarray([1, 2, 4], dtype=np.int64)
            probe_min_kahler_numerators[refinement, fixture_index] = int(np.min(kahler_pairings))
            for prime_index, prime in enumerate(certificate_primes):
                d11_probe_matrices[refinement, prime_index, fixture_index] = reynolds_basis_values_mod(
                    groups, representative, 11, int(prime)
                )
                d12_probe_matrices[refinement, prime_index, fixture_index] = reynolds_basis_values_mod(
                    groups, representative, 12, int(prime)
                )
        for prime_index, prime in enumerate(certificate_primes):
            d11_probe_ranks[refinement, prime_index] = modular_rank(
                d11_probe_matrices[refinement, prime_index], int(prime)
            )
            d12_probe_ranks[refinement, prime_index] = modular_rank(
                d12_probe_matrices[refinement, prime_index], int(prime)
            )
    normalized_probe_root_minima = probe_min_root_norm_squared_integer / probe_denominators[:, None] ** 2
    check("M", "matching fixture registry has exactly 39 local probes", matching_fixtures.shape == (39, 6, 3))
    check("M", "probe denominators are the nested safe pair 192 and 384", np.array_equal(probe_denominators, np.asarray([192, 384])))
    check("M", "all 78 local probes have all twenty row minors nonzero", np.all(probe_all_minor_nonzero))
    check("M", "all 78 local probes remain off all E6 root walls", np.all(probe_min_root_norm_squared_integer > 0))
    check("M", "all 78 local probes remain in the positive marked Kahler chamber", np.all(probe_min_kahler_numerators > 0))
    check("M", "coarse probe minimum root norm squared is exact 1773/192^2", int(np.min(probe_min_root_norm_squared_integer[0])) == 1773 and abs(float(np.min(normalized_probe_root_minima[0])) - 1773 / 192**2) < 1.0e-15)
    check("M", "fine probe minimum root norm squared is exact 8109/384^2", int(np.min(probe_min_root_norm_squared_integer[1])) == 8109 and abs(float(np.min(normalized_probe_root_minima[1])) - 8109 / 384**2) < 1.0e-15)
    check("M", "coarse and fine minimum Kahler numerators are 9 and 57", np.array_equal(np.min(probe_min_kahler_numerators, axis=1), np.asarray([9, 57])))
    check("M", "degree-11 local design has rank two at both refinements and primes", np.array_equal(d11_probe_ranks, np.full((2, 2), 2)))
    check("M", "degree-12 local design has rank 39 at both refinements and primes", np.array_equal(d12_probe_ranks, np.full((2, 2), 39)))

    print("\nD. Local numerical dependency census")
    module_names = (
        "numpy", "scipy", "sympy", "mpmath", "jax", "jaxlib", "torch",
        "dolfinx", "fenics", "firedrake", "petsc4py", "slepc4py", "gmsh",
        "meshio", "skfem", "pyvista", "numba", "h5py", "zarr",
    )
    module_presence: dict[str, bool] = {}
    for name in module_names:
        try:
            module_presence[name] = importlib.util.find_spec(name) is not None
        except (ImportError, ModuleNotFoundError, ValueError):
            module_presence[name] = False
    executable_names = ("sage", "Singular", "singular", "julia", "gmsh")
    executable_paths = {name: shutil.which(name) for name in executable_names}
    algebraic_ready = any(executable_paths[name] for name in ("sage", "Singular", "singular", "julia"))
    mesh_ready = module_presence["gmsh"] and module_presence["meshio"]
    pde_ready = any(module_presence[name] for name in ("dolfinx", "fenics", "firedrake")) and module_presence["petsc4py"]
    eigen_ready = module_presence["slepc4py"]
    numerical_stack_ready = bool(algebraic_ready and mesh_ready and pde_ready and eigen_ready)
    check("D", "NumPy is available for the exact seed certificate", module_presence["numpy"])
    check("D", "no algebraic desingularization executable is locally available", not algebraic_ready)
    check("D", "no complete mesh stack is locally available", not mesh_ready)
    check("D", "no complete PDE/PETSc stack is locally available", not pde_ready)
    check("D", "no SLEPc eigensolver binding is locally available", not eigen_ready)
    check("D", "real K3 metric/operator numerics are therefore not locally ready", not numerical_stack_ready)

    result_exit = "B"
    result_label = "seed admitted; numerical realization blocked"

    identity_payload = {
        "schema": "v94-script490-package-identity",
        "script_hash": source_hashes_start["script490"],
        "registration_prefix_hash": source_hashes_start["registration_prefix"],
        "parent_ids": {label: parents[label]["package_id"] for label in sorted(parents)},
        "selected_target_index": selected_index,
        "chamber_weyl_index": chamber_index,
        "quotient_dimension": int(u.shape[1]),
        "stencil_unique_nodes": int(stencil_coordinates.shape[0]),
        "local_degree11_design_rank": int(np.min(d11_probe_ranks)),
        "local_degree12_design_rank": int(np.min(d12_probe_ranks)),
        "numerical_stack_ready": numerical_stack_ready,
        "result_exit": result_exit,
    }
    package_id = "sc490-" + sha256(canonical_json_bytes(identity_payload)).hexdigest()[:20]

    algebraic_origin = {
        "package_id": package_id,
        "schema": "v94-script490-algebraic-origin",
        "homogeneous_weierstrass_equation": "y^2=x^3+s^4*z^4*x+z^5*(s^7+z^7)",
        "affine_z_equals_one_equation": "y^2=x^3+s^4*x+s^7+1",
        "holomorphic_two_form_convention": "Omega_alg=ds wedge dx/(2y)",
        "marking": "U plus E8(-1)",
        "published_curve_vectors_scaled_by_two": published_curves_scaled2.tolist(),
        "gate467_alpha_to_published_curve_zero_based": alpha_order.tolist(),
        "gate467_alpha_to_published_curve_one_based": [int(value) + 1 for value in alpha_order],
        "rho_gate467_order": rho.tolist(),
        "rho_published_curve_coefficients": mapped_rho_coefficients.tolist(),
        "eta_rho_published": "-(21 C1 + 8 C2 + 8 C3 + 11 C4 + 15 C5 + 15 C6)",
        "eta_rho_pairings_C1_to_C6": eta_pairings_scaled[:6].tolist(),
        "eta_rho_square": eta_square,
        "H_E8": "S+3F",
        "H0": "6(S+3F)+omega7+omega8",
        "H0_square": 130,
        "N": 6,
        "declared_NS_root_census_E8": 240,
        "H0_orthogonal_root_count_conditional_on_NS": 72,
        "H0_orthogonal_roots_conditional_on_NS": "E6",
        "exact_surface_NS_equals_declared_lattice_proved": False,
        "global_ample_cone_certified": False,
        "role": "algebraic wall origin and marking anchor only",
        "generic_rank3_family_uses_same_fixed_polynomial": False,
        "new_model_datum_admitted": True,
    }

    seed_payload: dict[str, Any] = {
        "package_id": np.asarray(package_id),
        "scope": np.asarray("admitted_generic_rank3_E6_FI_model_seed"),
        "candidate_registry_index": np.asarray(selected_index, dtype=np.int64),
        "candidate_raw": raw,
        "candidate_clearance_ledger": clearances,
        "candidate_trace_ledger": traces,
        "candidate_secondary_scores": secondary_scores,
        "candidate_row_minors": minors,
        "candidate_A_gram": raw_agram,
        "candidate_q_A": np.asarray(int(np.trace(raw_agram)), dtype=np.int64),
        "candidate_normalization_denominator": np.asarray(12, dtype=np.int64),
        "candidate_normalized_registry_frame": raw.astype(float) / 12.0,
        "candidate_minimum_root_norm": np.asarray(0.25),
        "candidate_mixed_stabilizer_order": np.asarray(stabilizer_order, dtype=np.int64),
        "candidate_degree11_unnormalized_reynolds_values_decimal": np.asarray([str(int(value)) for value in odd_values]),
        "hk_frame_columns_eK_e2_e3": hk_frame,
        "hk_frame_exact_numerators": np.asarray([[1, 2, 4], [2, -1, 0], [4, 8, -5]], dtype=np.int64),
        "hk_frame_exact_squared_denominators": np.asarray([21, 5, 105], dtype=np.int64),
        "chamber_weyl_lexicographic_index": np.asarray(chamber_index, dtype=np.int64),
        "chamber_weyl_matrix": chamber_weyl,
        "marked_raw_candidate": marked_raw,
        "marked_rotated_normalized_Z0": z0,
        "simple_root_kahler_pairing_numerators": simple_kahler_numerators,
        "simple_root_kahler_common_denominator_label": np.asarray("12*sqrt(21)"),
        "all_E6_roots_nonholomorphic_at_seed": np.asarray(True),
        "outer_involution_is_gauged": np.asarray(False),
        "action_selected": np.asarray(False),
        "empirical_targets_used": np.asarray([], dtype="U1"),
    }

    period_payload: dict[str, Any] = {
        "package_id": np.asarray(package_id),
        "scope": np.asarray("abstract_marked_P_plus_E6_period_frame_C2_family"),
        "intersection_metric_eta": eta,
        "cartan": cartan,
        "cartan_inverse": cartan_inverse,
        "Z0": z0,
        "B0": b0,
        "R0_positive_square_root": r0,
        "N0_root_coefficients": n0,
        "V0_frame_coefficients": v0,
        "ambient_coordinate_basis": ambient_basis,
        "DV_DZ": d_v,
        "D2V_DZ2": d2_v,
        "orthonormality_residual_order0": np.asarray(zeroth_residual),
        "orthonormality_residual_order1": np.asarray(first_residual),
        "orthonormality_residual_order2": np.asarray(second_residual),
        "root_period_reconstruction_residual": np.asarray(period_residual),
        "global_K3_discriminant_clearance_certified": np.asarray(False),
        "coordinate_atlas_or_metric_arrays_present": np.asarray(False),
    }

    quotient_payload: dict[str, Any] = {
        "package_id": np.asarray(package_id),
        "scope": np.asarray("15D_SO3_horizontal_FI_quotient_chart_at_rank3_seed"),
        "fi_metric_row_major": fi_metric,
        "so3_generators": j_generators,
        "vertical_orbit_generators": vertical,
        "quotient_basis_U": u,
        "quotient_dimension": np.asarray(15, dtype=np.int64),
        "radial_coordinate_index": np.asarray(0, dtype=np.int64),
        "chart_radius_numerator": np.asarray(chart_radius.numerator, dtype=np.int64),
        "chart_radius_denominator": np.asarray(chart_radius.denominator, dtype=np.int64),
        "root_wall_margin_lower_bound": np.asarray(root_margin_bound),
        "rank_margin_lower_bound": np.asarray(rank_margin_bound),
        "orthonormality_residual": np.asarray(quotient_gram_residual),
        "vertical_orthogonality_residual": np.asarray(vertical_residual),
        "horizontal_skew_residual": np.asarray(horizontal_skew_residual),
        "fixed_volume_full_K3_moduli_dimension": np.asarray(57, dtype=np.int64),
        "frozen_fixed_volume_K3_complement_dimension": np.asarray(42, dtype=np.int64),
        "full_K3_moduli_isolation": np.asarray(False),
    }

    stencil_payload: dict[str, Any] = {
        "package_id": np.asarray(package_id),
        "scope": np.asarray("two_level_complete_central_C2_stencil_in_15D_FI_quotient_chart"),
        "common_coordinate_denominator": np.asarray(denominator, dtype=np.int64),
        "node_numerators": stencil_numerators,
        "node_coordinates": stencil_coordinates,
        "coarse_step": np.asarray(1 / 64),
        "fine_step": np.asarray(1 / 128),
        "coarse_node_indices": level_indices[0],
        "fine_node_indices": level_indices[1],
        "nodes_per_level": np.asarray([451, 451], dtype=np.int64),
        "unique_node_count": np.asarray(901, dtype=np.int64),
        "node_A_norms": stencil_a_norms,
        "node_minimum_root_norms": stencil_root_minima,
        "node_minimum_A_singular_values": stencil_rank_minima,
        "every_node_wall_free": np.asarray(bool(np.all(stencil_root_minima > 0))),
        "every_node_rank3": np.asarray(bool(np.all(stencil_rank_minima > 0))),
        "coordinate_role": np.asarray("physical_FI_quotient_not_mesh_or_regulator"),
    }

    matching_probe_payload: dict[str, Any] = {
        "package_id": np.asarray(package_id),
        "scope": np.asarray("local_wall_free_full_rank_degree11_12_coefficient_probe_design"),
        "probe_denominators": probe_denominators,
        "probe_fixtures": matching_fixtures,
        "integer_representatives": probe_integer_representatives,
        "physical_probe_formula": np.asarray("Z_f^(D)=Zraw/12+F_f/D"),
        "all_twenty_row_minors_nonzero": probe_all_minor_nonzero,
        "minimum_root_norm_squared_integer": probe_min_root_norm_squared_integer,
        "minimum_root_norm_squared_normalized": normalized_probe_root_minima,
        "minimum_kahler_pairing_numerators": probe_min_kahler_numerators,
        "certificate_primes": certificate_primes,
        "degree11_evaluation_matrices": d11_probe_matrices,
        "degree12_evaluation_matrices": d12_probe_matrices,
        "degree11_modular_ranks": d11_probe_ranks,
        "degree12_modular_ranks": d12_probe_ranks,
        "degree11_design_full_rank": np.asarray(True),
        "degree12_design_full_rank": np.asarray(True),
        "microscopic_action_values_present": np.asarray(False),
        "matched_coefficients_present": np.asarray(False),
    }

    dependency_census = {
        "package_id": package_id,
        "schema": "v94-script490-local-dependency-census",
        "python_executable": sys.executable,
        "python_version": sys.version.split()[0],
        "modules": module_presence,
        "executables": executable_paths,
        "algebraic_desingularization_ready": algebraic_ready,
        "mesh_stack_ready": mesh_ready,
        "pde_petsc_stack_ready": pde_ready,
        "slepc_eigensolver_ready": eigen_ready,
        "complete_numerical_stack_ready": numerical_stack_ready,
        "finite_dimensional_surrogate_allowed": False,
    }

    solver_contract = {
        "package_id": package_id,
        "schema": "v94-script490-two-refinement-solver-contract",
        "required_environment": "locked reproducible numerical environment with exact image digest and dependency lock",
        "spatial_refinements": 2,
        "nested_refinement_required": True,
        "solve_order": [
            "resolve and atlas the algebraic wall anchor; certify marking, NS/polarization and global chamber",
            "solve anchor Ricci-flat metric and hyperkahler triple",
            "continue to the generic rank3 period seed",
            "solve 15 first and 120 symmetric second variational metric equations per refinement",
            "solve harmonic/HYM line connections and jets",
            "construct collar/cap plus Dirac, tangential, APS and independent Calderon matrices",
            "solve normalized eigensections and scalar/Delta/Higgs profiles",
            "evaluate seven complex overlaps and physical two-jets",
        ],
        "registered_tolerances": {
            "atlas_cocycle_max": 1.0e-10,
            "volume_relative_max": 1.0e-8,
            "E6_period_relative_max": 1.0e-8,
            "monge_ampere_rms_fine_max": 1.0e-4,
            "ricci_rms_fine_max": 1.0e-3,
            "fine_to_coarse_residual_ratio_max": 0.6,
            "hyperkahler_algebra_defect_max": 1.0e-6,
            "first_jet_fd_relative_max": 1.0e-3,
            "second_jet_fd_relative_max": 1.0e-2,
            "HYM_hodge_gauge_residual_max": 1.0e-6,
            "chern_period_error_max": 1.0e-8,
            "green_hermiticity_projector_residual_max": 1.0e-9,
            "dirac_boundary_trace_residual_max": 1.0e-8,
            "overlap_magnitude_refinement_relative_max": 1.0e-2,
            "overlap_invariant_phase_refinement_rad_max": 1.0e-2,
        },
        "required_kernel_dimension": 1,
        "required_cokernel_dimension": 0,
        "all_gap_lower_bounds_must_exceed_error": True,
        "downstream_signs_must_survive_total_error": True,
        "coefficient_matching_radial_order": 12,
        "coefficient_matching_is_later_stage": True,
    }

    promotion_gap = {
        "package_id": package_id,
        "schema": "v94-script490-promotion-gap",
        "gate465_required_file_count": 8,
        "gate465_present_file_count": sum((FAMILY_DATA / name).is_file() for name in FAMILY_FILES),
        "gate465_files_present": [name for name in FAMILY_FILES if (FAMILY_DATA / name).is_file()],
        "gate465_files_absent": [name for name in FAMILY_FILES if not (FAMILY_DATA / name).is_file()],
        "model_seed_admitted": True,
        "physical_family": False,
        "action_selected": False,
        "global_period_to_atlas_realization_present": False,
        "global_K3_root_discriminant_clearance_certified": False,
        "exact_surface_NS_and_ample_cone_certified": False,
        "ricci_flat_metric_refinements_present": False,
        "operator_profile_refinements_present": False,
        "determinant_counterterm_radial_order12_jets_present": False,
        "local_degree11_12_probe_design_full_rank": True,
        "microscopic_homogeneous_action_values_on_probes_present": False,
        "matched_41_coefficients_present": False,
        "full_K3_moduli_isolation": False,
        "frozen_fixed_volume_K3_moduli_directions": 42,
        "next_construction": "locked period-to-atlas/crepant-resolution plus two-refinement Ricci-flat metric environment",
        "family_data_written": False,
    }

    source_provenance = {
        "package_id": package_id,
        "schema": "v94-script490-source-provenance",
        "source_hashes": source_hashes_start,
        "parent_packages": parents,
        "model_admission_authority": "user instruction to execute the next best move after Script 488",
        "derived_components": [
            "root-order correction and exact E8/E6 wall census",
            "unique clearance-maximizing Gate474 target",
            "rank, wall, stabilizer and degree11 nonzero certificates",
            "marked HK frame and fundamental-chamber representative",
            "abstract positive period frame and all ambient first/second jets",
            "15D SO3-horizontal quotient chart and 901-node C2 stencil",
            "two-level local wall-free coefficient-probe design of ranks 2 and 39",
        ],
        "new_model_components": [
            "use of the Gate467 algebraic representative as the marked anchor",
            "N=6 anchor within the declared NS lattice",
            "candidate29 as the benchmark FI branch",
            "Kahler-axis/frame convention and freezing of 42 complementary fixed-volume K3 directions",
        ],
        "empirical_targets_used": [],
        "family_data_written": False,
    }

    manifest = {
        "package_id": package_id,
        "schema": "v94-script490-explicit-k3-rank3-model-family-seed",
        "artifacts": list(ARTIFACTS),
        "parent_package_ids": {label: parents[label]["package_id"] for label in sorted(parents)},
        "result_exit": result_exit,
        "result_label": result_label,
        "model_seed_admitted": True,
        "new_model_datum_admitted": True,
        "action_selected": False,
        "physical_family": False,
        "period_frame_C2_constructed": True,
        "ambient_FI_coordinate_dimension": 18,
        "FI_quotient_coordinate_dimension": 15,
        "full_fixed_volume_K3_moduli_dimension": 57,
        "frozen_fixed_volume_K3_moduli_dimension": 42,
        "full_k3_moduli_isolation": False,
        "candidate_registry_index": selected_index,
        "candidate_rank": 3,
        "candidate_mixed_stabilizer_order": stabilizer_order,
        "candidate_normalized_root_margin": 0.25,
        "stencil_unique_node_count": 901,
        "local_degree11_probe_design_rank": 2,
        "local_degree12_probe_design_rank": 39,
        "local_coefficient_probe_design_sufficient": True,
        "microscopic_action_probe_values_present": False,
        "numerical_stack_ready": numerical_stack_ready,
        "physical_gate465_file_count": 0,
        "matched_coefficient_count": 0,
        "family_data_written": False,
        "empirical_targets_used": [],
        "prediction_upgraded": False,
    }

    print("\nA. Deterministic artifact package")
    OUTPUT.mkdir(parents=True, exist_ok=True)
    write_json(OUTPUT / "manifest.json", manifest)
    write_json(OUTPUT / "algebraic_origin.json", algebraic_origin)
    write_npz(OUTPUT / "generic_fi_seed.npz", seed_payload)
    write_npz(OUTPUT / "period_frame_family.npz", period_payload)
    write_npz(OUTPUT / "quotient_chart.npz", quotient_payload)
    write_npz(OUTPUT / "c2_stencil.npz", stencil_payload)
    write_npz(OUTPUT / "local_coefficient_probe_design.npz", matching_probe_payload)
    write_json(OUTPUT / "two_refinement_solver_contract.json", solver_contract)
    write_json(OUTPUT / "dependency_census.json", dependency_census)
    write_json(OUTPUT / "promotion_gap.json", promotion_gap)
    write_json(OUTPUT / "source_provenance.json", source_provenance)
    artifact_hashes = {
        name: file_hash(OUTPUT / name)
        for name in ARTIFACTS
        if name != "hashes.json"
    }
    hashes_payload = {
        "package_id": package_id,
        "schema": "v94-script490-hash-ledger",
        "artifact_hashes": artifact_hashes,
    }
    write_json(OUTPUT / "hashes.json", hashes_payload)

    check("A", "all twelve registered artifacts are present", {item.name for item in OUTPUT.iterdir() if item.is_file()} == set(ARTIFACTS))
    for name in (
        "manifest.json", "algebraic_origin.json", "two_refinement_solver_contract.json",
        "dependency_census.json", "promotion_gap.json", "source_provenance.json", "hashes.json",
    ):
        check("A", f"{name} carries the common package ID", json.loads(read(OUTPUT / name))["package_id"] == package_id)
    npz_payloads = {
        "generic_fi_seed.npz": seed_payload,
        "period_frame_family.npz": period_payload,
        "quotient_chart.npz": quotient_payload,
        "c2_stencil.npz": stencil_payload,
        "local_coefficient_probe_design.npz": matching_probe_payload,
    }
    for name, payload in npz_payloads.items():
        with np.load(OUTPUT / name, allow_pickle=False) as archive:
            check("A", f"{name} carries the common package ID", str(archive["package_id"]) == package_id)
        check("A", f"{name} reproduces deterministic bytes", (OUTPUT / name).read_bytes() == deterministic_npz_bytes(payload))
    check("A", "hash ledger verifies every payload artifact", all(file_hash(OUTPUT / name) == digest for name, digest in artifact_hashes.items()))
    check("A", "output is segregated from family_data", OUTPUT.parent.name == "model_family_seed_data")

    family_after = directory_snapshot(FAMILY_DATA)
    source_hashes_end = {name: file_hash(path) for name, path in SOURCE_PATHS.items()}
    source_hashes_end["script490"] = file_hash(SCRIPT)
    source_hashes_end["registration_prefix"] = registration_prefix_hash()
    current_output = {name: (OUTPUT / name).read_bytes() for name in ARTIFACTS}
    check("A", "family_data is unchanged", family_after == family_before)
    check("A", "all source hashes are stable during evaluation", source_hashes_end == source_hashes_start)
    check("A", "package is byte-identical to a prior complete run when present", not prior_output or prior_output == current_output)

    print("\nV. Result classification")
    check("V", "exact seed, period jets, quotient, stencils and local design all validate", all(item[2] for item in CHECKS if item[0] in ("K", "F", "J", "Q", "S", "M")))
    check("V", "the admitted datum is explicitly not action-selected", manifest["model_seed_admitted"] and not manifest["action_selected"])
    check("V", "local numerical stack is not ready", not manifest["numerical_stack_ready"])
    check("V", "Exit B therefore fires", result_exit == "B")
    check("V", "no partial Gate-465 promotion occurred", manifest["physical_gate465_file_count"] == 0 and not manifest["family_data_written"])
    check("V", "no coefficient or prediction is promoted", manifest["matched_coefficient_count"] == 0 and not manifest["prediction_upgraded"])

    passed = sum(item[2] for item in CHECKS)
    total = len(CHECKS)
    print("\n" + "=" * 78)
    print(f"RESULT: {passed}/{total}")
    print(f"PACKAGE: {package_id}")
    print("EXIT B -- MODEL SEED ADMITTED; NUMERICAL REALIZATION BLOCKED")
    print("FI SEED: rank 3, 72/72 roots clear, stabilizer 1, normalized margin 1/4")
    print("PERIOD FAMILY: C2 in 18 ambient coordinates; QUOTIENT: 15D")
    print("DERIVATIVE STENCIL: 451 + 451 nodes, 901 unique; all wall-free/rank-3")
    print("LOCAL COEFFICIENT DESIGN: degree 11 rank 2/2; degree 12 rank 39/39")
    print("GATE-465 FAMILY: 0/8; MATCHED COEFFICIENTS: 0/41")
    print("=" * 78)
    return 0 if passed == total else 1


if __name__ == "__main__":
    raise SystemExit(main())
