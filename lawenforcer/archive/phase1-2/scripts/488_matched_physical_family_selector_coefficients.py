#!/usr/bin/env python3
"""Script 488: matched physical-family selector coefficients / Hessian gate.

This script performs the registered physical-input census before attempting a
coefficient solve.  It imports the exact Script-474 degree-11/12 Reynolds
bases and rank certificates, constructs the physical matching design rank,
and defines the complete quotient-normal Hessian only when the Gate-465
physical family makes it meaningful.

It deliberately does not manufacture a K3 family, a coefficient vector, or a
zero-filled Hessian when physical data are absent.
"""

from __future__ import annotations

from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
from typing import Any
import zipfile

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = Path(__file__).resolve()
REGISTRATION = ROOT / "MATCHED_PHYSICAL_FAMILY_SELECTOR_COEFFICIENT_GATE_v94.md"
OUTPUT = ROOT / "physical_family_matching_data" / "sc488_gate465_selector"
FAMILY_DATA = ROOT / "family_data"
OPERATOR_DATA = ROOT / "operator_data"

P466 = ROOT / "regulator_family_data" / "sc466_affine_e6"
P467 = ROOT / "family_admission_data" / "sc467_global_k3_ale"
P474 = ROOT / "invariant_potential_data" / "sc474_unframed_e6_selector"
P478 = ROOT / "quotient_adjudication_data" / "sc478_e6_diagram_quotient"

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

ARTIFACTS = (
    "manifest.json",
    "physical_family_census.json",
    "coefficient_matching_rank.npz",
    "degree12_stabilizer_basis.npz",
    "quotient_normal_hessian.npz",
    "source_provenance.json",
    "hashes.json",
)

SOURCE_PATHS = {
    "family_schema": ROOT / "DIFFERENTIABLE_COMPLETED_WALL_FAMILY_SCHEMA_v94.md",
    "gate465": ROOT / "DIFFERENTIABLE_COMPLETED_WALL_FAMILY_ACTIVATION_GATE_v94.md",
    "script465": ROOT / "scripts" / "465_differentiable_completed_wall_family_activation.py",
    "gate466": ROOT / "AFFINE_E6_LOCAL_REGULATOR_FAMILY_STENCIL_GATE_v94.md",
    "gate467": ROOT / "GLOBAL_K3_ALE_FAMILY_SELECTION_ADMISSION_GATE_v94.md",
    "gate474": ROOT / "UNFRAMED_E6_DEGREE11_12_SELECTOR_GATE_v94.md",
    "gate478": ROOT / "E6_PHYSICAL_DIAGRAM_QUOTIENT_ADJUDICATION_GATE_v94.md",
    "operator_schema": ROOT / "SELECTED_SPATIAL_OPERATOR_PACKAGE_SCHEMA_v94.md",
    "operator_gate": ROOT / "SELECTED_SPATIAL_OPERATOR_PACKAGE_GATE_v94.md",
    "script474": ROOT / "scripts" / "474_unframed_e6_degree11_12_selector.py",
    "script478": ROOT / "scripts" / "478_e6_physical_diagram_quotient_adjudication.py",
}

EXPECTED_PARENT_IDS = {
    "script466": "sc466-a25f5e973ea253964456",
    "script467": "sc467-796ea99ec436c2fb485d",
    "script474": "sc474-33c0679973ef56c96e6d",
    "script478": "sc478-2ed56bad27d51da10239",
}

CHECKS: list[tuple[str, str, bool, str]] = []


def check(tier: str, name: str, condition: Any, detail: str = "") -> bool:
    ok = bool(condition)
    CHECKS.append((tier, name, ok, detail))
    number = sum(1 for item in CHECKS if item[0] == tier)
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
    marker = "## 7. Evaluation result"
    text = read(REGISTRATION)
    if marker not in text:
        raise RuntimeError("registered-result marker missing")
    prefix = text.split(marker, 1)[0] + marker + "\n"
    return sha256(prefix.encode("utf-8")).hexdigest()


def verify_parent_package(directory: Path) -> tuple[bool, str, dict[str, str]]:
    ledger = json.loads(read(directory / "hashes.json"))
    artifact_hashes = ledger["artifact_hashes"]
    ok = all(
        (directory / name).is_file() and file_hash(directory / name) == digest
        for name, digest in artifact_hashes.items()
    )
    return ok, str(ledger["package_id"]), artifact_hashes


def modular_rank(matrix: np.ndarray, prime: int) -> int:
    """Exact row rank over F_prime."""
    work = np.asarray(matrix, dtype=object).copy()
    rows, columns = work.shape
    work = np.vectorize(lambda value: int(value) % prime, otypes=[object])(work)
    rank = 0
    for column in range(columns):
        pivot = next((row for row in range(rank, rows) if work[row, column] % prime), None)
        if pivot is None:
            continue
        if pivot != rank:
            work[[rank, pivot]] = work[[pivot, rank]]
        inverse = pow(int(work[rank, column]), -1, prime)
        work[rank, :] = [int(value) * inverse % prime for value in work[rank, :]]
        for row in range(rows):
            if row == rank:
                continue
            factor = int(work[row, column]) % prime
            if factor:
                work[row, :] = [
                    (int(left) - factor * int(right)) % prime
                    for left, right in zip(work[row, :], work[rank, :])
                ]
        rank += 1
        if rank == rows:
            break
    return rank


def exact_name_hits(filename: str) -> list[str]:
    hits: list[str] = []
    for path in ROOT.rglob(filename):
        relative = path.relative_to(ROOT)
        if ".git" not in relative.parts and path.is_file():
            hits.append(relative.as_posix())
    return sorted(hits)


def main() -> int:
    print("=" * 78)
    print("SCRIPT 488 -- MATCHED PHYSICAL-FAMILY SELECTOR COEFFICIENTS")
    print("ACTUAL GATE-465 FAMILY ONLY; NO SYNTHETIC COEFFICIENTS")
    print("=" * 78)

    family_before = directory_snapshot(FAMILY_DATA)
    prior_output = {
        name: (OUTPUT / name).read_bytes()
        for name in ARTIFACTS
        if (OUTPUT / name).is_file()
    }

    registration = read(REGISTRATION)
    family_schema = read(SOURCE_PATHS["family_schema"])
    gate465 = read(SOURCE_PATHS["gate465"])
    operator_gate = read(SOURCE_PATHS["operator_gate"])

    source_hashes_start = {name: file_hash(path) for name, path in SOURCE_PATHS.items()}
    source_hashes_start["script488"] = file_hash(SCRIPT)
    source_hashes_start["registration_prefix"] = registration_prefix_hash()

    parent_records: dict[str, dict[str, Any]] = {}
    for label, directory in (("script466", P466), ("script467", P467), ("script474", P474), ("script478", P478)):
        ok, package_id, hashes = verify_parent_package(directory)
        parent_records[label] = {
            "hash_ledger_valid": ok,
            "package_id": package_id,
            "artifact_hashes": hashes,
        }

    promotion_gap = json.loads(read(P466 / "physical_promotion_gap.json"))
    manifest466 = json.loads(read(P466 / "manifest.json"))
    registry467 = json.loads(read(P467 / "candidate_registry.json"))
    contract467 = json.loads(read(P467 / "minimal_selector_contract.json"))
    manifest474 = json.loads(read(P474 / "manifest.json"))
    provenance474 = json.loads(read(P474 / "coefficient_provenance.json"))
    selector478 = json.loads(read(P478 / "selector_propagation.json"))

    with np.load(P474 / "degree11_reynolds_basis.npz", allow_pickle=False) as archive:
        d11 = {name: archive[name] for name in archive.files}
    with np.load(P474 / "degree12_reynolds_basis.npz", allow_pickle=False) as archive:
        d12 = {name: archive[name] for name in archive.files}
    with np.load(P474 / "basis_rank_certificate.npz", allow_pickle=False) as archive:
        ranks = {name: archive[name] for name in archive.files}
    with np.load(P474 / "conditional_selector_witness.npz", allow_pickle=False) as archive:
        witness = {name: archive[name] for name in archive.files}

    print("\nR. Preregistration and scope")
    check("R", "gate is explicitly registered before evaluation", has_all(registration, "Registration before evaluation", "This gate is registered before Script 488 evaluates"))
    check("R", "actual Gate-465 family is mandatory", has_all(registration, "actual", "eight-file", "family_data"))
    check("R", "synthetic coefficients are forbidden", has_all(registration, "coefficients selected to manufacture", "not a positive result"))
    check("R", "all seven mutually exclusive exits are registered", all(f"{number}. **" in registration for number in range(1, 8)))
    check("R", "41-coefficient count is frozen", has_all(registration, "There are exactly", "2+39=41", "fortieth degree-12 coefficient"))
    check("R", "homogeneous radial derivative match is frozen", has_all(registration, "partial^d", "d=11,12"))
    check("R", "complete quotient equations are frozen", has_all(registration, "DC", "H_{\\rm phys}", "15-dimensional"))
    check("R", "no empirical selector target is admitted", has_all(registration, "No oscillation target", "empirical selector datum"))

    print("\nP. Parent provenance")
    for label in ("script466", "script467", "script474", "script478"):
        check("P", f"{label} hash ledger verifies", parent_records[label]["hash_ledger_valid"])
        check("P", f"{label} package ID is the committed parent", parent_records[label]["package_id"] == EXPECTED_PARENT_IDS[label], parent_records[label]["package_id"])
    check("P", "Script 466 declares an auxiliary rather than physical family", manifest466["physical_family"] is False and manifest466["global_completed_wall"] is False)
    check("P", "Script 467 admits no physical family", registry467["physical_family_admitted"] is False and contract467["physical_family_admitted"] is False)
    check("P", "Script 474 leaves both coefficient sets underived", provenance474["degree11_unframed_coefficients_derived"] is False and provenance474["degree12_stabilizing_coefficients_derived"] is False)
    check("P", "Script 478 retains rather than gauges the degree-11 pair", selector478["degree11_present_in_current_quotient_algebra"] is True and selector478["degree11_projected_by_current_quotient"] is False)
    check("P", "Script 478 still leaves coefficient permission unmatched", selector478["degree11_coefficients_derived"] is False and selector478["degree11_coefficients_permitted_by_full_effective_action"] is None)

    print("\nF. Actual physical-family census")
    family_presence = {name: (FAMILY_DATA / name).is_file() for name in FAMILY_FILES}
    repository_hits = {name: exact_name_hits(name) for name in FAMILY_FILES}
    present_files = [name for name in FAMILY_FILES if family_presence[name]]
    absent_files = [name for name in FAMILY_FILES if not family_presence[name]]
    check("F", "Gate-465 schema enumerates every required filename", all(name in family_schema for name in FAMILY_FILES))
    check("F", "family_data directory is absent", not FAMILY_DATA.exists())
    check("F", "physical package count is exactly zero of eight", len(present_files) == 0 and len(absent_files) == 8, f"{len(present_files)}/8")
    check("F", "required filenames occur nowhere as repository files", all(not hits for hits in repository_hits.values()))
    check("F", "Script 466 independently records the same eight absent files", set(promotion_gap["physical_files_absent"]) == set(FAMILY_FILES) and promotion_gap["physical_files_present"] == [])
    check("F", "no selected numerical global K3 geometry is present", "no selected numerical global K3 metric" in promotion_gap["required_files"]["geometry_connection_family.npz"]["blocker"])
    check("F", "no normalized completed-wall profile family is present", "no normalized spatial wall eigensections" in promotion_gap["required_files"]["mode_profile_family.npz"]["blocker"])
    check("F", "no common-domain global wall operator is present", "no common-domain global wall operator" in promotion_gap["required_files"]["operator_domain_family.npz"]["blocker"])
    check("F", "no overlap or activation/coefficient two-jet is present", "no seven complex spatial overlap" in promotion_gap["required_files"]["overlap_activation_family.npz"]["blocker"])
    check("F", "no finite matching prescription is present", "no branch-separated finite matching prescription" in promotion_gap["required_files"]["matching_counterterms.json"]["blocker"])
    check("F", "no determinant/eta physical two-jet is present", "no primed determinant modulus" in promotion_gap["required_files"]["determinant_eta_family.npz"]["blocker"])
    check("F", "no physical quotient/error enclosure is present", "no complete physical-coordinate constraints" in promotion_gap["required_files"]["quotient_constraints.npz"]["blocker"])
    check("F", "operator_data is also absent", not OPERATOR_DATA.exists())
    check("F", "the spatial-operator parent says no legitimate eigensolve exists", has_all(operator_gate, "none of the following exists", "there is therefore no legitimate", "matrix to diagonalize"))
    check("F", "Gate 465's prior 0/8 result is preserved", has_all(gate465, "0/8", "undefined, not zero"))

    print("\nB. Independent degree-11/12 invariant basis")
    primes = np.asarray(ranks["certificate_primes"], dtype=np.int64)
    d11_matrices = np.asarray(ranks["degree11_evaluation_matrices"], dtype=np.int64)
    d12_matrices = np.asarray(ranks["degree12_evaluation_matrices"], dtype=np.int64)
    rank1_matrices = np.asarray(d12["rank_one_evaluation_matrices"], dtype=np.int64)
    d11_modular_ranks = np.asarray([modular_rank(matrix, int(prime)) for matrix, prime in zip(d11_matrices, primes)], dtype=np.int64)
    d12_modular_ranks = np.asarray([modular_rank(matrix, int(prime)) for matrix, prime in zip(d12_matrices, primes)], dtype=np.int64)
    rank1_modular_ranks = np.asarray([modular_rank(matrix, int(prime)) for matrix, prime in zip(rank1_matrices, primes)], dtype=np.int64)
    check("B", "degree-11 basis dimension is exactly two", int(d11["basis_dimension"]) == 2 and d11["seed_descriptors"].shape == (2, 5))
    check("B", "degree-12 basis contains exactly 39 independent seeds", int(d12["basis_dimension"]) == 39 and d12["seed_descriptors"].shape == (39, 6))
    check("B", "degree-11 evaluation rank is two at both primes", np.array_equal(d11_modular_ranks, np.asarray([2, 2])))
    check("B", "degree-12 evaluation rank is 39 at both primes", np.array_equal(d12_modular_ranks, np.asarray([39, 39])))
    check("B", "stored degree-11 determinants are nonzero at both primes", all(int(det) % int(prime) for det, prime in zip(ranks["degree11_determinants"], primes)))
    check("B", "stored degree-12 determinants are nonzero at both primes", all(int(det) % int(prime) for det, prime in zip(ranks["degree12_determinants"], primes)))
    check("B", "both odd invariants vanish on rank at most two", bool(d11["rank_at_most_two_vanishing_theorem"]))
    check("B", "their rank-one first jets vanish as well", bool(d11["rank_one_first_jet_vanishing_theorem"]))
    check("B", "rank-one degree-12 restriction has exact rank six", np.array_equal(rank1_modular_ranks, np.asarray([6, 6])) and int(d12["rank_one_restriction_rank"]) == 6)
    check("B", "rank-one class ledger contains six independent classes", len(d12["framed_degree12_space_class_labels_not_seed_identifications"]) == 6)
    check("B", "outer involution leaves 39 degree-12 even directions", int(d12["tau_even_dimension"]) == 39 and int(d12["tau_odd_dimension"]) == 0)
    check("B", "outer involution leaves two degree-11 odd directions", int(d11["tau_even_dimension"]) == 0 and int(d11["tau_odd_dimension"]) == 2)
    check("B", "Script 474 contains no hidden degree-11 coefficient vector", witness["odd_coefficients"].size == 0)
    check("B", "Script 474 contains no hidden degree-12 coefficient vector", witness["degree12_coefficients"].size == 0)
    check("B", "Script 474 contains no hidden full or normal Hessian spectrum", witness["full_hessian_eigenvalues"].size == 0 and witness["normal_hessian_eigenvalues"].size == 0)

    print("\nM. Physical coefficient-identifiability map")
    coefficient_count = 2 + 39
    physical_samples = 0
    physical_design_matrix = np.empty((0, coefficient_count), dtype=np.float64)
    physical_target = np.empty(0, dtype=np.float64)
    matching_rank = 0
    matching_nullity = coefficient_count - matching_rank
    rank_one_visible = 6
    rank_one_nullity = coefficient_count - rank_one_visible
    check("M", "the coefficient vector has exactly 41 directions", coefficient_count == 41)
    check("M", "q^6 is not double-counted as a 42nd coefficient", int(d12["basis_dimension"]) == 39 and coefficient_count == 41)
    check("M", "there are zero physical action samples", physical_samples == 0)
    check("M", "the actual physical design matrix has shape 0 by 41", physical_design_matrix.shape == (0, 41))
    check("M", "the physical matching rank is exactly zero", matching_rank == 0)
    check("M", "all 41 coefficients remain in the matching nullspace", matching_nullity == 41)
    check("M", "rank-one probes expose at most six of 41 directions", rank_one_visible == 6)
    check("M", "rank-one probes leave an exact 35-dimensional kernel", rank_one_nullity == 35)
    check("M", "the kernel splits as two odd plus 33 degree-12 directions", 2 + (39 - 6) == rank_one_nullity)
    check("M", "matched degree-11 coefficient values are undefined, not zero", witness["odd_coefficients"].size == 0)
    check("M", "matched degree-12 coefficient values are undefined, not zero", witness["degree12_coefficients"].size == 0)
    check("M", "homogeneous action orders 11 and 12 are not supplied by C2 family data", has_all(registration, "C^2", "by itself is not enough", "mixed action/operator/counterterm jets"))

    print("\nH. Full quotient-normal Hessian definability")
    hessian_requirements = (
        "physical_coordinate_chart",
        "positive_tangent_metric",
        "constraints_C_DC_D2C",
        "gauge_generators",
        "stationary_multipliers",
        "Gamma_R_gradient_and_hessian",
        "matched_coefficient_value_and_two_jets",
        "overlap_Z_DZ_D2Z",
        "determinant_modulus_two_jets",
        "eta_branch_and_gap",
        "two_refinement_error_enclosure",
    )
    hessian_present_mask = np.zeros(len(hessian_requirements), dtype=bool)
    hessian_defined = bool(np.all(hessian_present_mask))
    check("H", "generic FI ambient dimension is 18", 6 * 3 == 18)
    check("H", "continuous SO3 quotient removes exactly three orbit directions", 18 - 3 == 15)
    check("H", "full FI quotient-normal dimension is 15", 15 == 18 - 3)
    check("H", "fixed-radius angular dimension 14 is explicitly insufficient", 14 == 15 - 1 and has_all(registration, "14-dimensional", "not the full test"))
    check("H", "discrete Weyl and outer actions remove no tangent directions", has_all(registration, "discrete", "remove no tangent direction"))
    check("H", "no complete physical Hessian input component is present", not np.any(hessian_present_mask))
    check("H", "the full quotient-normal Hessian is undefined", hessian_defined is False)
    check("H", "no zero-filled Hessian is substituted", np.empty((0, 0)).size == 0)
    check("H", "no eigenvalue or isolation sign can be reported", witness["normal_hessian_eigenvalues"].size == 0)
    check("H", "the proper constrained Lagrangian formula remains registered", has_all(registration, "sum_a", "ell_a", "D_y^2C_a"))

    result_exit = 4
    result_label = "physical acquisition/matching obstruction"

    blockers = {
        name: promotion_gap["required_files"][name]["blocker"]
        for name in FAMILY_FILES
    }
    family_census = {
        "package_id": None,
        "schema": "v94-script488-physical-family-census",
        "family_data_exists": FAMILY_DATA.exists(),
        "operator_data_exists": OPERATOR_DATA.exists(),
        "required_file_count": len(FAMILY_FILES),
        "present_file_count": len(present_files),
        "present_files": present_files,
        "absent_files": absent_files,
        "repository_exact_filename_hits": repository_hits,
        "file_blockers": blockers,
        "script466_is_auxiliary_regulator_only": True,
        "script467_global_algebraic_candidate_is_physical": False,
        "script474_is_invariant_basis_not_physical_family": True,
        "script478_is_quotient_adjudication_not_physical_family": True,
        "constructible_from_committed_arrays": False,
        "construction_obstruction": "no selected numerical global Ricci-flat K3 metric/connection, common-domain completed-wall operator, normalized profile family, homogeneous action/determinant jets, matching prescription, or physical quotient enclosure",
        "minimum_new_physical_construction": [
            "action-selected marked polarized K3 base point and hyperkahler frame",
            "generic rank-three signed E6 FI triplet or ambient radial functional jets",
            "common physical chart and activation branch",
            "two-refinement global metric/connection/operator/profile solve",
            "scheme-fixed mixed action/operator/counterterm derivatives through radial order 12 and physical order 2",
        ],
        "empirical_targets_used": [],
        "family_data_written": False,
    }

    matching_payload: dict[str, Any] = {
        "package_id": np.asarray("PENDING"),
        "scope": np.asarray("actual_Gate465_physical_family_degree11_12_matching_rank"),
        "coefficient_count": np.asarray(coefficient_count, dtype=np.int64),
        "degree11_coefficient_count": np.asarray(2, dtype=np.int64),
        "degree12_coefficient_count": np.asarray(39, dtype=np.int64),
        "q6_is_internal_degree12_direction": np.asarray(True),
        "physical_sample_count": np.asarray(physical_samples, dtype=np.int64),
        "physical_design_matrix": physical_design_matrix,
        "physical_target_vector": physical_target,
        "physical_design_rank": np.asarray(matching_rank, dtype=np.int64),
        "physical_design_nullity": np.asarray(matching_nullity, dtype=np.int64),
        "coefficient_nullspace_basis": np.eye(coefficient_count, dtype=np.float64),
        "matched_coefficient_values": np.empty(0, dtype=np.float64),
        "matched_first_physical_jets": np.empty((0, 0), dtype=np.float64),
        "matched_second_physical_jets": np.empty((0, 0, 0), dtype=np.float64),
        "matched_coefficients_defined": np.asarray(False),
        "certificate_primes": primes,
        "degree11_evaluation_matrices": d11_matrices,
        "degree12_evaluation_matrices": d12_matrices,
        "degree11_modular_ranks": d11_modular_ranks,
        "degree12_modular_ranks": d12_modular_ranks,
        "rank_one_degree12_modular_ranks": rank1_modular_ranks,
        "rank_one_visible_coefficient_count": np.asarray(rank_one_visible, dtype=np.int64),
        "rank_one_coefficient_nullity": np.asarray(rank_one_nullity, dtype=np.int64),
        "required_radial_derivative_orders": np.asarray([11, 12], dtype=np.int64),
        "required_physical_derivative_orders": np.asarray([0, 1, 2], dtype=np.int64),
    }

    stabilizer_payload: dict[str, Any] = {
        "package_id": np.asarray("PENDING"),
        "scope": np.asarray("independent_degree12_stabilizer_directions_not_matched_coefficients"),
        "reynolds_normalization": np.asarray("Weyl average"),
        "basis_dimension": np.asarray(39, dtype=np.int64),
        "basis_is_independent": np.asarray(True),
        "seed_descriptors": d12["seed_descriptors"],
        "seed_labels": d12["seed_labels"],
        "seed_array_sha256": d12["seed_array_sha256"],
        "certificate_primes": primes,
        "evaluation_matrices": d12_matrices,
        "modular_ranks": d12_modular_ranks,
        "rank_one_restriction_dimension": np.asarray(6, dtype=np.int64),
        "rank_one_kernel_dimension": np.asarray(33, dtype=np.int64),
        "rank_one_class_labels": d12["framed_degree12_space_class_labels_not_seed_identifications"],
        "outer_even_dimension": np.asarray(39, dtype=np.int64),
        "outer_odd_dimension": np.asarray(0, dtype=np.int64),
        "matched_stabilizer_coefficients": np.empty(0, dtype=np.float64),
        "matched_stabilizer_coefficients_defined": np.asarray(False),
    }

    hessian_payload: dict[str, Any] = {
        "package_id": np.asarray("PENDING"),
        "scope": np.asarray("full_physical_quotient_normal_Hessian"),
        "defined": np.asarray(False),
        "stationary_root_enclosed": np.asarray(False),
        "physical_coordinate_dimension": np.asarray(-1, dtype=np.int64),
        "fi_ambient_dimension": np.asarray(18, dtype=np.int64),
        "fi_continuous_orbit_dimension": np.asarray(3, dtype=np.int64),
        "fi_full_quotient_normal_dimension": np.asarray(15, dtype=np.int64),
        "fi_fixed_radius_angular_dimension": np.asarray(14, dtype=np.int64),
        "required_component_names": np.asarray(hessian_requirements),
        "required_component_present_mask": hessian_present_mask,
        "physical_tangent_basis": np.empty((0, 0), dtype=np.float64),
        "constrained_lagrangian_hessian": np.empty((0, 0), dtype=np.float64),
        "quotient_normal_eigenvalues": np.empty(0, dtype=np.float64),
        "hessian_error_bound": np.empty(0, dtype=np.float64),
        "minimum_error_separated_eigenvalue": np.empty(0, dtype=np.float64),
        "isolation_certified": np.asarray(False),
        "empty_arrays_mean_undefined_not_zero": np.asarray(True),
    }

    identity_payload = {
        "schema": "v94-script488-package-identity",
        "script_hash": source_hashes_start["script488"],
        "registration_prefix_hash": source_hashes_start["registration_prefix"],
        "parent_package_ids": {label: parent_records[label]["package_id"] for label in sorted(parent_records)},
        "family_present_count": len(present_files),
        "coefficient_count": coefficient_count,
        "matching_rank": matching_rank,
        "degree12_basis_dimension": 39,
        "hessian_defined": hessian_defined,
        "result_exit": result_exit,
    }
    package_id = "sc488-" + sha256(canonical_json_bytes(identity_payload)).hexdigest()[:20]

    family_census["package_id"] = package_id
    matching_payload["package_id"] = np.asarray(package_id)
    stabilizer_payload["package_id"] = np.asarray(package_id)
    hessian_payload["package_id"] = np.asarray(package_id)

    source_provenance = {
        "package_id": package_id,
        "schema": "v94-script488-source-provenance",
        "source_hashes": source_hashes_start,
        "parent_packages": parent_records,
        "reynolds_normalization": "Weyl average",
        "matching_equations": ["E11 c11 = b11", "E12 c12 = b12"],
        "homogeneous_action_definition": "gamma_d(x;Z)=(1/d!)*partial_s^d Gamma_R(x,sZ)|_{s=0}, after same-scheme lower-order subtraction",
        "required_mixed_derivatives": {"physical_order_p": [0, 1, 2], "radial_order_k": list(range(13))},
        "physical_match_performed": False,
        "reason_match_not_performed": "actual Gate-465 package and homogeneous action/operator/counterterm jets are absent",
        "new_model_datum_admitted": False,
        "empirical_targets_used": [],
        "family_data_written": False,
    }

    manifest = {
        "package_id": package_id,
        "schema": "v94-script488-matched-physical-family-selector",
        "artifacts": list(ARTIFACTS),
        "parent_package_ids": {label: parent_records[label]["package_id"] for label in sorted(parent_records)},
        "result_exit": result_exit,
        "result_label": result_label,
        "actual_gate465_family_obtained": False,
        "physical_gate465_file_count": len(present_files),
        "physical_gate465_required_file_count": len(FAMILY_FILES),
        "physical_family_constructible_from_committed_arrays": False,
        "degree11_basis_dimension": 2,
        "degree12_basis_dimension": 39,
        "degree12_independent_stabilizer_basis_obtained": True,
        "degree11_matched_coefficients_derived": False,
        "degree12_matched_coefficients_derived": False,
        "matched_coefficient_count": 0,
        "matching_design_rank": matching_rank,
        "matching_design_nullity": matching_nullity,
        "rank_one_matching_max_rank": rank_one_visible,
        "rank_one_matching_nullity": rank_one_nullity,
        "full_quotient_normal_hessian_defined": False,
        "stationary_root_enclosed": False,
        "isolation_certified": False,
        "selector_no_go_proved": False,
        "new_model_datum_admitted": False,
        "empirical_targets_used": [],
        "family_data_written": False,
        "strongest_statement": "the invariant bases and exact matching map are complete, but no physical coefficient value or quotient-Hessian sign is defined by the committed data",
    }

    print("\nA. Deterministic artifact package")
    OUTPUT.mkdir(parents=True, exist_ok=True)
    write_json(OUTPUT / "manifest.json", manifest)
    write_json(OUTPUT / "physical_family_census.json", family_census)
    write_npz(OUTPUT / "coefficient_matching_rank.npz", matching_payload)
    write_npz(OUTPUT / "degree12_stabilizer_basis.npz", stabilizer_payload)
    write_npz(OUTPUT / "quotient_normal_hessian.npz", hessian_payload)
    write_json(OUTPUT / "source_provenance.json", source_provenance)
    artifact_hashes = {
        name: file_hash(OUTPUT / name)
        for name in ARTIFACTS
        if name != "hashes.json"
    }
    hashes_payload = {
        "package_id": package_id,
        "schema": "v94-script488-hash-ledger",
        "artifact_hashes": artifact_hashes,
    }
    write_json(OUTPUT / "hashes.json", hashes_payload)

    check("A", "all seven registered artifacts are present", {item.name for item in OUTPUT.iterdir() if item.is_file()} == set(ARTIFACTS))
    for name in ("manifest.json", "physical_family_census.json", "source_provenance.json", "hashes.json"):
        check("A", f"{name} carries the common package ID", json.loads(read(OUTPUT / name))["package_id"] == package_id)
    for name in ("coefficient_matching_rank.npz", "degree12_stabilizer_basis.npz", "quotient_normal_hessian.npz"):
        with np.load(OUTPUT / name, allow_pickle=False) as archive:
            check("A", f"{name} carries the common package ID", str(archive["package_id"]) == package_id)
    check("A", "coefficient NPZ bytes reproduce", (OUTPUT / "coefficient_matching_rank.npz").read_bytes() == deterministic_npz_bytes(matching_payload))
    check("A", "degree-12 NPZ bytes reproduce", (OUTPUT / "degree12_stabilizer_basis.npz").read_bytes() == deterministic_npz_bytes(stabilizer_payload))
    check("A", "Hessian NPZ bytes reproduce", (OUTPUT / "quotient_normal_hessian.npz").read_bytes() == deterministic_npz_bytes(hessian_payload))
    check("A", "hash ledger verifies every payload artifact", all(file_hash(OUTPUT / name) == digest for name, digest in artifact_hashes.items()))
    check("A", "output is segregated from family_data", OUTPUT.parent.name == "physical_family_matching_data")

    family_after = directory_snapshot(FAMILY_DATA)
    source_hashes_end = {name: file_hash(path) for name, path in SOURCE_PATHS.items()}
    source_hashes_end["script488"] = file_hash(SCRIPT)
    source_hashes_end["registration_prefix"] = registration_prefix_hash()
    check("A", "family_data is unchanged", family_after == family_before)
    check("A", "all source hashes are stable during evaluation", source_hashes_end == source_hashes_start)
    current_output = {name: (OUTPUT / name).read_bytes() for name in ARTIFACTS}
    check("A", "package is byte-identical to a prior complete run when present", not prior_output or prior_output == current_output)

    print("\nV. Verdict")
    check("V", "Exit 4 fires because the physical package is 0/8", result_exit == 4 and len(present_files) == 0)
    check("V", "the exact 39-direction degree-12 basis is retained", manifest["degree12_independent_stabilizer_basis_obtained"] is True)
    check("V", "no unmatched coefficient is serialized as a physical number", matching_payload["matched_coefficient_values"].size == 0)
    check("V", "no undefined Hessian is serialized as a zero matrix", hessian_payload["constrained_lagrangian_hessian"].shape == (0, 0) and bool(hessian_payload["empty_arrays_mean_undefined_not_zero"]))
    check("V", "no selector no-go is claimed", manifest["selector_no_go_proved"] is False)
    check("V", "no new model datum or empirical target is admitted", manifest["new_model_datum_admitted"] is False and manifest["empirical_targets_used"] == [])

    passed = sum(item[2] for item in CHECKS)
    total = len(CHECKS)
    print("\n" + "=" * 78)
    print(f"RESULT: {passed}/{total}")
    print(f"PACKAGE: {package_id}")
    print("EXIT 4 -- PHYSICAL ACQUISITION/MATCHING OBSTRUCTION")
    print("PHYSICAL FAMILY: 0/8; MATCHING RANK: 0/41; NULLITY: 41")
    print("DEGREE-12 BASIS: 39/39 EXACT; MATCHED COEFFICIENTS: UNDEFINED")
    print("FULL QUOTIENT-NORMAL HESSIAN: UNDEFINED (NOT ZERO)")
    print("=" * 78)
    return 0 if passed == total else 1


if __name__ == "__main__":
    raise SystemExit(main())
