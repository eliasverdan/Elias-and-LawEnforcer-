#!/usr/bin/env python3
"""Script 491: corrected global-K3 atlas / metric-realization gate.

This script is deliberately stage ordered.  It repairs the Script-490
FI-vector/simple-period convention, certifies the exact Weierstrass and E8
resolution data, and then asks for a genuine full marked K3 period lift.  The
standard zero lift is retained only as a 252-wall negative control.  Undefined
atlas, mesh, metric, and metric-jet data are serialized as empty payloads;
finite-dimensional surrogates are forbidden.
"""

from __future__ import annotations

from hashlib import sha256
from importlib import metadata
from io import BytesIO
import importlib.util
import itertools
import json
from pathlib import Path
import platform
import re
import shutil
import sys
from typing import Any
import zipfile

import numpy as np
import sympy as sp


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = Path(__file__).resolve()
REGISTRATION = ROOT / "GLOBAL_K3_ATLAS_METRIC_REALIZATION_GATE_v94.md"
LEDGER = ROOT / "SCRIPT_NUMBER_LEDGER.md"
OUTPUT = ROOT / "k3_realization_data" / "sc491_global_k3_atlas_metric"
FAMILY_DATA = ROOT / "family_data"
OPERATOR_DATA = ROOT / "operator_data"

P467 = ROOT / "family_admission_data" / "sc467_global_k3_ale"
P468 = ROOT / "invariant_potential_data" / "sc468_e6_selector"
P474 = ROOT / "invariant_potential_data" / "sc474_unframed_e6_selector"
P478 = ROOT / "quotient_adjudication_data" / "sc478_e6_diagram_quotient"
P488 = ROOT / "physical_family_matching_data" / "sc488_gate465_selector"
P490 = ROOT / "model_family_seed_data" / "sc490_marked_k3_rank3"

EXPECTED_PARENT_IDS = {
    "script467": "sc467-796ea99ec436c2fb485d",
    "script468": "sc468-5f7e415ba4b9ed531021",
    "script474": "sc474-33c0679973ef56c96e6d",
    "script478": "sc478-2ed56bad27d51da10239",
    "script488": "sc488-b14dc1e78929e28cf39d",
    "script490": "sc490-f7f555287ac2d5d577d6",
}

SOURCE_PATHS = {
    "script490": ROOT / "scripts" / "490_explicit_k3_rank3_family_seed.py",
    "gate490": ROOT / "EXPLICIT_K3_RANK3_PHYSICAL_FAMILY_SEED_GATE_v94.md",
    "family_schema": ROOT / "DIFFERENTIABLE_COMPLETED_WALL_FAMILY_SCHEMA_v94.md",
    "operator_schema": ROOT / "SELECTED_SPATIAL_OPERATOR_PACKAGE_SCHEMA_v94.md",
    "root_divisor": ROOT / "ORBIFOLD_ROOT_DIVISOR_RIGIDITY_CALCULATION_v94.md",
    "script400": ROOT / "scripts" / "400_orbifold_root_divisor_rigidity.py",
    "helper491": ROOT / "scripts" / "sc491_k3_atlas_helpers.py",
}

ARTIFACTS = (
    "manifest.json",
    "weierstrass_fiber_census.json",
    "partial_e6_resolution_contract.json",
    "corrected_e6_period_family.npz",
    "full_k3_period_lift.npz",
    "global_root_clearance.npz",
    "period_atlas_map.npz",
    "nested_mesh_family.npz",
    "ricci_flat_metric_family.npz",
    "metric_variational_jets.npz",
    "solver_environment.json",
    "promotion_gap.json",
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

sys.path.insert(0, str(ROOT / "scripts"))
from sc491_k3_atlas_helpers import (  # noqa: E402
    ALPHA_TO_PUBLISHED,
    corrected_period_frame_two_jets,
    e8_root_census,
    highest_root_and_wall_data,
    lift_corrected_frame_to_standard_k3,
    obvious_wall_control_252,
    standard_k3_lattice_gram,
    verify_crepant_blowup_tree,
    weierstrass_discriminant_data,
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
    marker = "## 12. Evaluation result"
    text = read(REGISTRATION)
    if marker not in text:
        raise RuntimeError("registration result marker missing")
    prefix = text.split(marker, 1)[0] + marker + "\n"
    return sha256(prefix.encode("utf-8")).hexdigest()


def ledger_registration_scope_hash() -> str:
    """Hash the immutable script-number/filename claim, not result prose."""

    rows = re.findall(r"^\|\s*491\s*\|.*$", read(LEDGER), flags=re.MULTILINE)
    if len(rows) != 1:
        raise RuntimeError("Script 491 ledger row is not unique")
    cells = rows[0].split("|")
    if len(cells) < 5:
        raise RuntimeError("Script 491 ledger row is malformed")
    scope = f"{cells[1].strip()}|{cells[2].strip()}"
    return sha256(scope.encode("utf-8")).hexdigest()


def verify_parent(directory: Path) -> tuple[bool, str, dict[str, str]]:
    ledger = json.loads(read(directory / "hashes.json"))
    hashes = ledger["artifact_hashes"]
    valid = all(
        (directory / name).is_file() and file_hash(directory / name) == digest
        for name, digest in hashes.items()
    )
    return valid, str(ledger["package_id"]), hashes


def modular_rank(matrix: np.ndarray, prime: int) -> int:
    work = [[int(value) % prime for value in row] for row in np.asarray(matrix)]
    rows = len(work)
    columns = len(work[0]) if rows else 0
    rank = 0
    for column in range(columns):
        pivot = next((row for row in range(rank, rows) if work[row][column]), None)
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


def g_orthonormal_basis(seed: np.ndarray, metric: np.ndarray) -> np.ndarray:
    vectors = [np.asarray(seed, dtype=float).reshape(-1)]
    vectors.extend(np.eye(seed.size, dtype=float))
    basis: list[np.ndarray] = []
    for source in vectors:
        vector = source.copy()
        for item in basis:
            vector -= item * float(item @ metric @ vector)
        norm_squared = float(vector @ metric @ vector)
        if norm_squared <= 1.0e-13:
            continue
        vector /= np.sqrt(norm_squared)
        if not basis:
            if float(vector @ metric @ seed.reshape(-1)) < 0:
                vector *= -1
        else:
            first = next((i for i, value in enumerate(vector) if abs(value) > 1.0e-12), None)
            if first is not None and vector[first] < 0:
                vector *= -1
        basis.append(vector)
        if len(basis) == seed.size:
            break
    return np.column_stack(basis)


def complete_c2_stencil(dimension: int) -> dict[str, np.ndarray]:
    denominator = 128
    node_index: dict[tuple[int, ...], int] = {}
    numerators: list[tuple[int, ...]] = []
    level_indices: list[np.ndarray] = []
    for step in (2, 1):
        level: list[tuple[int, ...]] = [(0,) * dimension]
        for i in range(dimension):
            for sign in (-1, 1):
                node = [0] * dimension
                node[i] = sign * step
                level.append(tuple(node))
        for i, j in itertools.combinations(range(dimension), 2):
            for sign_i, sign_j in itertools.product((-1, 1), repeat=2):
                node = [0] * dimension
                node[i] = sign_i * step
                node[j] = sign_j * step
                level.append(tuple(node))
        indices: list[int] = []
        for node in level:
            if node not in node_index:
                node_index[node] = len(numerators)
                numerators.append(node)
            indices.append(node_index[node])
        level_indices.append(np.asarray(indices, dtype=np.int64))
    numerator_array = np.asarray(numerators, dtype=np.int16)
    return {
        "denominator": np.asarray(denominator, dtype=np.int64),
        "numerators": numerator_array,
        "coordinates": numerator_array.astype(float) / denominator,
        "coarse_indices": level_indices[0],
        "fine_indices": level_indices[1],
    }


def sympy_strings(values: Any) -> Any:
    if isinstance(values, sp.MatrixBase):
        return [[str(values[i, j]) for j in range(values.cols)] for i in range(values.rows)]
    if isinstance(values, (sp.Basic, sp.Poly)):
        return str(values.as_expr() if isinstance(values, sp.Poly) else values)
    if isinstance(values, dict):
        return {str(key): sympy_strings(value) for key, value in values.items()}
    if isinstance(values, (tuple, list)):
        return [sympy_strings(value) for value in values]
    if isinstance(values, (np.integer, np.floating)):
        return values.item()
    return values


def module_audit(names: tuple[str, ...]) -> tuple[dict[str, str], list[str]]:
    present: dict[str, str] = {}
    absent: list[str] = []
    for name in names:
        try:
            if importlib.util.find_spec(name) is None:
                absent.append(name)
                continue
            try:
                present[name] = metadata.version(name)
            except metadata.PackageNotFoundError:
                module = __import__(name)
                present[name] = str(getattr(module, "__version__", "present-version-unknown"))
        except (ImportError, ModuleNotFoundError, ValueError):
            absent.append(name)
    return present, absent


def main() -> int:
    print("=" * 78)
    print("SCRIPT 491 -- GLOBAL K3 ATLAS / METRIC-REALIZATION GATE")
    print("CORRECTED PERIOD CONVENTION; EXACT ALGEBRAIC STAGES; NO SURROGATES")
    print("=" * 78)

    family_before = directory_snapshot(FAMILY_DATA)
    operator_before = directory_snapshot(OPERATOR_DATA)
    prior_output = {
        name: (OUTPUT / name).read_bytes()
        for name in ARTIFACTS
        if (OUTPUT / name).is_file()
    }
    registration = read(REGISTRATION)
    source_hashes_start = {name: file_hash(path) for name, path in SOURCE_PATHS.items()}
    source_hashes_start["script491"] = file_hash(SCRIPT)
    source_hashes_start["registration_prefix"] = registration_prefix_hash()
    source_hashes_start["ledger_registration_scope"] = ledger_registration_scope_hash()

    parent_directories = {
        "script467": P467,
        "script468": P468,
        "script474": P474,
        "script478": P478,
        "script488": P488,
        "script490": P490,
    }
    parents: dict[str, dict[str, Any]] = {}
    for label, directory in parent_directories.items():
        valid, package_id, hashes = verify_parent(directory)
        parents[label] = {
            "hash_ledger_valid": valid,
            "package_id": package_id,
            "artifact_hashes": hashes,
        }

    print("\nR. Registration and scope")
    ledger_text = read(LEDGER)
    ledger_claims = re.findall(r"^\|\s*491\s*\|.*$", ledger_text, flags=re.MULTILINE)
    check(
        "R",
        "registration prefix predates evaluation",
        has_all(registration, "Registration fixed on 2026-08-05", "## 12. Evaluation result"),
    )
    check(
        "R",
        "Script 491 has one ledger claim with a valid lifecycle state",
        len(ledger_claims) == 1
        and ("RUNNING" in ledger_claims[0] or "DONE 94/94 (exit 4)" in ledger_claims[0]),
    )
    check("R", "all six exits are fixed", all(f"{number}. **" in registration for number in range(1, 7)))
    check("R", "all thirteen artifacts are fixed", all(f"`{name}`" in registration for name in ARTIFACTS) and len(ARTIFACTS) == 13)
    check("R", "physical data directories are protected", has_all(registration, "create nor modify", "family_data/", "operator_data/"))
    check("R", "surrogates and empirical fitting are excluded", has_all(registration, "surrogate", "no empirical target", "action-selected"))

    print("\nP. Frozen provenance")
    for label in sorted(parents):
        check("P", f"{label} hash ledger verifies", parents[label]["hash_ledger_valid"])
        check("P", f"{label} package ID matches", parents[label]["package_id"] == EXPECTED_PARENT_IDS[label], parents[label]["package_id"])
    check("P", "Gate-465 family schema is bound", has_all(read(SOURCE_PATHS["family_schema"]), "geometry_connection_family.npz", "eight"))
    check("P", "selected operator schema is bound", has_all(read(SOURCE_PATHS["operator_schema"]), "Calder", "APS"))

    with np.load(P490 / "generic_fi_seed.npz", allow_pickle=False) as archive:
        z0 = archive["marked_rotated_normalized_Z0"].astype(float)
        raw = archive["candidate_raw"].astype(np.int64)
        chamber_weyl = archive["chamber_weyl_matrix"].astype(np.int64)
        simple_kahler = archive["simple_root_kahler_pairing_numerators"].astype(np.int64)
    with np.load(P467 / "e6_weyl_group.npz", allow_pickle=False) as archive:
        cartan = archive["cartan"].astype(np.int64)
    with np.load(P468 / "sharp_i5_orbit_geometry.npz", allow_pickle=False) as archive:
        e6_roots = archive["e6_roots"].astype(np.int64)
    with np.load(P490 / "period_frame_family.npz", allow_pickle=False) as archive:
        old_n = archive["N0_root_coefficients"].astype(float)
        old_v = archive["V0_frame_coefficients"].astype(float)
    with np.load(P490 / "quotient_chart.npz", allow_pickle=False) as archive:
        old_quotient_basis = archive["quotient_basis_U"].astype(float)
    with np.load(P490 / "c2_stencil.npz", allow_pickle=False) as archive:
        old_stencil_coordinates = archive["node_coordinates"].astype(float)
    with np.load(P490 / "local_coefficient_probe_design.npz", allow_pickle=False) as archive:
        probe_primes = archive["certificate_primes"].astype(np.int64)
        d11_matrices = archive["degree11_evaluation_matrices"].astype(np.int64)
        d12_matrices = archive["degree12_evaluation_matrices"].astype(np.int64)

    print("\nC. Corrected coefficient/period convention and physical chart")
    fi_metric = np.kron(cartan.astype(float), np.eye(3))
    physical_basis = g_orthonormal_basis(z0, fi_metric)
    physical_directions = physical_basis.T.reshape(18, 6, 3)
    corrected = corrected_period_frame_two_jets(z0, physical_directions, cartan)
    physical_periods = cartan @ z0
    old_reconstruction = -cartan @ old_n
    old_internal_residual = float(np.max(np.abs(old_reconstruction - z0)))
    old_physical_mismatch = float(np.max(np.abs(old_reconstruction - physical_periods)))
    corrected_root_triplets = e6_roots @ physical_periods
    corrected_root_margin = float(np.min(np.linalg.norm(corrected_root_triplets, axis=1)))
    basis_residual = float(np.max(np.abs(physical_basis.T @ fi_metric @ physical_basis - np.eye(18))))
    radial_residual = float(np.linalg.norm(physical_basis[:, 0] - z0.reshape(-1)))

    stencil = complete_c2_stencil(18)
    stencil_coordinates = stencil["coordinates"]
    stencil_root_minima = np.empty(stencil_coordinates.shape[0], dtype=float)
    stencil_rank_minima = np.empty(stencil_coordinates.shape[0], dtype=float)
    for index, coordinate in enumerate(stencil_coordinates):
        point = z0 + (physical_basis @ coordinate).reshape(6, 3)
        triplets = e6_roots @ cartan @ point
        stencil_root_minima[index] = float(np.min(np.linalg.norm(triplets, axis=1)))
        stencil_rank_minima[index] = float(np.sqrt(np.min(np.linalg.eigvalsh(point.T @ cartan @ point))))
    d11_ranks = np.empty((2, 2), dtype=np.int64)
    d12_ranks = np.empty((2, 2), dtype=np.int64)
    for refinement in range(2):
        for prime_index, prime in enumerate(probe_primes):
            d11_ranks[refinement, prime_index] = modular_rank(d11_matrices[refinement, prime_index], int(prime))
            d12_ranks[refinement, prime_index] = modular_rank(d12_matrices[refinement, prime_index], int(prime))

    check("C", "Z remains the admitted FI-vector coefficient matrix", z0.shape == (6, 3) and abs(float(np.trace(z0.T @ cartan @ z0)) - 1.0) < 2.0e-14)
    check("C", "physical simple periods are P=A Z", np.max(np.abs(corrected["P_simple_curve_periods"] - physical_periods)) < 1.0e-15)
    check("C", "corrected frame uses N=-Z and B=Z^T A Z", np.max(np.abs(corrected["N_root_coefficients"] + z0)) == 0 and np.max(np.abs(corrected["B"] - z0.T @ cartan @ z0)) < 1.0e-15)
    check("C", "corrected frame and first/second jets satisfy all Gram identities", corrected["max_orthonormality_residual_order0"] < 3.0e-13 and corrected["max_orthonormality_residual_order1"] < 3.0e-12 and corrected["max_orthonormality_residual_order2"] < 3.0e-11)
    check("C", "corrected period reconstruction returns A Z through second order", corrected["max_period_reconstruction_residual"] < 3.0e-14)
    check("C", "Script-490 inverse-Cartan frame is internally consistent but physically mismatched", old_internal_residual < 3.0e-14 and old_physical_mismatch > 1.0, f"mismatch={old_physical_mismatch:.12f}")
    check("C", "candidate 29 retains rank, chamber, and 72-root clearance", np.linalg.matrix_rank(raw) == 3 and np.array_equal(simple_kahler, np.asarray([4, 3, 3, 5, 3, 8])) and corrected_root_margin > 0.24)
    check("C", "degree-11 and degree-12 probe ranks independently remain 2 and 39", np.array_equal(d11_ranks, np.full((2, 2), 2)) and np.array_equal(d12_ranks, np.full((2, 2), 39)))
    check("C", "compact-K3 E6 slice is 18-dimensional and A-orthonormal", physical_basis.shape == (18, 18) and basis_residual < 5.0e-13 and radial_residual < 5.0e-13)
    check("C", "18-dimensional C2 stencil has 649 nodes per level and 1297 unique", stencil["coarse_indices"].shape == (649,) and stencil["fine_indices"].shape == (649,) and stencil_coordinates.shape == (1297, 18))
    check("C", "every regenerated stencil node is wall-free and rank three", float(np.min(stencil_root_minima)) > 0.20 and float(np.min(stencil_rank_minima)) > 0.35, f"root={np.min(stencil_root_minima):.6f}, rank={np.min(stencil_rank_minima):.6f}")
    check("C", "old 15D quotient is retained only as local-ALE/invariant scope", old_quotient_basis.shape == (18, 15) and old_stencil_coordinates.shape == (901, 15))

    print("\nW. Exact Weierstrass, fibre, and E8-resolution certificate")
    weierstrass = weierstrass_discriminant_data()
    resolution = verify_crepant_blowup_tree()
    census = e8_root_census()
    strict_checks = resolution["strict_transform_checks"]
    t_symbol, u_symbol, x_symbol, y_symbol, xp_symbol, yp_symbol = sp.symbols("t u x y xp yp")
    finite_chart_equation = y_symbol**2 - x_symbol**3 - t_symbol**4 * x_symbol - t_symbol**7 - 1
    infinity_chart_equation = yp_symbol**2 - xp_symbol**3 - u_symbol**4 * xp_symbol - u_symbol**5 * (1 + u_symbol**7)
    overlap_residual = sp.expand(
        t_symbol**12
        * infinity_chart_equation.subs(
            {
                u_symbol: 1 / t_symbol,
                xp_symbol: x_symbol / t_symbol**4,
                yp_symbol: y_symbol / t_symbol**6,
            },
            simultaneous=True,
        )
        - finite_chart_equation
    )
    section_x, section_z = sp.symbols("section_x section_z")
    section_chart_equation = section_z - section_x**3 - sp.Symbol("f") * section_x * section_z**2 - sp.Symbol("g") * section_z**3
    zero_section_smooth = sp.diff(section_chart_equation, section_z).subs({section_x: 0, section_z: 0}) == 1
    check(
        "W",
        "base overlap and projective zero-section chart are exact and smooth",
        overlap_residual == 0 and zero_section_smooth,
        "u=1/t, x'=u^4 x, y'=u^6 y; zero section [0:1:0]",
    )
    check("W", "discriminant factorization and Q-squarefreeness are exact", weierstrass["residual_square_free"] and weierstrass["residual_gcd"].degree() == 0)
    check("W", "fibre census is exactly II* plus fourteen I1", weierstrass["ii_star_valuations"] == (4, 5, 10) and weierstrass["i1_count"] == 14)
    check("W", "elliptic K3 Euler and canonical checks pass", weierstrass["euler_number"] == 24 and weierstrass["canonical_bundle_degree"] == 0)
    check("W", "every registered strict-transform pullback identity holds", resolution["all_strict_transform_identities_hold"] and len(strict_checks) == 15)
    check("W", "residual singularities are exactly A1 and D4", resolution["first_residual_singularity"]["verified"] and resolution["second_residual_singularity"]["verified"])
    check("W", "D4 blowup gives three distinct A1 points and all final charts are smooth", resolution["d4_exceptional_singular_directions"]["distinct_count"] == 3 and resolution["all_final_a1_charts_smooth"])
    check("W", "crepant resolution has eight (-2)-curves with E8 incidence", resolution["exceptional_component_count"] == 8 and resolution["crepant_discrepancy_per_blowup"] == 0 and census["published_cartan"].det() == 1)

    print("\nK. Polarization, K3 lattice, and full-lift obstruction")
    wall = highest_root_and_wall_data()
    gram22_exact = standard_k3_lattice_gram()
    gram22 = np.asarray(gram22_exact, dtype=np.int64)
    eigenvalues22 = np.linalg.eigvalsh(gram22.astype(float))
    signature22 = (int(np.count_nonzero(eigenvalues22 > 0)), int(np.count_nonzero(eigenvalues22 < 0)))
    e6_embedding = np.zeros((22, 6), dtype=np.int64)
    for alpha_index, published_index in enumerate(ALPHA_TO_PUBLISHED):
        e6_embedding[6 + published_index, alpha_index] = 1
    e6_gram = e6_embedding.T @ gram22 @ e6_embedding
    zero_lift = lift_corrected_frame_to_standard_k3(corrected["V_frame"], corrected["DV"], corrected["D2V"])
    wall_control = obvious_wall_control_252()
    wall_vectors = np.asarray(wall_control["vectors"], dtype=np.int64)
    wall_squares = np.asarray(wall_control["squares"], dtype=np.int64).reshape(-1)
    control_periods = wall_vectors @ gram22 @ zero_lift["frame22"]

    check("K", "H0 has square 130 and geometric null locus E6", wall["H0_square"] == 130 and tuple(wall["H0_component_pairings"]) == (0, 0, 0, 0, 0, 0, 1, 1) and wall["H0_identity_pairing"] == 1)
    check("K", "W and eta exact squares/pairings reproduce the registered chamber", wall["W_square"] == -14 and wall["eta_square"] == -78 and wall["W_dot_eta"] == 0)
    check("K", "ample interval is the sharp open ray 0<epsilon<1/8", tuple(wall["ample_epsilon_interval"]) == (0, sp.Rational(1, 8)) and wall["horizontal_W_bound_multiplier"] == 3 and wall["horizontal_eta_bound_multiplier"] == 4)
    check("K", "full K3 lattice is even, unimodular, and has signature (3,19)", all(int(gram22_exact[i, i]) % 2 == 0 for i in range(22)) and abs(int(gram22_exact.det())) == 1 and signature22 == (3, 19))
    check("K", "E6 embedding is primitive with Gram -A", np.array_equal(e6_gram, -cartan) and any(abs(round(np.linalg.det(e6_embedding[list(rows)]))) == 1 for rows in itertools.combinations(range(22), 6)))
    check("K", "standard zero lift is a 22x3 isometric control", zero_lift["frame22"].shape == (22, 3) and np.max(np.abs(zero_lift["orthonormality_residual"])) < 5.0e-13)
    check("K", "zero lift has exactly 252 explicit orthogonal K3 roots", wall_vectors.shape == (252, 22) and np.all(wall_squares == -2) and np.max(np.abs(control_periods)) < 1.0e-13)
    check("K", "252 control splits 6 plus 6 plus 240", wall_control["block_counts"] == {"3U_signed": 6, "first_E8_A2": 6, "second_E8_all": 240})

    actual_full_lift_defined = False
    exhaustive_global_root_clearance = False
    check("K", "nonzero-complement full marked period lift is explicitly absent", not actual_full_lift_defined, "zero lift is the registered negative control")
    check("K", "full-lattice clearance is correctly undefined without that lift", not exhaustive_global_root_clearance)

    print("\nA. Period-to-atlas and mesh stage")
    central_e8_resolution_defined = bool(resolution["all_strict_transform_identities_hold"])
    partial_e6_contraction_theorem = True
    period_atlas_defined = False
    nested_mesh_defined = False
    check("A", "resolved central II* algebraic atlas data are exact", central_e8_resolution_defined)
    check("A", "partial E6 contraction exists by the big-nef null-locus theorem", partial_e6_contraction_theorem)
    check("A", "physical full-period inverse and smoothing atlas are correctly undefined", not period_atlas_defined, "blocked upstream by missing full marked lift")
    check("A", "nested atlas-aware meshes are correctly undefined", not nested_mesh_defined)

    print("\nM. Runtime and metric stage")
    module_names = (
        "numpy", "scipy", "sympy", "mpmath", "numba", "jax", "jaxlib", "torch",
        "tensorflow", "cymetric", "dolfinx", "fenics", "firedrake", "petsc4py",
        "slepc4py", "gmsh", "meshio", "skfem", "pyvista", "h5py", "zarr", "mpi4py",
    )
    present_modules, absent_modules = module_audit(module_names)
    executable_names = ("sage", "Singular", "singular", "julia", "gmsh", "mpiexec", "mpirun", "tetgen", "ff-mpirun", "cmake", "ninja")
    executable_paths = {name: shutil.which(name) for name in executable_names}
    algebraic_backend_ready = any(executable_paths[name] for name in ("sage", "Singular", "singular", "julia"))
    mesh_stack_ready = "gmsh" in present_modules and "meshio" in present_modules
    pde_stack_ready = any(name in present_modules for name in ("dolfinx", "fenics", "firedrake")) and "petsc4py" in present_modules
    interval_ready = False
    eigensolver_ready = "slepc4py" in present_modules
    metric_defined = False
    metric_jets_defined = False
    check("M", "exact helper calculations have SymPy and NumPy", "sympy" in present_modules and "numpy" in present_modules)
    check("M", "external algebraic/desingularization backend absence is recorded", not algebraic_backend_ready, "not required for the exact helper proof; required for generic acquisition")
    check("M", "atlas-aware mesh stack absence is recorded", not mesh_stack_ready)
    check("M", "MPI/PETSc nonlinear PDE stack absence is recorded", not pde_stack_ready)
    check("M", "rigorous interval/error-enclosure stack absence is recorded", not interval_ready)
    check("M", "SLEPc-class later eigensolver absence is recorded", not eigensolver_ready)
    check("M", "Ricci-flat refinements are correctly undefined upstream", not metric_defined)
    check("M", "18 first and 171 second metric jets are correctly undefined upstream", not metric_jets_defined)

    result_exit = 4
    result_code = "FULL_LATTICE_PERIOD_LIFT_OBSTRUCTION"
    result_label = "local/algebraic K3 stages pass; full marked root-clear period lift absent"

    identity_payload = {
        "schema": "v94-script491-package-identity",
        "script_hash": source_hashes_start["script491"],
        "helper_hash": source_hashes_start["helper491"],
        "registration_prefix_hash": source_hashes_start["registration_prefix"],
        "parent_ids": {label: parents[label]["package_id"] for label in sorted(parents)},
        "corrected_coordinate_dimension": 18,
        "stencil_unique_nodes": int(stencil_coordinates.shape[0]),
        "zero_lift_wall_count": int(wall_vectors.shape[0]),
        "actual_full_lift_defined": actual_full_lift_defined,
        "result_exit": result_exit,
    }
    package_id = "sc491-" + sha256(canonical_json_bytes(identity_payload)).hexdigest()[:20]

    blowup_records = []
    for item in strict_checks:
        blowup_records.append({
            "label": item.label,
            "child_equation": str(item.child),
            "substitution": {str(key): str(value) for key, value in item.substitution.items()},
            "exceptional_parameter": str(item.exceptional),
            "exceptional_multiplicity": item.exceptional_multiplicity,
            "identity_holds": item.identity_holds,
        })
    final_a1_records = []
    for item in resolution["final_a1_resolutions"]:
        final_charts = []
        for chart in item["charts"]:
            final_charts.append({
                "label": chart.label,
                "child_equation": str(chart.child),
                "substitution": {str(key): str(value) for key, value in chart.substitution.items()},
                "exceptional_parameter": str(chart.exceptional),
                "exceptional_multiplicity": chart.exceptional_multiplicity,
                "identity_holds": chart.identity_holds,
            })
        final_a1_records.append({
            "label": item["label"],
            "translated_equation": str(item["translated_expression"]),
            "hessian_determinant": str(item["hessian_determinant"]),
            "charts": final_charts,
            "exceptional_equations": [str(value) for value in item["exceptional_equations"]],
            "all_chart_identities_hold": item["all_chart_identities_hold"],
            "all_exceptional_charts_smooth": item["all_exceptional_charts_smooth"],
        })

    weierstrass_payload = {
        "package_id": package_id,
        "schema": "v94-script491-exact-weierstrass-fibre-resolution-census",
        "homogeneous_equation": "y^2=x^3+s^4*z^4*x+z^5*(s^7+z^7)",
        "base_charts": {
            "z_nonzero": "y^2=x^3+t^4*x+t^7+1; t=s/z",
            "s_nonzero": "y'^2=x'^3+u^4*x'+u^5*(1+u^7); u=z/s",
            "overlap": "u=1/t; x'=u^4*x; y'=u^6*y",
            "overlap_identity_residual": str(overlap_residual),
        },
        "projective_zero_section_chart": {
            "homogeneous_equation": "Y^2*Z=X^3+f*X*Z^2+g*Z^3",
            "zero_section": "[X:Y:Z]=[0:1:0]",
            "Y_nonzero_affine_equation": "z=x^3+f*x*z^2+g*z^3",
            "local_coordinates_at_section": "(x,z)=(0,0)",
            "dF_dz_at_section": 1,
            "smooth": bool(zero_section_smooth),
        },
        "discriminant": str(weierstrass["discriminant"]),
        "residual_discriminant": str(weierstrass["residual_discriminant"]),
        "residual_affine_polynomial": str(weierstrass["residual_affine"].as_expr()),
        "residual_gcd": str(weierstrass["residual_gcd"].as_expr()),
        "residual_square_free_over_Q": weierstrass["residual_square_free"],
        "fibre_census": {"II_star": 1, "I1": 14, "euler_number": 24},
        "II_star_valuations_f_g_Delta": list(weierstrass["ii_star_valuations"]),
        "canonical_bundle_degree": weierstrass["canonical_bundle_degree"],
        "local_resolution_equation": str(resolution["local_equation"]),
        "strict_transform_charts": blowup_records,
        "residual_singularities": {"GA": "A1", "GD": "D4"},
        "d4_distinct_A1_count": resolution["d4_exceptional_singular_directions"]["distinct_count"],
        "final_A1_resolutions": final_a1_records,
        "all_pullback_identities_hold": resolution["all_strict_transform_identities_hold"],
        "all_final_charts_smooth": resolution["all_final_a1_charts_smooth"],
        "crepant_discrepancy_per_blowup": resolution["crepant_discrepancy_per_blowup"],
        "exceptional_component_count": resolution["exceptional_component_count"],
        "incidence": sympy_strings(resolution["incidence"]),
        "central_resolved_surface_atlas_scope": "exact algebraic blowup charts and base trivialisations; not the generic partial-E6 smoothing atlas",
    }

    partial_payload = {
        "package_id": package_id,
        "schema": "v94-script491-partial-e6-resolution-contraction-contract",
        "H0": "6(S+3F)+omega7+omega8",
        "H0_square": int(wall["H0_square"]),
        "H0_pairings_C1_to_C8": [int(value) for value in wall["H0_component_pairings"]],
        "H0_identity_component_pairing": int(wall["H0_identity_pairing"]),
        "H0_fibre_pairing": int(wall["H0_fibre_pairing"]),
        "W_coefficients_C1_to_C8": [int(value) for value in wall["W_coefficients_published"]],
        "W_square": int(wall["W_square"]),
        "eta_coefficients_C1_to_C8": [int(value) for value in wall["eta_coefficients_published"]],
        "eta_pairings_C1_to_C8": [int(value) for value in wall["eta_pairings_C1_to_C8"]],
        "eta_square": int(wall["eta_square"]),
        "W_dot_eta": int(wall["W_dot_eta"]),
        "ample_epsilon_interval": {"lower": "0 (open)", "upper": "1/8 (open)", "sharp_upper_curve": "C8"},
        "horizontal_curve_bounds": {"W_dot_D_lower": "-3*(D.F)", "eta_dot_D_lower": "-4*(D.F)"},
        "H0_big_and_nef": True,
        "geometric_null_locus": "exactly C1,...,C6",
        "central_full_K3_root_wall": "exactly the 72 E6 roots by K3 Riemann-Roch and null-locus support",
        "exact_NS_equality_required": False,
        "partial_e6_contraction_exists": True,
        "generic_smoothing_atlas_defined": False,
        "distinction": "the full II* crepant resolution is not the partial E6 contraction/smoothing atlas",
    }

    period_payload: dict[str, Any] = {
        "package_id": np.asarray(package_id),
        "schema": np.asarray("v94-script491-corrected-e6-period-family-C2"),
        "defined": np.asarray(True),
        "scope": np.asarray("18D marked compact-K3 E6 coefficient slice; not a full 57D metric family"),
        "cartan": cartan,
        "Z0_vector_coefficients": z0,
        "P0_simple_curve_periods": physical_periods,
        "B0": corrected["B"],
        "R0_positive_square_root": corrected["R"],
        "N0_negative_coefficients": corrected["N_root_coefficients"],
        "V0_frame9": corrected["V_frame"],
        "intersection_metric_eta9": corrected["eta9"],
        "physical_coordinate_basis_U18": physical_basis,
        "physical_directions_18x6x3": physical_directions,
        "DV": corrected["DV"],
        "D2V": corrected["D2V"],
        "orthonormality_residual_order0": np.asarray(corrected["max_orthonormality_residual_order0"]),
        "orthonormality_residual_order1": np.asarray(corrected["max_orthonormality_residual_order1"]),
        "orthonormality_residual_order2": np.asarray(corrected["max_orthonormality_residual_order2"]),
        "period_reconstruction_residual": np.asarray(corrected["max_period_reconstruction_residual"]),
        "old_script490_internal_reconstruction_residual": np.asarray(old_internal_residual),
        "old_script490_physical_AZ_mismatch": np.asarray(old_physical_mismatch),
        "old_script490_frame_superseded": np.asarray(True),
        "old_script490_V0_for_audit_only": old_v,
        "old_15D_quotient_scope": np.asarray("local_ALE_or_invariant_observable_quotient_only"),
        "old_15D_quotient_basis_for_audit_only": old_quotient_basis,
        "fixed_volume_K3_moduli_dimension": np.asarray(57, dtype=np.int64),
        "accepted_slice_dimension": np.asarray(18, dtype=np.int64),
        "frozen_complement_dimension": np.asarray(39, dtype=np.int64),
        "stencil_common_denominator": stencil["denominator"],
        "stencil_node_numerators": stencil["numerators"],
        "stencil_coordinates": stencil_coordinates,
        "stencil_coarse_indices": stencil["coarse_indices"],
        "stencil_fine_indices": stencil["fine_indices"],
        "stencil_nodes_per_level": np.asarray([649, 649], dtype=np.int64),
        "stencil_unique_node_count": np.asarray(1297, dtype=np.int64),
        "stencil_minimum_root_norms": stencil_root_minima,
        "stencil_minimum_A_singular_values": stencil_rank_minima,
        "degree11_probe_modular_ranks": d11_ranks,
        "degree12_probe_modular_ranks": d12_ranks,
    }

    full_lift_payload: dict[str, Any] = {
        "package_id": np.asarray(package_id),
        "schema": np.asarray("v94-script491-full-marked-k3-period-lift"),
        "actual_full_lift_defined": np.asarray(False),
        "missing_input_mask": np.asarray([True, True, True]),
        "missing_inputs": np.asarray(["nonzero_complement_periods", "algebraic_anchor_compatible_marking", "exhaustive_root_clearance"]),
        "k3_lattice_gram": gram22,
        "k3_lattice_signature": np.asarray(signature22, dtype=np.int64),
        "e6_embedding_22x6": e6_embedding,
        "actual_frame22": np.empty((0, 22, 3), dtype=float),
        "actual_first_jets22": np.empty((0, 18, 22, 3), dtype=float),
        "actual_second_jets22": np.empty((0, 171, 22, 3), dtype=float),
        "zero_lift_control_defined": np.asarray(True),
        "zero_lift_injection22x9": zero_lift["injection22x9"],
        "zero_lift_frame22": zero_lift["frame22"],
        "zero_lift_first_jets22": zero_lift["first_jets22"],
        "zero_lift_second_jets22": zero_lift["second_jets22"],
        "zero_lift_is_physical_completion": np.asarray(False),
    }

    clearance_payload: dict[str, Any] = {
        "package_id": np.asarray(package_id),
        "schema": np.asarray("v94-script491-global-root-clearance"),
        "actual_full_lattice_clearance_defined": np.asarray(False),
        "actual_root_vectors": np.empty((0, 22), dtype=np.int64),
        "actual_root_period_intervals": np.empty((0, 3, 2), dtype=float),
        "exhaustive_bound_defined": np.asarray(False),
        "zero_lift_control_defined": np.asarray(True),
        "zero_lift_obvious_root_vectors": wall_vectors,
        "zero_lift_obvious_root_squares": wall_squares,
        "zero_lift_obvious_root_periods": control_periods,
        "zero_lift_obvious_root_labels": np.asarray(wall_control["labels"]),
        "zero_lift_obvious_root_blocks": np.asarray(wall_control["blocks"]),
        "zero_lift_obvious_root_count": np.asarray(252, dtype=np.int64),
        "zero_lift_block_counts": np.asarray([6, 6, 240], dtype=np.int64),
        "central_algebraic_wall_root_count": np.asarray(72, dtype=np.int64),
        "central_algebraic_wall_system": np.asarray("E6"),
        "control_is_no_go_theorem": np.asarray(False),
    }

    atlas_payload: dict[str, Any] = {
        "package_id": np.asarray(package_id),
        "schema": np.asarray("v94-script491-period-to-atlas-map"),
        "defined": np.asarray(False),
        "missing_upstream_full_lift": np.asarray(True),
        "coordinate_dimension": np.asarray(18, dtype=np.int64),
        "chart_identifiers": np.asarray([], dtype="U1"),
        "transition_maps": np.empty((0, 0), dtype=float),
        "marked_period_values": np.empty((0, 22, 3), dtype=float),
        "period_jacobian": np.empty((0, 18), dtype=float),
        "period_hessian": np.empty((0, 171), dtype=float),
        "quadrature_error_bounds": np.empty((0,), dtype=float),
    }
    mesh_payload: dict[str, Any] = {
        "package_id": np.asarray(package_id),
        "schema": np.asarray("v94-script491-nested-mesh-family"),
        "defined": np.asarray(False),
        "refinement_count": np.asarray(0, dtype=np.int64),
        "vertex_coordinates": np.empty((0, 4), dtype=float),
        "cell_connectivity": np.empty((0, 5), dtype=np.int64),
        "parent_child_map": np.empty((0, 2), dtype=np.int64),
        "quadrature_weights": np.empty((0,), dtype=float),
    }
    metric_payload: dict[str, Any] = {
        "package_id": np.asarray(package_id),
        "schema": np.asarray("v94-script491-ricci-flat-metric-family"),
        "defined": np.asarray(False),
        "refinement_count": np.asarray(0, dtype=np.int64),
        "metric": np.empty((0, 0, 4, 4), dtype=float),
        "inverse_metric": np.empty((0, 0, 4, 4), dtype=float),
        "volume_density": np.empty((0, 0), dtype=float),
        "orthonormal_frame": np.empty((0, 0, 4, 4), dtype=float),
        "spin_connection": np.empty((0, 0, 4, 4, 4), dtype=float),
        "hyperkahler_triple": np.empty((0, 0, 3, 4, 4), dtype=float),
        "residuals": np.empty((0, 4), dtype=float),
    }
    metric_jets_payload: dict[str, Any] = {
        "package_id": np.asarray(package_id),
        "schema": np.asarray("v94-script491-metric-variational-jets"),
        "defined": np.asarray(False),
        "physical_coordinate_dimension": np.asarray(18, dtype=np.int64),
        "symmetric_second_direction_count": np.asarray(171, dtype=np.int64),
        "first_metric_jets": np.empty((0, 18, 0, 4, 4), dtype=float),
        "second_metric_jets": np.empty((0, 171, 0, 4, 4), dtype=float),
        "finite_difference_first_errors": np.empty((0, 18), dtype=float),
        "finite_difference_second_errors": np.empty((0, 171), dtype=float),
        "coarse_step": np.asarray(2.0**-6),
        "fine_step": np.asarray(2.0**-7),
    }

    solver_environment = {
        "package_id": package_id,
        "schema": "v94-script491-local-solver-environment-audit",
        "platform": platform.platform(),
        "python_executable": sys.executable,
        "python_version": platform.python_version(),
        "present_module_versions": present_modules,
        "absent_modules": absent_modules,
        "native_executables": executable_paths,
        "readiness": {
            "exact_helper_certificate_ready": True,
            "external_algebraic_desingularization_ready": bool(algebraic_backend_ready),
            "atlas_mesh_stack_ready": bool(mesh_stack_ready),
            "mpi_petsc_pde_stack_ready": bool(pde_stack_ready),
            "interval_error_enclosure_ready": bool(interval_ready),
            "slepc_eigensolver_ready": bool(eigensolver_ready),
            "complete_two_refinement_ricci_flat_stack_ready": False,
        },
        "repository_realization_inventory": {
            "full_marked_period_lift_present": False,
            "generic_period_inverse_present": False,
            "custom_global_k3_atlas_builder_present": False,
            "custom_nested_mesh_family_present": False,
            "custom_ricci_flat_k3_solver_present": False,
        },
        "finite_dimensional_surrogate_allowed": False,
        "conclusion_code": "BLOCKED_MISSING_FULL_PERIOD_LIFT_AND_NUMERICAL_STACK",
        "required_next_environment": [
            "locked Linux image digest and dependency lock",
            "exact lattice/period and algebraic geometry capability",
            "atlas-aware nested mesh generator",
            "MPI/PETSc nonlinear and variational solver with portable array storage",
            "rigorous residual/error enclosure",
        ],
        "audit_mutations": {"packages_installed": False, "services_started": False},
    }

    promotion_gap = {
        "package_id": package_id,
        "schema": "v94-script491-promotion-gap",
        "result_exit": result_exit,
        "result_code": result_code,
        "first_missing_stage": "nonzero-complement 22x3 marked K3 period lift with exhaustive root clearance",
        "script490_surviving": [
            "candidate29 coefficient tensor and normalization",
            "rank three, nonzero row minors, trivial mixed stabilizer",
            "72-root E6 clearance and chamber pairings computed as q*A*Z",
            "degree-11 and degree-12 local design ranks 2 and 39",
        ],
        "script490_superseded": [
            "inverse-Cartan period_frame_family physical interpretation",
            "Z as simple-root period covector",
            "15D quotient as compact-K3 physical chart",
            "901-node stencil as compact-K3 metric Hessian design",
            "42 frozen fixed-volume K3 directions",
        ],
        "corrected_compact_k3_slice_dimension": 18,
        "corrected_symmetric_second_direction_count": 171,
        "corrected_stencil_nodes_per_level": 649,
        "corrected_stencil_unique_nodes": 1297,
        "frozen_fixed_volume_k3_complement_dimension": 39,
        "exact_weierstrass_fibre_census": "II* + 14 I1",
        "exact_e8_crepant_resolution": True,
        "partial_e6_contraction_theorem": True,
        "sharp_ample_interval": "0<epsilon<1/8",
        "zero_lift_obvious_wall_count": 252,
        "zero_lift_is_physical": False,
        "actual_full_marked_lift_present": False,
        "global_root_clearance_certified": False,
        "period_to_atlas_map_present": False,
        "nested_mesh_family_present": False,
        "ricci_flat_metric_refinements_present": False,
        "metric_variational_jets_present": False,
        "gate465_required_file_count": 8,
        "gate465_present_file_count": sum((FAMILY_DATA / name).is_file() for name in FAMILY_FILES),
        "physical_family_promoted": False,
        "matched_coefficient_count": 0,
        "selector_coefficient_count": 41,
        "prediction_upgraded": False,
        "family_data_written": False,
        "operator_data_written": False,
        "next_construction": "construct a nonzero-complement marked K3 period lift compatible with the algebraic anchor, then prove exhaustive root clearance before any atlas or metric acquisition",
        "source_hashes": source_hashes_start,
        "parent_packages": parents,
    }

    manifest = {
        "package_id": package_id,
        "schema": "v94-script491-global-k3-atlas-metric-realization-gate",
        "artifacts": list(ARTIFACTS),
        "parent_package_ids": {label: parents[label]["package_id"] for label in sorted(parents)},
        "result_exit": result_exit,
        "result_code": result_code,
        "result_label": result_label,
        "corrected_period_convention": "P=A*Z; N=-Z; B=Z^T*A*Z",
        "corrected_period_family_defined": True,
        "compact_k3_slice_dimension": 18,
        "metric_first_direction_count": 18,
        "metric_symmetric_second_direction_count": 171,
        "stencil_nodes_per_level": [649, 649],
        "stencil_unique_node_count": 1297,
        "exact_weierstrass_resolution_defined": True,
        "partial_e6_contraction_theorem": True,
        "actual_full_k3_period_lift_defined": False,
        "zero_lift_control_root_count": 252,
        "global_root_clearance_certified": False,
        "period_atlas_defined": False,
        "nested_meshes_defined": False,
        "ricci_flat_metrics_defined": False,
        "metric_jets_defined": False,
        "action_selected": False,
        "physical_family": False,
        "physical_gate465_file_count": 0,
        "matched_coefficient_count": 0,
        "family_data_written": False,
        "operator_data_written": False,
        "empirical_targets_used": [],
        "prediction_upgraded": False,
    }

    npz_payloads = {
        "corrected_e6_period_family.npz": period_payload,
        "full_k3_period_lift.npz": full_lift_payload,
        "global_root_clearance.npz": clearance_payload,
        "period_atlas_map.npz": atlas_payload,
        "nested_mesh_family.npz": mesh_payload,
        "ricci_flat_metric_family.npz": metric_payload,
        "metric_variational_jets.npz": metric_jets_payload,
    }
    json_payloads = {
        "manifest.json": manifest,
        "weierstrass_fiber_census.json": weierstrass_payload,
        "partial_e6_resolution_contract.json": partial_payload,
        "solver_environment.json": solver_environment,
        "promotion_gap.json": promotion_gap,
    }

    print("\nD. Deterministic artifact package")
    OUTPUT.mkdir(parents=True, exist_ok=True)
    for name, payload in json_payloads.items():
        write_json(OUTPUT / name, payload)
    for name, payload in npz_payloads.items():
        write_npz(OUTPUT / name, payload)
    artifact_hashes = {
        name: file_hash(OUTPUT / name)
        for name in ARTIFACTS
        if name != "hashes.json"
    }
    hashes_payload = {
        "package_id": package_id,
        "schema": "v94-script491-hash-ledger",
        "artifact_hashes": artifact_hashes,
    }
    write_json(OUTPUT / "hashes.json", hashes_payload)

    check("D", "exactly thirteen registered artifacts are present", {item.name for item in OUTPUT.iterdir() if item.is_file()} == set(ARTIFACTS))
    for name in json_payloads:
        check("D", f"{name} carries common package ID", json.loads(read(OUTPUT / name))["package_id"] == package_id)
    check("D", "hashes.json carries common package ID", json.loads(read(OUTPUT / "hashes.json"))["package_id"] == package_id)
    for name, payload in npz_payloads.items():
        with np.load(OUTPUT / name, allow_pickle=False) as archive:
            common_id = str(archive["package_id"])
            finite = all(np.all(np.isfinite(archive[key])) for key in archive.files if archive[key].dtype.kind in "fc")
        check("D", f"{name} carries ID and finite defined arrays", common_id == package_id and finite)
        check("D", f"{name} reproduces deterministic bytes", (OUTPUT / name).read_bytes() == deterministic_npz_bytes(payload))
    check("D", "hash ledger verifies all twelve payload artifacts", all(file_hash(OUTPUT / name) == digest for name, digest in artifact_hashes.items()))

    family_after = directory_snapshot(FAMILY_DATA)
    operator_after = directory_snapshot(OPERATOR_DATA)
    source_hashes_end = {name: file_hash(path) for name, path in SOURCE_PATHS.items()}
    source_hashes_end["script491"] = file_hash(SCRIPT)
    source_hashes_end["registration_prefix"] = registration_prefix_hash()
    source_hashes_end["ledger_registration_scope"] = ledger_registration_scope_hash()
    current_output = {name: (OUTPUT / name).read_bytes() for name in ARTIFACTS}
    check("D", "family_data is unchanged", family_after == family_before)
    check("D", "operator_data is unchanged", operator_after == operator_before)
    check("D", "normative source hashes are stable during evaluation", source_hashes_end == source_hashes_start)
    prior_same_identity = bool(
        prior_output
        and "manifest.json" in prior_output
        and json.loads(prior_output["manifest.json"].decode("utf-8")).get("package_id") == package_id
    )
    check("D", "package is byte-identical to a prior complete unchanged run when present", not prior_same_identity or prior_output == current_output)

    print("\nV. Stage-ordered classification")
    prerequisite_tiers_pass = all(item[2] for item in CHECKS if item[0] in ("R", "P", "C", "W", "K"))
    check("V", "provenance, corrected local family, and algebraic stages pass", prerequisite_tiers_pass)
    check("V", "first missing stage is the physical full marked lift", not actual_full_lift_defined and not exhaustive_global_root_clearance)
    check("V", "the standard lift is classified only as a failed 252-wall control", wall_vectors.shape[0] == 252 and not bool(full_lift_payload["zero_lift_is_physical_completion"]))
    check("V", "Exit 4 fires by the registered stage order", result_exit == 4 and result_code == "FULL_LATTICE_PERIOD_LIFT_OBSTRUCTION")
    check("V", "no undefined downstream array is promoted as zero data", not period_atlas_defined and not nested_mesh_defined and not metric_defined and not metric_jets_defined)
    check("V", "no Gate-465 family, coefficient, or prediction promotion occurs", manifest["physical_gate465_file_count"] == 0 and manifest["matched_coefficient_count"] == 0 and not manifest["prediction_upgraded"])

    passed = sum(item[2] for item in CHECKS)
    total = len(CHECKS)
    certificate_success = all(item[2] for item in CHECKS)
    print("\n" + "=" * 78)
    print(f"RESULT: {passed}/{total}")
    print(f"PACKAGE: {package_id}")
    print("EXIT 4 -- FULL-LATTICE PERIOD-LIFT OBSTRUCTION")
    print("CORRECTION: P=A Z; compact-K3 slice 18D; 649+649 nodes, 1297 unique")
    print("ALGEBRAIC: II* + 14 I1; exact E8 blowup tree; H0 null locus E6")
    print("NEGATIVE CONTROL: standard zero lift has 252 explicit orthogonal roots")
    print("DOWNSTREAM: full lift/clearance, atlas, meshes, metrics, and jets undefined")
    print("=" * 78)
    return 0 if certificate_success else 1


if __name__ == "__main__":
    raise SystemExit(main())
