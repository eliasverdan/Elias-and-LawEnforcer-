#!/usr/bin/env python3
"""Complete neutral Gate-761A Pfaffian-magnitude slice.

The engine implements the explicitly preregistered provisional particle-hole
map.  It consumes the frozen synthetic Card A without retuning.  Its primary
object is a chart-free 48 by 48 antisymmetric matching matrix.  The physical
eta/Pfaffian phase, anomaly-safe periodicity, potential integration and
minimum search are intentionally outside this program.
"""

from __future__ import annotations

import copy
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import subprocess
import sys
from typing import Any

import numpy as np


PI = math.pi
FAMILY_DIMENSION = 3
FLAVOUR_DIMENSION = 12
SPIN_DIMENSION = 2
NAMBU_DIMENSION = 48
BASIS_SEED = 761_101

ANCHOR_Q = (0.03, 0.20, 0.80, 2.50, 7.00)
ANCHOR_THETA = (0.20, 0.70, 1.30, 2.20, PI)
SYMMETRY_Q = (0.03, 0.30, 1.00, 4.00)
SYMMETRY_THETA = (0.37, 1.17, 2.41)
UV_Q = (8.0, 10.0, 12.0)
UV_THETA = 1.17
DOMAIN_THETA = tuple(np.linspace(0.0, PI, 65))
DOMAIN_Q = (0.03,) + tuple(np.linspace(0.05, 8.0, 64))
COVARIANCE_POINT = (0.73, 1.17)

REAL_MAP_TOLERANCE = 1.0e-13
ANTISYMMETRY_TOLERANCE = 1.0e-12
ANCHOR_TOLERANCE = 1.0e-10
CAP_TOLERANCE = 1.0e-10
CAP_CONDITION_CEILING = 1.0e12
CAP_MINIMUM_POINTS = 20
SCHUR_TOLERANCE = 1.0e-10
PFAFFIAN_TOLERANCE = 1.0e-9
COVARIANCE_TOLERANCE = 1.0e-10
NEGATIVE_CONTROL_FLOOR = 1.0e-8
SYMMETRY_TOLERANCE = 1.0e-10
UV_ABSOLUTE_CEILING = 2.0e-7
UV_RATIO_CEILING = 0.1
COMPLETENESS_FLOOR = 1.0e-12
DOMAIN_MARGIN_FLOOR = 1.0e-10

EXPECTED_PROTOCOL_HASH = (
    "a7a3e974f4276d39dac8bcb9133b8a75ea5865d0815ebcc168cfa46553b356f2"
)
EXPECTED_INPUT_HASHES = {
    "GATE761A_SYNTHETIC_VALIDATION_CARD.json": (
        "b73c7d290caca0716c105dff84a49f794f2ce8896d98993a60790a4e56df5c65"
    ),
    "GATE761A_QMINUS1_CLOSED_QUADRATIC_FORM_DOMAIN_MAP.md": (
        "fa8cf7eab9c7fa7ce97e29f401f1757cf217c19b35a02b79d1c216d8120d7359"
    ),
    "GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py": (
        "f16286efeec12cda26ed5024d71b89aba8327c3d733c92c6a58768d0d9f1a8ad"
    ),
    "GATE761A_FULL_FERMION_SCHUR_DERIVATION.md": (
        "8cf0af1ed386a0627773c2f51d4d4ed6a223d3f61ed09505056886052973918a"
    ),
    "GATE761A_MAXIMAL_GAUSSIAN_CARD_SPEC.md": (
        "67276aa712c5eb9c49ae5c35d3d72ed07c066a763ab9d749f0c9975b02aaa1f3"
    ),
    "validate_gate761a_card.py": (
        "cbd3d4175e1d6462ff900dd421ebdaae2648d38e966db9a151e713482f7efcf4"
    ),
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_parent(path: Path) -> Any:
    specification = importlib.util.spec_from_file_location(
        "gate761a_qminus1_parent", path
    )
    if specification is None or specification.loader is None:
        raise RuntimeError(f"could not import frozen parent engine: {path}")
    module = importlib.util.module_from_spec(specification)
    specification.loader.exec_module(module)
    return module


def block_diagonal(*matrices: np.ndarray) -> np.ndarray:
    rows = sum(matrix.shape[0] for matrix in matrices)
    columns = sum(matrix.shape[1] for matrix in matrices)
    result = np.zeros((rows, columns), dtype=complex)
    row = 0
    column = 0
    for matrix in matrices:
        result[row : row + matrix.shape[0], column : column + matrix.shape[1]] = (
            matrix
        )
        row += matrix.shape[0]
        column += matrix.shape[1]
    return result


def encoded_matrix(block: dict[str, Any]) -> np.ndarray:
    return np.asarray(block["real"], dtype=float) + 1j * np.asarray(
        block["imag"], dtype=float
    )


def log_absolute_determinant(matrix: np.ndarray) -> float:
    sign, log_absolute = np.linalg.slogdet(matrix)
    if abs(sign) == 0.0 or not np.isfinite(log_absolute):
        return -math.inf
    return float(log_absolute)


def relative_matrix_error(matrix: np.ndarray) -> float:
    return float(
        np.linalg.norm(matrix + matrix.T)
        / max(1.0, float(np.linalg.norm(matrix)))
    )


def qr_unitary(rng: np.random.Generator) -> np.ndarray:
    raw = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    unitary, upper = np.linalg.qr(raw)
    diagonal = np.diag(upper)
    phases = np.ones_like(diagonal)
    nonzero = np.abs(diagonal) > 0.0
    phases[nonzero] = diagonal[nonzero] / np.abs(diagonal[nonzero])
    return unitary @ np.diag(phases)


def pfaffian_pivoted(matrix: np.ndarray, tolerance: float = 1.0e-14) -> complex:
    """Pivoted O(n^3) Pfaffian elimination for a complex antisymmetric matrix."""

    array = np.asarray(matrix, dtype=complex).copy()
    dimension = array.shape[0]
    if array.shape != (dimension, dimension) or dimension % 2:
        raise ValueError("Pfaffian requires an even square matrix")
    pfaffian = 1.0 + 0.0j
    for index in range(0, dimension - 1, 2):
        pivot_column = index + 1 + int(
            np.argmax(np.abs(array[index, index + 1 :]))
        )
        pivot = array[index, pivot_column]
        if abs(pivot) <= tolerance:
            return 0.0 + 0.0j
        if pivot_column != index + 1:
            array[[index + 1, pivot_column], :] = array[
                [pivot_column, index + 1], :
            ]
            array[:, [index + 1, pivot_column]] = array[
                :, [pivot_column, index + 1]
            ]
            pfaffian *= -1.0
        pivot = array[index, index + 1]
        pfaffian *= pivot
        if index + 2 < dimension:
            first = array[index, index + 2 :].copy()
            second = array[index + 1, index + 2 :].copy()
            update = (np.outer(second, first) - np.outer(first, second)) / pivot
            array[index + 2 :, index + 2 :] += update
            lower = array[index + 2 :, index + 2 :]
            array[index + 2 :, index + 2 :] = 0.5 * (lower - lower.T)
    return pfaffian


def real_map() -> tuple[np.ndarray, dict[str, float]]:
    epsilon = np.array([[0.0, 1.0], [-1.0, 0.0]], dtype=complex)
    p_right = np.zeros((FLAVOUR_DIMENSION, FLAVOUR_DIMENSION), dtype=complex)
    # Mixed order: nu_hL[0:3], N_hR[3:6], L_lR[6:9], N_lL[9:12].
    p_right[3:9, 3:9] = np.eye(6, dtype=complex)
    q_right = np.eye(FLAVOUR_DIMENSION, dtype=complex) - p_right
    q_spin = np.kron(np.eye(SPIN_DIMENSION, dtype=complex), q_right)
    e_spin = np.kron(epsilon, p_right)
    transformation = np.block(
        [[q_spin, e_spin], [-e_spin, q_spin]]
    )
    identity = np.eye(NAMBU_DIMENSION, dtype=complex)
    errors = {
        "symmetry": float(np.linalg.norm(transformation - transformation.T)),
        "involution": float(np.linalg.norm(transformation @ transformation - identity)),
        "unitarity": float(
            np.linalg.norm(transformation.conj().T @ transformation - identity)
        ),
    }
    return transformation, errors


def load_configuration(card: dict[str, Any], parent: Any) -> dict[str, Any]:
    configuration = parent.load_configuration(card)
    long_length = float(card["geometry"]["long_length"])
    neutral_kinetic = card["boundary_fermion_kinetics"]["junction"][
        "neutral_6x6"
    ]
    neutral_mass = card["junction_masses"]["neutral_6x6"]
    configuration["Z_neutral6"] = long_length * encoded_matrix(neutral_kinetic)
    configuration["M_neutral6"] = encoded_matrix(neutral_mass)
    return configuration


def edge_nd(
    q_value: float, theta: float, configuration: dict[str, Any], parent: Any
) -> tuple[np.ndarray, np.ndarray]:
    momentum = q_value / configuration["long_length"]
    n_high, d_high = parent.high_nd(momentum, configuration)
    n_long, d_long = parent.long_nd(momentum, theta, configuration)
    return block_diagonal(n_high, n_long), block_diagonal(d_high, d_long)


def local_ledger(
    q_value: float, configuration: dict[str, Any]
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    momentum = q_value / configuration["long_length"]
    kinetic = np.zeros((FLAVOUR_DIMENSION, FLAVOUR_DIMENSION), dtype=complex)
    mass = np.zeros_like(kinetic)

    kinetic[0:3, 0:3] = momentum * configuration["Z_junction_high_ell"]
    # Charge conjugation sends the physical right-source kinetic form to its
    # transpose in the all-left frame.
    kinetic[6:9, 6:9] = momentum * configuration[
        "Z_junction_long_ell"
    ].T

    singlets = np.array([3, 4, 5, 9, 10, 11], dtype=int)
    kinetic[np.ix_(singlets, singlets)] = (
        momentum * configuration["Z_neutral6"]
    )

    lambda_all_left = configuration["lambda_ell"].conj()
    mass[0:3, 6:9] = lambda_all_left
    mass[6:9, 0:3] = lambda_all_left.T
    mass[np.ix_(singlets, singlets)] = configuration["M_neutral6"]

    epsilon = np.array([[0.0, 1.0], [-1.0, 0.0]], dtype=complex)
    kinetic_spin = np.kron(np.eye(SPIN_DIMENSION, dtype=complex), kinetic)
    pairing = np.kron(epsilon, mass)
    pairing_conjugate = np.kron(epsilon.conj(), mass.conj())
    action = np.block(
        [[pairing, -kinetic_spin.T], [kinetic_spin, pairing_conjugate]]
    )
    return action, kinetic, mass


def nambu_parts(
    q_value: float, theta: float, configuration: dict[str, Any], parent: Any
) -> dict[str, np.ndarray | float]:
    n_matrix, d_matrix = edge_nd(q_value, theta, configuration, parent)
    n_spin = np.kron(np.eye(SPIN_DIMENSION, dtype=complex), n_matrix)
    d_spin = np.kron(np.eye(SPIN_DIMENSION, dtype=complex), d_matrix)
    transformation, _ = real_map()
    action_junction, _, _ = local_ledger(q_value, configuration)

    mixed_response = -np.linalg.solve(d_matrix, n_matrix)
    mixed_spin = np.kron(
        np.eye(SPIN_DIMENSION, dtype=complex), mixed_response
    )
    zero_spin = np.zeros_like(mixed_spin)
    reduced_bulk = np.block(
        [[zero_spin, -mixed_spin.T], [mixed_spin, zero_spin]]
    )
    reduced = transformation.T @ reduced_bulk @ transformation + action_junction

    identity_spin_flavour = np.eye(2 * FLAVOUR_DIMENSION, dtype=complex)
    zero_nambu = np.zeros_like(d_spin)
    r_zero = np.block(
        [
            [identity_spin_flavour, zero_nambu],
            [zero_nambu, d_spin.T],
        ]
    )
    r_new = transformation @ r_zero @ transformation
    chart_bulk = np.block(
        [[zero_nambu, n_spin.T], [-n_spin, zero_nambu]]
    )
    chart_free = (
        transformation.T @ chart_bulk @ transformation
        + r_new.T @ action_junction @ r_new
    )
    return {
        "N": n_matrix,
        "D": d_matrix,
        "D_spin": d_spin,
        "A_J": action_junction,
        "A_reduced": reduced,
        "A_chart_free": chart_free,
        "R": r_new,
    }


def direct_log_magnitude(
    q_value: float, theta: float, configuration: dict[str, Any], parent: Any
) -> float:
    matrix = nambu_parts(q_value, theta, configuration, parent)[
        "A_chart_free"
    ]
    assert isinstance(matrix, np.ndarray)
    return 0.5 * log_absolute_determinant(matrix)


def direct_log_ratio(
    q_value: float, theta: float, configuration: dict[str, Any], parent: Any
) -> float:
    return direct_log_magnitude(
        q_value, theta, configuration, parent
    ) - direct_log_magnitude(q_value, 0.0, configuration, parent)


def cap_factorized_log_magnitude(
    q_value: float, theta: float, configuration: dict[str, Any], parent: Any
) -> tuple[float, float]:
    parts = nambu_parts(q_value, theta, configuration, parent)
    d_matrix = parts["D"]
    reduced = parts["A_reduced"]
    assert isinstance(d_matrix, np.ndarray)
    assert isinstance(reduced, np.ndarray)
    value = 2.0 * log_absolute_determinant(d_matrix) + 0.5 * (
        log_absolute_determinant(reduced)
    )
    return value, float(np.linalg.cond(d_matrix))


def bare_configuration(configuration: dict[str, Any]) -> dict[str, Any]:
    result = copy.deepcopy(configuration)
    for key, value in tuple(result.items()):
        if key.startswith("Z_") or key.startswith("lambda_"):
            if isinstance(value, np.ndarray):
                result[key] = np.zeros_like(value)
    result["M_neutral6"] = np.zeros_like(result["M_neutral6"])
    return result


def transformed_configuration(
    configuration: dict[str, Any],
    u_psil: np.ndarray,
    u_psir: np.ndarray,
    u_lm: np.ndarray,
    *,
    transform_neutral_mass: bool,
) -> dict[str, Any]:
    result = copy.deepcopy(configuration)

    def conjugate(key: str, unitary: np.ndarray) -> None:
        result[key] = unitary.conj().T @ configuration[key] @ unitary

    for key in ("M_Psi_L", "Z_short_PsiL", "Z_junction_high_ell"):
        conjugate(key, u_psil)
    for key in ("M_Psi_R", "Z_short_PsiR"):
        conjugate(key, u_psir)
    for key in (
        "M_Lm",
        "Z_long_Lm_2_1",
        "Z_long_Lm_1_2",
        "Z_junction_long_ell",
    ):
        conjugate(key, u_lm)
    result["lambda_ell"] = (
        u_psil.conj().T @ configuration["lambda_ell"] @ u_lm
    )

    u_singlet = block_diagonal(u_psir.conj(), u_lm)
    result["Z_neutral6"] = (
        u_singlet.conj().T @ configuration["Z_neutral6"] @ u_singlet
    )
    if transform_neutral_mass:
        result["M_neutral6"] = (
            u_singlet.T @ configuration["M_neutral6"] @ u_singlet
        )
    return result


def high_long_schur_error(matrix: np.ndarray) -> float:
    particle_dimension = 2 * FLAVOUR_DIMENSION
    high: list[int] = []
    long: list[int] = []
    for nambu_offset in (0, particle_dimension):
        for spin in range(SPIN_DIMENSION):
            start = nambu_offset + spin * FLAVOUR_DIMENSION
            high.extend(range(start, start + 6))
            long.extend(range(start + 6, start + 12))
    order = high + long
    reordered = matrix[np.ix_(order, order)]
    split = len(high)
    a_high = reordered[:split, :split]
    bridge = reordered[:split, split:]
    a_long = reordered[split:, split:]
    schur = a_long + bridge.T @ np.linalg.solve(a_high, bridge)
    direct = 0.5 * log_absolute_determinant(reordered)
    factorized = 0.5 * (
        log_absolute_determinant(a_high) + log_absolute_determinant(schur)
    )
    return abs(direct - factorized)


def validate_structural_card(
    python: str, validator: Path, card_path: Path, repo_root: Path
) -> dict[str, Any]:
    completed = subprocess.run(
        [
            python,
            str(validator),
            str(card_path),
            "--level",
            "structural",
            "--repo-root",
            str(repo_root),
            "--json",
        ],
        check=False,
        capture_output=True,
        text=True,
    )
    if completed.returncode not in (0, 1):
        raise RuntimeError(completed.stderr.strip() or completed.stdout.strip())
    result = json.loads(completed.stdout)
    return {
        "return_code": completed.returncode,
        "valid": bool(result["valid"]),
        "warnings": result["warnings"],
        "errors": result["errors"],
        "pass": completed.returncode == 0
        and bool(result["valid"])
        and not result["warnings"],
    }


def main() -> None:
    script_path = Path(__file__).resolve()
    audit_dir = script_path.parent
    repo_root = audit_dir.parent
    protocol_path = (
        repo_root
        / "workplans"
        / "GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_PROTOCOL_v1.md"
    )
    card_path = audit_dir / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
    parent_path = audit_dir / "GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py"
    validator_path = audit_dir / "validate_gate761a_card.py"

    protocol_hash = sha256(protocol_path)
    if protocol_hash != EXPECTED_PROTOCOL_HASH:
        raise AssertionError(
            f"frozen protocol hash changed: {protocol_hash} != {EXPECTED_PROTOCOL_HASH}"
        )
    resolved_inputs = {
        "GATE761A_SYNTHETIC_VALIDATION_CARD.json": card_path,
        "GATE761A_QMINUS1_CLOSED_QUADRATIC_FORM_DOMAIN_MAP.md": (
            audit_dir / "GATE761A_QMINUS1_CLOSED_QUADRATIC_FORM_DOMAIN_MAP.md"
        ),
        "GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py": parent_path,
        "GATE761A_FULL_FERMION_SCHUR_DERIVATION.md": (
            audit_dir / "GATE761A_FULL_FERMION_SCHUR_DERIVATION.md"
        ),
        "GATE761A_MAXIMAL_GAUSSIAN_CARD_SPEC.md": (
            audit_dir / "GATE761A_MAXIMAL_GAUSSIAN_CARD_SPEC.md"
        ),
        "validate_gate761a_card.py": validator_path,
    }
    actual_hashes = {name: sha256(path) for name, path in resolved_inputs.items()}
    if actual_hashes != EXPECTED_INPUT_HASHES:
        raise AssertionError(
            "one or more frozen inputs changed: "
            + json.dumps(actual_hashes, sort_keys=True)
        )

    parent = load_parent(parent_path)
    with card_path.open("r", encoding="utf-8") as handle:
        card = json.load(handle)
    configuration = load_configuration(card, parent)
    structural = validate_structural_card(
        sys.executable, validator_path, card_path, repo_root
    )

    transformation, map_errors = real_map()
    real_map_pass = max(map_errors.values()) <= REAL_MAP_TOLERANCE

    # Bare opposite-projector anchor, including the registered spin/Nambu
    # factor of two.
    configuration_bare = bare_configuration(configuration)
    anchor_errors: list[float] = []
    anchor_half_ratios: list[float] = []
    for q_value in ANCHOR_Q:
        for theta in ANCHOR_THETA:
            half_ratio = 0.5 * direct_log_ratio(
                q_value, theta, configuration_bare, parent
            )
            analytic = parent.analytic_long_log_ratio(
                q_value, theta, configuration_bare
            )
            anchor_errors.append(abs(half_ratio - analytic))
            anchor_half_ratios.append(half_ratio)
    maximum_anchor_error = max(anchor_errors)
    anchor_sign = max(anchor_half_ratios) <= ANCHOR_TOLERANCE
    anchor_pass = maximum_anchor_error <= ANCHOR_TOLERANCE and anchor_sign

    # Chart-free cap identity and antisymmetry over the preregistered points.
    cap_errors: list[float] = []
    excluded_cap_points: list[dict[str, float]] = []
    antisymmetry_errors: dict[str, float] = {"A_J": 0.0, "A_reduced": 0.0, "Abar": 0.0}
    for q_value in ANCHOR_Q:
        for theta in ANCHOR_THETA:
            parts = nambu_parts(q_value, theta, configuration, parent)
            for output_key, label in (
                ("A_J", "A_J"),
                ("A_reduced", "A_reduced"),
                ("A_chart_free", "Abar"),
            ):
                matrix = parts[output_key]
                assert isinstance(matrix, np.ndarray)
                antisymmetry_errors[label] = max(
                    antisymmetry_errors[label], relative_matrix_error(matrix)
                )
            direct = 0.5 * log_absolute_determinant(parts["A_chart_free"])
            factorized, condition = cap_factorized_log_magnitude(
                q_value, theta, configuration, parent
            )
            if condition > CAP_CONDITION_CEILING:
                excluded_cap_points.append(
                    {"q": q_value, "theta": theta, "condition_D": condition}
                )
            else:
                cap_errors.append(abs(direct - factorized))
    maximum_antisymmetry_error = max(antisymmetry_errors.values())
    antisymmetry_pass = maximum_antisymmetry_error <= ANTISYMMETRY_TOLERANCE
    maximum_cap_error = max(cap_errors) if cap_errors else math.inf
    cap_pass = (
        len(cap_errors) >= CAP_MINIMUM_POINTS
        and maximum_cap_error <= CAP_TOLERANCE
    )

    # Pfaffian identities at the frozen covariance point.
    q_covariance, theta_covariance = COVARIANCE_POINT
    covariance_parts = nambu_parts(
        q_covariance, theta_covariance, configuration, parent
    )
    reduced_covariance = covariance_parts["A_reduced"]
    assert isinstance(reduced_covariance, np.ndarray)
    schur_error = high_long_schur_error(reduced_covariance)
    pfaffian = pfaffian_pivoted(reduced_covariance)
    determinant = np.linalg.det(reduced_covariance)
    pfaffian_square_error = float(
        abs(pfaffian * pfaffian - determinant)
        / max(abs(determinant), np.finfo(float).tiny)
    )
    pfaffian_pass = (
        schur_error <= SCHUR_TOLERANCE
        and pfaffian_square_error <= PFAFFIAN_TOLERANCE
    )

    # Family covariance and its preregistered broken-congruence control.
    rng = np.random.default_rng(BASIS_SEED)
    u_psil = qr_unitary(rng)
    u_psir = qr_unitary(rng)
    u_lm = qr_unitary(rng)
    reference_ratio = direct_log_ratio(
        q_covariance, theta_covariance, configuration, parent
    )
    covariance_configuration = transformed_configuration(
        configuration,
        u_psil,
        u_psir,
        u_lm,
        transform_neutral_mass=True,
    )
    covariance_ratio = direct_log_ratio(
        q_covariance, theta_covariance, covariance_configuration, parent
    )
    covariance_error = abs(covariance_ratio - reference_ratio)
    negative_configuration = transformed_configuration(
        configuration,
        u_psil,
        u_psir,
        u_lm,
        transform_neutral_mass=False,
    )
    negative_ratio = direct_log_ratio(
        q_covariance, theta_covariance, negative_configuration, parent
    )
    negative_change = abs(negative_ratio - reference_ratio)
    covariance_pass = (
        covariance_error <= COVARIANCE_TOLERANCE
        and negative_change >= NEGATIVE_CONTROL_FLOOR
    )

    # Wilson reflection and large-gauge tests of the positive magnitude only.
    even_errors: list[float] = []
    periodicity_errors: list[float] = []
    for q_value in SYMMETRY_Q:
        for theta in SYMMETRY_THETA:
            reference = direct_log_ratio(q_value, theta, configuration, parent)
            even_errors.append(
                abs(
                    reference
                    - direct_log_ratio(q_value, -theta, configuration, parent)
                )
            )
            periodicity_errors.append(
                abs(
                    reference
                    - direct_log_ratio(
                        q_value, theta + 2.0 * PI, configuration, parent
                    )
                )
            )
    maximum_even_error = max(even_errors)
    maximum_periodicity_error = max(periodicity_errors)
    symmetry_pass = (
        maximum_even_error <= SYMMETRY_TOLERANCE
        and maximum_periodicity_error <= SYMMETRY_TOLERANCE
    )

    ultraviolet_values = {
        str(q_value): direct_log_ratio(
            q_value, UV_THETA, configuration, parent
        )
        for q_value in UV_Q
    }
    ultraviolet_pass = (
        abs(ultraviolet_values["12.0"]) <= UV_ABSOLUTE_CEILING
        and abs(ultraviolet_values["12.0"])
        <= UV_RATIO_CEILING * abs(ultraviolet_values["10.0"])
    )

    # Insertion controls: these test use of each ledger block, not its value.
    controls: dict[str, dict[str, Any]] = {}
    control_configurations: dict[str, dict[str, Any]] = {}

    def register_control(name: str) -> dict[str, Any]:
        control = copy.deepcopy(configuration)
        control_configurations[name] = control
        return control

    register_control("lambda_ell")["lambda_ell"] = np.zeros_like(
        configuration["lambda_ell"]
    )
    z_cross = register_control("Z_hl")
    z_cross["Z_neutral6"][0:3, 3:6] = 0.0
    z_cross["Z_neutral6"][3:6, 0:3] = 0.0
    m_hh = register_control("M_hh")
    m_hh["M_neutral6"][0:3, 0:3] = 0.0
    m_hl = register_control("M_hl")
    m_hl["M_neutral6"][0:3, 3:6] = 0.0
    m_hl["M_neutral6"][3:6, 0:3] = 0.0
    m_ll = register_control("M_ll")
    m_ll["M_neutral6"][3:6, 3:6] = 0.0
    m_imaginary = register_control("imaginary_M6")
    m_imaginary["M_neutral6"] = m_imaginary["M_neutral6"].real.astype(
        complex
    )
    for name, control in control_configurations.items():
        control_ratio = direct_log_ratio(
            q_covariance, theta_covariance, control, parent
        )
        change = abs(control_ratio - reference_ratio)
        controls[name] = {
            "absolute_log_ratio_change": change,
            "floor": COMPLETENESS_FLOOR,
            "pass": change >= COMPLETENESS_FLOOR,
        }
    completeness_pass = all(entry["pass"] for entry in controls.values())

    # Compact chart-free zero diagnostic.
    minimum_margin = math.inf
    minimum_margin_point: dict[str, float] | None = None
    for q_value in DOMAIN_Q:
        for theta in DOMAIN_THETA:
            matrix = nambu_parts(q_value, theta, configuration, parent)[
                "A_chart_free"
            ]
            assert isinstance(matrix, np.ndarray)
            singular_values = np.linalg.svd(matrix, compute_uv=False)
            margin = float(singular_values[-1] / singular_values[0])
            if margin < minimum_margin:
                minimum_margin = margin
                minimum_margin_point = {"q": q_value, "theta": theta}
    domain_pass = minimum_margin > DOMAIN_MARGIN_FLOOR

    eta = card["topology_cp"]["eta"]
    eta_metadata_present = (
        isinstance(eta["branch_integer_by_sector"]["neutral_nambu"], int)
        and math.isfinite(float(eta["spectral_cut_angle"]))
        and float(eta["reference_wilson_angle"]) == 0.0
        and bool(eta["faithful_quotient_lift_id"])
        and bool(eta["pfaffian_orientation_id"])
    )

    test_passes = {
        "T1_frozen_inputs_and_structural_card": structural["pass"],
        "T2_real_map_and_antisymmetry": real_map_pass and antisymmetry_pass,
        "T3_bare_anchor": anchor_pass,
        "T4_chart_free_cap_identity": cap_pass,
        "T5_pfaffian_and_schur_algebra": pfaffian_pass,
        "T6_family_covariance_with_negative_control": covariance_pass,
        "T7_wilson_magnitude_symmetries": symmetry_pass,
        "T8_ultraviolet_magnitude_diagnostic": ultraviolet_pass,
        "T9_completeness_insertion_controls": completeness_pass,
        "T10_compact_chart_free_zero_diagnostic": domain_pass,
    }
    magnitude_pass = all(test_passes.values())
    result = (
        "PASS / NEUTRAL-REAL-MAP-MAGNITUDE-SLICE-ONLY"
        if magnitude_pass
        else "FAIL / NEUTRAL-REAL-MAP-MAGNITUDE-SLICE"
    )

    payload = {
        "result": result,
        "all_registered_magnitude_tests_pass": magnitude_pass,
        "artifacts": {
            "protocol_path": str(protocol_path.relative_to(repo_root)),
            "protocol_sha256": protocol_hash,
            "card_path": str(card_path.relative_to(repo_root)),
            "card_sha256": actual_hashes[
                "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
            ],
            "engine_path": str(script_path.relative_to(repo_root)),
            "engine_sha256": sha256(script_path),
            "frozen_input_hashes": actual_hashes,
        },
        "dimensions": {
            "mixed_flavour_sources": FLAVOUR_DIMENSION,
            "spin_flavour": 2 * FLAVOUR_DIMENSION,
            "nambu_chart_free": NAMBU_DIMENSION,
            "singlet_subspace": 6,
        },
        "real_map": {
            "converted_slots": ["N_hR", "L_lR"],
            "errors": map_errors,
            "threshold": REAL_MAP_TOLERANCE,
            "pass": real_map_pass,
            "newly_frozen_matched_convention": True,
            "metric_bundle_derived": False,
        },
        "antisymmetry": {
            "errors": antisymmetry_errors,
            "maximum_relative_error": maximum_antisymmetry_error,
            "threshold": ANTISYMMETRY_TOLERANCE,
            "pass": antisymmetry_pass,
        },
        "bare_anchor": {
            "evaluations": len(anchor_errors),
            "maximum_absolute_half_log_ratio_error": maximum_anchor_error,
            "maximum_nonzero_theta_half_log_ratio": max(anchor_half_ratios),
            "theta_zero_sign_reproduced": anchor_sign,
            "threshold": ANCHOR_TOLERANCE,
            "pass": anchor_pass,
        },
        "chart_free_cap_identity": {
            "included_points": len(cap_errors),
            "excluded_points": excluded_cap_points,
            "minimum_required_points": CAP_MINIMUM_POINTS,
            "condition_ceiling": CAP_CONDITION_CEILING,
            "maximum_absolute_log_magnitude_error": maximum_cap_error,
            "threshold": CAP_TOLERANCE,
            "pass": cap_pass,
        },
        "pfaffian_nambu_algebra": {
            "point": {"q": q_covariance, "theta": theta_covariance},
            "high_long_schur_log_magnitude_error": schur_error,
            "schur_threshold": SCHUR_TOLERANCE,
            "pfaffian_square_relative_error": pfaffian_square_error,
            "pfaffian_threshold": PFAFFIAN_TOLERANCE,
            "pass": pfaffian_pass,
        },
        "family_covariance": {
            "seed": BASIS_SEED,
            "point": {"q": q_covariance, "theta": theta_covariance},
            "log_ratio_error": covariance_error,
            "threshold": COVARIANCE_TOLERANCE,
            "negative_control": "leave M6 untransformed",
            "negative_control_change": negative_change,
            "negative_control_floor": NEGATIVE_CONTROL_FLOOR,
            "pass": covariance_pass,
        },
        "wilson_magnitude_symmetries": {
            "maximum_evenness_error": maximum_even_error,
            "maximum_periodicity_error": maximum_periodicity_error,
            "threshold": SYMMETRY_TOLERANCE,
            "pass": symmetry_pass,
            "anomaly_safe_phase_claim": False,
        },
        "ultraviolet_magnitude_diagnostic": {
            "log_ratios": ultraviolet_values,
            "absolute_q12_ceiling": UV_ABSOLUTE_CEILING,
            "q12_to_q10_ratio_ceiling": UV_RATIO_CEILING,
            "pass": ultraviolet_pass,
        },
        "completeness_insertion_controls": {
            "point": {"q": q_covariance, "theta": theta_covariance},
            "controls": controls,
            "pass": completeness_pass,
        },
        "compact_domain_diagnostic": {
            "evaluations": len(DOMAIN_Q) * len(DOMAIN_THETA),
            "minimum_relative_singular_margin": minimum_margin,
            "minimum_point": minimum_margin_point,
            "threshold": DOMAIN_MARGIN_FLOOR,
            "interval_enclosure": False,
            "minkowski_residue_test": False,
            "pass": domain_pass,
        },
        "eta_stop": {
            "metadata_present": eta_metadata_present,
            "eta_phase_evaluated": False,
            "anomaly_safe_periodicity": False,
            "full_T8_pass": False,
            "status": "ETA-PHASE-NOT-EVALUABLE",
        },
        "test_passes": test_passes,
        "scope_flags": {
            "continuous_neutral_ledger_complete": True,
            "provisional_real_map_frozen": True,
            "physical_real_map_derived": False,
            "full_Card_A_engine": False,
            "Gate_761_reentry_licensed": False,
            "potential_integrated": False,
            "minimum_searched": False,
            "observed_data_used": False,
        },
    }
    print(json.dumps(payload, indent=2, sort_keys=True, allow_nan=False))
    if not magnitude_pass:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
