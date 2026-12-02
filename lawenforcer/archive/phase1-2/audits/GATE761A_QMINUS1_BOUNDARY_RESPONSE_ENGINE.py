#!/usr/bin/env python3
"""Exact three-family Q=-1 Gate-761A boundary-response slice.

This module implements the explicit closed-quadratic-form domain fixed in
``GATE761A_QMINUS1_CLOSED_QUADRATIC_FORM_DOMAIN_MAP.md``.  Its primary
spectral object is the unreduced 24 by 24 matching matrix.  The Weyl-response
chart is used only for a cap-times-Schur cross-check away from chart poles.

The program is deliberately not a Wilson-potential engine: it performs no
momentum integration, no minimization and no parameter search.  Passing this
slice cannot license Gate 761 re-entry or constitute full Card-A ENGINE PASS.
"""

from __future__ import annotations

import copy
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
from typing import Any

import numpy as np


PI = math.pi
FAMILY_DIMENSION = 3
BASIS_SEED = 761_101

ANCHOR_Q = (0.03, 0.20, 0.80, 2.50, 7.00)
ANCHOR_THETA = (0.20, 0.70, 1.30, 2.20, PI)
SYMMETRY_Q = (0.03, 0.30, 1.00, 4.00)
SYMMETRY_THETA = (0.37, 1.17, 2.41)
UV_Q = (8.0, 10.0, 12.0)
UV_THETA = 1.17
DOMAIN_THETA = tuple(np.linspace(0.0, PI, 65))
DOMAIN_Q = (0.03,) + tuple(np.linspace(0.05, 8.0, 64))

ANCHOR_TOLERANCE = 1.0e-10
CAP_TOLERANCE = 1.0e-10
CAP_CONDITION_CEILING = 1.0e12
CAP_MINIMUM_POINTS = 20
COVARIANCE_TOLERANCE = 1.0e-10
NEGATIVE_CONTROL_FLOOR = 1.0e-8
SYMMETRY_TOLERANCE = 1.0e-10
UV_ABSOLUTE_CEILING = 1.0e-7
UV_RATIO_CEILING = 0.1
DOMAIN_MARGIN_FLOOR = 1.0e-10

EXPECTED_PROTOCOL_HASH = (
    "130be50a4da508e8548a0c3d9dc5537b89385b79fb31b1379d1170af4cb4ed4b"
)
EXPECTED_CARD_HASH = (
    "b73c7d290caca0716c105dff84a49f794f2ce8896d98993a60790a4e56df5c65"
)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def encoded_matrix(block: dict[str, Any]) -> np.ndarray:
    return np.asarray(block["real"], dtype=float) + 1j * np.asarray(
        block["imag"], dtype=float
    )


def block_diagonal(*matrices: np.ndarray) -> np.ndarray:
    row_sizes = [matrix.shape[0] for matrix in matrices]
    column_sizes = [matrix.shape[1] for matrix in matrices]
    result = np.zeros((sum(row_sizes), sum(column_sizes)), dtype=complex)
    row = 0
    column = 0
    for matrix in matrices:
        result[
            row : row + matrix.shape[0], column : column + matrix.shape[1]
        ] = matrix
        row += matrix.shape[0]
        column += matrix.shape[1]
    return result


def matrix_transfer(momentum: float, mass: np.ndarray, length: float) -> np.ndarray:
    """Equation (6) of the frozen Q=-1 domain map.

    ``mass`` may be any Hermitian family matrix; it is not diagonalized by a
    boundary-field redefinition.  The spectral evaluation below is only the
    matrix functional calculus needed for the exact bulk propagator.
    """

    eigenvalues, eigenvectors = np.linalg.eigh(mass)
    kappa = np.sqrt(momentum * momentum + eigenvalues * eigenvalues)
    cosine = np.cosh(length * kappa)
    sine_over_kappa = np.empty_like(kappa)
    small = kappa < 1.0e-14
    sine_over_kappa[small] = length
    sine_over_kappa[~small] = np.sinh(length * kappa[~small]) / kappa[~small]

    def matrix_function(values: np.ndarray) -> np.ndarray:
        return (eigenvectors * values) @ eigenvectors.conj().T

    c_matrix = matrix_function(cosine)
    ms_matrix = matrix_function(eigenvalues * sine_over_kappa)
    ps_matrix = matrix_function(momentum * sine_over_kappa)
    return np.block(
        [[c_matrix + ms_matrix, ps_matrix], [ps_matrix, c_matrix - ms_matrix]]
    )


def left_polarization(epsilon: int) -> np.ndarray:
    identity = np.eye(FAMILY_DIMENSION, dtype=complex)
    zero = np.zeros_like(identity)
    return np.block([[identity, zero], [zero, epsilon * identity]])


def right_polarization(epsilon: int) -> np.ndarray:
    identity = np.eye(FAMILY_DIMENSION, dtype=complex)
    zero = np.zeros_like(identity)
    return np.block([[zero, identity], [-epsilon * identity, zero]])


def nd_from_polarized_transfer(
    polarized_transfer: np.ndarray,
    momentum: float,
    far_kinetic: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    source_dimension = polarized_transfer.shape[0] // 2
    t11 = polarized_transfer[:source_dimension, :source_dimension]
    t12 = polarized_transfer[:source_dimension, source_dimension:]
    t21 = polarized_transfer[source_dimension:, :source_dimension]
    t22 = polarized_transfer[source_dimension:, source_dimension:]
    n_matrix = momentum * far_kinetic @ t11 + t21
    d_matrix = momentum * far_kinetic @ t12 + t22
    return n_matrix, d_matrix


def high_nd(
    momentum: float, configuration: dict[str, Any]
) -> tuple[np.ndarray, np.ndarray]:
    pieces_n: list[np.ndarray] = []
    pieces_d: list[np.ndarray] = []
    for species, source_chirality, far_kinetic in (
        ("Psi_L", "L", configuration["Z_short_PsiL"]),
        ("Psi_R", "R", configuration["Z_short_PsiR"]),
    ):
        raw_transfer = matrix_transfer(
            momentum,
            configuration[f"M_{species}"],
            configuration["short_length"],
        )
        if source_chirality == "L":
            p_junction = left_polarization(-1)
            p_far = left_polarization(+1)
        else:
            p_junction = right_polarization(-1)
            p_far = right_polarization(+1)
        polarized = p_far @ raw_transfer @ p_junction.conj().T
        n_matrix, d_matrix = nd_from_polarized_transfer(
            polarized, momentum, far_kinetic
        )
        pieces_n.append(n_matrix)
        pieces_d.append(d_matrix)
    return block_diagonal(*pieces_n), block_diagonal(*pieces_d)


def long_polarizations(theta: float) -> tuple[np.ndarray, np.ndarray]:
    """Return P_J and P_F(theta) in raw order (L_d,L_s,R_d,R_s)."""

    n = FAMILY_DIMENSION
    identity = np.eye(n, dtype=complex)
    zero = np.zeros_like(identity)

    # x_J=(R_d,L_s), y_J=(L_d,-R_s).
    p_junction = np.block(
        [
            [zero, zero, identity, zero],
            [zero, identity, zero, zero],
            [identity, zero, zero, zero],
            [zero, zero, zero, -identity],
        ]
    )

    # First rotate the two internal components at the physical far endpoint,
    # then take x_F=(L_d,R_s), y_F=(R_d,-L_s).
    cosine = math.cos(0.5 * theta)
    sine = math.sin(0.5 * theta)
    u_theta = np.array(
        [[cosine, sine], [-sine, cosine]], dtype=complex
    )
    wilson = block_diagonal(
        np.kron(u_theta, identity), np.kron(u_theta, identity)
    )
    p_far_bare = np.block(
        [
            [identity, zero, zero, zero],
            [zero, zero, zero, identity],
            [zero, zero, identity, zero],
            [zero, -identity, zero, zero],
        ]
    )
    return p_junction, p_far_bare @ wilson


def long_nd(
    momentum: float, theta: float, configuration: dict[str, Any]
) -> tuple[np.ndarray, np.ndarray]:
    mass = configuration["M_Lm"]
    length = configuration["long_length"]
    transfer_one_component = matrix_transfer(momentum, mass, length)
    a_matrix = transfer_one_component[:3, :3]
    b_matrix = transfer_one_component[:3, 3:]
    c_matrix = transfer_one_component[3:, :3]
    d_matrix = transfer_one_component[3:, 3:]
    zero = np.zeros_like(a_matrix)
    raw_transfer = np.block(
        [
            [a_matrix, zero, b_matrix, zero],
            [zero, a_matrix, zero, b_matrix],
            [c_matrix, zero, d_matrix, zero],
            [zero, c_matrix, zero, d_matrix],
        ]
    )
    p_junction, p_far = long_polarizations(theta)
    polarized = p_far @ raw_transfer @ p_junction.conj().T
    far_kinetic = block_diagonal(
        configuration["Z_long_Lm_2_1"],
        configuration["Z_long_Lm_1_2"],
    )
    return nd_from_polarized_transfer(polarized, momentum, far_kinetic)


def matching_parts(
    q_value: float, theta: float, configuration: dict[str, Any]
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    momentum = q_value / configuration["long_length"]
    n_high, d_high = high_nd(momentum, configuration)
    n_long, d_long = long_nd(momentum, theta, configuration)
    b_high = momentum * block_diagonal(
        configuration["Z_junction_high_ell"],
        configuration["Z_junction_high_e"],
    )
    b_long = momentum * block_diagonal(
        configuration["Z_junction_long_ell"],
        configuration["Z_junction_long_e"],
    )
    bridge = block_diagonal(
        configuration["lambda_ell"], configuration["lambda_e"]
    )
    zero = np.zeros((6, 6), dtype=complex)
    identity = np.eye(6, dtype=complex)
    matching = np.block(
        [
            [n_high, zero, d_high, zero],
            [zero, n_long, zero, d_long],
            [b_high, bridge, identity, zero],
            [bridge.conj().T, b_long, zero, identity],
        ]
    )
    return matching, n_high, d_high, n_long, d_long


def log_absolute_determinant(matrix: np.ndarray) -> float:
    sign, log_absolute = np.linalg.slogdet(matrix)
    if abs(sign) == 0.0 or not np.isfinite(log_absolute):
        return -math.inf
    return float(log_absolute)


def direct_log_determinant(
    momentum: float, theta: float, configuration: dict[str, Any]
) -> float:
    matching, _, _, _, _ = matching_parts(momentum, theta, configuration)
    return log_absolute_determinant(matching)


def direct_log_ratio(
    momentum: float, theta: float, configuration: dict[str, Any]
) -> float:
    return direct_log_determinant(
        momentum, theta, configuration
    ) - direct_log_determinant(momentum, 0.0, configuration)


def cap_schur_log_determinant(
    q_value: float, theta: float, configuration: dict[str, Any]
) -> tuple[float, float]:
    _, n_high, d_high, n_long, d_long = matching_parts(
        q_value, theta, configuration
    )
    momentum = q_value / configuration["long_length"]
    b_high = momentum * block_diagonal(
        configuration["Z_junction_high_ell"],
        configuration["Z_junction_high_e"],
    )
    b_long = momentum * block_diagonal(
        configuration["Z_junction_long_ell"],
        configuration["Z_junction_long_e"],
    )
    bridge = block_diagonal(
        configuration["lambda_ell"], configuration["lambda_e"]
    )
    omega_high = -np.linalg.solve(d_high, n_high)
    omega_long = -np.linalg.solve(d_long, n_long)
    kernel = np.block(
        [
            [b_high + omega_high, bridge],
            [bridge.conj().T, b_long + omega_long],
        ]
    )
    log_value = (
        log_absolute_determinant(d_high)
        + log_absolute_determinant(d_long)
        + log_absolute_determinant(kernel)
    )
    condition = max(np.linalg.cond(d_high), np.linalg.cond(d_long))
    return log_value, float(condition)


def load_configuration(card: dict[str, Any]) -> dict[str, Any]:
    long_length = float(card["geometry"]["long_length"])
    short_length = float(card["geometry"]["short_length"])
    bulk = card["bulk_fermions"]
    boundary = card["boundary_fermion_kinetics"]
    short_far = boundary["short_far"]
    long_far = boundary["long_far"]
    junction_high = boundary["junction"]["high_nonneutral"]
    junction_long = boundary["junction"]["long_nonneutral"]
    charged = card["junction_masses"]["charged"]

    # Boundary kinetic coordinates are coefficient / L, so R=L Z.
    def boundary_matrix(block: dict[str, Any]) -> np.ndarray:
        return long_length * encoded_matrix(block)

    def mass_matrix(species: str, edge_length: float) -> np.ndarray:
        coordinates = np.asarray(
            bulk[species]["mass_eigenvalues"], dtype=float
        )
        return np.diag(coordinates / edge_length).astype(complex)

    return {
        "short_length": short_length,
        "long_length": long_length,
        "M_Psi_L": mass_matrix("Psi_L", short_length),
        "M_Psi_R": mass_matrix("Psi_R", short_length),
        "M_Lm": mass_matrix("L_m", long_length),
        "Z_short_PsiL": boundary_matrix(short_far["Psi_L"]),
        "Z_short_PsiR": boundary_matrix(short_far["Psi_R"]),
        "Z_long_Lm_2_1": boundary_matrix(long_far["L_m_2_1"]),
        "Z_long_Lm_1_2": boundary_matrix(long_far["L_m_1_2"]),
        "Z_junction_high_ell": boundary_matrix(junction_high["ell"]),
        "Z_junction_high_e": boundary_matrix(junction_high["e"]),
        "Z_junction_long_ell": boundary_matrix(junction_long["ell"]),
        "Z_junction_long_e": boundary_matrix(junction_long["e"]),
        "lambda_ell": encoded_matrix(charged["lambda_ell"]),
        # The card convention is explicitly high-row / long-column.
        "lambda_e": encoded_matrix(charged["lambda_e"]),
    }


def zero_contacts_and_bridges(configuration: dict[str, Any]) -> dict[str, Any]:
    result = copy.deepcopy(configuration)
    for key in result:
        if key.startswith("Z_") or key.startswith("lambda_"):
            result[key] = np.zeros_like(result[key])
    return result


def analytic_long_log_ratio(
    q_value: float, theta: float, configuration: dict[str, Any]
) -> float:
    momentum = q_value / configuration["long_length"]
    eigenvalues = np.linalg.eigvalsh(configuration["M_Lm"])
    length = configuration["long_length"]
    total = 0.0
    for mass in eigenvalues:
        kappa = math.sqrt(momentum * momentum + float(mass) ** 2)
        if kappa < 1.0e-14:
            sine_term = momentum * length
        else:
            sine_term = momentum * math.sinh(length * kappa) / kappa
        numerator = sine_term * sine_term + math.cos(0.5 * theta) ** 2
        denominator = sine_term * sine_term + 1.0
        total += math.log(numerator / denominator)
    return total


def qr_unitary(rng: np.random.Generator) -> np.ndarray:
    raw = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    unitary, upper = np.linalg.qr(raw)
    diagonal = np.diag(upper)
    phases = np.ones_like(diagonal)
    nonzero = np.abs(diagonal) > 0.0
    phases[nonzero] = diagonal[nonzero] / np.abs(diagonal[nonzero])
    return unitary @ np.diag(phases)


def transformed_configuration(
    configuration: dict[str, Any],
    u_psil: np.ndarray,
    u_psir: np.ndarray,
    u_lm: np.ndarray,
    *,
    transform_lambda_e: bool,
) -> dict[str, Any]:
    result = copy.deepcopy(configuration)

    def conjugate(key: str, unitary: np.ndarray) -> None:
        result[key] = unitary.conj().T @ configuration[key] @ unitary

    for key in ("M_Psi_L", "Z_short_PsiL", "Z_junction_high_ell"):
        conjugate(key, u_psil)
    for key in ("M_Psi_R", "Z_short_PsiR", "Z_junction_high_e"):
        conjugate(key, u_psir)
    for key in (
        "M_Lm",
        "Z_long_Lm_2_1",
        "Z_long_Lm_1_2",
        "Z_junction_long_ell",
        "Z_junction_long_e",
    ):
        conjugate(key, u_lm)

    result["lambda_ell"] = (
        u_psil.conj().T @ configuration["lambda_ell"] @ u_lm
    )
    if transform_lambda_e:
        result["lambda_e"] = (
            u_psir.conj().T @ configuration["lambda_e"] @ u_lm
        )
    return result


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
    repo_root = script_path.parent.parent
    protocol_path = repo_root / "workplans" / "GATE761A_QMINUS1_ENGINE_PROTOCOL_v1.md"
    card_path = script_path.parent / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
    validator_path = script_path.parent / "validate_gate761a_card.py"

    protocol_hash = sha256(protocol_path)
    card_hash = sha256(card_path)
    if protocol_hash != EXPECTED_PROTOCOL_HASH:
        raise AssertionError(
            f"frozen protocol hash changed: {protocol_hash} != {EXPECTED_PROTOCOL_HASH}"
        )
    if card_hash != EXPECTED_CARD_HASH:
        raise AssertionError(
            f"frozen card hash changed: {card_hash} != {EXPECTED_CARD_HASH}"
        )

    with card_path.open("r", encoding="utf-8") as handle:
        card = json.load(handle)
    configuration = load_configuration(card)

    structural = validate_structural_card(
        sys.executable, validator_path, card_path, repo_root
    )

    # Registered bare Gate-761 long-spinor anchor and theta=0 sign.
    bare_configuration = zero_contacts_and_bridges(configuration)
    anchor_errors: list[float] = []
    anchor_log_ratios: list[float] = []
    for momentum in ANCHOR_Q:
        for theta in ANCHOR_THETA:
            direct = direct_log_ratio(momentum, theta, bare_configuration)
            analytic = analytic_long_log_ratio(
                momentum, theta, bare_configuration
            )
            anchor_errors.append(abs(direct - analytic))
            anchor_log_ratios.append(direct)
    maximum_anchor_error = max(anchor_errors)
    theta_zero_sign_reproduced = max(anchor_log_ratios) <= ANCHOR_TOLERANCE
    anchor_pass = (
        maximum_anchor_error <= ANCHOR_TOLERANCE
        and theta_zero_sign_reproduced
    )

    # Registered cap-times-Schur identity on the synthetic card.
    cap_errors: list[float] = []
    excluded_cap_points: list[dict[str, float]] = []
    for momentum in ANCHOR_Q:
        for theta in ANCHOR_THETA:
            direct = direct_log_determinant(momentum, theta, configuration)
            factorized, condition = cap_schur_log_determinant(
                momentum, theta, configuration
            )
            if condition > CAP_CONDITION_CEILING:
                excluded_cap_points.append(
                    {"q": momentum, "theta": theta, "condition_D": condition}
                )
            else:
                cap_errors.append(abs(direct - factorized))
    maximum_cap_error = max(cap_errors) if cap_errors else math.inf
    cap_pass = (
        len(cap_errors) >= CAP_MINIMUM_POINTS
        and maximum_cap_error <= CAP_TOLERANCE
    )

    # Registered independent family-basis changes and negative control.
    rng = np.random.default_rng(BASIS_SEED)
    u_psil = qr_unitary(rng)
    u_psir = qr_unitary(rng)
    u_lm = qr_unitary(rng)
    covariance_point = {"q": 0.73, "theta": 1.17}
    reference_ratio = direct_log_ratio(
        covariance_point["q"], covariance_point["theta"], configuration
    )
    covariant_configuration = transformed_configuration(
        configuration, u_psil, u_psir, u_lm, transform_lambda_e=True
    )
    covariant_ratio = direct_log_ratio(
        covariance_point["q"],
        covariance_point["theta"],
        covariant_configuration,
    )
    covariance_error = abs(covariant_ratio - reference_ratio)
    negative_configuration = transformed_configuration(
        configuration, u_psil, u_psir, u_lm, transform_lambda_e=False
    )
    negative_ratio = direct_log_ratio(
        covariance_point["q"],
        covariance_point["theta"],
        negative_configuration,
    )
    negative_control_change = abs(negative_ratio - reference_ratio)
    covariance_pass = (
        covariance_error <= COVARIANCE_TOLERANCE
        and negative_control_change >= NEGATIVE_CONTROL_FLOOR
    )

    # Registered large-gauge / reflection tests of the determinant magnitude.
    even_errors: list[float] = []
    periodicity_errors: list[float] = []
    for momentum in SYMMETRY_Q:
        for theta in SYMMETRY_THETA:
            reference = direct_log_ratio(momentum, theta, configuration)
            even_errors.append(
                abs(reference - direct_log_ratio(momentum, -theta, configuration))
            )
            periodicity_errors.append(
                abs(
                    reference
                    - direct_log_ratio(momentum, theta + 2.0 * PI, configuration)
                )
            )
    maximum_even_error = max(even_errors)
    maximum_periodicity_error = max(periodicity_errors)
    symmetry_pass = (
        maximum_even_error <= SYMMETRY_TOLERANCE
        and maximum_periodicity_error <= SYMMETRY_TOLERANCE
    )

    # Registered UV tail diagnostic, with the unreduced determinant primary.
    ultraviolet_values = {
        str(momentum): direct_log_ratio(momentum, UV_THETA, configuration)
        for momentum in UV_Q
    }
    ultraviolet_pass = (
        abs(ultraviolet_values["12.0"]) <= UV_ABSOLUTE_CEILING
        and abs(ultraviolet_values["12.0"])
        <= UV_RATIO_CEILING * abs(ultraviolet_values["10.0"])
    )

    # Registered compact-grid singular-value diagnostic.  It is not an
    # interval proof and is intentionally not promoted to full Card-A T7.
    minimum_margin = math.inf
    minimum_margin_point: dict[str, float] | None = None
    for momentum in DOMAIN_Q:
        for theta in DOMAIN_THETA:
            matching, _, _, _, _ = matching_parts(
                momentum, theta, configuration
            )
            singular_values = np.linalg.svd(matching, compute_uv=False)
            margin = float(singular_values[-1] / singular_values[0])
            if margin < minimum_margin:
                minimum_margin = margin
                minimum_margin_point = {"q": momentum, "theta": theta}
    domain_pass = minimum_margin > DOMAIN_MARGIN_FLOOR

    # Demonstrate that the fixture actually exercises noncommuting family
    # matrices rather than three independent scalar copies.
    commutator_norms = {
        "PsiL_mass_vs_short_far": float(
            np.linalg.norm(
                configuration["M_Psi_L"] @ configuration["Z_short_PsiL"]
                - configuration["Z_short_PsiL"] @ configuration["M_Psi_L"]
            )
        ),
        "PsiR_mass_vs_short_far": float(
            np.linalg.norm(
                configuration["M_Psi_R"] @ configuration["Z_short_PsiR"]
                - configuration["Z_short_PsiR"] @ configuration["M_Psi_R"]
            )
        ),
        "Lm_mass_vs_doublet_far": float(
            np.linalg.norm(
                configuration["M_Lm"] @ configuration["Z_long_Lm_2_1"]
                - configuration["Z_long_Lm_2_1"] @ configuration["M_Lm"]
            )
        ),
    }

    test_passes = {
        "T1_structural_card": structural["pass"],
        "T2_bare_anchor_and_decoupling": anchor_pass,
        "T3_cap_identity": cap_pass,
        "T4_family_covariance_with_negative_control": covariance_pass,
        "T5_wilson_symmetries": symmetry_pass,
        "T6_ultraviolet_diagnostic": ultraviolet_pass,
        "T7_compact_grid_zero_diagnostic": domain_pass,
    }
    all_pass = all(test_passes.values())

    payload = {
        "artifacts": {
            "protocol_path": str(protocol_path.relative_to(repo_root)),
            "protocol_sha256": protocol_hash,
            "card_path": str(card_path.relative_to(repo_root)),
            "card_sha256": card_hash,
            "engine_path": str(script_path.relative_to(repo_root)),
            "engine_sha256": sha256(script_path),
        },
        "scope_flags": {
            "potential_integrated": False,
            "minimum_searched": False,
            "observed_data_used": False,
            "full_Card_A_engine": False,
            "Gate_761_reentry_licensed": False,
        },
        "registered_grids": {
            "anchor_q": ANCHOR_Q,
            "anchor_theta": ANCHOR_THETA,
            "cap_q": ANCHOR_Q,
            "cap_theta": ANCHOR_THETA,
            "symmetry_q": SYMMETRY_Q,
            "symmetry_theta": SYMMETRY_THETA,
            "ultraviolet_q": UV_Q,
            "ultraviolet_theta": UV_THETA,
            "domain_q": DOMAIN_Q,
            "domain_theta": DOMAIN_THETA,
        },
        "basis_seed": BASIS_SEED,
        "structural_card": structural,
        "bare_anchor": {
            "maximum_absolute_log_ratio_error": maximum_anchor_error,
            "threshold": ANCHOR_TOLERANCE,
            "maximum_nonzero_theta_log_ratio": max(anchor_log_ratios),
            "theta_zero_sign_reproduced": theta_zero_sign_reproduced,
            "evaluations": len(anchor_errors),
        },
        "cap_identity": {
            "maximum_absolute_log_determinant_error": maximum_cap_error,
            "threshold": CAP_TOLERANCE,
            "condition_ceiling": CAP_CONDITION_CEILING,
            "included_points": len(cap_errors),
            "minimum_required_points": CAP_MINIMUM_POINTS,
            "excluded_points": excluded_cap_points,
        },
        "family_covariance": {
            "point": covariance_point,
            "maximum_ratio_change": covariance_error,
            "threshold": COVARIANCE_TOLERANCE,
            "negative_control_ratio_change": negative_control_change,
            "negative_control_floor": NEGATIVE_CONTROL_FLOOR,
        },
        "wilson_symmetries": {
            "maximum_evenness_error": maximum_even_error,
            "maximum_periodicity_error": maximum_periodicity_error,
            "threshold": SYMMETRY_TOLERANCE,
        },
        "ultraviolet_diagnostic": {
            "log_ratios": ultraviolet_values,
            "absolute_q12_ceiling": UV_ABSOLUTE_CEILING,
            "q12_to_q10_ratio_ceiling": UV_RATIO_CEILING,
            "absolute_q12_to_q10_ratio": (
                abs(ultraviolet_values["12.0"])
                / max(abs(ultraviolet_values["10.0"]), np.finfo(float).tiny)
            ),
        },
        "compact_domain_diagnostic": {
            "minimum_relative_singular_margin": minimum_margin,
            "minimum_point": minimum_margin_point,
            "threshold": DOMAIN_MARGIN_FLOOR,
            "evaluations": len(DOMAIN_Q) * len(DOMAIN_THETA),
            "interval_enclosure": False,
        },
        "noncommuting_fixture_commutator_norms": commutator_norms,
        "test_passes": test_passes,
        "all_registered_slice_tests_pass": all_pass,
        "result": (
            "PASS / Q=-1-CHART-FREE-SLICE-ONLY"
            if all_pass
            else "FAIL / Q=-1-CHART-FREE-SLICE"
        ),
    }
    print(json.dumps(payload, indent=2, sort_keys=True))
    if not all_pass:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
