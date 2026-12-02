#!/usr/bin/env python3
"""Independent stress audit of the frozen Gate-761A neutral magnitude slice.

This verifier does not modify the frozen protocol, Card A, or engine.  It
reproduces the registered run, checks the Real-map and all-left ledger at
matrix level, tests Pfaffian algebra and family covariance, changes the
physical length unit at fixed q=pL, and probes between the registered T10
grid points.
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


EXPECTED_ENGINE_HASH = (
    "c72769098c2fb79df2f0f80863675145b3e726af036c640910cd5eef649b05ab"
)
FIRST_RUN_ENGINE_HASH = (
    "927b22ba327e3419db8b82981a38a6382739812b5a45720d9c2e0978b19dfb9a"
)
EXPECTED_PROTOCOL_HASH = (
    "a7a3e974f4276d39dac8bcb9133b8a75ea5865d0815ebcc168cfa46553b356f2"
)
ROOT_BRACKET = (7.956618, 7.956619)
ROOT_THETA = math.pi


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_module(name: str, path: Path) -> Any:
    specification = importlib.util.spec_from_file_location(name, path)
    if specification is None or specification.loader is None:
        raise RuntimeError(f"could not import {path}")
    module = importlib.util.module_from_spec(specification)
    specification.loader.exec_module(module)
    return module


def relative_error(left: np.ndarray, right: np.ndarray) -> float:
    return float(
        np.linalg.norm(left - right)
        / max(1.0, float(np.linalg.norm(left)), float(np.linalg.norm(right)))
    )


def singular_data(matrix: np.ndarray) -> dict[str, float]:
    values = np.linalg.svd(matrix, compute_uv=False)
    return {
        "sigma_min": float(values[-1]),
        "sigma_max": float(values[0]),
        "relative_margin": float(values[-1] / values[0]),
        "condition": float(values[0] / values[-1]),
    }


def brute_pfaffian(matrix: np.ndarray) -> complex:
    """Recursive reference Pfaffian, used only for small random matrices."""

    dimension = matrix.shape[0]
    if matrix.shape != (dimension, dimension) or dimension % 2:
        raise ValueError("reference Pfaffian requires an even square matrix")
    if dimension == 0:
        return 1.0 + 0.0j
    total = 0.0 + 0.0j
    for column in range(1, dimension):
        keep = [index for index in range(1, dimension) if index != column]
        minor = matrix[np.ix_(keep, keep)]
        total += ((-1) ** (column + 1)) * matrix[0, column] * brute_pfaffian(
            minor
        )
    return total


def transformed_configuration_independent(
    configuration: dict[str, Any],
    neutral: Any,
    u_psil: np.ndarray,
    u_psir: np.ndarray,
    u_lm: np.ndarray,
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
    u_singlet = neutral.block_diagonal(u_psir.conj(), u_lm)
    result["Z_neutral6"] = (
        u_singlet.conj().T @ configuration["Z_neutral6"] @ u_singlet
    )
    result["M_neutral6"] = (
        u_singlet.T @ configuration["M_neutral6"] @ u_singlet
    )
    return result


def root_by_reduced_pfaffian(
    neutral: Any,
    parent: Any,
    configuration: dict[str, Any],
) -> dict[str, Any]:
    def reduced_pfaffian(q_value: float) -> complex:
        reduced = neutral.nambu_parts(
            q_value, ROOT_THETA, configuration, parent
        )["A_reduced"]
        return neutral.pfaffian_pivoted(reduced)

    lower, upper = ROOT_BRACKET
    lower_value = reduced_pfaffian(lower)
    upper_value = reduced_pfaffian(upper)
    sign_change = bool(lower_value.real * upper_value.real < 0.0)
    for _ in range(55):
        midpoint = 0.5 * (lower + upper)
        midpoint_value = reduced_pfaffian(midpoint)
        if math.copysign(1.0, midpoint_value.real) == math.copysign(
            1.0, lower_value.real
        ):
            lower = midpoint
            lower_value = midpoint_value
        else:
            upper = midpoint
            upper_value = midpoint_value
    root = 0.5 * (lower + upper)
    parts = neutral.nambu_parts(root, ROOT_THETA, configuration, parent)
    reduced = parts["A_reduced"]
    chart_free = parts["A_chart_free"]
    d_matrix = parts["D"]
    root_pfaffian = neutral.pfaffian_pivoted(reduced)
    return {
        "theta": ROOT_THETA,
        "initial_bracket": list(ROOT_BRACKET),
        "bracket_pfaffians": {
            "lower": [float(reduced_pfaffian(ROOT_BRACKET[0]).real),
                      float(reduced_pfaffian(ROOT_BRACKET[0]).imag)],
            "upper": [float(reduced_pfaffian(ROOT_BRACKET[1]).real),
                      float(reduced_pfaffian(ROOT_BRACKET[1]).imag)],
        },
        "real_pfaffian_sign_change": sign_change,
        "q_root": root,
        "final_bracket_width": upper - lower,
        "root_reduced_pfaffian": [
            float(root_pfaffian.real),
            float(root_pfaffian.imag),
        ],
        "reduced": singular_data(reduced),
        "chart_free": singular_data(chart_free),
        "D": singular_data(d_matrix),
        "D_chart_nonsingular": bool(np.linalg.cond(d_matrix) < 1.0e12),
        "inside_registered_compact_domain": bool(0.03 <= root <= 8.0),
    }


def main() -> None:
    script_path = Path(__file__).resolve()
    audit_dir = script_path.parent
    repo_root = audit_dir.parent
    engine_path = audit_dir / "GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py"
    protocol_path = (
        repo_root
        / "workplans"
        / "GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_PROTOCOL_v1.md"
    )
    parent_path = audit_dir / "GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py"
    card_path = audit_dir / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"

    hashes = {
        "engine": sha256(engine_path),
        "protocol": sha256(protocol_path),
    }
    if hashes["engine"] != EXPECTED_ENGINE_HASH:
        raise AssertionError("neutral engine changed before independent audit")
    if hashes["protocol"] != EXPECTED_PROTOCOL_HASH:
        raise AssertionError("neutral protocol changed before independent audit")

    neutral = load_module("gate761a_neutral_under_audit", engine_path)
    parent = load_module("gate761a_parent_under_audit", parent_path)
    with card_path.open("r", encoding="utf-8") as handle:
        card = json.load(handle)
    configuration = neutral.load_configuration(card, parent)

    registered_run = subprocess.run(
        [sys.executable, str(engine_path)],
        check=False,
        capture_output=True,
        text=True,
    )
    registered_payload = json.loads(registered_run.stdout)
    registered_pass_reproduced = bool(
        registered_run.returncode == 0
        and registered_payload["all_registered_magnitude_tests_pass"]
    )

    # Partial particle-hole map: left slots are untouched; right slots are
    # exchanged between particle and hole with the registered epsilon map.
    transformation, real_map_errors = neutral.real_map()
    epsilon = np.array([[0.0, 1.0], [-1.0, 0.0]], dtype=complex)
    p_right = np.zeros((12, 12), dtype=complex)
    p_right[3:9, 3:9] = np.eye(6, dtype=complex)
    q_right = np.eye(12, dtype=complex) - p_right
    q_spin = np.kron(np.eye(2, dtype=complex), q_right)
    e_spin = np.kron(epsilon, p_right)
    expected_real_map = np.block([[q_spin, e_spin], [-e_spin, q_spin]])
    real_map_exact_error = relative_error(transformation, expected_real_map)

    # Build the entire local all-left ledger independently from the loaded
    # coefficients, then compare it entry by entry with the engine object.
    q_ledger = 0.731
    momentum = q_ledger / configuration["long_length"]
    kinetic_expected = np.zeros((12, 12), dtype=complex)
    mass_expected = np.zeros((12, 12), dtype=complex)
    kinetic_expected[0:3, 0:3] = (
        momentum * configuration["Z_junction_high_ell"]
    )
    kinetic_expected[6:9, 6:9] = (
        momentum * configuration["Z_junction_long_ell"].T
    )
    singlet_indices = np.array([3, 4, 5, 9, 10, 11])
    kinetic_expected[np.ix_(singlet_indices, singlet_indices)] = (
        momentum * configuration["Z_neutral6"]
    )
    mass_expected[0:3, 6:9] = configuration["lambda_ell"].conj()
    mass_expected[6:9, 0:3] = configuration["lambda_ell"].conj().T
    mass_expected[np.ix_(singlet_indices, singlet_indices)] = configuration[
        "M_neutral6"
    ]
    epsilon_spin = np.array([[0.0, 1.0], [-1.0, 0.0]], dtype=complex)
    kinetic_spin = np.kron(np.eye(2, dtype=complex), kinetic_expected)
    action_expected = np.block(
        [
            [
                np.kron(epsilon_spin, mass_expected),
                -kinetic_spin.T,
            ],
            [
                kinetic_spin,
                np.kron(epsilon_spin.conj(), mass_expected.conj().T),
            ],
        ]
    )
    action_actual, kinetic_actual, mass_actual = neutral.local_ledger(
        q_ledger, configuration
    )
    ledger_errors = {
        "kinetic": relative_error(kinetic_actual, kinetic_expected),
        "mass": relative_error(mass_actual, mass_expected),
        "A_J": relative_error(action_actual, action_expected),
        "kinetic_hermiticity": relative_error(
            kinetic_actual, kinetic_actual.conj().T
        ),
        "mass_symmetry": relative_error(mass_actual, mass_actual.T),
    }

    # Directly verify the chart-free congruence, including off-grid points.
    cap_congruence_errors: list[float] = []
    for q_value, theta in (
        (0.071, 0.413),
        (0.619, 2.003),
        (2.917, 1.337),
        (7.777, 3.031),
        (ROOT_BRACKET[0], ROOT_THETA),
    ):
        parts = neutral.nambu_parts(q_value, theta, configuration, parent)
        cap_congruence_errors.append(
            relative_error(
                parts["A_chart_free"],
                parts["R"].T @ parts["A_reduced"] @ parts["R"],
            )
        )

    # Compare the pivoted algorithm with a recursive Pfaffian and its
    # congruence law on independent small complex antisymmetric matrices.
    rng_pfaffian = np.random.default_rng(761_303)
    pfaffian_reference_errors: list[float] = []
    pfaffian_congruence_errors: list[float] = []
    for dimension in (2, 4, 6, 8):
        raw = rng_pfaffian.normal(size=(dimension, dimension)) + 1j * (
            rng_pfaffian.normal(size=(dimension, dimension))
        )
        antisymmetric = raw - raw.T
        reference = brute_pfaffian(antisymmetric)
        pivoted = neutral.pfaffian_pivoted(antisymmetric)
        pfaffian_reference_errors.append(
            float(abs(pivoted - reference) / max(1.0, abs(reference)))
        )
        transform = rng_pfaffian.normal(size=(dimension, dimension)) + 1j * (
            rng_pfaffian.normal(size=(dimension, dimension))
        )
        transformed = transform.T @ antisymmetric @ transform
        transformed_pfaffian = neutral.pfaffian_pivoted(transformed)
        expected_pfaffian = np.linalg.det(transform) * pivoted
        pfaffian_congruence_errors.append(
            float(
                abs(transformed_pfaffian - expected_pfaffian)
                / max(1.0, abs(expected_pfaffian))
            )
        )

    # Strengthen the scalar covariance test to a full 48x48 congruence check.
    rng_family = np.random.default_rng(761_404)
    u_psil = neutral.qr_unitary(rng_family)
    u_psir = neutral.qr_unitary(rng_family)
    u_lm = neutral.qr_unitary(rng_family)
    transformed_configuration = transformed_configuration_independent(
        configuration, neutral, u_psil, u_psir, u_lm
    )
    u_all_left = neutral.block_diagonal(
        u_psil, u_psir.conj(), u_lm.conj(), u_lm
    )
    u_spin = np.kron(np.eye(2, dtype=complex), u_all_left)
    nambu_basis = neutral.block_diagonal(u_spin, u_spin.conj())
    covariance_errors: list[dict[str, float]] = []
    for q_value, theta in ((0.73, 1.17), (3.19, 2.27), (7.31, 0.91)):
        original = neutral.nambu_parts(
            q_value, theta, configuration, parent
        )
        transformed_parts = neutral.nambu_parts(
            q_value, theta, transformed_configuration, parent
        )
        covariance_errors.append(
            {
                "q": q_value,
                "theta": theta,
                "A_reduced": relative_error(
                    transformed_parts["A_reduced"],
                    nambu_basis.T @ original["A_reduced"] @ nambu_basis,
                ),
                "A_chart_free": relative_error(
                    transformed_parts["A_chart_free"],
                    nambu_basis.T @ original["A_chart_free"] @ nambu_basis,
                ),
            }
        )

    # The code must depend on the invariant q=pL, not on the synthetic L=1.
    length_rescaling_errors: dict[str, float] = {}
    reference_points = (
        (0.03, 0.4),
        (0.73, 1.17),
        (2.3, 2.7),
        (7.31, math.pi),
    )
    for scale in (0.17, 3.7, 19.0):
        scaled_card = copy.deepcopy(card)
        scaled_card["geometry"]["long_length"] *= scale
        scaled_card["geometry"]["short_length"] *= scale
        scaled_configuration = neutral.load_configuration(scaled_card, parent)
        errors = []
        for q_value, theta in reference_points:
            errors.append(
                abs(
                    neutral.direct_log_ratio(
                        q_value, theta, configuration, parent
                    )
                    - neutral.direct_log_ratio(
                        q_value, theta, scaled_configuration, parent
                    )
                )
            )
        length_rescaling_errors[str(scale)] = max(errors)

    off_grid_zero = root_by_reduced_pfaffian(
        neutral, parent, configuration
    )
    algebra_pass = bool(
        max(real_map_errors.values()) <= 1.0e-13
        and real_map_exact_error <= 1.0e-15
        and max(ledger_errors.values()) <= 1.0e-13
        and max(cap_congruence_errors) <= 1.0e-12
        and max(pfaffian_reference_errors) <= 1.0e-12
        and max(pfaffian_congruence_errors) <= 1.0e-11
        and max(
            max(entry["A_reduced"], entry["A_chart_free"])
            for entry in covariance_errors
        )
        <= 1.0e-12
        and max(length_rescaling_errors.values()) <= 1.0e-10
    )
    zero_confirmed = bool(
        off_grid_zero["real_pfaffian_sign_change"]
        and off_grid_zero["inside_registered_compact_domain"]
        and off_grid_zero["D_chart_nonsingular"]
        and off_grid_zero["reduced"]["relative_margin"] < 1.0e-12
    )

    payload = {
        "result": (
            "REGISTERED-GRID-PASS-REPRODUCED / OFF-GRID-CONTOUR-ZERO-FOUND"
        ),
        "frozen_hashes": hashes,
        "post_first_run_reporting_correction": {
            "first_run_engine_sha256": FIRST_RUN_ENGINE_HASH,
            "audited_engine_sha256": hashes["engine"],
            "change": (
                "Pfaffian-square relative-error denominator changed from "
                "max(abs(det),1) to max(abs(det),tiny)"
            ),
            "card_protocol_threshold_or_operator_changed": False,
        },
        "registered_run": {
            "return_code": registered_run.returncode,
            "result": registered_payload["result"],
            "registered_minimum_margin": registered_payload[
                "compact_domain_diagnostic"
            ]["minimum_relative_singular_margin"],
            "registered_minimum_point": registered_payload[
                "compact_domain_diagnostic"
            ]["minimum_point"],
            "pfaffian_square_relative_error": registered_payload[
                "pfaffian_nambu_algebra"
            ]["pfaffian_square_relative_error"],
            "pass_reproduced": registered_pass_reproduced,
        },
        "independent_algebra": {
            "pass": algebra_pass,
            "real_map_reported_errors": real_map_errors,
            "real_map_exact_error": real_map_exact_error,
            "all_left_ledger_errors": ledger_errors,
            "maximum_chart_free_congruence_error": max(
                cap_congruence_errors
            ),
            "maximum_pfaffian_reference_error": max(
                pfaffian_reference_errors
            ),
            "maximum_pfaffian_congruence_error": max(
                pfaffian_congruence_errors
            ),
            "family_covariance_matrix_errors": covariance_errors,
            "length_rescaling_log_ratio_errors": length_rescaling_errors,
        },
        "adversarial_domain_check": {
            **off_grid_zero,
            "zero_confirmed": zero_confirmed,
            "registered_T10_is_interval_proof": False,
            "full_T7_domain_stability_pass": False,
        },
        "scope": {
            "frozen_files_modified": False,
            "neutral_magnitude_algebra_invalidated": False,
            "coarse_grid_clearance_invalidated": True,
            "eta_phase_evaluated": False,
            "Gate_761_reentry_licensed": False,
        },
    }
    print(json.dumps(payload, indent=2, sort_keys=True, allow_nan=False))
    if not registered_pass_reproduced or not algebra_pass or not zero_confirmed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
