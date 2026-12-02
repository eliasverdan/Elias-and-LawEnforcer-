#!/usr/bin/env python3
"""Machine checks for the Gate-761A charged and neutral Schur algebra.

This script checks only finite-matrix identities used by the exact boundary
response engine.  It does not choose a physical Card-A point, evaluate a
Wilson potential, or license Gate 761 re-entry.
"""

from __future__ import annotations

import json
import math

import numpy as np


SEED = 761_001
TOLERANCE = 2.0e-12


def random_complex(
    rng: np.random.Generator, rows: int, columns: int
) -> np.ndarray:
    return rng.normal(size=(rows, columns)) + 1j * rng.normal(
        size=(rows, columns)
    )


def positive_matrix(
    rng: np.random.Generator, dimension: int, shift: float
) -> np.ndarray:
    raw = random_complex(rng, dimension, dimension)
    return raw.conj().T @ raw + shift * np.eye(dimension)


def antisymmetric_matrix(
    rng: np.random.Generator, dimension: int, shift: float
) -> np.ndarray:
    if dimension % 2:
        raise ValueError("an antisymmetric Pfaffian block must have even size")
    raw = random_complex(rng, dimension, dimension)
    matrix = raw - raw.T
    canonical = np.zeros((dimension, dimension), dtype=complex)
    for index in range(0, dimension, 2):
        canonical[index, index + 1] = shift
        canonical[index + 1, index] = -shift
    return matrix + canonical


def pfaffian(matrix: np.ndarray) -> complex:
    """Recursive Pfaffian for the small validation matrices used here."""

    dimension = matrix.shape[0]
    if matrix.shape != (dimension, dimension) or dimension % 2:
        raise ValueError("Pfaffian requires an even square matrix")
    if dimension == 0:
        return 1.0 + 0.0j
    total = 0.0 + 0.0j
    for column in range(1, dimension):
        keep = [index for index in range(dimension) if index not in (0, column)]
        sign = 1.0 if column % 2 else -1.0
        total += sign * matrix[0, column] * pfaffian(
            matrix[np.ix_(keep, keep)]
        )
    return total


def relative_error(left: complex, right: complex) -> float:
    return float(abs(left - right) / max(abs(left), abs(right), 1.0))


def block_diagonal(first: np.ndarray, second: np.ndarray) -> np.ndarray:
    return np.block(
        [
            [first, np.zeros((first.shape[0], second.shape[1]), dtype=complex)],
            [np.zeros((second.shape[0], first.shape[1]), dtype=complex), second],
        ]
    )


def main() -> None:
    rng = np.random.default_rng(SEED)

    # Ordinary charged-sector Schur identity, with unequal high/long sizes.
    high_dimension = 4
    long_dimension = 6
    high = positive_matrix(rng, high_dimension, 3.0)
    long = positive_matrix(rng, long_dimension, 4.0)
    bridge = 0.15 * random_complex(rng, high_dimension, long_dimension)
    coupled = np.block([[high, bridge], [bridge.conj().T, long]])
    schur = long - bridge.conj().T @ np.linalg.solve(high, bridge)
    charged_direct = np.linalg.det(coupled)
    charged_factorized = np.linalg.det(high) * np.linalg.det(schur)
    charged_error = relative_error(charged_direct, charged_factorized)

    # Chart-free matching determinant, including the two fixed-source caps.
    d_high = random_complex(rng, high_dimension, high_dimension)
    d_high += 3.0 * np.eye(high_dimension)
    d_long = random_complex(rng, long_dimension, long_dimension)
    d_long += 4.0 * np.eye(long_dimension)
    n_high = random_complex(rng, high_dimension, high_dimension)
    n_long = random_complex(rng, long_dimension, long_dimension)
    b_high = positive_matrix(rng, high_dimension, 2.0)
    b_long = positive_matrix(rng, long_dimension, 2.0)
    chart_bridge = 0.1 * random_complex(rng, high_dimension, long_dimension)

    zero_hl = np.zeros((high_dimension, long_dimension), dtype=complex)
    zero_lh = np.zeros((long_dimension, high_dimension), dtype=complex)
    zero_hh = np.zeros((high_dimension, high_dimension), dtype=complex)
    zero_ll = np.zeros((long_dimension, long_dimension), dtype=complex)
    identity_high = np.eye(high_dimension, dtype=complex)
    identity_long = np.eye(long_dimension, dtype=complex)
    matching = np.block(
        [
            [n_high, zero_hl, d_high, zero_hl],
            [zero_lh, n_long, zero_lh, d_long],
            [b_high, chart_bridge, identity_high, zero_hl],
            [chart_bridge.conj().T, b_long, zero_lh, identity_long],
        ]
    )
    omega_high = -np.linalg.solve(d_high, n_high)
    omega_long = -np.linalg.solve(d_long, n_long)
    boundary_kernel = np.block(
        [
            [b_high + omega_high, chart_bridge],
            [chart_bridge.conj().T, b_long + omega_long],
        ]
    )
    chart_free_direct = np.linalg.det(matching)
    chart_free_factorized = (
        np.linalg.det(d_high)
        * np.linalg.det(d_long)
        * np.linalg.det(boundary_kernel)
    )
    chart_free_error_up_to_ordering_sign = min(
        relative_error(chart_free_direct, chart_free_factorized),
        relative_error(chart_free_direct, -chart_free_factorized),
    )
    cap_omission_changes_result = relative_error(
        chart_free_direct, np.linalg.det(boundary_kernel)
    )

    # Pfaffian Schur identity for a genuinely complex neutral block.
    high_nambu_dimension = 6
    long_nambu_dimension = 8
    a_high = antisymmetric_matrix(rng, high_nambu_dimension, 5.0)
    a_long = antisymmetric_matrix(rng, long_nambu_dimension, 6.0)
    b_neutral = 0.12 * random_complex(
        rng, high_nambu_dimension, long_nambu_dimension
    )
    a_coupled = np.block(
        [[a_high, b_neutral], [-b_neutral.T, a_long]]
    )
    a_schur = a_long + b_neutral.T @ np.linalg.solve(a_high, b_neutral)
    pfaffian_direct = pfaffian(a_coupled)
    pfaffian_factorized = pfaffian(a_high) * pfaffian(a_schur)
    pfaffian_error = relative_error(pfaffian_direct, pfaffian_factorized)
    antisymmetry_error = float(
        np.max(np.abs(a_coupled + a_coupled.T))
    )
    schur_antisymmetry_error = float(np.max(np.abs(a_schur + a_schur.T)))

    # A physical-form Nambu kernel is antisymmetric for symmetric Majorana M.
    species = 3
    epsilon = np.array([[0.0, 1.0], [-1.0, 0.0]], dtype=complex)
    mass_raw = random_complex(rng, species, species)
    majorana = 0.5 * (mass_raw + mass_raw.T)
    kinetic = random_complex(rng, 2 * species, 2 * species)
    pairing = np.kron(epsilon, majorana)
    pairing_conjugate = np.kron(epsilon.conj(), majorana.conj())
    physical_nambu = np.block(
        [[pairing, -kinetic.T], [kinetic, pairing_conjugate]]
    )
    physical_nambu_error = float(
        np.max(np.abs(physical_nambu + physical_nambu.T))
    )

    # Determinant ratios are invariant under nonunitary kinetic whitening.
    high_0 = positive_matrix(rng, high_dimension, 3.0)
    long_0 = positive_matrix(rng, long_dimension, 4.0)
    long_1 = long_0 + 0.07 * positive_matrix(rng, long_dimension, 1.0)
    ratio_bridge = 0.08 * random_complex(
        rng, high_dimension, long_dimension
    )
    kernel_0 = np.block(
        [[high_0, ratio_bridge], [ratio_bridge.conj().T, long_0]]
    )
    kernel_1 = np.block(
        [[high_0, ratio_bridge], [ratio_bridge.conj().T, long_1]]
    )
    s_high = random_complex(rng, high_dimension, high_dimension)
    s_high += 2.5 * np.eye(high_dimension)
    s_long = random_complex(rng, long_dimension, long_dimension)
    s_long += 3.0 * np.eye(long_dimension)
    transform = block_diagonal(s_high, s_long)
    transformed_0 = transform.conj().T @ kernel_0 @ transform
    transformed_1 = transform.conj().T @ kernel_1 @ transform
    log_ratio = math.log(abs(np.linalg.det(kernel_1))) - math.log(
        abs(np.linalg.det(kernel_0))
    )
    transformed_log_ratio = math.log(abs(np.linalg.det(transformed_1))) - math.log(
        abs(np.linalg.det(transformed_0))
    )
    whitening_ratio_error = abs(log_ratio - transformed_log_ratio)

    checks = {
        "charged_schur_relative_error": charged_error,
        "chart_free_cap_identity_error_up_to_ordering_sign": (
            chart_free_error_up_to_ordering_sign
        ),
        "pfaffian_schur_relative_error": pfaffian_error,
        "coupled_nambu_antisymmetry_error": antisymmetry_error,
        "schur_nambu_antisymmetry_error": schur_antisymmetry_error,
        "physical_majorana_nambu_antisymmetry_error": physical_nambu_error,
        "nonunitary_whitening_log_ratio_error": whitening_ratio_error,
    }
    maximum_identity_error = max(checks.values())

    if maximum_identity_error > TOLERANCE:
        raise AssertionError(
            f"Gate-761A Schur algebra failed: {maximum_identity_error:.3e}"
        )
    if cap_omission_changes_result < 1.0e-3:
        raise AssertionError("cap-omission control did not distinguish the formulas")

    payload = {
        "scope": {
            "finite_matrix_algebra_only": True,
            "exact_edge_transfer_implemented": False,
            "physical_card_selected": False,
            "observed_data_used": False,
            "Gate_761_reentry_licensed": False,
        },
        "dimensions": {
            "charged_high": high_dimension,
            "charged_long": long_dimension,
            "neutral_high_nambu": high_nambu_dimension,
            "neutral_long_nambu": long_nambu_dimension,
        },
        "checks": checks,
        "maximum_identity_error": maximum_identity_error,
        "cap_control_relative_difference_if_omitted": cap_omission_changes_result,
        "tolerance": TOLERANCE,
        "result": "PASS / SCHUR-AND-PFAFFIAN-ALGEBRA-ONLY",
    }
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
