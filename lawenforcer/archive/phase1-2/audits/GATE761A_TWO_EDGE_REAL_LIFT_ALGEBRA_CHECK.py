#!/usr/bin/env python3
"""Exact finite-matrix checks for the noncanonical two-edge Real-lift audit.

No Card coefficient is selected or changed.  The script checks only discrete
spin/component conventions, quotient-kernel phases and Nambu congruences.
"""

from __future__ import annotations

import json
import math

import numpy as np


TOL = 1.0e-12


def block2(a: np.ndarray, b: np.ndarray, c: np.ndarray, d: np.ndarray) -> np.ndarray:
    return np.block([[a, b], [c, d]])


def maximum_norm(matrices: list[np.ndarray]) -> float:
    return float(max(np.linalg.norm(matrix, ord=2) for matrix in matrices))


def pfaffian4(matrix: np.ndarray) -> complex:
    return (
        matrix[0, 1] * matrix[2, 3]
        - matrix[0, 2] * matrix[1, 3]
        + matrix[0, 3] * matrix[1, 2]
    )


def main() -> None:
    i2 = np.eye(2, dtype=complex)
    z2 = np.zeros((2, 2), dtype=complex)
    s1 = np.array([[0, 1], [1, 0]], dtype=complex)
    s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
    s3 = np.array([[1, 0], [0, -1]], dtype=complex)
    epsilon = 1j * s2

    # Internal Spin(5) spinor basis.  Gamma_5 separates (2,1) and (1,2).
    gamma_internal = [
        np.kron(s1, s2),
        np.kron(s2, s2),
        np.kron(s3, s2),
        np.kron(i2, s1),
        np.kron(i2, s3),
    ]
    i4 = np.eye(4, dtype=complex)
    clifford_errors = []
    for a, gamma_a in enumerate(gamma_internal):
        for b, gamma_b in enumerate(gamma_internal):
            target = 2.0 * i4 if a == b else np.zeros_like(i4)
            clifford_errors.append(gamma_a @ gamma_b + gamma_b @ gamma_a - target)

    omega5 = np.kron(epsilon, i2)
    omega5_inv = np.linalg.inv(omega5)
    spin5_real_errors = [
        omega5 @ gamma.conj() @ omega5_inv - gamma
        for gamma in gamma_internal
    ]
    spin5_square_error = np.linalg.norm(
        omega5 @ omega5.conj() + i4, ord=2
    )

    theta = 0.731
    generator45 = gamma_internal[3] @ gamma_internal[4]
    wilson = (
        math.cos(theta / 2.0) * i4
        - math.sin(theta / 2.0) * generator45
    )
    rotation2 = np.array(
        [
            [math.cos(theta / 2.0), math.sin(theta / 2.0)],
            [-math.sin(theta / 2.0), math.cos(theta / 2.0)],
        ],
        dtype=complex,
    )
    expected_wilson = np.kron(i2, rotation2)
    wilson_component_error = np.linalg.norm(wilson - expected_wilson, ord=2)
    wilson_real_error = np.linalg.norm(
        omega5 @ wilson.conj() @ omega5_inv - wilson, ord=2
    )
    projectors = [
        0.5 * (i4 + gamma_internal[4]),
        0.5 * (i4 - gamma_internal[4]),
    ]
    projector_real_error = maximum_norm(
        [omega5 @ projector.conj() @ omega5_inv - projector for projector in projectors]
    )

    # Five-dimensional Euclidean spacetime-spin Real seed in the charged basis.
    spacetime_gamma = [
        block2(z2, s1, s1, z2),
        block2(z2, s2, s2, z2),
        block2(z2, s3, s3, z2),
        block2(z2, 1j * i2, -1j * i2, z2),
        block2(-i2, z2, z2, i2),
    ]
    u5_card = block2(-epsilon, z2, z2, epsilon)
    u5_inv = np.linalg.inv(u5_card)
    spacetime_real_error = maximum_norm(
        [u5_card @ gamma.conj() @ u5_inv - gamma for gamma in spacetime_gamma]
    )
    spacetime_square_error = np.linalg.norm(
        u5_card @ u5_card.conj() + i4, ord=2
    )

    # Quaternionic spacetime x quaternionic gauge spin is an honest Real lift.
    c_long = np.kron(u5_card, omega5)
    c_high = np.kron(u5_card, epsilon)
    total_long_square_error = np.linalg.norm(
        c_long @ c_long.conj() - np.eye(16), ord=2
    )
    total_high_square_error = np.linalg.norm(
        c_high @ c_high.conj() - np.eye(8), ord=2
    )
    total_long_wilson_error = np.linalg.norm(
        c_long
        @ np.kron(i4, wilson).conj()
        @ np.linalg.inv(c_long)
        - np.kron(i4, wilson),
        ord=2,
    )

    # Exact partial particle-hole map used by the version-2 protocol.
    p_right = np.diag([0.0] * 3 + [1.0] * 6 + [0.0] * 3).astype(complex)
    p_left = np.eye(12, dtype=complex) - p_right
    q = np.kron(i2, p_left)
    e = np.kron(epsilon, p_right)
    s_partial = block2(q, e, -e, q)
    i48 = np.eye(48, dtype=complex)
    partial_errors = {
        "symmetry": float(np.linalg.norm(s_partial - s_partial.T, ord=2)),
        "involution": float(np.linalg.norm(s_partial @ s_partial - i48, ord=2)),
        "unitarity": float(
            np.linalg.norm(s_partial.conj().T @ s_partial - i48, ord=2)
        ),
        "determinant_plus_one": float(abs(np.linalg.det(s_partial) - 1.0)),
    }

    x_exchange = block2(
        np.zeros((24, 24), dtype=complex),
        np.eye(24, dtype=complex),
        np.eye(24, dtype=complex),
        np.zeros((24, 24), dtype=complex),
    )
    grading = np.kron(i2, p_left - p_right)
    expected_exchange_left = block2(
        np.zeros((24, 24), dtype=complex),
        grading,
        grading,
        np.zeros((24, 24), dtype=complex),
    )
    exchange_left = s_partial @ x_exchange @ s_partial
    exchange_transport_error = np.linalg.norm(
        exchange_left - expected_exchange_left, ord=2
    )
    exchange_square_error = np.linalg.norm(
        exchange_left @ exchange_left.conj() - i48, ord=2
    )

    # Free native Majorana anchor and its Real skew relation.
    momentum = 0.83
    mass = 0.71 + 0.29j
    kinetic = momentum * i2
    action = block2(
        mass * epsilon,
        -kinetic.T,
        kinetic,
        -mass.conjugate() * epsilon.conj(),
    )
    free_real_error = np.linalg.norm(
        action + block2(z2, i2, i2, z2) @ action.conj() @ block2(z2, i2, i2, z2),
        ord=2,
    )
    pfaffian = pfaffian4(action)
    expected_pfaffian = -(momentum**2 + abs(mass) ** 2)
    free_anchor_error = float(abs(pfaffian - expected_pfaffian))
    determinant_error = float(abs(np.linalg.det(action) - pfaffian**2))

    # Faithful quotient central kernels on the admitted representations.
    omega3 = np.exp(2j * math.pi / 3.0)
    alpha = math.pi / 3.0
    h_phases = {
        "Q": omega3 * (-1.0) * np.exp(1j * alpha),
        "u_c": omega3.conjugate() * np.exp(-4j * alpha),
        "d_c": omega3.conjugate() * np.exp(2j * alpha),
        "L": (-1.0) * np.exp(-3j * alpha),
        "e_c": np.exp(6j * alpha),
        "N_c": 1.0 + 0.0j,
    }
    long_phases = {
        "Q_long": omega3 * (-1.0) * np.exp(1j * alpha),
        "L_long": (-1.0) * np.exp(-3j * alpha),
    }
    high_phases = {
        "Psi_L": (-1.0) * (-1.0),
        "Psi_R": (-1.0) * (-1.0),
    }
    quotient_kernel_error = float(
        max(
            abs(value - 1.0)
            for value in [*h_phases.values(), *long_phases.values(), *high_phases.values()]
        )
    )

    checks = {
        "spin5_clifford": maximum_norm(clifford_errors) < TOL,
        "spin5_pseudoreal": maximum_norm(spin5_real_errors) < TOL
        and spin5_square_error < TOL,
        "neutral_wilson_component_is_charged_rotation": wilson_component_error < TOL,
        "spin5_real_preserves_wilson_and_projectors": max(
            wilson_real_error, projector_real_error
        )
        < TOL,
        "spacetime_real_seed": max(
            spacetime_real_error, spacetime_square_error
        )
        < TOL,
        "high_and_long_total_real_square_plus_one": max(
            total_long_square_error, total_high_square_error
        )
        < TOL,
        "total_long_real_preserves_wilson": total_long_wilson_error < TOL,
        "partial_particle_hole_map": max(partial_errors.values()) < TOL,
        "partial_map_transports_nambu_exchange": max(
            exchange_transport_error, exchange_square_error
        )
        < TOL,
        "native_free_majorana_anchor": max(
            free_real_error, free_anchor_error, determinant_error
        )
        < TOL,
        "faithful_quotient_kernels_act_trivially": quotient_kernel_error < TOL,
    }
    checks = {key: bool(value) for key, value in checks.items()}

    result = {
        "status": "PASS" if all(checks.values()) else "FAIL",
        "checks": checks,
        "errors": {
            "spin5_clifford": maximum_norm(clifford_errors),
            "spin5_real_intertwining": maximum_norm(spin5_real_errors),
            "spin5_real_square": float(spin5_square_error),
            "wilson_component": float(wilson_component_error),
            "wilson_real": float(wilson_real_error),
            "projector_real": float(projector_real_error),
            "spacetime_real_intertwining": float(spacetime_real_error),
            "spacetime_real_square": float(spacetime_square_error),
            "total_long_real_square": float(total_long_square_error),
            "total_high_real_square": float(total_high_square_error),
            "total_long_wilson": float(total_long_wilson_error),
            "partial_map": partial_errors,
            "exchange_transport": float(exchange_transport_error),
            "exchange_square": float(exchange_square_error),
            "free_real": float(free_real_error),
            "free_anchor": free_anchor_error,
            "free_determinant": determinant_error,
            "quotient_kernel": quotient_kernel_error,
        },
        "discrete_conventions": {
            "spin5_gamma": [
                "s1 tensor t2",
                "s2 tensor t2",
                "s3 tensor t2",
                "I tensor t1",
                "I tensor t3",
            ],
            "spin5_symplectic": "epsilon_s tensor I_t",
            "wilson": "exp[-theta Gamma4 Gamma5/2]",
            "converted_species": ["N_hR", "L_lR"],
            "majorana_lower_pairing_sign": -1,
        },
        "scope": (
            "covering/faithful-representation and finite Nambu algebra only; "
            "does not compute the non-liftable quotient eta invariant, "
            "strong ellipticity, global Pfaffian-line holonomy or a regulator"
        ),
    }
    print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))
    if result["status"] != "PASS":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
