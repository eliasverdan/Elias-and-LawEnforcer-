#!/usr/bin/env python3
"""One-channel Euclidean Majorana anchor for the Gate-761A neutral engine.

This probe is deliberately independent of the Card-A implementation.  It tests
the smallest Nambu/Pfaffian block in which a Euclidean Weyl kinetic symbol and
a Majorana mass coexist.  The test detects a phase/sign that a singular-value
replacement K -> |K| cannot retain.
"""

from __future__ import annotations

import json

import numpy as np


EPSILON = np.array([[0.0, 1.0], [-1.0, 0.0]], dtype=complex)
IDENTITY_2 = np.eye(2, dtype=complex)


def nambu_matrix(
    kinetic: np.ndarray,
    mass: complex,
    conjugate_pairing_sign: float = 1.0,
) -> np.ndarray:
    pairing = mass * EPSILON
    pairing_conjugate = (
        conjugate_pairing_sign * mass.conjugate() * EPSILON.conjugate()
    )
    return np.block(
        [[pairing, -kinetic.T], [kinetic, pairing_conjugate]]
    )


def pfaffian_4(matrix: np.ndarray) -> complex:
    """Pfaffian in the fixed ordering (p1,p2,h1,h2)."""

    return (
        matrix[0, 1] * matrix[2, 3]
        - matrix[0, 2] * matrix[1, 3]
        + matrix[0, 3] * matrix[1, 2]
    )


def evaluate(
    label: str,
    kinetic_builder,
    mass: complex,
    momenta: list[float],
    conjugate_pairing_sign: float = 1.0,
) -> dict:
    rows = []
    maximum_pfaffian_identity_error = 0.0
    maximum_determinant_identity_error = 0.0
    maximum_reflection_error = 0.0

    for momentum in momenta:
        kinetic = kinetic_builder(momentum)
        kinetic_reflected = kinetic_builder(-momentum)
        matrix = nambu_matrix(kinetic, mass, conjugate_pairing_sign)
        pfaffian = pfaffian_4(matrix)
        expected = (
            conjugate_pairing_sign * abs(mass) ** 2
            - np.linalg.det(kinetic)
        )
        determinant = np.linalg.det(matrix)

        maximum_pfaffian_identity_error = max(
            maximum_pfaffian_identity_error, abs(pfaffian - expected)
        )
        maximum_determinant_identity_error = max(
            maximum_determinant_identity_error,
            abs(determinant - pfaffian**2),
        )
        maximum_reflection_error = max(
            maximum_reflection_error,
            np.linalg.norm(kinetic.conj().T - kinetic_reflected, ord=2),
        )
        rows.append(
            {
                "p": momentum,
                "det_K": [float(np.linalg.det(kinetic).real), float(np.linalg.det(kinetic).imag)],
                "pfaffian": [float(pfaffian.real), float(pfaffian.imag)],
                "abs_pfaffian": float(abs(pfaffian)),
            }
        )

    return {
        "label": label,
        "conjugate_pairing_sign": conjugate_pairing_sign,
        "rows": rows,
        "maximum_pfaffian_identity_error": float(maximum_pfaffian_identity_error),
        "maximum_determinant_equals_pfaffian_squared_error": float(
            maximum_determinant_identity_error
        ),
        "maximum_K_dagger_p_equals_K_minus_p_error": float(maximum_reflection_error),
    }


def main() -> None:
    mass = 1.0 + 0.0j
    momenta = [0.0, 0.5, 1.0, 2.0]

    scalarized = evaluate(
        "frozen combination: K=p I2 and lower pairing +m* epsilon*",
        lambda momentum: momentum * IDENTITY_2,
        mass,
        momenta,
    )
    native_weyl = evaluate(
        "native p4 Weyl frame: K=p I2 and lower pairing -m* epsilon*",
        lambda momentum: momentum * IDENTITY_2,
        mass,
        momenta,
        conjugate_pairing_sign=-1.0,
    )
    congruent_canonical = evaluate(
        "congruent canonical frame: K=i p I2 and lower pairing +m* epsilon*",
        lambda momentum: 1.0j * momentum * IDENTITY_2,
        mass,
        momenta,
    )

    sample_momentum = 0.73
    nambu_native = nambu_matrix(
        sample_momentum * IDENTITY_2,
        mass,
        conjugate_pairing_sign=-1.0,
    )
    nambu_congruent = nambu_matrix(
        1.0j * sample_momentum * IDENTITY_2,
        mass,
        conjugate_pairing_sign=1.0,
    )
    congruence = np.block(
        [
            [IDENTITY_2, np.zeros_like(IDENTITY_2)],
            [np.zeros_like(IDENTITY_2), 1.0j * IDENTITY_2],
        ]
    )
    congruence_error = np.linalg.norm(
        congruence.T @ nambu_native @ congruence - nambu_congruent,
        ord=2,
    )

    result = {
        "status": "PASS / FROZEN-RELATIVE-SPIN-REAL-PHASE-FAILS-FREE-MASSIVE-ANCHOR",
        "fixed_order": ["particle_spin_1", "particle_spin_2", "hole_spin_1", "hole_spin_2"],
        "analytic_identity": "Pf([[m epsilon,-K^T],[K,s m* epsilon*]])=s|m|^2-det(K)",
        "physical_anchor": "for real Euclidean p, the free massive denominator has no zero and is proportional to p^2+|m|^2",
        "mass": [mass.real, mass.imag],
        "scalarized": scalarized,
        "native_weyl": native_weyl,
        "congruent_canonical": congruent_canonical,
        "native_to_canonical_congruence_error": float(congruence_error),
        "decisive_checks": {
            "scalarized_has_spurious_zero_at_p_equals_abs_m": bool(
                scalarized["rows"][2]["abs_pfaffian"] < 1.0e-12
            ),
            "native_weyl_has_gapped_massive_anchor_at_p_equals_abs_m": bool(abs(
                native_weyl["rows"][2]["pfaffian"][0] + 2.0
            ) < 1.0e-12),
            "congruent_canonical_has_positive_massive_anchor_at_p_equals_abs_m": bool(abs(
                congruent_canonical["rows"][2]["pfaffian"][0] - 2.0
            ) < 1.0e-12),
            "congruent_canonical_satisfies_simple_reflection_identity": bool(congruent_canonical[
                "maximum_K_dagger_p_equals_K_minus_p_error"
            ] < 1.0e-12),
            "native_and_canonical_forms_are_congruent": bool(
                congruence_error < 1.0e-12
            ),
        },
        "scope": "one free massive channel only; this diagnoses the frozen relative spin/Real phase but does not select the full physical Spin/Real convention",
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
