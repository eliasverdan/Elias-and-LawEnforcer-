#!/usr/bin/env python3
"""Exact one-family first-order cap/response anchor for Gate 761A.

This is the bare opposite-projector long-edge block.  It verifies that the
fixed-source cap restores the full shifted-tower determinant at a Weyl-chart
pole.  Boundary kinetics, bridges, flavour and Majorana data are intentionally
absent, so this is an analytic anchor rather than the charged Q=-1 engine.
"""

from __future__ import annotations

import json
import math

import numpy as np


PI = math.pi
TOLERANCE = 2.0e-12


def rotation(angle: float) -> np.ndarray:
    cosine = math.cos(angle)
    sine = math.sin(angle)
    return np.array([[cosine, -sine], [sine, cosine]], dtype=float)


def chiral_transfer(momentum: float, mass: float, length: float = 1.0) -> np.ndarray:
    """Transfer for d/dy psi=[[-M,p],[p,M]] psi."""

    kappa = math.sqrt(momentum * momentum + mass * mass)
    if kappa < 1.0e-14:
        cosine_hyperbolic = 1.0
        sine_over_kappa = length
    else:
        cosine_hyperbolic = math.cosh(length * kappa)
        sine_over_kappa = math.sinh(length * kappa) / kappa
    return np.array(
        [
            [
                cosine_hyperbolic - mass * sine_over_kappa,
                momentum * sine_over_kappa,
            ],
            [
                momentum * sine_over_kappa,
                cosine_hyperbolic + mass * sine_over_kappa,
            ],
        ],
        dtype=float,
    )


def long_nd(
    momentum: float, theta: float, mass: float
) -> tuple[np.ndarray, np.ndarray]:
    """Return the far-relation (N,D) pair in the junction source chart.

    The raw order is (a_L,a_R,b_L,b_R).  At the junction the allowed/source
    half is x=(a_R,b_L) and the conjugate half is y=(a_L,b_R).  The far bare
    projector allows the opposite half.  The Wilson rotation is placed at the
    far endpoint.
    """

    transfer = np.kron(np.eye(2), chiral_transfer(momentum, mass))
    source = np.eye(4)[:, [1, 2]]
    conjugate = np.eye(4)[:, [0, 3]]
    wilson = np.kron(rotation(0.5 * theta), np.eye(2))
    far_forbidden = source.T @ wilson.T
    return far_forbidden @ transfer @ source, far_forbidden @ transfer @ conjugate


def stable_full_determinant(momentum: float, theta: float, mass: float) -> float:
    n_matrix, _ = long_nd(momentum, theta, mass)
    kappa = math.sqrt(momentum * momentum + mass * mass)
    return math.exp(-2.0 * kappa) * float(np.linalg.det(n_matrix))


def analytic_anchor(momentum: float, theta: float, mass: float) -> float:
    kappa = math.sqrt(momentum * momentum + mass * mass)
    if kappa < 1.0e-14:
        h_bar = 1.0
    else:
        h_bar = -math.expm1(-2.0 * kappa) / (2.0 * kappa)
    return (
        momentum * momentum * h_bar * h_bar
        + math.exp(-2.0 * kappa) * math.cos(0.5 * theta) ** 2
    )


def relative_error(left: float, right: float) -> float:
    return abs(left - right) / max(abs(left), abs(right), 1.0e-30)


def main() -> None:
    anchor_errors = []
    cap_errors = []
    response_chart_norms = []
    for momentum in (1.0e-7, 0.03, 0.2, 0.8, 2.5, 7.0):
        for mass in (0.0, 0.4, 1.2):
            for theta in (0.0, 0.4, 1.1, 2.2, PI):
                n_matrix, d_matrix = long_nd(momentum, theta, mass)
                full = float(np.linalg.det(n_matrix))
                response = -np.linalg.solve(d_matrix, n_matrix)
                cap_response = float(np.linalg.det(d_matrix) * np.linalg.det(response))
                cap_errors.append(relative_error(full, cap_response))
                anchor_errors.append(
                    relative_error(
                        stable_full_determinant(momentum, theta, mass),
                        analytic_anchor(momentum, theta, mass),
                    )
                )
                response_chart_norms.append(
                    {
                        "momentum": momentum,
                        "mass": mass,
                        "theta": theta,
                        "response_norm": float(np.linalg.norm(response, ord=2)),
                        "cap_absolute": abs(float(np.linalg.det(d_matrix))),
                    }
                )

    # At p -> 0 and theta=0 the response chart diverges while the cap tends
    # to zero; their product remains the finite full determinant.
    chart_probe = []
    for momentum in (1.0e-2, 1.0e-4, 1.0e-6, 1.0e-8):
        n_matrix, d_matrix = long_nd(momentum, 0.0, 0.6)
        response = -np.linalg.solve(d_matrix, n_matrix)
        chart_probe.append(
            {
                "momentum": momentum,
                "cap_absolute": abs(float(np.linalg.det(d_matrix))),
                "response_norm": float(np.linalg.norm(response, ord=2)),
                "full_determinant": float(np.linalg.det(n_matrix)),
                "cap_times_response": float(
                    np.linalg.det(d_matrix) * np.linalg.det(response)
                ),
            }
        )

    # The exact determinant magnitude has the Wilson symmetries before any
    # integration or fitting.
    symmetry_errors = []
    test_theta = 1.17
    for momentum in (0.03, 0.3, 1.0, 4.0):
        for mass in (0.0, 0.6, 1.5):
            value = stable_full_determinant(momentum, test_theta, mass)
            symmetry_errors.extend(
                [
                    abs(value - stable_full_determinant(momentum, -test_theta, mass)),
                    abs(
                        value
                        - stable_full_determinant(
                            momentum, test_theta + 2.0 * PI, mass
                        )
                    ),
                ]
            )

    maximum_anchor_error = max(anchor_errors)
    maximum_cap_error = max(cap_errors)
    maximum_symmetry_error = max(symmetry_errors)
    if maximum_anchor_error > TOLERANCE:
        raise AssertionError(f"first-order analytic anchor failed: {maximum_anchor_error}")
    if maximum_cap_error > TOLERANCE:
        raise AssertionError(f"cap x response identity failed: {maximum_cap_error}")
    if maximum_symmetry_error > TOLERANCE:
        raise AssertionError(f"Wilson symmetry failed: {maximum_symmetry_error}")
    if not (
        chart_probe[-1]["cap_absolute"] < chart_probe[0]["cap_absolute"] * 1.0e-10
        and chart_probe[-1]["response_norm"] > chart_probe[0]["response_norm"] * 1.0e5
        and abs(chart_probe[-1]["full_determinant"]) > 0.1
    ):
        raise AssertionError("chart-pole control did not expose cap/response cancellation")

    payload = {
        "scope": {
            "first_order_dirac_transfer": True,
            "one_family_bare_opposite_projectors": True,
            "boundary_kinetics": False,
            "junction_bridges": False,
            "Majorana_Nambu": False,
            "observed_data_used": False,
            "Gate_761_reentry_licensed": False,
        },
        "checks": {
            "maximum_analytic_anchor_relative_error": maximum_anchor_error,
            "maximum_cap_times_response_relative_error": maximum_cap_error,
            "maximum_even_periodic_absolute_error": maximum_symmetry_error,
            "anchor_evaluations": len(anchor_errors),
        },
        "chart_pole_probe": chart_probe,
        "interpretation": (
            "the Weyl response alone diverges at the p=0 source-chart pole; "
            "the derived fixed-source cap cancels it and reproduces the exact "
            "Gate-761 shifted-tower determinant"
        ),
        "result": "PASS / FIRST-ORDER-CAP-ANCHOR-ONLY",
    }
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
