#!/usr/bin/env python3
"""Neutral infrared nullity and vanishing-order audit for Gate 761B.

This noncanonical no-fit audit works with the corrected exact 24 by 24
bipartite block.  It treats the removable ``sinh(kappa L)/kappa`` limit at
q=0 explicitly, proves the complementary 18 by 18 heavy block invertible by
outward interval arithmetic, and records the light Schur-complement orders.

The order calculation is a convergent native-matrix diagnostic, not yet an
interval Taylor theorem on a two-dimensional neighbourhood.  The JSON scope
keeps that distinction explicit.
"""

from __future__ import annotations

import hashlib
import heapq
import importlib.util
import json
import math
from pathlib import Path
import sys
from typing import Any

import numpy as np


AUDIT_DIR = Path(__file__).resolve().parent
REPO_ROOT = AUDIT_DIR.parent
LOCAL_DEPS = REPO_ROOT / "tmp" / "gate761a_interval_deps"
if LOCAL_DEPS.exists():
    sys.path.insert(0, str(LOCAL_DEPS))


def load_module(name: str, path: Path) -> Any:
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


interval = load_module(
    "gate761b_neutral_ir_interval",
    AUDIT_DIR / "GATE761A_NEUTRAL_24X24_INTERVAL_CERTIFICATE.py",
)
Ball = interval.Ball
Box = interval.Box
iv = interval.iv


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def origin_transfer_ball(
    q0: float,
    q1: float,
    masses: np.ndarray,
    length: float,
) -> Ball:
    """Exact q=0 transfer enclosure with the removable zero-mass limit.

    This routine is deliberately restricted to the origin.  For m=0,
    cosh(kappa L)=1, m*sinh(kappa L)/kappa=0, and
    q*sinh(kappa L)/kappa=0 exactly.  Nonzero masses use outward mpmath.iv
    transcendental enclosures.
    """

    if q0 != 0.0 or q1 != 0.0:
        raise ValueError("origin_transfer_ball is only valid at q=0")
    length_iv = interval.interval_constant(float(length))
    two = interval.interval_constant(2.0)
    c_values: list[Ball] = []
    ms_values: list[Ball] = []
    ps_values: list[Ball] = []
    for raw_mass in np.diag(masses).real:
        if float(raw_mass) == 0.0:
            c_values.append(interval.point(np.array([[1.0]], dtype=complex)))
            ms_values.append(interval.point(np.array([[0.0]], dtype=complex)))
            ps_values.append(interval.point(np.array([[0.0]], dtype=complex)))
            continue
        mass = interval.interval_constant(float(raw_mass))
        kappa = interval.interval_constant(abs(float(raw_mass)))
        argument = length_iv * kappa
        exponential = iv.exp(argument)
        inverse_exponential = iv.exp(-argument)
        hyperbolic_sine = (exponential - inverse_exponential) / two
        hyperbolic_cosine = (exponential + inverse_exponential) / two
        sine_over_kappa = hyperbolic_sine / kappa
        c_values.append(interval.real_interval_ball(hyperbolic_cosine))
        ms_values.append(interval.real_interval_ball(mass * sine_over_kappa))
        ps_values.append(interval.point(np.array([[0.0]], dtype=complex)))
    c_matrix = interval.diagonal_from_scalars(c_values)
    ms_matrix = interval.diagonal_from_scalars(ms_values)
    ps_matrix = interval.diagonal_from_scalars(ps_values)
    return interval.block(
        [
            [interval.add(c_matrix, ms_matrix), ps_matrix],
            [ps_matrix, interval.subtract(c_matrix, ms_matrix)],
        ]
    )


def point_x24(
    q_value: float,
    theta: float,
    configuration: dict[str, Any],
    neutral: Any,
    parent: Any,
) -> np.ndarray:
    """Native point form of the corrected chart-free bipartite block."""

    n_matrix, d_matrix = neutral.edge_nd(q_value, theta, configuration, parent)
    p = np.zeros((12, 12), dtype=complex)
    p[3:9, 3:9] = np.eye(6, dtype=complex)
    q_projector = np.eye(12, dtype=complex) - p
    d_transpose = d_matrix.T
    r11 = q_projector + p @ d_transpose @ p
    r12 = p @ d_transpose @ q_projector
    r21 = q_projector @ d_transpose @ p
    r22 = p + q_projector @ d_transpose @ q_projector
    r_first = np.block([[r11, r12], [r21, r22]])
    r_second = np.block([[r11, -r12], [-r21, r22]])
    s_first = np.block([[q_projector, p], [p, q_projector]])
    s_second = np.block([[q_projector, -p], [-p, q_projector]])

    kinetic = q_value * interval.local_kinetic_base(configuration)
    mass = interval.local_mass(configuration)
    junction = np.block(
        [[mass, -kinetic.T], [kinetic, mass.conj()]]
    )
    zero = np.zeros((12, 12), dtype=complex)
    bulk = np.block([[zero, n_matrix.T], [-n_matrix, zero]])
    return s_first.T @ bulk @ s_second + r_first.T @ junction @ r_second


HEAVY = list(range(3, 12)) + list(range(15, 24))
LIGHT = [0, 1, 2, 12, 13, 14]


def schur_light(matrix: np.ndarray) -> np.ndarray:
    hh = matrix[np.ix_(HEAVY, HEAVY)]
    hl = matrix[np.ix_(HEAVY, LIGHT)]
    lh = matrix[np.ix_(LIGHT, HEAVY)]
    ll = matrix[np.ix_(LIGHT, LIGHT)]
    return ll - lh @ np.linalg.solve(hh, hl)


def coefficient_record(matrix: np.ndarray) -> dict[str, Any]:
    singular = np.linalg.svd(matrix, compute_uv=False)
    sign, logabsdet = np.linalg.slogdet(matrix)
    return {
        "rank_at_tolerance_1e-10": int(np.linalg.matrix_rank(matrix, tol=1.0e-10)),
        "minimum_singular_value": float(singular[-1]),
        "maximum_singular_value": float(singular[0]),
        "condition_2": float(singular[0] / singular[-1]),
        "log_absolute_determinant": float(logabsdet),
        "determinant_phase": [float(complex(sign).real), float(complex(sign).imag)],
    }


def slope(values: list[tuple[float, float]]) -> list[float]:
    return [
        float((right[1] - left[1]) / (math.log(right[0]) - math.log(left[0])))
        for left, right in zip(values[:-1], values[1:])
    ]


def certify_q_zero_theta_line(
    configuration: dict[str, Any],
    *,
    theta_cut: float,
    max_depth: int = 20,
    max_boxes: int = 20000,
) -> dict[str, Any]:
    """Certify the q=0 line away from the factored enhancement at theta=0."""

    theta_max = float(np.nextafter(math.pi, math.inf))
    seeds: list[tuple[float, float, int]] = []
    left = theta_cut
    while left < 1.0:
        right = min(2.0 * left, 1.0)
        seeds.append((left, right, 0))
        left = right
    for index in range(64):
        t0 = 1.0 + (theta_max - 1.0) * index / 64.0
        t1 = 1.0 + (theta_max - 1.0) * (index + 1) / 64.0
        seeds.append((t0, t1, 0))

    queue: list[tuple[float, int, float, float, int]] = []
    serial = 0
    total_length = theta_max - theta_cut
    for t0, t1, depth in seeds:
        heapq.heappush(queue, (-(t1 - t0), serial, t0, t1, depth))
        serial += 1
    certified_length = 0.0
    certified_leaves = 0
    evaluated = 0
    maximum_rho = 0.0
    minimum_margin = math.inf
    unresolved: list[dict[str, Any]] = []
    while queue and evaluated < max_boxes:
        _, _, t0, t1, depth = heapq.heappop(queue)
        enclosure = interval.chart_free_x_ball(
            Box(0.0, 0.0, t0, t1, depth), configuration
        )
        rho, condition, margin = interval.rump_bound(enclosure)
        evaluated += 1
        if rho < interval.RUMP_CEILING:
            certified_length += t1 - t0
            certified_leaves += 1
            maximum_rho = max(maximum_rho, rho)
            minimum_margin = min(minimum_margin, margin)
        elif depth >= max_depth:
            unresolved.append(
                {
                    "theta0": t0,
                    "theta1": t1,
                    "depth": depth,
                    "rump_rho": rho,
                    "condition_infinity": condition,
                    "relative_margin": margin,
                    "stop_reason": "max_depth",
                }
            )
        else:
            midpoint = 0.5 * t0 + 0.5 * t1
            heapq.heappush(
                queue, (-(midpoint - t0), serial, t0, midpoint, depth + 1)
            )
            serial += 1
            heapq.heappush(
                queue, (-(t1 - midpoint), serial, midpoint, t1, depth + 1)
            )
            serial += 1
    while queue:
        _, _, t0, t1, depth = heapq.heappop(queue)
        unresolved.append(
            {
                "theta0": t0,
                "theta1": t1,
                "depth": depth,
                "rump_rho": None,
                "condition_infinity": None,
                "relative_margin": None,
                "stop_reason": "evaluation_budget",
            }
        )
    unresolved_length = sum(
        float(entry["theta1"] - entry["theta0"]) for entry in unresolved
    )
    return {
        "domain": {"q": 0.0, "theta": [theta_cut, math.pi]},
        "complete": not unresolved,
        "evaluated_boxes": evaluated,
        "certified_leaves": certified_leaves,
        "certified_length_fraction": certified_length / total_length,
        "unresolved_length_fraction": unresolved_length / total_length,
        "maximum_certified_rump_rho": maximum_rho,
        "minimum_certified_midpoint_relative_margin": (
            minimum_margin if certified_leaves else None
        ),
        "max_depth": max_depth,
        "max_boxes": max_boxes,
        "unresolved_boxes": unresolved,
    }


def main() -> None:
    iv.dps = 50
    neutral_path = AUDIT_DIR / "GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py"
    parent_path = AUDIT_DIR / "GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py"
    card_path = AUDIT_DIR / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
    neutral = load_module("gate761b_neutral_ir", neutral_path)
    parent = load_module("gate761b_neutral_ir_parent", parent_path)
    with card_path.open("r", encoding="utf-8") as handle:
        card = json.load(handle)
    configuration = neutral.load_configuration(card, parent)

    x0 = point_x24(0.0, 0.0, configuration, neutral, parent)
    heavy = x0[np.ix_(HEAVY, HEAVY)]
    light_schur = schur_light(x0)

    # Outward origin enclosure, using the removable zero-mass transfer limit.
    original_transfer = interval.transfer_ball
    interval.transfer_ball = origin_transfer_ball
    try:
        x0_ball = interval.chart_free_x_ball(
            Box(0.0, 0.0, 0.0, 0.0, 0), configuration
        )
        theta_pi_upper = float(np.nextafter(math.pi, math.inf))
        x_pi_ball = interval.chart_free_x_ball(
            Box(0.0, 0.0, math.pi, theta_pi_upper, 0), configuration
        )
        q_zero_theta_certificate = certify_q_zero_theta_line(
            configuration, theta_cut=2.0 ** -10
        )
    finally:
        interval.transfer_ball = original_transfer
    heavy_ball = Ball(
        x0_ball.c[np.ix_(HEAVY, HEAVY)],
        x0_ball.r[np.ix_(HEAVY, HEAVY)],
    )
    heavy_rho, heavy_condition_iv, heavy_margin_iv = interval.rump_bound(heavy_ball)
    origin_containment_slack = x0_ball.r - np.abs(x0 - x0_ball.c)
    x_pi_rho, x_pi_condition, x_pi_margin = interval.rump_bound(x_pi_ball)
    x_pi_point = point_x24(0.0, math.pi, configuration, neutral, parent)
    x_pi_slack = x_pi_ball.r - np.abs(x_pi_point - x_pi_ball.c)

    q_steps = [1.0e-3, 1.0e-4, 1.0e-5, 1.0e-6]
    theta_steps = [1.0e-2, 1.0e-3, 1.0e-4, 1.0e-5]
    coefficient_convergence: list[dict[str, Any]] = []
    for h in (1.0e-3, 1.0e-4, 1.0e-5, 1.0e-6):
        sq_plus = schur_light(point_x24(h, 0.0, configuration, neutral, parent))
        sq_minus = schur_light(point_x24(-h, 0.0, configuration, neutral, parent))
        st_plus = schur_light(point_x24(0.0, h, configuration, neutral, parent))
        st_minus = schur_light(point_x24(0.0, -h, configuration, neutral, parent))
        q_coefficient = (sq_plus - sq_minus) / (2.0 * h)
        theta_first = (st_plus - st_minus) / (2.0 * h)
        theta_second_coefficient = (
            st_plus - 2.0 * light_schur + st_minus
        ) / (2.0 * h * h)
        coefficient_convergence.append(
            {
                "h": h,
                "q_first_coefficient": coefficient_record(q_coefficient),
                "theta_first_coefficient_infinity_norm": float(
                    np.linalg.norm(theta_first, ord=np.inf)
                ),
                "theta_second_taylor_coefficient": coefficient_record(
                    theta_second_coefficient
                ),
            }
        )

    q_logdet: list[tuple[float, float]] = []
    theta_logdet: list[tuple[float, float]] = []
    for q_value in q_steps:
        _, logdet = np.linalg.slogdet(
            point_x24(q_value, 0.0, configuration, neutral, parent)
        )
        q_logdet.append((q_value, float(logdet)))
    for theta in theta_steps:
        _, logdet = np.linalg.slogdet(
            point_x24(0.0, theta, configuration, neutral, parent)
        )
        theta_logdet.append((theta, float(logdet)))

    components = [
        {"indices": [0], "rank": 0},
        {"indices": [1], "rank": 0},
        {"indices": [2], "rank": 0},
        {"indices": [3, 9, 21], "rank": 3},
        {"indices": [4], "rank": 1},
        {"indices": [5], "rank": 1},
        {
            "indices": [6, 7, 8, 12, 13, 14, 18, 19, 20],
            "rank": 6,
        },
        {"indices": [10, 22], "rank": 2},
        {"indices": [11, 23], "rank": 2},
        {"indices": [15], "rank": 1},
        {"indices": [16], "rank": 1},
        {"indices": [17], "rank": 1},
    ]

    q_latest = coefficient_convergence[-1]["q_first_coefficient"]
    theta_latest = coefficient_convergence[-1]["theta_second_taylor_coefficient"]
    heavy_interval_certified = bool(heavy_rho < 1.0)
    structural_zero = bool(
        np.all(x0[0:3, :] == 0.0)
        and np.all(x0[:, 0:3] == 0.0)
        and np.all(light_schur == 0.0)
    )
    q_order_diagnostic = bool(q_latest["rank_at_tolerance_1e-10"] == 6)
    theta_order_diagnostic = bool(
        theta_latest["rank_at_tolerance_1e-10"] == 6
        and coefficient_convergence[-1]["theta_first_coefficient_infinity_norm"]
        < 1.0e-8
    )

    payload = {
        "result": (
            "CERTIFIED-ORIGIN-NULLITY__ORDER-DIAGNOSTIC-PASS"
            if heavy_interval_certified and structural_zero
            and q_order_diagnostic and theta_order_diagnostic
            else "IR-CLASSIFICATION-INCOMPLETE"
        ),
        "freeze": {
            "card_changes": 0,
            "threshold_changes": 0,
            "canonical_edits": 0,
        },
        "origin": {
            "q": 0.0,
            "theta": 0.0,
            "bipartite_shape": [24, 24],
            "heavy_indices": HEAVY,
            "light_indices": LIGHT,
            "manifest_exact_zero_rows": [0, 1, 2],
            "manifest_exact_zero_columns": [0, 1, 2],
            "light_schur_exact_zero_in_binary_native_formula": structural_zero,
            "heavy_interval_rump_rho": heavy_rho,
            "heavy_interval_condition_infinity": heavy_condition_iv,
            "heavy_interval_relative_margin": heavy_margin_iv,
            "heavy_interval_certified_invertible": heavy_interval_certified,
            "origin_point_contained_in_interval_enclosure": bool(
                np.all(origin_containment_slack >= 0.0)
            ),
            "minimum_origin_containment_slack": float(
                np.min(origin_containment_slack)
            ),
            "certified_bipartite_rank": 18 if heavy_interval_certified and structural_zero else None,
            "certified_bipartite_nullity": 6 if heavy_interval_certified and structural_zero else None,
            "full_48x48_rank_from_exact_bipartite_doubling": (
                36 if heavy_interval_certified and structural_zero else None
            ),
            "full_48x48_nullity_from_exact_bipartite_doubling": (
                12 if heavy_interval_certified and structural_zero else None
            ),
            "point_singular_values_tail": np.linalg.svd(x0, compute_uv=False)[-8:].tolist(),
            "structural_components": components,
        },
        "q_zero_other_wilson_strata": {
            "theta_pi": {
                "neutral_block_singular": False if x_pi_rho < 1.0 else None,
                "interval_rump_rho": x_pi_rho,
                "condition_infinity": x_pi_condition,
                "midpoint_relative_margin": x_pi_margin,
                "point_contained": bool(np.all(x_pi_slack >= 0.0)),
                "minimum_containment_slack": float(np.min(x_pi_slack)),
            },
            "punctured_q_zero_line_certificate": q_zero_theta_certificate,
            "remaining_unproved_origin_neighbourhood": {
                "q": 0.0,
                "theta": [0.0, 2.0 ** -10],
                "known_singularity": [0.0, 0.0],
                "required_next_step": "interval lower bound on the theta^2-factored 6x6 light Schur block",
            },
        },
        "order_diagnostic": {
            "native_characteristic": "det(X_24), equal in magnitude to the corrected 48x48 Pfaffian",
            "theta_zero_q_order": 6 if q_order_diagnostic else None,
            "q_zero_theta_order": 12 if theta_order_diagnostic else None,
            "interpretation": "six light directions lift linearly in q and quadratically in theta",
            "coefficient_convergence": coefficient_convergence,
            "q_axis_logdet": [
                {"q": q_value, "log_absolute_determinant": value}
                for q_value, value in q_logdet
            ],
            "q_axis_successive_log_slopes": slope(q_logdet),
            "theta_axis_logdet": [
                {"theta": theta, "log_absolute_determinant": value}
                for theta, value in theta_logdet
            ],
            "theta_axis_successive_log_slopes": slope(theta_logdet),
            "interval_taylor_order_theorem_complete": False,
        },
        "scope": {
            "literal_closed_domain_zero_exclusion": False,
            "origin_nullity_certified": heavy_interval_certified and structural_zero,
            "origin_order_derived_by_convergent_native_matrix_diagnostic": (
                q_order_diagnostic and theta_order_diagnostic
            ),
            "theta_pi_neutral_nonsingularity_certified": x_pi_rho < 1.0,
            "q_zero_line_away_from_origin_certificate_complete": (
                q_zero_theta_certificate["complete"]
            ),
            "reduced_factor_interval_lower_bound_near_origin": False,
            "punctured_domain_zero_exclusion_complete": False,
            "eta_or_pfaffian_orientation": False,
            "minkowski_residues": False,
            "gate_761_reentry_licensed": False,
        },
        "hashes": {
            card_path.name: sha256(card_path),
            neutral_path.name: sha256(neutral_path),
            parent_path.name: sha256(parent_path),
            Path(__file__).name: sha256(Path(__file__).resolve()),
        },
    }
    output_path = AUDIT_DIR / "GATE761B_NEUTRAL_IR_NULLITY_AND_ORDER_RESULT.json"
    output_path.write_text(
        json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(payload, indent=2, sort_keys=True, allow_nan=False))
    if payload["result"] != "CERTIFIED-ORIGIN-NULLITY__ORDER-DIAGNOSTIC-PASS":
        raise SystemExit(2)


if __name__ == "__main__":
    main()
