#!/usr/bin/env python3
"""Bounded projective BFV/Forman pilot for the residual neutral atlas.

This noncanonical no-fit pilot linearizes the corrected native 24 by 24
neutral block before its quadratic local cap is assembled.  It tests two
deterministically selected cells in each connected residual momentum strip:
the cell closest to the prior proof ceiling and the cell with the smallest
native midpoint singular margin.  It is deliberately not a full-atlas run.
"""

from __future__ import annotations

import argparse
import hashlib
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

import mpmath

RESCALED_PATH = AUDIT_DIR / "GATE761A_NEUTRAL_RESCALED_INTERVAL_CONTINUATION.py"
INTERVAL_CORE_PATH = AUDIT_DIR / "GATE761A_NEUTRAL_24X24_INTERVAL_CERTIFICATE.py"
NEUTRAL_PATH = AUDIT_DIR / "GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py"
PARENT_PATH = AUDIT_DIR / "GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py"
CARD_PATH = AUDIT_DIR / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
INPUT_PATH = AUDIT_DIR / "GATE761B_NEUTRAL_NATIVE_THIRD_CHART_RESULT.json"
OUTPUT_PATH = AUDIT_DIR / "GATE761B_NEUTRAL_PROJECTIVE_BFV_FORMAN_PILOT_RESULT.json"


def load_module(name: str, path: Path) -> Any:
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


scaled = load_module("gate761b_projective_scaled", RESCALED_PATH)
core = scaled.interval
Ball = core.Ball
Box = core.Box
Dual = scaled.Dual


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest().upper()


def load_json(path: Path) -> dict[str, Any]:
    with path.open("r", encoding="utf-8") as handle:
        return json.load(handle)


def constant(matrix: np.ndarray) -> Dual:
    return scaled.dual_constant(core.point(matrix))


def edge_hats_dual(
    box_value: Box, configuration: dict[str, Any]
) -> tuple[Dual, Dual, list[tuple[Any, Any]]]:
    pieces = scaled.high_scaled_nd_dual(box_value, configuration)
    pieces.append(scaled.long_scaled_nd_dual(box_value, configuration))
    n_hat = scaled.dual_block_diagonal(*(piece[0] for piece in pieces))
    d_hat = scaled.dual_block_diagonal(*(piece[1] for piece in pieces))
    exponent_data = [item for piece in pieces for item in piece[2]]
    if n_hat.v.c.shape != (12, 12) or len(exponent_data) != 12:
        raise AssertionError("projective edge ledger must have rank twelve")
    return n_hat, d_hat, exponent_data


def inverse_exponent_dual(exponent_data: list[tuple[Any, Any]]) -> Dual:
    values: list[Dual] = []
    for exponent, exponent_q in exponent_data:
        value = core.iv.exp(-exponent)
        values.append(scaled.scalar_dual(value, -exponent_q * value))
    return scaled.dual_diagonal_from_scalars(values)


def projectors() -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    p = np.zeros((12, 12), dtype=complex)
    p[3:9, 3:9] = np.eye(6, dtype=complex)
    q = np.eye(12, dtype=complex) - p
    s_first = np.block([[q, p], [p, q]])
    s_second = np.block([[q, -p], [-p, q]])
    return p, q, s_first, s_second


def projective_forman_48_dual(
    box_value: Box, configuration: dict[str, Any]
) -> Dual:
    """Return the bounded 48 by 48 homogeneous Forman characteristic.

    If ``Jraw=S1 J S2`` and its 12 by 12 blocks are ``Jij``, the unscaled
    characteristic is

      K = [[J11,J12,N^T,0], [J21,J22,0,I],
           [0,-I,D^T,0],    [N,0,0,D]].

    Schur reduction on ``diag(D^T,D)`` gives
    ``det(K)=det(D)^2 det(Y)=det(X)`` without using a response denominator in
    the characteristic itself.  The returned matrix is the exact left/right
    scaling of K by inverse positive transfer gradings.
    """

    n_hat, d_hat, exponent_data = edge_hats_dual(box_value, configuration)
    e_inverse = inverse_exponent_dual(exponent_data)
    zero12 = scaled.dual_constant(core.zeros(12, 12))
    eye12 = scaled.dual_constant(core.identity(12))
    _, _, s_first_np, s_second_np = projectors()
    s_first = constant(s_first_np)
    s_second = constant(s_second_np)

    q_dual = Dual(
        core.real_box_ball(box_value.q0, box_value.q1),
        scaled.scalar_interval(core.interval_constant(1.0)),
        scaled.scalar_interval(core.interval_constant(0.0)),
    )
    kinetic = scaled.dual_scalar_multiply(
        q_dual, constant(core.local_kinetic_base(configuration))
    )
    mass = constant(core.local_mass(configuration))
    junction = scaled.dual_block(
        [
            [mass, scaled.dual_negate(scaled.dual_transpose(kinetic))],
            [kinetic, scaled.dual_conjugate(mass)],
        ]
    )
    junction_raw = scaled.dual_matmul(
        scaled.dual_matmul(s_first, junction), s_second
    )
    j11 = scaled.dual_slice(junction_raw, slice(0, 12), slice(0, 12))
    j12 = scaled.dual_slice(junction_raw, slice(0, 12), slice(12, 24))
    j21 = scaled.dual_slice(junction_raw, slice(12, 24), slice(0, 12))
    j22 = scaled.dual_slice(junction_raw, slice(12, 24), slice(12, 24))

    return scaled.dual_block(
        [
            [
                scaled.dual_matmul(
                    scaled.dual_matmul(e_inverse, j11), e_inverse
                ),
                scaled.dual_matmul(e_inverse, j12),
                scaled.dual_transpose(n_hat),
                zero12,
            ],
            [
                scaled.dual_matmul(j21, e_inverse),
                j22,
                zero12,
                e_inverse,
            ],
            [
                zero12,
                scaled.dual_negate(e_inverse),
                scaled.dual_transpose(d_hat),
                zero12,
            ],
            [n_hat, zero12, zero12, d_hat],
        ]
    )


def mean_value_enclosure(
    box_value: Box, configuration: dict[str, Any]
) -> Ball:
    midpoint_q = 0.5 * box_value.q0 + 0.5 * box_value.q1
    midpoint_t = 0.5 * box_value.t0 + 0.5 * box_value.t1
    midpoint_box = Box(midpoint_q, midpoint_q, midpoint_t, midpoint_t, 0)
    midpoint = projective_forman_48_dual(midpoint_box, configuration).v
    full = projective_forman_48_dual(box_value, configuration)
    half_q = 0.5 * (box_value.q1 - box_value.q0)
    half_t = 0.5 * (box_value.t1 - box_value.t0)
    derivative_q_absolute = np.abs(full.dq.c) + full.dq.r
    derivative_t_absolute = np.abs(full.dt.c) + full.dt.r
    radius = (
        midpoint.r
        + half_q * derivative_q_absolute
        + half_t * derivative_t_absolute
        + core.TINY_GUARD
    )
    gamma_argument = 64.0 * core.UNIT_ROUNDOFF
    gamma = gamma_argument / (1.0 - gamma_argument)
    return Ball(midpoint.c, core._inflate((1.0 + gamma) * radius))


def weighted_rump_bound(matrix: Ball) -> tuple[float, float]:
    """Return standard and rigorously weighted Rump residual bounds.

    The Perron vector is only a deterministic choice of positive diagonal
    proof coordinate.  Acceptance uses an outward Collatz row bound on the
    full nonnegative residual majorant, not the computed eigenvalue.
    """

    standard_rho, _, _ = core.rump_bound(matrix)
    try:
        inverse = np.linalg.inv(matrix.c)
    except np.linalg.LinAlgError:
        return standard_rho, math.inf
    product = core.matmul(core.point(inverse), matrix)
    residual = core.subtract(core.identity(matrix.c.shape[0]), product)
    upper = core._inflate(np.abs(residual.c) + residual.r)
    eigenvalues, eigenvectors = np.linalg.eig(upper)
    index = int(np.argmax(np.abs(eigenvalues)))
    weights = np.abs(eigenvectors[:, index])
    scale = max(float(np.max(weights)), 1.0)
    weights = np.maximum(weights, scale * 1.0e-12)
    weights = weights / float(np.max(weights))
    product_upper = core.positive_matmul_upper(upper, weights[:, None])[:, 0]
    ratios = np.nextafter(product_upper / weights, math.inf)
    return standard_rho, float(np.max(ratios))


def certify_projective_box(
    box_value: Box, configuration: dict[str, Any]
) -> tuple[float, float, bool]:
    enclosure = mean_value_enclosure(box_value, configuration)
    standard_rho, weighted_rho = weighted_rump_bound(enclosure)
    return standard_rho, weighted_rho, min(standard_rho, weighted_rho) < 0.98


def q_only_depth_four_pilot(
    box_value: Box, configuration: dict[str, Any], depth: int = 0
) -> dict[str, Any]:
    standard_rho, weighted_rho, certified = certify_projective_box(
        box_value, configuration
    )
    record = {
        "q0": box_value.q0,
        "q1": box_value.q1,
        "theta0": box_value.t0,
        "theta1": box_value.t1,
        "depth": depth,
        "standard_rho": standard_rho,
        "weighted_rho": weighted_rho,
        "certified_below_0_98": certified,
    }
    if certified or depth == 4:
        return {
            "parent_certified": certified,
            "evaluated_boxes": 1,
            "accepted_leaves": 1 if certified else 0,
            "unresolved_leaves": 0 if certified else 1,
            "maximum_depth": depth,
            "leaves": [record],
        }
    midpoint_q = 0.5 * (box_value.q0 + box_value.q1)
    left = q_only_depth_four_pilot(
        Box(box_value.q0, midpoint_q, box_value.t0, box_value.t1, 0),
        configuration,
        depth + 1,
    )
    right = q_only_depth_four_pilot(
        Box(midpoint_q, box_value.q1, box_value.t0, box_value.t1, 0),
        configuration,
        depth + 1,
    )
    return {
        "parent_certified": bool(
            left["parent_certified"] and right["parent_certified"]
        ),
        "evaluated_boxes": 1 + left["evaluated_boxes"] + right["evaluated_boxes"],
        "accepted_leaves": left["accepted_leaves"] + right["accepted_leaves"],
        "unresolved_leaves": left["unresolved_leaves"] + right["unresolved_leaves"],
        "maximum_depth": max(left["maximum_depth"], right["maximum_depth"]),
        "leaves": left["leaves"] + right["leaves"],
    }


def connected_strips(cells: list[dict[str, Any]]) -> list[tuple[float, float]]:
    intervals = sorted((float(cell["q0"]), float(cell["q1"])) for cell in cells)
    result: list[tuple[float, float]] = []
    for lo, hi in intervals:
        if not result or lo > result[-1][1] + 1.0e-12:
            result.append((lo, hi))
        else:
            result[-1] = (result[-1][0], max(result[-1][1], hi))
    return result


def selected_cells(
    cells: list[dict[str, Any]], strips: list[tuple[float, float]]
) -> list[tuple[int, list[str], dict[str, Any]]]:
    chosen: dict[tuple[float, float, float, float], tuple[int, list[str], dict[str, Any]]] = {}
    for strip_index, (lo, hi) in enumerate(strips, 1):
        members = [
            cell
            for cell in cells
            if float(cell["q0"]) >= lo - 1.0e-12
            and float(cell["q1"]) <= hi + 1.0e-12
        ]
        candidates = (
            (
                "closest_prior_ceiling",
                min(
                    members,
                    key=lambda item: (
                        float(item["best_joint_normalized_score"]),
                        float(item["q0"]),
                        float(item["theta0"]),
                    ),
                ),
            ),
            (
                "smallest_native_midpoint_margin",
                min(
                    members,
                    key=lambda item: (
                        float(item["native_midpoint_relative_singular_margin"]),
                        float(item["q0"]),
                        float(item["theta0"]),
                    ),
                ),
            ),
        )
        for label, cell in candidates:
            key = tuple(float(cell[name]) for name in ("q0", "q1", "theta0", "theta1"))
            if key in chosen:
                chosen[key][1].append(label)
            else:
                chosen[key] = (strip_index, [label], cell)
    return sorted(chosen.values(), key=lambda item: (item[0], item[2]["q0"], item[2]["theta0"]))


def exponent_values(q_value: float, configuration: dict[str, Any]) -> np.ndarray:
    values: list[float] = []
    for key, length, repeats in (
        ("M_Psi_L", configuration["short_length"], 1),
        ("M_Psi_R", configuration["short_length"], 1),
        ("M_Lm", configuration["long_length"], 2),
    ):
        for _ in range(repeats):
            for mass in np.diag(configuration[key]).real:
                values.append(float(length) * math.sqrt(q_value * q_value + mass * mass))
    return np.asarray(values)


def identity_diagnostic(
    box_value: Box, configuration: dict[str, Any]
) -> dict[str, float | bool]:
    q_value = box_value.q0
    theta = box_value.t0
    hats = projective_forman_48_dual(box_value, configuration).v
    native = core.chart_free_x_ball(box_value, configuration)
    n_ball, d_ball = core.edge_nd_ball(box_value, configuration)
    n_hat, d_hat, _ = edge_hats_dual(box_value, configuration)
    exponents = exponent_values(q_value, configuration)
    e = np.diag(np.exp(exponents))
    e_inverse = np.diag(np.exp(-exponents))

    _, _, s_first, s_second = projectors()
    zero12 = np.zeros((12, 12), dtype=complex)
    eye12 = np.eye(12, dtype=complex)
    kinetic = q_value * core.local_kinetic_base(configuration)
    mass = core.local_mass(configuration)
    junction = np.block([[mass, -kinetic.T], [kinetic, mass.conj()]])
    junction_raw = s_first @ junction @ s_second
    j11 = junction_raw[:12, :12]
    j12 = junction_raw[:12, 12:]
    j21 = junction_raw[12:, :12]
    j22 = junction_raw[12:, 12:]
    raw_characteristic = np.block(
        [
            [j11, j12, n_ball.c.T, zero12],
            [j21, j22, zero12, eye12],
            [zero12, -eye12, d_ball.c.T, zero12],
            [n_ball.c, zero12, zero12, d_ball.c],
        ]
    )
    left = np.block(
        [
            [e_inverse, zero12, zero12, zero12],
            [zero12, eye12, zero12, zero12],
            [zero12, zero12, e_inverse, zero12],
            [zero12, zero12, zero12, eye12],
        ]
    )
    right = np.block(
        [
            [e_inverse, zero12, zero12, zero12],
            [zero12, eye12, zero12, zero12],
            [zero12, zero12, eye12, zero12],
            [zero12, zero12, zero12, e_inverse],
        ]
    )
    transformed = left @ raw_characteristic @ right

    sign_x, log_x = np.linalg.slogdet(native.c)
    sign_lift, log_lift = np.linalg.slogdet(hats.c)
    expected_log_lift = float(log_x - 4.0 * np.sum(exponents))

    def relative_error(left_matrix: np.ndarray, right_matrix: np.ndarray) -> float:
        return float(
            np.linalg.norm(left_matrix - right_matrix)
            / max(1.0, np.linalg.norm(left_matrix), np.linalg.norm(right_matrix))
        )

    return {
        "q": q_value,
        "theta": theta,
        "n_hat_reconstruction_relative_error": relative_error(n_ball.c, n_hat.v.c @ e),
        "d_hat_reconstruction_relative_error": relative_error(d_ball.c, d_hat.v.c @ e),
        "scaled_lift_matrix_relative_error": relative_error(hats.c, transformed),
        "log_abs_determinant_identity_error": float(abs(log_lift - expected_log_lift)),
        "determinant_phase_identity_error": float(abs(sign_lift - sign_x)),
        "projective_maximum_entry_absolute": float(np.max(np.abs(hats.c) + hats.r)),
        "pass": bool(
            relative_error(n_ball.c, n_hat.v.c @ e) <= 2.0e-13
            and relative_error(d_ball.c, d_hat.v.c @ e) <= 2.0e-13
            and relative_error(hats.c, transformed) <= 2.0e-13
            and abs(log_lift - expected_log_lift) <= 2.0e-8
            and abs(sign_lift - sign_x) <= 2.0e-8
        ),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=OUTPUT_PATH)
    arguments = parser.parse_args()
    core.iv.dps = 40

    neutral = load_module("gate761b_projective_neutral", NEUTRAL_PATH)
    parent = load_module("gate761b_projective_parent", PARENT_PATH)
    configuration = neutral.load_configuration(load_json(CARD_PATH), parent)
    source = load_json(INPUT_PATH)
    cells = source["continuation"]["unresolved_cells"]
    strips = connected_strips(cells)
    if len(strips) != 9:
        raise AssertionError(f"expected nine residual strips, found {len(strips)}")

    selections = selected_cells(cells, strips)
    records: list[dict[str, Any]] = []
    diagnostics: list[dict[str, Any]] = []
    for strip_index, labels, cell in selections:
        box_value = Box(
            float(cell["q0"]),
            float(cell["q1"]),
            float(cell["theta0"]),
            float(cell["theta1"]),
            0,
        )
        enclosure = mean_value_enclosure(box_value, configuration)
        rho, condition_inf, relative_margin = core.rump_bound(enclosure)
        _, weighted_rho = weighted_rump_bound(enclosure)
        midpoint_q = 0.5 * (box_value.q0 + box_value.q1)
        midpoint_t = 0.5 * (box_value.t0 + box_value.t1)
        midpoint_box = Box(midpoint_q, midpoint_q, midpoint_t, midpoint_t, 0)
        midpoint = projective_forman_48_dual(midpoint_box, configuration).v
        midpoint_singular_values = np.linalg.svd(midpoint.c, compute_uv=False)
        diagnostic = identity_diagnostic(midpoint_box, configuration)
        diagnostics.append(diagnostic)
        records.append(
            {
                "strip": strip_index,
                "selection": labels,
                "cell": {
                    name: float(cell[name])
                    for name in ("q0", "q1", "theta0", "theta1")
                },
                "prior_native_best_chart": cell["best_chart"],
                "prior_native_best_joint_normalized_score": float(
                    cell["best_joint_normalized_score"]
                ),
                "prior_native_midpoint_relative_singular_margin": float(
                    cell["native_midpoint_relative_singular_margin"]
                ),
                "prior_native_midpoint_condition_2": float(
                    1.0 / cell["native_midpoint_relative_singular_margin"]
                ),
                "projective_midpoint_condition_2": float(np.linalg.cond(midpoint.c)),
                "projective_midpoint_relative_singular_margin": float(
                    midpoint_singular_values[-1] / midpoint_singular_values[0]
                ),
                "projective_midpoint_six_smallest_singular_values_descending": [
                    float(value) for value in midpoint_singular_values[-6:]
                ],
                "projective_midpoint_gap_above_smallest_pair": float(
                    midpoint_singular_values[-3] / midpoint_singular_values[-2]
                ),
                "projective_whole_cell_rump_rho": float(rho),
                "projective_whole_cell_weighted_rump_rho": float(weighted_rho),
                "projective_whole_cell_condition_inf": float(condition_inf),
                "projective_whole_cell_relative_margin": float(relative_margin),
                "projective_whole_cell_certified_below_0_98": bool(
                    min(rho, weighted_rho) < 0.98
                ),
                "projective_whole_cell_maximum_absolute_entry": float(
                    np.max(np.abs(enclosure.c) + enclosure.r)
                ),
                "projective_whole_cell_maximum_radius": float(np.max(enclosure.r)),
            }
        )

    q_refinement_records: list[dict[str, Any]] = []
    for strip_index, (lo, hi) in enumerate(strips, 1):
        members = [
            cell
            for cell in cells
            if float(cell["q0"]) >= lo - 1.0e-12
            and float(cell["q1"]) <= hi + 1.0e-12
        ]
        cell = min(
            members,
            key=lambda item: (
                float(item["best_joint_normalized_score"]),
                float(item["q0"]),
                float(item["theta0"]),
            ),
        )
        box_value = Box(
            float(cell["q0"]),
            float(cell["q1"]),
            float(cell["theta0"]),
            float(cell["theta1"]),
            0,
        )
        refinement = q_only_depth_four_pilot(box_value, configuration)
        refinement.update(
            {
                "strip": strip_index,
                "selection": "closest_prior_ceiling",
                "source_cell": {
                    name: float(cell[name])
                    for name in ("q0", "q1", "theta0", "theta1")
                },
            }
        )
        q_refinement_records.append(refinement)

    kinetic_norm = float(np.linalg.norm(core.local_kinetic_base(configuration), 2))
    mass_norm = float(np.linalg.norm(core.local_mass(configuration), 2))
    far_norm = max(
        float(np.linalg.norm(configuration[key], 2))
        for key in (
            "Z_short_PsiL",
            "Z_short_PsiR",
            "Z_long_Lm_2_1",
            "Z_long_Lm_1_2",
        )
    )
    q_max = 8.0
    analytic_bounds = {
        "rescaled_single_transfer_operator_norm_upper": 1.0,
        "edge_nhat_dhat_operator_norm_upper": 1.0 + q_max * far_norm,
        "inverse_exponential_operator_norm_upper": 1.0,
        "junction_operator_norm_upper": mass_norm + q_max * kinetic_norm,
        "q_domain": [0.03, 8.0],
        "reason": (
            "exp(-a) and exp(-2a) lie in (0,1]; the rescaled Hermitian "
            "single-mode transfer has eigenvalues 1 and exp(-2a); q>=0.03 "
            "keeps every displayed analytic derivative finite."
        ),
    }

    identity_pass = all(item["pass"] for item in diagnostics)
    certified_count = sum(
        bool(item["projective_whole_cell_certified_below_0_98"])
        for item in records
    )
    payload = {
        "result": (
            "PASS_BOUNDED_PROJECTIVE_BFV_FORMAN_IDENTITY_PILOT"
            if identity_pass
            else "FAIL_PROJECTIVE_IDENTITY_DIAGNOSTIC"
        ),
        "scope": (
            "Deterministic two-representative-per-strip pilot only; this is "
            "not a compact-domain or no-zero theorem."
        ),
        "identity": {
            "native_dimension": 24,
            "lifted_dimension": 48,
            "native_formula": "det(X)=det(D)^2 det(Y)",
            "raw_characteristic": (
                "[[J11,J12,N^T,0],[J21,J22,0,I],"
                "[0,-I,D^T,0],[N,0,0,D]]"
            ),
            "raw_determinant_identity": "det(K)=det(D)^2 det(Y)=det(X)",
            "extension_across_det_D_zero": (
                "proved first for invertible D by Schur reduction and then "
                "extended to singular D as an identity between polynomial "
                "determinants"
            ),
            "scaled_determinant_identity": "det(Khat)=det(E)^(-4) det(X)",
            "determinant_multiplier_is_strictly_positive": True,
            "response_denominators": 0,
            "quadratic_cap_assembled": False,
            "det_s_first": float(round(np.linalg.det(projectors()[2]).real)),
            "det_s_second": float(round(np.linalg.det(projectors()[3]).real)),
        },
        "analytic_boundedness": analytic_bounds,
        "selection": {
            "residual_input_cells": len(cells),
            "connected_q_strips": [[lo, hi] for lo, hi in strips],
            "rule_per_strip": [
                "minimum prior best_joint_normalized_score",
                "minimum native midpoint relative singular margin",
            ],
            "selected_distinct_cells": len(records),
        },
        "pilot": {
            "whole_cells_certified_below_frozen_0_98_ceiling": certified_count,
            "whole_cells_tested": len(records),
            "records": records,
            "bounded_q_only_depth_four": {
                "tested_one_closest_prior_ceiling_cell_per_strip": True,
                "maximum_depth": 4,
                "parent_cells_fully_certified": sum(
                    bool(item["parent_certified"])
                    for item in q_refinement_records
                ),
                "records": q_refinement_records,
            },
        },
        "identity_diagnostics": {
            "all_pass": identity_pass,
            "maximum_nhat_reconstruction_relative_error": max(
                item["n_hat_reconstruction_relative_error"] for item in diagnostics
            ),
            "maximum_dhat_reconstruction_relative_error": max(
                item["d_hat_reconstruction_relative_error"] for item in diagnostics
            ),
            "maximum_scaled_lift_matrix_relative_error": max(
                item["scaled_lift_matrix_relative_error"] for item in diagnostics
            ),
            "maximum_log_abs_determinant_identity_error": max(
                item["log_abs_determinant_identity_error"] for item in diagnostics
            ),
            "maximum_determinant_phase_identity_error": max(
                item["determinant_phase_identity_error"] for item in diagnostics
            ),
            "maximum_projective_point_entry_absolute": max(
                item["projective_maximum_entry_absolute"] for item in diagnostics
            ),
            "points": diagnostics,
        },
        "interpretation": {
            "proved": (
                "The displayed 48x48 characteristic is determinant-equivalent to the "
                "native block with a known positive multiplier and is built "
                "only from bounded hatted transfers, inverse exponentials, "
                "constant projectors, and the local junction matrix.  The "
                "determinant identity extends polynomially through det(D)=0."
            ),
            "not_proved": (
                "The residual atlas is not closed; failure of a pilot cell is "
                "not evidence of a physical zero; Minkowski residues, the "
                "eta/Pfaffian phase, and Gate 761B re-entry remain open."
            ),
        },
        "hashes": {
            "card": sha256(CARD_PATH),
            "certificate": sha256(Path(__file__).resolve()),
            "interval_core_source": sha256(INTERVAL_CORE_PATH),
            "neutral_engine_source": sha256(NEUTRAL_PATH),
            "parent_engine_source": sha256(PARENT_PATH),
            "rescaled_transfer_source": sha256(RESCALED_PATH),
            "residual_input": sha256(INPUT_PATH),
        },
        "runtime": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "mpmath": mpmath.__version__,
            "mpmath_interval_dps": 40,
        },
    }
    arguments.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "result": payload["result"],
        "selected_distinct_cells": len(records),
        "whole_cells_certified": certified_count,
        "maximum_identity_log_error": payload["identity_diagnostics"]["maximum_log_abs_determinant_identity_error"],
        "maximum_projective_entry": payload["identity_diagnostics"]["maximum_projective_point_entry_absolute"],
        "output": str(arguments.output),
    }, indent=2))
    if not identity_pass:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
