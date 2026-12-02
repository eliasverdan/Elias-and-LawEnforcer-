#!/usr/bin/env python3
"""Invariant scalar-characteristic pilot for residual neutral strips 6--9.

This NONCANONICAL no-fit certificate works with det(Khat), not with an
ordinary Schur-residual matrix.  Exact Wilson covariance first bounds the
characteristic by a degree-six polynomial in c=cos(theta).  Seven fixed
rational Pythagorean Wilson nodes then determine that polynomial exactly.
At each node, outward determinant balls are computed through independently
regular 46+2, 44+4, or full 48 charts.  The charts are only computational
factorizations of the same scalar and need not extend through u=0.

Only the preregistered closest parent from each of strips 6--9 is tested.
No coefficient, source cell, or prior proof ceiling is changed, and no full
atlas is run.
"""

from __future__ import annotations

import argparse
from collections import Counter
from fractions import Fraction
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

PROJECTIVE_CERTIFICATE_PATH = (
    AUDIT_DIR / "GATE761B_NEUTRAL_PROJECTIVE_BFV_FORMAN_PILOT_CERTIFICATE.py"
)
PROJECTIVE_RESULT_PATH = (
    AUDIT_DIR / "GATE761B_NEUTRAL_PROJECTIVE_BFV_FORMAN_PILOT_RESULT.json"
)
OBSTRUCTION_CERTIFICATE_PATH = (
    AUDIT_DIR
    / "GATE761B_NEUTRAL_PROJECTIVE_SCHUR_U_DESCENT_OBSTRUCTION_CERTIFICATE.py"
)
OBSTRUCTION_RESULT_PATH = (
    AUDIT_DIR
    / "GATE761B_NEUTRAL_PROJECTIVE_SCHUR_U_DESCENT_OBSTRUCTION_RESULT.json"
)
OBSTRUCTION_AUDIT_PATH = (
    AUDIT_DIR / "GATE761B_NEUTRAL_PROJECTIVE_SCHUR_U_DESCENT_OBSTRUCTION_AUDIT.md"
)
OUTPUT_PATH = (
    AUDIT_DIR / "GATE761B_NEUTRAL_PROJECTIVE_SCALAR_CHARACTERISTIC_PILOT_RESULT.json"
)

EXPECTED_OBSTRUCTION_HASHES = {
    "certificate": "A1707C9F4A07580F0D111370C9302D6E3D4AE1D0308EF917771AE06D6782BE30",
    "result": "CC1E2025E8A6F47B4B9F2765B808792D3B932D7B57540B9BFBB7B8858927BBD8",
    "audit": "571CD12CD9A332ECDB73299E1B158122BDE07F00D063B91773037681A6778166",
}

EXPECTED_PROJECTIVE_HASHES = {
    "certificate": "D6ABBC8E93935502C299A7CB06CB74E5E8D4DF5A7098E6A6E2CA9168B7F0AF38",
    "result": "BC84192576AB8DA4341C24766424884F6F4A2BE2CF417B9B79F8512C09E28DDF",
}

FROZEN_C_DEGREE = 6
FROZEN_MAX_Q_DEPTH = 1
PIVOT_RANKS = (46, 44)

# t=tan(theta/4).  These seven local rational stencils give rational
# x=cos(theta/2), y=sin(theta/2), and c=cos(theta).  They are clustered near
# the source-cell angles (and hence near c=1), not Chebyshev nodes on [-1,1].
RATIONAL_T_NODES_BY_STRIP = {
    # Local exact interpolation stencils selected from the source-cell angle,
    # never from determinant values.  Every stencil excludes t=0, including
    # strip 9 whose target interval reaches u=0.
    6: tuple(Fraction(value, 100) for value in (6, 7, 8, 9, 10, 11, 12)),
    7: (
        Fraction(1, 100), Fraction(3, 200), Fraction(1, 50),
        Fraction(1, 40), Fraction(3, 100), Fraction(7, 200), Fraction(1, 25),
    ),
    8: (
        Fraction(1, 2000), Fraction(1, 1000), Fraction(3, 2000),
        Fraction(1, 500), Fraction(1, 400), Fraction(3, 1000),
        Fraction(7, 2000),
    ),
    9: (
        Fraction(1, 2000), Fraction(1, 1000), Fraction(3, 2000),
        Fraction(1, 500), Fraction(1, 400), Fraction(3, 1000),
        Fraction(7, 2000),
    ),
}


def load_module(name: str, path: Path) -> Any:
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest().upper()


def load_json(path: Path) -> dict[str, Any]:
    with path.open("r", encoding="utf-8") as handle:
        return json.load(handle)


projective = load_module("gate761b_scalar_projective", PROJECTIVE_CERTIFICATE_PATH)
obstruction = load_module("gate761b_scalar_obstruction", OBSTRUCTION_CERTIFICATE_PATH)
scaled = projective.scaled
core = projective.core
Ball = core.Ball
Box = core.Box
Dual = scaled.Dual


def fraction_iv(value: Fraction) -> Any:
    return core.iv.mpf(value.numerator) / core.iv.mpf(value.denominator)


def fraction_ball(value: Fraction) -> Ball:
    return scaled.scalar_interval(fraction_iv(value))


def point_scalar(value: complex | float) -> Ball:
    return core.point(np.array([[complex(value)]], dtype=complex))


def disc_center_radius(value: Ball) -> tuple[complex, float]:
    if value.c.shape != (1, 1):
        raise ValueError("expected scalar ball")
    return complex(value.c[0, 0]), float(value.r[0, 0])


def disc_inverse(value: Ball) -> Ball | None:
    center, radius = disc_center_radius(value)
    magnitude = abs(center)
    if not math.isfinite(magnitude) or magnitude <= radius:
        return None
    inverse_center = 1.0 / center
    inverse_radius = radius / (magnitude * (magnitude - radius))
    inverse_radius += 32.0 * core.UNIT_ROUNDOFF * abs(inverse_center)
    return Ball(
        np.array([[inverse_center]], dtype=complex),
        core._inflate(np.array([[inverse_radius]], dtype=float)),
    )


def disc_multiply(left: Ball, right: Ball) -> Ball:
    return core.scalar_multiply(left, right)


def disc_divide(left: Ball, right: Ball) -> Ball | None:
    inverse = disc_inverse(right)
    return None if inverse is None else disc_multiply(inverse, left)


def determinant_elimination(value: Ball) -> tuple[Ball | None, dict[str, float]]:
    """Outward complete-pivot Gaussian determinant of an entrywise disc matrix."""

    center = np.asarray(value.c, dtype=complex).copy()
    radius = np.asarray(value.r, dtype=float).copy()
    dimension = center.shape[0]
    determinant = point_scalar(1.0)
    parity = 1
    minimum_pivot_ratio = math.inf
    for step in range(dimension):
        trailing = np.abs(center[step:, step:]) - radius[step:, step:]
        flat = int(np.argmax(trailing))
        local_row, local_column = np.unravel_index(flat, trailing.shape)
        row = step + int(local_row)
        column = step + int(local_column)
        if row != step:
            center[[step, row], :] = center[[row, step], :]
            radius[[step, row], :] = radius[[row, step], :]
            parity *= -1
        if column != step:
            center[:, [step, column]] = center[:, [column, step]]
            radius[:, [step, column]] = radius[:, [column, step]]
            parity *= -1

        pivot = Ball(center[step : step + 1, step : step + 1], radius[step : step + 1, step : step + 1])
        pivot_center, pivot_radius = disc_center_radius(pivot)
        if abs(pivot_center) <= pivot_radius:
            return None, {"minimum_pivot_lower_over_upper": 0.0}
        minimum_pivot_ratio = min(
            minimum_pivot_ratio,
            (abs(pivot_center) - pivot_radius) / (abs(pivot_center) + pivot_radius),
        )
        determinant = disc_multiply(determinant, pivot)
        if step + 1 == dimension:
            continue
        inverse_pivot = disc_inverse(pivot)
        if inverse_pivot is None:
            return None, {"minimum_pivot_lower_over_upper": 0.0}
        ic, ir = disc_center_radius(inverse_pivot)
        column_center = center[step + 1 :, step]
        column_radius = radius[step + 1 :, step]
        multiplier_center = column_center * ic
        multiplier_radius = (
            np.abs(column_center) * ir
            + column_radius * abs(ic)
            + column_radius * ir
            + 16.0 * core.UNIT_ROUNDOFF * np.abs(column_center) * abs(ic)
        )
        multiplier_radius = core._inflate(multiplier_radius)
        row_center = center[step, step + 1 :]
        row_radius = radius[step, step + 1 :]
        product_center = multiplier_center[:, None] * row_center[None, :]
        product_radius = (
            np.abs(multiplier_center)[:, None] * row_radius[None, :]
            + multiplier_radius[:, None] * np.abs(row_center)[None, :]
            + multiplier_radius[:, None] * row_radius[None, :]
            + 16.0
            * core.UNIT_ROUNDOFF
            * np.abs(multiplier_center)[:, None]
            * np.abs(row_center)[None, :]
        )
        old_center = center[step + 1 :, step + 1 :]
        old_radius = radius[step + 1 :, step + 1 :]
        new_center = old_center - product_center
        subtraction_guard = 8.0 * core.UNIT_ROUNDOFF * (
            np.abs(old_center) + np.abs(product_center)
        )
        center[step + 1 :, step + 1 :] = new_center
        radius[step + 1 :, step + 1 :] = core._inflate(
            old_radius + product_radius + subtraction_guard
        )
    if parity < 0:
        determinant = disc_multiply(point_scalar(-1.0), determinant)
    return determinant, {
        "minimum_pivot_lower_over_upper": float(minimum_pivot_ratio)
    }


def point_determinant_high_precision(matrix: np.ndarray) -> Ball | None:
    """Enclose det of one exact binary64 matrix with high-precision intervals."""

    dimension = matrix.shape[0]
    interval_matrix = core.iv.matrix(dimension, dimension)
    for row in range(dimension):
        for column in range(dimension):
            value = complex(matrix[row, column])
            real = core.iv.mpf(
                [
                    repr(float(np.nextafter(value.real, -math.inf))),
                    repr(float(np.nextafter(value.real, math.inf))),
                ]
            )
            imag = core.iv.mpf(
                [
                    repr(float(np.nextafter(value.imag, -math.inf))),
                    repr(float(np.nextafter(value.imag, math.inf))),
                ]
            )
            interval_matrix[row, column] = core.iv.mpc(real, imag)
    try:
        determinant = core.iv.det(interval_matrix)
    except (ZeroDivisionError, ValueError):
        return None
    real_lo = float(np.nextafter(float(determinant.real.a), -math.inf))
    real_hi = float(np.nextafter(float(determinant.real.b), math.inf))
    imag_lo = float(np.nextafter(float(determinant.imag.a), -math.inf))
    imag_hi = float(np.nextafter(float(determinant.imag.b), math.inf))
    center = complex(0.5 * real_lo + 0.5 * real_hi, 0.5 * imag_lo + 0.5 * imag_hi)
    radius = math.hypot(0.5 * (real_hi - real_lo), 0.5 * (imag_hi - imag_lo))
    return Ball(
        np.array([[center]], dtype=complex),
        core._inflate(np.array([[radius]], dtype=float)),
    )


def determinant_preconditioned(value: Ball) -> tuple[Ball | None, dict[str, float]]:
    try:
        preconditioner = np.linalg.inv(value.c)
    except np.linalg.LinAlgError:
        return None, {"rump_rho": math.inf, "minimum_pivot_lower_over_upper": 0.0}
    rump_rho, _, _ = core.rump_bound(value)
    preconditioned = core.matmul(core.point(preconditioner), value)
    numerator, numerator_info = determinant_elimination(preconditioned)
    denominator, denominator_info = determinant_elimination(core.point(preconditioner))
    used_high_precision_denominator = False
    if numerator is not None and denominator is None:
        denominator = point_determinant_high_precision(preconditioner)
        used_high_precision_denominator = denominator is not None
    if numerator is None or denominator is None:
        direct, direct_info = determinant_elimination(value)
        return direct, {
            "rump_rho": float(rump_rho),
            "minimum_pivot_lower_over_upper": float(
                direct_info["minimum_pivot_lower_over_upper"]
            ),
            "used_direct_elimination_fallback": True,
            "used_high_precision_point_denominator": used_high_precision_denominator,
        }
    result = disc_divide(numerator, denominator)
    return result, {
        "rump_rho": float(rump_rho),
        "minimum_pivot_lower_over_upper": float(
            min(
                numerator_info["minimum_pivot_lower_over_upper"],
                denominator_info["minimum_pivot_lower_over_upper"],
            )
        ),
        "used_direct_elimination_fallback": False,
        "used_high_precision_point_denominator": used_high_precision_denominator,
    }


def long_scaled_nd_xy_dual(
    box_value: Box,
    configuration: dict[str, Any],
    x_value: Fraction,
    y_value: Fraction,
) -> tuple[Dual, Dual, list[tuple[Any, Any]]]:
    raw_one, exponents = scaled.scaled_transfer_dual(
        box_value.q0,
        box_value.q1,
        configuration["M_Lm"],
        configuration["long_length"],
    )
    a = scaled.dual_slice(raw_one, slice(0, 3), slice(0, 3))
    b = scaled.dual_slice(raw_one, slice(0, 3), slice(3, None))
    c = scaled.dual_slice(raw_one, slice(3, None), slice(0, 3))
    d = scaled.dual_slice(raw_one, slice(3, None), slice(3, None))
    zero = scaled.dual_constant(core.zeros(3, 3))
    raw = scaled.dual_block(
        [[a, zero, b, zero], [zero, a, zero, b], [c, zero, d, zero], [zero, c, zero, d]]
    )

    eye = scaled.dual_constant(core.identity(3))
    x_dual = scaled.scalar_dual(fraction_iv(x_value))
    y_dual = scaled.scalar_dual(fraction_iv(y_value))
    x_eye = scaled.dual_scalar_multiply(x_dual, eye)
    y_eye = scaled.dual_scalar_multiply(y_dual, eye)
    u_kron = scaled.dual_block(
        [[x_eye, y_eye], [scaled.dual_negate(y_eye), x_eye]]
    )
    wilson = scaled.dual_block_diagonal(u_kron, u_kron)
    eye_np = np.eye(3, dtype=complex)
    zero_np = np.zeros((3, 3), dtype=complex)
    p_junction_dual = projective.constant(
        np.block(
            [
                [zero_np, zero_np, eye_np, zero_np],
                [zero_np, eye_np, zero_np, zero_np],
                [eye_np, zero_np, zero_np, zero_np],
                [zero_np, zero_np, zero_np, -eye_np],
            ]
        )
    )
    p_far_bare_dual = projective.constant(
        np.block(
            [
                [eye_np, zero_np, zero_np, zero_np],
                [zero_np, zero_np, zero_np, eye_np],
                [zero_np, zero_np, eye_np, zero_np],
                [zero_np, -eye_np, zero_np, zero_np],
            ]
        )
    )
    p_far = scaled.dual_matmul(p_far_bare_dual, wilson)
    polarized = scaled.dual_matmul(
        scaled.dual_matmul(p_far, raw),
        scaled.dual_conjugate(scaled.dual_transpose(p_junction_dual)),
    )
    far = core.block_diagonal(
        core.point(configuration["Z_long_Lm_2_1"]),
        core.point(configuration["Z_long_Lm_1_2"]),
    )
    n_hat, d_hat = scaled.nd_from_polarized_dual(
        polarized, box_value.q0, box_value.q1, far.c
    )
    return n_hat, d_hat, exponents + exponents


def edge_hats_xy_dual(
    box_value: Box,
    configuration: dict[str, Any],
    x_value: Fraction,
    y_value: Fraction,
) -> tuple[Dual, Dual, list[tuple[Any, Any]]]:
    pieces = scaled.high_scaled_nd_dual(box_value, configuration)
    pieces.append(long_scaled_nd_xy_dual(box_value, configuration, x_value, y_value))
    n_hat = scaled.dual_block_diagonal(*(piece[0] for piece in pieces))
    d_hat = scaled.dual_block_diagonal(*(piece[1] for piece in pieces))
    exponents = [entry for piece in pieces for entry in piece[2]]
    return n_hat, d_hat, exponents


def projective_forman_48_xy_dual(
    box_value: Box,
    configuration: dict[str, Any],
    x_value: Fraction,
    y_value: Fraction,
) -> Dual:
    n_hat, d_hat, exponent_data = edge_hats_xy_dual(
        box_value, configuration, x_value, y_value
    )
    e_inverse = projective.inverse_exponent_dual(exponent_data)
    zero12 = scaled.dual_constant(core.zeros(12, 12))
    eye12 = scaled.dual_constant(core.identity(12))
    _, _, s_first_np, s_second_np = projective.projectors()
    s_first = projective.constant(s_first_np)
    s_second = projective.constant(s_second_np)
    q_dual = Dual(
        core.real_box_ball(box_value.q0, box_value.q1),
        scaled.scalar_interval(core.interval_constant(1.0)),
        scaled.scalar_interval(core.interval_constant(0.0)),
    )
    kinetic = scaled.dual_scalar_multiply(
        q_dual, projective.constant(core.local_kinetic_base(configuration))
    )
    mass = projective.constant(core.local_mass(configuration))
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
                scaled.dual_matmul(scaled.dual_matmul(e_inverse, j11), e_inverse),
                scaled.dual_matmul(e_inverse, j12),
                scaled.dual_transpose(n_hat),
                zero12,
            ],
            [scaled.dual_matmul(j21, e_inverse), j22, zero12, e_inverse],
            [zero12, scaled.dual_negate(e_inverse), scaled.dual_transpose(d_hat), zero12],
            [n_hat, zero12, zero12, d_hat],
        ]
    )


def mean_value_xy_data(
    q0: float,
    q1: float,
    configuration: dict[str, Any],
    x_value: Fraction,
    y_value: Fraction,
) -> tuple[Ball, Ball, Ball]:
    midpoint_q = 0.5 * q0 + 0.5 * q1
    midpoint = projective_forman_48_xy_dual(
        Box(midpoint_q, midpoint_q, 0.0, 0.0, 0),
        configuration,
        x_value,
        y_value,
    ).v
    full = projective_forman_48_xy_dual(
        Box(q0, q1, 0.0, 0.0, 0), configuration, x_value, y_value
    )
    radius = (
        midpoint.r
        + 0.5 * (q1 - q0) * (np.abs(full.dq.c) + full.dq.r)
        + core.TINY_GUARD
    )
    gamma_argument = 64.0 * core.UNIT_ROUNDOFF
    gamma = gamma_argument / (1.0 - gamma_argument)
    enclosure = Ball(midpoint.c, core._inflate((1.0 + gamma) * radius))
    return enclosure, midpoint, full.dq


def determinant_log_path(
    whole: Ball,
    midpoint: Ball,
    derivative: Ball,
    half_width: float,
) -> tuple[Ball | None, dict[str, float]]:
    """Correlated one-parameter determinant enclosure along the q path."""

    dimension = whole.c.shape[0]
    try:
        preconditioner = np.linalg.inv(whole.c)
    except np.linalg.LinAlgError:
        return None, {"log_path_rho": math.inf}
    preconditioner_ball = core.point(preconditioner)
    error = core.subtract(
        core.identity(dimension), core.matmul(preconditioner_ball, whole)
    )
    error_absolute = core._inflate(np.abs(error.c) + error.r)
    rho = float(np.max(np.sum(error_absolute, axis=1)))
    if not math.isfinite(rho) or rho >= 0.90:
        return None, {"log_path_rho": rho}

    midpoint_error = core.subtract(
        core.identity(dimension), core.matmul(preconditioner_ball, midpoint)
    )
    midpoint_absolute = core._inflate(
        np.abs(midpoint_error.c) + midpoint_error.r
    )
    midpoint_rho = float(np.max(np.sum(midpoint_absolute, axis=1)))
    if not math.isfinite(midpoint_rho) or midpoint_rho >= 1.0:
        return None, {"log_path_rho": rho, "midpoint_log_rho": midpoint_rho}

    forced = core.matmul(preconditioner_ball, derivative)
    forced_absolute = core._inflate(np.abs(forced.c) + forced.r)
    total = forced_absolute.copy()
    term = forced_absolute.copy()
    for _ in range(512):
        term = core.positive_matmul_upper(error_absolute, term)
        total = core._inflate(total + term)
        term_norm = float(np.max(np.sum(term, axis=1)))
        total_norm = float(np.max(np.sum(total, axis=1)))
        if term_norm <= max(1.0, total_norm) * 1.0e-15:
            tail = float(np.nextafter(term_norm * rho / (1.0 - rho), math.inf))
            total = core._inflate(total + tail)
            break
    else:
        return None, {"log_path_rho": rho, "midpoint_log_rho": midpoint_rho}

    logarithmic_derivative_bound = float(
        np.nextafter(np.sum(np.diag(total)), math.inf)
    )
    base_log_radius = float(
        np.nextafter(-dimension * math.log1p(-midpoint_rho), math.inf)
    )
    total_log_radius = float(
        np.nextafter(
            base_log_radius + half_width * logarithmic_derivative_bound,
            math.inf,
        )
    )
    point_determinant = point_determinant_high_precision(whole.c)
    if point_determinant is None or total_log_radius >= 700.0:
        return None, {
            "log_path_rho": rho,
            "midpoint_log_rho": midpoint_rho,
            "total_log_radius": total_log_radius,
        }
    exponential_factor = Ball(
        np.array([[1.0 + 0.0j]], dtype=complex),
        core._inflate(np.array([[math.expm1(total_log_radius)]], dtype=float)),
    )
    return disc_multiply(point_determinant, exponential_factor), {
        "log_path_rho": rho,
        "midpoint_log_rho": midpoint_rho,
        "logarithmic_derivative_bound": logarithmic_derivative_bound,
        "base_log_radius": base_log_radius,
        "q_log_radius": half_width * logarithmic_derivative_bound,
        "total_log_radius": total_log_radius,
    }


def rational_nodes(t_nodes: tuple[Fraction, ...]) -> list[dict[str, Fraction]]:
    result = []
    for t in t_nodes:
        denominator = 1 + t * t
        x_value = (1 - t * t) / denominator
        y_value = 2 * t / denominator
        c_value = x_value * x_value - y_value * y_value
        if x_value * x_value + y_value * y_value != 1:
            raise AssertionError("Pythagorean Wilson node failed exactly")
        result.append({"t": t, "x": x_value, "y": y_value, "c": c_value})
    if len({entry["c"] for entry in result}) != FROZEN_C_DEGREE + 1:
        raise AssertionError("interpolation nodes must be distinct")
    return result


def permutation_sign(order: list[int]) -> int:
    inversions = sum(
        int(order[left] > order[right])
        for left in range(len(order))
        for right in range(left + 1, len(order))
    )
    return -1 if inversions % 2 else 1


def chart_determinant(
    value: Ball,
    midpoint_value: Ball,
    derivative_value: Ball,
    half_q_width: float,
    pivot_order_rows: list[int],
    pivot_order_columns: list[int],
    rank: int,
) -> tuple[Ball | None, dict[str, Any]]:
    if rank == 48:
        determinant, info = determinant_log_path(
            value, midpoint_value, derivative_value, half_q_width
        )
        return determinant, {"chart": "full48", "pivot_rho": None, **info}
    pivot_rows = sorted(pivot_order_rows[:rank])
    pivot_columns = sorted(pivot_order_columns[:rank])
    schur, pivot_rho, residual_rows, residual_columns = obstruction.fixed_schur(
        value, pivot_rows, pivot_columns
    )
    if schur is None:
        return None, {
            "chart": f"{rank}+{48-rank}",
            "pivot_rho": float(pivot_rho),
            "reason": "pivot_not_interval_regular",
        }
    pivot = obstruction.sliced(value, pivot_rows, pivot_columns)
    midpoint_pivot = obstruction.sliced(
        midpoint_value, pivot_rows, pivot_columns
    )
    derivative_pivot = obstruction.sliced(
        derivative_value, pivot_rows, pivot_columns
    )
    det_pivot, pivot_info = determinant_log_path(
        pivot, midpoint_pivot, derivative_pivot, half_q_width
    )
    det_schur, schur_info = determinant_preconditioned(schur)
    if det_pivot is None or det_schur is None:
        return None, {
            "chart": f"{rank}+{48-rank}",
            "pivot_rho": float(pivot_rho),
            "reason": "scalar_determinant_elimination_failed",
        }
    row_order = pivot_rows + residual_rows
    column_order = pivot_columns + residual_columns
    sign = permutation_sign(row_order) * permutation_sign(column_order)
    determinant = disc_multiply(det_pivot, det_schur)
    if sign < 0:
        determinant = disc_multiply(point_scalar(-1.0), determinant)
    return determinant, {
        "chart": f"{rank}+{48-rank}",
        "pivot_rho": float(pivot_rho),
        "pivot_det_log_path_rho": pivot_info["log_path_rho"],
        "pivot_det_total_log_radius": pivot_info.get("total_log_radius"),
        "schur_det_rump_rho": schur_info["rump_rho"],
        "schur_minimum_pivot_lower_over_upper": schur_info[
            "minimum_pivot_lower_over_upper"
        ],
    }


def determinant_node(
    q0: float,
    q1: float,
    configuration: dict[str, Any],
    node: dict[str, Fraction],
) -> tuple[Ball | None, dict[str, Any]]:
    value, midpoint_value, derivative_value = mean_value_xy_data(
        q0, q1, configuration, node["x"], node["y"]
    )
    rows, columns = obstruction.complete_pivot_order(value.c)
    attempts: list[dict[str, Any]] = []
    valid: list[tuple[Ball, dict[str, Any]]] = []
    for rank in (*PIVOT_RANKS, 48):
        determinant, info = chart_determinant(
            value,
            midpoint_value,
            derivative_value,
            0.5 * (q1 - q0),
            rows,
            columns,
            rank,
        )
        if determinant is not None:
            center, radius = disc_center_radius(determinant)
            info.update(
                {
                    "valid_scalar_ball": True,
                    "center_real": center.real,
                    "center_imag": center.imag,
                    "radius": radius,
                    "relative_radius": radius / max(abs(center), np.nextafter(0.0, math.inf)),
                    "excludes_zero": bool(abs(center) > radius),
                }
            )
            valid.append((determinant, info))
        else:
            info["valid_scalar_ball"] = False
        attempts.append(info)
    if not valid:
        return None, {
            "attempts": attempts,
            "valid_chart_count": 0,
            "all_valid_scalar_balls_pairwise_overlap": True,
            "overlap_comparison_count": 0,
            "overlap_statement_vacuous": True,
        }
    overlap_comparison_count = len(valid) * (len(valid) - 1) // 2
    overlap = all(
        abs(disc_center_radius(valid[left][0])[0] - disc_center_radius(valid[right][0])[0])
        <= disc_center_radius(valid[left][0])[1] + disc_center_radius(valid[right][0])[1]
        for left in range(len(valid))
        for right in range(left + 1, len(valid))
    )
    selected, selected_info = min(
        valid, key=lambda item: disc_center_radius(item[0])[1] / max(abs(disc_center_radius(item[0])[0]), np.nextafter(0.0, math.inf))
    )
    return selected, {
        "attempts": attempts,
        "valid_chart_count": len(valid),
        "all_valid_scalar_balls_pairwise_overlap": bool(overlap),
        "overlap_comparison_count": overlap_comparison_count,
        "overlap_statement_vacuous": overlap_comparison_count == 0,
        "selected_chart": selected_info["chart"],
        "selected_relative_radius": selected_info["relative_radius"],
    }


def invert_fraction_matrix(matrix: list[list[Fraction]]) -> list[list[Fraction]]:
    dimension = len(matrix)
    augmented = [
        list(row) + [Fraction(int(i == j), 1) for j in range(dimension)]
        for i, row in enumerate(matrix)
    ]
    for column in range(dimension):
        pivot = next(row for row in range(column, dimension) if augmented[row][column] != 0)
        augmented[column], augmented[pivot] = augmented[pivot], augmented[column]
        scale = augmented[column][column]
        augmented[column] = [entry / scale for entry in augmented[column]]
        for row in range(dimension):
            if row == column:
                continue
            factor = augmented[row][column]
            if factor != 0:
                augmented[row] = [
                    left - factor * right
                    for left, right in zip(augmented[row], augmented[column])
                ]
    return [row[dimension:] for row in augmented]


def scalar_linear_combination(weights: list[Fraction], values: list[Ball]) -> Ball:
    total = point_scalar(0.0)
    for weight, value in zip(weights, values):
        total = core.add(total, disc_multiply(fraction_ball(weight), value))
    return total


def polynomial_coefficients(
    node_values: list[Ball], nodes: list[dict[str, Fraction]]
) -> list[Ball]:
    vandermonde = [
        [node["c"] ** power for power in range(FROZEN_C_DEGREE + 1)]
        for node in nodes
    ]
    inverse = invert_fraction_matrix(vandermonde)
    return [
        scalar_linear_combination(inverse[power], node_values)
        for power in range(FROZEN_C_DEGREE + 1)
    ]


def c_interval(theta0: float, theta1: float) -> Ball:
    theta = core.interval_argument(theta0, theta1)
    return core.real_interval_ball(core.iv.cos(theta))


def polynomial_evaluate(coefficients: list[Ball], argument: Ball) -> Ball:
    result = coefficients[-1]
    for coefficient in reversed(coefficients[:-1]):
        result = core.add(coefficient, disc_multiply(argument, result))
    return result


def polynomial_evaluate_lagrange(
    node_values: list[Ball],
    argument: Ball,
    nodes: list[dict[str, Fraction]],
) -> Ball:
    """Evaluate the exact degree-six interpolant in its local Lagrange form.

    This avoids the artificial cancellation of converting near-c=1 data to
    global monomials and then evaluating those monomials back near c=1.
    """

    total = point_scalar(0.0)
    for index, value in enumerate(node_values):
        basis = point_scalar(1.0)
        denominator = Fraction(1, 1)
        for other, node in enumerate(nodes):
            if other == index:
                continue
            basis = disc_multiply(
                basis, core.subtract(argument, fraction_ball(node["c"]))
            )
            denominator *= nodes[index]["c"] - node["c"]
        basis = disc_multiply(fraction_ball(1 / denominator), basis)
        total = core.add(total, disc_multiply(basis, value))
    return total


def certify_leaf(
    q0: float,
    q1: float,
    theta0: float,
    theta1: float,
    configuration: dict[str, Any],
    nodes: list[dict[str, Fraction]],
    depth: int,
) -> dict[str, Any]:
    node_values: list[Ball] = []
    node_records: list[dict[str, Any]] = []
    for index, node in enumerate(nodes):
        determinant, record = determinant_node(q0, q1, configuration, node)
        record.update(
            {
                "index": index,
                "t": str(node["t"]),
                "x": str(node["x"]),
                "y": str(node["y"]),
                "c": str(node["c"]),
            }
        )
        node_records.append(record)
        if determinant is None:
            overlap_comparison_count = sum(
                int(node_record.get("overlap_comparison_count", 0))
                for node_record in node_records
            )
            return {
                "q0": q0,
                "q1": q1,
                "depth": depth,
                "certified_scalar_root_exclusion": False,
                "reason": "at_least_one_interpolation_node_lacked_a_scalar_ball",
                "all_node_chart_balls_pairwise_overlap": all(
                    node_record.get("all_valid_scalar_balls_pairwise_overlap", True)
                    for node_record in node_records
                ),
                "valid_chart_overlap_comparison_count": overlap_comparison_count,
                "overlap_statement_vacuous": overlap_comparison_count == 0,
                "nodes": node_records,
            }
        node_values.append(determinant)
    c_box = c_interval(theta0, theta1)
    characteristic = polynomial_evaluate_lagrange(node_values, c_box, nodes)
    center, radius = disc_center_radius(characteristic)
    c_center, c_radius = disc_center_radius(c_box)
    pairwise_overlap = all(
        record.get("all_valid_scalar_balls_pairwise_overlap", True)
        for record in node_records
    )
    overlap_comparison_count = sum(
        int(record.get("overlap_comparison_count", 0)) for record in node_records
    )
    excluded = bool(abs(center) > radius and pairwise_overlap)
    return {
        "q0": q0,
        "q1": q1,
        "theta0": theta0,
        "theta1": theta1,
        "u0": math.sin(0.5 * theta0) ** 2,
        "u1": math.sin(0.5 * theta1) ** 2,
        "c_center": c_center.real,
        "c_radius": c_radius,
        "depth": depth,
        "certified_scalar_root_exclusion": excluded,
        "scalar_center_real": center.real,
        "scalar_center_imag": center.imag,
        "scalar_radius": radius,
        "scalar_lower_modulus": max(0.0, abs(center) - radius),
        "scalar_relative_radius": radius / max(abs(center), np.nextafter(0.0, math.inf)),
        "all_node_chart_balls_pairwise_overlap": pairwise_overlap,
        "valid_chart_overlap_comparison_count": overlap_comparison_count,
        "overlap_statement_vacuous": overlap_comparison_count == 0,
        "selected_chart_counts": dict(Counter(record["selected_chart"] for record in node_records)),
        "nodes": node_records,
    }


def refine_parent(
    q0: float,
    q1: float,
    theta0: float,
    theta1: float,
    configuration: dict[str, Any],
    nodes: list[dict[str, Fraction]],
    maximum_depth: int,
    depth: int = 0,
) -> dict[str, Any]:
    leaf = certify_leaf(q0, q1, theta0, theta1, configuration, nodes, depth)
    if leaf["certified_scalar_root_exclusion"] or depth == maximum_depth:
        return {
            "parent_certified": bool(leaf["certified_scalar_root_exclusion"]),
            "evaluated_boxes": 1,
            "certified_leaves": int(leaf["certified_scalar_root_exclusion"]),
            "unresolved_leaves": int(not leaf["certified_scalar_root_exclusion"]),
            "leaves": [leaf],
        }
    midpoint = 0.5 * q0 + 0.5 * q1
    left = refine_parent(q0, midpoint, theta0, theta1, configuration, nodes, maximum_depth, depth + 1)
    right = refine_parent(midpoint, q1, theta0, theta1, configuration, nodes, maximum_depth, depth + 1)
    return {
        "parent_certified": bool(left["parent_certified"] and right["parent_certified"]),
        "evaluated_boxes": 1 + left["evaluated_boxes"] + right["evaluated_boxes"],
        "certified_leaves": left["certified_leaves"] + right["certified_leaves"],
        "unresolved_leaves": left["unresolved_leaves"] + right["unresolved_leaves"],
        "leaves": left["leaves"] + right["leaves"],
    }


def degree_diagnostic(configuration: dict[str, Any]) -> dict[str, Any]:
    q_value = 6.0
    point = lambda theta: projective.projective_forman_48_dual(
        Box(q_value, q_value, theta, theta, 0), configuration
    ).v.c
    zero = point(0.0)
    two_pi = point(2.0 * math.pi)
    plus_pi = point(math.pi)
    minus_pi = point(-math.pi)
    kx = 0.5 * (zero - two_pi)
    ky = 0.5 * (plus_pi - minus_pi)
    kplus = 0.5 * (kx - 1j * ky)
    kminus = 0.5 * (kx + 1j * ky)
    return {
        "diagnostic_q": q_value,
        "rank_kplus_at_tolerance_1e_11": int(np.linalg.matrix_rank(kplus, tol=1.0e-11)),
        "rank_kminus_at_tolerance_1e_11": int(np.linalg.matrix_rank(kminus, tol=1.0e-11)),
        "nonzero_rows_kplus_at_1e_12": np.where(np.max(np.abs(kplus), axis=1) > 1.0e-12)[0].tolist(),
        "nonzero_columns_kplus_at_1e_12": np.where(np.max(np.abs(kplus), axis=0) > 1.0e-12)[0].tolist(),
        "role": "diagnostic only; the degree proof is the exact block-support/rank argument",
    }


def structural_degree_assertions(configuration: dict[str, Any]) -> dict[str, Any]:
    """Executable checks of the exact support/sign ledger used in the proof.

    Exactness of the degree theorem comes from the displayed block
    construction.  The point checks below make accidental source drift fail
    loudly; the numerical ranks are diagnostics rather than substitutes for
    the six-column/six-row support bound.
    """

    q_value = 6.0

    def point_xy(x_value: Fraction, y_value: Fraction) -> np.ndarray:
        return projective_forman_48_xy_dual(
            Box(q_value, q_value, 0.0, 0.0, 0),
            configuration,
            x_value,
            y_value,
        ).v.c

    constant = point_xy(Fraction(0, 1), Fraction(0, 1))
    x_coefficient = point_xy(Fraction(1, 1), Fraction(0, 1)) - constant
    y_coefficient = point_xy(Fraction(0, 1), Fraction(1, 1)) - constant
    k_plus = 0.5 * (x_coefficient - 1j * y_coefficient)
    k_minus = 0.5 * (x_coefficient + 1j * y_coefficient)

    long = list(range(6, 12))
    upper_rows = long + [24 + index for index in long]
    upper_columns = [24 + index for index in long]
    lower_rows = [36 + index for index in long]
    lower_columns = long + [36 + index for index in long]
    upper_mask = np.zeros((48, 48), dtype=bool)
    lower_mask = np.zeros((48, 48), dtype=bool)
    upper_mask[np.ix_(upper_rows, upper_columns)] = True
    lower_mask[np.ix_(lower_rows, lower_columns)] = True
    allowed_mask = upper_mask | lower_mask
    outside_support_maximum = max(
        float(np.max(np.abs(k_plus[~allowed_mask]))),
        float(np.max(np.abs(k_minus[~allowed_mask]))),
    )
    if outside_support_maximum > 1.0e-13:
        raise AssertionError("Laurent coefficient escaped the exact support ledger")

    affine_x = Fraction(3, 5)
    affine_y = Fraction(4, 5)
    reconstructed = (
        constant
        + float(affine_x) * x_coefficient
        + float(affine_y) * y_coefficient
    )
    direct = point_xy(affine_x, affine_y)
    affine_relative_error = float(
        np.linalg.norm(direct - reconstructed)
        / max(np.linalg.norm(direct), np.nextafter(0.0, math.inf))
    )
    if affine_relative_error > 5.0e-15:
        raise AssertionError("Khat source is no longer affine in the Wilson rotation")

    transition_multipliers = {
        name: int(round(float(np.prod(left) * np.prod(right))))
        for name, (left, right) in obstruction.TRANSITIONS.items()
    }
    if any(value != 1 for value in transition_multipliers.values()):
        raise AssertionError("a full determinant transition multiplier changed")

    support_rank_cap = len(upper_columns) + len(lower_rows)
    if support_rank_cap != 12 or support_rank_cap // 2 != FROZEN_C_DEGREE:
        raise AssertionError("degree-six support ledger changed")

    return {
        "q_diagnostic": q_value,
        "affine_xy_reconstruction_relative_error": affine_relative_error,
        "outside_declared_angular_support_maximum": outside_support_maximum,
        "upper_angular_unique_column_count": len(upper_columns),
        "lower_angular_unique_row_count": len(lower_rows),
        "laurent_rank_cap_from_support": support_rank_cap,
        "transition_determinant_multipliers": transition_multipliers,
        "rank_kplus_at_tolerance_1e_11": int(
            np.linalg.matrix_rank(k_plus, tol=1.0e-11)
        ),
        "rank_kminus_at_tolerance_1e_11": int(
            np.linalg.matrix_rank(k_minus, tol=1.0e-11)
        ),
        "exact_proof_role": (
            "the degree cap follows from the six-column plus six-row support "
            "and exact integer transition signs; point ranks/errors only guard "
            "against implementation drift"
        ),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=OUTPUT_PATH)
    parser.add_argument("--max-q-depth", type=int, default=FROZEN_MAX_Q_DEPTH)
    arguments = parser.parse_args()
    if arguments.max_q_depth < 0 or arguments.max_q_depth > FROZEN_MAX_Q_DEPTH:
        raise ValueError(f"max-q-depth must lie in [0,{FROZEN_MAX_Q_DEPTH}]")
    core.iv.dps = 50

    actual_obstruction_hashes = {
        "certificate": sha256(OBSTRUCTION_CERTIFICATE_PATH),
        "result": sha256(OBSTRUCTION_RESULT_PATH),
        "audit": sha256(OBSTRUCTION_AUDIT_PATH),
    }
    if actual_obstruction_hashes != EXPECTED_OBSTRUCTION_HASHES:
        raise AssertionError("reviewed u-obstruction artifacts changed")

    actual_projective_hashes = {
        "certificate": sha256(PROJECTIVE_CERTIFICATE_PATH),
        "result": sha256(PROJECTIVE_RESULT_PATH),
    }
    if actual_projective_hashes != EXPECTED_PROJECTIVE_HASHES:
        raise AssertionError("reviewed projective pilot artifacts changed")

    neutral = projective.load_module("gate761b_scalar_neutral", projective.NEUTRAL_PATH)
    parent = projective.load_module("gate761b_scalar_parent", projective.PARENT_PATH)
    configuration = neutral.load_configuration(
        projective.load_json(projective.CARD_PATH), parent
    )
    structural_assertions = structural_degree_assertions(configuration)
    for t_nodes in RATIONAL_T_NODES_BY_STRIP.values():
        nodes = rational_nodes(t_nodes)
        vandermonde = [
            [node["c"] ** power for power in range(FROZEN_C_DEGREE + 1)]
            for node in nodes
        ]
        inverse = invert_fraction_matrix(vandermonde)
        product = [
            [
                sum(vandermonde[row][inner] * inverse[inner][column]
                    for inner in range(FROZEN_C_DEGREE + 1))
                for column in range(FROZEN_C_DEGREE + 1)
            ]
            for row in range(FROZEN_C_DEGREE + 1)
        ]
        if product != [
            [Fraction(int(row == column), 1) for column in range(FROZEN_C_DEGREE + 1)]
            for row in range(FROZEN_C_DEGREE + 1)
        ]:
            raise AssertionError("exact rational Vandermonde inverse failed")
    reviewed = load_json(PROJECTIVE_RESULT_PATH)
    parent_records = reviewed["pilot"]["bounded_q_only_depth_four"]["records"]
    selected = [record for record in parent_records if int(record["strip"]) >= 6]
    if [int(record["strip"]) for record in selected] != [6, 7, 8, 9]:
        raise AssertionError("expected preregistered closest parents for strips 6--9")

    records: list[dict[str, Any]] = []
    for parent_record in selected:
        strip = int(parent_record["strip"])
        nodes = rational_nodes(RATIONAL_T_NODES_BY_STRIP[strip])
        cell = parent_record["source_cell"]
        refinement = refine_parent(
            float(cell["q0"]),
            float(cell["q1"]),
            float(cell["theta0"]),
            float(cell["theta1"]),
            configuration,
            nodes,
            arguments.max_q_depth,
        )
        refinement.update(
            {
                "strip": strip,
                "selection": "reviewed_closest_prior_ceiling_parent",
                "source_cell": {
                    name: float(cell[name])
                    for name in ("q0", "q1", "theta0", "theta1")
                },
            }
        )
        records.append(refinement)

    certified_parents = sum(int(record["parent_certified"]) for record in records)
    overlap_comparison_count = sum(
        int(leaf.get("valid_chart_overlap_comparison_count", 0))
        for record in records
        for leaf in record["leaves"]
    )
    all_chart_overlaps = all(
        leaf.get("all_node_chart_balls_pairwise_overlap", True)
        for record in records
        for leaf in record["leaves"]
    )
    overlap_statement_vacuous = overlap_comparison_count == 0
    payload = {
        "result": (
            "PASS_INVARIANT_SCALAR_CHARACTERISTIC_PILOT_ALL_FOUR_PARENTS"
            if certified_parents == 4 and all_chart_overlaps
            else "PARTIAL_INVARIANT_SCALAR_CHARACTERISTIC_PILOT"
        ),
        "scope": (
            "One preregistered closest parent from each of residual strips 6--9; "
            f"q bisection through frozen depth {arguments.max_q_depth}; no atlas run."
        ),
        "exact_scalar_descent": {
            "variable": "c=cos(theta)=1-2u",
            "half_angle_laurent_variable": "z=exp(i theta/2)",
            "wilson_formula": "U(theta)=z P_plus + z^(-1) P_minus",
            "rank_P_plus_and_P_minus_per_three_flavour_copy": 3,
            "long_wilson_copy_count": 2,
            "khat_laurent_positive_rank_upper": 12,
            "khat_laurent_negative_rank_upper": 12,
            "rank_reason": (
                "In Khat, all angle-dependent upper occurrences [Nhat^T;Dhat^T] "
                "share six long-sector columns, while all lower occurrences "
                "[Nhat,Dhat] share six long-sector rows.  Each Laurent side "
                "therefore has rank at most 6+6=12."
            ),
            "determinant_laurent_exponents": [-12, 12],
            "reflection_identity": "det Khat(-theta)=det Khat(theta)",
            "two_pi_identity": "det Khat(theta+2pi)=det Khat(theta)",
            "transition_determinant_multipliers": 1,
            "parity_consequence": "only equal +/- even Laurent powers z^(2k) remain",
            "frozen_polynomial_degree_in_c": FROZEN_C_DEGREE,
            "degree_meaning": (
                "exact structural degree cap used by the certificate, derived from "
                "Wilson rank and symmetry rather than inferred from sampled values"
            ),
            "known_positive_native_multiplier_removed": "det(E)^(-4)>0",
            "ordinary_schur_matrix_u_descent_required": False,
            "executable_structural_assertions": structural_assertions,
        },
        "interpolation": {
            "node_rule": (
                "seven frozen local rational Pythagorean Wilson nodes per strip, "
                "selected only from the source-cell angle and never determinant values"
            ),
            "nodes_by_strip": {
                str(strip): [
                    {name: str(node[name]) for name in ("t", "x", "y", "c")}
                    for node in rational_nodes(t_nodes)
                ]
                for strip, t_nodes in RATIONAL_T_NODES_BY_STRIP.items()
            },
            "vandermonde_inverse_is_exact_fraction_arithmetic": True,
            "coefficient_or_curve_fit": False,
        },
        "pilot": {
            "parents_tested": 4,
            "parents_certified": certified_parents,
            "all_valid_chart_scalar_balls_pairwise_overlap": all_chart_overlaps,
            "valid_chart_overlap_comparison_count": overlap_comparison_count,
            "overlap_statement_vacuous": overlap_statement_vacuous,
            "maximum_q_bisection_depth": arguments.max_q_depth,
            "records": records,
        },
        "degree_diagnostic": degree_diagnostic(configuration),
        "interpretation": {
            "proved_if_parent_certified": (
                "The invariant scalar det(Khat), hence the native neutral determinant "
                "because det(E)^(-4) is positive, excludes zero throughout that "
                "entire listed q-theta parent."
            ),
            "not_proved": (
                "Unresolved leaves are not physical zeros.  This pilot is not a full "
                "neutral compact-domain theorem, does not alter the no-fit card, and "
                "does not address Minkowski residues or the eta/Pfaffian phase."
            ),
        },
        "proof_hygiene": {
            "parent_certification_distinguished_from_leaf_diagnostics": True,
            "no_threshold_change": True,
            "no_coefficient_change": True,
            "no_zero_overstatement": True,
            "no_full_atlas": True,
            "projective_base_hash_pinned": True,
        },
        "hashes": {
            "certificate": sha256(Path(__file__).resolve()),
            "reviewed_projective_certificate": actual_projective_hashes["certificate"],
            "reviewed_projective_result": actual_projective_hashes["result"],
            "reviewed_u_obstruction_certificate": actual_obstruction_hashes["certificate"],
            "reviewed_u_obstruction_result": actual_obstruction_hashes["result"],
            "reviewed_u_obstruction_audit": actual_obstruction_hashes["audit"],
            "card": sha256(projective.CARD_PATH),
            "interval_core_source": sha256(projective.INTERVAL_CORE_PATH),
            "neutral_engine_source": sha256(projective.NEUTRAL_PATH),
            "parent_engine_source": sha256(projective.PARENT_PATH),
            "rescaled_transfer_source": sha256(projective.RESCALED_PATH),
        },
        "runtime": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "mpmath": mpmath.__version__,
            "mpmath_interval_dps": 50,
        },
    }
    arguments.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(
        json.dumps(
            {
                "result": payload["result"],
                "parents_certified": certified_parents,
                "all_chart_overlaps": all_chart_overlaps,
                "output": str(arguments.output),
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
