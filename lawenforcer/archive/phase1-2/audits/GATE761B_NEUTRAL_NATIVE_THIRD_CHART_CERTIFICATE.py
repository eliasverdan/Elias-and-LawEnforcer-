#!/usr/bin/env python3
"""Pole-free native third-chart continuation of the neutral zero proof.

This noncanonical no-fit certificate consumes *exactly* the residual-cell
atlas written by
``GATE761B_NEUTRAL_COMPACT_COMPLEMENT_SCHUR_CONTINUATION_RESULT.json``.
Those cells lie in nine connected q strips.  No new scan, coefficient,
physical tolerance, or proof tolerance is introduced.

The third chart is the native ``core.chart_free_x_ball`` 24 by 24 block.
Unlike the D- and N-response charts it has no response denominator and hence
no coordinate pole.  A first-order dual-number implementation of that same
native formula supplies analytic interval derivatives in q and theta.  On
each cell, the native value at the midpoint plus the full-cell derivative
range gives a mean-value Taylor enclosure.  That enclosure is tested first
by a full Rump inverse and then by deterministic complete-pivot block-Schur
splits.  Every accepted cell is therefore covered by outward interval
arithmetic; point sampling is used only for formula diagnostics.

If the explicit work budget does not close the atlas, every remaining leaf
is persisted together with native midpoint singular-value diagnostics and
the best rigorous Rump obstruction.  Failure never counts as evidence of a
zero.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
import hashlib
import heapq
import importlib.util
import json
import math
from pathlib import Path
import sys
import time
from typing import Any

import numpy as np


AUDIT_DIR = Path(__file__).resolve().parent
REPO_ROOT = AUDIT_DIR.parent
LOCAL_DEPS = REPO_ROOT / "tmp" / "gate761a_interval_deps"
if LOCAL_DEPS.exists():
    sys.path.insert(0, str(LOCAL_DEPS))

CORE_PATH = AUDIT_DIR / "GATE761A_NEUTRAL_24X24_INTERVAL_CERTIFICATE.py"
DUAL_PATH = AUDIT_DIR / "GATE761A_NEUTRAL_RESCALED_INTERVAL_CONTINUATION.py"
NEUTRAL_PATH = AUDIT_DIR / "GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py"
PARENT_PATH = AUDIT_DIR / "GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py"
CARD_PATH = AUDIT_DIR / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
INPUT_PATH = (
    AUDIT_DIR
    / "GATE761B_NEUTRAL_COMPACT_COMPLEMENT_SCHUR_CONTINUATION_RESULT.json"
)
OUTPUT_PATH = AUDIT_DIR / "GATE761B_NEUTRAL_NATIVE_THIRD_CHART_RESULT.json"


def load_module(name: str, path: Path) -> Any:
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


core = load_module("gate761b_native_third_core", CORE_PATH)
dual = load_module("gate761b_native_third_dual", DUAL_PATH)
Ball = core.Ball
Box = core.Box
Dual = dual.Dual

_WORKER_CONFIGURATION: dict[str, Any] | None = None


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest().upper()


def load_json(path: Path) -> dict[str, Any]:
    with path.open("r", encoding="utf-8") as handle:
        return json.load(handle)


@dataclass(frozen=True)
class AtlasCell:
    q0: float
    q1: float
    theta0: float
    theta1: float
    area_fraction: float
    continuation_depth: int
    inherited_depth: int
    source: str

    def box(self) -> Box:
        return Box(self.q0, self.q1, self.theta0, self.theta1, 0)


def finite_or_none(value: float | None) -> float | None:
    if value is None or not math.isfinite(value):
        return None
    return float(value)


def scalar_dual(value: Any, dq: Any | None = None, dt: Any | None = None) -> Dual:
    return dual.scalar_dual(value, dq, dt)


def native_transfer_dual(
    q0: float,
    q1: float,
    masses: np.ndarray,
    length: float,
) -> Dual:
    """The exact unrescaled native transfer with analytic q derivative."""

    q = core.interval_argument(q0, q1)
    length_iv = core.interval_constant(float(length))
    two = core.interval_constant(2.0)
    c_values: list[Dual] = []
    ms_values: list[Dual] = []
    ps_values: list[Dual] = []
    for raw_mass in np.diag(masses).real:
        mass = core.interval_constant(float(raw_mass))
        kappa = core.iv.sqrt(q * q + mass * mass)
        kappa_q = q / kappa
        argument = length_iv * kappa
        argument_q = length_iv * kappa_q
        exponential = core.iv.exp(argument)
        inverse_exponential = core.iv.exp(-argument)
        hyperbolic_sine = (exponential - inverse_exponential) / two
        hyperbolic_cosine = (exponential + inverse_exponential) / two
        hyperbolic_sine_q = hyperbolic_cosine * argument_q
        hyperbolic_cosine_q = hyperbolic_sine * argument_q
        sine_over_kappa = hyperbolic_sine / kappa
        sine_over_kappa_q = (
            hyperbolic_sine_q / kappa
            - hyperbolic_sine * kappa_q / (kappa * kappa)
        )
        c_values.append(scalar_dual(hyperbolic_cosine, hyperbolic_cosine_q))
        ms_values.append(
            scalar_dual(mass * sine_over_kappa, mass * sine_over_kappa_q)
        )
        ps_values.append(
            scalar_dual(
                q * sine_over_kappa,
                sine_over_kappa + q * sine_over_kappa_q,
            )
        )

    c_matrix = dual.dual_diagonal_from_scalars(c_values)
    ms_matrix = dual.dual_diagonal_from_scalars(ms_values)
    ps_matrix = dual.dual_diagonal_from_scalars(ps_values)
    return dual.dual_block(
        [
            [dual.dual_add(c_matrix, ms_matrix), ps_matrix],
            [ps_matrix, dual.dual_subtract(c_matrix, ms_matrix)],
        ]
    )


def native_high_nd_dual(box_value: Box, configuration: dict[str, Any]) -> tuple[Dual, Dual]:
    pieces_n: list[Dual] = []
    pieces_d: list[Dual] = []
    for species, chirality, far_key in (
        ("Psi_L", "L", "Z_short_PsiL"),
        ("Psi_R", "R", "Z_short_PsiR"),
    ):
        raw = native_transfer_dual(
            box_value.q0,
            box_value.q1,
            configuration[f"M_{species}"],
            configuration["short_length"],
        )
        if chirality == "L":
            p_junction = dual.dual_left_polarization(-1)
            p_far = dual.dual_left_polarization(+1)
        else:
            p_junction = dual.dual_right_polarization(-1)
            p_far = dual.dual_right_polarization(+1)
        polarized = dual.dual_matmul(
            dual.dual_matmul(p_far, raw),
            dual.dual_conjugate(dual.dual_transpose(p_junction)),
        )
        n_matrix, d_matrix = dual.nd_from_polarized_dual(
            polarized,
            box_value.q0,
            box_value.q1,
            configuration[far_key],
        )
        pieces_n.append(n_matrix)
        pieces_d.append(d_matrix)
    return dual.dual_block_diagonal(*pieces_n), dual.dual_block_diagonal(*pieces_d)


def native_long_nd_dual(box_value: Box, configuration: dict[str, Any]) -> tuple[Dual, Dual]:
    transfer = native_transfer_dual(
        box_value.q0,
        box_value.q1,
        configuration["M_Lm"],
        configuration["long_length"],
    )
    a = dual.dual_slice(transfer, slice(0, 3), slice(0, 3))
    b = dual.dual_slice(transfer, slice(0, 3), slice(3, None))
    c = dual.dual_slice(transfer, slice(3, None), slice(0, 3))
    d = dual.dual_slice(transfer, slice(3, None), slice(3, None))
    zero = dual.dual_constant(core.zeros(3, 3))
    raw = dual.dual_block(
        [
            [a, zero, b, zero],
            [zero, a, zero, b],
            [c, zero, d, zero],
            [zero, c, zero, d],
        ]
    )
    p_junction, p_far = dual.long_polarizations_dual(
        box_value.t0, box_value.t1
    )
    polarized = dual.dual_matmul(
        dual.dual_matmul(p_far, raw),
        dual.dual_conjugate(dual.dual_transpose(p_junction)),
    )
    far = core.block_diagonal(
        core.point(configuration["Z_long_Lm_2_1"]),
        core.point(configuration["Z_long_Lm_1_2"]),
    )
    return dual.nd_from_polarized_dual(
        polarized, box_value.q0, box_value.q1, far.c
    )


def native_edge_nd_dual(box_value: Box, configuration: dict[str, Any]) -> tuple[Dual, Dual]:
    high_n, high_d = native_high_nd_dual(box_value, configuration)
    long_n, long_d = native_long_nd_dual(box_value, configuration)
    return (
        dual.dual_block_diagonal(high_n, long_n),
        dual.dual_block_diagonal(high_d, long_d),
    )


def tight_native_edge_nd_dual(
    box_value: Box, configuration: dict[str, Any]
) -> tuple[Dual, Dual]:
    """Mean-value tighten native N,D before their quadratic use in X.

    This is the native analogue of the successful pre-solve tightening in
    the two response charts.  The analytic derivatives remain full-cell
    enclosures; only the value components are replaced by rigorously tighter
    midpoint/derivative mean-value balls.
    """

    midpoint_q = 0.5 * box_value.q0 + 0.5 * box_value.q1
    midpoint_t = 0.5 * box_value.t0 + 0.5 * box_value.t1
    midpoint_box = Box(midpoint_q, midpoint_q, midpoint_t, midpoint_t, 0)
    midpoint_n, midpoint_d = core.edge_nd_ball(midpoint_box, configuration)
    full_n, full_d = native_edge_nd_dual(box_value, configuration)
    return (
        Dual(
            mean_value_ball(midpoint_n, full_n, box_value),
            full_n.dq,
            full_n.dt,
        ),
        Dual(
            mean_value_ball(midpoint_d, full_d, box_value),
            full_d.dq,
            full_d.dt,
        ),
    )


def native_chart_free_x_dual(box_value: Box, configuration: dict[str, Any]) -> Dual:
    """Dual-number transcription of ``core.chart_free_x_ball``."""

    n_matrix, d_matrix = tight_native_edge_nd_dual(box_value, configuration)
    d_transpose = dual.dual_transpose(d_matrix)

    p_np = np.zeros((12, 12), dtype=complex)
    p_np[3:9, 3:9] = np.eye(6, dtype=complex)
    q_np = np.eye(12, dtype=complex) - p_np
    p = dual.dual_constant(core.point(p_np))
    q = dual.dual_constant(core.point(q_np))

    pdtp = dual.dual_matmul(dual.dual_matmul(p, d_transpose), p)
    pdtq = dual.dual_matmul(dual.dual_matmul(p, d_transpose), q)
    qdtp = dual.dual_matmul(dual.dual_matmul(q, d_transpose), p)
    qdtq = dual.dual_matmul(dual.dual_matmul(q, d_transpose), q)
    r11 = dual.dual_add(q, pdtp)
    r12 = pdtq
    r21 = qdtp
    r22 = dual.dual_add(p, qdtq)
    r_first = dual.dual_block([[r11, r12], [r21, r22]])
    r_second = dual.dual_block(
        [[r11, dual.dual_negate(r12)], [dual.dual_negate(r21), r22]]
    )
    s_first = dual.dual_block([[q, p], [p, q]])
    s_second = dual.dual_block(
        [[q, dual.dual_negate(p)], [dual.dual_negate(p), q]]
    )

    q_dual = Dual(
        core.real_box_ball(box_value.q0, box_value.q1),
        dual.scalar_interval(core.interval_constant(1.0)),
        dual.scalar_interval(core.interval_constant(0.0)),
    )
    kinetic = dual.dual_scalar_multiply(
        q_dual,
        dual.dual_constant(core.point(core.local_kinetic_base(configuration))),
    )
    mass = dual.dual_constant(core.point(core.local_mass(configuration)))
    x_junction = dual.dual_block(
        [
            [mass, dual.dual_negate(dual.dual_transpose(kinetic))],
            [kinetic, dual.dual_conjugate(mass)],
        ]
    )
    zero12 = dual.dual_constant(core.zeros(12, 12))
    bulk_untransformed = dual.dual_block(
        [
            [zero12, dual.dual_transpose(n_matrix)],
            [dual.dual_negate(n_matrix), zero12],
        ]
    )
    bulk = dual.dual_matmul(
        dual.dual_matmul(dual.dual_transpose(s_first), bulk_untransformed),
        s_second,
    )
    local_cap = dual.dual_matmul(
        dual.dual_matmul(dual.dual_transpose(r_first), x_junction), r_second
    )
    return dual.dual_add(bulk, local_cap)


def mean_value_ball(midpoint: Ball, full: Dual, box_value: Box) -> Ball:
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
    gamma_argument = 16.0 * core.UNIT_ROUNDOFF
    gamma = gamma_argument / (1.0 - gamma_argument)
    return Ball(midpoint.c, core._inflate((1.0 + gamma) * radius))


def edge_exponent_inverse_dual(
    box_value: Box,
    configuration: dict[str, Any],
    power: float,
) -> Dual:
    """Return ``diag(exp(-power*a_i(q)))`` in native edge order.

    Here ``a_i=L sqrt(q^2+m_i^2)`` is the exact positive transfer exponent.
    The native transfer factorizes as ``T=T_hat diag(exp(a_i),exp(a_i))``;
    after the frozen polarizations this gives ``N=N_hat E`` and ``D=D_hat E``
    with the twelve-entry edge factor assembled below.  Hence these positive
    exponentials are analytic and never introduce a coordinate pole.
    """

    q = core.interval_argument(box_value.q0, box_value.q1)
    power_iv = core.interval_constant(float(power))
    values: list[Dual] = []
    edge_specs = (
        (configuration["M_Psi_L"], configuration["short_length"], 1),
        (configuration["M_Psi_R"], configuration["short_length"], 1),
        (configuration["M_Lm"], configuration["long_length"], 2),
    )
    for masses, length, repeats in edge_specs:
        length_iv = core.interval_constant(float(length))
        for _ in range(repeats):
            for raw_mass in np.diag(masses).real:
                mass = core.interval_constant(float(raw_mass))
                kappa = core.iv.sqrt(q * q + mass * mass)
                kappa_q = q / kappa
                exponent = length_iv * kappa
                exponent_q = length_iv * kappa_q
                value = core.iv.exp(-power_iv * exponent)
                derivative_q = -power_iv * exponent_q * value
                values.append(scalar_dual(value, derivative_q))
    if len(values) != 12:
        raise AssertionError("native edge exponent ledger must have rank twelve")
    return dual.dual_diagonal_from_scalars(values)


def scaling_dual(
    box_value: Box,
    configuration: dict[str, Any],
    mode: str,
) -> Dual:
    identity12 = dual.dual_constant(core.identity(12))
    zero12 = dual.dual_constant(core.zeros(12, 12))
    if mode == "native_unscaled":
        return dual.dual_constant(core.identity(24))
    if mode == "bulk_exact_transfer_factor":
        # For B=[[0,N^T],[-N,0]], N=N_hat E, the congruence
        # diag(E^-1,I) B diag(E^-1,I) removes E exactly from both wings.
        inverse = edge_exponent_inverse_dual(box_value, configuration, 1.0)
        return dual.dual_block([[inverse, zero12], [zero12, identity12]])
    if mode == "symmetric_single_transfer_factor":
        # The same one-transfer cancellation shared evenly by both Nambu
        # halves.  This is a fixed analytic alternative, not a fitted power.
        inverse_half = edge_exponent_inverse_dual(
            box_value, configuration, 0.5
        )
        return dual.dual_block(
            [[inverse_half, zero12], [zero12, inverse_half]]
        )
    if mode == "cap_structural_transfer_factor":
        # D^T=E D_hat^T and E commutes with the frozen diagonal P,Q.  Thus
        # each native real-map factor has the exact form
        #   R = diag(Q+P E, P+Q E) R_hat.
        # The following positive diagonal is precisely the inverse of that
        # exposed transfer grading.  It targets the quadratic local-cap term
        # without ever inverting D, N, R_hat, or the physical matching block.
        inverse = edge_exponent_inverse_dual(box_value, configuration, 1.0)
        p_np = np.zeros((12, 12), dtype=complex)
        p_np[3:9, 3:9] = np.eye(6, dtype=complex)
        q_np = np.eye(12, dtype=complex) - p_np
        p = dual.dual_constant(core.point(p_np))
        q = dual.dual_constant(core.point(q_np))
        first = dual.dual_add(q, dual.dual_matmul(p, inverse))
        second = dual.dual_add(p, dual.dual_matmul(q, inverse))
        return dual.dual_block([[first, zero12], [zero12, second]])
    raise ValueError(f"unknown native scaling mode {mode}")


NATIVE_SCALING_MODES = (
    "native_unscaled",
    "cap_structural_transfer_factor",
)


def scaled_native_x_dual(
    box_value: Box,
    configuration: dict[str, Any],
    mode: str,
) -> Dual:
    native = native_chart_free_x_dual(box_value, configuration)
    scaling = scaling_dual(box_value, configuration, mode)
    return dual.dual_matmul(dual.dual_matmul(scaling, native), scaling)


def native_taylor_enclosure(
    box_value: Box,
    configuration: dict[str, Any],
    mode: str = "native_unscaled",
) -> Ball:
    midpoint_q = 0.5 * box_value.q0 + 0.5 * box_value.q1
    midpoint_t = 0.5 * box_value.t0 + 0.5 * box_value.t1
    midpoint_box = Box(midpoint_q, midpoint_q, midpoint_t, midpoint_t, 0)
    midpoint = core.chart_free_x_ball(midpoint_box, configuration)
    midpoint_scaling = scaling_dual(midpoint_box, configuration, mode).v
    midpoint = core.matmul(core.matmul(midpoint_scaling, midpoint), midpoint_scaling)
    derivatives = scaled_native_x_dual(box_value, configuration, mode)
    return mean_value_ball(midpoint, derivatives, box_value)


def sliced(value: Ball, rows: list[int], columns: list[int]) -> Ball:
    index = np.ix_(rows, columns)
    return Ball(value.c[index], value.r[index])


def positive_solve(denominator: Ball, numerator: Ball) -> tuple[Ball | None, float]:
    return core.solve_left_ball(denominator, core.negate(numerator))


def block_schur(
    value: Ball,
    pivot_rows: list[int],
    pivot_columns: list[int],
) -> tuple[Ball | None, float]:
    all_indices = list(range(value.c.shape[0]))
    row_set = set(pivot_rows)
    column_set = set(pivot_columns)
    residual_rows = [index for index in all_indices if index not in row_set]
    residual_columns = [index for index in all_indices if index not in column_set]
    hh = sliced(value, pivot_rows, pivot_columns)
    hl = sliced(value, pivot_rows, residual_columns)
    lh = sliced(value, residual_rows, pivot_columns)
    ll = sliced(value, residual_rows, residual_columns)
    solved, pivot_rho = positive_solve(hh, hl)
    if solved is None:
        return None, pivot_rho
    return core.subtract(ll, core.matmul(lh, solved)), pivot_rho


def complete_pivot_order(matrix: np.ndarray) -> tuple[list[int], list[int]]:
    """Deterministic complete-pivot LU ordering; chart selection only."""

    work = np.asarray(matrix, dtype=complex).copy()
    rows = list(range(work.shape[0]))
    columns = list(range(work.shape[1]))
    for step in range(work.shape[0]):
        trailing = np.abs(work[step:, step:])
        flat = int(np.argmax(trailing))
        local_row, local_column = np.unravel_index(flat, trailing.shape)
        row = step + int(local_row)
        column = step + int(local_column)
        if row != step:
            work[[step, row], :] = work[[row, step], :]
            rows[step], rows[row] = rows[row], rows[step]
        if column != step:
            work[:, [step, column]] = work[:, [column, step]]
            columns[step], columns[column] = columns[column], columns[step]
        pivot = work[step, step]
        if abs(pivot) <= 1.0e-15:
            break
        if step + 1 < work.shape[0]:
            multipliers = work[step + 1 :, step] / pivot
            work[step + 1 :, step + 1 :] -= np.outer(
                multipliers, work[step, step + 1 :]
            )
            work[step + 1 :, step] = multipliers
    return rows, columns


def normalized_score(pivot_rho: float | None, schur_rho: float | None) -> float:
    reached: list[float] = []
    if pivot_rho is not None and math.isfinite(pivot_rho):
        reached.append(pivot_rho / 0.90)
    if schur_rho is not None and math.isfinite(schur_rho):
        reached.append(schur_rho / core.RUMP_CEILING)
    return max(reached) if reached else math.inf


def certify_enclosure(enclosure: Ball) -> dict[str, Any]:
    full_rho, full_condition, full_relative_margin = core.rump_bound(enclosure)
    if full_rho < core.RUMP_CEILING:
        return {
            "certified": True,
            "chart": "native_full_24",
            "pivot_rho": None,
            "schur_rho": float(full_rho),
            "midpoint_condition_infinity": float(full_condition),
            "midpoint_relative_singular_margin": float(full_relative_margin),
        }

    order_rows, order_columns = complete_pivot_order(enclosure.c)
    attempts: list[dict[str, Any]] = [
        {
            "chart": "native_full_24",
            "pivot_rho": None,
            "schur_rho": finite_or_none(full_rho),
            "midpoint_condition_infinity": finite_or_none(full_condition),
            "midpoint_relative_singular_margin": finite_or_none(
                full_relative_margin
            ),
            "score": finite_or_none(full_rho / core.RUMP_CEILING),
        }
    ]
    for rank in (18, 12, 6):
        rows = sorted(order_rows[:rank])
        columns = sorted(order_columns[:rank])
        schur, pivot_rho = block_schur(enclosure, rows, columns)
        if schur is None:
            attempts.append(
                {
                    "chart": f"native_complete_pivot_{rank}_plus_{24-rank}",
                    "pivot_rho": finite_or_none(pivot_rho),
                    "schur_rho": None,
                    "score": finite_or_none(normalized_score(pivot_rho, None)),
                }
            )
            continue
        schur_rho, condition, relative_margin = core.rump_bound(schur)
        attempts.append(
            {
                "chart": f"native_complete_pivot_{rank}_plus_{24-rank}",
                "pivot_rho": finite_or_none(pivot_rho),
                "schur_rho": finite_or_none(schur_rho),
                "midpoint_condition_infinity": finite_or_none(condition),
                "midpoint_relative_singular_margin": finite_or_none(
                    relative_margin
                ),
                "score": finite_or_none(normalized_score(pivot_rho, schur_rho)),
            }
        )
        if pivot_rho < 0.90 and schur_rho < core.RUMP_CEILING:
            return {
                "certified": True,
                "chart": f"native_complete_pivot_{rank}_plus_{24-rank}",
                "pivot_rho": float(pivot_rho),
                "schur_rho": float(schur_rho),
                "midpoint_condition_infinity": float(condition),
                "midpoint_relative_singular_margin": float(relative_margin),
            }

    finite_attempts = [entry for entry in attempts if entry["score"] is not None]
    best = min(
        finite_attempts if finite_attempts else attempts,
        key=lambda entry: (
            math.inf if entry.get("score") is None else float(entry["score"])
        ),
    )
    return {"certified": False, "best_attempt": best}


def certify_cell(cell: AtlasCell, configuration: dict[str, Any]) -> dict[str, Any]:
    failures: list[dict[str, Any]] = []
    for mode in NATIVE_SCALING_MODES:
        enclosure = native_taylor_enclosure(cell.box(), configuration, mode)
        result = certify_enclosure(enclosure)
        if result["certified"]:
            result["scaling"] = mode
            result["chart"] = f"{mode}__{result['chart']}"
            return result
        best = dict(result["best_attempt"])
        best["scaling"] = mode
        best["chart"] = f"{mode}__{best['chart']}"
        failures.append({"certified": False, "best_attempt": best})
    finite_failures = [
        result
        for result in failures
        if result["best_attempt"].get("score") is not None
    ]
    return min(
        finite_failures if finite_failures else failures,
        key=lambda result: (
            math.inf
            if result["best_attempt"].get("score") is None
            else float(result["best_attempt"]["score"])
        ),
    )


def initialize_worker() -> None:
    global _WORKER_CONFIGURATION
    core.iv.dps = 50
    dual.iv.dps = 50
    neutral = load_module(
        f"gate761b_native_worker_neutral_{id(object())}", NEUTRAL_PATH
    )
    parent = load_module(
        f"gate761b_native_worker_parent_{id(object())}", PARENT_PATH
    )
    with CARD_PATH.open("r", encoding="utf-8") as handle:
        card = json.load(handle)
    _WORKER_CONFIGURATION = neutral.load_configuration(card, parent)


def worker_certify(cell: AtlasCell) -> dict[str, Any]:
    if _WORKER_CONFIGURATION is None:
        raise RuntimeError("worker configuration was not initialized")
    return certify_cell(cell, _WORKER_CONFIGURATION)


def input_cells(payload: dict[str, Any]) -> list[AtlasCell]:
    continuation = payload["continuation"]
    if int(continuation["remaining_unresolved_cells"]["bridge"]) != 0:
        raise AssertionError("the input bridge complement must already be closed")
    entries = continuation["unresolved_cells"]
    cells: list[AtlasCell] = []
    for entry in entries:
        if entry["domain"] != "compact":
            raise AssertionError("unexpected noncompact residual cell")
        cells.append(
            AtlasCell(
                float(entry["q0"]),
                float(entry["q1"]),
                float(entry["theta0"]),
                float(entry["theta1"]),
                float(entry["area_fraction_within_domain"]),
                int(entry["continuation_depth"]),
                int(entry["inherited_depth"]),
                str(entry["source"]),
            )
        )
    expected = int(continuation["remaining_unresolved_cells"]["compact"])
    if len(cells) != expected:
        raise AssertionError("residual-cell count disagrees with input ledger")
    expected_area = float(
        continuation["remaining_unresolved_area_fraction_within_domain"][
            "compact"
        ]
    )
    actual_area = sum(cell.area_fraction for cell in cells)
    if abs(actual_area - expected_area) > 5.0e-15:
        raise AssertionError("residual-cell area disagrees with input ledger")
    return cells


def connected_q_strips(cells: list[AtlasCell]) -> list[tuple[float, float]]:
    intervals = sorted(set((cell.q0, cell.q1) for cell in cells))
    strips: list[list[float]] = []
    for q0, q1 in intervals:
        if not strips or q0 > strips[-1][1] + 8.0 * np.spacing(strips[-1][1]):
            strips.append([q0, q1])
        else:
            strips[-1][1] = max(strips[-1][1], q1)
    return [(float(q0), float(q1)) for q0, q1 in strips]


def split_cell(cell: AtlasCell) -> tuple[AtlasCell, AtlasCell]:
    q_span = (cell.q1 - cell.q0) / (8.0 - 0.03)
    theta_span = (cell.theta1 - cell.theta0) / math.pi
    if q_span >= theta_span:
        middle = 0.5 * cell.q0 + 0.5 * cell.q1
        geometries = (
            (cell.q0, middle, cell.theta0, cell.theta1),
            (middle, cell.q1, cell.theta0, cell.theta1),
        )
    else:
        middle = 0.5 * cell.theta0 + 0.5 * cell.theta1
        geometries = (
            (cell.q0, cell.q1, cell.theta0, middle),
            (cell.q0, cell.q1, middle, cell.theta1),
        )
    return tuple(
        AtlasCell(
            q0,
            q1,
            theta0,
            theta1,
            0.5 * cell.area_fraction,
            cell.continuation_depth + 1,
            cell.inherited_depth,
            cell.source,
        )
        for q0, q1, theta0, theta1 in geometries
    )  # type: ignore[return-value]


def unresolved_record(
    cell: AtlasCell, result: dict[str, Any], reason: str
) -> dict[str, Any]:
    best = result["best_attempt"]
    midpoint = core.chart_free_x_ball(
        Box(
            0.5 * cell.q0 + 0.5 * cell.q1,
            0.5 * cell.q0 + 0.5 * cell.q1,
            0.5 * cell.theta0 + 0.5 * cell.theta1,
            0.5 * cell.theta0 + 0.5 * cell.theta1,
            0,
        ),
        _WORKER_CONFIGURATION_FOR_DIAGNOSTICS,
    )
    singular_values = np.linalg.svd(midpoint.c, compute_uv=False)
    return {
        "q0": cell.q0,
        "q1": cell.q1,
        "theta0": cell.theta0,
        "theta1": cell.theta1,
        "area_fraction_within_compact_domain": cell.area_fraction,
        "continuation_depth": cell.continuation_depth,
        "inherited_depth": cell.inherited_depth,
        "source": cell.source,
        "stop_reason": reason,
        "best_chart": best["chart"],
        "best_pivot_rho": best.get("pivot_rho"),
        "best_schur_rho": best.get("schur_rho"),
        "best_joint_normalized_score": best.get("score"),
        "native_midpoint_sigma_min": float(singular_values[-1]),
        "native_midpoint_sigma_max": float(singular_values[0]),
        "native_midpoint_relative_singular_margin": float(
            singular_values[-1] / singular_values[0]
        ),
    }


# Set by ``continue_atlas`` in the main process only.  It is deliberately not
# used by workers and only supplies midpoint diagnostics for final residuals.
_WORKER_CONFIGURATION_FOR_DIAGNOSTICS: dict[str, Any]


def continue_atlas(
    cells: list[AtlasCell],
    configuration: dict[str, Any],
    *,
    max_depth: int,
    max_boxes: int,
    workers: int,
    batch_factor: int,
    progress_every: int,
) -> dict[str, Any]:
    global _WORKER_CONFIGURATION_FOR_DIAGNOSTICS
    _WORKER_CONFIGURATION_FOR_DIAGNOSTICS = configuration
    if max_boxes < len(cells):
        raise ValueError(
            f"max-boxes={max_boxes} must be at least the {len(cells)} input cells"
        )
    queue: list[tuple[float, int, AtlasCell]] = []
    serial = 0
    for cell in cells:
        heapq.heappush(queue, (-cell.area_fraction, serial, cell))
        serial += 1

    started = time.perf_counter()
    evaluated = 0
    accepted_count = 0
    accepted_area = 0.0
    accepted_by_chart: dict[str, int] = {}
    maximum_accepted_pivot_rho: dict[str, float] = {}
    maximum_accepted_schur_rho: dict[str, float] = {}
    unresolved: list[dict[str, Any]] = []

    executor = (
        ProcessPoolExecutor(max_workers=workers, initializer=initialize_worker)
        if workers > 1
        else None
    )
    try:
        while queue:
            batch_size = min(len(queue), max(1, workers * batch_factor))
            batch: list[AtlasCell] = []
            for _ in range(batch_size):
                _, _, cell = heapq.heappop(queue)
                batch.append(cell)
            if executor is None:
                results = [certify_cell(cell, configuration) for cell in batch]
            else:
                results = list(executor.map(worker_certify, batch, chunksize=1))

            for batch_index, (cell, result) in enumerate(zip(batch, results)):
                evaluated += 1
                if result["certified"]:
                    accepted_count += 1
                    accepted_area += cell.area_fraction
                    chart = str(result["chart"])
                    accepted_by_chart[chart] = accepted_by_chart.get(chart, 0) + 1
                    if result["pivot_rho"] is not None:
                        maximum_accepted_pivot_rho[chart] = max(
                            maximum_accepted_pivot_rho.get(chart, 0.0),
                            float(result["pivot_rho"]),
                        )
                    maximum_accepted_schur_rho[chart] = max(
                        maximum_accepted_schur_rho.get(chart, 0.0),
                        float(result["schur_rho"]),
                    )
                    continue

                batch_remaining = len(batch) - batch_index - 1
                safe_to_split = (
                    evaluated + len(queue) + batch_remaining + 2 <= max_boxes
                )
                if cell.continuation_depth >= max_depth:
                    unresolved.append(unresolved_record(cell, result, "max_depth"))
                elif not safe_to_split:
                    unresolved.append(
                        unresolved_record(
                            cell, result, "evaluation_budget_no_safe_split"
                        )
                    )
                else:
                    left, right = split_cell(cell)
                    for child in (left, right):
                        heapq.heappush(queue, (-child.area_fraction, serial, child))
                        serial += 1

            if progress_every and (
                evaluated // progress_every
                != (evaluated - len(batch)) // progress_every
            ):
                print(
                    f"progress evaluated={evaluated} queue={len(queue)} "
                    f"accepted={accepted_count} unresolved={len(unresolved)} "
                    f"elapsed_s={time.perf_counter()-started:.1f}",
                    flush=True,
                )
    finally:
        if executor is not None:
            executor.shutdown(wait=True, cancel_futures=False)

    unresolved_area = sum(
        float(entry["area_fraction_within_compact_domain"])
        for entry in unresolved
    )
    return {
        "input_cells": len(cells),
        "input_area_fraction_within_compact_domain": sum(
            cell.area_fraction for cell in cells
        ),
        "evaluated_cells": evaluated,
        "max_boxes": max_boxes,
        "maximum_continuation_depth": max_depth,
        "workers": workers,
        "batch_factor": batch_factor,
        "accepted_leaf_cells": accepted_count,
        "accepted_area_fraction_within_compact_domain": accepted_area,
        "accepted_by_chart": accepted_by_chart,
        "maximum_accepted_pivot_rho_by_chart": maximum_accepted_pivot_rho,
        "maximum_accepted_schur_rho_by_chart": maximum_accepted_schur_rho,
        "remaining_unresolved_cells": len(unresolved),
        "remaining_unresolved_area_fraction_within_compact_domain": unresolved_area,
        "elapsed_seconds": time.perf_counter() - started,
        "unresolved_cells": unresolved,
    }


def formula_validation(
    neutral: Any,
    parent: Any,
    configuration: dict[str, Any],
    cells: list[AtlasCell],
) -> dict[str, Any]:
    # Diagnostics select fixed points only; they are not used to prove cells.
    indices = sorted(set((0, len(cells) // 4, len(cells) // 2, 3 * len(cells) // 4, len(cells) - 1)))
    probes: list[dict[str, Any]] = []
    maximum_native_dual_value_error = 0.0
    maximum_direct_formula_error = 0.0
    maximum_bipartite_residual = 0.0
    all_contained = True
    for index in indices:
        cell = cells[index]
        q_value = 0.5 * cell.q0 + 0.5 * cell.q1
        theta = 0.5 * cell.theta0 + 0.5 * cell.theta1
        point_box = Box(q_value, q_value, theta, theta, 0)
        native = core.chart_free_x_ball(point_box, configuration)
        native_dual = native_chart_free_x_dual(point_box, configuration).v
        direct, bipartite_residual = core.direct_x(
            q_value, theta, neutral, parent, configuration
        )
        dual_error = np.abs(native_dual.c - native.c)
        direct_error = np.abs(direct - native.c)
        dual_contained = bool(np.all(dual_error <= native_dual.r + native.r))
        direct_contained = bool(np.all(direct_error <= native.r))
        all_contained = all_contained and dual_contained and direct_contained
        maximum_native_dual_value_error = max(
            maximum_native_dual_value_error, float(np.max(dual_error))
        )
        maximum_direct_formula_error = max(
            maximum_direct_formula_error, float(np.max(direct_error))
        )
        maximum_bipartite_residual = max(
            maximum_bipartite_residual, float(bipartite_residual)
        )
        probes.append(
            {
                "q": q_value,
                "theta": theta,
                "native_dual_value_contained": dual_contained,
                "direct_formula_contained": direct_contained,
                "native_dual_value_maximum_absolute_error": float(
                    np.max(dual_error)
                ),
                "direct_formula_maximum_absolute_error": float(
                    np.max(direct_error)
                ),
                "bipartite_residual_infinity": float(bipartite_residual),
            }
        )
    return {
        "probes": probes,
        "all_values_contained": all_contained,
        "maximum_native_dual_value_absolute_error": maximum_native_dual_value_error,
        "maximum_direct_formula_absolute_error": maximum_direct_formula_error,
        "maximum_bipartite_residual_infinity": maximum_bipartite_residual,
        "pass": bool(all_contained and maximum_bipartite_residual <= 1.0e-12),
        "sampling_used_as_proof": False,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--max-depth", type=int, default=12)
    parser.add_argument("--max-boxes", type=int, default=200000)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--batch-factor", type=int, default=4)
    parser.add_argument("--progress-every", type=int, default=1000)
    parser.add_argument("--output", type=Path, default=OUTPUT_PATH)
    parser.add_argument("--summary-only", action="store_true")
    arguments = parser.parse_args()
    if arguments.workers < 1 or arguments.batch_factor < 1:
        raise ValueError("workers and batch-factor must be positive")

    core.iv.dps = 50
    dual.iv.dps = 50
    neutral = load_module("gate761b_native_third_neutral", NEUTRAL_PATH)
    parent = load_module("gate761b_native_third_parent", PARENT_PATH)
    with CARD_PATH.open("r", encoding="utf-8") as handle:
        card = json.load(handle)
    configuration = neutral.load_configuration(card, parent)
    core.corrected_local_ledger(neutral)

    input_payload = load_json(INPUT_PATH)
    cells = input_cells(input_payload)
    strips = connected_q_strips(cells)
    if len(strips) != 9:
        raise AssertionError(f"expected nine residual q strips, found {len(strips)}")
    validation = formula_validation(neutral, parent, configuration, cells)
    if not validation["pass"]:
        raise AssertionError(json.dumps(validation, indent=2))

    continuation = continue_atlas(
        cells,
        configuration,
        max_depth=arguments.max_depth,
        max_boxes=arguments.max_boxes,
        workers=arguments.workers,
        batch_factor=arguments.batch_factor,
        progress_every=arguments.progress_every,
    )
    complete = int(continuation["remaining_unresolved_cells"]) == 0
    input_area = float(continuation["input_area_fraction_within_compact_domain"])
    accepted_area = float(
        continuation["accepted_area_fraction_within_compact_domain"]
    )
    unresolved_area = float(
        continuation["remaining_unresolved_area_fraction_within_compact_domain"]
    )
    prior_compact = float(
        input_payload["domains"]["compact"]["combined_certified_area_fraction"]
    )
    total_compact = prior_compact + accepted_area

    payload = {
        "result": (
            "CERTIFIED-FULL-NEUTRAL-EUCLIDEAN-MAGNITUDE-ZERO-EXCLUSION"
            if complete
            else "PARTIAL-NEUTRAL-NATIVE-THIRD-CHART-CERTIFICATE"
        ),
        "freeze": {
            "card_changes": 0,
            "threshold_changes": 0,
            "coefficient_tuning": 0,
            "canonical_edits": 0,
        },
        "input": {
            "artifact": INPUT_PATH.name,
            "exact_residual_cell_count": len(cells),
            "exact_residual_area_fraction_within_compact_domain": input_area,
            "connected_q_strip_count": len(strips),
            "connected_q_strips": [[q0, q1] for q0, q1 in strips],
        },
        "method": {
            "matrix": "native pole-free core.chart_free_x_ball 24x24 block",
            "enclosure": (
                "native midpoint value plus analytic full-cell first-derivative "
                "mean-value Taylor radius"
            ),
            "primary_test": "full 24x24 Rump inverse",
            "fallback_tests": [
                "deterministic complete-pivot 18+6 Schur",
                "deterministic complete-pivot 12+12 Schur",
                "deterministic complete-pivot 6+18 Schur",
            ],
            "pivot_solve_ceiling": 0.90,
            "rump_ceiling": core.RUMP_CEILING,
            "midpoint_role": "preconditioner and deterministic chart selection only",
            "sampling_used_as_proof": False,
        },
        "compact_completion": {
            "prior_certified_area_fraction": prior_compact,
            "native_third_chart_certified_area_fraction": accepted_area,
            "remaining_unresolved_area_fraction": unresolved_area,
            "combined_certified_area_fraction": total_compact,
            "input_atlas_balance_residual": abs(
                accepted_area + unresolved_area - input_area
            ),
            "full_compact_balance_residual": abs(
                total_compact + unresolved_area - 1.0
            ),
            "complete": complete,
        },
        "continuation": continuation,
        "formula_validation": validation,
        "diagnostic_interpretation": {
            "if_incomplete": (
                "Compare native_midpoint_relative_singular_margin with rigorous "
                "Rump scores. Stable midpoint margins with improving subdivision "
                "indicate interval dependency; collapsing midpoint margins indicate "
                "a native near-singular obstruction."
            ),
            "failure_is_zero_evidence": False,
        },
        "theorems": {
            "compact_0p03_to_8_zero_free": complete,
            "full_q_nonnegative_except_origin_zero_free": complete,
            "eta_or_pfaffian_orientation": False,
            "minkowski_poles_or_residues": False,
            "gate_761_reentry_licensed": False,
        },
        "hashes": {
            path.name: sha256(path)
            for path in (
                INPUT_PATH,
                CORE_PATH,
                DUAL_PATH,
                NEUTRAL_PATH,
                PARENT_PATH,
                CARD_PATH,
                Path(__file__).resolve(),
            )
        },
    }
    rendered = json.dumps(payload, indent=2, sort_keys=True, allow_nan=False)
    arguments.output.write_text(rendered + "\n", encoding="utf-8")
    summary = dict(payload)
    summary["continuation"] = {
        key: value
        for key, value in continuation.items()
        if key != "unresolved_cells"
    }
    print(
        json.dumps(
            summary if arguments.summary_only else payload,
            indent=2,
            sort_keys=True,
            allow_nan=False,
        )
    )
    if not complete:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
