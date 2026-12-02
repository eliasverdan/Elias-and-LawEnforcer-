#!/usr/bin/env python3
"""Two-variable interval factorization of the neutral light Schur block.

This noncanonical no-fit certificate uses the exact heavy/light split of the
corrected native 24 by 24 neutral block.  With q >= 0 and Wilson angle theta,
the six by six light Schur block obeys

    S(q,theta) = q A(q) + theta**2 B(q,theta),

where A and B are integral remainders of dS/dq and d^2S/dtheta^2.  The script
propagates both derivatives through the exact transfer matrices, boundary
polarizations and heavy solve using outward complex-disk arithmetic.  It then
certifies the two complementary scaled cones theta**2/q and q/theta**2 by
Rump's criterion.  No point sampling is used in the proof.
"""

from __future__ import annotations

from dataclasses import dataclass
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


origin = load_module(
    "gate761b_neutral_ir_two_variable_origin",
    AUDIT_DIR / "GATE761B_NEUTRAL_IR_NULLITY_AND_ORDER_CERTIFICATE.py",
)
interval = origin.interval
Ball = interval.Ball
iv = interval.iv

# Direct substitution in the native Wilson real-map formula gives
# X(q,-theta)=E X(q,theta) E for every q.  The light signs are all +1, so the
# heavy Schur complement is even in theta and d_theta S(q,0)=0 exactly.
REFLECTION_SIGNS = np.array(
    [1, 1, 1, -1, 1, 1, 1, 1, 1, -1, -1, -1,
     1, 1, 1, -1, 1, 1, 1, 1, 1, -1, -1, -1],
    dtype=float,
)


@dataclass(frozen=True)
class Jet:
    """Value, q derivative, theta derivative and theta second derivative."""

    v: Ball
    dq: Ball
    dt: Ball
    dtt: Ball


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def zero_like(value: Ball) -> Ball:
    return interval.zeros(*value.c.shape)


def constant(value: Ball) -> Jet:
    # Keep derivative arrays distinct: the diagonal constructor fills them
    # componentwise and must not alias dq, dt and dtt storage.
    return Jet(value, zero_like(value), zero_like(value), zero_like(value))


def add(left: Jet, right: Jet) -> Jet:
    return Jet(
        interval.add(left.v, right.v),
        interval.add(left.dq, right.dq),
        interval.add(left.dt, right.dt),
        interval.add(left.dtt, right.dtt),
    )


def negate(value: Jet) -> Jet:
    return Jet(
        interval.negate(value.v),
        interval.negate(value.dq),
        interval.negate(value.dt),
        interval.negate(value.dtt),
    )


def subtract(left: Jet, right: Jet) -> Jet:
    return add(left, negate(right))


def transpose(value: Jet) -> Jet:
    return Jet(
        interval.transpose(value.v),
        interval.transpose(value.dq),
        interval.transpose(value.dt),
        interval.transpose(value.dtt),
    )


def conjugate(value: Jet) -> Jet:
    return Jet(
        interval.conjugate(value.v),
        interval.conjugate(value.dq),
        interval.conjugate(value.dt),
        interval.conjugate(value.dtt),
    )


def matmul(left: Jet, right: Jet) -> Jet:
    two = interval.point(np.array([[2.0]], dtype=complex))
    return Jet(
        interval.matmul(left.v, right.v),
        interval.add(
            interval.matmul(left.dq, right.v),
            interval.matmul(left.v, right.dq),
        ),
        interval.add(
            interval.matmul(left.dt, right.v),
            interval.matmul(left.v, right.dt),
        ),
        interval.add(
            interval.add(
                interval.matmul(left.dtt, right.v),
                interval.scalar_multiply(
                    two, interval.matmul(left.dt, right.dt)
                ),
            ),
            interval.matmul(left.v, right.dtt),
        ),
    )


def block(rows: list[list[Jet]]) -> Jet:
    return Jet(
        interval.block([[entry.v for entry in row] for row in rows]),
        interval.block([[entry.dq for entry in row] for row in rows]),
        interval.block([[entry.dt for entry in row] for row in rows]),
        interval.block([[entry.dtt for entry in row] for row in rows]),
    )


def block_diagonal(*values: Jet) -> Jet:
    return Jet(
        interval.block_diagonal(*(value.v for value in values)),
        interval.block_diagonal(*(value.dq for value in values)),
        interval.block_diagonal(*(value.dt for value in values)),
        interval.block_diagonal(*(value.dtt for value in values)),
    )


def sliced(value: Jet, rows: slice | list[int], columns: slice | list[int]) -> Jet:
    if isinstance(rows, list) and isinstance(columns, list):
        index = np.ix_(rows, columns)
        return Jet(
            Ball(value.v.c[index], value.v.r[index]),
            Ball(value.dq.c[index], value.dq.r[index]),
            Ball(value.dt.c[index], value.dt.r[index]),
            Ball(value.dtt.c[index], value.dtt.r[index]),
        )
    return Jet(
        Ball(value.v.c[rows, columns], value.v.r[rows, columns]),
        Ball(value.dq.c[rows, columns], value.dq.r[rows, columns]),
        Ball(value.dt.c[rows, columns], value.dt.r[rows, columns]),
        Ball(value.dtt.c[rows, columns], value.dtt.r[rows, columns]),
    )


def scalar_times_identity(value: Jet, dimension: int) -> Jet:
    identity = interval.identity(dimension)
    return Jet(
        interval.scalar_multiply(value.v, identity),
        interval.scalar_multiply(value.dq, identity),
        interval.scalar_multiply(value.dt, identity),
        interval.scalar_multiply(value.dtt, identity),
    )


def scalar_times_constant_matrix(value: Jet, matrix: np.ndarray) -> Jet:
    fixed = interval.point(matrix)
    return Jet(
        interval.scalar_multiply(value.v, fixed),
        interval.scalar_multiply(value.dq, fixed),
        interval.scalar_multiply(value.dt, fixed),
        interval.scalar_multiply(value.dtt, fixed),
    )


def scalar_jet(value: Any, dq: Any = None, dt: Any = None, dtt: Any = None) -> Jet:
    zero = interval.point(np.array([[0.0]], dtype=complex))
    return Jet(
        interval.real_interval_ball(value),
        zero if dq is None else interval.real_interval_ball(dq),
        zero if dt is None else interval.real_interval_ball(dt),
        zero if dtt is None else interval.real_interval_ball(dtt),
    )


def q_jet(q0: float, q1: float) -> Jet:
    return Jet(
        interval.real_box_ball(q0, q1),
        interval.point(np.array([[1.0]], dtype=complex)),
        interval.point(np.array([[0.0]], dtype=complex)),
        interval.point(np.array([[0.0]], dtype=complex)),
    )


def theta_sine_cosine(theta0: float, theta1: float) -> tuple[Jet, Jet]:
    theta = interval.interval_argument(theta0, theta1)
    two = interval.interval_constant(2.0)
    four = interval.interval_constant(4.0)
    half = theta / two
    sine = iv.sin(half)
    cosine = iv.cos(half)
    return (
        scalar_jet(
            sine,
            dt=cosine / two,
            dtt=-sine / four,
        ),
        scalar_jet(
            cosine,
            dt=-sine / two,
            dtt=-cosine / four,
        ),
    )


def transfer_jet(
    q0: float,
    q1: float,
    masses: np.ndarray,
    length: float,
) -> Jet:
    """Transfer matrix and a rigorous first q derivative, including m=0."""

    q = interval.interval_argument(q0, q1)
    ell = interval.interval_constant(float(length))
    two = interval.interval_constant(2.0)
    c_values: list[Jet] = []
    ms_values: list[Jet] = []
    ps_values: list[Jet] = []
    for raw_mass in np.diag(masses).real:
        mass_value = float(raw_mass)
        if mass_value == 0.0:
            argument = ell * q
            exponential = iv.exp(argument)
            inverse_exponential = iv.exp(-argument)
            sine = (exponential - inverse_exponential) / two
            cosine = (exponential + inverse_exponential) / two
            c_values.append(scalar_jet(cosine, dq=ell * sine))
            ms_values.append(
                constant(interval.point(np.array([[0.0]], dtype=complex)))
            )
            ps_values.append(scalar_jet(sine, dq=ell * cosine))
            continue

        mass = interval.interval_constant(mass_value)
        kappa = iv.sqrt(q * q + mass * mass)
        argument = ell * kappa
        exponential = iv.exp(argument)
        inverse_exponential = iv.exp(-argument)
        sine = (exponential - inverse_exponential) / two
        cosine = (exponential + inverse_exponential) / two
        sine_over_kappa = sine / kappa
        df_dq = q * (ell * kappa * cosine - sine) / (kappa * kappa * kappa)
        c_values.append(scalar_jet(cosine, dq=ell * q * sine_over_kappa))
        ms_values.append(scalar_jet(mass * sine_over_kappa, dq=mass * df_dq))
        ps_values.append(scalar_jet(q * sine_over_kappa, dq=sine_over_kappa + q * df_dq))

    def diagonal(values: list[Jet]) -> Jet:
        dimension = len(values)
        result = constant(interval.zeros(dimension, dimension))
        for index, value in enumerate(values):
            for field in ("v", "dq", "dt", "dtt"):
                target = getattr(result, field)
                source = getattr(value, field)
                target.c[index, index] = source.c[0, 0]
                target.r[index, index] = source.r[0, 0]
        return result

    c_matrix = diagonal(c_values)
    ms_matrix = diagonal(ms_values)
    ps_matrix = diagonal(ps_values)
    return block(
        [
            [add(c_matrix, ms_matrix), ps_matrix],
            [ps_matrix, subtract(c_matrix, ms_matrix)],
        ]
    )


def polarized_nd(
    value: Jet,
    q_value: Jet,
    far_kinetic: np.ndarray,
) -> tuple[Jet, Jet]:
    dimension = value.v.c.shape[0] // 2
    t11 = sliced(value, slice(0, dimension), slice(0, dimension))
    t12 = sliced(value, slice(0, dimension), slice(dimension, None))
    t21 = sliced(value, slice(dimension, None), slice(0, dimension))
    t22 = sliced(value, slice(dimension, None), slice(dimension, None))
    qz_matrix = scalar_times_constant_matrix(q_value, far_kinetic)
    return add(matmul(qz_matrix, t11), t21), add(matmul(qz_matrix, t12), t22)


def edge_nd_jet(
    q0: float,
    q1: float,
    theta0: float,
    theta1: float,
    configuration: dict[str, Any],
) -> tuple[Jet, Jet]:
    q_value = q_jet(q0, q1)
    high_n: list[Jet] = []
    high_d: list[Jet] = []
    for species, chirality, far_key in (
        ("Psi_L", "L", "Z_short_PsiL"),
        ("Psi_R", "R", "Z_short_PsiR"),
    ):
        raw = transfer_jet(
            q0,
            q1,
            configuration[f"M_{species}"],
            configuration["short_length"],
        )
        if chirality == "L":
            p_junction = constant(interval.left_polarization(-1))
            p_far = constant(interval.left_polarization(+1))
        else:
            p_junction = constant(interval.right_polarization(-1))
            p_far = constant(interval.right_polarization(+1))
        polarized = matmul(matmul(p_far, raw), conjugate(transpose(p_junction)))
        n_piece, d_piece = polarized_nd(
            polarized, q_value, configuration[far_key]
        )
        high_n.append(n_piece)
        high_d.append(d_piece)

    raw_one = transfer_jet(
        q0,
        q1,
        configuration["M_Lm"],
        configuration["long_length"],
    )
    a = sliced(raw_one, slice(0, 3), slice(0, 3))
    b = sliced(raw_one, slice(0, 3), slice(3, None))
    c = sliced(raw_one, slice(3, None), slice(0, 3))
    d = sliced(raw_one, slice(3, None), slice(3, None))
    zero3 = constant(interval.zeros(3, 3))
    raw_long = block(
        [
            [a, zero3, b, zero3],
            [zero3, a, zero3, b],
            [c, zero3, d, zero3],
            [zero3, c, zero3, d],
        ]
    )
    sine, cosine = theta_sine_cosine(theta0, theta1)
    c_eye = scalar_times_identity(cosine, 3)
    s_eye = scalar_times_identity(sine, 3)
    zero = constant(interval.zeros(3, 3))
    u_kron = block([[c_eye, s_eye], [negate(s_eye), c_eye]])
    wilson = block_diagonal(u_kron, u_kron)

    eye_np = np.eye(3, dtype=complex)
    zero_np = np.zeros_like(eye_np)
    p_junction = constant(
        interval.point(
            np.block(
                [
                    [zero_np, zero_np, eye_np, zero_np],
                    [zero_np, eye_np, zero_np, zero_np],
                    [eye_np, zero_np, zero_np, zero_np],
                    [zero_np, zero_np, zero_np, -eye_np],
                ]
            )
        )
    )
    p_far_bare = constant(
        interval.point(
            np.block(
                [
                    [eye_np, zero_np, zero_np, zero_np],
                    [zero_np, zero_np, zero_np, eye_np],
                    [zero_np, zero_np, eye_np, zero_np],
                    [zero_np, -eye_np, zero_np, zero_np],
                ]
            )
        )
    )
    p_far = matmul(p_far_bare, wilson)
    long_polarized = matmul(
        matmul(p_far, raw_long), conjugate(transpose(p_junction))
    )
    long_far = block_diagonal(
        constant(interval.point(configuration["Z_long_Lm_2_1"])),
        constant(interval.point(configuration["Z_long_Lm_1_2"])),
    )
    long_n, long_d = polarized_nd(long_polarized, q_value, long_far.v.c)
    return (
        block_diagonal(*high_n, long_n),
        block_diagonal(*high_d, long_d),
    )


def x24_jet(
    q0: float,
    q1: float,
    theta0: float,
    theta1: float,
    configuration: dict[str, Any],
) -> Jet:
    n_matrix, d_matrix = edge_nd_jet(q0, q1, theta0, theta1, configuration)
    p_np = np.zeros((12, 12), dtype=complex)
    p_np[3:9, 3:9] = np.eye(6, dtype=complex)
    q_np = np.eye(12, dtype=complex) - p_np
    p = constant(interval.point(p_np))
    q_projector = constant(interval.point(q_np))
    dt = transpose(d_matrix)
    r11 = add(q_projector, matmul(matmul(p, dt), p))
    r12 = matmul(matmul(p, dt), q_projector)
    r21 = matmul(matmul(q_projector, dt), p)
    r22 = add(p, matmul(matmul(q_projector, dt), q_projector))
    r_first = block([[r11, r12], [r21, r22]])
    r_second = block([[r11, negate(r12)], [negate(r21), r22]])
    s_first = block([[q_projector, p], [p, q_projector]])
    s_second = block([[q_projector, negate(p)], [negate(p), q_projector]])
    zero12 = constant(interval.zeros(12, 12))
    bulk_raw = block([[zero12, transpose(n_matrix)], [negate(n_matrix), zero12]])
    bulk = matmul(matmul(transpose(s_first), bulk_raw), s_second)

    q_value = q_jet(q0, q1)
    kinetic = scalar_times_constant_matrix(
        q_value, interval.local_kinetic_base(configuration)
    )
    mass = constant(interval.point(interval.local_mass(configuration)))
    junction = block(
        [[mass, negate(transpose(kinetic))], [kinetic, conjugate(mass)]]
    )
    local_cap = matmul(matmul(transpose(r_first), junction), r_second)
    return add(bulk, local_cap)


def positive_solve(denominator: Ball, numerator: Ball) -> tuple[Ball | None, float]:
    # solve_left_ball encloses -D^-1 N; negate the numerator for +D^-1 N.
    return interval.solve_left_ball(denominator, interval.negate(numerator))


def solve_jet(denominator: Jet, numerator: Jet) -> tuple[Jet | None, float]:
    value, rho0 = positive_solve(denominator.v, numerator.v)
    if value is None:
        return None, rho0
    dq_rhs = interval.subtract(
        numerator.dq, interval.matmul(denominator.dq, value)
    )
    dq_value, rho_q = positive_solve(denominator.v, dq_rhs)
    if dq_value is None:
        return None, max(rho0, rho_q)
    dt_rhs = interval.subtract(
        numerator.dt, interval.matmul(denominator.dt, value)
    )
    dt_value, rho_t = positive_solve(denominator.v, dt_rhs)
    if dt_value is None:
        return None, max(rho0, rho_q, rho_t)
    two = interval.point(np.array([[2.0]], dtype=complex))
    dtt_rhs = interval.subtract(
        interval.subtract(
            numerator.dtt, interval.matmul(denominator.dtt, value)
        ),
        interval.scalar_multiply(two, interval.matmul(denominator.dt, dt_value)),
    )
    dtt_value, rho_tt = positive_solve(denominator.v, dtt_rhs)
    if dtt_value is None:
        return None, max(rho0, rho_q, rho_t, rho_tt)
    return Jet(value, dq_value, dt_value, dtt_value), max(
        rho0, rho_q, rho_t, rho_tt
    )


def light_schur_jet(value: Jet) -> tuple[Jet | None, float]:
    hh = sliced(value, origin.HEAVY, origin.HEAVY)
    hl = sliced(value, origin.HEAVY, origin.LIGHT)
    lh = sliced(value, origin.LIGHT, origin.HEAVY)
    ll = sliced(value, origin.LIGHT, origin.LIGHT)
    solved, rho = solve_jet(hh, hl)
    if solved is None:
        return None, rho
    return subtract(ll, matmul(lh, solved)), rho


def sliced_ball(value: Ball, rows: list[int], columns: list[int]) -> Ball:
    index = np.ix_(rows, columns)
    return Ball(value.c[index], value.r[index])


def block_schur_ball(
    value: Ball,
    pivot_rows: list[int],
    pivot_columns: list[int],
) -> tuple[Ball | None, float]:
    all_indices = list(range(value.c.shape[0]))
    pivot_row_set = set(pivot_rows)
    pivot_column_set = set(pivot_columns)
    residual_rows = [index for index in all_indices if index not in pivot_row_set]
    residual_columns = [
        index for index in all_indices if index not in pivot_column_set
    ]
    hh = sliced_ball(value, pivot_rows, pivot_columns)
    hl = sliced_ball(value, pivot_rows, residual_columns)
    lh = sliced_ball(value, residual_rows, pivot_columns)
    ll = sliced_ball(value, residual_rows, residual_columns)
    solved, rho = positive_solve(hh, hl)
    if solved is None:
        return None, rho
    return interval.subtract(ll, interval.matmul(lh, solved)), rho


def complete_pivot_indices(matrix: np.ndarray, rank: int) -> tuple[list[int], list[int]]:
    """Deterministic complete-pivot LU chart selector (selection only)."""

    work = np.asarray(matrix, dtype=complex).copy()
    rows = list(range(work.shape[0]))
    columns = list(range(work.shape[1]))
    for step in range(rank):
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
        if abs(pivot) <= 1.0e-14:
            raise np.linalg.LinAlgError("rank-revealing pivot vanished")
        if step + 1 < work.shape[0]:
            multipliers = work[step + 1 :, step] / pivot
            work[step + 1 :, step + 1 :] -= np.outer(
                multipliers, work[step, step + 1 :]
            )
            work[step + 1 :, step] = multipliers
    return sorted(rows[:rank]), sorted(columns[:rank])


def certify_schur_cell(
    q0: float,
    q1: float,
    theta0: float,
    theta1: float,
    configuration: dict[str, Any],
    neutral: Any,
    parent: Any,
) -> dict[str, Any]:
    enclosure = x24_jet(q0, q1, theta0, theta1, configuration).v
    midpoint = origin.point_x24(
        0.5 * q0 + 0.5 * q1,
        0.5 * theta0 + 0.5 * theta1,
        configuration,
        neutral,
        parent,
    )
    candidates: list[tuple[str, list[int], list[int]]] = [
        ("physical_18_plus_6", origin.HEAVY, origin.HEAVY),
    ]
    for rank in (18, 12, 6):
        rows, columns = complete_pivot_indices(midpoint, rank)
        candidates.append((f"complete_pivot_{rank}_plus_{24-rank}", rows, columns))

    attempts: list[dict[str, Any]] = []
    best_rho = math.inf
    for name, rows, columns in candidates:
        schur, pivot_rho = block_schur_ball(enclosure, rows, columns)
        if schur is None:
            attempts.append(
                {"chart": name, "pivot_rho": pivot_rho, "schur_rho": None}
            )
            continue
        schur_rho, condition, margin = interval.rump_bound(schur)
        best_rho = min(best_rho, max(pivot_rho, schur_rho))
        passed = bool(pivot_rho < 0.90 and schur_rho < interval.RUMP_CEILING)
        attempts.append(
            {
                "chart": name,
                "pivot_rho": pivot_rho,
                "schur_rho": schur_rho,
                "schur_condition_infinity": condition,
                "schur_midpoint_relative_margin": margin,
                "pivot_rows": rows,
                "pivot_columns": columns,
                "certified": passed,
            }
        )
        if passed:
            return {
                "certified": True,
                "chart": name,
                "pivot_rho": pivot_rho,
                "schur_rho": schur_rho,
                "pivot_rows": rows,
                "pivot_columns": columns,
                "attempts": attempts,
            }
    return {"certified": False, "best_joint_rho": best_rho, "attempts": attempts}


def certify_middle_angle_schur_atlas(
    configuration: dict[str, Any],
    neutral: Any,
    parent: Any,
    *,
    theta_min: float,
    theta_max: float,
    max_depth: int = 24,
    max_boxes: int = 50000,
) -> dict[str, Any]:
    """Adaptive block-Schur atlas thickening the certified q=0 line."""

    q_edges = [0.0, 1.0e-4, 3.0e-4, 1.0e-3, 3.0e-3, 0.01, 0.02, 0.03]
    theta_edges = np.linspace(theta_min, theta_max, 65).tolist()
    queue: list[tuple[float, int, float, float, float, float, int]] = []
    serial = 0
    total_area = 0.03 * (theta_max - theta_min)
    for q0, q1 in zip(q_edges[:-1], q_edges[1:]):
        for theta0, theta1 in zip(theta_edges[:-1], theta_edges[1:]):
            normalized_area = ((q1 - q0) / 0.03) * (
                (theta1 - theta0) / (theta_max - theta_min)
            )
            heapq.heappush(
                queue,
                (-normalized_area, serial, q0, q1, theta0, theta1, 0),
            )
            serial += 1

    evaluated = 0
    certified_area = 0.0
    certified_leaves = 0
    maximum_pivot_rho = 0.0
    maximum_schur_rho = 0.0
    chart_counts: dict[str, int] = {}
    unresolved: list[dict[str, Any]] = []
    while queue and evaluated < max_boxes:
        _, _, q0, q1, theta0, theta1, depth = heapq.heappop(queue)
        result = certify_schur_cell(
            q0, q1, theta0, theta1, configuration, neutral, parent
        )
        evaluated += 1
        if result["certified"]:
            area = (q1 - q0) * (theta1 - theta0)
            certified_area += area
            certified_leaves += 1
            maximum_pivot_rho = max(maximum_pivot_rho, result["pivot_rho"])
            maximum_schur_rho = max(maximum_schur_rho, result["schur_rho"])
            chart = result["chart"]
            chart_counts[chart] = chart_counts.get(chart, 0) + 1
            continue
        if depth >= max_depth:
            unresolved.append(
                {
                    "q0": q0,
                    "q1": q1,
                    "theta0": theta0,
                    "theta1": theta1,
                    "depth": depth,
                    "stop_reason": "max_depth",
                    "best_joint_rho": result["best_joint_rho"],
                }
            )
            continue

        q_scaled = (q1 - q0) / 0.03
        theta_scaled = (theta1 - theta0) / (theta_max - theta_min)
        if q_scaled >= theta_scaled:
            midpoint = 0.5 * q0 + 0.5 * q1
            children = (
                (q0, midpoint, theta0, theta1),
                (midpoint, q1, theta0, theta1),
            )
        else:
            midpoint = 0.5 * theta0 + 0.5 * theta1
            children = (
                (q0, q1, theta0, midpoint),
                (q0, q1, midpoint, theta1),
            )
        for cq0, cq1, ct0, ct1 in children:
            normalized_area = ((cq1 - cq0) / 0.03) * (
                (ct1 - ct0) / (theta_max - theta_min)
            )
            heapq.heappush(
                queue,
                (-normalized_area, serial, cq0, cq1, ct0, ct1, depth + 1),
            )
            serial += 1

    while queue:
        _, _, q0, q1, theta0, theta1, depth = heapq.heappop(queue)
        unresolved.append(
            {
                "q0": q0,
                "q1": q1,
                "theta0": theta0,
                "theta1": theta1,
                "depth": depth,
                "stop_reason": "evaluation_budget",
                "best_joint_rho": None,
            }
        )
    unresolved_area = sum(
        (entry["q1"] - entry["q0"]) * (entry["theta1"] - entry["theta0"])
        for entry in unresolved
    )
    return {
        "domain": {"q": [0.0, 0.03], "theta": [theta_min, theta_max]},
        "method": "adaptive outward block-Schur atlas anchored to the certified q=0 line",
        "complete": not unresolved,
        "evaluated_boxes": evaluated,
        "certified_leaves": certified_leaves,
        "certified_area_fraction": certified_area / total_area,
        "unresolved_area_fraction": unresolved_area / total_area,
        "maximum_certified_pivot_rho": maximum_pivot_rho,
        "maximum_certified_schur_rho": maximum_schur_rho,
        "chart_counts": chart_counts,
        "max_depth": max_depth,
        "max_boxes": max_boxes,
        "unresolved_boxes": unresolved,
    }


def scaled_sum(left: Ball, ratio0: float, ratio1: float, right: Ball) -> Ball:
    ratio = interval.real_box_ball(ratio0, ratio1)
    return interval.add(left, interval.scalar_multiply(ratio, right))


def certify_ratio_bins(
    primary: Ball,
    secondary: Ball,
    edges: list[float],
) -> tuple[list[dict[str, float]], bool]:
    records: list[dict[str, float]] = []
    complete = True
    for lo, hi in zip(edges[:-1], edges[1:]):
        candidate = scaled_sum(primary, lo, hi, secondary)
        rho, condition, margin = interval.rump_bound(candidate)
        passed = bool(rho < interval.RUMP_CEILING)
        complete = complete and passed
        records.append(
            {
                "ratio0": lo,
                "ratio1": hi,
                "rump_rho": rho,
                "condition_infinity": condition,
                "midpoint_relative_margin": margin,
                "certified": passed,
            }
        )
    return records, complete


def geometric_edges(start: float, stop: float, factor: float) -> list[float]:
    edges = [start]
    value = start
    if start == 0.0:
        value = min(1.0e-4, stop)
        edges.append(value)
    while value < stop:
        value = min(stop, value * factor)
        if value > edges[-1]:
            edges.append(value)
    return edges


def main() -> None:
    iv.dps = 60
    neutral_path = AUDIT_DIR / "GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py"
    parent_path = AUDIT_DIR / "GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py"
    card_path = AUDIT_DIR / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
    origin_path = AUDIT_DIR / "GATE761B_NEUTRAL_IR_NULLITY_AND_ORDER_CERTIFICATE.py"
    neutral = load_module("gate761b_neutral_ir_two_variable", neutral_path)
    parent = load_module("gate761b_neutral_ir_two_variable_parent", parent_path)
    with card_path.open("r", encoding="utf-8") as handle:
        card = json.load(handle)
    configuration = neutral.load_configuration(card, parent)

    q_max = 0.03
    theta_max = 0.4
    q_axis_full = x24_jet(0.0, q_max, 0.0, 0.0, configuration)
    q_axis_schur, q_axis_heavy_rho = light_schur_jet(q_axis_full)
    if q_axis_schur is None:
        raise RuntimeError(f"q-axis heavy pivot failed: rho={q_axis_heavy_rho}")
    a_factor = q_axis_schur.dq
    a_rho, a_condition, a_margin = interval.rump_bound(a_factor)

    rectangle_full = x24_jet(0.0, q_max, 0.0, theta_max, configuration)
    rectangle_schur, rectangle_heavy_rho = light_schur_jet(rectangle_full)
    if rectangle_schur is None:
        raise RuntimeError(
            f"two-variable heavy pivot failed: rho={rectangle_heavy_rho}"
        )
    half = interval.point(np.array([[0.5]], dtype=complex))
    b_factor = interval.scalar_multiply(half, rectangle_schur.dtt)
    b_rho, b_condition, b_margin = interval.rump_bound(b_factor)

    # The two cones meet at theta^2/q = R and q/theta^2 = 1/R.
    cone_boundary = 5.0
    q_dominant_edges = geometric_edges(0.0, cone_boundary, 1.35)
    theta_dominant_edges = geometric_edges(0.0, 1.0 / cone_boundary, 1.35)
    q_dominant, q_dominant_complete = certify_ratio_bins(
        a_factor, b_factor, q_dominant_edges
    )
    theta_dominant, theta_dominant_complete = certify_ratio_bins(
        b_factor, a_factor, theta_dominant_edges
    )

    middle_angle_atlas = certify_middle_angle_schur_atlas(
        configuration,
        neutral,
        parent,
        theta_min=theta_max,
        theta_max=float(np.nextafter(math.pi, math.inf)),
    )

    origin_full = x24_jet(0.0, 0.0, 0.0, 0.0, configuration)
    origin_schur, origin_heavy_rho = light_schur_jet(origin_full)
    if origin_schur is None:
        raise RuntimeError("origin heavy pivot failed")
    origin_zero = bool(np.all(np.abs(origin_schur.v.c) <= origin_schur.v.r))
    origin_theta_first_zero = bool(
        np.all(np.abs(origin_schur.dt.c) <= origin_schur.dt.r)
    )

    formula_validation: list[dict[str, Any]] = []
    all_formula_points_contained = True
    for q_value, theta in (
        (0.0, 0.0),
        (1.0e-6, 1.0e-3),
        (0.007, 0.2),
        (0.03, 0.4),
        (0.017, 1.3),
        (0.03, math.pi),
    ):
        enclosure = x24_jet(
            q_value, q_value, theta, theta, configuration
        ).v
        reference = origin.point_x24(
            q_value, theta, configuration, neutral, parent
        )
        slack = enclosure.r - np.abs(reference - enclosure.c)
        contained = bool(np.all(slack >= 0.0))
        all_formula_points_contained = all_formula_points_contained and contained
        formula_validation.append(
            {
                "q": q_value,
                "theta": theta,
                "contained": contained,
                "minimum_slack": float(np.min(slack)),
                "maximum_center_difference": float(
                    np.max(np.abs(reference - enclosure.c))
                ),
            }
        )

    reflection = np.diag(REFLECTION_SIGNS.astype(complex))
    reflection_validation: list[dict[str, float]] = []
    for q_value, theta in (
        (0.0, 0.1),
        (1.0e-6, 0.4),
        (0.01, 0.7),
        (0.03, 1.9),
        (0.03, math.pi),
    ):
        positive = origin.point_x24(q_value, theta, configuration, neutral, parent)
        negative = origin.point_x24(q_value, -theta, configuration, neutral, parent)
        residual = float(
            np.linalg.norm(negative - reflection @ positive @ reflection, ord=np.inf)
        )
        reflection_validation.append(
            {"q": q_value, "theta": theta, "residual_infinity": residual}
        )
    reflection_validated = bool(
        np.all(REFLECTION_SIGNS[origin.LIGHT] == 1.0)
        and max(entry["residual_infinity"] for entry in reflection_validation)
        < 1.0e-12
    )

    complete = bool(
        origin_zero
        and origin_theta_first_zero
        and all_formula_points_contained
        and reflection_validated
        and q_axis_heavy_rho < 0.90
        and rectangle_heavy_rho < 0.90
        and a_rho < interval.RUMP_CEILING
        and b_rho < interval.RUMP_CEILING
        and q_dominant_complete
        and theta_dominant_complete
        and middle_angle_atlas["complete"]
    )
    payload = {
        "result": (
            "CERTIFIED-FULL-LOW-Q-NEUTRAL-PUNCTURED-ZERO-EXCLUSION"
            if complete
            else "TWO-VARIABLE-FACTORED-NEUTRAL-IR-UNRESOLVED"
        ),
        "freeze": {"card_changes": 0, "threshold_changes": 0, "canonical_edits": 0},
        "identity": {
            "formula": "S(q,theta)=q*A(q)+theta^2*B(q,theta)",
            "A": "integral_0^1 d_q S(t*q,0) dt",
            "B": "integral_0^1 (1-t) d_theta^2 S(q,t*theta) dt",
            "origin_S_zero_contained": origin_zero,
            "origin_dtheta_S_zero_contained": origin_theta_first_zero,
            "exact_reflection_identity": "X(q,-theta)=E X(q,theta) E",
            "reflection_signs_X24": REFLECTION_SIGNS.astype(int).tolist(),
            "all_light_reflection_signs_positive": bool(
                np.all(REFLECTION_SIGNS[origin.LIGHT] == 1.0)
            ),
            "reflection_validation_probes": reflection_validation,
            "reflection_validated": reflection_validated,
        },
        "domain": {
            "full_low_q_strip": {
                "q": [0.0, q_max],
                "theta": [0.0, math.pi],
                "origin_excluded": True,
            },
            "factored_origin_rectangle": {
                "q": [0.0, q_max],
                "theta": [0.0, theta_max],
                "origin_excluded": True,
            },
        },
        "heavy_pivot": {
            "q_axis_maximum_rho": q_axis_heavy_rho,
            "rectangle_maximum_rho": rectangle_heavy_rho,
            "origin_rho": origin_heavy_rho,
        },
        "factors": {
            "A_rump_rho": a_rho,
            "A_condition_infinity": a_condition,
            "A_midpoint_relative_margin": a_margin,
            "B_rump_rho": b_rho,
            "B_condition_infinity": b_condition,
            "B_midpoint_relative_margin": b_margin,
        },
        "cones": {
            "boundary_theta2_over_q": cone_boundary,
            "q_dominant": {
                "condition": f"0<=theta^2/q<={cone_boundary}",
                "normalization": "S/q=A+(theta^2/q)B",
                "complete": q_dominant_complete,
                "bins": q_dominant,
            },
            "theta_dominant": {
                "condition": f"0<=q/theta^2<={1.0/cone_boundary}",
                "normalization": "S/theta^2=B+(q/theta^2)A",
                "complete": theta_dominant_complete,
                "bins": theta_dominant,
            },
        },
        "middle_angle_schur_atlas": middle_angle_atlas,
        "formula_validation": {
            "all_native_point_matrices_contained": all_formula_points_contained,
            "probes": formula_validation,
            "role": "regression check only; interval inequalities carry the proof",
        },
        "theorems": {
            "q_axis_det_X24_exact_order_q6": bool(
                a_rho < interval.RUMP_CEILING and q_axis_heavy_rho < 0.90
            ),
            "punctured_rectangle_zero_free": complete,
            "full_0_lt_q_lt_0p03_all_theta_zero_free": complete,
            "proof_uses_sampling": False,
            "midpoint_use": "coordinate-chart selection only; every selected chart is outward-certified on its full box",
        },
        "scope": {
            "full_0_lt_q_lt_0p03_all_theta": complete,
            "eta_or_pfaffian_orientation": False,
            "minkowski_residues": False,
            "gate_761_reentry_licensed": False,
        },
        "hashes": {
            card_path.name: sha256(card_path),
            neutral_path.name: sha256(neutral_path),
            parent_path.name: sha256(parent_path),
            origin_path.name: sha256(origin_path),
            Path(__file__).name: sha256(Path(__file__).resolve()),
        },
    }
    output_path = AUDIT_DIR / "GATE761B_NEUTRAL_IR_TWO_VARIABLE_FACTORIZATION_RESULT.json"
    output_path.write_text(
        json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(payload, indent=2, sort_keys=True, allow_nan=False))
    if not complete:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
