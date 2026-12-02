#!/usr/bin/env python3
"""Second-q-jet obstruction pilot for the projective neutral scalar.

This NONCANONICAL no-fit pilot uses only the eight frozen depth-one leaves
from the scalar-characteristic pilot.  At every leaf's first required
nonzero-u rational node, it propagates exact analytic first and second q
derivatives through the same deterministic 46+2 and 44+4 midpoint Schur
solves.  It then identifies whether the existing interval data license a
rigorous second-order Taylor remainder on the whole leaf.

The stopping rule is decisive: one unavailable required interpolation node
already blocks that leaf, so no other node and no atlas expansion is run.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from fractions import Fraction
import hashlib
import importlib.util
import itertools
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

SCALAR_CERTIFICATE_PATH = (
    AUDIT_DIR / "GATE761B_NEUTRAL_PROJECTIVE_SCALAR_CHARACTERISTIC_PILOT_CERTIFICATE.py"
)
SCALAR_RESULT_PATH = (
    AUDIT_DIR / "GATE761B_NEUTRAL_PROJECTIVE_SCALAR_CHARACTERISTIC_PILOT_RESULT.json"
)
SCALAR_AUDIT_PATH = (
    AUDIT_DIR / "GATE761B_NEUTRAL_PROJECTIVE_SCALAR_CHARACTERISTIC_PILOT_AUDIT.md"
)
OUTPUT_PATH = (
    AUDIT_DIR / "GATE761B_NEUTRAL_PROJECTIVE_SCALAR_Q_JET_OBSTRUCTION_RESULT.json"
)

EXPECTED_SCALAR_HASHES = {
    "certificate": "2C7ED717ED8FB635EC378B6D5091D9E7FB1625FB3ED0C77B4C6068556BD0B40A",
    "result": "A3ECBF02CAB328A902646FB731EE92538F24BC9365657B0A2ED5CEDBF7AC8164",
    "audit": "E06A837EF092CA2DFC47C7D58E24E215054608B26D5FD683188710539DB8D448",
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


scalar = load_module("gate761b_qjet_scalar", SCALAR_CERTIFICATE_PATH)
projective = scalar.projective
obstruction = scalar.obstruction
scaled = scalar.scaled
core = scalar.core
Ball = core.Ball
Box = core.Box


@dataclass(frozen=True)
class Jet2:
    v: Ball
    d1: Ball
    d2: Ball


def jet_constant(value: Ball) -> Jet2:
    zero = core.zeros(*value.c.shape)
    return Jet2(value, zero, zero)


def jet_scalar(value: Any, first: Any, second: Any) -> Jet2:
    return Jet2(
        scaled.scalar_interval(value),
        scaled.scalar_interval(first),
        scaled.scalar_interval(second),
    )


def jet_add(left: Jet2, right: Jet2) -> Jet2:
    return Jet2(
        core.add(left.v, right.v),
        core.add(left.d1, right.d1),
        core.add(left.d2, right.d2),
    )


def jet_negate(value: Jet2) -> Jet2:
    return Jet2(core.negate(value.v), core.negate(value.d1), core.negate(value.d2))


def jet_subtract(left: Jet2, right: Jet2) -> Jet2:
    return jet_add(left, jet_negate(right))


def ball_scale(value: Ball, factor: float) -> Ball:
    return core.scalar_multiply(scalar.point_scalar(factor), value)


def jet_matmul(left: Jet2, right: Jet2) -> Jet2:
    return Jet2(
        core.matmul(left.v, right.v),
        core.add(core.matmul(left.d1, right.v), core.matmul(left.v, right.d1)),
        core.add(
            core.add(core.matmul(left.d2, right.v), core.matmul(left.v, right.d2)),
            ball_scale(core.matmul(left.d1, right.d1), 2.0),
        ),
    )


def jet_scalar_multiply(value: Jet2, matrix: Jet2) -> Jet2:
    return Jet2(
        core.scalar_multiply(value.v, matrix.v),
        core.add(
            core.scalar_multiply(value.d1, matrix.v),
            core.scalar_multiply(value.v, matrix.d1),
        ),
        core.add(
            core.add(
                core.scalar_multiply(value.d2, matrix.v),
                core.scalar_multiply(value.v, matrix.d2),
            ),
            ball_scale(core.scalar_multiply(value.d1, matrix.d1), 2.0),
        ),
    )


def jet_transpose(value: Jet2) -> Jet2:
    return Jet2(core.transpose(value.v), core.transpose(value.d1), core.transpose(value.d2))


def jet_conjugate(value: Jet2) -> Jet2:
    return Jet2(core.conjugate(value.v), core.conjugate(value.d1), core.conjugate(value.d2))


def jet_block(rows: list[list[Jet2]]) -> Jet2:
    return Jet2(
        core.block([[entry.v for entry in row] for row in rows]),
        core.block([[entry.d1 for entry in row] for row in rows]),
        core.block([[entry.d2 for entry in row] for row in rows]),
    )


def jet_block_diagonal(*values: Jet2) -> Jet2:
    return Jet2(
        core.block_diagonal(*(value.v for value in values)),
        core.block_diagonal(*(value.d1 for value in values)),
        core.block_diagonal(*(value.d2 for value in values)),
    )


def jet_diagonal(values: list[Jet2]) -> Jet2:
    return Jet2(
        core.diagonal_from_scalars([value.v for value in values]),
        core.diagonal_from_scalars([value.d1 for value in values]),
        core.diagonal_from_scalars([value.d2 for value in values]),
    )


def jet_slice(value: Jet2, rows: slice, columns: slice) -> Jet2:
    return Jet2(
        Ball(value.v.c[rows, columns], value.v.r[rows, columns]),
        Ball(value.d1.c[rows, columns], value.d1.r[rows, columns]),
        Ball(value.d2.c[rows, columns], value.d2.r[rows, columns]),
    )


def jet_index(value: Jet2, rows: list[int], columns: list[int]) -> Jet2:
    index = np.ix_(rows, columns)
    return Jet2(
        Ball(value.v.c[index], value.v.r[index]),
        Ball(value.d1.c[index], value.d1.r[index]),
        Ball(value.d2.c[index], value.d2.r[index]),
    )


def scaled_transfer_jet2(
    q0: float,
    q1: float,
    masses: np.ndarray,
    length: float,
) -> tuple[Jet2, list[Jet2]]:
    q = core.interval_argument(q0, q1)
    length_iv = core.interval_constant(float(length))
    one = core.interval_constant(1.0)
    two = core.interval_constant(2.0)
    c_values: list[Jet2] = []
    ms_values: list[Jet2] = []
    ps_values: list[Jet2] = []
    inverse_exponents: list[Jet2] = []
    for raw_mass in np.diag(masses).real:
        mass = core.interval_constant(float(raw_mass))
        kappa = core.iv.sqrt(q * q + mass * mass)
        kappa_1 = q / kappa
        kappa_2 = mass * mass / (kappa * kappa * kappa)
        exponent = length_iv * kappa
        exponent_1 = length_iv * kappa_1
        exponent_2 = length_iv * kappa_2
        remainder = core.iv.exp(-two * exponent)
        remainder_1 = -two * exponent_1 * remainder
        remainder_2 = (4 * exponent_1 * exponent_1 - two * exponent_2) * remainder
        c_hat = (one + remainder) / two
        c_hat_1 = remainder_1 / two
        c_hat_2 = remainder_2 / two
        h = one - remainder
        h_1 = -remainder_1
        h_2 = -remainder_2
        inverse_kappa = one / kappa
        inverse_kappa_1 = -q / (kappa * kappa * kappa)
        inverse_kappa_2 = (two * q * q - mass * mass) / (kappa ** 5)
        sine = h * inverse_kappa / two
        sine_1 = (h_1 * inverse_kappa + h * inverse_kappa_1) / two
        sine_2 = (
            h_2 * inverse_kappa
            + two * h_1 * inverse_kappa_1
            + h * inverse_kappa_2
        ) / two
        c_values.append(jet_scalar(c_hat, c_hat_1, c_hat_2))
        ms_values.append(jet_scalar(mass * sine, mass * sine_1, mass * sine_2))
        ps_values.append(
            jet_scalar(q * sine, sine + q * sine_1, two * sine_1 + q * sine_2)
        )
        e_inverse = core.iv.exp(-exponent)
        inverse_exponents.append(
            jet_scalar(
                e_inverse,
                -exponent_1 * e_inverse,
                (exponent_1 * exponent_1 - exponent_2) * e_inverse,
            )
        )
    c_matrix = jet_diagonal(c_values)
    ms_matrix = jet_diagonal(ms_values)
    ps_matrix = jet_diagonal(ps_values)
    return (
        jet_block(
            [
                [jet_add(c_matrix, ms_matrix), ps_matrix],
                [ps_matrix, jet_subtract(c_matrix, ms_matrix)],
            ]
        ),
        inverse_exponents,
    )


def nd_from_polarized_jet2(
    polarized: Jet2,
    q0: float,
    q1: float,
    far_kinetic: np.ndarray,
) -> tuple[Jet2, Jet2]:
    dimension = polarized.v.c.shape[0] // 2
    t11 = jet_slice(polarized, slice(0, dimension), slice(0, dimension))
    t12 = jet_slice(polarized, slice(0, dimension), slice(dimension, None))
    t21 = jet_slice(polarized, slice(dimension, None), slice(0, dimension))
    t22 = jet_slice(polarized, slice(dimension, None), slice(dimension, None))
    q = core.interval_argument(q0, q1)
    q_jet = jet_scalar(q, core.interval_constant(1.0), core.interval_constant(0.0))
    qz = jet_scalar_multiply(q_jet, jet_constant(core.point(far_kinetic)))
    return (
        jet_add(jet_matmul(qz, t11), t21),
        jet_add(jet_matmul(qz, t12), t22),
    )


def high_scaled_nd_jet2(
    box_value: Box, configuration: dict[str, Any]
) -> list[tuple[Jet2, Jet2, list[Jet2]]]:
    result: list[tuple[Jet2, Jet2, list[Jet2]]] = []
    for species, chirality, far_key in (
        ("Psi_L", "L", "Z_short_PsiL"),
        ("Psi_R", "R", "Z_short_PsiR"),
    ):
        raw, inverse_exponents = scaled_transfer_jet2(
            box_value.q0,
            box_value.q1,
            configuration[f"M_{species}"],
            configuration["short_length"],
        )
        if chirality == "L":
            p_junction = jet_constant(core.left_polarization(-1))
            p_far = jet_constant(core.left_polarization(+1))
        else:
            p_junction = jet_constant(core.right_polarization(-1))
            p_far = jet_constant(core.right_polarization(+1))
        polarized = jet_matmul(
            jet_matmul(p_far, raw), jet_conjugate(jet_transpose(p_junction))
        )
        n_hat, d_hat = nd_from_polarized_jet2(
            polarized,
            box_value.q0,
            box_value.q1,
            configuration[far_key],
        )
        result.append((n_hat, d_hat, inverse_exponents))
    return result


def long_scaled_nd_jet2(
    box_value: Box,
    configuration: dict[str, Any],
    x_value: Fraction,
    y_value: Fraction,
) -> tuple[Jet2, Jet2, list[Jet2]]:
    raw_one, inverse_exponents = scaled_transfer_jet2(
        box_value.q0,
        box_value.q1,
        configuration["M_Lm"],
        configuration["long_length"],
    )
    a = jet_slice(raw_one, slice(0, 3), slice(0, 3))
    b = jet_slice(raw_one, slice(0, 3), slice(3, None))
    c = jet_slice(raw_one, slice(3, None), slice(0, 3))
    d = jet_slice(raw_one, slice(3, None), slice(3, None))
    zero = jet_constant(core.zeros(3, 3))
    raw = jet_block(
        [[a, zero, b, zero], [zero, a, zero, b], [c, zero, d, zero], [zero, c, zero, d]]
    )
    eye = jet_constant(core.identity(3))
    x_eye = jet_scalar_multiply(jet_constant(scalar.fraction_ball(x_value)), eye)
    y_eye = jet_scalar_multiply(jet_constant(scalar.fraction_ball(y_value)), eye)
    u_kron = jet_block([[x_eye, y_eye], [jet_negate(y_eye), x_eye]])
    wilson = jet_block_diagonal(u_kron, u_kron)
    eye_np = np.eye(3, dtype=complex)
    zero_np = np.zeros((3, 3), dtype=complex)
    p_junction = jet_constant(
        core.point(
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
    p_far_bare = jet_constant(
        core.point(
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
    p_far = jet_matmul(p_far_bare, wilson)
    polarized = jet_matmul(
        jet_matmul(p_far, raw), jet_conjugate(jet_transpose(p_junction))
    )
    far = core.block_diagonal(
        core.point(configuration["Z_long_Lm_2_1"]),
        core.point(configuration["Z_long_Lm_1_2"]),
    )
    n_hat, d_hat = nd_from_polarized_jet2(
        polarized, box_value.q0, box_value.q1, far.c
    )
    return n_hat, d_hat, inverse_exponents + inverse_exponents


def projective_forman_48_xy_jet2(
    box_value: Box,
    configuration: dict[str, Any],
    x_value: Fraction,
    y_value: Fraction,
) -> Jet2:
    pieces = high_scaled_nd_jet2(box_value, configuration)
    pieces.append(long_scaled_nd_jet2(box_value, configuration, x_value, y_value))
    n_hat = jet_block_diagonal(*(piece[0] for piece in pieces))
    d_hat = jet_block_diagonal(*(piece[1] for piece in pieces))
    inverse_exponents = [entry for piece in pieces for entry in piece[2]]
    e_inverse = jet_diagonal(inverse_exponents)
    zero12 = jet_constant(core.zeros(12, 12))
    _, _, s_first_np, s_second_np = projective.projectors()
    s_first = jet_constant(core.point(s_first_np))
    s_second = jet_constant(core.point(s_second_np))
    q = core.interval_argument(box_value.q0, box_value.q1)
    q_jet = jet_scalar(q, core.interval_constant(1.0), core.interval_constant(0.0))
    kinetic = jet_scalar_multiply(
        q_jet, jet_constant(core.point(core.local_kinetic_base(configuration)))
    )
    mass = jet_constant(core.point(core.local_mass(configuration)))
    junction = jet_block(
        [
            [mass, jet_negate(jet_transpose(kinetic))],
            [kinetic, jet_conjugate(mass)],
        ]
    )
    junction_raw = jet_matmul(jet_matmul(s_first, junction), s_second)
    j11 = jet_slice(junction_raw, slice(0, 12), slice(0, 12))
    j12 = jet_slice(junction_raw, slice(0, 12), slice(12, 24))
    j21 = jet_slice(junction_raw, slice(12, 24), slice(0, 12))
    j22 = jet_slice(junction_raw, slice(12, 24), slice(12, 24))
    return jet_block(
        [
            [
                jet_matmul(jet_matmul(e_inverse, j11), e_inverse),
                jet_matmul(e_inverse, j12),
                jet_transpose(n_hat),
                zero12,
            ],
            [jet_matmul(j21, e_inverse), j22, zero12, e_inverse],
            [zero12, jet_negate(e_inverse), jet_transpose(d_hat), zero12],
            [n_hat, zero12, zero12, d_hat],
        ]
    )


def solve_positive(denominator: Ball, numerator: Ball) -> tuple[Ball | None, float]:
    return core.solve_left_ball(denominator, core.negate(numerator))


def schur_jet2(
    value: Jet2,
    pivot_rows: list[int],
    pivot_columns: list[int],
) -> tuple[Jet2 | None, dict[str, float]]:
    indices = list(range(value.v.c.shape[0]))
    row_set = set(pivot_rows)
    column_set = set(pivot_columns)
    residual_rows = [index for index in indices if index not in row_set]
    residual_columns = [index for index in indices if index not in column_set]
    h = jet_index(value, pivot_rows, pivot_columns)
    a = jet_index(value, pivot_rows, residual_columns)
    b = jet_index(value, residual_rows, pivot_columns)
    c = jet_index(value, residual_rows, residual_columns)
    x0, rho0 = solve_positive(h.v, a.v)
    if x0 is None:
        return None, {"value_solve_rho": float(rho0)}
    rhs1 = core.subtract(a.d1, core.matmul(h.d1, x0))
    x1, rho1 = solve_positive(h.v, rhs1)
    if x1 is None:
        return None, {"value_solve_rho": float(rho0), "first_solve_rho": float(rho1)}
    rhs2 = core.subtract(
        core.subtract(a.d2, core.matmul(h.d2, x0)),
        ball_scale(core.matmul(h.d1, x1), 2.0),
    )
    x2, rho2 = solve_positive(h.v, rhs2)
    if x2 is None:
        return None, {
            "value_solve_rho": float(rho0),
            "first_solve_rho": float(rho1),
            "second_solve_rho": float(rho2),
        }
    s0 = core.subtract(c.v, core.matmul(b.v, x0))
    s1 = core.subtract(
        core.subtract(c.d1, core.matmul(b.d1, x0)),
        core.matmul(b.v, x1),
    )
    s2 = core.subtract(
        core.subtract(
            core.subtract(c.d2, core.matmul(b.d2, x0)),
            ball_scale(core.matmul(b.d1, x1), 2.0),
        ),
        core.matmul(b.v, x2),
    )
    return Jet2(s0, s1, s2), {
        "value_solve_rho": float(rho0),
        "first_solve_rho": float(rho1),
        "second_solve_rho": float(rho2),
    }


def scalar_entry(value: Jet2, row: int, column: int) -> Jet2:
    return Jet2(
        Ball(value.v.c[row : row + 1, column : column + 1], value.v.r[row : row + 1, column : column + 1]),
        Ball(value.d1.c[row : row + 1, column : column + 1], value.d1.r[row : row + 1, column : column + 1]),
        Ball(value.d2.c[row : row + 1, column : column + 1], value.d2.r[row : row + 1, column : column + 1]),
    )


def scalar_jet_multiply(left: Jet2, right: Jet2) -> Jet2:
    return jet_scalar_multiply(left, right)


def determinant_jet_small(value: Jet2) -> Jet2:
    dimension = value.v.c.shape[0]
    if dimension > 4:
        raise ValueError("permutation determinant is frozen to dimension <=4")
    total = jet_constant(scalar.point_scalar(0.0))
    for permutation in itertools.permutations(range(dimension)):
        inversions = sum(
            int(permutation[left] > permutation[right])
            for left in range(dimension)
            for right in range(left + 1, dimension)
        )
        term = jet_constant(scalar.point_scalar(-1.0 if inversions % 2 else 1.0))
        for row, column in enumerate(permutation):
            term = scalar_jet_multiply(term, scalar_entry(value, row, column))
        total = jet_add(total, term)
    return total


def ball_trace(value: Ball) -> Ball:
    total = scalar.point_scalar(0.0)
    for index in range(value.c.shape[0]):
        entry = Ball(
            value.c[index : index + 1, index : index + 1],
            value.r[index : index + 1, index : index + 1],
        )
        total = core.add(total, entry)
    return total


def pivot_determinant_jet(value: Jet2) -> tuple[Jet2 | None, dict[str, float]]:
    zero_derivative = core.zeros(*value.v.c.shape)
    determinant0, log_info = scalar.determinant_log_path(
        value.v, value.v, zero_derivative, 0.0
    )
    if determinant0 is None:
        return None, {"pivot_point_log_rho": float(log_info.get("log_path_rho", math.inf))}
    a, rho1 = solve_positive(value.v, value.d1)
    b, rho2 = solve_positive(value.v, value.d2)
    if a is None or b is None:
        return None, {
            "pivot_point_log_rho": float(log_info["log_path_rho"]),
            "first_inverse_product_rho": float(rho1),
            "second_inverse_product_rho": float(rho2),
        }
    g1 = ball_trace(a)
    g2 = ball_trace(core.subtract(b, core.matmul(a, a)))
    determinant1 = scalar.disc_multiply(determinant0, g1)
    determinant2 = scalar.disc_multiply(
        determinant0,
        core.add(scalar.disc_multiply(g1, g1), g2),
    )
    return Jet2(determinant0, determinant1, determinant2), {
        "pivot_point_log_rho": float(log_info["log_path_rho"]),
        "first_inverse_product_rho": float(rho1),
        "second_inverse_product_rho": float(rho2),
    }


def permutation_sign(order: list[int]) -> int:
    inversions = sum(
        int(order[left] > order[right])
        for left in range(len(order))
        for right in range(left + 1, len(order))
    )
    return -1 if inversions % 2 else 1


def scalar_record(value: Ball) -> dict[str, float]:
    center, radius = scalar.disc_center_radius(value)
    return {
        "center_real": center.real,
        "center_imag": center.imag,
        "radius": radius,
        "absolute_upper": abs(center) + radius,
    }


def rank_record(
    q0: float,
    q1: float,
    node: dict[str, Fraction],
    configuration: dict[str, Any],
    rank: int,
) -> dict[str, Any]:
    midpoint_q = 0.5 * q0 + 0.5 * q1
    point_jet = projective_forman_48_xy_jet2(
        Box(midpoint_q, midpoint_q, 0.0, 0.0, 0),
        configuration,
        node["x"],
        node["y"],
    )
    dual_check = scalar.projective_forman_48_xy_dual(
        Box(midpoint_q, midpoint_q, 0.0, 0.0, 0),
        configuration,
        node["x"],
        node["y"],
    )
    rows, columns = obstruction.complete_pivot_order(point_jet.v.c)
    pivot_rows = sorted(rows[:rank])
    pivot_columns = sorted(columns[:rank])
    schur, solve_info = schur_jet2(point_jet, pivot_rows, pivot_columns)
    if schur is None:
        return {
            "rank": rank,
            "point_jet_propagated": False,
            "solve": solve_info,
        }
    pivot = jet_index(point_jet, pivot_rows, pivot_columns)
    pivot_det, pivot_info = pivot_determinant_jet(pivot)
    if pivot_det is None:
        return {
            "rank": rank,
            "point_jet_propagated": False,
            "solve": solve_info,
            "pivot_determinant": pivot_info,
        }
    schur_det = determinant_jet_small(schur)
    total = scalar_jet_multiply(pivot_det, schur_det)
    residual_rows = [index for index in range(48) if index not in set(pivot_rows)]
    residual_columns = [index for index in range(48) if index not in set(pivot_columns)]
    sign = permutation_sign(pivot_rows + residual_rows) * permutation_sign(
        pivot_columns + residual_columns
    )
    if sign < 0:
        total = jet_scalar_multiply(
            jet_constant(scalar.point_scalar(-1.0)), total
        )

    whole_value, _, _ = scalar.mean_value_xy_data(
        q0, q1, configuration, node["x"], node["y"]
    )
    _, whole_pivot_rho, _, _ = obstruction.fixed_schur(
        whole_value, pivot_rows, pivot_columns
    )
    half_width = 0.5 * (q1 - q0)
    center0, radius0 = scalar.disc_center_radius(total.v)
    center1, radius1 = scalar.disc_center_radius(total.d1)
    center2, radius2 = scalar.disc_center_radius(total.d2)
    scale = max(abs(center0) - radius0, np.nextafter(0.0, math.inf))
    return {
        "rank": rank,
        "point_jet_propagated": True,
        "pivot_rows": pivot_rows,
        "pivot_columns": pivot_columns,
        "solve": solve_info,
        "pivot_determinant": pivot_info,
        "schur_dimension": 48 - rank,
        "schur_determinant_jet": {
            "value": scalar_record(schur_det.v),
            "first": scalar_record(schur_det.d1),
            "second": scalar_record(schur_det.d2),
        },
        "total_characteristic_jet": {
            "value": scalar_record(total.v),
            "first": scalar_record(total.d1),
            "second": scalar_record(total.d2),
            "normalized_linear_halfwidth_upper": half_width * (abs(center1) + radius1) / scale,
            "normalized_quadratic_halfwidth_upper": 0.5 * half_width * half_width * (abs(center2) + radius2) / scale,
        },
        "whole_leaf_fixed_pivot_rho": float(whole_pivot_rho),
        "whole_leaf_verified_solve_below_0_90": bool(whole_pivot_rho < 0.90),
        "value_relative_error_against_reviewed_dual": float(
            np.linalg.norm(point_jet.v.c - dual_check.v.c)
            / max(1.0, np.linalg.norm(dual_check.v.c))
        ),
        "first_relative_error_against_reviewed_dual": float(
            np.linalg.norm(point_jet.d1.c - dual_check.dq.c)
            / max(1.0, np.linalg.norm(dual_check.dq.c))
        ),
        "second_derivative_reference_available_in_reviewed_dual": False,
        "rigorous_second_order_leaf_remainder_available": False,
        "missing_bound": (
            "M3=sup_{q in leaf}|d^3/dq^3 det(Khat(q,c_node))|, or an "
            "equivalent outward third-derivative ledger through the moving pivot solve"
        ),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=OUTPUT_PATH)
    arguments = parser.parse_args()
    core.iv.dps = 50

    actual_scalar_hashes = {
        "certificate": sha256(SCALAR_CERTIFICATE_PATH),
        "result": sha256(SCALAR_RESULT_PATH),
        "audit": sha256(SCALAR_AUDIT_PATH),
    }
    if actual_scalar_hashes != EXPECTED_SCALAR_HASHES:
        raise AssertionError("reviewed scalar pilot artifacts changed")

    neutral = projective.load_module("gate761b_qjet_neutral", projective.NEUTRAL_PATH)
    parent = projective.load_module("gate761b_qjet_parent", projective.PARENT_PATH)
    configuration = neutral.load_configuration(
        projective.load_json(projective.CARD_PATH), parent
    )
    reviewed = load_json(SCALAR_RESULT_PATH)
    frozen_leaves = [
        (int(record["strip"]), leaf, record["source_cell"])
        for record in reviewed["pilot"]["records"]
        for leaf in record["leaves"]
    ]
    if len(frozen_leaves) != 8:
        raise AssertionError(f"expected eight frozen depth-one leaves, found {len(frozen_leaves)}")

    records: list[dict[str, Any]] = []
    for strip, leaf, source_cell in frozen_leaves:
        node = scalar.rational_nodes(scalar.RATIONAL_T_NODES_BY_STRIP[strip])[0]
        ranks = [
            rank_record(
                float(leaf["q0"]),
                float(leaf["q1"]),
                node,
                configuration,
                rank,
            )
            for rank in (46, 44)
        ]
        records.append(
            {
                "strip": strip,
                "leaf": {
                    "q0": float(leaf["q0"]),
                    "q1": float(leaf["q1"]),
                    "theta0": float(source_cell["theta0"]),
                    "theta1": float(source_cell["theta1"]),
                },
                "required_node_index": 0,
                "required_node": {
                    name: str(node[name]) for name in ("t", "x", "y", "c")
                },
                "stopping_rule": (
                    "the first unavailable required interpolation node blocks the "
                    "whole leaf, so later nodes are not run"
                ),
                "ranks": ranks,
            }
        )

    all_point_jets = all(
        rank["point_jet_propagated"]
        for record in records
        for rank in record["ranks"]
    )
    no_whole_leaf_solve = all(
        not rank.get("whole_leaf_verified_solve_below_0_90", False)
        for record in records
        for rank in record["ranks"]
    )
    maximum_value_error = max(
        rank.get("value_relative_error_against_reviewed_dual", math.inf)
        for record in records
        for rank in record["ranks"]
    )
    maximum_first_error = max(
        rank.get("first_relative_error_against_reviewed_dual", math.inf)
        for record in records
        for rank in record["ranks"]
    )
    obstruction_pass = bool(
        all_point_jets
        and no_whole_leaf_solve
        and maximum_value_error <= 5.0e-13
        and maximum_first_error <= 5.0e-13
    )
    payload = {
        "result": (
            "PASS_SECOND_Q_JET_POINT_PROPAGATION__RIGOROUS_REMAINDER_OBSTRUCTED"
            if obstruction_pass
            else "FAIL_TO_ISOLATE_SECOND_Q_JET_OBSTRUCTION"
        ),
        "scope": (
            "First required nonzero-u rational node on exactly the eight frozen "
            "depth-one leaves; same deterministic 46+2 and 44+4 midpoint pivots; "
            "no later nodes and no atlas run."
        ),
        "derivative_ledger": {
            "analytic_q_derivative_order_propagated_at_midpoint": 2,
            "finite_differences": False,
            "fit": False,
            "inverse_identities": [
                "X=H^-1 A",
                "X'=H^-1(A'-H'X)",
                "X''=H^-1(A''-H''X-2H'X')",
            ],
            "schur_identities": [
                "S=C-BX",
                "S'=C'-B'X-BX'",
                "S''=C''-B''X-2B'X'-BX''",
            ],
            "pivot_determinant_jacobi_identity": (
                "d log det H=tr(H^-1 H'); second derivative uses "
                "tr(H^-1 H''-(H^-1 H')^2)"
            ),
        },
        "decision": {
            "all_sixteen_point_rank_jets_propagated": all_point_jets,
            "any_whole_leaf_fixed_pivot_verified_below_0_90": not no_whole_leaf_solve,
            "second_order_leaf_taylor_remainder_certified": False,
            "scalar_parent_or_leaf_certification_attempted": False,
            "reason": (
                "The midpoint point solves support outward value/first/second jets, "
                "but neither fixed pivot is verified on any complete frozen leaf. "
                "A quadratic moving-pivot Taylor enclosure would require an outward "
                "third-q-derivative remainder not present in the reviewed Dual data."
            ),
            "minimal_missing_scalar_bound": (
                "For each required node and leaf, M3 >= sup |d^3 det(Khat(q,c))/dq^3|. "
                "Then the missing radius is M3*(q1-q0)^3/48 about the midpoint "
                "quadratic Taylor polynomial."
            ),
            "equivalent_constructive_input": (
                "An outward third-q-derivative Jet3 ledger for the rescaled transfer, "
                "inverse exponential grading, and fixed moving-pivot solve."
            ),
        },
        "verification": {
            "maximum_value_relative_error_against_reviewed_dual": maximum_value_error,
            "maximum_first_relative_error_against_reviewed_dual": maximum_first_error,
            "reviewed_scalar_hashes_match": actual_scalar_hashes == EXPECTED_SCALAR_HASHES,
        },
        "records": records,
        "interpretation": {
            "proved": (
                "The displayed first/second q-jet formulas propagate through every "
                "selected midpoint solve with outward point balls and reproduce the "
                "reviewed value/first derivative implementation."
            ),
            "not_proved": (
                "No frozen leaf or parent is certified zero-free.  Missing remainder "
                "data are not evidence of a zero, and no threshold or coefficient "
                "has been changed."
            ),
        },
        "proof_hygiene": {
            "no_fit": True,
            "no_threshold_change": True,
            "no_coefficient_change": True,
            "no_zero_overstatement": True,
            "no_full_atlas": True,
        },
        "hashes": {
            "certificate": sha256(Path(__file__).resolve()),
            "reviewed_scalar_certificate": actual_scalar_hashes["certificate"],
            "reviewed_scalar_result": actual_scalar_hashes["result"],
            "reviewed_scalar_audit": actual_scalar_hashes["audit"],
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
                "frozen_leaves": len(records),
                "point_rank_jets": sum(
                    int(rank["point_jet_propagated"])
                    for record in records
                    for rank in record["ranks"]
                ),
                "whole_leaf_verified_pivots": sum(
                    int(rank.get("whole_leaf_verified_solve_below_0_90", False))
                    for record in records
                    for rank in record["ranks"]
                ),
                "output": str(arguments.output),
            },
            indent=2,
        )
    )
    if not obstruction_pass:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
