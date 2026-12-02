#!/usr/bin/env python3
"""Exact-rescaling continuation of the Gate 761A neutral interval proof.

This noncanonical successor consumes the unresolved leaves emitted by
``GATE761A_NEUTRAL_24X24_INTERVAL_CERTIFICATE.py``.  It changes no Card
coordinate.  The only operator change relative to the frozen neutral engine
is the already-derived native minus sign in the lower conjugate Majorana
pairing block.

The new ingredient is algebraic, not numerical fitting.  For one diagonal
bulk-mass eigenvalue let ``a = ell*sqrt(q*q+m*m)``.  The exact transfer is

    T(q) = T_hat(q) diag(exp(a), exp(a)),

where every entry of ``T_hat`` is O(1) and is expressed with ``exp(-2*a)``.
The endpoint matrices therefore factor as ``N=N_hat E`` and ``D=D_hat E``.
Consequently

    -D**-1 N = E**-1 (-D_hat**-1 N_hat) E.

The script encloses only the bounded hatted transfer and the ratios
``exp(a_j-a_i)``.  This removes the common exponentially large factor without
changing the exact response.  It is especially useful on the stored high-q
boxes, where the original chart-free cap was badly conditioned.

All interval matrix operations and the Rump/Neumann tests are imported from
the prior certificate so their outward-rounding and acceptance semantics are
unchanged.
"""

from __future__ import annotations

import argparse
import hashlib
import heapq
import importlib.util
import json
import math
from pathlib import Path
import sys
import time
from typing import Any
from dataclasses import dataclass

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
    "gate761a_neutral_interval_parent",
    AUDIT_DIR / "GATE761A_NEUTRAL_24X24_INTERVAL_CERTIFICATE.py",
)

Ball = interval.Ball
Box = interval.Box
iv = interval.iv


@dataclass(frozen=True)
class Dual:
    """A matrix ball together with interval first derivatives in q and theta."""

    v: Ball
    dq: Ball
    dt: Ball


def dual_constant(value: Ball) -> Dual:
    zero = interval.zeros(*value.c.shape)
    return Dual(value, zero, zero)


def dual_add(a: Dual, b: Dual) -> Dual:
    return Dual(
        interval.add(a.v, b.v),
        interval.add(a.dq, b.dq),
        interval.add(a.dt, b.dt),
    )


def dual_negate(a: Dual) -> Dual:
    return Dual(
        interval.negate(a.v), interval.negate(a.dq), interval.negate(a.dt)
    )


def dual_subtract(a: Dual, b: Dual) -> Dual:
    return dual_add(a, dual_negate(b))


def dual_transpose(a: Dual) -> Dual:
    return Dual(
        interval.transpose(a.v),
        interval.transpose(a.dq),
        interval.transpose(a.dt),
    )


def dual_conjugate(a: Dual) -> Dual:
    return Dual(
        interval.conjugate(a.v),
        interval.conjugate(a.dq),
        interval.conjugate(a.dt),
    )


def dual_matmul(a: Dual, b: Dual) -> Dual:
    return Dual(
        interval.matmul(a.v, b.v),
        interval.add(interval.matmul(a.dq, b.v), interval.matmul(a.v, b.dq)),
        interval.add(interval.matmul(a.dt, b.v), interval.matmul(a.v, b.dt)),
    )


def dual_scalar_multiply(scalar: Dual, matrix: Dual) -> Dual:
    return Dual(
        interval.scalar_multiply(scalar.v, matrix.v),
        interval.add(
            interval.scalar_multiply(scalar.dq, matrix.v),
            interval.scalar_multiply(scalar.v, matrix.dq),
        ),
        interval.add(
            interval.scalar_multiply(scalar.dt, matrix.v),
            interval.scalar_multiply(scalar.v, matrix.dt),
        ),
    )


def dual_block(rows: list[list[Dual]]) -> Dual:
    return Dual(
        interval.block([[entry.v for entry in row] for row in rows]),
        interval.block([[entry.dq for entry in row] for row in rows]),
        interval.block([[entry.dt for entry in row] for row in rows]),
    )


def dual_block_diagonal(*matrices: Dual) -> Dual:
    return Dual(
        interval.block_diagonal(*(matrix.v for matrix in matrices)),
        interval.block_diagonal(*(matrix.dq for matrix in matrices)),
        interval.block_diagonal(*(matrix.dt for matrix in matrices)),
    )


def dual_slice(matrix: Dual, rows: slice, columns: slice) -> Dual:
    return Dual(
        Ball(matrix.v.c[rows, columns], matrix.v.r[rows, columns]),
        Ball(matrix.dq.c[rows, columns], matrix.dq.r[rows, columns]),
        Ball(matrix.dt.c[rows, columns], matrix.dt.r[rows, columns]),
    )


def dual_diagonal_from_scalars(values: list[Dual]) -> Dual:
    return Dual(
        interval.diagonal_from_scalars([value.v for value in values]),
        interval.diagonal_from_scalars([value.dq for value in values]),
        interval.diagonal_from_scalars([value.dt for value in values]),
    )


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def scalar_interval(value: Any) -> Ball:
    return interval.real_interval_ball(value)


def scaled_transfer_ball(
    q0: float,
    q1: float,
    masses: np.ndarray,
    length: float,
) -> tuple[Ball, list[Any]]:
    """Return the bounded transfer ``T_hat`` and exponent intervals ``a``."""

    q = interval.interval_argument(q0, q1)
    length_iv = interval.interval_constant(float(length))
    one = interval.interval_constant(1.0)
    two = interval.interval_constant(2.0)
    c_values: list[Ball] = []
    ms_values: list[Ball] = []
    ps_values: list[Ball] = []
    exponents: list[Any] = []
    for raw_mass in np.diag(masses).real:
        mass = interval.interval_constant(float(raw_mass))
        kappa = iv.sqrt(q * q + mass * mass)
        exponent = length_iv * kappa
        remainder = iv.exp(-two * exponent)
        c_hat = (one + remainder) / two
        sine_hat_over_kappa = (one - remainder) / (two * kappa)
        c_values.append(scalar_interval(c_hat))
        ms_values.append(scalar_interval(mass * sine_hat_over_kappa))
        ps_values.append(scalar_interval(q * sine_hat_over_kappa))
        exponents.append(exponent)

    c_matrix = interval.diagonal_from_scalars(c_values)
    ms_matrix = interval.diagonal_from_scalars(ms_values)
    ps_matrix = interval.diagonal_from_scalars(ps_values)
    return (
        interval.block(
            [
                [interval.add(c_matrix, ms_matrix), ps_matrix],
                [ps_matrix, interval.subtract(c_matrix, ms_matrix)],
            ]
        ),
        exponents,
    )


def scalar_dual(value: Any, derivative_q: Any = None, derivative_t: Any = None) -> Dual:
    if derivative_q is None:
        derivative_q = interval.interval_constant(0.0)
    if derivative_t is None:
        derivative_t = interval.interval_constant(0.0)
    return Dual(
        scalar_interval(value),
        scalar_interval(derivative_q),
        scalar_interval(derivative_t),
    )


def scaled_transfer_dual(
    q0: float,
    q1: float,
    masses: np.ndarray,
    length: float,
) -> tuple[Dual, list[tuple[Any, Any]]]:
    """Bounded transfer and exact interval q derivatives.

    The derivative formulas are analytic derivatives of the same rescaled
    functions used in :func:`scaled_transfer_ball`.  No finite differences
    enter the certificate.
    """

    q = interval.interval_argument(q0, q1)
    length_iv = interval.interval_constant(float(length))
    one = interval.interval_constant(1.0)
    two = interval.interval_constant(2.0)
    c_values: list[Dual] = []
    ms_values: list[Dual] = []
    ps_values: list[Dual] = []
    exponent_data: list[tuple[Any, Any]] = []
    for raw_mass in np.diag(masses).real:
        mass = interval.interval_constant(float(raw_mass))
        kappa = iv.sqrt(q * q + mass * mass)
        kappa_q = q / kappa
        exponent = length_iv * kappa
        exponent_q = length_iv * kappa_q
        remainder = iv.exp(-two * exponent)
        remainder_q = -two * exponent_q * remainder
        c_hat = (one + remainder) / two
        c_hat_q = remainder_q / two
        sine_hat_over_kappa = (one - remainder) / (two * kappa)
        sine_hat_q = (
            -remainder_q / (two * kappa)
            - (one - remainder) * kappa_q / (two * kappa * kappa)
        )
        c_values.append(scalar_dual(c_hat, c_hat_q))
        ms_values.append(
            scalar_dual(mass * sine_hat_over_kappa, mass * sine_hat_q)
        )
        ps_values.append(
            scalar_dual(
                q * sine_hat_over_kappa,
                sine_hat_over_kappa + q * sine_hat_q,
            )
        )
        exponent_data.append((exponent, exponent_q))

    c_matrix = dual_diagonal_from_scalars(c_values)
    ms_matrix = dual_diagonal_from_scalars(ms_values)
    ps_matrix = dual_diagonal_from_scalars(ps_values)
    return (
        dual_block(
            [
                [dual_add(c_matrix, ms_matrix), ps_matrix],
                [ps_matrix, dual_subtract(c_matrix, ms_matrix)],
            ]
        ),
        exponent_data,
    )


def dual_left_polarization(epsilon: int) -> Dual:
    return dual_constant(interval.left_polarization(epsilon))


def dual_right_polarization(epsilon: int) -> Dual:
    return dual_constant(interval.right_polarization(epsilon))


def long_polarizations_dual(t0: float, t1: float) -> tuple[Dual, Dual]:
    theta = interval.interval_argument(t0, t1)
    two = interval.interval_constant(2.0)
    half_angle = theta / two
    cosine = iv.cos(half_angle)
    sine = iv.sin(half_angle)
    cosine_dual = scalar_dual(cosine, derivative_t=-sine / two)
    sine_dual = scalar_dual(sine, derivative_t=cosine / two)
    eye = dual_constant(interval.identity(3))
    zero3 = dual_constant(interval.zeros(3, 3))
    c_eye = dual_scalar_multiply(cosine_dual, eye)
    s_eye = dual_scalar_multiply(sine_dual, eye)
    u_kron = dual_block(
        [[c_eye, s_eye], [dual_negate(s_eye), c_eye]]
    )
    wilson = dual_block_diagonal(u_kron, u_kron)

    eye_np = np.eye(3, dtype=complex)
    zero_np = np.zeros_like(eye_np)
    p_junction = dual_constant(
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
    p_far_bare = dual_constant(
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
    return p_junction, dual_matmul(p_far_bare, wilson)


def nd_from_polarized_dual(
    polarized: Dual,
    q0: float,
    q1: float,
    far_kinetic: np.ndarray,
) -> tuple[Dual, Dual]:
    dimension = polarized.v.c.shape[0] // 2
    t11 = dual_slice(polarized, slice(0, dimension), slice(0, dimension))
    t12 = dual_slice(polarized, slice(0, dimension), slice(dimension, None))
    t21 = dual_slice(polarized, slice(dimension, None), slice(0, dimension))
    t22 = dual_slice(polarized, slice(dimension, None), slice(dimension, None))
    q_dual = Dual(
        interval.real_box_ball(q0, q1),
        scalar_interval(interval.interval_constant(1.0)),
        scalar_interval(interval.interval_constant(0.0)),
    )
    qz = dual_scalar_multiply(q_dual, dual_constant(interval.point(far_kinetic)))
    return (
        dual_add(dual_matmul(qz, t11), t21),
        dual_add(dual_matmul(qz, t12), t22),
    )


def high_scaled_nd_dual(
    box_value: Box, configuration: dict[str, Any]
) -> list[tuple[Dual, Dual, list[tuple[Any, Any]]]]:
    pieces: list[tuple[Dual, Dual, list[tuple[Any, Any]]]] = []
    for species, chirality, far_key in (
        ("Psi_L", "L", "Z_short_PsiL"),
        ("Psi_R", "R", "Z_short_PsiR"),
    ):
        raw, exponents = scaled_transfer_dual(
            box_value.q0,
            box_value.q1,
            configuration[f"M_{species}"],
            configuration["short_length"],
        )
        if chirality == "L":
            p_junction = dual_left_polarization(-1)
            p_far = dual_left_polarization(+1)
        else:
            p_junction = dual_right_polarization(-1)
            p_far = dual_right_polarization(+1)
        polarized = dual_matmul(
            dual_matmul(p_far, raw), dual_conjugate(dual_transpose(p_junction))
        )
        n_hat, d_hat = nd_from_polarized_dual(
            polarized,
            box_value.q0,
            box_value.q1,
            configuration[far_key],
        )
        pieces.append((n_hat, d_hat, exponents))
    return pieces


def long_scaled_nd_dual(
    box_value: Box, configuration: dict[str, Any]
) -> tuple[Dual, Dual, list[tuple[Any, Any]]]:
    raw_one, exponents = scaled_transfer_dual(
        box_value.q0,
        box_value.q1,
        configuration["M_Lm"],
        configuration["long_length"],
    )
    a = dual_slice(raw_one, slice(0, 3), slice(0, 3))
    b = dual_slice(raw_one, slice(0, 3), slice(3, None))
    c = dual_slice(raw_one, slice(3, None), slice(0, 3))
    d = dual_slice(raw_one, slice(3, None), slice(3, None))
    zero = dual_constant(interval.zeros(3, 3))
    raw = dual_block(
        [
            [a, zero, b, zero],
            [zero, a, zero, b],
            [c, zero, d, zero],
            [zero, c, zero, d],
        ]
    )
    p_junction, p_far = long_polarizations_dual(box_value.t0, box_value.t1)
    polarized = dual_matmul(
        dual_matmul(p_far, raw), dual_conjugate(dual_transpose(p_junction))
    )
    far = interval.block_diagonal(
        interval.point(configuration["Z_long_Lm_2_1"]),
        interval.point(configuration["Z_long_Lm_1_2"]),
    )
    n_hat, d_hat = nd_from_polarized_dual(
        polarized, box_value.q0, box_value.q1, far.c
    )
    return n_hat, d_hat, exponents + exponents


def high_scaled_nd(
    box_value: Box, configuration: dict[str, Any]
) -> list[tuple[Ball, Ball, list[Any]]]:
    q_ball = interval.real_box_ball(box_value.q0, box_value.q1)
    pieces: list[tuple[Ball, Ball, list[Any]]] = []
    for species, chirality, far_key in (
        ("Psi_L", "L", "Z_short_PsiL"),
        ("Psi_R", "R", "Z_short_PsiR"),
    ):
        raw, exponents = scaled_transfer_ball(
            box_value.q0,
            box_value.q1,
            configuration[f"M_{species}"],
            configuration["short_length"],
        )
        if chirality == "L":
            p_junction = interval.left_polarization(-1)
            p_far = interval.left_polarization(+1)
        else:
            p_junction = interval.right_polarization(-1)
            p_far = interval.right_polarization(+1)
        polarized = interval.matmul(
            interval.matmul(p_far, raw),
            interval.conjugate(interval.transpose(p_junction)),
        )
        n_hat, d_hat = interval.nd_from_polarized_transfer(
            polarized, q_ball, configuration[far_key]
        )
        pieces.append((n_hat, d_hat, exponents))
    return pieces


def long_scaled_nd(
    box_value: Box, configuration: dict[str, Any]
) -> tuple[Ball, Ball, list[Any]]:
    raw_one, exponents = scaled_transfer_ball(
        box_value.q0,
        box_value.q1,
        configuration["M_Lm"],
        configuration["long_length"],
    )
    a = Ball(raw_one.c[:3, :3], raw_one.r[:3, :3])
    b = Ball(raw_one.c[:3, 3:], raw_one.r[:3, 3:])
    c = Ball(raw_one.c[3:, :3], raw_one.r[3:, :3])
    d = Ball(raw_one.c[3:, 3:], raw_one.r[3:, 3:])
    zero = interval.zeros(3, 3)
    raw = interval.block(
        [
            [a, zero, b, zero],
            [zero, a, zero, b],
            [c, zero, d, zero],
            [zero, c, zero, d],
        ]
    )
    p_junction, p_far = interval.long_polarizations_ball(
        box_value.t0, box_value.t1
    )
    polarized = interval.matmul(
        interval.matmul(p_far, raw),
        interval.conjugate(interval.transpose(p_junction)),
    )
    far = interval.block_diagonal(
        interval.point(configuration["Z_long_Lm_2_1"]),
        interval.point(configuration["Z_long_Lm_1_2"]),
    )
    n_hat, d_hat = interval.nd_from_polarized_transfer(
        polarized,
        interval.real_box_ball(box_value.q0, box_value.q1),
        far.c,
    )
    return n_hat, d_hat, exponents + exponents


def hadamard(a: Ball, b: Ball) -> Ball:
    """Outward complex-disk enclosure of an entrywise product."""

    if a.c.shape != b.c.shape:
        raise ValueError("Hadamard factors must have equal shape")
    center = a.c * b.c
    gamma_argument = 8.0 * interval.UNIT_ROUNDOFF
    gamma = gamma_argument / (1.0 - gamma_argument)
    radius = (
        np.abs(a.c) * b.r
        + np.abs(b.c) * a.r
        + a.r * b.r
        + gamma * np.abs(a.c) * np.abs(b.c)
        + interval.TINY_GUARD
    )
    return Ball(center, interval._inflate(radius))


def dual_hadamard(a: Dual, b: Dual) -> Dual:
    return Dual(
        hadamard(a.v, b.v),
        interval.add(hadamard(a.dq, b.v), hadamard(a.v, b.dq)),
        interval.add(hadamard(a.dt, b.v), hadamard(a.v, b.dt)),
    )


def exponent_ratio_ball(exponents: list[Any]) -> Ball:
    dimension = len(exponents)
    center = np.zeros((dimension, dimension), dtype=complex)
    radius = np.zeros((dimension, dimension), dtype=float)
    for row in range(dimension):
        for column in range(dimension):
            value = scalar_interval(iv.exp(exponents[column] - exponents[row]))
            center[row, column] = value.c[0, 0]
            radius[row, column] = value.r[0, 0]
    return Ball(center, interval._inflate(radius))


def exponent_ratio_dual(exponents: list[tuple[Any, Any]]) -> Dual:
    dimension = len(exponents)
    values: list[list[Dual]] = []
    for row in range(dimension):
        value_row: list[Dual] = []
        for column in range(dimension):
            exponent = exponents[column][0] - exponents[row][0]
            exponent_q = exponents[column][1] - exponents[row][1]
            ratio = iv.exp(exponent)
            value_row.append(scalar_dual(ratio, ratio * exponent_q))
        values.append(value_row)
    return dual_block(values)


def scaled_response_piece(
    n_hat: Ball, d_hat: Ball, exponents: list[Any]
) -> tuple[Ball | None, float]:
    response_hat, d_rho = interval.solve_left_ball(d_hat, n_hat)
    if response_hat is None:
        return None, d_rho
    return hadamard(response_hat, exponent_ratio_ball(exponents)), d_rho


def solve_response_dual(n_hat: Dual, d_hat: Dual) -> tuple[Dual | None, float]:
    value, d_rho = interval.solve_left_ball(d_hat.v, n_hat.v)
    if value is None:
        return None, d_rho
    q_forcing = interval.add(interval.matmul(d_hat.dq, value), n_hat.dq)
    t_forcing = interval.add(interval.matmul(d_hat.dt, value), n_hat.dt)
    derivative_q, _ = interval.solve_left_ball(d_hat.v, q_forcing)
    derivative_t, _ = interval.solve_left_ball(d_hat.v, t_forcing)
    if derivative_q is None or derivative_t is None:
        return None, d_rho
    return Dual(value, derivative_q, derivative_t), d_rho


def scaled_response_piece_dual(
    n_hat: Dual,
    d_hat: Dual,
    exponents: list[tuple[Any, Any]],
) -> tuple[Dual | None, float]:
    response_hat, d_rho = solve_response_dual(n_hat, d_hat)
    if response_hat is None:
        return None, d_rho
    return dual_hadamard(response_hat, exponent_ratio_dual(exponents)), d_rho


def rescaled_edge_response_dual(
    box_value: Box, configuration: dict[str, Any]
) -> tuple[Dual | None, float]:
    pieces = high_scaled_nd_dual(box_value, configuration)
    pieces.append(long_scaled_nd_dual(box_value, configuration))
    responses: list[Dual] = []
    maximum_d_rho = 0.0
    for n_hat, d_hat, exponents in pieces:
        response, d_rho = scaled_response_piece_dual(n_hat, d_hat, exponents)
        maximum_d_rho = max(maximum_d_rho, d_rho)
        if response is None:
            return None, maximum_d_rho
        responses.append(response)
    return dual_block_diagonal(*responses), maximum_d_rho


def rescaled_edge_response(
    box_value: Box, configuration: dict[str, Any]
) -> tuple[Ball | None, float]:
    pieces = high_scaled_nd(box_value, configuration)
    pieces.append(long_scaled_nd(box_value, configuration))
    responses: list[Ball] = []
    maximum_d_rho = 0.0
    for n_hat, d_hat, exponents in pieces:
        response, d_rho = scaled_response_piece(n_hat, d_hat, exponents)
        maximum_d_rho = max(maximum_d_rho, d_rho)
        if response is None:
            return None, maximum_d_rho
        responses.append(response)
    return interval.block_diagonal(*responses), maximum_d_rho


def rescaled_edge_inverse_response(
    box_value: Box, configuration: dict[str, Any]
) -> tuple[Ball | None, float]:
    """Return ``V=-N^-1 D`` in the complementary N-pivot chart."""

    pieces = high_scaled_nd(box_value, configuration)
    pieces.append(long_scaled_nd(box_value, configuration))
    responses: list[Ball] = []
    maximum_n_rho = 0.0
    for n_hat, d_hat, exponents in pieces:
        inverse_hat, n_rho = interval.solve_left_ball(n_hat, d_hat)
        maximum_n_rho = max(maximum_n_rho, n_rho)
        if inverse_hat is None:
            return None, maximum_n_rho
        responses.append(hadamard(inverse_hat, exponent_ratio_ball(exponents)))
    return interval.block_diagonal(*responses), maximum_n_rho


def rescaled_x_ball(
    box_value: Box, configuration: dict[str, Any]
) -> tuple[Ball | None, float]:
    response, d_rho = rescaled_edge_response(box_value, configuration)
    if response is None:
        return None, d_rho

    p_np = np.zeros((12, 12), dtype=complex)
    p_np[3:9, 3:9] = np.eye(6, dtype=complex)
    q_np = np.eye(12, dtype=complex) - p_np
    p = interval.point(p_np)
    q = interval.point(q_np)
    s_first = interval.block([[q, p], [p, q]])
    s_second = interval.block(
        [[q, interval.negate(p)], [interval.negate(p), q]]
    )
    bulk_raw = interval.block(
        [
            [interval.zeros(12, 12), interval.negate(interval.transpose(response))],
            [response, interval.zeros(12, 12)],
        ]
    )
    bulk = interval.matmul(
        interval.matmul(interval.transpose(s_first), bulk_raw), s_second
    )

    q_ball = interval.real_box_ball(box_value.q0, box_value.q1)
    kinetic = interval.scalar_multiply(
        q_ball, interval.point(interval.local_kinetic_base(configuration))
    )
    mass = interval.point(interval.local_mass(configuration))
    junction = interval.block(
        [
            [mass, interval.negate(interval.transpose(kinetic))],
            [kinetic, interval.conjugate(mass)],
        ]
    )
    return interval.add(bulk, junction), d_rho


def nchart_x_ball(
    box_value: Box, configuration: dict[str, Any]
) -> tuple[Ball | None, float]:
    """Complementary chart regular at poles of the D-pivot response.

    In raw mixed order, ``Y=B(W)+J`` with
    ``B(W)=[[0,-W.T],[W,0]]``.  For ``V=W^-1=-N^-1D``,

        diag(V.T,I) Y diag(V,I)

    has constant bulk block ``[[0,-I],[I,0]]`` and contains no inverse of V.
    Its determinant equals ``det(V)^2 det(Y)`` wherever both response charts
    exist and extends polynomially across a D-chart pole.
    """

    inverse_response, n_rho = rescaled_edge_inverse_response(
        box_value, configuration
    )
    if inverse_response is None:
        return None, n_rho

    p_np = np.zeros((12, 12), dtype=complex)
    p_np[3:9, 3:9] = np.eye(6, dtype=complex)
    q_np = np.eye(12, dtype=complex) - p_np
    p = interval.point(p_np)
    q = interval.point(q_np)
    s_first = interval.block([[q, p], [p, q]])
    s_second = interval.block([[q, interval.negate(p)], [interval.negate(p), q]])

    q_ball = interval.real_box_ball(box_value.q0, box_value.q1)
    kinetic = interval.scalar_multiply(
        q_ball, interval.point(interval.local_kinetic_base(configuration))
    )
    mass = interval.point(interval.local_mass(configuration))
    junction = interval.block(
        [[mass, interval.negate(interval.transpose(kinetic))],
         [kinetic, interval.conjugate(mass)]]
    )
    junction_raw = interval.matmul(interval.matmul(s_first, junction), s_second)
    j11 = Ball(junction_raw.c[:12, :12], junction_raw.r[:12, :12])
    j12 = Ball(junction_raw.c[:12, 12:], junction_raw.r[:12, 12:])
    j21 = Ball(junction_raw.c[12:, :12], junction_raw.r[12:, :12])
    j22 = Ball(junction_raw.c[12:, 12:], junction_raw.r[12:, 12:])
    identity12 = interval.identity(12)
    vt = interval.transpose(inverse_response)
    return interval.block(
        [
            [interval.matmul(interval.matmul(vt, j11), inverse_response),
             interval.subtract(interval.matmul(vt, j12), identity12)],
            [interval.add(identity12, interval.matmul(j21, inverse_response)), j22],
        ]
    ), n_rho


def rescaled_x_dual(
    box_value: Box, configuration: dict[str, Any]
) -> tuple[Dual | None, float]:
    response, d_rho = rescaled_edge_response_dual(box_value, configuration)
    if response is None:
        return None, d_rho

    p_np = np.zeros((12, 12), dtype=complex)
    p_np[3:9, 3:9] = np.eye(6, dtype=complex)
    q_np = np.eye(12, dtype=complex) - p_np
    p = dual_constant(interval.point(p_np))
    q = dual_constant(interval.point(q_np))
    s_first = dual_block([[q, p], [p, q]])
    s_second = dual_block([[q, dual_negate(p)], [dual_negate(p), q]])
    zero12 = dual_constant(interval.zeros(12, 12))
    bulk_raw = dual_block(
        [[zero12, dual_negate(dual_transpose(response))], [response, zero12]]
    )
    bulk = dual_matmul(dual_matmul(dual_transpose(s_first), bulk_raw), s_second)

    q_dual = Dual(
        interval.real_box_ball(box_value.q0, box_value.q1),
        scalar_interval(interval.interval_constant(1.0)),
        scalar_interval(interval.interval_constant(0.0)),
    )
    kinetic = dual_scalar_multiply(
        q_dual,
        dual_constant(interval.point(interval.local_kinetic_base(configuration))),
    )
    mass = dual_constant(interval.point(interval.local_mass(configuration)))
    junction = dual_block(
        [
            [mass, dual_negate(dual_transpose(kinetic))],
            [kinetic, dual_conjugate(mass)],
        ]
    )
    return dual_add(bulk, junction), d_rho


def taylor_x_ball(
    box_value: Box, configuration: dict[str, Any]
) -> tuple[Ball | None, float]:
    """Mean-value Taylor enclosure retaining shared q/theta correlation."""

    midpoint_q = 0.5 * box_value.q0 + 0.5 * box_value.q1
    midpoint_t = 0.5 * box_value.t0 + 0.5 * box_value.t1
    midpoint_box = Box(midpoint_q, midpoint_q, midpoint_t, midpoint_t, box_value.depth)
    midpoint, midpoint_d_rho = rescaled_x_ball(midpoint_box, configuration)
    derivative, derivative_d_rho = rescaled_x_dual(box_value, configuration)
    d_rho = max(midpoint_d_rho, derivative_d_rho)
    if midpoint is None or derivative is None:
        return None, d_rho
    half_q = 0.5 * box_value.q_width
    half_t = 0.5 * box_value.t_width
    derivative_q_absolute = np.abs(derivative.dq.c) + derivative.dq.r
    derivative_t_absolute = np.abs(derivative.dt.c) + derivative.dt.r
    radius = (
        midpoint.r
        + half_q * derivative_q_absolute
        + half_t * derivative_t_absolute
        + interval.TINY_GUARD
    )
    # The scalar multiplications and additions above are ordinary nonnegative
    # binary64 operations.  Inflate by a conservative gamma guard before the
    # standard outward-radius inflation.
    gamma_argument = 16.0 * interval.UNIT_ROUNDOFF
    gamma = gamma_argument / (1.0 - gamma_argument)
    radius = (1.0 + gamma) * radius
    return Ball(midpoint.c, interval._inflate(radius)), d_rho


def validate_rescaling(
    neutral: Any,
    parent: Any,
    configuration: dict[str, Any],
) -> dict[str, Any]:
    probes = (
        (0.03, 0.0),
        (0.03, math.pi),
        (0.73, 1.17),
        (1.0, 0.7),
        (4.0, 2.4),
        (8.0, math.pi),
    )
    entries: list[dict[str, float | bool]] = []
    passed = True
    for q_value, theta in probes:
        parts = neutral.nambu_parts(q_value, theta, configuration, parent)
        reduced = parts["A_reduced"]
        permuted = reduced[np.ix_(interval.FIRST + interval.SECOND, interval.FIRST + interval.SECOND)]
        reference = permuted[:24, 24:]
        enclosure, d_rho = rescaled_x_ball(
            Box(q_value, q_value, theta, theta, 0), configuration
        )
        if enclosure is None:
            contained = False
            maximum_error = math.inf
            minimum_slack = -math.inf
        else:
            error = np.abs(reference - enclosure.c)
            slack = enclosure.r - error
            contained = bool(np.all(slack >= 0.0))
            maximum_error = float(np.max(error))
            minimum_slack = float(np.min(slack))
        passed = passed and contained
        entries.append(
            {
                "q": q_value,
                "theta": theta,
                "contained": contained,
                "maximum_absolute_formula_error": maximum_error,
                "minimum_enclosure_slack": minimum_slack,
                "rescaled_D_rump_rho": d_rho,
            }
        )
    taylor_entries: list[dict[str, Any]] = []
    taylor_boxes = (
        Box(0.03, 0.045, 0.245, 0.257, 0),
        Box(4.015, 4.077265625, 2.429825568, 2.454369261, 0),
        Box(7.87546875, 7.937734375, 2.061670179, 2.086213872, 0),
    )
    for test_box in taylor_boxes:
        enclosure, d_rho = taylor_x_ball(test_box, configuration)
        contained_all = enclosure is not None
        minimum_slack = math.inf
        if enclosure is not None:
            for q_value in (test_box.q0, 0.5 * (test_box.q0 + test_box.q1), test_box.q1):
                for theta in (test_box.t0, 0.5 * (test_box.t0 + test_box.t1), test_box.t1):
                    parts = neutral.nambu_parts(q_value, theta, configuration, parent)
                    reduced = parts["A_reduced"]
                    permuted = reduced[np.ix_(
                        interval.FIRST + interval.SECOND,
                        interval.FIRST + interval.SECOND,
                    )]
                    reference = permuted[:24, 24:]
                    slack = enclosure.r - np.abs(reference - enclosure.c)
                    minimum_slack = min(minimum_slack, float(np.min(slack)))
                    contained_all = contained_all and bool(np.all(slack >= 0.0))
        passed = passed and contained_all
        taylor_entries.append(
            {
                "box": [test_box.q0, test_box.q1, test_box.t0, test_box.t1],
                "nine_reference_points_contained": contained_all,
                "minimum_enclosure_slack": minimum_slack,
                "rescaled_D_rump_rho": d_rho,
            }
        )
    return {"pass": passed, "probes": entries, "taylor_box_probes": taylor_entries}


def read_unresolved_boxes(path: Path) -> tuple[dict[str, Any], list[Box]]:
    with path.open("r", encoding="utf-8") as handle:
        base = json.load(handle)
    entries = base["certificate"]["unresolved_boxes"]
    boxes = [
        Box(
            float(entry["q0"]),
            float(entry["q1"]),
            float(entry["theta0"]),
            float(entry["theta1"]),
            int(entry["depth"]),
        )
        for entry in entries
    ]
    return base, boxes


def unresolved_entry(
    box_value: Box,
    *,
    rho: float | None,
    d_rho: float | None,
    condition: float | None,
    margin: float | None,
    reason: str,
) -> dict[str, float | int | str | None]:
    return {
        "q0": box_value.q0,
        "q1": box_value.q1,
        "theta0": box_value.t0,
        "theta1": box_value.t1,
        "depth": box_value.depth,
        "area_fraction": box_value.area_fraction,
        "rump_rho": rho,
        "rescaled_D_rump_rho": d_rho,
        "midpoint_condition_infinity": condition,
        "midpoint_relative_singular_margin": margin,
        "stop_reason": reason,
    }


def continue_certificate(
    base: dict[str, Any],
    initial: list[Box],
    configuration: dict[str, Any],
    *,
    additional_depth: int,
    max_boxes: int,
    progress_every: int,
) -> dict[str, Any]:
    queue: list[tuple[float, int, Box]] = []
    serial = 0
    for candidate in initial:
        heapq.heappush(queue, (-candidate.area_fraction, serial, candidate))
        serial += 1

    new_certified_count = 0
    new_certified_area = 0.0
    worst_rho = 0.0
    maximum_d_rho = 0.0
    minimum_margin = math.inf
    maximum_condition = 0.0
    unresolved: list[dict[str, float | int | str | None]] = []
    evaluated = 0
    started = time.perf_counter()

    while queue:
        _, _, candidate = heapq.heappop(queue)
        enclosure, d_rho = taylor_x_ball(candidate, configuration)
        if enclosure is None:
            rho, condition, margin = math.inf, math.inf, 0.0
        else:
            rho, condition, margin = interval.rump_bound(enclosure)
        if not rho < interval.RUMP_CEILING:
            plain_enclosure, plain_d_rho = rescaled_x_ball(candidate, configuration)
            d_rho = max(d_rho, plain_d_rho)
            if plain_enclosure is not None:
                plain_rho, plain_condition, plain_margin = interval.rump_bound(
                    plain_enclosure
                )
                if plain_rho < rho:
                    rho, condition, margin = (
                        plain_rho,
                        plain_condition,
                        plain_margin,
                    )
        evaluated += 1
        if rho < interval.RUMP_CEILING:
            new_certified_count += 1
            new_certified_area += candidate.area_fraction
            worst_rho = max(worst_rho, rho)
            maximum_d_rho = max(maximum_d_rho, d_rho)
            minimum_margin = min(minimum_margin, margin)
            maximum_condition = max(maximum_condition, condition)
        elif candidate.depth >= additional_depth:
            unresolved.append(
                unresolved_entry(
                    candidate,
                    rho=rho,
                    d_rho=d_rho,
                    condition=condition,
                    margin=margin,
                    reason="continuation_max_depth",
                )
            )
        else:
            left, right = interval.split_box(candidate)
            heapq.heappush(queue, (-left.area_fraction, serial, left))
            serial += 1
            heapq.heappush(queue, (-right.area_fraction, serial, right))
            serial += 1

        if progress_every and evaluated % progress_every == 0:
            print(
                f"progress evaluated={evaluated} queue={len(queue)} "
                f"new_certified={new_certified_count} unresolved={len(unresolved)} "
                f"new_area={new_certified_area:.12f} "
                f"elapsed_s={time.perf_counter()-started:.1f}",
                flush=True,
            )
        if evaluated >= max_boxes and queue:
            while queue:
                _, _, pending = heapq.heappop(queue)
                unresolved.append(
                    unresolved_entry(
                        pending,
                        rho=None,
                        d_rho=None,
                        condition=None,
                        margin=None,
                        reason="continuation_hard_evaluation_budget",
                    )
                )
            break

    old_partition = base["certificate"]["partition"]
    old_area = float(old_partition["certified_area_fraction"])
    total_area = old_area + new_certified_area
    unresolved_area = float(
        sum(float(entry["area_fraction"]) for entry in unresolved)
    )
    complete = not unresolved and total_area >= 1.0 - 1.0e-12
    return {
        "status": (
            "CERTIFIED-COMPACT-DOMAIN-ZERO-FREE"
            if complete
            else "RESCALED-PARTIAL-CERTIFICATE-WITH-EXPLICIT-UNRESOLVED-BOXES"
        ),
        "complete": complete,
        "domain": base["certificate"]["domain"],
        "method": {
            "matrix": "exact reduced 24x24 bipartite block",
            "rescaling": "T=T_hat E and -D^-1N=E^-1(-D_hat^-1N_hat)E",
            "correlation_control": "first-derivative interval mean-value Taylor enclosure in shared q and theta",
            "enclosure": base["certificate"]["method"]["enclosure"],
            "test": base["certificate"]["method"]["test"],
            "rump_ceiling": interval.RUMP_CEILING,
            "card_or_threshold_changes": 0,
        },
        "partition": {
            "base_certified_area_fraction": old_area,
            "base_certified_leaf_boxes": int(old_partition["certified_leaf_boxes"]),
            "input_unresolved_leaf_boxes": len(initial),
            "continuation_evaluated_boxes": evaluated,
            "continuation_new_certified_leaf_boxes": new_certified_count,
            "continuation_new_certified_area_fraction": new_certified_area,
            "combined_certified_area_fraction": total_area,
            "remaining_unresolved_area_fraction": unresolved_area,
            "remaining_unresolved_leaf_boxes": len(unresolved),
            "additional_depth_ceiling": additional_depth,
            "maximum_continuation_rump_rho": worst_rho,
            "maximum_rescaled_D_rump_rho": maximum_d_rho,
            "minimum_continuation_midpoint_relative_singular_margin": (
                minimum_margin if new_certified_count else None
            ),
            "maximum_continuation_midpoint_condition_infinity": maximum_condition,
            "elapsed_seconds": time.perf_counter() - started,
            "area_balance_residual": abs(total_area + unresolved_area - 1.0),
        },
        "unresolved_boxes": unresolved,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--base-result",
        type=Path,
        default=AUDIT_DIR / "GATE761A_NEUTRAL_24X24_INTERVAL_CERTIFICATE_RESULT.json",
    )
    parser.add_argument("--additional-depth", type=int, default=18)
    parser.add_argument("--max-boxes", type=int, default=250000)
    parser.add_argument("--progress-every", type=int, default=1000)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--summary-only", action="store_true")
    arguments = parser.parse_args()

    iv.dps = 40
    neutral_path = AUDIT_DIR / "GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py"
    parent_path = AUDIT_DIR / "GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py"
    card_path = AUDIT_DIR / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
    neutral = load_module("gate761a_neutral_rescaled", neutral_path)
    parent = load_module("gate761a_neutral_rescaled_parent", parent_path)
    with card_path.open("r", encoding="utf-8") as handle:
        card = json.load(handle)
    configuration = neutral.load_configuration(card, parent)
    interval.corrected_local_ledger(neutral)

    validation = validate_rescaling(neutral, parent, configuration)
    if not validation["pass"]:
        raise AssertionError(json.dumps(validation, indent=2))
    base, unresolved = read_unresolved_boxes(arguments.base_result)
    result = continue_certificate(
        base,
        unresolved,
        configuration,
        additional_depth=arguments.additional_depth,
        max_boxes=arguments.max_boxes,
        progress_every=arguments.progress_every,
    )
    payload = {
        "result": result["status"],
        "freeze": {
            "card_coefficient_changes": 0,
            "threshold_changes": 0,
            "only_in_memory_override": "derived lower conjugate Majorana pairing sign",
        },
        "rescaling_validation": validation,
        "certificate": result,
        "hashes": {
            arguments.base_result.name: sha256(arguments.base_result),
            card_path.name: sha256(card_path),
            neutral_path.name: sha256(neutral_path),
            parent_path.name: sha256(parent_path),
            Path(__file__).name: sha256(Path(__file__).resolve()),
        },
        "scope": {
            "compact_euclidean_magnitude_zero_exclusion": result["complete"],
            "eta_or_pfaffian_orientation": False,
            "minkowski_residues": False,
            "gate_761_reentry_licensed": False,
            "canonical_edits": 0,
        },
    }
    rendered = json.dumps(payload, indent=2, sort_keys=True, allow_nan=False)
    if arguments.output:
        arguments.output.write_text(rendered + "\n", encoding="utf-8")
    if arguments.summary_only:
        print(json.dumps({
            "result": payload["result"],
            "rescaling_validation_pass": validation["pass"],
            "partition": result["partition"],
            "hashes": payload["hashes"],
        }, indent=2, sort_keys=True, allow_nan=False))
    else:
        print(rendered)
    if not result["complete"]:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
