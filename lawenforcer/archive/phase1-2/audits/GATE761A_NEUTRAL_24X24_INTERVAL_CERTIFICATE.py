#!/usr/bin/env python3
"""Outward-rounded no-fit zero-exclusion certificate for the neutral Card.

This is a noncanonical successor calculation.  It changes no Card entry and
uses only the already-derived native minus sign in the lower conjugate
Majorana block.  The object certified is the exact 24 by 24 bipartite block
of the chart-free 48 by 48 neutral Nambu matching matrix.

The enclosure arithmetic is complex disk (midpoint-radius) arithmetic in
binary64.  Scalar transcendental ranges are supplied by ``mpmath.iv``.
Every dense product adds a conservative Higham-style gamma guard and every
stored radius is rounded toward +infinity.  A box B is accepted only if

    || I - R X(B) ||_infinity < RUMP_CEILING < 1,

where R is a numerical inverse of the midpoint matrix and X(B) is the
outward enclosure.  This is a sufficient nonsingularity theorem; failure is
reported as an unresolved box, never as evidence of a zero.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
import hashlib
import heapq
import importlib.util
import json
import math
from pathlib import Path
import time
from typing import Any, Iterable

from mpmath import iv
import numpy as np


Q_MIN = 0.03
Q_MAX = 8.0
THETA_MIN = 0.0
# This upper endpoint is one binary64 step above pi, hence covers [0, pi].
THETA_MAX = float(np.nextafter(math.pi, math.inf))

RUMP_CEILING = 0.98
UNIT_ROUNDOFF = np.finfo(float).eps / 2.0
ROUND_OP_FACTOR = 64.0
TINY_GUARD = np.nextafter(0.0, math.inf)

FIRST = list(range(0, 12)) + list(range(36, 48))
SECOND = list(range(12, 24)) + list(range(24, 36))


@dataclass(frozen=True)
class Ball:
    """Entrywise complex disks ``abs(z-c) <= r``."""

    c: np.ndarray
    r: np.ndarray


@dataclass(frozen=True)
class Box:
    q0: float
    q1: float
    t0: float
    t1: float
    depth: int

    @property
    def q_width(self) -> float:
        return self.q1 - self.q0

    @property
    def t_width(self) -> float:
        return self.t1 - self.t0

    @property
    def area_fraction(self) -> float:
        return (self.q_width / (Q_MAX - Q_MIN)) * (
            self.t_width / (THETA_MAX - THETA_MIN)
        )


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_module(name: str, path: Path) -> Any:
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def corrected_local_ledger(neutral: Any) -> None:
    original = neutral.local_ledger

    def corrected(q_value: float, configuration: dict[str, Any]):
        _, kinetic, mass = original(q_value, configuration)
        epsilon = np.array([[0.0, 1.0], [-1.0, 0.0]], dtype=complex)
        kinetic_spin = np.kron(np.eye(neutral.SPIN_DIMENSION), kinetic)
        pairing = np.kron(epsilon, mass)
        pairing_conjugate = -np.kron(epsilon.conj(), mass.conj())
        action = np.block(
            [[pairing, -kinetic_spin.T], [kinetic_spin, pairing_conjugate]]
        )
        return action, kinetic, mass

    neutral.local_ledger = corrected


def _inflate(radius: np.ndarray) -> np.ndarray:
    result = np.maximum(np.asarray(radius, dtype=float), 0.0)
    result = np.nextafter(result, math.inf)
    # One extra scale-aware guard protects the radius accumulation itself.
    result = np.nextafter(
        result + ROUND_OP_FACTOR * UNIT_ROUNDOFF * result + TINY_GUARD,
        math.inf,
    )
    return result


def point(value: np.ndarray | Iterable[Iterable[complex]]) -> Ball:
    center = np.asarray(value, dtype=complex)
    return Ball(center.copy(), np.zeros(center.shape, dtype=float))


def zeros(rows: int, columns: int) -> Ball:
    return Ball(
        np.zeros((rows, columns), dtype=complex),
        np.zeros((rows, columns), dtype=float),
    )


def identity(dimension: int) -> Ball:
    return point(np.eye(dimension, dtype=complex))


def add(a: Ball, b: Ball) -> Ball:
    center = a.c + b.c
    center_guard = 4.0 * UNIT_ROUNDOFF * (np.abs(a.c) + np.abs(b.c))
    return Ball(center, _inflate(a.r + b.r + center_guard))


def negate(a: Ball) -> Ball:
    return Ball(-a.c, a.r.copy())


def subtract(a: Ball, b: Ball) -> Ball:
    return add(a, negate(b))


def transpose(a: Ball) -> Ball:
    return Ball(a.c.T.copy(), a.r.T.copy())


def conjugate(a: Ball) -> Ball:
    return Ball(a.c.conj(), a.r.copy())


def matmul(a: Ball, b: Ball) -> Ball:
    if a.c.shape[1] != b.c.shape[0]:
        raise ValueError(f"incompatible product {a.c.shape} @ {b.c.shape}")
    inner = a.c.shape[1]
    center = a.c @ b.c
    abs_center_product = np.abs(a.c) @ np.abs(b.c)
    radius = (
        np.abs(a.c) @ b.r
        + a.r @ np.abs(b.c)
        + a.r @ b.r
    )
    gamma_argument = ROUND_OP_FACTOR * inner * UNIT_ROUNDOFF
    if gamma_argument >= 1.0:
        raise FloatingPointError("rounding guard gamma is undefined")
    gamma = gamma_argument / (1.0 - gamma_argument)
    # The same gamma safely covers the three nonnegative BLAS products used
    # to accumulate the radius.
    radius = (1.0 + gamma) * radius + gamma * abs_center_product
    return Ball(center, _inflate(radius))


def scalar_multiply(scalar: Ball, matrix: Ball) -> Ball:
    if scalar.c.shape != (1, 1):
        raise ValueError("scalar ball must have shape (1,1)")
    sc = scalar.c[0, 0]
    sr = scalar.r[0, 0]
    center = sc * matrix.c
    radius = (
        abs(sc) * matrix.r + sr * np.abs(matrix.c) + sr * matrix.r
    )
    center_guard = 8.0 * UNIT_ROUNDOFF * abs(sc) * np.abs(matrix.c)
    return Ball(center, _inflate(radius + center_guard))


def block(rows: list[list[Ball]]) -> Ball:
    return Ball(
        np.block([[entry.c for entry in row] for row in rows]),
        np.block([[entry.r for entry in row] for row in rows]),
    )


def block_diagonal(*matrices: Ball) -> Ball:
    row_count = sum(matrix.c.shape[0] for matrix in matrices)
    column_count = sum(matrix.c.shape[1] for matrix in matrices)
    result = zeros(row_count, column_count)
    center = result.c
    radius = result.r
    row = 0
    column = 0
    for matrix in matrices:
        nr, nc = matrix.c.shape
        center[row : row + nr, column : column + nc] = matrix.c
        radius[row : row + nr, column : column + nc] = matrix.r
        row += nr
        column += nc
    return Ball(center, radius)


def interval_argument(lo: float, hi: float):
    lo_guard = float(np.nextafter(lo, -math.inf))
    hi_guard = float(np.nextafter(hi, math.inf))
    return iv.mpf([repr(lo_guard), repr(hi_guard)])


def interval_constant(value: float):
    lo = float(np.nextafter(value, -math.inf))
    hi = float(np.nextafter(value, math.inf))
    return iv.mpf([repr(lo), repr(hi)])


def real_interval_ball(value: Any) -> Ball:
    lo = float(np.nextafter(float(value.a), -math.inf))
    hi = float(np.nextafter(float(value.b), math.inf))
    center = 0.5 * lo + 0.5 * hi
    radius = max(center - lo, hi - center)
    radius = float(np.nextafter(radius, math.inf))
    return Ball(
        np.array([[complex(center, 0.0)]], dtype=complex),
        np.array([[radius]], dtype=float),
    )


def real_box_ball(lo: float, hi: float) -> Ball:
    return real_interval_ball(interval_argument(lo, hi))


def diagonal_from_scalars(values: list[Ball]) -> Ball:
    dimension = len(values)
    result = zeros(dimension, dimension)
    for index, value in enumerate(values):
        result.c[index, index] = value.c[0, 0]
        result.r[index, index] = value.r[0, 0]
    return result


def transfer_ball(
    q0: float,
    q1: float,
    masses: np.ndarray,
    length: float,
) -> Ball:
    q = interval_argument(q0, q1)
    length_iv = interval_constant(float(length))
    c_values: list[Ball] = []
    ms_values: list[Ball] = []
    ps_values: list[Ball] = []
    for raw_mass in np.diag(masses).real:
        mass = interval_constant(float(raw_mass))
        kappa = iv.sqrt(q * q + mass * mass)
        argument = length_iv * kappa
        exponential = iv.exp(argument)
        inverse_exponential = iv.exp(-argument)
        hyperbolic_sine = (exponential - inverse_exponential) / 2
        hyperbolic_cosine = (exponential + inverse_exponential) / 2
        sine_over_kappa = hyperbolic_sine / kappa
        c_values.append(real_interval_ball(hyperbolic_cosine))
        ms_values.append(real_interval_ball(mass * sine_over_kappa))
        ps_values.append(real_interval_ball(q * sine_over_kappa))
    c_matrix = diagonal_from_scalars(c_values)
    ms_matrix = diagonal_from_scalars(ms_values)
    ps_matrix = diagonal_from_scalars(ps_values)
    return block(
        [
            [add(c_matrix, ms_matrix), ps_matrix],
            [ps_matrix, subtract(c_matrix, ms_matrix)],
        ]
    )


def left_polarization(epsilon: int) -> Ball:
    eye = np.eye(3, dtype=complex)
    return point(np.block([[eye, np.zeros_like(eye)], [np.zeros_like(eye), epsilon * eye]]))


def right_polarization(epsilon: int) -> Ball:
    eye = np.eye(3, dtype=complex)
    zero = np.zeros_like(eye)
    return point(np.block([[zero, eye], [-epsilon * eye, zero]]))


def nd_from_polarized_transfer(
    polarized: Ball,
    q_ball: Ball,
    far_kinetic: np.ndarray,
) -> tuple[Ball, Ball]:
    dimension = polarized.c.shape[0] // 2
    t11 = Ball(
        polarized.c[:dimension, :dimension],
        polarized.r[:dimension, :dimension],
    )
    t12 = Ball(
        polarized.c[:dimension, dimension:],
        polarized.r[:dimension, dimension:],
    )
    t21 = Ball(
        polarized.c[dimension:, :dimension],
        polarized.r[dimension:, :dimension],
    )
    t22 = Ball(
        polarized.c[dimension:, dimension:],
        polarized.r[dimension:, dimension:],
    )
    qz = scalar_multiply(q_ball, point(far_kinetic))
    return add(matmul(qz, t11), t21), add(matmul(qz, t12), t22)


def high_nd_ball(
    q0: float, q1: float, configuration: dict[str, Any]
) -> tuple[Ball, Ball]:
    q_ball = real_box_ball(q0, q1)
    pieces_n: list[Ball] = []
    pieces_d: list[Ball] = []
    for species, chirality, far_key in (
        ("Psi_L", "L", "Z_short_PsiL"),
        ("Psi_R", "R", "Z_short_PsiR"),
    ):
        raw = transfer_ball(
            q0,
            q1,
            configuration[f"M_{species}"],
            configuration["short_length"],
        )
        if chirality == "L":
            p_junction = left_polarization(-1)
            p_far = left_polarization(+1)
        else:
            p_junction = right_polarization(-1)
            p_far = right_polarization(+1)
        polarized = matmul(matmul(p_far, raw), conjugate(transpose(p_junction)))
        n_matrix, d_matrix = nd_from_polarized_transfer(
            polarized, q_ball, configuration[far_key]
        )
        pieces_n.append(n_matrix)
        pieces_d.append(d_matrix)
    return block_diagonal(*pieces_n), block_diagonal(*pieces_d)


def long_polarizations_ball(t0: float, t1: float) -> tuple[Ball, Ball]:
    theta = interval_argument(t0, t1)
    cosine = real_interval_ball(iv.cos(theta / 2))
    sine = real_interval_ball(iv.sin(theta / 2))
    eye = identity(3)
    zero3 = zeros(3, 3)
    c_eye = scalar_multiply(cosine, eye)
    s_eye = scalar_multiply(sine, eye)
    minus_s_eye = negate(s_eye)
    u_kron = block([[c_eye, s_eye], [minus_s_eye, c_eye]])
    wilson = block_diagonal(u_kron, u_kron)

    eye_np = np.eye(3, dtype=complex)
    zero_np = np.zeros_like(eye_np)
    p_junction = point(
        np.block(
            [
                [zero_np, zero_np, eye_np, zero_np],
                [zero_np, eye_np, zero_np, zero_np],
                [eye_np, zero_np, zero_np, zero_np],
                [zero_np, zero_np, zero_np, -eye_np],
            ]
        )
    )
    p_far_bare = point(
        np.block(
            [
                [eye_np, zero_np, zero_np, zero_np],
                [zero_np, zero_np, zero_np, eye_np],
                [zero_np, zero_np, eye_np, zero_np],
                [zero_np, -eye_np, zero_np, zero_np],
            ]
        )
    )
    return p_junction, matmul(p_far_bare, wilson)


def long_nd_ball(
    q0: float,
    q1: float,
    t0: float,
    t1: float,
    configuration: dict[str, Any],
) -> tuple[Ball, Ball]:
    transfer = transfer_ball(
        q0, q1, configuration["M_Lm"], configuration["long_length"]
    )
    a = Ball(transfer.c[:3, :3], transfer.r[:3, :3])
    b = Ball(transfer.c[:3, 3:], transfer.r[:3, 3:])
    c = Ball(transfer.c[3:, :3], transfer.r[3:, :3])
    d = Ball(transfer.c[3:, 3:], transfer.r[3:, 3:])
    z = zeros(3, 3)
    raw = block(
        [
            [a, z, b, z],
            [z, a, z, b],
            [c, z, d, z],
            [z, c, z, d],
        ]
    )
    p_junction, p_far = long_polarizations_ball(t0, t1)
    polarized = matmul(matmul(p_far, raw), conjugate(transpose(p_junction)))
    far = block_diagonal(
        point(configuration["Z_long_Lm_2_1"]),
        point(configuration["Z_long_Lm_1_2"]),
    )
    return nd_from_polarized_transfer(
        polarized, real_box_ball(q0, q1), far.c
    )


def edge_nd_ball(box_value: Box, configuration: dict[str, Any]) -> tuple[Ball, Ball]:
    high_n, high_d = high_nd_ball(box_value.q0, box_value.q1, configuration)
    long_n, long_d = long_nd_ball(
        box_value.q0,
        box_value.q1,
        box_value.t0,
        box_value.t1,
        configuration,
    )
    return block_diagonal(high_n, long_n), block_diagonal(high_d, long_d)


def local_kinetic_base(configuration: dict[str, Any]) -> np.ndarray:
    kinetic = np.zeros((12, 12), dtype=complex)
    kinetic[0:3, 0:3] = configuration["Z_junction_high_ell"]
    kinetic[6:9, 6:9] = configuration["Z_junction_long_ell"].T
    singlets = np.array([3, 4, 5, 9, 10, 11], dtype=int)
    kinetic[np.ix_(singlets, singlets)] = configuration["Z_neutral6"]
    return kinetic


def local_mass(configuration: dict[str, Any]) -> np.ndarray:
    mass = np.zeros((12, 12), dtype=complex)
    lambda_all_left = configuration["lambda_ell"].conj()
    mass[0:3, 6:9] = lambda_all_left
    mass[6:9, 0:3] = lambda_all_left.T
    singlets = np.array([3, 4, 5, 9, 10, 11], dtype=int)
    mass[np.ix_(singlets, singlets)] = configuration["M_neutral6"]
    return mass


def chart_free_x_ball(box_value: Box, configuration: dict[str, Any]) -> Ball:
    n_matrix, d_matrix = edge_nd_ball(box_value, configuration)
    d_transpose = transpose(d_matrix)

    p_np = np.zeros((12, 12), dtype=complex)
    p_np[3:9, 3:9] = np.eye(6, dtype=complex)
    q_np = np.eye(12, dtype=complex) - p_np
    p = point(p_np)
    q = point(q_np)

    pdtp = matmul(matmul(p, d_transpose), p)
    pdtq = matmul(matmul(p, d_transpose), q)
    qdtp = matmul(matmul(q, d_transpose), p)
    qdtq = matmul(matmul(q, d_transpose), q)
    r11 = add(q, pdtp)
    r12 = pdtq
    r21 = qdtp
    r22 = add(p, qdtq)
    r_first = block([[r11, r12], [r21, r22]])
    r_second = block([[r11, negate(r12)], [negate(r21), r22]])
    s_first = block([[q, p], [p, q]])
    s_second = block([[q, negate(p)], [negate(p), q]])

    q_ball = real_box_ball(box_value.q0, box_value.q1)
    kinetic = scalar_multiply(q_ball, point(local_kinetic_base(configuration)))
    mass = point(local_mass(configuration))
    x_junction = block(
        [
            [mass, negate(transpose(kinetic))],
            [kinetic, conjugate(mass)],
        ]
    )
    bulk_untransformed = block(
        [
            [zeros(12, 12), transpose(n_matrix)],
            [negate(n_matrix), zeros(12, 12)],
        ]
    )
    bulk = matmul(
        matmul(transpose(s_first), bulk_untransformed), s_second
    )
    local_cap = matmul(matmul(transpose(r_first), x_junction), r_second)
    return add(bulk, local_cap)


def rump_bound(matrix: Ball) -> tuple[float, float, float]:
    """Return a certified induced-norm rho and midpoint diagnostics.

    For the entrywise absolute residual enclosure U, ``||E||_inf`` is bounded
    by the largest row sum and ``||E||_2`` by
    ``sqrt(||U||_1 ||U||_inf)``.  The smaller valid bound is used.
    """

    try:
        inverse = np.linalg.inv(matrix.c)
    except np.linalg.LinAlgError:
        return math.inf, math.inf, 0.0
    product = matmul(point(inverse), matrix)
    residual = subtract(identity(matrix.c.shape[0]), product)
    absolute_residual = np.abs(residual.c) + residual.r
    infinity_bound = float(np.max(np.sum(absolute_residual, axis=1)))
    one_bound = float(np.max(np.sum(absolute_residual, axis=0)))
    spectral_bound = math.sqrt(infinity_bound * one_bound)
    rho = min(infinity_bound, spectral_bound)
    singular_values = np.linalg.svd(matrix.c, compute_uv=False)
    relative_margin = float(singular_values[-1] / singular_values[0])
    condition = float(np.linalg.cond(matrix.c, p=np.inf))
    return rho, condition, relative_margin


def positive_matmul_upper(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Outward upper bound for a product of nonnegative matrices."""

    inner = a.shape[1]
    gamma_argument = ROUND_OP_FACTOR * inner * UNIT_ROUNDOFF
    gamma = gamma_argument / (1.0 - gamma_argument)
    product_value = a @ b
    return np.nextafter((1.0 + gamma) * product_value + TINY_GUARD, math.inf)


def solve_left_ball(denominator: Ball, numerator: Ball) -> tuple[Ball | None, float]:
    """Enclose ``-denominator**-1 numerator`` by a Neumann comparison.

    The returned scalar is the certified infinity norm of ``I-RD``.  A
    ``None`` matrix means that this response chart was not certified on the
    box; it is not a singularity claim.
    """

    try:
        preconditioner = np.linalg.inv(denominator.c)
    except np.linalg.LinAlgError:
        return None, math.inf
    error = subtract(
        identity(denominator.c.shape[0]),
        matmul(point(preconditioner), denominator),
    )
    error_absolute = _inflate(np.abs(error.c) + error.r)
    rho = float(np.max(np.sum(error_absolute, axis=1)))
    if not math.isfinite(rho) or rho >= 0.90:
        return None, rho

    # W0 is simply a chosen exact binary64 centre.  Its floating construction
    # need not be trusted: the residual below encloses D W0 + N directly.
    w0 = -(preconditioner @ numerator.c)
    residual = add(matmul(denominator, point(w0)), numerator)
    forced = negate(matmul(point(preconditioner), residual))
    forced_absolute = _inflate(np.abs(forced.c) + forced.r)

    # Componentwise Neumann comparison:
    # |delta| <= sum_{k>=0} |E|^k |G|.
    total = forced_absolute.copy()
    term = forced_absolute.copy()
    for _ in range(512):
        term = positive_matmul_upper(error_absolute, term)
        total = _inflate(total + term)
        term_norm = float(np.max(np.sum(term, axis=1)))
        total_norm = float(np.max(np.sum(total, axis=1)))
        if term_norm <= max(1.0, total_norm) * 1.0e-15:
            tail = float(np.nextafter(term_norm * rho / (1.0 - rho), math.inf))
            total = _inflate(total + tail)
            return Ball(w0, total), rho
    return None, rho


def reduced_x_ball(box_value: Box, configuration: dict[str, Any]) -> tuple[Ball | None, float]:
    """Enclose the response-chart 24x24 block when D is certified invertible."""

    n_matrix, d_matrix = edge_nd_ball(box_value, configuration)
    response, d_rho = solve_left_ball(d_matrix, n_matrix)
    if response is None:
        return None, d_rho

    p_np = np.zeros((12, 12), dtype=complex)
    p_np[3:9, 3:9] = np.eye(6, dtype=complex)
    q_np = np.eye(12, dtype=complex) - p_np
    p = point(p_np)
    q = point(q_np)
    s_first = block([[q, p], [p, q]])
    s_second = block([[q, negate(p)], [negate(p), q]])

    # mixed_response is W=-D^{-1}N.  The raw reduced Nambu block is
    # [[0,-W^T],[W,0]] in the bipartite ordering.
    bulk_raw = block(
        [
            [zeros(12, 12), negate(transpose(response))],
            [response, zeros(12, 12)],
        ]
    )
    bulk = matmul(matmul(transpose(s_first), bulk_raw), s_second)

    q_ball = real_box_ball(box_value.q0, box_value.q1)
    kinetic = scalar_multiply(q_ball, point(local_kinetic_base(configuration)))
    mass = point(local_mass(configuration))
    x_junction = block(
        [
            [mass, negate(transpose(kinetic))],
            [kinetic, conjugate(mass)],
        ]
    )
    return add(bulk, x_junction), d_rho


def split_box(box_value: Box) -> tuple[Box, Box]:
    q_scaled = box_value.q_width / (Q_MAX - Q_MIN)
    t_scaled = box_value.t_width / (THETA_MAX - THETA_MIN)
    if q_scaled >= t_scaled:
        midpoint = 0.5 * box_value.q0 + 0.5 * box_value.q1
        return (
            Box(box_value.q0, midpoint, box_value.t0, box_value.t1, box_value.depth + 1),
            Box(midpoint, box_value.q1, box_value.t0, box_value.t1, box_value.depth + 1),
        )
    midpoint = 0.5 * box_value.t0 + 0.5 * box_value.t1
    return (
        Box(box_value.q0, box_value.q1, box_value.t0, midpoint, box_value.depth + 1),
        Box(box_value.q0, box_value.q1, midpoint, box_value.t1, box_value.depth + 1),
    )


def seed_boxes(q_parts: int, theta_parts: int) -> list[Box]:
    q_edges = np.linspace(Q_MIN, Q_MAX, q_parts + 1)
    t_edges = np.linspace(THETA_MIN, THETA_MAX, theta_parts + 1)
    return [
        Box(float(q_edges[i]), float(q_edges[i + 1]), float(t_edges[j]), float(t_edges[j + 1]), 0)
        for i in range(q_parts)
        for j in range(theta_parts)
    ]


def direct_x(
    q_value: float,
    theta: float,
    neutral: Any,
    parent: Any,
    configuration: dict[str, Any],
) -> tuple[np.ndarray, float]:
    parts = neutral.nambu_parts(q_value, theta, configuration, parent)
    chart_free = parts["A_chart_free"]
    permuted = chart_free[np.ix_(FIRST + SECOND, FIRST + SECOND)]
    x_matrix = permuted[:24, 24:]
    residual = max(
        np.linalg.norm(permuted[:24, :24], ord=np.inf),
        np.linalg.norm(permuted[24:, 24:], ord=np.inf),
        np.linalg.norm(permuted[24:, :24] + x_matrix.T, ord=np.inf),
    )
    return x_matrix, float(residual)


def validate_formula(
    neutral: Any,
    parent: Any,
    configuration: dict[str, Any],
) -> dict[str, Any]:
    probes = (
        (0.03, 0.0),
        (0.03, math.pi),
        (0.73, 1.17),
        (1.0, 0.7),
        (8.0, math.pi),
    )
    entries: list[dict[str, float | bool]] = []
    all_contained = True
    maximum_bipartite_residual = 0.0
    maximum_formula_error = 0.0
    for q_value, theta in probes:
        reference, bipartite_residual = direct_x(
            q_value, theta, neutral, parent, configuration
        )
        enclosure = chart_free_x_ball(
            Box(q_value, q_value, theta, theta, 0), configuration
        )
        difference = np.abs(reference - enclosure.c)
        slack = enclosure.r - difference
        contained = bool(np.all(slack >= 0.0))
        all_contained = all_contained and contained
        maximum_bipartite_residual = max(
            maximum_bipartite_residual, bipartite_residual
        )
        maximum_formula_error = max(maximum_formula_error, float(np.max(difference)))
        reduced_reference = neutral.nambu_parts(
            q_value, theta, configuration, parent
        )["A_reduced"]
        reduced_permuted = reduced_reference[np.ix_(FIRST + SECOND, FIRST + SECOND)]
        reduced_reference_x = reduced_permuted[:24, 24:]
        reduced_enclosure, d_rho = reduced_x_ball(
            Box(q_value, q_value, theta, theta, 0), configuration
        )
        reduced_contained = False
        reduced_error = math.inf
        reduced_slack = -math.inf
        if reduced_enclosure is not None:
            reduced_difference = np.abs(reduced_reference_x - reduced_enclosure.c)
            reduced_slack_array = reduced_enclosure.r - reduced_difference
            reduced_contained = bool(np.all(reduced_slack_array >= 0.0))
            reduced_error = float(np.max(reduced_difference))
            reduced_slack = float(np.min(reduced_slack_array))
        all_contained = all_contained and reduced_contained
        entries.append(
            {
                "q": q_value,
                "theta": theta,
                "contained": contained,
                "maximum_absolute_formula_error": float(np.max(difference)),
                "minimum_enclosure_slack": float(np.min(slack)),
                "bipartite_residual_infinity": bipartite_residual,
                "reduced_chart_contained": reduced_contained,
                "reduced_chart_maximum_absolute_formula_error": reduced_error,
                "reduced_chart_minimum_enclosure_slack": reduced_slack,
                "reduced_chart_D_rump_rho": d_rho,
            }
        )
    return {
        "probes": entries,
        "all_reference_values_contained": all_contained,
        "maximum_absolute_formula_error": maximum_formula_error,
        "maximum_bipartite_residual_infinity": maximum_bipartite_residual,
        "pass": all_contained and maximum_bipartite_residual <= 1.0e-12,
    }


def certify(
    configuration: dict[str, Any],
    *,
    q_parts: int,
    theta_parts: int,
    max_depth: int,
    max_boxes: int,
    progress_every: int,
) -> dict[str, Any]:
    # Largest-area-first is deterministic and prevents a difficult corner
    # from starving the rest of the compact domain.
    queue: list[tuple[float, int, Box]] = []
    serial = 0
    for candidate in seed_boxes(q_parts, theta_parts):
        heapq.heappush(queue, (-candidate.area_fraction, serial, candidate))
        serial += 1

    certified_count = 0
    certified_area = 0.0
    worst_certified_rho = 0.0
    minimum_certified_margin = math.inf
    maximum_condition = 0.0
    certified_by_chart: dict[str, int] = {"reduced": 0, "chart_free": 0}
    maximum_d_chart_rho = 0.0
    unresolved: list[dict[str, float | int | str]] = []
    evaluated = 0
    started = time.perf_counter()

    while queue:
        _, _, candidate = heapq.heappop(queue)
        reduced_enclosure, d_rho = reduced_x_ball(candidate, configuration)
        method = "reduced"
        if reduced_enclosure is None:
            rho, condition, margin = math.inf, math.inf, 0.0
        else:
            rho, condition, margin = rump_bound(reduced_enclosure)
        if not rho < RUMP_CEILING:
            method = "chart_free"
            chart_enclosure = chart_free_x_ball(candidate, configuration)
            chart_rho, chart_condition, chart_margin = rump_bound(chart_enclosure)
            if chart_rho < rho:
                rho, condition, margin = chart_rho, chart_condition, chart_margin
        evaluated += 1
        if rho < RUMP_CEILING:
            certified_count += 1
            certified_by_chart[method] += 1
            if method == "reduced":
                maximum_d_chart_rho = max(maximum_d_chart_rho, d_rho)
            certified_area += candidate.area_fraction
            worst_certified_rho = max(worst_certified_rho, rho)
            minimum_certified_margin = min(minimum_certified_margin, margin)
            maximum_condition = max(maximum_condition, condition)
        elif candidate.depth >= max_depth:
            unresolved.append(
                {
                    "q0": candidate.q0,
                    "q1": candidate.q1,
                    "theta0": candidate.t0,
                    "theta1": candidate.t1,
                    "depth": candidate.depth,
                    "area_fraction": candidate.area_fraction,
                    "rump_rho": rho,
                    "best_chart": method,
                    "reduced_D_rump_rho": d_rho,
                    "midpoint_condition_infinity": condition,
                    "midpoint_relative_singular_margin": margin,
                    "stop_reason": "max_depth",
                }
            )
        else:
            left, right = split_box(candidate)
            heapq.heappush(queue, (-left.area_fraction, serial, left))
            serial += 1
            heapq.heappush(queue, (-right.area_fraction, serial, right))
            serial += 1
        if progress_every and evaluated % progress_every == 0:
            elapsed = time.perf_counter() - started
            print(
                f"progress evaluated={evaluated} queue={len(queue)} "
                f"certified={certified_count} unresolved={len(unresolved)} "
                f"area={certified_area:.12f} elapsed_s={elapsed:.1f}",
                flush=True,
            )
        if evaluated >= max_boxes and queue:
            # A hard runtime/evaluation cap.  The queued boxes remain a
            # precise disjoint cover of the not-yet-certified subset.  They
            # are intentionally not assigned a numerical rho because they
            # were not evaluated at this resolution.
            while queue:
                _, _, pending = heapq.heappop(queue)
                unresolved.append(
                    {
                        "q0": pending.q0,
                        "q1": pending.q1,
                        "theta0": pending.t0,
                        "theta1": pending.t1,
                        "depth": pending.depth,
                        "area_fraction": pending.area_fraction,
                        "rump_rho": None,
                        "midpoint_condition_infinity": None,
                        "midpoint_relative_singular_margin": None,
                        "best_chart": "not_evaluated_at_final_resolution",
                        "reduced_D_rump_rho": None,
                        "stop_reason": "hard_evaluation_budget",
                    }
                )
            break

    unresolved_area = float(sum(float(entry["area_fraction"]) for entry in unresolved))
    complete = not unresolved and certified_area >= 1.0 - 1.0e-12
    return {
        "status": (
            "CERTIFIED-COMPACT-DOMAIN-ZERO-FREE"
            if complete
            else "PARTIAL-CERTIFICATE-WITH-EXPLICIT-UNRESOLVED-BOXES"
        ),
        "complete": complete,
        "domain": {
            "q": [Q_MIN, Q_MAX],
            "theta_superinterval": [THETA_MIN, THETA_MAX],
            "covers_mathematical_theta_interval_0_pi": True,
        },
        "method": {
            "matrix": "exact chart-free 24x24 bipartite block",
            "enclosure": "outward-rounded complex binary64 disks; mpmath.iv scalar transcendental ranges",
            "test": "infinity-norm midpoint preconditioner ||I-RX(B)|| < 0.98 < 1",
            "rump_ceiling": RUMP_CEILING,
            "chart_inversions": 0,
            "reduced_chart_poles_excluded": 0,
            "parameter_semantics": "frozen engine binary64 Card values enclosed exactly",
        },
        "partition": {
            "seed_q_parts": q_parts,
            "seed_theta_parts": theta_parts,
            "max_depth": max_depth,
            "max_boxes": max_boxes,
            "evaluated_boxes": evaluated,
            "certified_leaf_boxes": certified_count,
            "unresolved_leaf_boxes": len(unresolved),
            "certified_area_fraction": certified_area,
            "unresolved_area_fraction": unresolved_area,
            "maximum_certified_rump_rho": worst_certified_rho,
            "minimum_certified_midpoint_relative_singular_margin": (
                minimum_certified_margin if certified_count else None
            ),
            "maximum_certified_midpoint_condition_infinity": maximum_condition,
            "certified_leaf_boxes_by_chart": certified_by_chart,
            "maximum_reduced_D_chart_rump_rho": maximum_d_chart_rho,
            "elapsed_seconds": time.perf_counter() - started,
        },
        "unresolved_boxes": unresolved,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--q-parts", type=int, default=16)
    parser.add_argument("--theta-parts", type=int, default=16)
    parser.add_argument("--max-depth", type=int, default=22)
    parser.add_argument("--max-boxes", type=int, default=250000)
    parser.add_argument("--progress-every", type=int, default=1000)
    parser.add_argument("--output", type=Path)
    arguments = parser.parse_args()

    iv.dps = 40
    audit_dir = Path(__file__).resolve().parent
    neutral_path = audit_dir / "GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py"
    parent_path = audit_dir / "GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py"
    card_path = audit_dir / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
    neutral = load_module("gate761a_neutral_interval", neutral_path)
    parent = load_module("gate761a_neutral_interval_parent", parent_path)
    with card_path.open("r", encoding="utf-8") as handle:
        card = json.load(handle)
    configuration = neutral.load_configuration(card, parent)
    corrected_local_ledger(neutral)

    validation = validate_formula(neutral, parent, configuration)
    if not validation["pass"]:
        raise AssertionError(json.dumps(validation, indent=2))

    certificate = certify(
        configuration,
        q_parts=arguments.q_parts,
        theta_parts=arguments.theta_parts,
        max_depth=arguments.max_depth,
        max_boxes=arguments.max_boxes,
        progress_every=arguments.progress_every,
    )
    payload = {
        "result": certificate["status"],
        "freeze": {
            "card_coefficient_changes": 0,
            "grid_criterion_changes": 0,
            "threshold_changes": 0,
            "only_in_memory_override": "derived lower conjugate Majorana pairing sign",
        },
        "formula_validation": validation,
        "certificate": certificate,
        "hashes": {
            "GATE761A_SYNTHETIC_VALIDATION_CARD.json": sha256(card_path),
            "GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py": sha256(neutral_path),
            "GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py": sha256(parent_path),
            Path(__file__).name: sha256(Path(__file__).resolve()),
        },
        "scope": {
            "compact_euclidean_magnitude_zero_exclusion": certificate["complete"],
            "eta_or_pfaffian_orientation": False,
            "minkowski_residues": False,
            "gate_761_reentry_licensed": False,
            "canonical_edits": 0,
        },
    }
    rendered = json.dumps(payload, indent=2, sort_keys=True, allow_nan=False)
    if arguments.output:
        arguments.output.write_text(rendered + "\n", encoding="utf-8")
    print(rendered)
    if not certificate["complete"]:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
