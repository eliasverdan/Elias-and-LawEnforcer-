#!/usr/bin/env python3
"""Numerical selector-capability helpers for Script 474.

The functions in this module have no import-time side effects.  They evaluate
the registered degree-11/12 Reynolds seeds and their first two directional
derivatives, construct the quotient by the radial and SO(3) directions, and
run the deterministic local-minimum search frozen in the Script-474 gate.

All Reynolds quantities used by the search are *averages* over W(E6).  This
differs from the integral unnormalised sums used by the basis certificate only
by the common positive factor 51,840 and greatly improves conditioning.
"""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from fractions import Fraction
from hashlib import sha256
from math import ceil, gcd, lcm
from multiprocessing import get_context
from typing import Any, Sequence

import numpy as np


PAIRS = np.asarray(
    [(i, j) for i in range(6) for j in range(i, 6)], dtype=np.int64
)
TRIPLES = np.asarray(
    [(i, j, k) for i in range(6) for j in range(i + 1, 6) for k in range(j + 1, 6)],
    dtype=np.int64,
)
ODD_DIRECTIONS = (
    np.asarray((1.0, 0.0)),
    np.asarray((0.0, 1.0)),
    np.asarray((1.0, 1.0)),
    np.asarray((1.0, -1.0)),
)
MUS = (1.0e-2, 1.0e-3, 1.0e-4, 1.0e-5)
FROZEN_TARGET_PARTITIONS = ((0, 8), (8, 16), (16, 24), (24, 32))
PARALLEL_REDUCER_LABEL = "lowest_target_then_registered_local_order"

# Off by default and never changed by Script 474.  They allow a review run to
# inspect the first angular candidate without silently advancing to a later
# preregistered target.
SEARCH_PROGRESS = False
DIAGNOSTIC_STOP_AFTER_FIRST_ANGULAR = False


@dataclass(frozen=True)
class QuotientFrame:
    q: float
    exact_tangent: np.ndarray
    tangent: np.ndarray
    normal: np.ndarray
    orbit: np.ndarray


@dataclass(frozen=True)
class JetBundle:
    values: np.ndarray
    gradients: np.ndarray
    hessians: np.ndarray
    constrained_hessians: np.ndarray
    degrees: np.ndarray


def _empty_result(generic_record: dict[str, np.ndarray], reason: str) -> dict[str, Any]:
    return {
        "search_executed": True,
        "search_reason": reason,
        "conditional_local_witness_found": False,
        "conditional_global_minimum_proved": False,
        "coercive_potential_certified": False,
        "complete_cone_obstruction_proved": False,
        "target_index": -1,
        "target": np.empty((0, 3), dtype=np.int64),
        "odd_coefficients": np.empty(0, dtype=np.float64),
        "degree12_coefficients": np.empty(0, dtype=np.float64),
        "odd_value": np.asarray(np.nan),
        "tangent_basis": np.empty((18, 0), dtype=np.float64),
        "orbit_tangents": np.empty((18, 0), dtype=np.float64),
        "angular_hessian_eigenvalues": np.empty(0, dtype=np.float64),
        "normal_hessian_eigenvalues": np.empty(0, dtype=np.float64),
        "full_hessian_eigenvalues": np.empty(0, dtype=np.float64),
        "stationarity_residual": np.asarray(np.nan),
        "relative_angular_gap": np.asarray(np.nan),
        "orbit_gradient_residual": np.asarray(np.nan),
        "orbit_hessian_residual": np.asarray(np.nan),
        "full_gradient_residual": np.asarray(np.nan),
        "derivative_refinement_verified": False,
        "coercivity_bound_verified": False,
        "full_hessian_recomputed": False,
        "generic_target_count": int(np.count_nonzero(generic_record["generic_flags"])),
        "serialized_arrays": {},
    }


def _integer_nullspace(matrix: np.ndarray) -> np.ndarray:
    """Return a primitive integer basis for the exact rational nullspace."""

    raw = np.asarray(matrix, dtype=np.int64)
    rows = [[Fraction(int(value)) for value in row] for row in raw]
    m, n = raw.shape
    pivot_columns: list[int] = []
    pivot_row = 0
    for column in range(n):
        selected = next(
            (row for row in range(pivot_row, m) if rows[row][column]), None
        )
        if selected is None:
            continue
        rows[pivot_row], rows[selected] = rows[selected], rows[pivot_row]
        scale = rows[pivot_row][column]
        rows[pivot_row] = [value / scale for value in rows[pivot_row]]
        for row in range(m):
            if row == pivot_row or not rows[row][column]:
                continue
            multiple = rows[row][column]
            rows[row] = [
                left - multiple * right
                for left, right in zip(rows[row], rows[pivot_row])
            ]
        pivot_columns.append(column)
        pivot_row += 1
        if pivot_row == m:
            break
    free_columns = [column for column in range(n) if column not in pivot_columns]
    answer = np.zeros((n, len(free_columns)), dtype=np.int64)
    for basis_id, free in enumerate(free_columns):
        vector = [Fraction(0) for _ in range(n)]
        vector[free] = Fraction(1)
        for row, pivot in enumerate(pivot_columns):
            vector[pivot] = -rows[row][free]
        denominator = 1
        for value in vector:
            denominator = lcm(denominator, value.denominator)
        integers = [int(value * denominator) for value in vector]
        divisor = 0
        for value in integers:
            divisor = gcd(divisor, abs(value))
        divisor = max(divisor, 1)
        integers = [value // divisor for value in integers]
        first = next((value for value in integers if value), 1)
        if first < 0:
            integers = [-value for value in integers]
        answer[:, basis_id] = integers
    if np.any(raw @ answer):
        raise ArithmeticError("integer nullspace construction failed")
    return answer


def quotient_frame(z: np.ndarray, cartan: np.ndarray) -> QuotientFrame:
    """Construct the exact gauge complement and a q-orthonormal frame."""

    point = np.asarray(z, dtype=np.int64).reshape(6, 3)
    a = np.asarray(cartan, dtype=np.int64)
    metric = np.kron(a, np.eye(3, dtype=np.int64))
    flat = point.reshape(18)
    q = float(flat @ metric @ flat)
    if not q > 0:
        raise ValueError("Cartan norm is not positive")
    omegas = np.asarray(
        [
            [[0, -1, 0], [1, 0, 0], [0, 0, 0]],
            [[0, 0, -1], [0, 0, 0], [1, 0, 0]],
            [[0, 0, 0], [0, 0, -1], [0, 1, 0]],
        ],
        dtype=np.int64,
    )
    orbit_exact = np.asarray([(point @ omega).reshape(18) for omega in omegas])
    constraints = np.vstack((flat @ metric, orbit_exact @ metric))
    exact_tangent = _integer_nullspace(constraints)
    if exact_tangent.shape != (18, 14):
        raise ArithmeticError(f"quotient tangent has shape {exact_tangent.shape}")

    tangent_gram = exact_tangent.T @ metric @ exact_tangent
    eigenvalues, eigenvectors = np.linalg.eigh(tangent_gram.astype(np.float64))
    if np.min(eigenvalues) <= 0:
        raise ArithmeticError("quotient tangent metric is not positive")
    tangent = exact_tangent @ (
        eigenvectors @ np.diag(eigenvalues ** -0.5) @ eigenvectors.T
    )
    # The exact nullspace basis can be moderately ill-conditioned (the worst
    # frozen target has condition number about 2.7e7).  Re-whiten the already
    # near-identity Gram matrix once so the numerical frame realizes the exact
    # quotient complement to machine precision without relaxing any guard.
    tangent_metric = tangent.T @ metric.astype(np.float64) @ tangent
    refined_values, refined_vectors = np.linalg.eigh(tangent_metric)
    if np.min(refined_values) <= 0:
        raise ArithmeticError("refined quotient tangent metric is not positive")
    tangent = tangent @ (
        refined_vectors
        @ np.diag(refined_values ** -0.5)
        @ refined_vectors.T
    )
    orbit_columns = orbit_exact.T.astype(np.float64)
    orbit_gram = orbit_columns.T @ metric @ orbit_columns
    oe, ov = np.linalg.eigh(orbit_gram)
    if np.min(oe) <= 0:
        raise ArithmeticError("SO(3) action is not locally free")
    orbit = orbit_columns @ (ov @ np.diag(oe ** -0.5) @ ov.T)
    radial = flat.astype(np.float64) / np.sqrt(q)
    normal = np.column_stack((radial, tangent))
    identity_error = np.max(
        np.abs(normal.T @ metric.astype(np.float64) @ normal - np.eye(15))
    )
    if identity_error > 2.0e-10:
        raise ArithmeticError(f"normal frame lost q-orthonormality: {identity_error}")
    return QuotientFrame(q, exact_tangent, tangent, normal, orbit)


def _triple_value(y0: np.ndarray, y1: np.ndarray, y2: np.ndarray) -> np.ndarray:
    return np.einsum("gi,gi->g", y0, np.cross(y1, y2), optimize=True)


def _generator_jets(
    y: np.ndarray,
    e: np.ndarray,
    pair_ids: Sequence[int],
    triple_ids: Sequence[int],
) -> tuple[dict[int, tuple[np.ndarray, np.ndarray, np.ndarray]], dict[int, tuple[np.ndarray, np.ndarray, np.ndarray]]]:
    pair_jets: dict[int, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
    for pair_id in pair_ids:
        i, j = (int(value) for value in PAIRS[int(pair_id)])
        yi, yj = y[:, i], y[:, j]
        ei, ej = e[:, :, i], e[:, :, j]
        value = np.einsum("gi,gi->g", yi, yj, optimize=True)
        gradient = np.einsum("gmi,gi->gm", ei, yj, optimize=True)
        gradient += np.einsum("gi,gmi->gm", yi, ej, optimize=True)
        hessian = np.einsum("gmi,gni->gmn", ei, ej, optimize=True)
        hessian += np.einsum("gmi,gni->gmn", ej, ei, optimize=True)
        pair_jets[int(pair_id)] = (value, gradient, hessian)

    epsilon = np.zeros((3, 3, 3), dtype=np.float64)
    epsilon[0, 1, 2] = epsilon[1, 2, 0] = epsilon[2, 0, 1] = 1.0
    epsilon[0, 2, 1] = epsilon[2, 1, 0] = epsilon[1, 0, 2] = -1.0
    triple_jets: dict[int, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
    for triple_id in triple_ids:
        i, j, k = (int(value) for value in TRIPLES[int(triple_id)])
        yi, yj, yk = y[:, i], y[:, j], y[:, k]
        ei, ej, ek = e[:, :, i], e[:, :, j], e[:, :, k]
        value = _triple_value(yi, yj, yk)
        gradient = np.einsum(
            "gmi,gi->gm", ei, np.cross(yj, yk), optimize=True
        )
        gradient += np.einsum(
            "gi,gmi->gm", yi, np.cross(ej, yk[:, None, :]), optimize=True
        )
        gradient += np.einsum(
            "gi,gmi->gm", yi, np.cross(yj[:, None, :], ek), optimize=True
        )
        grid_ij = np.einsum(
            "gmi,gnj,gk,ijk->gmn", ei, ej, yk, epsilon, optimize=True
        )
        grid_ik = np.einsum(
            "gmi,gj,gnk,ijk->gmn", ei, yj, ek, epsilon, optimize=True
        )
        grid_jk = np.einsum(
            "gi,gmj,gnk,ijk->gmn", yi, ej, ek, epsilon, optimize=True
        )
        hessian = grid_ij + grid_ij.transpose(0, 2, 1)
        hessian += grid_ik + grid_ik.transpose(0, 2, 1)
        hessian += grid_jk + grid_jk.transpose(0, 2, 1)
        triple_jets[int(triple_id)] = (value, gradient, hessian)
    return pair_jets, triple_jets


def _multiply_factor_jets(
    factors: list[tuple[np.ndarray, np.ndarray, np.ndarray]],
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    count, directions = factors[0][1].shape
    value = np.ones(count, dtype=np.float64)
    gradient = np.zeros((count, directions), dtype=np.float64)
    hessian = np.zeros((count, directions, directions), dtype=np.float64)
    for factor_value, factor_gradient, factor_hessian in factors:
        new_hessian = hessian * factor_value[:, None, None]
        new_hessian += gradient[:, :, None] * factor_gradient[:, None, :]
        new_hessian += factor_gradient[:, :, None] * gradient[:, None, :]
        new_hessian += value[:, None, None] * factor_hessian
        new_gradient = gradient * factor_value[:, None]
        new_gradient += value[:, None] * factor_gradient
        value = value * factor_value
        gradient = new_gradient
        hessian = new_hessian
    return value, gradient, hessian


def reynolds_basis_jets(
    z: np.ndarray,
    groups: np.ndarray,
    degree11_seeds: np.ndarray,
    degree12_seeds: np.ndarray,
    directions: np.ndarray,
    cartan: np.ndarray,
    chunk_size: int = 1024,
) -> JetBundle:
    """Evaluate all registered Reynolds averages and directional two-jets."""

    point = np.asarray(z, dtype=np.float64).reshape(6, 3)
    direction_rows = np.asarray(directions, dtype=np.float64).reshape(-1, 6, 3)
    d11 = np.asarray(degree11_seeds, dtype=np.int64)
    d12 = np.asarray(degree12_seeds, dtype=np.int64)
    seeds: list[tuple[int, int, tuple[int, ...]]] = []
    seeds.extend(
        (11, int(row[0]), tuple(int(value) for value in row[1:])) for row in d11
    )
    seeds.extend((12, -1, tuple(int(value) for value in row)) for row in d12)
    pair_ids = sorted({pair for _, _, pairs in seeds for pair in pairs})
    triple_ids = sorted({triple for _, triple, _ in seeds if triple >= 0})
    n_basis, n_directions = len(seeds), direction_rows.shape[0]
    value_sum = np.zeros(n_basis, dtype=np.float64)
    gradient_sum = np.zeros((n_basis, n_directions), dtype=np.float64)
    hessian_sum = np.zeros((n_basis, n_directions, n_directions), dtype=np.float64)

    group_array = np.asarray(groups)
    for first in range(0, group_array.shape[0], chunk_size):
        integer_chunk = group_array[first : first + chunk_size]
        chunk = integer_chunk.astype(np.float64)
        y = np.einsum("gij,jk->gik", chunk, point, optimize=True)
        e = np.einsum("gij,mjk->gmik", chunk, direction_rows, optimize=True)
        pair_jets, triple_jets = _generator_jets(
            y, e, pair_ids=pair_ids, triple_ids=triple_ids
        )
        for basis_id, (_, triple_id, seed_pairs) in enumerate(seeds):
            factors: list[tuple[np.ndarray, np.ndarray, np.ndarray]] = []
            if triple_id >= 0:
                factors.append(triple_jets[triple_id])
            factors.extend(pair_jets[pair_id] for pair_id in seed_pairs)
            value, gradient, hessian = _multiply_factor_jets(factors)
            value_sum[basis_id] += np.sum(value, dtype=np.float64)
            gradient_sum[basis_id] += np.sum(gradient, axis=0, dtype=np.float64)
            hessian_sum[basis_id] += np.sum(hessian, axis=0, dtype=np.float64)

    order = float(group_array.shape[0])
    values = value_sum / order
    gradients = gradient_sum / order
    hessians = hessian_sum / order
    degrees = np.concatenate(
        (np.full(len(d11), 11, dtype=np.int64), np.full(len(d12), 12, dtype=np.int64))
    )
    flat = point.reshape(18)
    metric = np.kron(np.asarray(cartan, dtype=np.float64), np.eye(3))
    q = float(flat @ metric @ flat)
    direction_matrix = direction_rows.reshape(n_directions, 18).T
    tangent_metric = direction_matrix.T @ metric @ direction_matrix
    constrained = hessians - (
        degrees.astype(np.float64) * values / q
    )[:, None, None] * tangent_metric[None, :, :]
    return JetBundle(values, gradients, hessians, constrained, degrees)


def reynolds_basis_values(
    z: np.ndarray,
    groups: np.ndarray,
    degree11_seeds: np.ndarray,
    degree12_seeds: np.ndarray,
    chunk_size: int = 1024,
) -> np.ndarray:
    """Evaluate the Reynolds averages without constructing derivative arrays."""

    point = np.asarray(z, dtype=np.float64).reshape(6, 3)
    d11 = np.asarray(degree11_seeds, dtype=np.int64)
    d12 = np.asarray(degree12_seeds, dtype=np.int64)
    pair_ids = sorted(
        {int(value) for row in d11 for value in row[1:]}
        | {int(value) for row in d12 for value in row}
    )
    triple_ids = sorted({int(row[0]) for row in d11})
    answer = np.zeros(len(d11) + len(d12), dtype=np.float64)
    group_array = np.asarray(groups)
    for first in range(0, group_array.shape[0], chunk_size):
        chunk = group_array[first : first + chunk_size].astype(np.float64)
        y = np.einsum("gij,jk->gik", chunk, point, optimize=True)
        pair_values: dict[int, np.ndarray] = {}
        for pair_id in pair_ids:
            i, j = PAIRS[pair_id]
            pair_values[pair_id] = np.einsum(
                "gi,gi->g", y[:, i], y[:, j], optimize=True
            )
        triple_values: dict[int, np.ndarray] = {}
        for triple_id in triple_ids:
            i, j, k = TRIPLES[triple_id]
            triple_values[triple_id] = _triple_value(y[:, i], y[:, j], y[:, k])
        for basis_id, seed in enumerate(d11):
            value = triple_values[int(seed[0])].copy()
            for pair_id in seed[1:]:
                value *= pair_values[int(pair_id)]
            answer[basis_id] += np.sum(value, dtype=np.float64)
        offset = len(d11)
        for local_id, seed in enumerate(d12):
            value = np.ones(y.shape[0], dtype=np.float64)
            for pair_id in seed:
                value *= pair_values[int(pair_id)]
            answer[offset + local_id] += np.sum(value, dtype=np.float64)
    return answer / float(group_array.shape[0])


def _derivative_refinement(
    z: np.ndarray,
    direction: np.ndarray,
    coefficients: np.ndarray,
    analytic_gradient: float,
    analytic_hessian: float,
    groups: np.ndarray,
    degree11_seeds: np.ndarray,
    degree12_seeds: np.ndarray,
) -> tuple[bool, np.ndarray]:
    """Independently check one raw directional jet at two step refinements."""

    point = np.asarray(z, dtype=np.float64)
    delta = np.asarray(direction, dtype=np.float64).reshape(6, 3)
    center_values = reynolds_basis_values(
        point, groups, degree11_seeds, degree12_seeds
    )
    center = float(np.dot(coefficients, center_values))
    errors: list[tuple[float, float]] = []
    estimates: list[tuple[float, float]] = []
    scale_gradient = max(1.0, abs(analytic_gradient), abs(center))
    scale_hessian = max(1.0, abs(analytic_hessian), abs(center))
    for step in (2.0**-6, 2.0**-7):
        plus = float(
            np.dot(
                coefficients,
                reynolds_basis_values(
                    point + step * delta,
                    groups,
                    degree11_seeds,
                    degree12_seeds,
                ),
            )
        )
        minus = float(
            np.dot(
                coefficients,
                reynolds_basis_values(
                    point - step * delta,
                    groups,
                    degree11_seeds,
                    degree12_seeds,
                ),
            )
        )
        gradient = (plus - minus) / (2.0 * step)
        hessian = (plus - 2.0 * center + minus) / step**2
        estimates.append((gradient, hessian))
        errors.append(
            (
                abs(gradient - analytic_gradient) / scale_gradient,
                abs(hessian - analytic_hessian) / scale_hessian,
            )
        )
    error_array = np.asarray(errors, dtype=np.float64)
    finite = bool(np.all(np.isfinite(error_array)))
    fine_small = bool(np.max(error_array[1]) <= 2.0e-3)
    refinement_consistent = bool(
        np.max(error_array[1]) <= max(1.25 * np.max(error_array[0]), 2.0e-6)
    )
    payload = np.column_stack((np.asarray(estimates), error_array))
    return finite and fine_small and refinement_consistent, payload


def scale_jets(jets: JetBundle) -> tuple[JetBundle, np.ndarray]:
    scales = np.maximum.reduce(
        (
            np.ones(jets.values.shape[0]),
            np.abs(jets.values),
            np.linalg.norm(jets.gradients, axis=1),
            np.linalg.norm(jets.constrained_hessians, axis=(1, 2)),
        )
    )
    return (
        JetBundle(
            jets.values / scales,
            jets.gradients / scales[:, None],
            jets.hessians / scales[:, None, None],
            jets.constrained_hessians / scales[:, None, None],
            jets.degrees.copy(),
        ),
        scales,
    )


def _sha_unit_vector(label: str, dimension: int) -> np.ndarray:
    values: list[float] = []
    counter = 0
    denominator = float(2**32 - 1)
    while len(values) < dimension:
        digest = sha256(f"{label}:{counter}".encode("ascii")).digest()
        counter += 1
        for offset in range(0, 32, 4):
            word = int.from_bytes(digest[offset : offset + 4], "little")
            values.append(2.0 * word / denominator - 1.0)
    answer = np.asarray(values[:dimension], dtype=np.float64)
    norm = np.linalg.norm(answer)
    if norm == 0:
        answer[0] = 1.0
        return answer
    return answer / norm


def _mineig_objective(
    y: np.ndarray, h0: np.ndarray, hnull: np.ndarray, mu: float
) -> tuple[float, float, np.ndarray, np.ndarray]:
    matrix = h0.copy()
    if y.size:
        matrix += np.einsum("k,kij->ij", y, hnull, optimize=True)
    eigenvalues, eigenvectors = np.linalg.eigh((matrix + matrix.T) * 0.5)
    vector = eigenvectors[:, 0]
    if y.size:
        gradient = np.einsum("i,kij,j->k", vector, hnull, vector, optimize=True)
        gradient -= mu * y
    else:
        gradient = np.empty(0, dtype=np.float64)
    objective = float(eigenvalues[0] - 0.5 * mu * np.dot(y, y))
    return objective, float(eigenvalues[0]), gradient, eigenvalues


def _registered_ascent(
    initial: np.ndarray, h0: np.ndarray, hnull: np.ndarray, mu: float
) -> tuple[np.ndarray, np.ndarray, int, float]:
    y = initial.copy()
    last_eigenvalues = np.linalg.eigvalsh(h0)
    for iteration in range(300):
        objective, _, gradient, eigenvalues = _mineig_objective(y, h0, hnull, mu)
        last_eigenvalues = eigenvalues
        gradient_norm = float(np.linalg.norm(gradient))
        if gradient_norm < 1.0e-10:
            return y, eigenvalues, iteration, gradient_norm
        accepted = False
        step = 0.25
        for _ in range(13):
            proposed = y + step * gradient
            proposed_objective, _, _, proposed_eigenvalues = _mineig_objective(
                proposed, h0, hnull, mu
            )
            if proposed_objective >= objective + 1.0e-4 * step * gradient_norm**2:
                y = proposed
                last_eigenvalues = proposed_eigenvalues
                accepted = True
                break
            step *= 0.5
        if not accepted:
            return y, last_eigenvalues, iteration + 1, gradient_norm
    _, _, gradient, eigenvalues = _mineig_objective(y, h0, hnull, mu)
    return y, eigenvalues, 300, float(np.linalg.norm(gradient))


def _svd_stationary_data(
    gradients_even: np.ndarray, odd_gradient: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray, int]:
    matrix = gradients_even.T
    right_hand_side = -odd_gradient
    u, singular_values, vh = np.linalg.svd(matrix, full_matrices=True)
    cutoff = (singular_values[0] * 1.0e-11) if singular_values.size else 0.0
    rank = int(np.count_nonzero(singular_values > cutoff))
    particular = np.zeros(matrix.shape[1], dtype=np.float64)
    if rank:
        particular = vh[:rank].T @ (
            (u[:, :rank].T @ right_hand_side) / singular_values[:rank]
        )
    nullspace = vh[rank:].T
    return particular, nullspace, singular_values, rank


def _fraction_inverse_diagonal_ceil(cartan: np.ndarray) -> np.ndarray:
    matrix = [[Fraction(int(value)) for value in row] for row in cartan]
    size = len(matrix)
    augmented = [
        row + [Fraction(int(i == j)) for j in range(size)]
        for i, row in enumerate(matrix)
    ]
    for column in range(size):
        pivot = next(row for row in range(column, size) if augmented[row][column])
        augmented[column], augmented[pivot] = augmented[pivot], augmented[column]
        scale = augmented[column][column]
        augmented[column] = [value / scale for value in augmented[column]]
        for row in range(size):
            if row == column:
                continue
            multiple = augmented[row][column]
            augmented[row] = [
                left - multiple * right
                for left, right in zip(augmented[row], augmented[column])
            ]
    diagonal = [augmented[i][size + i] for i in range(size)]
    return np.asarray(
        [(value.numerator + value.denominator - 1) // value.denominator for value in diagonal],
        dtype=np.int64,
    )


def _coercivity_bound(
    coefficients: np.ndarray, degree12_seeds: np.ndarray, cartan: np.ndarray
) -> tuple[float, np.ndarray]:
    row_bounds = _fraction_inverse_diagonal_ceil(np.asarray(cartan, dtype=np.int64))
    seed_bounds: list[int] = []
    for seed in np.asarray(degree12_seeds, dtype=np.int64):
        bound = 1
        for pair_id in seed:
            i, j = PAIRS[int(pair_id)]
            bound *= max(int(row_bounds[int(i)]), int(row_bounds[int(j)]))
        seed_bounds.append(bound)
    seed_array = np.asarray(seed_bounds, dtype=np.float64)
    bound = float(np.dot(np.abs(coefficients), seed_array))
    bound = float(np.nextafter(bound * (1.0 + 1.0e-12) + 1.0e-12, np.inf))
    return bound, seed_array


def _normal_completion(
    z: np.ndarray,
    frame: QuotientFrame,
    groups: np.ndarray,
    cartan: np.ndarray,
    degree11_seeds: np.ndarray,
    degree12_seeds: np.ndarray,
    odd_coefficients: np.ndarray,
    even_coefficients: np.ndarray,
) -> dict[str, Any]:
    full_frame = np.column_stack((frame.normal, frame.orbit))
    full_jets = reynolds_basis_jets(
        z,
        groups,
        degree11_seeds,
        degree12_seeds,
        full_frame.T.reshape(18, 6, 3),
        cartan,
    )
    coefficients = np.concatenate((odd_coefficients, even_coefficients))
    hessian_f = np.einsum(
        "i,ijk->jk", coefficients, full_jets.hessians[:, :15, :15], optimize=True
    )
    odd_value = float(np.dot(odd_coefficients, full_jets.values[:2]))
    even_value = float(np.dot(even_coefficients, full_jets.values[2:]))
    q = frame.q
    multiplier = (11.0 * odd_value + 12.0 * even_value) / (2.0 * q)
    base = (hessian_f + hessian_f.T) * 0.5 - 2.0 * multiplier * np.eye(15)
    angular = base[1:, 1:]
    angular_eigenvalues = np.linalg.eigvalsh(angular)
    leading_bound, seed_bounds = _coercivity_bound(
        even_coefficients, degree12_seeds, cartan
    )
    cross = base[0, 1:]
    schur_target = float(cross @ np.linalg.solve(angular, cross))
    radial_base = float(base[0, 0])
    hessian_threshold = (schur_target - radial_base) / (120.0 * q**5)
    c = max(2.0 * leading_bound + 1.0, hessian_threshold + 1.0, 1.0)
    c = float(np.nextafter(c, np.inf))
    normal_hessian = base.copy()
    normal_hessian[0, 0] += 120.0 * c * q**5
    normal_eigenvalues = np.linalg.eigvalsh(normal_hessian)
    a = -multiplier - 6.0 * c * q**5

    # The final three columns span the exact SO(3) orbit.  Invariance at a
    # stationary point requires both the gradient and Hessian to annihilate
    # those directions.
    full_gradient_f = np.einsum(
        "i,ij->j", coefficients, full_jets.gradients, optimize=True
    )
    full_hessian_f = np.einsum(
        "i,ijk->jk", coefficients, full_jets.hessians, optimize=True
    )
    gradient_q = np.zeros(18, dtype=np.float64)
    gradient_q[0] = 2.0 * np.sqrt(q)
    gradient_v = full_gradient_f + (a + 6.0 * c * q**5) * gradient_q
    hessian_q6 = 12.0 * q**5 * np.eye(18)
    hessian_q6[0, 0] += 120.0 * q**5
    full_hessian = (
        full_hessian_f + 2.0 * a * np.eye(18) + c * hessian_q6
    )
    full_hessian = (full_hessian + full_hessian.T) * 0.5
    # Floating Reynolds accumulation leaves roundoff in directions that are
    # exact symmetry zero modes.  Measure that residual first, then impose the
    # proven SO(3) kernel for the reported physical spectrum; this prevents a
    # very large radial completion from setting a meaningless zero tolerance.
    gradient_scale = max(
        1.0,
        float(np.linalg.norm(full_gradient_f)),
        float(abs(a + 6.0 * c * q**5) * np.linalg.norm(gradient_q)),
    )
    full_gradient_residual = float(np.linalg.norm(gradient_v) / gradient_scale)
    hessian_scale = max(1.0, float(np.linalg.norm(full_hessian, 2)))
    orbit_gradient_residual = float(
        np.linalg.norm(gradient_v[-3:]) / gradient_scale
    )
    orbit_hessian_residual = float(
        max(
            np.linalg.norm(full_hessian[-3:, :], ord=2),
            np.linalg.norm(full_hessian[:, -3:], ord=2),
        )
        / hessian_scale
    )
    symmetry_projected_hessian = full_hessian.copy()
    symmetry_projected_hessian[-3:, :] = 0.0
    symmetry_projected_hessian[:, -3:] = 0.0
    full_eigenvalues = np.linalg.eigvalsh(symmetry_projected_hessian)
    return {
        "normal_jets": full_jets,
        "odd_value": odd_value,
        "even_value": even_value,
        "multiplier": multiplier,
        "leading_bound": leading_bound,
        "seed_bounds": seed_bounds,
        "c": c,
        "a": a,
        "angular_eigenvalues": angular_eigenvalues,
        "normal_hessian": normal_hessian,
        "normal_eigenvalues": normal_eigenvalues,
        "full_hessian": full_hessian,
        "full_gradient": gradient_v,
        "full_gradient_scale": gradient_scale,
        "symmetry_projected_full_hessian": symmetry_projected_hessian,
        "full_eigenvalues": full_eigenvalues,
        "orbit_gradient_residual": orbit_gradient_residual,
        "full_gradient_residual": full_gradient_residual,
        "orbit_hessian_residual": orbit_hessian_residual,
        "normal_recompute_residual": float(
            np.linalg.norm(full_hessian[:15, :15] - normal_hessian, ord=2)
            / max(1.0, np.linalg.norm(normal_hessian, ord=2))
        ),
        "phase_split": -2.0 * odd_value,
        "coercive": bool(c > leading_bound),
    }


def _run_registered_selector_search_serial(
    groups: np.ndarray,
    cartan: np.ndarray,
    roots: np.ndarray,
    generic_record: dict[str, np.ndarray],
    degree11_seeds: np.ndarray,
    degree12_seeds: np.ndarray,
) -> dict[str, Any]:
    """Run the fixed Script-474 local selector search and return its witness."""

    del roots  # Exact genericity was already certified by the caller.
    retained = [int(value) for value in generic_record["retained_target_indices"]]
    if not retained:
        return _empty_result(generic_record, "executed: no retained generic targets")

    best_attempt: dict[str, Any] | None = None
    ascent_count = 0
    for target_index in retained:
        if SEARCH_PROGRESS:
            print(f"[sc474-search] target={target_index} tangent-jets", flush=True)
        target = np.asarray(generic_record["targets"][target_index], dtype=np.int64)
        frame = quotient_frame(target, cartan)
        tangent_jets = reynolds_basis_jets(
            target,
            groups,
            degree11_seeds,
            degree12_seeds,
            frame.tangent.T.reshape(14, 6, 3),
            cartan,
        )
        scaled, scales = scale_jets(tangent_jets)
        if SEARCH_PROGRESS:
            print(f"[sc474-search] target={target_index} tangent-ready", flush=True)
        for odd_index, odd_direction in enumerate(ODD_DIRECTIONS):
            odd_gradient = np.einsum(
                "i,ij->j", odd_direction, scaled.gradients[:2], optimize=True
            )
            particular, nullspace, singular_values, rank = _svd_stationary_data(
                scaled.gradients[2:], odd_gradient
            )
            if rank < 14:
                continue
            h0 = np.einsum(
                "i,ijk->jk", odd_direction, scaled.constrained_hessians[:2], optimize=True
            )
            h0 += np.einsum(
                "i,ijk->jk", particular, scaled.constrained_hessians[2:], optimize=True
            )
            hnull = np.einsum(
                "ik,ijl->kjl", nullspace, scaled.constrained_hessians[2:], optimize=True
            )
            for mu_index, mu in enumerate(MUS):
                for start in range(32):
                    ascent_count += 1
                    label = f"sc474-local-{target_index}-{odd_index}-{mu_index}-{start}"
                    initial = _sha_unit_vector(label, nullspace.shape[1])
                    y, _, iterations, subgradient_norm = _registered_ascent(
                        initial, h0, hnull, mu
                    )
                    even_scaled = particular + nullspace @ y
                    odd_raw = odd_direction / scales[:2]
                    even_raw = even_scaled / scales[2:]

                    # Re-solve the unscaled stationarity equations while
                    # retaining the optimized nullspace component.
                    raw_matrix = tangent_jets.gradients[2:].T
                    raw_rhs = -tangent_jets.gradients[:2].T @ odd_raw
                    u_raw, s_raw, vh_raw = np.linalg.svd(raw_matrix, full_matrices=False)
                    cutoff_raw = s_raw[0] * 1.0e-11
                    raw_rank = int(np.count_nonzero(s_raw > cutoff_raw))
                    correction = np.zeros(39, dtype=np.float64)
                    residual_vector = raw_rhs - raw_matrix @ even_raw
                    if raw_rank:
                        correction = vh_raw[:raw_rank].T @ (
                            (u_raw[:, :raw_rank].T @ residual_vector) / s_raw[:raw_rank]
                        )
                    even_raw = even_raw + correction
                    stationarity_vector = (
                        tangent_jets.gradients[:2].T @ odd_raw
                        + raw_matrix @ even_raw
                    )
                    normalization = max(
                        1.0,
                        float(np.linalg.norm(tangent_jets.gradients[:2].T @ odd_raw)),
                        float(np.linalg.norm(raw_matrix, 2) * np.linalg.norm(even_raw)),
                    )
                    stationarity_residual = float(
                        np.linalg.norm(stationarity_vector) / normalization
                    )
                    coefficients = np.concatenate((odd_raw, even_raw))
                    angular_hessian = np.einsum(
                        "i,ijk->jk",
                        coefficients,
                        tangent_jets.constrained_hessians,
                        optimize=True,
                    )
                    angular_hessian = (angular_hessian + angular_hessian.T) * 0.5
                    angular_eigenvalues = np.linalg.eigvalsh(angular_hessian)
                    spectral_norm = max(float(np.max(np.abs(angular_eigenvalues))), 1.0e-300)
                    relative_gap = float(angular_eigenvalues[0] / spectral_norm)
                    odd_value = float(np.dot(odd_raw, tangent_jets.values[:2]))
                    if best_attempt is None or relative_gap > float(
                        best_attempt["relative_gap"]
                    ):
                        best_attempt = {
                            "target_index": target_index,
                            "odd_index": odd_index,
                            "mu_index": mu_index,
                            "start_index": start,
                            "stationarity_residual": stationarity_residual,
                            "relative_gap": relative_gap,
                            "odd_value": odd_value,
                            "minimum_eigenvalue": float(angular_eigenvalues[0]),
                            "spectral_norm": spectral_norm,
                            "iterations": iterations,
                            "subgradient_norm": subgradient_norm,
                        }
                    if not (
                        stationarity_residual <= 1.0e-9
                        and relative_gap >= 1.0e-7
                        and abs(odd_value) > 1.0e-12
                    ):
                        continue
                    if SEARCH_PROGRESS:
                        print(
                            "[sc474-search] angular-candidate "
                            f"target={target_index} odd={odd_index} mu={mu_index} "
                            f"start={start} residual={stationarity_residual:.3e} "
                            f"gap={relative_gap:.3e} odd_value={odd_value:.3e}",
                            flush=True,
                        )
                    derivative_verified, derivative_payload = _derivative_refinement(
                        target,
                        frame.tangent[:, 0],
                        coefficients,
                        float(np.dot(coefficients, tangent_jets.gradients[:, 0])),
                        float(np.dot(coefficients, tangent_jets.hessians[:, 0, 0])),
                        groups,
                        degree11_seeds,
                        degree12_seeds,
                    )
                    if SEARCH_PROGRESS:
                        print(
                            f"[sc474-search] derivative={derivative_verified} "
                            f"errors={derivative_payload[:, 2:].tolist()}",
                            flush=True,
                        )
                    if not derivative_verified:
                        if DIAGNOSTIC_STOP_AFTER_FIRST_ANGULAR:
                            result = _empty_result(
                                generic_record,
                                "diagnostic stop: first angular candidate failed derivative refinement",
                            )
                            result["serialized_arrays"] = {
                                "diagnostic_derivative_payload": derivative_payload,
                                "diagnostic_angular_eigenvalues": angular_eigenvalues,
                                "diagnostic_stationarity_residual": np.asarray(stationarity_residual),
                                "diagnostic_relative_gap": np.asarray(relative_gap),
                                "diagnostic_odd_value": np.asarray(odd_value),
                            }
                            return result
                        continue
                    completion = _normal_completion(
                        target,
                        frame,
                        groups,
                        cartan,
                        degree11_seeds,
                        degree12_seeds,
                        odd_raw,
                        even_raw,
                    )
                    normal_eigenvalues = completion["normal_eigenvalues"]
                    full_eigenvalues = np.asarray(completion["full_eigenvalues"])
                    positive_floor = float(np.min(normal_eigenvalues))
                    zero_tolerance = max(1.0e-12, 1.0e-6 * positive_floor)
                    full_zero_count = int(
                        np.count_nonzero(np.abs(full_eigenvalues) <= zero_tolerance)
                    )
                    full_positive_count = int(
                        np.count_nonzero(full_eigenvalues > zero_tolerance)
                    )
                    full_verified = bool(
                        completion["normal_recompute_residual"] <= 1.0e-8
                        and completion["full_gradient_residual"] <= 1.0e-9
                        and completion["orbit_gradient_residual"] <= 1.0e-9
                        and completion["orbit_hessian_residual"] <= 1.0e-8
                        and full_zero_count == 3
                        and full_positive_count == 15
                    )
                    if SEARCH_PROGRESS:
                        print(
                            "[sc474-search] completion "
                            f"normal_min={np.min(normal_eigenvalues):.3e} "
                            f"full_grad={completion['full_gradient_residual']:.3e} "
                            f"orbit_grad={completion['orbit_gradient_residual']:.3e} "
                            f"orbit_hess={completion['orbit_hessian_residual']:.3e} "
                            f"zeros={full_zero_count} positives={full_positive_count} "
                            f"coercive={completion['coercive']} full_verified={full_verified}",
                            flush=True,
                        )
                    if not (
                        completion["coercive"]
                        and np.min(normal_eigenvalues) > 0
                        and derivative_verified
                        and full_verified
                    ):
                        if DIAGNOSTIC_STOP_AFTER_FIRST_ANGULAR:
                            result = _empty_result(
                                generic_record,
                                "diagnostic stop: first angular candidate failed full completion",
                            )
                            result["serialized_arrays"] = {
                                "diagnostic_derivative_payload": derivative_payload,
                                "diagnostic_angular_eigenvalues": angular_eigenvalues,
                                "diagnostic_normal_eigenvalues": normal_eigenvalues,
                                "diagnostic_full_eigenvalues": full_eigenvalues,
                                "diagnostic_stationarity_residual": np.asarray(stationarity_residual),
                                "diagnostic_relative_gap": np.asarray(relative_gap),
                                "diagnostic_odd_value": np.asarray(odd_value),
                                "diagnostic_full_gradient_residual": np.asarray(
                                    completion["full_gradient_residual"]
                                ),
                                "diagnostic_orbit_gradient_residual": np.asarray(
                                    completion["orbit_gradient_residual"]
                                ),
                                "diagnostic_orbit_hessian_residual": np.asarray(
                                    completion["orbit_hessian_residual"]
                                ),
                                "diagnostic_zero_count": np.asarray(full_zero_count),
                                "diagnostic_positive_count": np.asarray(full_positive_count),
                                "diagnostic_coercive": np.asarray(completion["coercive"]),
                                "diagnostic_full_verified": np.asarray(full_verified),
                            }
                            return result
                        continue
                    serialized_arrays = {
                        "evaluated_ascent_count": np.asarray(
                            ascent_count, dtype=np.int64
                        ),
                        "target_q": np.asarray(frame.q),
                        "exact_tangent_basis": frame.exact_tangent,
                        "orbit_tangent_basis": frame.orbit,
                        "basis_scales": scales,
                        "basis_values": tangent_jets.values,
                        "basis_tangent_gradients": tangent_jets.gradients,
                        "basis_constrained_hessians": tangent_jets.constrained_hessians,
                        "stationarity_singular_values": singular_values,
                        "stationarity_rank": np.asarray(rank, dtype=np.int64),
                        "odd_direction_index": np.asarray(odd_index, dtype=np.int64),
                        "mu_index": np.asarray(mu_index, dtype=np.int64),
                        "mu": np.asarray(mu),
                        "start_index": np.asarray(start, dtype=np.int64),
                        "iterations": np.asarray(iterations, dtype=np.int64),
                        "final_subgradient_norm": np.asarray(subgradient_norm),
                        "odd_value": np.asarray(completion["odd_value"]),
                        "phase_split": np.asarray(completion["phase_split"]),
                        "degree12_seed_cauchy_bounds": completion["seed_bounds"],
                        "leading_form_cauchy_bound": np.asarray(completion["leading_bound"]),
                        "radial_quadratic_coefficient_a": np.asarray(completion["a"]),
                        "radial_stabilizer_coefficient_c": np.asarray(completion["c"]),
                        "constrained_multiplier": np.asarray(completion["multiplier"]),
                        "full_normal_hessian": completion["normal_hessian"],
                        "full_18d_hessian": completion["full_hessian"],
                        "full_18d_gradient": completion["full_gradient"],
                        "full_18d_gradient_scale": np.asarray(
                            completion["full_gradient_scale"]
                        ),
                        "symmetry_projected_full_18d_hessian": completion[
                            "symmetry_projected_full_hessian"
                        ],
                        "full_spectrum_zero_tolerance": np.asarray(zero_tolerance),
                        "normal_recompute_residual": np.asarray(
                            completion["normal_recompute_residual"]
                        ),
                        "full_gradient_residual": np.asarray(
                            completion["full_gradient_residual"]
                        ),
                        "derivative_refinement_estimates_and_errors": derivative_payload,
                        "minimum_root_norm_squared": np.asarray(
                            generic_record["minimum_root_norms_squared"][target_index]
                        ),
                        "mixed_stabilizer_order": np.asarray(
                            generic_record["mixed_stabilizer_orders"][target_index]
                        ),
                        "target_rank": np.asarray(generic_record["ranks"][target_index]),
                    }
                    return {
                        "search_executed": True,
                        "search_reason": "executed: first preregistered passing local witness",
                        "conditional_local_witness_found": True,
                        "conditional_global_minimum_proved": False,
                        "coercive_potential_certified": True,
                        "complete_cone_obstruction_proved": False,
                        "target_index": target_index,
                        "target": target,
                        "odd_coefficients": odd_raw,
                        "degree12_coefficients": even_raw,
                        "odd_value": np.asarray(completion["odd_value"]),
                        "tangent_basis": frame.tangent,
                        "orbit_tangents": frame.orbit,
                        "angular_hessian_eigenvalues": angular_eigenvalues,
                        "normal_hessian_eigenvalues": normal_eigenvalues,
                        "full_hessian_eigenvalues": full_eigenvalues,
                        "stationarity_residual": np.asarray(stationarity_residual),
                        "relative_angular_gap": np.asarray(relative_gap),
                        "orbit_gradient_residual": np.asarray(
                            completion["orbit_gradient_residual"]
                        ),
                        "full_gradient_residual": np.asarray(
                            completion["full_gradient_residual"]
                        ),
                        "orbit_hessian_residual": np.asarray(
                            completion["orbit_hessian_residual"]
                        ),
                        "derivative_refinement_verified": True,
                        "coercivity_bound_verified": True,
                        "full_hessian_recomputed": True,
                        "generic_target_count": len(retained),
                        "serialized_arrays": serialized_arrays,
                    }

    result = _empty_result(
        generic_record,
        "executed fixed search: no error-controlled strict local witness found; inconclusive",
    )
    diagnostic_arrays: dict[str, np.ndarray] = {
        "evaluated_ascent_count": np.asarray(ascent_count, dtype=np.int64)
    }
    if best_attempt is not None:
        diagnostic_arrays.update(
            {
                f"best_attempt_{name}": np.asarray(value)
                for name, value in best_attempt.items()
            }
        )
    result["serialized_arrays"] = diagnostic_arrays
    return result


def _run_selector_partition(payload: tuple[Any, ...]) -> dict[str, Any]:
    """Run one frozen target partition in an isolated spawn process."""

    (
        partition_id,
        lower,
        upper,
        groups,
        cartan,
        roots,
        generic_record,
        degree11_seeds,
        degree12_seeds,
    ) = payload
    retained = np.asarray(
        generic_record["retained_target_indices"], dtype=np.int64
    )
    partition_targets = retained[(retained >= lower) & (retained < upper)]
    partition_record = {
        name: np.asarray(value).copy() for name, value in generic_record.items()
    }
    partition_record["retained_target_indices"] = partition_targets
    result = _run_registered_selector_search_serial(
        groups=groups,
        cartan=cartan,
        roots=roots,
        generic_record=partition_record,
        degree11_seeds=degree11_seeds,
        degree12_seeds=degree12_seeds,
    )
    if not isinstance(result, dict) or not bool(result.get("search_executed", False)):
        raise RuntimeError(f"selector partition {partition_id} did not complete")
    found = bool(result.get("conditional_local_witness_found", False))
    target_index = int(result.get("target_index", -1))
    if bool(result.get("complete_cone_obstruction_proved", False)):
        raise RuntimeError(
            f"selector partition {partition_id} promoted a sampled obstruction"
        )
    if found:
        if target_index not in set(int(value) for value in partition_targets):
            raise RuntimeError(
                f"selector partition {partition_id} returned out-of-partition target "
                f"{target_index}"
            )
        witness_flags = (
            bool(result.get("coercive_potential_certified", False)),
            bool(result.get("derivative_refinement_verified", False)),
            bool(result.get("coercivity_bound_verified", False)),
            bool(result.get("full_hessian_recomputed", False)),
        )
        if not all(witness_flags):
            raise RuntimeError(
                f"selector partition {partition_id} returned an incomplete witness"
            )
    else:
        if target_index != -1:
            raise RuntimeError(
                f"selector partition {partition_id} returned a negative result with "
                f"target {target_index}"
            )
        if bool(result.get("coercive_potential_certified", False)):
            raise RuntimeError(
                f"selector partition {partition_id} attached coercivity to no witness"
            )
    serialized = dict(result.get("serialized_arrays", {}))
    if "evaluated_ascent_count" not in serialized:
        if partition_targets.size:
            raise RuntimeError(
                f"selector partition {partition_id} omitted its ascent count"
            )
        serialized["evaluated_ascent_count"] = np.asarray(0, dtype=np.int64)
        result["serialized_arrays"] = serialized
    return {
        "partition_id": int(partition_id),
        "lower": int(lower),
        "upper": int(upper),
        "target_indices": partition_targets,
        "result": result,
    }


def _reduce_selector_partitions(
    partition_outputs: Sequence[dict[str, Any]],
    generic_record: dict[str, np.ndarray],
) -> dict[str, Any]:
    """Deterministically reduce complete disjoint partition results."""

    if len(partition_outputs) != len(FROZEN_TARGET_PARTITIONS):
        raise RuntimeError("selector partition reducer received an incomplete result set")
    ordered = sorted(partition_outputs, key=lambda item: int(item["partition_id"]))
    expected_ids = list(range(len(FROZEN_TARGET_PARTITIONS)))
    if [int(item["partition_id"]) for item in ordered] != expected_ids:
        raise RuntimeError("selector partition IDs are missing or duplicated")

    retained = np.asarray(
        generic_record["retained_target_indices"], dtype=np.int64
    )
    if retained.ndim != 1 or (
        retained.size > 1 and np.any(np.diff(retained) <= 0)
    ):
        raise RuntimeError("retained target indices are not strictly increasing")
    if np.any((retained < 0) | (retained >= 32)):
        raise RuntimeError("retained target index lies outside the frozen list")

    bounds = np.asarray(FROZEN_TARGET_PARTITIONS, dtype=np.int64)
    target_mask = np.zeros((len(bounds), 32), dtype=bool)
    search_executed = np.zeros(len(bounds), dtype=bool)
    witness_found = np.zeros(len(bounds), dtype=bool)
    witness_targets = np.full(len(bounds), -1, dtype=np.int64)
    ascent_counts = np.zeros(len(bounds), dtype=np.int64)
    results: list[dict[str, Any]] = []

    for partition_id, (output, expected_bounds) in enumerate(zip(ordered, bounds)):
        lower, upper = (int(value) for value in expected_bounds)
        if (int(output["lower"]), int(output["upper"])) != (lower, upper):
            raise RuntimeError(f"selector partition {partition_id} changed its bounds")
        expected_targets = retained[(retained >= lower) & (retained < upper)]
        actual_targets = np.asarray(output["target_indices"], dtype=np.int64)
        if not np.array_equal(actual_targets, expected_targets):
            raise RuntimeError(
                f"selector partition {partition_id} changed retained-target coverage"
            )
        target_mask[partition_id, actual_targets] = True
        result = output["result"]
        if not isinstance(result, dict):
            raise RuntimeError(f"selector partition {partition_id} result is not a map")
        search_executed[partition_id] = bool(result.get("search_executed", False))
        if not search_executed[partition_id]:
            raise RuntimeError(f"selector partition {partition_id} did not complete")
        witness_found[partition_id] = bool(
            result.get("conditional_local_witness_found", False)
        )
        witness_targets[partition_id] = int(result.get("target_index", -1))
        if bool(result.get("complete_cone_obstruction_proved", False)):
            raise RuntimeError(
                f"selector partition {partition_id} promoted a sampled obstruction"
            )
        if witness_found[partition_id]:
            if witness_targets[partition_id] not in set(
                int(value) for value in actual_targets
            ):
                raise RuntimeError(
                    f"selector partition {partition_id} witness is out of bounds"
                )
            witness_flags = (
                bool(result.get("coercive_potential_certified", False)),
                bool(result.get("derivative_refinement_verified", False)),
                bool(result.get("coercivity_bound_verified", False)),
                bool(result.get("full_hessian_recomputed", False)),
            )
            if not all(witness_flags):
                raise RuntimeError(
                    f"selector partition {partition_id} witness is incomplete"
                )
        elif witness_targets[partition_id] != -1:
            raise RuntimeError(
                f"selector partition {partition_id} negative result carries a target"
            )
        serialized = result.get("serialized_arrays", {})
        if "evaluated_ascent_count" not in serialized:
            raise RuntimeError(
                f"selector partition {partition_id} omitted its ascent count"
            )
        ascent_count = int(np.asarray(serialized["evaluated_ascent_count"]))
        if ascent_count < 0:
            raise RuntimeError(
                f"selector partition {partition_id} has a negative ascent count"
            )
        ascent_counts[partition_id] = ascent_count
        results.append(result)

    coverage = np.sum(target_mask.astype(np.int64), axis=0)
    expected_coverage = np.zeros(32, dtype=np.int64)
    expected_coverage[retained] = 1
    if not np.array_equal(coverage, expected_coverage):
        raise RuntimeError("selector partitions do not cover retained targets exactly once")
    if not np.all(search_executed):
        raise RuntimeError("selector partition completion invariant failed")

    found_partition_ids = np.flatnonzero(witness_found)
    if found_partition_ids.size:
        selected_partition = min(
            (int(value) for value in found_partition_ids),
            key=lambda value: (int(witness_targets[value]), value),
        )
        selected_target = int(witness_targets[selected_partition])
        reduced = dict(results[selected_partition])
        reduced["serialized_arrays"] = dict(
            results[selected_partition].get("serialized_arrays", {})
        )
        reduced["search_reason"] = (
            "executed frozen parallel partitions: lowest-index passing local "
            "witness selected"
        )
        reduced["generic_target_count"] = int(
            np.count_nonzero(generic_record["generic_flags"])
        )
    else:
        selected_partition = -1
        selected_target = -1
        reduced = _empty_result(
            generic_record,
            "executed all frozen parallel partitions: no error-controlled strict "
            "local witness found; inconclusive",
        )
        reduced["serialized_arrays"] = {}

        best_records: list[dict[str, Any]] = []
        for result in results:
            serialized = result.get("serialized_arrays", {})
            required = (
                "target_index",
                "odd_index",
                "mu_index",
                "start_index",
                "stationarity_residual",
                "relative_gap",
                "odd_value",
                "minimum_eigenvalue",
                "spectral_norm",
                "iterations",
                "subgradient_norm",
            )
            if all(f"best_attempt_{name}" in serialized for name in required):
                best_records.append(
                    {
                        name: np.asarray(serialized[f"best_attempt_{name}"]).item()
                        for name in required
                    }
                )
        if best_records:
            best = max(
                best_records,
                key=lambda item: (
                    float(item["relative_gap"]),
                    -int(item["target_index"]),
                    -int(item["odd_index"]),
                    -int(item["mu_index"]),
                    -int(item["start_index"]),
                ),
            )
            reduced["serialized_arrays"].update(
                {
                    f"best_attempt_{name}": np.asarray(value)
                    for name, value in best.items()
                }
            )

    audit_arrays = {
        "parallel_partition_bounds": bounds,
        "parallel_partition_target_mask": target_mask,
        "parallel_partition_search_executed": search_executed,
        "parallel_partition_witness_found": witness_found,
        "parallel_partition_witness_target_indices": witness_targets,
        "parallel_partition_ascent_counts": ascent_counts,
        "parallel_selected_partition_index": np.asarray(
            selected_partition, dtype=np.int64
        ),
        "parallel_selected_target_index": np.asarray(
            selected_target, dtype=np.int64
        ),
        "parallel_all_partitions_completed": np.asarray(True),
        "parallel_retained_coverage_count": np.asarray(
            retained.size, dtype=np.int64
        ),
        "parallel_reducer_label": np.asarray(PARALLEL_REDUCER_LABEL),
        "evaluated_ascent_count": np.asarray(
            int(np.sum(ascent_counts)), dtype=np.int64
        ),
    }
    reduced["serialized_arrays"].update(audit_arrays)
    return reduced


def run_registered_selector_search(
    groups: np.ndarray,
    cartan: np.ndarray,
    roots: np.ndarray,
    generic_record: dict[str, np.ndarray],
    degree11_seeds: np.ndarray,
    degree12_seeds: np.ndarray,
) -> dict[str, Any]:
    """Run four frozen target partitions and reduce them deterministically."""

    if SEARCH_PROGRESS or DIAGNOSTIC_STOP_AFTER_FIRST_ANGULAR:
        raise RuntimeError(
            "canonical parallel selector search forbids diagnostic control flags"
        )
    retained = np.asarray(
        generic_record["retained_target_indices"], dtype=np.int64
    )
    if retained.ndim != 1 or (
        retained.size > 1 and np.any(np.diff(retained) <= 0)
    ):
        raise RuntimeError("retained target indices are not strictly increasing")
    tasks = [
        (
            partition_id,
            lower,
            upper,
            np.asarray(groups),
            np.asarray(cartan),
            np.asarray(roots),
            generic_record,
            np.asarray(degree11_seeds),
            np.asarray(degree12_seeds),
        )
        for partition_id, (lower, upper) in enumerate(FROZEN_TARGET_PARTITIONS)
    ]
    with ProcessPoolExecutor(
        max_workers=len(FROZEN_TARGET_PARTITIONS),
        mp_context=get_context("spawn"),
    ) as executor:
        outputs = list(executor.map(_run_selector_partition, tasks, chunksize=1))
    return _reduce_selector_partitions(outputs, generic_record)


__all__ = [
    "FROZEN_TARGET_PARTITIONS",
    "JetBundle",
    "QuotientFrame",
    "quotient_frame",
    "reynolds_basis_jets",
    "reynolds_basis_values",
    "run_registered_selector_search",
    "scale_jets",
]
