#!/usr/bin/env python3
"""Exact Reynolds-basis helpers for the unframed E6 FI triplet.

The module freezes the conventions used by the degree-11/12 invariant-space
certificate.  An FI configuration is a 6 by 3 integer matrix ``Z``.  The
stored Weyl matrices act from the left and SO(3) acts from the right.  For the
six row vectors of ``Z`` we use

    q_ij = row_i . row_j,
    t_ijk = det(row_i, row_j, row_k).

The bases below use the *unnormalized* Reynolds sum over all 51,840 Weyl
matrices.  Keeping the sum unnormalized makes every certificate integral and
gives the frozen determinant fingerprints in ``EXPECTED_DETERMINANTS``.

The SHA fixture labels retain their preregistered ``sc471-*`` spellings.  The
selector gate was subsequently renumbered to Script 474, but changing those
labels would change the already frozen modular determinant certificates.

There are deliberately no filesystem side effects at import time.  Script
474 (or a later gate) may import these helpers and decide which artifacts to
write.
"""

from __future__ import annotations

from hashlib import sha256
from io import BytesIO
import json
from itertools import combinations, combinations_with_replacement
from pathlib import Path
from time import perf_counter
from typing import Any, Iterable, Sequence
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

import numpy as np


WEYL_GROUP_ORDER = 51_840
CERTIFICATE_PRIMES = (1_000_000_007, 1_000_000_009)
MAX_SAFE_INT64_MODULUS = 2_000_000_000
OUTER_LONGEST_WEYL_INDEX = 25_865


def _frozen_int64(values: Any) -> np.ndarray:
    answer = np.asarray(values, dtype=np.int64)
    answer.setflags(write=False)
    return answer


# IDs are lexicographic.  PAIRS[7] == (1, 2), for example.
PAIRS = _frozen_int64(list(combinations_with_replacement(range(6), 2)))
TRIPLES = _frozen_int64(list(combinations(range(6), 3)))


# Each degree-11 row is [triple_id, q_id, q_id, q_id, q_id].
D11_SEEDS = _frozen_int64(
    [
        [3, 0, 7, 14, 16],
        [11, 4, 5, 11, 16],
    ]
)


# Each degree-12 row contains the six q-generator IDs in one Reynolds seed.
D12_SEEDS = _frozen_int64(
    [
        [0, 3, 4, 7, 10, 15],
        [1, 3, 9, 10, 13, 18],
        [3, 4, 11, 11, 17, 17],
        [0, 4, 5, 11, 14, 19],
        [10, 12, 13, 15, 16, 17],
        [1, 2, 8, 9, 13, 16],
        [2, 2, 10, 13, 15, 18],
        [0, 6, 9, 11, 16, 20],
        [2, 3, 6, 7, 13, 18],
        [2, 7, 13, 13, 18, 19],
        [1, 5, 8, 13, 15, 20],
        [0, 2, 6, 7, 10, 10],
        [5, 7, 11, 16, 18, 20],
        [4, 4, 7, 9, 11, 19],
        [3, 7, 7, 9, 16, 19],
        [0, 1, 6, 13, 17, 18],
        [1, 10, 13, 15, 16, 19],
        [1, 8, 12, 14, 18, 19],
        [5, 5, 8, 10, 13, 17],
        [5, 8, 11, 12, 17, 20],
        [3, 6, 11, 12, 14, 15],
        [2, 7, 7, 13, 16, 17],
        [10, 12, 12, 13, 18, 20],
        [0, 4, 4, 5, 8, 20],
        [11, 13, 14, 16, 18, 19],
        [2, 9, 10, 12, 12, 19],
        [9, 11, 11, 15, 17, 19],
        [1, 1, 8, 14, 15, 19],
        [2, 5, 7, 11, 12, 17],
        [10, 13, 14, 15, 16, 17],
        [0, 2, 5, 12, 12, 18],
        [0, 5, 6, 8, 14, 18],
        [8, 9, 10, 11, 16, 19],
        [5, 5, 13, 15, 17, 19],
        [0, 0, 8, 10, 16, 19],
        [3, 11, 12, 12, 14, 18],
        [2, 2, 3, 5, 6, 11],
        [6, 7, 9, 18, 18, 19],
        [4, 6, 7, 7, 12, 17],
    ]
)


EXPECTED_DETERMINANTS = {
    1_000_000_007: {11: 625_987_159, 12: 232_473_921},
    1_000_000_009: {11: 723_097_163, 12: 776_181_668},
}

EXPECTED_D11_EVALUATION_MATRICES = {
    1_000_000_007: _frozen_int64(
        [[589_442_215, 686_440_092], [440_066_794, 435_396_869]]
    ),
    1_000_000_009: _frozen_int64(
        [[589_442_153, 686_440_356], [440_066_822, 435_396_907]]
    ),
}

EXPECTED_RANK_ONE_D12_DETERMINANTS = {
    1_000_000_007: 668_729_797,
    1_000_000_009: 233_107_804,
}


def _sha_modular_entries(prefix: str, index: int, count: int) -> list[int]:
    """Return the frozen SHA-256 fixture stream, with entries in [-3, 3]."""

    if index < 0:
        raise ValueError("fixture index must be nonnegative")
    if count < 0:
        raise ValueError("fixture entry count must be nonnegative")
    values: list[int] = []
    counter = 0
    while len(values) < count:
        digest = sha256(f"{prefix}-{index}:{counter}".encode("ascii")).digest()
        counter += 1
        for offset in range(0, len(digest), 4):
            word = int.from_bytes(digest[offset : offset + 4], "little")
            values.append(word % 7 - 3)
    return values[:count]


def fi_fixture(index: int) -> np.ndarray:
    """Return frozen generic fixture ``index`` as a 6 by 3 integer matrix."""

    return np.asarray(
        _sha_modular_entries("sc471-fixture", index, 18), dtype=np.int64
    ).reshape(6, 3)


def fi_fixtures(count: int = 39) -> np.ndarray:
    """Return the first ``count`` frozen generic FI fixtures."""

    if count < 0:
        raise ValueError("fixture count must be nonnegative")
    return np.asarray([fi_fixture(index) for index in range(count)], dtype=np.int64)


def rank_one_vector_fixture(index: int) -> np.ndarray:
    """Return the frozen six-vector used by the rank-one restriction check."""

    return np.asarray(
        _sha_modular_entries("sc471-rankone", index, 6), dtype=np.int64
    )


def rank_one_fi_fixture(
    index: int, direction: Sequence[int] = (1, 0, 0)
) -> np.ndarray:
    """Return ``x outer direction`` for the frozen rank-one vector ``x``."""

    spatial = np.asarray(direction, dtype=np.int64)
    if spatial.shape != (3,):
        raise ValueError("rank-one spatial direction must have shape (3,)")
    return rank_one_vector_fixture(index)[:, None] * spatial[None, :]


def _validated_groups(groups: np.ndarray) -> np.ndarray:
    source = np.asarray(groups)
    if source.ndim != 3 or source.shape[1:] != (6, 6):
        raise ValueError("Weyl group array must have shape (order, 6, 6)")
    return source.astype(np.int64, copy=False)


def _validated_z(z: np.ndarray) -> np.ndarray:
    source = np.asarray(z)
    if source.shape != (6, 3):
        raise ValueError("FI configuration must have shape (6, 3)")
    return source.astype(np.int64, copy=False)


def _validated_modulus(modulus: int) -> int:
    value = int(modulus)
    if value <= 2:
        raise ValueError("modulus must exceed two")
    if value > MAX_SAFE_INT64_MODULUS:
        raise ValueError(
            "modulus is too large for the vectorized signed-int64 products"
        )
    return value


def transformed_rows(groups: np.ndarray, z: np.ndarray) -> np.ndarray:
    """Return all ``g @ z`` transforms using signed-int64 arithmetic."""

    group_array = _validated_groups(groups)
    point = _validated_z(z)
    return np.einsum("gij,ja->gia", group_array, point, optimize=True)


def dot_generators(rows: np.ndarray, modulus: int | None = None) -> np.ndarray:
    """Evaluate all 21 pair generators on transformed row arrays."""

    source = np.asarray(rows, dtype=np.int64)
    if source.ndim != 3 or source.shape[1:] != (6, 3):
        raise ValueError("transformed rows must have shape (count, 6, 3)")
    answer = np.empty((source.shape[0], PAIRS.shape[0]), dtype=np.int64)
    for pair_id, (i, j) in enumerate(PAIRS):
        answer[:, pair_id] = np.sum(
            source[:, int(i), :] * source[:, int(j), :], axis=1
        )
    if modulus is not None:
        answer %= _validated_modulus(modulus)
    return answer


def triple_generators(
    rows: np.ndarray,
    triple_ids: Iterable[int] | None = None,
    modulus: int | None = None,
) -> np.ndarray:
    """Evaluate selected scalar-triple generators without floating point."""

    source = np.asarray(rows, dtype=np.int64)
    if source.ndim != 3 or source.shape[1:] != (6, 3):
        raise ValueError("transformed rows must have shape (count, 6, 3)")
    ids = (
        np.arange(TRIPLES.shape[0], dtype=np.int64)
        if triple_ids is None
        else np.asarray(list(triple_ids), dtype=np.int64)
    )
    if ids.ndim != 1 or np.any(ids < 0) or np.any(ids >= TRIPLES.shape[0]):
        raise ValueError("triple generator ID is out of range")
    answer = np.empty((source.shape[0], ids.shape[0]), dtype=np.int64)
    for column, triple_id in enumerate(ids):
        i, j, k = (int(value) for value in TRIPLES[int(triple_id)])
        answer[:, column] = (
            source[:, i, 0]
            * (
                source[:, j, 1] * source[:, k, 2]
                - source[:, j, 2] * source[:, k, 1]
            )
            - source[:, i, 1]
            * (
                source[:, j, 0] * source[:, k, 2]
                - source[:, j, 2] * source[:, k, 0]
            )
            + source[:, i, 2]
            * (
                source[:, j, 0] * source[:, k, 1]
                - source[:, j, 1] * source[:, k, 0]
            )
        )
    if modulus is not None:
        answer %= _validated_modulus(modulus)
    return answer


def _d11_values_from_generators_mod(
    q_values: np.ndarray, rows: np.ndarray, modulus: int
) -> np.ndarray:
    triple_ids = D11_SEEDS[:, 0]
    t_values = triple_generators(rows, triple_ids, modulus)
    terms = t_values.copy()
    for position in range(1, D11_SEEDS.shape[1]):
        terms = (
            terms * q_values[:, D11_SEEDS[:, position]]
        ) % modulus
    return np.sum(terms, axis=0, dtype=np.int64) % modulus


def _d12_values_from_generators_mod(
    q_values: np.ndarray, modulus: int
) -> np.ndarray:
    terms = np.ones((q_values.shape[0], D12_SEEDS.shape[0]), dtype=np.int64)
    for position in range(D12_SEEDS.shape[1]):
        terms = (
            terms * q_values[:, D12_SEEDS[:, position]]
        ) % modulus
    return np.sum(terms, axis=0, dtype=np.int64) % modulus


def reynolds_basis_values_mod(
    groups: np.ndarray, z: np.ndarray, degree: int, modulus: int
) -> np.ndarray:
    """Evaluate the frozen unnormalized Reynolds basis modulo ``modulus``."""

    prime = _validated_modulus(modulus)
    rows = transformed_rows(groups, z)
    q_values = dot_generators(rows, prime)
    if degree == 11:
        return _d11_values_from_generators_mod(q_values, rows, prime)
    if degree == 12:
        return _d12_values_from_generators_mod(q_values, prime)
    raise ValueError("only the frozen degree-11 and degree-12 bases are available")


def reynolds_basis_values_exact(
    groups: np.ndarray, z: np.ndarray, degree: int
) -> tuple[int, ...]:
    """Evaluate the frozen unnormalized Reynolds basis with Python integers.

    This low-memory reference path is slower than the modular vectorized path,
    but performs every transform, dot, determinant, product, and sum with
    arbitrary-precision integers.
    """

    group_array = _validated_groups(groups)
    point = _validated_z(z)
    point_python = [[int(value) for value in row] for row in point]
    if degree == 11:
        seeds = [[int(value) for value in row] for row in D11_SEEDS]
    elif degree == 12:
        seeds = [[int(value) for value in row] for row in D12_SEEDS]
    else:
        raise ValueError("only the frozen degree-11 and degree-12 bases are available")
    totals = [0] * len(seeds)

    pair_tuples = [(int(i), int(j)) for i, j in PAIRS]
    triple_tuples = [(int(i), int(j), int(k)) for i, j, k in TRIPLES]
    for group in group_array:
        rows = [
            [
                sum(
                    int(group[i, j]) * point_python[j][axis]
                    for j in range(6)
                )
                for axis in range(3)
            ]
            for i in range(6)
        ]
        q_values = [
            sum(rows[i][axis] * rows[j][axis] for axis in range(3))
            for i, j in pair_tuples
        ]
        if degree == 11:
            for basis_id, seed in enumerate(seeds):
                i, j, k = triple_tuples[seed[0]]
                triple = (
                    rows[i][0]
                    * (rows[j][1] * rows[k][2] - rows[j][2] * rows[k][1])
                    - rows[i][1]
                    * (rows[j][0] * rows[k][2] - rows[j][2] * rows[k][0])
                    + rows[i][2]
                    * (rows[j][0] * rows[k][1] - rows[j][1] * rows[k][0])
                )
                term = triple
                for pair_id in seed[1:]:
                    term *= q_values[pair_id]
                totals[basis_id] += term
        else:
            for basis_id, seed in enumerate(seeds):
                term = 1
                for pair_id in seed:
                    term *= q_values[pair_id]
                totals[basis_id] += term
    return tuple(totals)


def evaluate_basis_matrix_mod(
    groups: np.ndarray,
    fixtures: Iterable[np.ndarray],
    degree: int,
    modulus: int,
) -> np.ndarray:
    """Evaluate one frozen basis on an iterable of fixtures modulo a prime."""

    rows = [reynolds_basis_values_mod(groups, z, degree, modulus) for z in fixtures]
    width = D11_SEEDS.shape[0] if degree == 11 else D12_SEEDS.shape[0]
    if not rows:
        return np.empty((0, width), dtype=np.int64)
    return np.asarray(rows, dtype=np.int64)


def modular_pivot_columns(matrix: np.ndarray, modulus: int) -> tuple[int, ...]:
    """Return pivot-column IDs from exact Gaussian elimination over F_p."""

    prime = _validated_modulus(modulus)
    source = np.asarray(matrix, dtype=np.int64)
    if source.ndim != 2:
        raise ValueError("pivot input must be a matrix")
    reduced = source.copy() % prime
    pivot_columns: list[int] = []
    pivot_row = 0
    for column in range(reduced.shape[1]):
        candidates = np.flatnonzero(reduced[pivot_row:, column])
        if candidates.size == 0:
            continue
        row = pivot_row + int(candidates[0])
        if row != pivot_row:
            reduced[[pivot_row, row]] = reduced[[row, pivot_row]]
        inverse = pow(int(reduced[pivot_row, column]), -1, prime)
        reduced[pivot_row] = reduced[pivot_row] * inverse % prime
        for other in range(reduced.shape[0]):
            if other == pivot_row or not reduced[other, column]:
                continue
            reduced[other] = (
                reduced[other]
                - reduced[other, column] * reduced[pivot_row]
            ) % prime
        pivot_columns.append(column)
        pivot_row += 1
        if pivot_row == reduced.shape[0]:
            break
    return tuple(pivot_columns)


def modular_rank(matrix: np.ndarray, modulus: int) -> int:
    """Return exact matrix rank over the specified prime field."""

    return len(modular_pivot_columns(matrix, modulus))


def modular_full_rank_minor(
    matrix: np.ndarray, modulus: int
) -> tuple[tuple[int, ...], tuple[int, ...], np.ndarray]:
    """Choose a deterministic maximal-rank minor by column then row pivots."""

    source = np.asarray(matrix, dtype=np.int64)
    if source.ndim != 2:
        raise ValueError("minor input must be a matrix")
    columns = modular_pivot_columns(source, modulus)
    if not columns:
        return (), (), np.empty((0, 0), dtype=np.int64)
    column_slice = source[:, list(columns)]
    rows = modular_pivot_columns(column_slice.T, modulus)
    minor = source[np.ix_(list(rows), list(columns))].copy()
    return rows, columns, minor


def modular_determinant(matrix: np.ndarray, modulus: int) -> int:
    """Return the determinant of a square integer matrix over F_p."""

    prime = _validated_modulus(modulus)
    source = np.asarray(matrix, dtype=np.int64)
    if source.ndim != 2 or source.shape[0] != source.shape[1]:
        raise ValueError("determinant input must be a square matrix")
    reduced = source.copy() % prime
    determinant = 1
    for column in range(reduced.shape[0]):
        candidates = np.flatnonzero(reduced[column:, column])
        if candidates.size == 0:
            return 0
        row = column + int(candidates[0])
        if row != column:
            reduced[[column, row]] = reduced[[row, column]]
            determinant = -determinant
        pivot = int(reduced[column, column])
        determinant = determinant * pivot % prime
        inverse = pow(pivot, -1, prime)
        reduced[column] = reduced[column] * inverse % prime
        if column + 1 < reduced.shape[0]:
            reduced[column + 1 :] = (
                reduced[column + 1 :]
                - reduced[column + 1 :, column, None] * reduced[column]
            ) % prime
    return int(determinant % prime)


def certificate_matrices_mod(
    groups: np.ndarray, modulus: int
) -> tuple[np.ndarray, np.ndarray]:
    """Build the frozen 2x2 and 39x39 certificate matrices efficiently."""

    prime = _validated_modulus(modulus)
    group_array = _validated_groups(groups)
    d11_matrix = np.empty((2, D11_SEEDS.shape[0]), dtype=np.int64)
    d12_matrix = np.empty((39, D12_SEEDS.shape[0]), dtype=np.int64)
    for fixture_id in range(39):
        rows = transformed_rows(group_array, fi_fixture(fixture_id))
        q_values = dot_generators(rows, prime)
        d12_matrix[fixture_id] = _d12_values_from_generators_mod(q_values, prime)
        if fixture_id < 2:
            d11_matrix[fixture_id] = _d11_values_from_generators_mod(
                q_values, rows, prime
            )
    return d11_matrix, d12_matrix


def verify_frozen_fingerprints(groups: np.ndarray) -> dict[str, Any]:
    """Recompute all four determinant fingerprints or raise AssertionError."""

    group_array = _validated_groups(groups)
    if group_array.shape[0] != WEYL_GROUP_ORDER:
        raise AssertionError(
            f"expected Weyl order {WEYL_GROUP_ORDER}, got {group_array.shape[0]}"
        )
    report: dict[str, Any] = {"weyl_group_order": int(group_array.shape[0]), "primes": {}}
    overall_start = perf_counter()
    for prime in CERTIFICATE_PRIMES:
        start = perf_counter()
        d11_matrix, d12_matrix = certificate_matrices_mod(group_array, prime)
        determinant11 = modular_determinant(d11_matrix, prime)
        determinant12 = modular_determinant(d12_matrix, prime)
        expected = EXPECTED_DETERMINANTS[prime]
        if determinant11 != expected[11] or determinant12 != expected[12]:
            raise AssertionError(
                f"fingerprint mismatch modulo {prime}: "
                f"d11={determinant11}, d12={determinant12}"
            )
        if not np.array_equal(
            d11_matrix, EXPECTED_D11_EVALUATION_MATRICES[prime]
        ):
            raise AssertionError(f"degree-11 matrix mismatch modulo {prime}")
        rows11, columns11, minor11 = modular_full_rank_minor(d11_matrix, prime)
        rows12, columns12, minor12 = modular_full_rank_minor(d12_matrix, prime)
        if modular_determinant(minor11, prime) != determinant11:
            raise AssertionError("degree-11 pivot minor changed determinant")
        if modular_determinant(minor12, prime) != determinant12:
            raise AssertionError("degree-12 pivot minor changed determinant")
        report["primes"][str(prime)] = {
            "degree11_determinant": determinant11,
            "degree11_rank": len(columns11),
            "degree11_pivot_rows": list(rows11),
            "degree11_pivot_columns": list(columns11),
            "degree12_determinant": determinant12,
            "degree12_rank": len(columns12),
            "degree12_pivot_rows": list(rows12),
            "degree12_pivot_columns": list(columns12),
            "runtime_seconds": perf_counter() - start,
        }
    report["runtime_seconds"] = perf_counter() - overall_start
    return report


def rank_one_restriction_matrix_mod(
    groups: np.ndarray, modulus: int
) -> np.ndarray:
    """Evaluate all 39 degree-12 basis elements on six rank-one fixtures."""

    return evaluate_basis_matrix_mod(
        groups,
        (rank_one_fi_fixture(index) for index in range(6)),
        12,
        modulus,
    )


def verify_rank_one_fingerprints(groups: np.ndarray) -> dict[str, Any]:
    """Verify the rank-six degree-12 restriction on the rank-one FI locus."""

    report: dict[str, Any] = {"primes": {}}
    for prime in CERTIFICATE_PRIMES:
        matrix = rank_one_restriction_matrix_mod(groups, prime)
        first_six_minor = matrix[:, :6]
        determinant = modular_determinant(first_six_minor, prime)
        expected = EXPECTED_RANK_ONE_D12_DETERMINANTS[prime]
        if determinant != expected:
            raise AssertionError(
                f"rank-one fingerprint mismatch modulo {prime}: {determinant}"
            )
        rank = modular_rank(matrix, prime)
        if rank != 6:
            raise AssertionError(f"rank-one restriction rank is {rank}, expected 6")
        report["primes"][str(prime)] = {
            "rank": rank,
            "first_six_minor_determinant": determinant,
        }
    return report


def outer_involution_is_minus_weyl(
    groups: np.ndarray, outer_involution: np.ndarray
) -> bool:
    """Check the frozen identity ``groups[25865] == -outer_involution``."""

    group_array = _validated_groups(groups)
    tau = np.asarray(outer_involution, dtype=np.int64)
    if tau.shape != (6, 6) or group_array.shape[0] <= OUTER_LONGEST_WEYL_INDEX:
        return False
    return bool(
        np.array_equal(group_array[OUTER_LONGEST_WEYL_INDEX], -tau)
    )


def canonical_json_bytes(payload: Any) -> bytes:
    """Return the repository's canonical UTF-8 JSON encoding."""

    return (
        json.dumps(payload, sort_keys=True, indent=2, ensure_ascii=False) + "\n"
    ).encode("utf-8")


def write_json(path: Path, payload: Any) -> None:
    """Write canonical JSON; callers remain responsible for output scope."""

    path.write_bytes(canonical_json_bytes(payload))


def deterministic_npz_bytes(arrays: dict[str, np.ndarray]) -> bytes:
    """Serialize arrays to a byte-stable, pickle-free compressed NPZ."""

    output = BytesIO()
    with ZipFile(output, mode="w", compression=ZIP_DEFLATED, compresslevel=9) as archive:
        for name in sorted(arrays):
            array_buffer = BytesIO()
            np.lib.format.write_array(
                array_buffer, np.asarray(arrays[name]), allow_pickle=False
            )
            info = ZipInfo(f"{name}.npy", date_time=(1980, 1, 1, 0, 0, 0))
            info.compress_type = ZIP_DEFLATED
            info.external_attr = 0o600 << 16
            archive.writestr(
                info, array_buffer.getvalue(), compress_type=ZIP_DEFLATED
            )
    return output.getvalue()


def write_npz(path: Path, arrays: dict[str, np.ndarray]) -> None:
    """Write a deterministic NPZ; callers remain responsible for output scope."""

    path.write_bytes(deterministic_npz_bytes(arrays))


__all__ = [
    "CERTIFICATE_PRIMES",
    "D11_SEEDS",
    "D12_SEEDS",
    "EXPECTED_D11_EVALUATION_MATRICES",
    "EXPECTED_DETERMINANTS",
    "EXPECTED_RANK_ONE_D12_DETERMINANTS",
    "OUTER_LONGEST_WEYL_INDEX",
    "PAIRS",
    "TRIPLES",
    "WEYL_GROUP_ORDER",
    "canonical_json_bytes",
    "certificate_matrices_mod",
    "deterministic_npz_bytes",
    "dot_generators",
    "evaluate_basis_matrix_mod",
    "fi_fixture",
    "fi_fixtures",
    "modular_determinant",
    "modular_full_rank_minor",
    "modular_pivot_columns",
    "modular_rank",
    "outer_involution_is_minus_weyl",
    "rank_one_fi_fixture",
    "rank_one_restriction_matrix_mod",
    "rank_one_vector_fixture",
    "reynolds_basis_values_exact",
    "reynolds_basis_values_mod",
    "transformed_rows",
    "triple_generators",
    "verify_frozen_fingerprints",
    "verify_rank_one_fingerprints",
    "write_json",
    "write_npz",
]
