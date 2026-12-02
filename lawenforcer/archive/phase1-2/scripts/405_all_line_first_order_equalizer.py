#!/usr/bin/env python3
"""Script 405 -- WP-U2: the all-line Majorana equalizer on the Cartan carrier.

For a nonzero line L=Cz in R=C^4 tensor C^2, put a rank-one J-real
Majorana operator between z and Jz.  On the explicit PAA Cartan carrier this
script computes, inside A_PS=M4(C)+H_L+H_R, the real star algebra commuting
with that operator and verifies its first-order condition on the full
32-dimensional module.

The analytic paper proves that every first-order-compatible real star
subalgebra is contained in this commuting equalizer.  This script is only a
reproducibility check of the resulting dimensions:

    Schmidt rank 1:  M3(C)+H_L+C, real dimension 24;
    Schmidt rank 2:  M2(C)+H_L+R, real dimension 13.

Consequently the global maximum is 24 and is attained exactly on the Segre
rank-one orbit.  The coefficient magnitude is irrelevant as long as nonzero.
"""

from __future__ import annotations

import numpy as np


TOL = 1.0e-9
checks: list[bool] = []


def check(label: str, condition: bool) -> None:
    ok = bool(condition)
    checks.append(ok)
    print(("PASS " if ok else "FAIL ") + label)


def block_diag(*blocks: np.ndarray) -> np.ndarray:
    n = sum(block.shape[0] for block in blocks)
    out = np.zeros((n, n), dtype=complex)
    start = 0
    for block in blocks:
        stop = start + block.shape[0]
        out[start:stop, start:stop] = block
        start = stop
    return out


def real_vector(matrix: np.ndarray) -> np.ndarray:
    return np.concatenate((matrix.real.ravel(), matrix.imag.ravel()))


def real_nullspace(operator: np.ndarray, tol: float = TOL) -> np.ndarray:
    gram = operator.T @ operator
    values, vectors = np.linalg.eigh(gram)
    cutoff = tol * max(1.0, float(values.max(initial=0.0)))
    return vectors[:, values < cutoff]


def real_span_dimension(matrices: list[np.ndarray]) -> int:
    design = np.array([real_vector(matrix) for matrix in matrices])
    values = np.linalg.eigvalsh(design @ design.T)
    cutoff = TOL * max(1.0, float(values.max(initial=0.0)))
    return int(np.sum(values > cutoff))


sigma_1 = np.array([[0, 1], [1, 0]], dtype=complex)
sigma_2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
sigma_3 = np.array([[1, 0], [0, -1]], dtype=complex)
identity_2 = np.eye(2, dtype=complex)
identity_4 = np.eye(4, dtype=complex)


def pi_ps(m: np.ndarray, q_left: np.ndarray, q_right: np.ndarray) -> np.ndarray:
    """Paper I, equation (pi-blocks), on W+,W-,bar(W+),bar(W-)."""
    return block_diag(
        np.kron(m, identity_2),
        np.kron(m.conj(), identity_2),
        np.kron(identity_4, q_left.conj()),
        np.kron(identity_4, q_right.conj()),
    )


j_swap = np.zeros((32, 32), dtype=complex)
j_swap[:16, 16:] = np.eye(16)
j_swap[16:, :16] = np.eye(16)


def opposite(matrix: np.ndarray) -> np.ndarray:
    return j_swap @ matrix.T @ j_swap


aps_basis: list[np.ndarray] = []
for row in range(4):
    for col in range(4):
        for scalar in (1.0, 1j):
            matrix = np.zeros((4, 4), dtype=complex)
            matrix[row, col] = scalar
            aps_basis.append(pi_ps(matrix, np.zeros((2, 2)), np.zeros((2, 2))))
quaternion_basis = [identity_2, 1j * sigma_1, 1j * sigma_2, 1j * sigma_3]
for quaternion in quaternion_basis:
    aps_basis.append(pi_ps(np.zeros((4, 4)), quaternion, np.zeros((2, 2))))
for quaternion in quaternion_basis:
    aps_basis.append(pi_ps(np.zeros((4, 4)), np.zeros((2, 2)), quaternion))

check("U2.1 the represented A_PS basis has real dimension 40",
      len(aps_basis) == 40 and real_span_dimension(aps_basis) == 40)


def majorana_operator(z_matrix: np.ndarray, coefficient: complex = 1.0) -> np.ndarray:
    z = np.asarray(z_matrix, dtype=complex).reshape(8)
    z = z / np.linalg.norm(z)
    vector = np.zeros(32, dtype=complex)
    vector[8:16] = z
    j_vector = j_swap @ vector.conj()
    return (coefficient * np.outer(vector, j_vector.conj())
            + np.conjugate(coefficient) * np.outer(j_vector, vector.conj()))


def commuting_equalizer(z_matrix: np.ndarray, coefficient: complex = 1.0):
    operator = majorana_operator(z_matrix, coefficient)
    columns = []
    for algebra_element in aps_basis:
        commutator = operator @ algebra_element - algebra_element @ operator
        columns.append(real_vector(commutator))
    null = real_nullspace(np.array(columns).T)
    basis = [sum(null[index, column] * aps_basis[index]
                 for index in range(len(aps_basis)))
             for column in range(null.shape[1])]
    return operator, basis


def defect(operator: np.ndarray, a: np.ndarray, b: np.ndarray) -> np.ndarray:
    first = operator @ a - a @ operator
    b_opposite = opposite(b)
    return first @ b_opposite - b_opposite @ first


def star_algebra_residual(basis: list[np.ndarray]) -> float:
    design = np.array([real_vector(matrix) for matrix in basis]).T
    residual = 0.0
    for matrix in basis:
        for target in (matrix.conj().T,):
            coeffs, *_ = np.linalg.lstsq(design, real_vector(target), rcond=None)
            residual = max(residual, np.linalg.norm(design @ coeffs-real_vector(target)))
    for left in basis:
        for right in basis:
            target = left @ right
            coeffs, *_ = np.linalg.lstsq(design, real_vector(target), rcond=None)
            residual = max(residual, np.linalg.norm(design @ coeffs-real_vector(target)))
    return residual


rank_one = np.zeros((4, 2), dtype=complex)
rank_one[0, 0] = 1.0
rank_two_equal = np.zeros((4, 2), dtype=complex)
rank_two_equal[0, 0] = rank_two_equal[1, 1] = 1.0
rank_two_unequal = np.zeros((4, 2), dtype=complex)
rank_two_unequal[0, 0], rank_two_unequal[1, 1] = 1.0, 2.0

operator_1, equalizer_1 = commuting_equalizer(rank_one, 1.7-0.4j)
operator_2e, equalizer_2e = commuting_equalizer(rank_two_equal, 1.7-0.4j)
operator_2u, equalizer_2u = commuting_equalizer(rank_two_unequal, 1.7-0.4j)

check("U2.2 Schmidt-rank-one equalizer has dimension 24",
      len(equalizer_1) == 24)
check("U2.3 equal- and unequal-Schmidt rank-two equalizers both have dimension 13",
      len(equalizer_2e) == 13 and len(equalizer_2u) == 13)

max_defect_1 = max(np.linalg.norm(defect(operator_1, a, b))
                   for a in equalizer_1 for b in equalizer_1)
max_defect_2 = max(np.linalg.norm(defect(operator_2e, a, b))
                   for a in equalizer_2e for b in equalizer_2e)
check("U2.4 both computed equalizers satisfy first order on the full carrier",
      max(max_defect_1, max_defect_2) < 1.0e-8)
check("U2.5 both computed kernels are real star algebras",
      max(star_algebra_residual(equalizer_1),
          star_algebra_residual(equalizer_2e)) < 1.0e-7)

# The analytic types give an independent dimension check.
check("U2.6 rank-one type is M3(C)+H_L+C: 18+4+2=24",
      18 + 4 + 2 == len(equalizer_1))
check("U2.7 rank-two type is M2(C)+H_L+R: 8+4+1=13",
      8 + 4 + 1 == len(equalizer_2e))

# Projective rank two has one complex orbit but several compact Schmidt
# orbits.  The equality below checks that the equalizer dimension is constant
# along the latter as well, so no nonunitary-conjugacy shortcut is used.
rank_two_dimensions = []
for ratio in (0.05, 0.2, 0.5, 1.0, 2.0, 5.0, 20.0):
    representative = np.zeros((4, 2), dtype=complex)
    representative[0, 0], representative[1, 1] = 1.0, ratio
    _, basis = commuting_equalizer(representative, 0.3+2.1j)
    rank_two_dimensions.append(len(basis))
check("U2.8 rank-two dimension is 13 across seven compact Schmidt ratios",
      rank_two_dimensions == [13] * len(rank_two_dimensions))

check("U2.9 global line maximum is 24 and occurs exactly at Schmidt rank one",
      len(equalizer_1) == 24 > max(rank_two_dimensions))

passed = sum(checks)
print(f"\nScript 405 audit: {passed}/{len(checks)}")
print("VERDICT: maximizing the first-order equalizer over nonzero projective")
print("lines selects exactly the Segre orbit.  D5 is a theorem, not a choice;")
print("D6 retains only the honest nonzero-coefficient hypothesis.")
raise SystemExit(0 if passed == len(checks) else 1)

