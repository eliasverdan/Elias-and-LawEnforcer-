#!/usr/bin/env python3
"""Exact helper routines for the Script-500 marked-K3 period lift.

The canonical Script-500 candidate is rational.  This module keeps every
claim-bearing calculation rational as well: the lattice and frame, the
positive majorant, Gram--LLL, LDL/Fincke--Pohst enumeration, and the final
per-root clearance inequalities.  Floating point is used only by the optional
``discover_dyadic_separator`` routine to propose a witness; a proposed witness
has no status until ``replay_dyadic_separator`` accepts it exactly.

The module performs no file I/O and has no command-line entry point.  Its
coordinate order is

``(e1,f1,e2,f2,e3,f3,C1,...,C8,D1,...,D8)``.

For coefficient matrices ``H`` the flattened order is row-major,
``(alpha, physical-column)``.  Consequently the coefficient-space Gram is
``A_E6 kron I_3``.  This convention is deliberately stated here because the
opposite Kronecker order silently corrupts the wall-distance calculation.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from math import isqrt, sqrt
from typing import Iterable, Sequence

import numpy as np
import sympy as sp

try:  # Direct execution/import with ``scripts`` on sys.path.
    from sc491_k3_atlas_helpers import (
        ALPHA_TO_PUBLISHED,
        gate467_e6_cartan,
        standard_k3_lattice_gram,
    )
except ModuleNotFoundError:  # Namespace-package import from the repo root.
    from scripts.sc491_k3_atlas_helpers import (  # type: ignore[no-redef]
        ALPHA_TO_PUBLISHED,
        gate467_e6_cartan,
        standard_k3_lattice_gram,
    )


RAW_CANDIDATE: tuple[tuple[int, int, int], ...] = (
    (-1, 5, 6),
    (0, 11, 10),
    (4, 12, 15),
    (1, 5, 13),
    (3, 3, 6),
    (2, 5, 9),
)

COMPLEMENT_C_NUMERATOR: tuple[tuple[int, int, int], ...] = (
    (0, 0, 2),
    (3, -3, -2),
    (2, 3, -2),
    (-1, 3, -1),
    (-2, 2, -2),
    (-1, 1, 0),
    (-3, -3, 3),
    (2, 2, 0),
    (2, -1, 0),
    (2, -3, -1),
)

# Exact Gram--LLL witness for the Smith-kernel basis returned by SymPy 1.14's
# deterministic Smith decomposition of the frozen centre period map.  Some
# entries are large because the Smith right transformation is itself a Bezout
# basis.  Discovery of this matrix took roughly a minute with the deliberately
# simple exact reducer below; exact replay (unimodularity, reduced Gram,
# size-reduction and Lovasz inequalities) is fast and is what canonical runs
# use.  If the upstream Smith basis changes, replay fails closed.
CENTRE_KERNEL_LLL_TRANSFORM: tuple[tuple[int, ...], ...] = (
    (456424385, 0, 912848770, 290742333274, -291198757659, 291655182044, 582853939703, 0, -291198757659, 290742333274, 291655182044, -456424385, -291655182044, 290742333274, 291198757659, 290742333274, -10761117726218, 1435454690970, 126475876299038),
    (11685109551936, 0, 23370219103872, 7443414785325673, -7455099894877609, 7466785004429545, 14921884899307154, 0, -7455099894877609, 7443414785325673, 7466785004429545, -11685109551936, -7466785004429545, 7443414785325673, 7455099894877609, 7443414785325673, -471621315587745241, 36749669544550925, 3237961245719518001),
    (-1, 0, 0, 1, 0, 0, 0, -1, 0, 2, -1, -1, 0, 1, -2, 0, -41, 61, 75),
    (6, 1, 0, 6, 0, -6, 0, 0, -6, 6, 6, 5, -5, 5, 3, -1, 151, -89, 312),
    (4, 0, 0, 4, 0, -4, 0, 0, -4, 4, 4, 0, -4, 0, 0, 0, 73, -111, 167),
    (2, 0, 0, 2, 0, -2, 0, 0, -2, 2, 2, 1, 0, 1, 2, 1, 57, -5, 90),
    (3, -1, 0, 3, 0, -3, 0, 0, -3, 3, 3, 3, -2, 2, 2, -2, 86, -44, 142),
    (4, 1, 0, 4, 0, -4, 0, 0, -4, 4, 4, 3, -3, 2, 3, -2, 120, -82, 166),
    (5, 0, 0, 5, 0, -5, 0, 0, -5, 5, 5, 1, -5, 3, 3, -1, 108, -121, 274),
    (1, 0, 0, 2, 0, -2, -1, 0, -2, 2, 1, 0, -1, 1, -1, -1, -24, 0, 0),
    (3, 0, 0, 3, 0, -3, 0, 0, -3, 3, 3, 0, -1, 1, -1, -1, 23, -73, 73),
    (1, 0, 2, 2, 5, 0, -3, -2, 6, -4, -2, 0, -5, 5, -5, -5, 23, -48, -72),
    (1, 0, 1, 1, 3, -2, -1, -2, 3, -2, 0, 0, -3, 3, -3, -3, 12, 23, -72),
    (0, 0, -1, 1, 1, 0, -2, 0, 2, -2, 0, 0, -1, 1, -1, -1, 24, 48, -48),
    (1, 0, 1, 2, 2, 0, -2, -2, 3, -2, -2, 0, -3, 3, -3, -3, -1, 24, -24),
    (0, 0, 0, 2, 3, 0, -2, -1, 4, -2, -1, 0, -3, 3, -3, -3, -36, 72, 72),
    (1, 0, 2, 1, 4, 0, -2, -3, 5, -3, -1, 0, -4, 4, -4, -4, -1, -49, -48),
    (1, 0, 1, 1, 0, -1, 0, -1, 1, -1, 1, 0, -1, 1, -1, -1, 0, -48, 24),
    (1, 0, 1, 1, 1, -1, 0, -1, 1, -2, 1, 0, -2, 2, -2, -2, 12, -49, 73),
)

FI_RADIUS = sp.Rational(1, 16)
ELLIPSOID_BOUND = sp.Integer(4)


def _rational(value: object) -> sp.Rational:
    """Return ``value`` as a SymPy rational, rejecting inexact floats."""

    if isinstance(value, float) or isinstance(value, np.floating):
        raise TypeError("claim-bearing exact arithmetic may not ingest a float")
    answer = sp.Rational(value)
    if not answer.is_Rational:
        raise TypeError(f"value is not rational: {value!r}")
    return answer


def _fraction(value: object) -> Fraction:
    rational = _rational(value)
    return Fraction(int(rational.p), int(rational.q))


def _sympy_fraction(value: Fraction) -> sp.Rational:
    return sp.Rational(value.numerator, value.denominator)


def _fraction_rows(matrix: sp.MatrixBase) -> list[list[Fraction]]:
    return [[_fraction(matrix[i, j]) for j in range(matrix.cols)] for i in range(matrix.rows)]


def _sympy_rows(rows: Sequence[Sequence[Fraction]]) -> sp.Matrix:
    return sp.Matrix([[_sympy_fraction(value) for value in row] for row in rows])


def _floor_fraction(value: Fraction) -> int:
    return value.numerator // value.denominator


def _ceil_fraction(value: Fraction) -> int:
    return -((-value.numerator) // value.denominator)


def _nearest_integer(value: Fraction) -> int:
    """Nearest integer, with exact half ties taken away from zero."""

    if value >= 0:
        return _floor_fraction(value + Fraction(1, 2))
    return _ceil_fraction(value - Fraction(1, 2))


def _ceil_sqrt_fraction(value: Fraction) -> int:
    """Return ``ceil(sqrt(value))`` using integer arithmetic only."""

    if value < 0:
        raise ValueError("cannot take the square root of a negative rational")
    if value == 0:
        return 0
    numerator = value.numerator
    denominator = value.denominator
    # sqrt(n/d) = sqrt(n*d)/d.  The following is deliberately an upper
    # integer bound; leaf tests use the original rational quadratic form.
    scaled = numerator * denominator
    root = isqrt(scaled)
    quotient, remainder = divmod(root, denominator)
    if remainder == 0 and root * root == scaled:
        return quotient
    return quotient + 1


def _integer_matrix_det(matrix: Sequence[Sequence[int]]) -> int:
    return int(sp.Matrix(matrix).det())


def e6_embedding() -> sp.Matrix:
    """Return the frozen primitive ``E6 -> Lambda_K3`` embedding."""

    embedding = sp.zeros(22, 6)
    for alpha, published_index in enumerate(ALPHA_TO_PUBLISHED):
        embedding[6 + published_index, alpha] = 1
    return embedding


def complement_basis() -> sp.Matrix:
    """Return the frozen rational ten-column negative-complement basis ``K``."""

    basis = sp.zeros(22, 10)
    basis[6 + 6, 0] = 1
    first_e8_second = (
        sp.Rational(2),
        sp.Rational(4, 3),
        sp.Rational(2, 3),
        sp.Rational(1),
        sp.Rational(4, 3),
        sp.Rational(5, 3),
        sp.Rational(0),
        sp.Rational(1),
    )
    for row, value in enumerate(first_e8_second):
        basis[6 + row, 1] = value
    for index in range(8):
        basis[14 + index, 2 + index] = 1
    return basis


def frozen_completion_matrix() -> sp.Matrix:
    return sp.Matrix(COMPLEMENT_C_NUMERATOR) / 7


def frozen_registry_centre() -> sp.Matrix:
    """Return the rational registry centre ``X0=M/12``."""

    return sp.Matrix(RAW_CANDIDATE) / 12


def hyperbolic_graph(symmetric_matrix: sp.MatrixBase, *, affine: bool = True) -> sp.Matrix:
    """Return ``U(T)`` or its linear part in the three hyperbolic planes."""

    matrix = sp.Matrix(symmetric_matrix)
    if matrix.shape != (3, 3) or sp.simplify(matrix - matrix.T) != sp.zeros(3):
        raise ValueError("hyperbolic graph input must be symmetric 3 by 3")
    answer = sp.zeros(22, 3)
    if affine:
        for column in range(3):
            answer[2 * column, column] = 1
    for row in range(3):
        for column in range(3):
            answer[2 * row + 1, column] = matrix[row, column] / 2
    return answer


def frozen_rational_completion(x: sp.MatrixBase | None = None) -> dict[str, sp.Matrix]:
    """Construct the exact frozen rational Script-500 registry frame.

    The returned dictionary includes all matrices needed to independently
    replay the marking, complement, Gram and period identities.
    """

    gram = standard_k3_lattice_gram()
    cartan = gate467_e6_cartan()
    embedding = e6_embedding()
    complement = complement_basis()
    complement_gram = sp.simplify(-complement.T * gram * complement)
    completion = frozen_completion_matrix()
    coefficient = frozen_registry_centre() if x is None else sp.Matrix(x)
    if coefficient.shape != (6, 3):
        raise ValueError("coefficient matrix must have shape (6,3)")
    tensor = sp.eye(3) + coefficient.T * cartan * coefficient + completion.T * complement_gram * completion
    frame = hyperbolic_graph(tensor) - embedding * coefficient + complement * completion
    period = sp.simplify(embedding.T * gram * frame)
    gram_residual = sp.simplify(frame.T * gram * frame - sp.eye(3))
    period_residual = sp.simplify(period - cartan * coefficient)
    return {
        "gram22": gram,
        "cartan_e6": cartan,
        "embedding22x6": embedding,
        "complement22x10": complement,
        "complement_gram10": complement_gram,
        "completion_C10x3": completion,
        "X6x3": coefficient,
        "T3": tensor,
        "frame22x3": frame,
        "period6x3": period,
        "gram_residual3": gram_residual,
        "period_residual6x3": period_residual,
    }


def standard_coefficient_directions() -> tuple[sp.Matrix, ...]:
    """Return the 18 row-major standard directions in ``R^(6x3)``."""

    directions: list[sp.Matrix] = []
    for alpha in range(6):
        for column in range(3):
            direction = sp.zeros(6, 3)
            direction[alpha, column] = 1
            directions.append(direction)
    return tuple(directions)


def frozen_registry_jets(
    x: sp.MatrixBase | None = None,
    directions: Sequence[sp.MatrixBase] | None = None,
) -> dict[str, object]:
    """Return all exact first and ordered second jets of ``V_C``."""

    coefficient = frozen_registry_centre() if x is None else sp.Matrix(x)
    cartan = gate467_e6_cartan()
    embedding = e6_embedding()
    chosen = tuple(sp.Matrix(item) for item in (directions or standard_coefficient_directions()))
    if any(item.shape != (6, 3) for item in chosen):
        raise ValueError("every coefficient direction must have shape (6,3)")

    first_t: list[sp.Matrix] = []
    first_v: list[sp.Matrix] = []
    for direction in chosen:
        dt = sp.simplify(direction.T * cartan * coefficient + coefficient.T * cartan * direction)
        first_t.append(dt)
        first_v.append(hyperbolic_graph(dt, affine=False) - embedding * direction)

    second_t: list[list[sp.Matrix]] = []
    second_v: list[list[sp.Matrix]] = []
    for left in chosen:
        t_row: list[sp.Matrix] = []
        v_row: list[sp.Matrix] = []
        for right in chosen:
            d2t = sp.simplify(left.T * cartan * right + right.T * cartan * left)
            t_row.append(d2t)
            v_row.append(hyperbolic_graph(d2t, affine=False))
        second_t.append(t_row)
        second_v.append(v_row)

    return {
        "directions": chosen,
        "first_T": tuple(first_t),
        "first_frame": tuple(first_v),
        "second_T": tuple(tuple(row) for row in second_t),
        "second_frame": tuple(tuple(row) for row in second_v),
        "third_and_higher_zero": True,
    }


@dataclass(frozen=True)
class ExactLDL:
    """An exact unit-lower ``L D L^T`` decomposition."""

    lower: tuple[tuple[Fraction, ...], ...]
    pivots: tuple[Fraction, ...]

    @property
    def dimension(self) -> int:
        return len(self.pivots)

    def lower_sympy(self) -> sp.Matrix:
        return _sympy_rows(self.lower)

    def diagonal_sympy(self) -> sp.Matrix:
        return sp.diag(*(_sympy_fraction(value) for value in self.pivots))


def exact_ldl(matrix: sp.MatrixBase | Sequence[Sequence[object]]) -> ExactLDL:
    """Compute exact rational ``L D L^T`` and prove positive definiteness."""

    source = sp.Matrix(matrix)
    if source.rows != source.cols or source != source.T:
        raise ValueError("LDL input must be square and symmetric")
    a = _fraction_rows(source)
    n = len(a)
    lower = [[Fraction(int(i == j), 1) for j in range(n)] for i in range(n)]
    pivots = [Fraction(0) for _ in range(n)]
    for i in range(n):
        for j in range(i):
            numerator = a[i][j]
            for k in range(j):
                numerator -= lower[i][k] * pivots[k] * lower[j][k]
            if pivots[j] == 0:
                raise ArithmeticError("zero LDL pivot")
            lower[i][j] = numerator / pivots[j]
        pivot = a[i][i]
        for k in range(i):
            pivot -= lower[i][k] * lower[i][k] * pivots[k]
        if pivot <= 0:
            raise ArithmeticError(f"matrix is not positive definite at LDL pivot {i}: {pivot}")
        pivots[i] = pivot

    result = ExactLDL(tuple(tuple(row) for row in lower), tuple(pivots))
    # Independent exact reconstruction.  This is cheap in dimension 22 and
    # prevents a malformed decomposition from entering the enumerator.
    reconstructed = result.lower_sympy() * result.diagonal_sympy() * result.lower_sympy().T
    if reconstructed != source:
        raise ArithmeticError("exact LDL reconstruction failed")
    return result


def _gram_schmidt_from_gram(
    gram: Sequence[Sequence[Fraction]],
) -> tuple[list[list[Fraction]], list[Fraction]]:
    n = len(gram)
    mu = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    norms = [Fraction(0) for _ in range(n)]
    for i in range(n):
        for j in range(i):
            numerator = gram[i][j]
            for k in range(j):
                numerator -= mu[i][k] * mu[j][k] * norms[k]
            if norms[j] <= 0:
                raise ArithmeticError("nonpositive Gram--Schmidt norm")
            mu[i][j] = numerator / norms[j]
        norm = gram[i][i]
        for k in range(i):
            norm -= mu[i][k] * mu[i][k] * norms[k]
        if norm <= 0:
            raise ArithmeticError("Gram matrix is not positive definite")
        norms[i] = norm
    return mu, norms


@dataclass(frozen=True)
class ExactLLL:
    transformation: tuple[tuple[int, ...], ...]
    reduced_gram: tuple[tuple[Fraction, ...], ...]
    mu: tuple[tuple[Fraction, ...], ...]
    gram_schmidt_norms: tuple[Fraction, ...]
    iterations: int

    def transformation_sympy(self) -> sp.Matrix:
        return sp.Matrix(self.transformation)

    def reduced_gram_sympy(self) -> sp.Matrix:
        return _sympy_rows(self.reduced_gram)


def exact_gram_lll(
    matrix: sp.MatrixBase | Sequence[Sequence[object]],
    *,
    delta: Fraction = Fraction(3, 4),
    max_iterations: int = 100_000,
) -> ExactLLL:
    """Exactly LLL-reduce a positive rational Gram matrix.

    Columns of the returned unimodular matrix ``U`` are the reduced lattice
    basis in original coordinates, so the reduced Gram is ``U.T*M*U``.
    LLL is used only to accelerate enumeration; completeness depends on the
    exact unimodularity and exact Fincke--Pohst bounds below.
    """

    source = sp.Matrix(matrix)
    exact_ldl(source)
    if not (Fraction(1, 4) < delta < Fraction(1)):
        raise ValueError("LLL delta must lie in (1/4,1)")
    n = source.rows
    source_fraction = _fraction_rows(source)
    transform = [[int(i == j) for j in range(n)] for i in range(n)]

    def transformed_gram() -> list[list[Fraction]]:
        answer = [[Fraction(0) for _ in range(n)] for _ in range(n)]
        for i in range(n):
            for j in range(i + 1):
                value = Fraction(0)
                for a in range(n):
                    if transform[a][i] == 0:
                        continue
                    for b in range(n):
                        if transform[b][j] != 0:
                            value += transform[a][i] * source_fraction[a][b] * transform[b][j]
                answer[i][j] = value
                answer[j][i] = value
        return answer

    gram = transformed_gram()
    mu, norms = _gram_schmidt_from_gram(gram)
    k = 1
    iterations = 0
    while k < n:
        iterations += 1
        if iterations > max_iterations:
            raise RuntimeError("exact Gram--LLL exceeded its registered iteration ceiling")

        reduced = False
        for j in range(k - 1, -1, -1):
            quotient = _nearest_integer(mu[k][j])
            if quotient:
                for row in range(n):
                    transform[row][k] -= quotient * transform[row][j]
                gram = transformed_gram()
                mu, norms = _gram_schmidt_from_gram(gram)
                reduced = True
        if reduced:
            # The full exact recomputation above is intentionally slower than
            # update formulas but much easier to audit.
            pass

        if norms[k] >= (delta - mu[k][k - 1] * mu[k][k - 1]) * norms[k - 1]:
            k += 1
            continue

        for row in range(n):
            transform[row][k], transform[row][k - 1] = transform[row][k - 1], transform[row][k]
        gram = transformed_gram()
        mu, norms = _gram_schmidt_from_gram(gram)
        k = max(1, k - 1)

    determinant = _integer_matrix_det(transform)
    if abs(determinant) != 1:
        raise ArithmeticError(f"LLL transformation is not unimodular: det={determinant}")
    transformed_exact = sp.Matrix(transform).T * source * sp.Matrix(transform)
    gram_exact = _sympy_rows(gram)
    if transformed_exact != gram_exact:
        raise ArithmeticError("LLL reduced Gram does not replay against the original form")

    return ExactLLL(
        transformation=tuple(tuple(row) for row in transform),
        reduced_gram=tuple(tuple(row) for row in gram),
        mu=tuple(tuple(row) for row in mu),
        gram_schmidt_norms=tuple(norms),
        iterations=iterations,
    )


def replay_gram_lll(
    matrix: sp.MatrixBase | Sequence[Sequence[object]],
    transformation: Sequence[Sequence[int]],
    *,
    delta: Fraction = Fraction(3, 4),
) -> ExactLLL:
    """Exactly replay a frozen unimodular Gram--LLL witness.

    This performs no reduction search.  It independently verifies the
    transformation determinant, reconstructs the reduced Gram, recomputes all
    Gram--Schmidt data, and checks every size-reduction and Lovasz inequality.
    """

    source = sp.Matrix(matrix)
    exact_ldl(source)
    n = source.rows
    if len(transformation) != n or any(len(row) != n for row in transformation):
        raise ValueError("frozen LLL transformation has the wrong shape")
    transform = tuple(tuple(int(value) for value in row) for row in transformation)
    transform_matrix = sp.Matrix(transform)
    determinant = int(transform_matrix.det())
    if abs(determinant) != 1:
        raise ArithmeticError(f"frozen LLL transformation is not unimodular: det={determinant}")
    reduced = sp.simplify(transform_matrix.T * source * transform_matrix)
    reduced_rows = _fraction_rows(reduced)
    mu, norms = _gram_schmidt_from_gram(reduced_rows)
    for i in range(n):
        for j in range(i):
            if abs(mu[i][j]) > Fraction(1, 2):
                raise ArithmeticError(f"frozen LLL witness is not size-reduced at ({i},{j})")
    for k in range(1, n):
        if norms[k] < (delta - mu[k][k - 1] * mu[k][k - 1]) * norms[k - 1]:
            raise ArithmeticError(f"frozen LLL witness fails Lovasz at index {k}")
    return ExactLLL(
        transformation=transform,
        reduced_gram=tuple(tuple(row) for row in reduced_rows),
        mu=tuple(tuple(row) for row in mu),
        gram_schmidt_norms=tuple(norms),
        iterations=0,
    )


@dataclass(frozen=True)
class FinckePohstResult:
    vectors: tuple[tuple[int, ...], ...]
    reduced_vectors: tuple[tuple[int, ...], ...]
    bound: Fraction
    visited_nodes: int
    lll: ExactLLL
    ldl: ExactLDL


def exact_fincke_pohst(
    matrix: sp.MatrixBase | Sequence[Sequence[object]],
    bound: object,
    *,
    lll: ExactLLL | None = None,
    max_nodes: int | None = None,
) -> FinckePohstResult:
    """Enumerate the closed integral ellipsoid ``x.T*M*x <= bound`` exactly."""

    source = sp.Matrix(matrix)
    target = _fraction(bound)
    if target < 0:
        raise ValueError("ellipsoid bound must be nonnegative")
    reduction = exact_gram_lll(source) if lll is None else lll
    transform = reduction.transformation
    transform_matrix = sp.Matrix(transform)
    if abs(int(transform_matrix.det())) != 1:
        raise ArithmeticError("supplied LLL transformation is not unimodular")
    reduced_sympy = transform_matrix.T * source * transform_matrix
    if reduced_sympy != reduction.reduced_gram_sympy():
        raise ArithmeticError("supplied LLL data do not match the requested Gram matrix")
    decomposition = exact_ldl(reduced_sympy)
    lower = decomposition.lower
    pivots = decomposition.pivots
    n = source.rows
    current = [0 for _ in range(n)]
    reduced_vectors: list[tuple[int, ...]] = []
    visited_nodes = 0

    def recurse(index: int, partial: Fraction) -> None:
        nonlocal visited_nodes
        if index < 0:
            reduced_vectors.append(tuple(current))
            return
        remaining = target - partial
        if remaining < 0:
            return
        centre = sum((lower[j][index] * current[j] for j in range(index + 1, n)), Fraction(0))
        # Tight exact integer bounds.  For d=a/b, c=p/q and R=m/n,
        #
        #   d (z+c)^2 <= R
        # iff a*n*(z*q+p)^2 <= m*b*q^2.
        #
        # Bounding the integer numerator ``z*q+p`` directly avoids the one
        # surplus integer on each side introduced by a ceil(sqrt(R/d)) bound;
        # in dimension 22 that seemingly harmless slack is very expensive.
        pivot = pivots[index]
        numerator_bound_squared = (
            remaining.numerator
            * pivot.denominator
            * centre.denominator
            * centre.denominator
        ) // (remaining.denominator * pivot.numerator)
        numerator_bound = isqrt(numerator_bound_squared)
        low = _ceil_fraction(
            Fraction(-numerator_bound - centre.numerator, centre.denominator)
        )
        high = _floor_fraction(
            Fraction(numerator_bound - centre.numerator, centre.denominator)
        )
        candidates = sorted(range(low, high + 1), key=lambda value: (abs(Fraction(value) + centre), value))
        for value in candidates:
            visited_nodes += 1
            if max_nodes is not None and visited_nodes > max_nodes:
                raise RuntimeError("exact Fincke--Pohst exceeded its registered node ceiling")
            term = pivots[index] * (Fraction(value) + centre) ** 2
            if term <= remaining:
                current[index] = value
                recurse(index - 1, partial + term)
        current[index] = 0

    recurse(n - 1, Fraction(0))

    source_numerator, source_denominator = _scaled_integer_matrix(source)
    original_vectors: list[tuple[int, ...]] = []
    for reduced_vector in reduced_vectors:
        original = tuple(
            sum(transform[row][column] * reduced_vector[column] for column in range(n))
            for row in range(n)
        )
        norm = Fraction(
            _integer_quadratic_form(original, source_numerator),
            source_denominator,
        )
        if norm > target:
            raise ArithmeticError("Fincke--Pohst emitted a vector outside the exact ellipsoid")
        original_vectors.append(original)
    if len(set(original_vectors)) != len(original_vectors):
        raise ArithmeticError("Fincke--Pohst emitted duplicate lattice vectors")

    paired = sorted(zip(original_vectors, reduced_vectors), key=lambda item: item[0])
    return FinckePohstResult(
        vectors=tuple(item[0] for item in paired),
        reduced_vectors=tuple(item[1] for item in paired),
        bound=target,
        visited_nodes=visited_nodes,
        lll=reduction,
        ldl=decomposition,
    )


def centre_majorant(frame: sp.MatrixBase | None = None) -> sp.Matrix:
    """Return the exact rational centre majorant ``2GW W^TG-G``."""

    gram = standard_k3_lattice_gram()
    chosen = frozen_rational_completion()["frame22x3"] if frame is None else sp.Matrix(frame)
    if chosen.shape != (22, 3) or sp.simplify(chosen.T * gram * chosen) != sp.eye(3):
        raise ValueError("majorant frame must be an exact G-orthonormal positive frame")
    answer = sp.simplify(2 * gram * chosen * chosen.T * gram - gram)
    exact_ldl(answer)
    # ``G`` is the lattice bilinear form, not an involution in this integral
    # E8 basis.  The generalized-metric identity therefore contains G^{-1}.
    if sp.simplify(answer * gram.inv() * answer - gram) != sp.zeros(22):
        raise ArithmeticError("majorant does not obey M G^{-1} M = G")
    return answer


def exact_majorant_reduction() -> dict[str, sp.Rational | sp.Matrix]:
    """Replay the exact radius-1/16 reduction to ``r.T*M0*r < 4``."""

    data = frozen_rational_completion()
    cartan = data["cartan_e6"]
    centre = data["X6x3"]
    b = sp.simplify(centre.T * cartan * centre)
    if sp.simplify(sp.trace(b)) != 1:
        raise ArithmeticError("registered candidate does not have tr(X0^T A X0)=1")
    exact_ldl(b)
    radius = FI_RADIUS
    # C1 <= sqrt(2), C2 <= 1/sqrt(2):
    # delta <= sqrt(2) r + r^2/sqrt(2) = 33/(256 sqrt(2)).
    delta_squared = sp.Rational(1089, 131072)
    crossing_bound = sp.simplify(2 / (1 - 2 * delta_squared))
    if crossing_bound != sp.Rational(131072, 64447) or not crossing_bound < 4:
        raise ArithmeticError("registered majorant reduction arithmetic failed")
    return {
        "B3": b,
        "trace_B": sp.Rational(1),
        "radius": radius,
        "linear_constant_squared_upper": sp.Rational(2),
        "quadratic_constant_squared_upper": sp.Rational(1, 2),
        "delta_squared_upper": delta_squared,
        "crossing_majorant_upper": crossing_bound,
        "enumeration_bound": sp.Rational(4),
    }


@dataclass(frozen=True)
class MajorantCensus:
    ellipsoid: FinckePohstResult
    roots: tuple[tuple[int, ...], ...]
    root_squares: tuple[int, ...]
    root_majorant_norms: tuple[Fraction, ...]


def exact_majorant_root_census(
    *,
    bound: object = ELLIPSOID_BOUND,
    max_nodes: int | None = None,
    lll: ExactLLL | None = None,
) -> MajorantCensus:
    """Enumerate the exact majorant ellipsoid and filter all integral roots."""

    majorant = centre_majorant()
    ellipsoid = exact_fincke_pohst(majorant, bound, lll=lll, max_nodes=max_nodes)
    gram = standard_k3_lattice_gram()
    gram_integer = tuple(
        tuple(int(gram[i, j]) for j in range(gram.cols))
        for i in range(gram.rows)
    )
    roots: list[tuple[int, ...]] = []
    squares: list[int] = []
    root_majorant_norms: list[Fraction] = []
    majorant_numerator, majorant_denominator = _scaled_integer_matrix(majorant)
    for vector in ellipsoid.vectors:
        square = _integer_quadratic_form(vector, gram_integer)
        if square == -2:
            roots.append(vector)
            squares.append(-2)
            root_majorant_norms.append(
                Fraction(
                    _integer_quadratic_form(vector, majorant_numerator),
                    majorant_denominator,
                )
            )
    return MajorantCensus(
        ellipsoid,
        tuple(roots),
        tuple(squares),
        tuple(root_majorant_norms),
    )


@dataclass(frozen=True)
class CentreKernelCertificate:
    """Exact Smith/kernel/minimum certificate for the centre period map."""

    denominator: int
    integer_period_map: tuple[tuple[int, ...], ...]
    smith_diagonal: tuple[int, ...]
    smith_left: tuple[tuple[int, ...], ...]
    smith_right: tuple[tuple[int, ...], ...]
    rank: int
    saturated: bool
    kernel_basis: tuple[tuple[int, ...], ...]
    restricted_gram: tuple[tuple[Fraction, ...], ...]
    restricted_determinant: Fraction
    enumeration: FinckePohstResult
    minimum_nonzero_norm: Fraction
    minimum_kernel_coordinates: tuple[tuple[int, ...], ...]
    minimum_lattice_vectors: tuple[tuple[int, ...], ...]

    def integer_period_map_sympy(self) -> sp.Matrix:
        return sp.Matrix(self.integer_period_map)

    def smith_left_sympy(self) -> sp.Matrix:
        return sp.Matrix(self.smith_left)

    def smith_right_sympy(self) -> sp.Matrix:
        return sp.Matrix(self.smith_right)

    def kernel_basis_sympy(self) -> sp.Matrix:
        return sp.Matrix(self.kernel_basis)

    def restricted_gram_sympy(self) -> sp.Matrix:
        return _sympy_rows(self.restricted_gram)


def exact_centre_kernel_certificate(
    *,
    search_bound: object = sp.Integer(4),
    max_nodes: int | None = None,
    use_frozen_lll: bool = True,
) -> CentreKernelCertificate:
    """Build the mandatory exact centre Smith and minimum-norm certificate.

    The right Smith transformation supplies a saturated rank-19 integer
    kernel.  The minimum search is then an exact Fincke--Pohst enumeration in
    that kernel basis under the positive form ``-G``.
    """

    from sympy import ZZ
    from sympy.polys.matrices import DomainMatrix
    from sympy.polys.matrices.normalforms import smith_normal_decomp

    gram = standard_k3_lattice_gram()
    frame = frozen_rational_completion()["frame22x3"]
    period_map = sp.simplify(frame.T * gram)
    denominators = [int(sp.denom(value)) for value in period_map]
    denominator = 1
    for value in denominators:
        denominator = int(sp.ilcm(denominator, value))
    integer_map = (denominator * period_map).applyfunc(int)
    if integer_map.applyfunc(lambda value: sp.Rational(value, denominator)) != period_map:
        raise ArithmeticError("integer centre-period map does not reconstruct the rational map")

    domain = DomainMatrix.from_Matrix(integer_map, fmt="dense").convert_to(ZZ)
    smith_domain, left_domain, right_domain = smith_normal_decomp(domain)
    smith = smith_domain.to_Matrix()
    left = left_domain.to_Matrix()
    right = right_domain.to_Matrix()
    if left * integer_map * right != smith:
        raise ArithmeticError("Smith transformations do not replay")
    if abs(int(left.det())) != 1 or abs(int(right.det())) != 1:
        raise ArithmeticError("Smith transformations are not unimodular")
    diagonal = tuple(
        abs(int(smith[index, index]))
        for index in range(min(smith.rows, smith.cols))
        if smith[index, index] != 0
    )
    rank = len(diagonal)
    if any(diagonal[index + 1] % diagonal[index] for index in range(len(diagonal) - 1)):
        raise ArithmeticError("Smith diagonal does not satisfy the divisibility chain")
    kernel = right[:, rank:]
    if integer_map * kernel != sp.zeros(integer_map.rows, kernel.cols):
        raise ArithmeticError("right-Smith kernel does not lie in the integer period kernel")
    saturated = abs(int(right.det())) == 1 and kernel.cols == 22 - rank
    if not saturated:
        raise ArithmeticError("centre period kernel is not certified saturated")

    restricted = sp.simplify(-kernel.T * gram * kernel)
    exact_ldl(restricted)
    frozen_lll = (
        replay_gram_lll(restricted, CENTRE_KERNEL_LLL_TRANSFORM)
        if use_frozen_lll
        else None
    )
    enumeration = exact_fincke_pohst(
        restricted,
        search_bound,
        lll=frozen_lll,
        max_nodes=max_nodes,
    )
    restricted_fraction = _fraction_rows(restricted)
    nonzero: list[tuple[Fraction, tuple[int, ...]]] = []
    for vector in enumeration.vectors:
        if not any(vector):
            continue
        norm = Fraction(0)
        for i in range(len(vector)):
            for j in range(len(vector)):
                norm += vector[i] * restricted_fraction[i][j] * vector[j]
        nonzero.append((norm, vector))
    if not nonzero:
        raise ArithmeticError("centre-kernel bound contains no nonzero vector")
    minimum = min(item[0] for item in nonzero)
    witnesses_kernel = tuple(item[1] for item in nonzero if item[0] == minimum)
    witnesses_lattice: list[tuple[int, ...]] = []
    for coordinates in witnesses_kernel:
        lattice = kernel * sp.Matrix(coordinates)
        lattice_tuple = tuple(int(lattice[index, 0]) for index in range(22))
        if (sp.Matrix(lattice_tuple).T * gram * sp.Matrix(lattice_tuple))[0] != -_sympy_fraction(minimum):
            raise ArithmeticError("centre minimum witness fails direct K3-lattice replay")
        if period_map * sp.Matrix(lattice_tuple) != sp.zeros(3, 1):
            raise ArithmeticError("centre minimum witness fails direct period-kernel replay")
        witnesses_lattice.append(lattice_tuple)

    return CentreKernelCertificate(
        denominator=denominator,
        integer_period_map=tuple(tuple(int(integer_map[i, j]) for j in range(22)) for i in range(3)),
        smith_diagonal=diagonal,
        smith_left=tuple(tuple(int(left[i, j]) for j in range(left.cols)) for i in range(left.rows)),
        smith_right=tuple(tuple(int(right[i, j]) for j in range(right.cols)) for i in range(right.rows)),
        rank=rank,
        saturated=saturated,
        kernel_basis=tuple(tuple(int(kernel[i, j]) for j in range(kernel.cols)) for i in range(kernel.rows)),
        restricted_gram=tuple(tuple(row) for row in restricted_fraction),
        restricted_determinant=_fraction(restricted.det()),
        enumeration=enumeration,
        minimum_nonzero_norm=minimum,
        minimum_kernel_coordinates=witnesses_kernel,
        minimum_lattice_vectors=tuple(witnesses_lattice),
    )


@dataclass(frozen=True)
class RootPeriodPolynomial:
    centre_period: tuple[Fraction, Fraction, Fraction]
    linear_map: tuple[tuple[Fraction, ...], ...]
    hyperbolic_e_coefficients: tuple[int, int, int]

    def centre_period_sympy(self) -> sp.Matrix:
        return sp.Matrix([_sympy_fraction(value) for value in self.centre_period])

    def linear_map_sympy(self) -> sp.Matrix:
        return _sympy_rows(self.linear_map)


def root_period_polynomial(root: Sequence[int]) -> RootPeriodPolynomial:
    """Return exact ``p0``, row-major linear map, and quadratic ``e`` data."""

    if len(root) != 22 or any(int(value) != value for value in root):
        raise ValueError("root must contain 22 integers")
    row = sp.Matrix(1, 22, [int(value) for value in root])
    gram = standard_k3_lattice_gram()
    completion = frozen_rational_completion()
    frame = completion["frame22x3"]
    jets = frozen_registry_jets()
    centre = sp.simplify((row * gram * frame).T)
    linear_columns = [sp.simplify((row * gram * derivative).T) for derivative in jets["first_frame"]]  # type: ignore[index]
    linear = sp.Matrix.hstack(*linear_columns)
    return RootPeriodPolynomial(
        centre_period=tuple(_fraction(centre[index, 0]) for index in range(3)),  # type: ignore[arg-type]
        linear_map=tuple(
            tuple(_fraction(linear[i, j]) for j in range(linear.cols)) for i in range(linear.rows)
        ),
        hyperbolic_e_coefficients=(int(root[0]), int(root[2]), int(root[4])),
    )


def _scaled_integer_matrix(matrix: sp.MatrixBase) -> tuple[tuple[tuple[int, ...], ...], int]:
    source = sp.Matrix(matrix)
    denominator = 1
    for value in source:
        denominator = int(sp.ilcm(denominator, int(sp.denom(value))))
    numerator = denominator * source
    rows = tuple(
        tuple(int(numerator[i, j]) for j in range(numerator.cols))
        for i in range(numerator.rows)
    )
    if sp.Matrix(rows).applyfunc(lambda value: sp.Rational(value, denominator)) != source:
        raise ArithmeticError("scaled integer matrix does not reconstruct its rational source")
    return rows, denominator


def _integer_quadratic_form(vector: Sequence[int], matrix: Sequence[Sequence[int]]) -> int:
    n = len(vector)
    if len(matrix) != n or any(len(row) != n for row in matrix):
        raise ValueError("quadratic-form dimensions do not match")
    total = 0
    for i in range(n):
        if vector[i] == 0:
            continue
        total += matrix[i][i] * vector[i] * vector[i]
        for j in range(i):
            if vector[j] != 0:
                total += 2 * matrix[i][j] * vector[i] * vector[j]
    return total


@dataclass(frozen=True)
class RootClearanceModel:
    """Two precontracted rational forms needed by every ball-root replay."""

    centre_norm_numerator: tuple[tuple[int, ...], ...]
    centre_norm_denominator: int
    linear_trace_numerator: tuple[tuple[int, ...], ...]
    linear_trace_denominator: int
    coefficient_gram: tuple[tuple[Fraction, ...], ...]


def build_root_clearance_model() -> RootClearanceModel:
    """Precompute the two 22D rational quadratic forms for bulk clearance."""

    gram = standard_k3_lattice_gram()
    frame = frozen_rational_completion()["frame22x3"]
    jets = frozen_registry_jets()
    first = jets["first_frame"]  # type: ignore[assignment]
    period_map = sp.simplify(frame.T * gram)
    centre_form = sp.simplify(period_map.T * period_map)
    cartan = gate467_e6_cartan()
    coefficient_gram = sp.kronecker_product(cartan, sp.eye(3))
    inverse_coefficient_gram = coefficient_gram.inv()
    linear_form = sp.zeros(22)
    for output in range(3):
        rows = [sp.Matrix(derivative)[:, output].T * gram for derivative in first]  # type: ignore[union-attr]
        operator = sp.Matrix.vstack(*rows)
        linear_form += operator.T * inverse_coefficient_gram * operator
    linear_form = sp.simplify(linear_form)
    if centre_form != centre_form.T or linear_form != linear_form.T:
        raise ArithmeticError("bulk root-clearance forms are not symmetric")
    centre_numerator, centre_denominator = _scaled_integer_matrix(centre_form)
    linear_numerator, linear_denominator = _scaled_integer_matrix(linear_form)
    return RootClearanceModel(
        centre_norm_numerator=centre_numerator,
        centre_norm_denominator=centre_denominator,
        linear_trace_numerator=linear_numerator,
        linear_trace_denominator=linear_denominator,
        coefficient_gram=tuple(tuple(row) for row in _fraction_rows(coefficient_gram)),
    )


def _sqrt_gt_sum_sqrts(left_square: Fraction, first_square: Fraction, second_square: Fraction) -> tuple[bool, Fraction, Fraction]:
    """Decide ``sqrt(left_square) > sqrt(first_square)+sqrt(second_square)``.

    Returns the Boolean decision and the two exact squaring slacks
    ``D=left-A-B`` and ``D^2-4AB``.  Nonnegative radicands are required.
    """

    if min(left_square, first_square, second_square) < 0:
        raise ValueError("radicands must be nonnegative")
    first_slack = left_square - first_square - second_square
    second_slack = first_slack * first_slack - 4 * first_square * second_square
    return first_slack > 0 and second_slack > 0, first_slack, second_slack


@dataclass(frozen=True)
class ReverseTriangleCertificate:
    centre_norm_squared: Fraction
    linear_trace: Fraction
    hyperbolic_e_norm_squared: int
    linear_term_squared: Fraction
    quadratic_term_squared: Fraction
    first_squaring_slack: Fraction
    second_squaring_slack: Fraction
    exact_clear: bool
    floating_margin: float


def fast_reverse_triangle_certificate(
    root: Sequence[int],
    model: RootClearanceModel,
    *,
    radius: object = FI_RADIUS,
) -> ReverseTriangleCertificate:
    """Evaluate one exact ball certificate using precontracted integer forms."""

    if len(root) != 22 or any(int(value) != value for value in root):
        raise ValueError("root must contain 22 integers")
    vector = tuple(int(value) for value in root)
    centre_numerator = _integer_quadratic_form(vector, model.centre_norm_numerator)
    linear_numerator = _integer_quadratic_form(vector, model.linear_trace_numerator)
    centre_square = Fraction(centre_numerator, model.centre_norm_denominator)
    linear_trace = Fraction(linear_numerator, model.linear_trace_denominator)
    if centre_square < 0 or linear_trace < 0:
        raise ArithmeticError("a precontracted norm form evaluated negatively")
    e_square = vector[0] * vector[0] + vector[2] * vector[2] + vector[4] * vector[4]
    r = _fraction(radius)
    linear_square = r * r * linear_trace
    quadratic_square = r**4 * e_square / 4
    clear, first_slack, second_slack = _sqrt_gt_sum_sqrts(
        centre_square, linear_square, quadratic_square
    )
    margin = sqrt(float(centre_square)) - sqrt(float(linear_square)) - sqrt(float(quadratic_square))
    return ReverseTriangleCertificate(
        centre_norm_squared=centre_square,
        linear_trace=linear_trace,
        hyperbolic_e_norm_squared=e_square,
        linear_term_squared=linear_square,
        quadratic_term_squared=quadratic_square,
        first_squaring_slack=first_slack,
        second_squaring_slack=second_slack,
        exact_clear=clear,
        floating_margin=margin,
    )


def bulk_reverse_triangle_certificates(
    roots: Iterable[Sequence[int]],
    *,
    model: RootClearanceModel | None = None,
    radius: object = FI_RADIUS,
) -> tuple[ReverseTriangleCertificate, ...]:
    """Evaluate an arbitrary finite root census with one shared exact model."""

    shared = build_root_clearance_model() if model is None else model
    return tuple(
        fast_reverse_triangle_certificate(root, shared, radius=radius)
        for root in roots
    )


def reverse_triangle_certificate(
    root: Sequence[int],
    *,
    radius: object = FI_RADIUS,
) -> ReverseTriangleCertificate:
    """Exactly certify a root on the full FI ball by a norm bound.

    If ``F=A_E6 kron I3`` and ``J`` is the period Jacobian, then

    ``||p(H)|| >= ||p0|| - R sqrt(tr(J F^-1 J^T))
                           - R^2 ||a||/2``.

    The final positivity test is performed by exact rational squaring; the
    floating margin is diagnostic only and never controls ``exact_clear``.
    """

    return fast_reverse_triangle_certificate(root, build_root_clearance_model(), radius=radius)


def dyadic_vector(values: Sequence[float], *, bits: int = 30) -> tuple[Fraction, ...]:
    """Round a floating proposal to a deterministic dyadic rational vector."""

    if bits < 1 or bits > 120:
        raise ValueError("dyadic precision must lie between 1 and 120 bits")
    denominator = 1 << bits
    return tuple(Fraction(int(round(float(value) * denominator)), denominator) for value in values)


@dataclass(frozen=True)
class SeparatingVectorCertificate:
    vector: tuple[Fraction, Fraction, Fraction]
    centre_pairing: Fraction
    linear_term_squared: Fraction
    quadratic_term_squared: Fraction
    first_squaring_slack: Fraction
    second_squaring_slack: Fraction
    exact_clear: bool
    floating_margin: float


def _rational_gt_sum_sqrts(
    left: Fraction, first_square: Fraction, second_square: Fraction
) -> tuple[bool, Fraction, Fraction]:
    if left <= 0 or min(first_square, second_square) < 0:
        return False, left * left - first_square - second_square, Fraction(-1)
    first_slack = left * left - first_square - second_square
    second_slack = first_slack * first_slack - 4 * first_square * second_square
    return first_slack > 0 and second_slack > 0, first_slack, second_slack


def replay_dyadic_separator(
    root: Sequence[int],
    vector: Sequence[Fraction | int | sp.Rational],
    *,
    radius: object = FI_RADIUS,
) -> SeparatingVectorCertificate:
    """Replay a proposed three-vector wall separator entirely exactly."""

    if len(vector) != 3:
        raise ValueError("separator must have three entries")
    u = tuple(_fraction(value) for value in vector)
    polynomial = root_period_polynomial(root)
    p0 = polynomial.centre_period
    jacobian = polynomial.linear_map
    cartan = gate467_e6_cartan()
    inverse_gram = sp.kronecker_product(cartan, sp.eye(3)).inv()
    u_sp = sp.Matrix([_sympy_fraction(value) for value in u])
    j_sp = polynomial.linear_map_sympy()
    centre_pairing = sum((u[index] * p0[index] for index in range(3)), Fraction(0))
    if centre_pairing < 0:
        u = tuple(-value for value in u)
        u_sp = -u_sp
        centre_pairing = -centre_pairing
    linear_norm_square = _fraction(sp.simplify((u_sp.T * j_sp * inverse_gram * j_sp.T * u_sp)[0]))
    u_square = sum((value * value for value in u), Fraction(0))
    e_square = sum(value * value for value in polynomial.hyperbolic_e_coefficients)
    r = _fraction(radius)
    linear_square = r * r * linear_norm_square
    quadratic_square = r**4 * e_square * u_square / 4
    clear, first_slack, second_slack = _rational_gt_sum_sqrts(
        centre_pairing, linear_square, quadratic_square
    )
    margin = float(centre_pairing) - sqrt(float(linear_square)) - sqrt(float(quadratic_square))
    return SeparatingVectorCertificate(
        vector=u,  # type: ignore[arg-type]
        centre_pairing=centre_pairing,
        linear_term_squared=linear_square,
        quadratic_term_squared=quadratic_square,
        first_squaring_slack=first_slack,
        second_squaring_slack=second_slack,
        exact_clear=clear,
        floating_margin=margin,
    )


def discover_dyadic_separator(
    root: Sequence[int],
    *,
    radius: float = 1.0 / 16.0,
    bits: int = 30,
) -> tuple[Fraction, Fraction, Fraction] | None:
    """Propose a separator by a floating trust-region solve.

    This is witness discovery only.  Call ``replay_dyadic_separator`` before
    using the returned vector in any assertion or artifact.
    """

    polynomial = root_period_polynomial(root)
    p = np.asarray([float(value) for value in polynomial.centre_period], dtype=np.float64)
    j = np.asarray([[float(value) for value in row] for row in polynomial.linear_map], dtype=np.float64)
    coefficient_gram = np.asarray(sp.kronecker_product(gate467_e6_cartan(), sp.eye(3)), dtype=np.float64)
    cholesky = np.linalg.cholesky(coefficient_gram)
    whitened = np.linalg.solve(cholesky, j.T).T  # J L^{-T}, never J L^{-1}.
    unconstrained = -np.linalg.lstsq(whitened, p, rcond=None)[0]
    if float(np.linalg.norm(unconstrained)) <= radius:
        residual = p + whitened @ unconstrained
    else:
        normal = whitened.T @ whitened
        rhs = whitened.T @ p
        high = 1.0
        identity = np.eye(normal.shape[0])
        while True:
            trial = -np.linalg.solve(normal + high * identity, rhs)
            if float(np.linalg.norm(trial)) <= radius:
                break
            high *= 2.0
        low = 0.0
        for _ in range(100):
            middle = (low + high) / 2.0
            trial = -np.linalg.solve(normal + middle * identity, rhs)
            if float(np.linalg.norm(trial)) > radius:
                low = middle
            else:
                high = middle
        constrained = -np.linalg.solve(normal + high * identity, rhs)
        residual = p + whitened @ constrained
    norm = float(np.linalg.norm(residual))
    if not np.isfinite(norm) or norm <= 1.0e-14:
        return None
    proposal = dyadic_vector(residual / norm, bits=bits)
    return proposal  # type: ignore[return-value]


__all__ = [
    "ALPHA_TO_PUBLISHED",
    "CENTRE_KERNEL_LLL_TRANSFORM",
    "COMPLEMENT_C_NUMERATOR",
    "CentreKernelCertificate",
    "ELLIPSOID_BOUND",
    "ExactLDL",
    "ExactLLL",
    "FI_RADIUS",
    "FinckePohstResult",
    "MajorantCensus",
    "RAW_CANDIDATE",
    "ReverseTriangleCertificate",
    "RootClearanceModel",
    "RootPeriodPolynomial",
    "SeparatingVectorCertificate",
    "centre_majorant",
    "build_root_clearance_model",
    "bulk_reverse_triangle_certificates",
    "complement_basis",
    "discover_dyadic_separator",
    "dyadic_vector",
    "e6_embedding",
    "exact_fincke_pohst",
    "exact_centre_kernel_certificate",
    "exact_gram_lll",
    "exact_ldl",
    "exact_majorant_reduction",
    "exact_majorant_root_census",
    "fast_reverse_triangle_certificate",
    "frozen_completion_matrix",
    "frozen_rational_completion",
    "frozen_registry_centre",
    "frozen_registry_jets",
    "hyperbolic_graph",
    "replay_dyadic_separator",
    "replay_gram_lll",
    "reverse_triangle_certificate",
    "root_period_polynomial",
    "standard_coefficient_directions",
]
