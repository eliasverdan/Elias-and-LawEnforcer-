#!/usr/bin/env python3
"""Continuum spectral-core prototype for the Gate-758/759 long edge.

Scope
-----
* exact massless gauge transfer/reflection determinant for the frozen
  Spin(5) x U(1)_X boundary projectors;
* exact Spin(5)-spinor determinant for a constant diagonal bulk mass and the
  opposite Gate-759 chiral projectors;
* no short/long junction source mixing, no boundary kinetic terms, and no
  flavour-off-diagonal bulk matrices;
* dimensionless units L=1.

The numerical benchmark is a self-test, not a phenomenological fit or a
Gate-761 viability result.
"""

from __future__ import annotations

import json
import math
from functools import lru_cache

import numpy as np


PI = math.pi


def so5_adjoint_basis() -> tuple[list[tuple[int, int]], list[np.ndarray]]:
    """Orthonormal real antisymmetric basis under -Tr(AB)/2."""

    labels: list[tuple[int, int]] = []
    matrices: list[np.ndarray] = []
    for first in range(5):
        for second in range(first + 1, 5):
            generator = np.zeros((5, 5), dtype=float)
            generator[first, second] = 1.0
            generator[second, first] = -1.0
            labels.append((first, second))
            matrices.append(generator)
    return labels, matrices


ADJOINT_LABELS, ADJOINT_MATRICES = so5_adjoint_basis()
ADJOINT_INDEX = {label: index for index, label in enumerate(ADJOINT_LABELS)}


def coordinate_for_pair(first: int, second: int) -> np.ndarray:
    """Coordinate vector for E_first,second with antisymmetric sign."""

    result = np.zeros(10, dtype=float)
    if first < second:
        result[ADJOINT_INDEX[(first, second)]] = 1.0
    else:
        result[ADJOINT_INDEX[(second, first)]] = -1.0
    return result


def spin4_lr_generators() -> tuple[np.ndarray, np.ndarray]:
    """Return orthonormal SU(2)_L and SU(2)_R bases in so(4)."""

    # Physical axes 1,...,4 correspond to Python axes 0,...,3.
    e23 = coordinate_for_pair(1, 2)
    e31 = coordinate_for_pair(2, 0)
    e12 = coordinate_for_pair(0, 1)
    e14 = coordinate_for_pair(0, 3)
    e24 = coordinate_for_pair(1, 3)
    e34 = coordinate_for_pair(2, 3)
    left = np.column_stack(
        ((e23 + e14) / math.sqrt(2.0),
         (e31 + e24) / math.sqrt(2.0),
         (e12 + e34) / math.sqrt(2.0))
    )
    right = np.column_stack(
        ((e23 - e14) / math.sqrt(2.0),
         (e31 - e24) / math.sqrt(2.0),
         (e12 - e34) / math.sqrt(2.0))
    )
    return left, right


SPIN4_LEFT, SPIN4_RIGHT = spin4_lr_generators()


def orthonormal_complement(basis: np.ndarray, tolerance: float = 1.0e-12) -> np.ndarray:
    """Orthonormal complement of an orthonormal-column matrix."""

    _, singular, vh = np.linalg.svd(basis.T, full_matrices=True)
    rank = int(np.count_nonzero(singular > tolerance))
    complement = vh[rank:, :].T
    if complement.shape[1] + basis.shape[1] != basis.shape[0]:
        raise AssertionError("basis/complement dimension mismatch")
    return complement


def vector_rotation(theta: float) -> np.ndarray:
    """SO(5) Wilson rotation in the physical 4-5 plane."""

    rotation = np.eye(5, dtype=float)
    cosine = math.cos(theta)
    sine = math.sin(theta)
    rotation[3, 3] = cosine
    rotation[3, 4] = -sine
    rotation[4, 3] = sine
    rotation[4, 4] = cosine
    return rotation


def adjoint_rotation(theta: float) -> np.ndarray:
    rotation = vector_rotation(theta)
    adjoint = np.empty((10, 10), dtype=float)
    for column, generator in enumerate(ADJOINT_MATRICES):
        transformed = rotation @ generator @ rotation.T
        for row, test in enumerate(ADJOINT_MATRICES):
            adjoint[row, column] = -0.5 * np.trace(test @ transformed)
    return adjoint


def gauge_neumann_bases(beta_y: float, theta: float) -> tuple[np.ndarray, np.ndarray]:
    """Neumann bases at J and L in canonical Spin(5)+X field space.

    beta_y is the canonical-field embedding angle of hypercharge.  The
    abstract generator Y=T_R^3+X does not fix this angle when the Spin(5) and
    U(1)_X bulk kinetic coefficients are independent.
    """

    x_direction = np.zeros(11, dtype=float)
    x_direction[10] = 1.0

    junction = np.zeros((11, 4), dtype=float)
    junction[:10, :3] = SPIN4_LEFT
    junction[:10, 3] = math.cos(beta_y) * SPIN4_RIGHT[:, 2]
    junction[:, 3] += math.sin(beta_y) * x_direction

    lifted_rotation = np.eye(11, dtype=float)
    lifted_rotation[:10, :10] = adjoint_rotation(theta)
    junction = lifted_rotation @ junction

    far_columns: list[np.ndarray] = []
    for first in range(4):
        for second in range(first + 1, 4):
            column = np.zeros(11, dtype=float)
            column[:10] = coordinate_for_pair(first, second)
            far_columns.append(column)
    far_columns.append(x_direction)
    far = np.column_stack(far_columns)

    if not np.allclose(junction.T @ junction, np.eye(4), atol=1.0e-12):
        raise AssertionError("junction Neumann basis is not orthonormal")
    if not np.allclose(far.T @ far, np.eye(7), atol=1.0e-12):
        raise AssertionError("far Neumann basis is not orthonormal")
    return junction, far


def reflection_from_neumann(neumann: np.ndarray) -> np.ndarray:
    dimension = neumann.shape[0]
    return 2.0 * neumann @ neumann.T - np.eye(dimension)


@lru_cache(maxsize=1024)
def gauge_reflections(beta_y: float, theta: float) -> tuple[np.ndarray, np.ndarray]:
    junction, far = gauge_neumann_bases(beta_y, theta)
    return reflection_from_neumann(junction), reflection_from_neumann(far)


def real_logdet(matrix: np.ndarray) -> float:
    sign, log_absolute = np.linalg.slogdet(matrix)
    if sign <= 0.0:
        raise FloatingPointError(f"expected positive determinant, obtained sign {sign}")
    return float(log_absolute)


def gauge_log_ratio(q: float, theta: float, beta_y: float) -> float:
    """Exact holonomy-dependent nonlocal determinant ratio at Euclidean q."""

    reflection_j, reflection_l = gauge_reflections(beta_y, theta)
    reflection_j0, reflection_l0 = gauge_reflections(beta_y, 0.0)
    propagation = math.exp(-2.0 * q)
    identity = np.eye(11)
    numerator = identity - propagation * (reflection_l @ reflection_j)
    denominator = identity - propagation * (reflection_l0 @ reflection_j0)
    return real_logdet(numerator) - real_logdet(denominator)


def fermion_reduced_log_ratio(q: float, theta: float, mu: float) -> float:
    """One two-component principal block of the Spin(5) spinor determinant.

    The full Spin(5) spinor 4 contains two identical blocks, so its log ratio
    is twice this result.
    """

    kappa = math.sqrt(q * q + mu * mu)
    if kappa < 1.0e-14:
        h_bar = 1.0
    else:
        h_bar = -math.expm1(-2.0 * kappa) / (2.0 * kappa)
    local_suppression = math.exp(-2.0 * kappa)
    propagation_piece = q * q * h_bar * h_bar
    numerator = (
        propagation_piece
        + local_suppression * math.cos(0.5 * theta) ** 2
    )
    denominator = propagation_piece + local_suppression
    if numerator <= 0.0 or denominator <= 0.0:
        raise FloatingPointError("nonpositive Euclidean fermion determinant")
    return math.log(numerator / denominator)


def fermion_full_log_ratio(q: float, theta: float, mu: float) -> float:
    return 2.0 * fermion_reduced_log_ratio(q, theta, mu)


def gauss_legendre_integral(function, lower: float, upper: float, order: int) -> float:
    nodes, weights = np.polynomial.legendre.leggauss(order)
    midpoint = 0.5 * (lower + upper)
    half_width = 0.5 * (upper - lower)
    values = np.array([function(midpoint + half_width * node) for node in nodes])
    return float(half_width * np.dot(weights, values))


def radial_integral(function, cutoff: float, order: int) -> float:
    """Integrate q^3 function(q) using split Gauss-Legendre panels."""

    boundaries = [0.0, 0.5, 1.5, 4.0]
    if cutoff > 4.0:
        boundaries.append(cutoff)
    else:
        boundaries = [value for value in boundaries if value < cutoff] + [cutoff]
    total = 0.0
    for lower, upper in zip(boundaries[:-1], boundaries[1:]):
        total += gauss_legendre_integral(
            lambda q: q**3 * function(q), lower, upper, order
        )
    return total


def dimensionless_potential(
    theta: float,
    beta_y: float,
    q_masses: tuple[float, ...],
    l_masses: tuple[float, ...],
    *,
    cutoff: float,
    order: int,
) -> float:
    """Return L^4[V(theta)-V(0)] for the uncoupled spectral core."""

    def signed_log_ratio(q: float) -> float:
        gauge = 1.5 * gauge_log_ratio(q, theta, beta_y)
        fermion = 0.0
        for mass in q_masses:
            fermion += 3.0 * fermion_full_log_ratio(q, theta, mass)
        for mass in l_masses:
            fermion += fermion_full_log_ratio(q, theta, mass)
        return gauge - 2.0 * fermion

    return radial_integral(signed_log_ratio, cutoff, order) / (8.0 * PI**2)


def intersection_dimension(first: np.ndarray, second: np.ndarray) -> int:
    singular = np.linalg.svd(first.T @ second, compute_uv=False)
    return int(np.count_nonzero(np.abs(singular - 1.0) < 2.0e-10))


def gauge_zero_mode_count(theta: float, beta_y: float) -> int:
    junction, far = gauge_neumann_bases(beta_y, theta)
    return intersection_dimension(junction, far)


def gauge_first_positive_roots(
    theta: float, beta_y: float
) -> tuple[list[float], list[float]]:
    """One first positive root per reflection-eigenphase branch."""

    reflection_j, reflection_l = gauge_reflections(beta_y, theta)
    eigenvalues = np.linalg.eigvals(reflection_l @ reflection_j)
    phases = np.angle(eigenvalues)
    roots: list[float] = []
    for phase in phases:
        base = float((-phase) % (2.0 * PI)) / 2.0
        if base < 1.0e-9 or abs(base - PI) < 1.0e-9:
            base = PI
        roots.append(base)
    return sorted(roots), sorted(float(value) for value in phases)


def fermion_root_function(mass: float, theta: float, mu: float) -> float:
    """Reduced Spin(5)-spinor Minkowski spectral determinant."""

    kappa_squared = mu * mu - mass * mass
    if abs(kappa_squared) < 1.0e-12:
        h = 1.0
    elif kappa_squared > 0.0:
        kappa = math.sqrt(kappa_squared)
        h = math.sinh(kappa) / kappa
    else:
        momentum = math.sqrt(-kappa_squared)
        h = math.sin(momentum) / momentum
    return math.cos(0.5 * theta) ** 2 - mass * mass * h * h


def bisect_root(function, left: float, right: float, iterations: int = 90) -> float:
    value_left = function(left)
    value_right = function(right)
    if value_left == 0.0:
        return left
    if value_right == 0.0:
        return right
    if value_left * value_right > 0.0:
        raise ValueError("root is not bracketed")
    for _ in range(iterations):
        midpoint = 0.5 * (left + right)
        value_midpoint = function(midpoint)
        if value_left * value_midpoint <= 0.0:
            right = midpoint
            value_right = value_midpoint
        else:
            left = midpoint
            value_left = value_midpoint
    return 0.5 * (left + right)


def fermion_roots(
    theta: float, mu: float, maximum: float, step: float = 2.0e-3
) -> list[float]:
    """Find simple roots; use a generic theta away from coincident roots."""

    roots: list[float] = []
    left = 0.0
    value_left = fermion_root_function(left, theta, mu)
    while left < maximum:
        right = min(maximum, left + step)
        value_right = fermion_root_function(right, theta, mu)
        if value_left * value_right < 0.0:
            root = bisect_root(
                lambda mass: fermion_root_function(mass, theta, mu), left, right
            )
            if not roots or abs(root - roots[-1]) > 1.0e-6:
                roots.append(root)
        left = right
        value_left = value_right
    return roots


def quasi_zero_root(mu: float) -> float:
    """Lowest theta=0 root of m sinh(sqrt(mu^2-m^2))/sqrt(...)=1."""

    def equation(mass: float) -> float:
        kappa = math.sqrt(max(mu * mu - mass * mass, 0.0))
        h = 1.0 if kappa < 1.0e-14 else math.sinh(kappa) / kappa
        return mass * h - 1.0

    return bisect_root(equation, 0.0, min(mu * (1.0 - 1.0e-12), 1.0))


def rounded(values, digits: int = 12):
    return [round(float(value), digits) for value in values]


def main() -> None:
    beta_y = PI / 4.0
    test_theta = 0.70

    # Algebra/projector checks.
    if not np.allclose(SPIN4_LEFT.T @ SPIN4_LEFT, np.eye(3), atol=1.0e-12):
        raise AssertionError("SU(2)_L basis failed orthonormality")
    if not np.allclose(SPIN4_RIGHT.T @ SPIN4_RIGHT, np.eye(3), atol=1.0e-12):
        raise AssertionError("SU(2)_R basis failed orthonormality")
    if not np.allclose(SPIN4_LEFT.T @ SPIN4_RIGHT, 0.0, atol=1.0e-12):
        raise AssertionError("left/right bases failed orthogonality")

    zero_counts = {
        "theta_0": gauge_zero_mode_count(0.0, beta_y),
        "theta_0_7": gauge_zero_mode_count(test_theta, beta_y),
        "theta_pi": gauge_zero_mode_count(PI, beta_y),
    }
    if zero_counts["theta_0"] != 4 or zero_counts["theta_0_7"] != 1:
        raise AssertionError(f"unexpected residual gauge dimensions: {zero_counts}")

    roots_zero, phases_zero = gauge_first_positive_roots(0.0, beta_y)
    roots_test, phases_test = gauge_first_positive_roots(test_theta, beta_y)
    expected_zero_roots = sorted([PI / 2.0] * 3 + [PI] * 8)
    if not np.allclose(roots_zero, expected_zero_roots, atol=2.0e-10):
        raise AssertionError("theta=0 gauge roots do not reproduce frozen towers")

    # Exact determinant symmetries and ultraviolet falloff.
    q_checks = (0.07, 0.5, 2.0, 7.0)
    determinant_checks = []
    for q in q_checks:
        gauge_value = gauge_log_ratio(q, test_theta, beta_y)
        fermion_value = fermion_full_log_ratio(q, test_theta, 0.6)
        determinant_checks.append(
            {
                "q": q,
                "gauge_log_ratio": gauge_value,
                "fermion_log_ratio_mu_0_6": fermion_value,
                "gauge_even_error": abs(
                    gauge_value - gauge_log_ratio(q, -test_theta, beta_y)
                ),
                "gauge_period_error": abs(
                    gauge_value - gauge_log_ratio(q, test_theta + 2.0 * PI, beta_y)
                ),
                "fermion_even_error": abs(
                    fermion_value
                    - fermion_full_log_ratio(q, -test_theta, 0.6)
                ),
                "fermion_period_error": abs(
                    fermion_value
                    - fermion_full_log_ratio(q, test_theta + 2.0 * PI, 0.6)
                ),
            }
        )

    maximum_symmetry_error = max(
        item[key]
        for item in determinant_checks
        for key in (
            "gauge_even_error",
            "gauge_period_error",
            "fermion_even_error",
            "fermion_period_error",
        )
    )
    if maximum_symmetry_error > 2.0e-11:
        raise AssertionError("determinant symmetry check failed")

    # Sign theorem stress test.  Principal-angle factorization proves the
    # gauge result analytically; this grid is only a numerical regression.
    minimum_gauge_log_ratio = math.inf
    maximum_fermion_log_ratio = -math.inf
    for beta in (0.20, 0.50, PI / 4.0, 1.10, 1.35):
        for theta in np.linspace(0.0, 2.0 * PI, 25):
            for q in (0.03, 0.10, 0.35, 1.0, 3.0, 8.0):
                minimum_gauge_log_ratio = min(
                    minimum_gauge_log_ratio,
                    gauge_log_ratio(q, float(theta), beta),
                )
                for mu in (0.0, 0.4, 1.2, 4.0):
                    maximum_fermion_log_ratio = max(
                        maximum_fermion_log_ratio,
                        fermion_full_log_ratio(q, float(theta), mu),
                    )
    if minimum_gauge_log_ratio < -2.0e-10:
        raise AssertionError("gauge determinant violated its nonnegative sign")
    if maximum_fermion_log_ratio > 2.0e-12:
        raise AssertionError("fermion determinant violated its nonpositive sign")

    # Generic massless fermion roots have an analytic answer.
    numeric_massless_roots = fermion_roots(test_theta, 0.0, 9.0)[:6]
    analytic_massless_roots: list[float] = []
    for level in range(4):
        analytic_massless_roots.extend(
            [PI / 2.0 - test_theta / 2.0 + level * PI,
             PI / 2.0 + test_theta / 2.0 + level * PI]
        )
    analytic_massless_roots = sorted(
        value for value in analytic_massless_roots if value <= 9.0
    )[:6]
    root_error = float(
        np.max(np.abs(np.array(numeric_massless_roots) - analytic_massless_roots))
    )
    if root_error > 2.0e-9:
        raise AssertionError("fermion root comparison failed")

    massive_roots = fermion_roots(test_theta, 0.8, 9.0)[:6]
    quasi_zero = quasi_zero_root(8.0)
    quasi_zero_asymptotic = 8.0 / math.sinh(8.0)

    # Unfitted numerical self-test card.
    q_masses = (0.30, 0.60, 0.90)
    l_masses = (0.20, 0.50, 0.80)
    convergence_theta = 1.10
    convergence = {}
    for cutoff, order in ((8.0, 80), (12.0, 120), (16.0, 160)):
        key = f"Q{int(cutoff)}_N{order}"
        convergence[key] = dimensionless_potential(
            convergence_theta,
            beta_y,
            q_masses,
            l_masses,
            cutoff=cutoff,
            order=order,
        )
    convergence_delta = abs(convergence["Q16_N160"] - convergence["Q12_N120"])

    theta_grid = np.linspace(0.0, PI, 33)
    potential_grid = [
        dimensionless_potential(
            float(theta),
            beta_y,
            q_masses,
            l_masses,
            cutoff=14.0,
            order=120,
        )
        for theta in theta_grid
    ]
    minimum_index = int(np.argmin(potential_grid))

    # The separate signs can be checked at a representative nonzero angle.
    gauge_piece = radial_integral(
        lambda q: 1.5 * gauge_log_ratio(q, convergence_theta, beta_y),
        14.0,
        140,
    ) / (8.0 * PI**2)
    fermion_piece = dimensionless_potential(
        convergence_theta,
        beta_y,
        q_masses,
        l_masses,
        cutoff=14.0,
        order=140,
    ) - gauge_piece

    payload = {
        "scope": {
            "L_units": 1,
            "constant_diagonal_bulk_masses": True,
            "junction_source_mixing": False,
            "boundary_kinetics": False,
            "phenomenological_fit": False,
        },
        "gauge": {
            "canonical_hypercharge_angle_benchmark": beta_y,
            "zero_mode_counts_electroweak_plus_X": zero_counts,
            "theta_0_first_positive_roots": rounded(roots_zero),
            "theta_0_reflection_phases": rounded(phases_zero),
            "theta_0_7_first_positive_roots": rounded(roots_test),
            "theta_0_7_reflection_phases": rounded(phases_test),
        },
        "fermion": {
            "theta_0_7_mu_0_numeric_roots": rounded(numeric_massless_roots),
            "theta_0_7_mu_0_analytic_roots": rounded(analytic_massless_roots),
            "maximum_root_error": root_error,
            "theta_0_7_mu_0_8_roots": rounded(massive_roots),
            "theta_0_mu_8_quasi_zero": quasi_zero,
            "large_mu_asymptotic": quasi_zero_asymptotic,
            "quasi_zero_relative_error": abs(quasi_zero / quasi_zero_asymptotic - 1.0),
        },
        "euclidean_determinants": {
            "checks": determinant_checks,
            "maximum_even_periodic_error": maximum_symmetry_error,
            "gauge_log_ratio_q_12": gauge_log_ratio(
                12.0, test_theta, beta_y
            ),
            "fermion_full_log_ratio_q_12_mu_0_6": fermion_full_log_ratio(
                12.0, test_theta, 0.6
            ),
            "sign_grid_minimum_gauge_log_ratio": minimum_gauge_log_ratio,
            "sign_grid_maximum_fermion_log_ratio": maximum_fermion_log_ratio,
            "uncoupled_sign_conclusion": (
                "gauge and opposite-projector fermion sectors both give "
                "nonnegative DeltaV; theta=0 is a global minimum"
            ),
        },
        "wilson_potential_self_test": {
            "q_masses": q_masses,
            "l_masses": l_masses,
            "convergence_theta": convergence_theta,
            "convergence": convergence,
            "Q16_minus_Q12_absolute": convergence_delta,
            "theta_grid_points": len(theta_grid),
            "grid_minimum_theta": float(theta_grid[minimum_index]),
            "grid_minimum_L4_DeltaV": float(potential_grid[minimum_index]),
            "grid_endpoint_theta_pi_L4_DeltaV": float(potential_grid[-1]),
            "representative_gauge_piece": gauge_piece,
            "representative_fermion_piece": fermion_piece,
        },
        "result": "PASS / UNCOUPLED CONTINUUM SPECTRAL-CORE SELF-TEST",
    }
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
