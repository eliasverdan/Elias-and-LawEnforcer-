#!/usr/bin/env python3
"""Self-test for the Gate-761 open-region methodology.

This script deliberately uses a synthetic smooth observable map.  It does
not evaluate the Gate-758--760 EFT and must not be cited as a phenomenology
result.  It checks three pieces of the proposed method:

* standardized finite-band margins and the linear adversarial inradius;
* invariance of numerical Jacobian rank under an invertible change of input
  coordinates; and
* dependence of a Monte-Carlo viable fraction on the sampling measure even
  when the physical support is the same.

The physical evaluator can later replace ``synthetic_observables`` without
changing the diagnostic functions.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Band:
    """Open two-sided acceptance corridor."""

    lower: float
    upper: float

    def standardized(self, value: float) -> float:
        if not self.lower < self.upper:
            raise ValueError("band must have nonzero positive width")
        return (2.0 * value - self.lower - self.upper) / (
            self.upper - self.lower
        )

    def margin(self, value: float) -> float:
        return 1.0 - abs(self.standardized(value))


def synthetic_observables(x: np.ndarray) -> np.ndarray:
    """Smooth toy map; its entries have no metric-bundle interpretation."""

    x0, x1, x2 = x
    return np.array(
        [
            0.30 * x0 + 0.08 * x1**2 - 0.05 * x2,
            -0.12 * x0 + 0.38 * x1 + 0.09 * math.sin(x2),
            0.18 * x0 * x2 + 0.27 * x2 + 0.04 * x1,
            0.55 + 0.06 * x0 - 0.05 * x1 + 0.03 * x2**2,
        ],
        dtype=float,
    )


BANDS = (
    Band(-0.45, 0.45),
    Band(-0.50, 0.50),
    Band(-0.42, 0.42),
    Band(0.25, 0.95),
)


def standardized_values(x: np.ndarray) -> np.ndarray:
    values = synthetic_observables(x)
    return np.array(
        [band.standardized(value) for band, value in zip(BANDS, values)],
        dtype=float,
    )


def margins(x: np.ndarray) -> np.ndarray:
    values = synthetic_observables(x)
    return np.array(
        [band.margin(value) for band, value in zip(BANDS, values)], dtype=float
    )


def central_jacobian(function, x: np.ndarray, step: float = 1.0e-6) -> np.ndarray:
    """Convergence-testable symmetric finite-difference Jacobian."""

    base = np.asarray(function(x), dtype=float)
    jac = np.empty((base.size, x.size), dtype=float)
    for index in range(x.size):
        delta = np.zeros_like(x)
        delta[index] = step * max(1.0, abs(float(x[index])))
        jac[:, index] = (function(x + delta) - function(x - delta)) / (
            2.0 * delta[index]
        )
    return jac


def numerical_rank(jac: np.ndarray) -> tuple[int, np.ndarray, float]:
    singular = np.linalg.svd(jac, compute_uv=False)
    tolerance = max(jac.shape) * np.finfo(float).eps * singular[0]
    rank = int(np.count_nonzero(singular > tolerance))
    return rank, singular, float(tolerance)


def linear_adversarial_radius(x: np.ndarray) -> tuple[float, list[float]]:
    """First-order distance to a margin wall in the Euclidean action norm."""

    current = margins(x)
    margin_jac = central_jacobian(margins, x)
    radii: list[float] = []
    for margin, gradient in zip(current, margin_jac):
        gradient_norm = float(np.linalg.norm(gradient, ord=2))
        if margin <= 0.0:
            radii.append(0.0)
        elif gradient_norm == 0.0:
            radii.append(math.inf)
        else:
            radii.append(float(margin / gradient_norm))
    return min(radii), radii


def is_viable(x: np.ndarray) -> bool:
    return bool(np.all(margins(x) > 0.0))


def sampling_fraction(
    *, rng: np.random.Generator, count: int, radius: float, warped: bool
) -> float:
    """Estimate a secondary, deliberately measure-dependent volume fraction."""

    coordinates = rng.uniform(-radius, radius, size=(count, 3))
    if warped:
        # Smooth monotone bijection from the same cube onto itself.  Uniform
        # density in these coordinates is not uniform density in physical x.
        strength = 2.0
        coordinates = radius * np.tanh(strength * coordinates / radius) / math.tanh(
            strength
        )
    accepted = sum(is_viable(point) for point in coordinates)
    return accepted / count


def main() -> None:
    centre_x = np.array([0.24, -0.17, 0.31], dtype=float)
    if not is_viable(centre_x):
        raise AssertionError("synthetic centre must be strictly viable")

    jac_x = central_jacobian(standardized_values, centre_x)
    rank_x, singular_x, tolerance_x = numerical_rank(jac_x)

    # x = A z is an invertible coordinate change.  The singular values need
    # not agree in an unwhitened coordinate metric, but the rank must agree.
    transform = np.array(
        [[1.20, 0.15, 0.00], [0.05, 0.85, 0.12], [0.10, -0.08, 1.10]],
        dtype=float,
    )
    if abs(float(np.linalg.det(transform))) < 0.1:
        raise AssertionError("coordinate transform unexpectedly singular")
    centre_z = np.linalg.solve(transform, centre_x)

    def standardized_in_z(z: np.ndarray) -> np.ndarray:
        return standardized_values(transform @ z)

    jac_z = central_jacobian(standardized_in_z, centre_z)
    rank_z, singular_z, tolerance_z = numerical_rank(jac_z)
    if rank_x != rank_z:
        raise AssertionError("Jacobian rank changed under invertible coordinates")

    linear_radius, per_constraint_radii = linear_adversarial_radius(centre_x)

    rng_uniform = np.random.default_rng(761)
    rng_warped = np.random.default_rng(761)
    count = 50_000
    support_radius = 2.0
    fraction_uniform = sampling_fraction(
        rng=rng_uniform, count=count, radius=support_radius, warped=False
    )
    fraction_warped = sampling_fraction(
        rng=rng_warped, count=count, radius=support_radius, warped=True
    )

    payload = {
        "scope": {
            "actual_gate_758_760_eft_evaluated": False,
            "synthetic_method_self_test_only": True,
        },
        "centre": {
            "x": centre_x.tolist(),
            "observables": synthetic_observables(centre_x).tolist(),
            "standardized_values": standardized_values(centre_x).tolist(),
            "margins": margins(centre_x).tolist(),
            "strictly_viable": True,
        },
        "jacobian": {
            "rank_in_x": rank_x,
            "rank_in_invertible_z_chart": rank_z,
            "rank_invariant": rank_x == rank_z,
            "singular_values_x": singular_x.tolist(),
            "singular_values_z_unwhitened": singular_z.tolist(),
            "tolerances": [tolerance_x, tolerance_z],
        },
        "robustness": {
            "linear_adversarial_radius": linear_radius,
            "per_constraint_linear_radii": per_constraint_radii,
            "validated_nonlinear_ball_computed": False,
        },
        "sampling_warning": {
            "same_physical_support_cube_radius": support_radius,
            "draws_per_measure": count,
            "uniform_x_viable_fraction": fraction_uniform,
            "uniform_warped_coordinate_viable_fraction": fraction_warped,
            "fractions_differ": not math.isclose(
                fraction_uniform, fraction_warped, rel_tol=1.0e-2, abs_tol=1.0e-3
            ),
            "interpretation": (
                "sampling fractions depend on the chosen measure and are not "
                "an open-region certificate"
            ),
        },
        "result": "PASS / METHOD SELF-TEST ONLY",
    }
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()

