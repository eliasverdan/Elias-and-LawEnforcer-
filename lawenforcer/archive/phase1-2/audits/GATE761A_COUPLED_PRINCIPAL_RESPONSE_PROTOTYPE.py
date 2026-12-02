#!/usr/bin/env python3
"""Gate 761A coupled principal-response prototype.

This is a response-level bridge lemma, not the complete Card-A fermion
engine.  It couples a two-channel positive long-edge Dirichlet-to-Neumann
response to two high-edge sources and combines its determinant with the exact
Gate-761 uncoupled gauge-plus-fermion determinant.  The calculation tests whether a junction Schur
complement can, in principle, tilt the *same Wilson-line order parameter* away
from theta=0 without inserting a scalar potential by hand.

The two-channel kernel is exact for a canonical second-order interval
principal block.  It is not yet the first-order chiral/Nambu realization of
the full Gate-759 fermion card.  That limitation is part of the output.
"""

from __future__ import annotations

import importlib.util
import json
import math
from functools import lru_cache
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
CORE_PATH = ROOT / "audits/GATE761_CONTINUUM_SPECTRAL_CORE_PROTOTYPE.py"
PI = math.pi


def load_core():
    spec = importlib.util.spec_from_file_location("gate761_core", CORE_PATH)
    if spec is None or spec.loader is None:
        raise RuntimeError("cannot load Gate-761 continuum core")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


CORE = load_core()


def rotation(phi: float) -> np.ndarray:
    c = math.cos(phi)
    s = math.sin(phi)
    return np.array([[c, -s], [s, c]], dtype=float)


def interval_pair(q: float, mu: float) -> tuple[float, float]:
    """Dirichlet- and Neumann-ended Euclidean DtN eigenvalues at L=1."""

    kappa = math.sqrt(q * q + mu * mu)
    if kappa < 1.0e-12:
        return 1.0, 0.0
    return kappa / math.tanh(kappa), kappa * math.tanh(kappa)


def long_kernel(q: float, theta: float, mu: float) -> np.ndarray:
    kd, kn = interval_pair(q, mu)
    rotate = rotation(0.5 * theta)
    return rotate @ np.diag([kd, kn]) @ rotate.T


def high_kernel(q: float, h_left: float, h_right: float) -> np.ndarray:
    """Positive source response used only for the principal-block lemma."""

    return np.diag([q + h_left, q + h_right])


def bridge_matrix(lam_left: float, lam_right: float) -> np.ndarray:
    return np.diag([lam_left, lam_right])


def full_kernel(
    q: float,
    theta: float,
    *,
    mu: float,
    h_left: float,
    h_right: float,
    lam_left: float,
    lam_right: float,
) -> np.ndarray:
    high = high_kernel(q, h_left, h_right)
    long = long_kernel(q, theta, mu)
    bridge = bridge_matrix(lam_left, lam_right)
    return np.block([[high, bridge], [bridge.T, long]])


def positive_logdet(matrix: np.ndarray) -> float:
    eigenvalues = np.linalg.eigvalsh(matrix)
    if float(eigenvalues[0]) <= 0.0:
        raise FloatingPointError("nonpositive response kernel")
    return float(np.log(eigenvalues).sum())


def bridge_log_ratio(q: float, theta: float, card: dict[str, float]) -> float:
    return positive_logdet(full_kernel(q, theta, **card)) - positive_logdet(
        full_kernel(q, 0.0, **card)
    )


def bridge_log_ratio_analytic(
    q: float, theta: float, card: dict[str, float]
) -> float:
    numerator = analytic_single_family_determinant(q, theta, card)
    denominator = analytic_single_family_determinant(q, 0.0, card)
    if numerator <= 0.0 or denominator <= 0.0:
        raise FloatingPointError("nonpositive analytic response determinant")
    return math.log(numerator / denominator)


def analytic_single_family_determinant(
    q: float, theta: float, card: dict[str, float]
) -> float:
    kd, kn = interval_pair(q, card["mu"])
    high_l = q + card["h_left"]
    high_r = q + card["h_right"]
    x = card["lam_left"] ** 2 / high_l
    y = card["lam_right"] ** 2 / high_r
    s2 = math.sin(0.5 * theta) ** 2
    schur_zero = (kd - x) * (kn - y)
    schur_theta = schur_zero + (kn - kd) * (x - y) * s2
    return high_l * high_r * schur_theta


def radial_integral(function, cutoff: float, order: int) -> float:
    panels = [0.0, 0.4, 1.2, 3.5, cutoff]
    panels = sorted(set(value for value in panels if value <= cutoff))
    if panels[-1] != cutoff:
        panels.append(cutoff)
    nodes, weights = np.polynomial.legendre.leggauss(order)
    total = 0.0
    for lower, upper in zip(panels[:-1], panels[1:]):
        midpoint = 0.5 * (lower + upper)
        half = 0.5 * (upper - lower)
        values = []
        for node in nodes:
            q = midpoint + half * float(node)
            values.append(q**3 * function(q))
        total += half * float(np.dot(weights, values))
    return total


@lru_cache(maxsize=4096)
def uncoupled_core_potential(theta: float, cutoff: float, order: int) -> float:
    """Exact Gate-761 gauge plus opposite-projector fermion validation core."""

    beta_y = PI / 4.0
    return CORE.dimensionless_potential(
        theta,
        beta_y,
        (0.30, 0.60, 0.90),
        (0.20, 0.50, 0.80),
        cutoff=cutoff,
        order=order,
    )


def potential(
    theta: float,
    card: dict[str, float],
    *,
    fermion_weight: float,
    cutoff: float,
    order: int,
) -> float:

    def integrand(q: float) -> float:
        return -fermion_weight * bridge_log_ratio_analytic(q, theta, card)

    bridge_piece = radial_integral(integrand, cutoff, order) / (8.0 * PI**2)
    return uncoupled_core_potential(theta, cutoff, order) + bridge_piece


def theta_minimum(
    card: dict[str, float],
    *,
    fermion_weight: float,
    cutoff: float,
    order: int,
    points: int = 81,
) -> tuple[float, float, float | None]:
    grid = np.linspace(0.0, PI, points)
    values = np.array(
        [
            potential(
                float(theta),
                card,
                fermion_weight=fermion_weight,
                cutoff=cutoff,
                order=order,
            )
            for theta in grid
        ]
    )
    index = int(np.argmin(values))
    if index == 0 or index == len(grid) - 1:
        curvature = None
    else:
        step = float(grid[1] - grid[0])
        curvature = float(
            (values[index + 1] - 2.0 * values[index] + values[index - 1])
            / step**2
        )
    return float(grid[index]), float(values[index]), curvature


def random_orthogonal(seed: int, dimension: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    raw = rng.normal(size=(dimension, dimension))
    q, r = np.linalg.qr(raw)
    signs = np.sign(np.diag(r))
    signs[signs == 0.0] = 1.0
    return q @ np.diag(signs)


def main() -> None:
    # This rational-sized synthetic card is selected from the analytic sign
    # condition (kn-kd)(x-y)>0.  It is not selected from observed data.
    card = {
        "mu": 0.6,
        "h_left": 1.0,
        "h_right": 1.2,
        "lam_left": 0.10,
        "lam_right": 0.50,
    }
    fermion_weight = 7.0

    # Exact determinant lemma.
    determinant_errors = []
    for q in (0.0, 0.2, 0.8, 2.5, 7.0):
        for theta in (0.0, 0.4, 1.1, 2.2, PI):
            direct = float(np.linalg.det(full_kernel(q, theta, **card)))
            analytic = analytic_single_family_determinant(q, theta, card)
            determinant_errors.append(abs(direct - analytic) / max(abs(direct), 1.0))
    determinant_error = max(determinant_errors)

    # Basis covariance of the assembled Schur kernel.
    q_test = 0.73
    theta_test = 1.17
    kernel = full_kernel(q_test, theta_test, **card)
    uh = random_orthogonal(761, 2)
    ul = random_orthogonal(176, 2)
    transform = np.block(
        [[uh, np.zeros((2, 2))], [np.zeros((2, 2)), ul]]
    )
    transformed = transform.T @ kernel @ transform
    basis_error = abs(positive_logdet(kernel) - positive_logdet(transformed))

    # Evenness, large-gauge periodicity and ultraviolet tail.
    symmetry_errors = []
    for q in (0.03, 0.3, 1.0, 4.0):
        value = bridge_log_ratio(q, theta_test, card)
        symmetry_errors.extend(
            [
                abs(value - bridge_log_ratio(q, -theta_test, card)),
                abs(value - bridge_log_ratio(q, theta_test + 2.0 * PI, card)),
            ]
        )
    symmetry_error = max(symmetry_errors)
    ultraviolet_tail = abs(bridge_log_ratio(12.0, theta_test, card))

    # Positivity on the full theta/q validation box.
    minimum_kernel_eigenvalue = math.inf
    for q in np.linspace(0.0, 16.0, 65):
        for theta in np.linspace(0.0, PI, 65):
            minimum_kernel_eigenvalue = min(
                minimum_kernel_eigenvalue,
                float(np.linalg.eigvalsh(full_kernel(float(q), float(theta), **card))[0]),
            )

    # A first unoptimized check of the combined potential.  This is allowed
    # only as a response-level witness, not as Card-A or Gate-761 closure.
    convergence = {}
    for cutoff, order in ((8.0, 28), (12.0, 36), (16.0, 44)):
        theta_star, value_star, curvature = theta_minimum(
            card,
            fermion_weight=fermion_weight,
            cutoff=cutoff,
            order=order,
        )
        convergence[f"Q{int(cutoff)}_N{order}"] = {
            "theta_star": theta_star,
            "minimum": value_star,
            "grid_curvature": curvature,
        }

    # Small axis-aligned response-level box.  It is a methodology check, not
    # a physical prior measure.  Corners are evaluated without optimization.
    relative_half_width = 0.01
    keys = ("mu", "h_left", "h_right", "lam_left", "lam_right")
    corner_results = []
    for mask in range(1 << len(keys)):
        corner = dict(card)
        for index, key in enumerate(keys):
            sign = 1.0 if mask & (1 << index) else -1.0
            corner[key] *= 1.0 + sign * relative_half_width
        theta_star, value_star, curvature = theta_minimum(
            corner,
            fermion_weight=fermion_weight,
            cutoff=12.0,
            order=30,
            points=61,
        )
        local_minimum_eigenvalue = min(
            float(np.linalg.eigvalsh(full_kernel(q, theta, **corner))[0])
            for q in (0.0, 0.3, 1.0, 4.0, 12.0)
            for theta in np.linspace(0.0, PI, 25)
        )
        corner_results.append(
            {
                "theta_star": theta_star,
                "minimum": value_star,
                "curvature": curvature,
                "minimum_kernel_eigenvalue": local_minimum_eigenvalue,
            }
        )

    all_corner_interior = all(
        0.05 < item["theta_star"] < PI - 0.05
        and item["curvature"] is not None
        and item["curvature"] > 0.0
        and item["minimum_kernel_eigenvalue"] > 0.0
        for item in corner_results
    )

    payload = {
        "scope": {
            "response_level_principal_block": True,
            "exact_second_order_interval_DtN": True,
            "full_first_order_chiral_fermion_engine": False,
            "neutral_Nambu_Majorana_implemented": False,
            "all_Card_A_blocks_implemented": False,
            "observed_data_used": False,
            "optimizer_used": False,
        },
        "analytic_bridge_lemma": {
            "formula": "det(theta)=det(0)+(kn-kd)(x-y) sin^2(theta/2) times det(Kh)",
            "maximum_direct_formula_relative_error": determinant_error,
            "sign_can_reverse_uncoupled_harmonic": True,
        },
        "validation": {
            "basis_covariance_logdet_error": basis_error,
            "maximum_even_periodic_error": symmetry_error,
            "logdet_tail_q12": ultraviolet_tail,
            "minimum_kernel_eigenvalue": minimum_kernel_eigenvalue,
        },
        "synthetic_card": card,
        "uncoupled_core_mass_card": {
            "Q": [0.30, 0.60, 0.90],
            "L": [0.20, 0.50, 0.80],
        },
        "fermion_weight": fermion_weight,
        "potential_convergence": convergence,
        "one_percent_box": {
            "corners": len(corner_results),
            "all_interior_positive_and_stable": all_corner_interior,
            "theta_star_range": [
                min(item["theta_star"] for item in corner_results),
                max(item["theta_star"] for item in corner_results),
            ],
            "minimum_curvature": (
                min(
                    item["curvature"]
                    for item in corner_results
                    if item["curvature"] is not None
                )
                if any(item["curvature"] is not None for item in corner_results)
                else None
            ),
            "minimum_kernel_eigenvalue": min(
                item["minimum_kernel_eigenvalue"] for item in corner_results
            ),
        },
        "decision": {
            "principal_response_bridge_can_tilt_Wilson_line": True,
            "Card_A_engine_pass": False,
            "Gate_761_reentry_licensed": False,
            "reason": (
                "the exact chiral high/long transfer, complete family blocks, "
                "neutral Nambu/Pfaffian sector, gauge normal-kinetic prescription, "
                "eta branch and matched RG remain absent"
            ),
        },
    }

    if determinant_error > 2.0e-12:
        raise AssertionError("analytic bridge determinant failed")
    if basis_error > 1.0e-12 or symmetry_error > 2.0e-12:
        raise AssertionError("basis or Wilson symmetry check failed")
    if ultraviolet_tail > 2.0e-8:
        raise AssertionError("bridge determinant tail is not exponentially small")
    if minimum_kernel_eigenvalue <= 0.0:
        raise AssertionError("synthetic response kernel is not positive")

    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
