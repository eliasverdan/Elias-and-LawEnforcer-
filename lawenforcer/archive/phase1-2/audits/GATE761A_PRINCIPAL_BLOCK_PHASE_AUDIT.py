#!/usr/bin/env python3
"""Independent phase audit for the Gate-761A principal bridge block.

The calculation keeps the synthetic mass/card data frozen in
GATE761A_COUPLED_PRINCIPAL_RESPONSE_PROTOTYPE.py and varies only the overall
nonnegative bridge weight ``w``.  It asks whether the resulting one-block
potential can have a *global* minimum at 0 < theta < pi.

Writing s = sin(theta/2)^2, the potential has the exact form

    V_w(s) = C(s) - w B(s),     0 <= s <= 1,

where C is the frozen Gate-761 core and B is the principal bridge response.
Both are evaluated from their analytic determinant factors.  If, at the
endpoint coexistence weight w_x = C(1)/B(1),

    C(s) - w_x B(s) > 0   for every 0 < s < 1,

then theta=0 is the unique global minimum for w < w_x, theta=pi is the
unique global minimum for w > w_x, and the two endpoints are degenerate at
w=w_x.  This follows because B(s) is strictly increasing.  Thus one dense,
converged inequality check replaces an arbitrary scan over bridge weights.

This is a numerical certificate for the frozen synthetic card, not a theorem
about the missing first-order chiral/Nambu Card-A engine.
"""

from __future__ import annotations

import importlib.util
import json
import math
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
CORE_PATH = ROOT / "audits/GATE761_CONTINUUM_SPECTRAL_CORE_PROTOTYPE.py"
PI = math.pi

CARD = {
    "mu": 0.6,
    "h_left": 1.0,
    "h_right": 1.2,
    "lam_left": 0.10,
    "lam_right": 0.50,
}
Q_MASSES = (0.30, 0.60, 0.90)
L_MASSES = (0.20, 0.50, 0.80)


def load_core():
    spec = importlib.util.spec_from_file_location("gate761_core_phase_audit", CORE_PATH)
    if spec is None or spec.loader is None:
        raise RuntimeError("cannot load Gate-761 continuum core")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


CORE = load_core()


def quadrature(cutoff: float, order: int) -> tuple[np.ndarray, np.ndarray]:
    """Split Gauss-Legendre rule including the four-dimensional radial weight."""

    fixed = (0.0, 0.02, 0.06, 0.15, 0.4, 1.2, 3.5, 8.0, cutoff)
    panels = sorted(set(value for value in fixed if value <= cutoff))
    if panels[-1] != cutoff:
        panels.append(cutoff)
    nodes, weights = np.polynomial.legendre.leggauss(order)
    all_q: list[np.ndarray] = []
    all_w: list[np.ndarray] = []
    for lower, upper in zip(panels[:-1], panels[1:]):
        if upper <= lower:
            continue
        midpoint = 0.5 * (lower + upper)
        half = 0.5 * (upper - lower)
        q = midpoint + half * nodes
        radial_weight = half * weights * q**3 / (8.0 * PI**2)
        all_q.append(q)
        all_w.append(radial_weight)
    return np.concatenate(all_q), np.concatenate(all_w)


def fermion_r(q: np.ndarray, mu: float) -> np.ndarray:
    kappa = np.sqrt(q * q + mu * mu)
    local = np.exp(-2.0 * kappa)
    h_bar = -np.expm1(-2.0 * kappa) / (2.0 * kappa)
    propagation = q * q * h_bar * h_bar
    return local / (propagation + local)


def bridge_c(q: np.ndarray) -> np.ndarray:
    kappa = np.sqrt(q * q + CARD["mu"] ** 2)
    tanh = np.tanh(kappa)
    kd = kappa / tanh
    kn = kappa * tanh
    # Stable exact identity: kn - kd = -2 kappa / sinh(2 kappa).
    splitting = -2.0 * kappa / np.sinh(2.0 * kappa)
    x = CARD["lam_left"] ** 2 / (q + CARD["h_left"])
    y = CARD["lam_right"] ** 2 / (q + CARD["h_right"])
    return splitting * (x - y) / ((kd - x) * (kn - y))


class AnalyticPotential:
    def __init__(self, cutoff: float, order: int):
        self.cutoff = cutoff
        self.order = order
        self.q, self.weight = quadrature(cutoff, order)
        self.a_w = 0.5 / np.sinh(self.q) ** 2
        self.a_z = 0.75 / np.sinh(self.q) ** 2
        self.q_r = tuple(fermion_r(self.q, mass) for mass in Q_MASSES)
        self.l_r = tuple(fermion_r(self.q, mass) for mass in L_MASSES)
        self.c = bridge_c(self.q)
        if float(np.min(self.c)) <= 0.0:
            raise AssertionError("the frozen bridge response is not strictly increasing")

    def core(self, s: float) -> float:
        t = 4.0 * s * (1.0 - s)
        gauge = 1.5 * (
            2.0 * np.log1p(self.a_w * t) + np.log1p(self.a_z * t)
        )
        fermion = np.zeros_like(self.q)
        for r in self.q_r:
            fermion -= 12.0 * np.log1p(-r * s)
        for r in self.l_r:
            fermion -= 4.0 * np.log1p(-r * s)
        return float(np.dot(self.weight, gauge + fermion))

    def bridge(self, s: float) -> float:
        return float(np.dot(self.weight, np.log1p(self.c * s)))

    def core_prime(self, s: float) -> float:
        t = 4.0 * s * (1.0 - s)
        tp = 4.0 * (1.0 - 2.0 * s)
        gauge = 1.5 * tp * (
            2.0 * self.a_w / (1.0 + self.a_w * t)
            + self.a_z / (1.0 + self.a_z * t)
        )
        fermion = np.zeros_like(self.q)
        for r in self.q_r:
            fermion += 12.0 * r / (1.0 - r * s)
        for r in self.l_r:
            fermion += 4.0 * r / (1.0 - r * s)
        return float(np.dot(self.weight, gauge + fermion))

    def bridge_prime(self, s: float) -> float:
        return float(np.dot(self.weight, self.c / (1.0 + self.c * s)))

    def core_second(self, s: float) -> float:
        t = 4.0 * s * (1.0 - s)
        tp = 4.0 * (1.0 - 2.0 * s)
        tpp = -8.0
        gauge = np.zeros_like(self.q)
        for multiplicity, coefficient in ((2.0, self.a_w), (1.0, self.a_z)):
            denominator = 1.0 + coefficient * t
            gauge += 1.5 * multiplicity * (
                coefficient * tpp / denominator
                - (coefficient * tp) ** 2 / denominator**2
            )
        fermion = np.zeros_like(self.q)
        for r in self.q_r:
            fermion += 12.0 * r * r / (1.0 - r * s) ** 2
        for r in self.l_r:
            fermion += 4.0 * r * r / (1.0 - r * s) ** 2
        return float(np.dot(self.weight, gauge + fermion))

    def bridge_second(self, s: float) -> float:
        return float(np.dot(self.weight, -self.c**2 / (1.0 + self.c * s) ** 2))

    def stationary_weight(self, s: float) -> float:
        return self.core_prime(s) / self.bridge_prime(s)

    def stationary_curvature(self, s: float) -> float:
        w = self.stationary_weight(s)
        return self.core_second(s) - w * self.bridge_second(s)


def exact_gauge_factor_error() -> float:
    """Check the beta_Y=pi/4 closed form against the 11x11 determinant."""

    errors: list[float] = []
    for q in (0.01, 0.07, 0.2, 0.7, 2.0, 7.0):
        inv_sinh2 = 1.0 / math.sinh(q) ** 2
        for theta in (0.1, 0.7, 1.3, 2.2, 3.0):
            t = math.sin(theta) ** 2
            closed = 2.0 * math.log1p(0.5 * inv_sinh2 * t)
            closed += math.log1p(0.75 * inv_sinh2 * t)
            direct = CORE.gauge_log_ratio(q, theta, PI / 4.0)
            errors.append(abs(closed - direct))
    return max(errors)


def chebyshev_s_grid(points: int) -> np.ndarray:
    """Dense endpoint-resolving grid in the open unit interval."""

    index = np.arange(1, points)
    return 0.5 * (1.0 - np.cos(PI * index / points))


def golden_minimum(function, left: float, right: float, iterations: int = 90) -> float:
    ratio = 0.5 * (math.sqrt(5.0) - 1.0)
    x1 = right - ratio * (right - left)
    x2 = left + ratio * (right - left)
    f1 = function(x1)
    f2 = function(x2)
    for _ in range(iterations):
        if f1 <= f2:
            right = x2
            x2, f2 = x1, f1
            x1 = right - ratio * (right - left)
            f1 = function(x1)
        else:
            left = x1
            x1, f1 = x2, f2
            x2 = left + ratio * (right - left)
            f2 = function(x2)
    return 0.5 * (left + right)


def bisect(function, left: float, right: float, iterations: int = 100) -> float:
    f_left = function(left)
    f_right = function(right)
    if f_left * f_right > 0.0:
        raise ValueError("root is not bracketed")
    for _ in range(iterations):
        midpoint = 0.5 * (left + right)
        f_midpoint = function(midpoint)
        if f_left * f_midpoint <= 0.0:
            right = midpoint
            f_right = f_midpoint
        else:
            left = midpoint
            f_left = f_midpoint
    return 0.5 * (left + right)


def certificate(cutoff: float, order: int, points: int) -> dict[str, float | int]:
    model = AnalyticPotential(cutoff, order)
    c1 = model.core(1.0)
    b1 = model.bridge(1.0)
    coexistence = c1 / b1
    stability_zero = model.core_prime(0.0) / model.bridge_prime(0.0)
    stability_pi = model.core_prime(1.0) / model.bridge_prime(1.0)

    minimum_normalized_gap = math.inf
    minimum_gap_s = math.nan
    minimum_ratio_margin = math.inf
    minimum_ratio_s = math.nan
    for s_value in chebyshev_s_grid(points):
        s = float(s_value)
        c = model.core(s)
        b = model.bridge(s)
        gap = c - coexistence * b
        normalized = gap / (s * (1.0 - s))
        if normalized < minimum_normalized_gap:
            minimum_normalized_gap = normalized
            minimum_gap_s = s
        ratio_margin = c / b - coexistence
        if ratio_margin < minimum_ratio_margin:
            minimum_ratio_margin = ratio_margin
            minimum_ratio_s = s

    left_limit = model.core_prime(0.0) - coexistence * model.bridge_prime(0.0)
    right_limit = -(model.core_prime(1.0) - coexistence * model.bridge_prime(1.0))
    return {
        "cutoff": cutoff,
        "quadrature_order_per_panel": order,
        "open_interval_grid_points": points - 1,
        "coexistence_weight": coexistence,
        "theta_zero_local_stability_limit": stability_zero,
        "theta_pi_local_stability_limit": stability_pi,
        "minimum_normalized_coexistence_gap": minimum_normalized_gap,
        "minimum_normalized_gap_s": minimum_gap_s,
        "minimum_ratio_margin": minimum_ratio_margin,
        "minimum_ratio_margin_s": minimum_ratio_s,
        "normalized_gap_limit_s_to_zero": left_limit,
        "normalized_gap_limit_s_to_one": right_limit,
    }


def main() -> None:
    factor_error = exact_gauge_factor_error()
    runs = [
        certificate(12.0, 72, 2048),
        certificate(16.0, 112, 4096),
        certificate(20.0, 160, 8192),
    ]
    finest = runs[-1]
    fine_model = AnalyticPotential(20.0, 160)
    stationary_turn_s = golden_minimum(
        fine_model.stationary_weight, 0.90, 1.0 - 1.0e-9
    )
    stationary_turn_weight = fine_model.stationary_weight(stationary_turn_s)
    pi_stability_weight = float(finest["theta_pi_local_stability_limit"])
    representative_weight = 0.5 * (stationary_turn_weight + pi_stability_weight)
    stationary_function = (
        lambda s: fine_model.stationary_weight(s) - representative_weight
    )
    unstable_s = bisect(stationary_function, 0.5, stationary_turn_s)
    stable_s = bisect(stationary_function, stationary_turn_s, 1.0 - 1.0e-10)
    stable_theta = 2.0 * math.asin(math.sqrt(stable_s))
    stable_energy = fine_model.core(stable_s) - representative_weight * fine_model.bridge(stable_s)
    unstable_curvature = fine_model.stationary_curvature(unstable_s)
    stable_curvature = fine_model.stationary_curvature(stable_s)
    positive = all(
        float(run["minimum_normalized_coexistence_gap"]) > 0.0
        and float(run["normalized_gap_limit_s_to_zero"]) > 0.0
        and float(run["normalized_gap_limit_s_to_one"]) > 0.0
        for run in runs
    )
    ordered_thresholds = (
        float(finest["theta_pi_local_stability_limit"])
        < float(finest["coexistence_weight"])
        < float(finest["theta_zero_local_stability_limit"])
    )
    convergence = max(
        abs(
            float(runs[-1][key])
            - float(runs[-2][key])
        )
        for key in (
            "coexistence_weight",
            "theta_zero_local_stability_limit",
            "theta_pi_local_stability_limit",
            "minimum_normalized_coexistence_gap",
        )
    )

    payload = {
        "scope": {
            "frozen_principal_response_card": CARD,
            "frozen_q_masses": Q_MASSES,
            "frozen_l_masses": L_MASSES,
            "observed_data_used": False,
            "fit_or_optimizer_used": False,
            "full_Card_A_engine": False,
        },
        "analytic_reduction": {
            "coordinate": "s=sin(theta/2)^2",
            "potential": "V_w(s)=C(s)-w B(s)",
            "bridge_monotonicity": "B'(s)>0",
            "gauge_factor_beta_pi_over_4": (
                "2 log(1+[2 sinh(q)^2]^-1 sin(theta)^2) + "
                "log(1+3[4 sinh(q)^2]^-1 sin(theta)^2)"
            ),
            "maximum_11x11_factorization_error": factor_error,
            "global_endpoint_criterion": (
                "C(s)-[C(1)/B(1)]B(s)>0 for 0<s<1"
            ),
        },
        "convergence_runs": runs,
        "maximum_last_two_reported_quantity_change": convergence,
        "interior_stationary_branch": {
            "turning_weight": stationary_turn_weight,
            "turning_s": stationary_turn_s,
            "theta_pi_stability_weight": pi_stability_weight,
            "local_minimum_exists_only_for_weight_interval": [
                stationary_turn_weight,
                pi_stability_weight,
            ],
            "representative_weight": representative_weight,
            "unstable_stationary_s": unstable_s,
            "unstable_stationary_curvature_in_s": unstable_curvature,
            "stable_stationary_s": stable_s,
            "stable_stationary_theta": stable_theta,
            "stable_stationary_curvature_in_s": stable_curvature,
            "stable_stationary_energy_above_theta_zero": stable_energy,
            "interpretation": (
                "a narrow metastable interior local minimum exists, but it is "
                "above the theta=0 vacuum and disappears into theta=pi long "
                "before the global endpoint coexistence weight"
            ),
        },
        "decision": {
            "coexistence_inequality_positive_on_all_tested_nodes": positive,
            "local_stability_thresholds_straddle_coexistence": ordered_thresholds,
            "stable_global_interior_minimum_found": False,
            "metastable_local_interior_minimum_found": True,
            "phase_structure": (
                "theta=0 below coexistence, theta=pi above coexistence, "
                "and degenerate endpoints at coexistence"
            ),
            "transition_type": "first order with an endpoint metastability interval",
            "claim_scope": (
                "numerical certificate for this frozen second-order principal block only"
            ),
        },
    }

    if factor_error > 2.0e-11:
        raise AssertionError("closed gauge factor does not match the 11x11 determinant")
    if not positive:
        raise AssertionError("coexistence inequality failed")
    if not ordered_thresholds:
        raise AssertionError("endpoint stability thresholds are not first-order ordered")
    if not (unstable_curvature < 0.0 < stable_curvature and stable_energy > 0.0):
        raise AssertionError("interior stationary-branch classification failed")
    if convergence > 5.0e-6:
        raise AssertionError("phase certificate did not converge")
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
