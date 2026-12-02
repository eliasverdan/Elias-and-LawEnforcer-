#!/usr/bin/env python3
"""Recheck the frozen neutral contour zeros after the native pairing sign.

No coefficient is changed.  This script is a finite-grid/sign-change
diagnostic only; it is not an interval enclosure or a global zero theorem.
"""

from __future__ import annotations

import importlib.util
import json
import math
from pathlib import Path
from typing import Any

import numpy as np


Q_MIN = 0.03
Q_MAX = 8.0
SAMPLES = 257
THETAS = (0.0, 0.7, math.pi)
OLD_ROOTS_AT_PI = (
    0.4550948599400033,
    0.5842387605872135,
    0.6736263733574233,
    5.862316626983889,
    6.966058998836324,
    7.956618791368589,
)


def load_module(name: str, path: Path) -> Any:
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def install_native_pairing_sign(neutral: Any) -> None:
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


def pfaffian_real(
    q_value: float,
    theta: float,
    configuration: dict[str, Any],
    neutral: Any,
    parent: Any,
) -> float:
    matrix = neutral.nambu_parts(q_value, theta, configuration, parent)[
        "A_reduced"
    ]
    return float(neutral.pfaffian_pivoted(matrix).real)


def bisect(
    lower: float,
    upper: float,
    theta: float,
    configuration: dict[str, Any],
    neutral: Any,
    parent: Any,
) -> float:
    f_lower = pfaffian_real(lower, theta, configuration, neutral, parent)
    for _ in range(52):
        middle = 0.5 * (lower + upper)
        f_middle = pfaffian_real(
            middle, theta, configuration, neutral, parent
        )
        if math.copysign(1.0, f_middle) == math.copysign(1.0, f_lower):
            lower = middle
            f_lower = f_middle
        else:
            upper = middle
    return 0.5 * (lower + upper)


def scan_theta(
    theta: float,
    configuration: dict[str, Any],
    neutral: Any,
    parent: Any,
) -> dict[str, Any]:
    q_grid = np.linspace(Q_MIN, Q_MAX, SAMPLES)
    values: list[float] = []
    minimum_reduced_margin = math.inf
    minimum_q = math.nan
    for q_value in q_grid:
        parts = neutral.nambu_parts(
            float(q_value), theta, configuration, parent
        )
        reduced = parts["A_reduced"]
        singular_values = np.linalg.svd(reduced, compute_uv=False)
        margin = float(singular_values[-1] / singular_values[0])
        if margin < minimum_reduced_margin:
            minimum_reduced_margin = margin
            minimum_q = float(q_value)
        values.append(float(neutral.pfaffian_pivoted(reduced).real))

    roots: list[float] = []
    for lower, upper, f_lower, f_upper in zip(
        q_grid[:-1], q_grid[1:], values[:-1], values[1:]
    ):
        if f_lower == 0.0:
            roots.append(float(lower))
        elif f_lower * f_upper < 0.0:
            roots.append(
                bisect(
                    float(lower),
                    float(upper),
                    theta,
                    configuration,
                    neutral,
                    parent,
                )
            )
    return {
        "sign_change_roots": roots,
        "minimum_reduced_relative_singular_margin": minimum_reduced_margin,
        "minimum_margin_q": minimum_q,
    }


def main() -> None:
    audit_dir = Path(__file__).resolve().parent
    neutral = load_module(
        "gate761a_neutral_native_sign_recheck",
        audit_dir / "GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py",
    )
    parent = load_module(
        "gate761a_parent_native_sign_recheck",
        audit_dir / "GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py",
    )
    with (audit_dir / "GATE761A_SYNTHETIC_VALIDATION_CARD.json").open(
        "r", encoding="utf-8"
    ) as handle:
        card = json.load(handle)
    configuration = neutral.load_configuration(card, parent)
    install_native_pairing_sign(neutral)

    old_root_rechecks = []
    for q_value in OLD_ROOTS_AT_PI:
        reduced = neutral.nambu_parts(
            q_value, math.pi, configuration, parent
        )["A_reduced"]
        singular_values = np.linalg.svd(reduced, compute_uv=False)
        old_root_rechecks.append(
            {
                "q": q_value,
                "relative_singular_margin": float(
                    singular_values[-1] / singular_values[0]
                ),
                "absolute_pfaffian": float(
                    abs(neutral.pfaffian_pivoted(reduced))
                ),
            }
        )

    slices = {
        str(theta): scan_theta(
            theta, configuration, neutral, parent
        )
        for theta in THETAS
    }
    no_sign_change = all(not entry["sign_change_roots"] for entry in slices.values())
    old_zeros_lifted = min(
        entry["relative_singular_margin"] for entry in old_root_rechecks
    ) > 1.0e-10
    result = {
        "status": (
            "PASS / OLD-FROZEN-ZEROS-LIFTED-ON-DIAGNOSTIC-SLICES"
            if no_sign_change and old_zeros_lifted
            else "FAIL / CORRECTED-SIGN-CONTOUR-DIAGNOSTIC"
        ),
        "coefficient_changes": 0,
        "only_override": "lower conjugate Majorana pairing sign",
        "old_root_rechecks_at_theta_pi": old_root_rechecks,
        "theta_slices": slices,
        "limitations": {
            "interval_enclosure": False,
            "global_zero_theorem": False,
            "physical_Real_map_derived": False,
            "eta_phase_evaluated": False,
        },
    }
    print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))
    if not (no_sign_change and old_zeros_lifted):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
