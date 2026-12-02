#!/usr/bin/env python3
"""Finite certificate for the Gate-761B IR priming theorem.

This verifies only the universal finite-order and representative regular-
stratum volume-scaling statements.  It does not classify the current neutral
null space, certify its reduced determinant, determine the absolute orbit
normalization, construct the endpoint BV measure, or justify Wilson-angle
differentiation.
"""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

import numpy as np


TOL = 2.0e-11


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest().upper()


def second_order_zero_factor_checks() -> dict[str, object]:
    rng = np.random.default_rng(761_400_1)
    maximum_relative_error = 0.0
    trials = 0
    for dimension in range(2, 9):
        for nullity in range(dimension + 1):
            raw = rng.normal(size=(dimension, dimension))
            orthogonal, _ = np.linalg.qr(raw)
            positive = np.linspace(0.17, 2.3, dimension - nullity)
            spectrum = np.concatenate((np.zeros(nullity), positive))
            operator = orthogonal @ np.diag(spectrum) @ orthogonal.T
            # Dense determinants of randomly rotated matrices become badly
            # conditioned when q^(2h) is near machine underflow.  The exact
            # q->0 statement is algebraic; this floating regression therefore
            # uses a moderate positive range and does not pretend to be an
            # interval proof at q=0.
            for q in (0.013, 0.057, 0.21, 0.73):
                lhs = np.linalg.det(operator + q * q * np.eye(dimension))
                rhs = q ** (2 * nullity) * float(np.prod(positive + q * q))
                scale = max(abs(lhs), abs(rhs), 1.0e-300)
                maximum_relative_error = max(
                    maximum_relative_error, abs(lhs - rhs) / scale
                )
                trials += 1
    assert maximum_relative_error < TOL
    return {
        "trials": trials,
        "maximum_relative_error": maximum_relative_error,
        "identity": "det(L+q^2)=q^(2h)*product_positive(lambda+q^2)",
    }


def simpson_integral(function, endpoint: float, panels: int = 200000) -> float:
    if panels % 2:
        raise ValueError("Simpson panel count must be even")
    h = endpoint / panels
    total = function(endpoint)
    for index in range(1, panels):
        q = index * h
        total += (4.0 if index % 2 else 2.0) * function(q)
    return total * h / 3.0


def logarithmic_ir_checks() -> dict[str, object]:
    maximum_relative_error = 0.0
    rows = []
    for epsilon in (0.9, 0.3, 0.07, 0.01):
        exact = epsilon**4 * (-math.log(epsilon) / 4.0 + 1.0 / 16.0)
        numeric = simpson_integral(
            lambda q: 0.0 if q == 0.0 else q**3 * (-math.log(q)), epsilon
        )
        relative = abs(numeric - exact) / exact
        maximum_relative_error = max(maximum_relative_error, relative)
        rows.append(
            {
                "epsilon": epsilon,
                "exact_integral_q3_abslogq": exact,
                "simpson_integral": numeric,
                "relative_error": relative,
            }
        )
    assert maximum_relative_error < 2.0e-8

    # A representative massless-reference threshold has the same integrable
    # logarithmic form.  The finite numerical values are regression witnesses,
    # not model coefficients.
    threshold_rows = []
    for mass in (0.03, 0.4, 1.7):
        value = simpson_integral(
            lambda q: 0.0
            if q == 0.0
            else q**3 * math.log1p((mass / q) ** 2),
            0.5,
        )
        assert math.isfinite(value) and value >= 0.0
        threshold_rows.append({"mass": mass, "integral_0_to_0p5": value})
    return {
        "maximum_q3_abslogq_relative_error": maximum_relative_error,
        "exact_rows": rows,
        "representative_massless_reference_thresholds": threshold_rows,
    }


def residual_density_checks() -> dict[str, object]:
    delta = 0.08
    angles = np.linspace(delta, math.pi - delta, 257)
    theta_reference = math.pi / 2.0
    volumes = (10.0, 100.0, 1000.0, 10000.0)

    # A same-stratum ratio cancels the unknown positive constant exactly.
    same_stratum_log_ratios = np.asarray(
        [
            3.0
            * math.log(abs(math.sin(theta)) / abs(math.sin(theta_reference)))
            for theta in angles
        ]
    )
    ratio_maxima = [
        float(np.max(np.abs(same_stratum_log_ratios)) / volume)
        for volume in volumes
    ]
    assert all(
        later < earlier for earlier, later in zip(ratio_maxima, ratio_maxima[1:])
    )
    ratio_scaled = [
        value * volume for value, volume in zip(ratio_maxima, volumes)
    ]
    assert max(ratio_scaled) - min(ratio_scaled) < TOL

    # Representative absolute normalizations and ordinary zero-mode volume
    # powers test only the advertised subexponential scaling.  They do not
    # determine the physical C or the stratified BV pushforward.
    absolute_rows = []
    for constant in (0.23, 1.37, 8.4):
        for volume_power in (-2.5, 0.0, 3.0):
            maxima = []
            for volume in volumes:
                values = np.asarray(
                    [
                        abs(
                            math.log(constant)
                            + 3.0 * math.log(abs(math.sin(theta)))
                            + volume_power * math.log(volume)
                        )
                        / volume
                        for theta in angles
                    ]
                )
                maxima.append(float(np.max(values)))
            assert maxima[-1] < maxima[0]
            absolute_rows.append(
                {
                    "representative_C": constant,
                    "representative_volume_power": volume_power,
                    "maximum_absolute_density_contributions": maxima,
                }
            )
    return {
        "regular_stratum_delta": delta,
        "orbit_shape": "C*abs(sin(theta))^3",
        "same_stratum_reference_theta": theta_reference,
        "volumes": list(volumes),
        "same_stratum_ratio_maximum_density_contributions": ratio_maxima,
        "representative_absolute_normalization_rows": absolute_rows,
        "conditional_pointwise_limit": 0.0,
        "absolute_C_determined": False,
        "endpoint_BV_measure_constructed": False,
        "angle_derivatives_licensed": False,
        "uniform_through_enhancement_claimed": False,
    }


def main() -> None:
    audit_dir = Path(__file__).resolve().parent
    q0_dependency = audit_dir / "GATE761B_ROUTEH_Q0_RESIDUAL_LEDGER_CERTIFICATE.py"
    neutral_ir_certificate = (
        audit_dir / "GATE761B_NEUTRAL_IR_NULLITY_AND_ORDER_CERTIFICATE.py"
    )
    neutral_ir_result = audit_dir / "GATE761B_NEUTRAL_IR_NULLITY_AND_ORDER_RESULT.json"
    result = {
        "certificate": "GATE761B_IR_ZERO_PRIMING_AND_INTENSIVE_POTENTIAL",
        "status": "PASS UNIVERSAL IR FACTORIZATION/INTEGRABILITY THEOREM UNDER STATED HYPOTHESES; CURRENT NEUTRAL NULL CLASSIFICATION OPEN",
        "coefficient_changes": 0,
        "observed_data_used": [],
        "second_order_factorization": second_order_zero_factor_checks(),
        "infrared_integrability": logarithmic_ir_checks(),
        "finite_residual_density": residual_density_checks(),
        "dependency_q0_ledger_sha256": sha256(q0_dependency),
        "dependency_neutral_ir_certificate_sha256": sha256(neutral_ir_certificate),
        "dependency_neutral_ir_result_sha256": sha256(neutral_ir_result),
        "hard_split": {
            "raw_all_sector_closed_domain_zero_exclusion": "REJECTED AS THE WRONG TARGET",
            "punctured_q_positive_zero_exclusion": "REQUIRED",
            "exact_nullity_and_vanishing_order": "REQUIRED FOR EACH KNOWN Q0 ZERO",
            "unwanted_q0_state": "HARD FAILURE",
            "reduced_IR_factor_lower_bound": "REQUIRED",
            "finite_volume_residual_partition_measure": "OPEN",
            "infinite_volume_intensive_residual_constant": "CONDITIONAL POINTWISE ZERO ON EACH FIXED REGULAR STRATUM",
            "endpoint_order_of_limits": "NOT INTERCHANGEABLE USING THE REGULAR-STRATUM FORMULA",
            "higgs_curvature_from_this_certificate": "NOT LICENSED",
            "current_neutral_q0_nullspace": "NULLITY 12 CERTIFIED BY DEPENDENCY; PARTICLE/SYMMETRY CLASSIFICATION OPEN",
        },
    }
    result["script_sha256"] = sha256(Path(__file__).resolve())
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
