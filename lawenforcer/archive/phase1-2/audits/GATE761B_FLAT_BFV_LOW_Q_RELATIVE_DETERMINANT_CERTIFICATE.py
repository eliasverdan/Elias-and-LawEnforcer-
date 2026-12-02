#!/usr/bin/env python3
"""Low-q relative-determinant certificate for the free-flat Gate-761B BFV block.

This noncanonical certificate joins two already certified facts:

* the Route-H q=0 cochain has (h0,h1)=(9,1) on the generic stratum and
  (12,4) on the enhancement stratum; and
* the free-flat K=0 continuum determinant is represented at fixed q>0 by
  finite endpoint transfer matrices.

It verifies the exact zero orders of those endpoint matrices, the physical
transverse/coexact/ghost weights, the scalar-dual kernel correction, and the
resulting four-dimensional radial integrability for fixed Wilson-angle
pairs.  It does not choose a residual BV polarization, Haar volume, or
collective-coordinate normalization, and it proves no joint uniform limit
as q and the Wilson angle approach an enhancement together.
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import math
from pathlib import Path

import numpy as np


RANK_TOL = 2.0e-9


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest().upper()


def load_module(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def edge_low_q_terms(length: float, density: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return D_e(q)=D0+q^2 D2+O(q^4) for the exact interval DtN map."""
    metric = np.diag(np.asarray(density, dtype=float))
    d0 = np.block(
        [[metric / length, -metric / length], [-metric / length, metric / length]]
    )
    d2 = np.block(
        [
            [length * metric / 3.0, length * metric / 6.0],
            [length * metric / 6.0, length * metric / 3.0],
        ]
    )
    return d0, d2


def full_low_q_terms(data: dict[str, object]) -> tuple[np.ndarray, np.ndarray]:
    short0, short2 = edge_low_q_terms(
        float(data["ell_s"]), np.asarray(data["density_s"])
    )
    long0, long2 = edge_low_q_terms(
        float(data["ell_l"]), np.asarray(data["density_l"])
    )
    zero_42_38 = np.zeros((42, 38), dtype=float)
    zero_38_42 = np.zeros((38, 42), dtype=float)
    d0 = np.block([[short0, zero_42_38], [zero_38_42, long0]])
    d2 = np.block([[short2, zero_42_38], [zero_38_42, long2]])
    return d0, d2


def endpoint_leading_data(
    uv,
    base,
    data: dict[str, object],
    transverse,
    d0: np.ndarray,
    d2: np.ndarray,
    theta: float,
    sector: str,
) -> dict[str, object]:
    """Leading determinant data for B(q)=B0+q^2 B2+O(q^4)."""
    embedding, penalty = uv.endpoint_parameter_form(
        base, data, theta, transverse, sector
    )
    b0 = embedding.T @ d0 @ embedding + penalty
    b0 = 0.5 * (b0 + b0.T)
    b2 = embedding.T @ d2 @ embedding
    b2 = 0.5 * (b2 + b2.T)
    values, vectors = np.linalg.eigh(b0)
    scale = max(1.0, float(np.max(np.abs(values))))
    zero = np.abs(values) <= RANK_TOL * scale
    positive = values[~zero]
    if np.any(positive <= 0.0):
        raise AssertionError("the q=0 endpoint form must be positive semidefinite")
    kernel = vectors[:, zero]
    kernel_mass = kernel.T @ b2 @ kernel
    kernel_mass = 0.5 * (kernel_mass + kernel_mass.T)
    kernel_mass_values = np.linalg.eigvalsh(kernel_mass)
    if np.any(kernel_mass_values <= 0.0):
        raise AssertionError("the q^2 form must be positive on the q=0 kernel")
    sign, log_kernel_mass = np.linalg.slogdet(kernel_mass)
    if sign <= 0:
        raise AssertionError("positive kernel mass has nonpositive determinant")
    return {
        "endpoint_dimension": int(b0.shape[0]),
        "endpoint_nullity": int(np.sum(zero)),
        "minimum_positive_B0_eigenvalue": float(np.min(positive)),
        "minimum_kernel_B2_eigenvalue": float(np.min(kernel_mass_values)),
        "maximum_kernel_B2_eigenvalue": float(np.max(kernel_mass_values)),
        "log_leading_coefficient": float(np.sum(np.log(positive)) + log_kernel_mass),
    }


def physical_hodge_counts(q0, theta: float) -> tuple[int, int]:
    """Compute the full physical H0/H1 ranks in the common cochain complex."""
    dew = q0.ew_lattice_differential(theta, 2, 3)
    dc = q0.colour_lattice_differential(2, 3)
    dlq = q0.leptoquark_lattice_differential(2)
    return q0.nullities(q0.block_diag(dc, dew, dlq))[:2]


def positive_coexact_dual_check(
    limit,
    base,
    card: dict[str, object],
    package: dict[str, object],
    transverse,
    theta: float,
) -> dict[str, object]:
    operators = limit.enriched_operators(
        base, card, package, transverse, 4, 4, theta
    )
    physical = np.asarray(operators["spec1_c"], dtype=float)
    dual = np.asarray(limit.dual_coexact_spectrum(operators), dtype=float)
    positive_physical = np.sort(physical[physical > RANK_TOL])
    positive_dual = np.sort(dual[dual > RANK_TOL])
    if len(positive_physical) != len(positive_dual):
        raise AssertionError("physical and scalar-dual positive ranks differ")
    error = float(np.max(np.abs(positive_physical - positive_dual)))
    return {
        "physical_coexact_nullity_h1": int(np.sum(np.abs(physical) <= RANK_TOL)),
        "scalar_dual_nullity_h0": int(np.sum(np.abs(dual) <= RANK_TOL)),
        "positive_rank": int(len(positive_physical)),
        "maximum_positive_spectrum_error": error,
    }


def exact_log_integral(epsilon: float) -> float:
    """Integral_0^epsilon q^3 |log q| dq for 0<epsilon<=1."""
    if not 0.0 < epsilon <= 1.0:
        raise ValueError("epsilon must lie in (0,1]")
    return epsilon**4 * (-math.log(epsilon) / 4.0 + 1.0 / 16.0)


def main() -> None:
    audit_dir = Path(__file__).resolve().parent
    uv_path = audit_dir / "GATE761B_FLAT_BFV_BOUNDARY_TRANSFER_UV_ORDER_CERTIFICATE.py"
    q0_path = audit_dir / "GATE761B_ROUTEH_Q0_RESIDUAL_LEDGER_CERTIFICATE.py"
    ir_path = audit_dir / "GATE761B_IR_ZERO_PRIMING_AND_INTENSIVE_POTENTIAL_CERTIFICATE.py"
    base_path = audit_dir / "GATE761B_REPRESENTATION_RESOLVED_FLAT_BFV_LATTICE_CERTIFICATE.py"
    limit_path = audit_dir / "GATE761B_FLAT_BFV_CONTINUUM_LIMIT_CERTIFICATE.py"
    assembly_path = audit_dir / "GATE761B_FULL_CARD_WILSON_GAUGE_ASSEMBLY.py"
    card_path = audit_dir / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
    package_path = audit_dir / "GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json"

    uv = load_module(uv_path, "gate761b_lowq_uv")
    q0 = load_module(q0_path, "gate761b_lowq_q0")
    base = load_module(base_path, "gate761b_lowq_base")
    limit = load_module(limit_path, "gate761b_lowq_limit")
    transverse = load_module(assembly_path, "gate761b_lowq_transverse")
    card = json.loads(card_path.read_text(encoding="utf-8"))
    package = json.loads(package_path.read_text(encoding="utf-8"))
    data = base.representation_data(card, package, transverse)
    d0, d2 = full_low_q_terms(data)

    angles = {
        "generic_reference": 0.71,
        "generic_test": 1.37,
        "enhanced_zero": 0.0,
        "enhanced_pi": math.pi,
    }
    sectors = ("transverse", "coexact", "ghost")
    weights = {"transverse": 1.5, "coexact": 0.5, "ghost": -0.5}

    physical_counts: dict[str, dict[str, int]] = {}
    endpoint_data: dict[str, dict[str, dict[str, object]]] = {}
    dual_rows: dict[str, dict[str, object]] = {}
    for label, theta in angles.items():
        h0, h1 = physical_hodge_counts(q0, theta)
        physical_counts[label] = {"h0": h0, "h1": h1, "index_h0_minus_h1": h0 - h1}
        endpoint_data[label] = {
            sector: endpoint_leading_data(
                uv, base, data, transverse, d0, d2, theta, sector
            )
            for sector in sectors
        }
        dual_rows[label] = positive_coexact_dual_check(
            limit, base, card, package, transverse, theta
        )

    for label in ("generic_reference", "generic_test"):
        assert physical_counts[label] == {"h0": 9, "h1": 1, "index_h0_minus_h1": 8}
    for label in ("enhanced_zero", "enhanced_pi"):
        assert physical_counts[label] == {"h0": 12, "h1": 4, "index_h0_minus_h1": 8}
    coexact_single_angle_corrections = {
        label: {
            "physical_minus_scalar_dual_coefficient_of_log_q": 2.0
            * (counts["h1"] - counts["h0"]),
            "physical_over_scalar_dual_power_of_q": 2
            * (counts["h1"] - counts["h0"]),
        }
        for label, counts in physical_counts.items()
    }
    assert all(
        row["physical_minus_scalar_dual_coefficient_of_log_q"] == -16.0
        for row in coexact_single_angle_corrections.values()
    )
    for label in angles:
        h0 = physical_counts[label]["h0"]
        assert endpoint_data[label]["transverse"]["endpoint_nullity"] == h0
        assert endpoint_data[label]["ghost"]["endpoint_nullity"] == h0
        # The endpoint coexact construction is the scalar dual.  Its nullity
        # is h0, while the physical coexact nullity is h1.
        assert endpoint_data[label]["coexact"]["endpoint_nullity"] == h0
        assert dual_rows[label]["physical_coexact_nullity_h1"] == physical_counts[label]["h1"]
        assert dual_rows[label]["scalar_dual_nullity_h0"] == h0
        assert dual_rows[label]["maximum_positive_spectrum_error"] < 2.0e-7

    comparisons = {
        "same_generic_stratum": ("generic_test", "generic_reference"),
        "same_enhanced_rank_type": ("enhanced_pi", "enhanced_zero"),
        "enhanced_over_generic": ("enhanced_zero", "generic_reference"),
        "generic_over_enhanced": ("generic_reference", "enhanced_zero"),
    }
    comparison_rows: dict[str, object] = {}
    maximum_last_q_remainder = 0.0
    q_values = (0.03, 0.01, 0.003, 0.001)
    for comparison, (theta_label, phi_label) in comparisons.items():
        theta = angles[theta_label]
        phi = angles[phi_label]
        delta_h0 = physical_counts[theta_label]["h0"] - physical_counts[phi_label]["h0"]
        delta_h1 = physical_counts[theta_label]["h1"] - physical_counts[phi_label]["h1"]
        physical_nullity_differences = {
            "transverse": delta_h0,
            "coexact": delta_h1,
            "ghost": delta_h0,
        }
        endpoint_nullity_differences = {
            sector: endpoint_data[theta_label][sector]["endpoint_nullity"]
            - endpoint_data[phi_label][sector]["endpoint_nullity"]
            for sector in sectors
        }
        for sector in sectors:
            assert (
                endpoint_data[theta_label][sector]["endpoint_dimension"]
                == endpoint_data[phi_label][sector]["endpoint_dimension"]
            )
        # The continuum endpoint construction represents the scalar dual,
        # whose kernel has dimension h0.  The physical one-form determinant
        # differs at one angle by
        #
        #   log Det_phys - log Det_dual = (h1-h0) log(q^2).
        #
        # The correction to a theta/phi ratio is therefore explicit below.
        # It vanishes in this family because h0-h1=8 on both strata; do not
        # silently identify the two kernels without recording that premise.
        assert endpoint_nullity_differences["coexact"] == delta_h0
        theta_index_shift = (
            physical_counts[theta_label]["h1"] - physical_counts[theta_label]["h0"]
        )
        phi_index_shift = (
            physical_counts[phi_label]["h1"] - physical_counts[phi_label]["h0"]
        )
        coexact_dual_correction_log_q = float(
            weights["coexact"] * 2.0 * (theta_index_shift - phi_index_shift)
        )
        endpoint_log_q_coefficient = float(
            sum(
                weights[sector] * 2.0 * endpoint_nullity_differences[sector]
                for sector in sectors
            )
        )

        sector_leading_constants = {
            sector: endpoint_data[theta_label][sector]["log_leading_coefficient"]
            - endpoint_data[phi_label][sector]["log_leading_coefficient"]
            for sector in sectors
        }
        direct_physical_log_q_coefficient = float(
            sum(
                weights[sector] * 2.0 * physical_nullity_differences[sector]
                for sector in sectors
            )
        )
        log_q_coefficient = float(
            endpoint_log_q_coefficient + coexact_dual_correction_log_q
        )
        assert abs(log_q_coefficient - direct_physical_log_q_coefficient) < 1.0e-12
        full_leading_constant = float(
            sum(weights[sector] * sector_leading_constants[sector] for sector in sectors)
        )
        asymptotic_rows = []
        for q in q_values:
            sector_logs = {
                sector: uv.continuum_log_ratio(
                    base, data, theta, phi, transverse, sector, q
                )
                for sector in sectors
            }
            full_log = float(sum(weights[sector] * sector_logs[sector] for sector in sectors))
            remainder = full_log - log_q_coefficient * math.log(q) - full_leading_constant
            asymptotic_rows.append(
                {
                    "q": q,
                    "sector_log_ratios": sector_logs,
                    "full_BFV_log_ratio": full_log,
                    "remainder_after_leading_asymptotic": remainder,
                }
            )
        maximum_last_q_remainder = max(
            maximum_last_q_remainder,
            abs(asymptotic_rows[-1]["remainder_after_leading_asymptotic"]),
        )
        comparison_rows[comparison] = {
            "theta": theta,
            "phi": phi,
            "physical_nullity_differences": physical_nullity_differences,
            "scalar_dual_endpoint_nullity_differences": endpoint_nullity_differences,
            "sector_weights": weights,
            "endpoint_scalar_dual_coefficient_of_log_q": endpoint_log_q_coefficient,
            "coexact_physical_minus_scalar_dual_correction_to_log_q": coexact_dual_correction_log_q,
            "direct_physical_coefficient_of_log_q": direct_physical_log_q_coefficient,
            "coefficient_of_log_q": log_q_coefficient,
            "coefficient_of_log_q_squared": 0.5 * log_q_coefficient,
            "full_leading_constant": full_leading_constant,
            "asymptotic": (
                f"W(q)={log_q_coefficient:+g}*log(q)+C+O(q^2)"
                if log_q_coefficient
                else "W(q)=C+O(q^2)"
            ),
            "q3_abs_log_effective_action_integrable": True,
            "raw_exp_W_power": log_q_coefficient,
            "raw_q3_exp_W_integrable": log_q_coefficient > -4.0,
            "regression_rows": asymptotic_rows,
        }

    assert comparison_rows["same_generic_stratum"]["coefficient_of_log_q"] == 0.0
    assert comparison_rows["same_enhanced_rank_type"]["coefficient_of_log_q"] == 0.0
    assert comparison_rows["enhanced_over_generic"]["coefficient_of_log_q"] == 9.0
    assert comparison_rows["generic_over_enhanced"]["coefficient_of_log_q"] == -9.0
    assert maximum_last_q_remainder < 1.0e-3

    minimum_kernel_mass = min(
        float(endpoint_data[label][sector]["minimum_kernel_B2_eigenvalue"])
        for label in angles
        for sector in sectors
    )
    assert minimum_kernel_mass > 0.0

    integral_rows = []
    for epsilon in (0.1, 0.03, 0.01):
        integral_rows.append(
            {
                "epsilon": epsilon,
                "integral_q3_abs_log_q": exact_log_integral(epsilon),
                "cross_stratum_9_abs_log_q_contribution": 9.0
                * exact_log_integral(epsilon),
            }
        )

    dependencies = (
        uv_path,
        q0_path,
        ir_path,
        base_path,
        limit_path,
        assembly_path,
        card_path,
        package_path,
    )
    result = {
        "certificate": "GATE761B_FLAT_BFV_LOW_Q_RELATIVE_DETERMINANT",
        "status": "PASS FREE-FLAT K=0 LOW-Q LOG-DETERMINANT INTEGRABILITY; STRATIFIED RESIDUAL SCALAR OPEN",
        "scope": {
            "background": "free and flat",
            "boundary_kinetic_K": 0,
            "object_integrated": "the real one-loop log-determinant W(q) against the four-dimensional radial measure q^3 dq",
            "new_physical_coefficients": 0,
            "observed_data_used": [],
            "not_claimed": [
                "a scalar residual BV/Haar/collective-coordinate pushforward",
                "a joint uniform (q,theta) theorem through enhancement",
                "Wilson-angle continuity or differentiability obtained by exchanging the q integral with a theta limit or derivative",
                "a non-Abelian background Ward identity",
                "radial integrability of the raw exponentiated ratio in both reference orientations",
            ],
        },
        "sector_weights": weights,
        "physical_counts": physical_counts,
        "coexact_single_angle_kernel_corrections": coexact_single_angle_corrections,
        "endpoint_leading_data": endpoint_data,
        "coexact_scalar_dual_checks": dual_rows,
        "comparisons": comparison_rows,
        "minimum_kernel_B2_eigenvalue": minimum_kernel_mass,
        "maximum_q_0p001_remainder_after_leading_asymptotic": maximum_last_q_remainder,
        "infrared_integral_rows": integral_rows,
        "hard_split": {
            "same_nullity_pair_log_determinant": "bounded as q->0",
            "generic_enhanced_log_determinant": "plus or minus 9 log(q) plus a finite constant and O(q^2)",
            "four_dimensional_radial_log_determinant": "pointwise in each fixed angle pair, absolutely integrable at q=0 for both comparison orientations",
            "raw_exponentiated_ratio": "behaves as q^(plus or minus 9); this is reference-orientation dependent and is not the residual measure",
            "stratified_residual_BV_Haar_scalar": "OPEN",
        },
        "dependency_sha256": {path.name: sha256(path) for path in dependencies},
        "script_sha256": sha256(Path(__file__).resolve()),
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
