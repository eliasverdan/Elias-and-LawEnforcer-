#!/usr/bin/env python3
"""Joint chart-free Gate-761A Q=+2/3 and Q=-1/3 response slices.

This is a direct, deliberately narrow reuse of the passed Q=-1 charged-slice
engine.  Both coloured blocks are built from one common Psi_L/Psi_R/Q family
frame and one common lambda_q object.  The module performs no momentum
integration, Wilson-potential minimization or comparison with observed data.
"""

from __future__ import annotations

import copy
import json
import math
from pathlib import Path
import sys
from typing import Any

import numpy as np

import GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE as charged


PROTOCOL_HASH = "4331d83f9e4b81c22ff72981cd0b6382d24fce70390b84615daffbddb517a376"
CARD_HASH = "b73c7d290caca0716c105dff84a49f794f2ce8896d98993a60790a4e56df5c65"
PARENT_ENGINE_HASH = (
    "f16286efeec12cda26ed5024d71b89aba8327c3d733c92c6a58768d0d9f1a8ad"
)
DOMAIN_MAP_HASH = (
    "fa8cf7eab9c7fa7ce97e29f401f1757cf217c19b35a02b79d1c216d8120d7359"
)
VALIDATOR_HASH = (
    "cbd3d4175e1d6462ff900dd421ebdaae2648d38e966db9a151e713482f7efcf4"
)

SECTORS = {
    "Q=+2/3": {"species": "u", "bridge": "lambda_u"},
    "Q=-1/3": {"species": "d", "bridge": "lambda_d"},
}


def load_coloured_configurations(
    card: dict[str, Any],
) -> dict[str, dict[str, Any]]:
    """Build two configurations that alias every common-frame array.

    The Q=-1 implementation names its two high channels ``ell,e`` and its
    long multiplet ``Lm``.  Here those are only API slots: they hold
    ``q,a`` and ``Q`` respectively.  No algebraic convention is changed.
    """

    long_length = float(card["geometry"]["long_length"])
    short_length = float(card["geometry"]["short_length"])
    bulk = card["bulk_fermions"]
    boundary = card["boundary_fermion_kinetics"]
    short_far = boundary["short_far"]
    long_far = boundary["long_far"]
    junction_high = boundary["junction"]["high_nonneutral"]
    junction_long = boundary["junction"]["long_nonneutral"]
    bridges = card["junction_masses"]["charged"]

    def boundary_matrix(block: dict[str, Any]) -> np.ndarray:
        # Card coordinates are coefficient/L, hence R=L Z exactly as in the
        # passed Q=-1 engine.
        return long_length * charged.encoded_matrix(block)

    def mass_matrix(species: str, edge_length: float) -> np.ndarray:
        values = np.asarray(bulk[species]["mass_eigenvalues"], dtype=float)
        return np.diag(values / edge_length).astype(complex)

    common = {
        "short_length": short_length,
        "long_length": long_length,
        "M_Psi_L": mass_matrix("Psi_L", short_length),
        "M_Psi_R": mass_matrix("Psi_R", short_length),
        # Alias Q into the long-multiplet API used by the proven engine.
        "M_Lm": mass_matrix("Q", long_length),
        "Z_short_PsiL": boundary_matrix(short_far["Psi_L"]),
        "Z_short_PsiR": boundary_matrix(short_far["Psi_R"]),
        "Z_long_Lm_2_1": boundary_matrix(long_far["Q_2_1"]),
        "Z_long_Lm_1_2": boundary_matrix(long_far["Q_1_2"]),
        "Z_junction_high_ell": boundary_matrix(junction_high["q"]),
        "Z_junction_long_ell": boundary_matrix(junction_long["q"]),
        # lambda_ell is the first high-row/long-column bridge API slot.
        "lambda_ell": charged.encoded_matrix(bridges["lambda_q"]),
    }

    configurations: dict[str, dict[str, Any]] = {}
    for label, declaration in SECTORS.items():
        species = declaration["species"]
        configuration = dict(common)
        configuration["Z_junction_high_e"] = boundary_matrix(
            junction_high[species]
        )
        configuration["Z_junction_long_e"] = boundary_matrix(
            junction_long[species]
        )
        configuration["lambda_e"] = charged.encoded_matrix(
            bridges[declaration["bridge"]]
        )
        configurations[label] = configuration
    return configurations


def transformed_coloured_configuration(
    configuration: dict[str, Any],
    u_psil: np.ndarray,
    u_psir: np.ndarray,
    u_q: np.ndarray,
    *,
    transform_lambda_q: bool,
) -> dict[str, Any]:
    result = copy.deepcopy(configuration)

    def conjugate(key: str, unitary: np.ndarray) -> None:
        result[key] = unitary.conj().T @ configuration[key] @ unitary

    for key in ("M_Psi_L", "Z_short_PsiL", "Z_junction_high_ell"):
        conjugate(key, u_psil)
    for key in ("M_Psi_R", "Z_short_PsiR", "Z_junction_high_e"):
        conjugate(key, u_psir)
    for key in (
        "M_Lm",
        "Z_long_Lm_2_1",
        "Z_long_Lm_1_2",
        "Z_junction_long_ell",
        "Z_junction_long_e",
    ):
        conjugate(key, u_q)

    if transform_lambda_q:
        result["lambda_ell"] = (
            u_psil.conj().T @ configuration["lambda_ell"] @ u_q
        )
    # The second bridge is lambda_u or lambda_d in the common Psi_R/Q frames.
    result["lambda_e"] = (
        u_psir.conj().T @ configuration["lambda_e"] @ u_q
    )
    return result


def evaluate_sector(configuration: dict[str, Any]) -> dict[str, Any]:
    bare = charged.zero_contacts_and_bridges(configuration)
    anchor_errors: list[float] = []
    anchor_ratios: list[float] = []
    for q_value in charged.ANCHOR_Q:
        for theta in charged.ANCHOR_THETA:
            direct = charged.direct_log_ratio(q_value, theta, bare)
            analytic = charged.analytic_long_log_ratio(q_value, theta, bare)
            anchor_errors.append(abs(direct - analytic))
            anchor_ratios.append(direct)
    maximum_anchor_error = max(anchor_errors)
    sign_reproduced = max(anchor_ratios) <= charged.ANCHOR_TOLERANCE
    anchor_pass = (
        maximum_anchor_error <= charged.ANCHOR_TOLERANCE
        and sign_reproduced
    )

    cap_errors: list[float] = []
    excluded_cap_points: list[dict[str, float]] = []
    for q_value in charged.ANCHOR_Q:
        for theta in charged.ANCHOR_THETA:
            direct = charged.direct_log_determinant(
                q_value, theta, configuration
            )
            factorized, condition = charged.cap_schur_log_determinant(
                q_value, theta, configuration
            )
            if condition > charged.CAP_CONDITION_CEILING:
                excluded_cap_points.append(
                    {"q": q_value, "theta": theta, "condition_D": condition}
                )
            else:
                cap_errors.append(abs(direct - factorized))
    maximum_cap_error = max(cap_errors) if cap_errors else math.inf
    cap_pass = (
        len(cap_errors) >= charged.CAP_MINIMUM_POINTS
        and maximum_cap_error <= charged.CAP_TOLERANCE
    )

    even_errors: list[float] = []
    periodicity_errors: list[float] = []
    for q_value in charged.SYMMETRY_Q:
        for theta in charged.SYMMETRY_THETA:
            reference = charged.direct_log_ratio(q_value, theta, configuration)
            even_errors.append(
                abs(
                    reference
                    - charged.direct_log_ratio(q_value, -theta, configuration)
                )
            )
            periodicity_errors.append(
                abs(
                    reference
                    - charged.direct_log_ratio(
                        q_value, theta + 2.0 * charged.PI, configuration
                    )
                )
            )
    maximum_even_error = max(even_errors)
    maximum_periodicity_error = max(periodicity_errors)
    symmetry_pass = (
        maximum_even_error <= charged.SYMMETRY_TOLERANCE
        and maximum_periodicity_error <= charged.SYMMETRY_TOLERANCE
    )

    ultraviolet_values = {
        str(q_value): charged.direct_log_ratio(
            q_value, charged.UV_THETA, configuration
        )
        for q_value in charged.UV_Q
    }
    q10 = abs(ultraviolet_values["10.0"])
    q12 = abs(ultraviolet_values["12.0"])
    ultraviolet_ratio = q12 / max(q10, np.finfo(float).tiny)
    ultraviolet_pass = (
        q12 <= charged.UV_ABSOLUTE_CEILING
        and q12 <= charged.UV_RATIO_CEILING * q10
    )

    minimum_margin = math.inf
    minimum_margin_point: dict[str, float] | None = None
    for q_value in charged.DOMAIN_Q:
        for theta in charged.DOMAIN_THETA:
            matching, _, _, _, _ = charged.matching_parts(
                q_value, theta, configuration
            )
            singular_values = np.linalg.svd(matching, compute_uv=False)
            margin = float(singular_values[-1] / singular_values[0])
            if margin < minimum_margin:
                minimum_margin = margin
                minimum_margin_point = {"q": q_value, "theta": theta}
    domain_pass = minimum_margin > charged.DOMAIN_MARGIN_FLOOR

    return {
        "bare_anchor": {
            "maximum_absolute_log_ratio_error": maximum_anchor_error,
            "threshold": charged.ANCHOR_TOLERANCE,
            "maximum_nonzero_theta_log_ratio": max(anchor_ratios),
            "theta_zero_sign_reproduced": sign_reproduced,
            "evaluations": len(anchor_errors),
            "pass": anchor_pass,
        },
        "cap_identity": {
            "maximum_absolute_log_determinant_error": maximum_cap_error,
            "threshold": charged.CAP_TOLERANCE,
            "condition_ceiling": charged.CAP_CONDITION_CEILING,
            "included_points": len(cap_errors),
            "minimum_required_points": charged.CAP_MINIMUM_POINTS,
            "excluded_points": excluded_cap_points,
            "pass": cap_pass,
        },
        "wilson_symmetries": {
            "maximum_evenness_error": maximum_even_error,
            "maximum_periodicity_error": maximum_periodicity_error,
            "threshold": charged.SYMMETRY_TOLERANCE,
            "pass": symmetry_pass,
        },
        "ultraviolet_diagnostic": {
            "log_ratios": ultraviolet_values,
            "absolute_q12_ceiling": charged.UV_ABSOLUTE_CEILING,
            "q12_to_q10_ratio_ceiling": charged.UV_RATIO_CEILING,
            "absolute_q12_to_q10_ratio": ultraviolet_ratio,
            "pass": ultraviolet_pass,
        },
        "compact_domain_diagnostic": {
            "minimum_relative_singular_margin": minimum_margin,
            "minimum_point": minimum_margin_point,
            "threshold": charged.DOMAIN_MARGIN_FLOOR,
            "evaluations": len(charged.DOMAIN_Q) * len(charged.DOMAIN_THETA),
            "interval_enclosure": False,
            "pass": domain_pass,
        },
    }


def main() -> None:
    script_path = Path(__file__).resolve()
    audit_dir = script_path.parent
    repo_root = audit_dir.parent
    protocol_path = (
        repo_root / "workplans" / "GATE761A_COLOURED_SLICES_PROTOCOL_v1.md"
    )
    card_path = audit_dir / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
    parent_engine_path = (
        audit_dir / "GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py"
    )
    domain_map_path = (
        audit_dir / "GATE761A_QMINUS1_CLOSED_QUADRATIC_FORM_DOMAIN_MAP.md"
    )
    validator_path = audit_dir / "validate_gate761a_card.py"

    expected_hashes = {
        protocol_path: PROTOCOL_HASH,
        card_path: CARD_HASH,
        parent_engine_path: PARENT_ENGINE_HASH,
        domain_map_path: DOMAIN_MAP_HASH,
        validator_path: VALIDATOR_HASH,
    }
    for path, expected in expected_hashes.items():
        observed = charged.sha256(path)
        if observed != expected:
            raise AssertionError(
                f"frozen dependency changed: {path.name}: {observed} != {expected}"
            )

    with card_path.open("r", encoding="utf-8") as handle:
        card = json.load(handle)
    configurations = load_coloured_configurations(card)
    up = configurations["Q=+2/3"]
    down = configurations["Q=-1/3"]

    # These object-identity checks make accidental per-sector reloads or
    # independent lambda_q orientation changes fail visibly.
    shared_keys = (
        "M_Psi_L",
        "M_Psi_R",
        "M_Lm",
        "Z_short_PsiL",
        "Z_short_PsiR",
        "Z_long_Lm_2_1",
        "Z_long_Lm_1_2",
        "Z_junction_high_ell",
        "Z_junction_long_ell",
        "lambda_ell",
    )
    common_frame_identity = {
        key: up[key] is down[key] for key in shared_keys
    }
    common_frame_pass = all(common_frame_identity.values())

    structural = charged.validate_structural_card(
        sys.executable, validator_path, card_path, repo_root
    )
    sector_results = {
        label: evaluate_sector(configuration)
        for label, configuration in configurations.items()
    }

    # One set of family unitaries acts on both slices.  This is intentionally
    # not two separate covariance tests with independently chosen Q frames.
    rng = np.random.default_rng(charged.BASIS_SEED)
    u_psil = charged.qr_unitary(rng)
    u_psir = charged.qr_unitary(rng)
    u_q = charged.qr_unitary(rng)
    covariance_point = {"q": 0.73, "theta": 1.17}
    covariance: dict[str, dict[str, float | bool]] = {}
    for label, configuration in configurations.items():
        reference = charged.direct_log_ratio(
            covariance_point["q"], covariance_point["theta"], configuration
        )
        transformed = transformed_coloured_configuration(
            configuration,
            u_psil,
            u_psir,
            u_q,
            transform_lambda_q=True,
        )
        transformed_ratio = charged.direct_log_ratio(
            covariance_point["q"], covariance_point["theta"], transformed
        )
        negative = transformed_coloured_configuration(
            configuration,
            u_psil,
            u_psir,
            u_q,
            transform_lambda_q=False,
        )
        negative_ratio = charged.direct_log_ratio(
            covariance_point["q"], covariance_point["theta"], negative
        )
        covariance_error = abs(transformed_ratio - reference)
        negative_change = abs(negative_ratio - reference)
        covariance[label] = {
            "ratio_change": covariance_error,
            "threshold": charged.COVARIANCE_TOLERANCE,
            "negative_control_shared_lambda_q_change": negative_change,
            "negative_control_floor": charged.NEGATIVE_CONTROL_FLOOR,
            "pass": covariance_error <= charged.COVARIANCE_TOLERANCE
            and negative_change >= charged.NEGATIVE_CONTROL_FLOOR,
        }
    covariance_pass = all(item["pass"] for item in covariance.values())

    test_passes = {
        "T1_structural_card": structural["pass"],
        "T2_bare_anchor_and_decoupling": all(
            result["bare_anchor"]["pass"] for result in sector_results.values()
        ),
        "T3_chart_free_cap_identity": all(
            result["cap_identity"]["pass"] for result in sector_results.values()
        ),
        "T4_joint_family_covariance_and_shared_frame": (
            common_frame_pass and covariance_pass
        ),
        "T5_wilson_symmetries": all(
            result["wilson_symmetries"]["pass"]
            for result in sector_results.values()
        ),
        "T6_ultraviolet_diagnostic": all(
            result["ultraviolet_diagnostic"]["pass"]
            for result in sector_results.values()
        ),
        "T7_compact_grid_stability_diagnostic": all(
            result["compact_domain_diagnostic"]["pass"]
            for result in sector_results.values()
        ),
    }
    all_pass = all(test_passes.values())

    payload = {
        "artifacts": {
            "protocol_path": str(protocol_path.relative_to(repo_root)),
            "protocol_sha256": charged.sha256(protocol_path),
            "card_path": str(card_path.relative_to(repo_root)),
            "card_sha256": charged.sha256(card_path),
            "parent_engine_path": str(parent_engine_path.relative_to(repo_root)),
            "parent_engine_sha256": charged.sha256(parent_engine_path),
            "engine_path": str(script_path.relative_to(repo_root)),
            "engine_sha256": charged.sha256(script_path),
        },
        "scope_flags": {
            "potential_integrated": False,
            "minimum_searched": False,
            "observed_data_used": False,
            "full_Card_A_engine": False,
            "Gate_761_reentry_licensed": False,
        },
        "basis_seed": charged.BASIS_SEED,
        "registered_grids": {
            "anchor_q": charged.ANCHOR_Q,
            "anchor_theta": charged.ANCHOR_THETA,
            "cap_q": charged.ANCHOR_Q,
            "cap_theta": charged.ANCHOR_THETA,
            "symmetry_q": charged.SYMMETRY_Q,
            "symmetry_theta": charged.SYMMETRY_THETA,
            "ultraviolet_q": charged.UV_Q,
            "ultraviolet_theta": charged.UV_THETA,
            "domain_q": charged.DOMAIN_Q,
            "domain_theta": charged.DOMAIN_THETA,
        },
        "structural_card": structural,
        "common_family_frame": {
            "shared_array_object_identity": common_frame_identity,
            "shared_lambda_q_slot": "lambda_ell",
            "pass": common_frame_pass,
        },
        "joint_family_covariance": {
            "point": covariance_point,
            "common_unitaries": ["U_PsiL", "U_PsiR", "U_Q"],
            "negative_control": "leave shared lambda_q untransformed in both slices",
            "sectors": covariance,
            "pass": covariance_pass,
        },
        "sectors": sector_results,
        "test_passes": test_passes,
        "all_registered_coloured_slice_tests_pass": all_pass,
        "result": (
            "PASS / TWO-COLOURED-CHART-FREE-SLICES-ONLY"
            if all_pass
            else "FAIL / TWO-COLOURED-CHART-FREE-SLICES"
        ),
    }
    print(json.dumps(payload, indent=2, sort_keys=True))
    if not all_pass:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
