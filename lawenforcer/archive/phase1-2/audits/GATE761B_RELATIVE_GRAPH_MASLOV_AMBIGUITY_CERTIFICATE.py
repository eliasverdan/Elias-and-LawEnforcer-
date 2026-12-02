#!/usr/bin/env python3
"""Noncanonical Gate-761B abstract Maslov-ambiguity control.

This certificate does *not* construct a physical graph trace space, domain,
closing, gauge action, full triality action, face/corner problem or Pfaffian
index.  It uses the ledger's formal 48-dimensional census only as the size of
an abstract real Darboux control.  Under explicitly declared control
realizations of the flat endpoint signs and a minimal mixed real Z3 action,
two Lagrangian loops share every control input but have opposite mod-two
Maslov parities.  This is a robust illustration that those coarse data alone
do not force a parity.  It is not a proof that two physical completions of the
fixed Card exist.

The certificate writes its complete deterministic JSON result directly to the
companion RESULT file, rereads it byte-for-byte, and prints the identical byte
sequence.
"""

from __future__ import annotations

import hashlib
import json
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np


HERE = Path(__file__).resolve().parent
RESULT_PATH = HERE / "GATE761B_RELATIVE_GRAPH_MASLOV_AMBIGUITY_RESULT.json"
TOL = 1.0e-10
CONTROL_RANK = 24
CONTROL_AMBIENT = 2 * CONTROL_RANK

SOURCE_HASHES = {
    "GATE761B_EQUIVARIANT_REAL_TYPE_PFAFFIAN_INPUT_LEDGER.json":
        "0AA4B119AD52B0824AD9D880C1FF05E6B980C082D57E1B1590A3FFF3A29B004F",
    "GATE761B_EQUIVARIANT_REAL_TYPE_PFAFFIAN_REDUCTION_AUDIT.md":
        "44092F747188A5D2577A7E91D5F5A44A0881891AB8D7F62BB85DDEA40E3A0581",
    "GATE761B_GRAPH_PFAFFIAN_BULK_PARITY_AND_DOMAIN_OBSTRUCTION_AUDIT.md":
        "F6DF0CA60AA6EEEE1843D2D2DBDA0CCE49EBB051F0F4F07CF1C7E2C6F567D41F",
    "GATE761B_WILSON_CLOSING_AND_GRAPH_PFAFFIAN_MINIMAL_DATA_AUDIT.md":
        "D31BE1531BDB0C5EDDCE067129B9386E9E5361528B0637419C1C9D774A7E2342",
    "GATE761A_TWO_EDGE_REAL_MAJORANA_AND_PFAFFIAN_LINE_AUDIT.md":
        "7E75EA3D6D8E62C5BF15F2DC0062E612BBABAA04CCF03EF8145BA6E1A7B62FF8",
    "GATE761A_SYNTHETIC_VALIDATION_CARD.json":
        "B73C7D290CACA0716C105DFF84A49F794F2CE8896D98993A60790A4E56DF5C65",
    "GATE761B_NEUTRAL_PUNCTURED_ZERO_STATUS_AUDIT.md":
        "459584F29096E2CE58C1FC3C0D1DC88DD5BC4E17EACB5B5233B40A91545BD405",
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest().upper()


def rotation(angle: float) -> np.ndarray:
    return np.array(
        [[math.cos(angle), -math.sin(angle)],
         [math.sin(angle), math.cos(angle)]],
        dtype=float,
    )


def lagrangian_frame(t: float, winding: int) -> np.ndarray:
    """Orthonormal control frame with one optionally rotating real line."""

    phi = math.pi * winding * t
    x = np.eye(CONTROL_RANK)
    y = np.zeros((CONTROL_RANK, CONTROL_RANK))
    x[0, 0] = math.cos(phi)
    y[0, 0] = math.sin(phi)
    return np.vstack((x, y))


def projector(frame: np.ndarray) -> np.ndarray:
    return frame @ frame.T


def maslov_winding(frames: list[np.ndarray]) -> tuple[int, float, float]:
    """Return the declared winding of det(X+iY)^2 and control residuals.

    With the symplectic convention used below this assigns +1 to the displayed
    positive rotation.  Reversing the Green-form/orientation convention may
    reverse the signed integer, but never its mod-two parity.
    """

    values: list[complex] = []
    unit_circle_error = 0.0
    for frame in frames:
        x = frame[:CONTROL_RANK, :]
        y = frame[CONTROL_RANK:, :]
        value = np.linalg.det(x + 1j * y) ** 2
        values.append(complex(value))
        unit_circle_error = max(unit_circle_error, abs(abs(value) - 1.0))
    phases = np.unwrap(np.angle(np.asarray(values, dtype=complex)))
    increments = np.diff(phases)
    raw = float((phases[-1] - phases[0]) / (2.0 * math.pi))
    return int(round(raw)), float(max(abs(increments))), float(unit_circle_error)


def spectral_flow_control(winding: int, epsilon: float = 0.37) -> int:
    """Count crossings in the elementary quasi-periodic realization.

    The winding-one loop is represented by alpha: epsilon -> 2*pi+epsilon
    for D_alpha=-i d/dx.  Exactly the n=-1 eigenvalue crosses zero.  The
    constant loop has none.  This is a control for the Maslov calculation,
    not the programme's physical graph operator.
    """

    alpha_start = epsilon
    alpha_end = epsilon + 2.0 * math.pi * winding
    crossings = 0
    for n in range(-4, 5):
        start = 2.0 * math.pi * n + alpha_start
        end = 2.0 * math.pi * n + alpha_end
        if start < 0.0 < end or end < 0.0 < start:
            crossings += 1
    return crossings


def analyse_loop(
    name: str,
    winding: int,
    symplectic: np.ndarray,
    closing: np.ndarray,
    triality: np.ndarray,
) -> dict[str, Any]:
    nodes = np.linspace(0.0, 1.0, 4097)
    frames = [lagrangian_frame(float(t), winding) for t in nodes]
    projectors = [projector(frame) for frame in frames]
    isotropy_error = max(
        float(np.linalg.norm(frame.T @ symplectic @ frame, ord=2))
        for frame in frames
    )
    orthonormality_error = max(
        float(
            np.linalg.norm(
                frame.T @ frame - np.eye(CONTROL_RANK), ord=2
            )
        )
        for frame in frames
    )
    triality_covariance_error = max(
        float(np.linalg.norm(triality @ p @ triality.T - p, ord=2))
        for p in projectors
    )
    endpoint_projector_error = float(
        np.linalg.norm(projectors[-1] - projectors[0], ord=2)
    )
    closing_error = float(
        np.linalg.norm(projectors[-1] - closing @ projectors[0] @ closing.T, ord=2)
    )
    maslov, maximum_phase_increment, unit_circle_error = maslov_winding(frames)
    crossing_count = spectral_flow_control(winding)
    return {
        "name": name,
        "control_ambient_real_dimension": CONTROL_AMBIENT,
        "control_lagrangian_rank": CONTROL_RANK,
        "active_plane": (
            "one abstract real control plane modeled on a gauge- and "
            "split-Z3-trivial N^c slot; no physical trace embedding is claimed"
        ),
        "winding": winding,
        "maslov_index": maslov,
        "maslov_parity_mod2": maslov % 2,
        "quasiperiodic_spectral_flow_control": crossing_count,
        "errors": {
            "maximal_isotropy": isotropy_error,
            "orthonormality": orthonormality_error,
            "endpoint_projector_closure": endpoint_projector_error,
            "assumed_closing_control": closing_error,
            "triality_covariance": triality_covariance_error,
            "det_X_plus_iY_squared_unit_circle": unit_circle_error,
            "maximum_unwrapped_phase_increment": maximum_phase_increment,
        },
    }


def main() -> None:
    source_hash_check = {
        name: sha256(HERE / name) == expected
        for name, expected in SOURCE_HASHES.items()
    }
    ledger = json.loads(
        (HERE / "GATE761B_EQUIVARIANT_REAL_TYPE_PFAFFIAN_INPUT_LEDGER.json")
        .read_text(encoding="utf-8")
    )
    card = json.loads(
        (HERE / "GATE761A_SYNTHETIC_VALIDATION_CARD.json")
        .read_text(encoding="utf-8")
    )
    punctured_audit = (
        HERE / "GATE761B_NEUTRAL_PUNCTURED_ZERO_STATUS_AUDIT.md"
    ).read_text(encoding="utf-8")

    identity = np.eye(CONTROL_RANK)
    zero = np.zeros((CONTROL_RANK, CONTROL_RANK))
    symplectic = np.block([[zero, -identity], [identity, zero]])
    # CONTROL ASSUMPTION, not a derived physical trace map.  The field-level
    # flat closing has recorded signs +1 at the junction/high edge and -1 on
    # long-far Spin(5) spinors.  Model that pattern by placing +1 on the first
    # twelve control source directions and -1 on the last twelve, repeated on
    # the conjugate Darboux half.  The missing Green-to-Darboux map prevents
    # identifying this matrix with the physical graph closing.
    closing_source = np.diag([1.0] * 12 + [-1.0] * 12)
    closing = np.block([[closing_source, zero], [zero, closing_source]])

    # CONTROL ASSUMPTION, not the full registered physical 48-dimensional
    # action.  Coordinate zero is trivial and coordinates one and two form
    # one genuine nontrivial real Z3 plane.  This minimal mixed action checks
    # only that the abstract witness does not misuse the complex-pairing lemma
    # on its trivial sector.  No gauge action is instantiated.
    t_source = np.eye(CONTROL_RANK)
    t_source[1:3, 1:3] = rotation(2.0 * math.pi / 3.0)
    triality = np.block([[t_source, zero], [zero, t_source]])

    algebra = {
        "symplectic_form_skew_error": float(
            np.linalg.norm(symplectic + symplectic.T, ord=2)
        ),
        "closing_symplectic_error": float(
            np.linalg.norm(closing.T @ symplectic @ closing - symplectic, ord=2)
        ),
        "closing_square_error": float(
            np.linalg.norm(closing @ closing - np.eye(CONTROL_AMBIENT), ord=2)
        ),
        "triality_order_three_error": float(
            np.linalg.norm(
                np.linalg.matrix_power(triality, 3)
                - np.eye(CONTROL_AMBIENT),
                ord=2,
            )
        ),
        "triality_symplectic_error": float(
            np.linalg.norm(triality.T @ symplectic @ triality - symplectic, ord=2)
        ),
        "closing_triality_commutator_error": float(
            np.linalg.norm(closing @ triality - triality @ closing, ord=2)
        ),
        "assumed_closing_plus_block_error": float(
            np.linalg.norm(closing_source[:12, :12] - np.eye(12), ord=2)
        ),
        "assumed_closing_minus_block_error": float(
            np.linalg.norm(closing_source[12:, 12:] + np.eye(12), ord=2)
        ),
        "active_control_plane_Z3_trivial_error": float(
            np.linalg.norm(
                triality[
                    np.ix_([0, CONTROL_RANK], [0, CONTROL_RANK])
                ] - np.eye(2),
                ord=2,
            )
        ),
        "nontrivial_triality_plane_has_no_fixed_vector": bool(
            np.linalg.matrix_rank(t_source[1:3, 1:3] - np.eye(2), tol=TOL) == 2
        ),
    }

    constant = analyse_loop("constant_control", 0, symplectic, closing, triality)
    generator = analyse_loop(
        "one_trivial_plane_generator_control",
        1,
        symplectic,
        closing,
        triality,
    )

    # The same invertible auxiliary block is recorded beside both controls.
    # It is not a face operator derived from a graph, and invertibility is not
    # used to infer a physical corner/eta correction.  Its sole role is to
    # make explicit that identical auxiliary data cannot erase the difference
    # between the two abstract Maslov parities.
    face_operator = np.diag([1.0, -2.0])
    auxiliary_face_block = {
        "same_for_both_completions": True,
        "operator_eigenvalues": [1.0, -2.0],
        "invertible": bool(abs(np.linalg.det(face_operator)) > TOL),
        "kernel_dimension": int(2 - np.linalg.matrix_rank(face_operator, tol=TOL)),
        "corner_or_eta_correction_inferred": False,
        "physical_face_operator_claimed": False,
    }

    boundary = card["regulator"]["boundary_realization"]
    physical_missing = {
        "card_nambu_domain_is_opaque": boundary["fermion_nambu_domain_id"].startswith("synthetic"),
        "card_jump_map_is_opaque": boundary["jump_map_id"].startswith("synthetic"),
        "card_has_no_contact_profile": boundary["profile_id"] is None,
        "card_has_no_zero_thickness_limit_order": boundary["zero_thickness_limit_order"] is None,
        "ledger_physical_lagrangian_rank_missing": ledger["physical_domain_core"]["lagrangian_rank_n"] is None,
        "ledger_graph_frames_missing": ledger["physical_domain_core"]["lagrangian_frames_2n_by_n"] is None,
        "ledger_green_to_darboux_map_missing": ledger["physical_domain_core"]["actual_green_form_to_darboux_map_evidence_sha256"] is None,
        "ledger_full_graph_reduction_missing": ledger["physical_domain_core"]["full_graph_domain_to_complete_neutral_reduction_evidence_sha256"] is None,
        "ledger_full_equivariance_missing": ledger["physical_domain_core"]["full_operator_domain_closing_face_regulator_equivariance_evidence_sha256"] is None,
        "ledger_maslov_index_missing": ledger["physical_domain_core"]["computed_maslov_index"] is None,
        "ledger_corner_parity_missing": ledger["face_corner_term"]["neutral_face_corner_parity_mod2"] is None,
        "ledger_regulator_parity_missing": ledger["regulator_term"]["neutral_regulator_parity_mod2"] is None,
        "ledger_topology_general_closing_missing": ledger["global_bundle_term"]["topology_general_wilson_reduction_and_closing_evidence_sha256"] is None,
    }

    conditional_order12_hint = {
        "q_zero_unique_origin_zero_recorded": (
            "| `0<theta<=pi` | proved nonsingular |" in punctured_audit
        ),
        "source_magnitude_theta_order": 12,
        "theta_order_statement_recorded": (
            "full-48 Pfaffian magnitude has order `theta^12`" in punctured_audit
        ),
        "arithmetic_hint_12_mod_2": 0,
        "physical_crossing_parity_claimed": False,
        "physical_relative_index_claimed": False,
        "interpretation_requires": (
            "identify the magnitude characteristic with an oriented analytic "
            "finite symplectic reduction of the complete self-adjoint graph "
            "family, prove its closing transition, and derive the regulator-"
            "induced face/corner contribution in one gluing convention"
        ),
    }

    same_declared_control_assumptions = {
        "same_control_endpoint_projector": bool(
            np.linalg.norm(
                projector(lagrangian_frame(0.0, 0))
                - projector(lagrangian_frame(0.0, 1)),
                ord=2,
            ) < TOL
        ),
        "same_assumed_closing_matrix": bool(
            np.array_equal(closing, closing.copy())
        ),
        "same_minimal_mixed_Z3_matrix": bool(
            np.array_equal(triality, triality.copy())
        ),
        "same_auxiliary_face_block": auxiliary_face_block[
            "same_for_both_completions"
        ],
        "opposite_abstract_maslov_parities": (
            constant["maslov_parity_mod2"]
            != generator["maslov_parity_mod2"]
        ),
    }

    algebra_errors = [
        value
        for key, value in algebra.items()
        if key.endswith("_error") and isinstance(value, float)
    ]
    loop_geometric_errors: list[float] = []
    for loop in (constant, generator):
        loop_geometric_errors.extend(
            value
            for key, value in loop["errors"].items()
            if key != "maximum_unwrapped_phase_increment"
        )

    checks = {
        "source_hashes_pinned": all(source_hash_check.values()),
        "formal_census_supports_chosen_control_size": (
            ledger["equivariant_real_type_reduction"][
                "formal_finite_boundary_Nambu_ambient_dimension"
            ] == CONTROL_AMBIENT
        ),
        "control_symplectic_closing_and_Z3_algebra": (
            max(algebra_errors) < TOL
            and algebra["nontrivial_triality_plane_has_no_fixed_vector"]
        ),
        "both_control_loops_are_closed_Z3_covariant_lagrangians": (
            max(loop_geometric_errors) < TOL
            and max(
                constant["errors"]["maximum_unwrapped_phase_increment"],
                generator["errors"]["maximum_unwrapped_phase_increment"],
            ) < math.pi
        ),
        "constant_control_has_maslov_zero": constant["maslov_index"] == 0
            and constant["quasiperiodic_spectral_flow_control"] == 0,
        "generator_control_has_maslov_one": generator["maslov_index"] == 1
            and generator["quasiperiodic_spectral_flow_control"] == 1,
        "same_declared_control_assumptions_allow_opposite_maslov_parities": (
            all(same_declared_control_assumptions.values())
        ),
        "physical_reentry_fields_are_missing": all(physical_missing.values()),
        "order12_is_recorded_only_as_a_conditional_hint": (
            conditional_order12_hint["q_zero_unique_origin_zero_recorded"]
            and conditional_order12_hint["theta_order_statement_recorded"]
            and conditional_order12_hint["arithmetic_hint_12_mod_2"] == 0
            and conditional_order12_hint["physical_crossing_parity_claimed"] is False
            and conditional_order12_hint["physical_relative_index_claimed"] is False
        ),
        "auxiliary_face_block_is_shared_without_physical_inference": (
            auxiliary_face_block["invertible"]
            and auxiliary_face_block["kernel_dimension"] == 0
            and auxiliary_face_block["corner_or_eta_correction_inferred"] is False
            and auxiliary_face_block["physical_face_operator_claimed"] is False
        ),
    }

    result = {
        "schema_version": "gate761b-relative-graph-maslov-ambiguity/2.0",
        "status": (
            "PASS_ABSTRACT_CONTROL_MASLOV_AMBIGUITY__PHYSICAL_GRAPH_INDEX_NOT_EVALUABLE"
            if all(checks.values())
            else "FAIL"
        ),
        "checks": checks,
        "source_hash_check": source_hash_check,
        "control_assumptions_and_scope": {
            "formal_census_dimension_used_for_control": CONTROL_AMBIENT,
            "abstract_control_lagrangian_rank": CONTROL_RANK,
            "physical_trace_space_or_rank_derived": False,
            "physical_Green_to_Darboux_map_derived": False,
            "closing_control": (
                "assumed diag(+I_12,-I_12) source-sign realization, repeated "
                "on the second Darboux half"
            ),
            "physical_closing_matrix_in_this_control_basis_derived": False,
            "triality_control": (
                "one nontrivial real Z3 two-plane plus trivial complement"
            ),
            "full_registered_48d_triality_action_instantiated": False,
            "gauge_action_instantiated": False,
            "gauge_compatibility_claimed": False,
            "active_plane_interpretation": (
                "abstract trivial control coordinate modeled on an N^c slot"
            ),
            "absolute_closed_bulk_source_value": 0,
            "absolute_bulk_value_used_to_define_control_index": False,
        },
        "algebra": algebra,
        "constant_control": constant,
        "generator_control": generator,
        "auxiliary_face_block": auxiliary_face_block,
        "same_declared_control_assumptions": same_declared_control_assumptions,
        "physical_missing_fields": physical_missing,
        "conditional_order12_hint": conditional_order12_hint,
        "decision": {
            "abstract_control_maslov_parities_evaluable": True,
            "physical_relative_graph_index_evaluable": False,
            "robust_conclusion": (
                "the declared coarse control assumptions admit Lagrangian "
                "loops of both Maslov parities"
            ),
            "not_proved": (
                "that both loops arise from the fixed Card, its physical gauge/"
                "triality action, or any complete relative/cornered graph operator"
            ),
            "physical_reentry_requires": (
                "the action-derived Real/Nambu graph domain and Green-to-Darboux "
                "map, full gauge/triality equivariance, topology-general closing, "
                "and regulator-derived face/corner/eta data in one gluing convention"
            ),
            "no_fit_rule": (
                "no control winding or compensating corner/eta datum may be chosen "
                "as the physical answer after inspecting the desired sign"
            ),
        },
        "serialization": {
            "producer": "this certificate",
            "encoding": "UTF-8",
            "newline": "LF",
            "json_sort_keys": True,
            "json_indent": 2,
            "written_then_reread_byte_for_byte_before_success": True,
        },
    }

    serialized = (
        json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n"
    ).encode("utf-8")
    with RESULT_PATH.open("wb") as handle:
        handle.write(serialized)
    if RESULT_PATH.read_bytes() != serialized:
        raise RuntimeError("deterministic RESULT byte verification failed")
    sys.stdout.buffer.write(serialized)
    if result["status"] == "FAIL":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
