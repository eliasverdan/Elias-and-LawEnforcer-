#!/usr/bin/env python3
"""Conditional Gate-761B equivariant Pfaffian-reduction certificate.

This program certifies a finite-dimensional representation-type lemma and
audits an unfilled input ledger.  It does not certify the physical graph
Pfaffian sign.  Complex, nontrivial-real-Z3 and quaternionic crossing kernels
have even real dimension only when the complete operator, domain, closing,
face/corner data and regulator preserve the relevant structure.  The frozen
records establish only a representation-level split-Z3 lift, not that
operator-level hypothesis.

The twelve-source/twenty-four-Weyl/48-dimensional neutral object used below is
a formal boundary-Nambu census and a conservative coverage requirement.  It
is not a constructed unique physical kernel and is not one trivial-Z3 real
isotypic block.  The exact invariant is the relative graph mod-two index.
The displayed mu+kappa+r split is usable only after one gluing convention
proves that its terms are exhaustive and non-overlapping.
"""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
from typing import Any

import numpy as np


HERE = Path(__file__).resolve().parent
WORKSPACE_ROOT = HERE.parent.resolve()
CARD_PATH = HERE / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
LEDGER_PATH = HERE / "GATE761B_EQUIVARIANT_REAL_TYPE_PFAFFIAN_INPUT_LEDGER.json"
FAITHFUL_AUDIT_PATH = (
    HERE / "GATE761B_FAITHFUL_JOINT_QUOTIENT_SPLITTING_AND_ETA_REDUCTION_AUDIT.md"
)
QZERO_AUDIT_PATH = HERE / "GATE761A_QZERO_NEUTRAL_NAMBU_RESPONSE_DERIVATION.md"
TOL = 1.0e-10


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest().upper()


def projector(frame: np.ndarray) -> np.ndarray:
    return frame @ frame.T


def lagrangian_frame(phi: float, rank: int) -> np.ndarray:
    """Return F=(cos(phi) I, sin(phi) I)^T in real dimension 2*rank."""

    identity = np.eye(rank)
    return np.vstack((math.cos(phi) * identity, math.sin(phi) * identity))


def maslov_from_closed_frames(frames: list[np.ndarray]) -> dict[str, Any]:
    """Compute the Maslov winding of closed orthonormal Darboux frames.

    For F=(X,Y)^T, det(X+iY)^2 is independent of the O(n) frame choice.
    A physical use additionally needs every evidence item required by the
    companion ledger; this numerical routine alone supplies no such proof.
    """

    if len(frames) < 3:
        raise ValueError("at least three frames are required")
    ambient, rank = frames[0].shape
    if ambient != 2 * rank:
        raise ValueError("frames must have shape (2n,n)")
    symplectic = np.block(
        [
            [np.zeros((rank, rank)), -np.eye(rank)],
            [np.eye(rank), np.zeros((rank, rank))],
        ]
    )
    orthonormal_errors: list[float] = []
    lagrangian_errors: list[float] = []
    phases: list[float] = []
    for frame in frames:
        if frame.shape != (ambient, rank):
            raise ValueError("inconsistent frame shape")
        orthonormal_errors.append(
            float(np.linalg.norm(frame.T @ frame - np.eye(rank), ord=2))
        )
        lagrangian_errors.append(
            float(np.linalg.norm(frame.T @ symplectic @ frame, ord=2))
        )
        x_part = frame[:rank, :]
        y_part = frame[rank:, :]
        squared_determinant = np.linalg.det(x_part + 1j * y_part) ** 2
        phases.append(float(np.angle(squared_determinant)))

    increments: list[float] = []
    for left, right in zip(phases, phases[1:]):
        step = right - left
        while step <= -math.pi:
            step += 2.0 * math.pi
        while step > math.pi:
            step -= 2.0 * math.pi
        increments.append(step)
    total = float(sum(increments))
    winding = int(round(total / (2.0 * math.pi)))
    endpoint_error = float(
        np.linalg.norm(projector(frames[-1]) - projector(frames[0]), ord=2)
    )
    maximum_increment = max(abs(value) for value in increments)
    passed = (
        max(orthonormal_errors) < TOL
        and max(lagrangian_errors) < TOL
        and endpoint_error < TOL
        and maximum_increment < math.pi - 1.0e-6
        and abs(total / (2.0 * math.pi) - winding) < TOL
    )
    return {
        "rank": rank,
        "winding": winding,
        "parity": winding % 2,
        "maximum_orthonormal_error": max(orthonormal_errors),
        "maximum_lagrangian_error": max(lagrangian_errors),
        "endpoint_projector_error": endpoint_error,
        "maximum_absolute_principal_phase_increment": maximum_increment,
        "pass": passed,
    }


def is_sha256(value: Any) -> bool:
    if not isinstance(value, str) or len(value) != 64:
        return False
    try:
        int(value, 16)
    except ValueError:
        return False
    return True


def validate_evidence_manifest(payload: Any) -> tuple[bool, set[str], list[dict[str, Any]]]:
    """Verify that every declared evidence hash names an existing local file."""

    if not isinstance(payload, list) or not payload:
        return False, set(), []
    verified_hashes: set[str] = set()
    details: list[dict[str, Any]] = []
    all_valid = True
    for entry in payload:
        valid = isinstance(entry, dict)
        relative = entry.get("path") if valid else None
        expected = entry.get("sha256") if valid else None
        role = entry.get("semantic_role") if valid else None
        valid = (
            valid
            and isinstance(relative, str)
            and bool(relative)
            and not Path(relative).is_absolute()
            and is_sha256(expected)
            and isinstance(role, str)
            and bool(role)
        )
        resolved: Path | None = None
        actual: str | None = None
        if valid:
            resolved = (WORKSPACE_ROOT / relative).resolve()
            valid = resolved == WORKSPACE_ROOT or WORKSPACE_ROOT in resolved.parents
        if valid and resolved is not None:
            valid = resolved.is_file()
        if valid and resolved is not None:
            actual = sha256(resolved)
            valid = actual == str(expected).upper()
        if valid:
            verified_hashes.add(str(expected).upper())
        all_valid = all_valid and bool(valid)
        details.append(
            {
                "path": relative,
                "semantic_role": role,
                "declared_sha256": expected,
                "actual_sha256": actual,
                "pass": bool(valid),
            }
        )
    return all_valid, verified_hashes, details


def hash_fields_resolve(
    data: dict[str, Any], fields: tuple[str, ...], verified_hashes: set[str]
) -> bool:
    return all(
        is_sha256(data.get(field))
        and str(data[field]).upper() in verified_hashes
        for field in fields
    )


def validate_generator_phases(
    generators: Any, phase_payload: Any
) -> tuple[bool, bool | None, dict[str, float | None]]:
    """Validate explicit [real,imaginary] phases; never trust a summary bit."""

    if (
        not isinstance(generators, list)
        or not generators
        or not all(isinstance(item, str) and item for item in generators)
        or not isinstance(phase_payload, list)
        or len(phase_payload) != len(generators)
    ):
        return False, None, {"maximum_unit_circle_error": None, "maximum_error_from_one": None}

    unit_errors: list[float] = []
    one_errors: list[float] = []
    for generator, item in zip(generators, phase_payload):
        if not isinstance(item, dict) or item.get("generator") != generator:
            return False, None, {"maximum_unit_circle_error": None, "maximum_error_from_one": None}
        real = item.get("real")
        imaginary = item.get("imaginary")
        if (
            isinstance(real, bool)
            or isinstance(imaginary, bool)
            or not isinstance(real, (int, float))
            or not isinstance(imaginary, (int, float))
            or not math.isfinite(float(real))
            or not math.isfinite(float(imaginary))
        ):
            return False, None, {"maximum_unit_circle_error": None, "maximum_error_from_one": None}
        phase = complex(float(real), float(imaginary))
        unit_errors.append(abs(abs(phase) - 1.0))
        one_errors.append(abs(phase - 1.0))

    maximum_unit_error = max(unit_errors)
    maximum_one_error = max(one_errors)
    evaluable = maximum_unit_error < TOL
    return (
        evaluable,
        maximum_one_error < TOL if evaluable else None,
        {
            "maximum_unit_circle_error": maximum_unit_error,
            "maximum_error_from_one": maximum_one_error,
        },
    )


def all_reentry_fields_are_null(ledger: dict[str, Any]) -> bool:
    domain = ledger["physical_domain_core"]
    corner = ledger["face_corner_term"]
    regulator = ledger["regulator_term"]
    global_bundle = ledger["global_bundle_term"]
    complex_phase = ledger["complex_triality_phase_term"]
    fields = [
        ledger.get("verified_evidence_manifest"),
        *(
            domain.get(name)
            for name in (
                "finite_reduction_kind",
                "lagrangian_rank_n",
                "theta_nodes",
                "lagrangian_frames_2n_by_n",
                "endpoint_projectors_close_in_this_trivialization",
                "phase_increment_bound_strictly_below_pi",
                "actual_green_form_to_darboux_map_evidence_sha256",
                "full_graph_domain_to_complete_neutral_reduction_evidence_sha256",
                "complete_48_dimensional_neutral_Nambu_ambient_coverage_evidence_sha256",
                "maximal_isotropy_and_fredholm_evidence_sha256",
                "three_term_gluing_and_no_double_counting_evidence_sha256",
                "full_operator_domain_closing_face_regulator_equivariance_evidence_sha256",
                "neutral_Z3_isotypic_projectors_along_Wilson_path_evidence_sha256",
                "computed_maslov_index",
            )
        ),
        *(
            corner.get(name)
            for name in (
                "product_collar_and_face_operator_evidence_sha256",
                "regulator_induced_taming_or_kernel_lagrangian_evidence_sha256",
                "neutral_face_corner_parity_mod2",
            )
        ),
        *(
            regulator.get(name)
            for name in (
                "gauge_real_triality_covariant_regulator_manifest_sha256",
                "representations_and_multiplicities",
                "zero_thickness_limit_and_parallel_transport_evidence_sha256",
                "neutral_regulator_parity_mod2",
                "faithful_quotient_eta_cs_quantization_class",
            )
        ),
        *(
            global_bundle.get(name)
            for name in (
                "topology_general_wilson_reduction_and_closing_evidence_sha256",
                "relative_graph_mapping_torus_generators",
            )
        ),
        complex_phase.get("regulator_derived_generator_phases_re_im"),
        complex_phase.get("all_generator_phases_equal_one_derived"),
    ]
    return all(value is None for value in fields)


def physical_evaluation(ledger: dict[str, Any]) -> dict[str, Any]:
    """Evaluate supplied data conservatively; current ledger intentionally has none."""

    domain = ledger["physical_domain_core"]
    corner = ledger["face_corner_term"]
    regulator = ledger["regulator_term"]
    global_bundle = ledger["global_bundle_term"]
    complex_phase = ledger["complex_triality_phase_term"]

    manifest_ok, verified_hashes, manifest_details = validate_evidence_manifest(
        ledger.get("verified_evidence_manifest")
    )
    required_domain_hashes = (
        "actual_green_form_to_darboux_map_evidence_sha256",
        "full_graph_domain_to_complete_neutral_reduction_evidence_sha256",
        "complete_48_dimensional_neutral_Nambu_ambient_coverage_evidence_sha256",
        "maximal_isotropy_and_fredholm_evidence_sha256",
        "three_term_gluing_and_no_double_counting_evidence_sha256",
    )
    required_corner_hashes = (
        "product_collar_and_face_operator_evidence_sha256",
        "regulator_induced_taming_or_kernel_lagrangian_evidence_sha256",
    )
    required_regulator_hashes = (
        "gauge_real_triality_covariant_regulator_manifest_sha256",
        "zero_thickness_limit_and_parallel_transport_evidence_sha256",
    )

    frame_payload = domain.get("lagrangian_frames_2n_by_n")
    declared_rank = domain.get("lagrangian_rank_n")
    frames_available = isinstance(frame_payload, list) and len(frame_payload) >= 3
    maslov: dict[str, Any] | None = None
    maslov_error: str | None = None
    frame_shape_is_physical = False
    if frames_available:
        try:
            frames = [np.asarray(frame, dtype=float) for frame in frame_payload]
            maslov = maslov_from_closed_frames(frames)
            frame_shape_is_physical = (
                isinstance(declared_rank, int)
                and not isinstance(declared_rank, bool)
                and declared_rank > 0
                and all(
                    frame.shape == (2 * declared_rank, declared_rank)
                    for frame in frames
                )
            )
        except (TypeError, ValueError, np.linalg.LinAlgError) as exc:
            maslov_error = str(exc)

    theta_nodes = domain.get("theta_nodes")
    theta_mesh_is_closed = False
    if isinstance(theta_nodes, list) and frames_available and len(theta_nodes) == len(frame_payload):
        try:
            numeric_nodes = [float(value) for value in theta_nodes]
            theta_mesh_is_closed = (
                len(numeric_nodes) >= 3
                and all(math.isfinite(value) for value in numeric_nodes)
                and abs(numeric_nodes[0]) < TOL
                and abs(numeric_nodes[-1] - 2.0 * math.pi) < TOL
                and all(
                    right > left
                    for left, right in zip(numeric_nodes, numeric_nodes[1:])
                )
            )
        except (TypeError, ValueError):
            theta_mesh_is_closed = False

    declared_maslov = domain.get("computed_maslov_index")
    declared_maslov_matches = (
        maslov is not None
        and isinstance(declared_maslov, int)
        and not isinstance(declared_maslov, bool)
        and declared_maslov == maslov["winding"]
    )
    structural_inputs_complete = (
        manifest_ok
        and frames_available
        and frame_shape_is_physical
        and theta_mesh_is_closed
        and isinstance(domain.get("finite_reduction_kind"), str)
        and bool(domain.get("finite_reduction_kind"))
        and maslov is not None
        and bool(maslov["pass"])
        and declared_maslov_matches
        and domain.get("endpoint_projectors_close_in_this_trivialization") is True
        and domain.get("phase_increment_bound_strictly_below_pi") is True
        and hash_fields_resolve(domain, required_domain_hashes, verified_hashes)
        and hash_fields_resolve(corner, required_corner_hashes, verified_hashes)
        and hash_fields_resolve(regulator, required_regulator_hashes, verified_hashes)
        and hash_fields_resolve(
            global_bundle,
            ("topology_general_wilson_reduction_and_closing_evidence_sha256",),
            verified_hashes,
        )
        and isinstance(corner.get("neutral_face_corner_parity_mod2"), int)
        and not isinstance(corner.get("neutral_face_corner_parity_mod2"), bool)
        and corner["neutral_face_corner_parity_mod2"] in (0, 1)
        and isinstance(regulator.get("neutral_regulator_parity_mod2"), int)
        and not isinstance(regulator.get("neutral_regulator_parity_mod2"), bool)
        and regulator["neutral_regulator_parity_mod2"] in (0, 1)
        and isinstance(regulator.get("representations_and_multiplicities"), list)
        and len(regulator["representations_and_multiplicities"]) > 0
    )

    conditional_parity: int | None = None
    if structural_inputs_complete and maslov is not None:
        conditional_parity = (
            int(maslov["winding"])
            + int(corner["neutral_face_corner_parity_mod2"])
            + int(regulator["neutral_regulator_parity_mod2"])
        ) % 2

    equivariance_evidence_complete = (
        manifest_ok
        and hash_fields_resolve(
            domain,
            ("full_operator_domain_closing_face_regulator_equivariance_evidence_sha256",),
            verified_hashes,
        )
    )
    neutral_isotypic_excision_licensed = (
        equivariance_evidence_complete
        and hash_fields_resolve(
            domain,
            ("neutral_Z3_isotypic_projectors_along_Wilson_path_evidence_sha256",),
            verified_hashes,
        )
    )

    phases_evaluable, phases_all_one, phase_errors = validate_generator_phases(
        global_bundle.get("relative_graph_mapping_torus_generators"),
        complex_phase.get("regulator_derived_generator_phases_re_im"),
    )
    complex_eta_cs_evaluable = (
        manifest_ok
        and phases_evaluable
        and isinstance(regulator.get("faithful_quotient_eta_cs_quantization_class"), str)
        and bool(regulator.get("faithful_quotient_eta_cs_quantization_class"))
        and hash_fields_resolve(regulator, required_regulator_hashes, verified_hashes)
        and hash_fields_resolve(
            global_bundle,
            ("topology_general_wilson_reduction_and_closing_evidence_sha256",),
            verified_hashes,
        )
    )
    full_triality_pass = (
        conditional_parity == 0
        and equivariance_evidence_complete
        and complex_eta_cs_evaluable
        and phases_all_one is True
    ) if conditional_parity is not None else None

    return {
        "all_reentry_fields_null": all_reentry_fields_are_null(ledger),
        "evidence_manifest_verified": manifest_ok,
        "evidence_manifest_details": manifest_details,
        "frame_shape_matches_declared_2n_by_n": frame_shape_is_physical,
        "theta_mesh_is_closed_0_to_2pi": theta_mesh_is_closed,
        "declared_maslov_matches_computation": declared_maslov_matches,
        "maslov": maslov,
        "maslov_error": maslov_error,
        "three_term_structural_inputs_complete": structural_inputs_complete,
        "conditional_three_term_parity": conditional_parity,
        "conditional_three_term_holonomy": (
            None if conditional_parity is None else (1 if conditional_parity == 0 else -1)
        ),
        "operator_level_equivariance_evidence_complete": equivariance_evidence_complete,
        "neutral_Z3_isotypic_excision_licensed": neutral_isotypic_excision_licensed,
        "complex_eta_cs_evaluable": complex_eta_cs_evaluable,
        "complex_phase_errors": phase_errors,
        "all_generator_phases_equal_one_derived": (
            phases_all_one if complex_eta_cs_evaluable else None
        ),
        "full_triality_pass": full_triality_pass,
    }


def main() -> None:
    card = json.loads(CARD_PATH.read_text(encoding="utf-8"))
    ledger = json.loads(LEDGER_PATH.read_text(encoding="utf-8"))
    faithful_audit = FAITHFUL_AUDIT_PATH.read_text(encoding="utf-8")
    qzero_audit = QZERO_AUDIT_PATH.read_text(encoding="utf-8")

    expected_hashes = ledger["frozen_sources"]
    source_hashes = {name: sha256(HERE / name) for name in expected_hashes}
    source_hash_checks = {
        name: source_hashes[name] == expected.upper()
        for name, expected in expected_hashes.items()
    }

    reduction = ledger["equivariant_real_type_reduction"]
    neutral_channels = reduction["conservative_unresolved_neutral_source_channels"]
    ledger_majorana_channels = reduction["local_Majorana_subblock_channels"]
    card_majorana_channels = card["junction_masses"]["neutral_basis"]
    kinetic_majorana_channels = card["boundary_fermion_kinetics"]["junction"][
        "neutral_basis"
    ]

    # The nontrivial real Z3 irrep is a real two-plane.  The polynomial
    # T^2+T+1=0 holds only after restricting away from the invariant summand.
    angle = 2.0 * math.pi / 3.0
    rotation = np.array(
        [
            [math.cos(angle), -math.sin(angle)],
            [math.sin(angle), math.cos(angle)],
        ]
    )
    complex_structure = (2.0 * rotation + np.eye(2)) / math.sqrt(3.0)
    z3_errors = {
        "order_three": float(
            np.linalg.norm(np.linalg.matrix_power(rotation, 3) - np.eye(2))
        ),
        "cyclotomic_on_nontrivial_summand": float(
            np.linalg.norm(rotation @ rotation + rotation + np.eye(2))
        ),
        "complex_structure_square": float(
            np.linalg.norm(complex_structure @ complex_structure + np.eye(2))
        ),
        "commutes": float(
            np.linalg.norm(rotation @ complex_structure - complex_structure @ rotation)
        ),
    }

    # Abstract controls: odd real crossing, complex pair, and quaternionic copy.
    nodes = np.linspace(0.0, math.pi, 513)
    one_real_plane = maslov_from_closed_frames(
        [lagrangian_frame(float(phi), 1) for phi in nodes]
    )
    one_complex_copy = maslov_from_closed_frames(
        [lagrangian_frame(float(phi), 2) for phi in nodes]
    )
    identity2 = np.eye(2)
    zero2 = np.zeros((2, 2))
    quaternion_j = np.block([[zero2, -identity2], [identity2, zero2]])
    rotation2 = np.array([[0.0, -1.0], [1.0, 0.0]])
    quaternion_k = np.block([[rotation2, zero2], [zero2, -rotation2]])
    quaternion_errors = {
        "J_square": float(np.linalg.norm(quaternion_j @ quaternion_j + np.eye(4))),
        "K_square": float(np.linalg.norm(quaternion_k @ quaternion_k + np.eye(4))),
        "anticommutator": float(
            np.linalg.norm(quaternion_j @ quaternion_k + quaternion_k @ quaternion_j)
        ),
    }
    one_quaternionic_copy = maslov_from_closed_frames(
        [lagrangian_frame(float(phi), 4) for phi in nodes]
    )

    physical = physical_evaluation(ledger)
    known = ledger["known_terms"]
    formula = ledger["decision_formula"]
    known_checks = {
        "frozen_source_hashes": all(source_hash_checks.values()),
        "card_and_ledger_Majorana_subblock_bases_match": (
            card_majorana_channels
            == ledger_majorana_channels
            == kinetic_majorana_channels
        ),
        "formal_complete_neutral_census_recorded": (
            len(neutral_channels) == 12
            and len(set(neutral_channels)) == 12
            and set(ledger_majorana_channels).issubset(set(neutral_channels))
            and reduction["connected_source_count_before_spin_and_Nambu"] == 12
            and reduction["weyl_component_count_before_Nambu"] == 24
            and reduction["formal_finite_boundary_Nambu_ambient_dimension"] == 48
            and "twelve family/species amplitudes" in qzero_audit
            and "`48 x 48` finite boundary Nambu" in qzero_audit
        ),
        "six_channel_Majorana_block_is_strictly_smaller_than_neutral_census": (
            len(ledger_majorana_channels) == 6
            and len(neutral_channels) == 2 * len(ledger_majorana_channels)
        ),
        "frozen_split_Z3_table_has_mixed_neutral_field_types": (
            "| `L` | -3 | 0 | 1 |" in faithful_audit
            and "| `N^c` | 0 | 0 | 0 |" in faithful_audit
        ),
        "frozen_source_explicitly_leaves_operator_equivariance_open": (
            'Here "compatible" is deliberately representation-level' in faithful_audit
            and "It is not yet a" in faithful_audit
            and "common self-adjoint graph domain are equivariant" in faithful_audit
        ),
        "ledger_does_not_claim_physical_isotypic_excision": (
            reduction["operator_level_application_status"].startswith("NOT_PROVED")
            and "no internal Z3 isotypic excision is licensed"
            in reduction["candidate_core_status"]
        ),
        "nontrivial_Z3_abstract_summand_supplies_complex_structure": (
            max(z3_errors.values()) < TOL
        ),
        "one_real_trace_plane_can_have_odd_parity": (
            one_real_plane["pass"] and one_real_plane["parity"] == 1
        ),
        "one_complex_type_copy_has_even_parity": (
            one_complex_copy["pass"] and one_complex_copy["parity"] == 0
        ),
        "one_quaternionic_copy_has_even_parity": (
            max(quaternion_errors.values()) < TOL
            and one_quaternionic_copy["pass"]
            and one_quaternionic_copy["parity"] == 0
        ),
        "absolute_closed_bulk_term_is_zero": (
            known["absolute_closed_bulk_mod2_index"] == 0
        ),
        "localized_continuous_anomaly_vector_is_zero": (
            known["localized_continuous_anomaly_vector"]
            == "zero_at_each_fixed_face"
        ),
        "only_continuous_anomaly_cancelling_fixed_face_inflow_is_not_required": (
            known[
                "continuous_fixed_face_anomaly_cancelling_Chern_Simons_inflow_required"
            ]
            is False
        ),
        "regulator_eta_CS_representative_remains_uncomputed": (
            known["regulator_selected_eta_Chern_Simons_representative"] is None
        ),
        "exact_and_conditional_formulas_are_distinguished": (
            formula["exact_invariant_statement"]
            == "<w1(Pf),[S1]>=ind2(complete relative graph family)"
            and "conditional_three_term_bookkeeping" in formula
            and "do not overlap or double count" in formula["bookkeeping_conditions"]
        ),
        "all_physical_reentry_fields_are_null": physical["all_reentry_fields_null"],
        "physical_equivariance_and_isotypic_excision_are_not_evaluable": (
            physical["operator_level_equivariance_evidence_complete"] is False
            and physical["neutral_Z3_isotypic_excision_licensed"] is False
        ),
    }

    if not all(known_checks.values()):
        status = "FAIL"
    elif physical["three_term_structural_inputs_complete"]:
        status = (
            "PASS_CONDITIONAL_LEDGER__PHYSICAL_INPUTS_PRESENT_"
            "INDEPENDENT_REVIEW_REQUIRED"
        )
    else:
        status = "PASS_CONDITIONAL_PAIRING_LEDGER__PHYSICAL_SIGN_NOT_EVALUABLE"

    result = {
        "status": status,
        "known_checks": known_checks,
        "source_hash_checks": source_hash_checks,
        "abstract_pairing_lemma": {
            "hypothesis": (
                "complete operator/domain/closing/face/regulator equivariance "
                "under a preserved complex or quaternionic structure"
            ),
            "complex_or_nontrivial_real_Z3_crossing_parity": 0,
            "quaternionic_crossing_parity": 0,
            "application_to_current_physical_graph": "NOT_EVALUABLE",
        },
        "registered_neutral_split_Z3_status": (
            "MIXED_FIELD_TYPES; NO OPERATOR-LEVEL ISOTYPIC EXCISION LICENSED"
        ),
        "z3_complex_structure_errors": z3_errors,
        "finite_dimensional_witnesses": {
            "one_real_trace_plane": one_real_plane,
            "one_complex_type_copy_as_two_real_planes": one_complex_copy,
            "one_quaternionic_type_copy_as_four_real_planes": one_quaternionic_copy,
            "quaternionic_structure_errors": quaternion_errors,
        },
        "conservative_unresolved_core": {
            "channels": neutral_channels,
            "source_count": 12,
            "weyl_component_count": 24,
            "formal_boundary_Nambu_ambient_dimension": 48,
            "warning": (
                "formal census/coverage target, not a constructed unique physical "
                "kernel and not a proved real isotypic block"
            ),
        },
        "index_ledger": {
            "exact_statement": "<w1(Pf),[S1]>=ind2(complete relative graph family)",
            "known_absolute_closed_bulk_term": 0,
            "conditional_formula": (
                "<w1(Pf),[S1]>=(mu_neutral+kappa_neutral+r_neutral) mod 2"
            ),
            "condition": (
                "one proved gluing/regulator convention must define exhaustive, "
                "non-overlapping terms"
            ),
        },
        "physical_evaluation": physical,
        "localized_anomaly_and_inflow_scope": {
            "continuous_fixed_face_anomaly_polynomials": "PASS_ZERO",
            "four_dimensional_endpoint_character_on_declared_bundles": "PASS_TRIVIAL",
            "continuous_anomaly_cancelling_fixed_face_CS_inflow": "NOT_REQUIRED",
            "regulator_selected_eta_CS_representative": "NOT_EVALUABLE",
            "full_complex_eta_CS_character": "NOT_EVALUABLE",
        },
        "no_fit": {
            "continuous_coordinate_added": False,
            "counterterm_selected": False,
            "eta_branch_selected": False,
            "domain_or_taming_selected": False,
            "physical_sign_promoted": False,
        },
    }
    print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))
    if status == "FAIL":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
