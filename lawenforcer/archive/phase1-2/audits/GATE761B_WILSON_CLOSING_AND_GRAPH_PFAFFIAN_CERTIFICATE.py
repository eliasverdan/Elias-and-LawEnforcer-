#!/usr/bin/env python3
"""Finite closing-map and serialized-data certificate for Gate 761B.

This is deliberately an obstruction certificate, not an eta computation.
It proves the coefficient-free 2*pi Spin(5) closing algebra on the trivial
Wilson slice and checks, directly from Card A, that the operator/regulator/
corner data needed to evaluate the graph Pfaffian holonomy are not serialized.
No Card coefficient is selected or changed.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import numpy as np


TOL = 1.0e-12
HERE = Path(__file__).resolve().parent
CARD_PATH = HERE / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"


def block2(a: np.ndarray, b: np.ndarray, c: np.ndarray, d: np.ndarray) -> np.ndarray:
    return np.block([[a, b], [c, d]])


def matrix_exp_complex_structure(k: np.ndarray, angle: float) -> np.ndarray:
    """Return exp(angle*k) when k^2=-1."""

    return math.cos(angle) * np.eye(k.shape[0], dtype=complex) + math.sin(angle) * k


def nested_get(data: dict[str, Any], *keys: str) -> Any:
    value: Any = data
    for key in keys:
        value = value[key]
    return value


def all_keys(data: Any, prefix: str = "") -> set[str]:
    answer: set[str] = set()
    if isinstance(data, dict):
        for key, value in data.items():
            path = f"{prefix}.{key}" if prefix else key
            answer.add(path)
            answer.update(all_keys(value, path))
    elif isinstance(data, list):
        for value in data:
            answer.update(all_keys(value, prefix))
    return answer


def main() -> None:
    card = json.loads(CARD_PATH.read_text(encoding="utf-8"))

    i2 = np.eye(2, dtype=complex)
    z2 = np.zeros((2, 2), dtype=complex)
    s1 = np.array([[0, 1], [1, 0]], dtype=complex)
    s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
    s3 = np.array([[1, 0], [0, -1]], dtype=complex)
    epsilon = 1j * s2

    # The same Spin(5) basis as the registered two-edge Real-lift audit.
    gamma4 = np.kron(i2, s1)
    gamma5 = np.kron(i2, s3)
    k45 = gamma4 @ gamma5
    i4 = np.eye(4, dtype=complex)
    omega5 = np.kron(epsilon, i2)
    omega5_inv = np.linalg.inv(omega5)

    # The long-edge closing gauge path in the spin representation.  Its
    # interval coordinate is s=y/L.  The sign convention is immaterial at
    # 2*pi; this choice matches U_theta=exp[-theta Gamma4 Gamma5/2].
    samples = np.linspace(0.0, 1.0, 17)
    closing = [matrix_exp_complex_structure(k45, -math.pi * float(s)) for s in samples]
    c_junction = closing[0]
    c_far = closing[-1]

    # In the vector representation this is a 2*pi rotation in the 4--5
    # plane and hence closes to the identity.
    vector_far = np.eye(5)
    vector_far[3:5, 3:5] = np.array(
        [[math.cos(2.0 * math.pi), math.sin(2.0 * math.pi)],
         [-math.sin(2.0 * math.pi), math.cos(2.0 * math.pi)]]
    )

    p_plus = 0.5 * (i4 + gamma5)
    p_minus = 0.5 * (i4 - gamma5)
    far_projector_error = max(
        float(np.linalg.norm(c_far @ p @ np.linalg.inv(c_far) - p, ord=2))
        for p in (p_plus, p_minus)
    )
    real_path_error = max(
        float(np.linalg.norm(omega5 @ c.conj() @ omega5_inv - c, ord=2))
        for c in closing
    )
    unitary_path_error = max(
        float(np.linalg.norm(c.conj().T @ c - i4, ord=2)) for c in closing
    )

    # Particle/hole double.  X G* X = G is the local Real covariance.
    z4 = np.zeros((4, 4), dtype=complex)
    x8 = block2(z4, i4, i4, z4)
    doubled = [block2(c, np.zeros_like(c), np.zeros_like(c), c.conj()) for c in closing]
    doubled_real_error = max(
        float(np.linalg.norm(x8 @ g.conj() @ x8 - g, ord=2)) for g in doubled
    )

    # At the closing endpoint the lift is the scalar -1.  Therefore it also
    # survives the registered partial particle--hole congruence, irrespective
    # of which source slots are converted.
    p_right = np.diag([0.0] * 3 + [1.0] * 6 + [0.0] * 3).astype(complex)
    p_left = np.eye(12, dtype=complex) - p_right
    q = np.kron(i2, p_left)
    e = np.kron(epsilon, p_right)
    s_partial = block2(q, e, -e, q)
    c48_far = -np.eye(48, dtype=complex)
    partial_closing_error = float(
        np.linalg.norm(s_partial @ c48_far @ s_partial - c48_far, ord=2)
    )

    endpoint_errors = {
        "junction_identity": float(np.linalg.norm(c_junction - i4, ord=2)),
        "far_spinor_minus_identity": float(np.linalg.norm(c_far + i4, ord=2)),
        "far_spinor_determinant_plus_one": float(abs(np.linalg.det(c_far) - 1.0)),
        "far_vector_identity": float(np.linalg.norm(vector_far - np.eye(5), ord=2)),
        "far_projector_covariance": far_projector_error,
        "spin5_real_path_covariance": real_path_error,
        "path_unitarity": unitary_path_error,
        "doubled_real_covariance": doubled_real_error,
        "partial_nambu_closing_covariance": partial_closing_error,
    }

    keys = all_keys(card)
    forbidden_fragments = (
        "mapping_torus",
        "corner_operator",
        "corner_taming",
        "spectral_section",
        "collar_product",
        "wilson_closing_automorphism",
        "regulator_representation",
        "relative_index_domain",
    )
    present_forbidden = sorted(
        key for key in keys if any(fragment in key.lower() for fragment in forbidden_fragments)
    )

    boundary = nested_get(card, "regulator", "boundary_realization")
    eta = nested_get(card, "topology_cp", "eta")
    cs = nested_get(card, "topology_cp", "chern_simons")
    serialized_obstructions = {
        "card_is_synthetic_fixture": nested_get(card, "metadata", "coordinate_origin") == "synthetic",
        "nambu_domain_is_opaque_identifier": boundary["fermion_nambu_domain_id"].startswith("synthetic"),
        "jump_map_is_opaque_identifier": boundary["jump_map_id"].startswith("synthetic"),
        "no_finite_contact_profile": boundary["profile_id"] is None,
        "no_contact_thickness": boundary["thickness_over_L"] is None,
        "no_zero_thickness_limit_order": boundary["zero_thickness_limit_order"] is None,
        "normal_derivative_reduction_unchecked": boundary["normal_derivative_reduction_checked"] is False,
        "pfaffian_orientation_is_opaque_identifier": eta["pfaffian_orientation_id"] == "synthetic",
        "faithful_quotient_lift_is_opaque_identifier": eta["faithful_quotient_lift_id"] == "synthetic",
        "cs_quantization_lattice_is_opaque_identifier": cs["normalization_lattice_id"] == "synthetic",
        "no_mapping_torus_or_corner_keys": len(present_forbidden) == 0,
    }

    # Existing signs and branch integers are acknowledged rather than called
    # absent.  They do not specify the regulator representation or operator.
    mass_signs = nested_get(card, "topology_cp", "regulator_mass_signs")
    existing_discrete_placeholders = {
        "regulator_mass_signs_present": sorted(mass_signs) == ["L_m", "Psi_L", "Psi_R", "Q"],
        "eta_branch_integers_present": set(eta["branch_integer_by_sector"].values()) == {0},
        "zero_cs_numbers_present": all(
            value == 0
            for edge in (cs["long"], cs["short"])
            for key, value in edge.items()
            if key != "support"
        ),
        "twelve_spin5_fundamentals_are_even": (3 * (3 + 1)) % 2 == 0,
    }

    checks = {
        "trivial_bundle_2pi_closing_algebra": max(endpoint_errors.values()) < TOL,
        "serialized_operator_regulator_corner_obstruction": all(serialized_obstructions.values()),
        "existing_discrete_placeholders_acknowledged": all(existing_discrete_placeholders.values()),
    }

    result = {
        "status": "PASS_OBSTRUCTION_CERTIFIED" if all(checks.values()) else "FAIL",
        "checks": checks,
        "closing_map": {
            "long_spinor": "C(y)=exp[-pi (y/L) Gamma4 Gamma5]",
            "high_edge": "identity",
            "junction_value": "+I",
            "far_spinor_value": "-I",
            "far_vector_adjoint_value": "+I",
            "nambu_lift": "diag(C,C*)",
            "scope": "trivial/liftable Wilson slice and zero-thickness endpoint algebra",
            "errors": endpoint_errors,
        },
        "index_reduction": {
            "real_sign": "hol_Pf=(-1)^SF_C=(-1)^ind_2(partial_theta+A_theta)",
            "dimension": 6,
            "requires_complete_graph_domain": True,
        },
        "serialized_obstructions": serialized_obstructions,
        "unexpected_relevant_keys": present_forbidden,
        "existing_discrete_placeholders": existing_discrete_placeholders,
        "verdict": {
            "local_2pi_closing_constructed": True,
            "topology_general_closing_evaluable": False,
            "graph_mod2_index_evaluable": False,
            "new_continuous_fit_parameter_required_by_this_audit": False,
        },
    }
    print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))
    if result["status"] == "FAIL":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
