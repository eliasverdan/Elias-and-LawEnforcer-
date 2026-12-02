#!/usr/bin/env python3
"""No-fit classical Wilson-Higgs residue certificate for Gate 761B.

The certificate binds the frozen Wilson cocharacter to the current long-edge
action and Route-H endpoint subspaces.  It checks that the Wilson generator is
fixed by its own holonomy, is excluded from both endpoint A_mu algebras, and
lies in the kernel of both positive normal action forms and conormal shears.
The companion audit then uses the one-dimensional Cauchy inequality to prove
a W-independent positive tree-level kinetic lower bound on the physical gauge
quadratic form.

No determinant, Wilson minimum, observed Higgs datum, or new coefficient is
used.  Loop wave-function renormalization and a non-Abelian interacting BFV
continuum theorem are outside the result.
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import math
from pathlib import Path

import numpy as np


TOL = 3.0e-11


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest().upper()


def load_module(path: Path):
    spec = importlib.util.spec_from_file_location("gate761b_higgs_assembly", path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def discrete_cauchy_regression(
    density: float, length: float, component_angle: float
) -> dict[str, float]:
    """Check the sharp finite-cell bound for the raw form integral B|F|^2."""
    rng = np.random.default_rng(761_206_02)
    maximum_negative_gap = 0.0
    equality_error = 0.0
    for segments in (1, 2, 3, 7, 19, 64):
        h = length / segments
        constant = np.full(segments, component_angle / length)
        equality_energy = density * h * float(constant @ constant)
        sharp = density * component_angle * component_angle / length
        equality_error = max(equality_error, abs(equality_energy - sharp))
        for _ in range(200):
            fluctuation = rng.normal(size=segments)
            fluctuation -= np.mean(fluctuation)
            field_strength = constant + fluctuation
            energy = density * h * float(field_strength @ field_strength)
            maximum_negative_gap = max(maximum_negative_gap, sharp - energy)
    return {
        "maximum_violation_of_sharp_lower_bound": maximum_negative_gap,
        "maximum_constant_profile_equality_error": equality_error,
    }


def main() -> None:
    audit_dir = Path(__file__).resolve().parent
    card_path = audit_dir / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
    package_path = audit_dir / "GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json"
    family_path = audit_dir / "GATE761B_NOFIT_LARGE_W_SCALING_FAMILY.json"
    assembly_path = audit_dir / "GATE761B_FULL_CARD_WILSON_GAUGE_ASSEMBLY.py"

    card = json.loads(card_path.read_text(encoding="utf-8"))
    package = json.loads(package_path.read_text(encoding="utf-8"))
    family = json.loads(family_path.read_text(encoding="utf-8"))
    assembly = load_module(assembly_path)

    if package["source_card"]["sha256"].upper() != sha256(card_path):
        raise AssertionError("coordinate package is not bound to the Card")
    if not family["family_parameter"]["long_length"].endswith("fixed"):
        raise AssertionError("large-W family does not hold L fixed")
    fixed_bulk = family["fixed_renormalized_coordinates"]["bulk_gauge"]
    if "all six integrated coordinates" not in fixed_bulk[0]:
        raise AssertionError("large-W family does not hold the integrated gauge action fixed")

    ell = float(card["geometry"]["long_length"])
    k_long = float(card["bulk_gauge"]["long"]["coefficients"]["Spin5"])
    density = k_long / ell
    if min(ell, k_long, density) <= 0.0:
        raise AssertionError("long Wilson carrier lacks a positive bulk action")

    # Long native order is (L1,L2,L3,R1,R2,R3,H1,H2,H3,H4,X), with
    # H4=M45 in the auxiliary E frame.  The unit-Gram generator is
    # e_H=M45/sqrt(2), while the frozen cocharacter is M45=sqrt(2)e_H.
    h_long = np.zeros(11)
    h_long[9] = 1.0
    h_ew = np.zeros(18)
    h_ew[7:] = h_long
    m45 = assembly.antisymmetric_generator(3, 4)
    e_h_matrix = m45 / math.sqrt(2.0)
    unit_gram_norm_squared = float(-np.trace(e_h_matrix @ e_h_matrix))
    cocharacter_norm_squared = float(-np.trace(m45 @ m45))
    cocharacter_commutator_error = float(
        np.linalg.norm(m45 @ e_h_matrix - e_h_matrix @ m45)
    )
    if max(
        abs(unit_gram_norm_squared - 1.0),
        abs(cocharacter_norm_squared - 2.0),
        cocharacter_commutator_error,
    ) > TOL:
        raise AssertionError("Wilson generator/cocharacter normalization failed")

    arrays = assembly.electroweak_arrays(card, float(package["common_embeddings"]["nu_PS"]))
    far_allowed = np.zeros((11, 7))
    far_allowed[:6, :6] = np.eye(6)
    far_allowed[10, 6] = 1.0

    junction_action = assembly.lift_junction_normal_form(card)
    far_action = np.diag(
        [
            float(card["boundary_gauge"]["normal"]["long_far"]["SU2L"]),
            float(card["boundary_gauge"]["normal"]["long_far"]["SU2L"]),
            float(card["boundary_gauge"]["normal"]["long_far"]["SU2L"]),
            float(card["boundary_gauge"]["normal"]["long_far"]["SU2R"]),
            float(card["boundary_gauge"]["normal"]["long_far"]["SU2R"]),
            float(card["boundary_gauge"]["normal"]["long_far"]["SU2R"]),
            *[
                float(
                    card["boundary_gauge"]["normal"]["long_far"]
                    ["Spin5_over_Spin4_coset4"]
                )
            ]
            * 4,
            float(card["boundary_gauge"]["normal"]["long_far"]["U1X"]),
        ]
    )
    minimum_relevant_boundary_action_eigenvalue = min(
        float(np.linalg.eigvalsh(junction_action)[0]),
        float(np.linalg.eigvalsh(far_action)[0]),
    )
    junction_action_on_h = float(np.linalg.norm(junction_action @ h_ew))
    far_action_on_h = float(np.linalg.norm(far_action @ h_long))
    if minimum_relevant_boundary_action_eigenvalue < -TOL:
        raise AssertionError("boundary normal action is outside the positive health cone")

    maximum_rotation_error = 0.0
    maximum_junction_overlap = 0.0
    maximum_junction_shear = 0.0
    for theta in np.linspace(0.0, 2.0 * math.pi, 33):
        rotation_long = assembly.long_wilson_rotation(float(theta))
        rotation = np.eye(18)
        rotation[7:, 7:] = rotation_long
        junction_allowed = assembly.electroweak_junction_embedding(float(theta))
        junction_shear = rotation @ np.asarray(arrays["Z_j0"]) @ rotation.T
        maximum_rotation_error = max(
            maximum_rotation_error,
            float(np.linalg.norm(rotation_long @ h_long - h_long)),
        )
        maximum_junction_overlap = max(
            maximum_junction_overlap,
            float(np.linalg.norm(junction_allowed.T @ h_ew)),
        )
        maximum_junction_shear = max(
            maximum_junction_shear,
            float(np.linalg.norm(junction_shear @ h_ew)),
        )

    far_overlap = float(np.linalg.norm(far_allowed.T @ h_long))
    far_shear = float(np.linalg.norm(np.asarray(arrays["Z_l"]) @ h_long))
    junction_normal_coefficient = float(
        card["boundary_gauge"]["normal"]["junction"]
        ["higgs_doublet_1_2_1over2"]["coefficient"]
    )
    far_normal_coefficient = float(
        card["boundary_gauge"]["normal"]["long_far"]
        ["Spin5_over_Spin4_coset4"]
    )

    maximum_domain_error = max(
        abs(unit_gram_norm_squared - 1.0),
        abs(cocharacter_norm_squared - 2.0),
        cocharacter_commutator_error,
        maximum_rotation_error,
        maximum_junction_overlap,
        maximum_junction_shear,
        far_overlap,
        far_shear,
        junction_action_on_h,
        far_action_on_h,
        abs(junction_normal_coefficient),
        abs(far_normal_coefficient),
    )
    if maximum_domain_error > TOL:
        raise AssertionError("Wilson generator is not a strict double-Dirichlet zero-shear direction")

    # In the frozen theta_f convention, Theta_e=sqrt(2)*theta_f.  Therefore
    # Q_H=integral B |F_mu5|^2 >= (2*k_long/L^2)|d theta_f|^2.
    # The action convention is S_H=Q_H/2, while H6 writes
    # S_H=(zeta_H/(2 L^2))|d theta_f|^2, hence zeta_H>=2*k_long.
    zeta_lower = cocharacter_norm_squared * k_long
    if zeta_lower <= 0.0:
        raise AssertionError("Higgs kinetic lower bound is not positive")
    regression = discrete_cauchy_regression(density, ell, math.sqrt(2.0))
    if max(regression.values()) > TOL:
        raise AssertionError("discrete sharp Cauchy regression failed")

    result = {
        "certificate": "GATE761B_WILSON_HIGGS_RESIDUE_LOWER_BOUND",
        "result": "PASS_ROUTE_H_CLASSICAL_ACTION_INPUT_TO_H6__FULL_RENORMALIZED_H6_OPEN",
        "frozen_angle_convention": {
            "unit_gram_generator": package["wilson_angle"]["unit_gram_component_generator"],
            "cocharacter": package["wilson_angle"]["vector_SO5_cocharacter"],
            "theta_relation": package["wilson_angle"]["angle_relation"],
            "unit_gram_generator_norm_squared": unit_gram_norm_squared,
            "cocharacter_norm_squared": cocharacter_norm_squared,
            "generator_cocharacter_commutator_error": cocharacter_commutator_error,
        },
        "long_action": {
            "L": ell,
            "integrated_Spin5_coefficient_k_long": k_long,
            "bulk_density": density,
            "large_W_family_keeps_L_fixed": True,
            "large_W_family_keeps_k_long_fixed": True,
        },
        "domain_checks": {
            "maximum_holonomy_fixed_vector_error": maximum_rotation_error,
            "maximum_junction_allowed_overlap": maximum_junction_overlap,
            "maximum_junction_shear_on_H": maximum_junction_shear,
            "far_allowed_overlap": far_overlap,
            "far_shear_on_H": far_shear,
            "junction_normal_action_on_H": junction_action_on_h,
            "far_normal_action_on_H": far_action_on_h,
            "minimum_relevant_boundary_normal_action_eigenvalue": minimum_relevant_boundary_action_eigenvalue,
            "junction_normal_Higgs_action_coefficient": junction_normal_coefficient,
            "far_normal_Higgs_action_coefficient": far_normal_coefficient,
            "all_angle_reason": "R_theta fixes H, so j_theta^T H=j_0^T H and Z_theta H=R_theta Z_0 H",
        },
        "bound": {
            "raw_quadratic_form_inequality": "Q_H=integral_0^L B_H |F_mu5^H|^2 >= (2*k_long/L^2)|partial_mu theta_f|^2",
            "action_inequality": "S_H=Q_H/2 >= (k_long/L^2)|partial_mu theta_f|^2",
            "H6_convention": "(1/2)*(zeta_H/L^2)*(partial theta_f)^2",
            "uniform_tree_level_zeta_H_lower_bound": zeta_lower,
            "independent_of_W": True,
            "discrete_cauchy_regression": regression,
        },
        "scope": {
            "new_coefficients": 0,
            "card_changed": False,
            "route_H_classical_physical_F_mu5_Schur_lower_bound": True,
            "H6_as_full_renormalized_residue_closed": False,
            "BRST_or_gauge_fixed_quantum_two_point_function_included": False,
            "loop_wavefunction_renormalization_included": False,
            "nonabelian_interacting_BFV_continuum_proved": False,
            "finite_width_or_nonlinear_defect_completion_included": False,
            "Wilson_potential_or_minimum_computed": False,
            "gate_761b_reentry_licensed": False,
        },
        "dependency_sha256": {
            card_path.name: sha256(card_path),
            package_path.name: sha256(package_path),
            family_path.name: sha256(family_path),
            assembly_path.name: sha256(assembly_path),
        },
        "script_sha256": sha256(Path(__file__).resolve()),
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
