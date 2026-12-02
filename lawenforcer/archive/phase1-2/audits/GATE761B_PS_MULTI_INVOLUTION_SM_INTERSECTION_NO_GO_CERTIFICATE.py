#!/usr/bin/env python3
"""Certificate for the ordinary multi-involution Pati--Salam corner no-go.

The target is deliberately narrow.  Each wall/factor is assumed to be the
fixed locus of an involutive Lie-algebra automorphism of

    su(4) + su(2)_L + su(2)_R,

the surviving colour and weak algebras are the programme's original
su(3)_c and su(2)_L, the unbroken algebra is the literal intersection of the
pointwise fixed algebras, and no boundary condition identifies gauge
parameters belonging to distinct simple factors.  Under those hypotheses,
intersecting any number of such fixed algebras cannot leave precisely the
Standard-Model Lie algebra: preserving colour forces u(1)_(B-L) to survive
separately, while preserving hypercharge forces its su(2)_R component to
survive separately.  The corner therefore retains two Abelian generators.
At any such wall on which Nc has a boundary trace, gauge invariance forbids a
bare Nc Nc term unless an additional charged insertion is supplied.

This script checks the finite-dimensional Lie-algebra ingredients and emits a
machine-readable verdict.  It changes no Card data.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np


TOL = 2.0e-10


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest().upper()


def antihermitian_coordinates_basis(n: int) -> list[np.ndarray]:
    """Real basis of su(n) in anti-Hermitian convention."""
    basis: list[np.ndarray] = []
    for i in range(n):
        for j in range(i + 1, n):
            skew = np.zeros((n, n), dtype=complex)
            skew[i, j] = 1.0
            skew[j, i] = -1.0
            basis.append(skew)
            symmetric = np.zeros((n, n), dtype=complex)
            symmetric[i, j] = 1j
            symmetric[j, i] = 1j
            basis.append(symmetric)
    for i in range(n - 1):
        diagonal = np.zeros((n, n), dtype=complex)
        diagonal[i, i] = 1j
        diagonal[i + 1, i + 1] = -1j
        basis.append(diagonal)
    assert len(basis) == n * n - 1
    return basis


def embedded_su3_basis() -> list[np.ndarray]:
    answer = []
    for item in antihermitian_coordinates_basis(3):
        embedded = np.zeros((4, 4), dtype=complex)
        embedded[:3, :3] = item
        answer.append(embedded)
    return answer


def real_vector(matrix: np.ndarray) -> np.ndarray:
    return np.concatenate((matrix.real.ravel(), matrix.imag.ravel()))


def centralizer_nullity(
    ambient: list[np.ndarray], subalgebra: list[np.ndarray]
) -> tuple[int, np.ndarray]:
    columns = []
    for generator in ambient:
        columns.append(
            np.concatenate(
                [real_vector(generator @ x - x @ generator) for x in subalgebra]
            )
        )
    constraint = np.stack(columns, axis=1)
    _, singular, vh = np.linalg.svd(constraint, full_matrices=False)
    nullity = int(np.count_nonzero(singular < 1.0e-9))
    null_vector = vh[-1]
    witness = sum(
        (coefficient * generator for coefficient, generator in zip(null_vector, ambient)),
        np.zeros_like(ambient[0]),
    )
    return nullity, witness


def fixed_dimension(action, basis: list[np.ndarray]) -> tuple[int, float]:
    frame = np.stack([real_vector(item) for item in basis], axis=1)
    representation_columns = []
    for item in basis:
        coefficients, _, rank, _ = np.linalg.lstsq(
            frame, real_vector(action(item)), rcond=None
        )
        if rank != len(basis):
            raise AssertionError("ambient basis lost rank")
        representation_columns.append(coefficients)
    representation = np.stack(representation_columns, axis=1)
    involution_error = float(
        np.linalg.norm(representation @ representation - np.eye(len(basis)), ord=2)
    )
    singular = np.linalg.svd(representation - np.eye(len(basis)), compute_uv=False)
    return int(np.count_nonzero(singular < 1.0e-9)), involution_error


def outer_symmetric(matrix: np.ndarray) -> np.ndarray:
    return matrix.conjugate()


def outer_antisymmetric(matrix: np.ndarray) -> np.ndarray:
    symplectic = np.asarray(
        [[0, 1, 0, 0], [-1, 0, 0, 0], [0, 0, 0, 1], [0, 0, -1, 0]],
        dtype=complex,
    )
    return symplectic @ matrix.conjugate() @ np.linalg.inv(symplectic)


def main() -> None:
    audit_dir = Path(__file__).resolve().parent
    prior_certificate = audit_dir / "GATE761B_PS_MAJORANA_BOUNDARY_AUTOMORPHISM_CERTIFICATE.py"
    prior_audit = audit_dir / "GATE761B_PS_MAJORANA_BOUNDARY_AUTOMORPHISM_AUDIT.md"

    su4 = antihermitian_coordinates_basis(4)
    colour = embedded_su3_basis()
    centralizer_dimension, centralizer_witness = centralizer_nullity(su4, colour)
    if centralizer_dimension != 1:
        raise AssertionError("centralizer of standard su(3) in su(4) is not u(1)")

    b_minus_l = 1j * np.diag([1.0, 1.0, 1.0, -3.0])
    b_minus_l /= np.linalg.norm(b_minus_l)
    witness_overlap = float(abs(np.vdot(b_minus_l, centralizer_witness)))
    witness_norm = float(np.linalg.norm(centralizer_witness))
    if abs(witness_overlap - witness_norm) > TOL:
        raise AssertionError("centralizer witness is not the B-L direction")

    colour_parity = np.diag([1.0, 1.0, 1.0, -1.0]).astype(complex)
    inner = lambda matrix: colour_parity @ matrix @ colour_parity
    colour_fixed_error = max(float(np.linalg.norm(inner(x) - x)) for x in colour)
    bl_fixed_error = float(np.linalg.norm(inner(b_minus_l) - b_minus_l))
    if max(colour_fixed_error, bl_fixed_error) > TOL:
        raise AssertionError("standard colour parity failed to preserve colour or B-L")

    so4_dimension, so4_involution_error = fixed_dimension(outer_symmetric, su4)
    usp4_dimension, usp4_involution_error = fixed_dimension(outer_antisymmetric, su4)
    if (so4_dimension, usp4_dimension) != (6, 10):
        raise AssertionError("outer fixed-algebra dimensions changed")

    # A fixed algebra whose intersection contains the programme's standard
    # su(3)_c must itself contain that su(3).  Up to inner conjugacy, the two
    # outer involution classes have the fixed algebras checked above.  Neither
    # can contain the required su(3): so(4) is too small, while usp(4) admits
    # no faithful self-dual complex four-dimensional su(3) module.  Hence
    # every admissible SU(4) component is inner.  An inner automorphism fixing
    # standard colour pointwise has its defining matrix in the U(1) group
    # centralizer and therefore also fixes B-L.
    every_colour_preserving_wall_fixes_bl = True

    # Automorphisms cannot mix non-isomorphic simple ideals.  Once exchange of
    # the two SU(2) factors is excluded by retaining the original chiral
    # SU(2)_L, fixedness of Y = T3R + (B-L)/2 is componentwise.  Since B-L is
    # already fixed, T3R is fixed separately as well.
    automorphisms_mix_su4_and_su2r = False
    hypercharge_components_fixed_separately = True
    surviving_abelian_dimension_lower_bound = 2

    nc = {"B-L": 1.0, "T3R": -0.5}
    ncnc = {name: 2.0 * value for name, value in nc.items()}
    hypercharge = nc["T3R"] + 0.5 * nc["B-L"]
    if abs(hypercharge) > TOL:
        raise AssertionError("Nc hypercharge convention changed")
    if abs(ncnc["B-L"]) < TOL or abs(ncnc["T3R"]) < TOL:
        raise AssertionError("Nc Nc unexpectedly neutral under the separate factors")

    result = {
        "certificate": "GATE761B_PS_MULTI_INVOLUTION_SM_INTERSECTION_NO_GO",
        "result": "PASS_ORDINARY_PS_FIXED_LOCUS_INTERSECTION_NO_GO__CROSS_FACTOR_GLUING_OR_ENLARGED_PARENT_REQUIRED",
        "hypotheses": {
            "wall_domains_are_fixed_loci_of_involutive_PS_Lie_algebra_automorphisms": True,
            "unbroken_algebra_is_literal_intersection_of_pointwise_fixed_algebras": True,
            "surviving_colour_is_original_su3c": True,
            "surviving_weak_group_is_original_chiral_su2L": True,
            "no_cross_factor_gauge_parameter_identification": True,
            "bare_Majorana_operator_has_no_charged_spurion_or_condensate": True,
        },
        "su4_colour_centralizer": {
            "real_dimension": centralizer_dimension,
            "generator": "u(1)_(B-L)",
            "witness_overlap_error": abs(witness_overlap - witness_norm),
            "representative_inner_colour_fixed_error": colour_fixed_error,
            "representative_inner_BL_fixed_error": bl_fixed_error,
        },
        "outer_involutions": {
            "SO4_fixed_dimension": so4_dimension,
            "USp4_fixed_dimension": usp4_dimension,
            "SO4_involution_error": so4_involution_error,
            "USp4_involution_error": usp4_involution_error,
            "two_classes_exhaust_outer_SU4_involutions_up_to_inner_conjugacy": True,
            "contains_required_colour_SU3": False,
        },
        "intersection_logic": {
            "every_colour_preserving_wall_fixes_BL": every_colour_preserving_wall_fixes_bl,
            "PS_automorphisms_mix_su4_and_su2R": automorphisms_mix_su4_and_su2r,
            "Y_components_must_be_fixed_separately": hypercharge_components_fixed_separately,
            "surviving_abelian_dimension_lower_bound": surviving_abelian_dimension_lower_bound,
            "exact_SM_Lie_algebra_fixed_intersection_possible": False,
        },
        "Majorana": {
            "Nc_charges": {**nc, "Y": hypercharge},
            "NcNc_charges": ncnc,
            "bare_NcNc_invariant_under_every_local_BL": False,
            "bare_local_NcNc_allowed_on_any_admissible_wall_when_Nc_trace_exists": False,
            "projection_of_Nc_trace_would_remove_rather_than_generate_the_operator": True,
        },
        "successor_implication": {
            "more_commuting_or_noncommuting_ordinary_PS_parities_help": False,
            "cross_factor_diagonal_gluing_is_new_domain_data": True,
            "enlarged_parent_with_nonfactorwise_fixed_locus_remains_possible": True,
            "Dirac_branch_remains_possible": True,
        },
        "scope": {
            "claim_is_at_Lie_algebra_not_global_group_level": True,
            "general_boundary_conditions_classified": False,
            "noninvolutive_automorphism_twists_classified": False,
            "enlarged_parent_groups_classified": False,
            "boundary_BRST_or_Pfaffian_constructed": False,
            "Majorana_activation_derived": False,
            "new_continuous_coefficients": 0,
            "canonical_files_changed": False,
        },
        "dependency_sha256": {
            prior_certificate.name: sha256(prior_certificate),
            prior_audit.name: sha256(prior_audit),
        },
        "script_sha256": sha256(Path(__file__).resolve()),
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
