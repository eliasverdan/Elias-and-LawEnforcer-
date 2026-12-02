#!/usr/bin/env python3
"""No-fit boundary-automorphism test for the Gate-761B Majorana fork.

The certificate asks a deliberately narrow question: can one order-two
automorphism of the current Pati--Salam bulk algebra define a high-wall
orbifold boundary which (i) contains the Standard-Model gauge algebra and
(ii) makes the right-handed-neutrino Majorana bilinear gauge invariant?

It also checks the weaker alternative in which an explicitly declared
Standard-Model boundary is allowed, and counts the continuous Majorana family
data left invariant by the existing regular Z3 deck.  It changes no Card
coefficient and does not construct a graph Pfaffian or a boundary action.
"""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

import numpy as np


TOL = 2.0e-10


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest().upper()


def su4_basis() -> list[np.ndarray]:
    """A real basis of anti-Hermitian traceless 4 by 4 matrices."""
    basis: list[np.ndarray] = []
    for i in range(4):
        for j in range(i + 1, 4):
            real_skew = np.zeros((4, 4), dtype=complex)
            real_skew[i, j] = 1.0
            real_skew[j, i] = -1.0
            basis.append(real_skew)
            imaginary_symmetric = np.zeros((4, 4), dtype=complex)
            imaginary_symmetric[i, j] = 1j
            imaginary_symmetric[j, i] = 1j
            basis.append(imaginary_symmetric)
    for i in range(3):
        diagonal = np.zeros((4, 4), dtype=complex)
        diagonal[i, i] = 1j
        diagonal[i + 1, i + 1] = -1j
        basis.append(diagonal)
    assert len(basis) == 15
    return basis


def coordinates(matrix: np.ndarray, basis: list[np.ndarray]) -> np.ndarray:
    flattened = np.stack(
        [np.concatenate((item.real.ravel(), item.imag.ravel())) for item in basis],
        axis=1,
    )
    target = np.concatenate((matrix.real.ravel(), matrix.imag.ravel()))
    answer, residuals, rank, _ = np.linalg.lstsq(flattened, target, rcond=None)
    if rank != 15 or np.linalg.norm(flattened @ answer - target) > TOL:
        raise AssertionError("automorphism left the su(4) real vector space")
    return answer


def fixed_dimension(action, basis: list[np.ndarray]) -> tuple[int, float, float]:
    representation = np.stack(
        [coordinates(action(item), basis) for item in basis], axis=1
    )
    involution_error = float(
        np.linalg.norm(representation @ representation - np.eye(15), ord=2)
    )
    singular = np.linalg.svd(representation - np.eye(15), compute_uv=False)
    dimension = int(np.count_nonzero(singular < 1.0e-9))
    bracket_error = 0.0
    for a in basis:
        for b in basis:
            bracket_error = max(
                bracket_error,
                float(
                    np.linalg.norm(
                        action(a @ b - b @ a)
                        - (action(a) @ action(b) - action(b) @ action(a))
                    )
                ),
            )
    return dimension, involution_error, bracket_error


def inner_involution(signs: tuple[int, int, int, int]):
    parity = np.diag(np.asarray(signs, dtype=complex))
    return lambda matrix: parity @ matrix @ parity


def outer_symmetric(matrix: np.ndarray) -> np.ndarray:
    """The SU(4) charge conjugation with SO(4) fixed algebra."""
    return matrix.conjugate()


def outer_antisymmetric(matrix: np.ndarray) -> np.ndarray:
    """The inequivalent SU(4) charge conjugation with USp(4) fixed algebra."""
    j = np.asarray(
        [[0, 1, 0, 0], [-1, 0, 0, 0], [0, 0, 0, 1], [0, 0, -1, 0]],
        dtype=complex,
    )
    return j @ matrix.conjugate() @ np.linalg.inv(j)


def invariant_symmetric_family_dimension() -> tuple[int, float, float, float]:
    """Count Z3-invariant complex symmetric 3 by 3 tensors.

    The regular deck acts by the cyclic permutation P.  Invariance is
    P^T M P=M.  The nullity is counted over C.  A two-phase symmetric-unitary
    subfamily then demonstrates that even a norm-preserving Majorana boundary
    condition is not selected discretely.
    """
    permutation = np.asarray([[0, 0, 1], [1, 0, 0], [0, 1, 0]], dtype=complex)
    symmetric_basis = []
    for i in range(3):
        for j in range(i, 3):
            item = np.zeros((3, 3), dtype=complex)
            item[i, j] = 1.0
            item[j, i] = 1.0
            symmetric_basis.append(item)
    columns = []
    for item in symmetric_basis:
        image = permutation.T @ item @ permutation - item
        columns.append(image.ravel())
    constraint = np.stack(columns, axis=1)
    singular = np.linalg.svd(constraint, compute_uv=False)
    nullity = int(np.count_nonzero(singular < 1.0e-9))

    p0 = np.ones((3, 3), dtype=complex) / 3.0
    pperp = np.eye(3, dtype=complex) - p0
    phi0, phi1 = 0.37, -1.11
    unitary = np.exp(1j * phi0) * p0 + np.exp(1j * phi1) * pperp
    symmetry_error = float(np.linalg.norm(unitary.T - unitary, ord=2))
    unitarity_error = float(np.linalg.norm(unitary.conj().T @ unitary - np.eye(3), ord=2))
    deck_error = float(
        np.linalg.norm(permutation.T @ unitary @ permutation - unitary, ord=2)
    )
    return nullity, symmetry_error, unitarity_error, deck_error


def main() -> None:
    audit_dir = Path(__file__).resolve().parent
    card_path = audit_dir / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
    prior_path = (
        audit_dir
        / "GATE761B_MAJORANA_SUPPORT_SEPARATION_AND_LONG_BLOCK_NO_GO_AUDIT.md"
    )
    basis = su4_basis()

    inner_rows = []
    for minus_count in range(5):
        signs = tuple([-1] * minus_count + [1] * (4 - minus_count))
        dimension, involution_error, bracket_error = fixed_dimension(
            inner_involution(signs), basis
        )
        p = minus_count
        expected_dimension = p * p + (4 - p) * (4 - p) - 1
        if dimension != expected_dimension:
            raise AssertionError("wrong inner fixed-algebra dimension")
        inner_rows.append(
            {
                "parity_split": f"{p}+{4-p}",
                "fixed_dimension": dimension,
                "fixed_rank": 3,
                "contains_standard_colour_SU3": p in (0, 1, 3, 4),
                "involution_error": involution_error,
                "bracket_error": bracket_error,
            }
        )

    so4_dim, so4_inv, so4_bracket = fixed_dimension(outer_symmetric, basis)
    usp4_dim, usp4_inv, usp4_bracket = fixed_dimension(outer_antisymmetric, basis)
    if (so4_dim, usp4_dim) != (6, 10):
        raise AssertionError("wrong outer fixed-algebra dimensions")

    # All-left N^c lies in (bar 4,1,2), with Y=T3R+(B-L)/2=0.
    b_minus_l = 1.0
    t3r = -0.5
    hypercharge = t3r + 0.5 * b_minus_l
    bilinear_b_minus_l = 2.0 * b_minus_l
    bilinear_t3r = 2.0 * t3r
    if abs(hypercharge) > TOL:
        raise AssertionError("N^c is not hypercharge neutral")
    if abs(bilinear_b_minus_l) < TOL or abs(bilinear_t3r) < TOL:
        raise AssertionError("inner color-preserving parity unexpectedly permits N^c N^c")

    # A faithful SU(3) subalgebra of usp(4) would make the defining complex
    # four-dimensional representation a faithful self-dual SU(3) module.
    # The only nontrivial decompositions in dimension four are 3+1 and
    # bar(3)+1; neither is self-dual.  This elementary representation test,
    # together with dim so(4)<dim su(3), excludes color from both outer fixed
    # algebras.
    su3_small_irreps = {
        "1": {"dimension": 1, "dual": "1"},
        "3": {"dimension": 3, "dual": "bar3"},
        "bar3": {"dimension": 3, "dual": "3"},
    }
    four_dimensional_nontrivial = (("3", "1"), ("bar3", "1"))
    self_dual_candidates = []
    for candidate in four_dimensional_nontrivial:
        dual = tuple(sorted(su3_small_irreps[name]["dual"] for name in candidate))
        if tuple(sorted(candidate)) == dual:
            self_dual_candidates.append(candidate)
    if self_dual_candidates:
        raise AssertionError("unexpected self-dual faithful four-dimensional SU(3) module")

    family_nullity, symmetry_error, unitarity_error, deck_error = (
        invariant_symmetric_family_dimension()
    )
    if family_nullity != 2:
        raise AssertionError("wrong Z3-invariant symmetric-family dimension")
    if max(symmetry_error, unitarity_error, deck_error) > TOL:
        raise AssertionError("two-phase family boundary witness failed")

    result = {
        "certificate": "GATE761B_PS_MAJORANA_BOUNDARY_AUTOMORPHISM",
        "result": "PASS_SINGLE_ORBIFOLD_AUTOMORPHISM_NO_GO__GENERAL_SM_BOUNDARY_PERMITS_NOT_FORCES",
        "inner_SU4_involutions": inner_rows,
        "color_preserving_inner_case": {
            "fixed_algebra": "su(3)+u(1)_(B-L)",
            "SU2R_options": ["su(2)R", "u(1)R"],
            "fixed_total_rank_with_SU2L": 5,
            "Nc_charges": {"B-L": b_minus_l, "T3R": t3r, "Y": hypercharge},
            "NcNc_charges": {
                "B-L": bilinear_b_minus_l,
                "T3R": bilinear_t3r,
            },
            "NcNc_invariant": False,
        },
        "outer_SU4_involutions": {
            "SO4_fixed": {
                "dimension": so4_dim,
                "rank": 2,
                "contains_SU3_color": False,
                "reason": "dim so(4)=6 < dim su(3)=8",
                "involution_error": so4_inv,
                "bracket_error": so4_bracket,
            },
            "USp4_fixed": {
                "dimension": usp4_dim,
                "rank": 2,
                "contains_SU3_color": False,
                "reason": "no faithful self-dual complex SU(3) representation of dimension four",
                "involution_error": usp4_inv,
                "bracket_error": usp4_bracket,
            },
            "SU2L_SU2R_exchange": {
                "contains_original_chiral_SU2L_factor": False,
                "fixed_algebra": "diagonal su(2)",
            },
        },
        "single_automorphism_verdict": {
            "there_exists_fixed_algebra_containing_SM": True,
            "every_such_inner_fixed_algebra_forbids_NcNc": True,
            "outer_charge_conjugating_fixed_algebras_preserve_color": False,
            "there_exists_one_involution_satisfying_both_targets": False,
        },
        "declared_general_SM_boundary": {
            "Nc_is_SM_singlet": True,
            "NcNc_is_locally_gauge_invariant": True,
            "compensated_triality_charge_of_Nc": 0,
            "locally_preserves_particle_triality": True,
            "is_fixed_algebra_of_one_PS_involution": False,
            "requires_new_boundary_domain_datum": True,
        },
        "family_deck": {
            "complex_dimension_of_Z3_invariant_symmetric_tensors": family_nullity,
            "symmetric_unitary_subfamily": "exp(i phi0) P0 + exp(i phi1) (I-P0)",
            "continuous_phases_remaining": 2,
            "selects_nonzero_Majorana_activation": False,
            "symmetry_error": symmetry_error,
            "unitarity_error": unitarity_error,
            "deck_equivariance_error": deck_error,
        },
        "scope": {
            "new_coefficients": 0,
            "card_changed": False,
            "single_order_two_PS_automorphisms_classified_for_target": True,
            "general_BRST_boundary_constructed": False,
            "Majorana_scale_or_family_matrix_derived": False,
            "global_Pfaffian_or_localized_anomaly_recomputed": False,
            "gate_761b_reentry_licensed": False,
        },
        "dependency_sha256": {
            card_path.name: sha256(card_path),
            prior_path.name: sha256(prior_path),
        },
        "script_sha256": sha256(Path(__file__).resolve()),
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
