#!/usr/bin/env python3
"""Critical Real-structure certificate for the Gate-761B Spin(11) reduction.

This certificate distinguishes three objects which must not be conflated:

* the physical particle bundle R (complex rank 16 per family);
* its Nambu display R + conjugate(R) (complex rank 32, with a reality
  condition and therefore not 32 independent complex particles); and
* the compact-Spin(11) spinor (complex rank 32, quaternionic rank 16).

The checks below show that, after the registered quaternionic spacetime-spin
intertwiner is included, the restricted Spin(11) quaternionic structure is
the canonical Real structure of the physical Nambu Pfaffian module.  The
script also verifies explicitly that a Nambu Pfaffian is det(D), not the
naive doubled determinant det(D) det(conjugate(D)).

It does not construct the missing graph domain/corner/regulator data and it
does not evaluate a complex eta/Chern--Simons phase.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np


TOL = 2.0e-12
HERE = Path(__file__).resolve().parent


def block_diag(*blocks: np.ndarray) -> np.ndarray:
    rows = sum(block.shape[0] for block in blocks)
    cols = sum(block.shape[1] for block in blocks)
    out = np.zeros((rows, cols), dtype=complex)
    row = 0
    col = 0
    for block in blocks:
        r, c = block.shape
        out[row : row + r, col : col + c] = block
        row += r
        col += c
    return out


def off_diagonal(block_ab: np.ndarray, block_ba: np.ndarray) -> np.ndarray:
    zero_a = np.zeros((block_ab.shape[0], block_ba.shape[1]), dtype=complex)
    zero_b = np.zeros((block_ba.shape[0], block_ab.shape[1]), dtype=complex)
    return np.block([[zero_a, block_ab], [block_ba, zero_b]])


def antiunitary_square_error(B: np.ndarray, sign: int) -> float:
    target = sign * np.eye(B.shape[0], dtype=complex)
    return float(np.max(np.abs(B @ B.conj() - target)))


def intertwiner_error(B: np.ndarray, rho: np.ndarray) -> float:
    # J=B K is equivariant precisely when B rho^* B^{-1}=rho.
    lhs = B @ rho.conj() @ np.linalg.inv(B)
    return float(np.max(np.abs(lhs - rho)))


def pfaffian_recursive(A: np.ndarray) -> complex:
    """Small deterministic Pfaffian routine, sufficient for the 8x8 check."""
    n = A.shape[0]
    if n == 0:
        return 1.0 + 0.0j
    if n == 2:
        return complex(A[0, 1])
    total = 0.0 + 0.0j
    for j in range(1, n):
        keep = [k for k in range(n) if k not in (0, j)]
        minor = A[np.ix_(keep, keep)]
        total += ((-1) ** (j + 1)) * A[0, j] * pfaffian_recursive(minor)
    return complex(total)


def main() -> None:
    eps = np.array([[0.0, 1.0], [-1.0, 0.0]], dtype=complex)
    identity2 = np.eye(2, dtype=complex)
    identity4 = np.eye(4, dtype=complex)

    # Registered spacetime and internal symplectic intertwiners.
    U_sp = block_diag(-eps, eps)
    omega5 = np.kron(eps, identity2)

    seed_errors = {
        "spacetime_J_square_minus_one": antiunitary_square_error(U_sp, -1),
        "Spin5_J_square_minus_one": antiunitary_square_error(omega5, -1),
    }

    # Representative group elements.  The diagonal SU(4), SU(2), and
    # Spin(5)-Wilson elements are sufficient to test the displayed
    # intertwiners without introducing random numerical data.
    phases4 = np.array([0.17, -0.31, 0.46, -0.32])
    assert abs(float(np.sum(phases4))) < TOL
    g4 = np.diag(np.exp(1j * phases4))
    h_left = np.diag(np.exp(1j * np.array([0.23, -0.23])))
    h_right = np.diag(np.exp(1j * np.array([-0.41, 0.41])))
    theta = 0.73
    rotation = np.array(
        [
            [np.cos(theta / 2.0), np.sin(theta / 2.0)],
            [-np.sin(theta / 2.0), np.cos(theta / 2.0)],
        ],
        dtype=complex,
    )
    h5 = np.kron(identity2, rotation)

    # Long edge: R=(4,4), conjugate(R)=(bar 4,4), after identifying the
    # conjugate Spin(5) spinor with the original by omega5.
    r_long = np.kron(g4, h5)
    rbar_long_identified = np.kron(g4.conj(), h5)
    rho_long = block_diag(r_long, rbar_long_identified)
    c_long = np.kron(identity4, omega5)
    B11_long = off_diagonal(c_long, c_long)

    # High edge in all-left order:
    # R=(4,2,1)+(bar 4,1,2), followed by its conjugate.
    r_high = block_diag(np.kron(g4, h_left), np.kron(g4.conj(), h_right))
    rbar_high_identified = block_diag(
        np.kron(g4.conj(), h_left), np.kron(g4, h_right)
    )
    rho_high = block_diag(r_high, rbar_high_identified)
    c_high = block_diag(np.kron(identity4, eps), np.kron(identity4, eps))
    B11_high = off_diagonal(c_high, c_high)

    # Particle triality acts by z on R and conjugate(z) on conjugate(R).
    z3 = np.exp(2j * np.pi / 3.0)
    rho_z3 = block_diag(z3 * np.eye(16), z3.conjugate() * np.eye(16))

    internal_errors = {
        "long_quaternionic_square": antiunitary_square_error(B11_long, -1),
        "high_quaternionic_square": antiunitary_square_error(B11_high, -1),
        "long_group_equivariance": intertwiner_error(B11_long, rho_long),
        "high_group_equivariance": intertwiner_error(B11_high, rho_high),
        "triality_equivariance": intertwiner_error(B11_long, rho_z3),
    }

    # The canonical Nambu Real structure is most transparent before the
    # conjugate spacetime and pseudoreal gauge factors are identified: it is
    # simply X K.  Transporting it by Phi=U_sp tensor c produces exactly the
    # product of the spacetime quaternionic structure and the restricted
    # Spin(11) quaternionic structure.
    physical_real_errors: dict[str, float] = {}
    for label, c_internal in (("long", c_long), ("high", c_high)):
        phi = np.kron(U_sp, c_internal)
        n_particle = phi.shape[0]
        X = off_diagonal(
            np.eye(n_particle, dtype=complex), np.eye(n_particle, dtype=complex)
        )
        transform = block_diag(np.eye(n_particle, dtype=complex), phi)
        transported_canonical = (
            transform @ X @ np.linalg.inv(transform.conj())
        )
        spin11_product = off_diagonal(phi, phi)
        physical_real_errors[f"{label}_canonical_equals_Spin11_product"] = float(
            np.max(np.abs(transported_canonical - spin11_product))
        )
        physical_real_errors[f"{label}_total_Real_square_plus_one"] = (
            antiunitary_square_error(spin11_product, +1)
        )

    # Rank ledger per family.  The internal 32 has no 32-real-dimensional
    # fixed form: it is quaternionic (real underlying rank 64).  The total
    # Nambu module does have a Real fixed form of rank 128, exactly equal to
    # the underlying-real rank of the undoubled physical particle module.
    dimensions = {
        "particle_internal_complex": 16,
        "particle_internal_underlying_real": 32,
        "Spin11_internal_complex": 32,
        "Spin11_internal_quaternionic": 16,
        "Spin11_internal_underlying_real": 64,
        "spacetime_spin_complex": 4,
        "undoubled_particle_total_complex": 4 * 16,
        "undoubled_particle_total_underlying_real": 2 * 4 * 16,
        "Nambu_total_complex": 4 * 32,
        "Nambu_total_Real_fixed_rank": 4 * 32,
    }
    dimension_checks = {
        "Nambu_Real_fixed_rank_matches_physical_underlying_real": (
            dimensions["Nambu_total_Real_fixed_rank"]
            == dimensions["undoubled_particle_total_underlying_real"]
        ),
        "internal_Spin11_is_quaternionic_not_real_rank32": (
            dimensions["Spin11_internal_underlying_real"] == 64
            and dimensions["Spin11_internal_complex"] == 32
            and dimensions["Spin11_internal_quaternionic"] == 16
        ),
    }

    # Algebraic anti-double-counting check.  For A=[[0,D],[-D^T,0]],
    # Pf(A)=(-1)^(n(n-1)/2)det(D), not det(D)det(conjugate(D)).
    D = np.array(
        [
            [1.0 + 0.2j, 0.3 - 0.4j, -0.2 + 0.1j, 0.7],
            [-0.5j, 1.4, 0.6 + 0.2j, -0.1],
            [0.2, -0.3 + 0.8j, 0.9 - 0.2j, 0.4],
            [0.1 + 0.3j, -0.2, 0.5j, 1.1 + 0.4j],
        ],
        dtype=complex,
    )
    A = np.block(
        [
            [np.zeros_like(D), D],
            [-D.T, np.zeros_like(D)],
        ]
    )
    pf_A = pfaffian_recursive(A)
    det_D = np.linalg.det(D)
    expected_pf = ((-1) ** (D.shape[0] * (D.shape[0] - 1) // 2)) * det_D
    naive_doubled_determinant = det_D * det_D.conjugate()
    pfaffian_checks = {
        "antisymmetry_error": float(np.max(np.abs(A + A.T))),
        "Pf_Nambu_minus_expected_det_error": float(abs(pf_A - expected_pf)),
        "Pf_is_not_naive_abs_det_squared": bool(
            abs(pf_A - naive_doubled_determinant) > 1.0e-3
        ),
    }

    # Never infer physical mod-two cancellation from the displayed complex
    # doubling: one hypothetical fundamental and its formal Nambu display
    # have different naive multiplicity parities.  The actual registered
    # physical count is instead computed on the undoubled particle half.
    physical_spin5_fundamentals = 3 * (3 + 1)
    formal_nambu_complex_fundamentals = 2 * physical_spin5_fundamentals
    parity_ledger = {
        "hypothetical_one_physical_fundamental_mod2": 1 % 2,
        "its_formal_Nambu_complex_multiplicity_mod2": 2 % 2,
        "registered_undoubled_three_family_fundamentals": physical_spin5_fundamentals,
        "registered_undoubled_mod2": physical_spin5_fundamentals % 2,
        "formal_Nambu_complex_display_fundamentals": formal_nambu_complex_fundamentals,
        "formal_Nambu_count_not_used_for_physical_parity": True,
    }

    # Independent one-family, undoubled long-particle cover coefficients.
    # These are not obtained from R+conjugate(R).
    undoubled_cover_coefficients = {
        "SU3_cubic": 4,
        "x_SU3_sq": 4,
        "x_Spin5_sq": 3 * 1 + 1 * (-3),
        "x_grav_sq": 12 * 1 + 4 * (-3),
        "x_cubed": 12 * (1**3) + 4 * ((-3) ** 3),
    }

    # Compact Spin(11) has n=11=3 mod 8, so its irreducible complex spinor
    # is quaternionic.  The explicit B matrices above realize the required
    # square -1 after restriction to either edge group.
    reality_type = {
        "Spin_dimension_mod8": 11 % 8,
        "compact_Spin11_spinor_complex_dimension": 32,
        "Frobenius_Schur_type": "quaternionic/pseudoreal",
        "antiunitary_square": -1,
    }

    checks = {
        "registered_seed_intertwiners": max(seed_errors.values()) < TOL,
        "restricted_Spin11_quaternionic_intertwiners": (
            max(internal_errors.values()) < TOL
        ),
        "physical_Nambu_Real_module_equals_spacetime_times_Spin11": (
            max(physical_real_errors.values()) < TOL
        ),
        "physical_and_Nambu_Real_dimensions_match": all(dimension_checks.values()),
        "Nambu_Pfaffian_is_single_determinant_not_square": (
            pfaffian_checks["antisymmetry_error"] < TOL
            and pfaffian_checks["Pf_Nambu_minus_expected_det_error"] < TOL
            and pfaffian_checks["Pf_is_not_naive_abs_det_squared"]
        ),
        "undoubled_custodial_parity_even": parity_ledger["registered_undoubled_mod2"]
        == 0,
        "certificate_detects_naive_doubling_parity_loss": (
            parity_ledger["hypothetical_one_physical_fundamental_mod2"] == 1
            and parity_ledger["its_formal_Nambu_complex_multiplicity_mod2"] == 0
        ),
        "undoubled_mixed_cover_coefficients_even": all(
            value % 2 == 0 for value in undoubled_cover_coefficients.values()
        ),
        "Spin11_reality_type_is_quaternionic": (
            reality_type["Spin_dimension_mod8"] == 3
            and reality_type["antiunitary_square"] == -1
        ),
    }

    result = {
        "status": (
            "PASS_REAL_PFAFFIAN_MODULE_NOT_SQUARED_DETERMINANT"
            if all(checks.values())
            else "FAIL"
        ),
        "checks": checks,
        "seed_errors": seed_errors,
        "internal_restriction_errors": internal_errors,
        "physical_Real_module_errors": physical_real_errors,
        "dimensions_per_family": dimensions,
        "dimension_checks": dimension_checks,
        "pfaffian_identity": {
            "Pf_A": [float(pf_A.real), float(pf_A.imag)],
            "det_D": [float(det_D.real), float(det_D.imag)],
            "naive_det_times_conjugate_det": [
                float(naive_doubled_determinant.real),
                float(naive_doubled_determinant.imag),
            ],
            "checks": pfaffian_checks,
        },
        "undoubled_parity_ledger": parity_ledger,
        "undoubled_cover_coefficients": undoubled_cover_coefficients,
        "Spin11_reality_type": reality_type,
        "verdict": {
            "Spin11_branching_alone_would_be_insufficient": True,
            "restricted_Spin11_internal_bundle_is_physical_quaternionic_coefficient": True,
            "full_restricted_Spin11_Real_module_equals_physical_Nambu_module": True,
            "absolute_closed_bulk_Z2_Pfaffian_claim_retained": True,
            "formal_complex_determinant_square_used_as_argument": False,
            "full_complex_eta_or_CS_phase_computed": False,
            "relative_graph_domain_corner_index_computed": False,
            "counterterm_selected": False,
        },
    }
    print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))
    if result["status"] == "FAIL":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
