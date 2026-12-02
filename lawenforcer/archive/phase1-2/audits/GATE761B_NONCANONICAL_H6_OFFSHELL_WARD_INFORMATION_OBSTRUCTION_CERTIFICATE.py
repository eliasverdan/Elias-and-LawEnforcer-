#!/usr/bin/env python3
"""Executable no-fit obstruction to promoting the classical Higgs residue to H6.

This certificate checks two logically independent points.

1.  The exact free-flat Hodge/Ward pairing does not promote by a naive
    replacement d -> D_A on a generic off-shell non-Abelian background.  For
    the background-gauge Yang--Mills operators it verifies

        Delta_1 D - D Delta_0 = ad(D_nu F_{mu nu}).

    The right-hand side is nonzero on an explicit SU(2) background.  This is
    a bulk differential-intertwiner counterexample.  It neither tests nor
    falsifies the full Slavnov--Taylor/Nielsen functional identities, and it
    does not construct the actual Route-H graph domain.

2.  Constant-holonomy determinant data cannot identify the coefficient of a
    four-dimensional holonomy-gradient term.  Two periodic positive finite
    lattice functionals agree exactly on every constant holonomy while one
    has a uniform kinetic floor and the other has a positive *total
    renormalized* residue that tends to zero along the registered W family.

The second item is a logical non-identifiability witness, not a proposed or
realized UV loop completion and not a fit.  It leaves the certified tree term
unchanged; the collapsing total residue corresponds to a hypothetical finite
correction which increasingly cancels it.  It changes no Card coefficient or
gate status.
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


def commutator(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return a @ b - b @ a


def adjoint_su2(vector: np.ndarray) -> np.ndarray:
    """Adjoint SU(2) action in the real cross-product convention."""
    x, y, z = np.asarray(vector, dtype=float)
    return np.asarray(
        [[0.0, -z, y], [z, 0.0, -x], [-y, x, 0.0]], dtype=float
    )


def background_operators(
    gauge_potentials: list[np.ndarray],
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return D, Delta_0, Delta_1 and the Yang--Mills equation insertion.

    The Euclidean background-Feynman-gauge convention is

      Delta_0 = -D_rho D_rho,
      (Delta_1)_(mu nu) = Delta_0 delta_(mu nu) - 2 F_(mu nu).

    Here every D_mu and F_mu_nu is already an adjoint-representation matrix.
    """
    derivatives = [adjoint_su2(a) for a in gauge_potentials]
    dimensions = len(derivatives)
    algebra_dimension = derivatives[0].shape[0]
    curvature = [
        [commutator(derivatives[mu], derivatives[nu]) for nu in range(dimensions)]
        for mu in range(dimensions)
    ]
    delta_0 = -sum((d @ d for d in derivatives), np.zeros((3, 3)))
    delta_1 = np.zeros(
        (dimensions * algebra_dimension, dimensions * algebra_dimension),
        dtype=float,
    )
    eom = np.zeros((dimensions * algebra_dimension, algebra_dimension), dtype=float)
    for mu in range(dimensions):
        row = slice(mu * algebra_dimension, (mu + 1) * algebra_dimension)
        for nu in range(dimensions):
            col = slice(nu * algebra_dimension, (nu + 1) * algebra_dimension)
            if mu == nu:
                delta_1[row, col] += delta_0
            delta_1[row, col] -= 2.0 * curvature[mu][nu]
            eom[row, :] += commutator(derivatives[nu], curvature[mu][nu])
    gradient = np.vstack(derivatives)
    return gradient, delta_0, delta_1, eom


def ward_residual(gauge_potentials: list[np.ndarray]) -> dict[str, float]:
    gradient, delta_0, delta_1, eom = background_operators(gauge_potentials)
    residual = delta_1 @ gradient - gradient @ delta_0
    return {
        "ward_residual_frobenius_norm": float(np.linalg.norm(residual)),
        "yang_mills_eom_insertion_norm": float(np.linalg.norm(eom)),
        "operator_identity_error": float(np.linalg.norm(residual - eom)),
    }


def angular_cycle_action(theta: np.ndarray, zeta: float) -> float:
    """Large-shift-periodic nearest-neighbour holonomy-gradient action."""
    differences = np.roll(theta, -1) - theta
    return float(zeta * np.sum(1.0 - np.cos(differences)))


def angular_cycle_hessian(sites: int, zeta: float) -> np.ndarray:
    incidence = np.zeros((sites, sites), dtype=float)
    for site in range(sites):
        incidence[site, site] = -1.0
        incidence[site, (site + 1) % sites] = 1.0
    return zeta * incidence.T @ incidence


def positive_eigenvalues(matrix: np.ndarray) -> np.ndarray:
    values = np.linalg.eigvalsh(matrix)
    return values[values > TOL]


def main() -> None:
    audit_dir = Path(__file__).resolve().parent
    dependency_names = [
        "GATE761A_SYNTHETIC_VALIDATION_CARD.json",
        "GATE761B_NOFIT_LARGE_W_SCALING_FAMILY.json",
        "GATE761B_COMMON_RELATIVE_HEAT_REGULATOR_AND_HIGGS_UV_AUDIT.md",
        "GATE761B_WILSON_HIGGS_RESIDUE_LOWER_BOUND_AUDIT.md",
        "GATE761B_WILSON_HIGGS_RESIDUE_LOWER_BOUND_CERTIFICATE.py",
        "GATE761B_REPRESENTATION_RESOLVED_FLAT_BFV_LATTICE_AUDIT.md",
        "GATE761B_REPRESENTATION_RESOLVED_FLAT_BFV_LATTICE_CERTIFICATE.py",
        "GATE761B_FLAT_BFV_CONTINUUM_LIMIT_AUDIT.md",
        "GATE761B_FLAT_BFV_CONTINUUM_LIMIT_CERTIFICATE.py",
        "GATE761B_ROUTEH_Q0_RESIDUAL_AND_STABILIZER_AUDIT.md",
        "GATE761B_ROUTEH_Q0_RESIDUAL_LEDGER_CERTIFICATE.py",
        "GATE761B_UNIFORM_HIGH_SCALE_RESPONSE_DECOUPLING_AUDIT.md",
    ]
    dependencies = {name: audit_dir / name for name in dependency_names}
    missing = [name for name, path in dependencies.items() if not path.is_file()]
    if missing:
        raise AssertionError(f"missing dependencies: {missing}")

    card = json.loads(dependencies["GATE761A_SYNTHETIC_VALIDATION_CARD.json"].read_text())
    family = json.loads(
        dependencies["GATE761B_NOFIT_LARGE_W_SCALING_FAMILY.json"].read_text()
    )
    k_long = float(card["bulk_gauge"]["long"]["coefficients"]["Spin5"])
    zeta_tree_floor = 2.0 * k_long
    if abs(zeta_tree_floor - 2.0) > TOL:
        raise AssertionError("current Card no longer has the certified zeta_tree floor 2")
    if family["response_hypothesis_status"]["H6_uniform_positive_higgs_residue"].startswith("NOT EVALUABLE") is False:
        raise AssertionError("large-W sidecar no longer records H6 as open")

    # Bind the obstruction to the explicit scope of the current executables.
    scope_requirements = {
        "GATE761B_REPRESENTATION_RESOLVED_FLAT_BFV_LATTICE_CERTIFICATE.py": [
            '"nonabelian_background_Ward_identity": "NOT CLAIMED"',
            '"stratified_residual_BV_scalar_through_theta_in_piZ": "NOT CLAIMED"',
        ],
        "GATE761B_FLAT_BFV_CONTINUUM_LIMIT_CERTIFICATE.py": [
            '"background": "free and flat"',
            '"nonabelian_background": "NOT CLAIMED"',
        ],
        "GATE761B_WILSON_HIGGS_RESIDUE_LOWER_BOUND_CERTIFICATE.py": [
            '"H6_as_full_renormalized_residue_closed": False',
            '"BRST_or_gauge_fixed_quantum_two_point_function_included": False',
        ],
    }
    for name, markers in scope_requirements.items():
        source = dependencies[name].read_text(encoding="utf-8")
        absent = [marker for marker in markers if marker not in source]
        if absent:
            raise AssertionError(f"scope markers changed in {name}: {absent}")

    # Exact bulk background-gauge identity.  The commuting background is flat;
    # the second background has nonzero curvature and is off shell.  This
    # checks neither graph-domain compatibility nor the full ST/Nielsen
    # functional identity.
    flat = ward_residual(
        [np.asarray([0.0, 0.0, 1.0]), np.asarray([0.0, 0.0, 2.0])]
    )
    nonabelian = ward_residual(
        [np.asarray([1.0, 0.0, 0.0]), np.asarray([0.0, 1.0, 0.0])]
    )
    if flat["ward_residual_frobenius_norm"] > TOL:
        raise AssertionError("flat commuting Ward intertwining failed")
    if nonabelian["operator_identity_error"] > TOL:
        raise AssertionError("background-gauge Ward/EOM identity failed")
    if nonabelian["ward_residual_frobenius_norm"] < 1.0:
        raise AssertionError("non-Abelian off-shell obstruction was not witnessed")

    # Constant-background information witness.  Both completions recover the
    # same base residue, remain positive at every finite W, are exactly large-
    # shift periodic, and agree on every constant theta.  Only one has a
    # W-independent positive lower bound.
    w0 = 2.0 * math.pi
    w_values = [w0, 2.0 * w0, 4.0 * w0, 16.0 * w0, 256.0 * w0]
    sites = 8
    constant_angles = [0.0, 0.31, 1.27, math.pi, 2.0 * math.pi]
    rng = np.random.default_rng(761_606_06)
    probe = rng.uniform(-math.pi, math.pi, size=sites)
    shifts = 2.0 * math.pi * rng.integers(-3, 4, size=sites)
    completion_rows = []
    maximum_constant_difference = 0.0
    maximum_large_shift_error = 0.0
    for w in w_values:
        zeta_uniform = zeta_tree_floor
        zeta_collapsing = zeta_tree_floor * w0 / w
        row = {
            "W": w,
            "uniform_residue": zeta_uniform,
            "collapsing_residue": zeta_collapsing,
            "collapsing_finite_correction_relative_to_tree": (
                zeta_collapsing - zeta_tree_floor
            ),
        }
        for theta0 in constant_angles:
            constant = np.full(sites, theta0)
            a = angular_cycle_action(constant, zeta_uniform)
            b = angular_cycle_action(constant, zeta_collapsing)
            maximum_constant_difference = max(maximum_constant_difference, abs(a - b))
            if max(abs(a), abs(b)) > TOL:
                raise AssertionError("a constant holonomy acquired gradient action")
        for zeta in (zeta_uniform, zeta_collapsing):
            maximum_large_shift_error = max(
                maximum_large_shift_error,
                abs(
                    angular_cycle_action(probe + shifts, zeta)
                    - angular_cycle_action(probe, zeta)
                ),
            )
            positive = positive_eigenvalues(angular_cycle_hessian(sites, zeta))
            if len(positive) != sites - 1 or positive[0] <= 0.0:
                raise AssertionError("a witness completion is not positive modulo global shift")
        completion_rows.append(row)
    if maximum_constant_difference > TOL or maximum_large_shift_error > TOL:
        raise AssertionError("constant-background equality or large-shift periodicity failed")

    uniform_minimum = min(row["uniform_residue"] for row in completion_rows)
    sampled_collapsing_minimum = min(
        row["collapsing_residue"] for row in completion_rows
    )
    if uniform_minimum < zeta_tree_floor - TOL:
        raise AssertionError("uniform witness lost its floor")
    if sampled_collapsing_minimum >= 0.01 * zeta_tree_floor:
        raise AssertionError("collapsing witness did not approach zero on the fixed sequence")

    result = {
        "certificate": "GATE761B_NONCANONICAL_H6_OFFSHELL_WARD_INFORMATION_OBSTRUCTION",
        "result": "PASS_DECISIVE_OBSTRUCTION__CLASSICAL_FLOOR_RETAINED__RENORMALIZED_H6_NOT_DERIVABLE_FROM_CURRENT_DATA",
        "classical_input": {
            "integrated_long_Spin5_coefficient": k_long,
            "certified_tree_residue_floor": zeta_tree_floor,
            "classical_floor_changed": False,
        },
        "nonabelian_ward_pilot": {
            "operator_identity": "Delta_1 D - D Delta_0 = ad(D_nu F_mu_nu)",
            "flat_commuting_background": flat,
            "off_shell_nonabelian_background": nonabelian,
            "conventional_eom_sign_note": "D_nu F_mu_nu = -D_nu F_nu_mu; the on-shell zero condition is unchanged",
            "verdict": "naive free-flat bulk Hodge intertwining is invalid off shell; this does not test or falsify the full Slavnov-Taylor/Nielsen identities",
            "actual_RouteH_graph_domain_computed": False,
            "full_Slavnov_Taylor_or_Nielsen_identity_tested": False,
        },
        "constant_background_information_witness": {
            "four_dimensional_sites": sites,
            "periodic_functional": "S_zeta=zeta*sum_x[1-cos(theta_(x+1)-theta_x)]",
            "base_W": w0,
            "rows": completion_rows,
            "maximum_constant_background_difference": maximum_constant_difference,
            "maximum_independent_2pi_shift_error": maximum_large_shift_error,
            "uniform_completion_sampled_lower_bound": uniform_minimum,
            "collapsing_completion_sampled_minimum": sampled_collapsing_minimum,
            "collapsing_completion_exact_infimum_for_W_ge_W0": 0.0,
            "interpretation": "the two positive periodic total derivative functionals are identical on every constant holonomy; constant-theta determinant data cannot select the renormalized H6 residue",
            "not_a_candidate_completion_or_fit": True,
            "realizable_UV_loop_completion_constructed": False,
        },
        "retained_results_at_stated_scope": {
            "classical_H6_input": True,
            "conditional_local_Wilson_mass_counterterm_exclusion_if_common_transport_hypotheses_hold": True,
            "free_flat_finite_cutoff_Hodge_pairing": True,
        },
        "current_data_do_not_suffice_for": {
            "external_momentum_Higgs_two_point_slope": True,
            "off_shell_nonabelian_Slavnov_Taylor_identity": True,
            "stratified_residual_Haar_collective_coordinate_scalar": True,
            "uniform_renormalized_H6_lower_bound": True,
        },
        "minimum_next_operator_data": [
            "a slowly varying theta(x) or one nonzero external-momentum insertion",
            "the curvature-complete background-field vector operator with ghost, antighost and retained B on one common cutoff",
            "a BRST-complete construction in which the full finite-cutoff Slavnov-Taylor/Nielsen identities are explicitly verified",
            "one renormalization condition for the allowed F_mu5 kinetic coefficient",
            "the stratified residual BV/Haar/collective-coordinate pushforward",
            "a W-uniform lower-bound proof after continuum and regulator removal",
        ],
        "scope": {
            "new_physical_coefficients": 0,
            "observed_data_used": [],
            "coefficient_fit_or_search": False,
            "canonical_or_frozen_files_changed": False,
            "physical_loop_correction_computed": False,
            "H6_closed": False,
            "gate_761b_reentry_licensed": False,
        },
        "dependency_sha256": {
            name: sha256(path) for name, path in dependencies.items()
        },
        "script_sha256": sha256(Path(__file__).resolve()),
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
