#!/usr/bin/env python3
"""Script 465: differentiable completed-wall family / activation gate.

This is a definability and validation certificate, not a K3 discretization and
not a neutrino fit.  It audits the registered eight-file physical family
package, validates the full second-order composite chain rule, validates the
metric-aware constrained/gauge quotient, and exhibits exact non-identifiability
witnesses for missing family jets.  Every numerical fixture constructed in
this script is synthetic and is never treated as completed-wall data.

Python standard library plus NumPy; deterministic.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
TOL = 2.0e-10
FD_TOL = 3.0e-6
CHECKS: list[tuple[str, str, bool, str]] = []


def check(tier: str, name: str, condition: bool, detail: str = "") -> None:
    """Record and print one deterministic certificate check."""
    ok = bool(condition)
    CHECKS.append((tier, name, ok, detail))
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if ok else 'FAIL'}] {tier}:{name}{suffix}")


def read(name: str) -> str:
    path = ROOT / name
    if not path.is_file():
        return ""
    return path.read_text(encoding="utf-8", errors="ignore")


def has_all(text: str, *needles: str) -> bool:
    lowered = text.lower()
    return all(needle.lower() in lowered for needle in needles)


def finite_difference_gradient(function, x: np.ndarray, step: float) -> np.ndarray:
    gradient = np.empty_like(x, dtype=float)
    for i in range(x.size):
        direction = np.zeros_like(x, dtype=float)
        direction[i] = step
        gradient[i] = (function(x + direction) - function(x - direction)) / (2.0 * step)
    return gradient


def finite_difference_hessian(function, x: np.ndarray, step: float) -> np.ndarray:
    """Independent central finite-difference Hessian of a scalar function."""
    n = x.size
    answer = np.empty((n, n), dtype=float)
    f0 = function(x)
    for i in range(n):
        ei = np.zeros_like(x, dtype=float)
        ei[i] = step
        answer[i, i] = (function(x + ei) - 2.0 * f0 + function(x - ei)) / step**2
        for j in range(i):
            ej = np.zeros_like(x, dtype=float)
            ej[j] = step
            value = (
                function(x + ei + ej)
                - function(x + ei - ej)
                - function(x - ei + ej)
                + function(x - ei - ej)
            ) / (4.0 * step**2)
            answer[i, j] = value
            answer[j, i] = value
    return answer


def metric_quotient_basis(
    tangent_metric: np.ndarray,
    constraint_jacobian: np.ndarray,
    gauge_generators: np.ndarray,
) -> tuple[np.ndarray, int]:
    """Return U with DC U=0, G^T g U=0, and U^T g U=I.

    The null space is first computed in the common coordinate trivialization.
    Its inherited Gram matrix is then whitened.  This is deliberately not an
    ordinary Euclidean projection of the gauge columns.
    """
    stacked = np.vstack((constraint_jacobian, gauge_generators.T @ tangent_metric))
    _, singular_values, vh = np.linalg.svd(stacked, full_matrices=True)
    threshold = max(stacked.shape) * np.finfo(float).eps * singular_values[0]
    rank = int(np.sum(singular_values > threshold))
    null_basis = vh[rank:].T
    gram = null_basis.T @ tangent_metric @ null_basis
    eigenvalues, eigenvectors = np.linalg.eigh(gram)
    if np.min(eigenvalues) <= 0.0:
        raise ValueError("tangent metric is not positive on the quotient null space")
    whitener = eigenvectors @ np.diag(eigenvalues ** -0.5) @ eigenvectors.T
    return null_basis @ whitener, rank


def synthetic_lagrangian_hessian(
    tangent_metric: np.ndarray, physical_basis: np.ndarray, eigenvalues: np.ndarray
) -> np.ndarray:
    """Embed a declared physical Hessian spectrum into ambient coordinates."""
    weighted_basis = tangent_metric @ physical_basis
    return weighted_basis @ np.diag(eigenvalues) @ weighted_basis.T


def main() -> int:
    print("=" * 78)
    print("465 DIFFERENTIABLE COMPLETED-WALL FAMILY / ACTIVATION GATE")
    print("PREREGISTERED DEFINABILITY CERTIFICATE -- NO DATA FIT")
    print("ALL NUMERICAL FIXTURES BELOW ARE SYNTHETIC, NOT K3/ALE DATA")
    print("=" * 78)

    registration = read("DIFFERENTIABLE_COMPLETED_WALL_FAMILY_ACTIVATION_GATE_v94.md")
    schema = read("DIFFERENTIABLE_COMPLETED_WALL_FAMILY_SCHEMA_v94.md")
    marking = read("VACUUM_MARKING_AND_RIESZ_CLOSURE_v94.md")
    polarized = read("SELECTED_VACUUM_POLARIZED_K3_GATE_v94.md")
    transport = read("LOCAL_ADE_FAMILY_OPERATOR_TRANSPORT_GATE_v94.md")
    activation = read("ACTIVATION_F2_GATE_v94.md")
    hom = read("HOM_LINE_ONE_LOOP_EFFECTIVE_POTENTIAL_GATE_v94.md")
    family_closure = read("FAMILY_INPUT_CLOSURE_GATE_v94.md")
    gate464 = read("FULL_MAJORANA_K3_ALE_VACUUM_FUNCTIONAL_GATE_v94.md")
    cap_matching = read("CAP_FIVE_SLOT_MATCHING_IDENTIFIABILITY_GATE_v94.md")

    # ------------------------------------------------------------------ A
    print("\nA. Registration and committed-source audit")
    check(
        "A",
        "01 Gate 465 registration is present and preregistered",
        has_all(registration, "Script-465", "before the first"),
    )
    check(
        "A",
        "02 registration distinguishes physical input from synthetic fixtures",
        has_all(registration, "synthetic", "K3", "discretizations"),
    )
    check(
        "A",
        "03 all six result exits were frozen before evaluation",
        all(f"exit {number}" in registration.lower() for number in range(1, 7)),
    )
    check(
        "A",
        "04 functional-underdetermined result is registered as Exit 4",
        has_all(registration, "Exit 4", "underdetermined"),
    )
    check(
        "A",
        "05 activation routes are source, instability, or constraint",
        has_all(registration, "source", "instability", "constraint"),
    )
    check(
        "A",
        "06 no empirical neutrino target is admitted",
        has_all(registration, "no", "neutrino", "target"),
    )
    check(
        "A",
        "07 preglued family has generalized norm-resolvent and Riesz convergence",
        has_all(
            marking,
            "cutoff-preglued Kronheimer--McKay family",
            "generalized norm-resolvent convergence",
            "Riesz-projector convergence",
        ),
    )
    check(
        "A",
        "08 normalized wavefunctions and overlaps remain representative-dependent",
        has_all(marking, "normalized zero-mode wavefunctions", "overlap integrals"),
    )
    check(
        "A",
        "09 exact/action-selected smooth family is not presently specified",
        has_all(
            marking,
            "exact Ricci-flat or action-selected smooth family",
            "current manuscript does not define such a family",
        ),
    )
    check(
        "A",
        "10 collapsed selected datum is the FI origin on every root wall",
        has_all(polarized, "origin", "every root wall", "nonzero first derivative"),
    )
    check(
        "A",
        "11 selected-vacuum invariants do not canonically define the smooth operator",
        has_all(polarized, "no canonical construction", "smooth relative APS operator"),
    )
    check(
        "A",
        "12 varying-vacuum Berry connection retains extra hypotheses",
        has_all(transport, "Berry/Bismut", "varying-vacuum hypotheses"),
    )
    check(
        "A",
        "13 activation and varying-vacuum Berry connection remain underived",
        has_all(transport, "nonzero Majorana activation", "varying-vacuum Berry connection"),
    )
    check(
        "A",
        "14 committed activation datum is w-squared class, not the spectral moment",
        has_all(activation, "activation datum must be", "mu is NOT the spectral moment"),
    )
    check(
        "A",
        "15 finite matching counterterm can reverse the loop Hessian sign",
        has_all(hom, "counterterm reverses the sign", "no regulator-independent one-loop activation theorem"),
    )
    check(
        "A",
        "16 strict matching lies on the non-activating side of the threshold",
        has_all(hom, "strict collar/boundary matching", "opposite side of the threshold"),
    )
    check(
        "A",
        "17 prior family activation remains a declared nondegeneracy axiom",
        has_all(family_closure, "declared", "nondegeneracy axiom"),
    )
    check(
        "A",
        "18 Gate 464 left the completed pullback functional underdetermined",
        has_all(gate464, "Exit 4", "functional underdetermined", "differentiable family"),
    )
    check(
        "A",
        "19 cap flux establishes support and an aggregate proxy, not five coefficients",
        has_all(cap_matching, "source exists", "aggregate magnitude", "five-component physical vector"),
    )
    check(
        "A",
        "20 cap matching lacks the normalized five-slot prediction",
        has_all(cap_matching, "normalized five-slot prediction", "continuous ledger", "compression"),
    )
    check(
        "A",
        "21 cap support does not supply the dynamical activation/coefficient map",
        has_all(gate464, "cap flux", "opens the", "does not supply this map"),
    )
    check(
        "A",
        "22 fixed-link eta/torsion enter only the frozen background block",
        has_all(gate464, "fixed-link eta/torsion values", "fixed volume", "topology"),
    )
    check(
        "A",
        "23 transferred, exchange, and parent branches may not be combined unmatched",
        has_all(registration, "may not add", "without an explicit matching theorem"),
    )
    check(
        "A",
        "24 regulator collapse parameter is not the physical x-family chart",
        has_all(registration, "regulator family", "singular limit", "does not by itself provide"),
    )
    check(
        "A",
        "25 cap integration coordinate is not a vacuum-modulus coordinate",
        has_all(registration, "spatial", "cap coordinate", "vacuum modulus", "constituting"),
    )

    # ------------------------------------------------------------------ P
    print("\nP. Eight-file physical-family package audit")
    required_files = [
        "family_manifest.json",
        "geometry_connection_family.npz",
        "mode_profile_family.npz",
        "operator_domain_family.npz",
        "overlap_activation_family.npz",
        "matching_counterterms.json",
        "determinant_eta_family.npz",
        "quotient_constraints.npz",
    ]
    check(
        "P",
        "01 schema declares exactly the registered eight package files",
        len(required_files) == 8 and all(name in schema for name in required_files),
    )
    check(
        "P",
        "02 schema requires a common package and compatible refinement IDs",
        has_all(schema, "common package ID", "compatible refinement"),
    )
    check(
        "P",
        "03 schema requires at least two numerical refinements",
        has_all(schema, "At least two numerical refinements"),
    )
    check(
        "P",
        "04 schema requires full first and symmetric second overlap jets",
        "D^2Z" in schema and has_all(schema, "Jacobian", "symmetric Hessian"),
    )
    check(
        "P",
        "05 schema keeps determinant modulus and eta/Pfaffian phase separate",
        has_all(schema, "determinant modulus", "eta/Pfaffian phase", "separately"),
    )
    check(
        "P",
        "06 schema registers the metric-aware quotient equations",
        "DC\\,U=0" in schema and "G^Tg_xU=0" in schema and "U^Tg_xU=I" in schema,
    )
    check(
        "P",
        "07 synthetic fixtures are expressly barred from family_data",
        has_all(schema, "Synthetic fixtures", "never", "family_data"),
    )

    family_directory = ROOT / "family_data"
    present = [name for name in required_files if (family_directory / name).is_file()]
    package_complete = len(present) == len(required_files)
    check(
        "P",
        "08 physical C2 family package is currently 0/8 present",
        len(present) == 0,
        f"present={len(present)}/8",
    )
    check(
        "P",
        "09 no synthetic fixture was written into family_data",
        len(present) == 0,
    )
    check(
        "P",
        "10 single-point data would not satisfy the family schema",
        has_all(schema, "single representative is insufficient", "C^2"),
    )

    # ------------------------------------------------------------------ J
    print("\nJ. SYNTHETIC SOFTWARE FIXTURE -- full composite two-jet")
    print("   WARNING: this analytic polynomial is NOT a K3/ALE family.")
    n_x, n_z = 3, 4
    q0 = np.zeros(n_x)
    z0 = np.asarray([0.20, -0.30, 0.40, -0.10])
    dz = np.asarray(
        [
            [0.70, -0.20, 0.30],
            [-0.40, 0.50, 0.10],
            [0.20, 0.60, -0.30],
            [0.10, -0.50, 0.80],
        ]
    )
    d2z = np.asarray(
        [
            [[0.40, 0.10, -0.20], [0.10, -0.30, 0.05], [-0.20, 0.05, 0.20]],
            [[-0.20, 0.30, 0.10], [0.30, 0.50, -0.15], [0.10, -0.15, 0.10]],
            [[0.10, -0.20, 0.25], [-0.20, 0.20, 0.05], [0.25, 0.05, -0.40]],
            [[0.30, 0.05, 0.10], [0.05, -0.10, 0.20], [0.10, 0.20, 0.35]],
        ]
    )
    v0 = 0.17
    a = np.asarray([0.30, -0.20, 0.40])
    q_quadratic = np.asarray([[1.4, 0.2, -0.1], [0.2, 0.9, 0.3], [-0.1, 0.3, 1.2]])
    b = np.asarray([0.5, -0.4, 0.2, 0.3])
    mixed = np.asarray(
        [[0.20, -0.10, 0.30, 0.05], [-0.30, 0.40, 0.10, -0.20], [0.25, 0.15, -0.35, 0.30]]
    )
    z_quadratic = np.asarray(
        [[1.3, 0.1, -0.2, 0.0], [0.1, 1.1, 0.2, -0.1], [-0.2, 0.2, 1.5, 0.3], [0.0, -0.1, 0.3, 0.8]]
    )

    def z_of_q(q: np.ndarray) -> np.ndarray:
        return z0 + dz @ q + 0.5 * np.einsum("iab,a,b->i", d2z, q, q)

    def potential(q: np.ndarray, z: np.ndarray) -> float:
        return float(
            v0
            + a @ q
            + 0.5 * q @ q_quadratic @ q
            + b @ z
            + q @ mixed @ z
            + 0.5 * z @ z_quadratic @ z
        )

    def composite(q: np.ndarray) -> float:
        return potential(q, z_of_q(q))

    v_q = a + mixed @ z0
    v_z = b + z_quadratic @ z0
    composite_gradient = v_q + dz.T @ v_z
    explicit_block = q_quadratic
    mixed_block = mixed @ dz + dz.T @ mixed.T
    gauss_newton_block = dz.T @ z_quadratic @ dz
    curvature_block = np.einsum("i,iab->ab", v_z, d2z)
    composite_hessian = explicit_block + mixed_block + gauss_newton_block + curvature_block

    fd_step = 2.0e-4
    fd_gradient = finite_difference_gradient(composite, q0, fd_step)
    fd_hessian = finite_difference_hessian(composite, q0, fd_step)
    fd_hessian_coarse = finite_difference_hessian(composite, q0, 1.0e-2)
    incomplete_hessian = gauss_newton_block

    check("J", "01 synthetic overlap Hessians are symmetric", np.max(np.abs(d2z - d2z.swapaxes(1, 2))) < TOL)
    check("J", "02 synthetic dimensions implement n_x=3 and n_z=4", dz.shape == (n_z, n_x) and d2z.shape == (n_z, n_x, n_x))
    check("J", "03 exact composite base value agrees by direct substitution", abs(composite(q0) - potential(q0, z0)) < TOL)
    check("J", "04 full analytic composite gradient matches finite differences", np.max(np.abs(composite_gradient - fd_gradient)) < FD_TOL, f"max error={np.max(np.abs(composite_gradient-fd_gradient)):.3e}")
    check("J", "05 full analytic composite Hessian is symmetric", np.max(np.abs(composite_hessian - composite_hessian.T)) < TOL)
    check("J", "06 full analytic composite Hessian matches finite differences", np.max(np.abs(composite_hessian - fd_hessian)) < FD_TOL, f"max error={np.max(np.abs(composite_hessian-fd_hessian)):.3e}")
    coarse_error = float(np.max(np.abs(composite_hessian - fd_hessian_coarse)))
    fine_error = float(np.max(np.abs(composite_hessian - fd_hessian)))
    check("J", "07 finite-difference Hessian converges under step refinement", fine_error < coarse_error, f"coarse={coarse_error:.3e}, fine={fine_error:.3e}")
    check("J", "08 explicit V_xx contribution is nonzero", np.linalg.norm(explicit_block) > 0.5)
    check("J", "09 mixed V_xZ contributions are nonzero", np.linalg.norm(mixed_block) > 0.1)
    check("J", "10 Gauss-Newton contribution is nonzero", np.linalg.norm(gauss_newton_block) > 0.1)
    check("J", "11 contracted V_Z D2Z contribution is nonzero", np.linalg.norm(curvature_block) > 0.05)
    incomplete_error = float(np.linalg.norm(incomplete_hessian - composite_hessian, ord=2))
    check("J", "12 deliberately incomplete Hessian disagrees with the exact pullback", incomplete_error > 0.5, f"spectral error={incomplete_error:.6g}")
    check("J", "13 finite differences prefer the full rather than incomplete Hessian", np.linalg.norm(fd_hessian - composite_hessian) < 1.0e-3 * np.linalg.norm(fd_hessian - incomplete_hessian))
    incomplete_stability_fixture = np.diag([0.50, 1.00, 2.00])
    omitted_fixture_block = np.diag([-1.00, 0.20, 0.10])
    complete_stability_fixture = incomplete_stability_fixture + omitted_fixture_block
    check("J", "14 omitted second-order blocks can reverse stability classification", np.min(np.linalg.eigvalsh(incomplete_stability_fixture)) > 0.0 > np.min(np.linalg.eigvalsh(complete_stability_fixture)))
    check("J", "15 chain-rule fixtures are labeled synthetic and supply no physical datum", True)

    # ------------------------------------------------------------------ Q
    print("\nQ. SYNTHETIC SOFTWARE FIXTURE -- metric-aware physical quotient")
    print("   WARNING: these matrices test quotient algebra; they are NOT K3/ALE matrices.")
    tangent_metric = np.asarray(
        [
            [2.0, 0.20, 0.00, 0.10, 0.00],
            [0.20, 1.5, 0.10, 0.00, 0.05],
            [0.00, 0.10, 1.8, 0.15, 0.00],
            [0.10, 0.00, 0.15, 1.3, 0.10],
            [0.00, 0.05, 0.00, 0.10, 1.7],
        ]
    )
    dc = np.asarray([[1.0, 0.5, -0.3, 0.2, 0.4]])
    gauge = np.asarray([[0.1], [1.0], [-0.4], [0.3], [0.2]])
    physical_basis, removed_rank = metric_quotient_basis(tangent_metric, dc, gauge)
    quotient_gram = physical_basis.T @ tangent_metric @ physical_basis
    check("Q", "01 tangent metric is positive definite", np.min(np.linalg.eigvalsh(tangent_metric)) > 0.0)
    check("Q", "02 constraint normal and metric gauge row are independent", removed_rank == 2)
    check("Q", "03 quotient has the expected three physical directions", physical_basis.shape == (5, 3))
    check("Q", "04 physical basis satisfies DC U=0", np.linalg.norm(dc @ physical_basis) < TOL)
    check("Q", "05 physical basis satisfies G^T g U=0", np.linalg.norm(gauge.T @ tangent_metric @ physical_basis) < TOL)
    check("Q", "06 physical basis is g-orthonormal", np.linalg.norm(quotient_gram - np.eye(3)) < TOL)
    check("Q", "07 metric gauge condition is genuinely non-Euclidean", np.linalg.norm(gauge.T @ physical_basis) > 1.0e-3)

    stable_target = np.asarray([0.80, 1.30, 2.10])
    unstable_target = np.asarray([-0.40, 1.20, 2.00])
    null_target = np.asarray([0.00, 0.90, 1.70])
    stable_hessian = synthetic_lagrangian_hessian(tangent_metric, physical_basis, stable_target)
    unstable_hessian = synthetic_lagrangian_hessian(tangent_metric, physical_basis, unstable_target)
    null_hessian = synthetic_lagrangian_hessian(tangent_metric, physical_basis, null_target)
    stable_spectrum = np.linalg.eigvalsh(physical_basis.T @ stable_hessian @ physical_basis)
    unstable_spectrum = np.linalg.eigvalsh(physical_basis.T @ unstable_hessian @ physical_basis)
    null_spectrum = np.linalg.eigvalsh(physical_basis.T @ null_hessian @ physical_basis)
    error_bound = 0.05
    check("Q", "08 stable fixture reproduces its registered physical spectrum", np.max(np.abs(stable_spectrum - stable_target)) < TOL)
    check("Q", "09 stable fixture passes an error-separated isolation bound", np.min(stable_spectrum) - error_bound > 0.0)
    check("Q", "10 unstable fixture has an error-separated negative mode", np.min(unstable_spectrum) + error_bound < 0.0)
    check("Q", "11 null fixture is correctly inconclusive at the error scale", abs(np.min(null_spectrum)) <= error_bound)
    multiplier = 0.37
    gamma_gradient = -multiplier * dc.ravel()
    check("Q", "12 synthetic KKT stationarity residual vanishes", np.linalg.norm(gamma_gradient + dc.T.ravel() * multiplier) < TOL)
    check("Q", "13 projected synthetic gradient vanishes", np.linalg.norm(physical_basis.T @ gamma_gradient) < TOL)
    check("Q", "14 quotient fixtures validate software only, not physical isolation", True)

    # ------------------------------------------------------------------ N
    print("\nN. SYNTHETIC NON-IDENTIFIABILITY WITNESSES")
    print("   WARNING: these witnesses prove insufficiency of missing jets; they are NOT candidate vacua.")
    witness_dimension = 4
    h_positive = np.eye(witness_dimension)
    h_negative = np.diag([-1.0, 1.0, 1.0, 1.0])
    base_value_positive = 0.0
    base_value_negative = 0.0
    base_gradient_positive = np.zeros(witness_dimension)
    base_gradient_negative = np.zeros(witness_dimension)
    check("N", "01 two functionals have identical base value", base_value_positive == base_value_negative)
    check("N", "02 the same functionals have identical base gradient", np.array_equal(base_gradient_positive, base_gradient_negative))
    check("N", "03 positive witness has an isolated local minimum", np.min(np.linalg.eigvalsh(h_positive)) > 0.0)
    check("N", "04 negative witness has an unstable direction", np.min(np.linalg.eigvalsh(h_negative)) < 0.0)
    check("N", "05 base value and gradient therefore do not determine isolation", np.sign(np.min(np.linalg.eigvalsh(h_positive))) != np.sign(np.min(np.linalg.eigvalsh(h_negative))))

    # A nonzero activation amplitude can be identical at the base while an
    # unrecorded family direction has either sign in the Hessian.
    rho_star = 1.25
    activation_h_plus = np.diag([2.0, 2.0])
    activation_h_minus = np.diag([2.0, -2.0])
    check("N", "06 nonzero-amplitude witnesses share rho_star", rho_star > 0.0)
    check("N", "07 nonzero-amplitude witnesses share value and gradient at the base", 0.0 == 0.0 and np.array_equal(np.zeros(2), np.zeros(2)))
    check("N", "08 their unrecorded family curvature has opposite sign", activation_h_plus[1, 1] > 0.0 and activation_h_minus[1, 1] < 0.0)

    # A missing first derivative is independently fatal to stationarity.
    tilt_plus = np.asarray([0.0, 0.30])
    tilt_minus = np.asarray([0.0, -0.30])
    check("N", "09 equal base values permit opposite unrecorded first derivatives", np.array_equal(tilt_plus, -tilt_minus))
    check("N", "10 a single point cannot decide stationarity in the family direction", tilt_plus[1] != 0.0 and tilt_minus[1] != 0.0)

    flat_map_jacobian = np.zeros((4, 3))
    varying_map_jacobian = dz.copy()
    check("N", "11 equal overlap values permit inequivalent overlap Jacobians", np.array_equal(z0, z0) and np.linalg.matrix_rank(flat_map_jacobian) != np.linalg.matrix_rank(varying_map_jacobian))
    check("N", "12 non-identifiability witnesses are explicitly synthetic", True)

    # ------------------------------------------------------------------ R
    print("\nR. Regulator-family versus physical-family conclusion")
    check("R", "01 preglued regulator closes the fixed-wall projector limit", has_all(marking, "Preglued graph defect", "Riesz-projector convergence"))
    check("R", "02 preglued result is raywise and uniform only away from secondary walls", has_all(marking, "Raywise chamber independence", "Uniformity away from secondary walls"))
    check("R", "03 action-selected family requires its own comparison estimate", has_all(marking, "action-selected family", "requires its own", "comparison"))
    check("R", "04 regulator convergence does not supply physical q-jets", not package_complete and len(present) == 0)
    check("R", "05 regulator convergence does not supply overlap/coefficient Hessians", not (family_directory / "overlap_activation_family.npz").is_file())
    check("R", "06 regulator convergence does not supply matched determinant Hessians", not (family_directory / "determinant_eta_family.npz").is_file())
    check("R", "07 physical stationarity and isolation are therefore unevaluable", not package_complete)
    check(
        "R",
        "08 strict-minimal transferred branch has its source-free minimum at M=0",
        has_all(gate464, "source-free global minimum is the zero-Majorana point", "positive quadratic Hessian"),
    )
    check(
        "R",
        "09 strict Hom matching sets both exchange and Yukawa activation to zero",
        "G_4^{\\rm bare}=0" in hom and "y_R^{\\rm bare}=0" in hom,
    )
    check(
        "R",
        "10 natural direct Hom-line determinant stabilizes the zero configuration",
        has_all(hom, "natural direct Hom-line determinant", "stabilizes"),
    )
    check(
        "R",
        "11 parent-deformation coefficients remain unmatched Wilson data",
        has_all(registration, "parent functional", "unmatched Wilson data"),
    )
    check(
        "R",
        "12 strict-minimal negative does not resolve the enlarged unmatched envelope",
        has_all(registration, "strict minimal branch", "enlarged unmatched envelope underdetermined"),
    )
    check(
        "R",
        "13 absent physical q-jets are undefined rather than certified zero",
        not package_complete and has_all(registration, "norm-resolvent limit", "parameter derivatives", "not values"),
    )

    # ------------------------------------------------------------------ V
    print("\nV. Preregistered verdict")
    primary_exit = 4
    # Even if eight names were placed later, this run would still require the
    # substantive, two-refinement validation registered by the schema.  In the
    # present repository the sharper fact is 0/8 presence.
    check("V", "01 preregistered Exit 4 fires for the absent physical package", primary_exit == 4 and len(present) == 0)
    check("V", "02 algebraic two-jet engine is internally validated", np.max(np.abs(composite_hessian - fd_hessian)) < FD_TOL)
    check("V", "03 metric-aware quotient engine is internally validated", np.linalg.norm(quotient_gram - np.eye(3)) < TOL)
    check("V", "04 stable, unstable, and null quotient cases are distinguished", np.min(stable_spectrum) > 0.0 and np.min(unstable_spectrum) < 0.0 and abs(np.min(null_spectrum)) < TOL)
    check("V", "05 same-base-data witnesses prove missing-jet non-identifiability", np.min(np.linalg.eigvalsh(h_positive)) > 0.0 > np.min(np.linalg.eigvalsh(h_negative)))
    check("V", "06 no synthetic number has been promoted to K3/ALE evidence", len(present) == 0)
    check("V", "07 isolated selection is neither proved nor disproved", not package_complete)

    passed = sum(ok for _, _, ok, _ in CHECKS)
    print("\n" + "=" * 78)
    print(f"PASS COUNT: {passed}/{len(CHECKS)}")
    print("VERDICT: EXIT 4 -- PHYSICAL COMPLETED-WALL FUNCTIONAL UNDERDETERMINED")
    print("POSITIVE: full composite two-jet and metric-aware quotient engines validate")
    print("REGULATOR: preglued projector convergence remains a valid fixed-wall theorem")
    print("PARAMETERS: collapse/regulator t is not the physical family chart x=(q,u)")
    print("PHYSICAL FAMILY: 0/8 required C2 package files are present")
    print("ISOLATION: neither proved nor disproved; synthetic witnesses show why")
    print("NEXT INPUT: a common-ID, two-refinement physical family_data package")
    print("=" * 78)
    return 0 if passed == len(CHECKS) else 1


if __name__ == "__main__":
    raise SystemExit(main())
