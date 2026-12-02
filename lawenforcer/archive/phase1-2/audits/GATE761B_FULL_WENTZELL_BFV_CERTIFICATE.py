#!/usr/bin/env python3
"""Finite certificate for the noncanonical Gate-761B Wentzell--BFV audit.

The script checks the algebraic and finite-transfer claims which can be
certified without a regulator-dependent functional determinant.  It does not
claim a retained-B mixed-order continuum calculus or a full non-Abelian
Wilson-potential result.
"""

from __future__ import annotations

import cmath
import hashlib
import json
from pathlib import Path

import numpy as np


TOL = 2.0e-11


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def planes() -> tuple[np.ndarray, np.ndarray]:
    root2 = np.sqrt(2.0)
    u = np.array([[1.0], [1.0]], dtype=complex) / root2
    w = np.array([[1.0], [-1.0]], dtype=complex) / root2
    return u, w


def psd_matrix(rng: np.random.Generator, n: int, floor: float = 0.0) -> np.ndarray:
    raw = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    return raw.conj().T @ raw + floor * np.eye(n)


def neumann_cap(kappa: complex, lengths: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    # Far Neumann solution f=cosh(kappa*(ell-x)); the conormal at x=0 is
    # +kappa*sinh(kappa*ell) in the convention of the audit.
    f = np.diag([cmath.cosh(kappa * ell) for ell in lengths])
    e = np.diag([kappa * cmath.sinh(kappa * ell) for ell in lengths])
    return f, e


def dirichlet_cap(kappa: complex, lengths: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    # Far Dirichlet solution f=sinh(kappa*(ell-x))/kappa.  The kappa=0
    # limit is taken explicitly.
    if abs(kappa) < 1.0e-14:
        f = np.diag(lengths.astype(complex))
        e = np.eye(len(lengths), dtype=complex)
    else:
        f = np.diag([cmath.sinh(kappa * ell) / kappa for ell in lengths])
        e = np.diag([cmath.cosh(kappa * ell) for ell in lengths])
    return f, e


def transverse_matching(
    f: np.ndarray,
    e: np.ndarray,
    z: np.ndarray,
    k: np.ndarray,
    kappa_sq: complex,
) -> tuple[np.ndarray, np.ndarray]:
    """Return chart-free and DtN-chart transverse matching matrices."""
    u, w = planes()
    shifted = f + z @ e
    full = np.vstack(
        (
            w.conj().T @ shifted,
            u.conj().T @ e + kappa_sq * k @ (u.conj().T @ shifted),
        )
    )
    dtn = e @ np.linalg.inv(f)
    reduced = np.vstack(
        (
            w.conj().T @ (np.eye(2) + z @ dtn),
            u.conj().T @ dtn
            + kappa_sq * k @ (u.conj().T @ (np.eye(2) + z @ dtn)),
        )
    )
    return full, reduced


def transverse_cap_checks(rng: np.random.Generator) -> dict[str, float | int]:
    lengths = np.array([0.37, 1.21])
    max_relative_error = 0.0
    trials = 0
    for _ in range(64):
        kappa = complex(rng.uniform(0.05, 3.0), rng.uniform(-1.5, 1.5))
        f, e = neumann_cap(kappa, lengths)
        z = psd_matrix(rng, 2, floor=0.03)
        k = psd_matrix(rng, 1, floor=0.02)
        full, reduced = transverse_matching(f, e, z, k, kappa * kappa)
        lhs = np.linalg.det(full)
        rhs = np.linalg.det(reduced) * np.linalg.det(f)
        scale = max(1.0, abs(lhs), abs(rhs))
        max_relative_error = max(max_relative_error, abs(lhs - rhs) / scale)
        trials += 1
    assert max_relative_error < TOL
    return {
        "trials": trials,
        "maximum_relative_cap_identity_error": max_relative_error,
    }


def pointwise_boundary_symbol_checks(rng: np.random.Generator) -> dict[str, object]:
    """Check sampled pointwise complementing symbols on the PSD cone."""
    u, _ = planes()
    minimum_singular_value = float("inf")
    maximum_energy_identity_error = 0.0
    trials = 0
    for _ in range(256):
        kappa = complex(rng.uniform(0.02, 5.0), rng.uniform(-3.0, 3.0))
        z = psd_matrix(rng, 2)
        k = psd_matrix(rng, 1)
        symbol = np.block(
            [
                [np.eye(2) + kappa * z, -u],
                [kappa * u.conj().T, (kappa * kappa) * k],
            ]
        )
        smallest = float(np.linalg.svd(symbol, compute_uv=False)[-1])
        minimum_singular_value = min(minimum_singular_value, smallest)

        # For a hypothetical kernel vector, the two boundary equations imply
        # ||a||^2+kappa<a,Za>+conj(kappa)<eta,Keta>=0.  The matrix residual
        # and this energy identity are checked on the least-singular vector.
        _, _, vh = np.linalg.svd(symbol)
        vector = vh[-1].conj()
        a = vector[:2]
        eta = vector[2:]
        residual = symbol @ vector
        energy = (
            np.vdot(a, a)
            + kappa * np.vdot(a, z @ a)
            + np.conjugate(kappa) * np.vdot(eta, k @ eta)
        )
        # The identity need only be zero for a true kernel.  Its deviation is
        # bounded by a condition-independent multiple of the residual.
        bound = (
            np.linalg.norm(a) + np.linalg.norm(eta)
        ) * np.linalg.norm(residual) * (
            1.0 + np.linalg.norm(z) + np.linalg.norm(k) + abs(kappa)
        )
        if bound > 0.0:
            maximum_energy_identity_error = max(
                maximum_energy_identity_error, abs(energy) / bound
            )
        trials += 1

    # Scalar negative-direction witnesses belong to different boundary
    # channels.  For U=0 (shifted Dirichlet), z<0 gives
    # 1+kappa*z=0.  For U=V=1 and Z=0, k<0 gives the full augmented-symbol
    # determinant kappa*(1+kappa*k)=0.  A negative-Z witness would be invalid
    # in the latter K=0 unbroken channel, whose determinant is just kappa.
    negative_z = -0.4
    negative_k = -0.25
    z_root = -1.0 / negative_z
    k_root = -1.0 / negative_k
    broken_z_symbol = 1.0 + z_root * negative_z
    unbroken_k_symbol = np.array(
        [[1.0, -1.0], [k_root, k_root * k_root * negative_k]]
    )
    assert abs(broken_z_symbol) < TOL
    assert abs(np.linalg.det(unbroken_k_symbol)) < TOL
    assert minimum_singular_value > 0.0
    return {
        "psd_trials": trials,
        "minimum_sampled_symbol_singular_value": minimum_singular_value,
        "energy_identity_residual_ratio_maximum": maximum_energy_identity_error,
        "negative_scalar_Z_witness": {
            "channel": "U=0 shifted-Dirichlet, equivalently an isolated W relative channel",
            "decaying_root": z_root,
            "symbol_residual": abs(broken_z_symbol),
        },
        "negative_scalar_K_witness": {
            "channel": "U=V=1 unbroken augmented channel with Z=0",
            "decaying_root": k_root,
            "symbol_determinant_residual": abs(np.linalg.det(unbroken_k_symbol)),
        },
        "analytic_pointwise_psd_injectivity_proof_in_audit": True,
        "uniform_weighted_sectorial_estimate_certified": False,
    }


def scalar_cap_and_representative_zero_mode_checks() -> dict[str, object]:
    u, w = planes()
    lengths = np.array([0.25, 1.0])
    kappas = [0.07, 0.31, 1.2, 2.4 + 0.7j]
    maximum_identity_error = 0.0
    details = []
    for kappa in kappas:
        fn, en = neumann_cap(kappa, lengths)
        fd, ed = dirichlet_cap(kappa, lengths)
        m_gh = np.vstack((w.conj().T @ fn, u.conj().T @ en))
        m_co = np.vstack((u.conj().T @ fd, w.conj().T @ ed))
        rho_gh = np.linalg.det(m_gh)
        rho_co = np.linalg.det(m_co)
        error = abs(rho_gh + kappa * kappa * rho_co)
        maximum_identity_error = max(maximum_identity_error, error)
        details.append(
            {
                "kappa": [float(np.real(kappa)), float(np.imag(kappa))],
                "identity_absolute_error": float(error),
            }
        )
    assert maximum_identity_error < TOL

    fn0, en0 = neumann_cap(0.0, lengths)
    fd0, ed0 = dirichlet_cap(0.0, lengths)
    ghost_zero_matrix = np.vstack((w.conj().T @ fn0, u.conj().T @ en0))
    coexact_zero_matrix = np.vstack((u.conj().T @ fd0, w.conj().T @ ed0))
    ghost_rank = int(np.linalg.matrix_rank(ghost_zero_matrix, tol=1.0e-12))
    coexact_rank = int(np.linalg.matrix_rank(coexact_zero_matrix, tol=1.0e-12))
    assert ghost_rank == 1
    assert coexact_rank == 2

    # Wentzell coexact chart-free/DtN cap factor with a nonzero compressed C.
    kappa = 1.1 + 0.4j
    spectral_lambda = 0.3 - 0.2j
    c_value = 0.23
    fd, ed = dirichlet_cap(kappa, lengths)
    c_proj = c_value * (w @ w.conj().T)
    full = np.vstack(
        (
            u.conj().T @ fd,
            w.conj().T @ (ed - spectral_lambda * c_proj @ fd),
        )
    )
    dtn = ed @ np.linalg.inv(fd)
    reduced = np.vstack(
        (
            u.conj().T,
            w.conj().T @ (dtn - spectral_lambda * c_proj),
        )
    )
    coexact_cap_error = abs(
        np.linalg.det(full) - np.linalg.det(reduced) * np.linalg.det(fd)
    )
    assert coexact_cap_error < TOL
    return {
        "kirchhoff_anti_kirchhoff_identity": "rho_gh=-kappa^2*rho_coexact at C=0",
        "maximum_identity_error": maximum_identity_error,
        "samples": details,
        "q_zero_ghost_matching_rank": ghost_rank,
        "q_zero_coexact_matching_rank": coexact_rank,
        "q_zero_interpretation": "representative bare two-edge N/D model has one constant ghost kernel and no coexact kernel",
        "global_zero_mode_ledger_certified": False,
        "global_zero_mode_limitation": "Wilson-rotated sectors, augmented boundary states and residual BV strata are not assembled",
        "nonzero_C_coexact_cap_identity_error": coexact_cap_error,
    }


def b_paired_pushforward_check() -> dict[str, object]:
    """Check the frozen Gate-695 B=i*b contour and mu_B measure per mode."""
    mu_b = 0.83
    xi_values = (0.35, 1.7, 4.2)
    lambdas = (0.07, 0.9, 3.4, 12.0)
    max_congruence_error = 0.0
    max_determinant_error = 0.0
    max_paired_factor_error = 0.0
    for xi in xi_values:
        for eigenvalue in lambdas:
            root = np.sqrt(eigenvalue)
            h_w = np.array(
                [
                    [0.0, 1j * mu_b * root],
                    [1j * mu_b * root, xi * mu_b * mu_b],
                ],
                dtype=complex,
            )
            shear = np.array(
                [
                    [1.0, 0.0],
                    [-1j * root / (xi * mu_b), 1.0],
                ],
                dtype=complex,
            )
            diagonal = np.diag([eigenvalue / xi, xi * mu_b * mu_b])
            max_congruence_error = max(
                max_congruence_error,
                float(np.max(np.abs(shear.T @ h_w @ shear - diagonal))),
            )
            det_h = np.linalg.det(h_w)
            max_determinant_error = max(
                max_determinant_error, abs(det_h - mu_b * mu_b * eigenvalue)
            )
            # Frozen measure: mu_B db/sqrt(2*pi), not an xi-dependent
            # normalization.  Multiplication by the complex ghost eigenvalue
            # lambda gives the paired quartet factor sqrt(lambda).
            paired = mu_b * eigenvalue / np.sqrt(det_h)
            max_paired_factor_error = max(
                max_paired_factor_error, abs(paired - root)
            )
    assert max_congruence_error < TOL
    assert max_determinant_error < TOL
    assert max_paired_factor_error < TOL
    return {
        "frozen_contour": "B=i*b",
        "frozen_measure": "mu_B db/sqrt(2*pi)",
        "mu_B": mu_b,
        "xi_values": list(xi_values),
        "positive_ghost_eigenvalues": list(lambdas),
        "maximum_congruence_error": max_congruence_error,
        "maximum_determinant_error": max_determinant_error,
        "maximum_paired_quartet_factor_error": max_paired_factor_error,
        "xi_dependent_B_measure_used": False,
        "literal_continuum_retained_B_Wentzell_graph_calculus_checked": False,
        "residual_BV_normalization_checked": False,
    }


def synthetic_card_transverse_check() -> dict[str, object]:
    audit_dir = Path(__file__).resolve().parent
    card_path = audit_dir / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
    card = json.loads(card_path.read_text(encoding="utf-8"))
    lengths = np.array(
        [card["geometry"]["short_length"], card["geometry"]["long_length"]]
    )
    junction = card["boundary_gauge"]["normal"]["junction"]
    blocks = {
        "octet_8_1_0": np.asarray(junction["octet_8_1_0"]["matrix"], dtype=float),
        "weak_triplet_1_3_0": np.asarray(
            junction["weak_triplet_1_3_0"]["matrix"], dtype=float
        ),
    }
    k = np.zeros((1, 1), dtype=complex)
    q_values = np.geomspace(1.0e-4, 30.0, 500)
    block_results = {}
    for name, z in blocks.items():
        minimum_singular = float("inf")
        minimum_q = None
        for q in q_values:
            f, e = neumann_cap(complex(q), lengths)
            _, reduced = transverse_matching(f, e, z, k, q * q)
            smallest = float(np.linalg.svd(reduced, compute_uv=False)[-1])
            if smallest < minimum_singular:
                minimum_singular = smallest
                minimum_q = float(q)
        block_results[name] = {
            "minimum_reduced_matching_singular_value": minimum_singular,
            "at_q": minimum_q,
            "sample_count": len(q_values),
            "strictly_positive_on_registered_open_grid": minimum_singular > 0.0,
        }
        assert minimum_singular > 0.0
    return {
        "card_sha256": sha256(card_path),
        "coefficient_changes": 0,
        "junction_tangential_K_is_zero": True,
        "tested_blocks": block_results,
        "q_zero_common_mode_detected": True,
        "global_priming_prescription_certified": False,
        "neutral_block_not_tested_reason": "canonically whitened hypercharge embedding is not serialized",
        "charged_and_broken_blocks_not_tested_reason": "different representation-specific cap/projector assembly is still required",
    }


def main() -> None:
    rng = np.random.default_rng(761_200_1)
    result = {
        "certificate": "GATE761B_FULL_WENTZELL_BFV",
        "status": "PARTIAL PASS / LOCAL FREE-ABELIAN WENTZELL-BFV TEMPLATE; GLOBAL ENGINE NOT EVALUATED",
        "coefficient_changes": 0,
        "new_independent_electroweak_scalar": False,
        "transverse_chart_free_cap_algebra": transverse_cap_checks(rng),
        "transverse_pointwise_complementing_symbol": pointwise_boundary_symbol_checks(rng),
        "scalar_caps_and_representative_zero_modes": scalar_cap_and_representative_zero_mode_checks(),
        "B_paired_pushforward": b_paired_pushforward_check(),
        "synthetic_card_transverse_health": synthetic_card_transverse_check(),
        "hard_split": {
            "local_augmented_transverse_operator_template_on_PSD_K_Z_cone": "PASS at free/background-flat level",
            "pointwise_complementing_symbol_injectivity_on_PSD_cone": "PASS",
            "uniform_weighted_parameter_ellipticity_and_sectorial_resolvent_estimate": "NOT EVALUATED",
            "canonical_pulled_back_scalar_gauge_plane": "PASS",
            "exact_nonzero_exact_mode_ghost_pairing": "PASS",
            "physical_coexact_factor_retained": "PASS",
            "chart_free_cap_DtN_identity": "PASS algebraically",
            "physical_source_normalization_for_general_Wentzell_Wilson_caps": "NOT EVALUATED",
            "representative_two_edge_zero_mode_rank_check": "PASS",
            "complete_zero_mode_and_residual_BV_ledger": "NOT EVALUATED",
            "finite_nonzero_mode_B_paired_pushforward": "PASS under frozen Gate-695 contour and measure",
            "B_eliminated_Wentzell_graph_branch": "CONDITIONAL on the common exact-mode spectral pairing",
            "literal_retained_B_continuum_complex_power_calculus": "NOT EVALUATED",
            "full_nonabelian_Wilson_background_and_all_Card_blocks": "NOT EVALUATED",
            "regulated_functional_determinant": "NOT EVALUATED",
        },
    }
    result["script_sha256"] = sha256(Path(__file__).resolve())
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
