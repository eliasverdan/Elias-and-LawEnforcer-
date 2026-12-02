#!/usr/bin/env python3
"""Finite algebra certificate for the Card action-form -> Route-H shear map.

This proves coordinate covariance, symplecticity and exact reconstruction of
the boundary action form.  Numerical Card readouts are explicitly conditional
on a declared generator-coordinate metric and endpoint orientation package.
"""

from __future__ import annotations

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
    return digest.hexdigest().upper()


def complex_matrix(payload: dict[str, list[list[float]]]) -> np.ndarray:
    return np.asarray(payload["real"], dtype=float) + 1j * np.asarray(
        payload["imag"], dtype=float
    )


def shear_from_action(
    bulk_metric: np.ndarray, action_form: np.ndarray, orientation: np.ndarray
) -> np.ndarray:
    """Z=O B^{-1} N B^{-1} O for E=-O B F_(mu5)."""
    inverse = np.linalg.inv(bulk_metric)
    return orientation @ inverse @ action_form @ inverse @ orientation


def reconstruct_action(
    bulk_metric: np.ndarray, shear: np.ndarray, orientation: np.ndarray
) -> np.ndarray:
    """N=B O Z O B, inverse to shear_from_action."""
    return bulk_metric @ orientation @ shear @ orientation @ bulk_metric


def symplectic_error(shear: np.ndarray) -> float:
    dimension = shear.shape[0]
    identity = np.eye(dimension, dtype=shear.dtype)
    zero = np.zeros_like(identity)
    transform = np.block([[identity, shear], [zero, identity]])
    form = np.block([[zero, identity], [-identity, zero]])
    return float(np.linalg.norm(transform.conj().T @ form @ transform - form, ord=2))


def covariance_trial(
    rng: np.random.Generator, dimension: int, orientation: np.ndarray
) -> tuple[float, float, float]:
    raw_b = rng.normal(size=(dimension, dimension))
    bulk = raw_b.T @ raw_b + 0.7 * np.eye(dimension)
    raw_n = rng.normal(size=(dimension, dimension))
    action = raw_n.T @ raw_n
    raw_s = rng.normal(size=(dimension, dimension))
    coordinate = raw_s + (dimension + 0.8) * np.eye(dimension)

    shear = shear_from_action(bulk, action, orientation)
    bulk_prime = coordinate.T @ bulk @ coordinate
    action_prime = coordinate.T @ action @ coordinate
    shear_prime = shear_from_action(bulk_prime, action_prime, orientation)
    expected = np.linalg.inv(coordinate) @ shear @ np.linalg.inv(coordinate).T
    covariance = float(np.linalg.norm(shear_prime - expected, ord=2))
    reconstruction = float(
        np.linalg.norm(reconstruct_action(bulk, shear, orientation) - action, ord=2)
    )
    return covariance, reconstruction, symplectic_error(shear)


def mixed_orientation_trial(rng: np.random.Generator) -> tuple[float, float, float, float]:
    """Covariance and explicit native/J-to-far reorientation with O nontrivial."""
    orientation = np.diag([1.0, 1.0, -1.0, -1.0])
    reverse_short = np.diag([-1.0, -1.0, 1.0, 1.0])
    raw_b_s = rng.normal(size=(2, 2))
    raw_b_l = rng.normal(size=(2, 2))
    bulk_s = raw_b_s.T @ raw_b_s + np.eye(2)
    bulk_l = raw_b_l.T @ raw_b_l + np.eye(2)
    bulk = np.block(
        [[bulk_s, np.zeros((2, 2))], [np.zeros((2, 2)), bulk_l]]
    )
    raw_n = rng.normal(size=(4, 4))
    action = raw_n.T @ raw_n
    raw_s = rng.normal(size=(2, 2)) + 3.0 * np.eye(2)
    raw_l = rng.normal(size=(2, 2)) + 3.0 * np.eye(2)
    coordinate = np.block(
        [[raw_s, np.zeros((2, 2))], [np.zeros((2, 2)), raw_l]]
    )

    shear = shear_from_action(bulk, action, orientation)
    bulk_prime = coordinate.T @ bulk @ coordinate
    action_prime = coordinate.T @ action @ coordinate
    shear_prime = shear_from_action(bulk_prime, action_prime, orientation)
    expected = np.linalg.inv(coordinate) @ shear @ np.linalg.inv(coordinate).T
    covariance = float(np.linalg.norm(shear_prime - expected, ord=2))

    # Reversing the short derivative coordinate changes N by congruence and
    # turns the two native outward signs into O=-I.  The geometric shear is
    # unchanged.
    action_j_to_far = reverse_short @ action @ reverse_short
    local_shear = shear_from_action(bulk, action_j_to_far, -np.eye(4))
    reorientation = float(np.linalg.norm(local_shear - shear, ord=2))
    reconstruction = float(
        np.linalg.norm(reconstruct_action(bulk, shear, orientation) - action, ord=2)
    )
    return covariance, reorientation, reconstruction, symplectic_error(shear)


def complex_charged_trial(rng: np.random.Generator) -> tuple[float, float, float]:
    """Hermitian charged-sector covariance in its explicit complex coordinates."""
    orientation = np.diag([1.0, -1.0]).astype(complex)
    bulk = np.diag(rng.uniform(0.8, 2.0, size=2)).astype(complex)
    raw_n = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    action = raw_n.conj().T @ raw_n
    phases = np.exp(1j * rng.uniform(-1.0, 1.0, size=2))
    scales = rng.uniform(0.7, 1.5, size=2)
    coordinate = np.diag(scales * phases)
    shear = shear_from_action(bulk, action, orientation)
    bulk_prime = coordinate.conj().T @ bulk @ coordinate
    action_prime = coordinate.conj().T @ action @ coordinate
    shear_prime = shear_from_action(bulk_prime, action_prime, orientation)
    inverse = np.linalg.inv(coordinate)
    expected = inverse @ shear @ inverse.conj().T
    covariance = float(np.linalg.norm(shear_prime - expected, ord=2))
    reconstruction = float(
        np.linalg.norm(reconstruct_action(bulk, shear, orientation) - action, ord=2)
    )
    return covariance, reconstruction, symplectic_error(shear)


def card_blocks(
    card: dict, nu_ps: float
) -> dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]]:
    junction = card["boundary_gauge"]["normal"]["junction"]
    geometry = card["geometry"]
    short = card["bulk_gauge"]["short"]["coefficients"]
    long = card["bulk_gauge"]["long"]["coefficients"]
    ell_s = float(geometry["short_length"])
    ell_l = float(geometry["long_length"])

    density = {
        "short_SU4": float(short["SU4"]) / ell_s,
        "short_SU2L": float(short["SU2L"]) / ell_s,
        "short_SU2R": float(short["SU2R"]) / ell_s,
        "long_SU3": float(long["SU3c"]) / ell_l,
        "long_Spin5": float(long["Spin5"]) / ell_l,
        "long_X": float(long["U1X"]) / ell_l,
    }
    return {
        "octet": (
            np.diag([density["short_SU4"], density["long_SU3"]]),
            np.asarray(junction["octet_8_1_0"]["matrix"], dtype=float),
            np.diag([1.0, -1.0]),
        ),
        "weak": (
            np.diag([density["short_SU2L"], density["long_Spin5"]]),
            np.asarray(junction["weak_triplet_1_3_0"]["matrix"], dtype=float),
            np.diag([1.0, -1.0]),
        ),
        "neutral": (
            np.diag(
                [
                    nu_ps * density["short_SU4"],
                    density["short_SU2R"],
                    density["long_Spin5"],
                    density["long_X"],
                ]
            ),
            np.asarray(junction["neutral_singlet_1_1_0"]["matrix"], dtype=float),
            np.diag([1.0, 1.0, -1.0, -1.0]),
        ),
        "charged": (
            np.diag([density["short_SU2R"], density["long_Spin5"]]).astype(complex),
            complex_matrix(junction["charged_singlet_1_1_1"]["matrix"]),
            np.diag([1.0, -1.0]).astype(complex),
        ),
        "leptoquark": (
            np.asarray([[density["short_SU4"]]], dtype=float),
            np.asarray(
                [[junction["leptoquark_3_1_2over3"]["coefficient"]]], dtype=float
            ),
            np.asarray([[1.0]], dtype=float),
        ),
        "higgs": (
            np.asarray([[density["long_Spin5"]]], dtype=float),
            np.asarray(
                [[junction["higgs_doublet_1_2_1over2"]["coefficient"]]], dtype=float
            ),
            np.asarray([[-1.0]], dtype=float),
        ),
    }


def conditional_card_readout(card: dict, nu_ps: float) -> dict[str, object]:
    results: dict[str, object] = {}
    maximum_reconstruction = 0.0
    maximum_hermiticity = 0.0
    maximum_symplectic = 0.0
    for name, (bulk, action, orientation) in card_blocks(card, nu_ps).items():
        # The frozen graph uses I_w=[-ell_w,0] and I_H=[0,L].  Relative to
        # those native coordinates the junction outward signs are + on every
        # short component and - on every long component.
        shear = shear_from_action(bulk, action, orientation)
        reconstruction = float(
            np.linalg.norm(reconstruct_action(bulk, shear, orientation) - action, ord=2)
        )
        hermiticity = float(np.linalg.norm(shear - shear.conj().T, ord=2))
        symplectic = symplectic_error(shear)
        eig_action = np.linalg.eigvalsh(action)
        eig_shear = np.linalg.eigvalsh(shear)
        assert float(np.min(eig_action)) >= -TOL
        assert float(np.min(eig_shear)) >= -TOL
        maximum_reconstruction = max(maximum_reconstruction, reconstruction)
        maximum_hermiticity = max(maximum_hermiticity, hermiticity)
        maximum_symplectic = max(maximum_symplectic, symplectic)
        results[name] = {
            "dimension": len(bulk),
            "minimum_action_form_eigenvalue": float(np.min(eig_action)),
            "minimum_shear_eigenvalue": float(np.min(eig_shear)),
            "action_reconstruction_error": reconstruction,
            "shear_hermiticity_error": hermiticity,
            "canonical_shear_symplectic_error": symplectic,
            "converted_shear_real": shear.real.tolist(),
            "converted_shear_imag": shear.imag.tolist(),
        }
    assert maximum_reconstruction < TOL
    assert maximum_hermiticity < TOL
    assert maximum_symplectic < TOL
    return {
        "nu_PS_template_completion": nu_ps,
        "junction_orientation": "native frozen coordinates I_w=[-ell_w,0], I_H=[0,L]: O_J=diag(+short,-long)",
        "blocks": results,
        "maximum_action_reconstruction_error": maximum_reconstruction,
        "maximum_shear_hermiticity_error": maximum_hermiticity,
        "maximum_canonical_shear_symplectic_error": maximum_symplectic,
    }


def main() -> None:
    audit_dir = Path(__file__).resolve().parent
    card_path = audit_dir / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
    card = json.loads(card_path.read_text(encoding="utf-8"))

    rng = np.random.default_rng(761_203_609_01)
    covariance_errors = []
    reconstruction_errors = []
    symplectic_errors = []
    for dimension in (1, 2, 3, 5):
        # One vertex at a time: coordinate changes do not mix endpoints and
        # therefore commute with this endpoint's common orientation sign.
        orientation = -np.eye(dimension)
        for _ in range(12):
            cov, rec, sym = covariance_trial(rng, dimension, orientation)
            covariance_errors.append(cov)
            reconstruction_errors.append(rec)
            symplectic_errors.append(sym)

    mixed_covariance_errors = []
    reorientation_errors = []
    complex_covariance_errors = []
    for _ in range(16):
        cov, reo, rec, sym = mixed_orientation_trial(rng)
        mixed_covariance_errors.append(cov)
        reorientation_errors.append(reo)
        reconstruction_errors.append(rec)
        symplectic_errors.append(sym)
        ccov, crec, csym = complex_charged_trial(rng)
        complex_covariance_errors.append(ccov)
        reconstruction_errors.append(crec)
        symplectic_errors.append(csym)

    assert max(covariance_errors) < TOL
    assert max(reconstruction_errors) < TOL
    assert max(symplectic_errors) < TOL
    assert max(mixed_covariance_errors) < TOL
    assert max(reorientation_errors) < TOL
    assert max(complex_covariance_errors) < TOL

    standard = conditional_card_readout(card, 2.0 / 3.0)
    unit_named = conditional_card_readout(card, 1.0)
    result = {
        "certificate": "GATE761B_ACTION_FORM_TO_CONORMAL_SHEAR",
        "result": "PASS REALIFIED ACTION-TO-SHEAR ALGEBRA; STRICT CARD NUMERIC MAP CONDITIONAL ON GENERATOR COORDINATE METADATA",
        "formula": {
            "outward_conormal": "E=-O B F_(mu5)=O B F_(5mu)",
            "card_action": "G_N(F)=1/2 F^dagger N_perp F",
            "routeH_generator": "G_Z(E)=1/2 E^dagger Z E",
            "derived_shear": "Z=O B^{-1} N_perp B^{-1} O",
            "shifted_source": "Q=q+Z E",
            "coordinate_law": {
                "q": "q=S q_prime",
                "E": "E_prime=S^dagger E",
                "B": "B_prime=S^dagger B S",
                "N_perp": "N_prime=S^dagger N_perp S",
                "Z": "Z_prime=S^{-1} Z S^{-dagger}",
            },
        },
        "generic_exact_checks": {
            "trials": len(covariance_errors),
            "maximum_coordinate_covariance_error": max(covariance_errors),
            "mixed_orientation_trials": len(mixed_covariance_errors),
            "maximum_mixed_orientation_covariance_error": max(mixed_covariance_errors),
            "maximum_native_to_J_far_reorientation_error": max(reorientation_errors),
            "complex_charged_trials": len(complex_covariance_errors),
            "maximum_complex_charged_covariance_error": max(complex_covariance_errors),
            "maximum_action_reconstruction_error": max(reconstruction_errors),
            "maximum_symplectic_error": max(symplectic_errors),
        },
        "conditional_standard_coordinate_completion": standard,
        "conditional_unit_named_coordinate_completion": unit_named,
        "scope": {
            "new_coefficient_introduced": False,
            "observed_data_used": [],
            "card_generator_Gram_resolved": False,
            "card_original_edge_orientation_resolved_from_graph_id": True,
            "naive_H1_normal_derivative_form_claimed": False,
            "interpretation": "minimal successor canonical-polarization realization, not a claim that the parent Card already fixed this domain",
        },
        "card_sha256": sha256(card_path),
        "script_sha256": sha256(Path(__file__).resolve()),
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
