#!/usr/bin/env python3
"""Finite bookkeeping certificate for the Gate-761B no-fit large-W family.

This script certifies only the serialized coefficient trajectory and its
action-level scaling consequences.  It does not construct the missing common
BFV/fermion domain, complete response, eta phase, or Higgs kinetic residue.
"""

from __future__ import annotations

import copy
import hashlib
import json
import math
from pathlib import Path
from typing import Any

import numpy as np


AUDIT_DIR = Path(__file__).resolve().parent
ROOT = AUDIT_DIR.parent
SIDECAR_PATH = AUDIT_DIR / "GATE761B_NOFIT_LARGE_W_SCALING_FAMILY.json"
TOL = 2.0e-12


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest().upper()


def load_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def complex_matrix(value: Any) -> np.ndarray:
    if isinstance(value, dict) and set(value) == {"real", "imag"}:
        return np.asarray(value["real"], dtype=float) + 1j * np.asarray(
            value["imag"], dtype=float
        )
    return np.asarray(value, dtype=complex)


def encoded_matrix(value: np.ndarray, template: Any) -> Any:
    if isinstance(template, dict) and set(template) == {"real", "imag"}:
        return {
            "real": np.real(value).tolist(),
            "imag": np.imag(value).tolist(),
        }
    if np.max(np.abs(np.imag(value))) > TOL:
        raise AssertionError("complex value cannot be stored in a real Card block")
    return np.real(value).tolist()


def scaled_matrix(value: Any, factor: float) -> Any:
    matrix = factor * complex_matrix(value)
    return encoded_matrix(matrix, value)


def recursive_numeric_error(left: Any, right: Any) -> float:
    if isinstance(left, dict):
        if not isinstance(right, dict) or set(left) != set(right):
            raise AssertionError("dictionary structure changed")
        return max(
            (recursive_numeric_error(left[key], right[key]) for key in left),
            default=0.0,
        )
    if isinstance(left, list):
        if not isinstance(right, list) or len(left) != len(right):
            raise AssertionError("list structure changed")
        return max(
            (recursive_numeric_error(a, b) for a, b in zip(left, right)),
            default=0.0,
        )
    if isinstance(left, (int, float)) and not isinstance(left, bool):
        return abs(float(left) - float(right))
    if left != right:
        raise AssertionError(f"nonnumeric value changed: {left!r} != {right!r}")
    return 0.0


def instantiate(card: dict[str, Any], W: float) -> tuple[dict[str, Any], float]:
    result = copy.deepcopy(card)
    L = float(card["geometry"]["long_length"])
    ell_0 = float(card["geometry"]["short_length"])
    W_0 = math.pi * L / (2.0 * ell_0)
    ell = math.pi * L / (2.0 * W)
    s = ell / ell_0
    root_s = math.sqrt(s)
    result["geometry"]["short_length"] = ell

    boundary = result["boundary_fermion_kinetics"]
    for name in ("Psi_L", "Psi_R"):
        source = card["boundary_fermion_kinetics"]["short_far"][name]
        boundary["short_far"][name] = scaled_matrix(source, s)
    for name in ("q", "u", "d", "ell", "e"):
        source = card["boundary_fermion_kinetics"]["junction"][
            "high_nonneutral"
        ][name]
        boundary["junction"]["high_nonneutral"][name] = scaled_matrix(source, s)

    neutral_kinetic_source = card["boundary_fermion_kinetics"]["junction"][
        "neutral_6x6"
    ]
    neutral_kinetic = complex_matrix(neutral_kinetic_source)
    D = np.diag([root_s] * 3 + [1.0] * 3)
    neutral_kinetic_W = D @ neutral_kinetic @ D
    boundary["junction"]["neutral_6x6"] = encoded_matrix(
        neutral_kinetic_W, neutral_kinetic_source
    )

    for name, source in card["junction_masses"]["charged"].items():
        result["junction_masses"]["charged"][name] = scaled_matrix(source, root_s)

    neutral_mass_source = card["junction_masses"]["neutral_6x6"]
    neutral_mass = complex_matrix(neutral_mass_source)
    neutral_mass_W = neutral_mass.copy()
    neutral_mass_W[:3, 3:] *= root_s
    neutral_mass_W[3:, :3] *= root_s
    result["junction_masses"]["neutral_6x6"] = encoded_matrix(
        neutral_mass_W, neutral_mass_source
    )

    assert abs(W_0 - 2.0 * math.pi) < TOL
    return result, s


def hermitian_error(matrix: np.ndarray) -> float:
    return float(np.linalg.norm(matrix - matrix.conj().T, ord=2))


def symmetric_error(matrix: np.ndarray) -> float:
    return float(np.linalg.norm(matrix - matrix.T, ord=2))


def shear(
    action_form: np.ndarray, densities: np.ndarray, orientation: np.ndarray
) -> np.ndarray:
    inverse_density = np.diag(1.0 / densities)
    return orientation @ inverse_density @ action_form @ inverse_density @ orientation


def assert_close(left: np.ndarray, right: np.ndarray, label: str) -> float:
    error = float(np.linalg.norm(left - right, ord=2))
    if error > TOL:
        raise AssertionError(f"{label}: {error} > {TOL}")
    return error


def main() -> None:
    sidecar = load_json(SIDECAR_PATH)
    source_count = 0
    for source in sidecar["source_artifacts"]:
        path = ROOT / source["path"]
        actual = sha256(path)
        expected = source["sha256"].upper()
        if actual != expected:
            raise AssertionError(
                f"source hash mismatch for {source['path']}: {actual} != {expected}"
            )
        source_count += 1

    provenance = sidecar["no_fit_provenance"]
    assert provenance["observed_data_used"] == []
    assert provenance["wilson_minimum_or_higgs_mass_used"] is False
    assert provenance["coefficient_search_or_optimization"] is False
    assert provenance["base_point_changed"] is False
    assert provenance["new_numerical_parameter_values_added"] == 0
    assert len(provenance["structural_assumptions_added"]) == 3

    card_path = ROOT / sidecar["source_artifacts"][0]["path"]
    card = load_json(card_path)
    L = float(card["geometry"]["long_length"])
    ell_0 = float(card["geometry"]["short_length"])
    W_0 = math.pi * L / (2.0 * ell_0)
    base_instance, base_s = instantiate(card, W_0)
    base_error = recursive_numeric_error(card, base_instance)
    if base_error > TOL or abs(base_s - 1.0) > TOL:
        raise AssertionError("family does not recover the exact base Card")

    sample_W = [W_0, 4.0 * W_0, 100.0 * W_0, 10000.0 * W_0]
    max_neutral_hermitian = 0.0
    max_neutral_symmetric = 0.0
    max_kinetic_congruence = 0.0
    max_mass_block_scaling = 0.0
    max_bridge_scaling = 0.0
    minimum_canonical_kinetic_eigenvalue = math.inf

    neutral_kinetic_0 = complex_matrix(
        card["boundary_fermion_kinetics"]["junction"]["neutral_6x6"]
    )
    neutral_mass_0 = complex_matrix(card["junction_masses"]["neutral_6x6"])

    for W in sample_W:
        family_card, s = instantiate(card, W)
        root_s = math.sqrt(s)
        C = np.diag([1.0 / root_s] * 3 + [1.0] * 3)

        neutral_kinetic_W = complex_matrix(
            family_card["boundary_fermion_kinetics"]["junction"]["neutral_6x6"]
        )
        max_neutral_hermitian = max(
            max_neutral_hermitian, hermitian_error(neutral_kinetic_W)
        )
        canonical_kinetic = C @ neutral_kinetic_W @ C
        max_kinetic_congruence = max(
            max_kinetic_congruence,
            assert_close(
                canonical_kinetic,
                neutral_kinetic_0,
                "neutral canonical kinetic congruence",
            ),
        )
        minimum_canonical_kinetic_eigenvalue = min(
            minimum_canonical_kinetic_eigenvalue,
            float(np.min(np.linalg.eigvalsh(canonical_kinetic))),
        )

        neutral_mass_W = complex_matrix(
            family_card["junction_masses"]["neutral_6x6"]
        )
        max_neutral_symmetric = max(
            max_neutral_symmetric, symmetric_error(neutral_mass_W)
        )
        canonical_mass = C @ neutral_mass_W @ C
        expected_canonical_mass = neutral_mass_0.copy()
        expected_canonical_mass[:3, :3] /= s
        max_mass_block_scaling = max(
            max_mass_block_scaling,
            assert_close(
                canonical_mass,
                expected_canonical_mass,
                "neutral canonical mass block scaling",
            ),
        )

        for name, source in card["junction_masses"]["charged"].items():
            bridge_W = complex_matrix(
                family_card["junction_masses"]["charged"][name]
            )
            canonical_bridge = bridge_W / root_s
            max_bridge_scaling = max(
                max_bridge_scaling,
                assert_close(
                    canonical_bridge,
                    complex_matrix(source),
                    f"canonical bridge {name}",
                ),
            )

        for location in (
            family_card["boundary_fermion_kinetics"]["short_far"],
            family_card["boundary_fermion_kinetics"]["junction"][
                "high_nonneutral"
            ],
        ):
            for key, value in location.items():
                if key == "support":
                    continue
                canonical_high = complex_matrix(value) / s
                minimum_canonical_kinetic_eigenvalue = min(
                    minimum_canonical_kinetic_eigenvalue,
                    float(np.min(np.linalg.eigvalsh(canonical_high))),
                )

    if max_neutral_hermitian > TOL:
        raise AssertionError("neutral kinetic Hermiticity failed")
    if max_neutral_symmetric > TOL:
        raise AssertionError("neutral mass symmetry failed")
    if minimum_canonical_kinetic_eigenvalue <= 0.0:
        raise AssertionError("base canonical boundary kinetic form is not positive")

    normal = card["boundary_gauge"]["normal"]["junction"]
    nu_ps = float(
        load_json(ROOT / "audits/GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json")[
            "common_embeddings"
        ]["nu_PS"]
    )
    gauge_trials = [
        (
            complex_matrix(normal["octet_8_1_0"]["matrix"]),
            np.asarray([4.0, 1.0]),
            np.asarray([1.0, -1.0]),
        ),
        (
            complex_matrix(normal["weak_triplet_1_3_0"]["matrix"]),
            np.asarray([4.0, 1.0]),
            np.asarray([1.0, -1.0]),
        ),
        (
            complex_matrix(normal["charged_singlet_1_1_1"]["matrix"]),
            np.asarray([4.0, 1.0]),
            np.asarray([1.0, -1.0]),
        ),
        (
            complex_matrix(normal["neutral_singlet_1_1_0"]["matrix"]),
            np.asarray([4.0 * nu_ps, 4.0, 1.0, 1.0]),
            np.asarray([1.0, 1.0, -1.0, -1.0]),
        ),
    ]
    max_shear_scaling = 0.0
    for action_form, base_density, orientation_diagonal in gauge_trials:
        orientation = np.diag(orientation_diagonal)
        short_count = action_form.shape[0] // 2
        z_0 = shear(action_form, base_density, orientation)
        for W in sample_W:
            s = W_0 / W
            density_W = base_density.copy()
            density_W[:short_count] /= s
            z_W = shear(action_form, density_W, orientation)
            D_z = np.diag([s] * short_count + [1.0] * (action_form.shape[0] - short_count))
            expected = D_z @ z_0 @ D_z
            max_shear_scaling = max(
                max_shear_scaling,
                assert_close(z_W, expected, "action-to-shear W scaling"),
            )

    expected_powers = {
        "short bulk gauge density B_w=1/g_w5^2": 1,
        "short dimensionful fermion masses M_Psi": 1,
        "conormal shear Z_short,short": -2,
        "conormal shear Z_short,long": -1,
        "short-only boundary fermion kinetic action form": -1,
        "high-long boundary fermion kinetic action form": -0.5,
        "canonically normalized surviving high trace": 0.5,
        "raw charged and neutral high-long mass bridge": -0.5,
        "canonically normalized high-long mass bridge": 0,
        "canonically normalized high-high Majorana mass": 1,
    }
    ledger = {
        entry["quantity"]: entry["power_of_W"]
        for entry in sidecar["induced_scaling_ledger"]
    }
    for quantity, expected_power in expected_powers.items():
        if ledger.get(quantity) != expected_power:
            raise AssertionError(
                f"wrong or missing W power for {quantity}: {ledger.get(quantity)}"
            )

    response = sidecar["response_hypothesis_status"]
    assert response["H2_complete_response_passivity"] == "NOT EVALUABLE"
    assert response["H3_quantified_complete_response_limit"] == "NOT EVALUABLE"
    assert response["H6_uniform_positive_higgs_residue"].startswith("NOT EVALUABLE")
    assert sidecar["hard_verdict"]["gate761b"] == "CLOSED"

    print("GATE761B NO-FIT LARGE-W SCALING FAMILY CERTIFICATE: PASS")
    print(f"source hashes verified: {source_count}/{source_count}")
    print(f"base W0: {W_0:.15g}")
    print(f"base-card recovery maximum numeric error: {base_error:.3e}")
    print(f"maximum normal-shear scaling error: {max_shear_scaling:.3e}")
    print(f"maximum fermion kinetic congruence error: {max_kinetic_congruence:.3e}")
    print(f"maximum canonical bridge scaling error: {max_bridge_scaling:.3e}")
    print(f"maximum neutral mass block-scaling error: {max_mass_block_scaling:.3e}")
    print(f"maximum neutral kinetic Hermiticity error: {max_neutral_hermitian:.3e}")
    print(f"maximum neutral mass symmetry error: {max_neutral_symmetric:.3e}")
    print(
        "minimum eigenvalue among sampled canonically restored boundary kinetic blocks: "
        f"{minimum_canonical_kinetic_eigenvalue:.12g}"
    )
    print(
        "scope: coefficient/support bookkeeping only; H2-H3, H5-H6, common regulator, "
        "full graph Pfaffian and Gate 761B remain open"
    )


if __name__ == "__main__":
    main()
