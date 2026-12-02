#!/usr/bin/env python3
"""Exact no-fit generator/coordinate checks for the Gate-761B successor.

This certificate does not reinterpret the opaque frozen Card retroactively.
It verifies the representation-derived sidecar that can define a strict
successor fixture.
"""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

import numpy as np


TOL = 2.0e-12


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest().upper()


def matrix_unit(n: int, row: int, column: int) -> np.ndarray:
    result = np.zeros((n, n), dtype=complex)
    result[row, column] = 1.0
    return result


def antisymmetric_generator(a: int, b: int, n: int = 5) -> np.ndarray:
    result = np.zeros((n, n), dtype=float)
    result[a, b] = 1.0
    result[b, a] = -1.0
    return result


def auxiliary_so5_frame() -> list[np.ndarray]:
    m12 = antisymmetric_generator(0, 1)
    m13 = antisymmetric_generator(0, 2)
    m14 = antisymmetric_generator(0, 3)
    m15 = antisymmetric_generator(0, 4)
    m23 = antisymmetric_generator(1, 2)
    m24 = antisymmetric_generator(1, 3)
    m25 = antisymmetric_generator(1, 4)
    m34 = antisymmetric_generator(2, 3)
    m35 = antisymmetric_generator(2, 4)
    m45 = antisymmetric_generator(3, 4)
    root2 = math.sqrt(2.0)
    left = [
        (m23 + m14) / root2,
        (-m13 + m24) / root2,
        (m12 + m34) / root2,
    ]
    right = [
        (m23 - m14) / root2,
        (-m13 - m24) / root2,
        (m12 - m34) / root2,
    ]
    return left + right + [m15, m25, m35, m45]


def realify_negative_root(matrix: np.ndarray) -> np.ndarray:
    return np.block([[matrix.real, -matrix.imag], [matrix.imag, matrix.real]])


def spin_representation(matrix: np.ndarray, gammas: list[np.ndarray]) -> np.ndarray:
    result = np.zeros((4, 4), dtype=complex)
    for a in range(5):
        for b in range(a + 1, 5):
            result += matrix[a, b] * 0.5 * gammas[a] @ gammas[b]
    return result


def main() -> None:
    audit_dir = Path(__file__).resolve().parent
    package_path = audit_dir / "GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json"
    card_path = audit_dir / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
    package = json.loads(package_path.read_text(encoding="utf-8"))

    assert package["source_card"]["sha256"] == sha256(card_path)
    assert package["selection_rule"]["observed_data_used"] == []
    assert package["selection_rule"]["coefficient_changes"] == 0

    sigma1 = np.asarray([[0.0, 1.0], [1.0, 0.0]], dtype=complex)
    sigma2 = np.asarray([[0.0, -1.0j], [1.0j, 0.0]], dtype=complex)
    sigma3 = np.asarray([[1.0, 0.0], [0.0, -1.0]], dtype=complex)
    su2 = [sigma1 / 2.0, sigma2 / 2.0, sigma3 / 2.0]
    su2_gram = np.asarray([[2.0 * np.trace(a @ b).real for b in su2] for a in su2])
    su2_gram_error = float(np.max(np.abs(su2_gram - np.eye(3))))
    su2_commutator_error = float(np.linalg.norm(su2[0] @ su2[1] - su2[1] @ su2[0] - 1.0j * su2[2]))
    su2_anti = [1.0j * entry for entry in su2]
    su2_anti_gram = np.asarray(
        [[-2.0 * np.trace(a @ b).real for b in su2_anti] for a in su2_anti]
    )
    su2_anti_bridge_error = float(np.max(np.abs(su2_anti_gram - np.eye(3))))

    t15 = np.diag([1.0, 1.0, 1.0, -3.0]).astype(complex) / (2.0 * math.sqrt(6.0))
    x_ps = np.diag([1.0, 1.0, 1.0, -3.0]).astype(complex) / 6.0
    su4_relation_error = float(np.linalg.norm(x_ps - math.sqrt(2.0 / 3.0) * t15))
    t15_norm = float(2.0 * np.trace(t15 @ t15).real)
    x_ps_norm = float(2.0 * np.trace(x_ps @ x_ps).real)

    auxiliary = auxiliary_so5_frame()
    charge = [entry / math.sqrt(2.0) for entry in auxiliary]
    auxiliary_gram = np.asarray([[-np.trace(a @ b) for b in auxiliary] for a in auxiliary])
    charge_gram = np.asarray([[-np.trace(a @ b) for b in charge] for a in charge])
    auxiliary_gram_error = float(np.max(np.abs(auxiliary_gram - 2.0 * np.eye(10))))
    charge_gram_error = float(np.max(np.abs(charge_gram - np.eye(10))))
    r1, r2, r3 = charge[3:6]
    long_su2_error = float(np.linalg.norm(r1 @ r2 - r2 @ r1 + r3))

    gamma1 = np.kron(sigma1, sigma2)
    gamma2 = np.kron(sigma2, sigma2)
    gamma3 = np.kron(sigma3, sigma2)
    gamma4 = np.kron(np.eye(2), sigma1)
    gamma5 = np.kron(np.eye(2), sigma3)
    gammas = [gamma1, gamma2, gamma3, gamma4, gamma5]
    spin_images = [spin_representation(entry, gammas) for entry in auxiliary]
    spin_trace_gram = np.asarray(
        [[-2.0 * np.trace(a @ b).real for b in spin_images] for a in spin_images]
    )
    vector_trace_gram = np.asarray(
        [[-np.trace(a @ b) for b in auxiliary] for a in auxiliary]
    )
    vector_spinor_trace_error = float(
        np.max(np.abs(vector_trace_gram - spin_trace_gram))
    )

    jr1, jr2, jr3 = (-1.0j * r1, -1.0j * r2, -1.0j * r3)
    hermitian_long_su2_error = float(
        np.linalg.norm(jr1 @ jr2 - jr2 @ jr1 - 1.0j * jr3)
    )
    negative_root = jr1 - 1.0j * jr2
    negative_root_charge_error = float(
        np.linalg.norm(jr3 @ negative_root - negative_root @ jr3 + negative_root)
    )

    weak_e = np.asarray(package["common_embeddings"]["weak_successor_native_coordinates"])
    weak_E = np.asarray(package["common_embeddings"]["weak_auxiliary_E_coordinates"])
    hyper_e = np.asarray(package["common_embeddings"]["hypercharge_successor_native_coordinates"])
    hyper_E = np.asarray(package["common_embeddings"]["hypercharge_auxiliary_E_coordinates"])
    weak_map_error = float(np.max(np.abs(weak_E - np.asarray([weak_e[0], weak_e[1] / math.sqrt(2.0)]))))
    hyper_map_error = float(np.max(np.abs(hyper_E - np.asarray([hyper_e[0], hyper_e[1], hyper_e[2] / math.sqrt(2.0), hyper_e[3]]))))

    rng = np.random.default_rng(761_205)
    maximum_realification_action_error = 0.0
    maximum_realification_determinant_error = 0.0
    maximum_realification_scaling_covariance_error = 0.0
    for _ in range(48):
        a0 = rng.normal(size=(2, 2))
        a = 0.5 * (a0 + a0.T) + 2.5 * np.eye(2)
        b0 = rng.normal(size=(2, 2))
        b = 0.5 * (b0 - b0.T)
        h = a + 1.0j * b
        rho = realify_negative_root(h)
        z = rng.normal(size=2) + 1.0j * rng.normal(size=2)
        r = np.concatenate([z.real, z.imag])
        complex_action = float((0.5 * np.vdot(z, h @ z)).real)
        real_action = float(0.5 * r @ rho @ r)
        maximum_realification_action_error = max(maximum_realification_action_error, abs(complex_action - real_action))
        maximum_realification_determinant_error = max(
            maximum_realification_determinant_error,
            abs(float(np.linalg.det(rho)) - abs(np.linalg.det(h)) ** 2)
            / max(1.0, abs(np.linalg.det(h)) ** 2),
        )
        s_complex = np.diag([1.0, 1.0 / math.sqrt(2.0)])
        s_real = np.block(
            [[s_complex, np.zeros((2, 2))], [np.zeros((2, 2)), s_complex]]
        )
        h_scaled = np.linalg.inv(s_complex).T @ h @ np.linalg.inv(s_complex)
        rho_scaled = realify_negative_root(h_scaled)
        rho_covariant = np.linalg.inv(s_real).T @ rho @ np.linalg.inv(s_real)
        maximum_realification_scaling_covariance_error = max(
            maximum_realification_scaling_covariance_error,
            float(np.max(np.abs(rho_scaled - rho_covariant))),
        )

    spin_m45 = 0.5 * gamma4 @ gamma5
    theta_f = 0.731
    theta_e = math.sqrt(2.0) * theta_f
    spin_eh = spin_m45 / math.sqrt(2.0)
    eigvals, eigvecs = np.linalg.eig(spin_m45)
    spin_frozen = eigvecs @ np.diag(np.exp(theta_f * eigvals)) @ np.linalg.inv(eigvecs)
    eigvals_e, eigvecs_e = np.linalg.eig(spin_eh)
    spin_charge = eigvecs_e @ np.diag(np.exp(theta_e * eigvals_e)) @ np.linalg.inv(eigvecs_e)
    spin_angle_map_error = float(np.max(np.abs(spin_frozen - spin_charge)))
    eigvals_2pi, eigvecs_2pi = np.linalg.eig(spin_m45)
    spin_2pi = eigvecs_2pi @ np.diag(np.exp(2.0 * math.pi * eigvals_2pi)) @ np.linalg.inv(eigvecs_2pi)
    spin_4pi = eigvecs_2pi @ np.diag(np.exp(4.0 * math.pi * eigvals_2pi)) @ np.linalg.inv(eigvecs_2pi)
    spin_2pi_minus_identity_error = float(np.max(np.abs(spin_2pi + np.eye(4))))
    spin_4pi_identity_error = float(np.max(np.abs(spin_4pi - np.eye(4))))

    maximum_coordinate_covariance_error = 0.0
    for _ in range(24):
        q_s, _ = np.linalg.qr(rng.normal(size=(5, 5)))
        q_t, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        s_map = q_s @ np.diag(rng.uniform(0.6, 1.8, size=5)) @ q_s.T
        t_map = q_t @ np.diag(rng.uniform(0.7, 1.6, size=3)) @ q_t.T
        s_inv = np.linalg.inv(s_map)
        t_inv = np.linalg.inv(t_map)
        b0 = rng.normal(size=(5, 5))
        n0 = rng.normal(size=(5, 5))
        k0 = rng.normal(size=(3, 3))
        b_e = b0.T @ b0 + np.eye(5)
        n_e = n0.T @ n0 + 0.3 * np.eye(5)
        k_e = k0.T @ k0 + 0.5 * np.eye(3)
        z_e = np.linalg.inv(b_e) @ n_e @ np.linalg.inv(b_e)
        j_e = rng.normal(size=(5, 3))
        r_e = rng.normal(size=(5, 5))
        q_e = rng.normal(size=5)
        econ_e = rng.normal(size=5)
        eta_e = rng.normal(size=3)

        b_E = s_inv.T @ b_e @ s_inv
        n_E = s_inv.T @ n_e @ s_inv
        z_E = s_map @ z_e @ s_map.T
        z_E_from_forms = np.linalg.inv(b_E) @ n_E @ np.linalg.inv(b_E)
        j_E = s_map @ j_e @ t_inv
        k_E = t_inv.T @ k_e @ t_inv
        r_E = s_map @ r_e @ s_inv
        q_E = s_map @ q_e
        econ_E = s_inv.T @ econ_e
        eta_E = t_map @ eta_e
        checks = [
            abs(float(econ_E @ q_E - econ_e @ q_e)),
            float(np.max(np.abs(j_E @ eta_E - s_map @ j_e @ eta_e))),
            abs(float(q_E @ b_E @ q_E - q_e @ b_e @ q_e)),
            abs(float(q_E @ n_E @ q_E - q_e @ n_e @ q_e)),
            abs(float(eta_E @ k_E @ eta_E - eta_e @ k_e @ eta_e)),
            float(np.max(np.abs(z_E - z_E_from_forms))),
            float(np.max(np.abs(r_E @ q_E - s_map @ r_e @ q_e))),
            float(np.max(np.abs((q_E + z_E @ econ_E) - s_map @ (q_e + z_e @ econ_e)))),
        ]
        maximum_coordinate_covariance_error = max(
            maximum_coordinate_covariance_error, max(checks)
        )

    residuals = {
        "su2_gram": su2_gram_error,
        "su2_commutator": su2_commutator_error,
        "su2_Hermitian_to_antihermitian_gram_bridge": su2_anti_bridge_error,
        "su4_XPS_relation": su4_relation_error,
        "so5_auxiliary_gram": auxiliary_gram_error,
        "so5_charge_gram": charge_gram_error,
        "so5_charge_su2_commutator": long_su2_error,
        "so5_Hermitian_su2_orientation": hermitian_long_su2_error,
        "so5_vector_spinor_trace_form": vector_spinor_trace_error,
        "negative_root_charge": negative_root_charge_error,
        "weak_coordinate_map": weak_map_error,
        "hypercharge_coordinate_map": hyper_map_error,
        "charged_realification_action": maximum_realification_action_error,
        "charged_realification_determinant": maximum_realification_determinant_error,
        "charged_realification_scaling_covariance": maximum_realification_scaling_covariance_error,
        "full_coordinate_covariance": maximum_coordinate_covariance_error,
        "spinor_angle_map": spin_angle_map_error,
        "spinor_2pi_is_minus_identity": spin_2pi_minus_identity_error,
        "spinor_4pi_is_identity": spin_4pi_identity_error,
    }
    assert max(residuals.values()) < TOL
    assert abs(t15_norm - 1.0) < TOL
    assert abs(x_ps_norm - 2.0 / 3.0) < TOL

    result = {
        "certificate": "GATE761B_NOFIT_GENERATOR_COORDINATE_CERTIFICATE",
        "status": "PASS FOR SUCCESSOR SIDECAR; FROZEN CARD REMAINS OPAQUE",
        "package_sha256": sha256(package_path),
        "script_sha256": sha256(Path(__file__).resolve()),
        "source_card_sha256": sha256(card_path),
        "observed_data_used": [],
        "coefficient_changes": 0,
        "exact_results": {
            "T15_norm_squared": t15_norm,
            "X_PS_norm_squared": x_ps_norm,
            "theta_e_over_theta_f": math.sqrt(2.0),
            "nu_PS": x_ps_norm / t15_norm,
            "charged_realification_trials": 48,
        },
        "maximum_residuals": residuals,
        "hard_split": package["hard_verdict"],
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
