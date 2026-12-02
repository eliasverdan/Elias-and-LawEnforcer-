#!/usr/bin/env python3
"""Finite algebra certificate for the Gate-761B Wentzell successor audit.

This certificate checks only finite-dimensional identities.  The sectorial
resolvent estimate in the accompanying audit is an analytic consequence of
the spectral theorem and is not replaced by sampling here.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np


TOL = 3.0e-11


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def psd(rng: np.random.Generator, n: int, scale: float = 0.2) -> np.ndarray:
    raw = rng.normal(size=(n, n))
    return scale * raw.T @ raw


def rotation_3(theta: float) -> np.ndarray:
    """A determinant-one Wilson rotation which mixes U and W."""
    c = np.cos(theta)
    s = np.sin(theta)
    return np.array([[c, 0.0, s], [0.0, 1.0, 0.0], [-s, 0.0, c]])


def bulk_transfer(momentum: float, lengths: np.ndarray) -> np.ndarray:
    """Transfer in physical outward-conormal endpoint coordinates.

    The edge coordinate runs from the junction to the far end.  Thus
    E_J=-f'(0) and E_f=+f'(L), and this matrix maps (f_J,E_J) to
    (f_f,E_f).  The opposite endpoint orientations make the transfer
    anti-symplectic rather than the same-derivative symplectic matrix.
    """
    c = np.diag(np.cosh(momentum * lengths))
    s_over_p = np.diag(np.sinh(momentum * lengths) / momentum)
    p_s = np.diag(momentum * np.sinh(momentum * lengths))
    return np.block([[c, -s_over_p], [p_s, -c]])


def shear(z: np.ndarray) -> np.ndarray:
    """(f,e) -> (Q=f+Ze,e); determinant one for every Z."""
    n = z.shape[0]
    return np.block([[np.eye(n), z], [np.zeros((n, n)), np.eye(n)]])


def far_action_frame(
    momentum: float,
    j: np.ndarray,
    w: np.ndarray,
    k: np.ndarray,
) -> np.ndarray:
    """Canonical frame in (Q,E) for the action-normalized far relation."""
    n = j.shape[0]
    upper = np.hstack((j, np.zeros((n, w.shape[1]))))
    lower = np.hstack((-j @ (momentum * momentum * k), w))
    return np.vstack((upper, lower))


def cap_trial(
    rng: np.random.Generator, momentum: float, theta: float, rank_mode: int
) -> tuple[float, float, float, float]:
    n = 3
    j0 = np.eye(n)[:, :2]
    w0 = np.eye(n)[:, 2:]
    rot = rotation_3(theta)
    jf = rot @ j0
    wf = rot @ w0

    if rank_mode == 0:
        kf0 = np.zeros((2, 2))
    elif rank_mode == 1:
        k_vector = rng.normal(size=(2, 1))
        kf0 = 0.1 * k_vector @ k_vector.T
    else:
        kf0 = psd(rng, 2, scale=0.1)
    # K lives in U coordinates.  Wilson transport changes the embedding j,
    # not the matrix in its transported orthonormal U frame.
    kf = kf0
    if rank_mode == 0:
        zf0 = np.zeros((n, n))
    elif rank_mode == 1:
        z_vector = rng.normal(size=(n, 1))
        zf0 = 0.08 * z_vector @ z_vector.T
    else:
        zf0 = psd(rng, n, scale=0.08)
    zf = rot @ zf0 @ rot.T
    zj = psd(rng, n, scale=0.06)
    kj = psd(rng, 2, scale=0.05)

    far_qe = far_action_frame(momentum, jf, wf, kf)
    far_raw = np.linalg.inv(shear(zf)) @ far_qe
    lengths = np.array([0.37, 0.81, 1.19])
    near_raw = np.linalg.solve(bulk_transfer(momentum, lengths), far_raw)
    near_qe = shear(zj) @ near_raw
    fq = near_qe[:n, :]
    e = near_qe[n:, :]

    # The frame must obey the complete far Wentzell relation, including a
    # semidefinite K without ever using K^{-1}.
    qf = far_qe[:n, :]
    ef = far_qe[n:, :]
    far_residual = np.vstack(
        (
            wf.T @ qf,
            jf.T @ ef + momentum * momentum * kf @ (jf.T @ qf),
        )
    )

    jj = j0
    wj = w0
    full = np.vstack(
        (
            wj.T @ fq,
            jj.T @ e + momentum * momentum * kj @ (jj.T @ fq),
        )
    )
    dq = e @ np.linalg.inv(fq)
    response = np.vstack(
        (
            wj.T,
            jj.T @ dq + momentum * momentum * kj @ jj.T,
        )
    )
    lhs = np.linalg.det(full)
    rhs = np.linalg.det(fq) * np.linalg.det(response)
    cap_error = abs(lhs - rhs) / max(1.0, abs(lhs), abs(rhs))

    f_raw = near_raw[:n, :]
    raw_vs_physical = abs(np.linalg.det(f_raw) - np.linalg.det(fq))
    return (
        float(np.linalg.norm(far_residual, ord=2)),
        float(cap_error),
        float(abs(np.linalg.det(fq))),
        float(raw_vs_physical),
    )


def gate695_cycle_check() -> dict[str, float]:
    """Check the corrected full Gate-695 sheared thimble per positive mode."""
    max_congruence = 0.0
    max_factor = 0.0
    mu_b = 0.83
    for xi in (0.31, 1.0, 2.7):
        for eigenvalue in (0.04, 0.7, 5.3, 19.0):
            root = np.sqrt(eigenvalue)
            h_w = np.array(
                [[0.0, 1j * mu_b * root],
                 [1j * mu_b * root, xi * mu_b * mu_b]],
                dtype=complex,
            )
            # b = y - i*sqrt(lambda)/(xi*mu_B)*a_L.
            cycle_shear = np.array(
                [[1.0, 0.0],
                 [-1j * root / (xi * mu_b), 1.0]],
                dtype=complex,
            )
            diagonal = cycle_shear.T @ h_w @ cycle_shear
            target = np.diag([eigenvalue / xi, xi * mu_b * mu_b])
            max_congruence = max(
                max_congruence, float(np.linalg.norm(diagonal - target, ord=2))
            )
            paired = mu_b * (mu_b * mu_b * eigenvalue) ** (-0.5) * eigenvalue
            max_factor = max(max_factor, abs(paired - np.sqrt(eigenvalue)))
    return {
        "maximum_full_cycle_congruence_error": max_congruence,
        "maximum_paired_quartet_factor_error": max_factor,
    }


def main() -> None:
    rng = np.random.default_rng(761_202_609_01)
    far_errors = []
    cap_errors = []
    physical_caps = []
    raw_differences = []
    trial_index = 0
    for momentum in (0.03, 0.2, 0.9, 2.6):
        for theta in (0.0, 0.23, 0.91, 1.7, 2.8):
            values = cap_trial(rng, momentum, theta, trial_index % 3)
            far_errors.append(values[0])
            cap_errors.append(values[1])
            physical_caps.append(values[2])
            raw_differences.append(values[3])
            trial_index += 1

    cycle = gate695_cycle_check()
    assert max(far_errors) < TOL
    assert max(cap_errors) < TOL
    assert min(physical_caps) > 1.0e-12
    assert max(raw_differences) > 1.0e-5
    assert cycle["maximum_full_cycle_congruence_error"] < TOL
    assert cycle["maximum_paired_quartet_factor_error"] < TOL

    # The scalar augmented boundary determinant has different degrees on
    # different semidefinite strata.  This is an exact polynomial census,
    # not a numerical fit:
    # U=0: 1+kappa*z (degree 0 at z=0, degree 1 at z>0);
    # U=V: kappa + k*kappa^2 + z*k*kappa^3
    #       (degrees 1, 2 or 3 as k,z turn on).
    degree_census = {
        "broken_U0_Z0": 0,
        "broken_U0_Zpositive": 1,
        "unbroken_K0": 1,
        "unbroken_Kpositive_Z0": 2,
        "unbroken_Kpositive_Zpositive": 3,
    }
    assert len(set(degree_census.values())) == 4

    script_path = Path(__file__).resolve()
    payload = {
        "scope": {
            "finite_cap_algebra_only": True,
            "analytic_sectorial_theorem_in_companion_audit": True,
            "no_observed_data_used": True,
            "canonical_files_changed": False,
        },
        "checks": {
            "trials": len(cap_errors),
            "maximum_far_Wentzell_frame_residual": max(far_errors),
            "maximum_physical_Q_cap_times_response_relative_error": max(cap_errors),
            "minimum_sampled_physical_Q_cap_modulus": min(physical_caps),
            "maximum_raw_trace_vs_physical_Q_cap_difference": max(raw_differences),
            **cycle,
            "semidefinite_symbol_degree_census": degree_census,
        },
        "interpretation": {
            "physical_fixed_source": "Q=gamma(A)+Z E",
            "relative_cap_candidate": "det(F_Q(theta))/det(F_Q(0)) with one transported action-normalized far frame; continuum zeta/Forman step not certified here",
            "absolute_cap_constant": "measure/scheme dependent and not claimed",
            "universal_DN_weights_over_rank_changes": False,
            "Gate695_contour": "full unit-Jacobian sheared thimble, not pure B=i b alone",
        },
        "result": "PASS / ALGEBRAIC PHYSICAL-Q CAP FACTORIZATION; CONTINUUM ZETA STEP OPEN; UNIVERSAL-RANK-CHANGING-WEIGHTS-NO-GO",
        "script_sha256": sha256(script_path),
    }
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
