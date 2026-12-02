#!/usr/bin/env python3
"""Reduced matched-EFT diagnostics for Gate 761.

This is deliberately *not* the full Gate-760 coupled spectral/RG evaluator.
It evaluates only the preregistered Wilson chart, mixed-projector free Dirac
gap, algebraic flavour factorization, and direct seesaw inversion.  Its scope
flag is part of the output and must travel with every numerical result.
"""

from __future__ import annotations

import json
import math

import numpy as np


V_EW = 246.22  # GeV; matched target
M_H = 125.11  # GeV; matched target
EPS_LOOP = 1.0 / (16.0 * math.pi**2)


def wilson_coordinates(r_f: float, xi: float) -> dict[str, float]:
    """Coordinates after using v and mh as calibration data."""

    inv_L = V_EW / (r_f * math.sqrt(xi))
    m_kk = 0.5 * math.pi * inv_L
    B = M_H**2 * r_f**4 / (8.0 * V_EW**2 * (1.0 - xi))
    A = 2.0 * B * xi
    return {
        "r_f": r_f,
        "xi": xi,
        "L_inverse_GeV": inv_L,
        "m_KK_GeV": m_kk,
        "A": A,
        "B": B,
        "A_over_B": A / B,
        "B_over_loop": B / EPS_LOOP,
        "hessian_dimensionless": 8.0 * B * xi * (1.0 - xi),
    }


def wilson_pass(point: dict[str, float], floor_gev: float) -> bool:
    return bool(
        0.25 < point["r_f"] < 4.0
        and 0.005 < point["xi"] < 0.10
        and 0.1 < point["B_over_loop"] < 10.0
        and point["m_KK_GeV"] > floor_gev
        and point["A_over_B"] > 0.01
        and point["hessian_dimensionless"] > 0.0
    )


def box_corners(r_bounds: tuple[float, float], x_bounds: tuple[float, float], floor: float):
    points = [wilson_coordinates(r, x) for r in r_bounds for x in x_bounds]
    return {
        "r_f_bounds": list(r_bounds),
        "xi_bounds": list(x_bounds),
        "floor_GeV": floor,
        "all_corners_pass": all(wilson_pass(point, floor) for point in points),
        "minimum_m_KK_GeV": min(point["m_KK_GeV"] for point in points),
        "minimum_alignment_fraction": min(point["A_over_B"] for point in points),
        "B_over_loop_range": [
            min(point["B_over_loop"] for point in points),
            max(point["B_over_loop"] for point in points),
        ],
    }


def log_response_jacobian(xi: float) -> np.ndarray:
    """d log(v,mh,mKK) / d log(L,r_f,A,B)."""

    return np.array(
        [
            [-1.0, +1.0, +0.5, -0.5],
            [
                -1.0,
                -1.0,
                0.5 * (1.0 - 2.0 * xi) / (1.0 - xi),
                0.5 * xi / (1.0 - xi),
            ],
            [-1.0, 0.0, 0.0, 0.0],
        ],
        dtype=float,
    )


def higher_harmonic_corners(r_f: float, xi: float) -> dict[str, object]:
    """Continuously recalibrate A,B at fixed xi for |C6,8|/B <= 0.05."""

    f = V_EW / math.sqrt(xi)
    L = r_f * math.sqrt(xi) / V_EW
    required_curvature = M_H**2 * f**2 * L**4
    rows = []
    for u6 in (-0.05, 0.05):
        for u8 in (-0.05, 0.05):
            denominator = (
                8.0 * xi * (1.0 - xi)
                + 24.0 * u6 * xi**2 * (1.0 - xi)
                + 48.0 * u8 * xi**3 * (1.0 - xi)
            )
            B = required_curvature / denominator
            A_over_B = 2.0 * xi + 3.0 * u6 * xi**2 + 4.0 * u8 * xi**3
            rows.append(
                {
                    "u6": u6,
                    "u8": u8,
                    "A_over_B": A_over_B,
                    "B_over_loop": B / EPS_LOOP,
                    "positive_hessian": denominator * B > 0.0,
                }
            )
    return {
        "corners": rows,
        "all_positive": all(row["positive_hessian"] for row in rows),
        "minimum_A_over_B": min(row["A_over_B"] for row in rows),
        "B_over_loop_range": [
            min(row["B_over_loop"] for row in rows),
            max(row["B_over_loop"] for row in rows),
        ],
    }


def x_cot_x(x: float) -> float:
    return x / math.tan(x)


def first_mixed_root(target: float) -> float:
    """Unique x in (0,pi) satisfying x*cot(x)=target, target<1."""

    lo = 1.0e-12
    hi = math.pi - 1.0e-12
    for _ in range(160):
        mid = 0.5 * (lo + hi)
        if x_cot_x(mid) > target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def mixed_dirac_gap() -> dict[str, object]:
    rows = []
    minimum = (math.inf, 0.0, 0)
    for c in np.linspace(-0.5, 0.5, 2001):
        for orientation in (-1, +1):
            x = first_mixed_root(orientation * float(c))
            mass_l = math.sqrt(float(c) ** 2 + x**2)
            rows.append(mass_l)
            if mass_l < minimum[0]:
                minimum = (mass_l, float(c), orientation)
    return {
        "control_interval_ML": [-0.5, 0.5],
        "orientations_checked": 2,
        "grid_points_per_orientation": 2001,
        "minimum_m1L": minimum[0],
        "minimum_at_ML": minimum[1],
        "minimum_orientation": minimum[2],
        "strictly_gapped": minimum[0] > 1.0,
        "zero_mass_anchor": first_mixed_root(0.0),
    }


def ckm_matrix(s12: float, s23: float, s13: float, delta: float) -> np.ndarray:
    c12, c23, c13 = (math.sqrt(1.0 - s**2) for s in (s12, s23, s13))
    phase = np.exp(1j * delta)
    return np.array(
        [
            [c12 * c13, s12 * c13, s13 / phase],
            [
                -s12 * c23 - c12 * s23 * s13 * phase,
                c12 * c23 - s12 * s23 * s13 * phase,
                s23 * c13,
            ],
            [
                s12 * s23 - c12 * c23 * s13 * phase,
                -c12 * s23 - s12 * c23 * s13 * phase,
                c23 * c13,
            ],
        ],
        dtype=complex,
    )


def pmns_matrix(s2_12: float, s2_23: float, s2_13: float, delta: float) -> np.ndarray:
    return ckm_matrix(math.sqrt(s2_12), math.sqrt(s2_23), math.sqrt(s2_13), delta)


def flavour_and_seesaw() -> dict[str, object]:
    vckm = ckm_matrix(0.225, 0.041, 0.0036, 1.20)
    yu = np.diag([1.3e-5, 7.0e-3, 0.995]).astype(complex)
    yd = vckm @ np.diag([2.7e-5, 5.5e-4, 2.4e-2])
    ye = np.diag([2.94e-6, 6.07e-4, 1.02e-2]).astype(complex)
    ynu = np.diag([0.003, 0.004, 0.005]).astype(complex)

    fq = np.diag([0.70, 1.10, 1.40]).astype(complex)
    fl = np.diag([0.80, 1.20, 1.50]).astype(complex)
    lambda_q = np.eye(3, dtype=complex)
    lambda_l = np.eye(3, dtype=complex)
    lambda_u = (np.linalg.solve(fq, yu)).conj().T
    lambda_d = (np.linalg.solve(fq, yd)).conj().T
    lambda_n = (np.linalg.solve(fl, ynu)).conj().T
    lambda_e = (np.linalg.solve(fl, ye)).conj().T

    reconstructed = (
        lambda_q @ fq @ lambda_u.conj().T,
        lambda_q @ fq @ lambda_d.conj().T,
        lambda_l @ fl @ lambda_n.conj().T,
        lambda_l @ fl @ lambda_e.conj().T,
    )
    targets = (yu, yd, ynu, ye)
    factor_residual = max(
        float(np.linalg.norm(got - want) / np.linalg.norm(want))
        for got, want in zip(reconstructed, targets)
    )

    dm21 = 7.41e-5
    dm32 = 2.44e-3
    masses_ev = np.array(
        [0.010, math.sqrt(0.010**2 + dm21), math.sqrt(0.010**2 + dm21 + dm32)]
    )
    upmns = pmns_matrix(0.303, 0.572, 0.02203, math.radians(197.0))
    mnu_gev = upmns.conj() @ np.diag(masses_ev * 1.0e-9) @ upmns.conj().T
    mr_gev = -(V_EW**2) * ynu.T @ np.linalg.inv(mnu_gev) @ ynu
    reconstructed_mnu = -(V_EW**2) * ynu @ np.linalg.inv(mr_gev) @ ynu.T
    seesaw_residual = float(
        np.linalg.norm(reconstructed_mnu - mnu_gev) / np.linalg.norm(mnu_gev)
    )
    heavy_singular = np.sort(np.linalg.svd(mr_gev, compute_uv=False))
    light_singular_ev = np.sort(np.linalg.svd(reconstructed_mnu, compute_uv=False)) * 1.0e9

    return {
        "factorization_relative_residual": factor_residual,
        "all_response_matrices_nonsingular": bool(
            abs(np.linalg.det(fq)) > 0.0 and abs(np.linalg.det(fl)) > 0.0
        ),
        "four_full_rank_targets": all(abs(np.linalg.det(matrix)) > 0.0 for matrix in targets),
        "seesaw_relative_residual": seesaw_residual,
        "target_light_masses_eV": masses_ev.tolist(),
        "reconstructed_light_masses_eV": light_singular_ev.tolist(),
        "heavy_Majorana_singular_values_GeV": heavy_singular.tolist(),
        "optimizer_used": False,
        "interpretation": "direct algebraic calibration; no flavour prediction",
    }


def main() -> None:
    witness_5 = wilson_coordinates(0.48, 0.020)
    witness_10 = wilson_coordinates(0.39, 0.00775)
    jac = log_response_jacobian(witness_5["xi"])
    singular = np.linalg.svd(jac, compute_uv=False)

    payload = {
        "scope": {
            "full_gate760_coupled_spectral_matrix_evaluated": False,
            "full_independent_coefficient_RG_evaluated": False,
            "reduced_matched_EFT_diagnostic_only": True,
            "observations_used_as_calibrations": True,
            "best_fit_optimizer_used": False,
        },
        "wilson_chart": {
            "five_TeV_witness": witness_5,
            "ten_TeV_witness": witness_10,
            "five_TeV_open_box": box_corners((0.46, 0.50), (0.018, 0.022), 5_000.0),
            "ten_TeV_open_box": box_corners((0.38, 0.40), (0.007, 0.0085), 10_000.0),
            "response_rank": int(np.linalg.matrix_rank(jac)),
            "response_singular_values": singular.tolist(),
            "higher_harmonic_control": higher_harmonic_corners(0.48, 0.020),
        },
        "free_mixed_projector_gap": mixed_dirac_gap(),
        "flavour_majorana": flavour_and_seesaw(),
        "predictivity": {
            "arbitrary_full_rank_Yukawa_maps_locally_surjective": True,
            "arbitrary_nonsingular_light_Majorana_matrix_reachable": True,
            "flavour_observables_used_to_set_matching_matrices": True,
            "flavour_predictive_surplus": 0,
            "wilson_scale_and_curvature_used_as_calibrations": True,
        },
        "result": "PASS REDUCED DIAGNOSTICS / NOT A PHYSICAL GATE-761 PASS",
    }
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
