#!/usr/bin/env python3
"""Gate 761 matched-EFT open-region and evaluability certificate.

This certificate follows the preregistered order in the Gates 761--762
workplan.  It independently recomputes the reduced Wilson, free-gap,
flavour and seesaw diagnostics and selected exact facts from the uncoupled
continuum spectral core.  Those reduced checks are deliberately separated
from the full Gate-760 coupled determinant/RG evaluator.

The finite coefficient audit proves that the current matched-EFT card is not
closed, while the machinery audit proves that no full coupled evaluator is
present.  Therefore a positive reduced chart cannot license Gate 762.  The
deterministic result is EXIT X / 761-NOT-EVALUABLE.
"""

from __future__ import annotations

import json
import math
from hashlib import sha256
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/MATCHED_EFT_OPEN_REGION_AND_EVALUABILITY_GATE_v94.md"

G758 = ROOT / "gates/700-799/TWO_DOMAIN_BOUNDARY_DYNAMICS_GATE_v94.md"
G759 = ROOT / "gates/700-799/FERMION_DOMAIN_AND_COMPENSATED_TRIALITY_GATE_v94.md"
G760 = ROOT / "gates/700-799/FORCED_TRANSMUTATION_AND_HOSOTANI_GATE_v94.md"
G759_DOMAIN_AUDIT = ROOT / "audits/GATE759_FERMION_DOMAIN_AUDIT.md"
G759_ANOMALY_AUDIT = ROOT / "audits/GATE759_COMPENSATED_TRIALITY_ANOMALY_AUDIT.md"
G760_AUDIT = ROOT / "audits/GATE760_FORCED_TRANSMUTATION_HOSOTANI_AUDIT.md"
WORKPLAN = ROOT / "workplans/MATCHED_EFT_VIABILITY_AND_SUCCESSOR_GEOMETRY_GATES761_762_WORKPLAN.md"
MANIFEST_AUDIT = ROOT / "audits/GATE761_FINITE_MATCHED_EFT_MANIFEST_AUDIT.md"
MACHINERY_AUDIT = ROOT / "audits/GATE761_EXISTING_MACHINERY_INVENTORY.md"
REDUCED_PROTOTYPE = ROOT / "audits/GATE761_REDUCED_MATCHED_EFT_DIAGNOSTIC.py"
SPECTRAL_AUDIT = ROOT / "audits/GATE761_CONTINUUM_SPECTRAL_CORE_AUDIT.md"
SPECTRAL_PROTOTYPE = ROOT / "audits/GATE761_CONTINUUM_SPECTRAL_CORE_PROTOTYPE.py"


DEPENDENCY_SHA256 = {
    G758: "dd387713e3316bd37daa8f2ada9da236ca6c5b04b1764f1f259906f15f8d2328",
    G759: "225f56deba513460c42139cc4e39da063103213b6c465631d44e8449c6ad1855",
    G760: "e7cde16791628a39e52285cd70f5ae31e3661e353287302588b2a11085af5a91",
    G759_DOMAIN_AUDIT: "37824cd64bb78851625c55d7db3ab20c03db4af7bdaf28404acd4fb4430b9318",
    G759_ANOMALY_AUDIT: "d1536de981a66d3eaa558a7294e9fdefc0bf25b0a2b9b17ebce7503102b6007a",
    G760_AUDIT: "a924b739c071e498e1fb49ae231185aad5de8ae00d625ba1cab161cc549f7d4c",
    WORKPLAN: "c7eccc5fd417e60570b2622fa7c3494d1dd51c2b3738b4ec0717be8403c5650a",
    MANIFEST_AUDIT: "a61bb6b01eb2a44cac0fa76c43d7d088610053727fa6f8ce347da8e2621397d2",
    MACHINERY_AUDIT: "dfed56f0855ac9a4188c5e1d4a9274b2518ed627da72d579a1c5c76bdf5f2aad",
    REDUCED_PROTOTYPE: "427abc30104eeea06bb67fbd63146e9b5eb0be1c726d44f2b5d258718e002c7e",
    SPECTRAL_AUDIT: "aaaf0cd0515ed3e6ff57f6985150af0f2f0d9491f13a48d08a64fcb92914d719",
    SPECTRAL_PROTOTYPE: "163b7a7406d24eeb769ac7ff216e049e9662d4cc241e1e0cd80834eb7625b3c8",
}


EXPECTED_PAYLOAD = {
    "decision": {
        "exit": "X",
        "failure_mode": "761-NOT-EVALUABLE",
        "gate762_licensed": False,
        "immediate_subfailure": "761-FINITE-CARD-NOT-YET-CLOSED",
        "status": "reduced charts pass, but the finite full coefficient card and coupled spectral/RG evaluator are absent",
    },
    "frozen": {
        "best_fit_optimizer_used": False,
        "fields_changed": False,
        "gate758_sha256": "dd387713e3316bd37daa8f2ada9da236ca6c5b04b1764f1f259906f15f8d2328",
        "gate759_note_sha256": "225f56deba513460c42139cc4e39da063103213b6c465631d44e8449c6ad1855",
        "gate760_note_sha256": "e7cde16791628a39e52285cd70f5ae31e3661e353287302588b2a11085af5a91",
        "observations_used_as_calibrations": True,
    },
    "manifest": {
        "boundary_fermion_raw_real_coordinates": 180,
        "boundary_fermion_kinetic_blocks": 18,
        "boundary_gauge_normal_coefficients": 30,
        "boundary_gauge_tangential_coefficients": 10,
        "bulk_fermion_mass_eigenvalues": 12,
        "bulk_gauge_coefficients": 6,
        "charged_bridge_real_coordinates": 90,
        "closed_full_phenomenology_card": False,
        "complete_neutral_mass_real_coordinates": 42,
        "constructible_maximal_gaussian_card": True,
        "dimension_or_loop_power_counting_missing": True,
        "lengths": 2,
        "neutral_junction_mass_form": "complex symmetric 6x6",
    },
    "missing": {
        "full_flavour_bridge_schur_complement": True,
        "high_edge_source_propagators": True,
        "junction_and_endpoint_kinetics": True,
        "majorana_nambu_eta_domain": True,
        "pole_residue_and_holdout_extraction": True,
        "rg_matched_coefficients": True,
        "truncation_error": True,
    },
    "reduced": {
        "five_TeV_box": {
            "B_over_loop": [0.23237370057440063, 0.3256929049913213],
            "minimum_A_over_B": 0.036,
            "minimum_mKK_GeV": 5215.0906189527195,
            "rf": [0.46, 0.5],
            "xi": [0.018, 0.022],
        },
        "factorization_relative_residual": 1.2266347333466993e-16,
        "flavour_predictive_surplus": 0,
        "minimum_free_gap_m1L": 1.2682794946152993,
        "physical_gate_pass": False,
        "response_rank": 3,
        "response_singular_values": [
            1.8551989812961758,
            1.4569681285723588,
            0.41890903195475393,
        ],
        "seesaw_relative_residual": 1.4761544707484236e-16,
        "ten_TeV_box": {
            "B_over_loop": [0.10701687703796335, 0.131587423075126],
            "minimum_A_over_B": 0.014,
            "minimum_mKK_GeV": 10487.542887151587,
            "rf": [0.38, 0.4],
            "xi": [0.007, 0.0085],
        },
    },
    "scope": {
        "higgs_firewall_full_response_retested": False,
        "naturalness_conclusion_licensed": False,
        "physical_masses_predicted": False,
        "triality_full_regulated_theorem_upgraded": False,
    },
    "spectral_core": {
        "canonical_hypercharge_angle_unfixed": True,
        "derived": True,
        "full_coupled_evaluator": False,
        "global_minimum_theta": 0.0,
        "junction_source_mixing": False,
        "quasi_zero_mu8": 0.0053674111068,
        "representative_L4_DeltaV": 0.2534505135511,
        "sign_theorem": "Delta V(theta)>=0",
        "uncoupled_EWSB": False,
    },
}


V_EW = 246.22
M_H = 125.11
EPS_LOOP = 1.0 / (16.0 * math.pi**2)


def digest(data: bytes) -> str:
    return sha256(data).hexdigest()


def canonical(value) -> bytes:
    return json.dumps(
        value, sort_keys=True, separators=(",", ":"), ensure_ascii=True
    ).encode("ascii")


def one_payload(path: Path):
    if not path.exists():
        return None
    text = path.read_text(encoding="utf-8")
    marker = "~~~json\n"
    start = text.find(marker)
    if start < 0:
        return None
    start += len(marker)
    end = text.find("\n~~~", start)
    if end < 0:
        return None
    return json.loads(text[start:end])


def wilson_coordinates(r_f: float, xi: float) -> dict[str, float]:
    inv_l = V_EW / (r_f * math.sqrt(xi))
    b = M_H**2 * r_f**4 / (8.0 * V_EW**2 * (1.0 - xi))
    a = 2.0 * b * xi
    return {
        "r_f": r_f,
        "xi": xi,
        "L_inverse_GeV": inv_l,
        "m_KK_GeV": 0.5 * math.pi * inv_l,
        "A": a,
        "B": b,
        "A_over_B": a / b,
        "B_over_loop": b / EPS_LOOP,
        "hessian": 8.0 * b * xi * (1.0 - xi),
    }


def wilson_pass(point: dict[str, float], floor_gev: float) -> bool:
    return bool(
        0.25 < point["r_f"] < 4.0
        and 0.005 < point["xi"] < 0.10
        and 0.1 < point["B_over_loop"] < 10.0
        and point["m_KK_GeV"] > floor_gev
        and point["A_over_B"] > 0.01
        and point["hessian"] > 0.0
    )


def box_summary(
    r_bounds: tuple[float, float],
    xi_bounds: tuple[float, float],
    floor_gev: float,
) -> dict[str, object]:
    points = [
        wilson_coordinates(r_f, xi)
        for r_f in r_bounds
        for xi in xi_bounds
    ]
    return {
        "all_corners_pass": all(wilson_pass(point, floor_gev) for point in points),
        "minimum_m_KK_GeV": min(point["m_KK_GeV"] for point in points),
        "minimum_A_over_B": min(point["A_over_B"] for point in points),
        "B_over_loop_min": min(point["B_over_loop"] for point in points),
        "B_over_loop_max": max(point["B_over_loop"] for point in points),
    }


def log_response_jacobian(xi: float) -> np.ndarray:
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


def higher_harmonic_summary(r_f: float, xi: float) -> dict[str, float | bool]:
    f = V_EW / math.sqrt(xi)
    length = r_f * math.sqrt(xi) / V_EW
    target_curvature = M_H**2 * f**2 * length**4
    b_ratios: list[float] = []
    alignments: list[float] = []
    hessians: list[float] = []
    for u6 in (-0.05, 0.05):
        for u8 in (-0.05, 0.05):
            denominator = (
                8.0 * xi * (1.0 - xi)
                + 24.0 * u6 * xi**2 * (1.0 - xi)
                + 48.0 * u8 * xi**3 * (1.0 - xi)
            )
            b = target_curvature / denominator
            b_ratios.append(b / EPS_LOOP)
            alignments.append(2.0 * xi + 3.0 * u6 * xi**2 + 4.0 * u8 * xi**3)
            hessians.append(denominator * b)
    return {
        "all_positive": all(value > 0.0 for value in hessians),
        "minimum_A_over_B": min(alignments),
        "B_over_loop_min": min(b_ratios),
        "B_over_loop_max": max(b_ratios),
    }


def x_cot_x(x: float) -> float:
    return x / math.tan(x)


def first_mixed_root(target: float) -> float:
    lo = 1.0e-12
    hi = math.pi - 1.0e-12
    for _ in range(160):
        mid = 0.5 * (lo + hi)
        if x_cot_x(mid) > target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def mixed_gap_summary() -> dict[str, float | int | bool]:
    minimum = (math.inf, 0.0, 0)
    for c in np.linspace(-0.5, 0.5, 2001):
        for orientation in (-1, +1):
            root = first_mixed_root(orientation * float(c))
            mass_l = math.sqrt(float(c) ** 2 + root**2)
            if mass_l < minimum[0]:
                minimum = (mass_l, float(c), orientation)
    return {
        "minimum_m1L": minimum[0],
        "minimum_at_ML": minimum[1],
        "minimum_orientation": minimum[2],
        "zero_mass_anchor": first_mixed_root(0.0),
        "strictly_gapped": minimum[0] > 1.0,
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


def flavour_and_seesaw_summary() -> dict[str, object]:
    vckm = ckm_matrix(0.225, 0.041, 0.0036, 1.20)
    yu = np.diag([1.3e-5, 7.0e-3, 0.995]).astype(complex)
    yd = vckm @ np.diag([2.7e-5, 5.5e-4, 2.4e-2])
    ye = np.diag([2.94e-6, 6.07e-4, 1.02e-2]).astype(complex)
    ynu = np.diag([0.003, 0.004, 0.005]).astype(complex)
    fq = np.diag([0.70, 1.10, 1.40]).astype(complex)
    fl = np.diag([0.80, 1.20, 1.50]).astype(complex)

    lambda_q = np.eye(3, dtype=complex)
    lambda_l = np.eye(3, dtype=complex)
    lambda_u = np.linalg.solve(fq, yu).conj().T
    lambda_d = np.linalg.solve(fq, yd).conj().T
    lambda_n = np.linalg.solve(fl, ynu).conj().T
    lambda_e = np.linalg.solve(fl, ye).conj().T
    reconstructions = (
        lambda_q @ fq @ lambda_u.conj().T,
        lambda_q @ fq @ lambda_d.conj().T,
        lambda_l @ fl @ lambda_n.conj().T,
        lambda_l @ fl @ lambda_e.conj().T,
    )
    targets = (yu, yd, ynu, ye)
    factor_residual = max(
        float(np.linalg.norm(got - want) / np.linalg.norm(want))
        for got, want in zip(reconstructions, targets)
    )

    dm21 = 7.41e-5
    dm32 = 2.44e-3
    masses_ev = np.array(
        [0.010, math.sqrt(0.010**2 + dm21), math.sqrt(0.010**2 + dm21 + dm32)]
    )
    upmns = ckm_matrix(
        math.sqrt(0.303), math.sqrt(0.572), math.sqrt(0.02203), math.radians(197.0)
    )
    mnu_gev = upmns.conj() @ np.diag(masses_ev * 1.0e-9) @ upmns.conj().T
    mr_gev = -(V_EW**2) * ynu.T @ np.linalg.inv(mnu_gev) @ ynu
    reconstructed = -(V_EW**2) * ynu @ np.linalg.inv(mr_gev) @ ynu.T
    seesaw_residual = float(
        np.linalg.norm(reconstructed - mnu_gev) / np.linalg.norm(mnu_gev)
    )
    return {
        "factorization_residual": factor_residual,
        "seesaw_residual": seesaw_residual,
        "heavy_singular_values_GeV": np.sort(
            np.linalg.svd(mr_gev, compute_uv=False)
        ).tolist(),
        "light_singular_values_eV": (
            np.sort(np.linalg.svd(reconstructed, compute_uv=False)) * 1.0e9
        ).tolist(),
        "four_full_rank_targets": all(
            abs(np.linalg.det(matrix)) > 0.0 for matrix in targets
        ),
    }


def fermion_reduced_log_ratio(q: float, theta: float, mu: float) -> float:
    kappa = math.sqrt(q * q + mu * mu)
    h_bar = 1.0 if kappa < 1.0e-14 else -math.expm1(-2.0 * kappa) / (2.0 * kappa)
    propagation = q * q * h_bar * h_bar
    suppression = math.exp(-2.0 * kappa)
    numerator = propagation + suppression * math.cos(0.5 * theta) ** 2
    denominator = propagation + suppression
    return math.log(numerator / denominator)


def principal_angle_gauge_log(q: float, angles: tuple[float, ...]) -> float:
    a = math.exp(-2.0 * q)
    denominator = (1.0 - a) ** 2
    return sum(
        math.log((1.0 - 2.0 * a * math.cos(2.0 * alpha) + a * a) / denominator)
        for alpha in angles
    )


def fermion_root_function(mass: float, theta: float, mu: float) -> float:
    kappa_squared = mu * mu - mass * mass
    if abs(kappa_squared) < 1.0e-12:
        h = 1.0
    elif kappa_squared > 0.0:
        kappa = math.sqrt(kappa_squared)
        h = math.sinh(kappa) / kappa
    else:
        momentum = math.sqrt(-kappa_squared)
        h = math.sin(momentum) / momentum
    return math.cos(0.5 * theta) ** 2 - mass * mass * h * h


def bisect_root(function, left: float, right: float, iterations: int = 100) -> float:
    value_left = function(left)
    value_right = function(right)
    if value_left * value_right > 0.0:
        raise ValueError("root is not bracketed")
    for _ in range(iterations):
        midpoint = 0.5 * (left + right)
        value_midpoint = function(midpoint)
        if value_left * value_midpoint <= 0.0:
            right = midpoint
            value_right = value_midpoint
        else:
            left = midpoint
            value_left = value_midpoint
    return 0.5 * (left + right)


def massless_roots_numeric(theta: float, maximum: float = 9.0) -> list[float]:
    roots: list[float] = []
    step = 0.002
    left = 0.0
    value_left = fermion_root_function(left, theta, 0.0)
    while left < maximum:
        right = min(maximum, left + step)
        value_right = fermion_root_function(right, theta, 0.0)
        if value_left * value_right < 0.0:
            root = bisect_root(
                lambda value: fermion_root_function(value, theta, 0.0), left, right
            )
            if not roots or abs(root - roots[-1]) > 1.0e-6:
                roots.append(root)
        left = right
        value_left = value_right
    return roots[:6]


def quasi_zero_root(mu: float) -> float:
    def equation(mass: float) -> float:
        kappa = math.sqrt(max(mu * mu - mass * mass, 0.0))
        h = 1.0 if kappa < 1.0e-14 else math.sinh(kappa) / kappa
        return mass * h - 1.0

    return bisect_root(equation, 0.0, min(mu * (1.0 - 1.0e-12), 1.0))


class Certificate:
    def __init__(self) -> None:
        self.computed = 0
        self.sourced = 0
        self.failures: list[str] = []

    def check(self, label: str, ok: bool, detail: str = "") -> None:
        self.computed += 1
        tag = f"C{self.computed:02d}"
        print(f"{'PASS' if ok else 'FAIL'} {tag} {label}" + (f" :: {detail}" if detail else ""))
        if not ok:
            self.failures.append(tag)

    def source(self, label: str, ok: bool) -> None:
        self.sourced += 1
        tag = f"S{self.sourced:02d}"
        print(f"{'PASS' if ok else 'FAIL'} {tag} {label}")
        if not ok:
            self.failures.append(tag)


def main() -> int:
    cert = Certificate()

    dependency_ok = True
    for path, expected in DEPENDENCY_SHA256.items():
        actual = digest(path.read_bytes()) if path.exists() else "missing"
        ok = actual == expected
        dependency_ok &= ok
        cert.check(f"{path.name} dependency is pinned", ok, actual[:16])

    workplan = WORKPLAN.read_text(encoding="utf-8") if WORKPLAN.exists() else ""
    protocol_needles = (
        "Gate 761 is a feasibility calculation, not a prediction.",
        "Gate 762 may not be",
        "opened after `T`, `O`, or `X`",
        "No optimizer or likelihood is allowed.",
        "If the finite manifest or this coupled evaluator is absent",
        "`EXIT X / 761-NOT-EVALUABLE`",
    )
    protocol_ok = all(needle in workplan for needle in protocol_needles)
    cert.check("the no-fit conditional sequence is preregistered", protocol_ok)

    witness_5 = wilson_coordinates(0.48, 0.020)
    witness_10 = wilson_coordinates(0.39, 0.00775)
    cert.check(
        "the five-TeV Wilson witness reproduces its matched coordinates",
        abs(witness_5["m_KK_GeV"] - 5697.534567882047) < 1.0e-9
        and abs(witness_5["B_over_loop"] - 0.27606160531064106) < 1.0e-13
        and abs(witness_5["A_over_B"] - 0.04) < 1.0e-15,
    )
    cert.check(
        "the ten-TeV Wilson witness reproduces its matched coordinates",
        abs(witness_10["m_KK_GeV"] - 11264.910503416631) < 1.0e-9
        and abs(witness_10["B_over_loop"] - 0.1188240787350083) < 1.0e-13
        and abs(witness_10["A_over_B"] - 0.0155) < 1.0e-15,
    )

    box_5 = box_summary((0.46, 0.50), (0.018, 0.022), 5000.0)
    box_10 = box_summary((0.38, 0.40), (0.007, 0.0085), 10000.0)
    cert.check(
        "all corners of the preregistered five-TeV rectangle pass",
        bool(box_5["all_corners_pass"])
        and abs(float(box_5["minimum_m_KK_GeV"]) - 5215.0906189527195) < 1.0e-9
        and abs(float(box_5["minimum_A_over_B"]) - 0.036) < 1.0e-15,
    )
    cert.check(
        "all corners of the ten-TeV sensitivity rectangle pass",
        bool(box_10["all_corners_pass"])
        and abs(float(box_10["minimum_m_KK_GeV"]) - 10487.542887151587) < 1.0e-9
        and abs(float(box_10["minimum_A_over_B"]) - 0.014) < 1.0e-15,
    )
    cert.check(
        "both rectangles lie strictly inside the registered loop window",
        0.1 < float(box_5["B_over_loop_min"])
        < float(box_5["B_over_loop_max"])
        < 10.0
        and 0.1
        < float(box_10["B_over_loop_min"])
        < float(box_10["B_over_loop_max"])
        < 10.0,
    )

    jacobian = log_response_jacobian(0.020)
    singular_values = np.linalg.svd(jacobian, compute_uv=False)
    cert.check(
        "the logarithmic Wilson response has full row rank three",
        int(np.linalg.matrix_rank(jacobian)) == 3
        and np.allclose(
            singular_values,
            [1.8551989812961758, 1.4569681285723588, 0.41890903195475393],
            rtol=0.0,
            atol=2.0e-14,
        ),
    )
    harmonics = higher_harmonic_summary(0.48, 0.020)
    cert.check(
        "the registered five-percent higher-harmonic corners retain a positive Hessian",
        bool(harmonics["all_positive"])
        and float(harmonics["minimum_A_over_B"]) > 0.01
        and 0.1 < float(harmonics["B_over_loop_min"])
        and float(harmonics["B_over_loop_max"]) < 10.0,
    )

    gap = mixed_gap_summary()
    cert.check(
        "both free mixed-projector orientations remain strictly gapped on |ML|<=1/2",
        bool(gap["strictly_gapped"])
        and abs(float(gap["minimum_m1L"]) - 1.2682794946152993) < 2.0e-12
        and gap["minimum_at_ML"] == -0.5
        and gap["minimum_orientation"] == -1,
    )
    cert.check(
        "the massless mixed-projector anchor is pi/2",
        abs(float(gap["zero_mass_anchor"]) - math.pi / 2.0) < 2.0e-15,
    )

    flavour = flavour_and_seesaw_summary()
    cert.check(
        "the four non-diagonal/full-rank Yukawa targets factorize algebraically",
        bool(flavour["four_full_rank_targets"])
        and float(flavour["factorization_residual"]) < 1.0e-14,
        f"residual={float(flavour['factorization_residual']):.3e}",
    )
    cert.check(
        "direct seesaw inversion reconstructs the light matrix without optimization",
        float(flavour["seesaw_residual"]) < 1.0e-14,
        f"residual={float(flavour['seesaw_residual']):.3e}",
    )
    cert.check(
        "the algebraic witness has the registered heavy and light singular values",
        np.allclose(
            flavour["heavy_singular_values_GeV"],
            [21535487895.13629, 49530269799.994415, 111469632548.50613],
            rtol=2.0e-14,
            atol=1.0e-5,
        )
        and np.allclose(
            flavour["light_singular_values_eV"],
            [0.01, 0.0131946959040366, 0.05112827006656882],
            rtol=2.0e-14,
            atol=1.0e-16,
        ),
    )

    # Independent checks on the exact uncoupled spectral-core formulas.
    maximum_fermion_log = -math.inf
    for theta in np.linspace(0.0, 2.0 * math.pi, 25):
        for q in (0.03, 0.1, 0.35, 1.0, 3.0, 8.0):
            for mu in (0.0, 0.4, 1.2, 4.0):
                maximum_fermion_log = max(
                    maximum_fermion_log,
                    2.0 * fermion_reduced_log_ratio(q, float(theta), mu),
                )
    cert.check(
        "the exact opposite-projector fermion determinant ratio is nonpositive",
        maximum_fermion_log <= 2.0e-12,
        f"max={maximum_fermion_log:.3e}",
    )

    minimum_gauge_log = math.inf
    for q in (0.03, 0.1, 0.35, 1.0, 3.0, 8.0):
        for first in np.linspace(0.0, math.pi / 2.0, 13):
            angles = (float(first), 0.17, 0.41, 0.73)
            minimum_gauge_log = min(
                minimum_gauge_log, principal_angle_gauge_log(q, angles)
            )
    cert.check(
        "the principal-angle gauge determinant ratio is nonnegative",
        minimum_gauge_log >= -2.0e-13,
        f"min={minimum_gauge_log:.3e}",
    )
    cert.check(
        "the one-loop signs force every uncoupled retained sector toward theta=0",
        minimum_gauge_log >= -2.0e-13 and maximum_fermion_log <= 2.0e-12,
    )

    theta = 0.70
    numeric_roots = massless_roots_numeric(theta)
    analytic_roots: list[float] = []
    for level in range(4):
        analytic_roots.extend(
            [
                math.pi / 2.0 - theta / 2.0 + level * math.pi,
                math.pi / 2.0 + theta / 2.0 + level * math.pi,
            ]
        )
    analytic_roots = sorted(value for value in analytic_roots if value <= 9.0)[:6]
    cert.check(
        "the massless Minkowski roots reproduce the analytic shifted towers",
        np.allclose(numeric_roots, analytic_roots, rtol=0.0, atol=2.0e-9),
    )
    qzero = quasi_zero_root(8.0)
    qzero_asymptotic = 8.0 / math.sinh(8.0)
    cert.check(
        "the large-|ML| quasi-zero mode is reproduced",
        abs(qzero - 0.005367411106802316) < 2.0e-14
        and abs(qzero / qzero_asymptotic - 1.0) < 1.6e-6,
    )
    tail = 2.0 * fermion_reduced_log_ratio(12.0, theta, 0.6)
    cert.check(
        "the stable Euclidean fermion determinant has the registered exponential tail",
        tail < 0.0 and abs(tail) < 4.0e-11,
        f"log_ratio={tail:.3e}",
    )

    payload = one_payload(GATE)
    payload_ok = payload == EXPECTED_PAYLOAD
    cert.check("the gate embeds exactly the registered machine-readable payload", payload_ok)

    manifest = EXPECTED_PAYLOAD["manifest"]
    missing = EXPECTED_PAYLOAD["missing"]
    scope = EXPECTED_PAYLOAD["scope"]
    spectral = EXPECTED_PAYLOAD["spectral_core"]
    decision = EXPECTED_PAYLOAD["decision"]
    cert.check(
        "the finite exact-in-KK Gaussian card is separated from full phenomenology",
        manifest["constructible_maximal_gaussian_card"]
        and not manifest["closed_full_phenomenology_card"],
    )
    cert.check(
        "the omitted allowed long-long Majorana block prevents a symmetry-selected card",
        manifest["neutral_junction_mass_form"] == "complex symmetric 6x6"
        and manifest["complete_neutral_mass_real_coordinates"] == 42
        and manifest["dimension_or_loop_power_counting_missing"],
    )
    cert.check(
        "the full coupled determinant, coefficient RG and truncation error are absent",
        not spectral["full_coupled_evaluator"]
        and missing["rg_matched_coefficients"]
        and missing["truncation_error"],
    )
    cert.check(
        "the uncoupled spectral result is not promoted to the full bridge theory",
        not spectral["junction_source_mixing"]
        and missing["full_flavour_bridge_schur_complement"]
        and not spectral["uncoupled_EWSB"],
    )
    cert.check(
        "the deterministic stop rule returns X and does not license Gate 762",
        dependency_ok
        and protocol_ok
        and payload_ok
        and decision["exit"] == "X"
        and decision["failure_mode"] == "761-NOT-EVALUABLE"
        and not decision["gate762_licensed"],
    )

    texts = {
        "gate": GATE.read_text(encoding="utf-8") if GATE.exists() else "",
        "g758": G758.read_text(encoding="utf-8") if G758.exists() else "",
        "g759": G759.read_text(encoding="utf-8") if G759.exists() else "",
        "g760": G760.read_text(encoding="utf-8") if G760.exists() else "",
        "workplan": workplan,
        "manifest": MANIFEST_AUDIT.read_text(encoding="utf-8") if MANIFEST_AUDIT.exists() else "",
        "machinery": MACHINERY_AUDIT.read_text(encoding="utf-8") if MACHINERY_AUDIT.exists() else "",
        "spectral": SPECTRAL_AUDIT.read_text(encoding="utf-8") if SPECTRAL_AUDIT.exists() else "",
        "reduced": REDUCED_PROTOTYPE.read_text(encoding="utf-8") if REDUCED_PROTOTYPE.exists() else "",
    }
    flat = {name: " ".join(value.split()) for name, value in texts.items()}
    lower = {name: value.lower() for name, value in flat.items()}
    gate_lower = lower["gate"]

    cert.source(
        "Gate 758 records the independent two-domain coefficients and missing scale map",
        "six factor-resolved bulk coefficients are independent" in lower["g758"]
        and "map_l_inverse_equals_clambda_derived\":false" in lower["g758"],
    )
    cert.source(
        "Gate 759 records the free flavour bridge and underived Majorana datum",
        "six complex family matrices" in lower["g759"]
        and "majorana" in lower["g759"]
        and "does not" in lower["g759"],
    )
    cert.source(
        "Gate 760 defines but does not evaluate the coupled spectral determinant",
        "the exact spectral function is" in lower["g760"]
        and "no numerical hosotani minimum" in lower["g760"]
        and "computed or claimed" in lower["g760"],
    )
    cert.source(
        "the workplan makes the reduced charts necessary but insufficient",
        "necessary reduced subtests, not a sufficient gate-761 pass" in lower["workplan"],
    )
    cert.source(
        "the manifest audit records the exact finite-card failure mode",
        "exit x / 761-finite-card-not-yet-closed" in lower["manifest"],
    )
    cert.source(
        "the manifest audit counts six bulk, ten tangential and thirty normal gauge coordinates",
        "six positive bulk coefficients" in lower["manifest"]
        and "ten tangential boundary coefficients" in lower["manifest"]
        and "3+22+5=30" in lower["manifest"],
    )
    cert.source(
        "the manifest audit identifies the allowed symmetric six-by-six neutral form",
        r"complex symmetric \(6\times6\) matrix" in lower["manifest"]
        and "long--long" in lower["manifest"],
    )
    cert.source(
        "the manifest audit explains why two derivatives do not close precision phenomenology",
        "at most two derivatives" in lower["manifest"]
        and "four-fermion operators" in lower["manifest"],
    )
    cert.source(
        "the machinery audit finds no executable full two-domain determinant",
        "no executable implementation" in lower["machinery"]
        and "cannot yet calculate" in lower["machinery"],
    )
    cert.source(
        "the reduced prototype labels every positive chart result as diagnostic only",
        "not a physical gate-761 pass" in lower["reduced"]
        and "best_fit_optimizer_used" in lower["reduced"],
    )
    cert.source(
        "the spectral audit proves the uncoupled sign theorem and unbroken minimum",
        "the uncoupled core has a global minimum at `theta=0`" in lower["spectral"]
        and "does **not** break" in lower["spectral"],
    )
    cert.source(
        "the spectral audit leaves the full flavour-bridge Schur complement undefined",
        "full flavour-bridge determinant remains undefined" in lower["spectral"]
        or (
            "full flavour-bridge" in lower["spectral"]
            and "remains undefined" in lower["spectral"]
        ),
    )
    cert.source(
        "the spectral audit exposes the unfixed canonical hypercharge angle",
        "does not select a unique numerical `beta_y`" in lower["spectral"],
    )
    cert.source(
        "the gate distinguishes reduced feasibility from a complete physical calculation",
        "the reduced successes are therefore" in gate_lower
        and "full test required for a physical gate-761 pass cannot yet be defined" in gate_lower
        and "761-not-evaluable" in gate_lower,
    )
    cert.source(
        "the gate explicitly blocks Gate 762",
        "gate 762" in gate_lower and "not licensed" in gate_lower,
    )
    cert.source(
        "the gate ends with the exact registered failure mode",
        "**verdict: exit x / 761-not-evaluable." in gate_lower,
    )

    payload_bytes = canonical(payload) if payload is not None else b""
    payload_sha = digest(payload_bytes) if payload_bytes else "INVALID"
    common_id = f"sc761-{payload_sha[:20]}" if payload_bytes else "INVALID"
    note_sha = digest(GATE.read_bytes()) if GATE.exists() else "INVALID"
    script_sha = digest(Path(__file__).read_bytes())
    computed_failed = sum(tag.startswith("C") for tag in cert.failures)
    sourced_failed = sum(tag.startswith("S") for tag in cert.failures)
    print(f"TOTAL computed/static {cert.computed - computed_failed}/{cert.computed}")
    print(f"TOTAL sourced/written {cert.sourced - sourced_failed}/{cert.sourced}")
    print("RESULT EXIT X")
    print("FAILURE_MODE 761-NOT-EVALUABLE")
    print("GATE762_LICENSED false")
    print(f"PAYLOAD_SHA256 {payload_sha}")
    print(f"COMMON_ID {common_id}")
    print(f"NOTE_SHA256 {note_sha}")
    print(f"SCRIPT_SHA256 {script_sha}")
    print(canonical(payload).decode("ascii") if payload is not None else "INVALID")
    if cert.failures:
        print("FAILURES " + ",".join(cert.failures))
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
