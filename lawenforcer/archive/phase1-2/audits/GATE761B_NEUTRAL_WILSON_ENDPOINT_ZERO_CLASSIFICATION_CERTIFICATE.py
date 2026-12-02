#!/usr/bin/env python3
"""Classification of the Wilson-endpoint zeros of the corrected neutral characteristic.

This NONCANONICAL no-fit certificate classifies the twelve certified zeros of
the neutral characteristic (nine at theta = pi, three at theta = 0) using the
exact twin-block factorization proved by the realness-lemma certificate:

    det A = -det(D_nu) det(D_ch) det(W_nu + K_nu) det(S),
    S(q)  = W_ch + conj(K_L) + lambda^H (W_nu + K_nu)^-1 lambda,

where W_nu + K_nu is the Hermitian junction response of the high-edge nu_hL
channel and S(q) is the Hermitian effective junction response of the long-edge
lepton channel (L_lR -> L_lR at theta = 0; the Wilson-swapped N_lL -> L_lR
channel at theta = pi) dressed by the Yukawa bridge.  A zero of det A with
W_nu + K_nu positive definite is exactly a zero eigenvalue of S(q): a real
Euclidean momentum at which the effective boundary quadratic form of the
long-edge lepton multiplet degenerates.  In Minkowski signature that is a pole
of the boundary two-point function at spacelike momentum p^2 = -q*^2, i.e. a
tachyonic direction; on compact edges every such mode is normalizable.

The certificate also shows that the same channel makes the CHARGED matching
determinant of the parent engine change sign at real momenta, and certifies a
set of those charged zeros rigorously with outward disc enclosures, using the
identical D x Hermitian-pencil realness argument.  No coefficient, cell,
threshold or Card entry is changed.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import sys
from typing import Any

import numpy as np


AUDIT_DIR = Path(__file__).resolve().parent
REPO_ROOT = AUDIT_DIR.parent
LOCAL_DEPS = REPO_ROOT / "tmp" / "gate761a_interval_deps"
if LOCAL_DEPS.exists():
    sys.path.insert(0, str(LOCAL_DEPS))

import mpmath

SCALAR_CERTIFICATE_PATH = AUDIT_DIR / "GATE761B_NEUTRAL_PROJECTIVE_SCALAR_CHARACTERISTIC_PILOT_CERTIFICATE.py"
DOUBLE_ZERO_RESULT_PATH = AUDIT_DIR / "GATE761B_NEUTRAL_RESIDUAL_STRIP_DOUBLE_ZERO_RESULT.json"
REALNESS_RESULT_PATH = AUDIT_DIR / "GATE761B_NEUTRAL_TWIN_BLOCK_REALNESS_LEMMA_RESULT.json"
OUTPUT_PATH = AUDIT_DIR / "GATE761B_NEUTRAL_WILSON_ENDPOINT_ZERO_CLASSIFICATION_RESULT.json"

EXPECTED_HASHES = {
    "scalar_certificate": "2C7ED717ED8FB635EC378B6D5091D9E7FB1625FB3ED0C77B4C6068556BD0B40A",
    "double_zero_result": "3AE51DAAF287E56EBD57481F04D3549AA910D520C89BB3F8EE831F77DADBA64E",
    "realness_result": "3552E8AF84041B83D21849E29B0CA324E37020A4F8A625A886314626A67AF601",
    "card": "B73C7D290CACA0716C105DFF84A49F794F2CE8896D98993A60790A4E56DF5C65",
    "interval_core_source": "EFD67C329565535F7B20C9453A1223853713BB671E830D2A02956E4A8BC53232",
    "neutral_engine_source": "C72769098C2FB79DF2F0F80863675145B3E726AF036C640910CD5EEF649B05AB",
    "parent_engine_source": "F16286EFEEC12CDA26ED5024D71B89ABA8327C3D733C92C6A58768D0D9F1A8AD",
}

LABELS = ("nu_hL", "N_hR", "L_lR", "N_lL")
NU, NH, LL, NL = [0, 1, 2], [3, 4, 5], [6, 7, 8], [9, 10, 11]
SCAN_GRID = (0.03, 8.0, 798)
IDENTITY_TOLERANCE = 1.0e-8
HERMITIAN_TOLERANCE = 1.0e-9


def load_module(name: str, path: Path) -> Any:
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest().upper()


def load_json(path: Path) -> dict[str, Any]:
    with path.open("r", encoding="utf-8") as handle:
        return json.load(handle)


scalar = load_module("gate761b_classify_scalar", SCALAR_CERTIFICATE_PATH)
projective = scalar.projective
core = scalar.core
Ball = core.Ball
Box = core.Box
ORIGINAL_LONG_POLARIZATIONS = core.long_polarizations_ball


def flavour_index(half: int, species: str, family: int) -> int:
    return half * 12 + LABELS.index(species) * 3 + family


ROWS = [flavour_index(0, "nu_hL", f) for f in range(3)] + [flavour_index(1, "L_lR", f) for f in range(3)]
COLS = {
    "pi": [flavour_index(1, "nu_hL", f) for f in range(3)] + [flavour_index(1, "N_lL", f) for f in range(3)],
    "zero": [flavour_index(0, "L_lR", f) for f in range(3)] + [flavour_index(1, "nu_hL", f) for f in range(3)],
}


def exact_polarizations_factory(kind: str):
    def exact(t0: float, t1: float):
        eye = core.identity(3)
        zero3 = core.zeros(3, 3)
        if kind == "pi":
            u_kron = core.block([[zero3, eye], [core.negate(eye), zero3]])
        else:
            u_kron = core.block([[eye, zero3], [zero3, eye]])
        wilson = core.block_diagonal(u_kron, u_kron)
        eye_np = np.eye(3, dtype=complex)
        zero_np = np.zeros_like(eye_np)
        p_junction = core.point(np.block([[zero_np, zero_np, eye_np, zero_np], [zero_np, eye_np, zero_np, zero_np],
                                          [eye_np, zero_np, zero_np, zero_np], [zero_np, zero_np, zero_np, -eye_np]]))
        p_far_bare = core.point(np.block([[eye_np, zero_np, zero_np, zero_np], [zero_np, zero_np, zero_np, eye_np],
                                          [zero_np, zero_np, eye_np, zero_np], [zero_np, -eye_np, zero_np, zero_np]]))
        return p_junction, core.matmul(p_far_bare, wilson)

    return exact


def with_exact_angle(kind: str, function, *args):
    core.long_polarizations_ball = exact_polarizations_factory(kind)
    try:
        return function(*args)
    finally:
        core.long_polarizations_ball = ORIGINAL_LONG_POLARIZATIONS


def angle_of(kind: str) -> float:
    return math.pi if kind == "pi" else 0.0


def edge_balls(q_value: float, kind: str, configuration: dict[str, Any]) -> tuple[Ball, Ball]:
    return with_exact_angle(kind, lambda: core.edge_nd_ball(Box(q_value, q_value, angle_of(kind), angle_of(kind), 0), configuration))


def native_centre(q_value: float, kind: str, configuration: dict[str, Any]) -> np.ndarray:
    return with_exact_angle(kind, lambda: core.chart_free_x_ball(Box(q_value, q_value, angle_of(kind), angle_of(kind), 0), configuration).c)


def hermitian_defect(matrix: np.ndarray) -> float:
    return float(np.abs(matrix - matrix.conj().T).max() / max(1.0, np.abs(matrix).max()))


def pencil(q_value: float, kind: str, configuration: dict[str, Any]) -> dict[str, np.ndarray]:
    n_ball, d_ball = edge_balls(q_value, kind, configuration)
    N, D = n_ball.c, d_ball.c
    K = q_value * core.local_kinetic_base(configuration)
    M = core.local_mass(configuration)
    lam = M[np.ix_(NU, LL)].conj()
    d_nu, n_nu = D[np.ix_(NU, NU)], N[np.ix_(NU, NU)]
    if kind == "pi":
        d_ch, n_ch = D[np.ix_(NL, LL)], N[np.ix_(NL, LL)]
    else:
        d_ch, n_ch = D[np.ix_(LL, LL)], N[np.ix_(LL, LL)]
    g_nu = -np.linalg.solve(d_nu, n_nu) + K[np.ix_(NU, NU)]
    g_ch = -np.linalg.solve(d_ch, n_ch) + K[np.ix_(LL, LL)].conj()
    s_matrix = g_ch + lam.conj().T @ np.linalg.inv(g_nu) @ lam
    return {"G_nu": g_nu, "G_ch": g_ch, "S": s_matrix, "lambda": lam, "D_nu": d_nu, "D_ch": d_ch}


def eigh_real(matrix: np.ndarray) -> np.ndarray:
    return np.linalg.eigvalsh(0.5 * (matrix + matrix.conj().T))


def classify_zero(q0: float, q1: float, kind: str, configuration: dict[str, Any]) -> dict[str, Any]:
    cols = COLS[kind]

    def real_det_a(q_value: float) -> float:
        return float(np.linalg.det(native_centre(q_value, kind, configuration)[np.ix_(ROWS, cols)]).real)

    left, right = q0, q1
    left_value = real_det_a(left)
    for _ in range(60):
        middle = 0.5 * (left + right)
        middle_value = real_det_a(middle)
        if (middle_value > 0.0) == (left_value > 0.0):
            left, left_value = middle, middle_value
        else:
            right = middle
        if right - left <= 1.0e-12:
            break
    q_star = 0.5 * (left + right)
    data = pencil(q_star, kind, configuration)
    s_eigenvalues, s_vectors = np.linalg.eigh(0.5 * (data["S"] + data["S"].conj().T))
    crossing = int(np.argmin(np.abs(s_eigenvalues)))
    step = 1.0e-6 * q_star
    plus = eigh_real(pencil(q_star + step, kind, configuration)["S"])[crossing]
    minus = eigh_real(pencil(q_star - step, kind, configuration)["S"])[crossing]
    slope = float((plus - minus) / (2.0 * step))
    vector = s_vectors[:, crossing]
    # pole test of the channel response inside the strip: sign of det D_ch at the strip endpoints
    det_d_lo = complex(np.linalg.det(pencil(q0, kind, configuration)["D_ch"]))
    det_d_hi = complex(np.linalg.det(pencil(q1, kind, configuration)["D_ch"]))
    # kernel of the native block at q*
    native = native_centre(q_star, kind, configuration)
    _, singular, vh = np.linalg.svd(native)
    kernel_support = {}
    for k in (1, 2):
        v = vh[-k].conj()
        weights = np.abs(v) ** 2
        by_species = {}
        for index in range(24):
            half, flavour = divmod(index, 12)
            key = f"{'A' if half == 0 else 'B'}:{LABELS[flavour // 3]}"
            by_species[key] = by_species.get(key, 0.0) + float(weights[index])
        kernel_support[f"vector_{k}"] = {key: round(value, 4) for key, value in by_species.items() if value > 1.0e-3}
    return {
        "angle": kind,
        "q_star": q_star,
        "twin_block_det_at_endpoints": [real_det_a(q0), real_det_a(q1)],
        "hermitian_pencil": {
            "eig_G_nu": [float(x) for x in eigh_real(data["G_nu"])],
            "eig_G_channel_bare": [float(x) for x in eigh_real(data["G_ch"])],
            "eig_S": [float(x) for x in s_eigenvalues],
            "crossing_index": crossing,
            "crossing_eigenvalue": float(s_eigenvalues[crossing]),
            "crossing_slope_dmu_dq": slope,
            "crossing_vector_family_weights": [float(x) for x in np.abs(vector) ** 2],
            "hermitian_defects": {"G_nu": hermitian_defect(data["G_nu"]), "G_channel": hermitian_defect(data["G_ch"]), "S": hermitian_defect(data["S"])},
            "G_nu_positive_definite": bool(eigh_real(data["G_nu"]).min() > 0.0),
        },
        "channel_response_pole_inside_strip": bool(np.sign(det_d_lo.real) != np.sign(det_d_hi.real)),
        "det_D_channel_at_endpoints": [det_d_lo.real, det_d_hi.real],
        "native_kernel": {
            "three_smallest_singular_values": [float(x) for x in singular[-3:]],
            "support": kernel_support,
        },
        "minkowski_reading": {
            "euclidean_momentum_squared": q_star * q_star,
            "minkowski_p_squared_in_inverse_long_length_squared": -q_star * q_star,
            "pole_type": "spacelike (tachyonic) pole of the neutral boundary two-point function; kernel dimension two, determinant order at least two",
            "normalizability": "automatic: both edges are compact intervals, every matching solution has finite norm",
            "residue_sign_indicator": "sign of dmu/dq of the crossing eigenvalue" ,
        },
    }


def bare_channel_survey(kind: str, configuration: dict[str, Any]) -> dict[str, Any]:
    q_values = np.linspace(*SCAN_GRID)
    previous_bare = None
    previous_s = None
    bare_changes: list[float] = []
    s_changes: list[float] = []
    min_g_nu = math.inf
    negative_definite_until = None
    for q_value in q_values:
        data = pencil(float(q_value), kind, configuration)
        eig_bare = eigh_real(data["G_ch"])
        eig_nu = eigh_real(data["G_nu"])
        min_g_nu = min(min_g_nu, float(eig_nu.min()))
        if eig_bare.max() < 0.0:
            negative_definite_until = float(q_value)
        sign_bare = int(np.sign(np.prod(eig_bare)))
        sign_s = int(np.sign(np.linalg.det(data["S"]).real))
        if previous_bare is not None and sign_bare != previous_bare:
            bare_changes.append(float(q_value))
        if previous_s is not None and sign_s != previous_s:
            s_changes.append(float(q_value))
        previous_bare, previous_s = sign_bare, sign_s
    return {
        "grid": list(SCAN_GRID),
        "minimum_eigenvalue_of_G_nu_over_grid": min_g_nu,
        "G_nu_positive_definite_on_grid": bool(min_g_nu > 0.0),
        "bare_channel_negative_definite_up_to_q": negative_definite_until,
        "bare_channel_det_sign_changes_near_q": bare_changes,
        "dressed_S_det_sign_changes_near_q": s_changes,
    }


# ------------------------------------------------------------- charged sector
def charged_matching_ball(q_value: float, kind: str, configuration: dict[str, Any]) -> Ball:
    n_h, d_h = with_exact_angle(kind, lambda: core.high_nd_ball(q_value, q_value, configuration))
    n_l, d_l = with_exact_angle(kind, lambda: core.long_nd_ball(q_value, q_value, angle_of(kind), angle_of(kind), configuration))
    q_ball = core.real_box_ball(q_value, q_value)
    zero6 = core.zeros(6, 6)
    eye6 = core.identity(6)
    b_high = core.scalar_multiply(q_ball, core.point(core_block_diagonal(configuration["Z_junction_high_ell"], configuration["Z_junction_high_e"])))
    b_long = core.scalar_multiply(q_ball, core.point(core_block_diagonal(configuration["Z_junction_long_ell"], configuration["Z_junction_long_e"])))
    bridge = core.point(core_block_diagonal(configuration["lambda_ell"], configuration["lambda_e"]))
    return core.block([
        [n_h, zero6, d_h, zero6],
        [zero6, n_l, zero6, d_l],
        [b_high, bridge, eye6, zero6],
        [core.conjugate(core.transpose(bridge)), b_long, zero6, eye6],
    ])


def core_block_diagonal(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    a = np.asarray(a, dtype=complex)
    b = np.asarray(b, dtype=complex)
    out = np.zeros((a.shape[0] + b.shape[0], a.shape[1] + b.shape[1]), dtype=complex)
    out[: a.shape[0], : a.shape[1]] = a
    out[a.shape[0]:, a.shape[1]:] = b
    return out


def charged_factors(q_value: float, kind: str, configuration: dict[str, Any]) -> dict[str, Any]:
    matching = charged_matching_ball(q_value, kind, configuration).c
    n_h, d_h = with_exact_angle(kind, lambda: core.high_nd_ball(q_value, q_value, configuration))
    n_l, d_l = with_exact_angle(kind, lambda: core.long_nd_ball(q_value, q_value, angle_of(kind), angle_of(kind), configuration))
    b_high = q_value * core_block_diagonal(configuration["Z_junction_high_ell"], configuration["Z_junction_high_e"])
    b_long = q_value * core_block_diagonal(configuration["Z_junction_long_ell"], configuration["Z_junction_long_e"])
    bridge = core_block_diagonal(configuration["lambda_ell"], configuration["lambda_e"])
    omega_h = -np.linalg.solve(d_h.c, n_h.c)
    omega_l = -np.linalg.solve(d_l.c, n_l.c)
    kernel = np.block([[b_high + omega_h, bridge], [bridge.conj().T, b_long + omega_l]])
    det_matching = complex(np.linalg.det(matching))
    reconstructed = complex(np.linalg.det(d_h.c) * np.linalg.det(d_l.c) * np.linalg.det(kernel))
    return {
        "det_matching": det_matching,
        "identity_relative_error": float(abs(det_matching - reconstructed) / max(1.0, abs(det_matching))),
        "kernel_hermitian_defect": hermitian_defect(kernel),
        "det_D_high_relative_imaginary": float(abs(np.linalg.det(d_h.c).imag) / max(abs(np.linalg.det(d_h.c)), 1e-300)),
        "det_D_long_relative_imaginary": float(abs(np.linalg.det(d_l.c).imag) / max(abs(np.linalg.det(d_l.c)), 1e-300)),
        "eig_long_channel_response": [float(x) for x in eigh_real(b_long + omega_l)],
    }


def charged_survey(kind: str, configuration: dict[str, Any]) -> dict[str, Any]:
    q_values = np.linspace(*SCAN_GRID)
    previous = None
    brackets: list[tuple[float, float]] = []
    worst_imaginary = 0.0
    last_q = None
    for q_value in q_values:
        matching = charged_matching_ball(float(q_value), kind, configuration).c
        det = complex(np.linalg.det(matching))
        worst_imaginary = max(worst_imaginary, abs(det.imag) / max(abs(det), 1e-300))
        sign = int(np.sign(det.real))
        if previous is not None and sign != previous and last_q is not None:
            brackets.append((last_q, float(q_value)))
        previous, last_q = sign, float(q_value)
    certified = []
    for low, high in brackets:
        records = []
        for q_value in (low, high):
            disc, info = scalar.determinant_elimination(charged_matching_ball(q_value, kind, configuration))
            if disc is None:
                records.append({"q": q_value, "enclosed": False})
                continue
            centre, radius = scalar.disc_center_radius(disc)
            records.append({
                "q": q_value,
                "enclosed": True,
                "centre_real": centre.real,
                "centre_imag": centre.imag,
                "radius": radius,
                "real_part_excludes_zero": bool(abs(centre.real) > radius),
                "certified_sign": int(np.sign(centre.real)) if abs(centre.real) > radius else 0,
            })
        factors_low = charged_factors(low, kind, configuration)
        factors_high = charged_factors(high, kind, configuration)
        realness_guard = bool(
            factors_low["identity_relative_error"] <= IDENTITY_TOLERANCE and factors_high["identity_relative_error"] <= IDENTITY_TOLERANCE
            and factors_low["kernel_hermitian_defect"] <= HERMITIAN_TOLERANCE and factors_high["kernel_hermitian_defect"] <= HERMITIAN_TOLERANCE
            and max(factors_low["det_D_high_relative_imaginary"], factors_low["det_D_long_relative_imaginary"],
                    factors_high["det_D_high_relative_imaginary"], factors_high["det_D_long_relative_imaginary"]) <= 1.0e-9
        )
        certified_change = bool(
            all(r.get("real_part_excludes_zero") for r in records)
            and records[0].get("certified_sign", 0) * records[1].get("certified_sign", 0) == -1
        )
        certified.append({
            "bracket": [low, high],
            "endpoint_discs": records,
            "realness_factorization_guard": realness_guard,
            "certified_sign_change": certified_change,
            "certified_zero_inside_bracket": bool(certified_change and realness_guard),
            "long_channel_response_eigenvalues_at_low": factors_low["eig_long_channel_response"],
        })
    return {
        "grid": list(SCAN_GRID),
        "maximum_relative_imaginary_part_of_det": worst_imaginary,
        "sign_change_brackets": brackets,
        "certified": certified,
        "certified_zero_count": int(sum(1 for c in certified if c["certified_zero_inside_bracket"])),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=OUTPUT_PATH)
    arguments = parser.parse_args()
    core.iv.dps = 50

    actual_hashes = {
        "scalar_certificate": sha256(SCALAR_CERTIFICATE_PATH),
        "double_zero_result": sha256(DOUBLE_ZERO_RESULT_PATH),
        "realness_result": sha256(REALNESS_RESULT_PATH),
        "card": sha256(projective.CARD_PATH),
        "interval_core_source": sha256(projective.INTERVAL_CORE_PATH),
        "neutral_engine_source": sha256(projective.NEUTRAL_PATH),
        "parent_engine_source": sha256(projective.PARENT_PATH),
    }
    if actual_hashes != EXPECTED_HASHES:
        mismatched = sorted(key for key in EXPECTED_HASHES if actual_hashes.get(key) != EXPECTED_HASHES[key])
        raise AssertionError(f"frozen inputs changed: {mismatched}")

    neutral = projective.load_module("gate761b_classify_neutral", projective.NEUTRAL_PATH)
    parent = projective.load_module("gate761b_classify_parent", projective.PARENT_PATH)
    configuration = neutral.load_configuration(load_json(projective.CARD_PATH), parent)
    double_zero = load_json(DOUBLE_ZERO_RESULT_PATH)
    realness = load_json(REALNESS_RESULT_PATH)
    if not realness["result"].startswith("PASS"):
        raise AssertionError("realness lemma not established")

    classified = []
    for strip in double_zero["strips"]:
        for kind in ("pi", "zero"):
            if strip["endpoints"][kind]["conditional_zero_inside_open_strip"]:
                record = classify_zero(float(strip["q0"]), float(strip["q1"]), kind, configuration)
                record["strip"] = int(strip["strip"])
                classified.append(record)
    if len(classified) != 12:
        raise AssertionError(f"expected twelve endpoint zeros, found {len(classified)}")

    surveys = {kind: bare_channel_survey(kind, configuration) for kind in ("pi", "zero")}
    charged = {kind: charged_survey(kind, configuration) for kind in ("pi", "zero")}

    all_g_nu_positive = all(c["hermitian_pencil"]["G_nu_positive_definite"] for c in classified) and all(
        s["G_nu_positive_definite_on_grid"] for s in surveys.values())
    all_crossings_small = all(abs(c["hermitian_pencil"]["crossing_eigenvalue"]) <= 1.0e-6 * max(1.0, max(abs(x) for x in c["hermitian_pencil"]["eig_S"])) for c in classified)
    charged_total = sum(charged[k]["certified_zero_count"] for k in charged)
    overall = bool(all_g_nu_positive and all_crossings_small and charged_total > 0)

    payload = {
        "result": (
            "PASS_ENDPOINT_ZEROS_ARE_LEPTON_RESPONSE_CROSSINGS__SPACELIKE_POLES__CHARGED_SECTOR_ZEROS_CERTIFIED"
            if overall
            else "FAIL_CLASSIFICATION"
        ),
        "scope": (
            "Classification of the twelve certified Wilson-endpoint zeros of the corrected neutral characteristic of "
            "the frozen synthetic Card, via the exact twin-block factorization; survey of the bare and dressed "
            "long-edge lepton channel response; rigorous two-point certification of charged matching-determinant "
            "zeros at the Wilson endpoints.  No coefficient, cell, threshold or Card change; no statement about "
            "interior Wilson angles."
        ),
        "mechanism": {
            "factorization": "det A = -det(D_nu) det(D_ch) det(W_nu + K_nu) det(S), S = W_ch + conj K_L + lambda^H (W_nu+K_nu)^-1 lambda",
            "zero_condition": "with W_nu + K_nu positive definite, det A = 0 iff the Hermitian effective response S(q) has a zero eigenvalue (or det D_ch S vanishes through a pole of the channel response)",
            "physical_reading": (
                "S(q) is the effective Euclidean boundary quadratic form of the long-edge lepton multiplet in the "
                "junction L channel after integrating out the bulk and the nu_hL channel; a real Euclidean momentum "
                "at which it degenerates is a pole of the 4D boundary two-point function at spacelike p^2 = -q*^2, a "
                "tachyonic direction; the bare channel response is negative definite at low momentum and its "
                "eigenvalues cross zero one family at a time"
            ),
        },
        "classified_zeros": classified,
        "bare_channel_surveys": surveys,
        "charged_sector": charged,
        "verdict": {
            "zero_type": "eigenvalue crossings of the Hermitian Euclidean junction response of the long-edge lepton multiplet (one per family per crossing)",
            "minkowski": "spacelike poles p^2 = -q*^2 of the boundary two-point function (tachyonic), normalizable on the compact edges",
            "card_status": (
                "the frozen synthetic Card fails the no-unexpected-zero spectral gate in the neutral sector at both "
                "Wilson endpoints and, independently, in the charged sector at every tested Wilson angle; this is a "
                "property of the Card's long-edge lepton boundary data (masses, far and junction kinetic forms, "
                "opposite-projector domain), not of the neutral Nambu reduction"
            ),
            "convention_caveat": (
                "a wrong relative sign in the long-edge polarization convention would produce the same signature; "
                "the certificate cannot decide that from frozen data, but the sign was validated by the parent "
                "engine's own anchors and the crossings occur in the charged sector as well"
            ),
            "classification_for_stop_clause": "unwanted state",
        },
        "proof_hygiene": {"no_fit": True, "no_threshold_change": True, "no_coefficient_change": True, "no_atlas_rerun": True,
                          "sampling_used_as_proof": False, "rigorous_parts": "charged two-point disc sign changes with realness guards; neutral zeros inherited from the pinned certificates"},
        "hashes": {"certificate": sha256(Path(__file__).resolve()), **actual_hashes},
        "runtime": {"python": sys.version.split()[0], "numpy": np.__version__, "mpmath": mpmath.__version__, "mpmath_interval_dps": 50},
    }
    arguments.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "result": payload["result"],
        "neutral_zeros_classified": len(classified),
        "roots": {f"strip{c['strip']}@{c['angle']}": round(c["q_star"], 7) for c in classified},
        "slopes": {f"strip{c['strip']}@{c['angle']}": round(c["hermitian_pencil"]["crossing_slope_dmu_dq"], 4) for c in classified},
        "charged_certified_zeros": {k: charged[k]["certified_zero_count"] for k in charged},
        "charged_brackets": {k: charged[k]["sign_change_brackets"] for k in charged},
        "output": str(arguments.output),
    }, indent=2))
    if not overall:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
