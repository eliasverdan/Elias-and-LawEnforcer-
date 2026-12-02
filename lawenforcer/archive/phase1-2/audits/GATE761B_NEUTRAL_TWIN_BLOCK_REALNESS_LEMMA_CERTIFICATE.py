#!/usr/bin/env python3
"""Realness lemma for the twin blocks of the corrected neutral characteristic.

This NONCANONICAL no-fit certificate discharges the one conditional step of
the residual-strip double-zero certificate.  At the exact Wilson endpoints the
twin 6 by 6 block A of the native 24 by 24 block factorizes exactly as

    theta = pi :  A^T = diag(D_nu, D_NL) * [[-(W_nu + K_nu), lambda],
                                            [-lambda^H, -(W_NL + conj K_L)]],
    theta = 0  :  A^T = diag(D_LL, D_nu) * [[lambda^H, W_LL + conj K_L],
                                            [-(W_nu + K_nu), lambda]],

where D_* are Dirichlet transfer blocks, W_* = -D_*^-1 N_* are the edge
responses, K_* = q Z_junction are the Hermitian junction kinetic forms, and
lambda is the neutral Yukawa bridge.  Every factor has a real determinant:

  * det D_* is real because D_* = (q Z + t22 t12^-1) t12 with Z Hermitian,
    t12 real and t22 t12^-1 real symmetric;
  * W_* + K_* is Hermitian because the per-family transfer is real and
    unimodular and Z, K are Hermitian;
  * the second factor is diag(I,-I) or the half swap times a Hermitian matrix.

Hence det A(q) is real for every q at both endpoints, and the endpoint sign
changes certified by the double-zero certificate force genuine zeros.  The
algebra is exact; every identity is also evaluated numerically along the
strips and on a coarse global grid so that any derivation slip fails loudly.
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

CORE_PATH = AUDIT_DIR / "GATE761A_NEUTRAL_24X24_INTERVAL_CERTIFICATE.py"
NEUTRAL_PATH = AUDIT_DIR / "GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py"
PARENT_PATH = AUDIT_DIR / "GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py"
CARD_PATH = AUDIT_DIR / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
DOUBLE_ZERO_CERTIFICATE_PATH = AUDIT_DIR / "GATE761B_NEUTRAL_RESIDUAL_STRIP_DOUBLE_ZERO_CERTIFICATE.py"
DOUBLE_ZERO_RESULT_PATH = AUDIT_DIR / "GATE761B_NEUTRAL_RESIDUAL_STRIP_DOUBLE_ZERO_RESULT.json"
OUTPUT_PATH = AUDIT_DIR / "GATE761B_NEUTRAL_TWIN_BLOCK_REALNESS_LEMMA_RESULT.json"

EXPECTED_HASHES = {
    "interval_core_source": "EFD67C329565535F7B20C9453A1223853713BB671E830D2A02956E4A8BC53232",
    "neutral_engine_source": "C72769098C2FB79DF2F0F80863675145B3E726AF036C640910CD5EEF649B05AB",
    "parent_engine_source": "F16286EFEEC12CDA26ED5024D71B89ABA8327C3D733C92C6A58768D0D9F1A8AD",
    "card": "B73C7D290CACA0716C105DFF84A49F794F2CE8896D98993A60790A4E56DF5C65",
    "double_zero_certificate": "474F8BECFFA4B3FFD4DDD6F18A2BD112A2E592F5882DD629EF889ADBEBF62763",
    "double_zero_result": "3AE51DAAF287E56EBD57481F04D3549AA910D520C89BB3F8EE831F77DADBA64E",
}

# Relative guards for exact algebraic identities evaluated in binary64: entries reach 1e6-1e7 at q ~ 8,
# so roundoff can reach ~1e-10 relative; a derivation slip would give O(1) defects.
IDENTITY_TOLERANCE = 1.0e-8
HERMITIAN_TOLERANCE = 1.0e-9
REALNESS_TOLERANCE = 1.0e-9
SAMPLES_PER_STRIP = 41
GLOBAL_GRID = 160

LABELS = ("nu_hL", "N_hR", "L_lR", "N_lL")
NU, NH, LL, NL = [0, 1, 2], [3, 4, 5], [6, 7, 8], [9, 10, 11]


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


core = load_module("gate761b_realness_core", CORE_PATH)
Ball = core.Ball
Box = core.Box
ORIGINAL_LONG_POLARIZATIONS = core.long_polarizations_ball


def flavour_index(half: int, species: str, family: int) -> int:
    return half * 12 + LABELS.index(species) * 3 + family


ROWS = [flavour_index(0, "nu_hL", f) for f in range(3)] + [flavour_index(1, "L_lR", f) for f in range(3)]
COLS_PI = [flavour_index(1, "nu_hL", f) for f in range(3)] + [flavour_index(1, "N_lL", f) for f in range(3)]
COLS_ZERO = [flavour_index(0, "L_lR", f) for f in range(3)] + [flavour_index(1, "nu_hL", f) for f in range(3)]
SIGN_BLOCK = np.diag([1.0, 1.0, 1.0, -1.0, -1.0, -1.0])
HALF_SWAP = np.block([[np.zeros((3, 3)), np.eye(3)], [np.eye(3), np.zeros((3, 3))]])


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
        p_junction = core.point(
            np.block(
                [
                    [zero_np, zero_np, eye_np, zero_np],
                    [zero_np, eye_np, zero_np, zero_np],
                    [eye_np, zero_np, zero_np, zero_np],
                    [zero_np, zero_np, zero_np, -eye_np],
                ]
            )
        )
        p_far_bare = core.point(
            np.block(
                [
                    [eye_np, zero_np, zero_np, zero_np],
                    [zero_np, zero_np, zero_np, eye_np],
                    [zero_np, zero_np, eye_np, zero_np],
                    [zero_np, -eye_np, zero_np, zero_np],
                ]
            )
        )
        return p_junction, core.matmul(p_far_bare, wilson)

    return exact


def endpoint_pieces(q_value: float, kind: str, configuration: dict[str, Any]) -> dict[str, np.ndarray]:
    """Native block, edge N/D blocks, junction K and M at an exact Wilson endpoint."""

    angle = math.pi if kind == "pi" else 0.0
    core.long_polarizations_ball = exact_polarizations_factory(kind)
    try:
        box = Box(q_value, q_value, angle, angle, 0)
        native = core.chart_free_x_ball(box, configuration).c
        n_ball, d_ball = core.edge_nd_ball(box, configuration)
        polarization_junction, polarization_far = core.long_polarizations_ball(angle, angle)
    finally:
        core.long_polarizations_ball = ORIGINAL_LONG_POLARIZATIONS
    transfer = core.transfer_ball(q_value, q_value, configuration["M_Lm"], configuration["long_length"]).c
    a, b = transfer[:3, :3], transfer[:3, 3:]
    c, d = transfer[3:, :3], transfer[3:, 3:]
    zero = np.zeros((3, 3), dtype=complex)
    raw = np.block([[a, zero, b, zero], [zero, a, zero, b], [c, zero, d, zero], [zero, c, zero, d]])
    polarized = polarization_far.c @ raw @ polarization_junction.c.conj().T
    return {
        "native": native,
        "N": n_ball.c,
        "D": d_ball.c,
        "K": q_value * core.local_kinetic_base(configuration),
        "M": core.local_mass(configuration),
        "long_t12": polarized[:6, 6:],
        "long_t22": polarized[6:, 6:],
        "high_transfer": core.transfer_ball(q_value, q_value, configuration["M_Psi_L"], configuration["short_length"]).c,
    }


def hermitian_defect(matrix: np.ndarray) -> float:
    return float(np.abs(matrix - matrix.conj().T).max() / max(1.0, np.abs(matrix).max()))


def relative_imaginary(value: complex) -> float:
    magnitude = abs(value)
    return float(abs(value.imag) / magnitude) if magnitude > 0.0 else 0.0


def symmetric_defect(matrix: np.ndarray) -> float:
    return float(np.abs(matrix - matrix.T).max() / max(1.0, np.abs(matrix).max()))


def factorization_record(q_value: float, kind: str, configuration: dict[str, Any]) -> dict[str, Any]:
    pieces = endpoint_pieces(q_value, kind, configuration)
    native, N, D, K, M = pieces["native"], pieces["N"], pieces["D"], pieces["K"], pieces["M"]
    lam = M[np.ix_(NU, LL)].conj()                 # M[nu, L_lR] stores conj(lambda_ell)
    k_nu = K[np.ix_(NU, NU)]
    k_l = K[np.ix_(LL, LL)]
    d_nu, n_nu = D[np.ix_(NU, NU)], N[np.ix_(NU, NU)]
    w_nu = -np.linalg.solve(d_nu, n_nu)
    g_nu = w_nu + k_nu
    if kind == "pi":
        block = native[np.ix_(ROWS, COLS_PI)]
        d_ch, n_ch = D[np.ix_(NL, LL)], N[np.ix_(NL, LL)]
        w_ch = -np.linalg.solve(d_ch, n_ch)
        g_ch = w_ch + k_l.conj()
        hermitian_factor = np.block([[-g_nu, lam], [lam.conj().T, g_ch]])          # diag(I,-I) * H
        second = np.block([[-g_nu, lam], [-lam.conj().T, -g_ch]])
        predicted_transpose = np.block([[d_nu, np.zeros((3, 3))], [np.zeros((3, 3)), d_ch]]) @ second
        sign_factor = -1.0                                                          # det diag(I,-I) = -1
        channel_name = "N_lL -> L_lR (Wilson-swapped long channel)"
    else:
        block = native[np.ix_(ROWS, COLS_ZERO)]
        d_ch, n_ch = D[np.ix_(LL, LL)], N[np.ix_(LL, LL)]
        w_ch = -np.linalg.solve(d_ch, n_ch)
        g_ch = w_ch + k_l.conj()
        hermitian_factor = np.block([[g_ch, lam.conj().T], [lam, -g_nu]])           # H0 * half swap
        second = np.block([[lam.conj().T, g_ch], [-g_nu, lam]])
        predicted_transpose = np.block([[d_ch, np.zeros((3, 3))], [np.zeros((3, 3)), d_nu]]) @ second
        sign_factor = -1.0                                                          # det half swap = -1
        channel_name = "L_lR -> L_lR (direct long channel)"
    identity_defect = float(np.abs(block.T - predicted_transpose).max() / max(1.0, np.abs(block).max()))
    det_block = complex(np.linalg.det(block))
    det_d_nu = complex(np.linalg.det(d_nu))
    det_d_ch = complex(np.linalg.det(d_ch))
    det_hermitian = complex(np.linalg.det(hermitian_factor))
    reconstructed = det_d_nu * det_d_ch * sign_factor * det_hermitian
    # transfer-level structural facts
    t12, t22 = pieces["long_t12"], pieces["long_t22"]
    ratio = t22 @ np.linalg.inv(t12)
    high = pieces["high_transfer"]
    h11, h12, h21, h22 = high[:3, :3], high[:3, 3:], high[3:, :3], high[3:, 3:]
    unimodular_high = float(np.abs(h11 @ h22 - h12 @ h21 - np.eye(3)).max())
    return {
        "q": q_value,
        "channel": channel_name,
        "factorization_identity_relative_defect": identity_defect,
        "hermitian_defects": {
            "W_nu_plus_K_nu": hermitian_defect(g_nu),
            "W_channel_plus_conj_K_L": hermitian_defect(g_ch),
            "signed_second_factor": hermitian_defect(hermitian_factor),
        },
        "determinant_realness": {
            "det_D_nu_relative_imaginary": relative_imaginary(det_d_nu),
            "det_D_channel_relative_imaginary": relative_imaginary(det_d_ch),
            "det_block_relative_imaginary": relative_imaginary(det_block),
            "det_block": [det_block.real, det_block.imag],
            "reconstructed_from_factors": [reconstructed.real, reconstructed.imag],
            "reconstruction_relative_error": float(abs(det_block - reconstructed) / max(1.0, abs(det_block))),
        },
        "transfer_facts": {
            "long_t12_imaginary_part": float(np.abs(t12.imag).max()),
            "long_t22_imaginary_part": float(np.abs(t22.imag).max()),
            "long_t22_t12_inverse_symmetric_defect": symmetric_defect(ratio),
            "high_per_family_unimodularity_defect": unimodular_high,
            "high_transfer_imaginary_part": float(np.abs(high.imag).max()),
        },
        "spectra": {
            "eig_W_nu_plus_K_nu": [float(x) for x in np.linalg.eigvalsh(g_nu)],
            "eig_W_channel_plus_conj_K_L": [float(x) for x in np.linalg.eigvalsh(g_ch)],
        },
    }


def record_passes(record: dict[str, Any]) -> bool:
    return bool(
        record["factorization_identity_relative_defect"] <= IDENTITY_TOLERANCE
        and max(record["hermitian_defects"].values()) <= HERMITIAN_TOLERANCE
        and record["determinant_realness"]["det_D_nu_relative_imaginary"] <= REALNESS_TOLERANCE
        and record["determinant_realness"]["det_D_channel_relative_imaginary"] <= REALNESS_TOLERANCE
        and record["determinant_realness"]["det_block_relative_imaginary"] <= REALNESS_TOLERANCE
        and record["determinant_realness"]["reconstruction_relative_error"] <= IDENTITY_TOLERANCE
        and record["transfer_facts"]["long_t12_imaginary_part"] == 0.0
        and record["transfer_facts"]["long_t22_imaginary_part"] == 0.0
        and record["transfer_facts"]["long_t22_t12_inverse_symmetric_defect"] <= IDENTITY_TOLERANCE
        and record["transfer_facts"]["high_per_family_unimodularity_defect"] <= 1.0e-9
        and record["transfer_facts"]["high_transfer_imaginary_part"] == 0.0
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=OUTPUT_PATH)
    arguments = parser.parse_args()
    core.iv.dps = 50

    actual_hashes = {
        "interval_core_source": sha256(CORE_PATH),
        "neutral_engine_source": sha256(NEUTRAL_PATH),
        "parent_engine_source": sha256(PARENT_PATH),
        "card": sha256(CARD_PATH),
        "double_zero_certificate": sha256(DOUBLE_ZERO_CERTIFICATE_PATH),
        "double_zero_result": sha256(DOUBLE_ZERO_RESULT_PATH),
    }
    if actual_hashes != EXPECTED_HASHES:
        mismatched = sorted(key for key in EXPECTED_HASHES if actual_hashes.get(key) != EXPECTED_HASHES[key])
        raise AssertionError(f"frozen inputs changed: {mismatched}")

    neutral = load_module("gate761b_realness_neutral", NEUTRAL_PATH)
    parent = load_module("gate761b_realness_parent", PARENT_PATH)
    configuration = neutral.load_configuration(load_json(CARD_PATH), parent)
    double_zero = load_json(DOUBLE_ZERO_RESULT_PATH)
    strips = [(float(s["q0"]), float(s["q1"])) for s in double_zero["strips"]]
    if len(strips) != 9:
        raise AssertionError("expected nine frozen strips")

    card_kinetic_hermitian = {
        key: hermitian_defect(np.asarray(configuration[key]))
        for key in ("Z_short_PsiL", "Z_short_PsiR", "Z_long_Lm_2_1", "Z_long_Lm_1_2",
                    "Z_junction_high_ell", "Z_junction_long_ell", "Z_neutral6")
    }
    card_masses_real = {
        key: float(np.abs(np.asarray(configuration[key]).imag).max()) for key in ("M_Psi_L", "M_Psi_R", "M_Lm")
    }

    strip_records: list[dict[str, Any]] = []
    all_pass = True
    worst = {"identity": 0.0, "hermitian": 0.0, "realness": 0.0}
    for number, (q0, q1) in enumerate(strips, start=1):
        entry: dict[str, Any] = {"strip": number, "q0": q0, "q1": q1}
        for kind in ("pi", "zero"):
            records = [factorization_record(float(q), kind, configuration) for q in np.linspace(q0, q1, SAMPLES_PER_STRIP)]
            passes = all(record_passes(r) for r in records)
            all_pass = all_pass and passes
            for r in records:
                worst["identity"] = max(worst["identity"], r["factorization_identity_relative_defect"],
                                        r["determinant_realness"]["reconstruction_relative_error"])
                worst["hermitian"] = max(worst["hermitian"], max(r["hermitian_defects"].values()))
                worst["realness"] = max(worst["realness"], r["determinant_realness"]["det_block_relative_imaginary"],
                                        r["determinant_realness"]["det_D_nu_relative_imaginary"],
                                        r["determinant_realness"]["det_D_channel_relative_imaginary"])
            entry[kind] = {
                "samples": SAMPLES_PER_STRIP,
                "all_identities_pass": passes,
                "endpoint_records": [records[0], records[-1]],
                "maximum_factorization_defect": max(r["factorization_identity_relative_defect"] for r in records),
                "maximum_hermitian_defect": max(max(r["hermitian_defects"].values()) for r in records),
                "maximum_det_block_relative_imaginary": max(r["determinant_realness"]["det_block_relative_imaginary"] for r in records),
            }
        strip_records.append(entry)

    global_records = {}
    for kind in ("pi", "zero"):
        records = [factorization_record(float(q), kind, configuration) for q in np.linspace(0.03, 8.0, GLOBAL_GRID)]
        passes = all(record_passes(r) for r in records)
        all_pass = all_pass and passes
        global_records[kind] = {
            "grid": [0.03, 8.0, GLOBAL_GRID],
            "all_identities_pass": passes,
            "maximum_factorization_defect": max(r["factorization_identity_relative_defect"] for r in records),
            "maximum_hermitian_defect": max(max(r["hermitian_defects"].values()) for r in records),
            "maximum_det_block_relative_imaginary": max(r["determinant_realness"]["det_block_relative_imaginary"] for r in records),
        }

    card_ok = max(card_kinetic_hermitian.values()) <= 1.0e-15 and max(card_masses_real.values()) == 0.0
    all_pass = all_pass and card_ok

    # pinned double-zero conclusion: with realness discharged, the endpoint sign changes force zeros
    conditional_pi = [s["endpoints"]["pi"]["conditional_zero_inside_open_strip"] for s in double_zero["strips"]]
    conditional_zero = [s["endpoints"]["zero"]["conditional_zero_inside_open_strip"] for s in double_zero["strips"]]

    payload = {
        "result": (
            "PASS_TWIN_BLOCK_DETERMINANT_REAL_BY_EXACT_FACTORIZATION__DOUBLE_ZERO_THEOREM_UNCONDITIONAL"
            if all_pass
            else "FAIL_TWIN_BLOCK_REALNESS_LEMMA"
        ),
        "scope": (
            "Exact algebraic factorization of the twin block at the two Wilson endpoints, evaluated as "
            "binary64 drift guards along the nine frozen strips and on a coarse global grid; no coefficient, "
            "cell, threshold or Card change; no statement about interior Wilson angles."
        ),
        "lemma": {
            "statement": "det A(q, theta_end) is real for every q > 0 at theta_end in {0, pi}",
            "factorization_pi": "A^T = diag(D_nu, D_NL) [[-(W_nu+K_nu), lambda],[-lambda^H, -(W_NL+conj K_L)]]",
            "factorization_zero": "A^T = diag(D_LL, D_nu) [[lambda^H, W_LL+conj K_L],[-(W_nu+K_nu), lambda]]",
            "determinant_pi": "det A = -det(D_nu) det(D_NL) det([[-(W_nu+K_nu), lambda],[lambda^H, W_NL+conj K_L]])",
            "determinant_zero": "det A = -det(D_LL) det(D_nu) det([[W_LL+conj K_L, lambda^H],[lambda, -(W_nu+K_nu)]])",
            "why_det_D_real": (
                "D_* = (q Z + t22 t12^-1) t12 with Z Hermitian (Card), t12 and t22 real (real masses, real "
                "polarizations, exact endpoint Wilson rotation) and t22 t12^-1 real symmetric (per-family "
                "block structure of the transfer), so det D_* = det(Hermitian) det(real)"
            ),
            "why_W_plus_K_Hermitian": (
                "W = -(q Z t12 + t22)^-1 (q Z t11 + t21) with real per-family unimodular transfer blocks "
                "(t11 t22 - t12 t21 = I) and Hermitian Z; the cross terms cancel by unimodularity and the "
                "diagonal terms are Hermitian, so W is Hermitian; K = q Z_junction is Hermitian"
            ),
            "why_second_factor_real": (
                "the second factor equals diag(I,-I) (theta = pi) or the half swap (theta = 0) times a "
                "Hermitian matrix, each of determinant -1"
            ),
            "conclusion": (
                "all three determinant factors are real, so det A is real wherever D_nu and D_channel are "
                "invertible and, by continuity, everywhere"
            ),
        },
        "card_structure": {
            "kinetic_forms_hermitian_defects": card_kinetic_hermitian,
            "bulk_masses_maximum_imaginary_part": card_masses_real,
            "pass": card_ok,
        },
        "tolerances": {
            "identity": IDENTITY_TOLERANCE,
            "hermitian": HERMITIAN_TOLERANCE,
            "realness": REALNESS_TOLERANCE,
        },
        "worst_observed": worst,
        "strips": strip_records,
        "global_grid": global_records,
        "double_zero_upgrade": {
            "pinned_double_zero_result": double_zero["result"],
            "strips_with_endpoint_sign_change_at_pi": int(sum(conditional_pi)),
            "strips_with_endpoint_sign_change_at_zero": int(sum(conditional_zero)),
            "statement": (
                "with det A real along every strip, a certified opposite real sign at the two frozen "
                "endpoints forces a zero of det A inside the open strip by the intermediate value theorem; "
                "since the native determinant carries det(A)^2 at the endpoint angle, each such zero is a "
                "genuine zero of the neutral characteristic of order at least two"
            ),
            "unconditional_zeros": {
                "theta_pi": int(sum(conditional_pi)) if all_pass else 0,
                "theta_zero": int(sum(conditional_zero)) if all_pass else 0,
            },
        },
        "proof_hygiene": {
            "no_fit": True,
            "no_threshold_change": True,
            "no_coefficient_change": True,
            "no_atlas_rerun": True,
            "sampling_used_as_proof": False,
            "numerical_checks_are_drift_guards_for_exact_algebra": True,
        },
        "hashes": {"certificate": sha256(Path(__file__).resolve()), **actual_hashes},
        "runtime": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "mpmath": mpmath.__version__,
            "mpmath_interval_dps": 50,
        },
    }
    arguments.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"result": payload["result"], "worst_observed": worst, "card_pass": card_ok,
                      "unconditional": payload["double_zero_upgrade"]["unconditional_zeros"],
                      "output": str(arguments.output)}, indent=2))
    if not all_pass:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
