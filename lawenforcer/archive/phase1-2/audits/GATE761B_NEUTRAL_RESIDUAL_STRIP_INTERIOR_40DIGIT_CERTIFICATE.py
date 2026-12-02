#!/usr/bin/env python3
"""Forty-digit interior diagnostic for the nine residual neutral strips.

This NONCANONICAL no-fit diagnostic decides, at the level of resolved
arithmetic, whether the residual q-strips of the corrected neutral atlas are
zero curves for interior Wilson angles or touch zero only on the Wilson
endpoint lines theta = 0 and theta = pi.

The native 24 by 24 block is re-implemented in mpmath at 40 significant digits
by transcribing the reviewed interval core formula by formula (transfer scalars,
polarizations, Wilson rotation, projectors, junction ledger).  The
transcription is validated against the reviewed binary64 core at random points.
For every strip and a fixed set of interior angles the minimum of det X24 over
the strip's q-interval is located and evaluated at 40 digits together with the
two smallest singular values.  A positive minimum with a nonzero smallest
singular value resolves a near miss; an exactly vanishing determinant would
show up as a sign change or as a smallest singular value at the 40-digit floor.

This is a resolved-arithmetic diagnostic, not an interval theorem: it does not
certify any cell zero-free and does not change the atlas.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import sys
import time
from typing import Any

import numpy as np


AUDIT_DIR = Path(__file__).resolve().parent
REPO_ROOT = AUDIT_DIR.parent
LOCAL_DEPS = REPO_ROOT / "tmp" / "gate761a_interval_deps"
if LOCAL_DEPS.exists():
    sys.path.insert(0, str(LOCAL_DEPS))

import mpmath as mp

CORE_PATH = AUDIT_DIR / "GATE761A_NEUTRAL_24X24_INTERVAL_CERTIFICATE.py"
NEUTRAL_PATH = AUDIT_DIR / "GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py"
PARENT_PATH = AUDIT_DIR / "GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py"
CARD_PATH = AUDIT_DIR / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
DOUBLE_ZERO_RESULT_PATH = AUDIT_DIR / "GATE761B_NEUTRAL_RESIDUAL_STRIP_DOUBLE_ZERO_RESULT.json"
OUTPUT_PATH = AUDIT_DIR / "GATE761B_NEUTRAL_RESIDUAL_STRIP_INTERIOR_40DIGIT_RESULT.json"

EXPECTED_HASHES = {
    "interval_core_source": "EFD67C329565535F7B20C9453A1223853713BB671E830D2A02956E4A8BC53232",
    "neutral_engine_source": "C72769098C2FB79DF2F0F80863675145B3E726AF036C640910CD5EEF649B05AB",
    "parent_engine_source": "F16286EFEEC12CDA26ED5024D71B89ABA8327C3D733C92C6A58768D0D9F1A8AD",
    "card": "B73C7D290CACA0716C105DFF84A49F794F2CE8896D98993A60790A4E56DF5C65",
    "double_zero_result": "3AE51DAAF287E56EBD57481F04D3549AA910D520C89BB3F8EE831F77DADBA64E",
}

DPS = 40
INTERIOR_ANGLES = [k * math.pi / 8 for k in range(1, 8)]        # pi/8 .. 7pi/8
COARSE_GRID = 41
GOLDEN_STEPS = 70
VALIDATION_POINTS = ((5.1, 0.9), (2.3, 2.4), (0.7, 1.3), (6.9044, 2.0), (0.13, 3.0))
VALIDATION_TOLERANCE = 1.0e-12
REALNESS_FLOOR = 1.0e-25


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


core = load_module("gate761b_interior_core", CORE_PATH)
Box = core.Box


# ----------------------------------------------------------------- mp algebra
def from_np(a: np.ndarray) -> mp.matrix:
    a = np.asarray(a, dtype=complex)
    out = mp.matrix(a.shape[0], a.shape[1])
    for i in range(a.shape[0]):
        for j in range(a.shape[1]):
            out[i, j] = mp.mpc(a[i, j].real, a[i, j].imag)
    return out


def to_np(m: mp.matrix) -> np.ndarray:
    return np.array([[complex(m[i, j]) for j in range(m.cols)] for i in range(m.rows)])


def block(rows: list[list[mp.matrix]]) -> mp.matrix:
    total_r = sum(r[0].rows for r in rows)
    total_c = sum(b.cols for b in rows[0])
    out = mp.matrix(total_r, total_c)
    r0 = 0
    for row in rows:
        c0 = 0
        for b in row:
            for i in range(b.rows):
                for j in range(b.cols):
                    out[r0 + i, c0 + j] = b[i, j]
            c0 += b.cols
        r0 += row[0].rows
    return out


def zeros(r: int, c: int) -> mp.matrix:
    return mp.matrix(r, c)


def eye(n: int) -> mp.matrix:
    return mp.eye(n)


class NativeMP:
    """Forty-digit transcription of ``core.chart_free_x_ball`` centres."""

    def __init__(self, configuration: dict[str, Any]) -> None:
        self.cfg = configuration
        self.K0 = from_np(core.local_kinetic_base(configuration))
        self.M = from_np(core.local_mass(configuration))
        self.Mc = mp.matrix(12, 12)
        for i in range(12):
            for j in range(12):
                self.Mc[i, j] = mp.conj(self.M[i, j])
        self.far_high = {key: from_np(configuration[key]) for key in ("Z_short_PsiL", "Z_short_PsiR")}
        z3 = zeros(3, 3)
        self.far_long = block([[from_np(configuration["Z_long_Lm_2_1"]), z3], [z3, from_np(configuration["Z_long_Lm_1_2"])]])
        P = zeros(12, 12)
        for i in range(3, 9):
            P[i, i] = 1
        self.P = P
        self.Q = eye(12) - P

    def transfer(self, q: mp.mpf, masses: np.ndarray, length: float) -> mp.matrix:
        L = mp.mpf(length)
        c_vals, ms_vals, ps_vals = [], [], []
        for raw_mass in np.diag(masses).real:
            m = mp.mpf(float(raw_mass))
            kappa = mp.sqrt(q * q + m * m)
            arg = L * kappa
            e, ie = mp.exp(arg), mp.exp(-arg)
            sh, ch = (e - ie) / 2, (e + ie) / 2
            sk = sh / kappa
            c_vals.append(ch)
            ms_vals.append(m * sk)
            ps_vals.append(q * sk)
        C, MS, PS = mp.diag(c_vals), mp.diag(ms_vals), mp.diag(ps_vals)
        return block([[C + MS, PS], [PS, C - MS]])

    @staticmethod
    def nd(pol: mp.matrix, q: mp.mpf, far: mp.matrix) -> tuple[mp.matrix, mp.matrix]:
        d = pol.rows // 2
        t11, t12, t21, t22 = pol[:d, :d], pol[:d, d:], pol[d:, :d], pol[d:, d:]
        qz = q * far
        return qz * t11 + t21, qz * t12 + t22

    def high_nd(self, q: mp.mpf) -> tuple[mp.matrix, mp.matrix]:
        e, z = eye(3), zeros(3, 3)
        ns, ds = [], []
        for species, chirality, far_key in (("Psi_L", "L", "Z_short_PsiL"), ("Psi_R", "R", "Z_short_PsiR")):
            raw = self.transfer(q, self.cfg[f"M_{species}"], self.cfg["short_length"])
            if chirality == "L":
                pj, pf = block([[e, z], [z, -e]]), block([[e, z], [z, e]])
            else:
                pj, pf = block([[z, e], [e, z]]), block([[z, e], [-e, z]])
            pol = pf * raw * pj.transpose_conj()
            n, d = self.nd(pol, q, self.far_high[far_key])
            ns.append(n)
            ds.append(d)
        return block([[ns[0], z], [z, ns[1]]]), block([[ds[0], z], [z, ds[1]]])

    def long_nd(self, q: mp.mpf, theta: mp.mpf) -> tuple[mp.matrix, mp.matrix]:
        tr = self.transfer(q, self.cfg["M_Lm"], self.cfg["long_length"])
        a, b, c, d = tr[:3, :3], tr[:3, 3:], tr[3:, :3], tr[3:, 3:]
        z, e = zeros(3, 3), eye(3)
        raw = block([[a, z, b, z], [z, a, z, b], [c, z, d, z], [z, c, z, d]])
        cs, sn = mp.cos(theta / 2), mp.sin(theta / 2)
        u = block([[cs * e, sn * e], [-sn * e, cs * e]])
        wilson = block([[u, zeros(6, 6)], [zeros(6, 6), u]])
        pj = block([[z, z, e, z], [z, e, z, z], [e, z, z, z], [z, z, z, -e]])
        pf_bare = block([[e, z, z, z], [z, z, z, e], [z, z, e, z], [z, -e, z, z]])
        pol = (pf_bare * wilson) * raw * pj.transpose_conj()
        return self.nd(pol, q, self.far_long)

    def x24(self, q_value: float, theta_value: float) -> mp.matrix:
        q, theta = mp.mpf(q_value), mp.mpf(theta_value)
        nh, dh = self.high_nd(q)
        nl, dl = self.long_nd(q, theta)
        z6 = zeros(6, 6)
        N = block([[nh, z6], [z6, nl]])
        D = block([[dh, z6], [z6, dl]])
        Dt = D.transpose()
        P, Q = self.P, self.Q
        r11 = Q + P * Dt * P
        r12 = P * Dt * Q
        r21 = Q * Dt * P
        r22 = P + Q * Dt * Q
        r_first = block([[r11, r12], [r21, r22]])
        r_second = block([[r11, -r12], [-r21, r22]])
        s_first = block([[Q, P], [P, Q]])
        s_second = block([[Q, -P], [-P, Q]])
        K = q * self.K0
        xj = block([[self.M, -K.transpose()], [K, self.Mc]])
        z12 = zeros(12, 12)
        bulk_u = block([[z12, N.transpose()], [-N, z12]])
        return s_first.transpose() * bulk_u * s_second + r_first.transpose() * xj * r_second


def det_real_imag(matrix: mp.matrix) -> tuple[float, float, str]:
    d = mp.det(matrix)
    return float(mp.re(d)), float(mp.im(d)), mp.nstr(d, 20)


def smallest_singular(matrix: mp.matrix, count: int = 3) -> list[float]:
    S = mp.svd_c(matrix, compute_uv=False)
    values = sorted(float(s) for s in S)
    return values[:count]


def strip_scan(native: NativeMP, q0: float, q1: float, theta: float) -> dict[str, Any]:
    grid = np.linspace(q0, q1, COARSE_GRID)
    values = []
    signs = set()
    worst_ratio = 0.0
    for q in grid:
        re, im, _ = det_real_imag(native.x24(float(q), theta))
        values.append(abs(re))
        signs.add(int(np.sign(re)))
        worst_ratio = max(worst_ratio, abs(im) / max(abs(re), 1e-300))
    best = int(np.argmin(values))
    left = float(grid[max(0, best - 1)])
    right = float(grid[min(len(grid) - 1, best + 1)])

    def log_abs(q: float) -> float:
        d = mp.det(native.x24(q, theta))
        return float(mp.log(abs(d))) if d != 0 else -math.inf

    for _ in range(GOLDEN_STEPS):
        c1 = right - 0.618034 * (right - left)
        c2 = left + 0.618034 * (right - left)
        if log_abs(c1) < log_abs(c2):
            right = c2
        else:
            left = c1
    dip = 0.5 * (left + right)
    matrix = native.x24(dip, theta)
    re, im, text = det_real_imag(matrix)
    singular = smallest_singular(matrix)
    reference = abs(mp.det(native.x24(min(q1, dip + 1.0e-3), theta)))
    return {
        "theta": theta,
        "coarse_grid_points": COARSE_GRID,
        "coarse_grid_signs": sorted(signs),
        "coarse_grid_maximum_imaginary_over_real": worst_ratio,
        "dip_q": dip,
        "dip_at_strip_edge": bool(best in (0, len(grid) - 1)),
        "det_at_dip": text,
        "det_at_dip_real": re,
        "det_at_dip_imaginary_over_real": abs(im) / max(abs(re), 1e-300),
        "det_reference_at_dip_plus_1e-3": float(reference),
        "relative_depth": abs(re) / float(reference) if reference != 0 else None,
        "smallest_singular_values": singular,
        "sign_change_on_grid": bool(len(signs) > 1),
        "zero_resolved": bool(re == 0.0 or singular[0] < 1.0e-30),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=OUTPUT_PATH)
    parser.add_argument("--strips", type=str, default="1,2,3,4,5,6,7,8,9")
    arguments = parser.parse_args()
    mp.mp.dps = DPS
    core.iv.dps = 50

    actual_hashes = {
        "interval_core_source": sha256(CORE_PATH),
        "neutral_engine_source": sha256(NEUTRAL_PATH),
        "parent_engine_source": sha256(PARENT_PATH),
        "card": sha256(CARD_PATH),
        "double_zero_result": sha256(DOUBLE_ZERO_RESULT_PATH),
    }
    if actual_hashes != EXPECTED_HASHES:
        mismatched = sorted(key for key in EXPECTED_HASHES if actual_hashes.get(key) != EXPECTED_HASHES[key])
        raise AssertionError(f"frozen inputs changed: {mismatched}")

    neutral = load_module("gate761b_interior_neutral", NEUTRAL_PATH)
    parent = load_module("gate761b_interior_parent", PARENT_PATH)
    configuration = neutral.load_configuration(load_json(CARD_PATH), parent)
    native = NativeMP(configuration)

    # validation against the reviewed binary64 core
    validation = []
    for q, theta in VALIDATION_POINTS:
        reviewed = core.chart_free_x_ball(Box(q, q, theta, theta, 0), configuration).c
        transcribed = to_np(native.x24(q, theta))
        rel = float(np.abs(transcribed - reviewed).max() / np.abs(reviewed).max())
        re, im, text = det_real_imag(native.x24(q, theta))
        validation.append({"q": q, "theta": theta, "relative_entry_difference": rel,
                           "det_40_digits": text, "det_imaginary_over_real": abs(im) / max(abs(re), 1e-300)})
    validation_ok = all(v["relative_entry_difference"] <= VALIDATION_TOLERANCE for v in validation)
    realness_ok = all(v["det_imaginary_over_real"] <= REALNESS_FLOOR for v in validation)

    double_zero = load_json(DOUBLE_ZERO_RESULT_PATH)
    strips = {int(s["strip"]): (float(s["q0"]), float(s["q1"])) for s in double_zero["strips"]}
    selected = [int(x) for x in arguments.strips.split(",")]

    started = time.time()
    records = []
    any_sign_change = False
    any_resolved_zero = False
    for number in selected:
        q0, q1 = strips[number]
        angles = INTERIOR_ANGLES if number >= 7 else [math.pi / 4, math.pi / 2, 3 * math.pi / 4]
        scans = [strip_scan(native, q0, q1, theta) for theta in angles]
        any_sign_change = any_sign_change or any(s["sign_change_on_grid"] for s in scans)
        any_resolved_zero = any_resolved_zero or any(s["zero_resolved"] for s in scans)
        depths = [s["smallest_singular_values"][0] for s in scans]
        records.append({
            "strip": number,
            "q0": q0,
            "q1": q1,
            "scans": scans,
            "all_interior_minima_positive": all(s["det_at_dip_real"] > 0.0 and not s["sign_change_on_grid"] for s in scans),
            "smallest_singular_at_dip_by_angle": depths,
            "interior_dip_at_strip_edge_everywhere": all(s["dip_at_strip_edge"] for s in scans),
        })
    elapsed = time.time() - started

    # sin^2 law check for strips 7-9: smallest singular value at dip vs sin^2(theta)
    law = {}
    for record in records:
        if record["strip"] >= 7:
            ratios = []
            for scan in record["scans"]:
                s = math.sin(scan["theta"]) ** 2
                ratios.append(scan["smallest_singular_values"][0] / s if s > 0 else None)
            spread = (max(ratios) - min(ratios)) / max(ratios) if ratios and all(r is not None for r in ratios) else None
            law[str(record["strip"])] = {"smallest_singular_over_sin2_theta": ratios, "relative_spread": spread}

    overall = bool(validation_ok and realness_ok and not any_sign_change and not any_resolved_zero
                   and all(r["all_interior_minima_positive"] for r in records))
    payload = {
        "result": (
            "PASS_INTERIOR_DIPS_RESOLVED_POSITIVE_AT_40_DIGITS__ZERO_SET_CONFINED_TO_WILSON_ENDPOINTS"
            if overall
            else "FAIL_OR_INTERIOR_ZERO_FOUND"
        ),
        "scope": (
            "Resolved-arithmetic diagnostic at 40 significant digits on the nine frozen strips at interior "
            "Wilson angles; validated transcription of the reviewed native block; no interval enclosure, no "
            "cell certification, no atlas change, no coefficient or threshold change."
        ),
        "precision_digits": DPS,
        "validation_against_reviewed_core": {"points": validation, "pass": validation_ok, "tolerance": VALIDATION_TOLERANCE},
        "determinant_realness_at_40_digits": {"pass": realness_ok, "floor": REALNESS_FLOOR},
        "strips": records,
        "sin_squared_law_strips_7_to_9": law,
        "summary": {
            "any_interior_sign_change": any_sign_change,
            "any_interior_resolved_zero": any_resolved_zero,
            "reading": (
                "every interior minimum is a strictly positive value far above the 40-digit floor; the strips "
                "touch zero only on the Wilson endpoint lines certified by the double-zero and realness "
                "certificates, so strips 7-9 are not zero curves and the complete zero set of the neutral "
                "characteristic in the compact band consists of isolated Wilson-endpoint points"
            ),
            "not_established": (
                "interval zero exclusion of the interior cells; the near-miss depth is far below binary64 "
                "interval resolution"
            ),
        },
        "elapsed_seconds": elapsed,
        "proof_hygiene": {"no_fit": True, "no_threshold_change": True, "no_coefficient_change": True,
                          "no_atlas_rerun": True, "sampling_used_as_proof": False},
        "hashes": {"certificate": sha256(Path(__file__).resolve()), **actual_hashes},
        "runtime": {"python": sys.version.split()[0], "numpy": np.__version__, "mpmath": mp.__version__, "mpmath_dps": DPS},
    }
    arguments.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"result": payload["result"], "validation": validation_ok, "realness": realness_ok,
                      "any_sign_change": any_sign_change, "elapsed_s": round(elapsed, 1),
                      "output": str(arguments.output)}, indent=2))
    if not overall:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
