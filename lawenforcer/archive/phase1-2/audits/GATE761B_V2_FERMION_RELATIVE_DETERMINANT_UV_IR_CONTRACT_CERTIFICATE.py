#!/usr/bin/env python3
"""Finite-sample UV/IR diagnostics for the v2 relative lepton determinants.

For the Wilson potential the fermion sectors enter only through the
theta-subtracted logarithmic ratios (assembly protocol eq. 2)

    R_N(q,theta) = log|det X24(q,theta)| - log|det X24(q,0)|      (neutral, chart-free block)
    R_e(q,theta) = log|det M(q,theta)|   - log|det M(q,0)|        (charged, matching matrix)

under the v2 boundary sign convention.  An independent transcription uses
50-digit arithmetic by default.  The ultraviolet grid is 40 integer q values
and four angles; the infrared diagnostics use four positive q values and
two angles.  These are point evaluations, not interval bounds.

The structural long-edge return suggests exponential suppression, but the
complete determinant ratio also depends on inverse junction operators and
endpoint conditioning.  Maxima on the finite grid do not bound those
factors for continuous q and theta or as q tends to infinity.  Integrating a
sample envelope therefore gives a conditional extrapolation, NOT a tail
error bound.  Finite infrared log slopes likewise do not prove an asymptotic
remainder estimate.  Pinned zero-set inputs retain their own stated domains.

This historical filename is retained for provenance.  A completed run emits
analytical status NOT_CERTIFIED even when all numerical diagnostics pass.
No regulator-independence or absolute-integrability theorem is certified by
this script.  The coloured and gauge sectors are not covered.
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

import mpmath  # noqa: E402
from mpmath import mp, mpf, matrix  # noqa: E402

CORE_PATH = AUDIT_DIR / "GATE761A_NEUTRAL_24X24_INTERVAL_CERTIFICATE.py"
NEUTRAL_PATH = AUDIT_DIR / "GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py"
PARENT_PATH = AUDIT_DIR / "GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py"
CARD_PATH = AUDIT_DIR / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
CONVENTION_PATH = AUDIT_DIR / "GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2.py"
OUTPUT_PATH = AUDIT_DIR / "GATE761B_V2_FERMION_RELATIVE_DETERMINANT_UV_IR_CONTRACT_RESULT.json"

EXPECTED_HASHES = {
    "GATE761A_NEUTRAL_24X24_INTERVAL_CERTIFICATE.py": "EFD67C329565535F7B20C9453A1223853713BB671E830D2A02956E4A8BC53232",
    "GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py": "C72769098C2FB79DF2F0F80863675145B3E726AF036C640910CD5EEF649B05AB",
    "GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py": "F16286EFEEC12CDA26ED5024D71B89ABA8327C3D733C92C6A58768D0D9F1A8AD",
    "GATE761A_SYNTHETIC_VALIDATION_CARD.json": "B73C7D290CACA0716C105DFF84A49F794F2CE8896D98993A60790A4E56DF5C65",
    "GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2.py": "4C5CCF441DE6E77127BC655063D709153B5DCA3AA0B0CBD8F4B759CA7866FF07",
    "GATE761B_NEUTRAL_V2_INTERVAL_ATLAS_COMPACT_RESULT.json": "FD4DDB8C9E6FB410CA69E942FC7C0A0ADA1A7C051FE4370D6F0CCB025319DCF6",
    "GATE761B_NEUTRAL_V2_INTERVAL_ATLAS_BRIDGE_RESULT.json": "7DD23417D42B6EF97DD39B91F06975240949C612643943836D00C6ABD58A438A",
    "GATE761B_NEUTRAL_V2_UV_COMPACTIFIED_RESULT.json": "A346EAC30270186F894ED607CFD248FA0322AEF91079D68A1399CF50312C3A3E",
    "GATE761B_NEUTRAL_V2_IR_TWO_VARIABLE_RESULT.json": "797B1A182770F52A26E29D4C1D0AE2E9A157D0FEBAA4E4F4DA68CF867C5A4EE8",
    "GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2_RESULT.json": "433A3D8D7A39F8B0B79EB022A7CA404967E27638BF7F3FD9344433AF6457D5FE",
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest().upper()


def load_module(name: str, path: Path) -> Any:
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


# --------------------------------------------------------------------------- mp helpers
def mpm(a: np.ndarray) -> matrix:
    a = np.asarray(a)
    out = matrix(a.shape[0], a.shape[1])
    for i in range(a.shape[0]):
        for j in range(a.shape[1]):
            v = complex(a[i, j])
            out[i, j] = mp.mpc(v.real, v.imag) if v.imag != 0.0 else mpf(v.real)
    return out


def zeros(r: int, c: int) -> matrix:
    return matrix(r, c)


def eye(n: int) -> matrix:
    return mp.eye(n)


def block(rows: list[list[matrix]]) -> matrix:
    heights = [row[0].rows for row in rows]
    widths = [m.cols for m in rows[0]]
    out = matrix(sum(heights), sum(widths))
    r0 = 0
    for row, h in zip(rows, heights):
        c0 = 0
        for m, w in zip(row, widths):
            for i in range(h):
                for j in range(w):
                    out[r0 + i, c0 + j] = m[i, j]
            c0 += w
        r0 += h
    return out


def bdiag(a: matrix, b: matrix) -> matrix:
    return block([[a, zeros(a.rows, b.cols)], [zeros(b.rows, a.cols), b]])


def sub(m: matrix, r0: int, r1: int, c0: int, c1: int) -> matrix:
    out = matrix(r1 - r0, c1 - c0)
    for i in range(r1 - r0):
        for j in range(c1 - c0):
            out[i, j] = m[r0 + i, c0 + j]
    return out


def transpose(m: matrix) -> matrix:
    return m.T


def conj(m: matrix) -> matrix:
    out = matrix(m.rows, m.cols)
    for i in range(m.rows):
        for j in range(m.cols):
            out[i, j] = mp.conj(m[i, j])
    return out


def transfer(q: mpf, masses: list[float], L: float) -> matrix:
    c_m, ms_m, ps_m = zeros(3, 3), zeros(3, 3), zeros(3, 3)
    for k, m in enumerate(masses):
        m = mpf(m)
        kappa = mp.sqrt(q * q + m * m)
        c = mp.cosh(kappa * L)
        s = mp.sinh(kappa * L) / kappa if kappa != 0 else mpf(L)
        c_m[k, k], ms_m[k, k], ps_m[k, k] = c, m * s, q * s
    return block([[c_m + ms_m, ps_m], [ps_m, c_m - ms_m]])


def pol_left(eps: int) -> matrix:
    return block([[eye(3), zeros(3, 3)], [zeros(3, 3), eps * eye(3)]])


def pol_right(eps: int, v2: bool) -> matrix:
    sign = eps if v2 else -eps
    return block([[zeros(3, 3), eye(3)], [sign * eye(3), zeros(3, 3)]])


def nd_from_polarized(polarized: matrix, q: mpf, far: matrix) -> tuple[matrix, matrix]:
    d = polarized.rows // 2
    t11, t12 = sub(polarized, 0, d, 0, d), sub(polarized, 0, d, d, 2 * d)
    t21, t22 = sub(polarized, d, 2 * d, 0, d), sub(polarized, d, 2 * d, d, 2 * d)
    qz = q * far
    return qz * t11 + t21, qz * t12 + t22


def high_nd(q: mpf, cfg: dict[str, Any], v2: bool) -> tuple[matrix, matrix]:
    ns, ds = [], []
    for species, chir, far_key in (("Psi_L", "L", "Z_short_PsiL"), ("Psi_R", "R", "Z_short_PsiR")):
        raw = transfer(q, [float(x) for x in np.diag(cfg[f"M_{species}"]).real], float(cfg["short_length"]))
        if chir == "L":
            pj, pf = pol_left(-1), pol_left(+1)
        else:
            pj, pf = pol_right(-1, v2), pol_right(+1, v2)
        polarized = pf * raw * transpose(conj(pj))
        n, d = nd_from_polarized(polarized, q, mpm(cfg[far_key]))
        ns.append(n)
        ds.append(d)
    return bdiag(ns[0], ns[1]), bdiag(ds[0], ds[1])


def long_nd(q: mpf, theta: mpf, cfg: dict[str, Any], v2: bool) -> tuple[matrix, matrix]:
    t = transfer(q, [float(x) for x in np.diag(cfg["M_Lm"]).real], float(cfg["long_length"]))
    a, b, c, d = sub(t, 0, 3, 0, 3), sub(t, 0, 3, 3, 6), sub(t, 3, 6, 0, 3), sub(t, 3, 6, 3, 6)
    z = zeros(3, 3)
    raw = block([[a, z, b, z], [z, a, z, b], [c, z, d, z], [z, c, z, d]])
    cs, sn = mp.cos(theta / 2), mp.sin(theta / 2)
    e = eye(3)
    u = block([[cs * e, sn * e], [-sn * e, cs * e]])
    wilson = bdiag(u, u)
    if v2:
        pj = block([[z, z, e, z], [z, e, z, z], [-e, z, z, z], [z, z, z, -e]])
        pf_bare = block([[e, z, z, z], [z, z, z, e], [z, z, e, z], [z, e, z, z]])
    else:
        pj = block([[z, z, e, z], [z, e, z, z], [e, z, z, z], [z, z, z, -e]])
        pf_bare = block([[e, z, z, z], [z, z, z, e], [z, z, e, z], [z, -e, z, z]])
    polarized = (pf_bare * wilson) * raw * transpose(conj(pj))
    far = bdiag(mpm(cfg["Z_long_Lm_2_1"]), mpm(cfg["Z_long_Lm_1_2"]))
    return nd_from_polarized(polarized, q, far)


def x24_v2(q: mpf, theta: mpf, cfg: dict[str, Any], K0: np.ndarray, M0: np.ndarray) -> matrix:
    nh, dh = high_nd(q, cfg, True)
    nl, dl = long_nd(q, theta, cfg, True)
    n, d = bdiag(nh, nl), bdiag(dh, dl)
    p_np = np.zeros((12, 12))
    p_np[3:9, 3:9] = np.eye(6)
    p, qq = mpm(p_np), mpm(np.eye(12) - p_np)
    dt = transpose(d)
    r11, r12, r21, r22 = qq + p * dt * p, p * dt * qq, qq * dt * p, p + qq * dt * qq
    r1 = block([[r11, r12], [r21, r22]])
    r2 = block([[r11, -r12], [-r21, r22]])
    s1 = block([[qq, p], [p, qq]])
    s2 = block([[qq, -p], [-p, qq]])
    k = q * mpm(K0)
    m = mpm(M0)
    xj = block([[m, -transpose(k)], [k, conj(m)]])
    bulk = block([[zeros(12, 12), transpose(n)], [-n, zeros(12, 12)]])
    return transpose(s1) * bulk * s2 + transpose(r1) * xj * r2


def charged_matching(q: mpf, theta: mpf, cfg: dict[str, Any]) -> matrix:
    nh, dh = high_nd(q, cfg, False)
    nl, dl = long_nd(q, theta, cfg, False)
    bh = q * bdiag(mpm(cfg["Z_junction_high_ell"]), mpm(cfg["Z_junction_high_e"]))
    bl = q * bdiag(mpm(cfg["Z_junction_long_ell"]), mpm(cfg["Z_junction_long_e"]))
    br = bdiag(mpm(cfg["lambda_ell"]), mpm(cfg["lambda_e"]))
    z6, i6 = zeros(6, 6), eye(6)
    return block([[nh, z6, dh, z6], [z6, nl, z6, dl], [bh, br, i6, z6], [transpose(conj(br)), bl, z6, i6]])


def log_abs_det(m: matrix) -> mpf:
    return mp.log(abs(mp.det(m)))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=OUTPUT_PATH)
    parser.add_argument("--dps", type=int, default=50)
    arguments = parser.parse_args()
    mp.dps = arguments.dps
    actual = {name: sha256(AUDIT_DIR / name) for name in EXPECTED_HASHES}
    mismatched = [name for name in EXPECTED_HASHES if actual[name] != EXPECTED_HASHES[name]]
    if mismatched:
        raise AssertionError(f"frozen inputs changed: {mismatched}")

    core = load_module("gate761b_uvir_core", CORE_PATH)
    core.iv.dps = 40
    convention = load_module("gate761b_uvir_convention", CONVENTION_PATH)
    neutral = load_module("gate761b_uvir_neutral", NEUTRAL_PATH)
    parent = load_module("gate761b_uvir_parent", PARENT_PATH)
    with CARD_PATH.open("r", encoding="utf-8") as handle:
        card = json.load(handle)
    cfg = neutral.load_configuration(card, parent)
    core.corrected_local_ledger(neutral)
    convention.install_neutral(core)
    signed = convention.wentzell_signed(cfg)
    K0, M0 = core.local_kinetic_base(cfg), core.local_mass(cfg)
    L = float(cfg["long_length"])

    # ---- transcription check against the frozen engines (v2 installed) at binary64 level
    Box = core.Box
    trans_err = 0.0
    for q, t in ((0.3, 0.7), (2.0, 2.5), (7.5, math.pi)):
        ref = core.chart_free_x_ball(Box(q, q, t, t, 0), cfg).c
        mine = np.array(x24_v2(mpf(q), mpf(t), cfg, K0, M0).tolist(), dtype=complex)
        trans_err = max(trans_err, float(np.abs(ref - mine).max() / max(1.0, np.abs(ref).max())))
        refc = parent.matching_parts(q, t, signed)[0]
        minec = np.array(charged_matching(mpf(q), mpf(t), signed).tolist(), dtype=complex)
        trans_err = max(trans_err, float(np.abs(refc - minec).max() / max(1.0, np.abs(refc).max())))

    # ---- ultraviolet: |R(q,theta)| exp(2qL) on 1 <= q <= 40 at four angles
    angles = [math.pi / 4, math.pi / 2, 3 * math.pi / 4, math.pi]
    q_values = list(range(1, 41))
    uv = {"neutral": {}, "charged": {}}
    for theta in angles:
        for label in ("neutral", "charged"):
            rows = []
            for q in q_values:
                qm = mpf(q)
                if label == "neutral":
                    r = log_abs_det(x24_v2(qm, mpf(theta), cfg, K0, M0)) - log_abs_det(x24_v2(qm, mpf(0), cfg, K0, M0))
                else:
                    r = log_abs_det(charged_matching(qm, mpf(theta), signed)) - log_abs_det(charged_matching(qm, mpf(0), signed))
                rows.append((q, float(r), float(abs(r) * mp.exp(2 * qm * L))))
            uv[label][f"{theta:.6f}"] = rows
    # Sample maxima only: not suprema on q>=1 or continuous theta.
    constants = {}
    for label in ("neutral", "charged"):
        for m in (0, 1, 2):
            constants[f"{label}_m{m}"] = max(row[2] / (1 + row[0]) ** m for rows in uv[label].values() for row in rows)
    # decay rate check: log|R| slope on 20 <= q <= 40 (should approach -2L)
    rates = {}
    for label in ("neutral", "charged"):
        worst = -math.inf
        for rows in uv[label].values():
            sel = [(q, r) for q, r, _ in rows if q >= 20 and r != 0.0]
            slope = (math.log(abs(sel[-1][1])) - math.log(abs(sel[0][1]))) / (sel[-1][0] - sel[0][0])
            worst = max(worst, slope)
        rates[label] = worst
    # Conditional sample-envelope extrapolation.  No all-q envelope is proved,
    # so this integral is not an upper bound on the actual determinant tail.
    q0 = mpf(8)
    tail_integral = mp.quad(lambda x: x ** 3 * (1 + x) ** 2 * mp.exp(-2 * x * L), [q0, mp.inf])
    tail_extrapolation = float((2 * constants["charged_m2"] + constants["neutral_m2"]) * tail_integral)

    # ---- infrared: log slopes of R at fixed theta as q -> 0
    ir = {}
    for label in ("neutral", "charged"):
        entry = {}
        for theta in (math.pi / 2, math.pi):
            vals = []
            for q in (1e-2, 1e-3, 1e-4, 1e-5):
                qm = mpf(q)
                if label == "neutral":
                    r = log_abs_det(x24_v2(qm, mpf(theta), cfg, K0, M0)) - log_abs_det(x24_v2(qm, mpf(0), cfg, K0, M0))
                else:
                    r = log_abs_det(charged_matching(qm, mpf(theta), signed)) - log_abs_det(charged_matching(qm, mpf(0), signed))
                vals.append((q, float(r)))
            slopes = [(vals[i][1] - vals[i + 1][1]) / (math.log(vals[i][0]) - math.log(vals[i + 1][0])) for i in range(3)]
            entry[f"{theta:.6f}"] = {"values": vals, "log_slopes": slopes}
        ir[label] = entry
    neutral_ir_order = ir["neutral"][f"{math.pi:.6f}"]["log_slopes"][-1]
    charged_ir_order = ir["charged"][f"{math.pi:.6f}"]["log_slopes"][-1]

    zero_set = {}
    for name in EXPECTED_HASHES:
        if name.endswith("_RESULT.json"):
            with (AUDIT_DIR / name).open("r", encoding="utf-8") as handle:
                zero_set[name] = json.load(handle)["result"]
    zero_set_statuses_accepted = all(v.startswith("CERTIFIED") or v.startswith("PASS") for v in zero_set.values())

    ok = bool(trans_err < 1e-9 and rates["neutral"] < -1.9 * L and rates["charged"] < -1.9 * L and zero_set_statuses_accepted
              and abs(neutral_ir_order + 6.0) < 5e-2 and abs(charged_ir_order - round(charged_ir_order)) < 5e-2)
    payload = {
        "schema_version": 2,
        "result": ("DIAGNOSTICS_PASS__LEPTON_UV_IR_INTEGRABILITY_NOT_CERTIFIED" if ok else "DIAGNOSTICS_FAIL__LEPTON_UV_IR_INTEGRABILITY_NOT_CERTIFIED"),
        "analytical_status": "NOT_CERTIFIED",
        "diagnostics_passed": ok,
        "contract": {
            "sectors": ["neutral (Nambu, chart-free block)", "charged Q=-1 (matching matrix)"],
            "status": "OPEN",
            "target_statement": ("Prove a continuous-domain bound |R_s(q,theta)| <= C_s (1+q)^m exp(-2qL) at large q, "
                                 "a controlled logarithmic infrared remainder, and domain-complete zero-freeness, sufficient for int_0^inf q^3 |Xi_F,lep| dq < inf"),
            "mechanism_uv": "long-edge round-trip suppression is a structural motivation; it is not a bound on the complete determinant ratio without control of inverse junction operators",
            "mechanism_ir": "the sampled log slopes are compatible with logarithmic growth; q^3 log q is integrable if the asymptotic expansion and remainder are established",
            "regulator_independence_certified": False,
        },
        "transcription_check_relative_error": trans_err,
        "ultraviolet": {"grid_q": q_values, "angles": angles, "abs_R_times_exp_2qL": uv, "sample_maxima_C_m": constants,
                        "continuous_domain_bound_certified": False,
                        "large_q_log_slope_max_over_angles": rates, "expected_slope": -2.0 * L,
                        "sample_envelope_tail_extrapolation_q_ge_8": {"formula": "(2 C_charged,2 + C_neutral,2) int_8^inf q^3 (1+q)^2 e^{-2qL} dq", "value": tail_extrapolation,
                            "is_certified_bound": False, "note": "C values are finite-sample maxima; this is not an error bar or an upper bound on the actual tail. The expression omits the optional overall 1/(8 pi^2) integral normalization."}},
        "infrared": {"log_slopes": ir, "sampled_neutral_log_slope": neutral_ir_order, "sampled_charged_log_slope": charged_ir_order,
                     "asymptotic_remainder_certified": False},
        "zero_set_inputs": zero_set,
        "zero_set_inputs_scope": "Pinned statuses are provenance only; this script does not enlarge or independently verify the domain of any input certificate.",
        "unresolved_proof_obligations": [
            "Bound the complete determinant response, including the required matrix inverses, for continuous theta and all sufficiently large q.",
            "Cover q between samples and beyond q=40 with outward-rounded enclosures or an analytic estimate, and derive a valid tail bound from that estimate.",
            "Establish the infrared determinant orders with nonvanishing leading factors and a controlled remainder on the stated theta domain; treat the joint q,theta origin where uniformity is required.",
            "Compose the pinned zero-set certificates with their exact domains and endpoints rather than inferring domain-complete zero-freeness from status prefixes.",
        ],
        "not_covered": ["coloured Q=+2/3 and Q=-1/3 sectors (same structure expected, not run here)", "gauge/BFV sector (separate regulator decision)"],
        "freeze": {"canonical_edits": 0, "card_changes": 0, "threshold_changes": 0, "frozen_files_edited": 0},
        "hashes": {**actual, Path(__file__).name: sha256(Path(__file__).resolve())},
        "runtime": {"python": sys.version.split()[0], "numpy": np.__version__, "mpmath": mpmath.__version__, "dps": arguments.dps},
    }
    arguments.output.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({"result": payload["result"], "analytical_status": payload["analytical_status"], "diagnostics_passed": ok,
                      "transcription": trans_err, "sample_maxima_C_m": constants, "rates": rates, "sample_envelope_tail_extrapolation": tail_extrapolation,
                      "neutral_ir_order": neutral_ir_order, "charged_ir_order": charged_ir_order,
                      "sample_neutral_pi": uv["neutral"][f"{math.pi:.6f}"][::8], "sample_charged_pi": uv["charged"][f"{math.pi:.6f}"][::8]}, indent=2))
    if not ok:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
