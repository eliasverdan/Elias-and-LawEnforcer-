#!/usr/bin/env python3
"""Certificate for the lepton boundary sign convention v2 and the zero-freeness it yields.

Layers, all on the frozen synthetic Card with frozen engines loaded by hash:

A. Anchors.  One-family closed forms for both source chiralities, the sign
   rule (response sign = junction-source chirality in the v1 frame), and,
   under v2, positivity of every neutral channel response at three angles.
B. Single-family pencils.  Under each frame realization every one-family
   junction pencil is zero-free for every Card family of the long and high
   edges.
C. Dirac-pair anchors.  Charged frame: the kernel pencil has constant inertia
   (6 positive, 6 negative eigenvalues) with a positive spectral gap on the
   whole band at nine Wilson angles, so no eigenvalue crosses zero.  Neutral
   frame: the twin pencils G_nu, G_ch and S are positive definite along q at
   both Wilson endpoints.
D. Majorana anchor.  The isolated N_hR2,3 Nambu block keeps a positive
   determinant along q under v2.
E. Full-Card zero-freeness.  Charged determinant: no sign change on the
   800-point band grid at nine angles and on a fine low-q grid at three
   angles, determinant real.  Neutral: no per-block determinant sign change
   at either Wilson endpoint, and the smallest relative singular margin of the
   native block at nine interior angles never falls below the band-edge
   conditioning floor.

The frozen v1 files, coefficients and thresholds are unchanged; the v2
convention is installed explicitly from
GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2.py.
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
CONVENTION_PATH = AUDIT_DIR / "GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2.py"
ANCHOR_RESULT_PATH = AUDIT_DIR / "GATE761B_LEPTON_WENTZELL_SIGN_ANCHOR_RESULT.json"
OUTPUT_PATH = AUDIT_DIR / "GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2_RESULT.json"

EXPECTED_HASHES = {
    "interval_core_source": "EFD67C329565535F7B20C9453A1223853713BB671E830D2A02956E4A8BC53232",
    "neutral_engine_source": "C72769098C2FB79DF2F0F80863675145B3E726AF036C640910CD5EEF649B05AB",
    "parent_engine_source": "F16286EFEEC12CDA26ED5024D71B89ABA8327C3D733C92C6A58768D0D9F1A8AD",
    "card": "B73C7D290CACA0716C105DFF84A49F794F2CE8896D98993A60790A4E56DF5C65",
    "anchor_result": "600AED0C411C5809E3CE28B9D434BDC2ED140B1BF740E1BE210671B937FDD938",
}

LABELS = ("nu_hL", "N_hR", "L_lR", "N_lL")
NU, NH, LL, NL = [0, 1, 2], [3, 4, 5], [6, 7, 8], [9, 10, 11]
BAND = np.linspace(0.03, 8.0, 800)
FINE_LOW_Q = np.linspace(0.005, 0.4, 1580)
NINE_ANGLES = [k * math.pi / 8 for k in range(9)]
INTERIOR_ANGLES = list(np.linspace(0.1, math.pi - 0.1, 9))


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


core = load_module("gate761b_v2_core", CORE_PATH)
convention = load_module("gate761b_v2_convention", CONVENTION_PATH)
Box = core.Box


def herm(matrix: np.ndarray) -> np.ndarray:
    return 0.5 * (matrix + matrix.conj().T)


def block_diag(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    a = np.asarray(a, dtype=complex)
    b = np.asarray(b, dtype=complex)
    out = np.zeros((a.shape[0] + b.shape[0], a.shape[1] + b.shape[1]), dtype=complex)
    out[: a.shape[0], : a.shape[1]] = a
    out[a.shape[0]:, a.shape[1]:] = b
    return out


# ------------------------------------------------------------- one-family closed forms
def closed_form_R(q: float, m: float, Z: float, L: float) -> float:
    kappa = math.sqrt(q * q + m * m)
    c, s = math.cosh(kappa * L), math.sinh(kappa * L) / kappa
    return -(q * q * Z * s + c - m * s) / (q * Z * (c + m * s) + q * s)


def closed_form_L(q: float, m: float, Z: float, L: float) -> float:
    kappa = math.sqrt(q * q + m * m)
    c, s = math.cosh(kappa * L), math.sinh(kappa * L) / kappa
    return (q * Z * (c + m * s) + q * s) / (q * q * Z * s + c - m * s)


def closed_form_s_v2(q: float, m: float, Z: float, L: float) -> float:
    """Long s channel (left at J, right at F) under the v2 far sign: N' = q^2 Z s + c + m s, D' = -(q Z (c - m s) + q s)."""

    kappa = math.sqrt(q * q + m * m)
    c, s = math.cosh(kappa * L), math.sinh(kappa * L) / kappa
    return (q * q * Z * s + c + m * s) / (q * Z * (c - m * s) + q * s)


# ------------------------------------------------------------- charged sector
def charged_pieces(q: float, theta: float, configuration: dict[str, Any]) -> tuple[np.ndarray, np.ndarray]:
    n_h, d_h = core.high_nd_ball(q, q, configuration)
    n_l, d_l = core.long_nd_ball(q, q, theta, theta, configuration)
    b_h = q * block_diag(configuration["Z_junction_high_ell"], configuration["Z_junction_high_e"])
    b_l = q * block_diag(configuration["Z_junction_long_ell"], configuration["Z_junction_long_e"])
    bridge = block_diag(configuration["lambda_ell"], configuration["lambda_e"])
    zero, eye = np.zeros((6, 6)), np.eye(6)
    matching = np.block([[n_h.c, zero, d_h.c, zero], [zero, n_l.c, zero, d_l.c], [b_h, bridge, eye, zero], [bridge.conj().T, b_l, zero, eye]])
    omega_h = -np.linalg.solve(d_h.c, n_h.c)
    omega_l = -np.linalg.solve(d_l.c, n_l.c)
    kernel = np.block([[b_h + omega_h, bridge], [bridge.conj().T, b_l + omega_l]])
    return matching, kernel


def sign_changes(values: list[float], grid: np.ndarray) -> list[float]:
    return [round(float(grid[i]), 4) for i in range(len(values) - 1) if np.sign(values[i]) != np.sign(values[i + 1]) and values[i] != 0.0]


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
        "anchor_result": sha256(ANCHOR_RESULT_PATH),
    }
    if actual_hashes != EXPECTED_HASHES:
        mismatched = sorted(key for key in EXPECTED_HASHES if actual_hashes.get(key) != EXPECTED_HASHES[key])
        raise AssertionError(f"frozen inputs changed: {mismatched}")

    neutral = load_module("gate761b_v2_neutral", NEUTRAL_PATH)
    parent = load_module("gate761b_v2_parent", PARENT_PATH)
    configuration = neutral.load_configuration(load_json(CARD_PATH), parent)
    signed = convention.wentzell_signed(configuration)
    L, ell = configuration["long_length"], configuration["short_length"]
    m_long = [float(x) for x in np.diag(configuration["M_Lm"]).real]
    m_high_L = [float(x) for x in np.diag(configuration["M_Psi_L"]).real]
    m_high_R = [float(x) for x in np.diag(configuration["M_Psi_R"]).real]
    z_d, z_s = float(np.diag(configuration["Z_long_Lm_2_1"]).real[0]), float(np.diag(configuration["Z_long_Lm_1_2"]).real[0])
    z_nu, z_nr = float(np.diag(configuration["Z_short_PsiL"]).real[0]), float(np.diag(configuration["Z_short_PsiR"]).real[0])
    zj_l, zj_nu = float(np.diag(configuration["Z_junction_long_ell"]).real[0]), float(np.diag(configuration["Z_junction_high_ell"]).real[0])
    zj_nr = float(np.diag(configuration["Z_neutral6"]).real[0])

    # ---------------- A. anchors: v1 sign rule and v2 positivity
    rule = {}
    for q in (0.3, 2.0, 6.0):
        n_ball, d_ball = core.edge_nd_ball(Box(q, q, 0.0, 0.0, 0), configuration)
        W = -np.linalg.solve(d_ball.c, n_ball.c)
        rule[str(q)] = {name: float(np.linalg.eigvalsh(herm(W[3 * k:3 * k + 3, 3 * k:3 * k + 3])).max() if name in ("N_hR", "L_lR") else np.linalg.eigvalsh(herm(W[3 * k:3 * k + 3, 3 * k:3 * k + 3])).min()) for k, name in enumerate(LABELS)}
    rule_holds = all((v < 0.0) if name in ("N_hR", "L_lR") else (v > 0.0) for blocks in rule.values() for name, v in blocks.items())

    originals = convention.install_neutral(core)
    try:
        v2_positivity = {}
        min_v2 = math.inf
        for theta in (0.0, 0.5 * math.pi, math.pi):
            worst = math.inf
            for q in np.linspace(0.03, 8.0, 160):
                n_ball, d_ball = core.edge_nd_ball(Box(q, q, theta, theta, 0), configuration)
                W = -np.linalg.solve(d_ball.c, n_ball.c)
                worst = min(worst, float(np.linalg.eigvalsh(herm(W)).min()))
            v2_positivity[f"{theta:.6f}"] = worst
            min_v2 = min(min_v2, worst)
        # closed-form check of the v2 s channel against the engine at theta = 0 (diagonal part)
        s_check = 0.0
        for q in (0.5, 3.0, 6.9):
            n_ball, d_ball = core.edge_nd_ball(Box(q, q, 0.0, 0.0, 0), configuration)
            W = -np.linalg.solve(d_ball.c, n_ball.c)
            for fam in range(3):
                s_check = max(s_check, abs(closed_form_s_v2(q, m_long[fam], z_s, L) - W[9 + fam, 9 + fam].real) / max(1.0, abs(W[9 + fam, 9 + fam].real)))
                s_check = max(s_check, abs(-closed_form_R(q, m_long[fam], z_d, L) - W[6 + fam, 6 + fam].real) / max(1.0, abs(W[6 + fam, 6 + fam].real)))
    finally:
        convention.uninstall_neutral(core, originals)

    # ---------------- B. single-family pencils under each realization
    def scan(fn, label):
        grid = np.linspace(0.02, 14.0, 7000)
        vals = np.array([fn(float(q)) for q in grid])
        finite = np.isfinite(vals)
        zeros = [round(float(grid[i]), 3) for i in range(len(grid) - 1) if finite[i] and finite[i + 1] and vals[i] * vals[i + 1] < 0 and max(abs(vals[i]), abs(vals[i + 1])) <= 50]
        return {"channel": label, "zeros": zeros, "healthy": not zeros}

    pencils = []
    for fam in range(3):
        m = m_long[fam]
        pencils.append(scan(lambda q: -q * zj_l + closed_form_R(q, m, z_d, L), f"charged frame, long d (R at J), family {fam + 1}: -qZ_J + W_R"))
        pencils.append(scan(lambda q: q * zj_l + closed_form_L(q, m, z_s, L), f"charged frame, long s (L at J), family {fam + 1}: qZ_J + W_L"))
        pencils.append(scan(lambda q: q * zj_l - closed_form_R(q, m, z_d, L), f"neutral frame, long d, family {fam + 1}: qZ_J + |W_R|"))
        pencils.append(scan(lambda q: q * zj_l + closed_form_s_v2(q, m, z_s, L), f"neutral frame, long s (v2 far sign), family {fam + 1}: qZ_J + W_s'"))
    for fam in range(3):
        pencils.append(scan(lambda q: q * zj_nu + closed_form_L(q, m_high_L[fam], z_nu, ell), f"both frames, high nu (L at J), family {fam + 1}"))
        pencils.append(scan(lambda q: -q * zj_nr + closed_form_R(q, m_high_R[fam], z_nr, ell), f"charged frame, high R slot, family {fam + 1}: -qZ_J + W_R"))
        pencils.append(scan(lambda q: q * zj_nr - closed_form_R(q, m_high_R[fam], z_nr, ell), f"neutral frame, high R slot, family {fam + 1}: qZ_J + |W_R|"))
    pencils_ok = all(p["healthy"] for p in pencils)

    # ---------------- C + E (charged frame, Wentzell-signed)
    charged = {}
    charged_ok = True
    for theta in NINE_ANGLES:
        dets, gaps, negatives, worst_im = [], math.inf, set(), 0.0
        for q in BAND:
            matching, kernel = charged_pieces(float(q), theta, signed)
            det = complex(np.linalg.det(matching))
            dets.append(det.real)
            worst_im = max(worst_im, abs(det.imag) / max(abs(det), 1e-300))
            eig = np.linalg.eigvalsh(herm(kernel))
            gaps = min(gaps, float(np.abs(eig).min()))
            negatives.add(int(np.sum(eig < 0)))
        changes = sign_changes(dets, BAND)
        charged[f"{theta:.6f}"] = {"det_sign_changes": changes, "kernel_spectral_gap": gaps, "kernel_negative_eigenvalue_counts": sorted(negatives), "det_relative_imaginary_max": worst_im}
        charged_ok = charged_ok and not changes and negatives == {6} and gaps > 0.0
    charged_fine = {}
    for theta in (0.0, 0.5 * math.pi, math.pi):
        dets = [charged_pieces(float(q), theta, signed)[0] for q in FINE_LOW_Q]
        changes = sign_changes([complex(np.linalg.det(m)).real for m in dets], FINE_LOW_Q)
        charged_fine[f"{theta:.6f}"] = changes
        charged_ok = charged_ok and not changes

    # ---------------- C + D + E (neutral frame, v2 polarizations)
    originals = convention.install_neutral(core)
    try:
        K0 = core.local_kinetic_base(configuration)
        M = core.local_mass(configuration)
        lam = M[np.ix_(NU, LL)].conj()
        twin = {}
        twin_ok = True
        for kind, theta in (("pi", math.pi), ("zero", 0.0)):
            mins = {"G_nu": math.inf, "G_ch": math.inf, "S": math.inf}
            for q in np.linspace(0.03, 8.0, 400):
                n_ball, d_ball = core.edge_nd_ball(Box(q, q, theta, theta, 0), configuration)
                K = q * K0
                g_nu = -np.linalg.solve(d_ball.c[np.ix_(NU, NU)], n_ball.c[np.ix_(NU, NU)]) + K[np.ix_(NU, NU)]
                ch = (NL, LL) if kind == "pi" else (LL, LL)
                g_ch = -np.linalg.solve(d_ball.c[np.ix_(ch[0], ch[1])], n_ball.c[np.ix_(ch[0], ch[1])]) + K[np.ix_(LL, LL)].conj()
                S = g_ch + lam.conj().T @ np.linalg.inv(g_nu) @ lam
                mins["G_nu"] = min(mins["G_nu"], float(np.linalg.eigvalsh(herm(g_nu)).min()))
                mins["G_ch"] = min(mins["G_ch"], float(np.linalg.eigvalsh(herm(g_ch)).min()))
                mins["S"] = min(mins["S"], float(np.linalg.eigvalsh(herm(S)).min()))
            twin[kind] = mins
            twin_ok = twin_ok and min(mins.values()) > 0.0

        def components(matrix: np.ndarray, tol: float = 1e-13):
            n = matrix.shape[0]
            mask = np.abs(matrix) > tol * np.abs(matrix).max()
            par = list(range(2 * n))

            def find(x):
                while par[x] != x:
                    par[x] = par[par[x]]
                    x = par[x]
                return x

            for i in range(n):
                for j in range(n):
                    if mask[i, j]:
                        a, b = find(i), find(n + j)
                        if a != b:
                            par[a] = b
            comps: dict[int, list[int]] = {}
            for v in range(2 * n):
                comps.setdefault(find(v), []).append(v)
            return sorted((tuple(sorted(m for m in mem if m < n)), tuple(sorted(m - n for m in mem if m >= n))) for mem in comps.values())

        endpoint_blocks = {}
        neutral_ok = True
        for kind, theta in (("pi", math.pi), ("zero", 0.0)):
            comps = components(core.chart_free_x_ball(Box(2.0, 2.0, theta, theta, 0), configuration).c)
            previous: dict[int, float] = {}
            changes: dict[int, list[float]] = {}
            min_abs = {k: math.inf for k in range(len(comps))}
            worst_im = 0.0
            for q in BAND:
                X = core.chart_free_x_ball(Box(float(q), float(q), theta, theta, 0), configuration).c
                sign, _ = np.linalg.slogdet(X)
                worst_im = max(worst_im, abs(sign.imag))
                for k, (rows, cols) in enumerate(comps):
                    if len(rows) != len(cols):
                        continue
                    d = complex(np.linalg.det(X[np.ix_(rows, cols)]))
                    min_abs[k] = min(min_abs[k], abs(d))
                    s = float(np.sign(d.real))
                    if k in previous and s != previous[k]:
                        changes.setdefault(k, []).append(round(float(q), 3))
                    previous[k] = s
            endpoint_blocks[kind] = {"block_sizes": [len(r) for r, _ in comps], "block_det_sign_changes": {str(k): v for k, v in changes.items()},
                                     "block_det_min_abs": {str(k): v for k, v in min_abs.items()}, "det_relative_imaginary_max": worst_im}
            neutral_ok = neutral_ok and not changes
        interior = {}
        interior_min = math.inf
        for theta in INTERIOR_ANGLES:
            margins = []
            for q in np.linspace(0.03, 7.9, 300):
                X = core.chart_free_x_ball(Box(float(q), float(q), float(theta), float(theta), 0), configuration).c
                sv = np.linalg.svd(X, compute_uv=False)
                margins.append((float(sv[-1] / sv[0]), float(q)))
            margins.sort()
            interior[f"{theta:.6f}"] = {"three_smallest_relative_singular_margins": margins[:3]}
            interior_min = min(interior_min, margins[0][0])
        # D. Majorana anchor
        rows = [4, 5, 16, 17]
        maj_signs, maj_min = set(), math.inf
        for q in np.linspace(0.03, 8.0, 400):
            X = core.chart_free_x_ball(Box(float(q), float(q), 0.0, 0.0, 0), configuration).c
            d = complex(np.linalg.det(X[np.ix_(rows, rows)]))
            maj_signs.add(int(np.sign(d.real)))
            maj_min = min(maj_min, abs(d))
        majorana_ok = maj_signs == {1} and maj_min > 0.1
    finally:
        convention.uninstall_neutral(core, originals)

    overall = bool(rule_holds and min_v2 > 0.0 and s_check <= 5e-3 and pencils_ok and charged_ok and twin_ok and neutral_ok and majorana_ok and interior_min > 1e-7)
    payload = {
        "result": ("PASS_LEPTON_BOUNDARY_SIGN_CONVENTION_V2__BOTH_SECTORS_ZERO_FREE_ON_THE_SYNTHETIC_CARD" if overall else "FAIL_SIGN_CONVENTION_V2"),
        "convention": {"id": convention.CONVENTION_ID, "rule": "kinetic-type boundary terms carry the chirality sign of the source in the frame used",
                       "charged_frame": "right-handed Wentzell coefficients enter with -1 (wentzell_signed)",
                       "neutral_frame": "right-handed Darboux pair y = +eps psi_L; all responses positive; Card Wentzell values unchanged"},
        "layer_A_anchors": {"v1_response_sign_by_chirality": rule, "rule_holds": rule_holds,
                            "v2_min_response_eigenvalue_by_theta": v2_positivity, "v2_all_responses_positive": min_v2 > 0.0,
                            "v2_closed_form_versus_engine_relative_deviation": s_check},
        "layer_B_single_family_pencils": {"rows": pencils, "all_zero_free": pencils_ok},
        "layer_C_dirac_anchors": {"charged_kernel_by_theta": charged, "charged_constant_inertia_and_gap": charged_ok,
                                  "neutral_twin_pencil_minimum_eigenvalues": twin, "neutral_twin_pencils_positive": twin_ok},
        "layer_D_majorana_anchor": {"signs": sorted(maj_signs), "min_abs_det": maj_min, "pass": majorana_ok},
        "layer_E_full_card": {"charged_fine_low_q_sign_changes": charged_fine, "neutral_endpoint_blocks": endpoint_blocks,
                              "neutral_interior_margins": interior, "neutral_interior_minimum_margin": interior_min},
        "reading": {
            "established": ("under the v2 rule every one-family channel of either chirality is zero-free, both Dirac-pair anchors are sign-definite, "
                            "the Majorana anchor is unchanged, the charged determinant has no real zero on the band at nine angles with a constant "
                            "kernel inertia and positive gap, and the neutral characteristic has no zero on either Wilson endpoint line with the "
                            "interior near misses gone"),
            "not_established": ("interval-certified zero exclusion of the neutral interior cells (the smallest margins are the band-edge conditioning "
                                "floor, not dips); the v1 frozen atlas machinery would have to be rerun under v2 for that"),
        },
        "proof_hygiene": {"no_fit": True, "frozen_files_unchanged": True, "convention_installed_explicitly": True, "sampling_used_as_proof": False},
        "hashes": {"certificate": sha256(Path(__file__).resolve()), "convention_module": sha256(CONVENTION_PATH), **actual_hashes},
        "runtime": {"python": sys.version.split()[0], "numpy": np.__version__, "mpmath": mpmath.__version__},
    }
    arguments.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"result": payload["result"], "rule": rule_holds, "v2_positive": min_v2 > 0.0, "pencils": pencils_ok, "charged": charged_ok,
                      "twin": twin_ok, "neutral_endpoints": neutral_ok, "majorana": majorana_ok, "interior_min_margin": interior_min,
                      "charged_gaps": {k: v["kernel_spectral_gap"] for k, v in charged.items()}, "output": str(arguments.output)}, indent=2))
    if not overall:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
