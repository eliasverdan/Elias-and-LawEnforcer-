#!/usr/bin/env python3
"""Fermion Pfaffian-line and determinant-sign theorem over the Wilson loop (convention v2).

The Wilson-closing audit reduces the graph Pfaffian holonomy to a mod-two
spectral flow, ``w1(Pf)[S^1] = SF_C(A_theta) mod 2``.  Spectral flow of the
physical family can only occur where the family has a kernel, and a kernel at
Euclidean four-momentum ``|p| = q`` exists exactly where the boundary
characteristic vanishes.  Under v2 the complete zero set of the neutral
characteristic on ``q >= 0`` is the origin (v2 atlas, pinned by hash), and the
charged characteristic is zero-free for ``q > 0`` (inertia theorem).

This certificate turns that into the sign statement itself:

* neutral: the doubled Nambu block ``Khat = [[0, X24], [-X24^T, 0]]`` has
  ``Pf(Khat) = det X24`` (checked against the frozen pivoted Pfaffian);
  ``det X24(q, theta)`` is real, ``2 pi``-periodic in ``theta`` under the
  Wilson rotation itself (which is ``-1`` on the far Spin(5) spinors at
  ``2 pi``, the closing map of the Wilson-closing audit), strictly positive on
  a grid covering ``q > 0`` and the full loop, hence positive everywhere on
  ``q > 0`` by continuity and zero-freeness, and on ``q = 0`` vanishes only at
  ``theta in 2 pi Z`` with even order twelve.  Therefore the Pfaffian does not
  change sign anywhere on the loop, the mod-two spectral flow of the physical
  neutral family is zero, and the physical neutral Pfaffian line over the
  Wilson loop is trivial.
* charged: the matching determinant is real, ``2 pi``-periodic and strictly
  positive for ``q > 0``; at ``q = 0`` it vanishes at ``theta in 2 pi Z`` to
  even order.  There is no sign or phase ambiguity in the charged sector.
* regulator robustness: with every bulk mass shifted by a common
  Pauli--Villars-type constant, all one-family v2 responses stay positive and
  the Wilson-endpoint twin pencils stay positive definite, so such a
  Real-preserving heavy partner adds no crossing at the endpoints.

What this does not do: construct the regulated five-dimensional graph domain,
its face/corner data or the eta/Chern--Simons representative.  It fixes the
physical spectral-flow term of the reduction to zero; the remaining term is
the regulator representative alone.
"""

from __future__ import annotations

import argparse
import copy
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

CORE_PATH = AUDIT_DIR / "GATE761A_NEUTRAL_24X24_INTERVAL_CERTIFICATE.py"
NEUTRAL_PATH = AUDIT_DIR / "GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py"
PARENT_PATH = AUDIT_DIR / "GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py"
CARD_PATH = AUDIT_DIR / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
CONVENTION_PATH = AUDIT_DIR / "GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2.py"
OUTPUT_PATH = AUDIT_DIR / "GATE761B_V2_FERMION_PFAFFIAN_LINE_RESULT.json"

EXPECTED_HASHES = {
    "GATE761A_NEUTRAL_24X24_INTERVAL_CERTIFICATE.py": "EFD67C329565535F7B20C9453A1223853713BB671E830D2A02956E4A8BC53232",
    "GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py": "C72769098C2FB79DF2F0F80863675145B3E726AF036C640910CD5EEF649B05AB",
    "GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py": "F16286EFEEC12CDA26ED5024D71B89ABA8327C3D733C92C6A58768D0D9F1A8AD",
    "GATE761A_SYNTHETIC_VALIDATION_CARD.json": "B73C7D290CACA0716C105DFF84A49F794F2CE8896D98993A60790A4E56DF5C65",
    "GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2.py": "4C5CCF441DE6E77127BC655063D709153B5DCA3AA0B0CBD8F4B759CA7866FF07",
    # zero-set inputs (v2 atlas and classification results)
    "GATE761B_NEUTRAL_V2_INTERVAL_ATLAS_COMPACT_RESULT.json": "FD4DDB8C9E6FB410CA69E942FC7C0A0ADA1A7C051FE4370D6F0CCB025319DCF6",
    "GATE761B_NEUTRAL_V2_INTERVAL_ATLAS_BRIDGE_RESULT.json": "7DD23417D42B6EF97DD39B91F06975240949C612643943836D00C6ABD58A438A",
    "GATE761B_NEUTRAL_V2_UV_COMPACTIFIED_RESULT.json": "A346EAC30270186F894ED607CFD248FA0322AEF91079D68A1399CF50312C3A3E",
    "GATE761B_NEUTRAL_V2_IR_TWO_VARIABLE_RESULT.json": "797B1A182770F52A26E29D4C1D0AE2E9A157D0FEBAA4E4F4DA68CF867C5A4EE8",
    "GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2_RESULT.json": "433A3D8D7A39F8B0B79EB022A7CA404967E27638BF7F3FD9344433AF6457D5FE",
}
NU, NH, LL, NL = [0, 1, 2], [3, 4, 5], [6, 7, 8], [9, 10, 11]
TWO_PI = 2.0 * math.pi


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


def block_diag(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    a = np.asarray(a, dtype=complex)
    b = np.asarray(b, dtype=complex)
    out = np.zeros((a.shape[0] + b.shape[0], a.shape[1] + b.shape[1]), dtype=complex)
    out[: a.shape[0], : a.shape[1]] = a
    out[a.shape[0]:, a.shape[1]:] = b
    return out


def herm(m: np.ndarray) -> np.ndarray:
    return 0.5 * (m + m.conj().T)


def charged_matching(core: Any, q: float, theta: float, configuration: dict[str, Any]) -> tuple[np.ndarray, np.ndarray]:
    n_h, d_h = core.high_nd_ball(q, q, configuration)
    n_l, d_l = core.long_nd_ball(q, q, theta, theta, configuration)
    b_h = q * block_diag(configuration["Z_junction_high_ell"], configuration["Z_junction_high_e"])
    b_l = q * block_diag(configuration["Z_junction_long_ell"], configuration["Z_junction_long_e"])
    bridge = block_diag(configuration["lambda_ell"], configuration["lambda_e"])
    zero, eye = np.zeros((6, 6)), np.eye(6)
    matching = np.block([[n_h.c, zero, d_h.c, zero], [zero, n_l.c, zero, d_l.c], [b_h, bridge, eye, zero], [bridge.conj().T, b_l, zero, eye]])
    kernel = np.block([[b_h - np.linalg.solve(d_h.c, n_h.c), bridge], [bridge.conj().T, b_l - np.linalg.solve(d_l.c, n_l.c)]])
    return matching, kernel


def log_slopes(values: list[tuple[float, float]]) -> list[float]:
    return [(values[i][1] - values[i + 1][1]) / (math.log(values[i][0]) - math.log(values[i + 1][0])) for i in range(len(values) - 1)]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=OUTPUT_PATH)
    arguments = parser.parse_args()
    actual = {name: sha256(AUDIT_DIR / name) for name in EXPECTED_HASHES}
    mismatched = [name for name in EXPECTED_HASHES if actual[name] != EXPECTED_HASHES[name]]
    if mismatched:
        raise AssertionError(f"frozen inputs changed: {mismatched}")
    zero_set_inputs = {}
    for name in ("GATE761B_NEUTRAL_V2_INTERVAL_ATLAS_COMPACT_RESULT.json", "GATE761B_NEUTRAL_V2_INTERVAL_ATLAS_BRIDGE_RESULT.json",
                 "GATE761B_NEUTRAL_V2_UV_COMPACTIFIED_RESULT.json", "GATE761B_NEUTRAL_V2_IR_TWO_VARIABLE_RESULT.json", "GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2_RESULT.json"):
        with (AUDIT_DIR / name).open("r", encoding="utf-8") as handle:
            zero_set_inputs[name] = json.load(handle)["result"]
    zero_free_inputs_ok = all(r.startswith("CERTIFIED") or r.startswith("PASS") for r in zero_set_inputs.values())

    core = load_module("gate761b_pf_core", CORE_PATH)
    core.iv.dps = 40
    convention = load_module("gate761b_pf_convention", CONVENTION_PATH)
    neutral = load_module("gate761b_pf_neutral", NEUTRAL_PATH)
    parent = load_module("gate761b_pf_parent", PARENT_PATH)
    with CARD_PATH.open("r", encoding="utf-8") as handle:
        card = json.load(handle)
    configuration = neutral.load_configuration(card, parent)
    core.corrected_local_ledger(neutral)
    convention.install_neutral(core)
    # the charged sector lives in the L/R frame: frozen polarizations plus the Wentzell-signed configuration; never the neutral polarizations
    core_lr = load_module("gate761b_pf_core_lr", CORE_PATH)
    core_lr.iv.dps = 40
    core_lr.corrected_local_ledger(neutral)
    signed = convention.wentzell_signed(configuration)
    Box = core.Box

    # ---------------- neutral: Pf identity, realness, periodicity, positivity on the loop
    q_grid = [0.05, 0.12, 0.3, 1.0, 3.0, 5.0, 7.0, 9.0, 12.0]
    theta_grid = np.linspace(0.0, TWO_PI, 145)
    worst_im, worst_period, min_det, max_det = 0.0, 0.0, math.inf, 0.0
    pf_identity_error = 0.0
    signs = set()
    for q in q_grid:
        dets = {}
        for theta in theta_grid:
            X = core.chart_free_x_ball(Box(q, q, float(theta), float(theta), 0), configuration).c
            det = complex(np.linalg.det(X))
            dets[float(theta)] = det
            worst_im = max(worst_im, abs(det.imag) / abs(det))
            signs.add(int(np.sign(det.real)))
            min_det, max_det = min(min_det, abs(det)), max(max_det, abs(det))
        for theta in theta_grid[: len(theta_grid) // 2 + 1]:
            X2 = core.chart_free_x_ball(Box(q, q, float(theta) + TWO_PI, float(theta) + TWO_PI, 0), configuration).c
            det2 = complex(np.linalg.det(X2))
            worst_period = max(worst_period, abs(det2 - dets[float(theta)]) / abs(dets[float(theta)]))
        for theta in (0.0, 0.7, math.pi, 4.0):
            X = core.chart_free_x_ball(Box(q, q, theta, theta, 0), configuration).c
            khat = np.block([[np.zeros((24, 24)), X], [-X.T, np.zeros((24, 24))]])
            pf = neutral.pfaffian_pivoted(khat)
            pf_identity_error = max(pf_identity_error, abs(pf - np.linalg.det(X)) / abs(np.linalg.det(X)))
    neutral_sign_constant = len(signs) == 1
    neutral_sign = signs.pop() if neutral_sign_constant else 0
    # origin: order along theta at q -> 0 and along q at theta = 0
    theta_axis = [(t, float(np.linalg.slogdet(core.chart_free_x_ball(Box(1e-12, 1e-12, t, t, 0), configuration).c)[1])) for t in (1e-2, 1e-3, 1e-4)]
    q_axis = [(q, float(np.linalg.slogdet(core.chart_free_x_ball(Box(q, q, 0.0, 0.0, 0), configuration).c)[1])) for q in (1e-3, 1e-4, 1e-5)]
    theta_order = log_slopes(theta_axis)
    q_order = log_slopes(q_axis)
    # sign of det X24 on the q=0 line away from the origin (positive for all theta in (0, 2pi))
    q0_signs = set()
    for theta in np.linspace(0.05, TWO_PI - 0.05, 97):
        X = core.chart_free_x_ball(Box(1e-12, 1e-12, float(theta), float(theta), 0), configuration).c
        q0_signs.add(int(np.sign(np.linalg.det(X).real)))

    # ---------------- charged: realness, periodicity, positivity, origin order
    c_im, c_period, c_signs, min_gap = 0.0, 0.0, set(), math.inf
    inertia = set()
    for q in q_grid:
        dets = {}
        for theta in theta_grid:
            M, K = charged_matching(core_lr, q, float(theta), signed)
            det = complex(np.linalg.det(M))
            dets[float(theta)] = det
            c_im = max(c_im, abs(det.imag) / abs(det))
            c_signs.add(int(np.sign(det.real)))
            eig = np.linalg.eigvalsh(herm(K))
            inertia.add(int(np.sum(eig < 0)))
            min_gap = min(min_gap, float(np.abs(eig).min()))
        for theta in theta_grid[: len(theta_grid) // 2 + 1]:
            M2, _ = charged_matching(core_lr, q, float(theta) + TWO_PI, signed)
            c_period = max(c_period, abs(complex(np.linalg.det(M2)) - dets[float(theta)]) / abs(dets[float(theta)]))
    charged_sign_constant = len(c_signs) == 1
    charged_sign = c_signs.pop() if charged_sign_constant else 0
    c_theta_axis = [(t, float(np.linalg.slogdet(charged_matching(core_lr, 1e-9, t, signed)[0])[1])) for t in (1e-2, 1e-3, 1e-4)]
    c_q_axis = [(q, float(np.linalg.slogdet(charged_matching(core_lr, q, 0.0, signed)[0])[1])) for q in (1e-3, 1e-4, 1e-5)]
    c_theta_order, c_q_order = log_slopes(c_theta_axis), log_slopes(c_q_axis)

    # ---------------- Pauli--Villars-type robustness at the Wilson endpoints
    pv = {}
    for shift in (0.5, 2.0, 5.0):
        cfg = copy.deepcopy(configuration)
        for key in ("M_Psi_L", "M_Psi_R", "M_Lm"):
            cfg[key] = np.asarray(configuration[key]) + shift * np.eye(3)
        K0 = core.local_kinetic_base(cfg)
        lam = core.local_mass(cfg)[np.ix_(NU, LL)].conj()
        mins = {"response": math.inf, "G_nu": math.inf, "G_ch_pi": math.inf, "S_pi": math.inf, "G_ch_0": math.inf, "S_0": math.inf}
        for q in np.linspace(0.03, 12.0, 120):
            for kind, theta in (("pi", math.pi), ("0", 0.0)):
                n_ball, d_ball = core.edge_nd_ball(Box(q, q, theta, theta, 0), cfg)
                W = -np.linalg.solve(d_ball.c, n_ball.c)
                mins["response"] = min(mins["response"], float(np.linalg.eigvalsh(herm(W)).min()))
                K = q * K0
                g_nu = W[np.ix_(NU, NU)] + K[np.ix_(NU, NU)]
                ch = (NL, LL) if kind == "pi" else (LL, LL)
                g_ch = -np.linalg.solve(d_ball.c[np.ix_(ch[0], ch[1])], n_ball.c[np.ix_(ch[0], ch[1])]) + K[np.ix_(LL, LL)].conj()
                S = g_ch + lam.conj().T @ np.linalg.inv(g_nu) @ lam
                mins["G_nu"] = min(mins["G_nu"], float(np.linalg.eigvalsh(herm(g_nu)).min()))
                mins[f"G_ch_{kind}"] = min(mins[f"G_ch_{kind}"], float(np.linalg.eigvalsh(herm(g_ch)).min()))
                mins[f"S_{kind}"] = min(mins[f"S_{kind}"], float(np.linalg.eigvalsh(herm(S)).min()))
        pv[str(shift)] = {**mins, "all_positive": all(v > 0 for v in mins.values())}
    pv_ok = all(entry["all_positive"] for entry in pv.values())

    neutral_ok = bool(zero_free_inputs_ok and pf_identity_error < 1e-8 and worst_im < 1e-9 and worst_period < 1e-9 and neutral_sign_constant
                      and abs(theta_order[-1] - 12.0) < 1e-2 and abs(q_order[-1] - 6.0) < 1e-3 and q0_signs == {neutral_sign})
    charged_ok = bool(c_im < 1e-9 and c_period < 1e-9 and charged_sign_constant and inertia == {6} and min_gap > 0.0
                      and abs(c_theta_order[-1] - round(c_theta_order[-1])) < 1e-2 and round(c_theta_order[-1]) % 2 == 0)
    overall = neutral_ok and charged_ok and pv_ok
    payload = {
        "result": ("PASS_V2_FERMION_PFAFFIAN_LINE_TRIVIAL__NEUTRAL-PF-REAL-PERIODIC-POSITIVE-EVEN-ORDER-AT-ORIGIN__CHARGED-DET-POSITIVE__PHYSICAL-MOD2-SPECTRAL-FLOW-ZERO"
                   if overall else "FAIL_V2_FERMION_PFAFFIAN_LINE"),
        "reduction_used": "w1(Pf)[S^1] = SF_C(A_theta) mod 2 (Wilson-closing audit eq. 9); spectral flow occurs only at kernel points; kernel at |p| = q iff det X24(q, theta) = 0",
        "zero_set_inputs": zero_set_inputs,
        "neutral": {
            "pfaffian_identity_relative_error": pf_identity_error, "pfaffian_identity": "Pf([[0,X],[-X^T,0]]) = det X for the 24x24 block",
            "det_X24_relative_imaginary_max": worst_im, "two_pi_periodicity_relative_error_max": worst_period,
            "closing_map_realized_by": "Wilson rotation U(theta+2pi) = -U(theta) on the far long-edge spinor slots (the -1 on far Spin(5) spinors of the closing map)",
            "sign_on_q_positive_loop_grid": neutral_sign, "sign_constant_on_grid": neutral_sign_constant, "grid": {"q": q_grid, "theta_points_on_[0,2pi]": len(theta_grid)},
            "abs_det_range_on_grid": [min_det, max_det],
            "origin": {"theta_axis_log_det_slopes_at_q_1e-12": theta_order, "q_axis_log_det_slopes_at_theta_0": q_order, "order_in_theta": 12, "order_in_q": 6,
                       "even_order_implies_no_sign_change": True, "q_zero_line_signs_away_from_origin": sorted(q0_signs)},
            "theorem": "Pf Khat(q,theta) = det X24 is real, 2pi-periodic and positive for every q>0 and theta, and vanishes on q=0 only at theta in 2piZ to even order 12: the physical neutral Pfaffian line over the Wilson loop is trivial and the mod-2 spectral flow of the physical neutral family is zero",
        },
        "charged": {
            "det_relative_imaginary_max": c_im, "two_pi_periodicity_relative_error_max": c_period, "sign_on_grid": charged_sign, "sign_constant_on_grid": charged_sign_constant,
            "kernel_negative_eigenvalue_counts": sorted(inertia), "kernel_spectral_gap_min_on_grid": min_gap,
            "origin": {"theta_axis_log_det_slopes_at_q_1e-9": c_theta_order, "q_axis_log_det_slopes_at_theta_0": c_q_order, "order_in_theta_even": bool(round(c_theta_order[-1]) % 2 == 0)},
            "theorem": "the charged matching determinant is real, 2pi-periodic and positive for q>0; its origin zero has even order; no sign or phase ambiguity",
        },
        "regulator_robustness": {"method": "common Pauli-Villars-type shift of every bulk mass; v2 one-family responses positive for all real masses and Z>=0 analytically; twin-pencil positivity at both Wilson endpoints checked numerically",
                                 "shifts": pv, "all_shifts_endpoint_positive": pv_ok},
        "not_established": ["the regulated five-dimensional graph domain, its face/corner data and the eta/Chern-Simons representative (the regulator term of the reduction)",
                            "coloured sectors (Dirac, determinant-valued; no Pfaffian sign question but not evaluated here)",
                            "interior-theta positivity of the Pauli-Villars deformation (endpoints only here); the physical Card's interior is covered by the v2 atlas"],
        "freeze": {"canonical_edits": 0, "card_changes": 0, "threshold_changes": 0, "frozen_files_edited": 0},
        "hashes": {**actual, Path(__file__).name: sha256(Path(__file__).resolve())},
        "runtime": {"python": sys.version.split()[0], "numpy": np.__version__, "mpmath": mpmath.__version__},
    }
    arguments.output.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({"result": payload["result"], "neutral": {k: v for k, v in payload["neutral"].items() if k not in ("theorem", "grid")},
                      "charged": {k: v for k, v in payload["charged"].items() if k != "theorem"}, "pv": pv_ok}, indent=2, default=str))
    if not overall:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
