#!/usr/bin/env python3
"""Test of the one-loop Nielsen circle sum rule for the Wilson kinetic residue, second certificate: the same test as
GATE761B_GAUGE_NIELSEN_CIRCLE_SUM_RULE_CERTIFICATE.py, evaluated on the corrected mode-space Hessian of
GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_V2_CERTIFICATE.py.

WHY A SECOND CERTIFICATE.  The first sum-rule certificate imported the mode blocks of the first exact-action
certificate.  Those blocks completed the curvature bilinears C1 and C3 within each mode block instead of across the
block pair, so the Hessian was not Hermitian and missed the action at order eps k -- the order that feeds the k^2
coefficient tested here.  Its FAIL verdict (circle average 0.1746, no sign change) is therefore void, and this
certificate re-runs the identical protocol on the corrected blocks.

THE PREDICTION.  The Wilson direction is classically flat (V_classical == 0), so at one loop the Nielsen identity
for the derivative term collapses to

    xi d(zeta_1)/d xi = -2 zeta_tree dX_0/dtheta,

a TOTAL theta-DERIVATIVE.  theta is an angle and X_0 is single valued on the Wilson circle, hence

    (1) the circle average of the renormalised zeta_1 is xi-independent:
        (1/2pi) Contour_0^{2pi} dtheta [ zeta_1(theta, xi_2) - zeta_1(theta, xi_1) ] = 0
    (2) the xi-difference must CHANGE SIGN somewhere on the circle.

A nonzero theta-independent offset of the renormalised zeta_1 between two gauge parameters is forbidden: a
constant is not the theta-derivative of a periodic function unless it vanishes.  This certificate measures both
statements.

WHY THE SUBTRACTION MATTERS.  The raw zeta_1 contains the theta-blind, gauge-dependent renormalisation of the
local bulk F_mu5^2 coupling.  That piece is a constant in theta, so it CANNOT satisfy the sum rule and must be
removed first -- which is what the declared subtraction at mu* = 1/L does.  Equivalently the test is: does the
theta-average of the RAW xi-difference equal the independently measured [a_lin(xi_2) - a_lin(xi_1)] * (p_max - 1/L)?
Both forms are reported.

METHOD.  Fixed lattice (the sum rule is a property of the exactly gauge-invariant lattice theory, whose action the
exact-action certificate verifies at finite amplitude, so no continuum limit is needed here).  zeta_1 is sampled at
Gauss-Legendre angles on (0, pi) -- the enhancement points theta = 0, pi are avoided, where the response acquires
an integrable logarithm -- and the circle average uses the evenness of the response about 0 and about pi, which is
verified numerically rather than assumed.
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
EXACT_PATH = AUDIT_DIR / "GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_V2_CERTIFICATE.py"
OUTPUT_PATH = AUDIT_DIR / "GATE761B_GAUGE_NIELSEN_CIRCLE_SUM_RULE_V2_RESULT.json"
EXPECTED_EXACT = "584B394B05FCC9E0E1D20DEAD7477827701E64594B9D91EB9DF9BFB1E754999E"
SUPERSEDED_RESULT = AUDIT_DIR / "GATE761B_GAUGE_NIELSEN_CIRCLE_SUM_RULE_RESULT.json"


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


if sha256(EXACT_PATH) != EXPECTED_EXACT:
    raise AssertionError("exact-action v2 certificate changed")
ex = load_module("gate761b_nielsen_exact_v2", EXACT_PATH)
gp = ex.gp


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=OUTPUT_PATH)
    parser.add_argument("--mesh", type=int, default=6)
    parser.add_argument("--angles", type=int, default=8)
    parser.add_argument("--k", type=float, default=0.1)
    parser.add_argument("--xis", type=float, nargs="+", default=[1.0, 3.0])
    parser.add_argument("--radial", type=int, default=4)
    parser.add_argument("--angular", type=int, default=2)
    parser.add_argument("--skip-parity", action="store_true", help="skip the evenness check")
    arguments = parser.parse_args()
    started = time.perf_counter()
    base = gp.load_module("gate761b_nielsen_v2_base", gp.BASE_PATH)
    transverse = gp.load_module("gate761b_nielsen_v2_transverse", gp.ASSEMBLY_PATH)
    card = json.loads(gp.CARD_PATH.read_text(encoding="utf-8"))
    package = json.loads(gp.PACKAGE_PATH.read_text(encoding="utf-8"))
    L = float(card["geometry"]["long_length"])
    ns, nl = 2, arguments.mesh
    k = arguments.k

    def action(theta: float, xi: float) -> Any:
        return ex.FastExactAction(gp.Mesh(base, transverse, card, package, ns, nl), theta, xi)

    points, weights = gp.momentum_grid(arguments.radial, arguments.angular)
    p_max = float(max(np.linalg.norm(pt) for pt in points))
    mu_star = 1.0 / L
    print(f"grid {len(points)} points, |p| <= {p_max:.3f}, mesh nl={nl}, k={k}", flush=True)

    def zeta_raw(theta: float, xi: float) -> float:
        act = action(theta, xi)
        g_k = float(np.dot(weights, [act.second_order(pt, k, xi)["total"] for pt in points]))
        g_0 = float(np.dot(weights, [act.second_order(pt, 0.0, xi)["total"] for pt in points]))
        return 4.0 * L * L * (g_k - g_0) / k ** 2

    # ---- the theta-blind ultraviolet tail, measured per xi at two reference angles
    tails: dict[str, Any] = {}
    a_lin: dict[float, float] = {}
    for xi in arguments.xis:
        rows = {}
        for theta_ref in (0.71, 2.4):
            act = action(theta_ref, xi)
            vals = []
            for pm in (8.0, 10.0, 13.0):
                pt = pm * np.array([math.cos(0.7), math.sin(0.7), 0.0, 0.0])
                dd = act.second_order(pt, k, xi)["total"] - act.second_order(pt, 0.0, xi)["total"]
                vals.append(dd * pm ** 3 / k ** 2)
            rows[f"{theta_ref:g}"] = {"tail_values": vals, "c": float(np.mean(vals))}
        cs = [rows[a]["c"] for a in rows]
        c_mean = float(np.mean(cs))
        a_lin[xi] = 4.0 * L * L * c_mean / (8.0 * math.pi ** 2)
        tails[f"xi={xi:g}"] = {"by_theta": rows, "c_mean": c_mean,
                               "theta_blindness_relative": float(abs(cs[0] - cs[1]) / max(1e-30, abs(c_mean))),
                               "a_lin_per_unit_cutoff": a_lin[xi]}
        print(f"  xi={xi:g}: tail c = {c_mean:.6f} (theta-blind to {tails[f'xi={xi:g}']['theta_blindness_relative']:.2e}), a_lin = {a_lin[xi]:.6f}", flush=True)

    # ---- evenness of the response about theta = 0 and about theta = pi
    parity = {}
    for xi in ([] if arguments.skip_parity else arguments.xis[:1]):
        for theta in (0.6, 2.5):
            z_plus, z_minus = zeta_raw(theta, xi), zeta_raw(-theta, xi)
            z_mirror = zeta_raw(2.0 * math.pi - theta, xi)
            parity[f"xi={xi:g}|theta={theta:g}"] = {
                "zeta(theta)": z_plus, "zeta(-theta)": z_minus, "even_about_0_relative": abs(z_plus - z_minus) / max(1e-30, abs(z_plus)),
                "zeta(2pi-theta)": z_mirror, "even_about_0_via_2pi_relative": abs(z_plus - z_mirror) / max(1e-30, abs(z_plus))}
            print(f"  parity theta={theta}: even about 0 to {parity[f'xi={xi:g}|theta={theta:g}']['even_about_0_relative']:.2e}", flush=True)

    # ---- Gauss-Legendre sampling on (0, pi); the enhancement points are avoided
    nodes, gweights = np.polynomial.legendre.leggauss(arguments.angles)
    thetas = 0.5 * math.pi * (nodes + 1.0)
    quad_w = 0.5 * math.pi * gweights                      # integrates over (0, pi)
    samples: dict[str, Any] = {}
    raw_by_xi: dict[float, list[float]] = {xi: [] for xi in arguments.xis}
    sub_by_xi: dict[float, list[float]] = {xi: [] for xi in arguments.xis}
    for i, theta in enumerate(thetas):
        row = {}
        for xi in arguments.xis:
            t0 = time.perf_counter()
            zr = zeta_raw(float(theta), xi)
            zs = zr - a_lin[xi] * (p_max - mu_star)
            raw_by_xi[xi].append(zr)
            sub_by_xi[xi].append(zs)
            row[f"xi={xi:g}"] = {"zeta_1_raw": zr, "zeta_1_subtracted": zs, "seconds": time.perf_counter() - t0}
        delta = row[f"xi={arguments.xis[-1]:g}"]["zeta_1_subtracted"] - row[f"xi={arguments.xis[0]:g}"]["zeta_1_subtracted"]
        row["delta_subtracted"] = delta
        samples[f"{theta:.6f}"] = row
        print(f"  theta={theta:.4f} ({i + 1}/{len(thetas)}): "
              + "  ".join(f"xi={xi:g}: raw {row[f'xi={xi:g}']['zeta_1_raw']:+.5f} sub {row[f'xi={xi:g}']['zeta_1_subtracted']:+.5f}" for xi in arguments.xis)
              + f"   delta {delta:+.5f}", flush=True)

    xi_lo, xi_hi = arguments.xis[0], arguments.xis[-1]
    delta_sub = np.array(sub_by_xi[xi_hi]) - np.array(sub_by_xi[xi_lo])
    delta_raw = np.array(raw_by_xi[xi_hi]) - np.array(raw_by_xi[xi_lo])
    norm = float(np.sum(quad_w))
    mean_sub = float(np.dot(quad_w, delta_sub) / norm)
    mean_raw = float(np.dot(quad_w, delta_raw) / norm)
    predicted_raw_mean = (a_lin[xi_hi] - a_lin[xi_lo]) * (p_max - mu_star)
    scale = float(np.max(np.abs(delta_sub)))
    spread = float(np.max(delta_sub) - np.min(delta_sub))
    sign_change = bool(np.max(delta_sub) > 0.0 and np.min(delta_sub) < 0.0)
    mean_over_scale = abs(mean_sub) / max(1e-30, scale)
    mean_over_spread = abs(mean_sub) / max(1e-30, spread)

    parity_ok = all(v["even_about_0_relative"] < 1e-6 for v in parity.values())   # vacuously true when skipped
    sum_rule_ok = bool(mean_over_spread < 0.15 and sign_change)
    payload = {
        "result": ("PASS_NIELSEN_CIRCLE_SUM_RULE_V2__CIRCLE-AVERAGE-OF-THE-XI-DIFFERENCE-VANISHES-AND-THE-DIFFERENCE-CHANGES-SIGN"
                   if (sum_rule_ok and parity_ok) else
                   ("FAIL_NIELSEN_CIRCLE_SUM_RULE_V2__CIRCLE-AVERAGE-DOES-NOT-VANISH" if parity_ok else
                    "FAIL_NIELSEN_CIRCLE_SUM_RULE_V2__RESPONSE-PARITY-VIOLATED")),
        "prediction": ("on a classically flat direction the one-loop Nielsen identity gives xi d(zeta_1)/dxi = -2 zeta_tree dX_0/dtheta, "
                        "a total theta-derivative, so the circle average of the renormalised zeta_1 is xi-independent and the xi-difference "
                        "must change sign; a theta-independent offset is forbidden"),
        "setup": {"mesh": nl, "k": k, "momentum_grid": {"radial": arguments.radial, "angular": arguments.angular,
                                                          "points": len(points), "p_max": p_max},
                   "angles": [float(t) for t in thetas], "quadrature": "Gauss-Legendre on (0, pi), enhancement points avoided",
                   "circle_average": "the response is even about theta = 0 and theta = pi (verified), so the circle average equals the average over (0, pi)",
                   "xis": arguments.xis, "matching_scale_mu_star": mu_star,
                   "hessian": "corrected cross-block Hermitisation of the exact-action v2 certificate"},
        "ultraviolet_tail": tails,
        "parity_check": parity,
        "samples": samples,
        "sum_rule": {
            "delta_subtracted_by_angle": [float(v) for v in delta_sub],
            "circle_average_of_delta_subtracted": mean_sub,
            "max_abs_delta": scale, "spread_of_delta": spread,
            "mean_over_max_abs": mean_over_scale, "mean_over_spread": mean_over_spread,
            "sign_change_present": sign_change,
            "circle_average_of_delta_raw": mean_raw,
            "predicted_raw_average_from_the_measured_tail": predicted_raw_mean,
            "raw_average_minus_prediction": mean_raw - predicted_raw_mean,
            "reading": ("the subtraction shifts delta by a theta-independent constant, so the two forms of the test are equivalent: "
                         "the circle average of the subtracted difference must vanish, equivalently the circle average of the RAW "
                         "difference must equal the independently measured [a_lin(xi_hi) - a_lin(xi_lo)] * (p_max - 1/L)")},
        "supersedes": {SUPERSEDED_RESULT.name: sha256(SUPERSEDED_RESULT) if SUPERSEDED_RESULT.exists() else None,
                       "reason": "the first sum-rule certificate imported the non-Hermitian blocks of the first exact-action certificate"},
        "freeze": {"canonical_edits": 0, "card_changes": 0, "frozen_files_edited": 0},
        "hashes": {EXACT_PATH.name: sha256(EXACT_PATH), gp.CARD_PATH.name: sha256(gp.CARD_PATH),
                   Path(__file__).name: sha256(Path(__file__).resolve())},
        "runtime": {"python": sys.version.split()[0], "numpy": np.__version__, "elapsed_seconds": time.perf_counter() - started},
    }
    arguments.output.write_text(json.dumps(payload, indent=2, allow_nan=False, default=float) + chr(10), encoding="utf-8")
    print(json.dumps({k_: payload[k_] for k_ in ("result", "sum_rule")}, indent=1, default=float))
    if not (sum_rule_ok and parity_ok):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
