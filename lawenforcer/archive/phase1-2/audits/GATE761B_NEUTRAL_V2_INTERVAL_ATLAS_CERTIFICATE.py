#!/usr/bin/env python3
"""Neutral zero-exclusion interval atlas under the lepton boundary sign convention v2.

The frozen interval core (``GATE761A_NEUTRAL_24X24_INTERVAL_CERTIFICATE.py``)
is loaded by hash and the v2 convention is installed explicitly from
``GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2.py``.  Nothing else changes:
the outward complex-disk arithmetic, the mpmath.iv transcendental ranges, the
certified Neumann response solve of the reduced chart, the pole-free
chart-free block and the Rump test ``||I - R X(B)|| < 0.98`` are the frozen
v1 functions.  The v1 atlas fractions do not transfer because the v1
polarizations describe a different operator; this certificate recomputes the
atlas from scratch on the requested rectangle ``[q_min, q_max] x [0, pi+]``.

Each seed box is bisected adaptively (largest scaled side first, as in the
frozen ``split_box``) until the Rump test passes or the depth limit is
reached.  Seeds are processed in parallel worker processes; every worker
loads the frozen core and installs v2 in its own interpreter.  Every
unresolved leaf is persisted with its exact coordinates and the best rigorous
Rump obstruction.  Point sampling is not used as proof; the midpoint enters
only as the preconditioner.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import heapq
import importlib.util
import json
import math
import os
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

import mpmath  # noqa: E402

CORE_PATH = AUDIT_DIR / "GATE761A_NEUTRAL_24X24_INTERVAL_CERTIFICATE.py"
NEUTRAL_PATH = AUDIT_DIR / "GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py"
PARENT_PATH = AUDIT_DIR / "GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py"
CARD_PATH = AUDIT_DIR / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
CONVENTION_PATH = AUDIT_DIR / "GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2.py"

EXPECTED_HASHES = {
    "GATE761A_NEUTRAL_24X24_INTERVAL_CERTIFICATE.py": "EFD67C329565535F7B20C9453A1223853713BB671E830D2A02956E4A8BC53232",
    "GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py": "C72769098C2FB79DF2F0F80863675145B3E726AF036C640910CD5EEF649B05AB",
    "GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py": "F16286EFEEC12CDA26ED5024D71B89ABA8327C3D733C92C6A58768D0D9F1A8AD",
    "GATE761A_SYNTHETIC_VALIDATION_CARD.json": "B73C7D290CACA0716C105DFF84A49F794F2CE8896D98993A60790A4E56DF5C65",
    "GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2.py": "4C5CCF441DE6E77127BC655063D709153B5DCA3AA0B0CBD8F4B759CA7866FF07",
}
THETA_MAX = float(np.nextafter(math.pi, math.inf))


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


# --------------------------------------------------------------------------- worker state
_STATE: dict[str, Any] = {}


def _load_state() -> dict[str, Any]:
    core = load_module("gate761b_v2_atlas_core", CORE_PATH)
    core.iv.dps = 40
    convention = load_module("gate761b_v2_atlas_convention", CONVENTION_PATH)
    neutral = load_module("gate761b_v2_atlas_neutral", NEUTRAL_PATH)
    parent = load_module("gate761b_v2_atlas_parent", PARENT_PATH)
    with CARD_PATH.open("r", encoding="utf-8") as handle:
        card = json.load(handle)
    configuration = neutral.load_configuration(card, parent)
    core.corrected_local_ledger(neutral)
    convention.install_neutral(core)
    return {"core": core, "convention": convention, "configuration": configuration, "neutral": neutral, "parent": parent}


def _init_worker(q_min: float, q_max: float) -> None:
    _STATE.update(_load_state())
    _STATE["q_min"], _STATE["q_max"] = q_min, q_max


def _rump(core: Any, box_value: Any, configuration: dict[str, Any]) -> tuple[float, str, float, float, float]:
    reduced, d_rho = core.reduced_x_ball(box_value, configuration)
    method = "reduced"
    if reduced is None:
        rho, condition, margin = math.inf, math.inf, 0.0
    else:
        rho, condition, margin = core.rump_bound(reduced)
    if not rho < core.RUMP_CEILING:
        chart_rho, chart_condition, chart_margin = core.rump_bound(core.chart_free_x_ball(box_value, configuration))
        if chart_rho < rho:
            rho, condition, margin, method = chart_rho, chart_condition, chart_margin, "chart_free"
    return rho, method, d_rho, condition, margin


def _split(box_value: Any, q_min: float, q_max: float, Box: Any) -> tuple[Any, Any]:
    q_scaled = box_value.q_width / (q_max - q_min)
    t_scaled = box_value.t_width / THETA_MAX
    if q_scaled >= t_scaled:
        mid = 0.5 * box_value.q0 + 0.5 * box_value.q1
        return Box(box_value.q0, mid, box_value.t0, box_value.t1, box_value.depth + 1), Box(mid, box_value.q1, box_value.t0, box_value.t1, box_value.depth + 1)
    mid = 0.5 * box_value.t0 + 0.5 * box_value.t1
    return Box(box_value.q0, box_value.q1, box_value.t0, mid, box_value.depth + 1), Box(box_value.q0, box_value.q1, mid, box_value.t1, box_value.depth + 1)


def process_seed(task: tuple[float, float, float, float, int, int]) -> dict[str, Any]:
    q0, q1, t0, t1, max_depth, max_boxes = task
    core, configuration = _STATE["core"], _STATE["configuration"]
    q_min, q_max = _STATE["q_min"], _STATE["q_max"]
    Box = core.Box
    total_area = (q_max - q_min) * THETA_MAX
    queue: list[tuple[float, int, Any]] = [(-(q1 - q0) * (t1 - t0), 0, Box(q0, q1, t0, t1, 0))]
    serial = 1
    out = {"certified_area": 0.0, "certified": 0, "by_chart": {"reduced": 0, "chart_free": 0}, "evaluated": 0,
           "worst_rho": 0.0, "min_margin": math.inf, "max_condition": 0.0, "max_d_rho": 0.0, "max_depth_used": 0, "unresolved": []}
    while queue:
        _, _, candidate = heapq.heappop(queue)
        rho, method, d_rho, condition, margin = _rump(core, candidate, configuration)
        out["evaluated"] += 1
        out["max_depth_used"] = max(out["max_depth_used"], candidate.depth)
        area = candidate.q_width * candidate.t_width / total_area
        if rho < core.RUMP_CEILING:
            out["certified"] += 1
            out["by_chart"][method] += 1
            out["certified_area"] += area
            out["worst_rho"] = max(out["worst_rho"], rho)
            out["min_margin"] = min(out["min_margin"], margin)
            out["max_condition"] = max(out["max_condition"], condition)
            if method == "reduced":
                out["max_d_rho"] = max(out["max_d_rho"], d_rho)
        elif candidate.depth >= max_depth or out["evaluated"] >= max_boxes:
            out["unresolved"].append({"q0": candidate.q0, "q1": candidate.q1, "theta0": candidate.t0, "theta1": candidate.t1, "depth": candidate.depth,
                                      "area_fraction": area, "rump_rho": rho if math.isfinite(rho) else None, "best_chart": method,
                                      "reduced_D_rump_rho": d_rho if math.isfinite(d_rho) else None, "midpoint_relative_singular_margin": margin,
                                      "stop_reason": "max_depth" if candidate.depth >= max_depth else "seed_evaluation_budget"})
        else:
            left, right = _split(candidate, q_min, q_max, Box)
            heapq.heappush(queue, (-left.q_width * left.t_width, serial, left))
            heapq.heappush(queue, (-right.q_width * right.t_width, serial + 1, right))
            serial += 2
    if out["evaluated"] >= max_boxes:
        while queue:
            _, _, pending = heapq.heappop(queue)
            out["unresolved"].append({"q0": pending.q0, "q1": pending.q1, "theta0": pending.t0, "theta1": pending.t1, "depth": pending.depth,
                                      "area_fraction": pending.q_width * pending.t_width / total_area, "rump_rho": None, "best_chart": "not_evaluated",
                                      "reduced_D_rump_rho": None, "midpoint_relative_singular_margin": None, "stop_reason": "seed_evaluation_budget"})
    return out


# --------------------------------------------------------------------------- validation
def closed_form_R(q: float, m: float, Z: float, L: float) -> float:
    kappa = math.sqrt(q * q + m * m)
    c, s = math.cosh(kappa * L), math.sinh(kappa * L) / kappa
    return -(q * q * Z * s + c - m * s) / (q * Z * (c + m * s) + q * s)


def closed_form_L(q: float, m: float, Z: float, L: float) -> float:
    return -1.0 / closed_form_R(q, m, Z, L)


def closed_form_s_v2(q: float, m: float, Z: float, L: float) -> float:
    kappa = math.sqrt(q * q + m * m)
    c, s = math.cosh(kappa * L), math.sinh(kappa * L) / kappa
    return (q * q * Z * s + c + m * s) / (q * Z * (c - m * s) + q * s)


def closed_form_high_R_v2(q: float, m: float, Z: float, L: float) -> float:
    """High edge, right-handed at both ends under v2: P_J = [[0,1],[-1,0]], P_F = [[0,1],[1,0]] give N = qZ(c-ms)+qs, D = -(q^2 Z s + c + ms)."""
    kappa = math.sqrt(q * q + m * m)
    c, s = math.cosh(kappa * L), math.sinh(kappa * L) / kappa
    return (q * Z * (c - m * s) + q * s) / (q * q * Z * s + c + m * s)


def validate(state: dict[str, Any]) -> dict[str, Any]:
    core, configuration = state["core"], state["configuration"]
    Box = core.Box
    installed = np.allclose(core.right_polarization(-1).c, np.block([[np.zeros((3, 3)), np.eye(3)], [-np.eye(3), np.zeros((3, 3))]]))
    L, ell = configuration["long_length"], configuration["short_length"]
    z_d = float(np.diag(configuration["Z_long_Lm_2_1"]).real[0])
    z_s = float(np.diag(configuration["Z_long_Lm_1_2"]).real[0])
    z_nu = float(np.diag(configuration["Z_short_PsiL"]).real[0])
    z_nr = float(np.diag(configuration["Z_short_PsiR"]).real[0])
    m_long = np.diag(configuration["M_Lm"]).real
    m_hl = np.diag(configuration["M_Psi_L"]).real
    m_hr = np.diag(configuration["M_Psi_R"]).real
    worst = 0.0
    min_eig = math.inf
    for q in (0.5, 3.0, 6.9):
        n_ball, d_ball = core.edge_nd_ball(Box(q, q, 0.0, 0.0, 0), configuration)
        W = -np.linalg.solve(d_ball.c, n_ball.c)
        min_eig = min(min_eig, float(np.linalg.eigvalsh(0.5 * (W + W.conj().T)).min()))
        for fam in range(3):
            checks = (
                (closed_form_L(q, m_hl[fam], z_nu, ell), W[fam, fam].real),
                (closed_form_high_R_v2(q, m_hr[fam], z_nr, ell), W[3 + fam, 3 + fam].real),
                (-closed_form_R(q, m_long[fam], z_d, L), W[6 + fam, 6 + fam].real),
                (closed_form_s_v2(q, m_long[fam], z_s, L), W[9 + fam, 9 + fam].real),
            )
            for expected, actual in checks:
                worst = max(worst, abs(expected - actual) / max(1.0, abs(expected)))
    probes = []
    agree = True
    for q, t in ((0.03, 0.0), (0.03, math.pi), (0.73, 1.17), (1.0, 0.7), (8.0, math.pi)):
        reduced, d_rho = core.reduced_x_ball(Box(q, q, t, t, 0), configuration)
        chart = core.chart_free_x_ball(Box(q, q, t, t, 0), configuration)
        r_rho = core.rump_bound(reduced)[0] if reduced is not None else math.inf
        c_rho = core.rump_bound(chart)[0]
        both = (r_rho < core.RUMP_CEILING) and (c_rho < core.RUMP_CEILING)
        agree = agree and both
        probes.append({"q": q, "theta": t, "reduced_rump_rho": r_rho, "chart_free_rump_rho": c_rho, "reduced_D_rump_rho": d_rho, "both_certify_point": both})
    return {"v2_polarization_installed": bool(installed), "closed_form_relative_deviation": worst, "closed_form_tolerance": 5e-3,
            "all_v2_responses_positive_at_theta0": min_eig > 0.0, "minimum_response_eigenvalue_theta0": min_eig, "point_probes": probes,
            "pass": bool(installed and worst <= 5e-3 and min_eig > 0.0 and agree)}


# --------------------------------------------------------------------------- main
def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--q-min", type=float, default=0.03)
    parser.add_argument("--q-max", type=float, default=8.0)
    parser.add_argument("--q-parts", type=int, default=64)
    parser.add_argument("--theta-parts", type=int, default=64)
    parser.add_argument("--max-depth", type=int, default=14)
    parser.add_argument("--seed-max-boxes", type=int, default=4000)
    parser.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--label", type=str, default="compact")
    arguments = parser.parse_args()

    actual = {name: sha256(AUDIT_DIR / name) for name in EXPECTED_HASHES}
    if actual != EXPECTED_HASHES:
        raise AssertionError("frozen inputs changed: " + ", ".join(k for k in EXPECTED_HASHES if actual[k] != EXPECTED_HASHES[k]))

    state = _load_state()
    validation = validate(state)
    if not validation["pass"]:
        raise AssertionError(json.dumps(validation, indent=2))

    q_edges = np.linspace(arguments.q_min, arguments.q_max, arguments.q_parts + 1)
    t_edges = np.linspace(0.0, THETA_MAX, arguments.theta_parts + 1)
    tasks = [(float(q_edges[i]), float(q_edges[i + 1]), float(t_edges[j]), float(t_edges[j + 1]), arguments.max_depth, arguments.seed_max_boxes)
             for i in range(arguments.q_parts) for j in range(arguments.theta_parts)]
    started = time.perf_counter()
    totals = {"certified_area": 0.0, "certified": 0, "by_chart": {"reduced": 0, "chart_free": 0}, "evaluated": 0, "worst_rho": 0.0,
              "min_margin": math.inf, "max_condition": 0.0, "max_d_rho": 0.0, "max_depth_used": 0, "unresolved": []}
    done = 0
    with ProcessPoolExecutor(max_workers=arguments.workers, initializer=_init_worker, initargs=(arguments.q_min, arguments.q_max)) as pool:
        for out in pool.map(process_seed, tasks, chunksize=8):
            totals["certified_area"] += out["certified_area"]
            totals["certified"] += out["certified"]
            totals["evaluated"] += out["evaluated"]
            for key in ("reduced", "chart_free"):
                totals["by_chart"][key] += out["by_chart"][key]
            totals["worst_rho"] = max(totals["worst_rho"], out["worst_rho"])
            totals["min_margin"] = min(totals["min_margin"], out["min_margin"])
            totals["max_condition"] = max(totals["max_condition"], out["max_condition"])
            totals["max_d_rho"] = max(totals["max_d_rho"], out["max_d_rho"])
            totals["max_depth_used"] = max(totals["max_depth_used"], out["max_depth_used"])
            totals["unresolved"].extend(out["unresolved"])
            done += 1
            if done % 256 == 0:
                print(f"progress seeds={done}/{len(tasks)} evaluated={totals['evaluated']} certified_area={totals['certified_area']:.12f} "
                      f"unresolved={len(totals['unresolved'])} elapsed_s={time.perf_counter() - started:.1f}", flush=True)
    elapsed = time.perf_counter() - started
    unresolved_area = float(sum(entry["area_fraction"] for entry in totals["unresolved"]))
    complete = not totals["unresolved"] and totals["certified_area"] >= 1.0 - 1e-12
    payload = {
        "result": ("CERTIFIED-NEUTRAL-V2-ZERO-FREE-ON-RECTANGLE" if complete else "PARTIAL-NEUTRAL-V2-ATLAS-WITH-EXPLICIT-UNRESOLVED-BOXES"),
        "label": arguments.label,
        "convention": state["convention"].CONVENTION_ID,
        "domain": {"q": [arguments.q_min, arguments.q_max], "theta_superinterval": [0.0, THETA_MAX], "covers_mathematical_theta_interval_0_pi": True},
        "method": {"matrix": "frozen v1 interval core functions with v2 polarizations installed", "charts": "certified Neumann reduced response chart, then pole-free chart-free block",
                   "test": "infinity-norm midpoint preconditioner ||I-RX(B)|| < 0.98 < 1", "rump_ceiling": state["core"].RUMP_CEILING,
                   "sampling_used_as_proof": False, "parameter_semantics": "frozen engine binary64 Card values enclosed exactly"},
        "formula_validation": validation,
        "partition": {"seed_q_parts": arguments.q_parts, "seed_theta_parts": arguments.theta_parts, "max_depth": arguments.max_depth,
                      "seed_max_boxes": arguments.seed_max_boxes, "workers": arguments.workers, "evaluated_boxes": totals["evaluated"],
                      "certified_leaf_boxes": totals["certified"], "certified_leaf_boxes_by_chart": totals["by_chart"],
                      "unresolved_leaf_boxes": len(totals["unresolved"]), "certified_area_fraction": totals["certified_area"],
                      "unresolved_area_fraction": unresolved_area, "area_balance_residual": totals["certified_area"] + unresolved_area - 1.0,
                      "maximum_certified_rump_rho": totals["worst_rho"], "minimum_certified_midpoint_relative_singular_margin": totals["min_margin"],
                      "maximum_certified_midpoint_condition_infinity": totals["max_condition"], "maximum_reduced_D_chart_rump_rho": totals["max_d_rho"],
                      "maximum_depth_used": totals["max_depth_used"], "elapsed_seconds": elapsed},
        "complete": complete,
        "unresolved_boxes": totals["unresolved"],
        "freeze": {"canonical_edits": 0, "card_changes": 0, "threshold_changes": 0, "frozen_files_edited": 0},
        "hashes": {**actual, Path(__file__).name: sha256(Path(__file__).resolve())},
        "runtime": {"python": sys.version.split()[0], "numpy": np.__version__, "mpmath": mpmath.__version__},
    }
    arguments.output.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({"result": payload["result"], "partition": payload["partition"]}, indent=2))
    if not complete:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
