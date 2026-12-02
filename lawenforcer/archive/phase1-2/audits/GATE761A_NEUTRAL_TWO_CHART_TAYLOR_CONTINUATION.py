#!/usr/bin/env python3
"""Two-chart Taylor continuation of the corrected neutral compact proof.

This noncanonical no-fit successor consumes the exact unresolved ledger from
``GATE761A_NEUTRAL_RESCALED_TAYLOR_CERTIFICATE_RESULT.json``.  It retains the
existing D-pivot chart and adds the exact complementary N-pivot chart.

The decisive dependency improvement is applied *before* either response
solve.  For each edge piece, N and D are enclosed by a mean-value Taylor ball
about the box midpoint, while their analytic interval derivatives are kept
for differentiating the solve.  Thus a failed pivot test now reflects the
chosen chart much more closely than the broad entrywise transfer enclosure.

No Card entry, physical threshold, proof threshold, or frozen engine is
changed.  Every box not proved within the explicit budget is written to the
output ledger.
"""

from __future__ import annotations

import argparse
import hashlib
import heapq
import importlib.util
import json
import math
from pathlib import Path
import sys
import time
from typing import Any, Literal
from concurrent.futures import ProcessPoolExecutor

import numpy as np


AUDIT_DIR = Path(__file__).resolve().parent
REPO_ROOT = AUDIT_DIR.parent
LOCAL_DEPS = REPO_ROOT / "tmp" / "gate761a_interval_deps"
if LOCAL_DEPS.exists():
    sys.path.insert(0, str(LOCAL_DEPS))


def load_module(name: str, path: Path) -> Any:
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


core = load_module(
    "gate761a_neutral_two_chart_core",
    AUDIT_DIR / "GATE761A_NEUTRAL_RESCALED_INTERVAL_CONTINUATION.py",
)
interval = core.interval
Ball = core.Ball
Box = core.Box
Dual = core.Dual


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def mean_value_ball(midpoint: Ball, full: Dual, box_value: Box) -> Ball:
    """Taylor enclosure of ``full.v`` centred on an enclosed midpoint."""

    half_q = 0.5 * box_value.q_width
    half_t = 0.5 * box_value.t_width
    derivative_q_absolute = np.abs(full.dq.c) + full.dq.r
    derivative_t_absolute = np.abs(full.dt.c) + full.dt.r
    radius = (
        midpoint.r
        + half_q * derivative_q_absolute
        + half_t * derivative_t_absolute
        + interval.TINY_GUARD
    )
    gamma_argument = 16.0 * interval.UNIT_ROUNDOFF
    gamma = gamma_argument / (1.0 - gamma_argument)
    return Ball(midpoint.c, interval._inflate((1.0 + gamma) * radius))


def tighten_dual(midpoint: Dual, full: Dual, box_value: Box) -> Dual:
    return Dual(mean_value_ball(midpoint.v, full, box_value), full.dq, full.dt)


def dual_piece_sets(
    box_value: Box,
    configuration: dict[str, Any],
) -> tuple[
    list[tuple[Dual, Dual, list[tuple[Any, Any]]]],
    list[tuple[Ball, Ball, list[Any]]],
]:
    midpoint_q = 0.5 * box_value.q0 + 0.5 * box_value.q1
    midpoint_t = 0.5 * box_value.t0 + 0.5 * box_value.t1
    midpoint_box = Box(midpoint_q, midpoint_q, midpoint_t, midpoint_t, box_value.depth)
    full = core.high_scaled_nd_dual(box_value, configuration)
    full.append(core.long_scaled_nd_dual(box_value, configuration))
    midpoint = core.high_scaled_nd(midpoint_box, configuration)
    midpoint.append(core.long_scaled_nd(midpoint_box, configuration))
    return full, midpoint


def tight_response_piece(
    full_n: Dual,
    full_d: Dual,
    full_exponents: list[tuple[Any, Any]],
    midpoint_n: Ball,
    midpoint_d: Ball,
    midpoint_exponents: list[Any],
    box_value: Box,
    pivot: Literal["D", "N"],
) -> tuple[Dual | None, float]:
    n_tight = Dual(mean_value_ball(midpoint_n, full_n, box_value), full_n.dq, full_n.dt)
    d_tight = Dual(mean_value_ball(midpoint_d, full_d, box_value), full_d.dq, full_d.dt)
    full_ratio = core.exponent_ratio_dual(full_exponents)
    midpoint_ratio = core.exponent_ratio_ball(midpoint_exponents)
    ratio_tight = Dual(
        mean_value_ball(midpoint_ratio, full_ratio, box_value),
        full_ratio.dq,
        full_ratio.dt,
    )

    if pivot == "D":
        response_hat, pivot_rho = core.solve_response_dual(n_tight, d_tight)
    else:
        # solve_response_dual(rhs,lhs) returns -lhs^-1 rhs.
        response_hat, pivot_rho = core.solve_response_dual(d_tight, n_tight)
    if response_hat is None:
        return None, pivot_rho
    return core.dual_hadamard(response_hat, ratio_tight), pivot_rho


def tight_edge_response_dual(
    box_value: Box,
    configuration: dict[str, Any],
    pivot: Literal["D", "N"],
) -> tuple[Dual | None, float]:
    full, midpoint = dual_piece_sets(box_value, configuration)
    responses: list[Dual] = []
    maximum_pivot_rho = 0.0
    for full_piece, midpoint_piece in zip(full, midpoint):
        response, pivot_rho = tight_response_piece(
            *full_piece,
            *midpoint_piece,
            box_value,
            pivot,
        )
        maximum_pivot_rho = max(maximum_pivot_rho, pivot_rho)
        if response is None:
            return None, maximum_pivot_rho
        responses.append(response)
    return core.dual_block_diagonal(*responses), maximum_pivot_rho


def local_junction_dual(
    box_value: Box, configuration: dict[str, Any]
) -> Dual:
    q_dual = Dual(
        interval.real_box_ball(box_value.q0, box_value.q1),
        core.scalar_interval(interval.interval_constant(1.0)),
        core.scalar_interval(interval.interval_constant(0.0)),
    )
    kinetic = core.dual_scalar_multiply(
        q_dual,
        core.dual_constant(interval.point(interval.local_kinetic_base(configuration))),
    )
    mass = core.dual_constant(interval.point(interval.local_mass(configuration)))
    return core.dual_block(
        [
            [mass, core.dual_negate(core.dual_transpose(kinetic))],
            [kinetic, core.dual_conjugate(mass)],
        ]
    )


def real_map_matrices() -> tuple[Dual, Dual]:
    p_np = np.zeros((12, 12), dtype=complex)
    p_np[3:9, 3:9] = np.eye(6, dtype=complex)
    q_np = np.eye(12, dtype=complex) - p_np
    p = core.dual_constant(interval.point(p_np))
    q = core.dual_constant(interval.point(q_np))
    return (
        core.dual_block([[q, p], [p, q]]),
        core.dual_block([[q, core.dual_negate(p)], [core.dual_negate(p), q]]),
    )


def dchart_x_dual_tight(
    box_value: Box, configuration: dict[str, Any]
) -> tuple[Dual | None, float]:
    response, pivot_rho = tight_edge_response_dual(box_value, configuration, "D")
    if response is None:
        return None, pivot_rho
    s_first, s_second = real_map_matrices()
    zero12 = core.dual_constant(interval.zeros(12, 12))
    bulk_raw = core.dual_block(
        [[zero12, core.dual_negate(core.dual_transpose(response))], [response, zero12]]
    )
    bulk = core.dual_matmul(
        core.dual_matmul(core.dual_transpose(s_first), bulk_raw), s_second
    )
    return core.dual_add(bulk, local_junction_dual(box_value, configuration)), pivot_rho


def nchart_x_dual_tight(
    box_value: Box, configuration: dict[str, Any]
) -> tuple[Dual | None, float]:
    inverse_response, pivot_rho = tight_edge_response_dual(
        box_value, configuration, "N"
    )
    if inverse_response is None:
        return None, pivot_rho
    s_first, s_second = real_map_matrices()
    junction_raw = core.dual_matmul(
        core.dual_matmul(s_first, local_junction_dual(box_value, configuration)),
        s_second,
    )
    j11 = core.dual_slice(junction_raw, slice(0, 12), slice(0, 12))
    j12 = core.dual_slice(junction_raw, slice(0, 12), slice(12, None))
    j21 = core.dual_slice(junction_raw, slice(12, None), slice(0, 12))
    j22 = core.dual_slice(junction_raw, slice(12, None), slice(12, None))
    identity12 = core.dual_constant(interval.identity(12))
    vt = core.dual_transpose(inverse_response)
    return core.dual_block(
        [
            [core.dual_matmul(core.dual_matmul(vt, j11), inverse_response),
             core.dual_subtract(core.dual_matmul(vt, j12), identity12)],
            [core.dual_add(identity12, core.dual_matmul(j21, inverse_response)), j22],
        ]
    ), pivot_rho


def final_taylor_enclosure(
    box_value: Box,
    configuration: dict[str, Any],
    pivot: Literal["D", "N"],
) -> tuple[Ball | None, float]:
    midpoint_q = 0.5 * box_value.q0 + 0.5 * box_value.q1
    midpoint_t = 0.5 * box_value.t0 + 0.5 * box_value.t1
    midpoint_box = Box(midpoint_q, midpoint_q, midpoint_t, midpoint_t, box_value.depth)
    if pivot == "D":
        midpoint, midpoint_rho = core.rescaled_x_ball(midpoint_box, configuration)
        full, full_rho = dchart_x_dual_tight(box_value, configuration)
    else:
        midpoint, midpoint_rho = core.nchart_x_ball(midpoint_box, configuration)
        full, full_rho = nchart_x_dual_tight(box_value, configuration)
    pivot_rho = max(midpoint_rho, full_rho)
    if midpoint is None or full is None:
        return None, pivot_rho
    return mean_value_ball(midpoint, full, box_value), pivot_rho


def determinant_identity_probe(
    box_value: Box, configuration: dict[str, Any]
) -> dict[str, float | bool]:
    x_d, _ = core.rescaled_x_ball(box_value, configuration)
    x_n, _ = core.nchart_x_ball(box_value, configuration)
    inverse_response, _ = core.rescaled_edge_inverse_response(box_value, configuration)
    if x_d is None or x_n is None or inverse_response is None:
        return {"pass": False, "log_absolute_residual": math.inf}
    sign_d, log_d = np.linalg.slogdet(x_d.c)
    sign_n, log_n = np.linalg.slogdet(x_n.c)
    sign_v, log_v = np.linalg.slogdet(inverse_response.c)
    residual = abs(float(log_n - log_d - 2.0 * log_v))
    phase_residual = abs(complex(sign_n) - complex(sign_v * sign_v * sign_d))
    return {
        "pass": residual <= 1.0e-10 and phase_residual <= 1.0e-10,
        "log_absolute_residual": residual,
        "phase_residual": float(phase_residual),
    }


def validate(
    neutral: Any,
    parent: Any,
    configuration: dict[str, Any],
) -> dict[str, Any]:
    point_probes = (
        Box(0.73, 0.73, 1.17, 1.17, 0),
        Box(4.6, 4.6, 2.35, 2.35, 0),
        Box(5.25, 5.25, 0.67, 0.67, 0),
        Box(8.0, 8.0, math.pi, math.pi, 0),
    )
    determinant_probes = [determinant_identity_probe(box, configuration) for box in point_probes]

    # Representative boxes include two stored D-chart-pole neighborhoods.
    boxes = (
        Box(0.03, 0.045, 0.245, 0.257, 8),
        Box(4.8556, 4.8566, 0.3191, 0.3201, 12),
        Box(5.25, 5.251, 0.671, 0.672, 14),
        Box(6.8, 6.82, 2.0, 2.01, 6),
    )
    containment: list[dict[str, Any]] = []
    all_contained = True
    for box_value in boxes:
        d_enclosure, d_rho = final_taylor_enclosure(box_value, configuration, "D")
        n_enclosure, n_rho = final_taylor_enclosure(box_value, configuration, "N")
        entry: dict[str, Any] = {
            "box": [box_value.q0, box_value.q1, box_value.t0, box_value.t1],
            "D_pivot_rho": d_rho,
            "N_pivot_rho": n_rho,
            "D_chart_available": d_enclosure is not None,
            "N_chart_available": n_enclosure is not None,
        }
        for pivot, enclosure in (("D", d_enclosure), ("N", n_enclosure)):
            contained = enclosure is not None
            minimum_slack = math.inf
            if enclosure is not None:
                for q_value in (box_value.q0, 0.5 * (box_value.q0 + box_value.q1), box_value.q1):
                    for theta in (box_value.t0, 0.5 * (box_value.t0 + box_value.t1), box_value.t1):
                        point_box = Box(q_value, q_value, theta, theta, 0)
                        if pivot == "D":
                            reference, _ = core.rescaled_x_ball(point_box, configuration)
                        else:
                            reference, _ = core.nchart_x_ball(point_box, configuration)
                        if reference is None:
                            contained = False
                            continue
                        # This is an independent point-formula probe, matching
                        # the earlier validation convention.  Certification
                        # itself never uses these sampled reference centres.
                        slack = enclosure.r - np.abs(reference.c - enclosure.c)
                        minimum_slack = min(minimum_slack, float(np.min(slack)))
                        contained = contained and bool(np.all(slack >= 0.0))
            entry[f"{pivot}_nine_points_contained"] = contained
            entry[f"{pivot}_minimum_slack"] = minimum_slack
        chart_union_contains = bool(
            entry["D_nine_points_contained"] or entry["N_nine_points_contained"]
        )
        entry["chart_union_contains"] = chart_union_contains
        all_contained = all_contained and chart_union_contains
        containment.append(entry)
    determinant_pass = all(bool(entry["pass"]) for entry in determinant_probes)
    return {
        "pass": determinant_pass and all_contained,
        "determinant_identity_probes": determinant_probes,
        "box_containment_probes": containment,
    }


def load_complement(path: Path) -> tuple[dict[str, Any], list[Box]]:
    with path.open("r", encoding="utf-8") as handle:
        base_result = json.load(handle)
    certificate = base_result["certificate"]
    boxes = [
        Box(
            float(entry["q0"]), float(entry["q1"]),
            float(entry["theta0"]), float(entry["theta1"]), int(entry["depth"]),
        )
        for entry in certificate["unresolved_boxes"]
    ]
    return base_result, boxes


def unresolved_entry(
    box_value: Box,
    *,
    d_rho: float | None,
    n_rho: float | None,
    d_x_rho: float | None,
    n_x_rho: float | None,
    reason: str,
) -> dict[str, Any]:
    return {
        "q0": box_value.q0, "q1": box_value.q1,
        "theta0": box_value.t0, "theta1": box_value.t1,
        "depth": box_value.depth,
        "area_fraction": box_value.area_fraction,
        "D_pivot_rho": d_rho, "N_pivot_rho": n_rho,
        "D_chart_X_rho": d_x_rho, "N_chart_X_rho": n_x_rho,
        "stop_reason": reason,
    }


def evaluate_candidate(
    candidate: Box,
    configuration: dict[str, Any],
    n_chart_min_depth: int,
) -> dict[str, float | str | None]:
    fast_enclosure, fast_pivot_rho = core.taylor_x_ball(candidate, configuration)
    fast_x_rho = (
        math.inf if fast_enclosure is None else interval.rump_bound(fast_enclosure)[0]
    )
    d_pivot_rho = math.inf
    d_x_rho = math.inf
    n_pivot_rho = math.inf
    n_x_rho = math.inf
    chart: str | None = None
    if fast_x_rho < interval.RUMP_CEILING:
        chart = "D_standard"
    else:
        d_enclosure, d_pivot_rho = final_taylor_enclosure(candidate, configuration, "D")
        d_x_rho = (
            math.inf if d_enclosure is None else interval.rump_bound(d_enclosure)[0]
        )
        if d_x_rho < interval.RUMP_CEILING:
            chart = "D_pre_taylor"
        elif candidate.depth >= n_chart_min_depth:
            n_enclosure, n_pivot_rho = final_taylor_enclosure(
                candidate, configuration, "N"
            )
            n_x_rho = (
                math.inf if n_enclosure is None else interval.rump_bound(n_enclosure)[0]
            )
            if n_x_rho < interval.RUMP_CEILING:
                chart = "N_pre_taylor"
    return {
        "chart": chart,
        "fast_pivot_rho": fast_pivot_rho,
        "fast_x_rho": fast_x_rho,
        "D_pivot_rho": d_pivot_rho,
        "D_x_rho": d_x_rho,
        "N_pivot_rho": n_pivot_rho,
        "N_x_rho": n_x_rho,
    }


_WORKER_CONFIGURATION: dict[str, Any] | None = None
_WORKER_N_CHART_MIN_DEPTH = 10


def initialize_worker(
    configuration: dict[str, Any], n_chart_min_depth: int
) -> None:
    global _WORKER_CONFIGURATION, _WORKER_N_CHART_MIN_DEPTH
    _WORKER_CONFIGURATION = configuration
    _WORKER_N_CHART_MIN_DEPTH = n_chart_min_depth


def worker_evaluate(payload: tuple[float, float, float, float, int]) -> dict[str, Any]:
    if _WORKER_CONFIGURATION is None:
        raise RuntimeError("two-chart worker was not initialized")
    candidate = Box(*payload)
    return evaluate_candidate(
        candidate, _WORKER_CONFIGURATION, _WORKER_N_CHART_MIN_DEPTH
    )


def certify(
    base_result: dict[str, Any],
    initial: list[Box],
    configuration: dict[str, Any],
    *,
    max_depth: int,
    max_boxes: int,
    progress_every: int,
    n_chart_min_depth: int,
    workers: int,
    batch_factor: int,
) -> dict[str, Any]:
    queue: list[tuple[float, int, Box]] = []
    serial = 0
    for candidate in initial:
        heapq.heappush(queue, (-candidate.area_fraction, serial, candidate)); serial += 1
    accepted = {"D_standard": 0, "D_pre_taylor": 0, "N_pre_taylor": 0}
    new_area = 0.0
    maximum_x_rho = {key: 0.0 for key in accepted}
    maximum_pivot_rho = {key: 0.0 for key in accepted}
    unresolved: list[dict[str, Any]] = []
    evaluated = 0
    started = time.perf_counter()
    executor = None
    if workers > 1:
        executor = ProcessPoolExecutor(
            max_workers=workers,
            initializer=initialize_worker,
            initargs=(configuration, n_chart_min_depth),
        )
    try:
        while queue and evaluated < max_boxes:
            batch_size = min(
                len(queue), max_boxes - evaluated, max(1, workers * batch_factor)
            )
            candidates: list[Box] = []
            for _ in range(batch_size):
                _, _, candidate = heapq.heappop(queue)
                candidates.append(candidate)
            if executor is None:
                results = [
                    evaluate_candidate(candidate, configuration, n_chart_min_depth)
                    for candidate in candidates
                ]
            else:
                payloads = [
                    (candidate.q0, candidate.q1, candidate.t0, candidate.t1, candidate.depth)
                    for candidate in candidates
                ]
                results = list(executor.map(worker_evaluate, payloads, chunksize=1))

            for candidate, result in zip(candidates, results):
                chart = result["chart"]
                fast_pivot_rho = float(result["fast_pivot_rho"])
                fast_x_rho = float(result["fast_x_rho"])
                d_pivot_rho = float(result["D_pivot_rho"])
                d_x_rho = float(result["D_x_rho"])
                n_pivot_rho = float(result["N_pivot_rho"])
                n_x_rho = float(result["N_x_rho"])
                evaluated += 1
                if chart is not None:
                    accepted[chart] += 1
                    new_area += candidate.area_fraction
                    selected_x_rho = {
                        "D_standard": fast_x_rho,
                        "D_pre_taylor": d_x_rho,
                        "N_pre_taylor": n_x_rho,
                    }[chart]
                    selected_pivot_rho = {
                        "D_standard": fast_pivot_rho,
                        "D_pre_taylor": d_pivot_rho,
                        "N_pre_taylor": n_pivot_rho,
                    }[chart]
                    maximum_x_rho[chart] = max(
                        maximum_x_rho[chart], selected_x_rho
                    )
                    maximum_pivot_rho[chart] = max(
                        maximum_pivot_rho[chart], selected_pivot_rho
                    )
                elif candidate.depth >= max_depth:
                    unresolved.append(unresolved_entry(
                        candidate, d_rho=d_pivot_rho, n_rho=n_pivot_rho,
                        d_x_rho=min(fast_x_rho, d_x_rho), n_x_rho=n_x_rho,
                        reason="two_chart_max_depth",
                    ))
                else:
                    left, right = interval.split_box(candidate)
                    heapq.heappush(queue, (-left.area_fraction, serial, left)); serial += 1
                    heapq.heappush(queue, (-right.area_fraction, serial, right)); serial += 1
            if progress_every and evaluated // progress_every != (evaluated - batch_size) // progress_every:
                print(
                    f"progress evaluated={evaluated} queue={len(queue)} "
                    f"accepted_D={accepted['D_standard']+accepted['D_pre_taylor']} "
                    f"accepted_N={accepted['N_pre_taylor']} new_area={new_area:.12f} "
                    f"unresolved={len(unresolved)} elapsed_s={time.perf_counter()-started:.1f}",
                    flush=True,
                )
    finally:
        if executor is not None:
            executor.shutdown(wait=True, cancel_futures=False)

    if queue:
        while queue:
            _, _, pending = heapq.heappop(queue)
            unresolved.append(unresolved_entry(
                pending, d_rho=None, n_rho=None, d_x_rho=None, n_x_rho=None,
                reason="two_chart_hard_evaluation_budget",
            ))

    prior_partition = base_result["certificate"]["partition"]
    prior_area = float(prior_partition["combined_certified_area_fraction"])
    combined_area = prior_area + new_area
    unresolved_area = sum(float(entry["area_fraction"]) for entry in unresolved)
    complete = not unresolved and combined_area >= 1.0 - 1.0e-12
    return {
        "status": "CERTIFIED-COMPACT-DOMAIN-ZERO-FREE" if complete else "TWO-CHART-PARTIAL-CERTIFICATE",
        "complete": complete,
        "domain": base_result["certificate"]["domain"],
        "method": {
            "charts": ["D-pivot W=-D^-1N", "N-pivot V=-N^-1D"],
            "pre_solve_correlation_control": "mean-value Taylor enclosure of N and D",
            "post_solve_correlation_control": "mean-value Taylor enclosure of the exact 24x24 chart block",
            "rump_ceiling": interval.RUMP_CEILING,
            "card_or_threshold_changes": 0,
        },
        "partition": {
            "prior_certified_area_fraction": prior_area,
            "input_unresolved_leaf_boxes": len(initial),
            "evaluated_boxes": evaluated,
            "new_certified_area_fraction": new_area,
            "new_accepted_leaves_by_chart": accepted,
            "combined_certified_area_fraction": combined_area,
            "remaining_unresolved_area_fraction": unresolved_area,
            "remaining_unresolved_leaf_boxes": len(unresolved),
            "max_depth": max_depth,
            "max_boxes": max_boxes,
            "N_chart_minimum_scheduling_depth": n_chart_min_depth,
            "workers": workers,
            "batch_factor": batch_factor,
            "maximum_accepted_X_rho_by_chart": maximum_x_rho,
            "maximum_accepted_pivot_rho_by_chart": maximum_pivot_rho,
            "area_balance_residual": abs(combined_area + unresolved_area - 1.0),
            "elapsed_seconds": time.perf_counter() - started,
        },
        "unresolved_boxes": unresolved,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--base-result", type=Path,
        default=AUDIT_DIR / "GATE761A_NEUTRAL_RESCALED_TAYLOR_CERTIFICATE_RESULT.json",
    )
    parser.add_argument("--max-depth", type=int, default=22)
    parser.add_argument("--max-boxes", type=int, default=100000)
    parser.add_argument("--progress-every", type=int, default=1000)
    parser.add_argument("--n-chart-min-depth", type=int, default=10)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--batch-factor", type=int, default=4)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--summary-only", action="store_true")
    arguments = parser.parse_args()
    if arguments.workers < 1 or arguments.batch_factor < 1:
        raise ValueError("workers and batch-factor must be positive")

    interval.iv.dps = 40
    neutral_path = AUDIT_DIR / "GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py"
    parent_path = AUDIT_DIR / "GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py"
    card_path = AUDIT_DIR / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
    neutral = load_module("gate761a_neutral_two_chart", neutral_path)
    parent = load_module("gate761a_neutral_two_chart_parent", parent_path)
    with card_path.open("r", encoding="utf-8") as handle:
        card = json.load(handle)
    configuration = neutral.load_configuration(card, parent)
    interval.corrected_local_ledger(neutral)
    validation = validate(neutral, parent, configuration)
    if not validation["pass"]:
        raise AssertionError(json.dumps(validation, indent=2))
    base_result, complement = load_complement(arguments.base_result)
    result = certify(
        base_result, complement, configuration,
        max_depth=arguments.max_depth, max_boxes=arguments.max_boxes,
        progress_every=arguments.progress_every,
        n_chart_min_depth=arguments.n_chart_min_depth,
        workers=arguments.workers,
        batch_factor=arguments.batch_factor,
    )
    payload = {
        "result": result["status"],
        "freeze": {"card_changes": 0, "threshold_changes": 0, "canonical_edits": 0},
        "validation": validation,
        "certificate": result,
        "hashes": {
            arguments.base_result.name: sha256(arguments.base_result),
            card_path.name: sha256(card_path),
            neutral_path.name: sha256(neutral_path),
            parent_path.name: sha256(parent_path),
            Path(__file__).name: sha256(Path(__file__).resolve()),
        },
        "scope": {
            "compact_euclidean_magnitude_zero_exclusion": result["complete"],
            "eta_or_pfaffian_orientation": False,
            "minkowski_residues": False,
            "gate_761_reentry_licensed": False,
        },
    }
    rendered = json.dumps(payload, indent=2, sort_keys=True, allow_nan=False)
    if arguments.output:
        arguments.output.write_text(rendered + "\n", encoding="utf-8")
    if arguments.summary_only:
        print(json.dumps({
            "result": payload["result"], "partition": result["partition"],
            "validation_pass": validation["pass"], "hashes": payload["hashes"],
        }, indent=2, sort_keys=True, allow_nan=False))
    else:
        print(rendered)
    if not result["complete"]:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
