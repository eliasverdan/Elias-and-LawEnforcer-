#!/usr/bin/env python3
"""No-fit block-Schur continuation of the neutral compact complements.

This noncanonical certificate consumes, without changing them,

* the completed two-variable low-q theorem on 0 <= q <= 0.03;
* the explicit unresolved-box ledger on 0.03 <= q <= 8;
* the explicit unresolved-rectangle union on 8 <= q <= 11; and
* the completed q >= 11 compactified theorem.

For every unresolved finite-q cell it constructs the exact rescaled D- and
N-response 24 by 24 interval matrices from the frozen Gate-761A engines.  The
response solve is itself interval-certified and the established determinant
identities make either nonsingular chart equivalent to the native block.  It
first tries the physical-index 18+6 Schur split and then deterministic
complete-pivot 18+6, 12+12, and 6+18 charts.  A chart is accepted only when
the response solve, its block pivot, and its residual Schur block all pass the
unchanged outward Rump tests.  Midpoint information selects a coordinate
chart only; it never proves invertibility.  Failed cells are bisected
adaptively, and every residual cell is persisted with its exact coordinate
envelope and best limiting Rump margin.  Point sampling is not used as proof.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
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

CORE_PATH = AUDIT_DIR / "GATE761A_NEUTRAL_24X24_INTERVAL_CERTIFICATE.py"
NEUTRAL_PATH = AUDIT_DIR / "GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py"
PARENT_PATH = AUDIT_DIR / "GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py"
CARD_PATH = AUDIT_DIR / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
LOW_Q_PATH = AUDIT_DIR / "GATE761B_NEUTRAL_IR_TWO_VARIABLE_FACTORIZATION_RESULT.json"
COMPACT_PATH = AUDIT_DIR / "GATE761A_NEUTRAL_TWO_CHART_N_PILOT_RESULT.json"
BRIDGE_PATH = AUDIT_DIR / "GATE761A_NEUTRAL_UV_BRIDGE_UNION_RESULT.json"
UV_PATH = AUDIT_DIR / "GATE761A_NEUTRAL_UV_COMPACTIFIED_Q11_CERTIFICATE_RESULT.json"
TWO_CHART_PATH = AUDIT_DIR / "GATE761A_NEUTRAL_TWO_CHART_TAYLOR_CONTINUATION.py"
OUTPUT_PATH = AUDIT_DIR / "GATE761B_NEUTRAL_COMPACT_COMPLEMENT_SCHUR_CONTINUATION_RESULT.json"

# Frozen physical q=0 rank decomposition in native X24 ordering.
PHYSICAL_HEAVY = list(range(3, 12)) + list(range(15, 24))


def load_module(name: str, path: Path) -> Any:
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


core = load_module("gate761b_compact_schur_core", CORE_PATH)
Ball = core.Ball
two_chart = load_module("gate761b_compact_schur_two_chart", TWO_CHART_PATH)

_WORKER_CONFIGURATION: dict[str, Any] | None = None


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest().upper()


def load_json(path: Path) -> dict[str, Any]:
    with path.open("r", encoding="utf-8") as handle:
        return json.load(handle)


@dataclass(frozen=True)
class Cell:
    domain: Literal["compact", "bridge"]
    u0: float
    u1: float
    theta0: float
    theta1: float
    area_fraction: float
    continuation_depth: int
    inherited_depth: int
    source: str

    def q_interval(self) -> tuple[float, float]:
        if self.domain == "compact":
            return self.u0, self.u1
        # The bridge ledger is rectangular in s=1/q.  Monotonicity reverses
        # the endpoints, but the exact image is again a q interval.
        return 1.0 / self.u1, 1.0 / self.u0


def sliced(value: Ball, rows: list[int], columns: list[int]) -> Ball:
    index = np.ix_(rows, columns)
    return Ball(value.c[index], value.r[index])


def positive_solve(denominator: Ball, numerator: Ball) -> tuple[Ball | None, float]:
    # The frozen routine encloses -D^-1 N, hence negate N for +D^-1 N.
    return core.solve_left_ball(denominator, core.negate(numerator))


def block_schur(
    value: Ball,
    pivot_rows: list[int],
    pivot_columns: list[int],
) -> tuple[Ball | None, float]:
    all_indices = list(range(value.c.shape[0]))
    row_set = set(pivot_rows)
    column_set = set(pivot_columns)
    residual_rows = [index for index in all_indices if index not in row_set]
    residual_columns = [index for index in all_indices if index not in column_set]
    hh = sliced(value, pivot_rows, pivot_columns)
    hl = sliced(value, pivot_rows, residual_columns)
    lh = sliced(value, residual_rows, pivot_columns)
    ll = sliced(value, residual_rows, residual_columns)
    solved, pivot_rho = positive_solve(hh, hl)
    if solved is None:
        return None, pivot_rho
    return core.subtract(ll, core.matmul(lh, solved)), pivot_rho


def complete_pivot_order(matrix: np.ndarray) -> tuple[list[int], list[int]]:
    """Deterministic complete-pivot LU ordering, used only to select charts."""

    work = np.asarray(matrix, dtype=complex).copy()
    rows = list(range(work.shape[0]))
    columns = list(range(work.shape[1]))
    for step in range(work.shape[0]):
        trailing = np.abs(work[step:, step:])
        flat = int(np.argmax(trailing))
        local_row, local_column = np.unravel_index(flat, trailing.shape)
        row = step + int(local_row)
        column = step + int(local_column)
        if row != step:
            work[[step, row], :] = work[[row, step], :]
            rows[step], rows[row] = rows[row], rows[step]
        if column != step:
            work[:, [step, column]] = work[:, [column, step]]
            columns[step], columns[column] = columns[column], columns[step]
        pivot = work[step, step]
        if abs(pivot) <= 1.0e-15:
            break
        if step + 1 < work.shape[0]:
            multipliers = work[step + 1 :, step] / pivot
            work[step + 1 :, step + 1 :] -= np.outer(
                multipliers, work[step, step + 1 :]
            )
            work[step + 1 :, step] = multipliers
    return rows, columns


def finite_or_none(value: float | None) -> float | None:
    if value is None or not math.isfinite(value):
        return None
    return float(value)


def attempt_score(pivot_rho: float, schur_rho: float | None) -> float:
    # Dimensionless distance from satisfying both frozen ceilings.  This is
    # diagnostic ordering only and never changes the pass/fail threshold.
    pivot_score = pivot_rho / 0.90
    # If the pivot itself fails, its normalized excess is the only reached
    # limiting stage and remains useful for ordering/refinement diagnostics.
    if schur_rho is None:
        return pivot_score
    return max(pivot_score, schur_rho / core.RUMP_CEILING)


def certify_enclosure(enclosure: Ball, enclosure_name: str) -> dict[str, Any]:
    order_rows, order_columns = complete_pivot_order(enclosure.c)
    candidates: list[tuple[str, list[int], list[int]]] = [
        ("physical_18_plus_6", PHYSICAL_HEAVY, PHYSICAL_HEAVY),
    ]
    for rank in (18, 12, 6):
        candidates.append(
            (
                f"complete_pivot_{rank}_plus_{24-rank}",
                sorted(order_rows[:rank]),
                sorted(order_columns[:rank]),
            )
        )

    attempts: list[dict[str, Any]] = []
    for name, rows, columns in candidates:
        schur, pivot_rho = block_schur(enclosure, rows, columns)
        if schur is None:
            attempts.append(
                {
                    "chart": name,
                    "pivot_rho": finite_or_none(pivot_rho),
                    "pivot_margin_to_0p90": (
                        finite_or_none(0.90 - pivot_rho)
                        if math.isfinite(pivot_rho)
                        else None
                    ),
                    "schur_rho": None,
                    "schur_margin_to_frozen_ceiling": None,
                    "score": finite_or_none(attempt_score(pivot_rho, None)),
                }
            )
            continue
        schur_rho, condition, relative_margin = core.rump_bound(schur)
        passed = bool(
            pivot_rho < 0.90 and schur_rho < core.RUMP_CEILING
        )
        record = {
            "chart": name,
            "pivot_rho": finite_or_none(pivot_rho),
            "pivot_margin_to_0p90": finite_or_none(0.90 - pivot_rho),
            "schur_rho": finite_or_none(schur_rho),
            "schur_margin_to_frozen_ceiling": finite_or_none(
                core.RUMP_CEILING - schur_rho
            ),
            "schur_midpoint_condition_infinity": finite_or_none(condition),
            "schur_midpoint_relative_singular_margin": finite_or_none(
                relative_margin
            ),
            "score": finite_or_none(attempt_score(pivot_rho, schur_rho)),
        }
        attempts.append(record)
        if passed:
            return {
                "certified": True,
                "chart": name,
                "enclosure": enclosure_name,
                "pivot_rho": float(pivot_rho),
                "schur_rho": float(schur_rho),
            }

    finite_attempts = [
        entry for entry in attempts if entry.get("score") is not None
    ]
    best = min(finite_attempts, key=lambda entry: float(entry["score"])) \
        if finite_attempts else attempts[0]
    best = dict(best)
    best["enclosure"] = enclosure_name
    return {"certified": False, "best_attempt": best}


def certify_cell(cell: Cell, configuration: dict[str, Any]) -> dict[str, Any]:
    q0, q1 = cell.q_interval()
    chart_box = two_chart.Box(q0, q1, cell.theta0, cell.theta1, 0)
    failed: list[dict[str, Any]] = []
    for coordinate_chart in ("D", "N"):
        enclosure, coordinate_pivot_rho = two_chart.final_taylor_enclosure(
            chart_box, configuration, coordinate_chart
        )
        if enclosure is None:
            failed.append(
                {
                    "certified": False,
                    "best_attempt": {
                        "chart": f"{coordinate_chart}_response_pivot",
                        "enclosure": f"rescaled_{coordinate_chart}_mean_value_taylor",
                        "coordinate_pivot_rho": finite_or_none(
                            coordinate_pivot_rho
                        ),
                        "coordinate_pivot_margin_to_0p90": (
                            finite_or_none(0.90 - coordinate_pivot_rho)
                            if math.isfinite(coordinate_pivot_rho)
                            else None
                        ),
                        "pivot_rho": None,
                        "pivot_margin_to_0p90": None,
                        "schur_rho": None,
                        "schur_margin_to_frozen_ceiling": None,
                        "score": finite_or_none(coordinate_pivot_rho / 0.90),
                    },
                }
            )
            continue
        result = certify_enclosure(
            enclosure,
            f"rescaled_{coordinate_chart}_mean_value_taylor",
        )
        if result["certified"]:
            result["coordinate_pivot_rho"] = float(coordinate_pivot_rho)
            return result
        best = dict(result["best_attempt"])
        best["coordinate_pivot_rho"] = finite_or_none(coordinate_pivot_rho)
        best["coordinate_pivot_margin_to_0p90"] = finite_or_none(
            0.90 - coordinate_pivot_rho
        )
        score = best.get("score")
        if score is None:
            best["score"] = finite_or_none(coordinate_pivot_rho / 0.90)
        else:
            best["score"] = max(
                float(score), float(coordinate_pivot_rho / 0.90)
            )
        failed.append({"certified": False, "best_attempt": best})

    finite_failures = [
        result
        for result in failed
        if result["best_attempt"].get("score") is not None
    ]
    return min(
        finite_failures if finite_failures else failed,
        key=lambda result: (
            math.inf
            if result["best_attempt"].get("score") is None
            else float(result["best_attempt"]["score"])
        ),
    )


def initialize_worker() -> None:
    global _WORKER_CONFIGURATION
    core.iv.dps = 50
    two_chart.interval.iv.dps = 50
    neutral = load_module(
        f"gate761b_compact_schur_worker_neutral_{id(object())}", NEUTRAL_PATH
    )
    parent = load_module(
        f"gate761b_compact_schur_worker_parent_{id(object())}", PARENT_PATH
    )
    with CARD_PATH.open("r", encoding="utf-8") as handle:
        card = json.load(handle)
    _WORKER_CONFIGURATION = neutral.load_configuration(card, parent)


def worker_certify(cell: Cell) -> dict[str, Any]:
    if _WORKER_CONFIGURATION is None:
        raise RuntimeError("worker configuration was not initialized")
    return certify_cell(cell, _WORKER_CONFIGURATION)


def initial_cells(
    compact: dict[str, Any], bridge: dict[str, Any]
) -> list[Cell]:
    cells: list[Cell] = []
    for entry in compact["certificate"]["unresolved_boxes"]:
        cells.append(
            Cell(
                "compact",
                float(entry["q0"]),
                float(entry["q1"]),
                float(entry["theta0"]),
                float(entry["theta1"]),
                float(entry["area_fraction"]),
                0,
                int(entry.get("depth", 0)),
                "GATE761A_NEUTRAL_TWO_CHART_N_PILOT_RESULT",
            )
        )
    for entry in bridge["unresolved_rectangles"]:
        cells.append(
            Cell(
                "bridge",
                float(entry["s0"]),
                float(entry["s1"]),
                float(entry["theta0"]),
                float(entry["theta1"]),
                float(entry["bridge_area_fraction"]),
                0,
                0,
                str(entry["source"]),
            )
        )
    return cells


def split_cell(cell: Cell) -> tuple[Cell, Cell]:
    if cell.domain == "compact":
        u_scale = 8.0 - 0.03
    else:
        u_scale = 1.0 / 8.0 - 1.0 / 11.0
    u_span = (cell.u1 - cell.u0) / u_scale
    theta_span = (cell.theta1 - cell.theta0) / math.pi
    if u_span >= theta_span:
        middle = 0.5 * cell.u0 + 0.5 * cell.u1
        geometries = (
            (cell.u0, middle, cell.theta0, cell.theta1),
            (middle, cell.u1, cell.theta0, cell.theta1),
        )
    else:
        middle = 0.5 * cell.theta0 + 0.5 * cell.theta1
        geometries = (
            (cell.u0, cell.u1, cell.theta0, middle),
            (cell.u0, cell.u1, middle, cell.theta1),
        )
    return tuple(
        Cell(
            cell.domain,
            u0,
            u1,
            theta0,
            theta1,
            0.5 * cell.area_fraction,
            cell.continuation_depth + 1,
            cell.inherited_depth,
            cell.source,
        )
        for u0, u1, theta0, theta1 in geometries
    )  # type: ignore[return-value]


def unresolved_record(
    cell: Cell,
    result: dict[str, Any],
    reason: str,
) -> dict[str, Any]:
    q0, q1 = cell.q_interval()
    best = result["best_attempt"]
    record: dict[str, Any] = {
        "domain": cell.domain,
        "q0": q0,
        "q1": q1,
        "theta0": cell.theta0,
        "theta1": cell.theta1,
        "area_fraction_within_domain": cell.area_fraction,
        "continuation_depth": cell.continuation_depth,
        "inherited_depth": cell.inherited_depth,
        "source": cell.source,
        "stop_reason": reason,
        "best_enclosure": best.get("enclosure"),
        "best_limiting_chart": best["chart"],
        "best_coordinate_pivot_rho": best.get("coordinate_pivot_rho"),
        "best_coordinate_pivot_margin_to_0p90": best.get(
            "coordinate_pivot_margin_to_0p90"
        ),
        "best_pivot_rho": best.get("pivot_rho"),
        "best_pivot_margin_to_0p90": best.get("pivot_margin_to_0p90"),
        "best_schur_rho": best.get("schur_rho"),
        "best_schur_margin_to_frozen_ceiling": best.get(
            "schur_margin_to_frozen_ceiling"
        ),
        "best_joint_normalized_score": best.get("score"),
    }
    if cell.domain == "bridge":
        record["s0"] = cell.u0
        record["s1"] = cell.u1
    return record


def envelope(records: list[dict[str, Any]]) -> dict[str, Any] | None:
    if not records:
        return None
    pivot_rhos = [
        float(entry["best_pivot_rho"])
        for entry in records
        if entry["best_pivot_rho"] is not None
    ]
    schur_rhos = [
        float(entry["best_schur_rho"])
        for entry in records
        if entry["best_schur_rho"] is not None
    ]
    scores = [
        float(entry["best_joint_normalized_score"])
        for entry in records
        if entry["best_joint_normalized_score"] is not None
    ]
    return {
        "q_min": min(float(entry["q0"]) for entry in records),
        "q_max": max(float(entry["q1"]) for entry in records),
        "theta_min": min(float(entry["theta0"]) for entry in records),
        "theta_max": max(float(entry["theta1"]) for entry in records),
        "best_pivot_rho_min": min(pivot_rhos) if pivot_rhos else None,
        "best_pivot_rho_max": max(pivot_rhos) if pivot_rhos else None,
        "best_schur_rho_min": min(schur_rhos) if schur_rhos else None,
        "best_schur_rho_max": max(schur_rhos) if schur_rhos else None,
        "best_joint_normalized_score_min": min(scores) if scores else None,
        "best_joint_normalized_score_max": max(scores) if scores else None,
    }


def continue_cells(
    cells: list[Cell],
    configuration: dict[str, Any],
    *,
    max_depth: int,
    max_boxes: int,
    progress_every: int,
    workers: int,
    batch_factor: int,
) -> dict[str, Any]:
    if max_boxes < len(cells):
        raise ValueError(
            f"max-boxes={max_boxes} must be at least the {len(cells)} input cells"
        )
    queue: list[tuple[float, int, Cell]] = []
    serial = 0
    for cell in cells:
        heapq.heappush(queue, (-cell.area_fraction, serial, cell))
        serial += 1

    started = time.perf_counter()
    evaluated = 0
    accepted: dict[str, dict[str, int]] = {"compact": {}, "bridge": {}}
    accepted_enclosures: dict[str, int] = {}
    accepted_area = {"compact": 0.0, "bridge": 0.0}
    accepted_leaves = {"compact": 0, "bridge": 0}
    maximum_pivot_rho: dict[str, float] = {}
    maximum_coordinate_pivot_rho: dict[str, float] = {}
    maximum_schur_rho: dict[str, float] = {}
    unresolved: list[dict[str, Any]] = []

    executor = (
        ProcessPoolExecutor(
            max_workers=workers,
            initializer=initialize_worker,
        )
        if workers > 1
        else None
    )
    try:
        while queue:
            batch_size = min(len(queue), max(1, workers * batch_factor))
            batch: list[Cell] = []
            for _ in range(batch_size):
                _, _, cell = heapq.heappop(queue)
                batch.append(cell)
            if executor is None:
                results = [certify_cell(cell, configuration) for cell in batch]
            else:
                results = list(executor.map(worker_certify, batch, chunksize=1))

            for batch_index, (cell, result) in enumerate(zip(batch, results)):
                evaluated += 1
                if result["certified"]:
                    domain = cell.domain
                    chart = result["chart"]
                    accepted_area[domain] += cell.area_fraction
                    accepted_leaves[domain] += 1
                    accepted[domain][chart] = accepted[domain].get(chart, 0) + 1
                    enclosure_name = result["enclosure"]
                    accepted_enclosures[enclosure_name] = (
                        accepted_enclosures.get(enclosure_name, 0) + 1
                    )
                    maximum_pivot_rho[chart] = max(
                        maximum_pivot_rho.get(chart, 0.0),
                        float(result["pivot_rho"]),
                    )
                    maximum_coordinate_pivot_rho[enclosure_name] = max(
                        maximum_coordinate_pivot_rho.get(enclosure_name, 0.0),
                        float(result["coordinate_pivot_rho"]),
                    )
                    maximum_schur_rho[chart] = max(
                        maximum_schur_rho.get(chart, 0.0),
                        float(result["schur_rho"]),
                    )
                else:
                    # Preserve the invariant that every final residual cell
                    # has itself been evaluated.  The not-yet-accounted part
                    # of this completed batch is included in the budget test.
                    batch_remaining = len(batch) - batch_index - 1
                    safe_to_split = (
                        evaluated + len(queue) + batch_remaining + 2
                        <= max_boxes
                    )
                    if cell.continuation_depth >= max_depth:
                        unresolved.append(
                            unresolved_record(cell, result, "max_depth")
                        )
                    elif not safe_to_split:
                        unresolved.append(
                            unresolved_record(
                                cell,
                                result,
                                "evaluation_budget_no_safe_split",
                            )
                        )
                    else:
                        left, right = split_cell(cell)
                        for child in (left, right):
                            heapq.heappush(
                                queue, (-child.area_fraction, serial, child)
                            )
                            serial += 1

            if progress_every and (
                evaluated // progress_every
                != (evaluated - len(batch)) // progress_every
            ):
                print(
                    f"progress evaluated={evaluated} queue={len(queue)} "
                    f"accepted_compact={accepted_leaves['compact']} "
                    f"accepted_bridge={accepted_leaves['bridge']} "
                    f"unresolved={len(unresolved)} elapsed_s={time.perf_counter()-started:.1f}",
                    flush=True,
                )
    finally:
        if executor is not None:
            executor.shutdown(wait=True, cancel_futures=False)

    unresolved_by_domain = {
        domain: [entry for entry in unresolved if entry["domain"] == domain]
        for domain in ("compact", "bridge")
    }
    unresolved_area = {
        domain: sum(
            float(entry["area_fraction_within_domain"])
            for entry in unresolved_by_domain[domain]
        )
        for domain in ("compact", "bridge")
    }
    return {
        "evaluated_cells": evaluated,
        "max_boxes": max_boxes,
        "maximum_continuation_depth": max_depth,
        "workers": workers,
        "batch_factor": batch_factor,
        "accepted_leaf_cells": accepted_leaves,
        "accepted_area_fraction_within_domain": accepted_area,
        "accepted_by_chart": accepted,
        "accepted_by_enclosure": accepted_enclosures,
        "maximum_accepted_pivot_rho_by_chart": maximum_pivot_rho,
        "maximum_accepted_coordinate_pivot_rho_by_enclosure": (
            maximum_coordinate_pivot_rho
        ),
        "maximum_accepted_schur_rho_by_chart": maximum_schur_rho,
        "remaining_unresolved_cells": {
            domain: len(unresolved_by_domain[domain])
            for domain in ("compact", "bridge")
        },
        "remaining_unresolved_area_fraction_within_domain": unresolved_area,
        "remaining_envelope": {
            domain: envelope(unresolved_by_domain[domain])
            for domain in ("compact", "bridge")
        },
        "elapsed_seconds": time.perf_counter() - started,
        "unresolved_cells": unresolved,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--max-depth", type=int, default=10)
    parser.add_argument("--max-boxes", type=int, default=100000)
    parser.add_argument("--progress-every", type=int, default=1000)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--batch-factor", type=int, default=4)
    parser.add_argument("--output", type=Path, default=OUTPUT_PATH)
    parser.add_argument("--summary-only", action="store_true")
    arguments = parser.parse_args()
    if arguments.workers < 1 or arguments.batch_factor < 1:
        raise ValueError("workers and batch-factor must be positive")

    core.iv.dps = 50
    two_chart.interval.iv.dps = 50
    neutral = load_module("gate761b_compact_schur_neutral", NEUTRAL_PATH)
    parent = load_module("gate761b_compact_schur_parent", PARENT_PATH)
    with CARD_PATH.open("r", encoding="utf-8") as handle:
        card = json.load(handle)
    configuration = neutral.load_configuration(card, parent)
    core.corrected_local_ledger(neutral)
    validation = core.validate_formula(neutral, parent, configuration)
    if not validation["pass"]:
        raise AssertionError(json.dumps(validation, indent=2))

    low_q = load_json(LOW_Q_PATH)
    compact = load_json(COMPACT_PATH)
    bridge = load_json(BRIDGE_PATH)
    ultraviolet = load_json(UV_PATH)
    if not bool(low_q["scope"]["full_0_lt_q_lt_0p03_all_theta"]):
        raise AssertionError("the full low-q punctured theorem is required")
    if compact["certificate"]["domain"]["q"] != [0.03, 8.0]:
        raise AssertionError("unexpected compact input domain")
    if bridge["domain"]["q"] != [8.0, 11.0]:
        raise AssertionError("unexpected bridge input domain")
    if not bool(ultraviolet["certificate"]["complete"]):
        raise AssertionError("the q>=11 theorem must be complete")

    cells = initial_cells(compact, bridge)
    continuation = continue_cells(
        cells,
        configuration,
        max_depth=arguments.max_depth,
        max_boxes=arguments.max_boxes,
        progress_every=arguments.progress_every,
        workers=arguments.workers,
        batch_factor=arguments.batch_factor,
    )

    compact_prior = float(
        compact["certificate"]["partition"]["combined_certified_area_fraction"]
    )
    bridge_prior = float(bridge["partition"]["certified_area_fraction"])
    compact_combined = compact_prior + float(
        continuation["accepted_area_fraction_within_domain"]["compact"]
    )
    bridge_combined = bridge_prior + float(
        continuation["accepted_area_fraction_within_domain"]["bridge"]
    )
    compact_remaining = float(
        continuation["remaining_unresolved_area_fraction_within_domain"]["compact"]
    )
    bridge_remaining = float(
        continuation["remaining_unresolved_area_fraction_within_domain"]["bridge"]
    )
    compact_complete = bool(
        continuation["remaining_unresolved_cells"]["compact"] == 0
        and compact_combined >= 1.0 - 1.0e-12
    )
    bridge_complete = bool(
        continuation["remaining_unresolved_cells"]["bridge"] == 0
        and bridge_combined >= 1.0 - 1.0e-12
    )
    full_complete = compact_complete and bridge_complete

    payload = {
        "result": (
            "CERTIFIED-FULL-NEUTRAL-EUCLIDEAN-MAGNITUDE-ZERO-EXCLUSION"
            if full_complete
            else "PARTIAL-NEUTRAL-COMPACT-COMPLEMENT-SCHUR-CERTIFICATE"
        ),
        "freeze": {
            "card_changes": 0,
            "threshold_changes": 0,
            "coefficient_tuning": 0,
            "canonical_edits": 0,
        },
        "method": {
            "matrix": (
                "exact rescaled D/N response 24x24 neutral blocks, linked to "
                "the native block by the frozen determinant identities"
            ),
            "primary_chart": "physical-index heavy/light 18+6 Schur split",
            "fallback_charts": [
                "deterministic complete-pivot 18+6",
                "deterministic complete-pivot 12+12",
                "deterministic complete-pivot 6+18",
            ],
            "pivot_solve_ceiling": 0.90,
            "schur_rump_ceiling": core.RUMP_CEILING,
            "midpoint_role": "coordinate-chart selection only",
            "dependency_control": (
                "exact rescaled D/N response charts with pre- and post-solve "
                "first-derivative mean-value Taylor enclosure"
            ),
            "proof": "outward interval enclosure on every accepted full cell",
            "sampling_used_as_proof": False,
        },
        "domains": {
            "low_q_punctured": {
                "q": [0.0, 0.03],
                "theta": [0.0, math.pi],
                "complete_from_input": True,
            },
            "compact": {
                "q": [0.03, 8.0],
                "theta": [0.0, math.pi],
                "prior_certified_area_fraction": compact_prior,
                "continuation_certified_area_fraction": continuation[
                    "accepted_area_fraction_within_domain"
                ]["compact"],
                "combined_certified_area_fraction": compact_combined,
                "remaining_unresolved_area_fraction": compact_remaining,
                "area_balance_residual": abs(
                    compact_combined + compact_remaining - 1.0
                ),
                "complete": compact_complete,
            },
            "bridge": {
                "q": [8.0, 11.0],
                "s": [1.0 / 11.0, 1.0 / 8.0],
                "theta": [0.0, math.pi],
                "prior_certified_area_fraction": bridge_prior,
                "continuation_certified_area_fraction": continuation[
                    "accepted_area_fraction_within_domain"
                ]["bridge"],
                "combined_certified_area_fraction": bridge_combined,
                "remaining_unresolved_area_fraction": bridge_remaining,
                "area_balance_residual": abs(
                    bridge_combined + bridge_remaining - 1.0
                ),
                "complete": bridge_complete,
            },
            "ultraviolet": {
                "q": [11.0, "infinity"],
                "theta": [0.0, math.pi],
                "complete_from_input": True,
            },
        },
        "continuation": continuation,
        "formula_validation": validation,
        "theorems": {
            "full_q_nonnegative_except_origin_zero_free": full_complete,
            "compact_0p03_to_8_zero_free": compact_complete,
            "bridge_8_to_11_zero_free": bridge_complete,
            "q_at_least_11_zero_free": True,
            "eta_or_pfaffian_orientation": False,
            "minkowski_poles_or_residues": False,
            "gate_761_reentry_licensed": False,
        },
        "hashes": {
            path.name: sha256(path)
            for path in (
                LOW_Q_PATH,
                COMPACT_PATH,
                BRIDGE_PATH,
                UV_PATH,
                CORE_PATH,
                NEUTRAL_PATH,
                PARENT_PATH,
                CARD_PATH,
                TWO_CHART_PATH,
                Path(__file__).resolve(),
            )
        },
    }
    rendered = json.dumps(payload, indent=2, sort_keys=True, allow_nan=False)
    arguments.output.write_text(rendered + "\n", encoding="utf-8")
    summary = {
        "result": payload["result"],
        "domains": payload["domains"],
        "continuation": {
            key: value
            for key, value in continuation.items()
            if key != "unresolved_cells"
        },
        "hashes": payload["hashes"],
    }
    print(
        json.dumps(
            summary if arguments.summary_only else payload,
            indent=2,
            sort_keys=True,
            allow_nan=False,
        )
    )
    if not full_complete:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
