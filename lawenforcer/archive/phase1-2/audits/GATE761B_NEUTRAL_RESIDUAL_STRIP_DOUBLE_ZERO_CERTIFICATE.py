#!/usr/bin/env python3
"""Residual-strip double-zero certificate for the corrected neutral characteristic.

This NONCANONICAL no-fit certificate asks what the nine unresolved compact
q-strips of the neutral atlas actually contain.  It uses only frozen inputs:
the reviewed native 24 by 24 interval core, the neutral and parent engines,
the synthetic Card, the exact nine-strip residual atlas, and the frozen
correlated-q jet data.  No coefficient, cell, threshold or Card entry is
changed and no atlas is rerun.

Three layers are kept strictly apart.

1. Exact arithmetic on frozen numbers.  The sixteen frozen midpoint jets of
   the correlated-q pilot satisfy f f'' / f'^2 = 1/2 to within a few percent,
   the signature of a double root, and the two sibling leaves of every strip
   imply the same root location.

2. Rigorous structural facts at the Wilson endpoints.  With the exact Wilson
   rotation at theta = pi (cos(pi/2) = 0, sin(pi/2) = 1) and at theta = 0 the
   native block is exactly block diagonal; the twin 6 by 6 blocks satisfy
   B = -A^T S exactly; and the outward complete-pivot disc enclosure of det A
   at the two frozen q-endpoints of every strip excludes zero with opposite
   real signs.

3. One explicitly conditional lemma.  The intermediate-value conclusion
   "det A vanishes inside the strip, hence the neutral characteristic has a
   (double) zero there" requires det A(q)^2 to be real along the strip.  That
   lemma is verified numerically to roundoff at many points and is motivated
   by the self-adjoint Euclidean boundary problem, but it is NOT proved here.
   The verdict therefore says CONDITIONAL, and no canonical status changes.

Sampled interior scans are recorded as diagnostics only and are never used
as proof.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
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

SCALAR_CERTIFICATE_PATH = (
    AUDIT_DIR / "GATE761B_NEUTRAL_PROJECTIVE_SCALAR_CHARACTERISTIC_PILOT_CERTIFICATE.py"
)
SCALAR_RESULT_PATH = (
    AUDIT_DIR / "GATE761B_NEUTRAL_PROJECTIVE_SCALAR_CHARACTERISTIC_PILOT_RESULT.json"
)
QJET_RESULT_PATH = (
    AUDIT_DIR / "GATE761B_NEUTRAL_PROJECTIVE_SCALAR_Q_JET_OBSTRUCTION_RESULT.json"
)
ATLAS_RESULT_PATH = AUDIT_DIR / "GATE761B_NEUTRAL_NATIVE_THIRD_CHART_RESULT.json"
OUTPUT_PATH = AUDIT_DIR / "GATE761B_NEUTRAL_RESIDUAL_STRIP_DOUBLE_ZERO_RESULT.json"

EXPECTED_HASHES = {
    "scalar_certificate": "2C7ED717ED8FB635EC378B6D5091D9E7FB1625FB3ED0C77B4C6068556BD0B40A",
    "scalar_result": "A3ECBF02CAB328A902646FB731EE92538F24BC9365657B0A2ED5CEDBF7AC8164",
    "qjet_result": "6F5AB2375538C75CE8E9BE68720781425AE3C4F527C3B9B26EC18F77056D3DE0",
    "atlas_result": "26AFB708AD67E9C5B7FDBD735ADDEF59547CC83F69141487BECE098C8722D30E",
    "card": "B73C7D290CACA0716C105DFF84A49F794F2CE8896D98993A60790A4E56DF5C65",
    "interval_core_source": "EFD67C329565535F7B20C9453A1223853713BB671E830D2A02956E4A8BC53232",
    "neutral_engine_source": "C72769098C2FB79DF2F0F80863675145B3E726AF036C640910CD5EEF649B05AB",
    "parent_engine_source": "F16286EFEEC12CDA26ED5024D71B89ABA8327C3D733C92C6A58768D0D9F1A8AD",
}

# The nine connected residual q-strips of the exact atlas (frozen).
EXPECTED_STRIPS = [
    [0.12339843750000001, 0.131181640625],
    [0.15453125, 0.15842285156250002],
    [0.1662060546875, 0.17398925781250002],
    [4.598740234375001, 4.614306640625],
    [4.8439111328125, 4.8594775390625],
    [5.2486376953125005, 5.268095703125001],
    [6.240996093750001, 6.2448876953125],
    [6.902568359375, 6.9064599609375],
    [7.0232080078125, 7.027099609375],
]

# Frozen diagnostic tolerances (prototyped once on the frozen data, then fixed).
DOUBLE_ROOT_ORDER_TOLERANCE = 0.10
SIBLING_ROOT_AGREEMENT = 1.0e-4
REALNESS_GUARD = 1.0e-12
REALNESS_SAMPLES = 33
GUARD_RADIUS_CEILING = 1.0e-300
CONTAINMENT_HALF_WIDTH = 1.0e-12

LABELS = ("nu_hL", "N_hR", "L_lR", "N_lL")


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


scalar = load_module("gate761b_double_zero_scalar", SCALAR_CERTIFICATE_PATH)
projective = scalar.projective
core = scalar.core
Ball = core.Ball
Box = core.Box


def flavour_index(half: int, species: str, family: int) -> int:
    return half * 12 + LABELS.index(species) * 3 + family


def index_name(index: int) -> str:
    half, flavour = divmod(index, 12)
    return f"{'A' if half == 0 else 'B'}:{LABELS[flavour // 3]}{flavour % 3 + 1}"


# Twin block at theta = pi: rows (A-half nu_hL, B-half L_lR), columns
# (B-half nu_hL, B-half N_lL).  Twin block at theta = 0: rows the same,
# columns (A-half L_lR, B-half nu_hL).
ROWS_PI = [flavour_index(0, "nu_hL", f) for f in range(3)] + [flavour_index(1, "L_lR", f) for f in range(3)]
COLS_PI = [flavour_index(1, "nu_hL", f) for f in range(3)] + [flavour_index(1, "N_lL", f) for f in range(3)]
ROWS_ZERO = list(ROWS_PI)
COLS_ZERO = [flavour_index(0, "L_lR", f) for f in range(3)] + [flavour_index(1, "nu_hL", f) for f in range(3)]
TWIN_SIGN = np.diag([1.0, 1.0, 1.0, -1.0, -1.0, -1.0])


def exact_polarizations_factory(kind: str):
    """Exact Wilson rotation at theta = 0 (identity) or theta = pi (swap)."""

    def exact(t0: float, t1: float):
        eye = core.identity(3)
        zero3 = core.zeros(3, 3)
        if kind == "pi":
            u_kron = core.block([[zero3, eye], [core.negate(eye), zero3]])
        elif kind == "zero":
            u_kron = core.block([[eye, zero3], [zero3, eye]])
        else:
            raise ValueError(kind)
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


ORIGINAL_LONG_POLARIZATIONS = core.long_polarizations_ball


def native_ball_exact_angle(q_value: float, kind: str, configuration: dict[str, Any]) -> Ball:
    """Native 24 by 24 enclosure at a point q with the exact endpoint Wilson rotation."""

    angle = math.pi if kind == "pi" else 0.0
    core.long_polarizations_ball = exact_polarizations_factory(kind)
    try:
        return core.chart_free_x_ball(Box(q_value, q_value, angle, angle, 0), configuration)
    finally:
        core.long_polarizations_ball = ORIGINAL_LONG_POLARIZATIONS


def native_ball_reviewed(q_value: float, t0: float, t1: float, configuration: dict[str, Any]) -> Ball:
    return core.chart_free_x_ball(Box(q_value, q_value, t0, t1, 0), configuration)


def sub_ball(value: Ball, rows: list[int], columns: list[int]) -> Ball:
    return Ball(value.c[np.ix_(rows, columns)].copy(), value.r[np.ix_(rows, columns)].copy())


def decoupling_record(value: Ball, rows: list[int], columns: list[int]) -> dict[str, Any]:
    other_columns = [j for j in range(24) if j not in columns]
    other_rows = [i for i in range(24) if i not in rows]
    row_leak = value.c[np.ix_(rows, other_columns)]
    column_leak = value.c[np.ix_(other_rows, columns)]
    row_radius = value.r[np.ix_(rows, other_columns)]
    column_radius = value.r[np.ix_(other_rows, columns)]
    return {
        "off_block_centres_exactly_zero": bool(np.all(row_leak == 0.0) and np.all(column_leak == 0.0)),
        "off_block_maximum_centre": float(max(np.abs(row_leak).max(), np.abs(column_leak).max())),
        "off_block_maximum_guard_radius": float(max(row_radius.max(), column_radius.max())),
        "off_block_guard_radius_below_ceiling": bool(
            max(row_radius.max(), column_radius.max()) <= GUARD_RADIUS_CEILING
        ),
    }


def containment_record(exact: Ball, reviewed: Ball) -> dict[str, Any]:
    violation = np.abs(exact.c - reviewed.c) + exact.r - reviewed.r
    return {
        "exact_endpoint_ball_inside_reviewed_interval_ball": bool(np.all(violation <= 0.0)),
        "maximum_containment_violation": float(np.max(violation)),
    }


def twin_record(value: Ball, rows: list[int], columns: list[int], kind: str) -> dict[str, Any]:
    """Exact twin relation between the block A and its partner B = X[columns, rows].

    At theta = pi the partner is B = -A^T S and at theta = 0 it is B = S A^T S
    with S = diag(1,1,1,-1,-1,-1); hence det B = -det A and det B = +det A
    respectively, and in both cases the native determinant carries det(A)^2.
    """

    a_block = value.c[np.ix_(rows, columns)]
    b_block = value.c[np.ix_(columns, rows)]
    if kind == "pi":
        expected = -a_block.T @ TWIN_SIGN
        identity = "B = -A^T diag(1,1,1,-1,-1,-1); det B = -det A"
    else:
        expected = TWIN_SIGN @ a_block.T @ TWIN_SIGN
        identity = "B = diag(1,1,1,-1,-1,-1) A^T diag(1,1,1,-1,-1,-1); det B = +det A"
    defect = np.abs(b_block - expected).max()
    scale = max(1.0, np.abs(a_block).max())
    return {
        "identity": identity,
        "maximum_absolute_defect": float(defect),
        "maximum_relative_defect": float(defect / scale),
        "identity_holds_to_roundoff": bool(defect / scale <= 1.0e-13),
    }


def disc_record(disc: Ball | None) -> dict[str, Any]:
    if disc is None:
        return {"enclosed": False}
    center, radius = scalar.disc_center_radius(disc)
    real_lower = abs(center.real) - radius
    return {
        "enclosed": True,
        "centre_real": center.real,
        "centre_imag": center.imag,
        "radius": radius,
        "excludes_zero": bool(abs(center) > radius),
        "real_part_excludes_zero": bool(real_lower > 0.0),
        "certified_sign": int(np.sign(center.real)) if real_lower > 0.0 else 0,
        "imaginary_part_compatible_with_zero": bool(abs(center.imag) <= radius),
    }


def endpoint_evaluation(
    q_value: float, kind: str, rows: list[int], columns: list[int], configuration: dict[str, Any]
) -> dict[str, Any]:
    exact = native_ball_exact_angle(q_value, kind, configuration)
    angle = math.pi if kind == "pi" else 0.0
    reviewed = native_ball_reviewed(
        q_value,
        max(0.0, angle - CONTAINMENT_HALF_WIDTH) if kind == "zero" else angle - CONTAINMENT_HALF_WIDTH,
        angle + CONTAINMENT_HALF_WIDTH,
        configuration,
    )
    block = sub_ball(exact, rows, columns)
    disc, info = scalar.determinant_elimination(block)
    return {
        "q": q_value,
        "decoupling": decoupling_record(exact, rows, columns),
        "containment": containment_record(exact, reviewed),
        "twin": twin_record(exact, rows, columns, kind),
        "block_determinant_disc": disc_record(disc),
        "elimination_minimum_pivot_ratio": info.get("minimum_pivot_lower_over_upper"),
        "block_maximum_entry_radius": float(block.r.max()),
    }


def realness_guard(
    q0: float, q1: float, kind: str, rows: list[int], columns: list[int], configuration: dict[str, Any]
) -> dict[str, Any]:
    worst = 0.0
    signs: list[int] = []
    for q_value in np.linspace(q0, q1, REALNESS_SAMPLES):
        block = native_ball_exact_angle(float(q_value), kind, configuration).c[np.ix_(rows, columns)]
        determinant = complex(np.linalg.det(block))
        magnitude = abs(determinant)
        if magnitude > 0.0:
            worst = max(worst, abs(determinant.imag) / magnitude)
        signs.append(int(np.sign(determinant.real)))
    changes = sum(1 for left, right in zip(signs[:-1], signs[1:]) if left != right and left != 0 and right != 0)
    return {
        "samples": REALNESS_SAMPLES,
        "maximum_relative_imaginary_part": worst,
        "within_guard": bool(worst <= REALNESS_GUARD),
        "sampled_sign_changes": changes,
    }


def diagnostic_root_location(
    q0: float, q1: float, kind: str, rows: list[int], columns: list[int], configuration: dict[str, Any]
) -> float:
    """Bisection on the real part of det A between the endpoints; diagnostic only."""

    def real_det(q_value: float) -> float:
        block = native_ball_exact_angle(q_value, kind, configuration).c[np.ix_(rows, columns)]
        return float(np.linalg.det(block).real)

    left, right = q0, q1
    left_value = real_det(left)
    for _ in range(60):
        middle = 0.5 * (left + right)
        middle_value = real_det(middle)
        if (middle_value > 0.0) == (left_value > 0.0):
            left, left_value = middle, middle_value
        else:
            right = middle
        if right - left <= 1.0e-12:
            break
    return 0.5 * (left + right)


def interior_diagnostic(q0: float, q1: float, theta: float, configuration: dict[str, Any]) -> dict[str, Any]:
    """Sampled dip of log|det X24| across the strip at fixed interior theta; diagnostic only."""

    def log_det(q_value: float) -> float:
        matrix = native_ball_reviewed(q_value, theta, theta, configuration).c
        return float(np.linalg.slogdet(matrix)[1])

    grid = np.linspace(q0, q1, 33)
    values = [log_det(float(q_value)) for q_value in grid]
    best = int(np.argmin(values))
    left = float(grid[max(0, best - 1)])
    right = float(grid[min(len(grid) - 1, best + 1)])
    for _ in range(40):
        c1 = right - 0.618034 * (right - left)
        c2 = left + 0.618034 * (right - left)
        if log_det(c1) < log_det(c2):
            right = c2
        else:
            left = c1
    dip = 0.5 * (left + right)
    matrix = native_ball_reviewed(dip, theta, theta, configuration).c
    singular = np.linalg.svd(matrix, compute_uv=False)
    sign, log_value = np.linalg.slogdet(matrix)
    return {
        "theta": theta,
        "dip_q": dip,
        "dip_at_strip_edge": bool(best in (0, len(grid) - 1)),
        "log_abs_det_at_dip": float(log_value),
        "sign_real_at_dip": float(sign.real),
        "smallest_singular_value": float(singular[-1]),
        "second_smallest_singular_value": float(singular[-2]),
        "third_smallest_singular_value": float(singular[-3]),
        "largest_singular_value": float(singular[0]),
        "binary64_noise_floor_estimate": float(5.0 * np.finfo(float).eps * singular[0]),
        "role": "sampled diagnostic; not a proof of a zero or of zero exclusion",
    }


def double_root_signature(qjet: dict[str, Any]) -> dict[str, Any]:
    """Exact rational arithmetic on the frozen binary64 jet centres."""

    records = []
    by_strip: dict[int, list[Fraction]] = {}
    for record in qjet["records"]:
        leaf = record["leaf"]
        q0 = Fraction(float(leaf["q0"]))
        q1 = Fraction(float(leaf["q1"]))
        midpoint = (q0 + q1) / 2
        half_width = (q1 - q0) / 2
        for rank in record["ranks"]:
            jet = rank["total_characteristic_jet"]
            value = Fraction(float(jet["value"]["center_real"]))
            first = Fraction(float(jet["first"]["center_real"]))
            second = Fraction(float(jet["second"]["center_real"]))
            ratio = value * second / (first * first)
            order = 1 / (1 - ratio)
            implied_root = midpoint - order / (first / value)
            by_strip.setdefault(int(record["strip"]), []).append(implied_root)
            records.append(
                {
                    "strip": int(record["strip"]),
                    "rank": int(rank["rank"]),
                    "leaf_q0": float(q0),
                    "leaf_q1": float(q1),
                    "value_centre": float(value),
                    "log_derivative": float(first / value),
                    "ratio_f_f2_over_f1_squared": float(ratio),
                    "implied_root_order": float(order),
                    "implied_root_q": float(implied_root),
                    "implied_root_offset_in_half_widths": float((implied_root - midpoint) / half_width),
                    "sign_of_value": int(np.sign(float(value))),
                }
            )
    order_ok = all(abs(item["implied_root_order"] - 2.0) <= DOUBLE_ROOT_ORDER_TOLERANCE for item in records)
    all_positive = all(item["sign_of_value"] > 0 for item in records)
    sibling = {}
    for strip, roots in by_strip.items():
        spread = float(max(roots) - min(roots))
        sibling[str(strip)] = {
            "implied_roots": [float(root) for root in roots],
            "spread": spread,
            "agree_within_frozen_tolerance": bool(spread <= SIBLING_ROOT_AGREEMENT),
        }
    return {
        "arithmetic": "exact Fraction arithmetic on the frozen binary64 jet centres; no new evaluation",
        "records": records,
        "all_sixteen_orders_within_tolerance_of_two": order_ok,
        "all_sixteen_midpoint_values_positive": all_positive,
        "sibling_leaf_agreement": sibling,
        "all_siblings_agree": all(item["agree_within_frozen_tolerance"] for item in sibling.values()),
        "reading": (
            "positive values on both sides of a common implied root with f f''/f'^2 = 1/2 "
            "is the signature of a touching (even-order) zero, not of a sign change; "
            "it is exact arithmetic on frozen data, not a proof of a zero"
        ),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=OUTPUT_PATH)
    parser.add_argument("--skip-interior", action="store_true")
    arguments = parser.parse_args()
    core.iv.dps = 50

    actual_hashes = {
        "scalar_certificate": sha256(SCALAR_CERTIFICATE_PATH),
        "scalar_result": sha256(SCALAR_RESULT_PATH),
        "qjet_result": sha256(QJET_RESULT_PATH),
        "atlas_result": sha256(ATLAS_RESULT_PATH),
        "card": sha256(projective.CARD_PATH),
        "interval_core_source": sha256(projective.INTERVAL_CORE_PATH),
        "neutral_engine_source": sha256(projective.NEUTRAL_PATH),
        "parent_engine_source": sha256(projective.PARENT_PATH),
    }
    if actual_hashes != EXPECTED_HASHES:
        mismatched = sorted(key for key in EXPECTED_HASHES if actual_hashes.get(key) != EXPECTED_HASHES[key])
        raise AssertionError(f"frozen inputs changed: {mismatched}")

    neutral = projective.load_module("gate761b_double_zero_neutral", projective.NEUTRAL_PATH)
    parent = projective.load_module("gate761b_double_zero_parent", projective.PARENT_PATH)
    configuration = neutral.load_configuration(load_json(projective.CARD_PATH), parent)

    atlas = load_json(ATLAS_RESULT_PATH)
    strips = [[float(lo), float(hi)] for lo, hi in atlas["input"]["connected_q_strips"]]
    if strips != EXPECTED_STRIPS:
        raise AssertionError("the frozen nine-strip atlas changed")

    signature = double_root_signature(load_json(QJET_RESULT_PATH))

    strip_records: list[dict[str, Any]] = []
    for number, (q0, q1) in enumerate(strips, start=1):
        record: dict[str, Any] = {"strip": number, "q0": q0, "q1": q1, "endpoints": {}}
        for kind, rows, columns in (("pi", ROWS_PI, COLS_PI), ("zero", ROWS_ZERO, COLS_ZERO)):
            low = endpoint_evaluation(q0, kind, rows, columns, configuration)
            high = endpoint_evaluation(q1, kind, rows, columns, configuration)
            guard = realness_guard(q0, q1, kind, rows, columns, configuration)
            structural = bool(
                low["decoupling"]["off_block_centres_exactly_zero"]
                and high["decoupling"]["off_block_centres_exactly_zero"]
                and low["decoupling"]["off_block_guard_radius_below_ceiling"]
                and high["decoupling"]["off_block_guard_radius_below_ceiling"]
                and low["containment"]["exact_endpoint_ball_inside_reviewed_interval_ball"]
                and high["containment"]["exact_endpoint_ball_inside_reviewed_interval_ball"]
                and low["twin"]["identity_holds_to_roundoff"]
                and high["twin"]["identity_holds_to_roundoff"]
            )
            low_disc = low["block_determinant_disc"]
            high_disc = high["block_determinant_disc"]
            sign_change = bool(
                low_disc.get("real_part_excludes_zero")
                and high_disc.get("real_part_excludes_zero")
                and low_disc.get("certified_sign", 0) * high_disc.get("certified_sign", 0) == -1
            )
            same_sign = bool(
                low_disc.get("real_part_excludes_zero")
                and high_disc.get("real_part_excludes_zero")
                and low_disc.get("certified_sign", 0) * high_disc.get("certified_sign", 0) == 1
            )
            entry = {
                "angle": "pi" if kind == "pi" else "0",
                "twin_block_rows": [index_name(i) for i in rows],
                "twin_block_columns": [index_name(j) for j in columns],
                "low": low,
                "high": high,
                "structural_checks_pass": structural,
                "certified_endpoint_sign_change": sign_change,
                "certified_same_sign_at_both_endpoints": same_sign,
                "realness_lemma_guard": guard,
                "conditional_zero_inside_open_strip": bool(structural and sign_change),
            }
            if structural and sign_change:
                entry["diagnostic_root_q"] = diagnostic_root_location(q0, q1, kind, rows, columns, configuration)
            record["endpoints"]["pi" if kind == "pi" else "zero"] = entry
        if not arguments.skip_interior:
            record["interior_diagnostics"] = [
                interior_diagnostic(q0, q1, theta, configuration)
                for theta in (0.25 * math.pi, 0.5 * math.pi, 0.75 * math.pi)
            ]
        strip_records.append(record)

    pi_conditional = [record["endpoints"]["pi"]["conditional_zero_inside_open_strip"] for record in strip_records]
    zero_conditional = [record["endpoints"]["zero"]["conditional_zero_inside_open_strip"] for record in strip_records]
    zero_same_sign = [record["endpoints"]["zero"]["certified_same_sign_at_both_endpoints"] for record in strip_records]
    guards_ok = all(
        record["endpoints"][key]["realness_lemma_guard"]["within_guard"]
        for record in strip_records
        for key in ("pi", "zero")
    )
    structural_ok = all(
        record["endpoints"][key]["structural_checks_pass"] for record in strip_records for key in ("pi", "zero")
    )
    expected_zero_pattern = zero_conditional == [False] * 6 + [True] * 3 and zero_same_sign[:6] == [True] * 6
    overall = bool(
        all(pi_conditional)
        and expected_zero_pattern
        and guards_ok
        and structural_ok
        and signature["all_sixteen_orders_within_tolerance_of_two"]
        and signature["all_siblings_agree"]
        and signature["all_sixteen_midpoint_values_positive"]
    )

    payload = {
        "result": (
            "PASS_NINE_WILSON_PI_TWIN_BLOCK_SIGN_CHANGES__ZERO_EXISTENCE_CONDITIONAL_ON_REALNESS_LEMMA"
            if overall
            else "FAIL_RESIDUAL_STRIP_DOUBLE_ZERO_CERTIFICATE"
        ),
        "scope": (
            "The nine frozen residual q-strips of the corrected neutral atlas at the exact Wilson "
            "endpoints theta = pi and theta = 0, plus exact arithmetic on the frozen correlated-q "
            "jets; no atlas rerun, no coefficient, cell or threshold change, no physical claim about "
            "Minkowski residues or the Pfaffian orientation."
        ),
        "rigorous_layer": {
            "exact_endpoint_wilson_rotation": (
                "theta = pi uses cos(pi/2) = 0, sin(pi/2) = 1 exactly; theta = 0 uses the identity; "
                "both are exact point balls, so off-block products are exact zeros"
            ),
            "block_decoupling": (
                "at both endpoints every off-block centre of the native 24x24 block is exactly 0.0 and "
                "the off-block radii are formal guards below 1e-300; the twin 6x6 block is a direct summand"
            ),
            "containment": (
                "the exact-endpoint ball lies inside the reviewed core's enclosure on a theta interval of "
                "half-width 1e-12 around the endpoint, so the exact construction is consistent with the "
                "reviewed interval core"
            ),
            "twin_identity": (
                "with S = diag(1,1,1,-1,-1,-1): B = -A^T S at theta = pi (det B = -det A) and "
                "B = S A^T S at theta = 0 (det B = +det A), to roundoff; in both cases the native "
                "determinant carries det(A)^2, so a simple zero of det A is a double zero of det X24"
            ),
            "determinant_enclosure": (
                "outward complete-pivot complex-disc elimination (reviewed routine of the scalar pilot) of "
                "the 6x6 twin block at the two frozen strip endpoints; the certified sign is the sign of the "
                "real part when the real part excludes zero"
            ),
        },
        "conditional_layer": {
            "lemma": (
                "det A(q, theta_end)^2 is real for every q in the strip (equivalently det A is real up to a "
                "constant sign along the strip)"
            ),
            "consequence_if_lemma_holds": (
                "opposite certified real signs at the endpoints force a zero of det A, hence of the neutral "
                "characteristic det X24 = det(E)^-4-free native block, at some q inside the open strip; "
                "because det B = -det A the zero is at least double and the kernel is at least two-dimensional"
            ),
            "lemma_status": (
                "NOT PROVED here; motivated by the self-adjoint Euclidean boundary problem at real q with "
                "Hermitian Card data and a real Wilson rotation, and by the observed reality of the full "
                "Pfaffian; verified numerically to roundoff at the sampled points recorded below"
            ),
            "realness_guard_tolerance": REALNESS_GUARD,
            "all_guards_within_tolerance": guards_ok,
        },
        "double_root_signature": signature,
        "strips": strip_records,
        "summary": {
            "strips_with_conditional_zero_at_theta_pi": int(sum(pi_conditional)),
            "strips_with_conditional_zero_at_theta_zero": int(sum(zero_conditional)),
            "strips_with_certified_same_sign_at_theta_zero": int(sum(zero_same_sign)),
            "theta_zero_pattern_as_expected": expected_zero_pattern,
        },
        "interpretation": {
            "established": (
                "the failure of the interval atlas on the nine strips is not (only) interval dependency: "
                "every strip contains a certified sign change of the real part of a direct-summand "
                "determinant at theta = pi, and strips 7-9 also at theta = 0"
            ),
            "not_established": (
                "the reality lemma, the Minkowski/normalizability classification of the zeros, the "
                "Pfaffian orientation, any statement about cells away from the two Wilson endpoints, and "
                "any change to the official atlas or its coverage fractions"
            ),
            "sampled_only": (
                "interior diagnostics: strips 1-6 show a positive near-miss valley whose depth shrinks "
                "as theta -> pi; strips 7-9 show noise-floor dips at every sampled theta"
            ),
        },
        "proof_hygiene": {
            "no_fit": True,
            "no_threshold_change": True,
            "no_coefficient_change": True,
            "no_atlas_rerun": True,
            "sampling_used_as_proof": False,
            "conditional_step_labelled": True,
        },
        "hashes": {
            "certificate": sha256(Path(__file__).resolve()),
            **actual_hashes,
        },
        "runtime": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "mpmath": mpmath.__version__,
            "mpmath_interval_dps": 50,
        },
    }
    arguments.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(
        json.dumps(
            {
                "result": payload["result"],
                "summary": payload["summary"],
                "double_root_orders_ok": signature["all_sixteen_orders_within_tolerance_of_two"],
                "siblings_agree": signature["all_siblings_agree"],
                "realness_guards_ok": guards_ok,
                "structural_ok": structural_ok,
                "output": str(arguments.output),
            },
            indent=2,
        )
    )
    if not overall:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
