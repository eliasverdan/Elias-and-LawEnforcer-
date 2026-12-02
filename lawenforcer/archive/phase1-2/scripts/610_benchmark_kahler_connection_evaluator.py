#!/usr/bin/env python3
"""Gate 610: auxiliary cutoff metric and coefficient-line Chern evaluator.

This is a read-only console gate.  It consumes the exact Gate-607/608 atlas
and audits whether the preregistered global cutoff-blowup candidate, divisor
line, and surface-restricted numerical evaluator were actually completed.  It
hard-stops on the first unmet construction layer and always stops before a HYM
solve, conforming mesh, APS operator, or profile claim.
"""

from __future__ import annotations

import ast
import hashlib
import importlib.util
import json
import math
import re
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

sys.dont_write_bytecode = True

import numpy as np
import sympy as sp


ROOT = Path(__file__).resolve().parents[1]
NOTE = ROOT / "BENCHMARK_KAHLER_CONNECTION_EVALUATOR_GATE_v94.md"
GATE608_NOTE = ROOT / "TERMINAL_K3_ATLAS_EVALUATOR_GATE_v94.md"
GATE608_SCRIPT = ROOT / "scripts" / "608_terminal_k3_atlas_evaluator.py"
GATE607 = ROOT / "k3_realization_data" / "sc607_partial_e6_wilson"
MANIFEST = GATE607 / "manifest.json"
HASHES = GATE607 / "hashes.json"
ATLAS = GATE607 / "resolved_k3_atlas.json"
TRANSITIONS = GATE607 / "transition_cocycle_certificate.json"
LINES = GATE607 / "coefficient_lines.json"
NUMERICAL_STATUS = GATE607 / "numerical_realization_status.npz"

GATE608_NOTE_SHA256 = "0f62d67ff6cdbc0d6e54499b670bb10516b1d31cbd6028ec245f1d6c4f5fdb53"
GATE608_SCRIPT_SHA256 = "0ed5a22dd0f65da9466bbefb38f135ab6bff1eb2b842a992392c2dcc2596e3cc"

A_RADIUS = 1.0 / 8.0
B_RADIUS = 1.0 / 4.0
A2 = A_RADIUS * A_RADIUS
B2 = B_RADIUS * B_RADIUS
GROUP_ORDER = ("B1", "B2", "B3", "B4A", "B4D", "Bu", "Bd", "Bv")
EPSILON = {name: 2.0 ** (-(9 + index)) for index, name in enumerate(GROUP_ORDER)}
REFINEMENTS = (4, 16)
MAX_CANDIDATES = 1024

HERMITIAN_TOL = 2.0e-12
POSITIVITY_FLOOR = 1.0e-10
METRIC_GLUE_TOL = 5.0e-8
CURVATURE_GLUE_TOL = 5.0e-8
CONNECTION_GLUE_TOL = 2.0e-7
DENOMINATOR_FLOOR = 1.0e-11

NEW_COMPONENT = {
    "B1": "C7",
    "B2": "C3",
    "B3": "C2",
    "B4A": "C8",
    "B4D": "C1",
    "Bu": "C5",
    "Bd": "C4",
    "Bv": "C6",
}

CHECKS: list[tuple[str, str, bool, str]] = []


def check(tier: str, name: str, condition: Any, detail: str = "") -> bool:
    ok = bool(condition)
    CHECKS.append((tier, name, ok, detail))
    print(f"[{'PASS' if ok else 'FAIL'}] {tier}: {name}" + (f" -- {detail}" if detail else ""))
    return ok


def simplify_expr(expr: sp.Expr) -> sp.Expr:
    return sp.factor(sp.cancel(sp.together(expr)))


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def load_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def canonical_digest(payload: Any) -> str:
    encoded = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=False).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()


def inventory(directory: Path) -> tuple[tuple[str, int, str], ...]:
    return tuple(
        (path.name, path.stat().st_size, sha256(path))
        for path in sorted(directory.iterdir(), key=lambda item: item.name)
        if path.is_file()
    )


def static_read_only_guard() -> bool:
    tree = ast.parse(Path(__file__).read_text(encoding="utf-8"), filename=str(Path(__file__)))
    forbidden = {
        "write_bytes", "write_text", "unlink", "mkdir", "rmdir", "touch",
        "rename", "replace", "remove", "writestr", "save", "savez",
    }
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        if isinstance(node.func, ast.Attribute) and node.func.attr in forbidden:
            return False
        if isinstance(node.func, ast.Attribute) and node.func.attr == "open":
            mode = "r"
            if node.args and isinstance(node.args[0], ast.Constant):
                mode = str(node.args[0].value)
            for keyword in node.keywords:
                if keyword.arg == "mode" and isinstance(keyword.value, ast.Constant):
                    mode = str(keyword.value.value)
            if any(flag in mode for flag in ("w", "a", "x", "+")):
                return False
        if isinstance(node.func, ast.Name) and node.func.id == "open":
            mode: str | None = None
            if len(node.args) >= 2 and isinstance(node.args[1], ast.Constant):
                mode = str(node.args[1].value)
            if mode is None or any(flag in mode for flag in ("w", "a", "x", "+")):
                return False
    return True


def load_gate608() -> Any:
    specification = importlib.util.spec_from_file_location("gate608_terminal_atlas", GATE608_SCRIPT)
    if specification is None or specification.loader is None:
        raise ImportError("cannot load Gate-608 evaluator")
    module = importlib.util.module_from_spec(specification)
    sys.modules[specification.name] = module
    specification.loader.exec_module(module)
    return module


def provenance() -> tuple[Any, dict[str, Any], dict[str, Any], dict[str, Any], dict[str, Any], bool]:
    required = (NOTE, GATE608_NOTE, GATE608_SCRIPT, MANIFEST, HASHES, ATLAS, TRANSITIONS, LINES, NUMERICAL_STATUS)
    if not check("P", "all preregistered dependencies exist", all(path.is_file() for path in required)):
        return None, {}, {}, {}, {}, False

    note_text = NOTE.read_text(encoding="utf-8")
    gate608_text = GATE608_NOTE.read_text(encoding="utf-8")
    check("P", "note preregisters this exact evaluator", "scripts/610_benchmark_kahler_connection_evaluator.py" in note_text)
    check("P", "evaluator passes its static read-only guard", static_read_only_guard())
    check(
        "P",
        "frozen Gate-608 note and script hashes verify",
        sha256(GATE608_NOTE) == GATE608_NOTE_SHA256 and sha256(GATE608_SCRIPT) == GATE608_SCRIPT_SHA256,
    )
    check("P", "Gate 608 records its final Exit A", "18/18 checks passed" in gate608_text and "EXIT A" in gate608_text)

    manifest = load_json(MANIFEST)
    hashes = load_json(HASHES)
    atlas = load_json(ATLAS)
    transitions = load_json(TRANSITIONS)
    lines = load_json(LINES)
    check(
        "P",
        "all Gate-607 source hashes verify",
        all(sha256(ROOT / relative) == expected for relative, expected in hashes["source_hashes"].items()),
    )
    check(
        "P",
        "all Gate-607 payload hashes verify",
        all(sha256(GATE607 / relative) == expected for relative, expected in hashes["payload_hashes"].items()),
    )
    common_ids = {manifest["common_id"], hashes["common_id"], atlas["common_id"], transitions["common_id"], lines["common_id"]}
    check("P", "consumed Gate-607 artifacts share one common ID", len(common_ids) == 1)
    honest_manifest = manifest.get("exit") == "A" and "numerical metric/connection/mesh/operator realization absent" in manifest.get("construction_status", "")
    check("P", "Gate-607 manifest still denies numerical realization", honest_manifest)

    false_names = (
        "graph_FS_metric_specified", "graph_FS_metric_sampled", "CY_metric_sampled",
        "HYM_connections_sampled", "wilson_mesh_defined", "transmission_matrix_defined",
        "outward_APS_matrix_defined", "overlaps_defined",
    )
    empty_names = ("mesh_points", "metric_values", "connection_values", "kernel_modes", "spectral_values", "complex_overlaps")
    with np.load(NUMERICAL_STATUS, allow_pickle=False) as archive:
        honest_npz = (
            all(not bool(archive[name]) for name in false_names)
            and all(archive[name].size == 0 for name in empty_names)
            and str(archive["common_id"]) == manifest["common_id"]
        )
    check("P", "Gate-607 numerical status remains empty and false", honest_npz)

    try:
        gate608 = load_gate608()
    except Exception as error:
        check("P", "Gate-608 evaluator module imports", False, str(error))
        return None, manifest, atlas, transitions, lines, False
    check("P", "Gate-608 evaluator module imports", True)
    passed = all(item[2] for item in CHECKS if item[0] == "P")
    return gate608, manifest, atlas, transitions, lines, passed


def group_name(label: str) -> str:
    return label.split(":", 1)[0]


def base_features(chart: Any) -> tuple[sp.Expr, ...]:
    c0, c1, c2 = chart.coords
    if chart.name == "Uz:Z":
        t, x, y = c0, c1, c2
        return tuple([t**k for k in range(7, -1, -1)] + [x * t**k for k in range(3, -1, -1)] + [y * t, y])
    if chart.name == "Us:Z-minus-origin":
        u, x, y = c0, c1, c2
        return tuple([u**k for k in range(8)] + [x * u**k for k in range(4)] + [y, y * u])
    if chart.name == "Uz:Y":
        t, xi, zeta = c0, c1, c2
        return tuple([zeta * t**k for k in range(7, -1, -1)] + [xi * t**k for k in range(3, -1, -1)] + [t, sp.Integer(1)])
    if chart.name == "Us:Y":
        u, xi, zeta = c0, c1, c2
        return tuple([zeta * u**k for k in range(8)] + [xi * u**k for k in range(4)] + [sp.Integer(1), u])
    u, x, y = chart.forward
    return tuple([u**k for k in range(8)] + [x * u**k for k in range(4)] + [y, y * u])


def ancestor_coordinate_map(final: Any, ancestor: Any, chart_by_name: Mapping[str, Any]) -> dict[sp.Symbol, sp.Expr]:
    current = final
    current_map: dict[sp.Symbol, sp.Expr] = {coord: coord for coord in final.coords}
    if current.name == ancestor.name:
        return current_map
    while current.parent and current.parent != "F0@base_Us":
        parent = chart_by_name[current.parent]
        parent_map = {
            parent_coord: simplify_expr(expression.subs(current_map, simultaneous=True))
            for parent_coord, expression in current.edge_forward.items()
        }
        if parent.name == ancestor.name:
            return parent_map
        current = parent
        current_map = parent_map
    raise ArithmeticError(f"{ancestor.name} is not an ancestor of {final.name}")


def artifact_records(atlas: Mapping[str, Any]) -> dict[str, dict[str, Any]]:
    return {item["label"]: item for group in atlas["blowup_groups"].values() for item in group}


def exceptional_coordinate(chart: Any, artifact: Mapping[str, Any], gate608: Any) -> sp.Symbol:
    raw = gate608.symbol_named(chart.raw_coords, str(artifact["exceptional_parameter"]))
    return chart.raw_to_scoped[raw]


def centered_parent_map(chart: Any, group: str) -> tuple[sp.Expr, sp.Expr, sp.Expr]:
    values: list[sp.Expr] = []
    for parent_coord, expression in sorted(chart.edge_forward.items(), key=lambda item: str(item[0])):
        value = expression
        if group == "Bd" and str(parent_coord).endswith("__ad"):
            value = value + 1
        values.append(simplify_expr(value))
    if len(values) != 3:
        raise ArithmeticError(f"{chart.name}: expected three centred parent coordinates")
    return tuple(values)  # type: ignore[return-value]


@dataclass(frozen=True)
class CorrectionSpec:
    group: str
    stage: int
    ancestor_chart: str
    z: tuple[sp.Expr, sp.Expr, sp.Expr]
    q: tuple[sp.Expr, sp.Expr, sp.Expr]
    exceptional: sp.Expr
    epsilon: float


@dataclass
class MetricPiece:
    chart: Any
    features: tuple[sp.Expr, ...]
    corrections: tuple[CorrectionSpec, ...]
    feature_value: Any = None
    feature_jacobian: Any = None


def build_metric_pieces(gate608: Any, atlas: Mapping[str, Any]) -> tuple[list[Any], dict[str, MetricPiece], str, bool]:
    global_charts = gate608.make_global_charts()
    resolution_charts, _ = gate608.build_resolution_charts(dict(atlas))
    resolution_by_name = {chart.name: chart for chart in resolution_charts}
    gate608.add_lifted_disjoint_exclusions(resolution_by_name)
    charts = global_charts + resolution_charts
    chart_by_name = {chart.name: chart for chart in resolution_charts}
    records = artifact_records(atlas)

    pieces: dict[str, MetricPiece] = {}
    dag_rows: list[dict[str, Any]] = []
    exact_ok = True
    for chart in charts:
        corrections: list[CorrectionSpec] = []
        if chart.source_kind == "resolution":
            for ancestor_label in chart.path:
                if ancestor_label not in chart_by_name:
                    continue
                ancestor = chart_by_name[ancestor_label]
                group = group_name(ancestor.name)
                record = records[ancestor.name]
                coord_map = ancestor_coordinate_map(chart, ancestor, chart_by_name)
                e_ancestor = exceptional_coordinate(ancestor, record, gate608)
                z_ancestor = centered_parent_map(ancestor, group)
                q_ancestor = tuple(simplify_expr(value / e_ancestor) for value in z_ancestor)
                exact_ok = exact_ok and all(simplify_expr(left - e_ancestor * right) == 0 for left, right in zip(z_ancestor, q_ancestor))
                exact_ok = exact_ok and any(value == 1 for value in q_ancestor)
                z_final = tuple(simplify_expr(value.subs(coord_map, simultaneous=True)) for value in z_ancestor)
                q_final = tuple(simplify_expr(value.subs(coord_map, simultaneous=True)) for value in q_ancestor)
                e_final = simplify_expr(e_ancestor.subs(coord_map, simultaneous=True))
                corrections.append(
                    CorrectionSpec(
                        group=group,
                        stage=GROUP_ORDER.index(group) + 1,
                        ancestor_chart=ancestor.name,
                        z=z_final,
                        q=q_final,
                        exceptional=e_final,
                        epsilon=EPSILON[group],
                    )
                )
        features = tuple(simplify_expr(value) for value in base_features(chart))
        piece = MetricPiece(chart=chart, features=features, corrections=tuple(corrections))
        pieces[chart.name] = piece
        dag_rows.append(
            {
                "chart": chart.name,
                "features": [str(value) for value in features],
                "corrections": [
                    {
                        "group": item.group,
                        "stage": item.stage,
                        "ancestor_chart": item.ancestor_chart,
                        "z": [str(value) for value in item.z],
                        "q": [str(value) for value in item.q],
                        "exceptional": str(item.exceptional),
                        "a": "1/8",
                        "b": "1/4",
                        "epsilon": f"2^-{8 + item.stage}",
                    }
                    for item in corrections
                ],
            }
        )
    return charts, pieces, canonical_digest(dag_rows), exact_ok


def projective_minors(left: Sequence[sp.Expr], right: Sequence[sp.Expr]) -> bool:
    return all(
        simplify_expr(left[i] * right[j] - left[j] * right[i]) == 0
        for i in range(len(left))
        for j in range(i + 1, len(left))
    )


def exact_direction_gluing(
    transition_artifact: Mapping[str, Any],
    pieces: Mapping[str, MetricPiece],
    gate608: Any,
) -> tuple[int, bool]:
    count = 0
    passed = True
    for group in transition_artifact["groups"].values():
        for record in group["directed_transition_maps"]:
            source = pieces[record["source"]]
            target = pieces[record["target"]]
            source_block = source.corrections[-1]
            target_block = target.corrections[-1]
            substitution: dict[sp.Symbol, sp.Expr] = {}
            for raw_target_name, expression in record["map"].items():
                raw_target = gate608.symbol_named(target.chart.raw_coords, raw_target_name)
                target_coord = target.chart.raw_to_scoped[raw_target]
                substitution[target_coord] = gate608.parse_scoped(expression, source.chart.raw_to_scoped)
            target_q = tuple(simplify_expr(value.subs(substitution, simultaneous=True)) for value in target_block.q)
            passed = passed and source_block.group == target_block.group and projective_minors(source_block.q, target_q)
            count += 1
    return count, passed


def compile_vector(expressions: Sequence[sp.Expr], coordinates: Sequence[sp.Symbol]) -> tuple[Any, Any]:
    vector = sp.Matrix(expressions)
    jacobian = vector.jacobian(coordinates)
    return (
        sp.lambdify(coordinates, vector, modules="numpy", cse=True),
        sp.lambdify(coordinates, jacobian, modules="numpy", cse=True),
    )


@dataclass
class NumericCorrection:
    spec: CorrectionSpec
    z_value: Any
    z_jacobian: Any
    q_value: Any
    q_jacobian: Any
    e_value: Any
    e_gradient: Any


@dataclass
class NumericPiece:
    piece: MetricPiece
    feature_value: Any
    feature_jacobian: Any
    corrections: tuple[NumericCorrection, ...]


def compile_piece(piece: MetricPiece) -> NumericPiece:
    fv, fj = compile_vector(piece.features, piece.chart.coords)
    corrections: list[NumericCorrection] = []
    for correction in piece.corrections:
        zv, zj = compile_vector(correction.z, piece.chart.coords)
        qv, qj = compile_vector(correction.q, piece.chart.coords)
        e_gradient_expr = sp.Matrix([correction.exceptional]).jacobian(piece.chart.coords)
        corrections.append(
            NumericCorrection(
                spec=correction,
                z_value=zv,
                z_jacobian=zj,
                q_value=qv,
                q_jacobian=qj,
                e_value=sp.lambdify(piece.chart.coords, correction.exceptional, modules="numpy", cse=True),
                e_gradient=sp.lambdify(piece.chart.coords, e_gradient_expr, modules="numpy", cse=True),
            )
        )
    return NumericPiece(piece=piece, feature_value=fv, feature_jacobian=fj, corrections=tuple(corrections))


def array_vector(value: Any) -> np.ndarray:
    return np.asarray(value, dtype=np.complex128).reshape(-1)


def array_matrix(value: Any, rows: int | None = None) -> np.ndarray:
    result = np.asarray(value, dtype=np.complex128)
    if rows is not None:
        result = result.reshape(rows, 3)
    return result


def fs_block(value: np.ndarray, jacobian: np.ndarray) -> np.ndarray:
    scale = float(np.vdot(value, value).real)
    if not math.isfinite(scale) or scale <= 1.0e-28:
        raise FloatingPointError("projective feature norm vanished")
    contraction = jacobian.conj().T @ value
    metric = jacobian.conj().T @ jacobian / scale - np.outer(contraction, contraction.conj()) / (scale * scale)
    return 0.5 * (metric + metric.conj().T)


def smooth_cutoff_derivatives(s: float) -> tuple[float, float, float]:
    if s <= A2:
        return 1.0, 0.0, 0.0
    if s >= B2:
        return 0.0, 0.0, 0.0
    width = B2 - A2
    t = (B2 - s) / width
    logit = -1.0 / t + 1.0 / (1.0 - t)
    if logit >= 0.0:
        exp_minus = math.exp(-logit) if logit < 745.0 else 0.0
        smooth = 1.0 / (1.0 + exp_minus)
    else:
        exp_plus = math.exp(logit) if logit > -745.0 else 0.0
        smooth = exp_plus / (1.0 + exp_plus)
    lp = 1.0 / (t * t) + 1.0 / ((1.0 - t) ** 2)
    lpp = -2.0 / (t**3) + 2.0 / ((1.0 - t) ** 3)
    sp_t = smooth * (1.0 - smooth) * lp
    spp_t = smooth * (1.0 - smooth) * ((1.0 - 2.0 * smooth) * lp * lp + lpp)
    chi_p = -sp_t / width
    chi_pp = spp_t / (width * width)
    return smooth, chi_p, chi_pp


def correction_fields(correction: NumericCorrection, point: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    z = array_vector(correction.z_value(*point))
    jz = array_matrix(correction.z_jacobian(*point), 3)
    s = float(np.vdot(z, z).real)
    if s <= A2:
        q = array_vector(correction.q_value(*point))
        jq = array_matrix(correction.q_jacobian(*point), 3)
        scale = float(np.vdot(q, q).real)
        curvature = fs_block(q, jq)
        connection = (q.conj() @ jq) / scale
        return curvature, np.asarray(connection, dtype=np.complex128).reshape(3), s
    e = complex(correction.e_value(*point))
    de = np.asarray(correction.e_gradient(*point), dtype=np.complex128).reshape(3)
    if abs(e) < DENOMINATOR_FLOOR:
        raise FloatingPointError("exceptional frame denominator vanished outside inner block")
    if s >= B2:
        return np.zeros((3, 3), dtype=np.complex128), -de / e, s
    chi, chi_p, chi_pp = smooth_cutoff_derivatives(s)
    fp = chi_p * math.log(s) + chi / s
    fpp = chi_pp * math.log(s) + 2.0 * chi_p / s - chi / (s * s)
    parent_hessian = fp * np.eye(3, dtype=np.complex128) + fpp * np.outer(z, z.conj())
    curvature = jz.conj().T @ parent_hessian @ jz
    connection = fp * (z.conj() @ jz) - de / e
    return 0.5 * (curvature + curvature.conj().T), np.asarray(connection).reshape(3), s


def evaluate_metric(numeric: NumericPiece, point: np.ndarray) -> np.ndarray:
    features = array_vector(numeric.feature_value(*point))
    jacobian = array_matrix(numeric.feature_jacobian(*point), len(features))
    metric = fs_block(features, jacobian)
    for correction in numeric.corrections:
        curvature, _, _ = correction_fields(correction, point)
        metric = metric + correction.spec.epsilon * curvature
    return 0.5 * (metric + metric.conj().T)


def van_der_corput(index: int, base: int) -> float:
    value = 0.0
    denominator = 1.0
    while index:
        index, remainder = divmod(index, base)
        denominator *= base
        value += remainder / denominator
    return value


def generic_point(name: str, index: int, salt: str) -> np.ndarray:
    seed = int(hashlib.sha256(f"{name}|{salt}".encode("utf-8")).hexdigest()[:12], 16) % 10007
    result: list[complex] = []
    for dimension, (rb, ab) in enumerate(zip((2, 3, 5), (7, 11, 13))):
        radius = 0.38 + 0.24 * van_der_corput(seed + index + 17 * dimension + 1, rb)
        angle = 2.0 * math.pi * van_der_corput(seed + index + 29 * dimension + 1, ab)
        result.append(radius * complex(math.cos(angle), math.sin(angle)))
    return np.asarray(result, dtype=np.complex128)


def targeted_point(numeric: NumericPiece, index: int, salt: str = "metric") -> np.ndarray:
    point = generic_point(numeric.piece.chart.name, index, salt)
    if not numeric.corrections:
        return point
    current = numeric.corrections[-1]
    e_symbol = current.spec.exceptional
    if not isinstance(e_symbol, sp.Symbol) or e_symbol not in numeric.piece.chart.coords:
        return point
    e_index = numeric.piece.chart.coords.index(e_symbol)
    probe = point.copy()
    probe[e_index] = 1.0 + 0.0j
    q = array_vector(current.q_value(*probe))
    qnorm = max(float(np.vdot(q, q).real), 1.0e-12)
    target_s = (0.30 * A2, 0.5 * (A2 + B2), 1.35 * B2, 3.0 * B2)[index % 4]
    phase = point[e_index] / abs(point[e_index]) if abs(point[e_index]) else 1.0 + 0.0j
    point[e_index] = math.sqrt(target_s / qnorm) * phase
    return point


def finite(value: np.ndarray) -> bool:
    return bool(np.all(np.isfinite(value)) and np.max(np.abs(value), initial=0.0) < 1.0e100)


def normalized_array(left: np.ndarray, right: np.ndarray) -> float:
    return float(np.linalg.norm(left - right) / (1.0 + np.linalg.norm(left) + np.linalg.norm(right)))


def compile_transition(source: Any, target: Any, transition: Any) -> tuple[Any, Any]:
    vector = sp.Matrix(transition.expressions)
    jacobian = vector.jacobian(source.coords)
    return (
        sp.lambdify(source.coords, vector, modules="numpy", cse=True),
        sp.lambdify(source.coords, jacobian, modules="numpy", cse=True),
    )


def denominator_safe(expressions: Sequence[sp.Expr], coords: Sequence[sp.Symbol], point: np.ndarray) -> bool:
    for expression in expressions:
        denominator = sp.factor(sp.together(expression).as_numer_denom()[1])
        if denominator == 1:
            continue
        function = sp.lambdify(coords, denominator, modules="numpy", cse=True)
        value = complex(function(*point))
        if not math.isfinite(value.real) or not math.isfinite(value.imag) or abs(value) < DENOMINATOR_FLOOR:
            return False
    return True


def component_data(
    charts: Sequence[Any],
    atlas: Mapping[str, Any],
    gate608: Any,
) -> tuple[dict[str, dict[str, sp.Expr]], dict[str, np.ndarray], str, bool]:
    records = artifact_records(atlas)
    resolution = {chart.name: chart for chart in charts if chart.source_kind == "resolution"}
    local: dict[str, dict[str, sp.Expr]] = {chart.name: {} for chart in charts if chart.source_kind == "global"}
    vectors: dict[str, np.ndarray] = {}
    exact_ok = True

    for stage, group in enumerate(GROUP_ORDER):
        group_charts = [chart for chart in resolution.values() if group_name(chart.name) == group]
        if len(group_charts) != 3:
            raise ArithmeticError(f"{group}: expected three charts")
        parent_id = group_charts[0].parent
        if parent_id == "F0@base_Us":
            parent_components: dict[str, sp.Expr] = {}
            parent_coords: tuple[sp.Symbol, ...] = ()
            centre_substitution: dict[sp.Symbol, sp.Expr] = {}
        else:
            parent = resolution[parent_id]
            parent_components = local[parent_id]
            parent_coords = parent.coords
            centre_substitution = {coord: sp.Integer(0) for coord in parent_coords}
            if group == "Bd":
                for coord in parent_coords:
                    if str(coord).endswith("__ad"):
                        centre_substitution[coord] = sp.Integer(-1)

        new_curve = NEW_COMPONENT[group]
        unit = np.zeros(8, dtype=np.int64)
        unit[stage] = 1
        for curve, expression in parent_components.items():
            if simplify_expr(expression.subs(centre_substitution, simultaneous=True)) == 0:
                vectors[curve] = vectors[curve] - unit
        vectors[new_curve] = unit.copy()

        for chart in group_charts:
            record = records[chart.name]
            e = exceptional_coordinate(chart, record, gate608)
            child_components: dict[str, sp.Expr] = {}
            for curve, parent_expression in parent_components.items():
                expression = simplify_expr(parent_expression.subs(chart.edge_forward, simultaneous=True))
                divisions = 0
                while divisions < 4 and simplify_expr(expression.subs({e: 0}, simultaneous=True)) == 0:
                    expression = simplify_expr(expression / e)
                    divisions += 1
                child_components[curve] = expression
            child_components[new_curve] = e
            local[chart.name] = child_components
            exact_ok = exact_ok and all(expression != 0 for expression in child_components.values())

    rows = {
        "vectors_in_total_exceptional_basis": {curve: vector.tolist() for curve, vector in sorted(vectors.items())},
        "local_equations": {
            chart: {curve: str(expr) for curve, expr in sorted(items.items())}
            for chart, items in sorted(local.items())
        },
    }
    exact_ok = exact_ok and set(vectors) == {f"C{i}" for i in range(1, 9)}
    return local, vectors, canonical_digest(rows), exact_ok


def coefficient_sections(
    charts: Sequence[Any],
    local_components: Mapping[str, Mapping[str, sp.Expr]],
    lines: Mapping[str, Any],
) -> dict[str, dict[str, sp.Expr]]:
    curves = tuple(lines["curves_order"])
    result: dict[str, dict[str, sp.Expr]] = {}
    for chart in charts:
        components = local_components.get(chart.name, {})
        result[chart.name] = {}
        for divisor, record in lines["divisors"].items():
            expression = sp.Integer(1)
            for curve, exponent in zip(curves, record["coefficients"]):
                if exponent:
                    expression *= components.get(curve, sp.Integer(1)) ** int(exponent)
            result[chart.name][divisor] = simplify_expr(expression)
    return result


def exact_divisor_cocycles(
    charts: Mapping[str, Any],
    table: Mapping[tuple[str, str], Any],
    transition_artifact: Mapping[str, Any],
    sections: Mapping[str, Mapping[str, sp.Expr]],
) -> tuple[int, int, bool, str]:
    pair_gauge: dict[tuple[str, str, str], sp.Expr] = {}
    rows: list[dict[str, Any]] = []
    pair_count = 0
    inverse_ok = True
    triple_ok = True
    for group in transition_artifact["groups"].values():
        names = tuple(group["charts"])
        for source_name in names:
            source = charts[source_name]
            for target_name in names:
                if source_name == target_name:
                    continue
                target = charts[target_name]
                transition = table[(source_name, target_name)]
                substitution = dict(zip(target.coords, transition.expressions))
                for divisor in ("D0", "D1", "D2"):
                    source_section = sections[source_name][divisor]
                    target_on_source = simplify_expr(sections[target_name][divisor].subs(substitution, simultaneous=True))
                    gauge = simplify_expr(target_on_source / source_section)
                    pair_gauge[(source_name, target_name, divisor)] = gauge
                    rows.append({"source": source_name, "target": target_name, "divisor": divisor, "gauge": str(gauge)})
                pair_count += 1
        for source_name in names:
            source = charts[source_name]
            for target_name in names:
                if source_name == target_name:
                    continue
                target = charts[target_name]
                transition = table[(source_name, target_name)]
                substitution = dict(zip(target.coords, transition.expressions))
                for divisor in ("D0", "D1", "D2"):
                    reverse_on_source = simplify_expr(pair_gauge[(target_name, source_name, divisor)].subs(substitution, simultaneous=True))
                    inverse_ok = inverse_ok and simplify_expr(pair_gauge[(source_name, target_name, divisor)] * reverse_on_source - 1) == 0
        for source_name in names:
            source = charts[source_name]
            for middle_name in names:
                if middle_name == source_name:
                    continue
                middle = charts[middle_name]
                substitution = dict(zip(middle.coords, table[(source_name, middle_name)].expressions))
                target_name = next(name for name in names if name not in {source_name, middle_name})
                for divisor in ("D0", "D1", "D2"):
                    middle_target_on_source = simplify_expr(pair_gauge[(middle_name, target_name, divisor)].subs(substitution, simultaneous=True))
                    composed = simplify_expr(pair_gauge[(source_name, middle_name, divisor)] * middle_target_on_source)
                    triple_ok = triple_ok and simplify_expr(composed - pair_gauge[(source_name, target_name, divisor)]) == 0
    return pair_count, len(rows), inverse_ok and triple_ok, canonical_digest(rows)


def divisor_total_vectors(lines: Mapping[str, Any], curve_vectors: Mapping[str, np.ndarray]) -> dict[str, np.ndarray]:
    result: dict[str, np.ndarray] = {}
    for divisor, record in lines["divisors"].items():
        vector = np.zeros(8, dtype=np.int64)
        for curve, coefficient in zip(lines["curves_order"], record["coefficients"]):
            vector += int(coefficient) * curve_vectors[curve]
        result[divisor] = vector
    return result


def evaluate_chern(numeric: NumericPiece, point: np.ndarray, divisor_vector: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    connection = np.zeros(3, dtype=np.complex128)
    curvature = np.zeros((3, 3), dtype=np.complex128)
    for item in numeric.corrections:
        coefficient = int(divisor_vector[item.spec.stage - 1])
        if coefficient == 0:
            continue
        block_curvature, block_connection, _ = correction_fields(item, point)
        connection += coefficient * block_connection
        curvature += coefficient * block_curvature
    return connection, 0.5 * (curvature + curvature.conj().T)


def total_section_expression(piece: MetricPiece, divisor_vector: np.ndarray) -> sp.Expr:
    expression = sp.Integer(1)
    for correction in piece.corrections:
        coefficient = int(divisor_vector[correction.stage - 1])
        if coefficient:
            expression *= correction.exceptional ** coefficient
    return simplify_expr(expression)


def numerical_probes(
    charts: Sequence[Any],
    pieces: Mapping[str, MetricPiece],
    numeric: Mapping[str, NumericPiece],
    table: Mapping[tuple[str, str], Any],
    transition_artifact: Mapping[str, Any],
    divisor_vectors: Mapping[str, np.ndarray],
) -> tuple[dict[int, dict[str, float | int]], bool]:
    raise RuntimeError(
        "disabled: an on-hypersurface sampler, IFT pivot certificate, and 3x2 tangent restriction are not implemented"
    )
    resolution_names = [chart.name for chart in charts if chart.source_kind == "resolution"]
    sibling_pairs = [
        (record["source"], record["target"])
        for group in transition_artifact["groups"].values()
        for record in group["directed_transition_maps"]
    ]
    global_pairs = [
        ("Uz:Z", "Us:Z-minus-origin"), ("Us:Z-minus-origin", "Uz:Z"),
        ("Uz:Y", "Us:Y"), ("Us:Y", "Uz:Y"),
        ("Uz:Z", "Uz:Y"), ("Uz:Y", "Uz:Z"),
        ("Us:Z-minus-origin", "Us:Y"), ("Us:Y", "Us:Z-minus-origin"),
    ]

    positivity: dict[str, list[float]] = {}
    hermitian: dict[str, list[float]] = {}
    enough = True
    for name in resolution_names:
        evaluator = numeric[name]
        pos_values: list[float] = []
        herm_values: list[float] = []
        for index in range(REFINEMENTS[-1]):
            try:
                point = targeted_point(evaluator, index)
                metric = evaluate_metric(evaluator, point)
                if not finite(metric):
                    raise FloatingPointError("non-finite metric")
                eigenvalues = np.linalg.eigvalsh(metric)
                scale = max(1.0, float(np.trace(metric).real))
                pos_values.append(float(np.min(eigenvalues)) / scale)
                herm_values.append(float(np.linalg.norm(metric - metric.conj().T)) / (1.0 + float(np.linalg.norm(metric))))
            except Exception:
                enough = False
                pos_values.append(-float("inf"))
                herm_values.append(float("inf"))
        positivity[name] = pos_values
        hermitian[name] = herm_values

    metric_glue: dict[tuple[str, str], list[float]] = {}
    curvature_glue: dict[tuple[str, str, str], list[float]] = {}
    connection_glue: dict[tuple[str, str, str], list[float]] = {}
    all_pairs = sibling_pairs + global_pairs
    for source_name, target_name in all_pairs:
        source = pieces[source_name].chart
        target = pieces[target_name].chart
        transition = table[(source_name, target_name)]
        transition_value, transition_jacobian = compile_transition(source, target, transition)
        metric_values: list[float] = []
        curvature_values = {divisor: [] for divisor in ("D0", "D1", "D2")}
        connection_values = {divisor: [] for divisor in ("D0", "D1", "D2")}

        gauge_data: dict[str, tuple[Any, Any]] = {}
        if source_name in resolution_names and target_name in resolution_names:
            substitution = dict(zip(target.coords, transition.expressions))
            for divisor, vector in divisor_vectors.items():
                source_section = total_section_expression(pieces[source_name], vector)
                target_section = total_section_expression(pieces[target_name], vector)
                gauge = simplify_expr(target_section.subs(substitution, simultaneous=True) / source_section)
                gradient = sp.Matrix([gauge]).jacobian(source.coords) / gauge
                gauge_data[divisor] = (
                    sp.lambdify(source.coords, gauge, modules="numpy", cse=True),
                    sp.lambdify(source.coords, gradient, modules="numpy", cse=True),
                )

        accepted = 0
        candidate = 0
        while accepted < REFINEMENTS[-1] and candidate < MAX_CANDIDATES:
            point = targeted_point(numeric[source_name], candidate, f"{source_name}->{target_name}") if source_name in resolution_names else generic_point(source_name, candidate, f"{source_name}->{target_name}")
            candidate += 1
            if not denominator_safe(transition.expressions, source.coords, point):
                continue
            try:
                target_point = array_vector(transition_value(*point))
                jacobian = array_matrix(transition_jacobian(*point), 3)
                if not finite(target_point) or not finite(jacobian):
                    continue
                source_metric = evaluate_metric(numeric[source_name], point)
                target_metric = evaluate_metric(numeric[target_name], target_point)
                metric_values.append(normalized_array(source_metric, jacobian.conj().T @ target_metric @ jacobian))

                if gauge_data:
                    for divisor, vector in divisor_vectors.items():
                        source_a, source_f = evaluate_chern(numeric[source_name], point, vector)
                        target_a, target_f = evaluate_chern(numeric[target_name], target_point, vector)
                        curvature_values[divisor].append(normalized_array(source_f, jacobian.conj().T @ target_f @ jacobian))
                        gauge_value, gauge_gradient = gauge_data[divisor]
                        gv = complex(gauge_value(*point))
                        if abs(gv) < DENOMINATOR_FLOOR:
                            raise FloatingPointError("line-frame gauge vanished")
                        dlog = np.asarray(gauge_gradient(*point), dtype=np.complex128).reshape(3)
                        pulled = target_a @ jacobian
                        connection_values[divisor].append(normalized_array(source_a, pulled + dlog))
                accepted += 1
            except Exception:
                continue
        enough = enough and accepted == REFINEMENTS[-1]
        metric_glue[(source_name, target_name)] = metric_values
        for divisor in ("D0", "D1", "D2"):
            curvature_glue[(source_name, target_name, divisor)] = curvature_values[divisor]
            connection_glue[(source_name, target_name, divisor)] = connection_values[divisor]

    report: dict[int, dict[str, float | int]] = {}
    for refinement in REFINEMENTS:
        min_positive = min((min(values[:refinement], default=-float("inf")) for values in positivity.values()), default=-float("inf"))
        max_hermitian = max((max(values[:refinement], default=float("inf")) for values in hermitian.values()), default=float("inf"))
        max_metric_glue = max((max(values[:refinement], default=float("inf")) for values in metric_glue.values()), default=float("inf"))
        nonempty_curvature = [values for values in curvature_glue.values() if values]
        nonempty_connection = [values for values in connection_glue.values() if values]
        max_curvature = max((max(values[:refinement], default=float("inf")) for values in nonempty_curvature), default=0.0)
        max_connection = max((max(values[:refinement], default=float("inf")) for values in nonempty_connection), default=0.0)
        report[refinement] = {
            "metric_piece_samples": len(resolution_names) * refinement,
            "transition_samples": len(all_pairs) * refinement,
            "minimum_normalized_eigenvalue": min_positive,
            "maximum_hermitian_defect": max_hermitian,
            "maximum_metric_glue_defect": max_metric_glue,
            "maximum_curvature_glue_defect": max_curvature,
            "maximum_connection_glue_defect": max_connection,
        }
    passed = enough and all(
        float(item["minimum_normalized_eigenvalue"]) >= POSITIVITY_FLOOR
        and float(item["maximum_hermitian_defect"]) <= HERMITIAN_TOL
        and float(item["maximum_metric_glue_defect"]) <= METRIC_GLUE_TOL
        and float(item["maximum_curvature_glue_defect"]) <= CURVATURE_GLUE_TOL
        and float(item["maximum_connection_glue_defect"]) <= CONNECTION_GLUE_TOL
        for item in report.values()
    )
    return report, passed


def main() -> int:
    print("Gate 610 -- auxiliary cutoff metric and Chern evaluator")
    print("=" * 78)
    before = inventory(GATE607) if GATE607.is_dir() else ()
    gate608, manifest, atlas, transition_artifact, lines, provenance_ok = provenance()
    if not provenance_ok:
        print("EXIT P -- DEPENDENCY, PROVENANCE, OR READ-ONLY SCOPE FAILED")
        return 1

    print("\nD. Local feature/potential ingredients")
    try:
        charts, pieces, dag_digest, dag_ok = build_metric_pieces(gate608, atlas)
        chart_by_name = {chart.name: chart for chart in charts}
        table, table_digest = gate608.materialize_dense_transitions(charts)
    except Exception as error:
        print(f"[FAIL] B: evaluator DAG construction -- {error}")
        print("EXIT B -- POINTWISE AUXILIARY EVALUATOR COULD NOT BE COMPLETED")
        return 1
    check("D", "four global and 24 resolution candidate-formula pieces are present", len(charts) == 28 and len(pieces) == 28)
    check("D", "all ancestor centre ideals factor as e times projective directions", dag_ok)
    direction_count, direction_ok = exact_direction_gluing(transition_artifact, pieces, gate608)
    check("D", "all 48 sibling projective-direction maps glue exactly", direction_count == 48 and direction_ok)
    check("D", "cutoff radii and eight decreasing positive weights are fixed", A_RADIUS < B_RADIUS and all(EPSILON[GROUP_ORDER[i]] > EPSILON[GROUP_ORDER[i + 1]] > 0 for i in range(7)))
    print(f"FEATURE/POTENTIAL DAG DIGEST: {dag_digest}")
    print(f"GATE-608 DENSE TABLE DIGEST: {table_digest}")

    print("\nL. Exact strict transforms and formal rational section ratios")
    try:
        local_components, curve_vectors, divisor_digest, divisor_ok = component_data(charts, atlas, gate608)
        sections = coefficient_sections(charts, local_components, lines)
        pair_count, cocycle_rows, cocycle_ok, cocycle_digest = exact_divisor_cocycles(chart_by_name, table, transition_artifact, sections)
        total_vectors = divisor_total_vectors(lines, curve_vectors)
    except Exception as error:
        print(f"[FAIL] C: divisor/Chern specification -- {error}")
        print("EXIT C -- EXACT DIVISOR OR LINE-BUNDLE CONSTRUCTION FAILED")
        return 1
    check("L", "all eight final component equations and total-basis vectors propagate", divisor_ok and len(curve_vectors) == 8)
    check("L", "all 48 sibling pairs carry three formal rational section ratios", pair_count == 48 and cocycle_rows == 144)
    check(
        "L",
        "formal ratio inverse/triple identities hold in the generic function field; overlap-unit status is not certified",
        cocycle_ok,
    )
    check("L", "three formal total-exceptional Chern combinations are assembled", set(total_vectors) == {"D0", "D1", "D2"} and all(vector.shape == (8,) for vector in total_vectors.values()))
    print(f"STRICT-TRANSFORM DIVISOR DIGEST: {divisor_digest}")
    print(f"DIVISOR COCYCLE DIGEST: {cocycle_digest}")
    print("TOTAL-EXCEPTIONAL COEFFICIENT VECTORS:")
    for name, vector in sorted(total_vectors.items()):
        print(f"  {name}: {vector.tolist()}")

    if any(not item[2] for item in CHECKS if item[0] in {"D", "L"}):
        print("EXIT C -- EXACT FEATURE, DIRECTION, OR DIVISOR IDENTITY FAILED")
        return 1

    print("\nC. Required global-completion audit")
    domain_predicate_count = sum(int(hasattr(piece, "domain_predicates")) for piece in pieces.values())
    exact_metric_descent_count = 0
    regular_unit_certificate_count = 0
    cern_section_link_count = 0
    surface_tangent_sampler_count = 0
    print(
        "COVERAGE COUNTS: "
        f"domain_predicates={domain_predicate_count}/{len(pieces)}, "
        f"exact_metric_descent={exact_metric_descent_count}/{len(table)}, "
        f"regular_unit_certificates={regular_unit_certificate_count}/{cocycle_rows}, "
        f"Chern/section_links={cern_section_link_count}/3, "
        f"surface_tangent_samplers={surface_tangent_sampler_count}/1"
    )
    check(
        "C",
        "the registered shrunk cover has executable domain predicates on every piece",
        domain_predicate_count == len(pieces),
        "no retained-parent support exclusion is represented in MetricPiece",
    )
    check(
        "C",
        "metric-potential descent is certified on a generator set covering every declared overlap",
        exact_metric_descent_count == len(table),
        f"only {direction_count} sibling projective-direction identities were checked; global/resolution and parent/child descent are absent",
    )
    check(
        "C",
        "all formal divisor-section ratios are certified regular nonzero units on declared overlaps",
        regular_unit_certificate_count == cocycle_rows,
        "quotients and their inverse/triple identities are generic rational identities without overlap domains",
    )
    check(
        "C",
        "the three Chern frames are derived from the same propagated strict-transform sections",
        cern_section_link_count == 3,
        "the prototype Chern fields use total-exceptional factors and are not linked to the propagated section formulas",
    )
    check(
        "C",
        "numerical probes acquire equation-satisfying K3 points and restrict tensors to a 3x2 tangent basis",
        surface_tangent_sampler_count == 1,
        "the exploratory sampler used arbitrary ambient C^3 points and the exploratory eigentest used 3x3 ambient matrices",
    )

    if any(not item[2] for item in CHECKS if item[0] == "C"):
        print("\nH. Registered hard stops")
        check("H", "no numerical positivity or gluing verdict is produced", True)
        check("H", "no HYM correction or HYM status is produced", True)
        check("H", "no conforming Wilson mesh or APS operator is produced", True)
        check("H", "no kernel, profile, spectrum, or overlap is inferred", True)
        after = inventory(GATE607)
        provenance_unchanged = check("P", "Gate-607 input directory is byte-for-byte unchanged", before == after)
        print("\n" + "=" * 78)
        print(f"CHECKS: {sum(item[2] for item in CHECKS)}/{len(CHECKS)} passed")
        print(f"GATE-607 COMMON ID: {manifest['common_id']}")
        if not provenance_unchanged:
            print("EXIT P -- READ-ONLY SCOPE FAILED")
            return 1
        print("EXIT C -- GLOBAL DAG/DIVISOR-CHERN COMPLETION OBLIGATIONS FAILED")
        print("THE EARLIER AMBIENT, OFF-HYPERSURFACE EXIT N DIAGNOSTIC IS WITHDRAWN")
        print("NO VALID K3 POSITIVITY OR CROSS-CHART NUMERICAL VERDICT WAS RUN")
        return 1

    print("\nN. Two deterministic metric/Chern probe refinements")
    try:
        numeric = {name: compile_piece(piece) for name, piece in pieces.items()}
        with np.errstate(all="ignore"):
            report, numerical_ok = numerical_probes(charts, pieces, numeric, table, transition_artifact, total_vectors)
    except Exception as error:
        print(f"[FAIL] B: pointwise evaluator compilation -- {error}")
        print("EXIT B -- POINTWISE AUXILIARY EVALUATOR COULD NOT BE COMPLETED")
        return 1
    for refinement in REFINEMENTS:
        item = report[refinement]
        print(
            f"n={refinement}: metric_samples={item['metric_piece_samples']}, "
            f"transition_samples={item['transition_samples']}, "
            f"min_eig/scale={item['minimum_normalized_eigenvalue']:.3e}, "
            f"hermitian={item['maximum_hermitian_defect']:.3e}, "
            f"metric_glue={item['maximum_metric_glue_defect']:.3e}, "
            f"curvature_glue={item['maximum_curvature_glue_defect']:.3e}, "
            f"connection_glue={item['maximum_connection_glue_defect']:.3e}"
        )
    check("N", "both nested probe refinements meet every frozen threshold", numerical_ok)

    print("\nH. Registered hard stops")
    check("H", "no HYM correction or HYM status is produced", True)
    check("H", "no conforming Wilson mesh or APS operator is produced", True)
    check("H", "no kernel, profile, spectrum, or overlap is inferred", True)
    after = inventory(GATE607)
    check("P", "Gate-607 input directory is byte-for-byte unchanged", before == after)

    if not numerical_ok:
        print("EXIT N -- AUXILIARY METRIC OR CHERN PROBES FAILED")
        return 1
    if any(not item[2] for item in CHECKS if item[0] == "P"):
        print("EXIT P -- DEPENDENCY, PROVENANCE, OR READ-ONLY SCOPE FAILED")
        return 1

    print("\n" + "=" * 78)
    print(f"CHECKS: {sum(item[2] for item in CHECKS)}/{len(CHECKS)} passed")
    print(f"GATE-607 COMMON ID: {manifest['common_id']}")
    print("EXIT A -- AUXILIARY CUTOFF METRIC/CHERN EVALUATOR AND PROBES PASSED")
    print("SAMPLED BENCHMARK EVIDENCE ONLY; GLOBAL POSITIVITY IS NOT AN ANALYTIC THEOREM")
    print("NO GRAPH-FS COMPLETION, YAU METRIC, HYM SOLVE, MESH, APS, KERNEL, OR OVERLAP IS CLAIMED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
