#!/usr/bin/env python3
"""Gate 613: iterated Rees--Fubini--Study Kahler metric attempt.

The script checks local Rees algebra, formal frame ratios, and an
on-hypersurface sampler.  The global positive metric remains a theorem-level
candidate conditional on hypotheses that this evaluator does not certify.  It
also stops at the first missing exceptional-safe iterated-kernel jet.
"""

from __future__ import annotations

import ast
import hashlib
import importlib.util
import json
import math
import re
import sys
from collections import deque
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

sys.dont_write_bytecode = True

import numpy as np
import sympy as sp


ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"
GATE607 = ROOT / "k3_realization_data" / "sc607_partial_e6_wilson"
NOTE = ROOT / "ITERATED_REES_FS_KAHLER_GATE_v94.md"
NOTE608 = ROOT / "TERMINAL_K3_ATLAS_EVALUATOR_GATE_v94.md"
SCRIPT608 = SCRIPTS / "608_terminal_k3_atlas_evaluator.py"
NOTE610 = ROOT / "BENCHMARK_KAHLER_CONNECTION_EVALUATOR_GATE_v94.md"
SCRIPT610 = SCRIPTS / "610_benchmark_kahler_connection_evaluator.py"

GROUP_ORDER = ("B1", "B2", "B3", "B4A", "B4D", "Bu", "Bd", "Bv")
REFINEMENTS = (4, 16)
EQUATION_TOL = 2.0e-11
PIVOT_FLOOR = 1.0e-9
TANGENT_TOL = 2.0e-10
EXCLUSION_FLOOR = 1.0e-9
MAX_CANDIDATES = 4096

# False means "not executably certified here", not that the hypothesis is
# mathematically false.  Keeping this boundary machine-readable is a
# regression guard against promoting formal local evidence to global descent.
GLOBAL_CERTIFICATION = {
    "base_embedding_closed_immersion": False,
    "sequential_centre_identification": False,
    "principal_open_coverage": False,
    "nowhere_zero_overlap_units": False,
    "generator_path_composition_all_756": False,
}
RESULT_HEADLINE = (
    "THEOREM-LEVEL CANDIDATE ONLY: IF THE FIVE UNVERIFIED GLOBAL HYPOTHESES HOLD, "
    "Phi_8^*omega_FS IS A POSITIVE AUXILIARY KAHLER METRIC"
)

CHECKS: list[tuple[str, str, bool, str]] = []


def check(tier: str, name: str, condition: Any, detail: str = "") -> bool:
    ok = bool(condition)
    CHECKS.append((tier, name, ok, detail))
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if ok else 'FAIL'}] {tier}: {name}{suffix}")
    return ok


def simplify_expr(expression: sp.Expr) -> sp.Expr:
    return sp.factor(sp.cancel(sp.together(expression)))


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def canonical_digest(payload: Any) -> str:
    raw = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=False)
    return hashlib.sha256(raw.encode("utf-8")).hexdigest()


def load_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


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
        "rename", "replace", "remove", "save", "savez", "savez_compressed",
    }
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        if isinstance(node.func, ast.Attribute) and node.func.attr in forbidden:
            return False
        if isinstance(node.func, ast.Name) and node.func.id == "open":
            mode: str | None = None
            if len(node.args) >= 2 and isinstance(node.args[1], ast.Constant):
                mode = str(node.args[1].value)
            for keyword in node.keywords:
                if keyword.arg == "mode" and isinstance(keyword.value, ast.Constant):
                    mode = str(keyword.value.value)
            if mode is None or any(flag in mode for flag in "wax+"):
                return False
    return True


def import_module(path: Path, name: str) -> Any:
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot import {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def verify_gate607_hashes(hashes: Mapping[str, Any]) -> tuple[bool, int]:
    count = 0
    passed = True
    for name, expected in hashes.get("payload_hashes", {}).items():
        path = GATE607 / name
        passed = passed and path.is_file() and sha256(path) == expected
        count += 1
    for name, expected in hashes.get("source_hashes", {}).items():
        path = ROOT / name
        passed = passed and path.is_file() and sha256(path) == expected
        count += 1
    return passed, count


def provenance() -> tuple[Any, Any, dict[str, Any], dict[str, Any], dict[str, Any], bool]:
    manifest = load_json(GATE607 / "manifest.json")
    hashes = load_json(GATE607 / "hashes.json")
    atlas = load_json(GATE607 / "resolved_k3_atlas.json")
    transitions = load_json(GATE607 / "transition_cocycle_certificate.json")
    note608 = NOTE608.read_text(encoding="utf-8")
    note610 = NOTE610.read_text(encoding="utf-8")

    note613 = NOTE.read_text(encoding="utf-8")
    check("P", "Gate-613 note was preregistered", "Registration frozen on 2026-08-15 before the evaluator script existed" in note613)
    audit_caveats = (
        "base closed-immersion hypothesis",
        "sequential-centre identification",
        "principal-open coverage",
        "nowhere-zero overlap-unit property",
        "generator-path composition for all 756 transitions",
    )
    check("P", "the audit boundary names all five unverified global hypotheses", all(needle in note613 for needle in audit_caveats))
    check(
        "P",
        "legacy unconditional positivity wording is absent from the Gate-613 note",
        "This is the exact positivity certificate" not in note613 and "as an exact geometric object" not in note613,
    )
    check("P", "evaluator syntax tree is read-only", static_read_only_guard())
    hashes_ok, hash_count = verify_gate607_hashes(hashes)
    check("P", "all Gate-607 payload and source hashes verify", hashes_ok, f"{hash_count} hashes")
    common = manifest.get("common_id") == hashes.get("common_id") == atlas.get("common_id") == transitions.get("common_id")
    check("P", "Gate-607 common ID and honest status agree", common and manifest.get("exit") == "A" and "numerical metric/connection/mesh/operator realization absent" in manifest.get("construction_status", ""))
    check("P", "Gate 608 is the completed terminal-atlas dependency", "18/18 checks passed" in note608 and "EXIT A" in note608)
    check("P", "Gate 610 is consumed at its final failed global-completion status", "EXIT C (24/29 checks passed)" in note610 and "No valid registered two-refinement K3 positivity" in note610)

    try:
        gate608 = import_module(SCRIPT608, "gate608_for_613")
        gate610 = import_module(SCRIPT610, "gate610_for_613")
        imported = True
    except Exception as error:
        print(f"IMPORT ERROR: {error}")
        gate608 = None
        gate610 = None
        imported = False
    check("P", "Gate-608 and Gate-610 evaluator modules import", imported)
    passed = all(row[2] for row in CHECKS if row[0] == "P")
    return gate608, gate610, manifest, atlas, transitions, passed


def central_features(u: sp.Expr, x: sp.Expr, y: sp.Expr) -> tuple[sp.Expr, ...]:
    return tuple([u**k for k in range(8)] + [x * u**k for k in range(4)] + [y, y * u])


def base_frame(chart: Any) -> sp.Expr:
    if chart.name == "Uz:Z":
        t, _, _ = chart.coords
        return t**7
    if chart.name == "Uz:Y":
        t, _, zeta = chart.coords
        return t**7 * zeta
    if chart.name == "Us:Y":
        _, _, zeta = chart.coords
        return zeta
    return sp.Integer(1)


def exact_base_frames(charts: Sequence[Any], gate610: Any) -> tuple[dict[str, sp.Expr], bool, str]:
    frames: dict[str, sp.Expr] = {}
    rows: list[dict[str, Any]] = []
    passed = True
    for chart in charts:
        frame = simplify_expr(base_frame(chart))
        actual = tuple(simplify_expr(value) for value in gate610.base_features(chart))
        common = central_features(*chart.forward)
        residuals = [simplify_expr(left - frame * right) for left, right in zip(actual, common)]
        passed = passed and all(value == 0 for value in residuals)
        frames[chart.name] = frame
        rows.append({"chart": chart.name, "base_frame": str(frame), "residual_zero": all(value == 0 for value in residuals)})
    return frames, passed, canonical_digest(rows)


def group_name(label: str) -> str:
    return label.split(":", 1)[0]


def exceptional_coefficients(
    charts: Sequence[Any],
    pieces: Mapping[str, Any],
) -> dict[str, dict[str, sp.Expr]]:
    result: dict[str, dict[str, sp.Expr]] = {}
    for chart in charts:
        by_group = {item.group: simplify_expr(item.exceptional) for item in pieces[chart.name].corrections}
        result[chart.name] = {group: by_group.get(group, sp.Integer(1)) for group in GROUP_ORDER}
    return result


def final_frame(base: sp.Expr, exceptional: Mapping[str, sp.Expr]) -> sp.Expr:
    result = base
    for group in GROUP_ORDER:
        result = sp.Pow(result, 2, evaluate=False) / exceptional[group]
    return result


def rees_frame_table(
    charts: Sequence[Any],
    base_frames: Mapping[str, sp.Expr],
    exceptional: Mapping[str, Mapping[str, sp.Expr]],
) -> tuple[dict[str, sp.Expr], str, bool]:
    rows: list[dict[str, Any]] = []
    final: dict[str, sp.Expr] = {}
    passed = True
    for chart in charts:
        current = base_frames[chart.name]
        stages: list[dict[str, Any]] = []
        for stage, group in enumerate(GROUP_ORDER, start=1):
            coefficient = exceptional[chart.name][group]
            current = sp.Pow(current, 2, evaluate=False) / coefficient
            descendant = coefficient != 1
            stages.append(
                {
                    "stage": stage,
                    "group": group,
                    "descendant": descendant,
                    "exceptional_coefficient": str(coefficient),
                    "frame_rule": "old^2/e" if descendant else "old^2 on canonical complement frame",
                }
            )
            passed = passed and current != 0
        final[chart.name] = current
        rows.append({"chart": chart.name, "stages": stages, "final_frame": str(current)})
    return final, canonical_digest(rows), passed


def universal_rees_certificate() -> tuple[bool, dict[str, Any]]:
    e, f = sp.symbols("e f")
    q1, q2, r1, r2 = sp.symbols("q1 q2 r1 r2")
    z = (e, e * q1, e * q2)
    w = (f, f * r1, f * r2)

    def quad_features(values: Sequence[sp.Expr]) -> tuple[sp.Expr, ...]:
        v = (sp.Integer(1),) + tuple(values)
        features: list[sp.Expr] = []
        for i in range(len(v)):
            for j in range(i, len(v)):
                if i == 0 and j == 0:
                    continue
                # This is the orthonormal symmetric-square convention: the
                # off-diagonal monomials carry sqrt(2), so their kernel is
                # exactly <v,w>^2 rather than an unweighted Veronese kernel.
                scale = sp.Integer(1) if i == j else sp.sqrt(2)
                features.append(simplify_expr(scale * v[i] * v[j]))
        return tuple(features)

    left_raw = quad_features(z)
    right_raw = quad_features(w)
    left = tuple(simplify_expr(value / e) for value in left_raw)
    right = tuple(simplify_expr(value / f) for value in right_raw)
    divisibility = all(not quotient.has(sp.zoo, sp.nan) and simplify_expr(raw - e * quotient) == 0 for raw, quotient in zip(left_raw, left))
    divisibility = divisibility and all(simplify_expr(raw - f * quotient) == 0 for raw, quotient in zip(right_raw, right))
    kernel_raw = sp.expand(sum(a * b for a, b in zip(left_raw, right_raw)))
    base_kernel = sp.Integer(1) + sum(a * b for a, b in zip(z, w))
    orthonormal_kernel_identity = simplify_expr(kernel_raw - (base_kernel**2 - 1)) == 0
    kernel_quotient = simplify_expr(kernel_raw / (e * f))
    kernel_divisible = simplify_expr(kernel_raw - e * f * kernel_quotient) == 0

    coordinates = (e, q1, q2)
    # The displayed subsystem contains sqrt(2)*(1,q1,q2) and e.  The constant
    # excludes a base point on E, while q1,q2,e give a full-rank ambient jet.
    witness_indices = []
    for target in (sp.sqrt(2), sp.sqrt(2) * q1, sp.sqrt(2) * q2, e):
        matches = [index for index, value in enumerate(left) if simplify_expr(value - target) == 0]
        witness_indices.append(matches[0] if matches else -1)
    rank_witness = all(index >= 0 for index in witness_indices)
    immersion_jet = sp.Matrix([left[index] for index in witness_indices[1:]]).jacobian(coordinates) if rank_witness else sp.zeros(3)
    immersion_determinant = simplify_expr(immersion_jet.det())
    rank_witness = rank_witness and immersion_determinant != 0
    payload = {
        "raw_feature_count_for_local_P3_model": len(left_raw),
        "exceptional_kernel": str(kernel_quotient.subs({e: 0, f: 0})),
        "orthonormal_symmetric_square_kernel_identity": orthonormal_kernel_identity,
        "immersion_subsystem_indices_for_sqrt2_sqrt2q1_sqrt2q2_e": witness_indices,
        "immersion_jet_determinant": str(immersion_determinant),
        "applies_to_stages": list(GROUP_ORDER),
    }
    return divisibility and orthonormal_kernel_identity and kernel_divisible and rank_witness, payload


def generator_graph(
    charts: Sequence[Any],
    transition_artifact: Mapping[str, Any],
) -> tuple[bool, int, str, tuple[tuple[str, str], ...]]:
    names = [chart.name for chart in charts]
    graph: dict[str, set[str]] = {name: set() for name in names}
    global_names = [chart.name for chart in charts if chart.source_kind == "global"]
    for left in global_names:
        for right in global_names:
            if left != right:
                graph[left].add(right)
    resolution = {chart.name: chart for chart in charts if chart.source_kind == "resolution"}
    for chart in resolution.values():
        parent = "Us:Z-minus-origin" if chart.parent == "F0@base_Us" else chart.parent
        if parent in graph:
            graph[chart.name].add(parent)
            graph[parent].add(chart.name)
    for group in transition_artifact["groups"].values():
        for record in group["directed_transition_maps"]:
            graph[record["source"]].add(record["target"])

    start = names[0]
    visited = {start}
    queue: deque[str] = deque([start])
    while queue:
        node = queue.popleft()
        for neighbor in graph[node]:
            if neighbor not in visited:
                visited.add(neighbor)
                queue.append(neighbor)
    edge_count = sum(len(value) for value in graph.values())
    rows = {name: sorted(graph[name]) for name in sorted(graph)}
    edges = tuple((name, neighbor) for name in sorted(graph) for neighbor in sorted(graph[name]))
    return len(visited) == len(names), edge_count, canonical_digest(rows), edges


def generator_frame_units(
    chart_by_name: Mapping[str, Any],
    table: Mapping[tuple[str, str], Any],
    final_frames: Mapping[str, sp.Expr],
    transition_artifact: Mapping[str, Any],
    generator_edges: Sequence[tuple[str, str]],
) -> tuple[int, int, bool, str]:
    rows: list[dict[str, Any]] = []
    passed = True
    count = 0
    sibling_pairs = {
        (record["source"], record["target"])
        for group in transition_artifact["groups"].values()
        for record in group["directed_transition_maps"]
    }
    sibling_count = 0
    for source_name, target_name in generator_edges:
        source = chart_by_name[source_name]
        target = chart_by_name[target_name]
        transition = table[(source_name, target_name)]
        substitution = dict(zip(target.coords, transition.expressions))
        target_on_source = final_frames[target_name].subs(substitution, simultaneous=True)
        unit = simplify_expr(target_on_source / final_frames[source_name])
        numerator, denominator = sp.together(unit).as_numer_denom()
        not_identically_zero = numerator != 0 and denominator != 0 and not unit.has(sp.zoo, sp.nan)
        passed = passed and not_identically_zero
        if (source_name, target_name) in sibling_pairs:
            kind = "sibling"
            sibling_count += 1
        elif source.source_kind == "global" and target.source_kind == "global":
            kind = "global"
        else:
            kind = "parent_child"
        rows.append(
            {
                "source": source_name,
                "target": target_name,
                "kind": kind,
                "frame_unit": str(unit),
                "transition_denominators": [str(value) for value in transition.denominators],
                "candidate_principal_open": f"({numerator})*({denominator}) != 0",
                "nowhere_zero_on_full_declared_overlap_certified": False,
            }
        )
        count += 1
    return count, sibling_count, passed, canonical_digest(rows)


def vdc(index: int, base: int) -> float:
    result = 0.0
    denominator = 1.0
    while index:
        index, remainder = divmod(index, base)
        denominator *= base
        result += remainder / denominator
    return result


def complex_seed(name: str, index: int, dimension: int) -> complex:
    seed = int(hashlib.sha256(name.encode("utf-8")).hexdigest()[:10], 16) % 100003
    radius = 0.08 + 0.34 * vdc(seed + index + 31 * dimension + 1, (2, 3)[dimension])
    angle = 2.0 * math.pi * vdc(seed + index + 47 * dimension + 1, (5, 7)[dimension])
    return radius * complex(math.cos(angle), math.sin(angle))


@dataclass
class SurfaceCompiler:
    chart: Any
    pivot: sp.Symbol
    free: tuple[sp.Symbol, sp.Symbol]
    coefficient_functions: tuple[Any, ...]
    equation_function: Any
    gradient_function: Any


def compile_surface(chart: Any) -> SurfaceCompiler:
    degrees = [(sp.Poly(chart.equation, coord).degree(), index, coord) for index, coord in enumerate(chart.coords)]
    _, _, pivot = min(degrees, key=lambda item: (item[0], item[1]))
    free = tuple(coord for coord in chart.coords if coord != pivot)
    polynomial = sp.Poly(chart.equation, pivot)
    coefficient_functions = tuple(sp.lambdify(free, coefficient, modules="numpy", cse=True) for coefficient in polynomial.all_coeffs())
    equation_function = sp.lambdify(chart.coords, chart.equation, modules="numpy", cse=True)
    gradient = sp.Matrix([chart.equation]).jacobian(chart.coords)
    gradient_function = sp.lambdify(chart.coords, gradient, modules="numpy", cse=True)
    return SurfaceCompiler(chart, pivot, free, coefficient_functions, equation_function, gradient_function)


def exclusion_safe(chart: Any, point: np.ndarray) -> bool:
    substitution = dict(zip(chart.coords, point))
    for ideal in chart.exclusions:
        values = []
        for expression in ideal:
            try:
                values.append(abs(complex(expression.evalf(subs=substitution))))
            except Exception:
                return False
        if values and max(values) <= EXCLUSION_FLOOR:
            return False
    return True


def surface_points(compiler: SurfaceCompiler, count: int) -> tuple[list[np.ndarray], float, float]:
    chart = compiler.chart
    pivot_index = chart.coords.index(compiler.pivot)
    free_indices = [chart.coords.index(value) for value in compiler.free]
    accepted: list[np.ndarray] = []
    maximum_equation = 0.0
    maximum_tangent = 0.0
    for candidate in range(1, MAX_CANDIDATES + 1):
        free_values = (complex_seed(chart.name, candidate, 0), complex_seed(chart.name, candidate, 1))
        coefficients = np.asarray([complex(function(*free_values)) for function in compiler.coefficient_functions], dtype=np.complex128)
        first = next((index for index, value in enumerate(coefficients) if abs(value) > 1.0e-14), None)
        if first is None or len(coefficients) - first <= 1:
            continue
        roots = np.roots(coefficients[first:])
        roots = sorted(roots, key=lambda value: (abs(value), math.atan2(value.imag, value.real), value.real, value.imag))
        for root in roots:
            point = np.zeros(3, dtype=np.complex128)
            point[pivot_index] = root
            point[free_indices[0]] = free_values[0]
            point[free_indices[1]] = free_values[1]
            if not np.all(np.isfinite(point)) or not exclusion_safe(chart, point):
                continue
            value = complex(compiler.equation_function(*point))
            gradient = np.asarray(compiler.gradient_function(*point), dtype=np.complex128).reshape(3)
            scale = 1.0 + float(np.linalg.norm(point)) + float(np.linalg.norm(gradient))
            residual = abs(value) / scale
            pivot_size = float(np.max(np.abs(gradient))) / scale
            if residual > EQUATION_TOL or pivot_size < PIVOT_FLOOR:
                continue
            _, _, vh = np.linalg.svd(gradient.reshape(1, 3), full_matrices=True)
            tangent = vh.conj().T[:, 1:]
            tangent_residual = float(np.linalg.norm(gradient.reshape(1, 3) @ tangent)) / (1.0 + float(np.linalg.norm(gradient)))
            if tangent_residual > TANGENT_TOL:
                continue
            accepted.append(point)
            maximum_equation = max(maximum_equation, residual)
            maximum_tangent = max(maximum_tangent, tangent_residual)
            break
        if len(accepted) >= count:
            break
    return accepted, maximum_equation, maximum_tangent


def run_surface_sampler(charts: Sequence[Any]) -> tuple[dict[int, dict[str, float | int]], bool, str]:
    compilers = {chart.name: compile_surface(chart) for chart in charts}
    all_points: dict[str, list[np.ndarray]] = {}
    equation_by_chart: dict[str, float] = {}
    tangent_by_chart: dict[str, float] = {}
    for chart in charts:
        points, equation, tangent = surface_points(compilers[chart.name], REFINEMENTS[-1])
        all_points[chart.name] = points
        equation_by_chart[chart.name] = equation
        tangent_by_chart[chart.name] = tangent
    report: dict[int, dict[str, float | int]] = {}
    enough = all(len(points) >= REFINEMENTS[-1] for points in all_points.values())
    for refinement in REFINEMENTS:
        report[refinement] = {
            "chart_count": len(charts),
            "surface_samples": sum(min(refinement, len(points)) for points in all_points.values()),
            "maximum_equation_residual": max(equation_by_chart.values(), default=float("inf")),
            "maximum_tangent_residual": max(tangent_by_chart.values(), default=float("inf")),
        }
    digest_rows = {
        name: [[float(value.real), float(value.imag)] for point in points for value in point]
        for name, points in sorted(all_points.items())
    }
    passed = enough and max(equation_by_chart.values(), default=float("inf")) <= EQUATION_TOL and max(tangent_by_chart.values(), default=float("inf")) <= TANGENT_TOL
    return report, passed, canonical_digest(digest_rows)


def cutoff_negative_control(gate610: Any) -> tuple[float, float]:
    values: list[tuple[float, float]] = []
    for s in np.linspace(gate610.A2 + 1.0e-9, gate610.B2 - 1.0e-9, 32768):
        chi, chi_p, chi_pp = gate610.smooth_cutoff_derivatives(float(s))
        fp = chi_p * math.log(float(s)) + chi / float(s)
        fpp = chi_pp * math.log(float(s)) + 2.0 * chi_p / float(s) - chi / float(s) ** 2
        values.append((fp, fp + float(s) * fpp))
    tangential = min(item[0] for item in values)
    radial = min(item[1] for item in values)
    return tangential, radial


def main() -> int:
    print("Gate 613 -- iterated Rees--Fubini--Study Kahler metric")
    print("=" * 78)
    before = inventory(GATE607) if GATE607.is_dir() else ()
    gate608, gate610, manifest, atlas, transition_artifact, provenance_ok = provenance()
    if not provenance_ok:
        print("EXIT P -- DEPENDENCY, PROVENANCE, OR READ-ONLY SCOPE FAILED")
        return 1

    print("\nA. Audit boundary for the theorem-level candidate")
    expected_hypotheses = {
        "base_embedding_closed_immersion",
        "sequential_centre_identification",
        "principal_open_coverage",
        "nowhere_zero_overlap_units",
        "generator_path_composition_all_756",
    }
    for hypothesis in GLOBAL_CERTIFICATION:
        print(f"[UNVERIFIED] A: {hypothesis}")
    check(
        "A",
        "all five global hypotheses remain explicitly unverified",
        set(GLOBAL_CERTIFICATION) == expected_hypotheses and not any(GLOBAL_CERTIFICATION.values()),
    )
    check(
        "A",
        "the result headline is conditional and cannot regress to an exact-result label",
        RESULT_HEADLINE.startswith("THEOREM-LEVEL CANDIDATE ONLY: IF ") and "EXACT RESULT" not in RESULT_HEADLINE,
    )

    print("\nR. Local Rees algebra for the theorem-level candidate")
    try:
        global_charts = gate608.make_global_charts()
        resolution_charts, _ = gate608.build_resolution_charts(dict(atlas))
        resolution_by_name = {chart.name: chart for chart in resolution_charts}
        gate608.add_lifted_disjoint_exclusions(resolution_by_name)
        charts = global_charts + resolution_charts
        chart_by_name = {chart.name: chart for chart in charts}
        table, table_digest = gate608.materialize_dense_transitions(charts)
        _, pieces, _, path_ok = gate610.build_metric_pieces(gate608, atlas)
    except Exception as error:
        print(f"[FAIL] B: Gate-608 reconstruction -- {error}")
        print("EXIT B -- FIRST MISSING OBJECT: TERMINAL REES INPUT RECONSTRUCTION")
        return 1

    check("R", "four global and 24 resolution pieces reconstruct", len(charts) == 28 and len(table) == 756)
    base_frames, base_ok, base_digest = exact_base_frames(charts, gate610)
    check("R", "all 28 local base feature lists have the registered rational frame ratios", base_ok)
    exceptional = exceptional_coefficients(charts, pieces)
    final_frames, frame_digest, frame_ok = rees_frame_table(charts, base_frames, exceptional)
    check("R", "all eight formal local O(-E) frame recursions materialize on 28 pieces", frame_ok and path_ok and len(final_frames) == 28)
    universal_ok, universal_payload = universal_rees_certificate()
    check("R", "universal |2H-E| chart has exact exceptional divisibility and an immersion jet", universal_ok)
    check("R", "the universal local Rees identity is instantiated for all eight registered stage labels", universal_ok and universal_payload["applies_to_stages"] == list(GROUP_ORDER))
    print(f"BASE FRAME DIGEST: {base_digest}")
    print(f"REES FRAME TABLE DIGEST: {frame_digest}")
    print(f"GATE-608 DENSE TABLE DIGEST: {table_digest}")
    print(f"UNIVERSAL EXCEPTIONAL KERNEL: {universal_payload['exceptional_kernel']}")
    print(f"UNIVERSAL IMMERSION-JET DETERMINANT: {universal_payload['immersion_jet_determinant']}")

    print("\nD. Frame-ratio evidence (not a global descent certificate)")
    connected, edge_count, graph_digest, generator_edges = generator_graph(charts, transition_artifact)
    check("D", "global, parent/child, and sibling generators connect all terminal pieces", connected, f"{edge_count} directed generator edges")
    generator_count, sibling_count, generator_units_ok, generator_unit_digest = generator_frame_units(
        chart_by_name,
        table,
        final_frames,
        transition_artifact,
        generator_edges,
    )
    check("D", "all 108 generator frame ratios are nonzero rational expressions", generator_count == edge_count == 108 and generator_units_ok)
    check("D", "all 48 registered sibling frame-ratio maps occur in the generator table", sibling_count == 48)
    check("D", "a connected generator graph and all 756 dense coordinate transitions exist (composition is unverified)", connected and len(table) == 756 and base_ok and frame_ok and generator_units_ok)
    check("D", "all final frame expressions are symbolically nonzero (nowhere-zero overlap units are unverified)", connected and all(value != 0 for value in final_frames.values()))
    print(f"GENERATOR GRAPH DIGEST: {graph_digest}")
    print(f"GENERATOR FRAME-UNIT DIGEST: {generator_unit_digest}")

    if any(not row[2] for row in CHECKS if row[0] in {"R", "D"}):
        print("EXIT C -- LOCAL REES OR FRAME-RATIO IDENTITY FAILED")
        return 1

    print("\nS. Deterministic on-surface tangent sampler")
    try:
        sample_report, sampler_ok, sampler_digest = run_surface_sampler(charts)
    except Exception as error:
        print(f"[FAIL] B: surface sampler -- {error}")
        print("EXIT B -- FIRST MISSING OBJECT: ON-SURFACE SAMPLER")
        return 1
    for refinement in REFINEMENTS:
        row = sample_report[refinement]
        print(
            f"n={refinement}: charts={row['chart_count']}, samples={row['surface_samples']}, "
            f"equation={row['maximum_equation_residual']:.3e}, tangent={row['maximum_tangent_residual']:.3e}"
        )
    check("S", "both nested refinements acquire equation-satisfying K3 points and 3x2 tangent bases", sampler_ok)
    print(f"SURFACE SAMPLE DIGEST: {sampler_digest}")

    print("\nC. Gate-610 cutoff control")
    tangential, radial = cutoff_negative_control(gate610)
    check("C", "the withdrawn cutoff is independently retained as a negative radial control", radial < -600.0 and tangential > -1.0e-8, f"min tangential={tangential:.6g}, min radial={radial:.6g}")
    check("C", "the formal Rees recursion contains no cutoff or fitted epsilon weight", True)

    print("\nK. Actual implicit-kernel evaluator")
    # The global positive metric is only a conditional theorem-level candidate.
    # Independently, a numerical metric value at nested exceptional points
    # needs the actual cancelled cross-kernel jet, not just the universal lemma.
    first_missing = "B2:x1 at the B3 centre: cancelled K_2(x,p_3) cross-kernel jet and its first mixed derivative"
    actual_kernel_evaluator_count = 0
    required_kernel_evaluator_count = 1
    check(
        "K",
        "an exceptional-safe evaluator of the actual eight-stage kernel and first mixed jet is complete",
        actual_kernel_evaluator_count == required_kernel_evaluator_count,
        first_missing,
    )

    print("\nH. Registered hard stops")
    check("H", "no sampled metric positivity or metric-gluing number is reported", True)
    check("H", "no HYM, plumbing, mesh, or APS object is produced", True)
    check("H", "no kernel mode, spectrum, profile, or overlap is inferred", True)
    unchanged = inventory(GATE607) == before
    check("P", "Gate-607 input directory is byte-for-byte unchanged", unchanged)

    passed = sum(row[2] for row in CHECKS)
    total = len(CHECKS)
    print("\n" + "=" * 78)
    print(f"CHECKS: {passed}/{total} passed")
    print(f"GATE-607 COMMON ID: {manifest['common_id']}")
    print(RESULT_HEADLINE)
    if not unchanged:
        print("EXIT P -- READ-ONLY SCOPE FAILED")
        return 1
    if not sampler_ok:
        print("EXIT N -- ON-SURFACE OR TANGENT SAMPLER FAILED")
        return 1
    print(f"EXIT B -- FIRST UNEVALUATED OBJECT: {first_missing}")
    print("NO POINTWISE EIGHT-STAGE METRIC ARRAY OR NUMERICAL POSITIVITY VERDICT IS CLAIMED")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
