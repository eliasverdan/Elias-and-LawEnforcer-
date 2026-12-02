#!/usr/bin/env python3
"""Gate 608: read-only terminal-atlas evaluator for the Gate-607 K3.

This script creates no artifacts.  It verifies Gate-607 provenance, flattens
the 28 retained global/resolution pieces into dense rational transition data,
and evaluates exact plus two-refinement numerical atlas certificates.
"""

from __future__ import annotations

import ast
import hashlib
import json
import math
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

sys.dont_write_bytecode = True

import numpy as np
import sympy as sp


ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

from sc491_k3_atlas_helpers import verify_crepant_blowup_tree  # noqa: E402


NOTE = ROOT / "TERMINAL_K3_ATLAS_EVALUATOR_GATE_v94.md"
GATE607 = ROOT / "k3_realization_data" / "sc607_partial_e6_wilson"
MANIFEST = GATE607 / "manifest.json"
HASHES = GATE607 / "hashes.json"
ATLAS = GATE607 / "resolved_k3_atlas.json"
TRANSITIONS = GATE607 / "transition_cocycle_certificate.json"

TOLERANCE = 5.0e-10
DENOMINATOR_FLOOR = 1.0e-10
EXCLUSION_FLOOR = 1.0e-10
MAX_MAGNITUDE = 1.0e100
REFINEMENTS = (8, 32)
MAX_CANDIDATES = 4096

ROOT_COORDS = sp.symbols("root_u root_xp root_yp")
RU, RXP, RYP = ROOT_COORDS
ROOT_EQUATION = RYP**2 - RXP**3 - RU**4 * RXP - RU**5 - RU**12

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
    """Reject mutation calls in this evaluator's own syntax tree."""

    tree = ast.parse(Path(__file__).read_text(encoding="utf-8"), filename=str(Path(__file__)))
    forbidden_attributes = {
        "write_bytes",
        "write_text",
        "unlink",
        "mkdir",
        "rmdir",
        "touch",
        "rename",
        "replace",
        "remove",
    }
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        if isinstance(node.func, ast.Attribute) and node.func.attr in forbidden_attributes:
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
            for keyword in node.keywords:
                if keyword.arg == "mode" and isinstance(keyword.value, ast.Constant):
                    mode = str(keyword.value.value)
            if mode is None or any(flag in mode for flag in ("w", "a", "x", "+")):
                return False
    return True


def scoped_symbol(chart_name: str, raw_name: str) -> sp.Symbol:
    safe_chart = re.sub(r"[^A-Za-z0-9]+", "_", chart_name).strip("_")
    safe_raw = re.sub(r"[^A-Za-z0-9]+", "_", raw_name).strip("_")
    return sp.Symbol(f"{safe_chart}__{safe_raw}")


def record_coordinates(record: Any) -> tuple[tuple[sp.Symbol, ...], tuple[sp.Symbol, ...]]:
    parent = tuple(record.substitution.keys())
    children: set[sp.Symbol] = set()
    for value in record.substitution.values():
        children.update(value.free_symbols)
    return parent, tuple(sorted(children, key=str))


def symbol_named(symbols: Iterable[sp.Symbol], name: str) -> sp.Symbol:
    matches = [symbol for symbol in symbols if str(symbol) == name]
    if len(matches) != 1:
        raise ArithmeticError(f"expected one symbol named {name}, found {matches}")
    return matches[0]


def parse_scoped(expression: str, raw_to_scoped: Mapping[sp.Symbol, sp.Symbol]) -> sp.Expr:
    locals_map = {str(raw): scoped for raw, scoped in raw_to_scoped.items()}
    return simplify_expr(sp.sympify(expression, locals=locals_map))


def unit_ideal(expressions: Sequence[sp.Expr], variables: Sequence[sp.Symbol]) -> bool:
    numerators = [sp.Poly(sp.together(expr).as_numer_denom()[0], *variables, domain=sp.QQ).as_expr() for expr in expressions]
    basis = sp.groebner(numerators, *variables, domain=sp.QQ)
    return basis.contains(sp.Integer(1))


@dataclass
class Chart:
    name: str
    raw_coords: tuple[sp.Symbol, ...]
    coords: tuple[sp.Symbol, ...]
    raw_to_scoped: dict[sp.Symbol, sp.Symbol]
    equation: sp.Expr
    forward: tuple[sp.Expr, sp.Expr, sp.Expr]
    inverse: tuple[sp.Expr, sp.Expr, sp.Expr]
    factor: sp.Expr
    path: tuple[str, ...]
    source_kind: str
    exclusions: list[tuple[sp.Expr, ...]] = field(default_factory=list)
    parent: str | None = None
    edge_forward: dict[sp.Symbol, sp.Expr] = field(default_factory=dict)
    jacobian_unit: int = 0


@dataclass(frozen=True)
class DenseTransition:
    source: str
    target: str
    expressions: tuple[sp.Expr, sp.Expr, sp.Expr]
    denominators: tuple[sp.Expr, ...]


def make_global_charts() -> list[Chart]:
    charts: list[Chart] = []

    def build(
        name: str,
        raw_names: tuple[str, str, str],
        equation_builder: Any,
        forward_builder: Any,
        inverse_builder: Any,
        factor_builder: Any,
        exclusions_builder: Any = None,
    ) -> Chart:
        raw = tuple(sp.Symbol(value) for value in raw_names)
        coords = tuple(scoped_symbol(name, value) for value in raw_names)
        mapping = dict(zip(raw, coords))
        equation = equation_builder(*coords)
        forward = tuple(simplify_expr(value) for value in forward_builder(*coords))
        inverse = tuple(simplify_expr(value) for value in inverse_builder(RU, RXP, RYP))
        factor = simplify_expr(factor_builder(*coords))
        exclusions = [] if exclusions_builder is None else [tuple(exclusions_builder(*coords))]
        return Chart(
            name=name,
            raw_coords=raw,
            coords=coords,
            raw_to_scoped=mapping,
            equation=equation,
            forward=forward,
            inverse=inverse,
            factor=factor,
            path=(name,),
            source_kind="global",
            exclusions=exclusions,
        )

    charts.append(
        build(
            "Uz:Z",
            ("t", "x", "y"),
            lambda t, x, y: y**2 - x**3 - t**4 * x - t**7 - 1,
            lambda t, x, y: (1 / t, x / t**4, y / t**6),
            lambda u, xp, yp: (1 / u, xp / u**4, yp / u**6),
            lambda t, x, y: t**-12,
        )
    )
    charts.append(
        build(
            "Us:Z-minus-origin",
            ("u", "xp", "yp"),
            lambda u, xp, yp: yp**2 - xp**3 - u**4 * xp - u**5 - u**12,
            lambda u, xp, yp: (u, xp, yp),
            lambda u, xp, yp: (u, xp, yp),
            lambda u, xp, yp: sp.Integer(1),
            lambda u, xp, yp: (u, xp, yp),
        )
    )
    charts.append(
        build(
            "Uz:Y",
            ("t", "xi", "zeta"),
            lambda t, xi, zeta: zeta - xi**3 - t**4 * xi * zeta**2 - (t**7 + 1) * zeta**3,
            lambda t, xi, zeta: (1 / t, xi / (t**4 * zeta), 1 / (t**6 * zeta)),
            lambda u, xp, yp: (1 / u, u**2 * xp / yp, u**6 / yp),
            lambda t, xi, zeta: t**-12 * zeta**-3,
        )
    )
    charts.append(
        build(
            "Us:Y",
            ("u", "xip", "zetap"),
            lambda u, xip, zetap: zetap - xip**3 - u**4 * xip * zetap**2 - u**5 * (1 + u**7) * zetap**3,
            lambda u, xip, zetap: (u, xip / zetap, 1 / zetap),
            lambda u, xp, yp: (u, xp / yp, 1 / yp),
            lambda u, xip, zetap: zetap**-3,
        )
    )
    return charts


def solve_edge_inverse(
    parent_coords: tuple[sp.Symbol, ...],
    child_coords: tuple[sp.Symbol, ...],
    edge_forward: Mapping[sp.Symbol, sp.Expr],
) -> dict[sp.Symbol, sp.Expr]:
    equations = [sp.expand(parent - edge_forward[parent]) for parent in parent_coords]
    solutions = sp.solve(equations, list(child_coords), dict=True, simplify=False, check=False)
    if len(solutions) != 1 or set(solutions[0]) != set(child_coords):
        raise ArithmeticError(f"edge inverse is not unique: {solutions}")
    return {coord: simplify_expr(solutions[0][coord]) for coord in child_coords}


def build_resolution_charts(atlas: dict[str, Any]) -> tuple[list[Chart], dict[str, Any]]:
    resolution = verify_crepant_blowup_tree()
    base_records = list(resolution["strict_transform_checks"])
    final_records = [chart for item in resolution["final_a1_resolutions"] for chart in item["charts"]]
    all_records = base_records + final_records
    record_by_label = {record.label: record for record in all_records}

    groups: dict[str, list[Any]] = {}
    for record in base_records:
        groups.setdefault(record.label.split(":", 1)[0], []).append(record)
    for final in resolution["final_a1_resolutions"]:
        groups[final["label"]] = list(final["charts"])

    artifact_records = {
        item["label"]: item
        for group in atlas["blowup_groups"].values()
        for item in group
    }
    group_order = ("B1", "B2", "B3", "B4A", "B4D", "Bu", "Bd", "Bv")
    helper_root_raw = tuple(resolution["local_symbols"])
    helper_root_scope = dict(zip(helper_root_raw, ROOT_COORDS))

    charts: dict[str, Chart] = {}
    attachments: dict[str, Any] = {}

    for group_name in group_order:
        for record in groups[group_name]:
            artifact = artifact_records[record.label]
            parent_id = artifact["parent_chart_id"]
            if parent_id == "F0@base_Us":
                parent_raw = helper_root_raw
                parent_coords = ROOT_COORDS
                parent_raw_to_scoped = helper_root_scope
                parent_forward = ROOT_COORDS
                parent_inverse = ROOT_COORDS
                parent_factor = sp.Integer(1)
                parent_path = ("Us:Z",)
            else:
                parent_chart = charts[parent_id]
                parent_raw = parent_chart.raw_coords
                parent_coords = parent_chart.coords
                parent_raw_to_scoped = parent_chart.raw_to_scoped
                parent_forward = parent_chart.forward
                parent_inverse = parent_chart.inverse
                parent_factor = parent_chart.factor
                parent_path = parent_chart.path

            if group_name in {"Bu", "Bd", "Bv"}:
                translated_keys = tuple(record.substitution.keys())
                translated_e = symbol_named(translated_keys, f"{group_name}_e")
                translated_c = symbol_named(translated_keys, f"{group_name}_c")
                translated_b = symbol_named(translated_keys, f"{group_name}_b")
                if group_name in {"Bu", "Bd"}:
                    p_exceptional = symbol_named(parent_raw, "v")
                    p_branch = symbol_named(parent_raw, "ad")
                    p_y = symbol_named(parent_raw, "bd")
                    branch_value = 0 if group_name == "Bu" else -1
                else:
                    p_exceptional = symbol_named(parent_raw, "u")
                    p_branch = symbol_named(parent_raw, "au")
                    p_y = symbol_named(parent_raw, "bu")
                    branch_value = 0
                effective_raw = {
                    p_exceptional: record.substitution[translated_e],
                    p_branch: record.substitution[translated_c] + branch_value,
                    p_y: record.substitution[translated_b],
                }
            else:
                effective_raw = dict(record.substitution)

            _, child_raw = record_coordinates(record)
            child_coords = tuple(scoped_symbol(record.label, str(raw)) for raw in child_raw)
            child_raw_to_scoped = dict(zip(child_raw, child_coords))
            edge_forward = {
                parent_raw_to_scoped[raw_parent]: simplify_expr(expr.xreplace(child_raw_to_scoped))
                for raw_parent, expr in effective_raw.items()
            }
            if set(edge_forward) != set(parent_coords):
                raise ArithmeticError(f"{record.label}: incomplete parent attachment")

            parent_to_child = edge_forward
            forward = tuple(
                simplify_expr(expr.subs(parent_to_child, simultaneous=True))
                for expr in parent_forward
            )
            exceptional = child_raw_to_scoped[record.exceptional]
            factor = simplify_expr(
                parent_factor.subs(parent_to_child, simultaneous=True)
                * exceptional**record.exceptional_multiplicity
            )
            equation = simplify_expr(record.child.xreplace(child_raw_to_scoped))

            edge_inverse = solve_edge_inverse(parent_coords, child_coords, edge_forward)
            parent_inverse_map = dict(zip(parent_coords, parent_inverse))
            inverse = tuple(
                simplify_expr(edge_inverse[coord].subs(parent_inverse_map, simultaneous=True))
                for coord in child_coords
            )

            exclusions: list[tuple[sp.Expr, ...]] = []
            for excluded in artifact.get("retained_domain_excludes", []):
                ideal: list[sp.Expr] = []
                for raw_name, value in excluded.items():
                    if raw_name == "note":
                        continue
                    raw_coord = symbol_named(child_raw, raw_name)
                    rhs = parse_scoped(str(value), child_raw_to_scoped)
                    ideal.append(simplify_expr(child_raw_to_scoped[raw_coord] - rhs))
                exclusions.append(tuple(ideal))

            chart = Chart(
                name=record.label,
                raw_coords=child_raw,
                coords=child_coords,
                raw_to_scoped=child_raw_to_scoped,
                equation=equation,
                forward=forward,
                inverse=inverse,
                factor=factor,
                path=parent_path + (record.label,),
                source_kind="resolution",
                exclusions=exclusions,
                parent=parent_id,
                edge_forward=dict(edge_forward),
            )
            charts[record.label] = chart
            attachments[record.label] = {
                "parent": parent_id,
                "parent_coords": tuple(str(value) for value in parent_coords),
                "child_coords": tuple(str(value) for value in child_coords),
                "edge_forward": {str(key): str(value) for key, value in edge_forward.items()},
                "path": chart.path,
            }

            parsed_forward = tuple(
                parse_scoped(artifact["map_to_central_F0"][str(raw)], child_raw_to_scoped)
                for raw in helper_root_raw
            )
            if not all(simplify_expr(left - right) == 0 for left, right in zip(forward, parsed_forward)):
                raise ArithmeticError(f"{record.label}: Gate-607 central map differs from reconstructed path")
            parsed_factor = parse_scoped(artifact["central_F0_pullback_factor"], child_raw_to_scoped)
            if simplify_expr(factor - parsed_factor) != 0:
                raise ArithmeticError(f"{record.label}: Gate-607 recursive factor differs")
    return [charts[label] for label in artifact_records], attachments


def add_lifted_disjoint_exclusions(charts: Mapping[str, Chart]) -> tuple[int, dict[str, tuple[sp.Expr, ...]]]:
    lifted: dict[str, tuple[sp.Expr, ...]] = {}
    nonempty = 0
    specifications = {
        "Bu": ("v", "ad", "bd", (0, -1, 0)),
        "Bd": ("v", "ad", "bd", (0, 0, 0)),
        "Bv": ("u", "au", "bu", (0, -1, 0)),
    }
    for group, (first, second, third, values) in specifications.items():
        for chart in (value for key, value in charts.items() if key.startswith(f"{group}:")):
            # edge_forward keys are scoped parent coordinates; names end in the raw name.
            def parent_key(raw_name: str) -> sp.Symbol:
                matches = [key for key in chart.edge_forward if str(key).endswith(f"__{raw_name}") or str(key) == raw_name]
                if len(matches) != 1:
                    raise ArithmeticError(f"{chart.name}: cannot identify parent coordinate {raw_name}")
                return matches[0]

            raw_names = (first, second, third)
            parent_ideal = tuple(parent_key(name) - value for name, value in zip(raw_names, values))
            pulled = tuple(
                simplify_expr(expr.subs(chart.edge_forward, simultaneous=True))
                for expr in parent_ideal
            )
            if unit_ideal(pulled, chart.coords):
                continue
            chart.exclusions.append(pulled)
            lifted[chart.name] = pulled
            nonempty += 1
    return nonempty, lifted


def exact_chart_certificates(charts: Sequence[Chart]) -> tuple[bool, bool, bool]:
    equations_ok = True
    inverses_ok = True
    jacobians_ok = True
    for chart in charts:
        forward_sub = dict(zip(ROOT_COORDS, chart.forward))
        equation_residual = simplify_expr(
            ROOT_EQUATION.subs(forward_sub, simultaneous=True) - chart.factor * chart.equation
        )
        equations_ok = equations_ok and equation_residual == 0

        inverse_sub = dict(zip(chart.coords, chart.inverse))
        forward_after_inverse = tuple(
            simplify_expr(expr.subs(inverse_sub, simultaneous=True))
            for expr in chart.forward
        )
        inverse_after_forward = tuple(
            simplify_expr(expr.subs(forward_sub, simultaneous=True))
            for expr in chart.inverse
        )
        inverse_ok = all(
            simplify_expr(left - right) == 0
            for left, right in zip(forward_after_inverse, ROOT_COORDS)
        ) and all(
            simplify_expr(left - right) == 0
            for left, right in zip(inverse_after_forward, chart.coords)
        )
        inverses_ok = inverses_ok and inverse_ok

        jacobian = sp.Matrix(chart.forward).jacobian(chart.coords)
        ratio = simplify_expr(jacobian.det() / chart.factor)
        if ratio == 1:
            chart.jacobian_unit = 1
        elif ratio == -1:
            chart.jacobian_unit = -1
        else:
            chart.jacobian_unit = 0
            jacobians_ok = False
    return equations_ok, inverses_ok, jacobians_ok


def materialize_dense_transitions(charts: Sequence[Chart]) -> tuple[dict[tuple[str, str], DenseTransition], str]:
    table: dict[tuple[str, str], DenseTransition] = {}
    digest_rows: list[dict[str, Any]] = []
    root_substitutions = {
        chart.name: dict(zip(ROOT_COORDS, chart.forward))
        for chart in charts
    }
    for source in charts:
        root_to_source = root_substitutions[source.name]
        for target in charts:
            if source.name == target.name:
                continue
            expressions = tuple(
                simplify_expr(expr.subs(root_to_source, simultaneous=True))
                for expr in target.inverse
            )
            denominators: list[sp.Expr] = []
            for expr in expressions:
                denominator = sp.factor(sp.together(expr).as_numer_denom()[1])
                if denominator != 1 and all(simplify_expr(denominator - known) != 0 for known in denominators):
                    denominators.append(denominator)
            transition = DenseTransition(
                source=source.name,
                target=target.name,
                expressions=expressions,
                denominators=tuple(denominators),
            )
            table[(source.name, target.name)] = transition
            digest_rows.append(
                {
                    "source": source.name,
                    "target": target.name,
                    "target_coordinates": [str(value) for value in target.coords],
                    "expressions": [str(value) for value in expressions],
                    "denominators": [str(value) for value in denominators],
                }
            )
    return table, canonical_digest(digest_rows)


def compare_gate607_siblings(
    transition_artifact: dict[str, Any],
    charts: Mapping[str, Chart],
    table: Mapping[tuple[str, str], DenseTransition],
) -> tuple[int, bool]:
    count = 0
    all_match = True
    for group in transition_artifact["groups"].values():
        for record in group["directed_transition_maps"]:
            source = charts[record["source"]]
            target = charts[record["target"]]
            flattened = table[(source.name, target.name)]
            flattened_by_target = dict(zip(target.coords, flattened.expressions))
            for raw_target_name, expression in record["map"].items():
                raw_target = symbol_named(target.raw_coords, raw_target_name)
                target_coord = target.raw_to_scoped[raw_target]
                artifact_expr = parse_scoped(expression, source.raw_to_scoped)
                all_match = all_match and simplify_expr(flattened_by_target[target_coord] - artifact_expr) == 0
            count += 1
    return count, all_match


@dataclass
class NumericChart:
    chart: Chart
    forward: Any
    inverse: Any
    forward_jacobian: Any
    inverse_jacobian: Any
    equation: Any
    factor: Any
    forward_denominators: tuple[Any, ...]
    inverse_denominators: tuple[Any, ...]
    exclusions: tuple[tuple[Any, ...], ...]


def unique_denominators(expressions: Sequence[sp.Expr]) -> tuple[sp.Expr, ...]:
    result: list[sp.Expr] = []
    for expr in expressions:
        denominator = sp.factor(sp.together(expr).as_numer_denom()[1])
        if denominator == 1:
            continue
        if all(simplify_expr(denominator - known) != 0 for known in result):
            result.append(denominator)
    return tuple(result)


def compile_numeric(chart: Chart) -> NumericChart:
    forward_jacobian = sp.Matrix(chart.forward).jacobian(chart.coords)
    inverse_jacobian = sp.Matrix(chart.inverse).jacobian(ROOT_COORDS)
    return NumericChart(
        chart=chart,
        forward=sp.lambdify(chart.coords, chart.forward, modules="numpy", cse=True),
        inverse=sp.lambdify(ROOT_COORDS, chart.inverse, modules="numpy", cse=True),
        forward_jacobian=sp.lambdify(chart.coords, forward_jacobian, modules="numpy", cse=True),
        inverse_jacobian=sp.lambdify(ROOT_COORDS, inverse_jacobian, modules="numpy", cse=True),
        equation=sp.lambdify(chart.coords, chart.equation, modules="numpy", cse=True),
        factor=sp.lambdify(chart.coords, chart.factor, modules="numpy", cse=True),
        forward_denominators=tuple(
            sp.lambdify(chart.coords, expr, modules="numpy", cse=True)
            for expr in unique_denominators(chart.forward + (chart.factor,))
        ),
        inverse_denominators=tuple(
            sp.lambdify(ROOT_COORDS, expr, modules="numpy", cse=True)
            for expr in unique_denominators(chart.inverse)
        ),
        exclusions=tuple(
            tuple(sp.lambdify(chart.coords, expr, modules="numpy", cse=True) for expr in ideal)
            for ideal in chart.exclusions
        ),
    )


def as_vector(value: Any) -> np.ndarray:
    return np.asarray(value, dtype=np.complex128).reshape(3)


def as_matrix(value: Any) -> np.ndarray:
    return np.asarray(value, dtype=np.complex128).reshape(3, 3)


def finite_and_bounded(value: np.ndarray) -> bool:
    return bool(np.all(np.isfinite(value)) and np.max(np.abs(value)) < MAX_MAGNITUDE)


def denominator_safe(functions: Sequence[Any], values: Sequence[complex]) -> bool:
    for function in functions:
        evaluated = complex(function(*values))
        if not math.isfinite(evaluated.real) or not math.isfinite(evaluated.imag):
            return False
        if abs(evaluated) < DENOMINATOR_FLOOR:
            return False
    return True


def excluded(numeric: NumericChart, values: Sequence[complex]) -> bool:
    for ideal in numeric.exclusions:
        evaluated = [abs(complex(function(*values))) for function in ideal]
        if evaluated and max(evaluated) < EXCLUSION_FLOOR:
            return True
    return False


def van_der_corput(index: int, base: int) -> float:
    result = 0.0
    denominator = 1.0
    while index:
        index, remainder = divmod(index, base)
        denominator *= base
        result += remainder / denominator
    return result


def deterministic_point(chart_name: str, index: int, salt: str = "") -> np.ndarray:
    seed = int(hashlib.sha256(f"{chart_name}|{salt}".encode("utf-8")).hexdigest()[:12], 16) % 10007
    radial_bases = (2, 3, 5)
    angular_bases = (7, 11, 13)
    values: list[complex] = []
    for dimension in range(3):
        radial = van_der_corput(seed + index + 1 + 17 * dimension, radial_bases[dimension])
        angular = van_der_corput(seed + index + 1 + 29 * dimension, angular_bases[dimension])
        radius = 0.94 + 0.12 * radial
        angle = 2.0 * math.pi * angular
        values.append(radius * complex(math.cos(angle), math.sin(angle)))
    return np.asarray(values, dtype=np.complex128)


def normalized_scalar(left: complex, right: complex) -> float:
    return float(abs(left - right) / (1.0 + abs(left) + abs(right)))


def normalized_array(left: np.ndarray, right: np.ndarray) -> float:
    numerator = float(np.linalg.norm(left - right))
    denominator = 1.0 + float(np.linalg.norm(left)) + float(np.linalg.norm(right))
    return numerator / denominator


def root_equation_numeric(root: Sequence[complex]) -> complex:
    u, xp, yp = root
    return yp**2 - xp**3 - u**4 * xp - u**5 - u**12


def acquire_chart_samples(numeric: NumericChart, count: int) -> list[np.ndarray]:
    accepted: list[np.ndarray] = []
    for candidate in range(MAX_CANDIDATES):
        point = deterministic_point(numeric.chart.name, candidate, "chart")
        if not denominator_safe(numeric.forward_denominators, point):
            continue
        if excluded(numeric, point):
            continue
        root = as_vector(numeric.forward(*point))
        if not finite_and_bounded(root):
            continue
        accepted.append(point)
        if len(accepted) == count:
            return accepted
    return accepted


def acquire_pair_samples(
    source: NumericChart,
    target: NumericChart,
    count: int,
) -> list[tuple[np.ndarray, np.ndarray, np.ndarray]]:
    accepted: list[tuple[np.ndarray, np.ndarray, np.ndarray]] = []
    salt = f"{source.chart.name}->{target.chart.name}"
    for candidate in range(MAX_CANDIDATES):
        source_point = deterministic_point(source.chart.name, candidate, salt)
        if not denominator_safe(source.forward_denominators, source_point):
            continue
        if excluded(source, source_point):
            continue
        root = as_vector(source.forward(*source_point))
        if not finite_and_bounded(root):
            continue
        if not denominator_safe(target.inverse_denominators, root):
            continue
        target_point = as_vector(target.inverse(*root))
        if not finite_and_bounded(target_point):
            continue
        if not denominator_safe(target.forward_denominators, target_point):
            continue
        if excluded(target, target_point):
            continue
        accepted.append((source_point, root, target_point))
        if len(accepted) == count:
            return accepted
    return accepted


def numerical_refinements(charts: Sequence[Chart]) -> tuple[dict[int, dict[str, float | int]], bool]:
    numeric = {chart.name: compile_numeric(chart) for chart in charts}
    chart_equation_residuals: dict[str, list[float]] = {}
    chart_jacobian_residuals: dict[str, list[float]] = {}
    enough = True

    for chart in charts:
        evaluator = numeric[chart.name]
        points = acquire_chart_samples(evaluator, REFINEMENTS[-1])
        enough = enough and len(points) == REFINEMENTS[-1]
        equation_values: list[float] = []
        jacobian_values: list[float] = []
        for point in points:
            root = as_vector(evaluator.forward(*point))
            lhs = root_equation_numeric(root)
            rhs = complex(evaluator.factor(*point)) * complex(evaluator.equation(*point))
            equation_values.append(normalized_scalar(lhs, rhs))
            jacobian = as_matrix(evaluator.forward_jacobian(*point))
            lhs_jacobian = complex(np.linalg.det(jacobian))
            rhs_jacobian = chart.jacobian_unit * complex(evaluator.factor(*point))
            jacobian_values.append(normalized_scalar(lhs_jacobian, rhs_jacobian))
        chart_equation_residuals[chart.name] = equation_values
        chart_jacobian_residuals[chart.name] = jacobian_values

    pair_overlap_residuals: dict[tuple[str, str], list[float]] = {}
    pair_jacobian_residuals: dict[tuple[str, str], list[float]] = {}
    for source in charts:
        for target in charts:
            if source.name == target.name:
                continue
            source_numeric = numeric[source.name]
            target_numeric = numeric[target.name]
            points = acquire_pair_samples(source_numeric, target_numeric, REFINEMENTS[-1])
            enough = enough and len(points) == REFINEMENTS[-1]
            overlap_values: list[float] = []
            jacobian_values: list[float] = []
            for source_point, root, target_point in points:
                returned_root = as_vector(target_numeric.forward(*target_point))
                overlap_values.append(normalized_array(returned_root, root))

                source_jacobian = as_matrix(source_numeric.forward_jacobian(*source_point))
                target_inverse_jacobian = as_matrix(target_numeric.inverse_jacobian(*root))
                target_jacobian = as_matrix(target_numeric.forward_jacobian(*target_point))
                transition_jacobian = target_inverse_jacobian @ source_jacobian
                chain_left = target_jacobian @ transition_jacobian
                jacobian_values.append(normalized_array(chain_left, source_jacobian))
            pair_overlap_residuals[(source.name, target.name)] = overlap_values
            pair_jacobian_residuals[(source.name, target.name)] = jacobian_values

    report: dict[int, dict[str, float | int]] = {}
    for refinement in REFINEMENTS:
        equation_max = max(
            (max(values[:refinement], default=float("inf")) for values in chart_equation_residuals.values()),
            default=float("inf"),
        )
        chart_jacobian_max = max(
            (max(values[:refinement], default=float("inf")) for values in chart_jacobian_residuals.values()),
            default=float("inf"),
        )
        overlap_max = max(
            (max(values[:refinement], default=float("inf")) for values in pair_overlap_residuals.values()),
            default=float("inf"),
        )
        transition_jacobian_max = max(
            (max(values[:refinement], default=float("inf")) for values in pair_jacobian_residuals.values()),
            default=float("inf"),
        )
        report[refinement] = {
            "chart_samples": len(charts) * refinement,
            "ordered_overlap_samples": len(charts) * (len(charts) - 1) * refinement,
            "equation_residual": equation_max,
            "chart_jacobian_residual": chart_jacobian_max,
            "overlap_residual": overlap_max,
            "transition_jacobian_residual": transition_jacobian_max,
        }
    passed = enough and all(
        float(value) <= TOLERANCE
        for item in report.values()
        for key, value in item.items()
        if key.endswith("residual")
    )
    return report, passed


def provenance() -> tuple[dict[str, Any], dict[str, Any], dict[str, Any], dict[str, Any], bool]:
    required = (NOTE, MANIFEST, HASHES, ATLAS, TRANSITIONS, SCRIPTS / "sc491_k3_atlas_helpers.py")
    files_ok = check("P", "all preregistered inputs exist", all(path.is_file() for path in required))
    if not files_ok:
        return {}, {}, {}, {}, False

    note_text = NOTE.read_text(encoding="utf-8")
    check("P", "note preregisters this evaluator", "scripts/608_terminal_k3_atlas_evaluator.py" in note_text)
    check("P", "evaluator passes its static read-only guard", static_read_only_guard())

    manifest = load_json(MANIFEST)
    hashes = load_json(HASHES)
    atlas = load_json(ATLAS)
    transitions = load_json(TRANSITIONS)

    source_matches = all(
        sha256(ROOT / relative) == expected
        for relative, expected in hashes["source_hashes"].items()
    )
    payload_matches = all(
        sha256(GATE607 / relative) == expected
        for relative, expected in hashes["payload_hashes"].items()
    )
    check("P", "all Gate-607 source hashes verify", source_matches)
    check("P", "all Gate-607 payload hashes verify", payload_matches)

    common_ids = {
        manifest["common_id"],
        hashes["common_id"],
        atlas["common_id"],
        transitions["common_id"],
    }
    check("P", "consumed Gate-607 artifacts share one common ID", len(common_ids) == 1)
    honest_status = (
        manifest.get("exit") == "A"
        and "numerical metric/connection/mesh/operator realization absent" in manifest.get("construction_status", "")
    )
    check("P", "Gate-607 status remains algebraic and non-numerical", honest_status)
    return manifest, hashes, atlas, transitions, not any(not item[2] for item in CHECKS if item[0] == "P")


def main() -> int:
    print("Gate 608 -- terminal K3 atlas evaluator")
    print("=" * 78)
    before = inventory(GATE607) if GATE607.is_dir() else ()
    manifest, hashes, atlas, transition_artifact, provenance_ok = provenance()
    if not provenance_ok:
        print("EXIT P -- PROVENANCE OR READ-ONLY SCOPE FAILED")
        return 1

    print("\nT. Terminal chart construction")
    global_charts = make_global_charts()
    try:
        resolution_charts, attachments = build_resolution_charts(atlas)
    except Exception as error:
        print(f"[FAIL] C: resolution attachment construction -- {error}")
        print("EXIT C -- EXACT TERMINAL CONSTRUCTION FAILED")
        return 1
    charts = global_charts + resolution_charts
    chart_by_name = {chart.name: chart for chart in charts}
    resolution_by_name = {chart.name: chart for chart in resolution_charts}

    check("T", "four global and 24 retained resolution pieces are materialized", len(global_charts) == 4 and len(resolution_charts) == 24 and len(charts) == 28)
    check("T", "all 24 resolution paths and parent attachments are explicit", len(attachments) == 24 and all(len(chart.path) >= 2 and chart.parent for chart in resolution_charts))
    lifted_count, lifted = add_lifted_disjoint_exclusions(resolution_by_name)
    check("T", "the three nonempty disjoint-centre pullbacks are materialized", lifted_count == 3 and set(lifted) == {"Bu:c-chart", "Bd:c-chart", "Bv:c-chart"})

    terminal_rows = [
        {
            "name": chart.name,
            "path": list(chart.path),
            "parent": chart.parent,
            "equation": str(chart.equation),
            "factor": str(chart.factor),
            "forward": [str(value) for value in chart.forward],
            "inverse": [str(value) for value in chart.inverse],
            "exclusions": [[str(value) for value in ideal] for ideal in chart.exclusions],
        }
        for chart in charts
    ]
    terminal_digest = canonical_digest(terminal_rows)
    print(f"TERMINAL OBJECT DIGEST: {terminal_digest}")

    print("\nE. Exact equation/inverse/Jacobian certificates")
    equations_ok, inverses_ok, jacobians_ok = exact_chart_certificates(charts)
    check("E", "all 28 central equation pullback identities hold", equations_ok)
    check("E", "all 28 forward/rational-inverse function-field identities hold", inverses_ok)
    check("E", "all 28 ambient Jacobians equal +/- the central factor", jacobians_ok)

    print("\nF. Flat dense transition table")
    try:
        table, table_digest = materialize_dense_transitions(charts)
    except (MemoryError, RecursionError) as error:
        print(f"EXIT B -- COMPLETE TABLE MATERIALIZATION INFEASIBLE: {type(error).__name__}")
        return 1
    check("F", "all 756 ordered dense transition records are materialized", len(table) == 28 * 27)
    sibling_count, sibling_match = compare_gate607_siblings(transition_artifact, resolution_by_name, table)
    check("F", "all 48 Gate-607 sibling maps are recovered exactly", sibling_count == 48 and sibling_match)
    check("F", "every dense transition has three rational coordinate expressions", all(len(item.expressions) == 3 for item in table.values()))
    print(f"DENSE TRANSITION TABLE DIGEST: {table_digest}")

    exact_failed = any(not item[2] for item in CHECKS if item[0] in {"T", "E", "F"})
    if exact_failed:
        print("EXIT C -- EXACT TERMINAL CONSTRUCTION FAILED")
        return 1

    print("\nN. Two deterministic ambient sample refinements")
    with np.errstate(all="ignore"):
        report, numerical_ok = numerical_refinements(charts)
    for refinement in REFINEMENTS:
        item = report[refinement]
        print(
            f"n={refinement}: chart_samples={item['chart_samples']}, "
            f"ordered_overlap_samples={item['ordered_overlap_samples']}, "
            f"equation={item['equation_residual']:.3e}, "
            f"chart_J={item['chart_jacobian_residual']:.3e}, "
            f"overlap={item['overlap_residual']:.3e}, "
            f"transition_J={item['transition_jacobian_residual']:.3e}"
        )
    check("N", "both nested refinements satisfy the frozen residual tolerance", numerical_ok, f"tolerance={TOLERANCE:.1e}")

    after = inventory(GATE607)
    check("P", "Gate-607 input directory is byte-for-byte unchanged", before == after)
    if not numerical_ok:
        print("EXIT N -- NUMERICAL ATLAS PROBES FAILED")
        return 1
    if any(not item[2] for item in CHECKS if item[0] == "P"):
        print("EXIT P -- PROVENANCE OR READ-ONLY SCOPE FAILED")
        return 1

    print("\n" + "=" * 78)
    print(f"CHECKS: {sum(item[2] for item in CHECKS)}/{len(CHECKS)} passed")
    print(f"GATE-607 COMMON ID: {manifest['common_id']}")
    print("EXIT A -- TERMINAL RATIONAL ATLAS AND TWO-REFINEMENT EVALUATOR PASSED")
    print("NO METRIC, CONNECTION, MESH, APS OPERATOR, KERNEL, OR OVERLAP IS CLAIMED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
