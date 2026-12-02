#!/usr/bin/env python3
"""Gate 619: exact principal-open and exceptional-edge exhaustion.

This read-only certificate closes (or stops at the first failure in) the ten
intended-edge rows left open by Gate 618.  All maps are reconstructed from
registered sibling and attachment steps.  The common domains are expressed by
source predicates plus pulled target predicates; no sampled classification is
used.
"""

from __future__ import annotations

import ast
import hashlib
import importlib.util
import json
import os
import sys
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path
from types import ModuleType
from typing import Any, Mapping, Sequence

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.dont_write_bytecode = True

import sympy as sp


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = Path(__file__).resolve()
NOTE = ROOT / "PRINCIPAL_EXCEPTIONAL_EDGE_EXHAUSTION_GATE_v94.md"
GATE607 = ROOT / "k3_realization_data" / "sc607_partial_e6_wilson"
MANIFEST607 = GATE607 / "manifest.json"
HASHES607 = GATE607 / "hashes.json"
ATLAS607 = GATE607 / "resolved_k3_atlas.json"
TRANSITIONS607 = GATE607 / "transition_cocycle_certificate.json"
HELPER491 = ROOT / "scripts" / "sc491_k3_atlas_helpers.py"

DEPENDENCY_GATES = {
    608: (ROOT / "TERMINAL_K3_ATLAS_EVALUATOR_GATE_v94.md", ROOT / "scripts" / "608_terminal_k3_atlas_evaluator.py"),
    609: (ROOT / "PLUMBING_COLLAR_BENCHMARK_GATE_v94.md", ROOT / "scripts" / "609_plumbing_collar_benchmark.py"),
    611: (ROOT / "EMBEDDED_E6_TUBULAR_MATCH_GATE_v94.md", ROOT / "scripts" / "611_embedded_e6_tubular_match.py"),
    612: (ROOT / "QUANTITATIVE_E6_TUBULAR_RADIUS_GATE_v94.md", ROOT / "scripts" / "612_quantitative_e6_tubular_radius.py"),
    614: (ROOT / "GLOBAL_E6_TUBULAR_EMEDDING_GATE_v94.md", ROOT / "scripts" / "614_global_e6_tubular_embedding.py"),
    616: (ROOT / "AMBIENT_FOOTPRINT_TUBULAR_EMBEDDING_GATE_v94.md", ROOT / "scripts" / "616_ambient_footprint_tubular_embedding.py"),
    617: (ROOT / "EQUATION_AWARE_TUBULAR_SEPARATION_GATE_v94.md", ROOT / "scripts" / "617_equation_aware_tubular_separation.py"),
    618: (ROOT / "EXCEPTIONAL_STRATIFIED_TUBULAR_EMBEDDING_GATE_v94.md", ROOT / "scripts" / "618_exceptional_stratified_tubular_embedding.py"),
}

# Gate 614's historical filename contains EMBEDDING, not EMEDDING.  Keep the
# preregistered dependency name executable without introducing a second path.
DEPENDENCY_GATES[614] = (
    ROOT / "GLOBAL_E6_TUBULAR_EMBEDDING_GATE_v94.md",
    ROOT / "scripts" / "614_global_e6_tubular_embedding.py",
)

RADIUS_LADDER = tuple(Fraction(1, 2**power) for power in (16, 18, 20, 22, 24, 26, 28, 30))
CHECKS: list[tuple[str, str, bool, str]] = []
JSON_MODE = False


def check(tier: str, name: str, condition: Any, detail: str = "") -> bool:
    ok = bool(condition)
    CHECKS.append((tier, name, ok, detail))
    if not JSON_MODE:
        print(f"[{'PASS' if ok else 'FAIL'}] {tier}: {name}" + (f" -- {detail}" if detail else ""))
    return ok


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def load_json(path: Path) -> dict[str, Any]:
    with path.open("r", encoding="utf-8") as handle:
        return json.load(handle)


def canonical_bytes(value: Any) -> bytes:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")


def inventory(paths: Sequence[Path]) -> tuple[tuple[str, int, str], ...]:
    rows: list[tuple[str, int, str]] = []
    for path in paths:
        if path.is_dir():
            for child in sorted(path.rglob("*")):
                if child.is_file():
                    rows.append((child.relative_to(ROOT).as_posix(), child.stat().st_size, sha256(child)))
        elif path.is_file():
            rows.append((path.relative_to(ROOT).as_posix(), path.stat().st_size, sha256(path)))
    return tuple(rows)


def static_read_only_guard() -> bool:
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"), filename=str(SCRIPT))
    forbidden = {
        "write_text", "write_bytes", "touch", "unlink", "rename", "replace",
        "mkdir", "rmdir", "dump", "save", "savez", "savez_compressed",
    }
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        if isinstance(node.func, ast.Attribute) and node.func.attr in forbidden:
            return False
        if isinstance(node.func, ast.Name) and node.func.id == "open":
            if len(node.args) < 2 or not isinstance(node.args[1], ast.Constant):
                return False
            if any(flag in str(node.args[1].value) for flag in "wax+"):
                return False
    return True


def load_source_module(name: str, path: Path) -> ModuleType:
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot import {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def ftext(value: Fraction | None) -> str | None:
    if value is None:
        return None
    return str(value.numerator) if value.denominator == 1 else f"{value.numerator}/{value.denominator}"


def q(value: Fraction | int) -> sp.Rational:
    value = Fraction(value)
    return sp.Rational(value.numerator, value.denominator)


def exact_zero(gate608: ModuleType, value: sp.Expr) -> bool:
    return gate608.simplify_expr(value) == 0


def same_factor(gate608: ModuleType, left: sp.Expr, right: sp.Expr) -> bool:
    return exact_zero(gate608, left - right) or exact_zero(gate608, left + right)


def unique_nonconstant(gate608: ModuleType, expressions: Sequence[sp.Expr]) -> tuple[sp.Expr, ...]:
    result: list[sp.Expr] = []
    for expression in expressions:
        value = gate608.simplify_expr(expression)
        if value.is_number:
            continue
        if all(not same_factor(gate608, value, known) for known in result):
            result.append(value)
    return tuple(result)


@dataclass(frozen=True)
class StepSpec:
    kind: str
    source: str
    target: str


@dataclass(frozen=True)
class EdgeSpec:
    key: tuple[str, str]
    forward: tuple[StepSpec, ...]
    source_arm: str
    target_arm: str
    mechanism: str
    forward_factors: tuple[str, ...]
    reverse_factors: tuple[str, ...]


EDGE_SPECS = (
    EdgeSpec(tuple(sorted(("B4D:v", "B4D:u"))), (StepSpec("sibling", "B4D:v", "B4D:u"),), "central_bulk_v", "central_bulk_u", "central_reciprocal", ("ad",), ("au",)),
    EdgeSpec(tuple(sorted(("B4D:v", "Bd:c-chart"))), (StepSpec("attachment", "Bd:c-chart", "B4D:v"),), "C1_Bd_crossing_arm", "central_bulk_v", "bd_to_v", ("Bd_c",), ("ad+1",)),
    EdgeSpec(tuple(sorted(("B4D:u", "Bd:c-chart"))), (StepSpec("attachment", "Bd:c-chart", "B4D:v"), StepSpec("sibling", "B4D:v", "B4D:u")), "C1_Bd_crossing_arm", "central_bulk_u", "bd_to_u", ("Bd_c", "Bd_c-1"), ("au", "au+1")),
    EdgeSpec(tuple(sorted(("B4D:v", "Bu:c-chart"))), (StepSpec("attachment", "Bu:c-chart", "B4D:v"),), "C1_Bu_crossing_arm", "central_bulk_v", "child_parent_base", ("Bu_c",), ("ad",)),
    EdgeSpec(tuple(sorted(("B4D:u", "Bv:c-chart"))), (StepSpec("attachment", "Bv:c-chart", "B4D:u"),), "C1_Bv_crossing_arm", "central_bulk_u", "child_parent_base", ("Bv_c",), ("au",)),
    EdgeSpec(tuple(sorted(("Bd:c-chart", "Bd:e-chart"))), (StepSpec("sibling", "Bd:c-chart", "Bd:e-chart"),), "C4_final_c_cap", "C4_final_e_cap", "final_sibling", ("Bd_cr",), ("Bd_er",)),
    EdgeSpec(tuple(sorted(("Bu:c-chart", "Bu:e-chart"))), (StepSpec("sibling", "Bu:c-chart", "Bu:e-chart"),), "C5_final_c_cap", "C5_final_e_cap", "final_sibling", ("Bu_cr",), ("Bu_er",)),
    EdgeSpec(tuple(sorted(("Bv:c-chart", "Bv:e-chart"))), (StepSpec("sibling", "Bv:c-chart", "Bv:e-chart"),), "C6_final_c_cap", "C6_final_e_cap", "final_sibling", ("Bv_cr",), ("Bv_er",)),
    EdgeSpec(tuple(sorted(("Bu:e-chart", "B2:t"))), (StepSpec("attachment", "Bu:e-chart", "B4D:v"), StepSpec("attachment", "B4D:v", "B3:v"), StepSpec("attachment", "B3:v", "B2:x1"), StepSpec("sibling", "B2:x1", "B2:t")), "C3_outer_e_cap", "C3_reciprocal_cap", "outer_reciprocal", ("Bu_e",), ("x2",)),
    EdgeSpec(tuple(sorted(("Bv:e-chart", "B4A:w"))), (StepSpec("attachment", "Bv:e-chart", "B4D:u"), StepSpec("attachment", "B4D:u", "B3:v"), StepSpec("sibling", "B3:v", "B3:x1"), StepSpec("attachment", "B3:x1", "B4A:w")), "C2_outer_e_cap", "C2_reciprocal_cap", "outer_reciprocal", ("Bv_e",), ("w",)),
)


def reverse_steps(steps: Sequence[StepSpec]) -> tuple[StepSpec, ...]:
    return tuple(StepSpec(step.kind, step.target, step.source) for step in reversed(steps))


def sibling_index(artifact: Mapping[str, Any]) -> dict[tuple[str, str], Mapping[str, Any]]:
    return {(row["source"], row["target"]): row for group in artifact["groups"].values() for row in group["directed_transition_maps"]}


def build_route_exact(
    gate608: ModuleType,
    gate618: ModuleType,
    siblings: Mapping[tuple[str, str], Mapping[str, Any]],
    charts: Mapping[str, Any],
    table: Mapping[tuple[str, str], Any],
    steps: Sequence[StepSpec],
) -> dict[str, Any]:
    source, target = steps[0].source, steps[-1].target
    current = source
    coordinate_map = {coord: coord for coord in charts[source].coords}
    route_factors: list[sp.Expr] = []
    step_rows: list[dict[str, Any]] = []
    for step in steps:
        if step.source != current:
            raise ArithmeticError(f"broken route at {current}: {step}")
        if step.kind == "sibling":
            local_map, local_factors = gate618.sibling_step(gate608, siblings, charts, step.source, step.target)
        elif step.kind == "attachment":
            local_map, local_factors = gate618.attachment_step(gate608, charts, step.source, step.target)
        else:
            raise ArithmeticError(f"unknown route step {step.kind}")
        pulled_factors = tuple(gate608.simplify_expr(value.subs(coordinate_map, simultaneous=True)) for value in local_factors)
        for pulled in pulled_factors:
            numerator, denominator = sp.fraction(sp.cancel(pulled))
            route_factors.extend((gate608.simplify_expr(numerator), gate608.simplify_expr(denominator)))
        coordinate_map = {
            coord: gate608.simplify_expr(value.subs(coordinate_map, simultaneous=True))
            for coord, value in local_map.items()
        }
        step_rows.append({
            "kind": step.kind,
            "source": step.source,
            "target": step.target,
            "local_map": {str(key): str(value) for key, value in local_map.items()},
            "source_pulled_nonzero_factors": [str(value) for value in pulled_factors],
        })
        current = step.target
    dense = dict(zip(charts[target].coords, table[(source, target)].expressions))
    agrees = set(coordinate_map) == set(dense) and all(exact_zero(gate608, coordinate_map[key] - dense[key]) for key in dense)
    return {
        "source": source,
        "target": target,
        "steps": step_rows,
        "map_exact": coordinate_map,
        "factors_exact": unique_nonconstant(gate608, route_factors),
        "agrees_with_dense_map": agrees,
    }


def arm_by_name(footprints: Mapping[str, Sequence[Any]], chart: str, name: str) -> Any:
    matches = [arm for arm in footprints[chart] if arm.name == name]
    if len(matches) != 1:
        raise ArithmeticError(f"{chart}: expected one arm {name}, found {len(matches)}")
    return matches[0]


def tests(arm: Any) -> tuple[tuple[str, Any], ...]:
    return tuple(("upper", item) for item in arm.upper) + tuple(("lower", item) for item in arm.lower)


def test_by_label(arm: Any, kind: str, label: str) -> Any:
    sequence = arm.upper if kind == "upper" else arm.lower
    matches = [item for item in sequence if item.label == label]
    if len(matches) != 1:
        raise ArithmeticError(f"{arm.name}: expected one {kind} predicate {label}")
    return matches[0]


def predicate_rows(arm: Any, mapping: Mapping[sp.Symbol, sp.Expr] | None = None) -> list[dict[str, Any]]:
    result: list[dict[str, Any]] = []
    for kind, item in tests(arm):
        expression = item.expression if mapping is None else sp.cancel(item.expression.subs(mapping, simultaneous=True))
        result.append({"kind": kind, "label": item.label, "expression": str(expression), "bound": ftext(item.bound)})
    return result


def route_composition_certificate(gate608: ModuleType, charts: Mapping[str, Any], forward: Mapping[str, Any], reverse: Mapping[str, Any]) -> dict[str, Any]:
    f_map = forward["map_exact"]
    g_map = reverse["map_exact"]
    source_residuals = {
        str(coord): str(gate608.simplify_expr(g_map[coord].subs(f_map, simultaneous=True) - coord))
        for coord in charts[forward["source"]].coords
    }
    target_residuals = {
        str(coord): str(gate608.simplify_expr(f_map[coord].subs(g_map, simultaneous=True) - coord))
        for coord in charts[forward["target"]].coords
    }
    return {
        "source_identity_residuals": source_residuals,
        "target_identity_residuals": target_residuals,
        "exact": all(value == "0" for value in source_residuals.values()) and all(value == "0" for value in target_residuals.values()),
    }


def polynomial_division_certificate(gate608: ModuleType, pulled: sp.Expr, divisor: sp.Expr, variables: Sequence[sp.Symbol]) -> dict[str, Any]:
    """Prove a pulled hypersurface equation is divisible without using pulled/divisor."""
    numerator, denominator = sp.cancel(pulled).as_numer_denom()
    numerator_poly = sp.Poly(sp.expand(numerator), *variables, domain=sp.QQ)
    divisor_poly = sp.Poly(sp.expand(divisor), *variables, domain=sp.QQ)
    quotient_poly, remainder_poly = sp.div(numerator_poly, divisor_poly)
    quotient = gate608.simplify_expr(quotient_poly.as_expr())
    remainder = gate608.simplify_expr(remainder_poly.as_expr())
    multiplier = gate608.simplify_expr(quotient / denominator)
    reconstruction = gate608.simplify_expr(numerator - quotient * divisor - remainder)
    denominator_factors = tuple(
        gate608.simplify_expr(value)
        for value, _power in sp.factor_list(sp.factor(denominator))[1]
        if not value.is_number
    )
    return {
        "cleared_numerator": str(numerator),
        "cleared_denominator": str(denominator),
        "derived_quotient": str(quotient),
        "derived_multiplier": str(multiplier),
        "division_remainder": str(remainder),
        "reconstruction_residual": str(reconstruction),
        "denominator_factors_exact": denominator_factors,
        "exact": remainder == 0 and reconstruction == 0 and quotient != 0,
    }


def equation_predicate_certificate(gate608: ModuleType, charts: Mapping[str, Any], source_arm: Any, target_arm: Any, forward: Mapping[str, Any], reverse: Mapping[str, Any]) -> dict[str, Any]:
    f_map, g_map = forward["map_exact"], reverse["map_exact"]
    pulled_target_equation = gate608.simplify_expr(target_arm.equation.subs(f_map, simultaneous=True))
    pulled_source_equation = gate608.simplify_expr(source_arm.equation.subs(g_map, simultaneous=True))
    forward_division = polynomial_division_certificate(gate608, pulled_target_equation, source_arm.equation, source_arm.coordinates)
    reverse_division = polynomial_division_certificate(gate608, pulled_source_equation, target_arm.equation, target_arm.coordinates)

    forward_denominators_supported = all(
        any(same_factor(gate608, factor, route_factor) for route_factor in forward["factors_exact"])
        for factor in forward_division["denominator_factors_exact"]
    )
    reverse_denominators_supported = all(
        any(same_factor(gate608, factor, route_factor) for route_factor in reverse["factors_exact"])
        for factor in reverse_division["denominator_factors_exact"]
    )

    residuals: list[dict[str, str]] = []
    for side, arm, first, second in (
        ("source", source_arm, g_map, f_map),
        ("target", target_arm, f_map, g_map),
    ):
        for kind, item in tests(arm):
            round_trip = gate608.simplify_expr(item.expression.subs(first, simultaneous=True).subs(second, simultaneous=True))
            residuals.append({"side": side, "kind": kind, "label": item.label, "residual": str(gate608.simplify_expr(round_trip - item.expression))})
    return {
        "source_equation": str(source_arm.equation),
        "pulled_target_equation": str(pulled_target_equation),
        "forward_polynomial_division": {key: value for key, value in forward_division.items() if key != "denominator_factors_exact"},
        "forward_cleared_denominator_factors": [str(value) for value in forward_division["denominator_factors_exact"]],
        "forward_denominators_supported_by_route": forward_denominators_supported,
        "target_equation": str(target_arm.equation),
        "pulled_source_equation": str(pulled_source_equation),
        "reverse_polynomial_division": {key: value for key, value in reverse_division.items() if key != "denominator_factors_exact"},
        "reverse_cleared_denominator_factors": [str(value) for value in reverse_division["denominator_factors_exact"]],
        "reverse_denominators_supported_by_route": reverse_denominators_supported,
        "predicate_roundtrip_residuals": residuals,
        "common_set_translation": {
            "source_side": "source predicates AND forward-pulled target predicates",
            "target_side": "target predicates AND reverse-pulled source predicates",
            "bounds_and_inequality_senses_retained": True,
        },
        "exact": forward_division["exact"] and reverse_division["exact"] and forward_denominators_supported and reverse_denominators_supported and all(row["residual"] == "0" for row in residuals),
    }


def raw(gate616: ModuleType, charts: Mapping[str, Any], chart: str, name: str) -> sp.Symbol:
    return gate616.raw(charts[chart], name)


def mechanism_bounds(
    gate608: ModuleType,
    gate616: ModuleType,
    charts: Mapping[str, Any],
    footprints: Mapping[str, Sequence[Any]],
    spec: EdgeSpec,
    forward: Mapping[str, Any],
    reverse: Mapping[str, Any],
    radius: Fraction,
) -> tuple[list[dict[str, Any]], bool]:
    B, C, delta = gate616.PROOF["B"], gate616.PROOF["C"], gate616.PROOF["delta"]
    normal = gate616.PROOF["normal_factor"] * radius
    r_final = 16 * normal
    source_arm = arm_by_name(footprints, forward["source"], spec.source_arm)
    target_arm = arm_by_name(footprints, forward["target"], spec.target_arm)
    f_map, g_map = forward["map_exact"], reverse["map_exact"]
    rows: list[dict[str, Any]] = []

    def actual_factor(route: Mapping[str, Any], expected: sp.Expr) -> bool:
        return any(same_factor(gate608, expected, value) for value in route["factors_exact"])

    def add(direction: str, factor: sp.Expr, lower: Fraction, identity: sp.Expr, expected: sp.Expr, predicates: Sequence[dict[str, Any]], derivation: str) -> None:
        route = forward if direction == "forward" else reverse
        identity_residual = gate608.simplify_expr(identity - expected)
        rows.append({
            "direction": direction,
            "route": f"{route['source']}->{route['target']}",
            "factor": str(factor),
            "actual_route_factors": [str(value) for value in route["factors_exact"]],
            "lower_modulus": ftext(lower),
            "identity": f"{identity} = {expected}",
            "identity_residual": str(identity_residual),
            "predicate_inputs": list(predicates),
            "derivation": derivation,
            "certified": actual_factor(route, factor) and lower > 0 and identity_residual == 0,
        })

    if spec.mechanism == "central_reciprocal":
        ad = raw(gate616, charts, "B4D:v", "ad")
        au = raw(gate616, charts, "B4D:u", "au")
        source_lower = test_by_label(source_arm, "lower", "exclude_ad=0")
        target_lower = test_by_label(target_arm, "lower", "exclude_au=0")
        add("forward", ad, source_lower.bound, ad, source_lower.expression, predicate_rows(source_arm), "source lower predicate |ad|>=delta")
        add("reverse", au, target_lower.bound, au, target_lower.expression, predicate_rows(target_arm), "source lower predicate |au|>=delta")
    elif spec.mechanism == "bd_to_v":
        c = raw(gate616, charts, "Bd:c-chart", "Bd_c")
        ad = raw(gate616, charts, "B4D:v", "ad")
        target_lower = test_by_label(target_arm, "lower", "exclude_ad=-1")
        pulled = gate608.simplify_expr(target_lower.expression.subs(f_map, simultaneous=True))
        add("forward", c, target_lower.bound, pulled, c, predicate_rows(target_arm, f_map), "registered attachment gives ad+1=Bd_c")
        source_lower = test_by_label(target_arm, "lower", "exclude_ad=-1")
        add("reverse", ad + 1, source_lower.bound, ad + 1, source_lower.expression, predicate_rows(target_arm), "central lower predicate excludes ad=-1")
    elif spec.mechanism == "bd_to_u":
        c = raw(gate616, charts, "Bd:c-chart", "Bd_c")
        au = raw(gate616, charts, "B4D:u", "au")
        source_upper = test_by_label(source_arm, "upper", "base")
        target_plus = test_by_label(target_arm, "lower", "exclude_au=-1")
        pulled_plus = gate608.simplify_expr(target_plus.expression.subs(f_map, simultaneous=True))
        add("forward", c, delta * (1 - C), pulled_plus, c / (c - 1), [
            {"kind": "upper", "expression": str(source_upper.expression), "bound": ftext(source_upper.bound), "consequence": f"|Bd_c-1|>={ftext(1-C)}"},
            {"kind": "pulled-lower", "expression": str(pulled_plus), "bound": ftext(target_plus.bound)},
        ], "|c|=|au+1||c-1| with |c-1|>=1-C")
        add("forward", c - 1, 1 - C, c - 1, c - 1, [{"kind": "upper", "expression": str(source_upper.expression), "bound": ftext(source_upper.bound)}], "reverse triangle inequality from |c|<=C")
        au_lower = test_by_label(target_arm, "lower", "exclude_au=0")
        aup_lower = test_by_label(target_arm, "lower", "exclude_au=-1")
        add("reverse", au, au_lower.bound, au, au_lower.expression, predicate_rows(target_arm), "central lower predicate excludes au=0")
        add("reverse", au + 1, aup_lower.bound, au + 1, aup_lower.expression, predicate_rows(target_arm), "central lower predicate excludes au=-1")
    elif spec.mechanism == "child_parent_base":
        child_name = forward["source"]
        child_raw = "Bu_c" if child_name.startswith("Bu") else "Bv_c"
        parent_name = forward["target"]
        parent_raw = "ad" if parent_name.endswith(":v") else "au"
        child = raw(gate616, charts, child_name, child_raw)
        parent = raw(gate616, charts, parent_name, parent_raw)
        target_lower = test_by_label(target_arm, "lower", f"exclude_{parent_raw}=0")
        pulled = gate608.simplify_expr(target_lower.expression.subs(f_map, simultaneous=True))
        add("forward", child, target_lower.bound, pulled, child, predicate_rows(target_arm, f_map), "registered attachment identifies parent base with child exceptional coordinate")
        add("reverse", parent, target_lower.bound, parent, target_lower.expression, predicate_rows(target_arm), "central lower predicate excludes parent base zero")
    elif spec.mechanism == "final_sibling":
        group = forward["source"].split(":")[0]
        cr = raw(gate616, charts, forward["source"], f"{group}_cr")
        er = raw(gate616, charts, forward["target"], f"{group}_er")
        eq = raw(gate616, charts, forward["target"], f"{group}_eq")
        cq = raw(gate616, charts, forward["source"], f"{group}_cq")
        sigma = sp.Integer(gate616.SIGMA[group])
        target_base = test_by_label(target_arm, "upper", "base")
        target_pivot = test_by_label(target_arm, "upper", "pivot_error")
        source_base = test_by_label(source_arm, "upper", "base")
        source_pivot = test_by_label(source_arm, "upper", "pivot_error")
        pulled_er = gate608.simplify_expr(er.subs(f_map, simultaneous=True))
        pulled_cr = gate608.simplify_expr(cr.subs(g_map, simultaneous=True))
        lower = Fraction(1, 1) / (B * B + r_final)
        decomposition_e = gate608.simplify_expr(er - ((er - sigma * eq**2) + sigma * eq**2))
        decomposition_c = gate608.simplify_expr(cr - ((cr - sigma * cq**2) + sigma * cq**2))
        add("forward", cr, lower, pulled_er, 1 / cr, [
            {"kind": "upper", "expression": str(target_base.expression), "bound": ftext(target_base.bound)},
            {"kind": "upper", "expression": str(target_pivot.expression), "bound": ftext(target_pivot.bound)},
            {"decomposition_residual": str(decomposition_e), "consequence": f"|er|<={ftext(B*B+r_final)}"},
        ], "er=1/cr and |er|<=B^2+R_final")
        add("reverse", er, lower, pulled_cr, 1 / er, [
            {"kind": "upper", "expression": str(source_base.expression), "bound": ftext(source_base.bound)},
            {"kind": "upper", "expression": str(source_pivot.expression), "bound": ftext(source_pivot.bound)},
            {"decomposition_residual": str(decomposition_c), "consequence": f"|cr|<={ftext(B*B+r_final)}"},
        ], "cr=1/er and |cr|<=B^2+R_final")
        rows[-2]["certified"] = rows[-2]["certified"] and decomposition_e == 0
        rows[-1]["certified"] = rows[-1]["certified"] and decomposition_c == 0
    elif spec.mechanism == "outer_reciprocal":
        source_chart, target_chart = forward["source"], forward["target"]
        source_raw = "Bu_e" if source_chart.startswith("Bu") else "Bv_e"
        target_raw = "x2" if target_chart == "B2:t" else "w"
        e = raw(gate616, charts, source_chart, source_raw)
        reciprocal_base = raw(gate616, charts, target_chart, target_raw)
        target_base = test_by_label(target_arm, "upper", "base")
        source_base = test_by_label(source_arm, "upper", "base")
        pulled_target = gate608.simplify_expr(target_base.expression.subs(f_map, simultaneous=True))
        pulled_source = gate608.simplify_expr(source_base.expression.subs(g_map, simultaneous=True))
        add("forward", e, Fraction(1, 1) / B, pulled_target, 1 / e, predicate_rows(target_arm, f_map), "target reciprocal-cap base equals 1/e")
        add("reverse", reciprocal_base, Fraction(1, 1) / B, pulled_source, 1 / reciprocal_base, predicate_rows(source_arm, g_map), "target outer-e base equals reciprocal source base")
    else:
        raise ArithmeticError(f"unknown mechanism {spec.mechanism}")

    exact = bool(rows) and all(row["certified"] for row in rows)
    return rows, exact


def root_rows(gate608: ModuleType, factor: sp.Expr) -> tuple[sp.Symbol, tuple[sp.Expr, ...]]:
    symbols = tuple(sorted(factor.free_symbols, key=str))
    if len(symbols) != 1:
        return sp.Symbol("invalid"), ()
    base = symbols[0]
    roots = tuple(sorted((gate608.simplify_expr(value) for value in sp.solve(sp.Eq(factor, 0), base)), key=str))
    return base, roots


def numeric_abs(value: sp.Expr) -> Fraction | None:
    simplified = sp.simplify(value)
    if simplified.is_rational and simplified.is_real:
        rational = sp.Rational(simplified)
        return Fraction(abs(int(rational.p)), int(rational.q))
    return None


def source_exclusion(arm: Any, base: sp.Symbol, root: sp.Expr) -> dict[str, Any] | None:
    for kind, item in tests(arm):
        restricted = sp.simplify(item.expression.subs({base: root}, simultaneous=True))
        absolute = numeric_abs(restricted)
        if absolute is None:
            continue
        if kind == "lower" and absolute < item.bound:
            return {"kind": "lower", "label": item.label, "restricted_expression": str(restricted), "required_lower": ftext(item.bound), "margin": ftext(item.bound - absolute)}
        if kind == "upper" and absolute > item.bound:
            return {"kind": "upper", "label": item.label, "restricted_expression": str(restricted), "required_upper": ftext(item.bound), "margin": ftext(absolute - item.bound)}
    return None


def zero_witness(gate608: ModuleType, arm: Any, base: sp.Symbol, root: sp.Expr) -> dict[str, Any]:
    witness = {coord: sp.Integer(0) for coord in arm.coordinates}
    witness[base] = root
    equation_residual = gate608.simplify_expr(arm.equation.subs(witness, simultaneous=True))
    predicate_rows_out: list[dict[str, Any]] = []
    predicates_pass = True
    for kind, item in tests(arm):
        value = gate608.simplify_expr(item.expression.subs(witness, simultaneous=True))
        absolute = numeric_abs(value)
        passed = absolute is not None and (absolute <= item.bound if kind == "upper" else absolute >= item.bound)
        predicates_pass = predicates_pass and passed
        predicate_rows_out.append({"kind": kind, "label": item.label, "value": str(value), "bound": ftext(item.bound), "passed": passed})
    return {
        "coordinates": {str(key): str(value) for key, value in witness.items()},
        "equation_residual": str(equation_residual),
        "predicates": predicate_rows_out,
        "certified": equation_residual == 0 and predicates_pass,
    }


def registered_gate609_swap() -> tuple[tuple[int, int], tuple[int, int]]:
    """Recover the plumbing swap literal from the frozen Gate609 evaluator."""
    tree = ast.parse(DEPENDENCY_GATES[609][1].read_text(encoding="utf-8"), filename=str(DEPENDENCY_GATES[609][1]))
    rows: list[Any] = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign) and any(isinstance(target, ast.Name) and target.id == "swap" for target in node.targets):
            rows.append(ast.literal_eval(node.value))
    if len(rows) != 1:
        raise ArithmeticError(f"expected one Gate609 swap literal, found {len(rows)}")
    value = tuple(tuple(int(entry) for entry in row) for row in rows[0])
    if value != ((0, 1), (1, 0)):
        raise ArithmeticError(f"unexpected Gate609 swap {value}")
    return value


def arm_parameter_inverse(gate608: ModuleType, gate616: ModuleType, arm: Any) -> dict[sp.Symbol, sp.Expr]:
    equations = [coord - expression for coord, expression in arm.parameterization.items()]
    solutions = sp.solve(equations, (gate616.Z, gate616.W, gate616.D), dict=True, simplify=False)
    if len(solutions) != 1 or set(solutions[0]) != {gate616.Z, gate616.W, gate616.D}:
        raise ArithmeticError(f"{arm.name}: parameter inverse is not unique")
    return {key: gate608.simplify_expr(value) for key, value in solutions[0].items()}


def owner_predicate_implications(
    gate608: ModuleType,
    source_arm: Any,
    owner_arm: Any,
    substitutions: Mapping[sp.Symbol, sp.Expr],
) -> tuple[list[dict[str, Any]], bool]:
    """Prove every owner predicate on the entire restricted source set."""
    source_tests = []
    for kind, item in tests(source_arm):
        source_tests.append((kind, item, gate608.simplify_expr(item.expression.subs(substitutions, simultaneous=True))))
    rows: list[dict[str, Any]] = []
    all_exact = True
    for kind, owner_test in tests(owner_arm):
        restricted = gate608.simplify_expr(owner_test.expression.subs(substitutions, simultaneous=True))
        absolute = numeric_abs(restricted)
        if absolute == 0:
            derived_bound = Fraction(0)
            source_label = "exact-zero consequence"
            identity_residual = restricted
        else:
            matches = [
                (source_test, source_expression)
                for source_kind, source_test, source_expression in source_tests
                if source_kind == kind and same_factor(gate608, restricted, source_expression)
            ]
            if not matches:
                rows.append({
                    "kind": kind,
                    "owner_label": owner_test.label,
                    "restricted_owner_expression": str(restricted),
                    "owner_bound": ftext(owner_test.bound),
                    "source_predicate": None,
                    "certified": False,
                })
                all_exact = False
                continue
            source_test, source_expression = min(matches, key=lambda row: row[0].bound)
            derived_bound = source_test.bound
            source_label = source_test.label
            identity_residual = gate608.simplify_expr(restricted - source_expression)
        if kind == "upper":
            implication = derived_bound <= owner_test.bound
            margin = owner_test.bound - derived_bound
        else:
            implication = derived_bound >= owner_test.bound
            margin = derived_bound - owner_test.bound
        certified = identity_residual == 0 and implication
        all_exact = all_exact and certified
        rows.append({
            "kind": kind,
            "owner_label": owner_test.label,
            "restricted_owner_expression": str(restricted),
            "owner_bound": ftext(owner_test.bound),
            "source_predicate": source_label,
            "derived_bound": ftext(derived_bound),
            "identity_residual": str(identity_residual),
            "margin": ftext(margin),
            "mode": "exact predicate agreement" if margin == 0 else "strict predicate implication",
            "certified": certified,
        })
    return rows, bool(rows) and all_exact


def canonical_owner_certificate(
    gate608: ModuleType,
    gate616: ModuleType,
    footprints: Mapping[str, Sequence[Any]],
    source_arm: Any,
    base: sp.Symbol,
    root: sp.Expr,
    swap: tuple[tuple[int, int], tuple[int, int]],
) -> dict[str, Any]:
    """Certify one of the frozen full-stratum owner normal forms."""
    source = source_arm.chart
    root_substitution = {base: root}
    restricted_equation = gate608.simplify_expr(source_arm.equation.subs(root_substitution, simultaneous=True))
    owner_name = source_arm.name
    owner_id = f"{source}:{source_arm.name}:{base}={root}"
    expected_normal = restricted_equation
    consequence: dict[sp.Symbol, sp.Expr] = {}
    consequence_theorem = "identical retained source-arm stratum"
    swap_required = False

    if source.endswith(":c-chart"):
        group = source.split(":")[0]
        curve = {"Bd": "C4", "Bu": "C5", "Bv": "C6"}[group]
        chart_symbols = {str(symbol).split("__")[-1]: symbol for symbol in source_arm.coordinates}
        c, cq, cr = (chart_symbols[f"{group}_{suffix}"] for suffix in ("c", "cq", "cr"))
        sigma = sp.Integer(gate616.SIGMA[group])
        if base == c and root == 0:
            owner_name = f"{curve}_final_c_cap"
            owner_id = f"{group}:final-c-axis"
            expected_normal = cq**2 - sigma * cr
            consequence = {cr: sigma * cq**2}
            consequence_theorem = f"linear normal form {expected_normal}=0 gives {cr}={sigma*cq**2}"
            swap_required = source_arm.name != owner_name
        elif base == cr and root == 0:
            owner_name = f"C1_{group}_crossing_arm"
            owner_id = f"{group}:C1-crossing-axis"
            expected_normal = cq**2
            consequence = {cq: sp.Integer(0)}
            consequence_theorem = f"over C, {cq}**2=0 implies {cq}=0"
            swap_required = source_arm.name != owner_name
    elif source.endswith(":e-chart"):
        group = source.split(":")[0]
        curve = {"Bd": "C4", "Bu": "C5", "Bv": "C6"}[group]
        chart_symbols = {str(symbol).split("__")[-1]: symbol for symbol in source_arm.coordinates}
        ee, eq, er = (chart_symbols[f"{group}_{suffix}"] for suffix in ("e", "eq", "er"))
        sigma = sp.Integer(gate616.SIGMA[group])
        if base == er and root == 0 and group in ("Bu", "Bv"):
            owner_name = "C3_outer_e_cap" if group == "Bu" else "C2_outer_e_cap"
            owner_id = f"{group}:outer-e-axis"
            expected_normal = eq**2
            consequence = {eq: sp.Integer(0)}
            consequence_theorem = f"over C, {eq}**2=0 implies {eq}=0"
            swap_required = source_arm.name != owner_name
        elif base == er and root == 0 and group == "Bd":
            owner_name = "C4_final_e_cap"
            owner_id = "Bd:e-er0-retained-stratum"
            expected_normal = eq**2 - ee - ee**20
            consequence_theorem = "the full q^2-e-e^20=0 stratum is retained identically in C4_final_e_cap"
        elif base == ee and root == 0:
            owner_name = f"{curve}_final_e_cap"
            owner_id = f"{group}:final-e-axis"
            expected_normal = eq**2 - sigma * er
            consequence = {er: sigma * eq**2}
            consequence_theorem = f"linear normal form {expected_normal}=0 gives {er}={sigma*eq**2}"
            swap_required = source_arm.name != owner_name
    elif source == "B2:t" and str(base).endswith("__x2") and root == 0:
        symbols = {str(symbol).split("__")[-1]: symbol for symbol in source_arm.coordinates}
        expected_normal = symbols["y2t"]**2 - symbols["t"] - symbols["t"]**8
        owner_id = "B2:t:x2=0-retained-stratum"
        consequence_theorem = "the full reciprocal-cap root stratum is retained identically"
    elif source == "B4A:w" and str(base).endswith("__w") and root == 0:
        symbols = {str(symbol).split("__")[-1]: symbol for symbol in source_arm.coordinates}
        expected_normal = symbols["baw"]**2 - symbols["rw"]
        owner_id = "B4A:w:w=0-retained-stratum"
        consequence_theorem = "the full reciprocal-cap root stratum is retained identically"

    owner_arm = arm_by_name(footprints, source, owner_name)
    normal_residual = gate608.simplify_expr(restricted_equation - expected_normal)
    substitutions = dict(root_substitution)
    substitutions.update(consequence)
    source_after_consequence = gate608.simplify_expr(source_arm.equation.subs(substitutions, simultaneous=True))
    owner_after_consequence = gate608.simplify_expr(owner_arm.equation.subs(substitutions, simultaneous=True))
    owner_equation_residual = gate608.simplify_expr(source_after_consequence - owner_after_consequence)
    predicate_proofs, predicates_exact = owner_predicate_implications(gate608, source_arm, owner_arm, substitutions)

    source_parameters = arm_parameter_inverse(gate608, gate616, source_arm)
    owner_parameters = arm_parameter_inverse(gate608, gate616, owner_arm)
    parameter_rows: list[dict[str, Any]] = []
    parameter_exact = True
    if swap_required:
        source_vector = sp.Matrix([source_parameters[gate616.Z], source_parameters[gate616.W]])
        owner_vector = sp.Matrix([owner_parameters[gate616.Z], owner_parameters[gate616.W]])
        swapped = sp.Matrix(swap) * source_vector
        for index, label in enumerate(("owner_base-source_fibre", "owner_fibre-source_base")):
            residual = gate608.simplify_expr((owner_vector[index] - swapped[index]).subs(substitutions, simultaneous=True))
            parameter_rows.append({"identity": label, "residual": str(residual)})
            parameter_exact = parameter_exact and residual == 0
    else:
        for parameter in (gate616.Z, gate616.W, gate616.D):
            residual = gate608.simplify_expr((owner_parameters[parameter] - source_parameters[parameter]).subs(substitutions, simultaneous=True))
            parameter_rows.append({"identity": f"identical-{parameter}", "residual": str(residual)})
            parameter_exact = parameter_exact and residual == 0

    witness = zero_witness(gate608, source_arm, base, root)
    consequence_closes_equation = source_after_consequence == 0 if consequence else source_after_consequence == restricted_equation
    exact = normal_residual == 0 and consequence_closes_equation and owner_equation_residual == 0 and predicates_exact and parameter_exact and witness["certified"]
    return {
        "owner_chart": source,
        "owner_arm": owner_name,
        "canonical_owner_id": owner_id,
        "restricted_equation": str(restricted_equation),
        "expected_normal_form": str(expected_normal),
        "normal_form_residual": str(normal_residual),
        "whole_stratum_consequence": consequence_theorem,
        "consequence_substitutions": {str(key): str(value) for key, value in consequence.items()},
        "source_equation_after_consequence": str(source_after_consequence),
        "consequence_closes_equation": consequence_closes_equation,
        "owner_equation_after_consequence": str(owner_after_consequence),
        "owner_equation_residual": str(owner_equation_residual),
        "owner_predicate_implications": predicate_proofs,
        "registered_gate609_swap": swap if swap_required else None,
        "parameter_equivalence_residuals": parameter_rows,
        "nonempty_restricted_stratum_witness": witness,
        "exact": exact,
    }


def ownership_rows(
    gate608: ModuleType,
    gate616: ModuleType,
    footprints: Mapping[str, Sequence[Any]],
    spec: EdgeSpec,
    forward: Mapping[str, Any],
    reverse: Mapping[str, Any],
    bound_rows: Sequence[Mapping[str, Any]],
    swap: tuple[tuple[int, int], tuple[int, int]],
) -> tuple[list[dict[str, Any]], bool]:
    result: list[dict[str, Any]] = []
    lower_lookup = {(row["direction"], row["factor"]): Fraction(row["lower_modulus"]) for row in bound_rows}
    for direction, route, inverse_route in (("forward", forward, reverse), ("reverse", reverse, forward)):
        opposite = route["target"]
        for factor in route["factors_exact"]:
            base, roots = root_rows(gate608, factor)
            factor_lower = lower_lookup.get((direction, str(factor)))
            for arm in footprints[route["source"]]:
                for root in roots:
                    restricted_equation = gate608.simplify_expr(arm.equation.subs({base: root}, simultaneous=True))
                    restricted_predicates = []
                    for kind, item in tests(arm):
                        restricted_predicates.append({
                            "kind": kind,
                            "label": item.label,
                            "expression": str(gate608.simplify_expr(item.expression.subs({base: root}, simultaneous=True))),
                            "bound": ftext(item.bound),
                        })
                    exclusion = source_exclusion(arm, base, root)
                    owner_certificate = None
                    opposite_arm_rows: list[dict[str, Any]] = []
                    if exclusion is not None:
                        outcome = "source-arm predicate exclusion"
                        certified = Fraction(exclusion["margin"]) > 0
                        opposite_exclusion = {"mode": "source exclusion", "margin": exclusion["margin"]}
                        owner_chart = None
                        owner_arm = None
                        owner_id = None
                    else:
                        owner_certificate = canonical_owner_certificate(gate608, gate616, footprints, arm, base, root, swap)
                        outcome = "registered whole-stratum owner; absent from every opposite arm"
                        owner_chart = owner_certificate["owner_chart"]
                        owner_arm = owner_certificate["owner_arm"]
                        owner_id = owner_certificate["canonical_owner_id"]
                        for target_arm in footprints[opposite]:
                            separator = gate616.arm_separator(arm, target_arm, route["map_exact"])
                            if separator is None:
                                separator = gate616.arm_separator(target_arm, arm, inverse_route["map_exact"])
                            if separator is not None:
                                opposite_arm_rows.append({
                                    "target_arm": target_arm.name,
                                    "mode": "full-arm predicate contradiction",
                                    "certificate": separator,
                                    "certified": True,
                                })
                            else:
                                positive = factor_lower is not None and factor_lower > 0
                                opposite_arm_rows.append({
                                    "target_arm": target_arm.name,
                                    "mode": "principal factor lower bound",
                                    "factor": str(factor),
                                    "factor_lower_modulus": ftext(factor_lower),
                                    "root_modulus": "0",
                                    "margin": ftext(factor_lower),
                                    "certified": positive,
                                })
                        opposite_complete = bool(opposite_arm_rows) and all(row["certified"] for row in opposite_arm_rows)
                        certified = owner_certificate["exact"] and opposite_complete
                        opposite_exclusion = {
                            "opposite_chart": opposite,
                            "all_opposite_arm_disjuncts": opposite_arm_rows,
                            "complete": opposite_complete,
                        }
                    result.append({
                        "edge": spec.key,
                        "direction": direction,
                        "route": f"{route['source']}->{route['target']}",
                        "source_arm": arm.name,
                        "factor": str(factor),
                        "base_coordinate": str(base),
                        "root": str(root),
                        "restricted_surface_equation": str(restricted_equation),
                        "restricted_source_predicates": restricted_predicates,
                        "outcome": outcome,
                        "source_exclusion": exclusion,
                        "opposite_exclusion": opposite_exclusion,
                        "owner_chart": owner_chart,
                        "owner_arm": owner_arm,
                        "canonical_owner_id": owner_id,
                        "whole_stratum_owner_certificate": owner_certificate,
                        "certified": certified,
                    })
    return result, bool(result) and all(row["certified"] for row in result)


def triangle_certificate(
    gate608: ModuleType,
    gate616: ModuleType,
    charts: Mapping[str, Any],
    route_lookup: Mapping[tuple[str, str], Mapping[str, Any]],
    ownership: Sequence[Mapping[str, Any]],
) -> dict[str, Any]:
    c_to_v = route_lookup[("Bd:c-chart", "B4D:v")]["map_exact"]
    v_to_u = route_lookup[("B4D:v", "B4D:u")]["map_exact"]
    c_to_u = route_lookup[("Bd:c-chart", "B4D:u")]["map_exact"]
    composite = {coord: gate608.simplify_expr(value.subs(c_to_v, simultaneous=True)) for coord, value in v_to_u.items()}
    residuals = {str(coord): str(gate608.simplify_expr(composite[coord] - c_to_u[coord])) for coord in charts["B4D:u"].coords}
    c = raw(gate616, charts, "Bd:c-chart", "Bd_c")
    bu_c = raw(gate616, charts, "Bu:c-chart", "Bu_c")
    bv_c = raw(gate616, charts, "Bv:c-chart", "Bv_c")
    ad = raw(gate616, charts, "B4D:v", "ad")
    au = raw(gate616, charts, "B4D:u", "au")
    bu_to_v = route_lookup[("Bu:c-chart", "B4D:v")]["map_exact"]
    bv_to_u = route_lookup[("Bv:c-chart", "B4D:u")]["map_exact"]
    factor_residuals = {
        "ad-(c-1)": str(gate608.simplify_expr(c_to_v[ad] - (c - 1))),
        "au-1/(c-1)": str(gate608.simplify_expr(c_to_u[au] - 1 / (c - 1))),
        "c=0_to_ad=-1": str(gate608.simplify_expr(c_to_v[ad].subs({c: 0}) + 1)),
        "c=0_to_au=-1": str(gate608.simplify_expr(c_to_u[au].subs({c: 0}) + 1)),
        "c=1_to_ad=0": str(gate608.simplify_expr(c_to_v[ad].subs({c: 1}))),
        "Bu_c=0_to_ad=0": str(gate608.simplify_expr(bu_to_v[ad].subs({bu_c: 0}))),
        "Bv_c=0_to_au=0": str(gate608.simplify_expr(bv_to_u[au].subs({bv_c: 0}))),
    }

    def owner_ids(source: str, factor: sp.Expr) -> set[str]:
        return {
            str(row["canonical_owner_id"])
            for row in ownership
            if row["route"].startswith(f"{source}->") and row["factor"] == str(factor) and row["root"] == "0" and row["canonical_owner_id"] is not None
        }

    bd_ids = owner_ids("Bd:c-chart", c)
    bu_ids = owner_ids("Bu:c-chart", bu_c)
    bv_ids = owner_ids("Bv:c-chart", bv_c)
    owner_equalities = {
        "Bd_c=0/ad=-1/au=-1": sorted(bd_ids),
        "Bd_c=1/ad=0/Bu_c=0": sorted(bu_ids),
        "au=0/Bv_c=0": sorted(bv_ids),
    }
    owners_exact = len(bd_ids) == len(bu_ids) == len(bv_ids) == 1
    exact = all(value == "0" for value in residuals.values()) and all(value == "0" for value in factor_residuals.values()) and owners_exact
    return {"composite_map_residuals": residuals, "factor_domain_residuals": factor_residuals, "derived_consistent_geometric_owners": owner_equalities, "owner_classes_unique": owners_exact, "exact": exact}


def main() -> int:
    global JSON_MODE
    JSON_MODE = "--json" in sys.argv
    if not JSON_MODE:
        print("Gate 619 -- principal/exceptional intended-edge exhaustion")
        print("=" * 78)

    dependency_paths = tuple(path for pair in DEPENDENCY_GATES.values() for path in pair)
    consumed = (GATE607, HELPER491, *dependency_paths, NOTE, SCRIPT)
    before = inventory(consumed)
    required = (MANIFEST607, HASHES607, ATLAS607, TRANSITIONS607, HELPER491, *dependency_paths, NOTE, SCRIPT)
    prereg_text = NOTE.read_text(encoding="utf-8") if NOTE.is_file() else ""
    p_ok = check("P", "all frozen inputs and the Gate619 preregistration exist", all(path.is_file() for path in required))
    normalized_prereg = " ".join(prereg_text.split())
    p_ok = check("P", "Gate619 was preregistered before this evaluator", "Everything above this line was frozen before the certificate was created or run" in normalized_prereg) and p_ok
    p_ok = check("P", "the evaluator passes its static read-only guard", static_read_only_guard()) and p_ok
    if not p_ok:
        return 2

    manifest, hashes = load_json(MANIFEST607), load_json(HASHES607)
    atlas, transition_artifact = load_json(ATLAS607), load_json(TRANSITIONS607)
    check("P", "all Gate607 source hashes verify", all(sha256(ROOT / rel) == expected for rel, expected in hashes["source_hashes"].items()))
    check("P", "all Gate607 payload hashes verify", all(sha256(GATE607 / rel) == expected for rel, expected in hashes["payload_hashes"].items()))
    check("P", "Gate607 common IDs agree", len({manifest["common_id"], hashes["common_id"], atlas["common_id"], transition_artifact["common_id"]}) == 1)
    note618 = DEPENDENCY_GATES[618][0].read_text(encoding="utf-8")
    check("P", "Gate618 retains audited Exit H and exact payload identity", all(item in note618 for item in (
        "19/19 checks passed", "EXIT H -- EXCEPTIONAL-STRATIFICATION HARD STOP",
        "sc618-08e36c014464112a174e", "08e36c014464112a174e63ed1152090c16715439328ca77106ee4c3c441dee95",
        "LARGEST_CERTIFIED_EMBEDDED_RADIUS=none",
    )))
    if any(tier == "P" and not ok for tier, _, ok, _ in CHECKS):
        return 2

    gate608 = load_source_module("gate608_for_gate619", DEPENDENCY_GATES[608][1])
    gate616 = load_source_module("gate616_for_gate619", DEPENDENCY_GATES[616][1])
    gate618 = load_source_module("gate618_for_gate619", DEPENDENCY_GATES[618][1])
    resolution, _ = gate608.build_resolution_charts(atlas)
    charts = {chart.name: chart for chart in resolution}
    selected = [charts[name] for name in gate616.SELECTED_CHARTS]
    table, dense_digest = gate608.materialize_dense_transitions(selected)
    siblings = sibling_index(transition_artifact)
    swap = registered_gate609_swap()
    swap_matrix = sp.Matrix(swap)
    swap_exact = swap_matrix * swap_matrix == sp.eye(2)
    check("X", "the registered Gate609 plumbing swap is recovered and involutive", swap_exact)

    route_pairs: list[tuple[EdgeSpec, dict[str, Any], dict[str, Any]]] = []
    route_lookup: dict[tuple[str, str], dict[str, Any]] = {}
    route_rows: list[dict[str, Any]] = []
    route_exact = True
    for spec in EDGE_SPECS:
        forward = build_route_exact(gate608, gate618, siblings, charts, table, spec.forward)
        reverse = build_route_exact(gate608, gate618, siblings, charts, table, reverse_steps(spec.forward))
        composition = route_composition_certificate(gate608, charts, forward, reverse)
        expected_forward = tuple(raw(gate616, charts, forward["source"], value.split("+")[0].split("-")[0]) + (1 if value.endswith("+1") else -1 if value.endswith("-1") else 0) for value in spec.forward_factors)
        expected_reverse = tuple(raw(gate616, charts, reverse["source"], value.split("+")[0].split("-")[0]) + (1 if value.endswith("+1") else -1 if value.endswith("-1") else 0) for value in spec.reverse_factors)
        factors_match = len(expected_forward) == len(forward["factors_exact"]) and len(expected_reverse) == len(reverse["factors_exact"]) and all(any(same_factor(gate608, expected, actual) for actual in forward["factors_exact"]) for expected in expected_forward) and all(any(same_factor(gate608, expected, actual) for actual in reverse["factors_exact"]) for expected in expected_reverse)
        exact = forward["agrees_with_dense_map"] and reverse["agrees_with_dense_map"] and composition["exact"] and factors_match
        route_exact = route_exact and exact
        route_pairs.append((spec, forward, reverse))
        route_lookup[(forward["source"], forward["target"])] = forward
        route_lookup[(reverse["source"], reverse["target"])] = reverse
        route_rows.append({
            "edge": spec.key,
            "forward": {"source": forward["source"], "target": forward["target"], "steps": forward["steps"], "map": {str(k): str(v) for k, v in forward["map_exact"].items()}, "factors": [str(v) for v in forward["factors_exact"]]},
            "reverse": {"source": reverse["source"], "target": reverse["target"], "steps": reverse["steps"], "map": {str(k): str(v) for k, v in reverse["map_exact"].items()}, "factors": [str(v) for v in reverse["factors_exact"]]},
            "composition": composition,
            "expected_factors_match": factors_match,
            "exact": exact,
        })
    route_exact = len(route_rows) == 10 and route_exact
    check("X", "all ten forward/inverse routes reconstruct exactly and carry the registered factors", route_exact)

    first_false: dict[str, Any] | None = None
    if not swap_exact:
        first_false = {"tier": "C", "radius": None, "row": "registered Gate609 plumbing swap", "detail": "swap is not involutive"}
    elif not route_exact:
        failed_route = next((row for row in route_rows if not row["exact"]), None)
        first_false = {
            "tier": "C",
            "radius": None,
            "row": "forward/inverse registered route reconstruction",
            "detail": failed_route["edge"] if failed_route is not None else f"route inventory count={len(route_rows)}",
        }
    radius_rows: list[dict[str, Any]] = []
    largest_candidate: Fraction | None = None
    for radius in RADIUS_LADDER:
        if first_false is not None:
            break
        footprints = gate616.make_footprints(charts, gate616.PROOF, radius)
        disjoint_rows: list[dict[str, Any]] = []
        possible_pairs: list[tuple[tuple[str, str], str, str]] = []
        for edge in sorted(gate616.EDGE_KEYS):
            left, right = edge
            forward_dense = gate616.transition_map(table, charts, left, right)
            reverse_dense = gate616.transition_map(table, charts, right, left)
            for left_arm in footprints[left]:
                for right_arm in footprints[right]:
                    separator = gate616.arm_separator(left_arm, right_arm, forward_dense)
                    if separator is None:
                        separator = gate616.arm_separator(right_arm, left_arm, reverse_dense)
                    if separator is None:
                        possible_pairs.append((edge, left_arm.name, right_arm.name))
                    else:
                        disjoint_rows.append({"edge": edge, "left_arm": left_arm.name, "right_arm": right_arm.name, "certificate": separator})
        expected_possible = {tuple((spec.key, *sorted((spec.source_arm, spec.target_arm)))) for spec in EDGE_SPECS}
        actual_possible = {tuple((edge, *sorted((left, right)))) for edge, left, right in possible_pairs}
        disjoint_ok = len(disjoint_rows) == 13 and len(possible_pairs) == 10 and actual_possible == expected_possible
        if not disjoint_ok and first_false is None:
            first_false = {"tier": "C", "radius": ftext(radius), "row": "inherited intended-edge classification", "detail": f"disjoint={len(disjoint_rows)}, possible={len(possible_pairs)}"}

        principal_rows: list[dict[str, Any]] = []
        ownership: list[dict[str, Any]] = []
        equation_rows: list[dict[str, Any]] = []
        radius_ok = disjoint_ok
        if radius_ok:
            for spec, forward, reverse in route_pairs:
                source_arm = arm_by_name(footprints, forward["source"], spec.source_arm)
                target_arm = arm_by_name(footprints, forward["target"], spec.target_arm)
                equation_row = equation_predicate_certificate(gate608, charts, source_arm, target_arm, forward, reverse)
                equation_row.update({
                    "edge": spec.key,
                    "source_arm": source_arm.name,
                    "target_arm": target_arm.name,
                    "source_predicates": predicate_rows(source_arm),
                    "pulled_target_predicates": predicate_rows(target_arm, forward["map_exact"]),
                })
                equation_rows.append(equation_row)
                if not equation_row["exact"]:
                    first_false = first_false or {"tier": "C", "radius": ftext(radius), "row": f"equation/predicate round trip {source_arm.name}<->{target_arm.name}", "detail": spec.key}
                    radius_ok = False
                    break
                bounds, bounds_ok = mechanism_bounds(gate608, gate616, charts, footprints, spec, forward, reverse, radius)
                principal_rows.extend(bounds)
                if not bounds_ok:
                    failed = next(row for row in bounds if not row["certified"])
                    first_false = first_false or {"tier": "H", "radius": ftext(radius), "row": f"principal factor {failed['route']}:{failed['factor']}", "detail": failed["derivation"]}
                    radius_ok = False
                    break
                denominator_bound_rows: list[dict[str, Any]] = []
                denominator_bounds_ok = True
                for direction, field in (("forward", "forward_cleared_denominator_factors"), ("reverse", "reverse_cleared_denominator_factors")):
                    positive_factors = {row["factor"]: row["lower_modulus"] for row in bounds if row["direction"] == direction and row["certified"] and Fraction(row["lower_modulus"]) > 0}
                    for factor_text in equation_row[field]:
                        matched = factor_text in positive_factors
                        denominator_bounds_ok = denominator_bounds_ok and matched
                        denominator_bound_rows.append({
                            "direction": direction,
                            "denominator_factor": factor_text,
                            "positive_lower_modulus": positive_factors.get(factor_text),
                            "certified": matched,
                        })
                equation_row["cleared_denominator_positive_bounds"] = denominator_bound_rows
                equation_row["cleared_denominators_have_positive_bounds"] = denominator_bounds_ok
                equation_row["exact"] = equation_row["exact"] and denominator_bounds_ok
                if not denominator_bounds_ok:
                    failed = next(row for row in denominator_bound_rows if not row["certified"])
                    first_false = first_false or {"tier": "H", "radius": ftext(radius), "row": f"equation denominator {failed['direction']}:{failed['denominator_factor']}", "detail": "no positive principal bound"}
                    radius_ok = False
                    break
                owners, owners_ok = ownership_rows(gate608, gate616, footprints, spec, forward, reverse, bounds, swap)
                ownership.extend(owners)
                if not owners_ok:
                    failed = next(row for row in owners if not row["certified"])
                    first_false = first_false or {"tier": "H", "radius": ftext(radius), "row": f"zero owner {failed['route']}:{failed['factor']}={failed['root']}:{failed['source_arm']}", "detail": failed["outcome"]}
                    radius_ok = False
                    break
        triangle = triangle_certificate(gate608, gate616, charts, route_lookup, ownership) if radius_ok else {"exact": False, "not_evaluated_after_first_false": True}
        if radius_ok and not triangle["exact"]:
            first_false = first_false or {"tier": "C", "radius": ftext(radius), "row": "Bd:c/B4D:v/B4D:u triangle", "detail": "composite/factor/owner mismatch"}
            radius_ok = False
        radius_rows.append({
            "radius": ftext(radius),
            "inherited_disjoint_rows": disjoint_rows,
            "possible_overlap_pairs": [{"edge": edge, "left_arm": left, "right_arm": right} for edge, left, right in possible_pairs],
            "equation_predicate_rows": equation_rows,
            "principal_factor_rows": principal_rows,
            "zero_stratum_ownership_rows": ownership,
            "triangle": triangle,
            "counts": {"disjoint": len(disjoint_rows), "possible": len(possible_pairs), "principal": len(principal_rows), "ownership": len(ownership)},
            "edge_exhaustion_passed": radius_ok,
        })
        if radius_ok and largest_candidate is None:
            largest_candidate = radius
        if not radius_ok:
            break

    all_radii_pass = len(radius_rows) == len(RADIUS_LADDER) and all(row["edge_exhaustion_passed"] for row in radius_rows)
    check("E", "all eight radii retain 13 disjoint and close 10 principal/exceptional rows", all_radii_pass, "hard-stop at first false row" if first_false else "")

    readiness = {
        "intended_edge_exhaustion": all_radii_pass,
        "fifteen_arm_source_to_ambient_evaluator_ready": all_radii_pass,
        "pointwise_source_to_ambient_map": False,
        "positive_embedded_radius": False,
        "global_K3_metric": False,
        "HYM_connection": False,
        "conforming_mesh": False,
        "embedded_collar_flow": False,
        "APS_matrix": False,
        "numerical_kernel": False,
        "charged_profiles": False,
        "overlap_integrals": False,
    }
    check("S", "no embedded radius, metric, HYM, mesh, APS or overlap output is promoted", not any(readiness[key] for key in (
        "pointwise_source_to_ambient_map", "positive_embedded_radius", "global_K3_metric", "HYM_connection", "conforming_mesh", "embedded_collar_flow", "APS_matrix", "numerical_kernel", "charged_profiles", "overlap_integrals",
    )))

    payload = {
        "gate": 619,
        "gate607_common_id": manifest["common_id"],
        "gate618_common_id": "sc618-08e36c014464112a174e",
        "gate618_payload_sha256": "08e36c014464112a174e63ed1152090c16715439328ca77106ee4c3c441dee95",
        "dense_transition_digest": dense_digest,
        "route_rows": route_rows,
        "radius_rows": radius_rows,
        "largest_edge_exhaustion_candidate": ftext(largest_candidate),
        "first_false_row": first_false,
        "readiness": readiness,
        "proof_arithmetic": "exact SymPy route/equation identities and rational complex-disc inequalities; no sampling",
    }
    encoded = canonical_bytes(payload)
    payload_hash = hashlib.sha256(encoded).hexdigest()
    common_id = f"sc619-{payload_hash[:20]}"
    check("S", "the canonical payload round-trips byte-stably", canonical_bytes(json.loads(encoded.decode("ascii"))) == encoded)
    after = inventory(consumed)
    check("P", "all consumed inputs are byte-for-byte unchanged", before == after)

    provenance_failure = any(tier == "P" and not ok for tier, _, ok, _ in CHECKS)
    exact_failure = any(tier == "X" and not ok for tier, _, ok, _ in CHECKS) or (first_false is not None and first_false["tier"] == "C")
    if provenance_failure:
        exit_name, code = "EXIT P -- PROVENANCE/SCOPE FAILURE", 2
    elif exact_failure:
        exit_name, code = "EXIT C -- EXACT EDGE/STRATUM FAILURE", 3
    elif not all_radii_pass:
        exit_name, code = "EXIT H -- EDGE EXHAUSTION HARD STOP", 4
    else:
        exit_name, code = "EXIT A -- EDGE EXHAUSTION READY", 0
    output = {
        "common_id": common_id,
        "payload_sha256": payload_hash,
        "serialized_bytes": len(encoded),
        "checks_passed": sum(ok for _, _, ok, _ in CHECKS),
        "checks_total": len(CHECKS),
        "exit": exit_name,
        "payload": payload,
    }
    if JSON_MODE:
        print(canonical_bytes(output).decode("ascii"))
    else:
        print("\n" + "=" * 78)
        print(f"{output['checks_passed']}/{output['checks_total']} checks passed")
        print(exit_name)
        print(f"LARGEST_EDGE_EXHAUSTION_CANDIDATE={ftext(largest_candidate) or 'none'}")
        print("LARGEST_CERTIFIED_EMBEDDED_RADIUS=none")
        if first_false is not None:
            print(f"FIRST_FALSE_ROW={first_false['row']}")
        print(f"COMMON_ID={common_id}")
        print(f"PAYLOAD_SHA256={payload_hash}")
        print(f"SERIALIZED_BYTES={len(encoded)}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
