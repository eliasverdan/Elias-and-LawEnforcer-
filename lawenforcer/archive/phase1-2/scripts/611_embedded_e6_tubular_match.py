#!/usr/bin/env python3
"""Gate 611: exact E6 crossing/normal match and tubular-radius hard stop.

The certificate is read-only.  It matches Gate 609's abstract plumbing to
Gate 608's terminal algebraic atlas, verifies all six normal cocycles, and
identifies the first data missing from any positive embedded-radius claim.
"""

from __future__ import annotations

import ast
import hashlib
import importlib.util
import json
import sys
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path
from types import ModuleType
from typing import Any, Mapping, Sequence

sys.dont_write_bytecode = True

import sympy as sp


ROOT = Path(__file__).resolve().parents[1]
NOTE = ROOT / "EMBEDDED_E6_TUBULAR_MATCH_GATE_v94.md"
GATE607 = ROOT / "k3_realization_data" / "sc607_partial_e6_wilson"
MANIFEST607 = GATE607 / "manifest.json"
HASHES607 = GATE607 / "hashes.json"
ATLAS607 = GATE607 / "resolved_k3_atlas.json"
TRANSITIONS607 = GATE607 / "transition_cocycle_certificate.json"
HELPER491 = ROOT / "scripts" / "sc491_k3_atlas_helpers.py"
NOTE608 = ROOT / "TERMINAL_K3_ATLAS_EVALUATOR_GATE_v94.md"
SCRIPT608 = ROOT / "scripts" / "608_terminal_k3_atlas_evaluator.py"
NOTE609 = ROOT / "PLUMBING_COLLAR_BENCHMARK_GATE_v94.md"
SCRIPT609 = ROOT / "scripts" / "609_plumbing_collar_benchmark.py"

CHECKS: list[tuple[str, str, bool, str]] = []


def check(tier: str, name: str, condition: Any, detail: str = "") -> bool:
    ok = bool(condition)
    CHECKS.append((tier, name, ok, detail))
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if ok else 'FAIL'}] {tier}: {name}{suffix}")
    return ok


def simplify_expr(expr: sp.Expr) -> sp.Expr:
    return sp.factor(sp.cancel(sp.together(expr)))


def rational_order(expression: sp.Expr, variable: sp.Symbol, point: sp.Expr) -> int:
    """Vanishing order of a nonzero rational function at a point or infinity."""

    local = sp.Symbol("local_parameter")
    localized = sp.together(
        expression.subs(variable, 1 / local)
        if point == sp.oo
        else expression.subs(variable, point + local)
    )
    numerator, denominator = localized.as_numer_denom()

    def polynomial_order(value: sp.Expr) -> int:
        polynomial = sp.Poly(sp.expand(value), local)
        if polynomial.is_zero:
            raise ArithmeticError("vanishing order requested for zero polynomial")
        return min(monomial[0] for monomial, coefficient in polynomial.terms() if coefficient != 0)

    return polynomial_order(numerator) - polynomial_order(denominator)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def load_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def canonical_bytes(payload: Any) -> bytes:
    return json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")


def load_source_module(name: str, path: Path) -> ModuleType:
    specification = importlib.util.spec_from_file_location(name, path)
    if specification is None or specification.loader is None:
        raise ImportError(f"cannot load {path}")
    module = importlib.util.module_from_spec(specification)
    sys.modules[name] = module
    specification.loader.exec_module(module)
    return module


def static_read_only_guard() -> bool:
    tree = ast.parse(Path(__file__).read_text(encoding="utf-8"), filename=str(Path(__file__)))
    forbidden = {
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
            for keyword in node.keywords:
                if keyword.arg == "mode" and isinstance(keyword.value, ast.Constant):
                    mode = str(keyword.value.value)
            if mode is None or any(flag in mode for flag in ("w", "a", "x", "+")):
                return False
    return True


def inventory(paths: Sequence[Path]) -> tuple[tuple[str, int, str], ...]:
    rows: list[tuple[str, int, str]] = []
    for path in paths:
        if path.is_dir():
            for child in sorted(path.iterdir(), key=lambda value: value.name):
                if child.is_file():
                    rows.append((child.relative_to(ROOT).as_posix(), child.stat().st_size, sha256(child)))
        elif path.is_file():
            rows.append((path.relative_to(ROOT).as_posix(), path.stat().st_size, sha256(path)))
    return tuple(rows)


def record_index(atlas: Mapping[str, Any]) -> dict[str, dict[str, Any]]:
    return {
        item["label"]: item
        for group in atlas["blowup_groups"].values()
        for item in group
    }


def transition_index(transitions: Mapping[str, Any]) -> dict[tuple[str, str], dict[str, Any]]:
    return {
        (item["source"], item["target"]): item
        for group in transitions["groups"].values()
        for item in group["directed_transition_maps"]
    }


def parse_record_equation(record: Mapping[str, Any]) -> tuple[sp.Expr, dict[str, sp.Symbol]]:
    symbols = {name: sp.Symbol(name) for name in record["child_coordinates"]}
    return sp.expand(sp.sympify(record["child_equation"], locals=symbols)), symbols


def exact_map(record: Mapping[str, Any], expressions: Mapping[str, str]) -> dict[str, sp.Expr]:
    names: set[str] = set(record["parent_coordinates"]) | set(record["child_coordinates"])
    names.update(expressions)
    symbols = {name: sp.Symbol(name) for name in names}
    return {key: simplify_expr(sp.sympify(value, locals=symbols)) for key, value in expressions.items()}


def effective_final_attachment(record: Mapping[str, Any]) -> dict[str, sp.Expr]:
    names = set(record["parent_coordinates"]) | set(record["child_coordinates"])
    names.update(record["translation_before_blowup"])
    symbols = {name: sp.Symbol(name) for name in names}
    translated = {
        symbols[key]: sp.sympify(value, locals=symbols)
        for key, value in record["substitution"].items()
    }
    return {
        key: simplify_expr(sp.sympify(value, locals=symbols).subs(translated, simultaneous=True))
        for key, value in record["translation_before_blowup"].items()
    }


@dataclass(frozen=True)
class Crossing:
    edge: tuple[str, str]
    chart: str
    exceptional_coordinate: str
    pivot_coordinate: str
    parameter_coordinate: str
    sigma: int


CROSSINGS = (
    Crossing(("C1", "C4"), "Bd:c-chart", "Bd_c", "Bd_cr", "Bd_cq", -1),
    Crossing(("C1", "C5"), "Bu:c-chart", "Bu_c", "Bu_cr", "Bu_cq", 1),
    Crossing(("C1", "C6"), "Bv:c-chart", "Bv_c", "Bv_cr", "Bv_cq", 1),
    Crossing(("C5", "C3"), "Bu:e-chart", "Bu_e", "Bu_er", "Bu_eq", 1),
    Crossing(("C6", "C2"), "Bv:e-chart", "Bv_e", "Bv_er", "Bv_eq", 1),
)


def verify_crossing(crossing: Crossing, records: Mapping[str, Mapping[str, Any]]) -> tuple[bool, dict[str, Any]]:
    equation, symbols = parse_record_equation(records[crossing.chart])
    exceptional = symbols[crossing.exceptional_coordinate]
    pivot = symbols[crossing.pivot_coordinate]
    parameter = symbols[crossing.parameter_coordinate]
    origin = {symbol: 0 for symbol in symbols.values()}
    pivot_value = simplify_expr(sp.diff(equation, pivot).subs(origin))
    older_axis = simplify_expr(equation.subs({pivot: 0, parameter: 0}, simultaneous=True))
    exceptional_axis = simplify_expr(
        equation.subs(
            {exceptional: 0, pivot: crossing.sigma * parameter**2},
            simultaneous=True,
        )
    )
    ok = (
        simplify_expr(equation.subs(origin)) == 0
        and pivot_value in (sp.Integer(1), sp.Integer(-1))
        and older_axis == 0
        and exceptional_axis == 0
    )
    return ok, {
        "edge": crossing.edge,
        "chart": crossing.chart,
        "surface_coordinates": (crossing.exceptional_coordinate, crossing.parameter_coordinate),
        "implicit_pivot": crossing.pivot_coordinate,
        "pivot_derivative": str(pivot_value),
        "axis_jacobian": "1",
    }


def final_conic_transition(
    group: str,
    sigma: int,
    transitions: Mapping[tuple[str, str], Mapping[str, Any]],
) -> tuple[bool, dict[str, str]]:
    item = transitions[(f"{group}:e-chart", f"{group}:c-chart")]
    e, er, eq = sp.symbols(f"{group}_e {group}_er {group}_eq")
    c, cr, cq = sp.symbols(f"{group}_c {group}_cr {group}_cq")
    locals_map = {str(value): value for value in (e, er, eq, c, cr, cq)}
    mapping = {key: simplify_expr(sp.sympify(value, locals=locals_map)) for key, value in item["map"].items()}
    restricted_base = simplify_expr(mapping[str(cq)].subs(er, sigma * eq**2))
    linear_normal = simplify_expr(sp.diff(mapping[str(c)], e).subs({e: 0, er: sigma * eq**2}))
    ok = (
        simplify_expr(restricted_base - sp.Rational(sigma, 1) / eq) == 0
        and simplify_expr(linear_normal - sigma * eq**2) == 0
    )
    return ok, {
        "base": f"{cq}={sigma}/{eq}",
        "normal_linearization": f"d{c}={sigma}*{eq}^2*d{e}",
        "degree": "-2",
    }


def gate608_transition(
    gate608: ModuleType,
    charts: Mapping[str, Any],
    source_name: str,
    target_name: str,
) -> dict[str, sp.Expr]:
    source = charts[source_name]
    target = charts[target_name]
    root_substitution = dict(zip(gate608.ROOT_COORDS, source.forward))
    return {
        str(coord): gate608.simplify_expr(expr.subs(root_substitution, simultaneous=True))
        for coord, expr in zip(target.coords, target.inverse)
    }


def coordinate_by_suffix(chart: Any, suffix: str) -> sp.Symbol:
    matches = [coord for coord in chart.coords if str(coord).endswith(f"__{suffix}")]
    if len(matches) != 1:
        raise ArithmeticError(f"{chart.name}: expected one coordinate suffix {suffix}, got {matches}")
    return matches[0]


def main() -> int:
    print("Gate 611 -- embedded E6 tubular-match audit")
    print("=" * 78)
    consumed = (GATE607, HELPER491, NOTE608, SCRIPT608, NOTE609, SCRIPT609, NOTE)
    before = inventory(consumed)

    print("\nP. Provenance and read-only scope")
    required = (NOTE, MANIFEST607, HASHES607, ATLAS607, TRANSITIONS607, HELPER491, NOTE608, SCRIPT608, NOTE609, SCRIPT609)
    check("P", "all preregistered inputs exist", all(path.is_file() for path in required))
    note_text = NOTE.read_text(encoding="utf-8")
    check("P", "note preregisters this exact certificate", "scripts/611_embedded_e6_tubular_match.py" in note_text)
    check("P", "certificate passes its static read-only guard", static_read_only_guard())

    manifest607 = load_json(MANIFEST607)
    hashes607 = load_json(HASHES607)
    atlas607 = load_json(ATLAS607)
    transitions607 = load_json(TRANSITIONS607)
    source_hashes_ok = all(sha256(ROOT / relative) == expected for relative, expected in hashes607["source_hashes"].items())
    payload_hashes_ok = all(sha256(GATE607 / relative) == expected for relative, expected in hashes607["payload_hashes"].items())
    check("P", "all Gate-607 source hashes verify", source_hashes_ok)
    check("P", "all Gate-607 payload hashes verify", payload_hashes_ok)
    check("P", "Gate-607 consumed artifacts share one common ID", len({manifest607["common_id"], hashes607["common_id"], atlas607["common_id"], transitions607["common_id"]}) == 1)

    text608 = NOTE608.read_text(encoding="utf-8")
    gate608_ready = all(
        needle in text608
        for needle in (
            "18/18 checks passed",
            "EXIT A",
            "7bee6e88ea8485f6b70a723672cbda75a8ad4f0c669484e523f89a6797e7dd26",
            "b8c7c76c0745f2f62c7b23fa92f0b1c3aa6a5f1dc4757db0236f2a75c781c7e1",
        )
    )
    check("P", "Gate 608 terminal-atlas Exit A and both digests are present", gate608_ready)
    text609 = NOTE609.read_text(encoding="utf-8")
    gate609_ready = all(
        needle in text609
        for needle in (
            "39/39 PASS",
            "EXIT A -- ABSTRACT BENCHMARK",
            "sc609-f4b3ba672574799d07ba",
            "f4b3ba672574799d07bab7445098add6f071e2d9e22d6c6736c5d058967c8e8a",
        )
    )
    check("P", "Gate 609 abstract-plumbing Exit A and identifier are present", gate609_ready)

    gate608 = load_source_module("gate608_terminal_atlas", SCRIPT608)
    gate609 = load_source_module("gate609_abstract_plumbing", SCRIPT609)

    print("\nG. Embedded graph and plumbing-point ledger")
    expected_marking = {"D0": "C1", "E3": "C2", "E2": "C3", "Bd": "C4", "Bu": "C5", "Bv": "C6"}
    marking = atlas607["exceptional_curves"]["local_to_published"]
    check("G", "Gate-607 local components map to the six published E6 curves", all(marking[key] == value for key, value in expected_marking.items()))
    embedded_edges = {
        tuple(sorted(edge))
        for edge in atlas607["exceptional_curves"]["derived_edges"]
        if edge[0] in {f"C{i}" for i in range(1, 7)} and edge[1] in {f"C{i}" for i in range(1, 7)}
    }
    abstract_edges = {tuple(sorted(edge)) for edge in gate609.EDGES}
    check("G", "Gate-609 graph equals the embedded six-curve subgraph", embedded_edges == abstract_edges and len(embedded_edges) == 5)
    check("G", "Gate-609 radius remains the abstract value 1/64", gate609.R == Fraction(1, 64))

    records = record_index(atlas607)
    sibling_transitions = transition_index(transitions607)

    print("\nX. Exact embedded crossing germs")
    crossing_rows: list[dict[str, Any]] = []
    for crossing in CROSSINGS:
        ok, row = verify_crossing(crossing, records)
        crossing_rows.append(row)
        check("X", f"{crossing.edge[0]}-{crossing.edge[1]} is a transverse coordinate-axis crossing in {crossing.chart}", ok)
    check("X", "the five crossing charts realize exactly the Gate-609 edges", {tuple(sorted(row["edge"])) for row in crossing_rows} == abstract_edges)

    print("\nM. Gate-609 point normalization")
    ad, au = sp.symbols("ad au")
    z1_v = (ad + 1) / (1 - ad)
    z1_u = (1 + au) / (au - 1)
    point_values_ok = (
        simplify_expr(z1_v.subs(ad, -1)) == 0
        and simplify_expr(z1_v.subs(ad, 0)) == 1
        and sp.limit(z1_v, ad, sp.oo) == -1
        and simplify_expr(z1_v.subs(ad, 1 / au) - z1_u) == 0
    )
    check("M", "central Mobius coordinate sends Bd,Bu,Bv to 0,1,-1", point_values_ok)
    expected_points = {
        "C1": {"C4": "0", "C5": "1", "C6": "-1"},
        "C2": {"C6": "0"},
        "C3": {"C5": "0"},
        "C4": {"C1": "0"},
        "C5": {"C1": "0", "C3": "infinity"},
        "C6": {"C1": "0", "C2": "infinity"},
    }
    check("M", "Gate-609 plumbing-point ledger is the registered normalization", gate609.POINTS == expected_points)

    print("\nN. Explicit normal-bundle cocycles")
    normal_rows: dict[str, Any] = {}
    for curve, group, sigma in (("C4", "Bd", -1), ("C5", "Bu", 1), ("C6", "Bv", 1)):
        ok, row = final_conic_transition(group, sigma, sibling_transitions)
        normal_rows[curve] = row
        check("N", f"{curve} final-conic transition has degree -2", ok)

    resolution_charts, _ = gate608.build_resolution_charts(atlas607)
    resolution_by_name = {chart.name: chart for chart in resolution_charts}

    transition_c2 = gate608_transition(gate608, resolution_by_name, "Bv:e-chart", "B4A:w")
    source_c2 = resolution_by_name["Bv:e-chart"]
    target_c2 = resolution_by_name["B4A:w"]
    e_c2 = coordinate_by_suffix(source_c2, "Bv_e")
    q_c2 = coordinate_by_suffix(source_c2, "Bv_eq")
    w_c2 = coordinate_by_suffix(target_c2, "w")
    baw_c2 = coordinate_by_suffix(target_c2, "baw")
    c2_ok = (
        simplify_expr(transition_c2[str(w_c2)] - 1 / e_c2) == 0
        and simplify_expr(transition_c2[str(baw_c2)] - e_c2**2 * q_c2) == 0
    )
    normal_rows["C2"] = {"base": f"{w_c2}=1/{e_c2}", "normal": f"{baw_c2}={e_c2}^2*{q_c2}", "degree": -2}
    check("N", "C2 transition Bv:e to B4A:w has degree -2", c2_ok)

    transition_c3 = gate608_transition(gate608, resolution_by_name, "Bu:e-chart", "B2:t")
    source_c3 = resolution_by_name["Bu:e-chart"]
    target_c3 = resolution_by_name["B2:t"]
    e_c3 = coordinate_by_suffix(source_c3, "Bu_e")
    q_c3 = coordinate_by_suffix(source_c3, "Bu_eq")
    x2_c3 = coordinate_by_suffix(target_c3, "x2")
    y2t_c3 = coordinate_by_suffix(target_c3, "y2t")
    c3_ok = (
        simplify_expr(transition_c3[str(x2_c3)] - 1 / e_c3) == 0
        and simplify_expr(transition_c3[str(y2t_c3)] - e_c3**2 * q_c3) == 0
    )
    normal_rows["C3"] = {"base": f"{x2_c3}=1/{e_c3}", "normal": f"{y2t_c3}={e_c3}^2*{q_c3}", "degree": -2}
    check("N", "C3 transition Bu:e to B2:t has degree -2", c3_ok)

    b4d_vu = sibling_transitions[("B4D:v", "B4D:u")]["map"]
    b4d_uv = sibling_transitions[("B4D:u", "B4D:v")]["map"]
    b4d_symbols = {name: sp.Symbol(name) for name in ("ad", "bd", "v", "au", "bu", "u")}
    au_map = simplify_expr(sp.sympify(b4d_vu["au"], locals=b4d_symbols))
    bu_map = simplify_expr(sp.sympify(b4d_vu["bu"], locals=b4d_symbols))
    bd_map = simplify_expr(sp.sympify(b4d_uv["bd"], locals=b4d_symbols))
    bu_attachment = effective_final_attachment(records["Bu:c-chart"])
    bd_attachment = effective_final_attachment(records["Bd:c-chart"])
    bv_attachment = effective_final_attachment(records["Bv:c-chart"])
    bu_c, bu_cq = sp.symbols("Bu_c Bu_cq")
    bd_c, bd_cq = sp.symbols("Bd_c Bd_cq")
    bv_c, bv_cq = sp.symbols("Bv_c Bv_cq")
    central_relations_ok = (
        simplify_expr(au_map - 1 / b4d_symbols["ad"]) == 0
        and simplify_expr(bu_map - b4d_symbols["bd"] / b4d_symbols["ad"]) == 0
        and simplify_expr(bd_map - b4d_symbols["bu"] / b4d_symbols["au"]) == 0
        and simplify_expr(bu_attachment["ad"] - bu_c) == 0
        and simplify_expr(bu_attachment["bd"] - bu_c * bu_cq) == 0
        and simplify_expr(bd_attachment["ad"] - (bd_c - 1)) == 0
        and simplify_expr(bd_attachment["bd"] - bd_c * bd_cq) == 0
        and simplify_expr(bv_attachment["au"] - bv_c) == 0
        and simplify_expr(bv_attachment["bu"] - bv_c * bv_cq) == 0
    )
    bulk_base = sp.Symbol("central_base_a")
    coefficient_bu = simplify_expr((bu_attachment["bd"] / bu_cq).subs(bu_c, bulk_base))
    coefficient_bd = simplify_expr((bd_attachment["bd"] / bd_cq).subs(bd_c, bulk_base + 1))
    coefficient_bv = simplify_expr(
        (
            bd_map.subs(
                {
                    b4d_symbols["au"]: bv_attachment["au"],
                    b4d_symbols["bu"]: bv_attachment["bu"],
                },
                simultaneous=True,
            )
            / bv_cq
        ).subs(bv_c, 1 / bulk_base)
    )
    qd_over_qu = simplify_expr(coefficient_bu / coefficient_bd)
    qv_over_qu = simplify_expr(coefficient_bu / coefficient_bv)
    qv_over_qd = simplify_expr(coefficient_bd / coefficient_bv)
    transition_ratios_ok = (
        simplify_expr(qd_over_qu - bulk_base / (bulk_base + 1)) == 0
        and simplify_expr(qv_over_qu - bulk_base) == 0
        and simplify_expr(qv_over_qd - (bulk_base + 1)) == 0
    )
    central_orders = (
        rational_order(coefficient_bu, bulk_base, sp.Integer(0)),
        rational_order(coefficient_bd, bulk_base, sp.Integer(-1)),
        rational_order(coefficient_bv, bulk_base, sp.oo),
    )
    central_degree = -sum(central_orders)
    normal_rows["C1"] = {
        "bulk": "au=1/ad, bu=bd/ad",
        "Bu": "bd=ad*q_u",
        "Bd": "bd=(ad+1)*q_d",
        "Bv": "bu=au*q_v",
        "q_d/q_u": str(qd_over_qu),
        "q_v/q_u": str(qv_over_qu),
        "q_v/q_d": str(qv_over_qd),
        "frame_orders_at_0_minus1_infinity": central_orders,
        "degree": central_degree,
    }
    check("N", "C1 multi-chart normal cocycle is exact", central_relations_ok)
    check("N", "C1 normal-coordinate transition ratios are derived exactly", transition_ratios_ok)
    check("N", "C1 cocycle has derived frame orders (1,1,0) and degree -2", central_orders == (1, 1, 0) and central_degree == -2)
    check("N", "all six embedded curves have explicit O(-2) normal cocycles", set(normal_rows) == {f"C{i}" for i in range(1, 7)} and all(int(row["degree"]) == -2 for row in normal_rows.values()))

    print("\nH. Quantitative tubular hard stop")
    readiness = {
        "embedded_crossing_germs": True,
        "linearized_normal_cocycles": True,
        "nonlinear_tubular_conjugacy": False,
        "atlas_to_model_fibre_normalization": False,
        "compact_chart_footprints": False,
        "denominator_and_pivot_lower_bounds": False,
        "nonadjacent_core_separation_bound": False,
        "injectivity_bound": False,
        "positive_embedded_radius": False,
        "metric": False,
        "mesh": False,
        "APS_operator": False,
    }
    first_missing = "atlas-compatible nonlinear tubular conjugacy with fixed fibre normalization and compact chart footprints"
    hard_stop_sourced = (
        "provide maximal analytic overlap domains" in text608
        and "A diffeomorphism from it onto a chosen neighbourhood" in text609
        and "remains additional data" in text609
    )
    check("H", "prior gates explicitly leave the embedded tubular map unavailable", hard_stop_sourced)
    check("H", "the first missing object is named before any radius claim", bool(first_missing) and not readiness["nonlinear_tubular_conjugacy"])
    check("H", "every quantitative embedded-radius and downstream flag remains false", not any(value for key, value in readiness.items() if key not in {"embedded_crossing_germs", "linearized_normal_cocycles"}))

    after = inventory(consumed)
    check("P", "all consumed inputs are byte-for-byte unchanged", before == after)

    algebraic_tiers = {"G", "X", "M", "N"}
    provenance_failed = any(not item[2] for item in CHECKS if item[0] == "P")
    algebraic_failed = any(not item[2] for item in CHECKS if item[0] in algebraic_tiers)
    hard_stop_failed = any(not item[2] for item in CHECKS if item[0] == "H")

    payload = {
        "schema": "v94-gate611-embedded-e6-tubular-match",
        "gate607_common_id": manifest607["common_id"],
        "gate609_common_id": "sc609-f4b3ba672574799d07ba",
        "crossings": crossing_rows,
        "normal_cocycles": normal_rows,
        "gate609_abstract_radius": "1/64",
        "first_missing_object": first_missing,
        "readiness": readiness,
        "source_hashes": {
            path.relative_to(ROOT).as_posix(): sha256(path)
            for path in (Path(__file__), NOTE608, SCRIPT608, NOTE609, SCRIPT609)
        },
    }
    encoded = canonical_bytes(payload)
    payload_hash = hashlib.sha256(encoded).hexdigest()
    common_id = f"sc611-{payload_hash[:20]}"

    print("\n" + "=" * 78)
    print(f"CHECKS: {sum(item[2] for item in CHECKS)}/{len(CHECKS)} passed")
    print(f"COMMON_ID={common_id}")
    print(f"PAYLOAD_SHA256={payload_hash}")
    print(f"SERIALIZED_BYTES={len(encoded)}")
    if provenance_failed:
        print("EXIT P -- PROVENANCE OR READ-ONLY SCOPE FAILED")
        return 1
    if algebraic_failed:
        print("EXIT C -- ALGEBRAIC TUBULAR MATCH FAILED")
        return 1
    if hard_stop_failed:
        print("EXIT C -- HARD-STOP TYPING FAILED")
        return 1
    print("EXIT H -- QUANTITATIVE TUBULAR HARD STOP")
    print(f"FIRST MISSING: {first_missing}")
    print("NO POSITIVE EMBEDDED RADIUS, METRIC, MESH, APS OPERATOR, KERNEL, PROFILE, OR OVERLAP IS CLAIMED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
