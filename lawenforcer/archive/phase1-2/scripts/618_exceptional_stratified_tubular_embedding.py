#!/usr/bin/env python3
"""Gate 618: stratified exceptional routes for the E6 tubular atlas."""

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
NOTE = ROOT / "EXCEPTIONAL_STRATIFIED_TUBULAR_EMBEDDING_GATE_v94.md"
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
NOTE611 = ROOT / "EMBEDDED_E6_TUBULAR_MATCH_GATE_v94.md"
SCRIPT611 = ROOT / "scripts" / "611_embedded_e6_tubular_match.py"
NOTE612 = ROOT / "QUANTITATIVE_E6_TUBULAR_RADIUS_GATE_v94.md"
SCRIPT612 = ROOT / "scripts" / "612_quantitative_e6_tubular_radius.py"
NOTE614 = ROOT / "GLOBAL_E6_TUBULAR_EMBEDDING_GATE_v94.md"
SCRIPT614 = ROOT / "scripts" / "614_global_e6_tubular_embedding.py"
NOTE616 = ROOT / "AMBIENT_FOOTPRINT_TUBULAR_EMBEDDING_GATE_v94.md"
SCRIPT616 = ROOT / "scripts" / "616_ambient_footprint_tubular_embedding.py"
NOTE617 = ROOT / "EQUATION_AWARE_TUBULAR_SEPARATION_GATE_v94.md"
SCRIPT617 = ROOT / "scripts" / "617_equation_aware_tubular_separation.py"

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
    forbidden = {"write_text", "write_bytes", "touch", "unlink", "rename", "replace", "mkdir", "rmdir", "dump", "save", "savez", "savez_compressed"}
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


def unique_nonconstant(expressions: Sequence[sp.Expr], simplify: Any) -> tuple[sp.Expr, ...]:
    result: list[sp.Expr] = []
    for expression in expressions:
        value = simplify(expression)
        if value.is_number:
            continue
        if all(simplify(value - known) != 0 and simplify(value + known) != 0 for known in result):
            result.append(value)
    return tuple(result)


@dataclass(frozen=True)
class Step:
    kind: str
    source: str
    target: str


def sibling_index(artifact: Mapping[str, Any]) -> dict[tuple[str, str], Mapping[str, Any]]:
    return {(row["source"], row["target"]): row for group in artifact["groups"].values() for row in group["directed_transition_maps"]}


def sibling_step(gate608: ModuleType, siblings: Mapping[tuple[str, str], Mapping[str, Any]], charts: Mapping[str, Any], source: str, target: str) -> tuple[dict[sp.Symbol, sp.Expr], tuple[sp.Expr, ...]]:
    row = siblings[(source, target)]
    source_chart, target_chart = charts[source], charts[target]
    mapping: dict[sp.Symbol, sp.Expr] = {}
    for raw_name, expression in row["map"].items():
        target_symbol = gate608.symbol_named(target_chart.raw_coords, raw_name)
        mapping[target_chart.raw_to_scoped[target_symbol]] = gate608.parse_scoped(expression, source_chart.raw_to_scoped)
    raw_factors = row.get("overlap_nonzero_denominators", ())
    if isinstance(raw_factors, str):
        raw_factors = (raw_factors,)
    factors = tuple(gate608.parse_scoped(str(value), source_chart.raw_to_scoped) for value in raw_factors)
    return mapping, factors


def attachment_step(gate608: ModuleType, charts: Mapping[str, Any], source: str, target: str) -> tuple[dict[sp.Symbol, sp.Expr], tuple[sp.Expr, ...]]:
    if charts[source].parent == target:
        child, parent = charts[source], charts[target]
        up = dict(child.edge_forward)
        down = gate608.solve_edge_inverse(parent.coords, child.coords, child.edge_forward)
        denominators = gate608.unique_denominators(tuple(down.values()))
        pulled = tuple(gate608.simplify_expr(value.subs(up, simultaneous=True)) for value in denominators)
        return up, pulled
    if charts[target].parent == source:
        parent, child = charts[source], charts[target]
        down = gate608.solve_edge_inverse(parent.coords, child.coords, child.edge_forward)
        denominators = gate608.unique_denominators(tuple(down.values()))
        return down, denominators
    raise ArithmeticError(f"{source}->{target} is not a parent/child step")


def build_route(gate608: ModuleType, siblings: Mapping[tuple[str, str], Mapping[str, Any]], charts: Mapping[str, Any], table: Mapping[tuple[str, str], Any], steps: Sequence[Step]) -> dict[str, Any]:
    source, target = steps[0].source, steps[-1].target
    current = source
    coordinate_map = {coord: coord for coord in charts[source].coords}
    route_factors: list[sp.Expr] = []
    step_rows: list[dict[str, Any]] = []
    for step in steps:
        if step.source != current:
            raise ArithmeticError(f"broken route at {current}: {step}")
        if step.kind == "sibling":
            local_map, local_factors = sibling_step(gate608, siblings, charts, step.source, step.target)
        elif step.kind == "attachment":
            local_map, local_factors = attachment_step(gate608, charts, step.source, step.target)
        else:
            raise ArithmeticError(f"unknown route step {step.kind}")
        pulled_factors = tuple(gate608.simplify_expr(value.subs(coordinate_map, simultaneous=True)) for value in local_factors)
        for pulled in pulled_factors:
            numerator, denominator = sp.fraction(sp.cancel(pulled))
            route_factors.extend((gate608.simplify_expr(numerator), gate608.simplify_expr(denominator)))
        coordinate_map = {coord: gate608.simplify_expr(value.subs(coordinate_map, simultaneous=True)) for coord, value in local_map.items()}
        step_rows.append({"kind": step.kind, "source": step.source, "target": step.target, "map": {str(key): str(value) for key, value in local_map.items()}, "local_nonzero_factors": [str(value) for value in local_factors], "source_pulled_nonzero_factors": [str(value) for value in pulled_factors]})
        current = step.target
    dense = dict(zip(charts[target].coords, table[(source, target)].expressions))
    agrees = set(coordinate_map) == set(dense) and all(gate608.simplify_expr(coordinate_map[key] - dense[key]) == 0 for key in dense)
    factors = unique_nonconstant(route_factors, gate608.simplify_expr)
    return {"source": source, "target": target, "steps": step_rows, "map": {str(key): str(value) for key, value in coordinate_map.items()}, "source_nonzero_factors": [str(value) for value in factors], "agrees_with_dense_map": agrees, "factor_expressions": factors}


def route_factor_support(gate608: ModuleType, gate616: ModuleType, charts: Mapping[str, Any], route: Mapping[str, Any], edge_key: tuple[str, str]) -> dict[str, Any]:
    source = route["source"]
    expected_raw = {
        tuple(sorted(("B4D:v", "B4D:u"))): ("ad", (sp.Integer(0),)),
        tuple(sorted(("B4D:v", "Bd:c-chart"))): ("Bd_c", (sp.Integer(0),)),
        tuple(sorted(("B4D:u", "Bd:c-chart"))): ("Bd_c", (sp.Integer(0), sp.Integer(1))),
        tuple(sorted(("B4D:v", "Bu:c-chart"))): ("Bu_c", (sp.Integer(0),)),
        tuple(sorted(("B4D:u", "Bv:c-chart"))): ("Bv_c", (sp.Integer(0),)),
        tuple(sorted(("Bd:c-chart", "Bd:e-chart"))): ("Bd_cr", (sp.Integer(0),)),
        tuple(sorted(("Bu:c-chart", "Bu:e-chart"))): ("Bu_cr", (sp.Integer(0),)),
        tuple(sorted(("Bv:c-chart", "Bv:e-chart"))): ("Bv_cr", (sp.Integer(0),)),
        tuple(sorted(("Bu:e-chart", "B2:t"))): ("Bu_e", (sp.Integer(0),)),
        tuple(sorted(("Bv:e-chart", "B4A:w"))): ("Bv_e", (sp.Integer(0),)),
    }
    raw_name, allowed_roots = expected_raw[edge_key]
    base = gate616.raw(charts[source], raw_name)
    rows: list[dict[str, Any]] = []
    all_supported = True
    for factor in route["factor_expressions"]:
        polynomial = sp.Poly(sp.factor(factor), base)
        roots = tuple(sorted((gate608.simplify_expr(root) for root in sp.solve(polynomial.as_expr(), base)), key=str))
        supported = not (factor.free_symbols - {base}) and set(roots) <= set(allowed_roots)
        all_supported = all_supported and supported
        rows.append({"factor": str(factor), "base_coordinate": str(base), "zero_roots": [str(value) for value in roots], "allowed_roots": [str(value) for value in allowed_roots], "supported": supported})
    return {"edge": edge_key, "source": source, "factor_rows": rows, "all_factors_supported": all_supported}


def main() -> int:
    global JSON_MODE
    JSON_MODE = "--json" in sys.argv
    if not JSON_MODE:
        print("Gate 618 -- exceptional-stratified tubular embedding")
        print("=" * 78)

    consumed = (GATE607, HELPER491, NOTE608, SCRIPT608, NOTE609, SCRIPT609, NOTE611, SCRIPT611, NOTE612, SCRIPT612, NOTE614, SCRIPT614, NOTE616, SCRIPT616, NOTE617, SCRIPT617, NOTE, SCRIPT)
    before = inventory(consumed)
    required = (MANIFEST607, HASHES607, ATLAS607, TRANSITIONS607, HELPER491, NOTE608, SCRIPT608, NOTE609, SCRIPT609, NOTE611, SCRIPT611, NOTE612, SCRIPT612, NOTE614, SCRIPT614, NOTE616, SCRIPT616, NOTE617, SCRIPT617, NOTE, SCRIPT)
    check("P", "all preregistered inputs exist", all(path.is_file() for path in required))
    check("P", "Gate618 was preregistered before this evaluator", "Everything above this line was frozen before the certificate was created" in NOTE.read_text(encoding="utf-8"))
    check("P", "the evaluator passes its static read-only guard", static_read_only_guard())

    manifest, hashes, atlas, transition_artifact = load_json(MANIFEST607), load_json(HASHES607), load_json(ATLAS607), load_json(TRANSITIONS607)
    check("P", "all Gate607 source hashes verify", all(sha256(ROOT / rel) == expected for rel, expected in hashes["source_hashes"].items()))
    check("P", "all Gate607 payload hashes verify", all(sha256(GATE607 / rel) == expected for rel, expected in hashes["payload_hashes"].items()))
    check("P", "Gate607 payload common IDs agree", len({manifest["common_id"], hashes["common_id"], atlas["common_id"], transition_artifact["common_id"]}) == 1)
    text617 = NOTE617.read_text(encoding="utf-8")
    check("P", "Gate617 retains audited 22/22 Exit H", all(item in text617 for item in ("22/22 checks passed", "EXIT H -- EQUATION-AWARE HARD STOP", "sc617-988b90eb4f0d1e3e8e2e", "LARGEST_CERTIFIED_EMBEDDED_RADIUS=none")))

    gate608 = load_source_module("gate608_for_gate618", SCRIPT608)
    gate612 = load_source_module("gate612_for_gate618", SCRIPT612)
    gate614 = load_source_module("gate614_for_gate618", SCRIPT614)
    gate616 = load_source_module("gate616_for_gate618", SCRIPT616)
    gate617 = load_source_module("gate617_for_gate618", SCRIPT617)
    resolution, _ = gate608.build_resolution_charts(atlas)
    charts = {chart.name: chart for chart in resolution}
    selected = [charts[name] for name in gate616.SELECTED_CHARTS]
    table, dense_digest = gate608.materialize_dense_transitions(selected)
    siblings = sibling_index(transition_artifact)
    check("X", "all 90 selected dense comparison maps remain materialized", len(table) == 90)

    route_specs: list[tuple[tuple[str, str], tuple[Step, ...]]] = [
        (tuple(sorted(("B4D:v", "B4D:u"))), (Step("sibling", "B4D:v", "B4D:u"),)),
        (tuple(sorted(("B4D:v", "Bd:c-chart"))), (Step("attachment", "Bd:c-chart", "B4D:v"),)),
        (tuple(sorted(("B4D:u", "Bd:c-chart"))), (Step("attachment", "Bd:c-chart", "B4D:v"), Step("sibling", "B4D:v", "B4D:u"))),
        (tuple(sorted(("B4D:v", "Bu:c-chart"))), (Step("attachment", "Bu:c-chart", "B4D:v"),)),
        (tuple(sorted(("B4D:u", "Bv:c-chart"))), (Step("attachment", "Bv:c-chart", "B4D:u"),)),
        (tuple(sorted(("Bd:c-chart", "Bd:e-chart"))), (Step("sibling", "Bd:c-chart", "Bd:e-chart"),)),
        (tuple(sorted(("Bu:c-chart", "Bu:e-chart"))), (Step("sibling", "Bu:c-chart", "Bu:e-chart"),)),
        (tuple(sorted(("Bv:c-chart", "Bv:e-chart"))), (Step("sibling", "Bv:c-chart", "Bv:e-chart"),)),
        (tuple(sorted(("Bu:e-chart", "B2:t"))), (Step("attachment", "Bu:e-chart", "B4D:v"), Step("attachment", "B4D:v", "B3:v"), Step("attachment", "B3:v", "B2:x1"), Step("sibling", "B2:x1", "B2:t"))),
        (tuple(sorted(("Bv:e-chart", "B4A:w"))), (Step("attachment", "Bv:e-chart", "B4D:u"), Step("attachment", "B4D:u", "B3:v"), Step("sibling", "B3:v", "B3:x1"), Step("attachment", "B3:x1", "B4A:w"))),
    ]
    route_rows: list[dict[str, Any]] = []
    support_rows: list[dict[str, Any]] = []
    for edge_key, steps in route_specs:
        route = build_route(gate608, siblings, charts, table, steps)
        support = route_factor_support(gate608, gate616, charts, route, edge_key)
        route_rows.append({key: value for key, value in route.items() if key != "factor_expressions"})
        support_rows.append(support)
    check("X", "all ten intended-edge routes agree exactly with dense maps on their strata", len(route_rows) == 10 and all(row["agrees_with_dense_map"] for row in route_rows))
    check("X", "every route carries explicit pulled-back principal-open factors", all(row["source_nonzero_factors"] for row in route_rows))
    check("F", "all route factor zero sets are supported on the registered exceptional coordinates", all(row["all_factors_supported"] for row in support_rows))

    selected_radius = RADIUS_LADDER[0]
    proof_footprints = gate616.make_footprints(charts, gate616.PROOF, selected_radius)
    route_lookup = {tuple(sorted((row["source"], row["target"]))): row for row in route_rows}
    edge_arm_rows: list[dict[str, Any]] = []
    unresolved_edge_rows: list[dict[str, Any]] = []
    for edge_key in sorted(gate616.EDGE_KEYS):
        left, right = edge_key
        forward = gate616.transition_map(table, charts, left, right)
        reverse = gate616.transition_map(table, charts, right, left)
        for left_arm in proof_footprints[left]:
            for right_arm in proof_footprints[right]:
                separator = gate616.arm_separator(left_arm, right_arm, forward)
                if separator is None:
                    separator = gate616.arm_separator(right_arm, left_arm, reverse)
                if separator is not None:
                    edge_arm_rows.append({"edge": edge_key, "left_arm": left_arm.name, "right_arm": right_arm.name, "classification": "disjoint", "certificate": separator})
                else:
                    row = {"edge": edge_key, "left_arm": left_arm.name, "right_arm": right_arm.name, "classification": "unresolved route-domain candidate", "route_source": route_lookup[edge_key]["source"], "route_target": route_lookup[edge_key]["target"], "route_factors": route_lookup[edge_key]["source_nonzero_factors"], "certified": False, "missing": "factor lower bounds derived from both pulled arm predicates, plus forward/inverse predicate preservation"}
                    edge_arm_rows.append(row)
                    unresolved_edge_rows.append(row)
    edge_exhaustion = not unresolved_edge_rows
    check("H", "unresolved intended-edge arm pairs are retained rather than promoted by scalar constants", bool(unresolved_edge_rows) and not edge_exhaustion)

    required_owner = {
        ("B4D:v", "0"): "Bu:c/e resolution charts",
        ("B4D:v", "-1"): "Bd:c/e resolution charts",
        ("B4D:u", "0"): "Bv:c/e resolution charts",
        ("B4D:u", "-1"): "Bd:c/e resolution charts",
        ("Bd:c-chart", "0"): "Bd:c-chart axis",
        ("Bu:c-chart", "0"): "Bu:c-chart axis",
        ("Bv:c-chart", "0"): "Bv:c-chart axis",
        ("Bu:e-chart", "0"): "Bu:e-chart crossing axis",
        ("Bv:e-chart", "0"): "Bv:e-chart crossing axis",
    }
    zero_owner_rows: list[dict[str, Any]] = []
    for support in support_rows:
        for factor_row in support["factor_rows"]:
            for root in factor_row["zero_roots"]:
                zero_owner_rows.append({"edge": support["edge"], "source": support["source"], "factor": factor_row["factor"], "zero_root": root, "required_owner": required_owner.get((support["source"], root)), "equation_predicate_ownership_certified": False, "missing": "pull the source and target arm predicates to the factor-zero stratum and prove exclusion or named-chart ownership"})
    zero_ownership_materialized = bool(zero_owner_rows) and all(row["equation_predicate_ownership_certified"] for row in zero_owner_rows)
    check("H", "zero-stratum owner labels are not mistaken for equation/predicate ownership proofs", bool(zero_owner_rows) and not zero_ownership_materialized)

    # Gate609 explicitly stops before a diffeomorphism into Gate607, while
    # Gates612--617 supply uniform implicit existence/containment ledgers but
    # no serialized pointwise source representative and local-map evaluator.
    # Therefore model-to-proof arm inclusion cannot be substituted for the
    # registered armwise pullback obligation.
    text609 = NOTE609.read_text(encoding="utf-8")
    abstract_only = "A diffeomorphism from it onto a chosen neighbourhood" in text609 and "remains additional data" in text609
    pointwise_source_map_serialized = False
    armwise_pullback_rows: list[dict[str, Any]] = []
    for chart_name, arms in proof_footprints.items():
        for arm in arms:
            armwise_pullback_rows.append({"source_arm": arm.name, "target_chart": chart_name, "target_arm": arm.name, "source_to_ambient_evaluator": None, "all_target_predicates_pulled_back": False, "reason": "no serialized pointwise Gate609-source to Gate607-ambient map"})
    check("H", "Gate609 remains abstract and no pointwise source-to-ambient map is invented", abstract_only and not pointwise_source_map_serialized and len(armwise_pullback_rows) == 15)

    compact_source_pullback_cover = False
    exceptional_nonedges_complete = False
    transition_reflection = False
    largest_embedded = None
    first_unresolved = unresolved_edge_rows[0]
    first_missing = f"predicate-derived principal-open/exceptional exhaustion for {first_unresolved['left_arm']} <-> {first_unresolved['right_arm']} on {first_unresolved['edge'][0]} <-> {first_unresolved['edge'][1]}"
    check("H", "exceptional nonedge completion is withheld without pointwise source images", not exceptional_nonedges_complete)
    check("H", "transition reflection and embedded radius are withheld", not transition_reflection and largest_embedded is None)

    readiness = {"stratified_intended_edge_routes": True, "intended_edge_arm_rows": False, "exceptional_zero_stratum_ownership": False, "pointwise_source_to_ambient_map": False, "compact_source_pullback_cover": False, "exceptional_nonedge_classification": False, "transition_reflection": False, "positive_embedded_radius": False, "global_K3_metric": False, "HYM_connection": False, "conforming_mesh": False, "embedded_collar_flow": False, "APS_matrix": False, "numerical_kernel": False, "charged_profiles": False, "overlap_integrals": False}
    check("S", "no metric/HYM/mesh/APS/profile/overlap readiness is promoted", not any(readiness[key] for key in ("global_K3_metric", "HYM_connection", "conforming_mesh", "embedded_collar_flow", "APS_matrix", "numerical_kernel", "charged_profiles", "overlap_integrals")))

    payload = {
        "gate": 618,
        "gate607_common_id": manifest["common_id"],
        "gate617_common_id": "sc617-988b90eb4f0d1e3e8e2e",
        "dense_transition_digest": dense_digest,
        "intended_edge_routes": route_rows,
        "route_factor_support": support_rows,
        "intended_edge_arm_pair_rows": edge_arm_rows,
        "zero_stratum_ownership": zero_owner_rows,
        "armwise_source_pullback_rows": armwise_pullback_rows,
        "global_embedding": {"stratified_intended_edges": edge_exhaustion, "pointwise_source_map_serialized": pointwise_source_map_serialized, "compact_source_pullback_cover": compact_source_pullback_cover, "exceptional_nonedges_complete": exceptional_nonedges_complete, "transition_reflection": transition_reflection, "largest_certified_embedded_radius": None, "first_missing_bound": first_missing},
        "readiness": readiness,
        "proof_arithmetic": "exact registered sibling/attachment routes and rational bounds; no sampling",
    }
    encoded = canonical_bytes(payload)
    payload_hash = hashlib.sha256(encoded).hexdigest()
    common_id = f"sc618-{payload_hash[:20]}"
    check("S", "the canonical payload round-trips byte-stably", canonical_bytes(json.loads(encoded.decode("ascii"))) == encoded)
    after = inventory(consumed)
    check("P", "all consumed inputs are byte-for-byte unchanged", before == after)

    provenance_failure = any(tier == "P" and not ok for tier, _, ok, _ in CHECKS)
    construction_failure = any(tier == "X" and not ok for tier, _, ok, _ in CHECKS)
    if provenance_failure:
        exit_name, code = "EXIT P -- PROVENANCE/SCOPE FAILURE", 2
    elif construction_failure:
        exit_name, code = "EXIT C -- EXACT STRATIFIED-ATLAS FAILURE", 3
    elif largest_embedded is not None and not any(not ok for _, _, ok, _ in CHECKS):
        exit_name, code = "EXIT A -- EXCEPTIONAL-STRATIFIED TUBULAR EMBEDDING", 0
    else:
        exit_name, code = "EXIT H -- EXCEPTIONAL-STRATIFICATION HARD STOP", 4
    output = {"common_id": common_id, "payload_sha256": payload_hash, "serialized_bytes": len(encoded), "checks_passed": sum(ok for _, _, ok, _ in CHECKS), "checks_total": len(CHECKS), "exit": exit_name, "payload": payload}
    if JSON_MODE:
        print(canonical_bytes(output).decode("ascii"))
    else:
        print("\n" + "=" * 78)
        print(f"{output['checks_passed']}/{output['checks_total']} checks passed")
        print(exit_name)
        print("LARGEST_CERTIFIED_EMBEDDED_RADIUS=none")
        print(f"FIRST_MISSING_BOUND={first_missing}")
        print(f"COMMON_ID={common_id}")
        print(f"PAYLOAD_SHA256={payload_hash}")
        print(f"SERIALIZED_BYTES={len(encoded)}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
