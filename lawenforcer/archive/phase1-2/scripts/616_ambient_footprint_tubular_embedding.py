#!/usr/bin/env python3
"""Gate 616: explicit ambient footprints and global E6 tube embedding.

All set decisions use exact rational complex-disc majorants.  Each of the ten
terminal charts receives an executable finite union of arm predicates.  Exact
Gate-608 transitions are pulled through those predicates to classify the
complete proof-footprint overlap graph.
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
NOTE = ROOT / "AMBIENT_FOOTPRINT_TUBULAR_EMBEDDING_GATE_v94.md"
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

MODEL = {"B": Fraction(5, 4), "C": Fraction(1, 3), "delta": Fraction(1, 4), "normal_factor": Fraction(5)}
PROOF = {"B": Fraction(3, 2), "C": Fraction(2, 5), "delta": Fraction(1, 5), "normal_factor": Fraction(6)}
RADIUS_LADDER = tuple(Fraction(1, 2**power) for power in (16, 18, 20, 22, 24, 26, 28, 30))
SELECTED_CHARTS = (
    "B4D:v", "B4D:u", "B4A:w", "B2:t", "Bd:e-chart",
    "Bd:c-chart", "Bu:e-chart", "Bu:c-chart", "Bv:e-chart", "Bv:c-chart",
)
ACTUAL_EDGES = (
    ("B4D:v", "B4D:u"),
    ("B4D:v", "Bd:c-chart"),
    ("B4D:u", "Bd:c-chart"),
    ("B4D:v", "Bu:c-chart"),
    ("B4D:u", "Bv:c-chart"),
    ("Bd:c-chart", "Bd:e-chart"),
    ("Bu:c-chart", "Bu:e-chart"),
    ("Bv:c-chart", "Bv:e-chart"),
    ("Bu:e-chart", "B2:t"),
    ("Bv:e-chart", "B4A:w"),
)
EDGE_KEYS = {tuple(sorted(edge)) for edge in ACTUAL_EDGES}
TRIPLE = ("B4D:v", "B4D:u", "Bd:c-chart")
SIGMA = {"Bd": -1, "Bu": 1, "Bv": 1}
CURVE_EDGES = {tuple(sorted(edge)) for edge in (("C1", "C4"), ("C1", "C5"), ("C1", "C6"), ("C2", "C6"), ("C3", "C5"))}
CURVES = tuple(f"C{i}" for i in range(1, 7))
CURVE_NONEDGES = tuple(sorted({tuple(sorted((a, b))) for i, a in enumerate(CURVES) for b in CURVES[i + 1 :]} - CURVE_EDGES))

Z, W, D = sp.symbols("param_z param_w param_d")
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


def as_fraction(value: sp.Expr | int | Fraction) -> Fraction:
    if isinstance(value, Fraction):
        return value
    rational = sp.Rational(value)
    return Fraction(int(rational.p), int(rational.q))


def raw(chart: Any, name: str) -> sp.Symbol:
    key = sp.Symbol(name)
    if key not in chart.raw_to_scoped:
        raise ArithmeticError(f"{chart.name}: missing raw coordinate {name}")
    return chart.raw_to_scoped[key]


@dataclass(frozen=True)
class BoundTest:
    expression: sp.Expr
    bound: Fraction
    label: str

    def payload(self) -> dict[str, str]:
        return {"expression": str(self.expression), "bound": ftext(self.bound) or "", "label": self.label}


@dataclass(frozen=True)
class Arm:
    chart: str
    name: str
    curve: str
    equation: sp.Expr
    coordinates: tuple[sp.Symbol, ...]
    parameterization: Mapping[sp.Symbol, sp.Expr]
    parameter_bounds: Mapping[sp.Symbol, Fraction]
    upper: tuple[BoundTest, ...]
    lower: tuple[BoundTest, ...]

    def payload(self) -> dict[str, Any]:
        return {
            "chart": self.chart,
            "name": self.name,
            "curve": self.curve,
            "equation": str(self.equation),
            "parameterization": {str(key): str(value) for key, value in self.parameterization.items()},
            "parameter_bounds": {str(key): ftext(value) for key, value in self.parameter_bounds.items()},
            "upper_modulus_tests": [item.payload() for item in self.upper],
            "lower_modulus_tests": [item.payload() for item in self.lower],
        }


def make_footprints(charts: Mapping[str, Any], constants: Mapping[str, Fraction], radius: Fraction) -> dict[str, tuple[Arm, ...]]:
    B, C, delta = constants["B"], constants["C"], constants["delta"]
    N = constants["normal_factor"] * radius
    Rfinal, Rcross, Rbulk = 16 * N, 2 * N**2, 32 * N**2
    result: dict[str, list[Arm]] = {name: [] for name in SELECTED_CHARTS}

    def add(chart_name: str, name: str, curve: str, param: Mapping[sp.Symbol, sp.Expr], pbounds: Mapping[sp.Symbol, Fraction], upper: Sequence[tuple[sp.Expr, Fraction, str]], lower: Sequence[tuple[sp.Expr, Fraction, str]] = ()) -> None:
        chart = charts[chart_name]
        result[chart_name].append(Arm(chart_name, name, curve, chart.equation, chart.coords, dict(param), dict(pbounds), tuple(BoundTest(*item) for item in upper), tuple(BoundTest(*item) for item in lower)))

    ad, bd, v = (raw(charts["B4D:v"], item) for item in ("ad", "bd", "v"))
    add("B4D:v", "central_bulk_v", "C1", {ad: Z, bd: W, v: D}, {Z: B, W: N, D: Rbulk}, ((ad, B, "base"), (bd, N, "normal"), (v, Rbulk, "pivot")), ((ad, delta, "exclude_ad=0"), (ad + 1, delta, "exclude_ad=-1")))
    au, bu, u = (raw(charts["B4D:u"], item) for item in ("au", "bu", "u"))
    add("B4D:u", "central_bulk_u", "C1", {au: Z, bu: W, u: D}, {Z: B, W: N, D: Rbulk}, ((au, B, "base"), (bu, N, "normal"), (u, Rbulk, "pivot")), ((au, delta, "exclude_au=0"), (au + 1, delta, "exclude_au=-1")))

    baw, rw, ww = (raw(charts["B4A:w"], item) for item in ("baw", "rw", "w"))
    add("B4A:w", "C2_reciprocal_cap", "C2", {ww: Z, baw: W, rw: D}, {Z: B, W: N, D: Rcross}, ((ww, B, "base"), (baw, N, "normal"), (rw, Rcross, "pivot")))
    tt, x2, y2t = (raw(charts["B2:t"], item) for item in ("t", "x2", "y2t"))
    add("B2:t", "C3_reciprocal_cap", "C3", {x2: Z, y2t: W, tt: D}, {Z: B, W: N, D: Rcross}, ((x2, B, "base"), (y2t, N, "normal"), (tt, Rcross, "pivot")))

    for group, curve, outer_curve in (("Bd", "C4", None), ("Bu", "C5", "C3"), ("Bv", "C6", "C2")):
        sigma = sp.Integer(SIGMA[group])
        echart = charts[f"{group}:e-chart"]
        ee, eq, er = (raw(echart, item) for item in (f"{group}_e", f"{group}_eq", f"{group}_er"))
        add(echart.name, f"{curve}_final_e_cap", curve, {eq: Z, ee: W, er: sigma * Z**2 + D}, {Z: B, W: N, D: Rfinal}, ((eq, B, "base"), (ee, N, "normal"), (er - sigma * eq**2, Rfinal, "pivot_error")))
        if outer_curve:
            add(echart.name, f"{outer_curve}_outer_e_cap", outer_curve, {ee: Z, eq: W, er: D}, {Z: B, W: N, D: Rcross}, ((ee, B, "base"), (eq, N, "normal"), (er, Rcross, "pivot_error")))

        cchart = charts[f"{group}:c-chart"]
        cc, cq, cr = (raw(cchart, item) for item in (f"{group}_c", f"{group}_cq", f"{group}_cr"))
        add(cchart.name, f"{curve}_final_c_cap", curve, {cq: Z, cc: W, cr: sigma * Z**2 + D}, {Z: B, W: N, D: Rfinal}, ((cq, B, "base"), (cc, N, "normal"), (cr - sigma * cq**2, Rfinal, "pivot_error")))
        add(cchart.name, f"C1_{group}_crossing_arm", "C1", {cc: Z, cq: W, cr: D}, {Z: C, W: N, D: Rcross}, ((cc, C, "base"), (cq, N, "normal"), (cr, Rcross, "pivot_error")))
    return {key: tuple(value) for key, value in result.items()}


def abs_square(value: sp.Expr) -> sp.Expr:
    return sp.simplify(sp.expand_complex(value * sp.conjugate(value)))


def arm_contains(arm: Arm, values: Mapping[sp.Symbol, sp.Expr]) -> bool:
    if sp.simplify(arm.equation.subs(values, simultaneous=True)) != 0:
        return False
    for item in arm.upper:
        value = sp.simplify(item.expression.subs(values, simultaneous=True))
        if sp.simplify(abs_square(value) - sp.Rational(item.bound.numerator, item.bound.denominator) ** 2) > 0:
            return False
    for item in arm.lower:
        value = sp.simplify(item.expression.subs(values, simultaneous=True))
        if sp.simplify(abs_square(value) - sp.Rational(item.bound.numerator, item.bound.denominator) ** 2) < 0:
            return False
    return True


def footprint_contains(footprints: Mapping[str, tuple[Arm, ...]], chart_name: str, values: Mapping[sp.Symbol, sp.Expr]) -> bool:
    return any(arm_contains(arm, values) for arm in footprints[chart_name])


def transition_map(table: Mapping[tuple[str, str], Any], charts: Mapping[str, Any], source: str, target: str) -> dict[sp.Symbol, sp.Expr]:
    return dict(zip(charts[target].coords, table[(source, target)].expressions))


def map_values(mapping: Mapping[sp.Symbol, sp.Expr], values: Mapping[sp.Symbol, sp.Expr]) -> dict[sp.Symbol, sp.Expr]:
    return {key: sp.cancel(value.subs(values, simultaneous=True)) for key, value in mapping.items()}


def polynomial_disc_bounds(expression: sp.Expr, variables: Sequence[sp.Symbol], bounds: Mapping[sp.Symbol, Fraction]) -> tuple[Fraction, Fraction]:
    polynomial = sp.Poly(sp.expand(expression), *variables, domain=sp.QQ)
    center = Fraction(0)
    radius = Fraction(0)
    for powers, coefficient in polynomial.terms():
        coefficient_f = as_fraction(coefficient)
        term = abs(coefficient_f)
        for variable, power in zip(variables, powers):
            term *= bounds[variable] ** power
        if all(power == 0 for power in powers):
            center = coefficient_f
        else:
            radius += term
    return max(Fraction(0), abs(center) - radius), abs(center) + radius


def rational_disc_bounds(expression: sp.Expr, bounds: Mapping[sp.Symbol, Fraction]) -> tuple[Fraction, Fraction | None]:
    numerator, denominator = sp.cancel(expression).as_numer_denom()
    num_lower, num_upper = polynomial_disc_bounds(numerator, (Z, W, D), bounds)
    den_lower, den_upper = polynomial_disc_bounds(denominator, (Z, W, D), bounds)
    if den_upper == 0:
        return Fraction(10**30), None
    lower = num_lower / den_upper
    upper = num_upper / den_lower if den_lower > 0 else None
    return lower, upper


def arm_separator(source: Arm, target: Arm, mapping: Mapping[sp.Symbol, sp.Expr]) -> dict[str, Any] | None:
    candidates: list[dict[str, Any]] = []
    for test in target.upper:
        pulled = sp.cancel(test.expression.subs(mapping, simultaneous=True).subs(source.parameterization, simultaneous=True))
        lower, upper = rational_disc_bounds(pulled, source.parameter_bounds)
        if lower > test.bound:
            candidates.append({"direction": f"{source.chart}->{target.chart}", "source_arm": source.name, "target_arm": target.name, "target_test": test.label, "pulled_expression": str(pulled), "lower_modulus": ftext(lower), "required_upper": ftext(test.bound), "margin": ftext(lower - test.bound), "mode": "lower>upper"})
    for test in target.lower:
        pulled = sp.cancel(test.expression.subs(mapping, simultaneous=True).subs(source.parameterization, simultaneous=True))
        lower, upper = rational_disc_bounds(pulled, source.parameter_bounds)
        if upper is not None and upper < test.bound:
            candidates.append({"direction": f"{source.chart}->{target.chart}", "source_arm": source.name, "target_arm": target.name, "target_test": test.label, "pulled_expression": str(pulled), "upper_modulus": ftext(upper), "required_lower": ftext(test.bound), "margin": ftext(test.bound - upper), "mode": "upper<lower"})
    if not candidates:
        return None
    return max(candidates, key=lambda row: Fraction(row["margin"]) if "/" not in row["margin"] else Fraction(*map(int, row["margin"].split("/"))))


def classify_nonedge_pair(source_name: str, target_name: str, footprints: Mapping[str, tuple[Arm, ...]], table: Mapping[tuple[str, str], Any], charts: Mapping[str, Any]) -> dict[str, Any]:
    forward = transition_map(table, charts, source_name, target_name)
    reverse = transition_map(table, charts, target_name, source_name)
    rows: list[dict[str, Any]] = []
    unresolved: list[tuple[str, str]] = []
    for source_arm in footprints[source_name]:
        for target_arm in footprints[target_name]:
            row = arm_separator(source_arm, target_arm, forward)
            if row is None:
                row = arm_separator(target_arm, source_arm, reverse)
            if row is None:
                unresolved.append((source_arm.name, target_arm.name))
            else:
                rows.append(row)
    return {"pair": (source_name, target_name), "certified_disjoint": not unresolved, "arm_pair_certificates": rows, "unresolved_arm_pairs": unresolved}


def exact_edge_witnesses(charts: Mapping[str, Any], table: Mapping[tuple[str, str], Any], footprints: Mapping[str, tuple[Arm, ...]]) -> list[dict[str, Any]]:
    I = sp.I
    witnesses: list[tuple[str, str, dict[str, sp.Expr]]] = []

    def values(chart_name: str, raw_values: Mapping[str, sp.Expr]) -> dict[sp.Symbol, sp.Expr]:
        return {raw(charts[chart_name], name): value for name, value in raw_values.items()}

    witnesses.append(("B4D:v", "B4D:u", values("B4D:v", {"ad": 1, "bd": 0, "v": 0})))
    triple = values("Bd:c-chart", {"Bd_c": 3 * I / 10, "Bd_cq": 0, "Bd_cr": 0})
    witnesses.extend((("Bd:c-chart", "B4D:v", triple), ("Bd:c-chart", "B4D:u", triple)))
    witnesses.append(("Bu:c-chart", "B4D:v", values("Bu:c-chart", {"Bu_c": sp.Rational(3, 10), "Bu_cq": 0, "Bu_cr": 0})))
    witnesses.append(("Bv:c-chart", "B4D:u", values("Bv:c-chart", {"Bv_c": sp.Rational(3, 10), "Bv_cq": 0, "Bv_cr": 0})))
    for group in ("Bd", "Bu", "Bv"):
        sigma = sp.Integer(SIGMA[group])
        witnesses.append((f"{group}:c-chart", f"{group}:e-chart", values(f"{group}:c-chart", {f"{group}_c": 0, f"{group}_cq": 1, f"{group}_cr": sigma})))
    witnesses.append(("Bu:e-chart", "B2:t", values("Bu:e-chart", {"Bu_e": 1, "Bu_eq": 0, "Bu_er": 0})))
    witnesses.append(("Bv:e-chart", "B4A:w", values("Bv:e-chart", {"Bv_e": 1, "Bv_eq": 0, "Bv_er": 0})))

    rows: list[dict[str, Any]] = []
    for source, target, source_values in witnesses:
        target_values = map_values(transition_map(table, charts, source, target), source_values)
        source_ok = footprint_contains(footprints, source, source_values)
        target_ok = footprint_contains(footprints, target, target_values)
        rows.append({"edge": tuple(sorted((source, target))), "source": source, "target": target, "source_values": {str(key): str(value) for key, value in source_values.items()}, "target_values": {str(key): str(value) for key, value in target_values.items()}, "source_member": source_ok, "target_member": target_ok, "certified_nonempty": source_ok and target_ok})
    return rows


def local_candidate(gate614: ModuleType, gate612: ModuleType, radius: Fraction, equations: tuple[Any, ...]) -> tuple[dict[str, Any], Any]:
    proof = gate614.proof_for_radius(gate612, radius, equations)
    min_A = min(item.A_lower for item in proof.correction_proofs)
    max_dev = max(item.a_minus_one_upper for item in proof.correction_proofs)
    base_margin = PROOF["B"] * min_A - MODEL["B"]
    normal_margin = PROOF["normal_factor"] * radius / (Fraction(1) + max_dev) - MODEL["normal_factor"] * radius
    passes = proof.local_passes and base_margin > 0 and normal_margin > 0
    return ({"radius": ftext(radius), "local_interval_ledger": proof.payload(), "A_lower": ftext(min_A), "a_minus_one_upper": ftext(max_dev), "Xi_base_boundary_margin": ftext(base_margin), "Xi_normal_boundary_margin": ftext(normal_margin), "local_and_Xi_pass": passes}, proof)


def main() -> int:
    global JSON_MODE
    JSON_MODE = "--json" in sys.argv
    if not JSON_MODE:
        print("Gate 616 -- ambient-footprint tubular embedding")
        print("=" * 78)

    consumed = (GATE607, HELPER491, NOTE608, SCRIPT608, NOTE609, SCRIPT609, NOTE611, SCRIPT611, NOTE612, SCRIPT612, NOTE614, SCRIPT614, NOTE, SCRIPT)
    before = inventory(consumed)
    required = (MANIFEST607, HASHES607, ATLAS607, TRANSITIONS607, HELPER491, NOTE608, SCRIPT608, NOTE609, SCRIPT609, NOTE611, SCRIPT611, NOTE612, SCRIPT612, NOTE614, SCRIPT614, NOTE, SCRIPT)
    check("P", "all preregistered inputs exist", all(path.is_file() for path in required))
    note_text = NOTE.read_text(encoding="utf-8")
    check("P", "Gate616 was preregistered before this evaluator", "Everything above this line was frozen before the certificate was created" in note_text)
    check("P", "the evaluator passes its static read-only guard", static_read_only_guard())

    manifest, hashes, atlas = load_json(MANIFEST607), load_json(HASHES607), load_json(ATLAS607)
    transitions = load_json(TRANSITIONS607)
    check("P", "all Gate607 source hashes verify", all(sha256(ROOT / rel) == expected for rel, expected in hashes["source_hashes"].items()))
    check("P", "all Gate607 payload hashes verify", all(sha256(GATE607 / rel) == expected for rel, expected in hashes["payload_hashes"].items()))
    check("P", "Gate607 payload common IDs agree", len({manifest["common_id"], hashes["common_id"], atlas["common_id"], transitions["common_id"]}) == 1)
    text614 = NOTE614.read_text(encoding="utf-8")
    check("P", "Gate614 retains deterministic 28/28 Exit H", all(item in text614 for item in ("28/28 checks passed", "EXIT H -- GLOBAL EMBEDDING HARD STOP", "sc614-79c46fe2d187f4f30e66", "1/65536")))

    gate608 = load_source_module("gate608_for_gate616", SCRIPT608)
    gate612 = load_source_module("gate612_for_gate616", SCRIPT612)
    gate614 = load_source_module("gate614_for_gate616", SCRIPT614)
    resolution, _ = gate608.build_resolution_charts(atlas)
    charts = {chart.name: chart for chart in resolution}
    selected = [charts[name] for name in SELECTED_CHARTS]
    check("A", "all ten selected ambient charts exist", set(SELECTED_CHARTS) <= set(charts))
    lifted_count, lifted = gate608.add_lifted_disjoint_exclusions(charts)
    equations_ok, inverses_ok, jacobians_ok = gate608.exact_chart_certificates(selected)
    table, dense_digest = gate608.materialize_dense_transitions(selected)
    check("X", "the ten equations/inverses/Jacobians remain exact", equations_ok and inverses_ok and jacobians_ok)
    check("X", "all 90 ordered exact transitions are materialized", len(table) == 90)

    records = gate612.record_index(atlas)
    final_e = {group: gate612.parse_equation(records[f"{group}:e-chart"], ("e", "q", "p")) for group in ("Bd", "Bu", "Bv")}
    final_c = {group: gate612.parse_equation(records[f"{group}:c-chart"], ("e", "q", "p")) for group in ("Bd", "Bu", "Bv")}
    bulk_v = gate612.parse_equation(records["B4D:v"], ("e", "q", "p"))
    bulk_u = gate612.parse_equation(records["B4D:u"], ("e", "q", "p"))
    cap_a = gate612.parse_equation(records["B4A:w"], ("q", "p", "e"))
    cap_2 = gate612.parse_equation(records["B2:t"], ("p", "e", "q"))
    equation_tuple = (final_e, final_c, bulk_v, bulk_u, cap_a, cap_2)

    local_rows: list[dict[str, Any]] = []
    radius_proofs: list[Any] = []
    for radius in RADIUS_LADDER:
        row, proof = local_candidate(gate614, gate612, radius, equation_tuple)
        local_rows.append(row)
        radius_proofs.append(proof)
    local_passing = [radius for radius, row in zip(RADIUS_LADDER, local_rows) if row["local_and_Xi_pass"]]
    check("I", "the registered descending dyadic ladder is exact", tuple(row["radius"] for row in local_rows) == tuple(ftext(radius) for radius in RADIUS_LADDER))
    check("I", "each radius has 15 branch and three correction ledgers", all(len(item.root_proofs) == 15 and len(item.correction_proofs) == 3 for item in radius_proofs))
    check("I", "at least one radius passes the local and Xi containment bounds", bool(local_passing), f"largest_local={ftext(local_passing[0]) if local_passing else 'none'}")

    selected_radius = local_passing[0] if local_passing else RADIUS_LADDER[-1]
    model_footprints = make_footprints(charts, MODEL, selected_radius)
    proof_footprints = make_footprints(charts, PROOF, selected_radius)
    predicate_count = sum(len(value) for value in proof_footprints.values())
    predicate_payload = {"model": {name: [arm.payload() for arm in arms] for name, arms in model_footprints.items()}, "proof": {name: [arm.payload() for arm in arms] for name, arms in proof_footprints.items()}}
    check("F", "all ten model and proof footprints are executable unions", set(model_footprints) == set(SELECTED_CHARTS) == set(proof_footprints) and predicate_count == 15)
    coordinate_complete = all(set().union(*(set(arm.parameterization) for arm in arms)) <= set(charts[name].coords) for name, arms in proof_footprints.items())
    check("F", "every arm predicate uses exact coordinates of its ambient chart", coordinate_complete)

    scalar_buffers = {
        "cap": PROOF["B"] - MODEL["B"],
        "reciprocal_cap": Fraction(1, MODEL["B"]) - Fraction(1, PROOF["B"]),
        "crossing": PROOF["C"] - MODEL["C"],
        "bulk_hole": MODEL["delta"] - PROOF["delta"],
        "transformed_Bd_seam": MODEL["C"] - PROOF["delta"] / (Fraction(1) - PROOF["delta"]),
        "normal": (PROOF["normal_factor"] - MODEL["normal_factor"]) * selected_radius,
    }
    frame_factor = Fraction(1, PROOF["delta"])
    cover_certified = all(value > 0 for value in scalar_buffers.values()) and frame_factor == 5 and Fraction(2) * selected_radius < MODEL["normal_factor"] * selected_radius
    check("F", "the model core/crossing cover has strict proof buffers in fixed frames", cover_certified)

    edge_rows = exact_edge_witnesses(charts, table, model_footprints)
    edge_witness_keys = {tuple(row["edge"]) for row in edge_rows if row["certified_nonempty"]}
    check("F", "all ten actual overlap edges have predicate-evaluated witnesses", edge_witness_keys == EDGE_KEYS)
    triple_source = next(row for row in edge_rows if row["source"] == "Bd:c-chart" and row["target"] == "B4D:v")
    triple_values = {sp.Symbol(key): sp.sympify(value) for key, value in triple_source["source_values"].items()}
    # Reconstruct using the actual scoped symbols rather than relying on names.
    bd_values = {raw(charts["Bd:c-chart"], "Bd_c"): 3 * sp.I / 10, raw(charts["Bd:c-chart"], "Bd_cq"): 0, raw(charts["Bd:c-chart"], "Bd_cr"): 0}
    triple_members = {"Bd:c-chart": footprint_contains(model_footprints, "Bd:c-chart", bd_values)}
    for target in ("B4D:v", "B4D:u"):
        triple_members[target] = footprint_contains(model_footprints, target, map_values(transition_map(table, charts, "Bd:c-chart", target), bd_values))
    v_to_u = transition_map(table, charts, "B4D:v", "B4D:u")
    bd_to_v = transition_map(table, charts, "Bd:c-chart", "B4D:v")
    bd_to_u = transition_map(table, charts, "Bd:c-chart", "B4D:u")
    composed = {key: gate608.simplify_expr(value.subs(bd_to_v, simultaneous=True)) for key, value in v_to_u.items()}
    triangle_exact = all(gate608.simplify_expr(composed[key] - bd_to_u[key]) == 0 for key in bd_to_u)
    check("X", "the actual Bd triple is predicate-evaluated and its cocycle is exact", all(triple_members.values()) and triangle_exact)

    nonedge_pairs = [(left, right) for i, left in enumerate(SELECTED_CHARTS) for right in SELECTED_CHARTS[i + 1 :] if tuple(sorted((left, right))) not in EDGE_KEYS]
    classification_rows = [classify_nonedge_pair(left, right, proof_footprints, table, charts) for left, right in nonedge_pairs]
    first_unresolved_row = next((row for row in classification_rows if not row["certified_disjoint"]), None)
    all_chart_nonedges = first_unresolved_row is None and len(classification_rows) == 35
    certified_chart_nonedge_count = sum(row["certified_disjoint"] for row in classification_rows)
    if all_chart_nonedges:
        check("F", "all 35 chart nonedges have exact rational-disc infeasibility certificates", True)
    else:
        check("H", "the rational-disc classifier names its first unresolved arm pair", len(classification_rows) == 35 and first_unresolved_row is not None, "certified_pairs=" + str(certified_chart_nonedge_count) + ", first_unresolved=" + str(first_unresolved_row["pair"] + tuple(first_unresolved_row["unresolved_arm_pairs"][0])))

    exclusion_rows = []
    for group, excluded in (("Bu", -1), ("Bd", 1), ("Bv", -1)):
        exclusion_rows.append({"chart": f"{group}:c-chart", "excluded_middle_coordinate": excluded, "crossing_margin": ftext(Fraction(1) - PROOF["C"]), "final_margin": ftext(Fraction(1) - PROOF["normal_factor"] * selected_radius), "positive": Fraction(1) - PROOF["C"] > 0 and Fraction(1) - PROOF["normal_factor"] * selected_radius > 0})
    exclusions_exact = lifted_count == 3 and set(lifted) == {"Bu:c-chart", "Bd:c-chart", "Bv:c-chart"} and all(row["positive"] for row in exclusion_rows)
    check("F", "all three lifted exclusions have positive predicate margins", exclusions_exact)

    curve_nonedge_rows: list[dict[str, Any]] = []
    for pair in CURVE_NONEDGES:
        relevant: set[tuple[str, str]] = set()
        for left, arms_left in proof_footprints.items():
            for right, arms_right in proof_footprints.items():
                if left >= right:
                    continue
                if any(tuple(sorted((a.curve, b.curve))) == pair for a in arms_left for b in arms_right):
                    relevant.add((left, right))
        row_lookup = {tuple(row["pair"]): row for row in classification_rows}
        certified = bool(relevant) and all(row_lookup.get(item, row_lookup.get((item[1], item[0]), {"certified_disjoint": False}))["certified_disjoint"] for item in relevant)
        curve_nonedge_rows.append({"pair": pair, "chart_pairs": sorted(relevant), "target_image_separation_certified": certified})
    all_curve_nonedges = len(curve_nonedge_rows) == 10 and all(row["target_image_separation_certified"] for row in curve_nonedge_rows)
    if all_curve_nonedges:
        check("F", "all ten published E6 nonedges inherit target-image separation", True)
    else:
        check("H", "unresolved chart separation is not promoted to an E6 nonedge theorem", not all_curve_nonedges)

    edge_inverse_exact = True
    for left, right in ACTUAL_EDGES:
        forward = transition_map(table, charts, left, right)
        reverse = transition_map(table, charts, right, left)
        returned = {key: gate608.simplify_expr(value.subs(forward, simultaneous=True)) for key, value in reverse.items()}
        edge_inverse_exact = edge_inverse_exact and all(gate608.simplify_expr(returned[key] - key) == 0 for key in charts[left].coords)
    groupoid_certified = edge_inverse_exact and triangle_exact and all_chart_nonedges and len(EDGE_KEYS) == 10
    transition_reflection = groupoid_certified and cover_certified and exclusions_exact and bool(local_passing)
    if groupoid_certified:
        check("G", "the restricted overlap relations form an exact transition groupoid", True)
    else:
        check("H", "the restricted groupoid is withheld until overlap classification is complete", not groupoid_certified)
    if transition_reflection:
        check("G", "target equality is reflected by source transition equivalence", True)
    else:
        check("H", "global transition reflection is not inferred from an incomplete groupoid", not transition_reflection)

    largest_embedded = selected_radius if transition_reflection else None
    first_missing = None
    if not local_passing:
        first_missing = "no ladder radius passes local branch and Xi inverse containment"
    elif first_unresolved_row:
        arm_pair = first_unresolved_row["unresolved_arm_pairs"][0]
        first_missing = f"equation-aware interval separation for {first_unresolved_row['pair'][0]}:{arm_pair[0]} versus {first_unresolved_row['pair'][1]}:{arm_pair[1]}"
    elif not all_curve_nonedges:
        first_missing = "published E6 nonedge target-image separation"
    elif not groupoid_certified:
        first_missing = "restricted transition groupoid generation"
    elif not transition_reflection:
        first_missing = "transition-reflection implication"

    readiness = {
        "ambient_membership_predicates": True,
        "complete_overlap_classification": all_chart_nonedges,
        "transition_reflection": transition_reflection,
        "positive_embedded_radius": largest_embedded is not None,
        "global_K3_metric": False, "HYM_connection": False, "conforming_mesh": False,
        "embedded_collar_flow": False, "APS_matrix": False, "numerical_kernel": False,
        "charged_profiles": False, "overlap_integrals": False,
    }
    check("S", "no metric/HYM/mesh/APS/profile/overlap readiness is promoted", not any(readiness[key] for key in ("global_K3_metric", "HYM_connection", "conforming_mesh", "embedded_collar_flow", "APS_matrix", "numerical_kernel", "charged_profiles", "overlap_integrals")))

    payload = {
        "gate": 616,
        "gate607_common_id": manifest["common_id"],
        "gate614_common_id": "sc614-79c46fe2d187f4f30e66",
        "constants": {"model": {key: ftext(value) for key, value in MODEL.items()}, "proof": {key: ftext(value) for key, value in PROOF.items()}},
        "radius_ladder": local_rows,
        "selected_radius_for_global_test": ftext(selected_radius),
        "predicates": predicate_payload,
        "predicate_arm_count": predicate_count,
        "scalar_cover_buffers": {key: ftext(value) for key, value in scalar_buffers.items()},
        "frame_comparison_factor": ftext(frame_factor),
        "atlas": {"ordered_transition_count": len(table), "dense_transition_digest": dense_digest, "actual_edges": ACTUAL_EDGES, "triple": TRIPLE, "edge_witnesses": edge_rows, "triple_membership": triple_members, "triangle_exact": triangle_exact},
        "chart_nonedge_classification": classification_rows,
        "certified_chart_nonedge_count": certified_chart_nonedge_count,
        "published_curve_nonedge_rows": curve_nonedge_rows,
        "lifted_exclusion_rows": exclusion_rows,
        "global_embedding": {"complete_chart_nonedge_separation": all_chart_nonedges, "restricted_transition_groupoid": groupoid_certified, "transition_reflection": transition_reflection, "compact_to_Hausdorff_embedding_theorem_applied": transition_reflection, "anchor_used": False, "covering_degree_used": False, "first_missing_bound": first_missing},
        "largest_certified_embedded_radius": ftext(largest_embedded),
        "readiness": readiness,
        "proof_arithmetic": "exact rational complex-disc pullbacks; no floating-point decision",
    }
    encoded = canonical_bytes(payload)
    payload_hash = hashlib.sha256(encoded).hexdigest()
    common_id = f"sc616-{payload_hash[:20]}"
    check("S", "the canonical payload round-trips byte-stably", canonical_bytes(json.loads(encoded.decode("ascii"))) == encoded)
    after = inventory(consumed)
    check("P", "all consumed inputs are byte-for-byte unchanged", before == after)

    provenance_failure = any(tier == "P" and not ok for tier, _, ok, _ in CHECKS)
    construction_failure = any(tier in {"A", "X"} and not ok for tier, _, ok, _ in CHECKS)
    if provenance_failure:
        exit_name, code = "EXIT P -- PROVENANCE/SCOPE FAILURE", 2
    elif construction_failure:
        exit_name, code = "EXIT C -- EXACT PREDICATE/ATLAS FAILURE", 3
    elif largest_embedded is not None and not any(not ok for _, _, ok, _ in CHECKS):
        exit_name, code = "EXIT A -- AMBIENT-FOOTPRINT TUBULAR EMBEDDING", 0
    else:
        exit_name, code = "EXIT H -- AMBIENT-FOOTPRINT HARD STOP", 4

    output = {"common_id": common_id, "payload_sha256": payload_hash, "serialized_bytes": len(encoded), "checks_passed": sum(ok for _, _, ok, _ in CHECKS), "checks_total": len(CHECKS), "exit": exit_name, "payload": payload}
    if JSON_MODE:
        print(canonical_bytes(output).decode("ascii"))
    else:
        print("\n" + "=" * 78)
        print(f"{output['checks_passed']}/{output['checks_total']} checks passed")
        print(exit_name)
        print(f"LARGEST_LOCAL_RADIUS_CANDIDATE={ftext(local_passing[0]) if local_passing else 'none'}")
        print(f"LARGEST_CERTIFIED_EMBEDDED_RADIUS={ftext(largest_embedded) if largest_embedded else 'none'}")
        print(f"FIRST_MISSING_BOUND={first_missing or 'none'}")
        print(f"COMMON_ID={common_id}")
        print(f"PAYLOAD_SHA256={payload_hash}")
        print(f"SERIALIZED_BYTES={len(encoded)}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
