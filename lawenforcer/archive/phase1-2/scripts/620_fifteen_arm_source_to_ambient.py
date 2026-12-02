#!/usr/bin/env python3
"""Gate 620: the fifteen-arm source-to-ambient tubular evaluator.

This read-only certificate materializes the object Gate 618 named and Gate 619
declared ready: for every one of the fifteen Gate-616 arms, a pointwise source
representative with a certified unique implicit surface branch, the active
``Xi`` inverse, and every pulled proof predicate.  It then decides the four
registered obligations -- routing table, compact source coverage, exceptional
nonedge completion and transition reflection -- and only if all four pass may
it report an embedded tubular radius.

No metric, connection, mesh, collar, operator, mode, profile or integral is
constructed or promoted by any exit.
"""

from __future__ import annotations

import ast
import hashlib
import importlib.util
import json
import os
import sys
from fractions import Fraction
from pathlib import Path
from types import ModuleType
from typing import Any, Mapping, Sequence

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.dont_write_bytecode = True

import sympy as sp


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = Path(__file__).resolve()
NOTE = ROOT / "FIFTEEN_ARM_SOURCE_TO_AMBIENT_GATE_v94.md"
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
NOTE618 = ROOT / "EXCEPTIONAL_STRATIFIED_TUBULAR_EMBEDDING_GATE_v94.md"
SCRIPT618 = ROOT / "scripts" / "618_exceptional_stratified_tubular_embedding.py"
NOTE619 = ROOT / "PRINCIPAL_EXCEPTIONAL_EDGE_EXHAUSTION_GATE_v94.md"
SCRIPT619 = ROOT / "scripts" / "619_principal_exceptional_edge_exhaustion.py"

RETAINED_EXITS = {
    "608": (NOTE608, ("18/18 checks passed", "EXIT A")),
    "609": (NOTE609, ("39/39 PASS", "EXIT A -- ABSTRACT BENCHMARK", "sc609-f4b3ba672574799d07ba")),
    "611": (NOTE611, ("32/32 checks passed", "EXIT H", "sc611-f044f9a7c3fc46f99bc0")),
    "612": (NOTE612, ("40/40 checks passed", "EXIT H", "sc612-85996490a880cec4c276")),
    "614": (NOTE614, ("28/28 checks passed", "EXIT H", "sc614-79c46fe2d187f4f30e66")),
    "616": (NOTE616, ("26/26 checks passed", "EXIT H", "sc616-73081716cdb30650e41d")),
    "617": (NOTE617, ("22/22 checks passed", "EXIT H", "sc617-988b90eb4f0d1e3e8e2e")),
    "618": (NOTE618, ("19/19 checks passed", "EXIT H", "sc618-08e36c014464112a174e")),
    # The four distinctive Gate-619 principal factor lower bounds are consumed
    # as the nonvanishing certificates for the frame factors this gate derives.
    "619": (NOTE619, ("13/13 checks passed", "EXIT A -- EDGE EXHAUSTION READY", "sc619-3d3f7375aaeb99e99df7", "LARGEST_EDGE_EXHAUSTION_CANDIDATE=1/65536", "2048/4611", "3/25", "3/5", "2/3")),
}

# Frozen §3 routing table.  arm name -> (curve, source piece, ambient chart,
# raw base coordinate, raw fibre coordinate, Gate-612 branch ledger name,
# Xi status).
ROUTING_ROWS: tuple[tuple[str, str, str, str, str, str, str, str], ...] = (
    ("central_bulk_v", "C1", "central cap v", "B4D:v", "ad", "bd", "B4D:v bulk", "inactive"),
    ("central_bulk_u", "C1", "central cap u", "B4D:u", "au", "bu", "B4D:u bulk", "inactive"),
    ("C1_Bd_crossing_arm", "C1", "crossing with C4", "Bd:c-chart", "Bd_c", "Bd_cq", "Bd:c central arm", "inactive"),
    ("C1_Bu_crossing_arm", "C1", "crossing with C5", "Bu:c-chart", "Bu_c", "Bu_cq", "Bu:c central arm", "inactive"),
    ("C1_Bv_crossing_arm", "C1", "crossing with C6", "Bv:c-chart", "Bv_c", "Bv_cq", "Bv:c central arm", "inactive"),
    ("C2_reciprocal_cap", "C2", "reciprocal cap", "B4A:w", "w", "baw", "B4A:w cap", "inactive"),
    ("C2_outer_e_cap", "C2", "outer cap", "Bv:e-chart", "Bv_e", "Bv_eq", "Bv:e outer arm", "inactive"),
    ("C3_reciprocal_cap", "C3", "reciprocal cap", "B2:t", "x2", "y2t", "B2:t cap", "inactive"),
    ("C3_outer_e_cap", "C3", "outer cap", "Bu:e-chart", "Bu_e", "Bu_eq", "Bu:e outer arm", "inactive"),
    ("C4_final_e_cap", "C4", "final e cap", "Bd:e-chart", "Bd_eq", "Bd_e", "Bd:e final-conic arm", "active"),
    ("C4_final_c_cap", "C4", "final c cap", "Bd:c-chart", "Bd_cq", "Bd_c", "Bd:c final-conic arm", "inactive"),
    ("C5_final_e_cap", "C5", "final e cap", "Bu:e-chart", "Bu_eq", "Bu_e", "Bu:e final-conic arm", "active"),
    ("C5_final_c_cap", "C5", "final c cap", "Bu:c-chart", "Bu_cq", "Bu_c", "Bu:c final-conic arm", "inactive"),
    ("C6_final_e_cap", "C6", "final e cap", "Bv:e-chart", "Bv_eq", "Bv_e", "Bv:e final-conic arm", "active"),
    ("C6_final_c_cap", "C6", "final c cap", "Bv:c-chart", "Bv_cq", "Bv_c", "Bv:c final-conic arm", "inactive"),
)

# The five Gate-609 plumbing crossings, each realized inside one ambient chart
# as an exchange of the two arm axes.
CROSSINGS = (
    ("C1", "C4", "Bd:c-chart", "C1_Bd_crossing_arm", "C4_final_c_cap"),
    ("C1", "C5", "Bu:c-chart", "C1_Bu_crossing_arm", "C5_final_c_cap"),
    ("C1", "C6", "Bv:c-chart", "C1_Bv_crossing_arm", "C6_final_c_cap"),
    ("C3", "C5", "Bu:e-chart", "C3_outer_e_cap", "C5_final_e_cap"),
    ("C2", "C6", "Bv:e-chart", "C2_outer_e_cap", "C6_final_e_cap"),
)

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


# ---------------------------------------------------------------------------
# Obligation 1 -- the fifteen-arm routing table
# ---------------------------------------------------------------------------


def routing_table(
    gate616: ModuleType,
    charts: Mapping[str, Any],
    proof_footprints: Mapping[str, tuple[Any, ...]],
    branch_ledger: Mapping[str, Any],
) -> tuple[list[dict[str, Any]], str]:
    """One executable row per arm: source representative + implicit branch."""

    arms_by_name = {arm.name: arm for group in proof_footprints.values() for arm in group}
    rows: list[dict[str, Any]] = []
    failure = ""
    for name, curve, piece, chart_name, base_raw, fibre_raw, branch_name, xi in ROUTING_ROWS:
        if name not in arms_by_name:
            failure = failure or f"routing row {name}: no Gate-616 arm"
            continue
        arm = arms_by_name[name]
        chart = charts[chart_name]
        base = gate616.raw(chart, base_raw)
        fibre = gate616.raw(chart, fibre_raw)
        parameterization = arm.parameterization
        graph_ok = parameterization.get(base) == gate616.Z and parameterization.get(fibre) == gate616.W
        pivot_symbol = [key for key in parameterization if key not in (base, fibre)]
        pivot_expr = parameterization[pivot_symbol[0]] if len(pivot_symbol) == 1 else None
        centre = sp.expand(pivot_expr - gate616.D) if pivot_expr is not None else None
        centre_ok = centre is not None and gate616.D not in centre.free_symbols and gate616.W not in centre.free_symbols
        branch = branch_ledger.get(branch_name)
        branch_ok = branch is not None and branch.passes
        if arm.chart != chart_name or arm.curve != curve:
            failure = failure or f"routing row {name}: chart/curve disagreement with Gate 616"
        if not graph_ok:
            failure = failure or f"routing row {name}: the arm is not a graph over its own base/fibre"
        if not centre_ok:
            failure = failure or f"routing row {name}: the pivot centre depends on the fibre or the deviation"
        if not branch_ok:
            failure = failure or f"routing row {name}: no positive Rouche branch ledger"
        rows.append(
            {
                "arm": name,
                "curve": curve,
                "source_piece": piece,
                "ambient_chart": chart_name,
                "base_coordinate": base_raw,
                "fibre_coordinate": fibre_raw,
                "chart_equation": str(arm.equation),
                "representative": {str(key): str(value) for key, value in parameterization.items()},
                "pivot_centre": str(centre) if centre is not None else None,
                "parameter_bounds": {str(key): ftext(value) for key, value in arm.parameter_bounds.items()},
                "implicit_branch": {
                    "ledger": branch_name,
                    "root_radius": ftext(branch.root_radius) if branch is not None else None,
                    "main_boundary_lower": ftext(branch.main_boundary_lower) if branch is not None else None,
                    "remainder_upper": ftext(branch.remainder_upper) if branch is not None else None,
                    "rouche_margin": ftext(branch.rouche_margin) if branch is not None else None,
                    "derivative_lower": ftext(branch.derivative_lower) if branch is not None else None,
                    "unique_holomorphic_graph": bool(branch_ok),
                },
                "xi_inverse": xi,
                "pulled_upper_predicates": [item.payload() for item in arm.upper],
                "pulled_lower_predicates": [item.payload() for item in arm.lower],
                "graph_over_parameters": bool(graph_ok and centre_ok),
            }
        )
    return rows, failure


# ---------------------------------------------------------------------------
# Obligation 2 -- compact source coverage
# ---------------------------------------------------------------------------


def base_cover_certificate(
    gate612: ModuleType,
    records: Mapping[str, Any],
    model: Mapping[str, Fraction],
) -> dict[str, Any]:
    """Exact rational case analysis covering every core base P^1.

    The three central base maps are read out of the Gate-607 attachment
    records, never asserted from a chart label.
    """

    B, C, delta = model["B"], model["C"], model["delta"]
    split = Fraction(4, 3)
    outer = Fraction(3)

    # Base maps of the three crossing arms, derived from the atlas.
    Bu_c, Bd_c, Bv_c = sp.symbols("Bu_c Bd_c Bv_c")
    derived = {
        "C1_Bu_crossing_arm": (gate612.effective_final_attachment(records["Bu:c-chart"])["ad"], Bu_c, "ad"),
        "C1_Bd_crossing_arm": (gate612.effective_final_attachment(records["Bd:c-chart"])["ad"], Bd_c - 1, "ad"),
        "C1_Bv_crossing_arm": (gate612.effective_final_attachment(records["Bv:c-chart"])["au"], Bv_c, "au"),
    }
    base_maps = {
        arm: {
            "central_coordinate": name,
            "atlas_expression": str(expression),
            "registered_expression": str(expected),
            "derived": gate612.simplify_expr(expression - expected) == 0,
        }
        for arm, (expression, expected, name) in derived.items()
    }

    facts = {
        "crossing_arm_strictly_covers_excluded_hole": C > delta,
        "model_base_bound_below_split": B < split,
        "large_modulus_branch": Fraction(1) - Fraction(1, 1) / split >= delta,
        "intermediate_modulus_branch": C / split >= delta,
        "reciprocal_caps_cover_each_P1": Fraction(1, 1) / B <= B,
        "reciprocal_base_stays_above_hole": Fraction(1, 1) / outer >= delta,
        "far_reciprocal_enters_crossing_arm": Fraction(1, 1) / outer <= C,
        "central_base_maps_derived_from_atlas": all(item["derived"] for item in base_maps.values()),
    }
    cases = [
        {"case": "|ad| <= C", "arm": "C1_Bu_crossing_arm", "identity": "Bu_c = ad (atlas attachment)"},
        {"case": "|ad+1| <= C", "arm": "C1_Bd_crossing_arm", "identity": "Bd_c = ad+1 (atlas attachment)"},
        {"case": "|ad| > 3 or ad = infinity", "arm": "C1_Bv_crossing_arm", "identity": "Bv_c = au = 1/ad, |au| < 1/3 <= C"},
        {"case": "C < |ad| <= B, |ad+1| > C", "arm": "central_bulk_v", "identity": "|ad| > C > delta and |ad+1| > C > delta"},
        {"case": "B < |ad| <= 3, |ad+1| > C", "arm": "central_bulk_u", "identity": "|au| in [1/3, 1/B] subset [delta, B]; |au+1| = |ad+1|/|ad| >= delta by both split branches"},
    ]
    return {
        "curve": "C1",
        "split_modulus": ftext(split),
        "central_base_maps": base_maps,
        "overlap_annulus": {"inner": ftext(delta), "outer": ftext(C), "frame_factor_bounds": [ftext(delta), ftext(C)], "nonempty": C > delta},
        "scalar_facts": {key: bool(value) for key, value in facts.items()},
        "case_analysis": cases,
        "covered": all(facts.values()),
        "reciprocal_cores": {
            curve: {"caps": caps, "covered": Fraction(1, 1) / B <= B}
            for curve, caps in (
                ("C2", ("C2_reciprocal_cap", "C2_outer_e_cap")),
                ("C3", ("C3_reciprocal_cap", "C3_outer_e_cap")),
                ("C4", ("C4_final_e_cap", "C4_final_c_cap")),
                ("C5", ("C5_final_e_cap", "C5_final_c_cap")),
                ("C6", ("C6_final_e_cap", "C6_final_c_cap")),
            )
        },
    }


def frame_lemma(
    gate608: ModuleType,
    gate612: ModuleType,
    gate616: ModuleType,
    records: Mapping[str, Any],
    siblings: Mapping[tuple[str, str], Any],
    charts: Mapping[str, Any],
    table: Mapping[tuple[str, str], Any],
    model: Mapping[str, Fraction],
) -> tuple[list[dict[str, Any]], bool]:
    """Every registered normal frame change is fibre-multiplicative."""

    base, fibre = sp.symbols("frame_base frame_fibre")
    rows: list[dict[str, Any]] = []

    def add(name: str, image_base: sp.Expr, image_fibre: sp.Expr, factor: sp.Expr, lower: Fraction, source: str) -> None:
        multiplicative = (
            gate608.simplify_expr(image_fibre - factor * fibre) == 0
            and fibre not in factor.free_symbols
            and gate608.simplify_expr(image_fibre.subs(fibre, 0)) == 0
        )
        rows.append(
            {
                "relation": name,
                "base_image": str(image_base),
                "fibre_image": str(image_fibre),
                "frame_factor": str(factor),
                "factor_nonvanishing_lower_bound": ftext(lower),
                "fibre_multiplicative": bool(multiplicative),
                "provenance": source,
            }
        )

    central = siblings[("B4D:v", "B4D:u")]["map"]
    ad_symbol, bd_symbol = sp.symbols("ad bd")
    au_expr = sp.sympify(central["au"], locals={"ad": base, "bd": fibre})
    bu_expr = sp.sympify(central["bu"], locals={"ad": base, "bd": fibre})
    add("C1 central cap change b_u = b_d/a_d", au_expr, bu_expr, 1 / base, model["delta"], "Gate-607 sibling map B4D:v -> B4D:u")

    attach_symbols = {
        "Bu": ("ad", "bd", "Bu_c", "Bu_cq"),
        "Bd": ("ad", "bd", "Bd_c", "Bd_cq"),
        "Bv": ("au", "bu", "Bv_c", "Bv_cq"),
    }
    for group, (base_name, fibre_name, child_base, child_fibre) in attach_symbols.items():
        attachment = gate612.effective_final_attachment(records[f"{group}:c-chart"])
        substitution = {sp.Symbol(child_base): base, sp.Symbol(child_fibre): fibre}
        image_base = sp.expand(attachment[base_name].subs(substitution, simultaneous=True))
        image_fibre = sp.expand(attachment[fibre_name].subs(substitution, simultaneous=True))
        add(
            f"C1 crossing frame {fibre_name} from {group}:c-chart",
            image_base,
            image_fibre,
            base,
            model["delta"],
            f"Gate-607 attachment record {group}:c-chart",
        )

    for group in ("Bd", "Bu", "Bv"):
        sigma = sp.Integer(gate616.SIGMA[group])
        add(
            f"{group} final e/c cocycle after Xi",
            sigma / base,
            sigma * base**2 * fibre,
            sigma * base**2,
            (Fraction(1, 1) / model["B"]) ** 2,
            "Gate-612 exact sibling conjugacy c = sigma Z^2 W, Q = sigma/Z",
        )

    outer = (
        ("C2", "Bv:e-chart", "B4A:w", "Bv_e", "Bv_eq", "w", "baw"),
        ("C3", "Bu:e-chart", "B2:t", "Bu_e", "Bu_eq", "x2", "y2t"),
    )
    for curve, source_name, target_name, e_name, q_name, tb_name, tf_name in outer:
        mapping = gate616.transition_map(table, charts, source_name, target_name)
        e_symbol = gate616.raw(charts[source_name], e_name)
        q_symbol = gate616.raw(charts[source_name], q_name)
        target_base = gate616.raw(charts[target_name], tb_name)
        target_fibre = gate616.raw(charts[target_name], tf_name)
        substitution = {e_symbol: base, q_symbol: fibre}
        image_base = gate608.simplify_expr(mapping[target_base].subs(substitution, simultaneous=True))
        image_fibre = gate608.simplify_expr(mapping[target_fibre].subs(substitution, simultaneous=True))
        add(
            f"{curve} outer cocycle {source_name} -> {target_name}",
            image_base,
            image_fibre,
            base**2,
            (Fraction(1, 1) / model["B"]) ** 2,
            "Gate-608 dense transition",
        )

    hermitian_base, hermitian_fibre, sigma_symbol = sp.symbols("herm_q herm_w herm_sigma", positive=True)
    norm_e = (1 + hermitian_base**2) * hermitian_fibre
    norm_c = (1 + (1 / hermitian_base) ** 2) * (hermitian_base**2 * hermitian_fibre)
    hermitian_invariant = sp.simplify(norm_e - norm_c) == 0
    return rows, all(row["fibre_multiplicative"] for row in rows) and hermitian_invariant


def crossing_cover(
    charts: Mapping[str, Any],
    gate616: ModuleType,
    model_footprints: Mapping[str, tuple[Any, ...]],
    model: Mapping[str, Fraction],
    radius: Fraction,
) -> tuple[list[dict[str, Any]], bool]:
    """Gate-609's rounded plumbing cross lies inside each chart's two arms."""

    arms_by_chart = {name: {arm.name: arm for arm in group} for name, group in model_footprints.items()}
    envelope = 2 * radius
    rounding = Fraction(9, 8)
    rows: list[dict[str, Any]] = []
    # The rounded cross must fit the model fibre bound in its own frame, and
    # also after the worst registered frame transport onto a bulk arm, where
    # the fibre is multiplied by the base modulus.
    scalar_ok = (
        rounding**8 > 2
        and rounding * envelope <= model["normal_factor"] * radius
        and model["B"] * rounding * envelope <= model["normal_factor"] * radius
    )
    for left_curve, right_curve, chart_name, left_arm_name, right_arm_name in CROSSINGS:
        chart_arms = arms_by_chart[chart_name]
        left = chart_arms.get(left_arm_name)
        right = chart_arms.get(right_arm_name)
        exchanged = False
        if left is not None and right is not None:
            left_base = [key for key, value in left.parameterization.items() if value == gate616.Z]
            left_fibre = [key for key, value in left.parameterization.items() if value == gate616.W]
            right_base = [key for key, value in right.parameterization.items() if value == gate616.Z]
            right_fibre = [key for key, value in right.parameterization.items() if value == gate616.W]
            exchanged = (
                len(left_base) == len(left_fibre) == len(right_base) == len(right_fibre) == 1
                and left_base[0] == right_fibre[0]
                and left_fibre[0] == right_base[0]
            )
        rows.append(
            {
                "crossing": (left_curve, right_curve),
                "chart": chart_name,
                "arms": (left_arm_name, right_arm_name),
                "axes_exchanged": bool(exchanged),
                "rounded_cross_bound": ftext(rounding * envelope),
                "model_fibre_bound": ftext(model["normal_factor"] * radius),
                "transported_cross_bound": ftext(model["B"] * rounding * envelope),
                "covered": bool(exchanged) and scalar_ok,
            }
        )
    return rows, scalar_ok and len(rows) == 5 and all(row["covered"] for row in rows)


# ---------------------------------------------------------------------------
# Obligation 3 -- pole-safe exceptional nonedge completion
# ---------------------------------------------------------------------------


def pole_safe_separator(
    gate616: ModuleType,
    source_arm: Any,
    target_arm: Any,
    mapping: Mapping[sp.Symbol, sp.Expr],
) -> dict[str, Any] | None:
    """A separator certified as a polynomial inequality after clearing."""

    variables = (gate616.Z, gate616.W, gate616.D)
    bounds = source_arm.parameter_bounds
    source_equation = sp.expand(
        sp.fraction(sp.together(source_arm.equation.subs(source_arm.parameterization, simultaneous=True)))[0]
    )
    best: dict[str, Any] | None = None
    for test, mode in [(item, "upper") for item in target_arm.upper] + [(item, "lower") for item in target_arm.lower]:
        pulled = sp.cancel(
            test.expression.subs(mapping, simultaneous=True).subs(source_arm.parameterization, simultaneous=True)
        )
        numerator, denominator = sp.fraction(sp.cancel(pulled))
        try:
            num_lower, num_upper = gate616.polynomial_disc_bounds(sp.expand(numerator), variables, bounds)
            den_lower, den_upper = gate616.polynomial_disc_bounds(sp.expand(denominator), variables, bounds)
        except (sp.PolynomialError, ArithmeticError, TypeError):
            continue
        # Q must not be divisible by the source surface equation, otherwise Q
        # vanishes identically on the surface and the pole argument is void.
        # For a single divisor the division algorithm is exact: remainder zero
        # is equivalent to divisibility.
        if source_equation == 0:
            coprime = True
        else:
            try:
                coprime = sp.div(sp.expand(denominator), source_equation, *variables)[1] != 0
            except (sp.PolynomialError, ArithmeticError, TypeError, ZeroDivisionError):
                coprime = False
        if mode == "upper" and num_lower > test.bound * den_upper:
            margin = num_lower - test.bound * den_upper
            row = {
                "mode": "cleared |P| > b|Q|",
                "target_test": test.label,
                "bound": ftext(test.bound),
                "numerator": str(sp.expand(numerator)),
                "denominator": str(sp.expand(denominator)),
                "numerator_lower": ftext(num_lower),
                "denominator_upper": ftext(den_upper),
                "margin": ftext(margin),
                "pole_safe": True,
                "denominator_coprime_to_surface": bool(coprime),
            }
        elif mode == "lower" and den_lower > 0 and num_upper < test.bound * den_lower:
            margin = test.bound * den_lower - num_upper
            row = {
                "mode": "cleared |P| < b|Q| with |Q| bounded below",
                "target_test": test.label,
                "bound": ftext(test.bound),
                "numerator": str(sp.expand(numerator)),
                "denominator": str(sp.expand(denominator)),
                "numerator_upper": ftext(num_upper),
                "denominator_lower": ftext(den_lower),
                "margin": ftext(margin),
                "pole_safe": True,
                "denominator_coprime_to_surface": bool(coprime),
            }
        else:
            continue
        row.update({"source_arm": source_arm.name, "target_arm": target_arm.name, "direction": f"{source_arm.chart}->{target_arm.chart}"})
        if best is None or Fraction(row["margin"]) > Fraction(best["margin"]):
            best = row
    return best


def pole_safe_classification(
    gate616: ModuleType,
    proof_footprints: Mapping[str, tuple[Any, ...]],
    table: Mapping[tuple[str, str], Any],
    charts: Mapping[str, Any],
    special_row: Mapping[str, Any],
    special_expressions: Mapping[str, str],
) -> tuple[list[dict[str, Any]], bool, str]:
    pairs = [
        (left, right)
        for i, left in enumerate(gate616.SELECTED_CHARTS)
        for right in gate616.SELECTED_CHARTS[i + 1:]
        if tuple(sorted((left, right))) not in gate616.EDGE_KEYS
    ]
    rows: list[dict[str, Any]] = []
    first_unresolved = ""
    for left, right in pairs:
        forward = gate616.transition_map(table, charts, left, right)
        reverse = gate616.transition_map(table, charts, right, left)
        certificates: list[dict[str, Any]] = []
        unresolved: list[tuple[str, str]] = []
        for source_arm in proof_footprints[left]:
            for target_arm in proof_footprints[right]:
                row = pole_safe_separator(gate616, source_arm, target_arm, forward)
                if row is None:
                    row = pole_safe_separator(gate616, target_arm, source_arm, reverse)
                if row is None and special_row["passes"] and {source_arm.name, target_arm.name} == {"C5_final_e_cap", "C6_final_e_cap"}:
                    row = {
                        "mode": "equation-aware cleared |P| > b|Q|",
                        "direction": "Bu:e-chart->Bv:e-chart",
                        "source_arm": "C5_final_e_cap",
                        "target_arm": "C6_final_e_cap",
                        "target_test": "C6 final pivot_error",
                        "numerator": special_expressions["numerator"],
                        "denominator": special_expressions["denominator"],
                        "numerator_lower": special_row["numerator_lower"],
                        "denominator_upper": special_row["denominator_upper"],
                        "bound": special_row["target_pivot_radius"],
                        "margin": special_row["separation_margin"],
                        "pole_safe": True,
                        "denominator_coprime_to_surface": True,
                    }
                if row is None:
                    unresolved.append((source_arm.name, target_arm.name))
                else:
                    certificates.append(row)
        if unresolved and not first_unresolved:
            first_unresolved = f"{left}:{unresolved[0][0]} versus {right}:{unresolved[0][1]}"
        rows.append(
            {
                "pair": (left, right),
                "arm_pair_certificates": certificates,
                "unresolved_arm_pairs": unresolved,
                "certified_disjoint": not unresolved,
                "all_pole_safe": all(item["pole_safe"] and item["denominator_coprime_to_surface"] for item in certificates),
            }
        )
    complete = len(rows) == 35 and all(row["certified_disjoint"] and row["all_pole_safe"] for row in rows)
    return rows, complete, first_unresolved


# ---------------------------------------------------------------------------
# Obligation 4 -- source relations and transition reflection
# ---------------------------------------------------------------------------


def source_relations(
    gate608: ModuleType,
    gate612: ModuleType,
    gate616: ModuleType,
    records: Mapping[str, Any],
    siblings: Mapping[tuple[str, str], Any],
    charts: Mapping[str, Any],
    table: Mapping[tuple[str, str], Any],
) -> tuple[list[dict[str, Any]], bool]:
    """The ten intended edges carry exactly the registered source relation."""

    e, q, p = sp.symbols("e q p")
    rows: list[dict[str, Any]] = []

    central = siblings[("B4D:v", "B4D:u")]["map"]
    rows.append(
        {
            "edge": ("B4D:v", "B4D:u"),
            "relation": "a_u = 1/a_d, b_u = b_d/a_d",
            "exact": central.get("au") == "1/ad" and central.get("bu") == "bd/ad",
            "kind": "core reciprocal cap change",
        }
    )

    attachments = {
        "Bu": (("ad", sp.Symbol("Bu_c")), ("bd", sp.Symbol("Bu_c") * sp.Symbol("Bu_cq"))),
        "Bd": (("ad", sp.Symbol("Bd_c") - 1), ("bd", sp.Symbol("Bd_c") * sp.Symbol("Bd_cq"))),
        "Bv": (("au", sp.Symbol("Bv_c")), ("bu", sp.Symbol("Bv_c") * sp.Symbol("Bv_cq"))),
    }
    edge_of = {"Bu": ("B4D:v", "Bu:c-chart"), "Bd": ("B4D:v", "Bd:c-chart"), "Bv": ("B4D:u", "Bv:c-chart")}
    for group, ((base_name, base_expr), (fibre_name, fibre_expr)) in attachments.items():
        attachment = gate612.effective_final_attachment(records[f"{group}:c-chart"])
        exact = (
            gate612.simplify_expr(attachment[base_name] - base_expr) == 0
            and gate612.simplify_expr(attachment[fibre_name] - fibre_expr) == 0
        )
        rows.append(
            {
                "edge": edge_of[group],
                "relation": f"{base_name} = {base_expr}, {fibre_name} = {fibre_expr}",
                "exact": bool(exact),
                "kind": "central crossing attachment",
            }
        )

    bd_to_v = gate616.transition_map(table, charts, "Bd:c-chart", "B4D:v")
    v_to_u = gate616.transition_map(table, charts, "B4D:v", "B4D:u")
    bd_to_u = gate616.transition_map(table, charts, "Bd:c-chart", "B4D:u")
    composed = {key: gate608.simplify_expr(value.subs(bd_to_v, simultaneous=True)) for key, value in v_to_u.items()}
    rows.append(
        {
            "edge": ("B4D:u", "Bd:c-chart"),
            "relation": "the triangle composite of the two registered attachments",
            "exact": all(gate608.simplify_expr(composed[key] - bd_to_u[key]) == 0 for key in bd_to_u),
            "kind": "central crossing attachment (triangle)",
        }
    )

    exact_c = e * p
    exact_Q = q / p
    for group in ("Bd", "Bu", "Bv"):
        sigma = sp.Integer(gate616.SIGMA[group])
        amplitude = p / (sigma * q**2)
        corrected_fibre = e / amplitude
        corrected_base = q * amplitude
        conjugated = (
            gate612.simplify_expr(exact_Q - sigma / corrected_base) == 0
            and gate612.simplify_expr(exact_c - sigma * corrected_base**2 * corrected_fibre) == 0
        )
        rows.append(
            {
                "edge": (f"{group}:c-chart", f"{group}:e-chart"),
                "relation": "Q_c = sigma/Z, w_c = sigma Z^2 W after Xi",
                "exact": bool(conjugated),
                "kind": "final-conic e/c sibling, Xi active",
            }
        )

    outer = (
        ("Bv:e-chart", "B4A:w", "Bv_e", "Bv_eq", "w", "baw"),
        ("Bu:e-chart", "B2:t", "Bu_e", "Bu_eq", "x2", "y2t"),
    )
    for source_name, target_name, e_name, q_name, tb_name, tf_name in outer:
        mapping = gate616.transition_map(table, charts, source_name, target_name)
        e_symbol = gate616.raw(charts[source_name], e_name)
        q_symbol = gate616.raw(charts[source_name], q_name)
        exact = (
            gate608.simplify_expr(mapping[gate616.raw(charts[target_name], tb_name)] - 1 / e_symbol) == 0
            and gate608.simplify_expr(mapping[gate616.raw(charts[target_name], tf_name)] - e_symbol**2 * q_symbol) == 0
        )
        rows.append(
            {
                "edge": (source_name, target_name),
                "relation": "base -> 1/base, fibre -> base^2 fibre",
                "exact": bool(exact),
                "kind": "outer reciprocal cap change",
            }
        )

    edges = {tuple(sorted(row["edge"])) for row in rows}
    return rows, len(rows) == 10 and edges == gate616.EDGE_KEYS and all(row["exact"] for row in rows)


def intended_edge_arm_classification(
    gate616: ModuleType,
    proof_footprints: Mapping[str, tuple[Any, ...]],
    table: Mapping[tuple[str, str], Any],
    charts: Mapping[str, Any],
) -> tuple[list[dict[str, Any]], bool, str]:
    """Every arm pair on an intended edge is a registered relation or empty.

    This is the overlap-groupoid generation obligation.  A same-curve pair must
    have a transition that is fibre-multiplicative in the arm parameters -- its
    base image independent of the fibre parameter and its fibre image exactly a
    base-dependent multiple of it.  Any other pair must be excluded by a
    pole-safe separator.  Nothing may be admitted on a name.
    """

    rows: list[dict[str, Any]] = []
    first_unresolved = ""
    for left, right in gate616.ACTUAL_EDGES:
        forward = gate616.transition_map(table, charts, left, right)
        reverse = gate616.transition_map(table, charts, right, left)
        for source_arm in proof_footprints[left]:
            for target_arm in proof_footprints[right]:
                if source_arm.curve == target_arm.curve:
                    target_base = next(key for key, value in target_arm.parameterization.items() if value == gate616.Z)
                    target_fibre = next(key for key, value in target_arm.parameterization.items() if value == gate616.W)
                    pulled_base = sp.cancel(forward[target_base].subs(source_arm.parameterization, simultaneous=True))
                    pulled_fibre = sp.cancel(forward[target_fibre].subs(source_arm.parameterization, simultaneous=True))
                    base_free = gate616.W not in pulled_base.free_symbols
                    factor = sp.cancel(pulled_fibre / gate616.W) if pulled_fibre != 0 else sp.Integer(0)
                    multiplicative = (
                        gate616.W not in factor.free_symbols
                        and sp.cancel(pulled_fibre - factor * gate616.W) == 0
                        and factor != 0
                    )
                    ok = bool(base_free and multiplicative)
                    rows.append(
                        {
                            "edge": (left, right),
                            "arms": (source_arm.name, target_arm.name),
                            "curve": source_arm.curve,
                            "kind": "same-curve registered frame change",
                            "pulled_base": str(pulled_base),
                            "frame_factor": str(factor),
                            "base_independent_of_fibre": bool(base_free),
                            "fibre_multiplicative": bool(multiplicative),
                            "factor_nonvanishing_certificate": "Gate 619 EXIT A principal factor lower bounds (2048/4611, 3/25, 3/5, 2/3, 1/5)",
                            "resolved": ok,
                        }
                    )
                else:
                    separator = pole_safe_separator(gate616, source_arm, target_arm, forward)
                    if separator is None:
                        separator = pole_safe_separator(gate616, target_arm, source_arm, reverse)
                    ok = separator is not None
                    rows.append(
                        {
                            "edge": (left, right),
                            "arms": (source_arm.name, target_arm.name),
                            "curves": (source_arm.curve, target_arm.curve),
                            "kind": "cross-curve exclusion",
                            "separator": separator,
                            "resolved": bool(ok),
                        }
                    )
                if not rows[-1]["resolved"] and not first_unresolved:
                    first_unresolved = f"intended edge {left}--{right}: {source_arm.name} versus {target_arm.name}"
    return rows, bool(rows) and all(row["resolved"] for row in rows), first_unresolved


def reflection_assembly(
    routing_rows: Sequence[Mapping[str, Any]],
    crossing_rows: Sequence[Mapping[str, Any]],
    relation_ok: bool,
    groupoid_ok: bool,
    nonedge_complete: bool,
    branch_ledger: Mapping[str, Any],
    correction_proofs: Sequence[Any],
) -> tuple[dict[str, Any], bool]:
    within_arm = all(row["graph_over_parameters"] for row in routing_rows)
    same_chart = all(row["axes_exchanged"] for row in crossing_rows)
    immersion = all(item.jacobian_margin > 0 and item.annular_injectivity_margin > 0 for item in correction_proofs) and all(
        item.derivative_lower > 0 for item in branch_ledger.values()
    )
    steps = {
        "within_arm_injective": bool(within_arm),
        "same_chart_pairs_are_registered_swaps": bool(same_chart),
        "different_chart_pairs_forced_into_overlap_complex": bool(nonedge_complete),
        "intended_edge_identification_is_the_source_relation": bool(relation_ok),
        "overlap_groupoid_generated_by_registered_relations": bool(groupoid_ok),
        "immersion_from_pivot_and_Xi_jacobian_margins": bool(immersion),
    }
    return steps, all(steps.values())


# ---------------------------------------------------------------------------


def main() -> int:
    global JSON_MODE
    JSON_MODE = "--json" in sys.argv
    if not JSON_MODE:
        print("Gate 620 -- fifteen-arm source-to-ambient tubular evaluator")
        print("=" * 78)

    consumed = (
        GATE607, HELPER491, NOTE608, SCRIPT608, NOTE609, SCRIPT609, NOTE611, SCRIPT611,
        NOTE612, SCRIPT612, NOTE614, SCRIPT614, NOTE616, SCRIPT616, NOTE617, SCRIPT617,
        NOTE618, SCRIPT618, NOTE619, SCRIPT619, NOTE, SCRIPT,
    )
    before = inventory(consumed)
    check("P", "all preregistered inputs exist", all(path.is_file() for path in consumed if path != GATE607) and GATE607.is_dir())
    note_text = NOTE.read_text(encoding="utf-8")
    check("P", "Gate 620 was preregistered before this evaluator", "Everything above this line was frozen before the certificate was created" in note_text and "scripts/620_fifteen_arm_source_to_ambient.py" in note_text)
    check("P", "the evaluator passes its static read-only guard", static_read_only_guard())

    manifest, hashes, atlas = load_json(MANIFEST607), load_json(HASHES607), load_json(ATLAS607)
    transitions = load_json(TRANSITIONS607)
    check("P", "all Gate-607 source and payload hashes verify", all(sha256(ROOT / rel) == expected for rel, expected in hashes["source_hashes"].items()) and all(sha256(GATE607 / rel) == expected for rel, expected in hashes["payload_hashes"].items()))
    check("P", "the Gate-607 payloads share one common ID", len({manifest["common_id"], hashes["common_id"], atlas["common_id"], transitions["common_id"]}) == 1)
    retained = {gate: all(needle in path.read_text(encoding="utf-8") for needle in needles) for gate, (path, needles) in RETAINED_EXITS.items()}
    check("P", "gates 608-619 retain their registered exits and identifiers", all(retained.values()), "missing=" + ",".join(sorted(gate for gate, ok in retained.items() if not ok)))

    gate608 = load_source_module("gate608_for_gate620", SCRIPT608)
    gate612 = load_source_module("gate612_for_gate620", SCRIPT612)
    gate614 = load_source_module("gate614_for_gate620", SCRIPT614)
    gate616 = load_source_module("gate616_for_gate620", SCRIPT616)
    gate617 = load_source_module("gate617_for_gate620", SCRIPT617)

    resolution, _ = gate608.build_resolution_charts(atlas)
    charts = {chart.name: chart for chart in resolution}
    selected = [charts[name] for name in gate616.SELECTED_CHARTS]
    lifted_count, lifted = gate608.add_lifted_disjoint_exclusions(charts)
    equations_ok, inverses_ok, jacobians_ok = gate608.exact_chart_certificates(selected)
    table, dense_digest = gate608.materialize_dense_transitions(selected)
    check("X", "the ten ambient charts, their inverses and all 90 transitions are exact", equations_ok and inverses_ok and jacobians_ok and len(table) == 90 and lifted_count == 3)

    records = gate612.record_index(atlas)
    siblings = gate612.transition_index(transitions)
    final_e = {group: gate612.parse_equation(records[f"{group}:e-chart"], ("e", "q", "p")) for group in ("Bd", "Bu", "Bv")}
    final_c = {group: gate612.parse_equation(records[f"{group}:c-chart"], ("e", "q", "p")) for group in ("Bd", "Bu", "Bv")}
    equation_tuple = (
        final_e,
        final_c,
        gate612.parse_equation(records["B4D:v"], ("e", "q", "p")),
        gate612.parse_equation(records["B4D:u"], ("e", "q", "p")),
        gate612.parse_equation(records["B4A:w"], ("q", "p", "e")),
        gate612.parse_equation(records["B2:t"], ("p", "e", "q")),
    )

    # The Gate-617 equation-aware row, re-derived here rather than imported.
    Bu_chart, Bv_chart = charts["Bu:e-chart"], charts["Bv:e-chart"]
    e_raw, q_raw, r_raw = (gate616.raw(Bu_chart, item) for item in ("Bu_e", "Bu_eq", "Bu_er"))
    E_raw, Q_raw, R_raw = (gate616.raw(Bv_chart, item) for item in ("Bv_e", "Bv_eq", "Bv_er"))
    special_transition = gate616.transition_map(table, charts, "Bu:e-chart", "Bv:e-chart")
    registered_surface = -e_raw**28 * r_raw**8 - e_raw**3 * r_raw**2 - e_raw * r_raw**2 + q_raw**2 - r_raw
    raw_error = gate608.simplify_expr(special_transition[R_raw] - special_transition[Q_raw] ** 2)
    eliminated_error = gate608.simplify_expr(-(1 + e_raw**3 * r_raw + e_raw**28 * r_raw**7) / (e_raw**4 * r_raw**3))
    special_identity = (
        gate608.simplify_expr(Bu_chart.equation - registered_surface) == 0
        and gate608.simplify_expr(special_transition[E_raw] - e_raw**2 * r_raw) == 0
        and gate608.simplify_expr(raw_error - eliminated_error + registered_surface / (e_raw**4 * r_raw**4)) == 0
    )
    check("X", "the Bu/Bv target pivot error reduces exactly modulo the Bu surface equation", special_identity)
    special_expressions = {
        "numerator": str(sp.expand(1 + e_raw**3 * r_raw + e_raw**28 * r_raw**7)),
        "denominator": str(sp.expand(e_raw**4 * r_raw**3)),
    }

    ladder_rows: list[dict[str, Any]] = []
    passing: list[Fraction] = []
    selected_payload: dict[str, Any] | None = None
    first_missing = ""
    identity_frame_ok = True
    identity_relation_ok = True
    identity_base_maps_ok = True

    for radius in gate616.RADIUS_LADDER:
        local_row, proof = gate616.local_candidate(gate614, gate612, radius, equation_tuple)
        branch_ledger = {item.name: item for item in proof.root_proofs}
        model_footprints = gate616.make_footprints(charts, gate616.MODEL, radius)
        proof_footprints = gate616.make_footprints(charts, gate616.PROOF, radius)

        rows, routing_failure = routing_table(gate616, charts, proof_footprints, branch_ledger)
        curve_counts = {curve: sum(1 for row in rows if row["curve"] == curve) for curve in ("C1", "C2", "C3", "C4", "C5", "C6")}
        routing_ok = (
            not routing_failure
            and len(rows) == 15
            and curve_counts == {"C1": 5, "C2": 2, "C3": 2, "C4": 2, "C5": 2, "C6": 2}
            and sorted(row["arm"] for row in rows if row["xi_inverse"] == "active") == ["C4_final_e_cap", "C5_final_e_cap", "C6_final_e_cap"]
            and all(row["implicit_branch"]["unique_holomorphic_graph"] for row in rows)
        )

        base_rows = base_cover_certificate(gate612, records, gate616.MODEL)
        base_ok = base_rows["covered"] and all(item["covered"] for item in base_rows["reciprocal_cores"].values())
        frame_rows, frame_ok = frame_lemma(gate608, gate612, gate616, records, siblings, charts, table, gate616.MODEL)
        identity_frame_ok = identity_frame_ok and frame_ok
        identity_base_maps_ok = identity_base_maps_ok and base_rows["scalar_facts"]["central_base_maps_derived_from_atlas"]
        crossing_rows, crossing_ok = crossing_cover(charts, gate616, model_footprints, gate616.MODEL, radius)
        buffers = {
            "cap": gate616.PROOF["B"] - gate616.MODEL["B"],
            "reciprocal_cap": Fraction(1, 1) / gate616.MODEL["B"] - Fraction(1, 1) / gate616.PROOF["B"],
            "crossing": gate616.PROOF["C"] - gate616.MODEL["C"],
            "bulk_hole": gate616.MODEL["delta"] - gate616.PROOF["delta"],
            "normal": (gate616.PROOF["normal_factor"] - gate616.MODEL["normal_factor"]) * radius,
            "source_fibre_envelope": gate616.MODEL["normal_factor"] * radius - 2 * radius,
            "Xi_base_boundary": Fraction(local_row["Xi_base_boundary_margin"]),
            "Xi_normal_boundary": Fraction(local_row["Xi_normal_boundary_margin"]),
        }
        buffers_ok = all(value > 0 for value in buffers.values())
        coverage_ok = base_ok and frame_ok and crossing_ok and buffers_ok

        special_row = gate617.equation_bound(radius)
        special_pole_safe = special_row["passes"] and Fraction(special_row["numerator_lower"]) > Fraction(special_row["target_pivot_radius"]) * Fraction(special_row["denominator_upper"])
        nonedge_rows, nonedge_ok, unresolved_name = pole_safe_classification(
            gate616, proof_footprints, table, charts, special_row, special_expressions
        )
        nonedge_ok = nonedge_ok and special_pole_safe and special_identity

        relation_rows, relation_ok = source_relations(gate608, gate612, gate616, records, siblings, charts, table)
        identity_relation_ok = identity_relation_ok and relation_ok
        groupoid_rows, groupoid_ok, groupoid_unresolved = intended_edge_arm_classification(gate616, proof_footprints, table, charts)
        steps, reflection_ok = reflection_assembly(rows, crossing_rows, relation_ok, groupoid_ok, nonedge_ok, branch_ledger, proof.correction_proofs)

        radius_passes = bool(local_row["local_and_Xi_pass"]) and routing_ok and coverage_ok and nonedge_ok and relation_ok and reflection_ok
        if not radius_passes and not first_missing:
            if not local_row["local_and_Xi_pass"]:
                first_missing = "local pivot/Xi ledger"
            elif not routing_ok:
                first_missing = routing_failure or "routing table structure"
            elif not base_ok:
                first_missing = "model base cover of the six cores"
            elif not frame_ok:
                first_missing = "fibre-multiplicative frame lemma"
            elif not crossing_ok:
                first_missing = "rounded plumbing crossing cover"
            elif not buffers_ok:
                first_missing = "strict model-in-proof buffer: " + ",".join(sorted(key for key, value in buffers.items() if value <= 0))
            elif not nonedge_ok:
                first_missing = unresolved_name or "pole-safe form of a nonedge separator"
            elif not relation_ok:
                first_missing = "intended-edge source relation"
            elif not groupoid_ok:
                first_missing = groupoid_unresolved or "overlap-groupoid generation"
            else:
                first_missing = "transition reflection assembly"

        row_payload = {
            "radius": ftext(radius),
            "local_and_Xi_pass": bool(local_row["local_and_Xi_pass"]),
            "routing_table_certified": bool(routing_ok),
            "compact_source_coverage_certified": bool(coverage_ok),
            "exceptional_nonedge_completion_certified": bool(nonedge_ok),
            "overlap_groupoid_generated": bool(groupoid_ok),
            "intended_edge_arm_pairs": len(groupoid_rows),
            "transition_reflection_certified": bool(reflection_ok),
            "buffers": {key: ftext(value) for key, value in buffers.items()},
            "equation_aware_row": dict(special_row) | {"pole_safe": bool(special_pole_safe)},
            "unresolved_arm_pair": unresolved_name,
            "passes": radius_passes,
        }
        ladder_rows.append(row_payload)
        if radius_passes:
            passing.append(radius)
            if selected_payload is None:
                selected_payload = {
                    "radius": ftext(radius),
                    "routing_table": rows,
                    "base_cover": base_rows,
                    "frame_lemma": frame_rows,
                    "crossing_cover": crossing_rows,
                    "nonedge_classification": nonedge_rows,
                    "source_relations": relation_rows,
                    "intended_edge_arm_classification": groupoid_rows,
                    "reflection_steps": steps,
                    "local_ledger": local_row,
                }
            break

    check("X", "the three central base maps are derived from the Gate-607 attachment records", identity_base_maps_ok)
    check("X", "every registered normal frame change is exactly fibre-multiplicative", identity_frame_ok)
    check("X", "all ten intended edges carry exactly the registered source relation", identity_relation_ok)

    detail_rows = selected_payload or {}
    check(
        "R",
        "the fifteen-arm routing table is materialized with unique implicit branches",
        any(row["routing_table_certified"] for row in ladder_rows),
        f"rows={len(detail_rows.get('routing_table', []))}, active_Xi={sum(1 for row in detail_rows.get('routing_table', []) if row['xi_inverse'] == 'active')}",
    )
    check("S", "the compact source cover, frame lemma and crossing cover are exact", any(row["compact_source_coverage_certified"] for row in ladder_rows), f"crossings={len(detail_rows.get('crossing_cover', []))}")
    check(
        "N",
        "all 35 chart nonedges are excluded in pole-safe cleared form",
        any(row["exceptional_nonedge_completion_certified"] for row in ladder_rows),
        f"pairs={len(detail_rows.get('nonedge_classification', []))}, separators={sum(len(row['arm_pair_certificates']) for row in detail_rows.get('nonedge_classification', []))}",
    )
    check(
        "T",
        "the overlap groupoid is generated by the registered relations on every intended edge",
        any(row["overlap_groupoid_generated"] for row in ladder_rows),
        f"arm_pairs={len(detail_rows.get('intended_edge_arm_classification', []))}",
    )
    check("T", "the transition-reflection chain closes on the compact source", any(row["transition_reflection_certified"] for row in ladder_rows))

    largest = passing[0] if passing else None
    if largest is not None:
        check("T", "at least one ladder radius certifies an embedded tubular radius", True, f"radius={ftext(largest)}")
    else:
        check("H", "the evaluator names its first unresolved obligation row", bool(first_missing), first_missing)

    payload = {
        "gate": 620,
        "question": "fifteen-arm source-to-ambient routing table, compact source coverage, exceptional nonedge completion and transition reflection",
        "inputs": {
            "gate607_common_id": manifest["common_id"],
            "dense_transition_digest": dense_digest,
            "retained_exits": {gate: bool(value) for gate, value in retained.items()},
        },
        "constants": {
            "model": {key: ftext(value) for key, value in gate616.MODEL.items()},
            "proof": {key: ftext(value) for key, value in gate616.PROOF.items()},
            "radius_ladder": [ftext(value) for value in gate616.RADIUS_LADDER],
            "source_raw_envelope": "2r",
            "proof_branch_envelope": "6r",
            "rounding_bound": "(9/8)^8 > 2",
        },
        "ladder": ladder_rows,
        "selected": selected_payload,
        "largest_certified_embedded_radius": ftext(largest) if largest is not None else None,
        "first_missing_row": first_missing,
        "readiness": {
            "wilson_complement_mesh": False,
            "k3_yau_metric": False,
            "hym_connection": False,
            "collar_flow": False,
            "aps_operator": False,
            "kernel_or_cokernel": False,
            "charged_profile": False,
            "overlap_integral": False,
        },
        "proof_arithmetic": "exact SymPy identities and exact rational complex-polydisc majorants; no floating-point decision, covering degree or anchor",
    }
    encoded = canonical_bytes(payload)
    round_trip = canonical_bytes(json.loads(encoded.decode("ascii"))) == encoded
    payload_hash = hashlib.sha256(encoded).hexdigest()
    common_id = f"sc620-{payload_hash[:20]}"
    check("S", "the canonical payload round-trips byte-stably", round_trip)

    after = inventory(consumed)
    check("P", "all consumed inputs are byte-for-byte unchanged", before == after)

    failures = [item for item in CHECKS if not item[2]]
    provenance_failure = any(tier == "P" and not ok for tier, _, ok, _ in CHECKS)
    exact_failure = any(tier == "X" and not ok for tier, _, ok, _ in CHECKS)
    if provenance_failure:
        exit_name, code = "EXIT P -- PROVENANCE/SCOPE FAILURE", 2
    elif exact_failure:
        exit_name, code = "EXIT C -- EXACT ROUTING/RELATION FAILURE", 3
    elif largest is not None and not failures:
        exit_name, code = "EXIT A -- EMBEDDED TUBULAR RADIUS", 0
    else:
        exit_name, code = "EXIT H -- SOURCE-TO-AMBIENT HARD STOP", 1

    summary = {
        "checks_passed": len(CHECKS) - len(failures),
        "checks_total": len(CHECKS),
        "exit": exit_name,
        "largest_certified_embedded_radius": ftext(largest) if largest is not None else "none",
        "first_missing_row": first_missing or "none",
        "common_id": common_id,
        "payload_sha256": payload_hash,
        "serialized_bytes": len(encoded),
    }
    if JSON_MODE:
        print(json.dumps({"summary": summary, "checks": [{"tier": t, "name": n, "ok": o, "detail": d} for t, n, o, d in CHECKS], "payload": payload}, sort_keys=True, separators=(",", ":")))
    else:
        print("-" * 78)
        print(f"{summary['checks_passed']}/{summary['checks_total']} checks passed")
        print(exit_name)
        print(f"LARGEST_CERTIFIED_EMBEDDED_RADIUS={summary['largest_certified_embedded_radius']}")
        print(f"FIRST_MISSING_ROW={summary['first_missing_row']}")
        print(f"COMMON_ID={common_id}")
        print(f"PAYLOAD_SHA256={payload_hash}")
        print(f"SERIALIZED_BYTES={len(encoded)}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
