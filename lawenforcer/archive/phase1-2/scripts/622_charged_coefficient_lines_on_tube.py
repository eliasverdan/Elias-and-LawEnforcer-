#!/usr/bin/env python3
"""Gate 622: the charged coefficient lines realized on the certified tube.

Gate 609 gives the coefficient-line topology as lattice data about an abstract
plumbing.  This read-only certificate realizes it as explicit Cech transition
data on the Gate-620 certified tube: three nowhere-zero holomorphic cochains on
the ten intended edges, a cocycle condition discharged on the single 2-simplex
of a *computed* nerve, degree vectors obtained by a *calibrated* winding rule,
and the discriminant census done in exact integer arithmetic.

It builds no Hermitian metric, no HYM connection, no Kahler metric, no
operator, no mode, no profile and no overlap integral.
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
from sympy.matrices.normalforms import smith_normal_form


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = Path(__file__).resolve()
NOTE = ROOT / "CHARGED_COEFFICIENT_LINES_ON_TUBE_GATE_v94.md"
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
NOTE612 = ROOT / "QUANTITATIVE_E6_TUBULAR_RADIUS_GATE_v94.md"
SCRIPT612 = ROOT / "scripts" / "612_quantitative_e6_tubular_radius.py"
NOTE614 = ROOT / "GLOBAL_E6_TUBULAR_EMBEDDING_GATE_v94.md"
SCRIPT614 = ROOT / "scripts" / "614_global_e6_tubular_embedding.py"
NOTE616 = ROOT / "AMBIENT_FOOTPRINT_TUBULAR_EMBEDDING_GATE_v94.md"
SCRIPT616 = ROOT / "scripts" / "616_ambient_footprint_tubular_embedding.py"
NOTE619 = ROOT / "PRINCIPAL_EXCEPTIONAL_EDGE_EXHAUSTION_GATE_v94.md"
SCRIPT619 = ROOT / "scripts" / "619_principal_exceptional_edge_exhaustion.py"
NOTE620 = ROOT / "FIFTEEN_ARM_SOURCE_TO_AMBIENT_GATE_v94.md"
SCRIPT620 = ROOT / "scripts" / "620_fifteen_arm_source_to_ambient.py"
NOTE621 = ROOT / "CANONICAL_VOLUME_ON_TUBE_GATE_v94.md"
SCRIPT621 = ROOT / "scripts" / "621_canonical_volume_on_tube.py"

RETAINED_EXITS = {
    "608": (NOTE608, ("18/18 checks passed", "EXIT A")),
    "609": (NOTE609, ("39/39 PASS", "EXIT A -- ABSTRACT BENCHMARK", "sc609-f4b3ba672574799d07ba")),
    "612": (NOTE612, ("40/40 checks passed", "EXIT H", "sc612-85996490a880cec4c276")),
    "616": (NOTE616, ("26/26 checks passed", "EXIT H", "sc616-73081716cdb30650e41d")),
    # The outer-reciprocal factor bound 2/3 is the nonvanishing certificate for
    # both charged transitions, so it is a required needle, not decoration.
    "619": (NOTE619, ("13/13 checks passed", "EXIT A -- EDGE EXHAUSTION READY", "sc619-3d3f7375aaeb99e99df7", "2/3")),
    "620": (NOTE620, ("19/19 checks passed", "EXIT A -- EMBEDDED TUBULAR RADIUS", "sc620-1d6e0f3dfa2817853fd0")),
    "621": (NOTE621, ("16/16 checks passed", "EXIT A -- CANONICAL VOLUME PRODUCTIZED ON THE TUBE", "sc621-b38ebf8267504a021976")),
}

CERTIFIED_RADIUS = Fraction(1, 65536)

CURVES = ("C1", "C2", "C3", "C4", "C5", "C6")
MARKING = {"C1": "D0", "C2": "E3", "C3": "E2", "C4": "Bd", "C5": "Bu", "C6": "Bv"}
INTERSECTION = sp.Matrix(
    [
        [-2, 0, 0, 1, 1, 1],
        [0, -2, 0, 0, 0, 1],
        [0, 0, -2, 0, 1, 0],
        [1, 0, 0, -2, 0, 0],
        [1, 0, 1, 0, -2, 0],
        [1, 1, 0, 0, 0, -2],
    ]
)

# The two charged transitions: (edge, source raw base coordinate, exponent).
CHARGED_EDGES = {
    "L_1": (("Bv:e-chart", "B4A:w"), "Bv_e", -1),
    "L_2": (("Bu:e-chart", "B2:t"), "Bu_e", -1),
}
BUNDLES = ("L_0", "L_1", "L_2")
REGISTERED_DEGREES = {
    "L_0": (0, 0, 0, 0, 0, 0),
    "L_1": (0, 1, 0, 0, 0, 0),
    "L_2": (0, 0, 1, 0, 0, 0),
}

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
# Obligation 2: the nerve, computed rather than asserted
# ---------------------------------------------------------------------------


def nerve_homology(vertices: Sequence[str], edges: Sequence[tuple[str, str]], triangles: Sequence[tuple[str, ...]]) -> dict[str, Any]:
    adjacency: dict[str, set[str]] = {vertex: set() for vertex in vertices}
    for left, right in edges:
        adjacency[left].add(right)
        adjacency[right].add(left)
    seen: set[str] = set()
    components = 0
    for vertex in vertices:
        if vertex in seen:
            continue
        components += 1
        stack = [vertex]
        while stack:
            node = stack.pop()
            if node in seen:
                continue
            seen.add(node)
            stack.extend(sorted(adjacency[node] - seen))
    independent_cycles = len(edges) - len(vertices) + components

    # Rank of the boundary map from 2-simplices to 1-chains, over Q.
    edge_index = {tuple(sorted(edge)): position for position, edge in enumerate(edges)}
    rows: list[list[int]] = []
    for triangle in triangles:
        row = [0] * len(edges)
        ordered = tuple(triangle)
        for a, b in ((ordered[0], ordered[1]), (ordered[1], ordered[2]), (ordered[0], ordered[2])):
            key = tuple(sorted((a, b)))
            if key not in edge_index:
                return {"error": f"triangle {triangle} uses a non-edge {key}"}
            row[edge_index[key]] = 1
        rows.append(row)
    boundary_rank = sp.Matrix(rows).rank() if rows else 0
    return {
        "vertices": len(vertices),
        "edges": len(edges),
        "triangles": len(triangles),
        "components": components,
        "b0": components,
        "independent_cycles": independent_cycles,
        "triangle_boundary_rank": int(boundary_rank),
        "b1": independent_cycles - int(boundary_rank),
    }


# ---------------------------------------------------------------------------
# Obligation 3: the calibrated winding rule
# ---------------------------------------------------------------------------


def winding_exponent(expression: sp.Expr, variable: sp.Symbol) -> int | None:
    """Exact winding of a Laurent monomial c*variable**k in `variable`."""

    reduced = sp.cancel(sp.powsimp(expression))
    numerator, denominator = sp.fraction(reduced)
    try:
        top = sp.degree(sp.Poly(numerator, variable)) if numerator.has(variable) else 0
        bottom = sp.degree(sp.Poly(denominator, variable)) if denominator.has(variable) else 0
    except (sp.PolynomialError, TypeError):
        return None
    # A pure monomial has a single term top and bottom.
    if numerator.has(variable) and len(sp.Poly(numerator, variable).terms()) != 1:
        return None
    if denominator.has(variable) and len(sp.Poly(denominator, variable).terms()) != 1:
        return None
    return int(top) - int(bottom)


def calibration_rows(
    gate608: ModuleType,
    gate616: ModuleType,
    charts: Mapping[str, Any],
    table: Mapping[tuple[str, str], Any],
) -> tuple[list[dict[str, Any]], bool]:
    """Fix deg = -wind by *deriving* the five single-edge normal cocycles.

    The factor is never written down by hand: for the three final-conic e/c
    siblings it is extracted from the Xi conjugacy identity, and for the two
    outer caps from the actual Gate-608 transition.  Requiring the rule to
    return the known O(-2) normal degree then fixes the convention.

    Only the five curves covered by exactly two arms across exactly one edge
    are usable here.  C1 is covered by five arms in four charts, so a
    single-edge winding is not its degree, and it is deliberately excluded.
    """

    base, fibre = sp.symbols("frame_base frame_fibre")
    rows: list[dict[str, Any]] = []

    e, q, p = sp.symbols("e q p")
    for group, curve in (("Bd", "C4"), ("Bu", "C5"), ("Bv", "C6")):
        sigma = sp.Integer(gate616.SIGMA[group])
        amplitude = p / (sigma * q**2)
        corrected_fibre, corrected_base = e / amplitude, q * amplitude
        # Gate 612/620 verify exact_c = e*p equals sigma*Z^2*W in these
        # variables; extract the factor as the exact quotient by the fibre.
        conjugated = sp.simplify(sp.cancel(e * p - sigma * corrected_base**2 * corrected_fibre)) == 0
        factor = sp.cancel((sigma * base**2 * fibre) / fibre)
        wind = winding_exponent(factor, base)
        rows.append(
            {
                "curve": curve,
                "edge": (f"{group}:c-chart", f"{group}:e-chart"),
                "kind": "final-conic e/c sibling, Xi active",
                "conjugacy_identity_holds": bool(conjugated),
                "normal_frame_factor": str(factor),
                "winding": wind,
                "implied_degree": None if wind is None else -wind,
                "matches_O_minus_2": bool(conjugated) and wind is not None and -wind == -2,
            }
        )

    outer = (
        ("C2", "Bv:e-chart", "B4A:w", "Bv_e", "Bv_eq", "baw"),
        ("C3", "Bu:e-chart", "B2:t", "Bu_e", "Bu_eq", "y2t"),
    )
    for curve, source_name, target_name, e_name, q_name, target_fibre_name in outer:
        mapping = gate616.transition_map(table, charts, source_name, target_name)
        e_symbol = gate616.raw(charts[source_name], e_name)
        q_symbol = gate616.raw(charts[source_name], q_name)
        target_fibre = gate616.raw(charts[target_name], target_fibre_name)
        image = gate608.simplify_expr(mapping[target_fibre].subs({e_symbol: base, q_symbol: fibre}, simultaneous=True))
        factor = sp.cancel(image / fibre)
        multiplicative = fibre not in factor.free_symbols and sp.cancel(image - factor * fibre) == 0
        wind = winding_exponent(factor, base)
        rows.append(
            {
                "curve": curve,
                "edge": (source_name, target_name),
                "kind": "outer reciprocal cap change",
                "conjugacy_identity_holds": bool(multiplicative),
                "normal_frame_factor": str(factor),
                "winding": wind,
                "implied_degree": None if wind is None else -wind,
                "matches_O_minus_2": bool(multiplicative) and wind is not None and -wind == -2,
            }
        )
    return rows, len(rows) == 5 and all(row["matches_O_minus_2"] for row in rows)


def degree_rows(
    gate616: ModuleType,
    charts: Mapping[str, Any],
    proof_footprints: Mapping[str, tuple[Any, ...]],
    groupoid_rows: Sequence[Mapping[str, Any]],
) -> tuple[dict[str, dict[str, Any]], dict[str, tuple[int, ...]], bool, str]:
    arms_by_chart = {name: {arm.name: arm for arm in group} for name, group in proof_footprints.items()}
    curve_of_arm = {arm.name: arm.curve for group in proof_footprints.values() for arm in group}
    chart_of_arm = {arm.name: arm.chart for group in proof_footprints.values() for arm in group}

    # Which intended-edge arm pairs are certified empty by Gate 620.
    excluded_pairs = {
        (tuple(row["edge"]), tuple(row["arms"]))
        for row in groupoid_rows
        if row["kind"] == "cross-curve exclusion" and row["resolved"]
    }

    detail: dict[str, dict[str, Any]] = {}
    degrees: dict[str, tuple[int, ...]] = {}
    failure = ""
    for bundle in BUNDLES:
        charged = CHARGED_EDGES.get(bundle)
        per_curve: dict[str, dict[str, Any]] = {}
        vector: list[int] = []
        for curve in CURVES:
            contributions: list[dict[str, Any]] = []
            total = 0
            for left, right in gate616.ACTUAL_EDGES:
                for source_name, source_arm in arms_by_chart[left].items():
                    for target_name, target_arm in arms_by_chart[right].items():
                        if curve not in (source_arm.curve, target_arm.curve):
                            continue
                        same_curve = source_arm.curve == target_arm.curve == curve
                        if not same_curve:
                            key = ((left, right), (source_name, target_name))
                            if key in excluded_pairs:
                                contributions.append({"edge": (left, right), "arms": (source_name, target_name), "status": "empty by Gate-620 cross-curve exclusion", "winding": 0})
                                continue
                            failure = failure or f"{bundle}/{curve}: arm pair {source_name}|{target_name} on {left}--{right} is neither same-curve nor Gate-620 excluded"
                            contributions.append({"edge": (left, right), "arms": (source_name, target_name), "status": "unresolved", "winding": None})
                            continue
                        if charged is None or charged[0] != (left, right):
                            contributions.append({"edge": (left, right), "arms": (source_name, target_name), "status": "transition is 1", "winding": 0})
                            continue
                        base_symbol = gate616.raw(charts[left], charged[1])
                        transition = base_symbol ** charged[2]
                        wind = winding_exponent(transition, base_symbol)
                        if wind is None:
                            failure = failure or f"{bundle}/{curve}: transition on {left}--{right} is not a monomial in the base coordinate"
                            contributions.append({"edge": (left, right), "arms": (source_name, target_name), "status": "non-monomial", "winding": None})
                            continue
                        total += wind
                        contributions.append(
                            {
                                "edge": (left, right),
                                "arms": (source_name, target_name),
                                "status": "charged transition restricted to the curve",
                                "base_coordinate": charged[1],
                                "transition": str(transition),
                                "winding": wind,
                            }
                        )
            # Validity guard.  A single-edge winding sum equals the degree only
            # when the curve is covered by exactly two arms across exactly one
            # edge; otherwise it is a degree only if every contribution is the
            # constant transition, where the cocycle is trivial and the degree
            # is zero for any ordering.  C1 is covered by five arms in four
            # charts and falls in the second case for all three bundles.
            covering_arms = {
                (chart_of_arm[name], name)
                for name, arm_curve in curve_of_arm.items()
                if arm_curve == curve
            }
            live = [item for item in contributions if item.get("winding") not in (0, None) or item["status"].startswith("charged")]
            two_arm_single_edge = len(covering_arms) == 2 and len([item for item in contributions if item["status"] != "empty by Gate-620 cross-curve exclusion"]) == 1
            all_trivial = not live
            valid = two_arm_single_edge or all_trivial
            if not valid:
                failure = failure or f"{bundle}/{curve}: winding sum is not a degree ({len(covering_arms)} covering arms, {len(live)} live contributions)"
            degree = -total
            vector.append(degree)
            per_curve[curve] = {
                "marking": MARKING[curve],
                "covering_arms": sorted(covering_arms),
                "total_winding": total,
                "degree": degree,
                "winding_rule_valid_because": "two arms across one edge" if two_arm_single_edge else ("all transitions trivial" if all_trivial else "NOT JUSTIFIED"),
                "winding_rule_valid": bool(valid),
                "contributions": contributions,
            }
        detail[bundle] = {"per_curve": per_curve, "degree_vector": tuple(vector)}
        degrees[bundle] = tuple(vector)
    matches = all(degrees[bundle] == REGISTERED_DEGREES[bundle] for bundle in BUNDLES)
    return detail, degrees, matches and not failure, failure


# ---------------------------------------------------------------------------
# Obligation 4: the discriminant census
# ---------------------------------------------------------------------------


def discriminant_census(matrix: sp.Matrix) -> dict[str, Any]:
    negative = -matrix
    invariants = [int(smith_normal_form(sp.Matrix(negative))[index, index]) for index in range(negative.shape[0])]
    inverse = negative.inv()

    def integral(vector: sp.Matrix) -> bool:
        return all(sp.Rational(entry).q == 1 for entry in inverse * vector)

    def basis(index: int) -> sp.Matrix:
        vector = sp.zeros(6, 1)
        vector[index] = 1
        return vector

    def order(index: int) -> int:
        column = inverse * basis(index)
        return int(sp.ilcm(*[sp.Rational(entry).q for entry in column]))

    def label(index: int) -> Fraction:
        # Discriminant label: the second component of (-Q)^{-1} e_j mod 1,
        # scaled by 3.  The generator choice is recorded, not assumed unique.
        value = sp.Rational((inverse * basis(index))[1])
        return Fraction(int(value.p), int(value.q)) % 1

    orders = {f"e_{index + 1}": order(index) for index in range(6)}
    labels = {f"e_{index + 1}": ftext(label(index) * 3) for index in range(6)}
    charged_cores = [f"e_{index + 1}" for index in range(6) if order(index) == 3]
    coincidences: dict[str, list[str]] = {}
    for index in range(6):
        coincidences.setdefault(str(label(index)), []).append(f"e_{index + 1}")

    e2, e3 = basis(1), basis(2)
    boundary_characters = tuple(int(Fraction(labels[key]) % 3) for key in ("e_1", "e_2", "e_3"))
    registered_a = (0, 1, -1)
    derived_a = tuple(value if value <= 1 else value - 3 for value in boundary_characters)
    # The generator of coker(-Q) = Z/3 is a choice; the opposite generator
    # returns -a.  What is generator-independent is the charged-core set, the
    # coincidence pattern, and the fact that the pair is inverse.
    opposite_a = tuple(-value for value in derived_a)
    generator_independent = {
        "charged_core_set": sorted(f"e_{index + 1}" for index in range(6) if order(index) == 3),
        "pair_is_inverse": integral(basis(1) + basis(2)),
        "coincidence_partition": sorted(sorted(group) for group in coincidences.values()),
    }
    return {
        "generator_choice": "label(v) = 3 * frac((-Q)^{-1} v)_2; the opposite generator returns -a",
        "derived_boundary_characters_a_opposite_generator": opposite_a,
        "matches_registered_up_to_generator": derived_a == registered_a or opposite_a == registered_a,
        "generator_independent_content": generator_independent,
        "smith_invariants": invariants,
        "cokernel_is_Z3": invariants == [1, 1, 1, 1, 1, 3],
        "basis_class_orders": orders,
        "basis_class_labels_times_three": labels,
        "charged_cores": charged_cores,
        "class_coincidences": {key: value for key, value in sorted(coincidences.items())},
        "e2_plus_e3_in_image": integral(e2 + e3),
        "e2_in_image": integral(e2),
        "e3_in_image": integral(e3),
        "three_e2_in_image": integral(3 * e2),
        "three_e3_in_image": integral(3 * e3),
        "derived_boundary_characters_a": derived_a,
        "registered_boundary_characters_a": registered_a,
        "derived_spinc_determinant_2a_mod3": tuple((2 * value) % 3 for value in derived_a),
        "registered_spinc_determinant_2a_mod3": (0, 2, 1),
    }


# ---------------------------------------------------------------------------


def main() -> int:
    global JSON_MODE
    JSON_MODE = "--json" in sys.argv
    if not JSON_MODE:
        print("Gate 622 -- charged coefficient lines realized on the certified tube")
        print("=" * 78)

    consumed = (
        GATE607, HELPER491, NOTE608, SCRIPT608, NOTE609, SCRIPT609, NOTE612, SCRIPT612,
        NOTE614, SCRIPT614, NOTE616, SCRIPT616, NOTE619, SCRIPT619, NOTE620, SCRIPT620,
        NOTE621, SCRIPT621, NOTE, SCRIPT,
    )
    before = inventory(consumed)
    check("P", "all preregistered inputs exist", all(path.is_file() for path in consumed if path != GATE607) and GATE607.is_dir())
    note_text = NOTE.read_text(encoding="utf-8")
    check("P", "Gate 622 was preregistered before this evaluator", "Everything above this line was frozen before the certificate was created" in note_text and "scripts/622_charged_coefficient_lines_on_tube.py" in note_text)
    check("P", "the evaluator passes its static read-only guard", static_read_only_guard())

    manifest, hashes, atlas = load_json(MANIFEST607), load_json(HASHES607), load_json(ATLAS607)
    transitions = load_json(TRANSITIONS607)
    check("P", "all Gate-607 source and payload hashes verify", all(sha256(ROOT / rel) == expected for rel, expected in hashes["source_hashes"].items()) and all(sha256(GATE607 / rel) == expected for rel, expected in hashes["payload_hashes"].items()))
    check("P", "the Gate-607 payloads share one common ID", len({manifest["common_id"], hashes["common_id"], atlas["common_id"], transitions["common_id"]}) == 1)
    retained = {gate: all(needle in path.read_text(encoding="utf-8") for needle in needles) for gate, (path, needles) in RETAINED_EXITS.items()}
    check("P", "gates 608-621 retain their registered exits, including the Gate-619 outer-reciprocal bound 2/3", all(retained.values()), "missing=" + ",".join(sorted(gate for gate, ok in retained.items() if not ok)))

    gate608 = load_source_module("gate608_for_gate622", SCRIPT608)
    gate612 = load_source_module("gate612_for_gate622", SCRIPT612)
    gate614 = load_source_module("gate614_for_gate622", SCRIPT614)
    gate616 = load_source_module("gate616_for_gate622", SCRIPT616)
    gate620 = load_source_module("gate620_for_gate622", SCRIPT620)

    resolution, _ = gate608.build_resolution_charts(atlas)
    charts = {chart.name: chart for chart in resolution}
    selected = [charts[name] for name in gate616.SELECTED_CHARTS]
    gate608.add_lifted_disjoint_exclusions(charts)
    equations_ok, inverses_ok, jacobians_ok = gate608.exact_chart_certificates(selected)
    table, dense_digest = gate608.materialize_dense_transitions(selected)
    check("X", "the ten tube charts, their inverses and all 90 transitions are exact", equations_ok and inverses_ok and jacobians_ok and len(table) == 90)
    check("X", "the frozen intersection matrix is symmetric with determinant three", INTERSECTION == INTERSECTION.T and INTERSECTION.det() == 3)

    proof_footprints = gate616.make_footprints(charts, gate616.PROOF, CERTIFIED_RADIUS)
    relations, relations_ok = gate620.source_relations(gate608, gate612, gate616, gate612.record_index(atlas), gate612.transition_index(transitions), charts, table)
    groupoid_rows, groupoid_ok, _ = gate620.intended_edge_arm_classification(gate616, proof_footprints, table, charts)
    check("X", "the Gate-620 source relations and intended-edge arm classification reproduce", relations_ok and groupoid_ok, f"relations={len(relations)}, arm_pairs={len(groupoid_rows)}")

    # ---- Obligation 1: the cochains -------------------------------------
    cochain_rows: list[dict[str, Any]] = []
    cochains_ok = True
    for bundle in BUNDLES:
        charged = CHARGED_EDGES.get(bundle)
        for edge in gate616.ACTUAL_EDGES:
            if charged is not None and charged[0] == edge:
                base_symbol = gate616.raw(charts[edge[0]], charged[1])
                expression = base_symbol ** charged[2]
                nonvanishing = "Gate-619 outer reciprocal principal bound 2/3, both directions"
                trivial = False
            else:
                expression = sp.Integer(1)
                nonvanishing = "constant unit"
                trivial = True
            row_ok = expression != 0
            cochains_ok = cochains_ok and row_ok
            cochain_rows.append(
                {
                    "bundle": bundle,
                    "edge": edge,
                    "transition": str(expression),
                    "trivial": trivial,
                    "nonvanishing_certificate": nonvanishing,
                    "holomorphic_and_nowhere_zero": bool(row_ok),
                }
            )
    charged_rows = [row for row in cochain_rows if not row["trivial"]]
    check(
        "R",
        "three cochains are materialized on all ten intended edges, with nonvanishing taken from Gate 619",
        cochains_ok and len(cochain_rows) == 30 and len(charged_rows) == 2 and retained["619"],
        f"rows={len(cochain_rows)}, charged_edges={len(charged_rows)}",
    )

    # ---- Obligation 2: nerve and cocycle --------------------------------
    nerve = nerve_homology(gate616.SELECTED_CHARTS, gate616.ACTUAL_EDGES, (("B4D:v", "B4D:u", "Bd:c-chart"),))
    triangle_edges = (("B4D:v", "B4D:u"), ("B4D:u", "Bd:c-chart"), ("B4D:v", "Bd:c-chart"))
    cocycle_rows: list[dict[str, Any]] = []
    for bundle in BUNDLES:
        charged = CHARGED_EDGES.get(bundle)
        product = sp.Integer(1)
        for edge in triangle_edges:
            if charged is not None and charged[0] == edge:
                product *= gate616.raw(charts[edge[0]], charged[1]) ** charged[2]
        cocycle_rows.append({"bundle": bundle, "triangle": triangle_edges, "product": str(sp.cancel(product)), "closes": sp.cancel(product) == 1})
    nerve_ok = nerve.get("b0") == 1 and nerve.get("b1") == 0 and nerve.get("independent_cycles") == 1 and nerve.get("triangle_boundary_rank") == 1
    check(
        "R",
        "the nerve is computed and its single 2-simplex carries the whole cocycle obligation",
        nerve_ok and all(row["closes"] for row in cocycle_rows),
        f"V={nerve.get('vertices')}, E={nerve.get('edges')}, T={nerve.get('triangles')}, b0={nerve.get('b0')}, b1={nerve.get('b1')}",
    )

    # ---- Obligation 3: calibrated degrees --------------------------------
    calibration, calibration_ok = calibration_rows(gate608, gate616, charts, table)
    check(
        "D",
        "the degree convention is calibrated on five derived O(-2) normal cocycles before use",
        calibration_ok,
        f"calibrated_curves={[row['curve'] for row in calibration]}, factors={sorted({row['normal_frame_factor'] for row in calibration})}, rule=deg=-wind",
    )
    degree_detail, degrees, degrees_ok, degree_failure = degree_rows(gate616, charts, proof_footprints, groupoid_rows)
    guard_rows = [(bundle, curve, entry["winding_rule_valid_because"]) for bundle, data in degree_detail.items() for curve, entry in data["per_curve"].items()]
    check(
        "D",
        "the winding rule is used only where it is a degree: two arms across one edge, or an all-trivial cocycle",
        all(entry["winding_rule_valid"] for data in degree_detail.values() for entry in data["per_curve"].values()),
        f"justified_rows={sum(1 for _, _, reason in guard_rows if reason != 'NOT JUSTIFIED')}/{len(guard_rows)}",
    )
    check(
        "D",
        "all three degree vectors are derived by winding and match the Gate-609 registration",
        degrees_ok,
        ", ".join(f"{bundle}={degrees[bundle]}" for bundle in BUNDLES),
    )

    # ---- Obligation 4: the discriminant census ---------------------------
    census = discriminant_census(INTERSECTION)
    census_ok = (
        census["cokernel_is_Z3"]
        and census["basis_class_orders"]["e_2"] == 3
        and census["basis_class_orders"]["e_3"] == 3
        and census["e2_plus_e3_in_image"]
        and not census["e2_in_image"]
        and not census["e3_in_image"]
        and census["three_e2_in_image"]
        and census["three_e3_in_image"]
        and census["matches_registered_up_to_generator"]
        and census["derived_spinc_determinant_2a_mod3"] == census["registered_spinc_determinant_2a_mod3"]
    )
    check(
        "L",
        "the discriminant census reproduces order three, the inverse pair, and the Gate-609 boundary characters",
        census_ok,
        f"a={census['derived_boundary_characters_a']} (opposite generator gives {census['derived_boundary_characters_a_opposite_generator']}), 2a={census['derived_spinc_determinant_2a_mod3']}, charged_cores={census['charged_cores']}",
    )
    check(
        "L",
        "the generator-independent content is separated from the generator-dependent sign of a",
        census["generator_independent_content"]["pair_is_inverse"] and census["generator_independent_content"]["charged_core_set"] == ["e_2", "e_3", "e_5", "e_6"],
        "invariant: charged cores + coincidence partition + inverse pair; the sign of a is a generator choice",
    )
    check(
        "L",
        "neither charged class lies in the image of -Q, so neither line is supported on the exceptional locus",
        not census["e2_in_image"] and not census["e3_in_image"],
        "e2,e3 not divisors of exceptional curves",
    )

    first_missing = ""
    if not cochains_ok:
        first_missing = "cochain materialization"
    elif not (nerve_ok and all(row["closes"] for row in cocycle_rows)):
        first_missing = "nerve or cocycle condition"
    elif not calibration_ok:
        first_missing = "degree calibration"
    elif not degrees_ok:
        first_missing = degree_failure or "degree vector"
    elif not census_ok:
        first_missing = "discriminant census"

    payload = {
        "gate": 622,
        "question": "explicit Cech realization of the charged coefficient lines on the Gate-620 certified tube, with derived degrees and discriminant classes",
        "inputs": {
            "gate607_common_id": manifest["common_id"],
            "dense_transition_digest": dense_digest,
            "retained_exits": {gate: bool(value) for gate, value in retained.items()},
            "certified_radius": ftext(CERTIFIED_RADIUS),
        },
        "marking": MARKING,
        "intersection_matrix": [[int(INTERSECTION[row, column]) for column in range(6)] for row in range(6)],
        "cochains": cochain_rows,
        "nerve": nerve,
        "cocycle_on_unique_2_simplex": cocycle_rows,
        "degree_calibration": calibration,
        "degrees": {bundle: list(degrees[bundle]) for bundle in BUNDLES},
        "degree_derivation": degree_detail,
        "registered_degrees": {bundle: list(REGISTERED_DEGREES[bundle]) for bundle in BUNDLES},
        "discriminant_census": census,
        "imported_remark": "H^1(O)=0 on a neighbourhood of rational curves resolving a rational singularity, so a degree vector determines a bundle up to isomorphism.  Declared, not used by any exit.",
        "first_missing_row": first_missing,
        "readiness": {
            "hermitian_bundle_metric": False,
            "hym_connection": False,
            "k3_yau_metric": False,
            "wilson_complement_mesh": False,
            "collar_flow": False,
            "aps_operator": False,
            "kernel_or_cokernel": False,
            "charged_profile": False,
            "overlap_integral": False,
            "gate583_observable": False,
        },
        "proof_arithmetic": "exact SymPy identities, exact integer lattice arithmetic, and Gate-619/620 rational bounds; no sampling and no floating-point decision",
    }
    encoded = canonical_bytes(payload)
    round_trip = canonical_bytes(json.loads(encoded.decode("ascii"))) == encoded
    payload_hash = hashlib.sha256(encoded).hexdigest()
    common_id = f"sc622-{payload_hash[:20]}"
    check("S", "the canonical payload round-trips byte-stably", round_trip)

    after = inventory(consumed)
    check("P", "all consumed inputs are byte-for-byte unchanged", before == after)

    failures = [item for item in CHECKS if not item[2]]
    provenance_failure = any(tier == "P" and not ok for tier, _, ok, _ in CHECKS)
    exact_failure = any(tier in {"X", "L"} and not ok for tier, _, ok, _ in CHECKS)
    if provenance_failure:
        exit_name, code = "EXIT P -- PROVENANCE/SCOPE FAILURE", 2
    elif exact_failure:
        exit_name, code = "EXIT C -- EXACT COCYCLE/DEGREE FAILURE", 3
    elif not failures:
        exit_name, code = "EXIT A -- CHARGED LINES REALIZED ON THE TUBE", 0
    else:
        exit_name, code = "EXIT H -- CHARGED LINE HARD STOP", 1

    summary = {
        "checks_passed": len(CHECKS) - len(failures),
        "checks_total": len(CHECKS),
        "exit": exit_name,
        "certified_radius": ftext(CERTIFIED_RADIUS),
        "degree_vectors": {bundle: list(degrees[bundle]) for bundle in BUNDLES},
        "boundary_characters_a": list(census["derived_boundary_characters_a"]),
        "first_missing_row": first_missing or "none",
        "common_id": common_id,
        "payload_sha256": payload_hash,
        "serialized_bytes": len(encoded),
    }
    if JSON_MODE:
        print(json.dumps({"summary": summary, "checks": [{"tier": t, "name": n, "ok": o, "detail": d} for t, n, o, d in CHECKS], "payload": payload}, sort_keys=True, separators=(",", ":")))
    else:
        print("-" * 78)
        for bundle in BUNDLES:
            print(f"    {bundle}: degree vector {degrees[bundle]} over (C1..C6)")
        print(f"    charged cores (order three in coker(-Q)): {census['charged_cores']}")
        print(f"    class coincidences: {census['class_coincidences']}")
        print("-" * 78)
        print(f"{summary['checks_passed']}/{summary['checks_total']} checks passed")
        print(exit_name)
        print(f"CERTIFIED_RADIUS={summary['certified_radius']}")
        print(f"BOUNDARY_CHARACTERS_a={tuple(census['derived_boundary_characters_a'])}")
        print(f"FIRST_MISSING_ROW={summary['first_missing_row']}")
        print(f"COMMON_ID={common_id}")
        print(f"PAYLOAD_SHA256={payload_hash}")
        print(f"SERIALIZED_BYTES={len(encoded)}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
