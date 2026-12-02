#!/usr/bin/env python3
"""Gate 617: equation-aware closure of the last E6 tube nonedge."""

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
NOTE = ROOT / "EQUATION_AWARE_TUBULAR_SEPARATION_GATE_v94.md"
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

RADIUS_LADDER = tuple(Fraction(1, 2**power) for power in (16, 18, 20, 22, 24, 26, 28, 30))
EXPECTED_PAIR = ("Bu:e-chart", "Bv:e-chart")
EXPECTED_ARMS = ("C5_final_e_cap", "C6_final_e_cap")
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


def equation_bound(radius: Fraction) -> dict[str, Any]:
    B = Fraction(3, 2)
    N = 6 * radius
    pivot_radius = 16 * N
    r_upper = B**2 + pivot_radius
    numerator_lower = Fraction(1) - N**3 * r_upper - N**28 * r_upper**7
    denominator_upper = N**4 * r_upper**3
    pivot_error_lower = numerator_lower / denominator_upper if denominator_upper > 0 else Fraction(0)
    margin = pivot_error_lower - pivot_radius
    return {
        "radius": ftext(radius),
        "B_proof": ftext(B),
        "N_proof": ftext(N),
        "target_pivot_radius": ftext(pivot_radius),
        "r_upper": ftext(r_upper),
        "numerator_lower": ftext(numerator_lower),
        "denominator_upper": ftext(denominator_upper),
        "target_pivot_error_lower": ftext(pivot_error_lower),
        "separation_margin": ftext(margin),
        "passes": numerator_lower > 0 and denominator_upper > 0 and margin > 0,
    }


def exact_edge_groupoid(gate608: ModuleType, gate616: ModuleType, charts: Mapping[str, Any], table: Mapping[tuple[str, str], Any]) -> tuple[bool, bool]:
    inverse_ok = True
    for left, right in gate616.ACTUAL_EDGES:
        forward = gate616.transition_map(table, charts, left, right)
        reverse = gate616.transition_map(table, charts, right, left)
        returned = {key: gate608.simplify_expr(value.subs(forward, simultaneous=True)) for key, value in reverse.items()}
        inverse_ok = inverse_ok and all(gate608.simplify_expr(returned[key] - key) == 0 for key in charts[left].coords)
    bd_to_v = gate616.transition_map(table, charts, "Bd:c-chart", "B4D:v")
    v_to_u = gate616.transition_map(table, charts, "B4D:v", "B4D:u")
    bd_to_u = gate616.transition_map(table, charts, "Bd:c-chart", "B4D:u")
    composed = {key: gate608.simplify_expr(value.subs(bd_to_v, simultaneous=True)) for key, value in v_to_u.items()}
    triangle_ok = all(gate608.simplify_expr(composed[key] - bd_to_u[key]) == 0 for key in bd_to_u)
    return inverse_ok, triangle_ok


def curve_nonedge_certificate(
    gate616: ModuleType,
    footprints: Mapping[str, tuple[Any, ...]],
    table: Mapping[tuple[str, str], Any],
    charts: Mapping[str, Any],
    special_row: Mapping[str, Any],
) -> tuple[list[dict[str, Any]], bool]:
    rows: list[dict[str, Any]] = []
    for curve_pair in gate616.CURVE_NONEDGES:
        certificates: list[dict[str, Any]] = []
        unresolved: list[tuple[str, str, str, str]] = []
        seen: set[tuple[str, str, str, str]] = set()
        for left, left_arms in footprints.items():
            for right, right_arms in footprints.items():
                for left_arm in left_arms:
                    for right_arm in right_arms:
                        if tuple(sorted((left_arm.curve, right_arm.curve))) != curve_pair:
                            continue
                        key = (left, left_arm.name, right, right_arm.name)
                        reverse_key = (right, right_arm.name, left, left_arm.name)
                        if key in seen or reverse_key in seen:
                            continue
                        seen.add(key)
                        if left == right:
                            unresolved.append(key)
                            continue
                        forward = gate616.transition_map(table, charts, left, right)
                        reverse = gate616.transition_map(table, charts, right, left)
                        certificate = gate616.arm_separator(left_arm, right_arm, forward)
                        if certificate is None:
                            certificate = gate616.arm_separator(right_arm, left_arm, reverse)
                        expected = (
                            (left, right, left_arm.name, right_arm.name) == (EXPECTED_PAIR[0], EXPECTED_PAIR[1], EXPECTED_ARMS[0], EXPECTED_ARMS[1])
                            or (right, left, right_arm.name, left_arm.name) == (EXPECTED_PAIR[0], EXPECTED_PAIR[1], EXPECTED_ARMS[0], EXPECTED_ARMS[1])
                        )
                        if certificate is None and expected and special_row["passes"]:
                            certificate = {
                                "direction": "Bu:e-chart->Bv:e-chart",
                                "source_arm": EXPECTED_ARMS[0],
                                "target_arm": EXPECTED_ARMS[1],
                                "target_test": "C6 final pivot_error",
                                "mode": "equation-aware lower>upper",
                                "lower_modulus": special_row["target_pivot_error_lower"],
                                "required_upper": special_row["target_pivot_radius"],
                                "margin": special_row["separation_margin"],
                            }
                        if certificate is None:
                            unresolved.append(key)
                        else:
                            certificates.append(certificate)
        certified = bool(seen) and not unresolved
        rows.append({"pair": curve_pair, "arm_pair_count": len(seen), "arm_pair_certificates": certificates, "unresolved_arm_pairs": unresolved, "target_image_separation_certified": certified})
    return rows, len(rows) == 10 and all(row["target_image_separation_certified"] for row in rows)


def main() -> int:
    global JSON_MODE
    JSON_MODE = "--json" in sys.argv
    if not JSON_MODE:
        print("Gate 617 -- equation-aware tubular separation")
        print("=" * 78)

    consumed = (GATE607, HELPER491, NOTE608, SCRIPT608, NOTE609, SCRIPT609, NOTE611, SCRIPT611, NOTE612, SCRIPT612, NOTE614, SCRIPT614, NOTE616, SCRIPT616, NOTE, SCRIPT)
    before = inventory(consumed)
    required = (MANIFEST607, HASHES607, ATLAS607, TRANSITIONS607, HELPER491, NOTE608, SCRIPT608, NOTE609, SCRIPT609, NOTE611, SCRIPT611, NOTE612, SCRIPT612, NOTE614, SCRIPT614, NOTE616, SCRIPT616, NOTE, SCRIPT)
    check("P", "all preregistered inputs exist", all(path.is_file() for path in required))
    check("P", "Gate617 was preregistered before this evaluator", "Everything above this line was frozen before the certificate was created" in NOTE.read_text(encoding="utf-8"))
    check("P", "the evaluator passes its static read-only guard", static_read_only_guard())

    manifest, hashes, atlas = load_json(MANIFEST607), load_json(HASHES607), load_json(ATLAS607)
    transitions = load_json(TRANSITIONS607)
    check("P", "all Gate607 source hashes verify", all(sha256(ROOT / rel) == expected for rel, expected in hashes["source_hashes"].items()))
    check("P", "all Gate607 payload hashes verify", all(sha256(GATE607 / rel) == expected for rel, expected in hashes["payload_hashes"].items()))
    check("P", "Gate607 payload common IDs agree", len({manifest["common_id"], hashes["common_id"], atlas["common_id"], transitions["common_id"]}) == 1)
    text616 = NOTE616.read_text(encoding="utf-8")
    check("P", "Gate616 retains deterministic 26/26 Exit H and 34/35 result", all(item in text616 for item in ("26/26 checks passed", "EXIT H -- AMBIENT-FOOTPRINT HARD STOP", "sc616-73081716cdb30650e41d", "34 of the 35")))

    gate608 = load_source_module("gate608_for_gate617", SCRIPT608)
    gate612 = load_source_module("gate612_for_gate617", SCRIPT612)
    gate614 = load_source_module("gate614_for_gate617", SCRIPT614)
    gate616 = load_source_module("gate616_for_gate617", SCRIPT616)
    resolution, _ = gate608.build_resolution_charts(atlas)
    charts = {chart.name: chart for chart in resolution}
    selected = [charts[name] for name in gate616.SELECTED_CHARTS]
    lifted_count, lifted = gate608.add_lifted_disjoint_exclusions(charts)
    equations_ok, inverses_ok, jacobians_ok = gate608.exact_chart_certificates(selected)
    table, dense_digest = gate608.materialize_dense_transitions(selected)
    check("X", "the selected equations/inverses/Jacobians and 90 transitions are exact", equations_ok and inverses_ok and jacobians_ok and len(table) == 90)

    Bu = charts["Bu:e-chart"]
    Bv = charts["Bv:e-chart"]
    e, q, r = (gate616.raw(Bu, item) for item in ("Bu_e", "Bu_eq", "Bu_er"))
    E, Q, R = (gate616.raw(Bv, item) for item in ("Bv_e", "Bv_eq", "Bv_er"))
    transition = gate616.transition_map(table, charts, "Bu:e-chart", "Bv:e-chart")
    transition_exact = (
        gate608.simplify_expr(transition[E] - e**2 * r) == 0
        and gate608.simplify_expr(transition[Q] - q / (e**2 * r**2)) == 0
        and gate608.simplify_expr(transition[R] - 1 / (e**3 * r**2)) == 0
    )
    registered_surface = -e**28 * r**8 - e**3 * r**2 - e * r**2 + q**2 - r
    surface_exact = gate608.simplify_expr(Bu.equation - registered_surface) == 0
    raw_error = gate608.simplify_expr(transition[R] - transition[Q] ** 2)
    eliminated_error = gate608.simplify_expr(-(1 + e**3 * r + e**28 * r**7) / (e**4 * r**3))
    reduction_identity = gate608.simplify_expr(raw_error - eliminated_error + registered_surface / (e**4 * r**4)) == 0
    check("X", "the Bu surface equation and Bu-to-Bv transition match the registered formulas", surface_exact and transition_exact)
    check("X", "the target pivot error reduces exactly modulo the Bu surface equation", reduction_identity)

    records = gate612.record_index(atlas)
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

    inverse_edges_exact, triangle_exact = exact_edge_groupoid(gate608, gate616, charts, table)
    candidate_rows: list[dict[str, Any]] = []
    selected_full_classification: list[dict[str, Any]] | None = None
    selected_curve_rows: list[dict[str, Any]] | None = None
    selected_edge_rows: list[dict[str, Any]] | None = None
    passing_radii: list[Fraction] = []

    all_pairs = [(left, right) for i, left in enumerate(gate616.SELECTED_CHARTS) for right in gate616.SELECTED_CHARTS[i + 1 :] if tuple(sorted((left, right))) not in gate616.EDGE_KEYS]
    for radius in RADIUS_LADDER:
        local_row, proof = gate616.local_candidate(gate614, gate612, radius, equation_tuple)
        eq_row = equation_bound(radius)
        model_footprints = gate616.make_footprints(charts, gate616.MODEL, radius)
        proof_footprints = gate616.make_footprints(charts, gate616.PROOF, radius)
        classifications = [gate616.classify_nonedge_pair(left, right, proof_footprints, table, charts) for left, right in all_pairs]
        unresolved_before = [
            (tuple(row["pair"]), tuple(arms))
            for row in classifications
            for arms in row["unresolved_arm_pairs"]
        ]
        expected_only = all(pair == EXPECTED_PAIR and arms == EXPECTED_ARMS for pair, arms in unresolved_before)
        expected_present = (EXPECTED_PAIR, EXPECTED_ARMS) in unresolved_before
        if eq_row["passes"] and expected_only and expected_present:
            for row in classifications:
                if tuple(row["pair"]) == EXPECTED_PAIR:
                    row["arm_pair_certificates"].append({
                        "direction": "Bu:e-chart->Bv:e-chart",
                        "source_arm": EXPECTED_ARMS[0],
                        "target_arm": EXPECTED_ARMS[1],
                        "target_test": "C6 final pivot_error",
                        "pulled_expression_before_surface_reduction": str(raw_error),
                        "surface_reduced_expression": str(eliminated_error),
                        "lower_modulus": eq_row["target_pivot_error_lower"],
                        "required_upper": eq_row["target_pivot_radius"],
                        "margin": eq_row["separation_margin"],
                        "mode": "equation-aware lower>upper",
                    })
                    row["unresolved_arm_pairs"] = []
                    row["certified_disjoint"] = True
        unresolved_after = [(tuple(row["pair"]), tuple(arms)) for row in classifications for arms in row["unresolved_arm_pairs"]]
        all_35_dense_strata = len(classifications) == 35 and not unresolved_after and all(row["certified_disjoint"] for row in classifications)
        curve_rows, all_ten_curves = curve_nonedge_certificate(gate616, proof_footprints, table, charts, eq_row)
        edge_rows = gate616.exact_edge_witnesses(charts, table, model_footprints)
        edge_witnesses = {tuple(row["edge"]) for row in edge_rows if row["certified_nonempty"]} == gate616.EDGE_KEYS
        scalar_cover = (
            gate616.PROOF["B"] > gate616.MODEL["B"]
            and Fraction(1, gate616.MODEL["B"]) > Fraction(1, gate616.PROOF["B"])
            and gate616.PROOF["C"] > gate616.MODEL["C"]
            and gate616.MODEL["delta"] > gate616.PROOF["delta"]
            and gate616.MODEL["C"] > gate616.PROOF["delta"] / (Fraction(1) - gate616.PROOF["delta"])
            and 2 * radius < gate616.MODEL["normal_factor"] * radius < gate616.PROOF["normal_factor"] * radius
        )
        exclusion_ok = lifted_count == 3 and set(lifted) == {"Bu:c-chart", "Bd:c-chart", "Bv:c-chart"} and Fraction(1) - gate616.PROOF["C"] > 0 and Fraction(1) - gate616.PROOF["normal_factor"] * radius > 0
        # Nonedge separation plus one witness on each intended edge does not
        # exhaust the full pairwise footprint intersection.  A positive
        # groupoid/reflection theorem additionally needs an interval pullback
        # proving that every intended-edge intersection lies in the rational
        # transition domain and is exactly the registered source overlap.
        edge_domain_exhaustion = False
        compact_source_pullback_cover = False
        exceptional_denominator_strata_classified = False
        groupoid = False
        reflection = False
        if selected_full_classification is None:
            selected_full_classification = classifications
            selected_curve_rows = curve_rows
            selected_edge_rows = edge_rows
        classification_digest = hashlib.sha256(canonical_bytes(classifications)).hexdigest()
        candidate_rows.append({
            "radius": ftext(radius),
            "local_and_Xi": local_row,
            "equation_aware_separation": eq_row,
            "generic_unresolved_before_equation": [[list(pair), list(arms)] for pair, arms in unresolved_before],
            "unresolved_after_equation": [[list(pair), list(arms)] for pair, arms in unresolved_after],
            "all_35_dense_rational_strata": all_35_dense_strata,
            "all_10_dense_curve_strata": all_ten_curves,
            "exceptional_denominator_zero_strata_classified": exceptional_denominator_strata_classified,
            "edge_witnesses": edge_witnesses,
            "scalar_cover": scalar_cover,
            "exclusions": exclusion_ok,
            "intended_edge_domain_exhaustion": edge_domain_exhaustion,
            "compact_source_pullback_cover": compact_source_pullback_cover,
            "restricted_groupoid": groupoid,
            "transition_reflection": reflection,
            "classification_sha256": classification_digest,
        })

    largest = passing_radii[0] if passing_radii else None
    check("I", "the exact equation-aware lower bound passes on the full ladder", all(row["equation_aware_separation"]["passes"] for row in candidate_rows))
    check("F", "the generic classifier leaves exactly the registered arm pair before elimination", all(row["generic_unresolved_before_equation"] == [[list(EXPECTED_PAIR), list(EXPECTED_ARMS)]] for row in candidate_rows))
    dense_strata_complete = all(row["all_35_dense_rational_strata"] and row["all_10_dense_curve_strata"] for row in candidate_rows)
    complete_nonedges = dense_strata_complete and all(row["exceptional_denominator_zero_strata_classified"] for row in candidate_rows)
    check("F", "equation-aware contraction completes all dense rational nonedge strata", dense_strata_complete)
    check("H", "zero-denominator exceptional strata are not inferred from dense birational maps", not complete_nonedges and all(not row["exceptional_denominator_zero_strata_classified"] for row in candidate_rows))
    check("F", "all overlap witnesses, cover buffers and exclusion margins rerun successfully", all(row["edge_witnesses"] and row["scalar_cover"] and row["exclusions"] for row in candidate_rows))
    check("G", "all actual edge inverses and the Bd triangle are exact", inverse_edges_exact and triangle_exact)
    check("H", "edge witnesses are not promoted to exhaustive transition-domain coverage", all(not row["intended_edge_domain_exhaustion"] and not row["compact_source_pullback_cover"] for row in candidate_rows))
    check("H", "the restricted groupoid and transition-reflection theorem are withheld", all(not row["restricted_groupoid"] and not row["transition_reflection"] for row in candidate_rows))
    check("H", "no embedded radius is promoted without edge-domain exhaustion", largest is None)

    first_missing = "explicit exceptional-locus stratification plus exhaustive intended-edge footprint/domain and compact-source pullback coverage"

    readiness = {
        "ambient_membership_predicates": True,
        "dense_rational_nonedge_strata": dense_strata_complete,
        "exceptional_denominator_zero_strata": False,
        "complete_nonedge_classification": False,
        "intended_edge_domain_exhaustion": False,
        "compact_source_pullback_cover": False,
        "transition_reflection": False,
        "nonlinear_tubular_embedding": False,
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
    check("S", "no metric/HYM/mesh/APS/profile/overlap readiness is promoted", not any(readiness[key] for key in ("global_K3_metric", "HYM_connection", "conforming_mesh", "embedded_collar_flow", "APS_matrix", "numerical_kernel", "charged_profiles", "overlap_integrals")))

    payload = {
        "gate": 617,
        "gate607_common_id": manifest["common_id"],
        "gate616_common_id": "sc616-73081716cdb30650e41d",
        "exact_elimination": {
            "Bu_surface_equation": str(registered_surface),
            "transition": {str(E): str(transition[E]), str(Q): str(transition[Q]), str(R): str(transition[R])},
            "raw_target_pivot_error": str(raw_error),
            "surface_reduced_target_pivot_error": str(eliminated_error),
            "reduction_identity": reduction_identity,
        },
        "radius_ladder": candidate_rows,
        "selected_full_chart_nonedge_classification": selected_full_classification,
        "selected_curve_nonedge_rows": selected_curve_rows,
        "selected_edge_witnesses": selected_edge_rows,
        "dense_transition_digest": dense_digest,
        "global_embedding": {
            "dense_rational_nonedge_strata": dense_strata_complete,
            "exceptional_denominator_zero_strata": False,
            "complete_nonedge_classification": False,
            "intended_edge_domain_exhaustion": False,
            "compact_source_pullback_cover": False,
            "restricted_transition_groupoid": False,
            "transition_reflection": False,
            "compact_to_Hausdorff_embedding_theorem_applied": False,
            "anchor_used": False,
            "covering_degree_used": False,
            "first_missing_bound": first_missing,
        },
        "largest_certified_embedded_radius": ftext(largest),
        "readiness": readiness,
        "proof_arithmetic": "exact surface-equation reduction and rational outward modulus bounds; no sampling",
    }
    encoded = canonical_bytes(payload)
    payload_hash = hashlib.sha256(encoded).hexdigest()
    common_id = f"sc617-{payload_hash[:20]}"
    check("S", "the canonical payload round-trips byte-stably", canonical_bytes(json.loads(encoded.decode("ascii"))) == encoded)
    after = inventory(consumed)
    check("P", "all consumed inputs are byte-for-byte unchanged", before == after)

    provenance_failure = any(tier == "P" and not ok for tier, _, ok, _ in CHECKS)
    construction_failure = any(tier == "X" and not ok for tier, _, ok, _ in CHECKS)
    if provenance_failure:
        exit_name, code = "EXIT P -- PROVENANCE/SCOPE FAILURE", 2
    elif construction_failure:
        exit_name, code = "EXIT C -- EXACT ELIMINATION/ATLAS FAILURE", 3
    elif largest is not None and not any(not ok for _, _, ok, _ in CHECKS):
        exit_name, code = "EXIT A -- EQUATION-AWARE TUBULAR EMBEDDING", 0
    else:
        exit_name, code = "EXIT H -- EQUATION-AWARE HARD STOP", 4

    output = {"common_id": common_id, "payload_sha256": payload_hash, "serialized_bytes": len(encoded), "checks_passed": sum(ok for _, _, ok, _ in CHECKS), "checks_total": len(CHECKS), "exit": exit_name, "payload": payload}
    if JSON_MODE:
        print(canonical_bytes(output).decode("ascii"))
    else:
        print("\n" + "=" * 78)
        print(f"{output['checks_passed']}/{output['checks_total']} checks passed")
        print(exit_name)
        print(f"LARGEST_LOCAL_SEPARATION_CANDIDATE={ftext(RADIUS_LADDER[0])}")
        print(f"LARGEST_CERTIFIED_EMBEDDED_RADIUS={ftext(largest) if largest else 'none'}")
        print(f"FIRST_MISSING_BOUND={first_missing or 'none'}")
        print(f"COMMON_ID={common_id}")
        print(f"PAYLOAD_SHA256={payload_hash}")
        print(f"SERIALIZED_BYTES={len(encoded)}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
