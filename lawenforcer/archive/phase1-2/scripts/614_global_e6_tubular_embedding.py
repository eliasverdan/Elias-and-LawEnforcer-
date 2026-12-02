#!/usr/bin/env python3
"""Gate 614: bounded global E6 tubular-embedding repair.

The evaluator is intentionally read-only.  It verifies the exact ten-chart
transition algebra, the previously omitted Bd triple overlap, and the local
model/proof inverse bounds.  It then asks whether the consumed artifacts give
enough *domain* data to prove transition reflection on the compact quotient.
Scalar centre gaps are not treated as set-theoretic image separation.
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
NOTE = ROOT / "GLOBAL_E6_TUBULAR_EMBEDDING_GATE_v94.md"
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

MODEL_B = Fraction(5, 4)
MODEL_C = Fraction(1, 3)
MODEL_DELTA = Fraction(1, 4)
MODEL_NORMAL_FACTOR = Fraction(5)
PROOF_B = Fraction(3, 2)
PROOF_C = Fraction(2, 5)
PROOF_DELTA = Fraction(1, 5)
PROOF_NORMAL_FACTOR = Fraction(6)
RADIUS_LADDER = tuple(Fraction(1, 2**power) for power in (12, 14, 16, 18, 20, 22, 24, 26))

SELECTED_CHARTS = (
    "B4D:v", "B4D:u", "B4A:w", "B2:t",
    "Bd:e-chart", "Bd:c-chart", "Bu:e-chart", "Bu:c-chart",
    "Bv:e-chart", "Bv:c-chart",
)
TREE_EDGES = (
    ("B4D:v", "B4D:u"),
    ("B4D:v", "Bd:c-chart"),
    ("B4D:v", "Bu:c-chart"),
    ("B4D:u", "Bv:c-chart"),
    ("Bd:c-chart", "Bd:e-chart"),
    ("Bu:c-chart", "Bu:e-chart"),
    ("Bv:c-chart", "Bv:e-chart"),
    ("Bu:e-chart", "B2:t"),
    ("Bv:e-chart", "B4A:w"),
)
EXTRA_EDGE = ("B4D:u", "Bd:c-chart")
ACTUAL_EDGES = TREE_EDGES + (EXTRA_EDGE,)
TRIPLE = ("B4D:v", "B4D:u", "Bd:c-chart")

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


def transition_map(table: Mapping[tuple[str, str], Any], charts: Mapping[str, Any], source: str, target: str) -> dict[sp.Symbol, sp.Expr]:
    return dict(zip(charts[target].coords, table[(source, target)].expressions))


def compose(first: Mapping[sp.Symbol, sp.Expr], second: Mapping[sp.Symbol, sp.Expr], simplify: Any) -> dict[sp.Symbol, sp.Expr]:
    return {key: simplify(value.subs(first, simultaneous=True)) for key, value in second.items()}


def nonedge_rows(radius: Fraction) -> list[dict[str, Any]]:
    # These are exact candidate gaps in the normalized abstract plumbing
    # coordinates.  They do not by themselves classify intersections of the
    # target chart footprints; that missing implication is recorded below.
    specifications = (
        (("C1", "C2"), "opposite endpoints on C6", Fraction(1) - PROOF_C**2),
        (("C1", "C3"), "opposite endpoints on C5", Fraction(1) - PROOF_C**2),
        (("C2", "C3"), "different outer branches", Fraction(2) - 2 * PROOF_C),
        (("C2", "C4"), "separated central/outer branch points", Fraction(1) - 2 * PROOF_C),
        (("C2", "C5"), "different branches through C1", Fraction(2) - 2 * PROOF_C),
        (("C3", "C4"), "separated central/outer branch points", Fraction(1) - 2 * PROOF_C),
        (("C3", "C6"), "different branches through C1", Fraction(2) - 2 * PROOF_C),
        (("C4", "C5"), "centres -1 and 0 on C1", Fraction(1) - 2 * PROOF_C),
        (("C4", "C6"), "centres -1 and infinity on C1", Fraction(1) - 2 * PROOF_C),
        (("C5", "C6"), "centres 0 and infinity on C1", Fraction(2) - 2 * PROOF_C),
    )
    two_tubes = 2 * PROOF_NORMAL_FACTOR * radius
    return [
        {
            "pair": pair,
            "abstract_coordinate_reason": reason,
            "abstract_base_gap": ftext(gap),
            "two_proof_tube_envelopes": ftext(two_tubes),
            "candidate_margin": ftext(gap - two_tubes),
            "candidate_margin_positive": gap - two_tubes > 0,
            "target_footprint_infeasibility_certified": False,
        }
        for pair, reason, gap in specifications
    ]


def proof_for_radius(gate612: ModuleType, radius: Fraction, equations: tuple[Any, ...]) -> Any:
    old = (gate612.B, gate612.CROSSING_BASE, gate612.DELTA)
    original_constant_proof = gate612.constant_main_root_proof

    def widened_constant_proof(
        name: str,
        h: sp.Expr,
        d: sp.Symbol,
        variables: Sequence[sp.Symbol],
        bounds: Mapping[sp.Symbol, Fraction],
        root_radius: Fraction,
        main_sign: int,
    ) -> Any:
        # Bproof=3/2 is wider than Gate612's B=5/4 footprint.  The final-conic
        # enclosures must therefore be recomputed rather than reusing the old
        # 5n/8n discs.  Use one exact 16n proof disc; Rouche still decides it.
        if name.endswith(":e final-conic arm"):
            root_radius = Fraction(16, 5) * root_radius
            bounds = dict(bounds)
            bounds[d] = root_radius
        elif name.endswith(":c final-conic arm"):
            root_radius = Fraction(2) * root_radius
            bounds = dict(bounds)
            bounds[d] = root_radius
        return original_constant_proof(name, h, d, variables, bounds, root_radius, main_sign)

    gate612.B, gate612.CROSSING_BASE, gate612.DELTA = PROOF_B, PROOF_C, PROOF_DELTA
    gate612.constant_main_root_proof = widened_constant_proof
    try:
        # Gate612 uses n=(9/4)rho.  rho=(8/3)r therefore evaluates every
        # implicit branch on the registered Gate614 proof envelope n=6r.
        return gate612.quantitative_radius_proof(Fraction(8, 3) * radius, *equations)
    finally:
        gate612.B, gate612.CROSSING_BASE, gate612.DELTA = old
        gate612.constant_main_root_proof = original_constant_proof


def candidate_payload(radius: Fraction, proof: Any) -> dict[str, Any]:
    local = proof.local_passes and len(proof.root_proofs) == 15 and len(proof.correction_proofs) == 3
    min_A = min((item.A_lower for item in proof.correction_proofs), default=Fraction(-1))
    max_dev = max((item.a_minus_one_upper for item in proof.correction_proofs), default=Fraction(10**9))
    base_margin = PROOF_B * min_A - MODEL_B
    normal_margin = PROOF_NORMAL_FACTOR * radius / (Fraction(1) + max_dev) - MODEL_NORMAL_FACTOR * radius
    inverse_contained = local and base_margin > 0 and normal_margin > 0
    rows = nonedge_rows(radius)
    crossing_exclusion = Fraction(1) - PROOF_C
    final_exclusion = Fraction(1) - PROOF_NORMAL_FACTOR * radius
    return {
        "radius": ftext(radius),
        "proof_coordinate_envelope": ftext(PROOF_NORMAL_FACTOR * radius),
        "local_interval_ledger": proof.payload(),
        "local_interval_passes": local,
        "A_lower": ftext(min_A),
        "a_minus_one_upper": ftext(max_dev),
        "Xi_base_boundary_margin": ftext(base_margin),
        "Xi_normal_boundary_margin": ftext(normal_margin),
        "Xi_unique_inverse_and_model_containment": inverse_contained,
        "nonedge_candidate_rows": rows,
        "all_abstract_nonedge_candidate_margins_positive": all(row["candidate_margin_positive"] for row in rows),
        "all_target_nonedge_separations_certified": all(row["target_footprint_infeasibility_certified"] for row in rows),
        "lifted_exclusion_crossing_margin": ftext(crossing_exclusion),
        "lifted_exclusion_final_arm_margin": ftext(final_exclusion),
        "lifted_exclusion_margins_positive": crossing_exclusion > 0 and final_exclusion > 0,
        "passes_local_and_inverse": inverse_contained,
        "passes_global_embedding": False,
    }


def main() -> int:
    global JSON_MODE
    JSON_MODE = "--json" in sys.argv
    if not JSON_MODE:
        print("Gate 614 -- global E6 tubular-embedding repair")
        print("=" * 78)

    consumed = (
        GATE607, HELPER491, NOTE608, SCRIPT608, NOTE609, SCRIPT609,
        NOTE611, SCRIPT611, NOTE612, SCRIPT612, NOTE, SCRIPT,
    )
    before = inventory(consumed)
    required = (MANIFEST607, HASHES607, ATLAS607, TRANSITIONS607, HELPER491, NOTE608, SCRIPT608, NOTE609, SCRIPT609, NOTE611, SCRIPT611, NOTE612, SCRIPT612, NOTE, SCRIPT)
    check("P", "all preregistered inputs exist", all(path.is_file() for path in required))
    note_text = NOTE.read_text(encoding="utf-8")
    check("P", "Gate614 was preregistered before this evaluator", "Everything above this line was frozen before the certificate was created" in note_text)
    check("P", "the evaluator passes its static read-only guard", static_read_only_guard())

    manifest = load_json(MANIFEST607)
    hashes = load_json(HASHES607)
    atlas = load_json(ATLAS607)
    transitions = load_json(TRANSITIONS607)
    check("P", "all Gate607 source hashes verify", all(sha256(ROOT / relative) == expected for relative, expected in hashes["source_hashes"].items()))
    check("P", "all Gate607 payload hashes verify", all(sha256(GATE607 / relative) == expected for relative, expected in hashes["payload_hashes"].items()))
    check("P", "the Gate607 payloads share one common ID", len({manifest["common_id"], hashes["common_id"], atlas["common_id"], transitions["common_id"]}) == 1)

    prior = {
        "608": NOTE608.read_text(encoding="utf-8"),
        "609": NOTE609.read_text(encoding="utf-8"),
        "611": NOTE611.read_text(encoding="utf-8"),
        "612": NOTE612.read_text(encoding="utf-8"),
    }
    check("P", "Gate608 retains 18/18 Exit A", "18/18 checks passed" in prior["608"] and "EXIT A" in prior["608"])
    check("P", "Gate609 retains 39/39 abstract Exit A", "39/39 PASS" in prior["609"] and "EXIT A -- ABSTRACT BENCHMARK" in prior["609"])
    check("P", "Gate611 retains 32/32 Exit H", "32/32 checks passed" in prior["611"] and "EXIT H" in prior["611"])
    check("P", "Gate612 retains deterministic 40/40 Exit H", all(needle in prior["612"] for needle in ("40/40 checks passed", "EXIT H", "sc612-85996490a880cec4c276")))

    gate608 = load_source_module("gate608_for_gate614", SCRIPT608)
    gate612 = load_source_module("gate612_for_gate614", SCRIPT612)
    resolution, _ = gate608.build_resolution_charts(atlas)
    charts = {chart.name: chart for chart in resolution}
    selected = [charts[name] for name in SELECTED_CHARTS]
    check("A", "the ten registered terminal charts exist", set(SELECTED_CHARTS) <= set(charts))

    lifted_count, lifted = gate608.add_lifted_disjoint_exclusions(charts)
    exact_equations, exact_inverses, exact_jacobians = gate608.exact_chart_certificates(selected)
    check("X", "all selected charts retain exact equation, inverse and Jacobian certificates", exact_equations and exact_inverses and exact_jacobians)
    table, dense_digest = gate608.materialize_dense_transitions(selected)
    check("X", "all 90 ordered selected-chart transitions are materialized", len(table) == 90)
    denominator_rows = [
        {
            "source": source,
            "target": target,
            "denominators": [str(value) for value in table[(source, target)].denominators],
        }
        for source in SELECTED_CHARTS for target in SELECTED_CHARTS if source != target
    ]
    check("X", "every selected pair has an explicit denominator ledger", len(denominator_rows) == 90)

    # Exact extra edge and the omitted Bd triangle.
    bd_to_v = transition_map(table, charts, "Bd:c-chart", "B4D:v")
    v_to_u = transition_map(table, charts, "B4D:v", "B4D:u")
    bd_to_u = transition_map(table, charts, "Bd:c-chart", "B4D:u")
    around_triangle = compose(bd_to_v, v_to_u, gate608.simplify_expr)
    triangle_ok = all(gate608.simplify_expr(around_triangle[key] - value) == 0 for key, value in bd_to_u.items())
    check("X", "the Bd:c/B4D:v/B4D:u triangle commutes exactly", triangle_ok)
    triple_witness = (
        Fraction(9, 100) < MODEL_C**2
        and MODEL_DELTA**2 < Fraction(109, 100) < MODEL_B**2
        and MODEL_DELTA**2 < Fraction(9, 100)
        and MODEL_DELTA**2 < Fraction(100, 109) < MODEL_B**2
        and MODEL_DELTA**2 < Fraction(9, 109)
    )
    check("F", "the actual Bd triple-overlap simplex is retained", triple_witness and EXTRA_EDGE in ACTUAL_EDGES and TRIPLE == ("B4D:v", "B4D:u", "Bd:c-chart"))

    adjacency = {name: set() for name in SELECTED_CHARTS}
    for left, right in TREE_EDGES:
        adjacency[left].add(right)
        adjacency[right].add(left)
    seen: set[str] = set()
    stack = [SELECTED_CHARTS[0]]
    while stack:
        node = stack.pop()
        if node in seen:
            continue
        seen.add(node)
        stack.extend(adjacency[node] - seen)
    check("X", "the nine compatible generators contain a spanning tree", len(TREE_EDGES) == 9 and len(seen) == 10)

    footprint_buffer_rows = {
        "cap_upper": PROOF_B - MODEL_B,
        "reciprocal_cap_lower": Fraction(1, MODEL_B) - Fraction(1, PROOF_B),
        "crossing_upper": PROOF_C - MODEL_C,
        "bulk_exclusion": MODEL_DELTA - PROOF_DELTA,
        "transformed_Du_Bd_seam": MODEL_C - PROOF_DELTA / (Fraction(1) - PROOF_DELTA),
    }
    check("F", "all registered model/proof scalar footprint buffers are strict", all(value > 0 for value in footprint_buffer_rows.values()))

    records = gate612.record_index(atlas)
    final_e = {group: gate612.parse_equation(records[f"{group}:e-chart"], ("e", "q", "p")) for group in ("Bd", "Bu", "Bv")}
    final_c = {group: gate612.parse_equation(records[f"{group}:c-chart"], ("e", "q", "p")) for group in ("Bd", "Bu", "Bv")}
    bulk_v = gate612.parse_equation(records["B4D:v"], ("e", "q", "p"))
    bulk_u = gate612.parse_equation(records["B4D:u"], ("e", "q", "p"))
    cap_a = gate612.parse_equation(records["B4A:w"], ("q", "p", "e"))
    cap_2 = gate612.parse_equation(records["B2:t"], ("p", "e", "q"))
    equations = (final_e, final_c, bulk_v, bulk_u, cap_a, cap_2)

    radius_proofs = tuple(proof_for_radius(gate612, radius, equations) for radius in RADIUS_LADDER)
    candidates = tuple(candidate_payload(radius, proof) for radius, proof in zip(RADIUS_LADDER, radius_proofs))
    local_passing = tuple(item for item in candidates if item["passes_local_and_inverse"])
    largest_local = local_passing[0]["radius"] if local_passing else None
    check("I", "the exact descending dyadic ladder was evaluated", tuple(item["radius"] for item in candidates) == tuple(ftext(value) for value in RADIUS_LADDER))
    check("I", "every radius has 15 branch and three Xi ledgers", all(len(proof.root_proofs) == 15 and len(proof.correction_proofs) == 3 for proof in radius_proofs))
    check("I", "at least one radius passes local proof-footprint and Xi inverse containment", bool(local_passing), f"largest_local={largest_local or 'none'}")
    check("F", "all three lifted exclusions are exact and retained", lifted_count == 3 and set(lifted) == {"Bu:c-chart", "Bd:c-chart", "Bv:c-chart"})

    # The exact rational maps form a function-field pseudogroup, but the
    # consumed gates never define each compact/proof footprint as a complete
    # list of inequalities in the three ambient chart coordinates.  Hence the
    # transition domains, their complete overlap complex, and pairwise target
    # image infeasibility cannot be decided from the scalar B,C,delta ledger.
    # This is the first unavailable object and prevents transition reflection.
    footprint_membership_predicates_materialized = False
    all_target_nonedge_separations = False
    restricted_transition_pseudogroup_certified = False
    transition_reflection_certified = False
    first_missing = "explicit ambient-coordinate membership predicates for all ten compact/proof footprints"
    check("H", "scalar nonedge gaps are not promoted to target-image separation", not all_target_nonedge_separations and all(item["all_abstract_nonedge_candidate_margins_positive"] for item in candidates))
    check("H", "the first missing quotient object is named exactly", not footprint_membership_predicates_materialized and bool(first_missing))
    check("H", "no anchor or covering-degree surrogate is used", not restricted_transition_pseudogroup_certified and not transition_reflection_certified)

    largest_embedded = None
    readiness = {
        "exact_selected_transition_table": True,
        "actual_Bd_triple_simplex": triangle_ok and triple_witness,
        "local_model_proof_inverse": bool(local_passing),
        "ambient_footprint_membership_predicates": False,
        "pairwise_target_nonedge_separation": False,
        "restricted_transition_pseudogroup": False,
        "global_tubular_embedding": False,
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
        "gate": 614,
        "gate607_common_id": manifest["common_id"],
        "inputs": {"gate608_exit": "18/18 A", "gate609_exit": "39/39 A", "gate611_exit": "32/32 H", "gate612_common_id": "sc612-85996490a880cec4c276"},
        "footprints": {
            "model": {"B": ftext(MODEL_B), "C": ftext(MODEL_C), "delta": ftext(MODEL_DELTA), "raw_normal": "5r"},
            "proof": {"B": ftext(PROOF_B), "C": ftext(PROOF_C), "delta": ftext(PROOF_DELTA), "raw_normal": "6r"},
            "scalar_buffer_rows": {key: ftext(value) for key, value in footprint_buffer_rows.items()},
            "complete_ambient_membership_predicates": False,
        },
        "atlas": {
            "charts": SELECTED_CHARTS,
            "tree_generators": TREE_EDGES,
            "extra_edge": EXTRA_EDGE,
            "actual_edges": ACTUAL_EDGES,
            "triple_simplex": TRIPLE,
            "triple_witness": {"Bd_c": "3*i/10", "Bd_cq": "0", "Bd_cr": "0", "verified": triple_witness},
            "triangle_cocycle_exact": triangle_ok,
            "ordered_transition_count": len(table),
            "dense_transition_digest": dense_digest,
            "ordered_denominator_ledgers": denominator_rows,
        },
        "radius_ladder": candidates,
        "largest_local_radius_candidate": largest_local,
        "largest_certified_embedded_radius": largest_embedded,
        "global_embedding": {
            "function_field_transition_algebra_exact": exact_inverses and triangle_ok,
            "restricted_transition_domains_certified": restricted_transition_pseudogroup_certified,
            "pairwise_target_nonedge_separation_certified": all_target_nonedge_separations,
            "transition_reflection_certified": transition_reflection_certified,
            "anchor_used": False,
            "covering_degree_used": False,
            "first_missing_bound": first_missing,
        },
        "readiness": readiness,
        "proof_arithmetic": "exact SymPy identities and rational outward complex-disc bounds; no sample decides an exit",
    }
    encoded = canonical_bytes(payload)
    payload_hash = hashlib.sha256(encoded).hexdigest()
    common_id = f"sc614-{payload_hash[:20]}"
    check("S", "the canonical payload round-trips byte-stably", canonical_bytes(json.loads(encoded.decode("ascii"))) == encoded)
    after = inventory(consumed)
    check("P", "all consumed inputs are byte-for-byte unchanged", before == after)

    provenance_failure = any(tier == "P" and not ok for tier, _, ok, _ in CHECKS)
    construction_failure = any(tier in {"A", "X", "F"} and not ok for tier, _, ok, _ in CHECKS)
    if provenance_failure:
        exit_name, code = "EXIT P -- PROVENANCE/SCOPE FAILURE", 2
    elif construction_failure:
        exit_name, code = "EXIT C -- EXACT CONSTRUCTION FAILURE", 3
    elif transition_reflection_certified and largest_embedded is not None:
        exit_name, code = "EXIT A -- GLOBAL TUBULAR EMBEDDING", 0
    else:
        exit_name, code = "EXIT H -- GLOBAL EMBEDDING HARD STOP", 4

    if JSON_MODE:
        print(canonical_bytes({
            "common_id": common_id,
            "payload_sha256": payload_hash,
            "serialized_bytes": len(encoded),
            "checks_passed": sum(ok for _, _, ok, _ in CHECKS),
            "checks_total": len(CHECKS),
            "exit": exit_name,
            "payload": payload,
        }).decode("ascii"))
    else:
        print("\n" + "=" * 78)
        print(f"{sum(ok for _, _, ok, _ in CHECKS)}/{len(CHECKS)} checks passed")
        print(exit_name)
        print(f"LARGEST_LOCAL_RADIUS_CANDIDATE={largest_local or 'none'}")
        print("LARGEST_CERTIFIED_EMBEDDED_RADIUS=none")
        print(f"FIRST_MISSING_BOUND={first_missing}")
        print(f"COMMON_ID={common_id}")
        print(f"PAYLOAD_SHA256={payload_hash}")
        print(f"SERIALIZED_BYTES={len(encoded)}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
