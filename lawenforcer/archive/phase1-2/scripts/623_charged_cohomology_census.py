#!/usr/bin/env python3
"""Gate 623: charged cohomology census on the exceptional configuration.

Gate 622 realized the charged coefficient lines as bundles.  A charged mode is
a cohomology class, not a bundle, so the first question decidable without any
metric is what `h^0` and `h^1` those bundles have, and how that varies across
representatives of the same discriminant class.

This read-only certificate builds the nodal curve `E` from the Gate-609 graph
and node coordinates, derives that its dual graph is a tree and that
`h^1(O_E)=0`, materializes the normalization-sequence evaluation map as an
exact rational matrix, and runs the census over a frozen multidegree box.

It computes no harmonic representative, no profile, no overlap integral and no
Gate-583 observable, and it makes no claim about `H^*` of the tube.
"""

from __future__ import annotations

import ast
import hashlib
import importlib.util
import itertools
import json
import os
import sys
from fractions import Fraction
from pathlib import Path
from typing import Any, Mapping, Sequence

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.dont_write_bytecode = True

import sympy as sp
from sympy.matrices.normalforms import smith_normal_form


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = Path(__file__).resolve()
NOTE = ROOT / "CHARGED_COHOMOLOGY_CENSUS_GATE_v94.md"
GATE607 = ROOT / "k3_realization_data" / "sc607_partial_e6_wilson"
MANIFEST607 = GATE607 / "manifest.json"
HASHES607 = GATE607 / "hashes.json"
ATLAS607 = GATE607 / "resolved_k3_atlas.json"
HELPER491 = ROOT / "scripts" / "sc491_k3_atlas_helpers.py"

NOTE608 = ROOT / "TERMINAL_K3_ATLAS_EVALUATOR_GATE_v94.md"
SCRIPT608 = ROOT / "scripts" / "608_terminal_k3_atlas_evaluator.py"
NOTE609 = ROOT / "PLUMBING_COLLAR_BENCHMARK_GATE_v94.md"
SCRIPT609 = ROOT / "scripts" / "609_plumbing_collar_benchmark.py"
NOTE616 = ROOT / "AMBIENT_FOOTPRINT_TUBULAR_EMBEDDING_GATE_v94.md"
SCRIPT616 = ROOT / "scripts" / "616_ambient_footprint_tubular_embedding.py"
NOTE620 = ROOT / "FIFTEEN_ARM_SOURCE_TO_AMBIENT_GATE_v94.md"
SCRIPT620 = ROOT / "scripts" / "620_fifteen_arm_source_to_ambient.py"
NOTE621 = ROOT / "CANONICAL_VOLUME_ON_TUBE_GATE_v94.md"
SCRIPT621 = ROOT / "scripts" / "621_canonical_volume_on_tube.py"
NOTE622 = ROOT / "CHARGED_COEFFICIENT_LINES_ON_TUBE_GATE_v94.md"
SCRIPT622 = ROOT / "scripts" / "622_charged_coefficient_lines_on_tube.py"

RETAINED_EXITS = {
    "608": (NOTE608, ("18/18 checks passed", "EXIT A")),
    "609": (NOTE609, ("39/39 PASS", "EXIT A -- ABSTRACT BENCHMARK", "sc609-f4b3ba672574799d07ba")),
    "616": (NOTE616, ("26/26 checks passed", "EXIT H", "sc616-73081716cdb30650e41d")),
    "620": (NOTE620, ("19/19 checks passed", "EXIT A -- EMBEDDED TUBULAR RADIUS", "sc620-1d6e0f3dfa2817853fd0")),
    "621": (NOTE621, ("16/16 checks passed", "EXIT A -- CANONICAL VOLUME PRODUCTIZED ON THE TUBE", "sc621-b38ebf8267504a021976")),
    "622": (NOTE622, ("19/19 checks passed", "EXIT A -- CHARGED LINES REALIZED ON THE TUBE", "sc622-01c00087c13b31d179cf")),
}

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
EDGE_LABELS = ("14", "15", "16", "53", "62")

# Gate-609 nodes: (component a, component b, coordinate on a, coordinate on b),
# zero-indexed, with None standing for the point at infinity.
NODES = (
    (0, 3, Fraction(0), Fraction(0)),
    (0, 4, Fraction(1), Fraction(0)),
    (0, 5, Fraction(-1), Fraction(0)),
    (4, 2, None, Fraction(0)),
    (5, 1, None, Fraction(0)),
)

BOX = 2
NAMED_BUNDLES = {
    "L_0": (0, 0, 0, 0, 0, 0),
    "L_1": (0, 1, 0, 0, 0, 0),
    "L_2": (0, 0, 1, 0, 0, 0),
    "L_1_dual": (0, -1, 0, 0, 0, 0),
    "L_2_dual": (0, 0, -1, 0, 0, 0),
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


# ---------------------------------------------------------------------------
# The nodal curve, derived
# ---------------------------------------------------------------------------


def dual_graph_facts() -> dict[str, Any]:
    edges = [(a, b) for a, b, _, _ in NODES]
    adjacency: dict[int, set[int]] = {index: set() for index in range(6)}
    for a, b in edges:
        adjacency[a].add(b)
        adjacency[b].add(a)
    seen: set[int] = set()
    components = 0
    for vertex in range(6):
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
    independent_cycles = len(edges) - 6 + components
    # Cross-check the edge set against the frozen intersection matrix.  The
    # Gate-609 node table lists each pair in its own order, so both sides are
    # normalized before comparison.
    node_edges = sorted(tuple(sorted(edge)) for edge in edges)
    matrix_edges = sorted(
        (a, b) for a in range(6) for b in range(a + 1, 6) if INTERSECTION[a, b] == 1
    )
    return {
        "vertices": 6,
        "edges": len(edges),
        "edge_labels": EDGE_LABELS,
        "components": components,
        "independent_cycles": independent_cycles,
        "is_tree": components == 1 and independent_cycles == 0,
        "edges_from_nodes": [list(edge) for edge in node_edges],
        "edges_from_intersection_matrix": [list(edge) for edge in matrix_edges],
        "node_and_matrix_edges_agree": node_edges == matrix_edges,
    }


def gluing_normalization() -> dict[str, Any]:
    """A tree admits a global normalization of the node gluing data.

    The evaluation matrix compares two branch values in one fibre, so it
    depends on the relative trivialization at each node.  On a tree these can
    all be scaled to 1 by rescaling the section space of each component along
    the unique path to a chosen root; there is no cycle to obstruct it.  This
    records that derivation instead of leaving it implicit, so the computed
    rank is independent of the gluing data.
    """

    edges = [tuple(sorted((a, b))) for a, b, _, _ in NODES]
    adjacency: dict[int, list[int]] = {index: [] for index in range(6)}
    for a, b in edges:
        adjacency[a].append(b)
        adjacency[b].append(a)
    root = 0
    parent: dict[int, int | None] = {root: None}
    order = [root]
    stack = [root]
    while stack:
        node = stack.pop()
        for neighbour in sorted(adjacency[node]):
            if neighbour in parent:
                continue
            parent[neighbour] = node
            order.append(neighbour)
            stack.append(neighbour)
    return {
        "root": CURVES[root],
        "spanning_tree_reaches_all_components": len(parent) == 6,
        "tree_edge_count_equals_vertices_minus_one": len(edges) == 5,
        "no_cycle_condition_to_satisfy": len(edges) == 6 - 1,
        "parent_map": {CURVES[child]: (CURVES[value] if value is not None else None) for child, value in sorted(parent.items())},
        "rank_independent_of_gluing": len(parent) == 6 and len(edges) == 5,
    }


def dualizing_multidegree() -> dict[str, Any]:
    """omega_E computed two independent ways, which must agree."""

    valence = [0] * 6
    for a, b, _, _ in NODES:
        valence[a] += 1
        valence[b] += 1
    from_nodes = tuple(-2 + valence[index] for index in range(6))
    ones = sp.Matrix(6, 1, [1] * 6)
    from_adjunction = tuple(int(value) for value in (INTERSECTION * ones))
    return {
        "component_valences": valence,
        "from_node_counts": from_nodes,
        "from_adjunction_Q_times_ones": from_adjunction,
        "agree": from_nodes == from_adjunction,
        "identity": "omega_E = O_E(E) since K_X is trivial; degree -2 + valence equals (Q*1)_i",
    }


def basis_evaluations(degree: int, coordinate: Fraction | None) -> list[Fraction]:
    """Values of x^k y^(degree-k), k=0..degree, at the given point."""

    if degree < 0:
        return []
    if coordinate is None:  # the point at infinity: take the leading coefficient
        return [Fraction(1) if k == degree else Fraction(0) for k in range(degree + 1)]
    return [coordinate**k for k in range(degree + 1)]


def cohomology(degrees: Sequence[int]) -> dict[str, Any]:
    offsets: dict[int, int] = {}
    position = 0
    for index in range(6):
        offsets[index] = position
        if degrees[index] >= 0:
            position += degrees[index] + 1
    columns = position

    rows: list[list[Fraction]] = []
    for a, b, za, zb in NODES:
        row = [Fraction(0)] * columns
        for component, coordinate, sign in ((a, za, 1), (b, zb, -1)):
            if degrees[component] < 0:
                continue
            for offset, value in enumerate(basis_evaluations(degrees[component], coordinate)):
                row[offsets[component] + offset] = sign * value
        rows.append(row)

    rank = int(sp.Matrix(rows).rank()) if columns else 0
    h0 = columns - rank
    h1 = (5 - rank) + sum(max(0, -degree - 1) for degree in degrees)
    chi = sum(degrees) + 1
    return {
        "degrees": tuple(int(value) for value in degrees),
        "columns": columns,
        "rank": rank,
        "h0": h0,
        "h1": h1,
        "chi": chi,
        "consistent": h0 - h1 == chi,
    }


def discriminant_class(degrees: Sequence[int], inverse: sp.Matrix) -> int:
    vector = sp.Matrix(6, 1, [int(value) for value in degrees])
    label = sp.Rational((inverse * vector)[1])
    return int((Fraction(int(label.p), int(label.q)) * 3) % 3)


# ---------------------------------------------------------------------------


def main() -> int:
    global JSON_MODE
    JSON_MODE = "--json" in sys.argv
    if not JSON_MODE:
        print("Gate 623 -- charged cohomology census on the exceptional configuration")
        print("=" * 78)

    consumed = (
        GATE607, HELPER491, NOTE608, SCRIPT608, NOTE609, SCRIPT609, NOTE616, SCRIPT616,
        NOTE620, SCRIPT620, NOTE621, SCRIPT621, NOTE622, SCRIPT622, NOTE, SCRIPT,
    )
    before = inventory(consumed)
    check("P", "all preregistered inputs exist", all(path.is_file() for path in consumed if path != GATE607) and GATE607.is_dir())
    note_text = NOTE.read_text(encoding="utf-8")
    check("P", "Gate 623 was preregistered before this evaluator", "Everything above this line was frozen before the certificate was created" in note_text and "scripts/623_charged_cohomology_census.py" in note_text)
    check("P", "the evaluator passes its static read-only guard", static_read_only_guard())

    manifest, hashes, atlas = load_json(MANIFEST607), load_json(HASHES607), load_json(ATLAS607)
    check("P", "all Gate-607 source and payload hashes verify", all(sha256(ROOT / rel) == expected for rel, expected in hashes["source_hashes"].items()) and all(sha256(GATE607 / rel) == expected for rel, expected in hashes["payload_hashes"].items()))
    retained = {gate: all(needle in path.read_text(encoding="utf-8") for needle in needles) for gate, (path, needles) in RETAINED_EXITS.items()}
    check("P", "gates 608-622 retain their registered exits and identifiers", all(retained.values()), "missing=" + ",".join(sorted(gate for gate, ok in retained.items() if not ok)))

    # ---- §3: the nodal curve, derived --------------------------------------
    graph = dual_graph_facts()
    check(
        "X",
        "the dual graph is derived to be a tree and agrees with the frozen intersection matrix",
        graph["is_tree"] and graph["node_and_matrix_edges_agree"],
        f"V=6, E={graph['edges']}, components={graph['components']}, cycles={graph['independent_cycles']}",
    )
    structure = cohomology((0, 0, 0, 0, 0, 0))
    check(
        "X",
        "the machinery derives h0(O_E)=1 and h1(O_E)=0, so p_a(E)=0 and the multidegree determines the bundle",
        structure["h0"] == 1 and structure["h1"] == 0 and structure["consistent"],
        f"h0={structure['h0']}, h1={structure['h1']}, chi={structure['chi']}",
    )

    normalization = gluing_normalization()
    check(
        "X",
        "the tree admits a global gluing normalization, so the computed rank does not depend on the node gluing data",
        normalization["rank_independent_of_gluing"],
        f"root={normalization['root']}, edges=5=6-1, no cycle condition",
    )
    dualizing = dualizing_multidegree()
    check(
        "X",
        "the dualizing multidegree agrees computed from node valences and from adjunction",
        dualizing["agree"],
        f"omega_E={dualizing['from_node_counts']} from valences {dualizing['component_valences']}, and from Q*1",
    )

    inverse = (-INTERSECTION).inv()
    invariants = [int(smith_normal_form(sp.Matrix(-INTERSECTION))[index, index]) for index in range(6)]
    check("X", "the discriminant group is Z/3, matching Gate 622", invariants == [1, 1, 1, 1, 1, 3])

    # ---- §4/§5: the census -------------------------------------------------
    named_rows: dict[str, dict[str, Any]] = {}
    for name, degrees in NAMED_BUNDLES.items():
        row = cohomology(degrees)
        row["discriminant_class"] = discriminant_class(degrees, inverse)
        named_rows[name] = row
    named_ok = all(row["consistent"] for row in named_rows.values())

    census: dict[int, dict[str, Any]] = {
        cls: {"realized_h0_h1": set(), "h1_nonzero_degrees": [], "rows": 0} for cls in (0, 1, 2)
    }
    # How far, in L1 on the degree vector, one must move from each named bundle
    # to reach a same-class representative that actually carries h^1.
    nearest: dict[str, tuple[int, tuple[int, ...], int] | None] = {name: None for name in NAMED_BUNDLES}
    named_class = {name: discriminant_class(degrees, inverse) for name, degrees in NAMED_BUNDLES.items()}
    omega = dualizing["from_adjunction_Q_times_ones"]
    serre_failures: list[dict[str, Any]] = []
    inconsistent: list[tuple[int, ...]] = []
    total_rows = 0
    for degrees in itertools.product(range(-BOX, BOX + 1), repeat=6):
        row = cohomology(degrees)
        total_rows += 1
        if not row["consistent"]:
            inconsistent.append(row["degrees"])
            continue
        # Serre duality on E: h^1(L) = h^0(omega_E - L).  This is a genuinely
        # independent run of the machinery on a different multidegree, unlike
        # h^0-h^1=chi, which is algebraically automatic for any rank.
        dual_degrees = tuple(omega[index] - degrees[index] for index in range(6))
        dual_row = cohomology(dual_degrees)
        if dual_row["h0"] != row["h1"]:
            serre_failures.append({"degrees": list(row["degrees"]), "h1": row["h1"], "dual_degrees": list(dual_degrees), "dual_h0": dual_row["h0"]})
        cls = discriminant_class(degrees, inverse)
        bucket = census[cls]
        bucket["rows"] += 1
        bucket["realized_h0_h1"].add((row["h0"], row["h1"]))
        if row["h1"] != 0:
            bucket["h1_nonzero_degrees"].append((sum(degrees), row["degrees"], row["h1"]))
            for name, base in NAMED_BUNDLES.items():
                if named_class[name] != cls:
                    continue
                distance = sum(abs(row["degrees"][index] - base[index]) for index in range(6))
                current = nearest[name]
                if current is None or (distance, row["degrees"]) < (current[0], current[1]):
                    nearest[name] = (distance, row["degrees"], row["h1"])

    census_payload: dict[str, Any] = {}
    for cls in (0, 1, 2):
        bucket = census[cls]
        nonzero = sorted(bucket["h1_nonzero_degrees"])
        census_payload[str(cls)] = {
            "rows": bucket["rows"],
            "realized_h0_h1_pairs": sorted(bucket["realized_h0_h1"]),
            "has_h1_nonzero_representative": bool(nonzero),
            "minimal_total_degree_with_h1_nonzero": nonzero[0][0] if nonzero else None,
            "example_h1_nonzero_degree_vector": list(nonzero[0][1]) if nonzero else None,
            "maximal_total_degree_with_h1_nonzero": nonzero[-1][0] if nonzero else None,
            "example_h1_value": nonzero[0][2] if nonzero else None,
            "count_h1_nonzero": len(nonzero),
        }
    nearest_payload = {
        name: (
            None
            if value is None
            else {
                "l1_distance_in_degree_vector": value[0],
                "degree_vector": list(value[1]),
                "h1": value[2],
                "discriminant_class": named_class[name],
            }
        )
        for name, value in nearest.items()
    }

    check(
        "H0",
        "every census row satisfies h0 - h1 = chi (algebraically automatic here, so bookkeeping only)",
        not inconsistent and total_rows == (2 * BOX + 1) ** 6,
        f"rows={total_rows}, violations={len(inconsistent)}; this identity cannot fail and is not evidence",
    )
    check(
        "X",
        "Serre duality h1(L) = h0(omega_E - L) holds on every census row -- the genuinely independent check",
        not serre_failures,
        f"rows={total_rows}, violations={len(serre_failures)}" + (f", first={serre_failures[0]}" if serre_failures else ""),
    )
    check(
        "H0",
        "the Gate-622 bundles and their duals are evaluated and consistent",
        named_ok and len(named_rows) == 5,
        ", ".join(f"{name}:(h0={row['h0']},h1={row['h1']})" for name, row in named_rows.items()),
    )
    check(
        "H0",
        "the census covers all three discriminant classes with the box declared",
        set(census_payload) == {"0", "1", "2"} and all(value["rows"] > 0 for value in census_payload.values()),
        f"box=|d_i|<={BOX} (declared bound, not exhaustive over Z^6)",
    )
    check(
        "H0",
        "the nearest same-class representative carrying h1 is located for every named bundle",
        all(value is not None for value in nearest_payload.values()),
        ", ".join(f"{name}:L1={value['l1_distance_in_degree_vector']}" for name, value in nearest_payload.items() if value),
    )

    # ---- §6: second order --------------------------------------------------
    ones = sp.Matrix(6, 1, [1] * 6)
    q_one = [int(value) for value in (INTERSECTION * ones)]
    conormal = tuple(-value for value in q_one)
    second_order: dict[str, Any] = {}
    for name, degrees in NAMED_BUNDLES.items():
        twisted = tuple(degrees[index] + conormal[index] for index in range(6))
        first = cohomology(degrees)
        twist = cohomology(twisted)
        second_order[name] = {
            "first_order": {"h0": first["h0"], "h1": first["h1"], "chi": first["chi"]},
            "conormal_twist_degrees": list(twisted),
            "twist_term": {"h0": twist["h0"], "h1": twist["h1"], "chi": twist["chi"]},
            "chi_on_2E_exact": first["chi"] + twist["chi"],
            "h0_on_2E_upper_bound": first["h0"] + twist["h0"],
            "h1_on_2E_upper_bound": first["h1"] + twist["h1"],
        }
    check(
        "S2",
        "the conormal twist is computed from Q times the all-ones vector, giving exact second-order Euler characteristics",
        conormal == (-1, 1, 1, 1, 0, 0) and all(row["twist_term"] is not None for row in second_order.values()),
        f"Q*1={tuple(q_one)}, O_E(-E) multidegree={conormal}",
    )

    payload = {
        "gate": 623,
        "question": "h^0 and h^1 of the charged coefficient lines on the exceptional configuration, and their variation across discriminant-class representatives",
        "inputs": {
            "gate607_common_id": manifest["common_id"],
            "retained_exits": {gate: bool(value) for gate, value in retained.items()},
        },
        "marking": MARKING,
        "dual_graph": graph,
        "node_coordinates": [
            {"edge": EDGE_LABELS[index], "components": (CURVES[a], CURVES[b]), "coordinate_on_first": str(za) if za is not None else "infinity", "coordinate_on_second": str(zb) if zb is not None else "infinity"}
            for index, (a, b, za, zb) in enumerate(NODES)
        ],
        "structure_sheaf": structure,
        "gluing_normalization": normalization,
        "dualizing_sheaf": dualizing,
        "serre_duality_violations": serre_failures,
        "smith_invariants": invariants,
        "named_bundles": named_rows,
        "census": census_payload,
        "nearest_h1_carrying_representative": nearest_payload,
        "census_box": {"bound": BOX, "rows": total_rows, "declared_not_exhaustive": True},
        "second_order": {"conormal_multidegree": list(conormal), "per_bundle": second_order},
        "limitation": "This is H^*(E, L|_E), the first term of the formal neighbourhood.  H^*(tube, L) is NOT computed here, and a vanishing h^1 on E is a statement about E only.",
        "readiness": {
            "harmonic_representative": False,
            "hermitian_bundle_metric": False,
            "hym_connection": False,
            "k3_yau_metric": False,
            "aps_operator": False,
            "charged_profile": False,
            "overlap_integral": False,
            "gate583_observable": False,
        },
        "proof_arithmetic": "exact rational linear algebra and exact integer lattice arithmetic; no sampling and no floating-point decision",
    }
    encoded = canonical_bytes(payload)
    round_trip = canonical_bytes(json.loads(encoded.decode("ascii"))) == encoded
    payload_hash = hashlib.sha256(encoded).hexdigest()
    common_id = f"sc623-{payload_hash[:20]}"
    check("S", "the canonical payload round-trips byte-stably", round_trip)

    after = inventory(consumed)
    check("P", "all consumed inputs are byte-for-byte unchanged", before == after)

    failures = [item for item in CHECKS if not item[2]]
    provenance_failure = any(tier == "P" and not ok for tier, _, ok, _ in CHECKS)
    exact_failure = any(tier == "X" and not ok for tier, _, ok, _ in CHECKS) or bool(inconsistent)
    if provenance_failure:
        exit_name, code = "EXIT P -- PROVENANCE/SCOPE FAILURE", 2
    elif exact_failure:
        exit_name, code = "EXIT C -- EXACT COHOMOLOGY FAILURE", 3
    elif not failures:
        exit_name, code = "EXIT A -- CENSUS COMPLETE", 0
    else:
        exit_name, code = "EXIT H -- CENSUS HARD STOP", 1

    summary = {
        "checks_passed": len(CHECKS) - len(failures),
        "checks_total": len(CHECKS),
        "exit": exit_name,
        "census_rows": total_rows,
        "named_bundle_cohomology": {name: [row["h0"], row["h1"]] for name, row in named_rows.items()},
        "common_id": common_id,
        "payload_sha256": payload_hash,
        "serialized_bytes": len(encoded),
    }
    if JSON_MODE:
        print(json.dumps({"summary": summary, "checks": [{"tier": t, "name": n, "ok": o, "detail": d} for t, n, o, d in CHECKS], "payload": payload}, sort_keys=True, separators=(",", ":")))
    else:
        print("-" * 78)
        for name, row in named_rows.items():
            print(f"    {name:<10} d={row['degrees']}  h0={row['h0']}  h1={row['h1']}  chi={row['chi']}  class={row['discriminant_class']}")
        print("-" * 78)
        for cls in ("0", "1", "2"):
            entry = census_payload[cls]
            print(f"    class {cls}: rows={entry['rows']}, h1!=0 count={entry['count_h1_nonzero']}, total-degree range with h1!=0 = [{entry['minimal_total_degree_with_h1_nonzero']}, {entry['maximal_total_degree_with_h1_nonzero']}]")
        print("-" * 78)
        for name, value in nearest_payload.items():
            if value:
                print(f"    nearest h1-carrying rep of {name:<10} L1={value['l1_distance_in_degree_vector']}  d={tuple(value['degree_vector'])}  h1={value['h1']}")
        print("-" * 78)
        print(f"{summary['checks_passed']}/{summary['checks_total']} checks passed")
        print(exit_name)
        print(f"CENSUS_ROWS={total_rows}  (box |d_i|<={BOX}, declared bound)")
        print(f"COMMON_ID={common_id}")
        print(f"PAYLOAD_SHA256={payload_hash}")
        print(f"SERIALIZED_BYTES={len(encoded)}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
