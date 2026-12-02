#!/usr/bin/env python3
"""Gate 607: one fixed resolved K3 and its partial-E6 Wilson complement.

The executable part is exact algebraic/topological data.  It regenerates the
crepant blow-up tree, derives sibling overlap maps, verifies their cocycles and
the crepant residue Jacobian, fixes one ample class, and serializes the E6
plumbing, Wilson complement, and three divisor lines.  The unique Yau/HYM
objects are specified but deliberately not replaced by zero-filled arrays.
"""

from __future__ import annotations

import hashlib
import io
import itertools
import json
import platform
import sys
import zipfile
import zlib
from pathlib import Path
from typing import Any, Iterable

import numpy as np
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form


ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

from sc491_k3_atlas_helpers import (  # noqa: E402
    ALPHA_TO_PUBLISHED,
    e8_resolution_incidence,
    gate467_e6_cartan,
    highest_root_and_wall_data,
    published_curve_matrix,
    published_e8_cartan,
    standard_k3_lattice_gram,
    verify_crepant_blowup_tree,
    weierstrass_discriminant_data,
)


NOTE = ROOT / "PARTIAL_E6_K3_WILSON_CONSTRUCTION_GATE_v94.md"
SOURCE_ORBIFOLD = ROOT / "ORBIFOLD_ROOT_DIVISOR_RIGIDITY_CALCULATION_v94.md"
SOURCE_COMPARISON = ROOT / "FIXED_WEIERSTRASS_MARKED_PERIOD_COMPARISON_GATE_v94.md"
SOURCE_TRANSMISSION = ROOT / "interface_work" / "proof_round6" / "descent_kernel_integration.md"
SOURCE_TOPOLOGY = ROOT / "CANONICAL_ORBIFOLD_COMPRESSION_GATE_v94.md"
SOURCE_BOUNDARY = ROOT / "I3_BOUNDARY_CHARACTER_GLUE_v94.md"
SOURCE_GATE491 = ROOT / "GLOBAL_K3_ATLAS_METRIC_REALIZATION_GATE_v94.md"
OUTPUT = ROOT / "k3_realization_data" / "sc607_partial_e6_wilson"

ARTIFACTS = (
    "manifest.json",
    "resolved_k3_atlas.json",
    "transition_cocycle_certificate.json",
    "partial_e6_wilson_topology.json",
    "coefficient_lines.json",
    "metric_connection_specification.json",
    "numerical_realization_status.npz",
    "hashes.json",
)

CHECKS: list[tuple[str, str, bool, str]] = []
SOURCED_ASSERTIONS: list[tuple[str, str]] = []
MUTATED_PATHS: set[Path] = set()


def check(tier: str, name: str, condition: Any, detail: str = "") -> bool:
    ok = bool(condition)
    CHECKS.append((tier, name, ok, detail))
    print(f"[{'PASS' if ok else 'FAIL'}] {tier}: {name}" + (f" -- {detail}" if detail else ""))
    return ok


def sourced(name: str, source: str) -> None:
    SOURCED_ASSERTIONS.append((name, source))
    print(f"[SOURCED] {name} -- {source}")


def canonical_json_bytes(payload: Any) -> bytes:
    return (json.dumps(payload, sort_keys=True, indent=2, ensure_ascii=False) + "\n").encode("utf-8")


def register_output_path(path: Path) -> None:
    resolved = path.resolve()
    if resolved.parent != OUTPUT.resolve():
        raise ValueError(f"Gate 607 write escaped its registered output directory: {resolved}")
    MUTATED_PATHS.add(resolved)


def write_json(path: Path, payload: Any) -> None:
    register_output_path(path)
    path.write_bytes(canonical_json_bytes(payload))


def npy_bytes(value: Any) -> bytes:
    stream = io.BytesIO()
    np.lib.format.write_array(stream, np.asarray(value), allow_pickle=False)
    return stream.getvalue()


def deterministic_npz_bytes(payload: dict[str, Any]) -> bytes:
    stream = io.BytesIO()
    with zipfile.ZipFile(stream, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as archive:
        for key in sorted(payload):
            info = zipfile.ZipInfo(f"{key}.npy", date_time=(1980, 1, 1, 0, 0, 0))
            info.compress_type = zipfile.ZIP_DEFLATED
            info.external_attr = 0o600 << 16
            archive.writestr(info, npy_bytes(payload[key]))
    return stream.getvalue()


def write_npz(path: Path, payload: dict[str, Any]) -> None:
    register_output_path(path)
    path.write_bytes(deterministic_npz_bytes(payload))


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def matrix_strings(matrix: sp.MatrixBase) -> list[list[str]]:
    return [[str(sp.factor(matrix[i, j])) for j in range(matrix.cols)] for i in range(matrix.rows)]


def vector_ints(vector: sp.MatrixBase) -> list[int]:
    return [int(value) for value in vector]


def simplify_expr(expr: sp.Expr) -> sp.Expr:
    return sp.factor(sp.cancel(sp.together(expr)))


def record_coordinates(record: Any) -> tuple[tuple[sp.Symbol, ...], tuple[sp.Symbol, ...]]:
    parent = tuple(record.substitution.keys())
    children = set()
    for value in record.substitution.values():
        children.update(value.free_symbols)
    return parent, tuple(sorted(children, key=str))


def inverse_chart_map(record: Any) -> tuple[tuple[sp.Symbol, ...], dict[sp.Symbol, sp.Expr]]:
    """Return child coordinates as rational functions of common-parent coordinates."""

    parent, children = record_coordinates(record)
    inverse: dict[sp.Symbol, sp.Expr] = {}
    remaining: list[sp.Symbol] = []
    for child in children:
        if child in record.substitution and simplify_expr(record.substitution[child] - child) == 0:
            inverse[child] = child
        else:
            remaining.append(child)
    equations = [sp.expand(parent_var - record.substitution[parent_var]) for parent_var in parent]
    if remaining:
        solutions = sp.solve(equations, remaining, dict=True, simplify=False, check=False)
        if len(solutions) != 1:
            raise ArithmeticError(f"{record.label}: chart inverse is not unique: {solutions}")
        for child in remaining:
            if child not in solutions[0]:
                raise ArithmeticError(f"{record.label}: inverse does not solve for {child}")
            inverse[child] = simplify_expr(solutions[0][child])
    if set(inverse) != set(children):
        raise ArithmeticError(f"{record.label}: incomplete inverse")
    return children, inverse


def transition_map(source: Any, target: Any) -> dict[sp.Symbol, sp.Expr]:
    """Map target coordinates to rational functions of source coordinates."""

    _, target_inverse = inverse_chart_map(target)
    return {
        coord: simplify_expr(expr.subs(source.substitution, simultaneous=True))
        for coord, expr in target_inverse.items()
    }


def compose_coordinate_map(
    first: dict[sp.Symbol, sp.Expr], second: dict[sp.Symbol, sp.Expr]
) -> dict[sp.Symbol, sp.Expr]:
    """Compose source->middle ``first`` with middle->target ``second``."""

    return {
        target: simplify_expr(expr.subs(first, simultaneous=True))
        for target, expr in second.items()
    }


def zero_map_residual(mapping: dict[sp.Symbol, sp.Expr]) -> bool:
    return all(simplify_expr(expr - coord) == 0 for coord, expr in mapping.items())


def crepant_jacobian(record: Any) -> tuple[bool, tuple[str, ...], str]:
    parent, children = record_coordinates(record)
    for order in itertools.permutations(children):
        jacobian = sp.Matrix(
            [[sp.diff(record.substitution[p], q) for q in order] for p in parent]
        )
        ratio = simplify_expr(jacobian.det() / record.exceptional**record.exceptional_multiplicity)
        if ratio in (sp.Integer(1), sp.Integer(-1)):
            return True, tuple(str(q) for q in order), str(ratio)
    return False, tuple(str(q) for q in children), "no unit ratio"


def serialize_record(record: Any) -> dict[str, Any]:
    parent, children = record_coordinates(record)
    jac_ok, jac_order, jac_sign = crepant_jacobian(record)
    return {
        "label": record.label,
        "parent_equation": str(record.parent),
        "child_equation": str(record.child),
        "parent_coordinates": [str(value) for value in parent],
        "child_coordinates": [str(value) for value in children],
        "substitution": {str(key): str(value) for key, value in record.substitution.items()},
        "exceptional_parameter": str(record.exceptional),
        "exceptional_multiplicity": int(record.exceptional_multiplicity),
        "strict_transform_identity": bool(record.identity_holds),
        "crepant_jacobian_identity": jac_ok,
        "crepant_child_orientation": list(jac_order),
        "crepant_jacobian_sign": jac_sign,
    }


def signature_exact(matrix: sp.MatrixBase) -> tuple[int, int, int]:
    eigenvalues = matrix.eigenvals()
    positive = negative = zero = 0
    for value, multiplicity in eigenvalues.items():
        numeric = float(sp.N(value, 50))
        if numeric > 1e-12:
            positive += int(multiplicity)
        elif numeric < -1e-12:
            negative += int(multiplicity)
        else:
            zero += int(multiplicity)
    return positive, negative, zero


def discriminant_order(cartan: sp.MatrixBase, covector: sp.MatrixBase) -> int:
    """Order of a weight/covector in coker(cartan)."""

    coordinates = cartan.inv() * covector
    return int(sp.ilcm(*[sp.denom(value) for value in coordinates]))


def block_diag(*blocks: sp.MatrixBase) -> sp.Matrix:
    return sp.diag(*blocks)


def prepare_output() -> None:
    OUTPUT.mkdir(parents=True, exist_ok=True)
    for child in OUTPUT.iterdir():
        if child.is_file() and child.name in ARTIFACTS:
            register_output_path(child)
            child.unlink()


def main() -> int:
    print("Gate 607 -- fixed partial-E6 K3 / Wilson-complement construction")
    print("=" * 78)

    check("P", "preregistered note exists", NOTE.is_file())
    note_text = NOTE.read_text(encoding="utf-8")
    check("P", "registration names this script", "scripts/607_partial_e6_k3_wilson_construction.py" in note_text)
    check("P", "artifact scope is registered", "k3_realization_data/sc607_partial_e6_wilson/" in note_text)
    check("P", "fixed-Weierstrass incompatibility guard is registered", "Gate 501" in note_text and "Script-500" in note_text)
    check("P", "required source files exist", all(path.is_file() for path in (SOURCE_ORBIFOLD, SOURCE_COMPARISON, SOURCE_TRANSMISSION, SOURCE_TOPOLOGY, SOURCE_BOUNDARY, SOURCE_GATE491)))

    print("\nW. Compact Weierstrass model")
    census = weierstrass_discriminant_data()
    check("W", "residual discriminant has degree 14 and is square-free", census["residual_degree"] == 14 and census["residual_square_free"])
    check("W", "fibre census is II* plus fourteen I1", census["ii_star_count"] == 1 and census["i1_count"] == 14 and tuple(census["ii_star_valuations"]) == (4, 5, 10))
    check("W", "elliptic surface has Euler number 24", census["euler_number"] == 24)
    check("W", "canonical bundle degree is zero", census["canonical_bundle_degree"] == 0)

    t, u, x, y, xp, yp = sp.symbols("t u x y xp yp")
    finite = y**2 - x**3 - t**4 * x - t**7 - 1
    infinity = yp**2 - xp**3 - u**4 * xp - u**5 * (1 + u**7)
    overlap_residual = simplify_expr(
        infinity.subs({u: 1 / t, xp: x / t**4, yp: y / t**6}, simultaneous=True)
        - finite / t**12
    )
    check("W", "two Weierstrass base charts agree exactly", overlap_residual == 0)

    Z, X, Y, Xp, Yp = sp.symbols("Z X Y Xp Yp")
    scroll_t = [Z * t**power for power in range(7, -1, -1)]
    scroll_t += [X * t**power for power in range(3, -1, -1)]
    scroll_t += [Y * t, Y]
    scroll_u = [Z * u**power for power in range(0, 8)]
    scroll_u += [Xp * u**power for power in range(0, 4)]
    scroll_u += [Yp, Yp * u]
    converted = [
        simplify_expr(value.subs({t: 1 / u, X: Xp / u**4, Y: Yp / u**6}, simultaneous=True) * u**7)
        for value in scroll_t
    ]
    check("W", "P13 scroll embedding agrees by the common u^7 factor", all(simplify_expr(a - b) == 0 for a, b in zip(converted, scroll_u)))
    section_x, section_z, f_base, g_base = sp.symbols("section_x section_z f_base g_base")
    section_equation = section_z - section_x**3 - f_base * section_x * section_z**2 - g_base * section_z**3
    zero_section_smooth = sp.diff(section_equation, section_z).subs({section_x: 0, section_z: 0}) == 1
    check("W", "projective fibre chart covers a smooth zero section", zero_section_smooth)

    print("\nR. Exact crepant-resolution atlas")
    resolution = verify_crepant_blowup_tree()
    base_records = list(resolution["strict_transform_checks"])
    final_records = [chart for item in resolution["final_a1_resolutions"] for chart in item["charts"]]
    records = base_records + final_records
    check("R", "exact resolution has 24 affine strict-transform charts", len(records) == 24)
    check("R", "all strict-transform identities hold", all(record.identity_holds for record in records))
    jacobian_results = [crepant_jacobian(record)[0] for record in records]
    check("R", "all 24 residue/Jacobian crepancy identities hold", all(jacobian_results))
    check("R", "A1 and D4 residual singularities are exact", resolution["first_residual_singularity"]["verified"] and resolution["second_residual_singularity"]["verified"])
    check("R", "all final A1 exceptional charts are smooth", resolution["all_final_a1_charts_smooth"])
    check("R", "resolution creates eight exceptional components", resolution["exceptional_component_count"] == 8)

    groups: dict[str, list[Any]] = {}
    for record in base_records:
        groups.setdefault(record.label.split(":", 1)[0], []).append(record)
    for final in resolution["final_a1_resolutions"]:
        groups[final["label"]] = list(final["charts"])
    check("R", "eight point blow-ups each have three charts", set(groups) == {"B1", "B2", "B3", "B4A", "B4D", "Bu", "Bd", "Bv"} and all(len(value) == 3 for value in groups.values()))

    # Turn the local records into an actual iterated-atlas presentation.  A
    # chart that is blown up later remains in the final cover with the later
    # centre(s) deleted; the new child charts cover the missing preimage.
    record_by_label = {record.label: record for record in records}
    parent_chart = {
        "B1": "F0@base_Us",
        "B2": "B1:t",
        "B3": "B2:x1",
        "B4A": "B3:x1",
        "B4D": "B3:v",
        "Bu": "B4D:v",
        "Bd": "B4D:v",
        "Bv": "B4D:u",
    }
    centre_in_parent = {
        "B1": {"base_Us_u": "0", "base_Us_xp": "0", "base_Us_yp": "0"},
        "B2": {"t": "0", "x1": "0", "y1": "0"},
        "B3": {"x1": "0", "v": "0", "y2": "0"},
        "B4A": {"x1": "0", "w": "0", "y3a": "0"},
        "B4D": {"v": "0", "u": "0", "y3v": "0"},
        "Bu": {"v": "0", "ad": "0", "bd": "0"},
        "Bd": {"v": "0", "ad": "-1", "bd": "0"},
        "Bv": {"u": "0", "au": "0", "bu": "0"},
    }
    domain_exclusions: dict[str, list[dict[str, str]]] = {
        "B1:t": [{"t": "0", "x1": "0", "y1": "0"}],
        "B2:x1": [{"x1": "0", "v": "0", "y2": "0"}],
        "B3:x1": [{"x1": "0", "w": "0", "y3a": "0"}],
        "B3:v": [{"v": "0", "u": "0", "y3v": "0"}],
        "B4D:v": [
            {"v": "0", "ad": "0", "bd": "0"},
            {"v": "0", "ad": "-1", "bd": "0"},
        ],
        "B4D:u": [
            {"u": "0", "au": "0", "bu": "0"},
            {"u": "0", "au": "-1", "bu": "0", "note": "same global point as Bd"},
        ],
    }
    group_order = ("B1", "B2", "B3", "B4A", "B4D", "Bu", "Bd", "Bv")
    root_symbols = tuple(resolution["local_symbols"])
    root_equation = resolution["local_equation"]
    identity_root_map = {symbol: symbol for symbol in root_symbols}
    root_maps: dict[str, dict[sp.Symbol, sp.Expr]] = {}
    root_factors: dict[str, sp.Expr] = {}
    atlas_chart_metadata: dict[str, dict[str, Any]] = {}

    def symbol_named(symbols: Iterable[sp.Symbol], name: str) -> sp.Symbol:
        matches = [symbol for symbol in symbols if str(symbol) == name]
        if len(matches) != 1:
            raise ArithmeticError(f"expected one symbol {name}, found {matches}")
        return matches[0]

    for group_name in group_order:
        parent_id = parent_chart[group_name]
        parent_root = identity_root_map if parent_id == "F0@base_Us" else root_maps[parent_id]
        for record in groups[group_name]:
            if group_name in {"Bu", "Bd", "Bv"}:
                translated_keys = tuple(record.substitution.keys())
                translated_e = symbol_named(translated_keys, f"{group_name}_e")
                translated_c = symbol_named(translated_keys, f"{group_name}_c")
                translated_b = symbol_named(translated_keys, f"{group_name}_b")
                parent_coords = record_coordinates(record_by_label[parent_id])[1]
                if group_name in {"Bu", "Bd"}:
                    p_exceptional = symbol_named(parent_coords, "v")
                    p_branch = symbol_named(parent_coords, "ad")
                    p_y = symbol_named(parent_coords, "bd")
                    branch_value = 0 if group_name == "Bu" else -1
                else:
                    p_exceptional = symbol_named(parent_coords, "u")
                    p_branch = symbol_named(parent_coords, "au")
                    p_y = symbol_named(parent_coords, "bu")
                    branch_value = 0
                effective_substitution = {
                    p_exceptional: record.substitution[translated_e],
                    p_branch: record.substitution[translated_c] + branch_value,
                    p_y: record.substitution[translated_b],
                }
                translation = {
                    str(p_exceptional): str(translated_e),
                    str(p_branch): f"{translated_c}+({branch_value})",
                    str(p_y): str(translated_b),
                }
            else:
                effective_substitution = dict(record.substitution)
                translation = None
            composed = {
                root: simplify_expr(expr.subs(effective_substitution, simultaneous=True))
                for root, expr in parent_root.items()
            }
            pulled_root = sp.expand(root_equation.subs(composed, simultaneous=True))
            parent_factor = sp.Integer(1) if parent_id == "F0@base_Us" else root_factors[parent_id]
            expected_factor = simplify_expr(
                parent_factor.subs(effective_substitution, simultaneous=True)
                * record.exceptional**record.exceptional_multiplicity
            )
            root_identity = sp.expand(pulled_root - expected_factor * record.child) == 0
            if not root_identity:
                raise ArithmeticError(f"{record.label}: composed map to F0 failed")
            root_maps[record.label] = composed
            root_factors[record.label] = expected_factor
            _, child_coords = record_coordinates(record)
            atlas_chart_metadata[record.label] = {
                "stage": group_order.index(group_name) + 1,
                "blowup_group": group_name,
                "parent_chart_id": parent_id,
                "centre_in_parent": centre_in_parent[group_name],
                "translation_before_blowup": translation,
                "coordinate_scope": {str(coord): f"{record.label}::{coord}" for coord in child_coords},
                "retained_domain_excludes": domain_exclusions.get(record.label, []),
                "map_to_central_F0": {str(key): str(value) for key, value in composed.items()},
                "central_F0_pullback_factor": str(expected_factor),
                "central_F0_pullback_identity": root_identity,
            }
    check("R", "all 24 charts have parent/centre/scoped-coordinate DAG data", len(atlas_chart_metadata) == 24 and all(value["parent_chart_id"] for value in atlas_chart_metadata.values()))
    check("R", "all 24 chart maps compose exactly to the central F0 equation", all(value["central_F0_pullback_identity"] for value in atlas_chart_metadata.values()))

    transition_payload: dict[str, Any] = {"groups": {}}
    inverse_count = 0
    cocycle_count = 0
    all_inverse = True
    all_cocycle = True
    for group_name, group_records in groups.items():
        directed: dict[tuple[int, int], dict[sp.Symbol, sp.Expr]] = {}
        serialized_maps: list[dict[str, Any]] = []
        for i, source in enumerate(group_records):
            for j, target in enumerate(group_records):
                if i == j:
                    continue
                mapping = transition_map(source, target)
                directed[(i, j)] = mapping
                denominators = sorted({str(sp.factor(sp.denom(expr))) for expr in mapping.values() if sp.denom(expr) != 1})
                serialized_maps.append({
                    "source": source.label,
                    "target": target.label,
                    "map": {str(key): str(value) for key, value in mapping.items()},
                    "overlap_nonzero_denominators": denominators,
                })
        for i, j in itertools.combinations(range(3), 2):
            composite = compose_coordinate_map(directed[(i, j)], directed[(j, i)])
            ok = zero_map_residual(composite)
            all_inverse = all_inverse and ok
            inverse_count += 1
        for i, j, k in itertools.permutations(range(3), 3):
            via = compose_coordinate_map(directed[(i, j)], directed[(j, k)])
            direct = directed[(i, k)]
            ok = set(via) == set(direct) and all(simplify_expr(via[key] - direct[key]) == 0 for key in direct)
            all_cocycle = all_cocycle and ok
            cocycle_count += 1
        transition_payload["groups"][group_name] = {
            "charts": [record.label for record in group_records],
            "directed_transition_maps": serialized_maps,
        }
    transition_payload["inverse_checks"] = inverse_count
    transition_payload["triple_cocycle_checks"] = cocycle_count
    transition_payload["all_inverse_checks_hold"] = all_inverse
    transition_payload["all_triple_cocycles_hold"] = all_cocycle
    check("R", "24 pairwise inverse overlap checks hold", inverse_count == 24 and all_inverse)
    check("R", "48 ordered triple-cocycle checks hold", cocycle_count == 48 and all_cocycle)

    print("\nI. Incidence and chamber")
    cartan8 = published_e8_cartan()
    k3_e8 = -cartan8
    curve_matrix = published_curve_matrix()
    derived_cartan = curve_matrix * curve_matrix.T / 4
    derived_edges = []
    for i in range(8):
        for j in range(i + 1, 8):
            if k3_e8[i, j] == 1:
                derived_edges.append((f"C{i + 1}", f"C{j + 1}"))
    expected_edges = {
        tuple(sorted(edge))
        for edge in (("C1", "C4"), ("C1", "C5"), ("C5", "C3"), ("C1", "C6"), ("C6", "C2"), ("C2", "C8"), ("C8", "C7"))
    }
    check("I", "E8 intersection form is derived from published curve vectors", derived_cartan == cartan8 and cartan8.det() == 1)
    check("I", "derived E8 edge set matches the resolution marking", {tuple(sorted(edge)) for edge in derived_edges} == expected_edges)
    check("I", "all eight exceptional curves have square -2", all(k3_e8[i, i] == -2 for i in range(8)))
    e6 = gate467_e6_cartan()
    check("I", "contracted six-curve subgraph is finite E6", e6.det() == 3 and signature_exact(e6) == (6, 0, 0))

    wall = highest_root_and_wall_data()
    h0_pairings = tuple(int(value) for value in wall["H0_component_pairings"])
    eta_pairings = tuple(int(value) for value in wall["eta_pairings_C1_to_C8"])
    l_pairings = tuple(9 * left + right for left, right in zip(h0_pairings, eta_pairings))
    l_square = 81 * int(wall["H0_square"]) + int(wall["eta_square"])
    check("I", "chosen epsilon=1/9 lies in the sharp ample interval", sp.Rational(0) < sp.Rational(1, 9) < sp.Rational(1, 8))
    check("I", "L=9H0+eta has square 10452", l_square == 10452)
    check("I", "L has positive curve degrees (1^6,9,1)", l_pairings == (1, 1, 1, 1, 1, 1, 9, 1))

    print("\nT. Plumbing and Wilson-complement topology")
    e6_snf = smith_normal_form(e6, domain=sp.ZZ)
    snf_diag = tuple(abs(int(e6_snf[i, i])) for i in range(6))
    chi_p = 2 * 6 - 5
    sigma_p = -6
    chi_w = 24 - chi_p
    sigma_w = -16 - sigma_p
    u_block = sp.Matrix([[0, 1], [1, 0]])
    a2 = sp.Matrix([[2, -1], [-1, 2]])
    k3_gram = standard_k3_lattice_gram()
    e6_embedding = sp.zeros(22, 6)
    for alpha_index, published_index in enumerate(ALPHA_TO_PUBLISHED):
        e6_embedding[6 + published_index, alpha_index] = 1
    # Derive the integral A2(-1) complement inside the first E8(-1) block.
    e8_e6 = sp.zeros(8, 6)
    for alpha_index, published_index in enumerate(ALPHA_TO_PUBLISHED):
        e8_e6[published_index, alpha_index] = 1
    rational_null = (e8_e6.T * (-cartan8)).nullspace()
    a2_first = rational_null[0]
    second_denominator = sp.ilcm(*[sp.denom(value) for value in rational_null[1]])
    a2_second_scaled = rational_null[1] * second_denominator
    a2_complement = sp.Matrix.hstack(a2_first, a2_first + a2_second_scaled)
    complement_basis = sp.zeros(22, 16)
    complement_basis[:6, :6] = sp.eye(6)
    complement_basis[6:14, 6:8] = a2_complement
    complement_basis[14:22, 8:16] = sp.eye(8)
    complement_gram = sp.simplify(complement_basis.T * k3_gram * complement_basis)
    expected_complement_gram = block_diag(u_block, u_block, u_block, -a2, -cartan8)
    complement_signature = signature_exact(complement_gram)
    gluing_index = int(sp.sqrt(abs(e6.det() * complement_gram.det() / k3_gram.det())))
    check("T", "E6 plumbing has determinant 3 and SNF ending in 3", abs(int(e6.det())) == 3 and snf_diag == (1, 1, 1, 1, 1, 3))
    check("T", "E6 plumbing has chi=7 and sigma=-6", chi_p == 7 and sigma_p == -6)
    check("T", "Wilson complement has chi=17 and sigma=-10", chi_w == 17 and sigma_w == -10)
    check("T", "derived basis is orthogonal to the embedded E6", e6_embedding.T * k3_gram * complement_basis == sp.zeros(6, 16))
    check("T", "actual complement Gram is 3U+A2(-1)+E8(-1)", complement_gram == expected_complement_gram)
    check("T", "orthogonal complement lattice has rank 16", complement_gram.rows == 16 and complement_gram.rank() == 16)
    check("T", "orthogonal complement has signature (3,13)", complement_signature == (3, 13, 0))
    check("T", "orthogonal complement has determinant 3", abs(int(complement_gram.det())) == 3)
    check("T", "E6/complement gluing index matches boundary order 3", gluing_index == 3 and snf_diag[-1] == 3)

    print("\nL. Coefficient lines and exact transmission kernel")
    divisors = {
        "D0": sp.Matrix([0, 0, 0, 0, 0, 0, 1, 0]),
        "D1": sp.Matrix([0, 0, 0, 0, 0, 0, 1, 1]),
        "D2": sp.Matrix([2, 2, 0, 1, 1, 2, 1, 2]),
    }
    divisor_squares = {name: int((value.T * k3_e8 * value)[0]) for name, value in divisors.items()}
    divisor_degrees = {name: vector_ints((k3_e8 * value)[:6, :]) for name, value in divisors.items()}
    gate_order_from_published = list(ALPHA_TO_PUBLISHED)
    degree_gate = {
        name: sp.Matrix([divisor_degrees[name][published_index] for published_index in gate_order_from_published])
        for name in divisors
    }
    character_orders = {name: discriminant_order(e6, vector) for name, vector in degree_gate.items()}
    inverse_pair_integral = all(value.q == 1 for value in e6.inv() * (degree_gate["D1"] + degree_gate["D2"]))
    boundary_characters = {"D0": 0, "D1": 1, "D2": -1}
    determinant_characters = {name: (2 * value) % 3 for name, value in boundary_characters.items()}
    check("L", "all three divisor lines have square -2", set(divisor_squares.values()) == {-2})
    check("L", "E6 degrees are 0,e2,e3", divisor_degrees == {"D0": [0, 0, 0, 0, 0, 0], "D1": [0, 1, 0, 0, 0, 0], "D2": [0, 0, 1, 0, 0, 0]})
    check("L", "primitive charged degree classes each have order three", character_orders == {"D0": 1, "D1": 3, "D2": 3})
    check("L", "the two charged discriminant classes are inverse", inverse_pair_integral)
    check("L", "spin-c determinant characters are 2a=-a mod 3", determinant_characters == {"D0": 0, "D1": 2, "D2": 1})

    orbifold_text = SOURCE_ORBIFOLD.read_text(encoding="utf-8")
    comparison_text = SOURCE_COMPARISON.read_text(encoding="utf-8")
    transmission_text = SOURCE_TRANSMISSION.read_text(encoding="utf-8")
    topology_text = SOURCE_TOPOLOGY.read_text(encoding="utf-8")
    boundary_text = SOURCE_BOUNDARY.read_text(encoding="utf-8")
    check("L", "source contains all three fixed divisor definitions", all(needle in orbifold_text for needle in ("D_0&=C_7", "D_1&=C_7+C_8", "D_2&=2C_1+2C_2")))
    check("L", "Gate501 excludes importing the incompatible period plane", "EXIT 5: RESOLVED NEGATIVE FIXED-WEIERSTRASS MARKED MATCH" in comparison_text)
    check("L", "transmission source distinguishes its domain from APS", "APS" in transmission_text and "Calder" in transmission_text)
    check("L", "topology source records H1(W)=0", "H_1(W" in topology_text or "H_1(W;" in topology_text)
    check("L", "boundary source records the E6/Z3 discriminant glue", any(needle in boundary_text for needle in ("det(A_{E_6})=3", "det A_{E_6}=3", "det(E6)=3")))

    sourced("M is the spherical link S3/T* with H1(M)=Z3", "resolved-E6 cap matching and I3 boundary-character gates")
    sourced("H1(W;Z)=0 for the canonical Wilson complement", "CANONICAL_ORBIFOLD_COMPRESSION_GATE_v94.md")
    sourced("the divisor systems are rigid: h0=1, h1=0, h0(inverse)=0", "ORBIFOLD_ROOT_DIVISOR_RIGIDITY_CALCULATION_v94.md")
    sourced("the Kahler spin-Dolbeault kernel/cokernel is (1,0)", "descent_kernel_integration.md")
    sourced("restriction plus cap Poisson extension identifies the transmission kernel", "descent_kernel_integration.md")
    sourced("Yau gives one Ricci-flat Kahler metric in the fixed class", "Calabi conjecture/Yau theorem; existence only, no array")
    sourced("each holomorphic line has a normalized HYM Chern connection", "Donaldson-Uhlenbeck-Yau in rank one/Hodge theory")
    sourced("the sharp global ample ray is 0<epsilon<1/8", "GLOBAL_K3_ATLAS_METRIC_REALIZATION_GATE_v94.md")

    print("\nA. Artifact construction")
    source_hashes = {
        str(path.relative_to(ROOT)).replace("\\", "/"): sha256(path)
        for path in (NOTE, Path(__file__), SOURCE_ORBIFOLD, SOURCE_COMPARISON, SOURCE_TRANSMISSION, SOURCE_TOPOLOGY, SOURCE_BOUNDARY, SOURCE_GATE491, SCRIPTS / "sc491_k3_atlas_helpers.py")
    }
    id_seed = {
        "schema": "v94-gate607-partial-e6-k3-wilson",
        "equation": "Y^2 Z = X^3 + s^4 z^4 X Z^2 + z^5(s^7+z^7)Z^3",
        "polarization": "L=9H0+eta_rho",
        "source_hashes": source_hashes,
    }
    common_id = "sc607-" + hashlib.sha256(canonical_json_bytes(id_seed)).hexdigest()[:20]

    prepare_output()
    incidence = e8_resolution_incidence()
    atlas_payload = {
        "schema": "v94-gate607-resolved-k3-atlas",
        "common_id": common_id,
        "scope": "fixed minimal crepant resolution of the registered Weierstrass K3",
        "homogeneous_equation": id_seed["equation"],
        "base_charts": {
            "Uz": str(finite),
            "Us": str(infinity),
            "overlap": {"u": "1/t", "xp": "x/t^4", "yp": "y/t^6"},
            "overlap_residual": str(overlap_residual),
            "central_resolution_attachment": {
                "helper_F0_coordinates": ["helper_t", "helper_x", "helper_y"],
                "base_Us_coordinates": ["base_Us_u", "base_Us_xp", "base_Us_yp"],
                "map": {"helper_t": "base_Us_u", "helper_x": "base_Us_xp", "helper_y": "base_Us_yp"},
                "warning": "helper t is the base Us coordinate u=z/s, not the reciprocal Uz coordinate t=s/z",
            },
        },
        "projective_zero_section_chart": {
            "equation": str(section_equation),
            "zero_section": {"section_x": "0", "section_z": "0"},
            "smooth_pivot": "dF/d(section_z)=1",
        },
        "fibre_census": {
            "residual_polynomial": str(census["residual_affine"].as_expr()),
            "square_free": bool(census["residual_square_free"]),
            "II_star_count": int(census["ii_star_count"]),
            "I1_count": int(census["i1_count"]),
            "euler_number": int(census["euler_number"]),
        },
        "scroll_embedding_P13": {
            "Uz": [str(value) for value in scroll_t],
            "Us": [str(value) for value in scroll_u],
            "projective_overlap_factor": "u^7",
        },
        "blowup_groups": {
            name: [
                {**serialize_record(record), **atlas_chart_metadata[record.label]}
                for record in group
            ]
            for name, group in groups.items()
        },
        "iterated_cover_generators": {
            "global_charts": ["Uz_affine", "Us_affine_minus_central_origin", "Y_nonzero_zero_section"],
            "iterated_resolution_charts": list(atlas_chart_metadata),
            "domain_rule": "each listed resolution chart is retained with its retained_domain_excludes removed; child charts cover each removed centre",
            "transition_generators": "base overlap, central attachment, parent substitutions/translations, and certified sibling rational maps",
            "terminal_cover_fully_materialized": False,
            "remaining_domain_work": "lifted exclusions between disjoint later blowup centres and a flat table of terminal pairwise overlaps",
        },
        "exceptional_curves": {
            "local_to_published": incidence["local_to_published"],
            "derived_edges": [list(edge) for edge in derived_edges],
            "self_intersections": {f"C{i + 1}": -2 for i in range(8)},
            "contracted_partial_E6": [f"C{i}" for i in range(1, 7)],
        },
        "crepant_residue_rule": "local discrepancy certificate: parent pullback = e^2 child and det(Dm)=+/-e^2 on every chart",
        "partial_contraction": {
            "definition": "Proj direct_sum_n H0(X,O(n H0))",
            "local_germ": "q1^2+q2^3+q3^4=0",
            "explicit_section_ring_basis_computed": False,
        },
    }
    write_json(OUTPUT / "resolved_k3_atlas.json", atlas_payload)

    transition_payload.update({
        "schema": "v94-gate607-transition-cocycle-certificate",
        "common_id": common_id,
        "scope": "sibling rational charts through each common blow-up parent",
    })
    write_json(OUTPUT / "transition_cocycle_certificate.json", transition_payload)

    e6_published_order = -cartan8.extract(range(6), range(6))
    b2_w = int(complement_gram.rows)
    topology_payload = {
        "schema": "v94-gate607-partial-e6-wilson-topology",
        "common_id": common_id,
        "plumbing": {
            "vertices": [f"C{i}" for i in range(1, 7)],
            "edges": [list(edge) for edge in derived_edges if edge[0] in {f"C{i}" for i in range(1, 7)} and edge[1] in {f"C{i}" for i in range(1, 7)}],
            "intersection_gram_published_order": matrix_strings(e6_published_order),
            "intersection_gram_published_order_labels": [f"C{i}" for i in range(1, 7)],
            "intersection_gram_gate467_order": matrix_strings(-e6),
            "intersection_gram_gate467_order_labels": ["C2", "C6", "C1", "C5", "C3", "C4"],
            "smith_normal_form": list(snf_diag),
            "chi": chi_p,
            "signature": sigma_p,
        },
        "boundary": {"diffeomorphism_type": "S^3/T*", "H1": "Z/3", "orientation": "M=boundary(W)=-boundary(P_E6)"},
        "wilson_complement": {
            "definition": "W=X minus interior(P_E6)",
            "H1": "0 (sourced theorem)",
            "pi1": "not established",
            "b2": b2_w,
            "chi": chi_w,
            "signature": sigma_w,
            "free_intersection_lattice": "3U + A2(-1) + E8(-1)",
            "basis_22x16": matrix_strings(complement_basis),
            "gram": matrix_strings(complement_gram),
            "determinant_absolute": abs(int(complement_gram.det())),
            "E6_plus_complement_gluing_index": gluing_index,
        },
    }
    write_json(OUTPUT / "partial_e6_wilson_topology.json", topology_payload)

    lines_payload = {
        "schema": "v94-gate607-coefficient-lines",
        "common_id": common_id,
        "curves_order": [f"C{i}" for i in range(1, 9)],
        "divisors": {
            name: {
                "coefficients": vector_ints(vector),
                "square": divisor_squares[name],
                "E6_degree_vector": divisor_degrees[name],
                "coefficient_boundary_character_mod3": boundary_characters[name],
                "spin_c_determinant_boundary_character_mod3": determinant_characters[name],
                "discriminant_class_order": character_orders[name],
                "hodge_numbers": {"h0": 1, "h1": 0, "h0_inverse": 0},
                "closed_Kahler_Chern_Dirac_kernel": 1,
                "closed_Kahler_Chern_Dirac_cokernel": 0,
                "intrinsic_Calderon_transmission_kernel": 1,
                "intrinsic_Calderon_transmission_cokernel": 0,
                "transmission_scope": "same unmodified Kahler metric and Chern connection on W and P; restriction of (s_a,0)",
                "outward_APS_kernel": "open",
                "outward_APS_cokernel": "open",
                "productized_collar_kernel": "open; no no-crossing theorem",
            }
            for index, (name, vector) in enumerate(divisors.items())
        },
        "character_inversion_convention": "chi1<->chi2 remains one global convention",
        "kernel_basis": "(s_a,0) on closed X for the unmodified Kahler Chern-Dirac operator; restrict to W in the intrinsic Calderon transmission domain",
        "profile_values_computed": False,
        "overlaps_defined": False,
        "overlap_missing_inputs": [
            "normalized W restrictions of s_a",
            "verified cap Poisson extensions",
            "Phi_AB:E1->E0",
            "Phi_CA:E2->E0",
            "Phi_BC channel maps and Clebsches",
            "common metric/connection quadrature",
        ],
        "prediction_status": "a value on this freely frozen X and L is a benchmark/model output unless an action selects the datum",
    }
    write_json(OUTPUT / "coefficient_lines.json", lines_payload)

    graph_centres = {
        "B1": ["t", "x", "y"],
        "B2": ["t", "x1", "y1"],
        "B3": ["x1", "v", "y2"],
        "B4A": ["x1", "w", "y3a"],
        "B4D": ["v", "u", "y3v"],
        "Bu": ["v", "ad", "bd"],
        "Bd": ["v", "ad+1", "bd"],
        "Bv": ["u", "au", "bu"],
    }
    metric_payload = {
        "schema": "v94-gate607-metric-connection-specification",
        "common_id": common_id,
        "benchmark_graph_FS": {
            "template_defined": True,
            "specific_global_metric_defined": False,
            "evaluated_numerically": False,
            "Omega0": "Phi0^* omega_FS on the P13 scroll embedding",
            "recursion": "Omega_j=beta_j^*Omega_(j-1)+2^(-j)q_j^*omega_FS",
            "surface_metric": "omega_bench=Omega_8 restricted to X",
            "graph_centres_maximal_ideal_generators": graph_centres,
            "missing_globalization_data": "ordered homogeneous generators/Rees embeddings and Hermitian FS normalizations at every stage",
            "positive_if_closed_graph_embeddings_are_supplied": True,
            "Ricci_flat_if_completed": False,
            "represents_c1_L_if_completed": False,
        },
        "chamber_target": {
            "L": "9H0+eta_rho",
            "L_square": l_square,
            "curve_degrees": list(l_pairings),
            "omega_CY": "unique Ricci-flat Kahler form in 2*pi*c1(L)",
            "evaluated_numerically": False,
        },
        "coefficient_connections": {
            name: {
                "bundle": f"O_X({name})",
                "connection": "normalized unitary HYM Chern connection for omega_CY",
                "evaluated_numerically": False,
            }
            for name in divisors
        },
        "plumbing_and_collar": {
            "topological_regular_neighbourhood": "defined uniquely only up to isotopy",
            "additional_regulator_data": "Hermitian normal disk-bundle metrics, crossing plumbing maps, one regular radius, and a collar diffeomorphism",
            "smoothstep": "rho(s)=0 for s<=0, exp(-1/s) for s>0; q(s)=rho(s)/(rho(s)+rho(1-s))",
            "productized_metric_evaluated": False,
            "productized_connections_evaluated": False,
        },
        "first_missing_physical_object": "numerical Ricci-flat Monge-Ampere solution in [L] with error enclosure",
        "first_missing_benchmark_object": "global graph-FS/Rees metric and benchmark Chern-connection evaluator with cross-parent gluing; then fixed plumbing/collar data and a certified 4D mesh",
    }
    write_json(OUTPUT / "metric_connection_specification.json", metric_payload)

    numerical_payload = {
        "schema": np.asarray("v94-gate607-numerical-realization-status"),
        "common_id": np.asarray(common_id),
        "exact_algebraic_construction_defined": np.asarray(True),
        "graph_FS_template_specified": np.asarray(True),
        "graph_FS_metric_specified": np.asarray(False),
        "graph_FS_metric_sampled": np.asarray(False),
        "CY_metric_defined_mathematically": np.asarray(True),
        "CY_metric_sampled": np.asarray(False),
        "HYM_connections_sampled": np.asarray(False),
        "wilson_mesh_defined": np.asarray(False),
        "transmission_matrix_defined": np.asarray(False),
        "outward_APS_matrix_defined": np.asarray(False),
        "overlaps_defined": np.asarray(False),
        "mesh_points": np.empty((0, 4), dtype=np.float64),
        "metric_values": np.empty((0, 2, 2), dtype=np.complex128),
        "connection_values": np.empty((0, 3, 4), dtype=np.complex128),
        "kernel_modes": np.empty((0, 3), dtype=np.complex128),
        "spectral_values": np.empty((0,), dtype=np.float64),
        "complex_overlaps": np.empty((0, 4), dtype=np.complex128),
    }
    write_npz(OUTPUT / "numerical_realization_status.npz", numerical_payload)

    payload_names = ARTIFACTS[1:7]
    payload_hashes = {name: sha256(OUTPUT / name) for name in payload_names}
    hashes_payload = {
        "schema": "v94-gate607-hashes",
        "common_id": common_id,
        "source_hashes": source_hashes,
        "payload_hashes": payload_hashes,
    }
    write_json(OUTPUT / "hashes.json", hashes_payload)
    manifest_payload = {
        "schema": "v94-gate607-manifest",
        "common_id": common_id,
        "artifacts": list(ARTIFACTS),
        "construction_status": "exact algebraic K3/Wilson presentation complete; numerical metric/connection/mesh/operator realization absent",
        "exit": "A",
        "hashes_file": "hashes.json",
        "source_hashes": source_hashes,
        "runtime": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "sympy": sp.__version__,
            "zlib": zlib.ZLIB_VERSION,
        },
    }
    write_json(OUTPUT / "manifest.json", manifest_payload)

    check("A", "exactly eight registered artifacts were written", tuple(sorted(path.name for path in OUTPUT.iterdir() if path.is_file())) == tuple(sorted(ARTIFACTS)))
    check("A", "all payload hashes verify", all(sha256(OUTPUT / name) == expected for name, expected in payload_hashes.items()))
    with np.load(OUTPUT / "numerical_realization_status.npz", allow_pickle=False) as archive:
        empty_fields = all(archive[name].size == 0 for name in ("mesh_points", "metric_values", "connection_values", "kernel_modes", "spectral_values", "complex_overlaps"))
        false_numerics = not any(bool(archive[name]) for name in ("graph_FS_metric_sampled", "CY_metric_sampled", "HYM_connections_sampled", "wilson_mesh_defined", "transmission_matrix_defined", "outward_APS_matrix_defined", "overlaps_defined"))
    check("A", "undefined numerical fields are empty rather than zero-filled", empty_fields and false_numerics)
    check(
        "A",
        "every mutation target lies in the registered output directory",
        bool(MUTATED_PATHS)
        and all(path.parent == OUTPUT.resolve() for path in MUTATED_PATHS)
        and {path.name for path in MUTATED_PATHS} == set(ARTIFACTS),
        "write helpers reject every path outside OUTPUT",
    )

    failures = [item for item in CHECKS if not item[2]]
    print("\n" + "=" * 78)
    print(f"COMPUTED/STATIC: {len(CHECKS) - len(failures)}/{len(CHECKS)} passed; {len(failures)} failed")
    print(f"SOURCED ASSERTIONS: {len(SOURCED_ASSERTIONS)}")
    if failures:
        print("EXIT C -- EXACT CONSTRUCTION OR PROVENANCE FAILED")
        for tier, name, _, detail in failures:
            print(f"  - {tier}: {name}" + (f" ({detail})" if detail else ""))
        return 1
    print("EXIT A -- EXACT ALGEBRAIC K3/WILSON PRESENTATION COMPLETE; NUMERICAL METRIC/CONNECTION/MESH/OPERATOR ABSENT")
    print(f"COMMON ID: {common_id}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
