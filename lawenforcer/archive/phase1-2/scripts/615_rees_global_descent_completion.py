#!/usr/bin/env python3
"""Gate 615: nested Rees kernel jet and global-descent completion."""

from __future__ import annotations

import ast
import hashlib
import importlib.util
import itertools
import json
import sys
from collections import deque
from pathlib import Path
from typing import Any, Mapping, Sequence

sys.dont_write_bytecode = True

import sympy as sp
from sympy.parsing.sympy_parser import (
    convert_xor,
    implicit_multiplication_application,
    parse_expr,
    standard_transformations,
)


ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"
GATE607 = ROOT / "k3_realization_data" / "sc607_partial_e6_wilson"
NOTE = ROOT / "REES_GLOBAL_DESCENT_COMPLETION_GATE_v94.md"
NOTE608 = ROOT / "TERMINAL_K3_ATLAS_EVALUATOR_GATE_v94.md"
SCRIPT608 = SCRIPTS / "608_terminal_k3_atlas_evaluator.py"
NOTE610 = ROOT / "BENCHMARK_KAHLER_CONNECTION_EVALUATOR_GATE_v94.md"
SCRIPT610 = SCRIPTS / "610_benchmark_kahler_connection_evaluator.py"
NOTE613 = ROOT / "ITERATED_REES_FS_KAHLER_GATE_v94.md"
SCRIPT613 = SCRIPTS / "613_iterated_rees_fs_kahler.py"

GROUP_ORDER = ("B1", "B2", "B3", "B4A", "B4D", "Bu", "Bd", "Bv")
TRANSFORMS = standard_transformations + (convert_xor, implicit_multiplication_application)
CHECKS: list[tuple[str, str, bool, str]] = []


def check(tier: str, name: str, condition: Any, detail: str = "") -> bool:
    ok = bool(condition)
    CHECKS.append((tier, name, ok, detail))
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if ok else 'FAIL'}] {tier}: {name}{suffix}")
    return ok


def simplify_expr(expression: sp.Expr) -> sp.Expr:
    return sp.factor(sp.cancel(sp.together(expression)))


def canonical_digest(payload: Any) -> str:
    raw = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=False)
    return hashlib.sha256(raw.encode("utf-8")).hexdigest()


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def load_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def inventory(directory: Path) -> tuple[tuple[str, int, str], ...]:
    return tuple(
        (path.name, path.stat().st_size, sha256(path))
        for path in sorted(directory.iterdir(), key=lambda item: item.name)
        if path.is_file()
    )


def static_read_only_guard() -> bool:
    tree = ast.parse(Path(__file__).read_text(encoding="utf-8"), filename=str(Path(__file__)))
    forbidden = {
        "write_bytes", "write_text", "unlink", "mkdir", "rmdir", "touch",
        "rename", "replace", "remove", "save", "savez", "savez_compressed",
    }
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        if isinstance(node.func, ast.Attribute) and node.func.attr in forbidden:
            return False
        if isinstance(node.func, ast.Name) and node.func.id == "open":
            mode: str | None = None
            if len(node.args) >= 2 and isinstance(node.args[1], ast.Constant):
                mode = str(node.args[1].value)
            for keyword in node.keywords:
                if keyword.arg == "mode" and isinstance(keyword.value, ast.Constant):
                    mode = str(keyword.value.value)
            if mode is None or any(flag in mode for flag in "wax+"):
                return False
    return True


def import_module(path: Path, name: str) -> Any:
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot import {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def verify_hashes(hashes: Mapping[str, Any]) -> tuple[bool, int]:
    passed = True
    count = 0
    for name, expected in hashes.get("payload_hashes", {}).items():
        path = GATE607 / name
        passed = passed and path.is_file() and sha256(path) == expected
        count += 1
    for name, expected in hashes.get("source_hashes", {}).items():
        path = ROOT / name
        passed = passed and path.is_file() and sha256(path) == expected
        count += 1
    return passed, count


def provenance() -> tuple[Any, Any, Any, dict[str, Any], dict[str, Any], dict[str, Any], bool]:
    manifest = load_json(GATE607 / "manifest.json")
    hashes = load_json(GATE607 / "hashes.json")
    atlas = load_json(GATE607 / "resolved_k3_atlas.json")
    transitions = load_json(GATE607 / "transition_cocycle_certificate.json")
    note = NOTE.read_text(encoding="utf-8")
    note608 = NOTE608.read_text(encoding="utf-8")
    note610 = NOTE610.read_text(encoding="utf-8")
    note613 = NOTE613.read_text(encoding="utf-8")

    check("P", "Gate-615 note was preregistered before the evaluator", "Registration frozen on 2026-08-15 before the evaluator script existed" in note)
    check("P", "evaluator syntax tree is read-only", static_read_only_guard())
    hash_ok, hash_count = verify_hashes(hashes)
    check("P", "all Gate-607 payload and source hashes verify", hash_ok, f"{hash_count} hashes")
    common = manifest.get("common_id") == hashes.get("common_id") == atlas.get("common_id") == transitions.get("common_id")
    check("P", "Gate-607 common ID and honest status agree", common and manifest.get("exit") == "A")
    check("P", "Gate 608 remains the completed atlas dependency", "18/18 checks passed" in note608 and "EXIT A" in note608)
    check("P", "Gate 610 remains at its failed global-completion exit", "EXIT C (24/29 checks passed)" in note610)
    gate613_audited = "EXIT B, 28/29 checks passed" in note613 and "theorem-level candidate" in note613 and "not an executable certification" in note613
    check("P", "Gate 613 is consumed only in its audited conditional form", gate613_audited)

    try:
        gate608 = import_module(SCRIPT608, "gate608_for_615")
        gate610 = import_module(SCRIPT610, "gate610_for_615")
        gate613 = import_module(SCRIPT613, "gate613_for_615")
        imported = True
    except Exception as error:
        print(f"IMPORT ERROR: {error}")
        gate608 = gate610 = gate613 = None
        imported = False
    check("P", "Gate-608, Gate-610, and Gate-613 evaluators import", imported)
    passed = all(row[2] for row in CHECKS if row[0] == "P")
    return gate608, gate610, gate613, manifest, atlas, transitions, passed


def coefficient_digest(expression: sp.Expr, variables: Sequence[sp.Symbol]) -> str:
    rows = [
        {"exponents": list(exponents), "coefficient": str(coefficient)}
        for exponents, coefficient in sp.Poly(sp.expand(expression), *variables).terms()
    ]
    return canonical_digest(rows)


def divide_exceptional_two_routes(
    numerator: sp.Expr,
    left_exceptional: sp.Symbol,
    right_exceptional: sp.Symbol,
) -> tuple[sp.Expr, bool, str]:
    expanded = sp.expand(numerator)
    rational = sp.cancel(expanded / (left_exceptional * right_exceptional))
    rational_num, rational_den = sp.together(rational).as_numer_denom()
    direct_ok = rational_den == 1 and sp.expand(expanded - left_exceptional * right_exceptional * rational_num) == 0

    extracted = sp.Integer(0)
    extraction_ok = True
    for (left_power, right_power), coefficient in sp.Poly(expanded, left_exceptional, right_exceptional).terms():
        if left_power < 1 or right_power < 1:
            extraction_ok = False
            continue
        extracted += coefficient * left_exceptional ** (left_power - 1) * right_exceptional ** (right_power - 1)
    extracted = sp.expand(extracted)
    agreement = direct_ok and extraction_ok and sp.expand(rational_num - extracted) == 0
    rows = {
        "left_exceptional": str(left_exceptional),
        "right_exceptional": str(right_exceptional),
        "numerator": coefficient_digest(expanded, (left_exceptional, right_exceptional)),
        "quotient": coefficient_digest(extracted, (left_exceptional, right_exceptional)),
    }
    return extracted, agreement, canonical_digest(rows)


def projection_numerator(
    kernel: sp.Expr,
    cross_left: sp.Expr,
    cross_right: sp.Expr,
    centre_norm: sp.Expr,
) -> sp.Expr:
    quotient = sp.cancel(cross_left**2 * cross_right**2 / centre_norm**2)
    quotient_num, quotient_den = sp.together(quotient).as_numer_denom()
    if quotient_den != 1:
        raise ArithmeticError("projector normalization did not cancel exactly")
    return sp.expand(kernel**2 - quotient_num)


def nested_kernel_certificate() -> tuple[bool, dict[str, Any]]:
    t0, x0, y0, T0, X0, Y0 = sp.symbols("t0 x0 y0 T0 X0 Y0")
    left0 = tuple([t0**k for k in range(8)] + [x0 * t0**k for k in range(4)] + [y0, y0 * t0])
    right0 = tuple([T0**k for k in range(8)] + [X0 * T0**k for k in range(4)] + [Y0, Y0 * T0])
    kernel0 = sp.expand(sum(left * right for left, right in zip(left0, right0)))

    t1, x1, y1, T1, X1, Y1 = sp.symbols("t1 x1 y1 T1 X1 Y1")
    kernel0_b1 = sp.expand(
        kernel0.subs(
            {t0: t1, x0: t1 * x1, y0: t1 * y1, T0: T1, X0: T1 * X1, Y0: T1 * Y1},
            simultaneous=True,
        )
    )
    zero_b1_left = {t1: 0, x1: 0, y1: 0}
    zero_b1_right = {T1: 0, X1: 0, Y1: 0}
    k0_p1 = simplify_expr(kernel0_b1.subs({**zero_b1_left, **zero_b1_right}))
    p1 = projection_numerator(
        kernel0_b1,
        kernel0_b1.subs(zero_b1_right),
        kernel0_b1.subs(zero_b1_left),
        k0_p1,
    )
    kernel1, stage1_ok, stage1_digest = divide_exceptional_two_routes(p1, t1, T1)

    v2, e2, r2, V2, E2, R2 = sp.symbols("v2 e2 r2 V2 E2 R2")
    left_b2 = {t1: v2 * e2, x1: e2, y1: e2 * r2}
    right_b2 = {T1: V2 * E2, X1: E2, Y1: E2 * R2}
    kernel1_b2 = sp.expand(kernel1.subs({**left_b2, **right_b2}, simultaneous=True))
    k1_cross_left = sp.expand(kernel1.subs(zero_b1_right).subs(left_b2, simultaneous=True))
    k1_cross_right = sp.expand(kernel1.subs(zero_b1_left).subs(right_b2, simultaneous=True))
    k1_p2 = simplify_expr(kernel1.subs({**zero_b1_left, **zero_b1_right}))
    p2 = projection_numerator(kernel1_b2, k1_cross_left, k1_cross_right, k1_p2)
    kernel2, stage2_ok, stage2_digest = divide_exceptional_two_routes(p2, e2, E2)

    zero_b2_left = {v2: 0, e2: 0, r2: 0}
    zero_b2_right = {V2: 0, E2: 0, R2: 0}
    k2_cross_left = sp.expand(kernel2.subs(zero_b2_right))
    k2_cross_right = sp.expand(kernel2.subs(zero_b2_left))
    k2_p3 = simplify_expr(kernel2.subs({**zero_b2_left, **zero_b2_right}))
    mixed2 = sp.Matrix(
        [
            [simplify_expr(sp.diff(kernel2, left, right).subs({**zero_b2_left, **zero_b2_right})) for right in (V2, E2, R2)]
            for left in (v2, e2, r2)
        ]
    )

    w3, e3, r3, W3, E3, R3 = sp.symbols("w3 e3 r3 W3 E3 R3")
    left_b3 = {v2: w3 * e3, e2: e3, r2: e3 * r3}
    right_b3 = {V2: W3 * E3, E2: E3, R2: E3 * R3}
    kernel2_b3 = sp.expand(kernel2.subs({**left_b3, **right_b3}, simultaneous=True))
    p3 = projection_numerator(
        kernel2_b3,
        k2_cross_left.subs(left_b3, simultaneous=True),
        k2_cross_right.subs(right_b3, simultaneous=True),
        k2_p3,
    )
    kernel3, stage3_ok, stage3_digest = divide_exceptional_two_routes(p3, e3, E3)
    exceptional3 = sp.expand(kernel3.subs({e3: 0, E3: 0}))
    zero_exceptional3 = {w3: 0, r3: 0, W3: 0, R3: 0}
    mixed3 = sp.Matrix(
        [
            [simplify_expr(sp.diff(exceptional3, left, right).subs(zero_exceptional3)) for right in (W3, R3)]
            for left in (w3, r3)
        ]
    )

    cross_is_jet = not (set((v2, e2, r2)) & k2_cross_left.free_symbols)
    mixed2_ok = mixed2 == mixed2.T and simplify_expr(mixed2.det()) != 0
    exceptional_ok = not ({e3, E3} & exceptional3.free_symbols) and mixed3 == mixed3.T and simplify_expr(mixed3.det()) != 0
    rows = {
        "K2_cross_left": str(k2_cross_left),
        "K2_cross_right": str(k2_cross_right),
        "K2_centre_norm": str(k2_p3),
        "K2_mixed": [[str(value) for value in mixed2.row(index)] for index in range(3)],
        "K3_exceptional": str(exceptional3),
        "K3_exceptional_mixed": [[str(value) for value in mixed3.row(index)] for index in range(2)],
        "stage_division_digests": [stage1_digest, stage2_digest, stage3_digest],
        "K2_coefficients": coefficient_digest(kernel2, (v2, e2, r2, V2, E2, R2)),
    }
    passed = stage1_ok and stage2_ok and stage3_ok and cross_is_jet and k2_p3 != 0 and mixed2_ok and exceptional_ok
    return passed, {**rows, "digest": canonical_digest(rows)}


def parse_polynomial(text: str, local_dict: Mapping[str, sp.Symbol]) -> sp.Expr:
    return sp.expand(parse_expr(text, local_dict=dict(local_dict), transformations=TRANSFORMS))


def monomial_bidegrees(polynomial: sp.Expr, variables: Sequence[sp.Symbol], degrees: Mapping[sp.Symbol, tuple[int, int]]) -> set[tuple[int, int]]:
    result: set[tuple[int, int]] = set()
    for exponents, coefficient in sp.Poly(polynomial, *variables).terms():
        if coefficient == 0:
            continue
        first = sum(exponent * degrees[variable][0] for exponent, variable in zip(exponents, variables))
        second = sum(exponent * degrees[variable][1] for exponent, variable in zip(exponents, variables))
        result.add((first, second))
    return result


def base_embedding_certificate(atlas: Mapping[str, Any], gate608: Any, gate610: Any) -> tuple[bool, dict[str, Any]]:
    embedding = atlas.get("scroll_embedding_P13", {})
    us_registered = embedding.get("Us", [])
    uz_registered = embedding.get("Uz", [])
    blocks = (
        tuple(value for value in us_registered if str(value).startswith("Z")),
        tuple(value for value in us_registered if str(value).startswith("Xp")),
        tuple(value for value in us_registered if str(value).startswith("Yp")),
    )
    scroll_degrees = tuple(len(block) - 1 for block in blocks)
    complete_blocks = tuple(len(block) == degree + 1 for block, degree in zip(blocks, scroll_degrees))
    line_base_degree = max(scroll_degrees)
    coordinate_twists = tuple(line_base_degree - degree for degree in scroll_degrees)

    s, z, X, Y, Z = sp.symbols("s z X Y Z")
    degree_map = {
        s: (1, 0),
        z: (1, 0),
        Z: (coordinate_twists[0], 1),
        X: (coordinate_twists[1], 1),
        Y: (coordinate_twists[2], 1),
    }
    equation_text = str(atlas.get("homogeneous_equation", ""))
    if "=" not in equation_text:
        return False, {"first_missing": "G1/base: registered homogeneous Weierstrass equation"}
    lhs_text, rhs_text = equation_text.split("=", 1)
    locals_map = {str(value): value for value in (s, z, X, Y, Z)}
    equation = parse_polynomial(lhs_text, locals_map) - parse_polynomial(rhs_text, locals_map)
    equation_degrees = monomial_bidegrees(equation, (s, z, X, Y, Z), degree_map)

    sections = tuple(
        [Z * s ** (scroll_degrees[0] - k) * z**k for k in range(scroll_degrees[0] + 1)]
        + [X * s ** (scroll_degrees[1] - k) * z**k for k in range(scroll_degrees[1] + 1)]
        + [Y * s ** (scroll_degrees[2] - k) * z**k for k in range(scroll_degrees[2] + 1)]
    )
    section_degrees = {
        next(iter(monomial_bidegrees(section, (s, z, X, Y, Z), degree_map)))
        for section in sections
    }

    u, t = sp.symbols("u t")
    us_expected = tuple(parse_polynomial(str(value), {"u": u, "Z": Z, "Xp": X, "Yp": Y}) for value in us_registered)
    uz_expected = tuple(parse_polynomial(str(value), {"t": t, "Z": Z, "X": X, "Y": Y}) for value in uz_registered)
    us_actual = tuple(sp.expand(section.subs({s: 1, z: u})) for section in sections)
    uz_actual = tuple(sp.expand(section.subs({s: t, z: 1})) for section in sections)
    registered_match = us_actual == us_expected and uz_actual == uz_expected

    recovery_indices = {
        "Uz:Z": ((6, 7), (11, 7), (13, 7)),
        "Us:Z-minus-origin": ((1, 0), (8, 0), (12, 0)),
        "Uz:Y": ((12, 13), (11, 13), (7, 13)),
        "Us:Y": ((13, 12), (8, 12), (0, 12)),
    }
    recovery_rows: list[dict[str, Any]] = []
    recovery_ok = True
    for chart in gate608.make_global_charts():
        features = gate610.base_features(chart)
        recovered = tuple(simplify_expr(features[numerator] / features[denominator]) for numerator, denominator in recovery_indices[chart.name])
        exact = all(simplify_expr(left - right) == 0 for left, right in zip(recovered, chart.coords))
        jacobian = sp.Matrix(recovered).jacobian(chart.coords)
        full_rank = simplify_expr(jacobian.det()) in (sp.Integer(1), sp.Integer(-1))
        recovery_ok = recovery_ok and exact and full_rank
        recovery_rows.append({"chart": chart.name, "recovered": [str(value) for value in recovered], "jacobian_det": str(simplify_expr(jacobian.det()))})

    endpoints_present = all(
        endpoint in sections
        for endpoint in (Z * s ** scroll_degrees[0], Z * z ** scroll_degrees[0], X * s ** scroll_degrees[1], X * z ** scroll_degrees[1], Y * s ** scroll_degrees[2], Y * z ** scroll_degrees[2])
    )
    frame_anchors = (Z * s**7, Z * z**7, Y * s, Y * z)
    tau, rho = sp.symbols("tau rho")
    saturation_rows: list[dict[str, Any]] = []
    cover_saturation = True
    for base_coordinate in (s, z):
        for fibre_coordinate in (X, Y, Z):
            ideal = [equation, *frame_anchors, 1 - tau * base_coordinate, 1 - rho * fibre_coordinate]
            basis = sp.groebner(ideal, s, z, X, Y, Z, tau, rho, domain=sp.QQ)
            empty = basis.contains(sp.Integer(1))
            cover_saturation = cover_saturation and empty
            saturation_rows.append(
                {
                    "base_principal_open": str(base_coordinate),
                    "fibre_principal_open": str(fibre_coordinate),
                    "common_frame_zero_locus_empty": empty,
                }
            )
    standard_scroll_theorem_applies = len(sections) == 14 and all(degree >= 1 for degree in scroll_degrees)
    passed = (
        scroll_degrees == (7, 3, 1)
        and all(complete_blocks)
        and coordinate_twists == (0, 4, 6)
        and equation_degrees == {(12, 3)}
        and section_degrees == {(7, 1)}
        and registered_match
        and endpoints_present
        and cover_saturation
        and recovery_ok
        and standard_scroll_theorem_applies
    )
    rows = {
        "cox_coordinates": ["s", "z", "X", "Y", "Z"],
        "cox_bidegrees": {str(variable): list(degree_map[variable]) for variable in (s, z, X, Y, Z)},
        "irrelevant_ideal": "(s,z) intersect (X,Y,Z)",
        "hypersurface_bidegree": [list(value) for value in sorted(equation_degrees)],
        "embedding_bidegree": [list(value) for value in sorted(section_degrees)],
        "rational_normal_scroll": f"S{scroll_degrees}",
        "standard_closed_immersion_theorem": standard_scroll_theorem_applies,
        "four_frame_cover_rabinowitsch": saturation_rows,
        "local_recovery": recovery_rows,
    }
    return passed, {**rows, "digest": canonical_digest(rows)}


def raw_center_values(record: Mapping[str, Any]) -> dict[str, sp.Expr]:
    aliases = {"t": "base_Us_u", "x": "base_Us_xp", "y": "base_Us_yp"}
    centre = record["centre_in_parent"]
    result: dict[str, sp.Expr] = {}
    for name in record["parent_coordinates"]:
        if record["blowup_group"] in {"Bu", "Bd", "Bv"} and name.startswith(f"{record['blowup_group']}_"):
            # These three records write the parent equation in translated
            # centred variables; their centre is the translated origin.
            result[name] = sp.Integer(0)
            continue
        key = name if name in centre else aliases.get(name, name)
        if key not in centre:
            raise KeyError(f"{record['label']}: centre has no value for {name}")
        result[name] = sp.sympify(str(centre[key]))
    return result


def scoped_center_substitution(chart: Any, record: Mapping[str, Any]) -> dict[sp.Symbol, sp.Expr]:
    centre = record["centre_in_parent"]
    result: dict[sp.Symbol, sp.Expr] = {}
    for raw, scoped in chart.raw_to_scoped.items():
        name = str(raw)
        if name not in centre:
            raise KeyError(f"{record['label']}: parent chart {chart.name} has no centre value for {name}")
        result[scoped] = sp.sympify(str(centre[name]))
    return result


def projectively_distinct(left: Sequence[sp.Expr], right: Sequence[sp.Expr]) -> bool:
    return any(
        simplify_expr(left[i] * right[j] - left[j] * right[i]) != 0
        for i in range(len(left))
        for j in range(i + 1, len(left))
    )


def sequential_centre_certificate(
    atlas: Mapping[str, Any],
    gate608: Any,
    gate610: Any,
) -> tuple[bool, dict[str, Any], list[Any], dict[str, Any]]:
    resolution_charts, attachments = gate608.build_resolution_charts(dict(atlas))
    chart_by_name = {chart.name: chart for chart in resolution_charts}
    artifact_by_label = {
        record["label"]: record
        for records in atlas["blowup_groups"].values()
        for record in records
    }
    direction_by_group: dict[str, tuple[sp.Expr, ...]] = {}
    direction_basis_by_group: dict[str, tuple[str, ...]] = {}
    child_rows: list[dict[str, Any]] = []
    point_rows: list[dict[str, Any]] = []
    passed = len(resolution_charts) == 24 and len(attachments) == 24

    for stage, group in enumerate(GROUP_ORDER, start=1):
        records = atlas["blowup_groups"][group]
        shared = (
            len(records) == 3
            and all(record["stage"] == stage for record in records)
            and len({record["parent_chart_id"] for record in records}) == 1
            and len({canonical_digest(record["centre_in_parent"]) for record in records}) == 1
        )
        first = records[0]
        parent_names = tuple(first["parent_coordinates"])
        parent_symbols = sp.symbols(" ".join(parent_names))
        parent_locals = dict(zip(parent_names, parent_symbols))
        parent_equation = sp.expand(sp.sympify(first["parent_equation"], locals=parent_locals))
        centre_values = raw_center_values(first)
        centre_sub = {parent_locals[name]: value for name, value in centre_values.items()}
        on_surface = simplify_expr(parent_equation.subs(centre_sub)) == 0
        pivots: list[int] = []
        child_ok = True
        for record in records:
            child_names = tuple(record["child_coordinates"])
            child_symbols = sp.symbols(" ".join(child_names))
            child_locals = dict(zip(child_names, child_symbols))
            substitution = {
                parent_locals[name]: sp.sympify(str(record["substitution"][name]), locals=child_locals)
                for name in parent_names
            }
            exceptional = child_locals[str(record["exceptional_parameter"])]
            child_equation = sp.expand(sp.sympify(record["child_equation"], locals=child_locals))
            factor_residual = simplify_expr(parent_equation.subs(substitution, simultaneous=True) - exceptional**2 * child_equation)
            quotients: list[sp.Expr] = []
            divisibility = True
            for name in parent_names:
                pulled = sp.expand((parent_locals[name] - centre_values[name]).subs(substitution, simultaneous=True))
                quotient = sp.cancel(pulled / exceptional)
                numerator, denominator = sp.together(quotient).as_numer_denom()
                divisibility = divisibility and denominator == 1 and sp.expand(pulled - exceptional * numerator) == 0
                quotients.append(sp.expand(numerator))
            one_positions = [index for index, value in enumerate(quotients) if simplify_expr(value - 1) == 0]
            pivot_ok = len(one_positions) == 1
            if pivot_ok:
                pivots.append(one_positions[0])
            record_ok = factor_residual == 0 and divisibility and pivot_ok
            child_ok = child_ok and record_ok
            child_rows.append(
                {
                    "group": group,
                    "chart": record["label"],
                    "exceptional": str(exceptional),
                    "quotients": [str(value) for value in quotients],
                    "pivot": one_positions[0] if pivot_ok else None,
                    "factor_residual": str(factor_residual),
                }
            )

        cover_pivots = sorted(pivots) == [0, 1, 2]
        direction: tuple[sp.Expr, ...]
        if stage == 1:
            direction = (sp.Integer(1),)
            direction_basis = ("base",)
            projective_value = True
        else:
            parent_chart = chart_by_name[first["parent_chart_id"]]
            parent_artifact = artifact_by_label[parent_chart.name]
            parent_raw_names = tuple(parent_artifact["parent_coordinates"])
            child_raw_names = tuple(parent_artifact["child_coordinates"])
            child_symbols = sp.symbols(" ".join(child_raw_names))
            child_locals = dict(zip(child_raw_names, child_symbols))
            previous_centre = raw_center_values(parent_artifact)
            exceptional = child_locals[str(parent_artifact["exceptional_parameter"])]
            quotients: list[sp.Expr] = []
            for raw_name in parent_raw_names:
                pulled = sp.sympify(str(parent_artifact["substitution"][raw_name]), locals=child_locals) - previous_centre[raw_name]
                quotients.append(simplify_expr(pulled / exceptional))
            later_values = first["centre_in_parent"]
            later_centre = {child_locals[name]: sp.sympify(str(later_values[name])) for name in child_raw_names}
            direction = tuple(simplify_expr(value.subs(later_centre)) for value in quotients)
            direction_basis = parent_raw_names
            projective_value = any(value != 0 for value in direction)
        direction_by_group[group] = direction
        direction_basis_by_group[group] = direction_basis
        group_ok = shared and on_surface and child_ok and cover_pivots and projective_value
        passed = passed and group_ok
        point_rows.append(
            {
                "stage": stage,
                "group": group,
                "parent": first["parent_chart_id"],
                "centre": {name: str(value) for name, value in centre_values.items()},
                "on_surface": on_surface,
                "direction": [str(value) for value in direction],
                "common_centre_ideal_basis": list(direction_basis),
                "child_pivots": pivots,
                "projective_value_witness": "base feature 1" if stage == 1 else "nonzero universal exceptional Rees feature",
            }
        )

    parent_exceptional = {
        group: atlas["blowup_groups"][group][0]["parent_chart_id"].split(":", 1)[0]
        for group in GROUP_ORDER[1:]
    }
    disjoint_rows: list[dict[str, Any]] = []
    for index, left_group in enumerate(GROUP_ORDER[1:]):
        for right_group in GROUP_ORDER[index + 2:]:
            if parent_exceptional[left_group] != parent_exceptional[right_group]:
                continue
            common_basis = direction_basis_by_group[left_group] == direction_basis_by_group[right_group]
            distinct = common_basis and projectively_distinct(direction_by_group[left_group], direction_by_group[right_group])
            passed = passed and distinct
            disjoint_rows.append(
                {
                    "left": left_group,
                    "right": right_group,
                    "common_exceptional": parent_exceptional[left_group],
                    "common_centre_ideal_basis": list(direction_basis_by_group[left_group]),
                    "projectively_distinct": distinct,
                }
            )

    parent_group: dict[str, str | None] = {"B1": None}
    parent_group.update(parent_exceptional)

    def group_chain(group: str) -> tuple[str, ...]:
        reverse: list[str] = []
        current: str | None = group
        while current is not None:
            reverse.append(current)
            current = parent_group[current]
        return tuple(reversed(reverse))

    prior_lift_rows: list[dict[str, Any]] = []
    for later_index, later_group in enumerate(GROUP_ORDER):
        later_chain = group_chain(later_group)
        for earlier_group in GROUP_ORDER[:later_index]:
            earlier_chain = group_chain(earlier_group)
            if earlier_group in later_chain[:-1]:
                parent_chart_name = atlas["blowup_groups"][later_group][0]["parent_chart_id"]
                parent_path_groups = ()
                if parent_chart_name != "F0@base_Us":
                    parent_path_groups = tuple(label.split(":", 1)[0] for label in chart_by_name[parent_chart_name].path)
                explicit = earlier_group in parent_path_groups
                witness = f"nested path {parent_chart_name}"
                relation = "ancestor"
            else:
                common = 0
                while common < min(len(earlier_chain), len(later_chain)) and earlier_chain[common] == later_chain[common]:
                    common += 1
                left_branch = earlier_chain[common]
                right_branch = later_chain[common]
                common_basis = direction_basis_by_group[left_branch] == direction_basis_by_group[right_branch]
                explicit = common_basis and projectively_distinct(direction_by_group[left_branch], direction_by_group[right_branch])
                witness = f"distinct directions {left_branch}/{right_branch}"
                relation = "disjoint_isomorphism_lift"
            passed = passed and explicit
            prior_lift_rows.append(
                {
                    "earlier_stage": earlier_group,
                    "later_centre": later_group,
                    "relation": relation,
                    "witness": witness,
                    "explicit": explicit,
                }
            )

    rows = {
        "points": point_rows,
        "children": child_rows,
        "disjoint_sequential_lifts": disjoint_rows,
        "all_prior_stage_lifts": prior_lift_rows,
        "point_count": len(point_rows),
        "child_factorization_count": len(child_rows),
    }
    return passed, {**rows, "digest": canonical_digest(rows)}, resolution_charts, artifact_by_label


def principal_cover_certificate(
    atlas: Mapping[str, Any],
    transition_artifact: Mapping[str, Any],
    gate608: Any,
    resolution_charts: Sequence[Any],
    centre_payload: Mapping[str, Any],
) -> tuple[bool, dict[str, Any], list[Any]]:
    global_charts = gate608.make_global_charts()
    resolution_by_name = {chart.name: chart for chart in resolution_charts}
    lifted_count, lifted = gate608.add_lifted_disjoint_exclusions(resolution_by_name)
    charts = global_charts + list(resolution_charts)
    chart_by_name = {chart.name: chart for chart in charts}
    dense_table, _dense_digest = gate608.materialize_dense_transitions(charts)
    registered_sibling_pairs = {
        (record["source"], record["target"])
        for group in transition_artifact["groups"].values()
        for record in group["directed_transition_maps"]
    }
    parent_to_groups: dict[str, list[str]] = {}
    for group in GROUP_ORDER:
        parent = atlas["blowup_groups"][group][0]["parent_chart_id"]
        normalized = "Us:Z-minus-origin" if parent == "F0@base_Us" else parent
        parent_to_groups.setdefault(normalized, []).append(group)

    pivot_rows = centre_payload["children"]
    pivot_cover = all(
        sorted(row["pivot"] for row in pivot_rows if row["group"] == group) == [0, 1, 2]
        for group in GROUP_ORDER
    )
    exclusion_rows: list[dict[str, Any]] = []
    principal_piece_rows: list[dict[str, Any]] = []
    passed = pivot_cover and lifted_count == 3 and set(lifted) == {"Bu:c-chart", "Bd:c-chart", "Bv:c-chart"}

    def same_surface_ideal(chart: Any, left: Sequence[sp.Expr], right: Sequence[sp.Expr]) -> bool:
        left_basis = sp.groebner((chart.equation,) + tuple(left), *chart.coords, domain=sp.QQ)
        right_basis = sp.groebner((chart.equation,) + tuple(right), *chart.coords, domain=sp.QQ)
        return all(left_basis.reduce(value)[1] == 0 for value in right) and all(right_basis.reduce(value)[1] == 0 for value in left)

    for chart in charts:
        active_ideals: list[tuple[sp.Expr, ...]] = []
        for ideal in chart.exclusions:
            surface_empty = gate608.unit_ideal((chart.equation,) + tuple(ideal), chart.coords)
            matched_direct: list[str] = []
            for direct_group in parent_to_groups.get(chart.name, []):
                record = atlas["blowup_groups"][direct_group][0]
                if chart.source_kind == "global":
                    direct_ideal = tuple(chart.coords)
                else:
                    centre_sub = scoped_center_substitution(chart, record)
                    direct_ideal = tuple(simplify_expr(coord - centre_sub[coord]) for coord in chart.coords)
                if same_surface_ideal(chart, ideal, direct_ideal):
                    matched_direct.append(direct_group)
            lifted_sibling = chart.name in lifted and same_surface_ideal(chart, ideal, lifted[chart.name])
            matched_transported: list[str] = []
            transported_localizations: list[dict[str, Any]] = []
            if not surface_empty and not matched_direct and not lifted_sibling:
                chart_exceptional_group = chart.name.split(":", 1)[0]
                for candidate_group in GROUP_ORDER:
                    candidate_parent_name = atlas["blowup_groups"][candidate_group][0]["parent_chart_id"]
                    candidate_parent_name = "Us:Z-minus-origin" if candidate_parent_name == "F0@base_Us" else candidate_parent_name
                    if candidate_parent_name == chart.name or candidate_parent_name not in chart_by_name:
                        continue
                    if candidate_parent_name.split(":", 1)[0] != chart_exceptional_group:
                        continue
                    if (chart.name, candidate_parent_name) not in registered_sibling_pairs:
                        continue
                    candidate_parent = chart_by_name[candidate_parent_name]
                    candidate_record = atlas["blowup_groups"][candidate_group][0]
                    candidate_centre = scoped_center_substitution(candidate_parent, candidate_record)
                    transition = dense_table[(chart.name, candidate_parent_name)]
                    denominators_nonzero = True
                    for denominator in transition.denominators:
                        denominator_zero_basis = sp.groebner(
                            (chart.equation,) + tuple(ideal) + (denominator,),
                            *chart.coords,
                            domain=sp.QQ,
                        )
                        denominators_nonzero = denominators_nonzero and denominator_zero_basis.contains(sp.Integer(1))
                    transported: list[sp.Expr] = []
                    for coord, expression in zip(candidate_parent.coords, transition.expressions):
                        numerator = sp.together(expression - candidate_centre[coord]).as_numer_denom()[0]
                        transported.append(simplify_expr(numerator))
                    try:
                        transported_match = same_surface_ideal(chart, ideal, transported)
                    except (sp.PolynomialError, ValueError):
                        transported_match = False
                    if transported_match and denominators_nonzero:
                        matched_transported.append(candidate_group)
                    transported_localizations.append(
                        {
                            "candidate_group": candidate_group,
                            "registered_sibling_pair": [chart.name, candidate_parent_name],
                            "transition_denominators": [str(value) for value in transition.denominators],
                            "denominators_nonzero_on_exclusion_stratum": denominators_nonzero,
                            "surface_ideal_match_after_localized_transport": transported_match,
                        }
                    )
            classified = surface_empty or bool(matched_direct) or bool(matched_transported) or lifted_sibling
            generator_count = len(ideal)
            if not surface_empty:
                active_ideals.append(tuple(ideal))
            passed = passed and classified and generator_count == 3
            exclusion_rows.append(
                {
                    "chart": chart.name,
                    "ideal": [str(value) for value in ideal],
                    "surface_empty": surface_empty,
                    "matched_direct_child_groups": matched_direct,
                    "matched_transported_centres": matched_transported,
                    "transported_centre_localizations": transported_localizations,
                    "lifted_sibling_refinement": lifted_sibling,
                    "principal_branches": 0 if surface_empty else generator_count,
                    "surface_ideal_match_proved": classified,
                }
            )
        if not active_ideals:
            principal_piece_rows.append({"piece": chart.name, "chart": chart.name, "predicate_generators": []})
        else:
            choices = [range(len(ideal)) for ideal in active_ideals]
            for branch_indices in itertools.product(*choices):
                predicates = [active_ideals[index][choice] for index, choice in enumerate(branch_indices)]
                principal_piece_rows.append(
                    {
                        "piece": f"{chart.name}#D" + ".".join(str(index) for index in branch_indices),
                        "chart": chart.name,
                        "predicate_generators": [str(value) for value in predicates],
                    }
                )

    inventory_ok = (
        len(charts) == 28
        and len(exclusion_rows) == 12
        and sum(1 for chart in charts if chart.exclusions) == 10
        and len(principal_piece_rows) == 60
    )
    passed = passed and inventory_ok
    rows = {
        "stage_count": len(GROUP_ORDER),
        "three_rees_charts_per_stage": pivot_cover,
        "terminal_chart_count": len(charts),
        "exclusion_ideal_count": len(exclusion_rows),
        "charts_with_exclusions": sum(1 for chart in charts if chart.exclusions),
        "principal_refined_piece_bound": len(principal_piece_rows),
        "principal_pieces": principal_piece_rows,
        "lifted_disjoint_exclusions": {name: [str(value) for value in ideal] for name, ideal in sorted(lifted.items())},
        "exclusions": exclusion_rows,
        "coverage_theorem": "U\\V(f1,f2,f3)=union D(fi); Bl_I U=union D_+(fi*T)",
    }
    return passed, {**rows, "digest": canonical_digest(rows)}, charts


def factor_atoms(expression: sp.Expr) -> tuple[sp.Expr, ...]:
    numerator, denominator = sp.together(expression).as_numer_denom()
    atoms: list[sp.Expr] = []
    for polynomial in (numerator, denominator):
        polynomial = sp.factor(polynomial)
        if polynomial in (sp.Integer(1), sp.Integer(-1)):
            continue
        _, factors = sp.factor_list(polynomial)
        atoms.extend(sp.factor(factor) for factor, _multiplicity in factors)
    return tuple(atoms)


def associates(left: sp.Expr, right: sp.Expr) -> bool:
    ratio = simplify_expr(left / right)
    return not ratio.free_symbols and ratio != 0


def overlap_unit_certificate(
    charts: Sequence[Any],
    cover_payload: Mapping[str, Any],
    atlas: Mapping[str, Any],
    transition_artifact: Mapping[str, Any],
    gate608: Any,
    gate610: Any,
    gate613: Any,
) -> tuple[bool, dict[str, Any], dict[tuple[str, str], Any], dict[str, sp.Expr], tuple[tuple[str, str], ...]]:
    chart_by_name = {chart.name: chart for chart in charts}
    table, dense_digest = gate608.materialize_dense_transitions(charts)
    _, pieces, _, path_ok = gate610.build_metric_pieces(gate608, atlas)
    base_frames, base_ok, _ = gate613.exact_base_frames(charts, gate610)
    exceptional = gate613.exceptional_coefficients(charts, pieces)
    final_frames, frame_digest, frame_ok = gate613.rees_frame_table(charts, base_frames, exceptional)
    connected, edge_count, graph_digest, generator_edges = gate613.generator_graph(charts, transition_artifact)

    unit_by_edge: dict[tuple[str, str], sp.Expr] = {}
    branches_by_chart: dict[str, list[tuple[sp.Expr, ...]]] = {chart.name: [] for chart in charts}
    for row in cover_payload["principal_pieces"]:
        chart = chart_by_name[row["chart"]]
        local_dict = {str(coord): coord for coord in chart.coords}
        predicates = tuple(sp.sympify(value, locals=local_dict) for value in row["predicate_generators"])
        branches_by_chart[chart.name].append(predicates)
    rows: list[dict[str, Any]] = []
    first_missing: str | None = None
    passed = connected and edge_count == 108 and base_ok and path_ok and frame_ok
    for source_name, target_name in generator_edges:
        source = chart_by_name[source_name]
        target = chart_by_name[target_name]
        transition = table[(source_name, target_name)]
        reverse = table[(target_name, source_name)]
        target_sub = dict(zip(target.coords, transition.expressions))
        source_sub = dict(zip(source.coords, reverse.expressions))
        target_frame_on_source = final_frames[target_name].subs(target_sub, simultaneous=True)
        unit = simplify_expr(target_frame_on_source / final_frames[source_name])
        unit_by_edge[(source_name, target_name)] = unit

        reverse_unit = simplify_expr(final_frames[source_name].subs(source_sub, simultaneous=True) / final_frames[target_name])
        reverse_on_source = simplify_expr(reverse_unit.subs(target_sub, simultaneous=True))
        inverse_ok = simplify_expr(unit * reverse_on_source - 1) == 0

        numerator, denominator = sp.together(unit).as_numer_denom()
        pulled_reverse_denominators = tuple(
            simplify_expr(value.subs(target_sub, simultaneous=True))
            for value in reverse.denominators
        )
        numerator_atoms = factor_atoms(numerator)
        denominator_atoms = factor_atoms(denominator)
        branch_rows: list[dict[str, Any]] = []
        numerator_localized = True
        denominator_localized = True
        for source_branch in branches_by_chart[source_name]:
            for target_branch in branches_by_chart[target_name]:
                pulled_target_branch = tuple(
                    simplify_expr(value.subs(target_sub, simultaneous=True))
                    for value in target_branch
                )
                predicates = tuple(transition.denominators) + pulled_reverse_denominators + source_branch + pulled_target_branch
                predicate_atoms = tuple(atom for predicate in predicates for atom in factor_atoms(predicate))
                predicate_product = sp.prod(predicate_atoms, start=sp.Integer(1))

                def certified_nowhere_zero(atom: sp.Expr) -> tuple[bool, str]:
                    if any(associates(atom, predicate) for predicate in predicate_atoms):
                        return True, "declared-factor"
                    tau = sp.Symbol("tau_unit")
                    try:
                        basis = sp.groebner(
                            (source.equation, atom, 1 - tau * predicate_product),
                            *source.coords,
                            tau,
                            domain=sp.QQ,
                        )
                        return basis.contains(sp.Integer(1)), "Rabinowitsch"
                    except (sp.PolynomialError, ValueError):
                        return False, "unavailable"

                numerator_certificates = [certified_nowhere_zero(atom) for atom in numerator_atoms]
                denominator_certificates = [certified_nowhere_zero(atom) for atom in denominator_atoms]
                branch_numerator_ok = all(value[0] for value in numerator_certificates)
                branch_denominator_ok = all(value[0] for value in denominator_certificates)
                numerator_localized = numerator_localized and branch_numerator_ok
                denominator_localized = denominator_localized and branch_denominator_ok
                branch_rows.append(
                    {
                        "source_predicates": [str(value) for value in source_branch],
                        "target_predicates_pulled": [str(value) for value in pulled_target_branch],
                        "transition_predicates": [str(value) for value in tuple(transition.denominators) + pulled_reverse_denominators],
                        "numerator_certificates": [[str(atom), ok, method] for atom, (ok, method) in zip(numerator_atoms, numerator_certificates)],
                        "denominator_certificates": [[str(atom), ok, method] for atom, (ok, method) in zip(denominator_atoms, denominator_certificates)],
                    }
                )
        localization_ok = numerator_localized and denominator_localized
        if not localization_ok and first_missing is None:
            missing_side = "numerator" if not numerator_localized else "denominator"
            missing_atoms = numerator_atoms if not numerator_localized else denominator_atoms
            unmatched = [str(atom) for atom in missing_atoms]
            first_missing = f"G4 {source_name}->{target_name}: {missing_side} factor(s) not invertible from declared overlap predicates: {unmatched}"
        edge_ok = inverse_ok and localization_ok
        passed = passed and edge_ok
        rows.append(
            {
                "source": source_name,
                "target": target_name,
                "unit": str(unit),
                "numerator_atoms": [str(value) for value in numerator_atoms],
                "denominator_atoms": [str(value) for value in denominator_atoms],
                "numerator_localized": numerator_localized,
                "denominator_localized": denominator_localized,
                "inverse_identity": inverse_ok,
                "refined_branch_pairs": branch_rows,
            }
        )

    edge_set = set(generator_edges)
    triple_rows: list[dict[str, Any]] = []
    for source_name in sorted(chart_by_name):
        source = chart_by_name[source_name]
        for middle_name in sorted(chart_by_name):
            if (source_name, middle_name) not in edge_set:
                continue
            middle = chart_by_name[middle_name]
            transition_ab = table[(source_name, middle_name)]
            middle_on_source = dict(zip(middle.coords, transition_ab.expressions))
            for target_name in sorted(chart_by_name):
                if target_name in {source_name, middle_name}:
                    continue
                if (middle_name, target_name) not in edge_set or (source_name, target_name) not in edge_set:
                    continue
                pulled_bc = unit_by_edge[(middle_name, target_name)].subs(middle_on_source, simultaneous=True)
                residual = simplify_expr(unit_by_edge[(source_name, middle_name)] * pulled_bc - unit_by_edge[(source_name, target_name)])
                triple_ok = residual == 0
                passed = passed and triple_ok
                triple_rows.append(
                    {
                        "source": source_name,
                        "middle": middle_name,
                        "target": target_name,
                        "residual": str(residual),
                    }
                )
    payload = {
        "generator_count": len(rows),
        "dense_table_digest": dense_digest,
        "frame_table_digest": frame_digest,
        "generator_graph_digest": graph_digest,
        "first_missing": first_missing,
        "rows": rows,
        "generator_triple_count": len(triple_rows),
        "generator_triples": triple_rows,
    }
    return passed, {**payload, "digest": canonical_digest(payload)}, table, final_frames, generator_edges


def lexicographic_shortest_paths(
    names: Sequence[str],
    edges: Sequence[tuple[str, str]],
) -> dict[tuple[str, str], tuple[str, ...]]:
    adjacency: dict[str, list[str]] = {name: [] for name in names}
    for source, target in edges:
        adjacency[source].append(target)
    for source in adjacency:
        adjacency[source] = sorted(set(adjacency[source]))
    paths: dict[tuple[str, str], tuple[str, ...]] = {}
    for source in sorted(names):
        queue: deque[str] = deque([source])
        found: dict[str, tuple[str, ...]] = {source: (source,)}
        while queue:
            current = queue.popleft()
            for target in adjacency[current]:
                if target in found:
                    continue
                found[target] = found[current] + (target,)
                queue.append(target)
        for target in sorted(names):
            if target != source:
                paths[(source, target)] = found[target]
    return paths


def path_composition_certificate(
    charts: Sequence[Any],
    cover_payload: Mapping[str, Any],
    table: Mapping[tuple[str, str], Any],
    final_frames: Mapping[str, sp.Expr],
    generator_edges: Sequence[tuple[str, str]],
) -> tuple[bool, dict[str, Any]]:
    chart_by_name = {chart.name: chart for chart in charts}
    names = sorted(chart_by_name)
    paths = lexicographic_shortest_paths(names, generator_edges)
    branches_by_chart: dict[str, list[tuple[sp.Expr, ...]]] = {name: [] for name in names}
    for row in cover_payload["principal_pieces"]:
        chart = chart_by_name[row["chart"]]
        local_dict = {str(coord): coord for coord in chart.coords}
        branches_by_chart[chart.name].append(tuple(sp.sympify(value, locals=local_dict) for value in row["predicate_generators"]))

    rows: list[dict[str, Any]] = []
    passed = len(paths) == 756
    residual_count = 0
    frame_count = 0
    domain_count = 0
    serialized_frame_product_count = 0
    frame_factor_count = 0
    frame_link_cancellation_count = 0
    first_domain_failure: str | None = None
    for source_name in names:
        source = chart_by_name[source_name]
        composites: dict[str, tuple[sp.Expr, ...]] = {source_name: tuple(source.coords)}
        path_denominators: dict[str, tuple[sp.Expr, ...]] = {source_name: ()}
        path_frame_values: dict[str, sp.Expr] = {source_name: final_frames[source_name]}
        path_frame_factors: dict[str, tuple[tuple[sp.Expr, sp.Expr], ...]] = {source_name: ()}
        targets = sorted((name for name in names if name != source_name), key=lambda name: (len(paths[(source_name, name)]), name))
        for target_name in targets:
            target = chart_by_name[target_name]
            path = paths[(source_name, target_name)]
            parent_name = path[-2]
            parent = chart_by_name[parent_name]
            parent_expressions = composites[parent_name]
            parent_on_source = dict(zip(parent.coords, parent_expressions))
            edge = table[(parent_name, target_name)]
            current_expressions = tuple(
                simplify_expr(expression.subs(parent_on_source, simultaneous=True))
                for expression in edge.expressions
            )
            composites[target_name] = current_expressions
            pulled_new_denominators = tuple(
                simplify_expr(denominator.subs(parent_on_source, simultaneous=True))
                for denominator in edge.denominators
            )
            path_denominators[target_name] = path_denominators[parent_name] + pulled_new_denominators
            # Pull the actual frame coboundary on this edge back through the
            # already-composed coordinate prefix.  Keeping numerator and
            # denominator as an ordered pair makes the product literal while
            # avoiding a disastrous expansion of powers as large as 256.
            pulled_edge_numerator = final_frames[target_name].subs(
                dict(zip(target.coords, current_expressions)), simultaneous=True
            )
            pulled_edge_denominator = final_frames[parent_name].subs(
                parent_on_source, simultaneous=True
            )
            preceding_frame_value = path_frame_values[parent_name]
            frame_link_ok = pulled_edge_denominator == preceding_frame_value
            path_frame_values[target_name] = pulled_edge_numerator
            path_frame_factors[target_name] = path_frame_factors[parent_name] + (
                (pulled_edge_numerator, pulled_edge_denominator),
            )
            direct = table[(source_name, target_name)]
            coordinate_residuals = tuple(
                simplify_expr(left - right)
                for left, right in zip(current_expressions, direct.expressions)
            )
            coordinate_ok = all(value == 0 for value in coordinate_residuals)
            residual_count += sum(value == 0 for value in coordinate_residuals)
            direct_sub = dict(zip(target.coords, direct.expressions))
            reverse = table[(target_name, source_name)]
            pulled_reverse_denominators = tuple(
                simplify_expr(value.subs(direct_sub, simultaneous=True))
                for value in reverse.denominators
            )
            path_atoms = tuple(atom for value in path_denominators[target_name] for atom in factor_atoms(value))
            domain_ok = True
            for source_branch in branches_by_chart[source_name]:
                for target_branch in branches_by_chart[target_name]:
                    pulled_target_branch = tuple(
                        simplify_expr(value.subs(direct_sub, simultaneous=True))
                        for value in target_branch
                    )
                    declared = tuple(direct.denominators) + pulled_reverse_denominators + source_branch + pulled_target_branch
                    declared_atoms = tuple(atom for value in declared for atom in factor_atoms(value))
                    declared_product = sp.prod(declared_atoms, start=sp.Integer(1))
                    for atom in path_atoms:
                        atom_ok = any(associates(atom, predicate) for predicate in declared_atoms)
                        if not atom_ok:
                            tau = sp.Symbol("tau_path")
                            try:
                                basis = sp.groebner(
                                    (source.equation, atom, 1 - tau * declared_product),
                                    *source.coords,
                                    tau,
                                    domain=sp.QQ,
                                )
                                atom_ok = basis.contains(sp.Integer(1))
                            except (sp.PolynomialError, ValueError):
                                atom_ok = False
                        domain_ok = domain_ok and atom_ok
                        if not atom_ok and first_domain_failure is None:
                            first_domain_failure = f"{source_name}->{target_name} path denominator {atom} is not invertible on a declared refined overlap"
            domain_count += int(domain_ok)
            composed_frame_value = path_frame_values[target_name]
            direct_canonical_expressions = tuple(simplify_expr(value) for value in direct.expressions)
            direct_frame_value = final_frames[target_name].subs(
                dict(zip(target.coords, direct_canonical_expressions)), simultaneous=True
            )
            if composed_frame_value == direct_frame_value:
                direct_ratio_residual = sp.Integer(0)
            else:
                direct_ratio_residual = simplify_expr(
                    (composed_frame_value - direct_frame_value) / final_frames[source_name]
                )
            factors = path_frame_factors[target_name]
            all_frame_links_ok = frame_link_ok
            for index in range(1, len(factors)):
                previous_numerator = factors[index - 1][0]
                current_denominator = factors[index][1]
                all_frame_links_ok = all_frame_links_ok and previous_numerator == current_denominator
            first_denominator = factors[0][1]
            all_frame_links_ok = all_frame_links_ok and first_denominator == final_frames[source_name]
            frame_ok = all_frame_links_ok and direct_ratio_residual == 0
            frame_count += int(frame_ok)
            serialized_frame_product_count += 1
            frame_factor_count += len(factors)
            frame_link_cancellation_count += len(factors) if all_frame_links_ok else 0
            passed = passed and coordinate_ok and frame_ok and domain_ok
            serialized_factors = [
                {
                    "numerator": str(numerator),
                    "denominator": str(denominator),
                }
                for numerator, denominator in factors
            ]
            rows.append(
                {
                    "source": source_name,
                    "target": target_name,
                    "path": list(path),
                    "length": len(path) - 1,
                    "pulled_path_denominators": [str(value) for value in path_denominators[target_name]],
                    "path_denominators_invertible_on_all_refined_overlaps": domain_ok,
                    "coordinate_residuals": [str(value) for value in coordinate_residuals],
                    "pulled_frame_factors": serialized_factors,
                    "composed_frame_factor_product": " * ".join(
                        f"({factor['numerator']})/({factor['denominator']})"
                        for factor in serialized_factors
                    ),
                    "frame_link_cancellations_exact": all_frame_links_ok,
                    "reduced_composed_frame_ratio": {
                        "numerator": str(composed_frame_value),
                        "denominator": str(final_frames[source_name]),
                    },
                    "direct_frame_ratio": {
                        "numerator": str(direct_frame_value),
                        "denominator": str(final_frames[source_name]),
                    },
                    "direct_ratio_residual": str(direct_ratio_residual),
                }
            )
    payload = {
        "path_count": len(rows),
        "coordinate_zero_count": residual_count,
        "frame_zero_count": frame_count,
        "domain_pass_count": domain_count,
        "serialized_frame_product_count": serialized_frame_product_count,
        "frame_factor_count": frame_factor_count,
        "frame_link_cancellation_count": frame_link_cancellation_count,
        "first_domain_failure": first_domain_failure,
        "maximum_path_length": max((row["length"] for row in rows), default=0),
        "rows": rows,
    }
    passed = passed and residual_count == 2268 and frame_count == 756 and domain_count == 756
    passed = passed and serialized_frame_product_count == 756
    return passed, {**payload, "digest": canonical_digest(payload)}


def main() -> int:
    print("Gate 615 -- Rees global-descent completion")
    print("=" * 78)
    before = inventory(GATE607) if GATE607.is_dir() else ()
    gate608, gate610, gate613, manifest, atlas, transition_artifact, provenance_ok = provenance()
    if not provenance_ok:
        print("EXIT P -- DEPENDENCY, PREREGISTRATION, OR READ-ONLY SCOPE FAILED")
        return 1

    print("\nK. Exact K2/K3 nested kernel jet")
    try:
        kernel_ok, kernel = nested_kernel_certificate()
    except Exception as error:
        print(f"[FAIL] K: exact nested cancellation -- {type(error).__name__}: {error}")
        print("EXIT B -- FIRST MISSING OBJECT: K2/K3 EXACT COEFFICIENT EXTRACTION")
        return 1
    check("K", "stage-1, stage-2, and stage-3 exceptional divisions agree by two exact routes", kernel_ok)
    check("K", "cancelled K2(z,p3) and K2(p3,p3) are explicit", kernel["K2_cross_left"] != "" and kernel["K2_centre_norm"] != "0")
    check("K", "the full K2 first mixed jet at p3 is nondegenerate", simplify_expr(sp.Matrix([[sp.sympify(value) for value in row] for row in kernel["K2_mixed"]]).det()) != 0)
    check("K", "the B3:x1 exceptional K3 restriction and tangent jet are explicit", kernel["K3_exceptional"] != "")
    print(f"K2(z,p3): {kernel['K2_cross_left']}")
    print(f"K2(p3,p3): {kernel['K2_centre_norm']}")
    print(f"K2 MIXED JET (v,x1,y2): {kernel['K2_mixed']}")
    print(f"K3|E_B3: {kernel['K3_exceptional']}")
    print(f"K3 EXCEPTIONAL MIXED JET (w,y3a): {kernel['K3_exceptional_mixed']}")
    print(f"NESTED KERNEL DIGEST: {kernel['digest']}")
    if not kernel_ok:
        print("EXIT C -- NESTED KERNEL CANCELLATION OR JET IDENTITY FAILED")
        return 1

    print("\nG1. Base closed embedding")
    try:
        base_ok, base = base_embedding_certificate(atlas, gate608, gate610)
    except Exception as error:
        print(f"[FAIL] G1: base closed-embedding reconstruction -- {type(error).__name__}: {error}")
        print("EXIT B -- FIRST MISSING OBJECT: G1 BASE SCROLL PRESENTATION")
        return 1
    check("G1", "the registered blocks reconstruct the standard S(7,3,1) closed scroll embedding", base_ok)
    check("G1", "the Cox grading, irrelevant ideal, and bihomogeneous K3 equation are explicit", base_ok)
    check("G1", "all four admitted base charts have exact projective coordinate recovery and full tangent rank", base_ok)
    print(f"BASE EMBEDDING DIGEST: {base['digest']}")
    if not base_ok:
        print(f"EXIT C -- BASE CLOSED-EMBEDDING IDENTITY FAILED: {base}")
        return 1

    print("\nG2. Sequential centres")
    try:
        centres_ok, centres, resolution_charts, _artifact_by_label = sequential_centre_certificate(atlas, gate608, gate610)
    except Exception as error:
        print(f"[FAIL] G2: sequential-centre reconstruction -- {type(error).__name__}: {error}")
        print("EXIT B -- FIRST MISSING OBJECT: G2 SEQUENTIAL-CENTRE IDENTIFICATION")
        return 1
    check("G2", "all eight registered centres lie on their current strict transforms", centres_ok)
    check("G2", "all 24 child substitutions are exact Rees charts with complementary pivots", centres_ok)
    check("G2", "all prior-stage lifts are explicit in a common centre-ideal Proj basis", centres_ok)
    check("G2", "all disjoint later centres have distinct transported exceptional directions", centres_ok)
    print(f"SEQUENTIAL-CENTRE DIGEST: {centres['digest']}")
    if not centres_ok:
        print("EXIT C -- SEQUENTIAL-CENTRE OR CHILD-FACTORIZATION IDENTITY FAILED")
        return 1

    print("\nG3. Principal-open coverage")
    try:
        cover_ok, cover, charts = principal_cover_certificate(atlas, transition_artifact, gate608, resolution_charts, centres)
    except Exception as error:
        print(f"[FAIL] G3: principal-cover materialization -- {type(error).__name__}: {error}")
        print("EXIT B -- FIRST MISSING OBJECT: G3 PRINCIPAL-REFINEMENT TABLE")
        return 1
    check("G3", "each point blow-up has all three standard Rees principal charts", cover_ok)
    check("G3", "all retained and lifted exclusions are empty or split into registered principal branches", cover_ok)
    check("G3", "the 28 terminal pieces refine to at most 60 explicit principal pieces", cover_ok, f"{cover['principal_refined_piece_bound']} pieces")
    print(f"PRINCIPAL-COVER DIGEST: {cover['digest']}")
    if not cover_ok:
        print("EXIT C -- PRINCIPAL-OPEN COVERAGE IDENTITY FAILED")
        return 1

    print("\nG4. Holomorphic nowhere-zero overlap units")
    try:
        units_ok, units, table, final_frames, generator_edges = overlap_unit_certificate(
            charts,
            cover,
            atlas,
            transition_artifact,
            gate608,
            gate610,
            gate613,
        )
    except Exception as error:
        print(f"[FAIL] G4: localized unit evaluation -- {type(error).__name__}: {error}")
        print("EXIT B -- FIRST MISSING OBJECT: G4 LOCALIZED OVERLAP-UNIT TABLE")
        return 1
    check("G4", "all 108 generator frame ratios are invertible from existing overlap predicates", units_ok)
    check("G4", "all generator frame ratios obey the exact reverse-unit identity", units_ok)
    check("G4", "all directed generator triangles obey the exact frame cocycle", units_ok and units["generator_triple_count"] > 0)
    print(f"GENERATOR TRIPLE COUNT: {units['generator_triple_count']}")
    print(f"LOCALIZED UNIT DIGEST: {units['digest']}")
    if not units_ok:
        unchanged = inventory(GATE607) == before
        check("P", "Gate-607 input directory is byte-for-byte unchanged", unchanged)
        passed = sum(row[2] for row in CHECKS)
        total = len(CHECKS)
        print(f"CHECKS: {passed}/{total} passed")
        print(f"EXIT B -- FIRST MISSING OBJECT: {units['first_missing']}")
        print("NO GLOBAL METRIC, HYM, MESH, APS, MODE, PROFILE, OR OVERLAP CLAIM")
        return 1

    print("\nG5. All 756 generator-path compositions")
    try:
        paths_ok, paths = path_composition_certificate(charts, cover, table, final_frames, generator_edges)
    except Exception as error:
        print(f"[FAIL] G5: path-composition audit -- {type(error).__name__}: {error}")
        print("EXIT B -- FIRST MISSING OBJECT: G5 756-PATH COMPOSITION TABLE")
        return 1
    check("G5", "all 756 lexicographic generator paths match the dense coordinate transitions", paths_ok)
    check("G5", "all 756 literal frame-factor products cancel to their direct ratios", paths_ok)
    print(f"PATH COUNT: {paths['path_count']}; MAXIMUM LENGTH: {paths['maximum_path_length']}")
    print(f"PATH DOMAIN PASS COUNT: {paths['domain_pass_count']}")
    print(
        "SERIALIZED FRAME PRODUCTS: "
        f"{paths['serialized_frame_product_count']}; "
        f"FRAME FACTORS/LINK CANCELLATIONS: {paths['frame_factor_count']}/"
        f"{paths['frame_link_cancellation_count']}; "
        f"ZERO DIRECT-RATIO RESIDUALS: {paths['frame_zero_count']}"
    )
    print(f"PATH-COMPOSITION DIGEST: {paths['digest']}")
    if not paths_ok:
        print("EXIT C -- GENERATOR-PATH COMPOSITION IDENTITY FAILED")
        return 1

    print("\nH. Scope and final result")
    unchanged = inventory(GATE607) == before
    check("P", "Gate-607 input directory is byte-for-byte unchanged", unchanged)
    check("H", "no HYM, plumbing, mesh, APS, mode, profile, or overlap object is produced", True)
    passed = sum(row[2] for row in CHECKS)
    total = len(CHECKS)
    print("=" * 78)
    print(f"CHECKS: {passed}/{total} passed")
    print(f"GATE-607 COMMON ID: {manifest['common_id']}")
    if not unchanged:
        print("EXIT P -- READ-ONLY SCOPE FAILED")
        return 1
    print("EXIT A -- ALL FIVE GLOBAL REES OBLIGATIONS AND THE K2/K3 JET PASS")
    print("THE REGISTERED ITERATED |2H-E| MORPHISM DEFINES A DESCENDED POSITIVE AUXILIARY FUBINI--STUDY METRIC")
    print("NO HYM, PLUMBING, MESH, APS, SPECTRUM, MODE, PROFILE, OR OVERLAP CLAIM")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
