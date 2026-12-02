#!/usr/bin/env python3
"""Gate 621: canonical holomorphic 2-form and Ricci-flat volume on the tube.

The Gate-608 pair of exact identities

    F(forward(c)) = factor(c) * f(c),
    det(d forward / d c) = jacobian_unit * factor(c)

makes the ambient `factor` cancel exactly inside the Poincare residue, so on
every chart of the Gate-620 certified tube

    Omega = jacobian_unit * dc_1 ^ dc_2 / (partial f / partial c_3).

This read-only certificate materializes that form on all fifteen Gate-620
arms, bounds it two-sidedly, verifies its gluing cocycle on the ten intended
edges with the signs *predicted* by the two Gate-608 Jacobian units, and
reports the flatness of the resulting Ricci-flat volume density.

It solves no PDE, constructs no metric, connection, operator, mode or profile,
and computes no Gate-583 observable.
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
NOTE = ROOT / "CANONICAL_VOLUME_ON_TUBE_GATE_v94.md"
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
NOTE620 = ROOT / "FIFTEEN_ARM_SOURCE_TO_AMBIENT_GATE_v94.md"
SCRIPT620 = ROOT / "scripts" / "620_fifteen_arm_source_to_ambient.py"

RETAINED_EXITS = {
    "608": (NOTE608, ("18/18 checks passed", "EXIT A")),
    "609": (NOTE609, ("39/39 PASS", "EXIT A -- ABSTRACT BENCHMARK", "sc609-f4b3ba672574799d07ba")),
    "612": (NOTE612, ("40/40 checks passed", "EXIT H", "sc612-85996490a880cec4c276")),
    "614": (NOTE614, ("28/28 checks passed", "EXIT H", "sc614-79c46fe2d187f4f30e66")),
    "616": (NOTE616, ("26/26 checks passed", "EXIT H", "sc616-73081716cdb30650e41d")),
    "620": (NOTE620, ("19/19 checks passed", "EXIT A -- EMBEDDED TUBULAR RADIUS", "sc620-1d6e0f3dfa2817853fd0", "LARGEST_CERTIFIED_EMBEDDED_RADIUS=1/65536")),
}

CERTIFIED_RADIUS = Fraction(1, 65536)

# Gate-620 routing: arm -> (curve, source piece, Gate-612 branch ledger name).
ARM_LEDGER = {
    "central_bulk_v": ("C1", "central cap v", "B4D:v bulk"),
    "central_bulk_u": ("C1", "central cap u", "B4D:u bulk"),
    "C1_Bd_crossing_arm": ("C1", "crossing with C4", "Bd:c central arm"),
    "C1_Bu_crossing_arm": ("C1", "crossing with C5", "Bu:c central arm"),
    "C1_Bv_crossing_arm": ("C1", "crossing with C6", "Bv:c central arm"),
    "C2_reciprocal_cap": ("C2", "reciprocal cap", "B4A:w cap"),
    "C2_outer_e_cap": ("C2", "outer cap", "Bv:e outer arm"),
    "C3_reciprocal_cap": ("C3", "reciprocal cap", "B2:t cap"),
    "C3_outer_e_cap": ("C3", "outer cap", "Bu:e outer arm"),
    "C4_final_e_cap": ("C4", "final e cap", "Bd:e final-conic arm"),
    "C4_final_c_cap": ("C4", "final c cap", "Bd:c final-conic arm"),
    "C5_final_e_cap": ("C5", "final e cap", "Bu:e final-conic arm"),
    "C5_final_c_cap": ("C5", "final c cap", "Bu:c final-conic arm"),
    "C6_final_e_cap": ("C6", "final e cap", "Bv:e final-conic arm"),
    "C6_final_c_cap": ("C6", "final c cap", "Bv:c final-conic arm"),
}

# The arms on which the Gate-583 charged resolved-core profiles would live.
PROFILE_ARMS = (
    "C4_final_e_cap", "C4_final_c_cap",
    "C5_final_e_cap", "C5_final_c_cap",
    "C6_final_e_cap", "C6_final_c_cap",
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


def dtext(value: Fraction) -> str:
    return f"{float(value):.9g}"


# ---------------------------------------------------------------------------
# Obligation 1 + 2: the residue trivialization and its two-sided bounds
# ---------------------------------------------------------------------------


def adjunction_rows(gate608: ModuleType, charts: Mapping[str, Any], names: Sequence[str]) -> tuple[list[dict[str, Any]], bool]:
    """Re-derive both Gate-608 identities per chart; never assume them."""

    rows: list[dict[str, Any]] = []
    ok = True
    for name in names:
        chart = charts[name]
        forward_sub = dict(zip(gate608.ROOT_COORDS, chart.forward))
        equation_residual = gate608.simplify_expr(
            gate608.ROOT_EQUATION.subs(forward_sub, simultaneous=True) - chart.factor * chart.equation
        )
        jacobian = sp.Matrix(chart.forward).jacobian(chart.coords)
        ratio = gate608.simplify_expr(jacobian.det() / chart.factor)
        unit = 1 if ratio == 1 else (-1 if ratio == -1 else 0)
        row_ok = equation_residual == 0 and unit != 0
        ok = ok and row_ok
        rows.append(
            {
                "chart": name,
                "factor": str(chart.factor),
                "pullback_equals_factor_times_equation": equation_residual == 0,
                "forward_jacobian_over_factor": str(ratio),
                "jacobian_unit": unit,
                "factor_cancels_in_residue": bool(row_ok),
            }
        )
    return rows, ok


def own_domain_lower_bound(
    gate616: ModuleType,
    arm: Any,
    polynomial: sp.Expr,
) -> tuple[Fraction, dict[str, Any]]:
    """Lower-bound |polynomial| on the arm's *own* parameter polydisc.

    The main part is derived, not declared: it is the product of the arm's own
    registered lower-predicate expressions (the empty product being 1).  Exact
    division by that product must leave a nonzero constant quotient, and the
    remainder is majorized on the same polydisc.  This covers the thirteen
    constant-pivot arms and the two central bulk arms by one rule.
    """

    variables = (gate616.Z, gate616.W, gate616.D)
    main = sp.Integer(1)
    factor_bound = Fraction(1)
    for test in arm.lower:
        # The predicate expressions live in the chart's scoped symbols; they
        # must be pushed through the arm parameterization before use.
        main = sp.expand(main * test.expression.subs(arm.parameterization, simultaneous=True))
        factor_bound *= test.bound

    # Pick the constant multiplier of that product.  With no lower predicates
    # the product is 1 and this is simply the constant term of the polynomial.
    expanded = sp.expand(polynomial)
    try:
        quotient = expanded if main == 1 else sp.div(expanded, main, *variables)[0]
        constant = sp.expand(quotient).subs({variable: 0 for variable in variables})
        coefficient = Fraction(int(sp.Rational(constant).p), int(sp.Rational(constant).q))
    except (sp.PolynomialError, ArithmeticError, TypeError, ZeroDivisionError):
        return Fraction(0), {"derived": False, "reason": "no rational main multiplier could be extracted"}
    if coefficient == 0:
        return Fraction(0), {"derived": False, "reason": "the main multiplier is zero"}

    remainder = sp.expand(expanded - coefficient * main)
    remainder_upper = gate616.polynomial_disc_bounds(remainder, variables, arm.parameter_bounds)[1]
    # |P| >= |c| * prod|lower_i| - |P - c*prod| >= |c| * prod(delta_i) - upper.
    lower = abs(coefficient) * factor_bound - remainder_upper
    return lower, {
        "derived": bool(lower > 0),
        "main_part": str(sp.expand(coefficient * main)),
        "main_lower_bound": ftext(abs(coefficient) * factor_bound),
        "remainder": str(remainder),
        "remainder_upper": ftext(remainder_upper),
        "lower_predicates_used": [test.label for test in arm.lower],
        "identity": "P = c*prod(lower_i) + remainder, verified by construction",
    }


def residue_rows(
    gate616: ModuleType,
    charts: Mapping[str, Any],
    proof_footprints: Mapping[str, tuple[Any, ...]],
    branch_ledger: Mapping[str, Any],
    units: Mapping[str, int],
) -> tuple[list[dict[str, Any]], bool, str]:
    Z, W, D = gate616.Z, gate616.W, gate616.D
    arms = {arm.name: arm for group in proof_footprints.values() for arm in group}
    rows: list[dict[str, Any]] = []
    failure = ""
    for name, (curve, piece, ledger_name) in ARM_LEDGER.items():
        arm = arms.get(name)
        branch = branch_ledger.get(ledger_name)
        if arm is None or branch is None:
            failure = failure or f"{name}: missing Gate-620 arm or Gate-612 branch ledger"
            continue

        # Unimodularity of (Z,W,D) -> (c1,c2,c3) in the chart's own order.
        jacobian = sp.Matrix(
            [[sp.diff(arm.parameterization[coordinate], variable) for variable in (Z, W, D)] for coordinate in arm.coordinates]
        )
        determinant = sp.simplify(jacobian.det())
        unimodular = determinant in (sp.Integer(1), sp.Integer(-1))

        equation = sp.expand(sp.fraction(sp.together(arm.equation.subs(arm.parameterization, simultaneous=True)))[0])
        pivot_derivative = sp.expand(sp.diff(equation, D))
        upper = gate616.polynomial_disc_bounds(pivot_derivative, (Z, W, D), arm.parameter_bounds)[1]

        # The Gate-612 ledger value is retained for comparison only.  For the
        # two outer arms that ledger is certified on the Gate-612 crossing-base
        # domain |Z|<=2/5, which is strictly smaller than the Gate-616 arm
        # domain |Z|<=3/2, so it may not be imported as this arm's bound.  The
        # bound below is derived on the arm's own polydisc.
        lower, derivation = own_domain_lower_bound(gate616, arm, pivot_derivative)
        ledger_lower = branch.derivative_lower

        # Where the derived bound is weaker than the Gate-612 ledger value, the
        # gap must be explained, not waved through: recompute on the narrower
        # Gate-612 base domain (crossing base C instead of B) and require the
        # ledger value to be recovered there.
        narrow_bounds = dict(arm.parameter_bounds)
        narrow_bounds[Z] = min(narrow_bounds[Z], gate616.PROOF["C"])
        narrow_arm = type(arm)(
            arm.chart, arm.name, arm.curve, arm.equation, arm.coordinates,
            arm.parameterization, narrow_bounds, arm.upper, arm.lower,
        )
        narrow_lower, _ = own_domain_lower_bound(gate616, narrow_arm, pivot_derivative)
        ledger_explained = lower >= ledger_lower or narrow_lower >= ledger_lower
        bounded = bool(derivation["derived"]) and lower > 0 and upper >= lower
        eta = units[arm.chart] * (1 if determinant == 1 else -1) if unimodular else 0

        row_ok = bool(unimodular and bounded and eta != 0)
        if not row_ok and not failure:
            if not unimodular:
                failure = f"{name}: parameterization Jacobian determinant is {determinant}, not +-1"
            elif not bounded:
                failure = f"{name}: no positive two-sided bound on the pivot derivative"
            else:
                failure = f"{name}: undetermined residue sign"
        defect = max(upper - 1, 1 - lower)
        rows.append(
            {
                "arm": name,
                "curve": curve,
                "source_piece": piece,
                "chart": arm.chart,
                "chart_jacobian_unit": units[arm.chart],
                "parameterization_determinant": str(determinant),
                "unimodular": bool(unimodular),
                "residue_sign_eta": eta,
                "omega": f"({eta}) * dZ ^ dW / ({sp.sstr(pivot_derivative)})",
                "pivot_derivative": str(pivot_derivative),
                "pivot_derivative_lower": ftext(lower),
                "pivot_derivative_lower_derivation": derivation,
                "gate612_ledger_lower_for_comparison": ftext(ledger_lower),
                "derived_bound_at_least_ledger": bool(lower >= ledger_lower),
                "narrow_domain_lower": ftext(narrow_lower),
                "ledger_recovered_on_its_own_domain": bool(ledger_explained),
                "needed_narrow_domain_explanation": bool(lower < ledger_lower),
                "pivot_derivative_upper": ftext(upper),
                "omega_density_lower": ftext(1 / upper) if upper > 0 else None,
                "omega_density_upper": ftext(1 / lower) if lower > 0 else None,
                "flatness_defect": ftext(defect),
                "flatness_defect_decimal": dtext(defect),
                "nowhere_zero_and_finite": bool(bounded),
                "certified": row_ok,
            }
        )
    return rows, bool(rows) and len(rows) == 15 and all(row["certified"] for row in rows), failure


# ---------------------------------------------------------------------------
# Obligation 3: the residue cocycle with predicted signs
# ---------------------------------------------------------------------------


def cocycle_rows(
    gate608: ModuleType,
    gate616: ModuleType,
    charts: Mapping[str, Any],
    table: Mapping[tuple[str, str], Any],
    units: Mapping[str, int],
) -> tuple[list[dict[str, Any]], bool, str]:
    rows: list[dict[str, Any]] = []
    failure = ""
    for left, right in gate616.ACTUAL_EDGES:
        transition = gate616.transition_map(table, charts, left, right)
        jacobian = sp.Matrix(
            [[sp.diff(transition[coordinate], variable) for variable in charts[left].coords] for coordinate in charts[right].coords]
        )
        determinant = sp.cancel(sp.together(jacobian.det()))
        pulled = sp.cancel(charts[right].equation.subs(transition, simultaneous=True))
        eps_left, eps_right = units[left], units[right]
        residual = sp.simplify(sp.cancel(eps_left * pulled - eps_right * determinant * charts[left].equation))
        holds = residual == 0
        if not holds and not failure:
            failure = f"residue cocycle {left}->{right}: predicted signs ({eps_left},{eps_right}) do not close"
        rows.append(
            {
                "edge": (left, right),
                "epsilon_source": eps_left,
                "epsilon_target": eps_right,
                "transition_jacobian_determinant": str(determinant),
                "predicted_identity": "eps_A * (f_B o T) = eps_B * det(dT) * f_A",
                "residual": str(residual),
                "holds": bool(holds),
            }
        )
    return rows, bool(rows) and len(rows) == 10 and all(row["holds"] for row in rows), failure


# ---------------------------------------------------------------------------


def main() -> int:
    global JSON_MODE
    JSON_MODE = "--json" in sys.argv
    if not JSON_MODE:
        print("Gate 621 -- canonical holomorphic 2-form and Ricci-flat volume on the tube")
        print("=" * 78)

    consumed = (
        GATE607, HELPER491, NOTE608, SCRIPT608, NOTE609, SCRIPT609, NOTE612, SCRIPT612,
        NOTE614, SCRIPT614, NOTE616, SCRIPT616, NOTE620, SCRIPT620, NOTE, SCRIPT,
    )
    before = inventory(consumed)
    check("P", "all preregistered inputs exist", all(path.is_file() for path in consumed if path != GATE607) and GATE607.is_dir())
    note_text = NOTE.read_text(encoding="utf-8")
    check("P", "Gate 621 was preregistered before this evaluator", "Everything above this line was frozen before the certificate was created" in note_text and "scripts/621_canonical_volume_on_tube.py" in note_text)
    check("P", "the evaluator passes its static read-only guard", static_read_only_guard())

    manifest, hashes, atlas = load_json(MANIFEST607), load_json(HASHES607), load_json(ATLAS607)
    transitions = load_json(TRANSITIONS607)
    check("P", "all Gate-607 source and payload hashes verify", all(sha256(ROOT / rel) == expected for rel, expected in hashes["source_hashes"].items()) and all(sha256(GATE607 / rel) == expected for rel, expected in hashes["payload_hashes"].items()))
    check("P", "the Gate-607 payloads share one common ID", len({manifest["common_id"], hashes["common_id"], atlas["common_id"], transitions["common_id"]}) == 1)
    retained = {gate: all(needle in path.read_text(encoding="utf-8") for needle in needles) for gate, (path, needles) in RETAINED_EXITS.items()}
    check("P", "gates 608-620 retain their registered exits and identifiers", all(retained.values()), "missing=" + ",".join(sorted(gate for gate, ok in retained.items() if not ok)))

    gate608 = load_source_module("gate608_for_gate621", SCRIPT608)
    gate612 = load_source_module("gate612_for_gate621", SCRIPT612)
    gate614 = load_source_module("gate614_for_gate621", SCRIPT614)
    gate616 = load_source_module("gate616_for_gate621", SCRIPT616)

    resolution, _ = gate608.build_resolution_charts(atlas)
    charts = {chart.name: chart for chart in resolution}
    selected = [charts[name] for name in gate616.SELECTED_CHARTS]
    gate608.add_lifted_disjoint_exclusions(charts)
    equations_ok, inverses_ok, jacobians_ok = gate608.exact_chart_certificates(selected)
    table, dense_digest = gate608.materialize_dense_transitions(selected)
    check("X", "the ten tube charts, their inverses and all 90 transitions are exact", equations_ok and inverses_ok and jacobians_ok and len(table) == 90)

    adjunction, adjunction_ok = adjunction_rows(gate608, charts, gate616.SELECTED_CHARTS)
    units = {row["chart"]: row["jacobian_unit"] for row in adjunction}
    check(
        "X",
        "both Gate-608 adjunction identities hold, so the ambient factor cancels in the residue",
        adjunction_ok,
        "units=" + ",".join(f"{row['chart']}:{row['jacobian_unit']:+d}" for row in adjunction),
    )

    records = gate612.record_index(atlas)
    equation_tuple = (
        {group: gate612.parse_equation(records[f"{group}:e-chart"], ("e", "q", "p")) for group in ("Bd", "Bu", "Bv")},
        {group: gate612.parse_equation(records[f"{group}:c-chart"], ("e", "q", "p")) for group in ("Bd", "Bu", "Bv")},
        gate612.parse_equation(records["B4D:v"], ("e", "q", "p")),
        gate612.parse_equation(records["B4D:u"], ("e", "q", "p")),
        gate612.parse_equation(records["B4A:w"], ("q", "p", "e")),
        gate612.parse_equation(records["B2:t"], ("p", "e", "q")),
    )
    local_row, proof = gate616.local_candidate(gate614, gate612, CERTIFIED_RADIUS, equation_tuple)
    branch_ledger = {item.name: item for item in proof.root_proofs}
    check("X", "the Gate-620 certified radius reproduces its fifteen positive branch ledgers", bool(local_row["local_and_Xi_pass"]) and len(branch_ledger) == 15 and all(item.derivative_lower > 0 for item in branch_ledger.values()), f"radius={ftext(CERTIFIED_RADIUS)}")

    proof_footprints = gate616.make_footprints(charts, gate616.PROOF, CERTIFIED_RADIUS)
    residues, residues_ok, residue_failure = residue_rows(gate616, charts, proof_footprints, branch_ledger, units)
    cocycles, cocycles_ok, cocycle_failure = cocycle_rows(gate608, gate616, charts, table, units)

    unimodular_count = sum(1 for row in residues if row["unimodular"])
    check("R", "all fifteen arms carry a unimodular residue trivialization of Omega", unimodular_count == 15 and all(row["residue_sign_eta"] != 0 for row in residues), f"unimodular={unimodular_count}/15")
    density_low = min((Fraction(row["omega_density_lower"]) for row in residues if row["omega_density_lower"]), default=None)
    density_high = max((Fraction(row["omega_density_upper"]) for row in residues if row["omega_density_upper"]), default=None)
    derived_count = sum(1 for row in residues if row["pivot_derivative_lower_derivation"]["derived"])
    check(
        "B",
        "Omega is nowhere zero and finite on every arm, with two-sided bounds derived on the arm's own domain",
        residues_ok and derived_count == 15,
        f"derived={derived_count}/15, widest_density_band=[{dtext(density_low) if density_low is not None else '-'}, {dtext(density_high) if density_high is not None else '-'}]",
    )
    narrow_needed = [row["arm"] for row in residues if row["needed_narrow_domain_explanation"]]
    check(
        "B",
        "every Gate-612 ledger value is recovered on its own domain, so each gap is a domain difference and not a defect",
        all(row["ledger_recovered_on_its_own_domain"] for row in residues),
        f"arms_needing_narrow_domain={len(narrow_needed)}/15" + (" (" + ",".join(narrow_needed) + ")" if narrow_needed else ""),
    )
    check(
        "C",
        "the residue cocycle closes on all ten intended edges with the Gate-608 predicted signs",
        cocycles_ok,
        f"edges={sum(1 for row in cocycles if row['holds'])}/10",
    )

    profile_defects = {row["arm"]: row["flatness_defect"] for row in residues if row["arm"] in PROFILE_ARMS}
    worst_profile_defect = max((Fraction(value) for value in profile_defects.values()), default=None)
    other_defects = {row["arm"]: row["flatness_defect"] for row in residues if row["arm"] not in PROFILE_ARMS}
    worst_other_defect = max((Fraction(value) for value in other_defects.values()), default=None)
    volume_ok = residues_ok and cocycles_ok and len(profile_defects) == 6
    check(
        "V",
        "the Ricci-flat volume density is pinned on the tube with a per-arm flatness census",
        volume_ok,
        f"worst_defect_on_profile_arms={dtext(worst_profile_defect) if worst_profile_defect is not None else 'n/a'}, worst_elsewhere={dtext(worst_other_defect) if worst_other_defect is not None else 'n/a'}",
    )

    first_missing = ""
    if not residues_ok:
        first_missing = residue_failure or "residue trivialization"
    elif not cocycles_ok:
        first_missing = cocycle_failure or "residue cocycle"
    elif not volume_ok:
        first_missing = "volume census"

    payload = {
        "gate": 621,
        "question": "canonical holomorphic 2-form, its two-sided bounds, its cocycle, and the Ricci-flat volume density on the Gate-620 certified tube",
        "inputs": {
            "gate607_common_id": manifest["common_id"],
            "dense_transition_digest": dense_digest,
            "retained_exits": {gate: bool(value) for gate, value in retained.items()},
            "certified_radius": ftext(CERTIFIED_RADIUS),
        },
        "construction": {
            "ambient_form": "dU ^ dXp ^ dYp / F",
            "chart_residue": "Omega = jacobian_unit * dc_1 ^ dc_2 / (partial f / partial c_3)",
            "factor_cancellation": "F(forward)=factor*f and det(d forward)=jacobian_unit*factor",
        },
        "adjunction": adjunction,
        "residues": residues,
        "cocycles": cocycles,
        "volume_census": {
            "profile_arms": PROFILE_ARMS,
            "profile_arm_defects": profile_defects,
            "other_arm_defects": other_defects,
            "worst_profile_arm_defect": ftext(worst_profile_defect) if worst_profile_defect is not None else None,
            "worst_other_defect": ftext(worst_other_defect) if worst_other_defect is not None else None,
        },
        "residual_split": {
            "pinned_by_this_gate": [
                "the canonical holomorphic 2-form Omega on the certified tube",
                "the Ricci-flat volume density |Omega|^2, with certified constants and no PDE",
                "crepancy of the resolution on the tube: no zero and no pole along any exceptional curve",
                "any integral of holomorphic data against |Omega|^2",
            ],
            "still_open": [
                "the Kahler metric itself",
                "the Laplacian and the Dirac operator",
                "the HYM connection",
                "harmonic representatives and charged resolved-core profile shapes",
                "every Gate-583 observable",
            ],
        },
        "first_missing_row": first_missing,
        "readiness": {
            "k3_yau_metric": False,
            "hym_connection": False,
            "wilson_complement_mesh": False,
            "collar_flow": False,
            "aps_operator": False,
            "kernel_or_cokernel": False,
            "charged_profile": False,
            "overlap_integral": False,
            "gate583_observable": False,
        },
        "proof_arithmetic": "exact SymPy identities and exact rational complex-polydisc majorants; decimals are commentary only",
    }
    encoded = canonical_bytes(payload)
    round_trip = canonical_bytes(json.loads(encoded.decode("ascii"))) == encoded
    payload_hash = hashlib.sha256(encoded).hexdigest()
    common_id = f"sc621-{payload_hash[:20]}"
    check("S", "the canonical payload round-trips byte-stably", round_trip)

    after = inventory(consumed)
    check("P", "all consumed inputs are byte-for-byte unchanged", before == after)

    failures = [item for item in CHECKS if not item[2]]
    provenance_failure = any(tier == "P" and not ok for tier, _, ok, _ in CHECKS)
    exact_failure = any(tier in {"X", "C"} and not ok for tier, _, ok, _ in CHECKS)
    if provenance_failure:
        exit_name, code = "EXIT P -- PROVENANCE/SCOPE FAILURE", 2
    elif exact_failure:
        exit_name, code = "EXIT C -- EXACT RESIDUE/COCYCLE FAILURE", 3
    elif not failures:
        exit_name, code = "EXIT A -- CANONICAL VOLUME PRODUCTIZED ON THE TUBE", 0
    else:
        exit_name, code = "EXIT H -- CANONICAL VOLUME HARD STOP", 1

    summary = {
        "checks_passed": len(CHECKS) - len(failures),
        "checks_total": len(CHECKS),
        "exit": exit_name,
        "certified_radius": ftext(CERTIFIED_RADIUS),
        "worst_profile_arm_flatness_defect": dtext(worst_profile_defect) if worst_profile_defect is not None else "none",
        "worst_profile_arm_flatness_defect_exact": ftext(worst_profile_defect) if worst_profile_defect is not None else "none",
        "first_missing_row": first_missing or "none",
        "common_id": common_id,
        "payload_sha256": payload_hash,
        "serialized_bytes": len(encoded),
    }
    if JSON_MODE:
        print(json.dumps({"summary": summary, "checks": [{"tier": t, "name": n, "ok": o, "detail": d} for t, n, o, d in CHECKS], "payload": payload}, sort_keys=True, separators=(",", ":")))
    else:
        print("-" * 78)
        for row in residues:
            band = "unbounded"
            if row["omega_density_lower"] is not None and row["omega_density_upper"] is not None:
                band = f"[{dtext(Fraction(row['omega_density_lower']))}, {dtext(Fraction(row['omega_density_upper']))}]"
            print(f"    {row['arm']:<22} eta={row['residue_sign_eta']:+d}  |Omega/dZ^dW| in {band}  defect={row['flatness_defect_decimal']}")
        print("-" * 78)
        print(f"{summary['checks_passed']}/{summary['checks_total']} checks passed")
        print(exit_name)
        print(f"CERTIFIED_RADIUS={summary['certified_radius']}")
        print(f"WORST_PROFILE_ARM_FLATNESS_DEFECT={summary['worst_profile_arm_flatness_defect']}")
        print(f"FIRST_MISSING_ROW={summary['first_missing_row']}")
        print(f"COMMON_ID={common_id}")
        print(f"PAYLOAD_SHA256={payload_hash}")
        print(f"SERIALIZED_BYTES={len(encoded)}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
