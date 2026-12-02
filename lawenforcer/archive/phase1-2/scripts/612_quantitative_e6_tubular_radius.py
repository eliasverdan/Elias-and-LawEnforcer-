#!/usr/bin/env python3
"""Gate 612: rigorous quantitative tubular radius for the embedded E6 tree.

The certificate is read-only.  Exact SymPy identities establish the finite
tube atlas and nonlinear correction.  All quantitative decisions use exact
``Fraction`` majorants (complex-disc outward bounds), scalar
Rouche/Krawczyk enclosures, and rational derivative margins.  Floating point
values are printed only as human-readable renderings of already-decided exact
inequalities.
"""

from __future__ import annotations

import ast
import hashlib
import importlib.util
import json
import math
import os
import sys
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path
from types import ModuleType
from typing import Any, Iterable, Mapping, Sequence

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.dont_write_bytecode = True

import sympy as sp


ROOT = Path(__file__).resolve().parents[1]
NOTE = ROOT / "QUANTITATIVE_E6_TUBULAR_RADIUS_GATE_v94.md"
SCRIPT = Path(__file__).resolve()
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

B = Fraction(5, 4)
CROSSING_BASE = Fraction(1, 3)
DELTA = Fraction(1, 4)
CUTOFF_ZERO = Fraction(1, 2)
CUTOFF_ONE = Fraction(2, 3)
RADIUS_LADDER = tuple(Fraction(1, 2**power) for power in range(6, 21, 2))
SELECTED_CHARTS = (
    "B4D:v",
    "B4D:u",
    "B4A:w",
    "B2:t",
    "Bd:e-chart",
    "Bd:c-chart",
    "Bu:e-chart",
    "Bu:c-chart",
    "Bv:e-chart",
    "Bv:c-chart",
)
NERVE_EDGES = (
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
SIGMA = {"Bd": -1, "Bu": 1, "Bv": 1}

CHECKS: list[tuple[str, str, bool, str]] = []
JSON_MODE = False


def check(tier: str, name: str, condition: Any, detail: str = "") -> bool:
    ok = bool(condition)
    CHECKS.append((tier, name, ok, detail))
    if not JSON_MODE:
        suffix = f" -- {detail}" if detail else ""
        print(f"[{'PASS' if ok else 'FAIL'}] {tier}: {name}{suffix}")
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
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    forbidden_names = {
        "remove",
        "unlink",
        "rename",
        "replace",
        "rmdir",
        "mkdir",
        "makedirs",
        "removedirs",
    }
    forbidden_attrs = {
        "write_text",
        "write_bytes",
        "touch",
        "unlink",
        "rename",
        "replace",
        "mkdir",
        "rmdir",
        "dump",
        "save",
        "savez",
        "savez_compressed",
    }
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        if isinstance(node.func, ast.Name) and node.func.id in forbidden_names:
            return False
        if isinstance(node.func, ast.Attribute) and node.func.attr in forbidden_attrs:
            return False
        if isinstance(node.func, ast.Name) and node.func.id == "open":
            if len(node.args) >= 2 and isinstance(node.args[1], ast.Constant):
                if any(flag in str(node.args[1].value) for flag in "wax+"):
                    return False
            for keyword in node.keywords:
                if keyword.arg == "mode" and isinstance(keyword.value, ast.Constant):
                    if any(flag in str(keyword.value.value) for flag in "wax+"):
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


def simplify_expr(expression: sp.Expr) -> sp.Expr:
    return sp.cancel(sp.factor(expression))


def record_index(atlas: Mapping[str, Any]) -> dict[str, dict[str, Any]]:
    return {
        item["label"]: item
        for group in atlas["blowup_groups"].values()
        for item in group
    }


def transition_index(transitions: Mapping[str, Any]) -> dict[tuple[str, str], dict[str, Any]]:
    return {
        (item["source"], item["target"]): item
        for group in transitions["groups"].values()
        for item in group["directed_transition_maps"]
    }


def parse_equation(record: Mapping[str, Any], standard_names: Sequence[str]) -> sp.Expr:
    if len(record["child_coordinates"]) != len(standard_names):
        raise ArithmeticError(f"{record['label']}: coordinate arity changed")
    old = {name: sp.Symbol(name) for name in record["child_coordinates"]}
    new = {old[name]: sp.Symbol(standard) for name, standard in zip(record["child_coordinates"], standard_names)}
    expression = sp.sympify(record["child_equation"], locals={str(symbol): symbol for symbol in old.values()})
    return sp.expand(expression.xreplace(new))


def effective_final_attachment(record: Mapping[str, Any]) -> dict[str, sp.Expr]:
    names = set(record["parent_coordinates"]) | set(record["child_coordinates"])
    names.update(record["translation_before_blowup"])
    symbols = {name: sp.Symbol(name) for name in names}
    translated = {
        symbols[key]: sp.sympify(value, locals=symbols)
        for key, value in record["substitution"].items()
    }
    return {
        key: simplify_expr(sp.sympify(value, locals=symbols).subs(translated, simultaneous=True))
        for key, value in record["translation_before_blowup"].items()
    }


def as_fraction(value: sp.Expr | int | Fraction) -> Fraction:
    if isinstance(value, Fraction):
        return value
    rational = sp.Rational(value)
    return Fraction(int(rational.p), int(rational.q))


def fraction_text(value: Fraction) -> str:
    return f"{value.numerator}/{value.denominator}"


def decimal_text(value: Fraction) -> str:
    return f"{float(value):.9e}"


def poly_upper(expression: sp.Expr, variables: Sequence[sp.Symbol], bounds: Mapping[sp.Symbol, Fraction]) -> Fraction:
    """Exact outward complex-polydisc majorant by the triangle inequality."""

    polynomial = sp.Poly(sp.expand(expression), *variables, domain=sp.QQ)
    answer = Fraction(0)
    for exponents, coefficient in polynomial.terms():
        term = abs(as_fraction(coefficient))
        for variable, exponent in zip(variables, exponents):
            term *= bounds[variable] ** exponent
        answer += term
    return answer


@dataclass(frozen=True)
class RootProof:
    name: str
    root_radius: Fraction
    main_boundary_lower: Fraction
    remainder_upper: Fraction
    rouche_margin: Fraction
    derivative_lower: Fraction

    @property
    def passes(self) -> bool:
        return self.rouche_margin > 0 and self.derivative_lower > 0

    def payload(self) -> dict[str, Any]:
        return {
            "name": self.name,
            "root_radius": fraction_text(self.root_radius),
            "main_boundary_lower": fraction_text(self.main_boundary_lower),
            "remainder_upper": fraction_text(self.remainder_upper),
            "rouche_margin": fraction_text(self.rouche_margin),
            "derivative_lower": fraction_text(self.derivative_lower),
            "passes": self.passes,
        }


def constant_main_root_proof(
    name: str,
    h: sp.Expr,
    d: sp.Symbol,
    variables: Sequence[sp.Symbol],
    bounds: Mapping[sp.Symbol, Fraction],
    root_radius: Fraction,
    main_sign: int,
) -> RootProof:
    main = sp.Integer(main_sign) * d
    remainder = sp.expand(h - main)
    derivative_remainder = sp.expand(sp.diff(h, d) - main_sign)
    remainder_upper = poly_upper(remainder, variables, bounds)
    derivative_error = poly_upper(derivative_remainder, variables, bounds)
    return RootProof(
        name=name,
        root_radius=root_radius,
        main_boundary_lower=root_radius,
        remainder_upper=remainder_upper,
        rouche_margin=root_radius - remainder_upper,
        derivative_lower=Fraction(1) - derivative_error,
    )


def variable_main_root_proof(
    name: str,
    h: sp.Expr,
    main: sp.Expr,
    d: sp.Symbol,
    variables: Sequence[sp.Symbol],
    bounds: Mapping[sp.Symbol, Fraction],
    root_radius: Fraction,
    main_coefficient_lower: Fraction,
) -> RootProof:
    remainder = sp.expand(h - main)
    derivative_remainder = sp.expand(sp.diff(remainder, d))
    remainder_upper = poly_upper(remainder, variables, bounds)
    derivative_error = poly_upper(derivative_remainder, variables, bounds)
    main_boundary = main_coefficient_lower * root_radius
    return RootProof(
        name=name,
        root_radius=root_radius,
        main_boundary_lower=main_boundary,
        remainder_upper=remainder_upper,
        rouche_margin=main_boundary - remainder_upper,
        derivative_lower=main_coefficient_lower - derivative_error,
    )


@dataclass(frozen=True)
class CorrectionProof:
    group: str
    pivot_deviation: Fraction
    pivot_derivative_lower: Fraction
    a_minus_one_upper: Fraction
    a_e_upper: Fraction
    a_q_upper: Fraction
    cutoff_gradient_upper: Fraction
    A_lower: Fraction
    inverse_defect_upper: Fraction
    jacobian_margin: Fraction
    annular_injectivity_defect_upper: Fraction
    annular_injectivity_margin: Fraction
    sibling_pivot_lower: Fraction

    @property
    def passes(self) -> bool:
        return (
            self.pivot_derivative_lower > 0
            and self.A_lower > 0
            and self.jacobian_margin > 0
            and self.annular_injectivity_margin > 0
            and self.sibling_pivot_lower > 0
        )

    def payload(self) -> dict[str, Any]:
        return {
            "group": self.group,
            "pivot_deviation": fraction_text(self.pivot_deviation),
            "pivot_derivative_lower": fraction_text(self.pivot_derivative_lower),
            "a_minus_one_upper": fraction_text(self.a_minus_one_upper),
            "a_e_upper": fraction_text(self.a_e_upper),
            "a_q_upper": fraction_text(self.a_q_upper),
            "cutoff_gradient_upper": fraction_text(self.cutoff_gradient_upper),
            "A_lower": fraction_text(self.A_lower),
            "inverse_defect_upper": fraction_text(self.inverse_defect_upper),
            "jacobian_margin": fraction_text(self.jacobian_margin),
            "annular_injectivity_defect_upper": fraction_text(self.annular_injectivity_defect_upper),
            "annular_injectivity_margin": fraction_text(self.annular_injectivity_margin),
            "sibling_pivot_lower": fraction_text(self.sibling_pivot_lower),
            "passes": self.passes,
        }


def correction_proof(
    group: str,
    equation: sp.Expr,
    normal_bound: Fraction,
    pivot_proof: RootProof,
) -> CorrectionProof:
    e, q, p, d = sp.symbols("e q p d")
    sigma = SIGMA[group]
    h = sp.expand(equation.subs(p, sigma * q**2 + d))
    variables = (e, q, d)
    bounds = {e: normal_bound, q: B, d: pivot_proof.root_radius}
    h_e = poly_upper(sp.diff(h, e), variables, bounds)
    h_q = poly_upper(sp.diff(h, q), variables, bounds)
    derivative_lower = pivot_proof.derivative_lower
    if derivative_lower <= 0:
        huge = Fraction(10**30)
        return CorrectionProof(group, pivot_proof.root_radius, derivative_lower, huge, huge, huge, Fraction(96, 7), -huge, huge, -huge, huge, -huge, -huge)

    delta_e = h_e / derivative_lower
    delta_q = h_q / derivative_lower
    q_min = CUTOFF_ZERO
    deviation = pivot_proof.root_radius
    a_minus_one = deviation / (q_min**2)
    a_e = delta_e / (q_min**2)
    a_q = delta_q / (q_min**2) + 2 * deviation / (q_min**3)

    # S' <= 2 and s=(|q|^2-1/4)/(4/9-1/4).
    cutoff_gradient = 4 * CUTOFF_ONE / (CUTOFF_ONE**2 - CUTOFF_ZERO**2)
    A_lower = Fraction(1) - a_minus_one

    # In coordinates (product=e*q, q), Xi preserves the product.  The
    # following is an outward operator-norm defect for q -> q*A at fixed
    # product, uniform for the whole homotopy 0<=s<=1.  The map is identity
    # off the registered annulus.
    inverse_defect = a_minus_one + B * (
        a_q
        + a_minus_one * cutoff_gradient
        + (normal_bound / q_min) * a_e
    )
    jacobian_margin = Fraction(1) - inverse_defect

    # For fixed nonzero product e*q, the correction domain is an annulus in
    # q.  Its intrinsic shortest-path/chord ratio is at most pi/2 < 8/5.
    # Hence 8/5 times the derivative defect is a rigorous global injectivity
    # defect, not merely a pointwise Jacobian test.  For product zero the two
    # coordinate axes are fixed pointwise and meet only at the origin.
    annular_defect = Fraction(8, 5) * inverse_defect
    annular_margin = Fraction(1) - annular_defect

    # On the actual e/c overlap |q|>=1/B.  There p=sigma*q^2+d.
    sibling_pivot_lower = (Fraction(1, 1) / B) ** 2 - deviation
    return CorrectionProof(
        group=group,
        pivot_deviation=deviation,
        pivot_derivative_lower=derivative_lower,
        a_minus_one_upper=a_minus_one,
        a_e_upper=a_e,
        a_q_upper=a_q,
        cutoff_gradient_upper=cutoff_gradient,
        A_lower=A_lower,
        inverse_defect_upper=inverse_defect,
        jacobian_margin=jacobian_margin,
        annular_injectivity_defect_upper=annular_defect,
        annular_injectivity_margin=annular_margin,
        sibling_pivot_lower=sibling_pivot_lower,
    )


@dataclass(frozen=True)
class RadiusProof:
    radius: Fraction
    coordinate_envelope: Fraction
    buffer_envelope: Fraction
    root_proofs: tuple[RootProof, ...]
    correction_proofs: tuple[CorrectionProof, ...]
    denominator_margins: Mapping[str, Fraction]
    first_failure: str
    global_failure: str

    @property
    def local_passes(self) -> bool:
        return not self.first_failure

    @property
    def passes(self) -> bool:
        return self.local_passes and not self.global_failure

    def payload(self) -> dict[str, Any]:
        return {
            "radius": fraction_text(self.radius),
            "coordinate_envelope": fraction_text(self.coordinate_envelope),
            "open_buffer_envelope": fraction_text(self.buffer_envelope),
            "root_proofs": [item.payload() for item in self.root_proofs],
            "correction_proofs": [item.payload() for item in self.correction_proofs],
            "denominator_margins": {key: fraction_text(value) for key, value in sorted(self.denominator_margins.items())},
            "local_first_failure": self.first_failure,
            "global_failure": self.global_failure,
            "local_passes": self.local_passes,
            "passes": self.passes,
        }


def quantitative_radius_proof(
    radius: Fraction,
    final_e: Mapping[str, sp.Expr],
    final_c: Mapping[str, sp.Expr],
    bulk_v: sp.Expr,
    bulk_u: sp.Expr,
    cap_a: sp.Expr,
    cap_2: sp.Expr,
) -> RadiusProof:
    # Gate 609's rounded boundary has raw envelope 2r.  All proofs are run on
    # the strictly larger 9r/4 envelope, supplying an open buffer.
    coordinate_envelope = 2 * radius
    n = Fraction(9, 4) * radius
    e, q, p, d = sp.symbols("e q p d")
    root_proofs: list[RootProof] = []
    final_e_proofs: dict[str, RootProof] = {}

    # Final-A1 e charts, normal to the final conic: p=sigma*q^2+d.
    for group in ("Bd", "Bu", "Bv"):
        sigma = SIGMA[group]
        h = sp.expand(final_e[group].subs(p, sigma * q**2 + d))
        root_radius = 5 * n
        proof = constant_main_root_proof(
            f"{group}:e final-conic arm",
            h,
            d,
            (e, q, d),
            {e: n, q: B, d: root_radius},
            root_radius,
            1 if group == "Bd" else -1,
        )
        root_proofs.append(proof)
        final_e_proofs[group] = proof

    # Bu/Bv outer arms: q is the small normal and p is centered at zero.
    for group in ("Bu", "Bv"):
        h = sp.expand(final_e[group].subs(p, d))
        root_radius = 2 * n**2
        root_proofs.append(
            constant_main_root_proof(
                f"{group}:e outer arm",
                h,
                d,
                (e, q, d),
                {e: CROSSING_BASE, q: n, d: root_radius},
                root_radius,
                -1,
            )
        )

    # Final-A1 c charts, both the final-conic arm and central arm.
    for group in ("Bd", "Bu", "Bv"):
        sigma = SIGMA[group]
        h_final = sp.expand(final_c[group].subs(p, sigma * q**2 + d))
        # The translated Bd chart has a linear-in-normal coefficient whose
        # exact majorant is slightly larger than 4n on |q|<=5/4.  Eight n is
        # the common preregistered-footprint enclosure; the radius itself was
        # not tuned or rescaled.
        radius_final = 8 * n
        root_proofs.append(
            constant_main_root_proof(
                f"{group}:c final-conic arm",
                h_final,
                d,
                (e, q, d),
                {e: n, q: B, d: radius_final},
                radius_final,
                1 if group == "Bd" else -1,
            )
        )
        h_central = sp.expand(final_c[group].subs(p, d))
        radius_central = 2 * n**2
        root_proofs.append(
            constant_main_root_proof(
                f"{group}:c central arm",
                h_central,
                d,
                (e, q, d),
                {e: CROSSING_BASE, q: n, d: radius_central},
                radius_central,
                1 if group == "Bd" else -1,
            )
        )

    # Central bulk charts.  Their main coefficient has modulus >=delta^2.
    a, b, z = sp.symbols("a b z")
    for label, equation in (("B4D:v bulk", bulk_v), ("B4D:u bulk", bulk_u)):
        h = sp.expand(equation.subs({p: z, e: a, q: b}))
        main = -a * (a + 1) * z
        root_radius = 32 * n**2
        root_proofs.append(
            variable_main_root_proof(
                label,
                h,
                main,
                z,
                (a, b, z),
                {a: B, b: n, z: root_radius},
                root_radius,
                DELTA**2,
            )
        )

    # The two leaf caps have constant pivot coefficient -1.
    base, normal, pivot = sp.symbols("base normal pivot")
    for label, equation in (("B4A:w cap", cap_a), ("B2:t cap", cap_2)):
        h = sp.expand(equation.subs({e: base, q: normal, p: pivot}))
        root_radius = 2 * n**2
        root_proofs.append(
            constant_main_root_proof(
                label,
                h,
                pivot,
                (base, normal, pivot),
                {base: B, normal: n, pivot: root_radius},
                root_radius,
                -1,
            )
        )

    corrections = tuple(
        correction_proof(group, final_e[group], n, final_e_proofs[group])
        for group in ("Bd", "Bu", "Bv")
    )

    denominator_margins = {
        "reciprocal_base": Fraction(1, 1) / B,
        "bulk_center": DELTA,
        "active_q": CUTOFF_ZERO,
        "crossing_to_bulk_overlap": CROSSING_BASE - DELTA,
        "finite_crossing_separation": Fraction(1) - 2 * CROSSING_BASE,
        "normal_open_buffer": CROSSING_BASE - n,
        "scaled_crossing_chart_buffer": CROSSING_BASE - 9 * radius,
    }

    failures: list[str] = []
    for proof in root_proofs:
        if not proof.passes:
            failures.append(f"{proof.name}: scalar interval/Rouche enclosure failed")
            break
    if not failures:
        for proof in corrections:
            if not proof.passes:
                failures.append(f"{proof.group}: nonlinear inverse/Jacobian bound failed")
                break
    if not failures:
        for name, value in denominator_margins.items():
            if value <= 0:
                failures.append(f"{name}: denominator/separation margin is nonpositive")
                break

    return RadiusProof(
        radius=radius,
        coordinate_envelope=coordinate_envelope,
        buffer_envelope=n,
        root_proofs=tuple(root_proofs),
        correction_proofs=corrections,
        denominator_margins=denominator_margins,
        first_failure=failures[0] if failures else "",
        global_failure="actual buffered footprint nerve, inverse-image containment, and noncircular global injectivity are not certified",
    )


def coordinate_by_suffix(chart: Any, suffix: str) -> sp.Symbol:
    matches = [coord for coord in chart.coords if str(coord).endswith(f"__{suffix}")]
    if len(matches) != 1:
        raise ArithmeticError(f"{chart.name}: expected one {suffix} coordinate, got {matches}")
    return matches[0]


def gate608_transition(gate608: ModuleType, charts: Mapping[str, Any], source_name: str, target_name: str) -> dict[str, sp.Expr]:
    source = charts[source_name]
    target = charts[target_name]
    root_substitution = dict(zip(gate608.ROOT_COORDS, source.forward))
    return {
        str(coord): gate608.simplify_expr(expr.subs(root_substitution, simultaneous=True))
        for coord, expr in zip(target.coords, target.inverse)
    }


def main() -> int:
    global JSON_MODE
    JSON_MODE = "--json" in sys.argv[1:]
    if not JSON_MODE:
        print("Gate 612 -- quantitative embedded E6 tubular radius")
        print("=" * 78)

    consumed = (GATE607, HELPER491, NOTE608, SCRIPT608, NOTE609, SCRIPT609, NOTE611, SCRIPT611, NOTE, SCRIPT)
    before = inventory(consumed)

    required = (NOTE, SCRIPT, MANIFEST607, HASHES607, ATLAS607, TRANSITIONS607, HELPER491, NOTE608, SCRIPT608, NOTE609, SCRIPT609, NOTE611, SCRIPT611)
    check("P", "all preregistered inputs exist", all(path.is_file() for path in required))
    note_text = NOTE.read_text(encoding="utf-8")
    check("P", "the note preregisters this exact certificate", "scripts/612_quantitative_e6_tubular_radius.py" in note_text)
    check("P", "the certificate passes its static read-only guard", static_read_only_guard())

    manifest607 = load_json(MANIFEST607)
    hashes607 = load_json(HASHES607)
    atlas607 = load_json(ATLAS607)
    transitions607 = load_json(TRANSITIONS607)
    source_hashes_ok = all(sha256(ROOT / relative) == expected for relative, expected in hashes607["source_hashes"].items())
    payload_hashes_ok = all(sha256(GATE607 / relative) == expected for relative, expected in hashes607["payload_hashes"].items())
    check("P", "all Gate-607 source hashes verify", source_hashes_ok)
    check("P", "all Gate-607 payload hashes verify", payload_hashes_ok)
    check("P", "the consumed Gate-607 artifacts share one common ID", len({manifest607["common_id"], hashes607["common_id"], atlas607["common_id"], transitions607["common_id"]}) == 1)

    text608 = NOTE608.read_text(encoding="utf-8")
    text609 = NOTE609.read_text(encoding="utf-8")
    text611 = NOTE611.read_text(encoding="utf-8")
    check("P", "Gate 608 retains its terminal-atlas Exit A and digests", all(needle in text608 for needle in ("18/18 checks passed", "EXIT A", "7bee6e88ea8485f6b70a723672cbda75a8ad4f0c669484e523f89a6797e7dd26", "b8c7c76c0745f2f62c7b23fa92f0b1c3aa6a5f1dc4757db0236f2a75c781c7e1")))
    check("P", "Gate 609 retains its abstract benchmark Exit A", all(needle in text609 for needle in ("39/39 PASS", "EXIT A -- ABSTRACT BENCHMARK", "sc609-f4b3ba672574799d07ba")))
    check("P", "Gate 611 retains its exact-match Exit H and ID", all(needle in text611 for needle in ("32/32 checks passed", "EXIT H", "sc611-f044f9a7c3fc46f99bc0")))

    records = record_index(atlas607)
    siblings = transition_index(transitions607)
    check("A", "the selected ten terminal charts exist", set(SELECTED_CHARTS) <= set(records))

    # Parse every selected equation into a small fixed symbol vocabulary.
    e, q, p = sp.symbols("e q p")
    final_e = {group: parse_equation(records[f"{group}:e-chart"], ("e", "q", "p")) for group in ("Bd", "Bu", "Bv")}
    final_c = {group: parse_equation(records[f"{group}:c-chart"], ("e", "q", "p")) for group in ("Bd", "Bu", "Bv")}
    bulk_v = parse_equation(records["B4D:v"], ("e", "q", "p"))
    bulk_u = parse_equation(records["B4D:u"], ("e", "q", "p"))
    cap_a = parse_equation(records["B4A:w"], ("q", "p", "e"))
    cap_2 = parse_equation(records["B2:t"], ("p", "e", "q"))

    # The footprint nerve has ten vertices and nine edges and is connected.
    adjacency = {name: set() for name in SELECTED_CHARTS}
    for left, right in NERVE_EDGES:
        adjacency[left].add(right)
        adjacency[right].add(left)
    seen: set[str] = set()
    stack = [SELECTED_CHARTS[0]]
    while stack:
        node = stack.pop()
        if node in seen:
            continue
        seen.add(node)
        stack.extend(sorted(adjacency[node] - seen))
    check("A", "the intended ten-footprint edge list is a connected combinatorial tree", len(NERVE_EDGES) == len(SELECTED_CHARTS) - 1 and len(seen) == len(SELECTED_CHARTS))
    check("A", "the reciprocal cap footprints cover every P1 core", B > 1 and Fraction(1, 1) / B < B)
    check("A", "the untransformed crossing/bulk scalar margins are positive", CROSSING_BASE > DELTA and 2 * CROSSING_BASE < 1)
    check("A", "the Gate-609 rounded crossing sublevel lies in the two arm strips", Fraction(9, 8) ** 8 > 2 and 8 * max(RADIUS_LADDER) < CROSSING_BASE)

    # Exact sibling correction identity, independent of numerical radius.
    exact_c = e * p
    exact_Q = q / p
    correction_identity = True
    for sigma_value in (-1, 1):
        a_symbol = p / (sp.Integer(sigma_value) * q**2)
        W = e / a_symbol
        Z = q * a_symbol
        correction_identity = correction_identity and (
            simplify_expr(exact_Q - sp.Integer(sigma_value) / Z) == 0
            and simplify_expr(exact_c - sp.Integer(sigma_value) * Z**2 * W) == 0
        )
    check("X", "the nonlinear change exactly conjugates every final e/c sibling map", correction_identity)

    sibling_formulas_ok = True
    for group in ("Bd", "Bu", "Bv"):
        item = siblings[(f"{group}:e-chart", f"{group}:c-chart")]["map"]
        sibling_formulas_ok = sibling_formulas_ok and item == {
            f"{group}_c": f"{group}_e*{group}_er",
            f"{group}_cq": f"{group}_eq/{group}_er",
            f"{group}_cr": f"1/{group}_er",
        }
    check("X", "all three consumed sibling maps have the registered raw form", sibling_formulas_ok)

    k = sp.Symbol("k")
    regularizations: dict[str, sp.Expr] = {}
    regular_ok = True
    for group in ("Bu", "Bv"):
        divided = sp.cancel(final_e[group].subs(p, q**2 * k) / q**2)
        regularizations[group] = sp.expand(divided)
        regular_ok = regular_ok and sp.denom(divided) == 1 and simplify_expr(divided.subs(q, 0) - (1 - k)) == 0
    check("X", "the Bu/Bv q=0 correction has an exact regularized unit pivot", regular_ok)

    central_map = siblings[("B4D:v", "B4D:u")]["map"]
    check("X", "the full central transition is already linear", central_map.get("au") == "1/ad" and central_map.get("bu") == "bd/ad")

    bu_attach = effective_final_attachment(records["Bu:c-chart"])
    bd_attach = effective_final_attachment(records["Bd:c-chart"])
    bv_attach = effective_final_attachment(records["Bv:c-chart"])
    Bu_c, Bu_cq, Bd_c, Bd_cq, Bv_c, Bv_cq = sp.symbols("Bu_c Bu_cq Bd_c Bd_cq Bv_c Bv_cq")
    central_attachments_linear = (
        simplify_expr(bu_attach["ad"] - Bu_c) == 0
        and simplify_expr(bu_attach["bd"] - Bu_c * Bu_cq) == 0
        and simplify_expr(bd_attach["ad"] - (Bd_c - 1)) == 0
        and simplify_expr(bd_attach["bd"] - Bd_c * Bd_cq) == 0
        and simplify_expr(bv_attach["au"] - Bv_c) == 0
        and simplify_expr(bv_attach["bu"] - Bv_c * Bv_cq) == 0
    )
    check("X", "the three central-to-final crossing attachments are exactly linear", central_attachments_linear)

    gate608 = load_source_module("gate608_for_gate612", SCRIPT608)
    resolution_charts, _ = gate608.build_resolution_charts(atlas607)
    resolution_by_name = {chart.name: chart for chart in resolution_charts}
    trans_c2 = gate608_transition(gate608, resolution_by_name, "Bv:e-chart", "B4A:w")
    trans_c3 = gate608_transition(gate608, resolution_by_name, "Bu:e-chart", "B2:t")
    src_c2, dst_c2 = resolution_by_name["Bv:e-chart"], resolution_by_name["B4A:w"]
    src_c3, dst_c3 = resolution_by_name["Bu:e-chart"], resolution_by_name["B2:t"]
    e2, q2 = coordinate_by_suffix(src_c2, "Bv_e"), coordinate_by_suffix(src_c2, "Bv_eq")
    w2, n2 = coordinate_by_suffix(dst_c2, "w"), coordinate_by_suffix(dst_c2, "baw")
    e3, q3 = coordinate_by_suffix(src_c3, "Bu_e"), coordinate_by_suffix(src_c3, "Bu_eq")
    x3, n3 = coordinate_by_suffix(dst_c3, "x2"), coordinate_by_suffix(dst_c3, "y2t")
    outer_linear = (
        simplify_expr(trans_c2[str(w2)] - 1 / e2) == 0
        and simplify_expr(trans_c2[str(n2)] - e2**2 * q2) == 0
        and simplify_expr(trans_c3[str(x3)] - 1 / e3) == 0
        and simplify_expr(trans_c3[str(n3)] - e3**2 * q3) == 0
    )
    check("X", "the two full outer-arm transitions are already linear", outer_linear)
    exact_nerve_edge_count = int(correction_identity) * 3 + int(central_attachments_linear) * 3 + int(central_map.get("au") == "1/ad" and central_map.get("bu") == "bd/ad") + int(outer_linear) * 2
    check("X", "all nine intended tree edges have exact compatible transitions", exact_nerve_edge_count == len(NERVE_EDGES))

    lifted_count, lifted = gate608.add_lifted_disjoint_exclusions(resolution_by_name)
    check("F", "the three retained disjoint-centre exclusions remain materialized", lifted_count == 3 and set(lifted) == {"Bu:c-chart", "Bd:c-chart", "Bv:c-chart"})
    separation_margins = {
        "central_finite_crossings": Fraction(1) - 2 * CROSSING_BASE,
        "crossing_bulk_overlap": CROSSING_BASE - DELTA,
        "reciprocal_cap_overlap": B - Fraction(1, 1) / B,
        "anchor_to_first_overlap": Fraction(1, 1) / B,
    }
    e6_curves = tuple(f"C{i}" for i in range(1, 7))
    embedded_edges = {
        tuple(sorted(edge))
        for edge in atlas607["exceptional_curves"]["derived_edges"]
        if edge[0] in e6_curves and edge[1] in e6_curves
    }
    all_pairs = {tuple(sorted((left, right))) for index, left in enumerate(e6_curves) for right in e6_curves[index + 1 :]}
    nonadjacent_pairs = tuple(sorted(all_pairs - embedded_edges))
    check("F", "the zero-section incidence ledger has five edges and ten nonedges", len(embedded_edges) == 5 and len(nonadjacent_pairs) == 10)
    check("F", "the four model scalar margins are positive", all(value > 0 for value in separation_margins.values()))

    # Exact adversarial footprint audit.  This is deliberately a hard-stop
    # witness, not silently discarded.  At c=3i/10 on the Bd older axis,
    # ad=c-1 and au=1/ad satisfy all three frozen compact inequalities, so the
    # intended tree omits the Du--Bd edge and its triple-overlap 2-simplex.
    triple_overlap = (
        Fraction(9, 100) < CROSSING_BASE**2
        and DELTA**2 < Fraction(109, 100) < B**2
        and DELTA**2 < Fraction(9, 100)
        and DELTA**2 < Fraction(100, 109) < B**2
        and DELTA**2 < Fraction(9, 109)
    )
    zero_buffer_seam = DELTA / (Fraction(1) - DELTA) == CROSSING_BASE
    check("H", "an exact Bd:c/B4D:v/B4D:u triple-overlap witness is materialized", triple_overlap)
    check("H", "the transformed Du/Bd seam has exactly zero open buffer", zero_buffer_seam)
    anchor = {
        "chart": "Bd:e-chart",
        "coordinates": ["e=0", "q=0", "p=0"],
        "preimage_count_certified": False,
        "reason": "pairwise positive-radius footprint infeasibility is not yet available",
    }
    check("H", "the anchor preimage count is not promoted from a hard-coded assertion", anchor["preimage_count_certified"] is False)

    radius_proofs = tuple(
        quantitative_radius_proof(radius, final_e, final_c, bulk_v, bulk_u, cap_a, cap_2)
        for radius in RADIUS_LADDER
    )
    local_passing = tuple(item for item in radius_proofs if item.local_passes)
    passing = tuple(item for item in radius_proofs if item.passes)
    largest_local = local_passing[0].radius if local_passing else None
    largest = passing[0].radius if passing else None
    check("I", "every candidate has a finite exact outward-bound ledger", all(len(item.root_proofs) == 15 and len(item.correction_proofs) == 3 for item in radius_proofs))
    check("I", "the preregistered radius ladder was tested in descending order", tuple(item.radius for item in radius_proofs) == RADIUS_LADDER)
    check("I", "at least one radius passes every local pivot and Xi bound", bool(local_passing), f"largest_local={fraction_text(largest_local) if largest_local else 'none'}")
    selected_local = local_passing[0] if local_passing else None
    if selected_local:
        check("I", "the local candidate has positive scalar buffer margins", selected_local.buffer_envelope < CROSSING_BASE and all(value > 0 for value in selected_local.denominator_margins.values()))
        check("I", "all local-candidate scalar Rouche/Krawczyk margins are positive", all(item.passes for item in selected_local.root_proofs))
        check("I", "all local-candidate Xi annular injectivity margins are positive", all(item.passes for item in selected_local.correction_proofs))
        max_a_deviation = max(item.a_minus_one_upper for item in selected_local.correction_proofs)
        buffer_closure = selected_local.coordinate_envelope * (Fraction(1) + max_a_deviation) < selected_local.buffer_envelope
        min_A = min(item.A_lower for item in selected_local.correction_proofs)
        inverse_base_requirement = B / min_A
        inverse_image_contained = inverse_base_requirement <= B
        check("I", "the local 2r correction expansion stays inside the 9r/4 buffer", buffer_closure)
        check("H", "the current B=5/4 pivot ledger does not contain the full Xi inverse image", not inverse_image_contained)
    else:
        max_a_deviation = None
        buffer_closure = False
        inverse_base_requirement = None
        inverse_image_contained = False

    global_blockers = (
        "actual footprint nerve contains an omitted Bd:c/B4D:v/B4D:u 2-simplex",
        "Du/Bd seam has no open buffer with B=5/4,C=1/3,delta=1/4",
        "positive-radius nonadjacent/exclusion infeasibility is not certified",
        "Xi inverse-image containment needs a larger proof footprint",
        "central C1 five-chart Hermitian frame comparison is not bounded",
        "proper local-homeomorphism and anchor preimage degree are not executable",
    )
    global_domain_certified = False
    degree_one = False
    check("H", "the first missing global-domain object is named explicitly", bool(global_blockers[0]))
    check("H", "no radius is promoted without the missing global-domain/injectivity proof", not passing and not global_domain_certified and not degree_one)

    readiness = {
        "embedded_crossing_germs": True,
        "linearized_normal_cocycles": True,
        "local_nonlinear_formula": True,
        "local_pivot_and_Xi_bounds": bool(local_passing),
        "nonlinear_tubular_conjugacy": False,
        "atlas_to_model_fibre_normalization": False,
        "compact_chart_footprints": False,
        "denominator_and_pivot_lower_bounds": False,
        "nonadjacent_core_separation": False,
        "positive_embedded_radius": False,
        "gate609_radius_1_over_64_embedded": False,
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
        "gate": 612,
        "gate607_common_id": manifest607["common_id"],
        "inputs": {
            "gate608_terminal_digest": "7bee6e88ea8485f6b70a723672cbda75a8ad4f0c669484e523f89a6797e7dd26",
            "gate608_transition_digest": "b8c7c76c0745f2f62c7b23fa92f0b1c3aa6a5f1dc4757db0236f2a75c781c7e1",
            "gate609_common_id": "sc609-f4b3ba672574799d07ba",
            "gate611_common_id": "sc611-f044f9a7c3fc46f99bc0",
        },
        "frames": {"O_minus_2_norm": "(1+|z|^2)|w|", "raw_coordinate_envelope": "2r", "proof_buffer_envelope": "9r/4"},
        "footprints": {"B": fraction_text(B), "crossing_base": fraction_text(CROSSING_BASE), "bulk_exclusion": fraction_text(DELTA), "charts": SELECTED_CHARTS, "intended_tree_edges": NERVE_EDGES, "exact_compatible_intended_edge_count": exact_nerve_edge_count, "actual_tree_claim_valid": False, "triple_overlap_witness": {"Bd_c": "3*i/10", "Bd_cq": "0", "Bd_cr": "0", "verified": triple_overlap}, "zero_buffer_seam": zero_buffer_seam, "nonadjacent_zero_section_pairs": nonadjacent_pairs, "separation_margins": {key: fraction_text(value) for key, value in separation_margins.items()}},
        "nonlinear_correction": {"sigma": SIGMA, "cutoff_zero_through": fraction_text(CUTOFF_ZERO), "cutoff_one_from": fraction_text(CUTOFF_ONE), "formula": "A=1+lambda*(p/(sigma*q^2)-1); Xi=(e/A,q*A)", "regularized_Bu": str(regularizations.get("Bu", "")), "regularized_Bv": str(regularizations.get("Bv", "")), "exact_sibling_conjugacy": correction_identity},
        "radius_ladder": [item.payload() for item in radius_proofs],
        "largest_local_radius_candidate": fraction_text(largest_local) if largest_local else None,
        "largest_certified_embedded_radius": None,
        "local_buffer_closure": buffer_closure,
        "local_inverse_base_requirement": fraction_text(inverse_base_requirement) if inverse_base_requirement is not None else None,
        "global_blockers": global_blockers,
        "anchor": anchor,
        "covering_degree": None,
        "readiness": readiness,
        "proof_arithmetic": "exact rational complex-disc majorants; no floating-point decision",
    }
    encoded = canonical_bytes(payload)
    round_trip = canonical_bytes(json.loads(encoded.decode("ascii"))) == encoded
    payload_hash = hashlib.sha256(encoded).hexdigest()
    common_id = f"sc612-{payload_hash[:20]}"
    check("S", "canonical payload round-trips byte-stably", round_trip)

    after = inventory(consumed)
    check("P", "all consumed inputs are byte-for-byte unchanged", before == after)

    failures = [item for item in CHECKS if not item[2]]
    provenance_failure = any(tier == "P" and not ok for tier, _, ok, _ in CHECKS)
    construction_failure = any(tier in {"A", "X", "F"} and not ok for tier, _, ok, _ in CHECKS)
    if provenance_failure:
        exit_name = "EXIT P -- PROVENANCE/SCOPE FAILURE"
        code = 2
    elif construction_failure:
        exit_name = "EXIT C -- CONSTRUCTION FAILURE"
        code = 3
    elif passing and not failures:
        exit_name = "EXIT A -- POSITIVE EMBEDDED RADIUS"
        code = 0
    else:
        exit_name = "EXIT H -- QUANTITATIVE HARD STOP"
        code = 4

    if JSON_MODE:
        output = {
            "common_id": common_id,
            "payload_sha256": payload_hash,
            "serialized_bytes": len(encoded),
            "checks_passed": sum(ok for _, _, ok, _ in CHECKS),
            "checks_total": len(CHECKS),
            "exit": exit_name,
            "payload": payload,
        }
        print(canonical_bytes(output).decode("ascii"))
    else:
        print("\n" + "=" * 78)
        print(f"{sum(ok for _, _, ok, _ in CHECKS)}/{len(CHECKS)} checks passed")
        print(exit_name)
        if largest_local is not None:
            print(f"LARGEST_LOCAL_RADIUS_CANDIDATE={fraction_text(largest_local)}")
        print("LARGEST_CERTIFIED_EMBEDDED_RADIUS=none")
        print(f"FIRST_MISSING_BOUND={global_blockers[0]}")
        print(f"COMMON_ID={common_id}")
        print(f"PAYLOAD_SHA256={payload_hash}")
        print(f"SERIALIZED_BYTES={len(encoded)}")
        if failures:
            print("Failed checks:")
            for tier, name, _, detail in failures:
                print(f"  {tier}: {name}" + (f" -- {detail}" if detail else ""))
    return code


if __name__ == "__main__":
    raise SystemExit(main())
