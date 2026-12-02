#!/usr/bin/env python3
"""Gate 627: the boundary character sum and its agreement with the lattice.

Gate 626 concluded that the metric-free layer was exhausted.  That was too
strong: the boundary of the cap is the spherical space form S^3/T*, whose round
metric is canonical, and the associated defect for a flat character is a finite
sum over the 24 elements of T*.  No Kahler metric enters it.

This read-only certificate computes that sum exactly and compares it against
the Gate-626 lattice route.  The two computations share nothing: one is group
theory over the binary tetrahedral group, the other inverts the E6 intersection
matrix.  Agreement is evidence; disagreement would falsify one of them.

It constructs no metric, connection, operator, mode, profile or overlap
integral, and computes no index, no mode count and no Gate-583 observable.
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
from types import ModuleType
from typing import Any, Sequence

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.dont_write_bytecode = True

import sympy as sp


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = Path(__file__).resolve()
NOTE = ROOT / "BOUNDARY_CHARACTER_SUM_GATE_v94.md"
GATE607 = ROOT / "k3_realization_data" / "sc607_partial_e6_wilson"
MANIFEST607 = GATE607 / "manifest.json"
HASHES607 = GATE607 / "hashes.json"

NOTE622 = ROOT / "CHARGED_COEFFICIENT_LINES_ON_TUBE_GATE_v94.md"
SCRIPT622 = ROOT / "scripts" / "622_charged_coefficient_lines_on_tube.py"
NOTE623 = ROOT / "CHARGED_COHOMOLOGY_CENSUS_GATE_v94.md"
SCRIPT623 = ROOT / "scripts" / "623_charged_cohomology_census.py"
NOTE624 = ROOT / "MCKAY_REPRESENTATIVE_SELECTION_GATE_v94.md"
SCRIPT624 = ROOT / "scripts" / "624_mckay_representative_selection.py"
NOTE626 = ROOT / "CHARGED_LINKING_DEFECT_GATE_v94.md"
SCRIPT626 = ROOT / "scripts" / "626_charged_linking_defect.py"

RETAINED_EXITS = {
    "622": (NOTE622, ("19/19 checks passed", "EXIT A -- CHARGED LINES REALIZED ON THE TUBE", "sc622-01c00087c13b31d179cf")),
    "623": (NOTE623, ("18/18 checks passed", "EXIT A -- CENSUS COMPLETE", "sc623-2e6c4bb32178caacad62")),
    "624": (NOTE624, ("18/18 checks passed", "EXIT A -- REPRESENTATIVE SELECTED", "sc624-8987b9044e87fdf17339")),
    "626": (NOTE626, ("15/15 checks passed", "EXIT A -- LINKING DEFECT FIXED", "sc626-81957f79a903bba6e53a")),
}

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
DEGREE_BOX = 2

DEFECT_INTERPRETATION = (
    "The finite sum S(chi) = (1/|Gamma|) sum_{g != 1} (chi(g) - 1)/det(1 - g) is the boundary defect "
    "relevant to the APS problem on a cap with boundary S^3/Gamma and flat character chi.  The "
    "INTERPRETATION IS IMPORTED, NOT DERIVED HERE; the value and its agreement with the lattice are "
    "computed here and are the substance of this gate."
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


def ftext(value: Fraction) -> str:
    return str(value.numerator) if value.denominator == 1 else f"{value.numerator}/{value.denominator}"


def build_group(product: Any) -> tuple[list[tuple[sp.Expr, ...]], set[tuple[sp.Expr, ...]]]:
    """The 24 unit Hurwitz quaternions, multiplied with Gate 624's own routine."""

    half = sp.Rational(1, 2)
    elements: set[tuple[sp.Expr, ...]] = set()
    for index in range(4):
        for sign in (sp.Integer(1), sp.Integer(-1)):
            entry = [sp.Integer(0)] * 4
            entry[index] = sign
            elements.add(tuple(entry))
    for s0 in (half, -half):
        for s1 in (half, -half):
            for s2 in (half, -half):
                for s3 in (half, -half):
                    elements.add((s0, s1, s2, s3))
    group = sorted(elements, key=str)

    def inverse(element: tuple[sp.Expr, ...]) -> tuple[sp.Expr, ...]:
        norm = sum(value * value for value in element)
        return tuple(value / norm for value in (element[0], -element[1], -element[2], -element[3]))

    derived: set[tuple[sp.Expr, ...]] = set()
    for a in group:
        for b in group:
            derived.add(product(product(a, b), product(inverse(a), inverse(b))))
    growing = True
    while growing:
        growing = False
        for a in list(derived):
            for b in list(derived):
                value = product(a, b)
                if value not in derived:
                    derived.add(value)
                    growing = True
    return group, derived


def main() -> int:
    global JSON_MODE
    JSON_MODE = "--json" in sys.argv
    if not JSON_MODE:
        print("Gate 627 -- the boundary character sum and its agreement with the lattice")
        print("=" * 78)

    consumed = (
        GATE607, NOTE622, SCRIPT622, NOTE623, SCRIPT623, NOTE624, SCRIPT624,
        NOTE626, SCRIPT626, NOTE, SCRIPT,
    )
    before = inventory(consumed)
    check("P", "all preregistered inputs exist", all(path.is_file() for path in consumed if path != GATE607) and GATE607.is_dir())
    note_text = NOTE.read_text(encoding="utf-8")
    check("P", "Gate 627 was preregistered before this evaluator", "Everything above this line was frozen before the certificate was created" in note_text and "scripts/627_boundary_character_sum.py" in note_text)
    check("P", "the evaluator passes its static read-only guard", static_read_only_guard())
    manifest, hashes = load_json(MANIFEST607), load_json(HASHES607)
    check("P", "all Gate-607 source and payload hashes verify", all(sha256(ROOT / rel) == expected for rel, expected in hashes["source_hashes"].items()) and all(sha256(GATE607 / rel) == expected for rel, expected in hashes["payload_hashes"].items()))
    retained = {gate: all(needle in path.read_text(encoding="utf-8") for needle in needles) for gate, (path, needles) in RETAINED_EXITS.items()}
    check("P", "gates 622-626 retain their registered exits and identifiers", all(retained.values()), "missing=" + ",".join(sorted(gate for gate, ok in retained.items() if not ok)))
    check("P", "the interpretation of the defect sum is declared as an input, not a derivation", "INTERPRETATION IS IMPORTED, NOT DERIVED HERE" in DEFECT_INTERPRETATION and "Declared structural input" in note_text)

    gate623 = load_source_module("gate623_for_gate627", SCRIPT623)
    gate624 = load_source_module("gate624_for_gate627", SCRIPT624)
    gate626 = load_source_module("gate626_for_gate627", SCRIPT626)

    # ---- Obligation 1: the group ----------------------------------------
    group, derived = build_group(gate624.quaternion_product)
    gate624_group = gate624.binary_tetrahedral_group()
    identity = (sp.Integer(1), sp.Integer(0), sp.Integer(0), sp.Integer(0))

    def inverse(element: tuple[sp.Expr, ...]) -> tuple[sp.Expr, ...]:
        norm = sum(value * value for value in element)
        return tuple(value / norm for value in (element[0], -element[1], -element[2], -element[3]))

    labels: dict[tuple[sp.Expr, ...], int] = {}
    representatives: list[tuple[sp.Expr, ...]] = []
    for element in group:
        assigned = None
        for index, representative in enumerate(representatives):
            if gate624.quaternion_product(inverse(representative), element) in derived:
                assigned = index
                break
        if assigned is None:
            representatives.append(element)
            assigned = len(representatives) - 1
        labels[element] = assigned
    shift = labels[identity]
    labels = {element: (value - shift) % 3 for element, value in labels.items()}
    coset_sizes = [sum(1 for element in group if labels[element] == value) for value in range(3)]
    check(
        "X",
        "the group is rebuilt with Gate 624's own multiplication and agrees with Gate 624's independent result",
        len(group) == gate624_group["order"] == 24
        and len(derived) == gate624_group["commutator_subgroup_order"] == 8
        and len(representatives) == gate624_group["abelianization_order"] == 3
        and coset_sizes == [8, 8, 8],
        f"|T*|={len(group)}, |[T*,T*]|={len(derived)}, cosets={len(representatives)} of sizes {coset_sizes}",
    )

    # ---- Obligation 2: the eigenvalue data ------------------------------
    determinants: dict[Fraction, int] = {}
    for element in group:
        if element == identity:
            continue
        value = Fraction(int(sp.Rational(2 - 2 * element[0]).p), int(sp.Rational(2 - 2 * element[0]).q))
        determinants[value] = determinants.get(value, 0) + 1
    multiset = {ftext(key): value for key, value in sorted(determinants.items())}
    expected_multiset = {"1": 8, "2": 6, "3": 8, "4": 1}
    check(
        "X",
        "det(1-g) = 2 - 2 Re(g) produces the multiset {1:8, 2:6, 3:8, 4:1} over the 23 nontrivial elements",
        multiset == expected_multiset and sum(determinants.values()) == 23,
        f"multiset={multiset}, total={sum(determinants.values())}",
    )

    # ---- Obligation 3: the exact sums -----------------------------------
    zeta = sp.exp(2 * sp.pi * sp.I / 3)
    sums: dict[int, Any] = {}
    for m in range(3):
        total = sum(
            (zeta ** (m * labels[element]) - 1) / (2 - 2 * element[0])
            for element in group
            if element != identity
        )
        sums[m] = sp.nsimplify(sp.simplify(sp.expand(total / len(group))))
    rational_values: dict[int, Fraction | None] = {}
    for m, value in sums.items():
        rational_values[m] = Fraction(int(sp.Rational(value).p), int(sp.Rational(value).q)) if value.is_rational else None
    check(
        "X",
        "the character sums are exact, with S(chi_0)=0, S(chi_1)=S(chi_2), and the nontrivial value rational",
        rational_values[0] == 0
        and rational_values[1] is not None
        and rational_values[1] == rational_values[2],
        f"S = {{0: {sums[0]}, 1: {sums[1]}, 2: {sums[2]}}}; rationality is not automatic over Q(zeta_3)",
    )

    # ---- Obligation 4: the agreement theorem -----------------------------
    inverse_q = INTERSECTION.inv()
    inverse_minus_q = (-INTERSECTION).inv()
    classify = lambda degrees: gate623.discriminant_class(tuple(degrees), inverse_minus_q)
    mismatches: list[dict[str, Any]] = []
    compared = 0
    exact_on_the_nose: list[str] = []
    table = {f"e_{index + 1}": [1 if k == index else 0 for k in range(6)] for index in range(6)}
    table["e_2_plus_e_3"] = [0, 1, 1, 0, 0, 0]
    for name, degrees in sorted(table.items()):
        half = gate626.self_intersection(degrees, inverse_q) / 2
        m = classify(degrees)
        compared += 1
        if rational_values[m] is None or (half - rational_values[m]).denominator != 1:
            mismatches.append({"name": name, "class": m, "lattice_half": ftext(half), "character_sum": str(sums[m])})
        elif half == rational_values[m]:
            exact_on_the_nose.append(name)
    for degrees in itertools.product(range(-DEGREE_BOX, DEGREE_BOX + 1), repeat=6):
        m = classify(degrees)
        half = gate626.self_intersection(degrees, inverse_q) / 2
        compared += 1
        if rational_values[m] is None or (half - rational_values[m]).denominator != 1:
            mismatches.append({"degrees": list(degrees), "class": m, "lattice_half": ftext(half)})
    check(
        "X",
        "the character sum agrees with Gate 626's lattice half modulo one, on the whole table and the frozen box",
        not mismatches,
        f"compared={compared} vectors by two independent routes, mismatches={len(mismatches)}; "
        f"exact on the nose for {sorted(exact_on_the_nose)}",
    )
    # Do not let the row count imply independent evidence: Gate 626 already
    # proved the lattice half is constant on each class, so the 15632 rows
    # re-verify that invariance and contribute exactly three independent
    # numbers -- one per discriminant class.
    distinct_class_values = {classify(degrees) for degrees in table.values()}
    check(
        "X",
        "the independent content is three numbers, one per class, not the row count",
        len(distinct_class_values) == 3 and len(rational_values) == 3,
        f"rows={compared} but independent comparisons = {len(distinct_class_values)} (one per discriminant class); "
        "the remaining rows re-verify the Gate-626 class-invariance",
    )
    # The comparison cannot see whether group-character labels correspond to
    # lattice discriminant classes, because both nontrivial values coincide.
    labelling_blind = rational_values[1] == rational_values[2]
    check(
        "X",
        "the labelling correspondence between characters and lattice classes is recorded as UNTESTED, since both nontrivial values coincide",
        labelling_blind,
        "S(chi_1) = S(chi_2), so swapping the two nontrivial labels changes nothing; only the partition "
        "{trivial} versus {nontrivial} is tested here",
    )

    # ---- Obligation 5: consistency with Gate 626 -------------------------
    gate626_congruence = Fraction(1, 3)
    reduced = rational_values[1] % 1 if rational_values[1] is not None else None
    check(
        "D",
        "the character-sum value reduces modulo one to the Gate-626 congruence 1/3",
        reduced == gate626_congruence,
        f"character sum={ftext(rational_values[1])} -> mod 1 = {ftext(reduced) if reduced is not None else None}; Gate 626 congruence = 1/3",
    )

    payload = {
        "gate": 627,
        "question": "does an independent character sum over T* reproduce the Gate-626 lattice defect",
        "declared_structural_input": DEFECT_INTERPRETATION,
        "correction_to_gate_626": "Gate 626's claim to have exhausted the metric-free layer was too strong: the boundary defect is a finite sum over T* and needs no Kahler metric.  This gate is that correction.",
        "inputs": {
            "gate607_common_id": manifest["common_id"],
            "retained_exits": {gate: bool(value) for gate, value in retained.items()},
            "multiplication_source": "gate624.quaternion_product",
            "self_intersection_source": "gate626.self_intersection",
            "discriminant_class_source": "gate623.discriminant_class",
        },
        "group": {
            "order": len(group),
            "commutator_subgroup_order": len(derived),
            "abelianization_order": len(representatives),
            "coset_sizes": coset_sizes,
            "cross_check_against_gate624": gate624_group,
        },
        "determinant_multiset": multiset,
        "character_sums": {str(m): str(value) for m, value in sums.items()},
        "character_sums_rational": {str(m): (ftext(value) if value is not None else None) for m, value in rational_values.items()},
        "agreement": {
            "vectors_compared": compared,
            "mismatches": mismatches,
            "exact_on_the_nose": sorted(exact_on_the_nose),
            "statement": "S(chi_m) = (1/2) d^T Q^{-1} d (mod 1) for every d in class m; the congruence is modulo one because the defect is a rho-type invariant with an integral ambiguity",
            "independent_comparisons": 3,
            "why_not_the_row_count": "Gate 626 already proved the lattice half is constant on each class, so the remaining rows re-verify that invariance rather than adding independent evidence",
            "labelling_correspondence_tested": False,
            "why_labelling_is_untested": "S(chi_1) = S(chi_2), so swapping the two nontrivial character labels changes nothing; only the partition {trivial} versus {nontrivial} is tested",
        },
        "gate626_consistency": {
            "character_sum": ftext(rational_values[1]) if rational_values[1] is not None else None,
            "reduced_mod_one": ftext(reduced) if reduced is not None else None,
            "gate626_congruence": ftext(gate626_congruence),
        },
        "honest_reading": (
            "This is the defect for the ROUND space form with a flat character.  It is not the full eta of an "
            "ALE metric, not an index, not a mode count and not a profile.  No metric is constructed or implied."
        ),
        "readiness": {
            "hermitian_bundle_metric": False,
            "hym_connection": False,
            "k3_yau_metric": False,
            "aps_operator": False,
            "full_eta_of_the_ale_metric": False,
            "charged_profile": False,
            "overlap_integral": False,
            "gate583_observable": False,
        },
        "proof_arithmetic": "exact cyclotomic and rational arithmetic; no sampling and no floating-point decision",
    }
    encoded = canonical_bytes(payload)
    round_trip = canonical_bytes(json.loads(encoded.decode("ascii"))) == encoded
    payload_hash = hashlib.sha256(encoded).hexdigest()
    common_id = f"sc627-{payload_hash[:20]}"
    check("S", "the canonical payload round-trips byte-stably", round_trip)

    after = inventory(consumed)
    check("P", "all consumed inputs are byte-for-byte unchanged", before == after)

    failures = [item for item in CHECKS if not item[2]]
    provenance_failure = any(tier == "P" and not ok for tier, _, ok, _ in CHECKS)
    exact_failure = any(tier in {"X", "D"} and not ok for tier, _, ok, _ in CHECKS)
    if provenance_failure:
        exit_name, code = "EXIT P -- PROVENANCE/SCOPE FAILURE", 2
    elif exact_failure:
        exit_name, code = "EXIT C -- EXACT DISAGREEMENT", 3
    elif not failures:
        exit_name, code = "EXIT A -- CHARACTER SUM AGREES", 0
    else:
        exit_name, code = "EXIT H -- CHARACTER SUM HARD STOP", 1

    summary = {
        "checks_passed": len(CHECKS) - len(failures),
        "checks_total": len(CHECKS),
        "exit": exit_name,
        "character_sum": ftext(rational_values[1]) if rational_values[1] is not None else None,
        "vectors_compared": compared,
        "common_id": common_id,
        "payload_sha256": payload_hash,
        "serialized_bytes": len(encoded),
    }
    if JSON_MODE:
        print(json.dumps({"summary": summary, "checks": [{"tier": t, "name": n, "ok": o, "detail": d} for t, n, o, d in CHECKS], "payload": payload}, sort_keys=True, separators=(",", ":")))
    else:
        print("-" * 78)
        print(f"    det(1-g) multiset over 23 nontrivial elements: {multiset}")
        for m in range(3):
            print(f"    S(chi_{m}) = {sums[m]}")
        print(f"    lattice route (Gate 626): (1/2) d^T Q^-1 d = -2/3 for e_2 and e_3")
        print("-" * 78)
        print(f"{summary['checks_passed']}/{summary['checks_total']} checks passed")
        print(exit_name)
        print(f"CHARACTER_SUM={summary['character_sum']}  (two independent routes agree mod 1 on {compared} vectors)")
        print(f"COMMON_ID={common_id}")
        print(f"PAYLOAD_SHA256={payload_hash}")
        print(f"SERIALIZED_BYTES={len(encoded)}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
