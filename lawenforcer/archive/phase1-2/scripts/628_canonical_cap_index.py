#!/usr/bin/env python3
"""Gate 628: the canonical index on the cap.

Gate 627 showed Gate 626's "metric-free layer exhausted" was premature.  The
follow-up census named the A-hat bulk integral as wrongly filed: the signature
theorem with boundary determines int p_1 from the signature, which the lattice
fixes, and the eta invariant of the ROUND space form, which is a finite
character sum.  If that holds the whole APS index on the cap is canonical.

This read-only certificate derives both defect functions from the SU(2)
eigenvalue data, anchors the normalization on the committed eta ledger rather
than on a choice made here, and lets integrality decide the one sign it refuses
to assume.  It is written to fail visibly if a recalled normalization is wrong.

It constructs no metric, connection, operator, mode, profile or overlap
integral, and computes no Gate-583 observable.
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
from typing import Any, Sequence

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.dont_write_bytecode = True

import sympy as sp


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = Path(__file__).resolve()
NOTE = ROOT / "CANONICAL_CAP_INDEX_GATE_v94.md"
GATE607 = ROOT / "k3_realization_data" / "sc607_partial_e6_wilson"
MANIFEST607 = GATE607 / "manifest.json"
HASHES607 = GATE607 / "hashes.json"

NOTE_A5 = ROOT / "A5_REALITY_NOGO_GATE_v94.md"
NOTE_CONTRACT = ROOT / "FOUNDATION_CONTRACT_v94.md"
# Gate 383's h = 0 for all flat twists is what licenses the APS boundary term
# being eta/2 rather than (eta+h)/2 with h nonzero.  It is consumed, so it is
# verified here rather than merely declared in the registration.
LEDGER_383 = ROOT / "ledger" / "300-399.md"
H_ZERO_NEEDLES = ("h=0 for all flat twists", "167/144", "-25/144")
NOTE624 = ROOT / "MCKAY_REPRESENTATIVE_SELECTION_GATE_v94.md"
SCRIPT624 = ROOT / "scripts" / "624_mckay_representative_selection.py"
NOTE626 = ROOT / "CHARGED_LINKING_DEFECT_GATE_v94.md"
SCRIPT626 = ROOT / "scripts" / "626_charged_linking_defect.py"
NOTE627 = ROOT / "BOUNDARY_CHARACTER_SUM_GATE_v94.md"
SCRIPT627 = ROOT / "scripts" / "627_boundary_character_sum.py"

RETAINED_EXITS = {
    "624": (NOTE624, ("18/18 checks passed", "EXIT A -- REPRESENTATIVE SELECTED", "sc624-8987b9044e87fdf17339")),
    "626": (NOTE626, ("15/15 checks passed", "EXIT A -- LINKING DEFECT FIXED", "sc626-81957f79a903bba6e53a")),
    "627": (NOTE627, ("15/15 checks passed", "EXIT A -- CHARACTER SUM AGREES", "sc627-8ecd37f1107a37beac2a")),
}

# The committed eta ledger, consumed as provenance needles from its own note.
COMMITTED_ETA_NEEDLES = (
    "(1/12) Σ_{g≠1} χ(g)/(2 − tr g)",
    "167/144",
    "−25/144",
    "{1,1,6,4,4,4,4}",
    "{2,−2,0,−1,1,−1,1}",
)
COMMITTED_ETA = {0: Fraction(167, 144), 1: Fraction(-25, 144), 2: Fraction(-25, 144)}
COMMITTED_CLASS_SIZES = (1, 1, 4, 4, 4, 4, 6)
COMMITTED_TRACES = (2, -2, 0, -1, 1, -1, 1)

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


def to_fraction(value: sp.Expr) -> Fraction:
    ratio = sp.Rational(value)
    return Fraction(int(ratio.p), int(ratio.q))


def main() -> int:
    global JSON_MODE
    JSON_MODE = "--json" in sys.argv
    if not JSON_MODE:
        print("Gate 628 -- the canonical index on the cap")
        print("=" * 78)

    consumed = (
        GATE607, NOTE_A5, NOTE_CONTRACT, LEDGER_383, NOTE624, SCRIPT624, NOTE626, SCRIPT626,
        NOTE627, SCRIPT627, NOTE, SCRIPT,
    )
    before = inventory(consumed)
    check("P", "all preregistered inputs exist", all(path.is_file() for path in consumed if path != GATE607) and GATE607.is_dir())
    note_text = NOTE.read_text(encoding="utf-8")
    check("P", "Gate 628 was preregistered before this evaluator", "Everything above this line was frozen before the certificate was created" in note_text and "scripts/628_canonical_cap_index.py" in note_text)
    check("P", "the evaluator passes its static read-only guard", static_read_only_guard())
    manifest, hashes = load_json(MANIFEST607), load_json(HASHES607)
    check("P", "all Gate-607 source and payload hashes verify", all(sha256(ROOT / rel) == expected for rel, expected in hashes["source_hashes"].items()) and all(sha256(GATE607 / rel) == expected for rel, expected in hashes["payload_hashes"].items()))
    retained = {gate: all(needle in path.read_text(encoding="utf-8") for needle in needles) for gate, (path, needles) in RETAINED_EXITS.items()}
    check("P", "gates 624-627 retain their registered exits and identifiers", all(retained.values()), "missing=" + ",".join(sorted(gate for gate, ok in retained.items() if not ok)))
    a5_text = NOTE_A5.read_text(encoding="utf-8")
    present = {needle: (needle in a5_text) for needle in COMMITTED_ETA_NEEDLES}
    check(
        "P",
        "the committed eta ledger, its formula and its class data are present in their own note",
        all(present.values()),
        "missing=" + ",".join(needle for needle, ok in present.items() if not ok),
    )
    ledger_text = LEDGER_383.read_text(encoding="utf-8")
    h_zero_present = {needle: (needle in ledger_text) for needle in H_ZERO_NEEDLES}
    check(
        "P",
        "Gate 383's h = 0 for all flat twists is verified in its own ledger entry, not merely declared",
        all(h_zero_present.values()),
        "this is what licenses the APS boundary term being eta/2 rather than (eta+h)/2; missing="
        + ",".join(needle for needle, ok in h_zero_present.items() if not ok),
    )

    gate624 = load_source_module("gate624_for_gate628", SCRIPT624)
    gate626 = load_source_module("gate626_for_gate628", SCRIPT626)
    gate627 = load_source_module("gate627_for_gate628", SCRIPT627)

    group, derived = gate627.build_group(gate624.quaternion_product)
    identity = (sp.Integer(1), sp.Integer(0), sp.Integer(0), sp.Integer(0))

    def inverse(element: tuple[sp.Expr, ...]) -> tuple[sp.Expr, ...]:
        norm = sum(value * value for value in element)
        return tuple(value / norm for value in (element[0], -element[1], -element[2], -element[3]))

    # ---- Obligation 1: the two defect functions --------------------------
    # The derivation is exhibited in two explicit steps rather than handed to
    # the simplifier: first the half-angle identities, then the algebra in
    # c = cos(theta) = Re(gamma).  A single sp.simplify closes the Dirac form
    # but not the cotangent form, so a one-step check would be testing the
    # simplifier rather than the mathematics.
    theta = sp.Symbol("theta", real=True)
    cosine = sp.Symbol("c")
    half_angle_sin = sp.simplify(sp.sin(theta / 2) ** 2 - (1 - sp.cos(theta)) / 2) == 0
    half_angle_cos = sp.simplify(sp.cos(theta / 2) ** 2 - (1 + sp.cos(theta)) / 2) == 0
    dirac_identity = sp.cancel(1 / (4 * (1 - cosine) / 2) - 1 / (2 - 2 * cosine)) == 0
    signature_identity = sp.cancel(((1 + cosine) / 2) / ((1 - cosine) / 2) - (2 + 2 * cosine) / (2 - 2 * cosine)) == 0
    check(
        "X",
        "both defect functions are derived from cos(theta) = Re(gamma) in two exhibited steps, not handed to the simplifier",
        half_angle_sin and half_angle_cos and dirac_identity and signature_identity,
        "half-angle: sin^2(t/2)=(1-c)/2, cos^2(t/2)=(1+c)/2; then 1/(4 sin^2) = 1/(2-tr g) and cot^2 = (2+tr g)/(2-tr g)",
    )

    # ---- Obligation 2: conjugacy classes and the committed anchor --------
    seen: set[tuple[sp.Expr, ...]] = set()
    classes: list[list[tuple[sp.Expr, ...]]] = []
    for element in group:
        if element in seen:
            continue
        orbit = {gate624.quaternion_product(gate624.quaternion_product(h, element), inverse(h)) for h in group}
        classes.append(sorted(orbit, key=str))
        seen |= orbit
    class_sizes = tuple(sorted(len(item) for item in classes))
    traces = tuple(sorted(int(2 * item[0][0]) for item in classes))
    check(
        "X",
        "the conjugacy-class sizes and trace multiset reproduce the committed A5 class data",
        class_sizes == COMMITTED_CLASS_SIZES and traces == tuple(sorted(COMMITTED_TRACES)),
        f"sizes={class_sizes} vs committed {COMMITTED_CLASS_SIZES}; traces={traces} vs committed {tuple(sorted(COMMITTED_TRACES))}",
    )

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

    zeta = sp.exp(2 * sp.pi * sp.I / 3)
    nontrivial = [element for element in group if element != identity]
    eta: dict[int, Fraction] = {}
    for m in range(3):
        total = sum(zeta ** (m * labels[element]) / (2 - 2 * element[0]) for element in nontrivial) / 12
        eta[m] = to_fraction(sp.nsimplify(sp.simplify(sp.expand(total))))
    check(
        "X",
        "the committed eta ledger 167/144, -25/144, -25/144 is reproduced exactly from this gate's own group",
        eta == COMMITTED_ETA,
        f"computed={{{', '.join(f'{m}: {ftext(value)}' for m, value in eta.items())}}}",
    )

    # ---- Obligation 3: the signature route, both signs --------------------
    signature_defect = to_fraction(
        sp.nsimplify(sum((1 + element[0]) / (1 - element[0]) for element in nontrivial) / len(group))
    )
    sigma = -sum(1 for _ in range(6))  # negative definite of rank six
    definite = all(
        (INTERSECTION[:k, :k].det() < 0) if k % 2 == 1 else (INTERSECTION[:k, :k].det() > 0)
        for k in range(1, 7)
    )
    branches: dict[str, dict[str, Any]] = {}
    for sign, label in ((1, "plus"), (-1, "minus")):
        eta_sign = sign * signature_defect
        p1 = 3 * (sigma + eta_sign)
        a_hat = -p1 / 24
        branches[label] = {"eta_sign": ftext(eta_sign), "int_p1": ftext(p1), "int_A_hat": ftext(a_hat), "_a_hat": a_hat}
    check(
        "X",
        "the signature is derived from the lattice and both eta_sign branches are carried, neither assumed",
        definite and sigma == -6 and signature_defect == Fraction(49, 36),
        f"sigma={sigma} (negative definite rank 6), signature defect={ftext(signature_defect)}, branches={{plus, minus}}",
    )

    # ---- Obligation 5: the indices, integrality decides -------------------
    inverse_q = INTERSECTION.inv()
    charged = {name: list(vector) for name, vector in load_source_module("gate622_for_gate628", ROOT / "scripts" / "622_charged_coefficient_lines_on_tube.py").REGISTERED_DEGREES.items() if any(vector)}
    c1_half = {name: gate626.self_intersection(vector, inverse_q) / 2 for name, vector in sorted(charged.items())}
    results: dict[str, dict[str, Any]] = {}
    for label, branch in branches.items():
        a_hat = branch["_a_hat"]
        trivial = a_hat - eta[0] / 2
        charged_indices = {name: value + a_hat - eta[1] / 2 for name, value in c1_half.items()}
        integral = trivial.denominator == 1 and all(value.denominator == 1 for value in charged_indices.values())
        results[label] = {
            "eta_sign": branch["eta_sign"],
            "int_A_hat": branch["int_A_hat"],
            "index_trivial": ftext(trivial),
            "index_charged": {name: ftext(value) for name, value in charged_indices.items()},
            "all_integral": bool(integral),
        }
    surviving = [label for label, row in results.items() if row["all_integral"]]
    check(
        "D",
        "integrality selects exactly one eta_sign branch, so the sign is derived rather than assumed",
        len(surviving) == 1,
        f"surviving={surviving}; discarded={[label for label in results if label not in surviving]} "
        f"(index_trivial there = {[results[label]['index_trivial'] for label in results if label not in surviving]})",
    )

    coincidence = None
    if surviving:
        a_hat = branches[surviving[0]]["_a_hat"]
        coincidence = a_hat == eta[0] / 2
    check(
        "X",
        "two unrelated character sums agree: int A-hat from the cot^2 route equals eta(chi_0)/2 from the 1/(2-tr) route",
        bool(coincidence),
        f"int A-hat={branches[surviving[0]]['int_A_hat'] if surviving else None}, eta(chi_0)/2={ftext(eta[0] / 2)}",
    )

    # ---- Obligation 6: the Gate-605 comparison ---------------------------
    contract_text = NOTE_CONTRACT.read_text(encoding="utf-8")
    contract_has_claim = "index one per sector" in contract_text
    comparison = {
        "this_gate_domain": "the cap (the resolved E6 side), Dirac operator with the round boundary and a flat twist",
        "gate605_domain": "the Wilson complement W, the Gate-604 selected outward APS wall operator",
        "gate605_claim_present_in_contract": bool(contract_has_claim),
        "verdict": "different domains, so the two numbers are not comparable as agreement or contradiction",
        "corroborates_cap_vanishing_language": "Gate 340 already speaks of 'cap vanishing'; a zero cap index is consistent with that phrasing",
    }
    check(
        "S",
        "the Gate-605 index-one claim is located and explicitly scoped to a different domain, with neither agreement nor contradiction claimed",
        contract_has_claim,
        "605 is on the Wilson complement W; this gate is on the cap",
    )

    payload = {
        "gate": 628,
        "question": "is the APS index on the cap computable with no Kahler metric, and what is it",
        "inputs": {
            "gate607_common_id": manifest["common_id"],
            "retained_exits": {gate: bool(value) for gate, value in retained.items()},
            "committed_eta_needles_present": present,
            "gate383_h_zero_needles_present": h_zero_present,
            "why_h_zero_matters": "with h = 0 the APS boundary term is eta/2; a nonzero h would change every index below",
            "self_intersection_source": "gate626.self_intersection",
            "group_source": "gate627.build_group with gate624.quaternion_product",
        },
        "defect_functions": {
            "dirac": "1/(4 sin^2(theta/2)) = 1/(2 - tr g)",
            "signature": "cot^2(theta/2) = (2 + tr g)/(2 - tr g)",
            "both_derived": bool(dirac_identity and signature_identity),
        },
        "conjugacy_classes": {"sizes": list(class_sizes), "traces": list(traces)},
        "eta_ledger": {str(m): ftext(value) for m, value in eta.items()},
        "committed_eta_ledger": {str(m): ftext(value) for m, value in COMMITTED_ETA.items()},
        "signature_route": {
            "sigma": sigma,
            "signature_defect": ftext(signature_defect),
            "branches": {label: {key: value for key, value in row.items() if not key.startswith("_")} for label, row in branches.items()},
        },
        "c1_squared_halves": {name: ftext(value) for name, value in c1_half.items()},
        "index_results": results,
        "surviving_sign_branch": surviving[0] if surviving else None,
        "coincidence_int_A_hat_equals_eta0_over_two": bool(coincidence),
        "gate605_comparison": comparison,
        "honest_reading": (
            "An index is NOT a mode count: index zero permits kernel and cokernel dimensions (n,n) for any n.  "
            "This is the APS index for the Dirac problem on the cap with the round boundary and a flat twist.  "
            "It is not a profile, and no metric is constructed or implied."
        ),
        "readiness": {
            "hermitian_bundle_metric": False,
            "hym_connection": False,
            "k3_yau_metric": False,
            "actual_kernel_dimension": False,
            "charged_profile": False,
            "overlap_integral": False,
            "gate583_observable": False,
        },
        "proof_arithmetic": "exact cyclotomic and rational arithmetic; no sampling and no floating-point decision",
    }
    encoded = canonical_bytes(payload)
    round_trip = canonical_bytes(json.loads(encoded.decode("ascii"))) == encoded
    payload_hash = hashlib.sha256(encoded).hexdigest()
    common_id = f"sc628-{payload_hash[:20]}"
    check("S", "the canonical payload round-trips byte-stably", round_trip)

    after = inventory(consumed)
    check("P", "all consumed inputs are byte-for-byte unchanged", before == after)

    failures = [item for item in CHECKS if not item[2]]
    provenance_failure = any(tier == "P" and not ok for tier, _, ok, _ in CHECKS)
    exact_failure = any(tier in {"X", "D"} and not ok for tier, _, ok, _ in CHECKS)
    if provenance_failure:
        exit_name, code = "EXIT P -- PROVENANCE/SCOPE FAILURE", 2
    elif exact_failure:
        exit_name, code = "EXIT C -- EXACT ANCHOR OR INTEGRALITY FAILURE", 3
    elif not failures:
        exit_name, code = "EXIT A -- CANONICAL CAP INDEX", 0
    else:
        exit_name, code = "EXIT H -- CANONICAL INDEX HARD STOP", 1

    winner = results.get(surviving[0]) if surviving else None
    summary = {
        "checks_passed": len(CHECKS) - len(failures),
        "checks_total": len(CHECKS),
        "exit": exit_name,
        "index_trivial": winner["index_trivial"] if winner else None,
        "index_charged": winner["index_charged"] if winner else None,
        "common_id": common_id,
        "payload_sha256": payload_hash,
        "serialized_bytes": len(encoded),
    }
    if JSON_MODE:
        print(json.dumps({"summary": summary, "checks": [{"tier": t, "name": n, "ok": o, "detail": d} for t, n, o, d in CHECKS], "payload": payload}, sort_keys=True, separators=(",", ":")))
    else:
        print("-" * 78)
        print(f"    eta ledger (committed anchor): {{{', '.join(f'{m}: {ftext(v)}' for m, v in eta.items())}}}")
        print(f"    signature defect = {ftext(signature_defect)}, sigma = {sigma}")
        for label, row in results.items():
            mark = "SURVIVES" if row["all_integral"] else "discarded (non-integral)"
            print(f"    branch {label:<6} eta_sign={row['eta_sign']:>7}  int A-hat={row['int_A_hat']:>8}  "
                  f"ind(O)={row['index_trivial']:>7}  ind(L)={list(row['index_charged'].values())}  {mark}")
        print("-" * 78)
        print(f"{summary['checks_passed']}/{summary['checks_total']} checks passed")
        print(exit_name)
        print(f"INDEX_TRIVIAL={summary['index_trivial']}   INDEX_CHARGED={summary['index_charged']}")
        print(f"COMMON_ID={common_id}")
        print(f"PAYLOAD_SHA256={payload_hash}")
        print(f"SERIALIZED_BYTES={len(encoded)}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
