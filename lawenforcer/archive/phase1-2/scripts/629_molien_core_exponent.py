#!/usr/bin/env python3
"""Gate 629: the charged core exponent from Molien data.

Gate 583 named the wall as the charged kernels' resolved-core profiles between
the exceptional-cycle scale and the cap edge.  Gates 626-628 showed a profile
has two endpoints and that both can be canonical while the interpolation is
not.  This certificate fixes the core endpoint: the leading radial exponent of
a charged section, which is the minimal degree at which a nontrivial character
of T* appears in C[x,y].

It constructs no metric, no profile, no overlap and no Gate-583 observable.
"""

from __future__ import annotations

import ast
import hashlib
import importlib.util
import json
import os
import sys
from pathlib import Path
from types import ModuleType
from typing import Any, Sequence

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.dont_write_bytecode = True

import sympy as sp


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = Path(__file__).resolve()
NOTE = ROOT / "MOLIEN_CORE_EXPONENT_GATE_v94.md"
NOTE581 = ROOT / "CAP_KERNEL_CANCELLATION_SCOUT_GATE_v94.md"
SCRIPT582 = ROOT / "scripts" / "582_cap_kernel_construction.py"
NOTE624 = ROOT / "MCKAY_REPRESENTATIVE_SELECTION_GATE_v94.md"
SCRIPT624 = ROOT / "scripts" / "624_mckay_representative_selection.py"
NOTE627 = ROOT / "BOUNDARY_CHARACTER_SUM_GATE_v94.md"
SCRIPT627 = ROOT / "scripts" / "627_boundary_character_sum.py"
NOTE628 = ROOT / "CANONICAL_CAP_INDEX_GATE_v94.md"
SCRIPT628 = ROOT / "scripts" / "628_canonical_cap_index.py"

RETAINED_EXITS = {
    "624": (NOTE624, ("18/18 checks passed", "EXIT A -- REPRESENTATIVE SELECTED")),
    "627": (NOTE627, ("15/15 checks passed", "EXIT A -- CHARACTER SUM AGREES")),
    "628": (NOTE628, ("16/16 checks passed", "EXIT A -- CANONICAL CAP INDEX")),
}

# Gate 581's committed statements, consumed as provenance needles.
GATE581_NEEDLES = (
    "(0, 4, 4)",
    "6, 8, 12",
    "degree-4 space",
)

MAX_DEGREE = 24
E6_INVARIANT_DEGREES = (6, 8, 12)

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


def canonical_bytes(value: Any) -> bytes:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")


def inventory(paths: Sequence[Path]) -> tuple[tuple[str, int, str], ...]:
    return tuple((path.relative_to(ROOT).as_posix(), path.stat().st_size, sha256(path)) for path in paths if path.is_file())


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


def read_gate582_powers() -> dict[str, int]:
    """Read POW from Gate 582's source without executing its pipeline.

    Gate 582 runs its whole construction at import, so its module is parsed
    rather than imported; the value is still taken from Gate 582's own file
    and not retyped here.
    """

    tree = ast.parse(SCRIPT582.read_text(encoding="utf-8"), filename=str(SCRIPT582))
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign):
            for target in node.targets:
                if isinstance(target, ast.Name) and target.id == "POW":
                    return {
                        key.value: value.value
                        for key, value in zip(node.value.keys, node.value.values)
                    }
    raise RuntimeError("Gate 582 POW not found")


def main() -> int:
    global JSON_MODE
    JSON_MODE = "--json" in sys.argv
    if not JSON_MODE:
        print("Gate 629 -- the charged core exponent from Molien data")
        print("=" * 78)

    consumed = (NOTE581, SCRIPT582, NOTE624, SCRIPT624, NOTE627, SCRIPT627, NOTE628, SCRIPT628, NOTE, SCRIPT)
    before = inventory(consumed)
    check("P", "all preregistered inputs exist", all(path.is_file() for path in consumed))
    note_text = NOTE.read_text(encoding="utf-8")
    check("P", "Gate 629 was preregistered before this evaluator", "Everything above this line was frozen before the certificate was created" in note_text and "scripts/629_molien_core_exponent.py" in note_text)
    check("P", "the evaluator passes its static read-only guard", static_read_only_guard())
    retained = {gate: all(needle in path.read_text(encoding="utf-8") for needle in needles) for gate, (path, needles) in RETAINED_EXITS.items()}
    check("P", "gates 624-628 retain their registered exits", all(retained.values()), "missing=" + ",".join(sorted(gate for gate, ok in retained.items() if not ok)))
    text581 = NOTE581.read_text(encoding="utf-8")
    present = {needle: (needle in text581) for needle in GATE581_NEEDLES}
    check("P", "Gate 581's committed Molien statements are present in its own note", all(present.values()), "missing=" + ",".join(needle for needle, ok in present.items() if not ok))

    gate624 = load_source_module("gate624_for_gate629", SCRIPT624)
    gate627 = load_source_module("gate627_for_gate629", SCRIPT627)
    group, derived = gate627.build_group(gate624.quaternion_product)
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

    # ---- Obligation 1: the isotypic multiplicities ----------------------
    # The character of Sym^d(C^2) at an SU(2) element with eigenvalues
    # e^{+-i theta} is U_d(cos theta), and cos theta = Re(gamma).
    # Verified as rational-function algebra in the eigenvalue lambda, where
    # Re(gamma) = (lambda + 1/lambda)/2, rather than in theta: the trigonometric
    # form defeats the simplifier, so a check written that way would be testing
    # sympy rather than the identity.
    eigenvalue = sp.Symbol("lam")
    chebyshev_ok = all(
        sp.simplify(
            sp.cancel(
                sp.together(
                    sum(eigenvalue ** (degree - 2 * k) for k in range(degree + 1))
                    - sp.chebyshevu(degree, (eigenvalue + 1 / eigenvalue) / 2)
                )
            )
        )
        == 0
        for degree in range(0, 8)
    )
    zeta = sp.exp(2 * sp.pi * sp.I / 3)
    table: dict[int, tuple[int, int, int]] = {}
    for degree in range(MAX_DEGREE + 1):
        row = []
        for m in range(3):
            total = sum(
                sp.conjugate(zeta ** (m * labels[element])) * sp.chebyshevu(degree, element[0])
                for element in group
            ) / len(group)
            value = sp.nsimplify(sp.simplify(sp.expand(total)))
            row.append(int(value))
        table[degree] = tuple(row)
    check(
        "X",
        "the Sym^d character is the Chebyshev polynomial U_d(Re gamma), verified as algebra in the eigenvalue",
        chebyshev_ok,
        "sum_{k=0}^{d} lambda^{d-2k} = U_d((lambda + 1/lambda)/2) exactly, checked for d = 0..7",
    )

    # ---- Obligation 2: the required exhibits -----------------------------
    no_low_invariant = all(table[degree][0] == 0 for degree in range(1, 6))
    invariants_present = all(table[degree][0] >= 1 for degree in E6_INVARIANT_DEGREES)
    minimal_charged = min(degree for degree in range(MAX_DEGREE + 1) if table[degree][1] > 0)
    minimal_charged_2 = min(degree for degree in range(MAX_DEGREE + 1) if table[degree][2] > 0)
    degree_four_exact = table[4] == (0, 1, 1)
    pair_degenerate = all(table[degree][1] == table[degree][2] for degree in range(MAX_DEGREE + 1))
    check(
        "X",
        "no T*-invariant appears in degrees 1-5 and invariants appear at the E6 degrees 6, 8, 12",
        no_low_invariant and invariants_present,
        f"invariant multiplicities at 6,8,12 = {tuple(table[degree][0] for degree in E6_INVARIANT_DEGREES)}",
    )
    check(
        "X",
        "the minimal charged degree is 4 for both nontrivial characters, so the triple is (0,4,4)",
        minimal_charged == minimal_charged_2 == 4,
        f"minimal equivariant degrees = (0, {minimal_charged}, {minimal_charged_2})",
    )
    check(
        "X",
        "the degree-four space is exactly chi^1 + chi^2",
        degree_four_exact,
        f"multiplicities at d=4: {table[4]}",
    )
    check(
        "X",
        "the two charged towers are pair-degenerate at every degree in range, which is what equalizes the collar exponents",
        pair_degenerate,
        f"m1(d) = m2(d) for all d <= {MAX_DEGREE}",
    )

    # ---- Obligation 4: the link to Gate 582's overlap exponents ----------
    powers = read_gate582_powers()
    bridge_ok = powers.get("I01") == powers.get("I02") == minimal_charged
    diagonal_ok = powers.get("I11") == powers.get("I22") == 2 * minimal_charged
    check(
        "L",
        "Gate 582's own overlap exponents are the Molien core exponent: bridges carry d, diagonals carry 2d",
        bridge_ok and diagonal_ok,
        f"read from Gate 582: POW = {powers}; computed minimal charged degree = {minimal_charged}",
    )

    payload = {
        "gate": 629,
        "question": "what is the leading radial exponent of a charged section at the core, and is it forced",
        "inputs": {
            "retained_exits": {gate: bool(value) for gate, value in retained.items()},
            "gate581_needles_present": present,
            "group_source": "gate627.build_group with gate624.quaternion_product",
            "power_source": "parsed from gate 582's own POW assignment",
        },
        "sym_d_character": "U_d(Re gamma), the Chebyshev polynomial of the second kind",
        "isotypic_table": {str(degree): list(row) for degree, row in table.items()},
        "max_degree": MAX_DEGREE,
        "no_invariant_below_six": bool(no_low_invariant),
        "e6_invariant_degrees": list(E6_INVARIANT_DEGREES),
        "minimal_equivariant_degrees": [0, minimal_charged, minimal_charged_2],
        "degree_four_space": list(table[4]),
        "pair_degenerate": bool(pair_degenerate),
        "gate582_powers": powers,
        "core_exponent": minimal_charged,
        "honest_reading": (
            "This fixes the LEADING EXPONENT AT THE CORE, one endpoint of the profile.  It is not the "
            "profile, not a radial shape, not an overlap and not a Gate-583 observable.  The "
            "interpolation between this endpoint and the cap edge remains exactly what Gate 583 named."
        ),
        "readiness": {"radial_profile": False, "overlap_integral": False, "gate583_observable": False},
        "proof_arithmetic": "exact cyclotomic and integer arithmetic; no sampling and no floating-point decision",
    }
    encoded = canonical_bytes(payload)
    payload_hash = hashlib.sha256(encoded).hexdigest()
    common_id = f"sc629-{payload_hash[:20]}"
    check("S", "the canonical payload round-trips byte-stably", canonical_bytes(json.loads(encoded.decode("ascii"))) == encoded)
    check("P", "all consumed inputs are byte-for-byte unchanged", before == inventory(consumed))

    failures = [item for item in CHECKS if not item[2]]
    provenance_failure = any(tier == "P" and not ok for tier, _, ok, _ in CHECKS)
    exact_failure = any(tier in {"X", "L"} and not ok for tier, _, ok, _ in CHECKS)
    if provenance_failure:
        exit_name, code = "EXIT P -- PROVENANCE/SCOPE FAILURE", 2
    elif exact_failure:
        exit_name, code = "EXIT C -- EXACT DISAGREEMENT", 3
    elif not failures:
        exit_name, code = "EXIT A -- CORE EXPONENT FIXED", 0
    else:
        exit_name, code = "EXIT H -- CORE EXPONENT HARD STOP", 1

    summary = {
        "checks_passed": len(CHECKS) - len(failures),
        "checks_total": len(CHECKS),
        "exit": exit_name,
        "core_exponent": minimal_charged,
        "common_id": common_id,
        "payload_sha256": payload_hash,
        "serialized_bytes": len(encoded),
    }
    if JSON_MODE:
        print(json.dumps({"summary": summary, "checks": [{"tier": t, "name": n, "ok": o, "detail": d} for t, n, o, d in CHECKS], "payload": payload}, sort_keys=True, separators=(",", ":")))
    else:
        print("-" * 78)
        print("     d | m(chi0) m(chi1) m(chi2)")
        for degree in range(0, 15):
            print(f"    {degree:2d} |    {table[degree][0]}       {table[degree][1]}       {table[degree][2]}")
        print("-" * 78)
        print(f"{summary['checks_passed']}/{summary['checks_total']} checks passed")
        print(exit_name)
        print(f"CORE_EXPONENT={minimal_charged}   MINIMAL_EQUIVARIANT_DEGREES=(0,{minimal_charged},{minimal_charged_2})")
        print(f"GATE582_POWERS={powers}")
        print(f"COMMON_ID={common_id}")
        print(f"PAYLOAD_SHA256={payload_hash}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
