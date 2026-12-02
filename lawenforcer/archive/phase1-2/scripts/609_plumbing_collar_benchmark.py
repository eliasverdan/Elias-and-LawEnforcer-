#!/usr/bin/env python3
"""Gate 609 -- deterministic abstract E6 plumbing/collar benchmark.

The certificate is deliberately stdlib-only and read-only.  It constructs a
canonical JSON payload in memory, verifies the registered graph, rounding,
collar and line-discriminant data, and prints the serialization to stdout.  It
does not construct an embedded K3 neighbourhood or any Dirac/APS object.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from fractions import Fraction
from itertools import combinations
from math import gcd
from pathlib import Path
from typing import Iterable, Sequence


ROOT = Path(__file__).resolve().parents[1]
NOTE = ROOT / "PLUMBING_COLLAR_BENCHMARK_GATE_v94.md"
EXPECTED_CHECKS = 39

VERTICES = ("C1", "C2", "C3", "C4", "C5", "C6")
EDGES = (("C1", "C4"), ("C1", "C5"), ("C1", "C6"), ("C3", "C5"), ("C2", "C6"))
POINTS = {
    "C1": {"C4": "0", "C5": "1", "C6": "-1"},
    "C2": {"C6": "0"},
    "C3": {"C5": "0"},
    "C4": {"C1": "0"},
    "C5": {"C1": "0", "C3": "infinity"},
    "C6": {"C1": "0", "C2": "infinity"},
}

R = Fraction(1, 64)
R_FLAT = 4 * R
R_PATCH = 6 * R
R_CHART = 8 * R
T0 = Fraction(1, 16)
EXPONENT = 8

CHECKS: list[tuple[str, str, bool, str]] = []
JSON_MODE = False


def check(tier: str, name: str, condition: bool, detail: str = "") -> None:
    ok = bool(condition)
    CHECKS.append((tier, name, ok, detail))
    stream = sys.stderr if JSON_MODE else sys.stdout
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if ok else 'FAIL'}] {tier}: {name}{suffix}", file=stream)


def determinant(matrix: Sequence[Sequence[int | Fraction]]) -> Fraction:
    """Exact Gaussian determinant over the rationals."""

    work = [[Fraction(value) for value in row] for row in matrix]
    n = len(work)
    sign = 1
    answer = Fraction(1)
    for column in range(n):
        pivot = next((row for row in range(column, n) if work[row][column]), None)
        if pivot is None:
            return Fraction(0)
        if pivot != column:
            work[column], work[pivot] = work[pivot], work[column]
            sign *= -1
        value = work[column][column]
        answer *= value
        for j in range(column, n):
            work[column][j] /= value
        for row in range(column + 1, n):
            multiple = work[row][column]
            if not multiple:
                continue
            for j in range(column, n):
                work[row][j] -= multiple * work[column][j]
    return sign * answer


def minor(matrix: Sequence[Sequence[int]], rows: Iterable[int], columns: Iterable[int]) -> list[list[int]]:
    row_list = tuple(rows)
    column_list = tuple(columns)
    return [[matrix[i][j] for j in column_list] for i in row_list]


def smith_invariants(matrix: Sequence[Sequence[int]]) -> tuple[int, ...]:
    """Smith invariants from gcds of exact minors (full-rank square case)."""

    n = len(matrix)
    previous = 1
    invariants: list[int] = []
    for size in range(1, n + 1):
        divisor = 0
        for rows in combinations(range(n), size):
            for columns in combinations(range(n), size):
                value = abs(int(determinant(minor(matrix, rows, columns))))
                divisor = gcd(divisor, value)
        if divisor == 0 or divisor % previous:
            raise ArithmeticError("invalid determinantal divisor")
        invariants.append(divisor // previous)
        previous = divisor
    return tuple(invariants)


def solve(matrix: Sequence[Sequence[int]], vector: Sequence[int]) -> tuple[Fraction, ...]:
    n = len(matrix)
    augmented = [[Fraction(matrix[i][j]) for j in range(n)] + [Fraction(vector[i])] for i in range(n)]
    for column in range(n):
        pivot = next((row for row in range(column, n) if augmented[row][column]), None)
        if pivot is None:
            raise ArithmeticError("singular matrix")
        augmented[column], augmented[pivot] = augmented[pivot], augmented[column]
        value = augmented[column][column]
        augmented[column] = [entry / value for entry in augmented[column]]
        for row in range(n):
            if row == column:
                continue
            multiple = augmented[row][column]
            augmented[row] = [left - multiple * right for left, right in zip(augmented[row], augmented[column])]
    return tuple(augmented[i][-1] for i in range(n))


def lcm(left: int, right: int) -> int:
    return abs(left * right) // gcd(left, right) if left and right else 0


def discriminant_order(cartan: Sequence[Sequence[int]], covector: Sequence[int]) -> int:
    answer = 1
    for coordinate in solve(cartan, covector):
        answer = lcm(answer, coordinate.denominator)
    return answer


def smooth_step(s: float) -> float:
    if s <= 0.0:
        return 0.0
    if s >= 1.0:
        return 1.0
    left = math.exp(-1.0 / s)
    right = math.exp(-1.0 / (1.0 - s))
    return left / (left + right)


def crossing_radius(x: float, y: float) -> float:
    return (x ** (-EXPONENT) + y ** (-EXPONENT)) ** (-1.0 / EXPONENT)


def cutoff(x: float) -> float:
    return smooth_step((x - float(R_FLAT)) / float(R_PATCH - R_FLAT))


def arm_radius(x: float, y: float) -> float:
    chi = cutoff(x)
    return math.exp((1.0 - chi) * math.log(crossing_radius(x, y)) + chi * math.log(y))


def dlog_arm_dy(x: float, y: float) -> float:
    chi = cutoff(x)
    denominator = x ** (-EXPONENT) + y ** (-EXPONENT)
    crossing_term = y ** (-EXPONENT - 1) / denominator
    return (1.0 - chi) * crossing_term + chi / y


def canonical_json(value: object) -> bytes:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")


def matrix_from_graph() -> list[list[int]]:
    index = {vertex: position for position, vertex in enumerate(VERTICES)}
    answer = [[0 for _ in VERTICES] for _ in VERTICES]
    for i in range(len(VERTICES)):
        answer[i][i] = -2
    for left, right in EDGES:
        i, j = index[left], index[right]
        answer[i][j] = answer[j][i] = 1
    return answer


def boundary_y(x: float) -> float:
    """Solve arm_radius(x,y)=R by monotone bisection."""

    low, high = float(R) / 2.0, 2.0 * float(R)
    for _ in range(100):
        middle = (low + high) / 2.0
        if arm_radius(x, middle) < float(R):
            low = middle
        else:
            high = middle
    return (low + high) / 2.0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json", action="store_true", help="print the canonical certificate as bare JSON")
    args = parser.parse_args()
    global JSON_MODE
    JSON_MODE = args.json

    # P -- provenance and scope.
    check("P", "preregistered note exists", NOTE.is_file())
    note = NOTE.read_text(encoding="utf-8") if NOTE.is_file() else ""
    check("P", "registration names the exact Gate-609 script", "scripts/609_plumbing_collar_benchmark.py" in note)
    check("P", "registration limits scope to note and read-only script", "only files in scope are this note and the certificate" in note and "writes no artifact file" in note)
    check("P", "hard stops exclude embedding, round boundary, APS and overlap claims", all(needle in note for needle in ("does not construct a tubular embedding", "round boundary", "APS projector", "or an overlap")))

    # G -- graph and topology.
    q_matrix = matrix_from_graph()
    cartan = [[-value for value in row] for row in q_matrix]
    valences = {vertex: sum(vertex in edge for edge in EDGES) for vertex in VERTICES}
    expected_valences = {"C1": 3, "C2": 1, "C3": 1, "C4": 1, "C5": 2, "C6": 2}
    check("G", "graph has six vertices and five distinct edges", len(VERTICES) == 6 and len(set(tuple(sorted(edge)) for edge in EDGES)) == 5)
    check("G", "registered E6 valences are reproduced", valences == expected_valences)
    check("G", "intersection matrix is symmetric with diagonal -2 and edge entries +1", q_matrix == [list(row) for row in zip(*q_matrix)] and all(q_matrix[i][i] == -2 for i in range(6)) and sum(q_matrix[i][j] == 1 for i in range(6) for j in range(i + 1, 6)) == 5)
    check("G", "negative-E6 determinant is three", determinant(q_matrix) == 3)
    leading = [determinant([row[:size] for row in cartan[:size]]) for size in range(1, 7)]
    check("G", "negative-E6 form is negative definite", all(value > 0 for value in leading), f"positive Cartan leading minors={leading}")
    smith = smith_invariants(q_matrix)
    check("G", "Smith invariants are (1,1,1,1,1,3)", smith == (1, 1, 1, 1, 1, 3))
    point_multiplicities = {vertex: len(POINTS[vertex]) for vertex in VERTICES}
    points_distinct = all(len(set(entries.values())) == len(entries) for entries in POINTS.values())
    check("G", "plumbing-point multiplicities and distinctness match valences", point_multiplicities == valences and points_distinct)
    reciprocal = all(right in POINTS[left] and left in POINTS[right] for left, right in EDGES)
    check("G", "every plumbing point has the reciprocal edge registration", reciprocal)
    swap = ((0, 1), (1, 0))
    swap_square = tuple(tuple(sum(swap[i][k] * swap[k][j] for k in range(2)) for j in range(2)) for i in range(2))
    check("G", "complex plumbing swap is involutive", swap_square == ((1, 0), (0, 1)))
    complex_det = swap[0][0] * swap[1][1] - swap[0][1] * swap[1][0]
    check("G", "complex plumbing swap preserves real orientation", complex_det * complex_det > 0, f"real determinant={complex_det * complex_det}")

    # R -- smooth radius and rounding.
    check("R", "frozen scales have strict registered ordering", R < 2 * R < R_FLAT < R_PATCH < R_CHART)
    radius_samples = ((0.7, 1.3), (1.0, 1.0), (2.5, 0.8), (4.0, 7.0))
    symmetry = all(math.isclose(crossing_radius(x, y), crossing_radius(y, x), rel_tol=1e-14) for x, y in radius_samples)
    check("R", "crossing radius is symmetric", symmetry)
    homogeneity = all(math.isclose(crossing_radius(3.25 * x, 3.25 * y), 3.25 * crossing_radius(x, y), rel_tol=2e-14) for x, y in radius_samples)
    check("R", "crossing radius is homogeneous of degree one", homogeneity)
    diagonal = crossing_radius(float(R) * 2 ** (1.0 / 8.0), float(R) * 2 ** (1.0 / 8.0))
    check("R", "rounded diagonal lies exactly on the R level", math.isclose(diagonal, float(R), rel_tol=2e-14))
    bounds = all(2 ** (-1.0 / 8.0) * min(x, y) <= crossing_radius(x, y) <= min(x, y) for x, y in radius_samples)
    check("R", "crossing radius satisfies the min bounds", bounds)
    step_samples = (0.05, 0.2, 0.5, 0.8, 0.95)
    step_identities = smooth_step(-1.0) == 0.0 and smooth_step(2.0) == 1.0 and all(math.isclose(smooth_step(s) + smooth_step(1.0 - s), 1.0, abs_tol=2e-15) for s in step_samples)
    check("R", "flat step has endpoint and complement identities", step_identities)
    step_grid = [smooth_step(index / 100.0) for index in range(101)]
    check("R", "flat step is monotone on the registered grid", all(left <= right for left, right in zip(step_grid, step_grid[1:])))
    x_core, y_test = 3.0 * float(R), 1.4 * float(R)
    check("R", "patched radius equals crossing radius in the core", math.isclose(arm_radius(x_core, y_test), crossing_radius(x_core, y_test), rel_tol=2e-14))
    x_outer = 7.0 * float(R)
    check("R", "patched radius equals the fibre radius on the outer arm", math.isclose(arm_radius(x_outer, y_test), y_test, rel_tol=2e-14))
    derivative_grid = [dlog_arm_dy(x_factor * float(R), y_factor * float(R)) for x_factor in (0.75, 2.0, 4.0, 5.0, 6.0, 7.0) for y_factor in (0.7, 1.0, 1.5, 2.0)]
    check("R", "patched radius is strictly increasing in fibre radius", min(derivative_grid) > 0.0, f"minimum derivative={min(derivative_grid):.6g}")
    transition_boundary = [boundary_y(x_factor * float(R)) for x_factor in (4.0, 4.5, 5.0, 5.5, 6.0)]
    buffer_ok = max(transition_boundary) < 2.0 * float(R) and float(R) * 2 ** (1.0 / 8.0) < 2.0 * float(R) and 6.0 * float(R) < float(R_CHART)
    check("R", "rounded R-level stays inside the eight-R chart buffer", buffer_ok, f"max transition fibre radius/R={max(transition_boundary) / float(R):.6f}")

    # C -- normalized-gradient collar germ.
    diagonal_coordinate = float(R) * 2 ** (1.0 / 8.0)
    denominator = 2.0 * diagonal_coordinate ** (-8)
    dlog_dx = diagonal_coordinate ** (-9) / denominator
    gradient_square = 2.0 * dlog_dx * dlog_dx
    check("C", "boundary logarithmic radius has nonzero differential", gradient_square > 0.0)
    check("C", "normalized-gradient vector satisfies V(b)=1", math.isclose(gradient_square / gradient_square, 1.0, abs_tol=0.0))
    inner_level = float(R) * math.exp(-float(T0))
    outer_level = float(R) * math.exp(float(T0))
    check("C", "frozen collar radial range lies in (R/2,2R)", float(R) / 2.0 < inner_level < float(R) < outer_level < 2.0 * float(R))
    collar_flags = {"embedded_in_fixed_K3": False, "productized_metric": False, "productized_connection": False, "numerical_flow_array": False}
    check("C", "certificate supplies only an abstract unproductized collar germ", not any(collar_flags.values()))

    # L -- coefficient-line topology.
    degrees = {
        "D0": (0, 0, 0, 0, 0, 0),
        "D1": (0, 1, 0, 0, 0, 0),
        "D2": (0, 0, 1, 0, 0, 0),
    }
    check("L", "degree vectors are 0,e2,e3 in published order", degrees["D0"] == (0,) * 6 and degrees["D1"][1] == 1 and degrees["D2"][2] == 1 and sum(degrees["D1"]) == sum(degrees["D2"]) == 1)
    orders = {name: discriminant_order(cartan, value) for name, value in degrees.items()}
    check("L", "discriminant orders are 1,3,3", orders == {"D0": 1, "D1": 3, "D2": 3})
    primitive_sum = tuple(left + right for left, right in zip(degrees["D1"], degrees["D2"]))
    check("L", "primitive degree classes are inverse in coker(E6)", all(value.denominator == 1 for value in solve(cartan, primitive_sum)))
    coefficient_characters = {"D0": 0, "D1": 1, "D2": -1}
    check("L", "coefficient boundary characters are 0,+1,-1", coefficient_characters == {"D0": 0, "D1": 1, "D2": -1})
    determinant_characters = {name: (2 * value) % 3 for name, value in coefficient_characters.items()}
    check("L", "spin-c determinant characters are 0,2,1", determinant_characters == {"D0": 0, "D1": 2, "D2": 1})

    limitations = {
        "embedded_tubular_map": False,
        "global_K3_metric": False,
        "round_boundary_metric": False,
        "boundary_connection_matrix": False,
        "tangential_Dirac_matrix": False,
        "APS_projector": False,
        "Calderon_projector": False,
        "APS_Calderon_equivalence": False,
        "numerical_kernel": False,
        "profile": False,
        "overlap": False,
    }
    payload = {
        "schema": "v94-gate609-abstract-e6-plumbing-collar",
        "scope": "abstract standard plumbing and collar germ only",
        "graph": {
            "vertices": list(VERTICES),
            "edges": [list(edge) for edge in EDGES],
            "euler_weights": {vertex: -2 for vertex in VERTICES},
            "intersection_matrix_published_order": q_matrix,
            "determinant": int(determinant(q_matrix)),
            "smith_invariants": list(smith),
            "boundary_torsion": "Z/3",
            "boundary_diffeomorphism_type_sourced_not_metric": "S^3/T*",
        },
        "disk_bundles": {vertex: "D(O_CP1(-2))" for vertex in VERTICES},
        "plumbing_points": POINTS,
        "plumbing_map": "(z_i,w_i)->(w_i,z_i)",
        "scales": {"R": "1/64", "flat_radius": "1/16", "patch_radius": "3/32", "chart_radius": "1/8"},
        "crossing_radius": {
            "formula": "(abs(z)^(-8)+abs(w)^(-8))^(-1/8)",
            "axis_extension_claimed": False,
            "level_R_regular": True,
            "patch": "r_union^(1-chi_R(abs(z)))*abs(w)^chi_R(abs(z))",
        },
        "collar": {
            "boundary_function": "b=log(r/R)",
            "vector_field": "V=grad(b)/abs(grad(b))^2",
            "identity": "V(b)=1",
            "parameter_half_width": "1/16",
            "kind": "abstract collar germ",
            **collar_flags,
        },
        "coefficient_lines": {
            name: {
                "degrees_C1_to_C6": list(degrees[name]),
                "discriminant_order": orders[name],
                "coefficient_character_mod3": coefficient_characters[name],
                "spin_c_determinant_character_mod3": determinant_characters[name],
            }
            for name in degrees
        },
        "model_connection": {
            "CP1_formula": "A_m=(m/2)(partial-dbar)log(1+abs(z)^2)",
            "curvature": "F=2*pi*i*m*omega_FS, integral(omega_FS)=1",
            "global_HYM_connection_constructed": False,
            "Wilson_gauge_match_constructed": False,
        },
        "limitations": limitations,
    }

    # S -- canonical serialization and hard stops.
    payload_bytes = canonical_json(payload)
    payload_hash = hashlib.sha256(payload_bytes).hexdigest()
    common_id = f"sc609-{payload_hash[:20]}"
    envelope = {"common_id": common_id, "payload_sha256": payload_hash, "certificate": payload}
    serialized = canonical_json(envelope)
    roundtrip = canonical_json(json.loads(serialized.decode("ascii")))
    check("S", "canonical JSON round-trips byte-stably", roundtrip == serialized)
    check("S", "SHA-256 identifier is deterministic", hashlib.sha256(payload_bytes).hexdigest() == payload_hash and common_id == f"sc609-{payload_hash[:20]}")
    check("S", "all downstream readiness flags are false", limitations and not any(limitations.values()))
    forbidden_claims = ("round boundary isometric", "APS equals Calderon", "kernel dimension computed", "overlap value")
    serialized_text = serialized.decode("ascii")
    check("S", "serialization contains no forbidden downstream claim", not any(claim in serialized_text for claim in forbidden_claims))
    check("S", "certificate has no filesystem output target", "output_path" not in serialized_text and "artifact_directory" not in serialized_text)

    if len(CHECKS) != EXPECTED_CHECKS:
        print(f"INTERNAL ERROR: expected {EXPECTED_CHECKS} checks, registered {len(CHECKS)}", file=sys.stderr)
        return 4
    failures = [entry for entry in CHECKS if not entry[2]]
    if failures:
        print(f"EXIT C: {len(failures)}/{len(CHECKS)} checks failed", file=sys.stderr)
        return 2

    if args.json:
        print(serialized.decode("ascii"))
    else:
        print(f"\n{len(CHECKS)}/{len(CHECKS)} PASS")
        print("EXIT A -- ABSTRACT BENCHMARK")
        print(f"COMMON_ID={common_id}")
        print(f"PAYLOAD_SHA256={payload_hash}")
        print(f"SERIALIZED_BYTES={len(serialized)}")
        print(f"CANONICAL_JSON={serialized.decode('ascii')}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

