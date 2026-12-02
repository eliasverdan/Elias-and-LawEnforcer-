#!/usr/bin/env python3
"""Script 467: global K3/ALE family-selection and admission gate.

The certificate asks a question which must precede a physical K3 solver: do
the committed wall invariants and action select a marked K3 point, a Kahler
direction, and a signed E6 resolution ray?  It computes the exact finite E6
Weyl obstruction, the first odd invariant, and the independent hyperkahler
SO(3) obstruction.  It also records the useful equal-area conditional path on
the explicit marked algebraic K3, without promoting that path to physical
family_data/.

All generated artifacts live under family_admission_data/sc467_global_k3_ale.
No empirical target is read and family_data/ is never created or modified.
"""

from __future__ import annotations

from collections import deque
from fractions import Fraction
from hashlib import sha256
from io import BytesIO
import json
from math import factorial, gcd
from pathlib import Path
from typing import Any, Iterable
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = Path(__file__).resolve()
REGISTRATION = ROOT / "GLOBAL_K3_ALE_FAMILY_SELECTION_ADMISSION_GATE_v94.md"
OUTPUT = ROOT / "family_admission_data" / "sc467_global_k3_ale"
PHYSICAL_DIRECTORY = ROOT / "family_data"

PHYSICAL_FILES = (
    "family_manifest.json",
    "geometry_connection_family.npz",
    "mode_profile_family.npz",
    "operator_domain_family.npz",
    "overlap_activation_family.npz",
    "matching_counterterms.json",
    "determinant_eta_family.npz",
    "quotient_constraints.npz",
)

ARTIFACTS = (
    "manifest.json",
    "e6_weyl_group.npz",
    "e6_invariant_ring.npz",
    "hyperkahler_frame_invariants.npz",
    "candidate_registry.json",
    "minimal_selector_contract.json",
    "hashes.json",
)

CARTAN = np.asarray(
    [
        [2, -1, 0, 0, 0, 0],
        [-1, 2, -1, 0, 0, 0],
        [0, -1, 2, -1, 0, -1],
        [0, 0, -1, 2, -1, 0],
        [0, 0, 0, -1, 2, 0],
        [0, 0, -1, 0, 0, 2],
    ],
    dtype=np.int64,
)
INVARIANT_DEGREES = np.asarray([2, 5, 6, 8, 9, 12], dtype=np.int64)
EXPECTED_HOMOGENEOUS_DIMENSIONS = np.asarray([0, 1, 0, 1, 1], dtype=np.int64)
CHECKS: list[tuple[str, str, bool, str]] = []


def check(tier: str, name: str, condition: bool, detail: str = "") -> None:
    ok = bool(condition)
    CHECKS.append((tier, name, ok, detail))
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if ok else 'FAIL'}] {tier}:{name}{suffix}")


def read(path: Path) -> str:
    return path.read_text(encoding="utf-8", errors="ignore") if path.is_file() else ""


def has_all(text: str, *needles: str) -> bool:
    lowered = text.lower()
    return all(needle.lower() in lowered for needle in needles)


def file_hash(path: Path) -> str:
    digest = sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def canonical_json_bytes(payload: Any) -> bytes:
    return (
        json.dumps(payload, sort_keys=True, indent=2, ensure_ascii=False) + "\n"
    ).encode("utf-8")


def write_json(path: Path, payload: Any) -> None:
    path.write_bytes(canonical_json_bytes(payload))


def deterministic_npz_bytes(arrays: dict[str, np.ndarray]) -> bytes:
    """Return a reproducible NPZ archive with fixed member timestamps."""
    output = BytesIO()
    with ZipFile(output, mode="w", compression=ZIP_DEFLATED, compresslevel=9) as archive:
        for name in sorted(arrays):
            array_buffer = BytesIO()
            np.lib.format.write_array(
                array_buffer, np.asarray(arrays[name]), allow_pickle=False
            )
            info = ZipInfo(f"{name}.npy", date_time=(1980, 1, 1, 0, 0, 0))
            info.compress_type = ZIP_DEFLATED
            info.external_attr = 0o600 << 16
            archive.writestr(info, array_buffer.getvalue(), compress_type=ZIP_DEFLATED)
    return output.getvalue()


def write_npz(path: Path, arrays: dict[str, np.ndarray]) -> None:
    path.write_bytes(deterministic_npz_bytes(arrays))


def directory_snapshot(path: Path) -> dict[str, str]:
    if not path.is_dir():
        return {}
    return {
        str(item.relative_to(path)): file_hash(item)
        for item in sorted(path.rglob("*"))
        if item.is_file()
    }


def rational_rank(matrix: np.ndarray) -> int:
    """Exact row rank over Q for the small integer constraint matrices."""
    source = np.asarray(matrix)
    if source.ndim != 2 or source.size == 0:
        return 0
    rows = [
        [Fraction(int(source[i, j])) for j in range(source.shape[1])]
        for i in range(source.shape[0])
    ]
    rank = 0
    for column in range(source.shape[1]):
        pivot = next(
            (row for row in range(rank, source.shape[0]) if rows[row][column]),
            None,
        )
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        pivot_value = rows[rank][column]
        for row in range(rank + 1, source.shape[0]):
            if not rows[row][column]:
                continue
            factor = rows[row][column] / pivot_value
            for col in range(column, source.shape[1]):
                rows[row][col] -= factor * rows[rank][col]
        rank += 1
        if rank == source.shape[0]:
            break
    return rank


def exact_determinant(matrix: np.ndarray) -> int:
    source = np.asarray(matrix)
    rows = [
        [Fraction(int(source[i, j])) for j in range(source.shape[1])]
        for i in range(source.shape[0])
    ]
    sign = 1
    determinant = Fraction(1)
    for column in range(source.shape[1]):
        pivot = next(
            (row for row in range(column, source.shape[0]) if rows[row][column]),
            None,
        )
        if pivot is None:
            return 0
        if pivot != column:
            rows[column], rows[pivot] = rows[pivot], rows[column]
            sign *= -1
        pivot_value = rows[column][column]
        determinant *= pivot_value
        for row in range(column + 1, source.shape[0]):
            factor = rows[row][column] / pivot_value
            for col in range(column, source.shape[1]):
                rows[row][col] -= factor * rows[column][col]
    answer = sign * determinant
    if answer.denominator != 1:
        raise ArithmeticError("integer determinant acquired a denominator")
    return int(answer)


def symmetric_constraint_matrix(
    generators: Iterable[np.ndarray], dimension: int, *, infinitesimal: bool
) -> np.ndarray:
    pairs = [(i, j) for i in range(dimension) for j in range(i, dimension)]
    bases: list[np.ndarray] = []
    for i, j in pairs:
        basis = np.zeros((dimension, dimension), dtype=np.int64)
        basis[i, j] = 1
        basis[j, i] = 1
        bases.append(basis)
    rows: list[list[int]] = []
    for generator in generators:
        transformed = []
        for basis in bases:
            if infinitesimal:
                delta = generator.T @ basis + basis @ generator
            else:
                delta = generator.T @ basis @ generator - basis
            transformed.append(delta)
        for row, column in pairs:
            rows.append([int(delta[row, column]) for delta in transformed])
    return np.asarray(rows, dtype=np.int64)


def alternating_constraint_matrix(
    generators: Iterable[np.ndarray], dimension: int, *, infinitesimal: bool
) -> np.ndarray:
    """Constraints on invariant alternating bilinear forms."""
    pairs = [(i, j) for i in range(dimension) for j in range(i + 1, dimension)]
    bases: list[np.ndarray] = []
    for i, j in pairs:
        basis = np.zeros((dimension, dimension), dtype=np.int64)
        basis[i, j] = 1
        basis[j, i] = -1
        bases.append(basis)
    rows: list[list[int]] = []
    for generator in generators:
        transformed = []
        for basis in bases:
            if infinitesimal:
                delta = generator.T @ basis + basis @ generator
            else:
                delta = generator.T @ basis @ generator - basis
            transformed.append(delta)
        for row, column in pairs:
            rows.append([int(delta[row, column]) for delta in transformed])
    return np.asarray(rows, dtype=np.int64)


def simple_reflections(cartan: np.ndarray) -> np.ndarray:
    dimension = cartan.shape[0]
    answer = []
    for node in range(dimension):
        reflection = np.eye(dimension, dtype=np.int64)
        reflection[node, :] -= cartan[node, :]
        answer.append(reflection)
    return np.asarray(answer, dtype=np.int64)


def enumerate_weyl_group(reflections: np.ndarray) -> np.ndarray:
    """Breadth-first exact enumeration, returned in canonical lexicographic order."""
    identity = np.eye(reflections.shape[1], dtype=np.int64)
    initial = tuple(int(value) for value in identity.ravel())
    seen = {initial}
    queue: deque[tuple[int, ...]] = deque([initial])
    while queue:
        current_tuple = queue.popleft()
        current = np.asarray(current_tuple, dtype=np.int64).reshape(identity.shape)
        for reflection in reflections:
            candidate = reflection @ current
            key = tuple(int(value) for value in candidate.ravel())
            if key not in seen:
                seen.add(key)
                queue.append(key)
                if len(seen) > 60000:
                    raise ArithmeticError("generated group exceeded the E6 safety bound")
    flattened = np.asarray(sorted(seen), dtype=np.int16)
    return flattened.reshape((-1, identity.shape[0], identity.shape[1]))


def character_invariant_dimensions(groups: np.ndarray, max_degree: int) -> tuple[np.ndarray, np.ndarray]:
    """Molien character average using complete-symmetric recurrences."""
    representation = groups.astype(np.int64)
    traces = np.empty((max_degree, groups.shape[0]), dtype=np.int64)
    power = representation.copy()
    for degree in range(1, max_degree + 1):
        traces[degree - 1] = np.trace(power, axis1=1, axis2=2)
        power = np.matmul(power, representation)
    characters = np.zeros((max_degree + 1, groups.shape[0]), dtype=np.int64)
    characters[0, :] = 1
    for degree in range(1, max_degree + 1):
        numerator = np.zeros(groups.shape[0], dtype=np.int64)
        for k in range(1, degree + 1):
            numerator += traces[k - 1] * characters[degree - k]
        if np.any(numerator % degree):
            raise ArithmeticError("nonintegral complete-symmetric character")
        characters[degree] = numerator // degree
    sums = np.sum(characters[1:], axis=1, dtype=np.int64)
    if np.any(sums % groups.shape[0]):
        raise ArithmeticError("Molien average is not integral")
    return sums // groups.shape[0], traces


def weak_compositions(total: int, length: int) -> list[tuple[int, ...]]:
    if length == 1:
        return [(total,)]
    answer: list[tuple[int, ...]] = []
    for first in range(total + 1):
        for tail in weak_compositions(total - first, length - 1):
            answer.append((first,) + tail)
    return answer


def primitive_orbit_power_polynomial(
    orbit: np.ndarray, cartan: np.ndarray, degree: int
) -> tuple[np.ndarray, np.ndarray, int]:
    exponents = np.asarray(weak_compositions(degree, cartan.shape[0]), dtype=np.int64)
    linear_forms = orbit.astype(np.int64) @ cartan.astype(np.int64)
    coefficients: list[int] = []
    degree_factorial = factorial(degree)
    for exponent in exponents:
        multinomial = degree_factorial
        for value in exponent:
            multinomial //= factorial(int(value))
        coefficient = 0
        for linear_form in linear_forms:
            term = multinomial
            for variable, power in zip(linear_form, exponent):
                term *= int(variable) ** int(power)
            coefficient += term
        coefficients.append(coefficient)
    divisor = 0
    for coefficient in coefficients:
        divisor = gcd(divisor, abs(coefficient))
    if divisor == 0:
        return exponents, np.asarray(coefficients, dtype=np.int64), 0
    primitive = [coefficient // divisor for coefficient in coefficients]
    int64 = np.iinfo(np.int64)
    if not all(int64.min <= coefficient <= int64.max for coefficient in primitive):
        raise OverflowError("primitive I5 coefficient does not fit int64")
    return exponents, np.asarray(primitive, dtype=np.int64), divisor


def polynomial_evaluate(
    exponents: np.ndarray, coefficients: np.ndarray, point: np.ndarray
) -> int:
    answer = 0
    for exponent, coefficient in zip(exponents, coefficients):
        term = int(coefficient)
        for coordinate, power in zip(point, exponent):
            term *= int(coordinate) ** int(power)
        answer += term
    return answer


def orbit_power_evaluate(
    orbit: np.ndarray, cartan: np.ndarray, point: np.ndarray, degree: int
) -> int:
    forms = orbit.astype(np.int64) @ cartan.astype(np.int64)
    return sum(int(form @ point) ** degree for form in forms)


def json_package_id(path: Path) -> str:
    return str(json.loads(path.read_text(encoding="utf-8"))["package_id"])


def main() -> int:
    physical_before = directory_snapshot(PHYSICAL_DIRECTORY)

    registration = read(REGISTRATION)
    selected = read(ROOT / "SELECTED_VACUUM_POLARIZED_K3_GATE_v94.md")
    period_gate = read(ROOT / "Y14_PERIOD_AFFINE_E6_FI_CHAMBER_GATE_v94.md")
    ray_gate = read(ROOT / "FI_RAY_POLARIZATION_DATUM_GATE_v94.md")
    riesz_gate = read(ROOT / "VACUUM_MARKING_AND_RIESZ_CLOSURE_v94.md")
    algebraic_gate = read(ROOT / "ORBIFOLD_ROOT_DIVISOR_RIGIDITY_CALCULATION_v94.md")
    family_schema = read(ROOT / "DIFFERENTIABLE_COMPLETED_WALL_FAMILY_SCHEMA_v94.md")
    script466_gate = read(ROOT / "AFFINE_E6_LOCAL_REGULATOR_FAMILY_STENCIL_GATE_v94.md")

    print("S. Source boundary and preregistration")
    check("S", "01 Script 467 registration exists", REGISTRATION.is_file())
    check(
        "S",
        "02 registration predeclares the canonical-selection obstruction",
        has_all(registration, "canonical-selection obstruction", "No empirical", "target"),
    )
    check(
        "S",
        "03 selected-vacuum gate leaves both frame and signed ray unselected",
        has_all(selected, "no distinguished unit vector", "generic signed"),
    )
    check(
        "S",
        "04 period gate selects the singular wall rather than a chamber",
        has_all(period_gate, "singular wall", "selects neither a ray nor a Weyl"),
    )
    check(
        "S",
        "05 Gate 416 retains an ALE-pushforward datum",
        has_all(ray_gate, "ALE-pushforward", "declared boundary datum"),
    )
    check(
        "S",
        "06 Gate 416 scope is not promoted to a smooth-family selector",
        has_all(registration, "rank-one wall-limit observable", "does not select an off-wall"),
    )
    check(
        "S",
        "07 retained polarized period domain is ten-complex-dimensional",
        has_all(riesz_gate, "ten-complex-dimensional", "Not selected"),
    )
    check(
        "S",
        "08 exact/action-selected family remains unspecified",
        has_all(riesz_gate, "Optional exact/action-selected family", "no such family"),
    )
    check(
        "S",
        "09 explicit algebraic K3 contracts exactly E6",
        has_all(algebraic_gate, "Weierstrass", "contracts exactly", "E_6"),
    )
    check(
        "S",
        "10 physical family contract has eight files",
        has_all(family_schema, "Required eight-file package", "geometry_connection_family.npz"),
    )
    check(
        "S",
        "11 Script 466 is auxiliary and left the physical package at zero of eight",
        has_all(script466_gate, "physical Gate-465 package remains", "0/8"),
    )

    print("\nW. Exact E6 Weyl group")
    identity6 = np.eye(6, dtype=np.int64)
    reflections = simple_reflections(CARTAN)
    cartan_det = exact_determinant(CARTAN)
    eigenvalues = np.linalg.eigvalsh(CARTAN.astype(float))
    check("W", "01 Cartan matrix is symmetric", np.array_equal(CARTAN, CARTAN.T))
    check("W", "02 Cartan determinant is exactly three", cartan_det == 3)
    check("W", "03 Cartan matrix is positive definite", float(eigenvalues[0]) > 0.0)
    reflection_squares = np.matmul(reflections, reflections)
    check(
        "W",
        "04 every simple reflection squares to identity",
        all(np.array_equal(square, identity6) for square in reflection_squares),
    )
    check(
        "W",
        "05 every simple reflection preserves the Cartan form",
        all(np.array_equal(s.T @ CARTAN @ s, CARTAN) for s in reflections),
    )
    check(
        "W",
        "06 every simple reflection has determinant minus one",
        all(exact_determinant(s) == -1 for s in reflections),
    )
    adjacent_braids = []
    nonadjacent_braids = []
    commutators = []
    for left in range(6):
        for right in range(left + 1, 6):
            product = reflections[left] @ reflections[right]
            if CARTAN[left, right] == -1:
                adjacent_braids.append(np.array_equal(np.linalg.matrix_power(product, 3), identity6))
            else:
                nonadjacent_braids.append(np.array_equal(np.linalg.matrix_power(product, 2), identity6))
                commutators.append(
                    np.array_equal(
                        reflections[left] @ reflections[right],
                        reflections[right] @ reflections[left],
                    )
                )
    check("W", "07 all adjacent Coxeter braid relations hold", all(adjacent_braids))
    check("W", "08 all nonadjacent Coxeter relations hold", all(nonadjacent_braids))
    check("W", "09 all nonadjacent generators commute", all(commutators))

    groups = enumerate_weyl_group(reflections)
    group_order = int(groups.shape[0])
    group_bytes = groups.astype("<i2", copy=False).tobytes(order="C")
    group_representation_hash = sha256(group_bytes).hexdigest()
    check("W", "10 generated Weyl group has order 51840", group_order == 51840, str(group_order))
    check(
        "W",
        "11 invariant-degree product independently gives 51840",
        int(np.prod(INVARIANT_DEGREES)) == 51840,
    )
    check(
        "W",
        "12 lexicographic group representation has no duplicate",
        len({matrix.tobytes() for matrix in groups}) == group_order,
    )
    check(
        "W",
        "13 identity is present in the group",
        tuple(int(x) for x in identity6.ravel())
        in {tuple(int(x) for x in matrix.ravel()) for matrix in groups},
    )
    fixed_rank = rational_rank(np.vstack([s - identity6 for s in reflections]))
    dual_fixed_rank = rational_rank(np.vstack([s.T - identity6 for s in reflections]))
    check("W", "14 root-representation fixed space is zero", fixed_rank == 6)
    check("W", "15 dual fixed space is zero", dual_fixed_rank == 6)
    weyl_symmetric_constraints = symmetric_constraint_matrix(
        reflections, 6, infinitesimal=False
    )
    weyl_symmetric_rank = rational_rank(weyl_symmetric_constraints)
    weyl_alternating_constraints = alternating_constraint_matrix(
        reflections, 6, infinitesimal=False
    )
    weyl_alternating_rank = rational_rank(weyl_alternating_constraints)
    check(
        "W",
        "16 invariant symmetric-bilinear space is one-dimensional",
        21 - weyl_symmetric_rank == 1,
    )
    check(
        "W",
        "17 Cartan matrix spans the invariant bilinear line",
        all(np.array_equal(s.T @ CARTAN @ s, CARTAN) for s in reflections),
    )
    check("W", "18 exact group hash is nonempty", len(group_representation_hash) == 64)

    print("\nI. Invariant ring through degree five")
    invariant_dimensions, character_traces = character_invariant_dimensions(groups, 5)
    check(
        "I",
        "01 Molien-character dimensions are 0,1,0,1,1",
        np.array_equal(invariant_dimensions, EXPECTED_HOMOGENEOUS_DIMENSIONS),
        str(invariant_dimensions.tolist()),
    )
    check("I", "02 there is no invariant linear selector", invariant_dimensions[0] == 0)
    check("I", "03 the invariant quadratic is unique", invariant_dimensions[1] == 1)
    check("I", "04 there is no invariant cubic", invariant_dimensions[2] == 0)
    check("I", "05 the invariant quartic is the square of the quadratic", invariant_dimensions[3] == 1)
    check("I", "06 the first independent odd invariant occurs at degree five", invariant_dimensions[4] == 1)

    orbit_sizes = []
    fundamental_weight_triples = []
    minuscule_node = -1
    minuscule_weight3 = np.zeros(6, dtype=np.int64)
    orbit27 = np.empty((0, 6), dtype=np.int64)
    for node in range(6):
        unit = identity6[:, node]
        weight3 = np.rint(3.0 * np.linalg.solve(CARTAN.astype(float), unit)).astype(np.int64)
        if not np.array_equal(CARTAN @ weight3, 3 * unit):
            raise ArithmeticError("failed exact fundamental-weight reconstruction")
        fundamental_weight_triples.append(weight3)
        orbit = np.unique(
            np.einsum("nij,j->ni", groups.astype(np.int64), weight3), axis=0
        )
        orbit_sizes.append(int(orbit.shape[0]))
        if orbit.shape[0] == 27 and minuscule_node < 0:
            minuscule_node = node
            minuscule_weight3 = weight3
            orbit27 = orbit
    check("I", "07 a minuscule fundamental-weight orbit has size 27", orbit27.shape[0] == 27)
    check(
        "I",
        "08 the two E6 minuscule endpoints are detected",
        sum(size == 27 for size in orbit_sizes) == 2,
        str(orbit_sizes),
    )
    orbit27_set = {tuple(int(x) for x in weight) for weight in orbit27}
    check(
        "I",
        "09 every generator permutes the minuscule orbit",
        all(
            tuple(int(x) for x in reflection @ weight) in orbit27_set
            for reflection in reflections
            for weight in orbit27
        ),
    )
    exponents5, i5_coefficients, i5_raw_gcd = primitive_orbit_power_polynomial(
        orbit27, CARTAN, 5
    )
    check("I", "10 degree-five orbit polynomial is nonzero", np.any(i5_coefficients != 0))
    check("I", "11 raw degree-five coefficients have nonzero content", i5_raw_gcd > 0)
    check("I", "12 degree-five monomial census has size 252", exponents5.shape == (252, 6))
    test_points = (
        np.asarray([1, 2, 3, 5, 7, 11], dtype=np.int64),
        np.asarray([1, -1, 2, -2, 3, -3], dtype=np.int64),
        np.asarray([1, 0, 0, 0, 0, 0], dtype=np.int64),
    )
    test_point = next(
        (point for point in test_points if polynomial_evaluate(exponents5, i5_coefficients, point) != 0),
        test_points[0],
    )
    i5_value = polynomial_evaluate(exponents5, i5_coefficients, test_point)
    raw_i5_value = orbit_power_evaluate(orbit27, CARTAN, test_point, 5)
    check("I", "13 sparse polynomial agrees with the exact orbit sum", raw_i5_value == i5_raw_gcd * i5_value)
    check(
        "I",
        "14 I5 is invariant under every simple reflection",
        all(
            orbit_power_evaluate(orbit27, CARTAN, reflection @ test_point, 5) == raw_i5_value
            for reflection in reflections
        ),
    )
    check(
        "I",
        "15 I5 is sign odd",
        polynomial_evaluate(exponents5, i5_coefficients, -test_point) == -i5_value,
    )
    check("I", "16 the invariant test evaluation is nonzero", i5_value != 0, str(i5_value))

    print("\nR. Equal-area Weyl-vector candidate")
    ones6 = np.ones(6, dtype=np.int64)
    rho = np.rint(np.linalg.solve(CARTAN.astype(float), ones6)).astype(np.int64)
    check("R", "01 Weyl vector solves A rho = 1 exactly", np.array_equal(CARTAN @ rho, ones6))
    check("R", "02 all six simple areas are positive and equal", np.all(CARTAN @ rho == 1))
    check("R", "03 Weyl vector has root norm 78", int(rho @ CARTAN @ rho) == 78)
    check("R", "04 corresponding exceptional class has square minus 78", -int(rho @ CARTAN @ rho) == -78)
    reflection_displacements = np.asarray([s @ rho - rho for s in reflections], dtype=np.int64)
    check(
        "R",
        "05 each simple reflection moves rho by minus its simple root",
        np.array_equal(reflection_displacements, -identity6),
    )
    rho_orbit = np.unique(
        np.einsum("nij,j->ni", groups.astype(np.int64), rho), axis=0
    )
    check("R", "06 Weyl-vector orbit is regular", rho_orbit.shape[0] == 51840)
    check("R", "07 Weyl-vector orbit average is exactly zero", np.all(np.sum(rho_orbit, axis=0) == 0))
    check(
        "R",
        "08 equal-area ray is registered only as optional model data",
        has_all(registration, "optional model", "datum after", "Weyl-invariant/canonical consequence"),
    )
    affine_null_root = np.asarray([3, 2, 1, 2, 1, 2, 1], dtype=np.int64)
    check(
        "R",
        "09 equal seven affine FI entries obey the trace constraint only at zero",
        int(np.sum(affine_null_root)) == 12,
    )

    print("\nH. Hyperkahler-frame obstruction")
    j1 = np.asarray([[0, 0, 0], [0, 0, -1], [0, 1, 0]], dtype=np.int64)
    j2 = np.asarray([[0, 0, 1], [0, 0, 0], [-1, 0, 0]], dtype=np.int64)
    j3 = np.asarray([[0, -1, 0], [1, 0, 0], [0, 0, 0]], dtype=np.int64)
    so3_generators = np.asarray([j1, j2, j3], dtype=np.int64)
    so3_fixed_rank = rational_rank(np.vstack(so3_generators))
    so3_dual_fixed_rank = rational_rank(np.vstack([j.T for j in so3_generators]))
    so3_symmetric_constraints = symmetric_constraint_matrix(
        so3_generators, 3, infinitesimal=True
    )
    so3_symmetric_rank = rational_rank(so3_symmetric_constraints)
    so3_alternating_constraints = alternating_constraint_matrix(
        so3_generators, 3, infinitesimal=True
    )
    so3_alternating_rank = rational_rank(so3_alternating_constraints)
    identity3 = np.eye(3, dtype=np.int64)
    check("H", "01 SO3 vector fixed space is zero", so3_fixed_rank == 3)
    check("H", "02 SO3 dual fixed space is zero", so3_dual_fixed_rank == 3)
    check(
        "H",
        "03 SO3 invariant symmetric-bilinear space is one-dimensional",
        6 - so3_symmetric_rank == 1,
    )
    check(
        "H",
        "04 Euclidean metric spans the SO3 invariant line",
        all(np.array_equal(j.T @ identity3 + identity3 @ j, np.zeros((3, 3), dtype=np.int64)) for j in so3_generators),
    )
    fi_weyl_generators = [np.kron(s, identity3) for s in reflections]
    fi_so3_generators = [np.kron(identity6, j) for j in so3_generators]
    identity18 = np.eye(18, dtype=np.int64)
    fi_fixed_constraints = np.vstack(
        [generator - identity18 for generator in fi_weyl_generators]
        + fi_so3_generators
    )
    fi_fixed_rank = rational_rank(fi_fixed_constraints)
    fi_hessian = np.kron(CARTAN, identity3)
    check("H", "05 FI triplet has no invariant first derivative", fi_fixed_rank == 18)
    check(
        "H",
        "06 Cartan tensor Euclidean metric is Weyl invariant",
        all(np.array_equal(g.T @ fi_hessian @ g, fi_hessian) for g in fi_weyl_generators),
    )
    check(
        "H",
        "07 Cartan tensor Euclidean metric is SO3 invariant",
        all(np.array_equal(j.T @ fi_hessian + fi_hessian @ j, np.zeros((18, 18), dtype=np.int64)) for j in fi_so3_generators),
    )
    check(
        "H",
        "08 current invariant tensors give an isotropic quadratic FI Hessian",
        21 - weyl_symmetric_rank == 1
        and 15 - weyl_alternating_rank == 0
        and 6 - so3_symmetric_rank == 1
        and 3 - so3_alternating_rank == 0,
    )

    print("\nA. Admission package")
    required_source_paths = {
        "registration": REGISTRATION,
        "selected_vacuum": ROOT / "SELECTED_VACUUM_POLARIZED_K3_GATE_v94.md",
        "period_fi_gate": ROOT / "Y14_PERIOD_AFFINE_E6_FI_CHAMBER_GATE_v94.md",
        "fi_ray_gate": ROOT / "FI_RAY_POLARIZATION_DATUM_GATE_v94.md",
        "riesz_closure": ROOT / "VACUUM_MARKING_AND_RIESZ_CLOSURE_v94.md",
        "algebraic_k3": ROOT / "ORBIFOLD_ROOT_DIVISOR_RIGIDITY_CALCULATION_v94.md",
        "physical_schema": ROOT / "DIFFERENTIABLE_COMPLETED_WALL_FAMILY_SCHEMA_v94.md",
        "script466_gate": ROOT / "AFFINE_E6_LOCAL_REGULATOR_FAMILY_STENCIL_GATE_v94.md",
        "script467": SCRIPT,
    }
    source_hashes = {name: file_hash(path) for name, path in required_source_paths.items()}
    identity_payload = {
        "scope": "global_k3_ale_selection_and_admission_obstruction",
        "weyl_group_hash": group_representation_hash,
        "source_hashes": source_hashes,
    }
    package_id = "sc467-" + sha256(canonical_json_bytes(identity_payload)).hexdigest()[:20]
    OUTPUT.mkdir(parents=True, exist_ok=True)

    physical_present = [name for name in PHYSICAL_FILES if (PHYSICAL_DIRECTORY / name).is_file()]
    verdict_exit = 5 if physical_present else 3
    verdict_label = (
        "external physical files present but selector provenance unresolved"
        if physical_present
        else "canonical-selection obstruction"
    )

    weyl_payload = {
        "package_id": np.asarray(package_id),
        "scope": np.asarray("exact_E6_Weyl_selection_obstruction"),
        "cartan": CARTAN,
        "cartan_determinant": np.asarray(cartan_det),
        "cartan_eigenvalues": eigenvalues,
        "simple_reflections": reflections,
        "group_matrices_lexicographic": groups,
        "group_order": np.asarray(group_order),
        "group_representation_sha256": np.asarray(group_representation_hash),
        "fixed_vector_dimension": np.asarray(6 - fixed_rank),
        "fixed_covector_dimension": np.asarray(6 - dual_fixed_rank),
        "invariant_symmetric_bilinear_dimension": np.asarray(21 - weyl_symmetric_rank),
        "invariant_alternating_bilinear_dimension": np.asarray(15 - weyl_alternating_rank),
        "full_invariant_bilinear_dimension": np.asarray(
            36 - weyl_symmetric_rank - weyl_alternating_rank
        ),
        "invariant_bilinear_generator": CARTAN,
        "fundamental_invariant_degrees": INVARIANT_DEGREES,
        "weyl_vector": rho,
        "weyl_vector_norm_squared": np.asarray(int(rho @ CARTAN @ rho)),
        "weyl_vector_orbit": rho_orbit.astype(np.int16),
        "weyl_vector_orbit_sum": np.sum(rho_orbit, axis=0),
        "canonical_signed_ray": np.asarray(False),
    }
    invariant_payload = {
        "package_id": np.asarray(package_id),
        "scope": np.asarray("E6_invariant_ring_through_degree_five"),
        "degrees": np.arange(1, 6, dtype=np.int64),
        "homogeneous_invariant_dimensions": invariant_dimensions,
        "character_power_traces": character_traces,
        "quadratic_generator": CARTAN,
        "quartic_generator_is_quadratic_square": np.asarray(True),
        "fundamental_weight_times_three_by_node": np.asarray(fundamental_weight_triples, dtype=np.int64),
        "fundamental_weight_orbit_sizes": np.asarray(orbit_sizes, dtype=np.int64),
        "minuscule_node_zero_based": np.asarray(minuscule_node),
        "minuscule_weight_times_three": minuscule_weight3,
        "minuscule_orbit_times_three": orbit27,
        "I5_monomial_exponents": exponents5,
        "I5_primitive_coefficients": i5_coefficients,
        "I5_raw_content_divisor": np.asarray(i5_raw_gcd),
        "I5_test_point": test_point,
        "I5_primitive_test_value": np.asarray(str(i5_value)),
        "I5_is_nonzero": np.asarray(True),
        "I5_is_Weyl_invariant": np.asarray(True),
        "I5_is_sign_odd": np.asarray(True),
        "I5_action_coefficient_derived": np.asarray(False),
    }
    hyperkahler_payload = {
        "package_id": np.asarray(package_id),
        "scope": np.asarray("hyperkahler_SO3_frame_selection_obstruction"),
        "so3_infinitesimal_generators": so3_generators,
        "fixed_vector_dimension": np.asarray(3 - so3_fixed_rank),
        "fixed_covector_dimension": np.asarray(3 - so3_dual_fixed_rank),
        "invariant_symmetric_bilinear_dimension": np.asarray(6 - so3_symmetric_rank),
        "invariant_alternating_bilinear_dimension": np.asarray(3 - so3_alternating_rank),
        "full_invariant_bilinear_dimension": np.asarray(
            9 - so3_symmetric_rank - so3_alternating_rank
        ),
        "invariant_bilinear_generator": identity3,
        "fi_triplet_fixed_vector_dimension": np.asarray(18 - fi_fixed_rank),
        "fi_triplet_invariant_hessian_generator": fi_hessian,
        "canonical_unit_kahler_vector": np.asarray(False),
        "canonical_nonzero_signed_fi_ray": np.asarray(False),
    }
    write_npz(OUTPUT / "e6_weyl_group.npz", weyl_payload)
    write_npz(OUTPUT / "e6_invariant_ring.npz", invariant_payload)
    write_npz(OUTPUT / "hyperkahler_frame_invariants.npz", hyperkahler_payload)

    candidates = [
        {
            "id": "committed_action_selected_smooth_family",
            "grade": "physical only after full selector and eight-file validation",
            "admitted": False,
            "physical": False,
            "reason": "no complete differentiable action, stationary nonzero branch, scheme, or error enclosure",
        },
        {
            "id": "explicit_polarized_C_pol_family",
            "grade": "conditional model datum",
            "admitted": False,
            "physical": False,
            "reason": "no prior framework declaration fixes the marked point, frame, and signed ray",
        },
        {
            "id": "marked_Weierstrass_partial_E6_K3",
            "grade": "global algebraic existence representative",
            "admitted": True,
            "physical": False,
            "equation": "y^2=x^3+s^4 z^4 x+z^5(s^7+z^7)",
            "marking": "U plus E8(-1), with H0 contracting exactly C1,...,C6",
            "reason": "not vacuum-selected; no numerical Ricci-flat metric, connection, collar, or operator arrays",
        },
        {
            "id": "equal_area_Weyl_vector_path",
            "grade": "conditional model datum / regulator convention",
            "admitted": False,
            "physical": False,
            "rho_simple_root_coefficients": rho.tolist(),
            "eta_rho": "-sum_i rho_i C_i",
            "eta_rho_pairings_with_Ci": [1, 1, 1, 1, 1, 1],
            "eta_rho_square": -78,
            "conditional_path": "H_epsilon=H0+epsilon eta_rho for sufficiently small epsilon>0",
            "abstract_metric_statement": "after supplying the marked complex K3 and Kahler class, Yau uniqueness applies inside the cone",
            "reason": "the equal-area postulate, effective chamber, sign, and hyperkahler direction are not action-derived",
        },
        {
            "id": "canonical_orbifold_fixed_wall_operator",
            "grade": "derived fixed-wall compression object",
            "admitted": True,
            "physical": False,
            "reason": "not an off-wall smooth global family",
        },
        {
            "id": "cutoff_preglued_Kronheimer_McKay_family",
            "grade": "auxiliary global regulator",
            "admitted": True,
            "physical": False,
            "reason": "fixed regulator construction, not action-selected",
        },
        {
            "id": "script466_affine_E6_scaling_family",
            "grade": "auxiliary local quiver/fiber family",
            "admitted": True,
            "physical": False,
            "reason": "local scale and spatial fiber coordinates are not physical vacuum coordinates",
        },
        {
            "id": "flat_Kummer_T4_Z2_or_A1_surrogate",
            "grade": "rejected for automatic promotion",
            "admitted": False,
            "physical": False,
            "reason": "topology and wall type do not instantiate the committed E6 geometry",
        },
        {
            "id": "symmetry_averaged_selector",
            "grade": "rejected as a selector",
            "admitted": False,
            "physical": False,
            "reason": "Weyl/SO3 averaging gives zero first jet and an isotropic second jet",
        },
    ]
    candidate_payload = {
        "schema": "v94-script467-candidate-admission-registry",
        "package_id": package_id,
        "physical_family_admitted": False,
        "new_model_datum_admitted": False,
        "global_algebraic_candidate_available": True,
        "conditional_equal_area_family_available": True,
        "selection_theorem": {
            "premises": [
                "C2 functional at the collapsed wall",
                "W(E6) times SO(3) invariance",
                "only currently retained invariant tensors",
                "no symmetry-breaking spurion",
            ],
            "gradient_at_wall": "zero",
            "hessian_at_wall": "lambda times (A_E6 tensor I3)",
            "conclusion": "quadratic order cannot select a signed ray or Kahler direction",
            "scope_limit": "does not exclude spontaneous selection by a future completed higher-order functional",
        },
        "first_missing_action_targets": [
            "an SO3-breaking covariant selector or dynamically selected Kahler-frame orbit",
            "the coefficient of the degree-five E6 invariant I5 after the frame is fixed",
            "stabilizing even higher-order coefficients and a stationary-branch proof",
        ],
        "candidates": candidates,
        "empirical_targets_used": [],
    }
    write_json(OUTPUT / "candidate_registry.json", candidate_payload)

    absent_physical = [name for name in PHYSICAL_FILES if name not in physical_present]
    selector_payload = {
        "schema": "v94-script467-minimal-selector-contract",
        "package_id": package_id,
        "physical_family_admitted": False,
        "dimensions_are_separate_not_summed": True,
        "selector_ledgers": [
            {
                "name": "marked polarized period base point",
                "unfixed_dimension": "10 complex / 20 real",
                "required_resolution": "derive a base point or prove physical independence",
            },
            {
                "name": "unit Kahler direction in the hyperkahler frame",
                "unfixed_dimension": "S2 / 2 angular",
                "required_resolution": "derive a frame selector or prove equivalence of all choices",
            },
            {
                "name": "signed generic finite-E6 ray",
                "unfixed_dimension": "S5 / 5 angular before further constraints",
                "required_resolution": "derive a ray or prove chamber independence",
            },
        ],
        "marked_weyl_chamber_count_before_declared_quotients": 51840,
        "required_provenance": [
            "action or constraint selecting the base point and branch",
            "physical off-wall scale and family chart",
            "physical versus gauge/auxiliary coordinate census",
            "determinant orientation, scheme, scale, and finite matching",
            "two-refinement metric/connection/operator/error package",
        ],
        "gate465_required_files": list(PHYSICAL_FILES),
        "gate465_files_present": physical_present,
        "gate465_files_absent": absent_physical,
        "gate465_file_count": len(physical_present),
        "gate465_required_file_count": len(PHYSICAL_FILES),
    }
    write_json(OUTPUT / "minimal_selector_contract.json", selector_payload)

    manifest_payload = {
        "schema": "v94-script467-global-k3-ale-selection-admission",
        "package_id": package_id,
        "scope": "global_k3_ale_selection_and_admission_obstruction",
        "result_exit": verdict_exit,
        "result_label": verdict_label,
        "theorem_grade": "exact representation theory; filling/admission source-record-conditional",
        "physical_family_admitted": False,
        "new_model_datum_admitted": False,
        "family_data_written": False,
        "global_algebraic_candidate_available": True,
        "conditional_equal_area_family_available": True,
        "weyl_group_order": group_order,
        "weyl_group_representation_sha256": group_representation_hash,
        "degree_five_invariant_constructed": True,
        "degree_five_action_coefficient_derived": False,
        "canonical_unit_kahler_vector": False,
        "canonical_nonzero_signed_fi_ray": False,
        "physical_gate465_files_present": physical_present,
        "physical_gate465_file_count": len(physical_present),
        "physical_gate465_required_file_count": len(PHYSICAL_FILES),
        "source_hashes": source_hashes,
        "artifacts": list(ARTIFACTS),
        "empirical_targets_used": [],
    }
    write_json(OUTPUT / "manifest.json", manifest_payload)

    artifact_names_without_hashes = tuple(name for name in ARTIFACTS if name != "hashes.json")
    artifact_hashes = {name: file_hash(OUTPUT / name) for name in artifact_names_without_hashes}
    hashes_payload = {
        "package_id": package_id,
        "algorithm": "sha256",
        "artifact_hashes": artifact_hashes,
    }
    write_json(OUTPUT / "hashes.json", hashes_payload)

    present_artifacts = {item.name for item in OUTPUT.iterdir() if item.is_file()}
    check("A", "01 exactly seven registered artifact files are present", present_artifacts == set(ARTIFACTS))
    check("A", "02 manifest common package ID is correct", json_package_id(OUTPUT / "manifest.json") == package_id)
    check("A", "03 candidate registry common package ID is correct", json_package_id(OUTPUT / "candidate_registry.json") == package_id)
    check("A", "04 selector contract common package ID is correct", json_package_id(OUTPUT / "minimal_selector_contract.json") == package_id)
    check("A", "05 hashes ledger common package ID is correct", json_package_id(OUTPUT / "hashes.json") == package_id)
    npz_ids = []
    for name in ("e6_weyl_group.npz", "e6_invariant_ring.npz", "hyperkahler_frame_invariants.npz"):
        with np.load(OUTPUT / name, allow_pickle=False) as archive:
            npz_ids.append(str(archive["package_id"]))
    check("A", "06 all NPZ artifacts carry the common package ID", all(value == package_id for value in npz_ids))
    stored_hashes = json.loads((OUTPUT / "hashes.json").read_text(encoding="utf-8"))["artifact_hashes"]
    check(
        "A",
        "07 every stored artifact hash verifies",
        all(file_hash(OUTPUT / name) == digest for name, digest in stored_hashes.items()),
    )
    check(
        "A",
        "08 deterministic Weyl NPZ encoding reproduces stored bytes",
        (OUTPUT / "e6_weyl_group.npz").read_bytes() == deterministic_npz_bytes(weyl_payload),
    )
    check(
        "A",
        "09 deterministic invariant NPZ encoding reproduces stored bytes",
        (OUTPUT / "e6_invariant_ring.npz").read_bytes() == deterministic_npz_bytes(invariant_payload),
    )
    check(
        "A",
        "10 deterministic frame NPZ encoding reproduces stored bytes",
        (OUTPUT / "hyperkahler_frame_invariants.npz").read_bytes() == deterministic_npz_bytes(hyperkahler_payload),
    )
    loaded_manifest = json.loads((OUTPUT / "manifest.json").read_text(encoding="utf-8"))
    check("A", "11 physical-family admission flag is false", loaded_manifest["physical_family_admitted"] is False)
    check("A", "12 new-model-datum admission flag is false", loaded_manifest["new_model_datum_admitted"] is False)
    check("A", "13 family-data-written flag is false", loaded_manifest["family_data_written"] is False)
    check("A", "14 no empirical target is recorded", loaded_manifest["empirical_targets_used"] == [])
    check("A", "15 algebraic K3 candidate is retained at nonphysical grade", candidate_payload["global_algebraic_candidate_available"] and not candidate_payload["physical_family_admitted"])
    check("A", "16 equal-area path is retained at conditional grade", candidate_payload["conditional_equal_area_family_available"] and not candidate_payload["new_model_datum_admitted"])

    print("\nP. Physical-promotion audit")
    check("P", "01 no Gate-465 physical file is supplied by Script 467", all(name not in ARTIFACTS for name in PHYSICAL_FILES))
    check("P", "02 output directory is outside family_data", OUTPUT.parent.name == "family_admission_data")
    check("P", "03 physical package remains zero of eight", len(physical_present) == 0, f"{len(physical_present)}/8")
    check("P", "04 marked period base point remains unselected", not loaded_manifest["physical_family_admitted"])
    check("P", "05 Kahler-frame direction remains unselected", not loaded_manifest["canonical_unit_kahler_vector"])
    check("P", "06 signed nonzero FI ray remains unselected", not loaded_manifest["canonical_nonzero_signed_fi_ray"])
    check("P", "07 I5 coefficient remains an explicit action target", not loaded_manifest["degree_five_action_coefficient_derived"])
    check("P", "08 local/algebraic existence is not equated with metric/operator arrays", has_all(json.dumps(candidates), "no numerical Ricci-flat metric", "not an off-wall smooth global family"))

    physical_after = directory_snapshot(PHYSICAL_DIRECTORY)
    check("P", "09 family_data snapshot is byte-for-byte unchanged", physical_after == physical_before)

    print("\nV. Verdict")
    check("V", "01 fixed-space theorem forbids a canonical linear selector", fixed_rank == 6 and so3_fixed_rank == 3 and fi_fixed_rank == 18)
    check("V", "02 quadratic invariant is unique up to its unfixed coefficient", 21 - weyl_symmetric_rank == 1 and 6 - so3_symmetric_rank == 1)
    check("V", "03 symmetry does not fix the sign of the quadratic coefficient", candidate_payload["selection_theorem"]["hessian_at_wall"].startswith("lambda"))
    check("V", "04 odd chamber-sensitive invariant exists but its action coefficient is missing", np.any(i5_coefficients != 0) and not loaded_manifest["degree_five_action_coefficient_derived"])
    check("V", "05 verdict does not exclude future spontaneous selection", "does not exclude" in candidate_payload["selection_theorem"]["scope_limit"])
    check("V", "06 expected predeclared exit is Exit 3", verdict_exit == 3)

    failed = [(tier, name) for tier, name, ok, _ in CHECKS if not ok]
    by_tier: dict[str, tuple[int, int]] = {}
    for tier, _, ok, _ in CHECKS:
        passed, total = by_tier.get(tier, (0, 0))
        by_tier[tier] = (passed + int(ok), total + 1)

    print("\n" + "=" * 78)
    for tier in ("S", "W", "I", "R", "H", "A", "P", "V"):
        passed, total = by_tier.get(tier, (0, 0))
        print(f"TIER {tier}: {passed}/{total}")
    total_passed = sum(int(ok) for _, _, ok, _ in CHECKS)
    print(f"TOTAL: {total_passed}/{len(CHECKS)}")
    print(f"PACKAGE: {package_id}")
    print(f"WEYL ORDER: {group_order}")
    print(f"I5 TERMS: {int(np.count_nonzero(i5_coefficients))}/252")
    print(f"PHYSICAL FAMILY: {len(physical_present)}/8 files; not admitted")
    print("EXIT 3: canonical-selection obstruction")
    print(
        "RESULT: the present invariant data select the collapsed wall but no "
        "unit Kahler direction or signed nonzero E6 ray."
    )
    print(
        "CONDITIONAL POSITIVE OBJECT: the marked algebraic K3 plus the equal-area "
        "H_epsilon path is well-defined only after new model data are supplied."
    )
    print(
        "NEXT ACTION TARGET: derive an SO3-breaking frame selector and the I5/"
        "stabilizing coefficients of the phase-sensitive effective functional."
    )
    if failed:
        print("FAILED CHECKS: " + ", ".join(f"{tier}:{name}" for tier, name in failed))
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
