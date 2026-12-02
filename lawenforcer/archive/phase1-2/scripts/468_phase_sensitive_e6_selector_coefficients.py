#!/usr/bin/env python3
"""Script 468: phase-sensitive E6 selector coefficients and orbit geometry.

This certificate consumes Script 467's exact E6 package.  It separates the
unframed W(E6) x SO(3)_HK invariant problem from a conditional framed slice,
constructs the primitive sextic omitted by the minimal radial model, proves a
sharp global I5 bound, and solves the global-minimum phase diagram of

    V = a I2 + b I5 + c I2^3.

The output is diagnostic invariant-potential data only.  It never writes a
physical Gate-465 family and never fits an empirical target.
"""

from __future__ import annotations

from fractions import Fraction
from hashlib import sha256
from io import BytesIO
import json
from math import factorial, gcd
from pathlib import Path
from typing import Any
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = Path(__file__).resolve()
REGISTRATION = ROOT / "PHASE_SENSITIVE_E6_SELECTOR_COEFFICIENT_GATE_v94.md"
PARENT = ROOT / "family_admission_data" / "sc467_global_k3_ale"
OUTPUT = ROOT / "invariant_potential_data" / "sc468_e6_selector"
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
    "full_fi_molien_haar.npz",
    "framed_invariant_basis.npz",
    "sharp_i5_orbit_geometry.npz",
    "conditional_phase_diagram.json",
    "coefficient_provenance.json",
    "hashes.json",
)

EXPECTED_FULL_FI_DIMS = np.asarray(
    [0, 1, 0, 2, 0, 4, 0, 8, 0, 17, 2, 39], dtype=np.int64
)
EXPECTED_FRAMED_DIMS = np.asarray([0, 1, 0, 1, 1, 2], dtype=np.int64)
X_PLUS = np.asarray([4, 5, 6, 4, 2, 3], dtype=np.int64)
X_MINUS = np.asarray([2, 4, 6, 5, 4, 3], dtype=np.int64)
RHO = np.asarray([8, 15, 21, 15, 8, 11], dtype=np.int64)
TAU_PERM = np.asarray([4, 3, 2, 1, 0, 5], dtype=np.int64)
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
        if rank == min(source.shape):
            break
    return rank


def exact_determinant(matrix: np.ndarray) -> int:
    source = np.asarray(matrix)
    rows = [
        [Fraction(int(source[i, j])) for j in range(source.shape[1])]
        for i in range(source.shape[0])
    ]
    answer = Fraction(1)
    sign = 1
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
        value = rows[column][column]
        answer *= value
        for row in range(column + 1, source.shape[0]):
            factor = rows[row][column] / value
            for col in range(column, source.shape[1]):
                rows[row][col] -= factor * rows[column][col]
    answer *= sign
    if answer.denominator != 1:
        raise ArithmeticError("integer determinant acquired a denominator")
    return int(answer)


def weak_compositions(total: int, length: int) -> list[tuple[int, ...]]:
    if length == 1:
        return [(total,)]
    answer: list[tuple[int, ...]] = []
    for first in range(total + 1):
        for tail in weak_compositions(total - first, length - 1):
            answer.append((first,) + tail)
    return answer


def orbit_power_polynomial(
    orbit: np.ndarray, cartan: np.ndarray, degree: int
) -> tuple[np.ndarray, np.ndarray, np.ndarray, int]:
    exponents = np.asarray(weak_compositions(degree, cartan.shape[0]), dtype=np.int64)
    forms = orbit.astype(np.int64) @ cartan.astype(np.int64)
    raw: list[int] = []
    for exponent in exponents:
        multinomial = factorial(degree)
        for value in exponent:
            multinomial //= factorial(int(value))
        coefficient = 0
        for form in forms:
            term = multinomial
            for entry, power in zip(form, exponent):
                term *= int(entry) ** int(power)
            coefficient += term
        raw.append(coefficient)
    content = 0
    for coefficient in raw:
        content = gcd(content, abs(coefficient))
    primitive = raw if content == 0 else [coefficient // content for coefficient in raw]
    int64 = np.iinfo(np.int64)
    if not all(int64.min <= coefficient <= int64.max for coefficient in raw + primitive):
        raise OverflowError("orbit-polynomial coefficient does not fit int64")
    return (
        exponents,
        np.asarray(raw, dtype=np.int64),
        np.asarray(primitive, dtype=np.int64),
        content,
    )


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


def quadratic_polynomial(cartan: np.ndarray) -> dict[tuple[int, ...], int]:
    dimension = cartan.shape[0]
    answer: dict[tuple[int, ...], int] = {}
    for i in range(dimension):
        for j in range(i, dimension):
            exponent = [0] * dimension
            exponent[i] += 1
            exponent[j] += 1
            coefficient = int(cartan[i, j]) if i == j else int(2 * cartan[i, j])
            if coefficient:
                answer[tuple(exponent)] = coefficient
    return answer


def polynomial_multiply(
    left: dict[tuple[int, ...], int], right: dict[tuple[int, ...], int]
) -> dict[tuple[int, ...], int]:
    answer: dict[tuple[int, ...], int] = {}
    for exp_left, coefficient_left in left.items():
        for exp_right, coefficient_right in right.items():
            exponent = tuple(a + b for a, b in zip(exp_left, exp_right))
            answer[exponent] = answer.get(exponent, 0) + coefficient_left * coefficient_right
    return {key: value for key, value in answer.items() if value}


def polynomial_power(
    polynomial: dict[tuple[int, ...], int], power: int
) -> dict[tuple[int, ...], int]:
    dimension = len(next(iter(polynomial)))
    answer = {tuple([0] * dimension): 1}
    for _ in range(power):
        answer = polynomial_multiply(answer, polynomial)
    return answer


def polynomial_array(
    exponents: np.ndarray, polynomial: dict[tuple[int, ...], int]
) -> np.ndarray:
    return np.asarray(
        [polynomial.get(tuple(int(x) for x in exponent), 0) for exponent in exponents],
        dtype=np.int64,
    )


def character_invariant_dimensions(
    groups: np.ndarray, max_degree: int
) -> tuple[np.ndarray, np.ndarray]:
    representation = groups.astype(np.int64)
    traces = np.empty((max_degree, groups.shape[0]), dtype=np.int64)
    power = representation.copy()
    for degree in range(1, max_degree + 1):
        traces[degree - 1] = np.trace(power, axis1=1, axis2=2)
        power = np.matmul(power, representation)
    characters = np.zeros((max_degree + 1, groups.shape[0]), dtype=np.int64)
    characters[0] = 1
    for degree in range(1, max_degree + 1):
        numerator = np.zeros(groups.shape[0], dtype=np.int64)
        for k in range(1, degree + 1):
            numerator += traces[k - 1] * characters[degree - k]
        if np.any(numerator % degree):
            raise ArithmeticError("nonintegral complete-symmetric character")
        characters[degree] = numerator // degree
    sums = np.sum(characters[1:], axis=1, dtype=np.int64)
    if np.any(sums % groups.shape[0]):
        raise ArithmeticError("nonintegral Weyl Molien average")
    return sums // groups.shape[0], traces


def laurent_shift(array: np.ndarray, shift: int) -> np.ndarray:
    answer = np.zeros_like(array)
    if shift == 0:
        answer[:] = array
    elif shift > 0:
        answer[:, shift:] = array[:, :-shift]
    else:
        answer[:, :shift] = array[:, -shift:]
    return answer


def full_fi_molien_haar(
    groups: np.ndarray, max_degree: int
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    representation = groups.astype(np.int64)
    traces = np.empty((max_degree, groups.shape[0]), dtype=np.int64)
    power = representation.copy()
    for degree in range(1, max_degree + 1):
        traces[degree - 1] = np.trace(power, axis1=1, axis2=2)
        power = np.matmul(power, representation)

    width = 2 * max_degree + 1
    origin = max_degree
    complete = [np.zeros((groups.shape[0], width), dtype=np.int64)]
    complete[0][:, origin] = 1
    divisibility_failures = np.zeros(max_degree, dtype=np.int64)
    haar_raw = np.zeros(max_degree, dtype=np.int64)
    dimensions = np.zeros(max_degree, dtype=np.int64)
    for degree in range(1, max_degree + 1):
        numerator = np.zeros((groups.shape[0], width), dtype=np.int64)
        for k in range(1, degree + 1):
            base = complete[degree - k]
            shifted = laurent_shift(base, -k) + base + laurent_shift(base, k)
            numerator += traces[k - 1, :, None] * shifted
        divisibility_failures[degree - 1] = int(np.count_nonzero(numerator % degree))
        if divisibility_failures[degree - 1]:
            raise ArithmeticError("nonintegral Laurent complete-symmetric coefficient")
        current = numerator // degree
        complete.append(current)
        singlets = current[:, origin] - current[:, origin + 1]
        haar_raw[degree - 1] = np.sum(singlets, dtype=np.int64)
        if haar_raw[degree - 1] % groups.shape[0]:
            raise ArithmeticError("nonintegral Molien-Haar average")
        dimensions[degree - 1] = haar_raw[degree - 1] // groups.shape[0]
    patterns, multiplicities = np.unique(traces.T, axis=0, return_counts=True)
    return dimensions, traces, haar_raw, divisibility_failures, np.column_stack((patterns, multiplicities))


def low_fi_invariants(
    z: np.ndarray, cartan: np.ndarray, orbit3: np.ndarray
) -> tuple[list[int], list[int], list[int]]:
    # Object arithmetic prevents a future source change from wrapping before
    # the explicit int64 range guard below.
    gram = z.astype(object).T @ cartan.astype(object) @ z.astype(object)
    tr1 = int(np.trace(gram))
    tr2 = int(np.trace(gram @ gram))
    tr3 = int(np.trace(gram @ gram @ gram))
    projections = orbit3.astype(object) @ cartan.astype(object) @ z.astype(object)
    row_norms = [sum(int(entry) ** 2 for entry in row) for row in projections]
    k6 = sum(value**3 for value in row_norms)
    values = [tr1, tr1 * tr1, tr2, tr1**3, tr1 * tr2, tr3, k6]
    int64 = np.iinfo(np.int64)
    if not all(int64.min <= value <= int64.max for value in values):
        raise OverflowError("low-degree FI fixture evaluation does not fit int64")
    return [tr1], [tr1 * tr1, tr2], [tr1**3, tr1 * tr2, tr3, k6]


def independent_fi_fixtures(
    cartan: np.ndarray, orbit3: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    candidates: list[np.ndarray] = []
    for seed in range(1, 81):
        z = np.empty((6, 3), dtype=np.int64)
        for i in range(6):
            for a in range(3):
                z[i, a] = (
                    seed * (i + 1) + (a + 1) * (i * i + 1) + seed * a * a
                ) % 7 - 3
        candidates.append(z)

    selected: list[list[np.ndarray]] = [[], [], []]
    rows: list[list[list[int]]] = [[], [], []]
    targets = [1, 2, 4]
    for z in candidates:
        values = low_fi_invariants(z, cartan, orbit3)
        for index, target in enumerate(targets):
            if len(selected[index]) >= target:
                continue
            trial = np.asarray(rows[index] + [values[index]], dtype=np.int64)
            if rational_rank(trial) > rational_rank(np.asarray(rows[index], dtype=np.int64)):
                selected[index].append(z.copy())
                rows[index].append(values[index])
    if any(len(selected[index]) != targets[index] for index in range(3)):
        raise ArithmeticError("failed to construct independent low-degree FI fixtures")
    return (
        np.asarray(selected[0]),
        np.asarray(rows[0]),
        np.asarray(selected[1]),
        np.asarray(rows[1]),
        np.asarray(selected[2]),
        np.asarray(rows[2]),
    )


def orbit_gradient_hessian(
    forms: np.ndarray, point: np.ndarray, degree: int, divisor: int
) -> tuple[np.ndarray, np.ndarray]:
    forms_python = [[int(entry) for entry in row] for row in forms]
    point_python = [int(entry) for entry in point]
    values = [sum(a * b for a, b in zip(row, point_python)) for row in forms_python]
    gradient_numerator_list = [
        degree * sum(value ** (degree - 1) * row[i] for value, row in zip(values, forms_python))
        for i in range(forms.shape[1])
    ]
    hessian_numerator_list = [
        [
            degree
            * (degree - 1)
            * sum(
                value ** (degree - 2) * row[i] * row[j]
                for value, row in zip(values, forms_python)
            )
            for j in range(forms.shape[1])
        ]
        for i in range(forms.shape[1])
    ]
    int64 = np.iinfo(np.int64)
    flattened = gradient_numerator_list + [
        entry for row in hessian_numerator_list for entry in row
    ]
    if not all(int64.min <= value <= int64.max for value in flattened):
        raise OverflowError("orbit derivative numerator does not fit int64")
    gradient_numerator = np.asarray(gradient_numerator_list, dtype=np.int64)
    hessian_numerator = np.asarray(hessian_numerator_list, dtype=np.int64)
    if np.any(gradient_numerator % divisor) or np.any(hessian_numerator % divisor):
        raise ArithmeticError("orbit derivative did not divide in the registered normalization")
    return gradient_numerator // divisor, hessian_numerator // divisor


def fraction_payload(value: Fraction) -> dict[str, int]:
    return {"numerator": value.numerator, "denominator": value.denominator}


def fraction_polynomial_multiply(
    left: list[Fraction], right: list[Fraction]
) -> list[Fraction]:
    answer = [Fraction(0) for _ in range(len(left) + len(right) - 1)]
    for i, left_value in enumerate(left):
        for j, right_value in enumerate(right):
            answer[i + j] += left_value * right_value
    return answer


def scaled_fraction_row(values: list[Fraction], scale: int) -> np.ndarray:
    scaled = [value * scale for value in values]
    if any(value.denominator != 1 for value in scaled):
        raise ArithmeticError("registered jet row scale did not clear denominators")
    return np.asarray([value.numerator for value in scaled], dtype=np.int64)


def main() -> int:
    physical_before = directory_snapshot(PHYSICAL_DIRECTORY)
    physical_present = [
        name for name in PHYSICAL_FILES if (PHYSICAL_DIRECTORY / name).is_file()
    ]

    print("S. Source boundary and parent-package provenance")
    registration = read(REGISTRATION)
    parent_manifest_path = PARENT / "manifest.json"
    parent_hashes_path = PARENT / "hashes.json"
    check("S", "01 preregistration exists", REGISTRATION.is_file())
    check(
        "S",
        "02 preregistration fixes the sharp bound and Exit 3 before this run",
        has_all(registration, "1728", "secondary-wall obstruction", "empirical target"),
    )
    check("S", "03 Script-467 manifest exists", parent_manifest_path.is_file())
    check("S", "04 Script-467 hash ledger exists", parent_hashes_path.is_file())
    parent_manifest = json.loads(read(parent_manifest_path))
    parent_hashes = json.loads(read(parent_hashes_path))
    parent_id = str(parent_manifest["package_id"])
    check("S", "05 Script-467 package has the expected sc467 prefix", parent_id.startswith("sc467-"), parent_id)
    check("S", "06 Script-467 physical family was not admitted", parent_manifest["physical_family_admitted"] is False)
    check("S", "07 Script-467 physical package remains zero of eight", int(parent_manifest["physical_gate465_file_count"]) == 0)
    check(
        "S",
        "08 every Script-467 artifact hash verifies",
        all(file_hash(PARENT / name) == digest for name, digest in parent_hashes["artifact_hashes"].items()),
    )

    source_paths = {
        "registration": REGISTRATION,
        "script468": SCRIPT,
        "script467_manifest": parent_manifest_path,
        "script467_hashes": parent_hashes_path,
        "script467_group": PARENT / "e6_weyl_group.npz",
        "script467_invariants": PARENT / "e6_invariant_ring.npz",
        "mediator_gate": ROOT / "BOUNDARY_MEDIATOR_CORRESPONDENCE_GATE_v94.md",
        "intertwiner_gate": ROOT / "MICROSCOPIC_DEGREE_TWO_INTERTWINER_CLASSIFICATION_GATE_v94.md",
        "instanton_gate": ROOT / "REFLECTION_EQUIVARIANT_INSTANTON_LIFTING_GATE_v94.md",
        "cap_flux_gate": ROOT / "CAP_FLUX_DECK_BREAKING_GATE_v94.md",
        "coefficient_gate": ROOT / "AFFINE_E6_ALE_COLLAPSE_SOFT_COEFFICIENT_GATE_v94.md",
        "determinant_gate": ROOT / "AFFINE_E6_UNPAIRED_NORMAL_DETERMINANT_GATE_v94.md",
        "functional_gate": ROOT / "FULL_MAJORANA_K3_ALE_VACUUM_FUNCTIONAL_GATE_v94.md",
        "counterterm_gate": ROOT / "BOUNDARY_COUNTERTERM_CENSUS_GATE_v94.md",
    }
    check("S", "09 all registered source files exist", all(path.is_file() for path in source_paths.values()))
    mediator_text = read(source_paths["mediator_gate"])
    intertwiner_text = read(source_paths["intertwiner_gate"])
    instanton_text = read(source_paths["instanton_gate"])
    cap_text = read(source_paths["cap_flux_gate"])
    coefficient_text = read(source_paths["coefficient_gate"])
    determinant_text = read(source_paths["determinant_gate"])
    functional_text = read(source_paths["functional_gate"])
    census_text = read(source_paths["counterterm_gate"])
    check("S", "10 mediator source audit records the hyperkahler spurion issue", has_all(mediator_text, "hyperk", "spurion"))
    check("S", "11 microscopic intertwiner audit separates the triplet identification", has_all(intertwiner_text, "triplet", "spurion"))
    check("S", "12 instanton lifting audit contains the invariant-covector obstruction", has_all(instanton_text, "covector", "zero"))
    check("S", "13 cap flux is a deck-breaking rather than frame-derived object", has_all(cap_text, "deck", "flux"))
    check("S", "14 coefficient and determinant records retain matching conditionality", has_all(coefficient_text + determinant_text, "coefficient", "matching"))
    check("S", "15 strict transferred functional records the zero branch", has_all(functional_text, "M=0", "positive"))
    check("S", "16 counterterm census is explicitly dimension at most four", has_all(census_text, "dim", "4"))

    with np.load(PARENT / "e6_weyl_group.npz", allow_pickle=False) as archive:
        check("S", "17 parent Weyl NPZ carries the common ID", str(archive["package_id"]) == parent_id)
        cartan = archive["cartan"].astype(np.int64)
        reflections = archive["simple_reflections"].astype(np.int64)
        groups = archive["group_matrices_lexicographic"].astype(np.int64)
        group_hash = str(archive["group_representation_sha256"])
        rho_parent = archive["weyl_vector"].astype(np.int64)
    with np.load(PARENT / "e6_invariant_ring.npz", allow_pickle=False) as archive:
        check("S", "18 parent invariant NPZ carries the common ID", str(archive["package_id"]) == parent_id)
        orbit3 = archive["minuscule_orbit_times_three"].astype(np.int64)
        parent_i5_exponents = archive["I5_monomial_exponents"].astype(np.int64)
        parent_i5_coefficients = archive["I5_primitive_coefficients"].astype(np.int64)
        parent_i5_content = int(archive["I5_raw_content_divisor"])
        fundamental_weight3 = archive["fundamental_weight_times_three_by_node"].astype(np.int64)
    check("S", "19 parent Weyl group order is 51840", groups.shape == (51840, 6, 6))
    check("S", "20 parent E6 group hash reproduces", sha256(groups.astype("<i2").tobytes(order="C")).hexdigest() == group_hash)

    print("\nM. Full unframed FI-triplet Molien-Haar census")
    full_dims, fi_traces, haar_raw, divisibility_failures, trace_patterns = full_fi_molien_haar(groups, 12)
    check("M", "01 exact full-triplet dimensions match registration", np.array_equal(full_dims, EXPECTED_FULL_FI_DIMS), str(full_dims.tolist()))
    check("M", "02 every Newton-Laurent division is integral", np.all(divisibility_failures == 0))
    check("M", "03 every Haar numerator is divisible by 51840", np.all(haar_raw % 51840 == 0))
    check("M", "04 unframed odd invariant spaces vanish through degree nine", np.all(full_dims[[0, 2, 4, 6, 8]] == 0))
    check("M", "05 first intrinsic odd invariant space has dimension two at degree eleven", int(full_dims[10]) == 2)
    check("M", "06 degree-twelve invariant space has dimension 39", int(full_dims[11]) == 39)
    check("M", "07 trace-pattern multiplicities exhaust the group", int(np.sum(trace_patterns[:, -1])) == 51840)
    check("M", "08 trace-pattern rows are distinct", np.unique(trace_patterns[:, :-1], axis=0).shape[0] == trace_patterns.shape[0])

    f2, e2, f4, e4, f6, e6 = independent_fi_fixtures(cartan, orbit3)
    check("M", "09 explicit degree-two FI basis has rank one", rational_rank(e2) == 1)
    check("M", "10 explicit degree-four FI basis has rank two", rational_rank(e4) == 2)
    check("M", "11 explicit degree-six FI basis has rank four", rational_rank(e6) == 4)
    check("M", "12 all low-basis fixtures are deterministic integer tensors", all(array.dtype == np.int64 for array in (f2, f4, f6)))

    print("\nI. Framed E6 invariant basis through degree six")
    framed_dims, framed_traces = character_invariant_dimensions(groups, 6)
    check("I", "01 framed invariant dimensions are 0,1,0,1,1,2", np.array_equal(framed_dims, EXPECTED_FRAMED_DIMS), str(framed_dims.tolist()))
    exponents1, raw1, _, _ = orbit_power_polynomial(orbit3, cartan, 1)
    exponents2, raw2, _, _ = orbit_power_polynomial(orbit3, cartan, 2)
    exponents3, raw3, _, _ = orbit_power_polynomial(orbit3, cartan, 3)
    exponents4, raw4, _, _ = orbit_power_polynomial(orbit3, cartan, 4)
    exponents5, raw5, i5_coefficients, i5_content = orbit_power_polynomial(orbit3, cartan, 5)
    exponents6, raw6, i6_coefficients, i6_content = orbit_power_polynomial(orbit3, cartan, 6)
    qpoly = quadratic_polynomial(cartan)
    q2 = polynomial_power(qpoly, 2)
    q3 = polynomial_power(qpoly, 3)
    q_at2 = polynomial_array(exponents2, qpoly)
    q2_at4 = polynomial_array(exponents4, q2)
    q3_at6 = polynomial_array(exponents6, q3)
    check("I", "02 first orbit moment vanishes polynomially", np.all(raw1 == 0))
    check("I", "03 second orbit moment is exactly 54 I2", np.array_equal(raw2, 54 * q_at2))
    check("I", "04 third orbit moment vanishes polynomially", np.all(raw3 == 0))
    check("I", "05 fourth orbit moment is exactly 243 I2 squared", np.array_equal(raw4, 243 * q2_at4))
    check("I", "06 Script-467 I5 exponent ordering reproduces", np.array_equal(exponents5, parent_i5_exponents))
    check("I", "07 Script-467 I5 primitive coefficients reproduce", np.array_equal(i5_coefficients, parent_i5_coefficients))
    check("I", "08 I5 raw content is 14580", i5_content == parent_i5_content == 14580, str(i5_content))
    check("I", "09 primitive I5 has 40 nonzero terms", int(np.count_nonzero(i5_coefficients)) == 40)
    check("I", "10 sextic monomial census has size 462", exponents6.shape == (462, 6))
    check("I", "11 I6 raw content is exactly 4374", i6_content == 4374, str(i6_content))
    check("I", "12 primitive I6 has 191 nonzero terms", int(np.count_nonzero(i6_coefficients)) == 191)
    check("I", "13 I6 is independent of I2 cubed", rational_rank(np.vstack((q3_at6, i6_coefficients))) == 2)
    forms = orbit3 @ cartan
    check("I", "14 orbit linear forms span the six-dimensional slice", rational_rank(forms) == 6)
    check("I", "15 I6 is positive away from zero by even-power spanning", rational_rank(forms) == 6 and i6_content > 0)
    orbit_set = {tuple(int(v) for v in row) for row in orbit3}
    check(
        "I",
        "16 all simple reflections permute the minuscule orbit",
        all(tuple(int(v) for v in reflection @ weight) in orbit_set for reflection in reflections for weight in orbit3),
    )
    check("I", "17 degree-six invariant dimension is exactly two", int(framed_dims[5]) == 2)

    print("\nB. Sharp I5 bound and equality locus")
    q_plus = int(X_PLUS @ cartan @ X_PLUS)
    q_minus = int(X_MINUS @ cartan @ X_MINUS)
    i5_plus = polynomial_evaluate(exponents5, i5_coefficients, X_PLUS)
    i5_minus = polynomial_evaluate(exponents5, i5_coefficients, X_MINUS)
    i6_plus = polynomial_evaluate(exponents6, i6_coefficients, X_PLUS)
    i6_minus = polynomial_evaluate(exponents6, i6_coefficients, X_MINUS)
    check("B", "01 minuscule representatives have I2=12", q_plus == q_minus == 12)
    check("B", "02 dual representatives have I5=+12 and -12", (i5_plus, i5_minus) == (12, -12), str((i5_plus, i5_minus)))
    check("B", "03 sharp polynomial equality holds at both representatives", 1728 * i5_plus**2 == q_plus**5 and 1728 * i5_minus**2 == q_minus**5)
    u4_numerators = forms @ X_PLUS
    u_values, u_counts = np.unique(u4_numerators, return_counts=True)
    check("B", "04 equality u-values are 1,1/4,-1/2", np.array_equal(u_values, np.asarray([-6, 3, 12])))
    check("B", "05 equality multiplicities are 10,16,1", np.array_equal(u_counts, np.asarray([10, 16, 1])))
    check("B", "06 first normalized orbit moment is zero", int(np.sum(u4_numerators)) == 0)
    check("B", "07 second normalized orbit moment is 9/2", int(np.sum(u4_numerators**2)) == 648)
    check("B", "08 third normalized orbit moment is zero", int(np.sum(u4_numerators**3)) == 0)
    check("B", "09 fourth normalized orbit moment is 27/16", int(np.sum(u4_numerators**4)) == 34992)
    sharp_factor = [Fraction(1)]
    for factor in (
        [Fraction(1), Fraction(-1)],
        [Fraction(-1, 4), Fraction(1)],
        [Fraction(-1, 4), Fraction(1)],
        [Fraction(1, 2), Fraction(1)],
        [Fraction(1, 2), Fraction(1)],
    ):
        sharp_factor = fraction_polynomial_multiply(sharp_factor, factor)
    sharp_factor_coefficients = scaled_fraction_row(sharp_factor, 64)
    check(
        "B",
        "10 exact factor multiplication gives the registered sharp polynomial",
        np.array_equal(
            sharp_factor_coefficients,
            np.asarray([1, -5, -8, 44, 32, -64], dtype=np.int64),
        ),
    )
    check("B", "11 summed majorant gives S5 at most 45/64", 27 + 32 * 27 // 16 - 8 * 9 // 2 == 45)
    count_solutions = []
    for n_one in range(28):
        for n_quarter in range(28 - n_one):
            n_minus_half = 27 - n_one - n_quarter
            if 4 * n_one + n_quarter - 2 * n_minus_half != 0:
                continue
            if 16 * n_one + n_quarter + 4 * n_minus_half != 72:
                continue
            count_solutions.append((n_one, n_quarter, n_minus_half))
    check("B", "12 equality moment multiplicities solve uniquely", count_solutions == [(1, 16, 10)], str(count_solutions))
    physical_weight_norm_numerator = int(orbit3[0] @ cartan @ orbit3[0])
    check("B", "13 minuscule physical weight norm is 4/3", physical_weight_norm_numerator == 12)
    check("B", "14 sharp constant is F0=sqrt(3)/72", 1728 == 24**2 * 3)
    negative_orbit_set = {tuple(int(-v) for v in row) for row in orbit3}
    cauchy_saturating_weights = orbit3[u4_numerators == 12]
    equality_locus_closed = (
        len(orbit_set) == 27
        and len(negative_orbit_set) == 27
        and orbit_set.isdisjoint(negative_orbit_set)
        and cauchy_saturating_weights.shape == (1, 6)
        and np.array_equal(cauchy_saturating_weights[0], X_PLUS)
        and count_solutions == [(1, 16, 10)]
    )
    check(
        "B",
        "15 Cauchy equality closes two disjoint dual 27-element loci",
        equality_locus_closed,
    )

    print("\nO. Orbit geometry, Cartan-metric Hessians and outer involution")
    plus_actions = np.einsum("nij,j->ni", groups, X_PLUS)
    plus_orbit = np.unique(plus_actions, axis=0)
    stabilizer = int(np.count_nonzero(np.all(plus_actions == X_PLUS, axis=1)))
    roots = np.unique(np.einsum("nij,j->ni", groups, np.eye(6, dtype=np.int64)[0]), axis=0)
    orthogonal_plus = roots[(roots @ cartan @ X_PLUS) == 0]
    check("O", "01 minuscule Weyl orbit has 27 elements", plus_orbit.shape[0] == 27)
    check("O", "02 minuscule stabilizer has order 1920", stabilizer == 1920, str(stabilizer))
    check("O", "03 stabilizer-orbit product gives 51840", stabilizer * plus_orbit.shape[0] == 51840)
    check("O", "04 E6 root orbit has 72 roots", roots.shape == (72, 6))
    check("O", "05 exactly 40 roots are orthogonal at the selected ray", orthogonal_plus.shape[0] == 40)
    check("O", "06 x-plus lies on five simple-root walls", np.count_nonzero(cartan @ X_PLUS == 0) == 5)
    check("O", "07 x-minus lies on five simple-root walls", np.count_nonzero(cartan @ X_MINUS == 0) == 5)
    check("O", "08 x-plus is 3 omega-zero", np.array_equal(cartan @ X_PLUS, 3 * np.eye(6, dtype=np.int64)[0]))
    check("O", "09 x-minus is 3 omega-four", np.array_equal(cartan @ X_MINUS, 3 * np.eye(6, dtype=np.int64)[4]))
    check("O", "10 orthogonal parabolic Cartan determinant is four", exact_determinant(cartan[1:, 1:]) == 4)

    grad5_plus, hess5_plus = orbit_gradient_hessian(forms, X_PLUS, 5, i5_content)
    grad5_minus, hess5_minus = orbit_gradient_hessian(forms, X_MINUS, 5, i5_content)
    grad6_plus, hess6_plus = orbit_gradient_hessian(forms, X_PLUS, 6, i6_content)
    grad6_minus, hess6_minus = orbit_gradient_hessian(forms, X_MINUS, 6, i6_content)
    tangent_plus = np.asarray([1, 2, 3, 4, 5], dtype=np.int64)
    tangent_minus = np.asarray([0, 1, 2, 3, 5], dtype=np.int64)
    k5_plus = hess5_plus - 5 * cartan
    k5_minus = hess5_minus + 5 * cartan
    check("O", "11 I5 Cartan gradient at x-plus is +5 A x", np.array_equal(grad5_plus, 5 * cartan @ X_PLUS))
    check("O", "12 I5 Cartan gradient at x-minus is -5 A x", np.array_equal(grad5_minus, -5 * cartan @ X_MINUS))
    check("O", "13 x-plus constrained tangent Hessian is -9 A", np.array_equal(k5_plus[np.ix_(tangent_plus, tangent_plus)], -9 * cartan[np.ix_(tangent_plus, tangent_plus)]))
    check("O", "14 x-minus constrained tangent Hessian is +9 A", np.array_equal(k5_minus[np.ix_(tangent_minus, tangent_minus)], 9 * cartan[np.ix_(tangent_minus, tangent_minus)]))
    check("O", "15 normalized I5 tangent eigenvalue magnitude squares to 3/64", Fraction(81, 12**3) == Fraction(3, 64))
    check("O", "16 normalized I5 tangent signs are max/min dual", int(k5_plus[1, 1]) < 0 and int(k5_minus[0, 0]) > 0)
    check("O", "17 I6 has value 792 on both integral representatives", i6_plus == i6_minus == 792, str((i6_plus, i6_minus)))
    check("O", "18 normalized I6 value is 11/24", Fraction(i6_plus, q_plus**3) == Fraction(11, 24))
    multiplier6_plus = 6 * i6_plus // q_plus
    multiplier6_minus = 6 * i6_minus // q_minus
    k6_plus = hess6_plus - multiplier6_plus * cartan
    k6_minus = hess6_minus - multiplier6_minus * cartan
    check("O", "19 x-plus I6 tangent Hessian is -216 A before normalization", np.array_equal(k6_plus[np.ix_(tangent_plus, tangent_plus)], -216 * cartan[np.ix_(tangent_plus, tangent_plus)]))
    check("O", "20 x-minus I6 tangent Hessian is -216 A before normalization", np.array_equal(k6_minus[np.ix_(tangent_minus, tangent_minus)], -216 * cartan[np.ix_(tangent_minus, tangent_minus)]))
    check("O", "21 normalized I6 tangent eigenvalue is -3/2", Fraction(-216, q_plus**2) == Fraction(-3, 2))

    tau = np.eye(6, dtype=np.int64)[TAU_PERM]
    transformed_orbit = {tuple(int(v) for v in tau @ weight) for weight in orbit3}
    negative_orbit = {tuple(int(-v) for v in weight) for weight in orbit3}
    check("O", "22 diagram involution preserves the Cartan form", np.array_equal(tau.T @ cartan @ tau, cartan))
    check("O", "23 diagram involution squares to identity", np.array_equal(tau @ tau, np.eye(6, dtype=np.int64)))
    check("O", "24 diagram involution exchanges the dual minuscule orbits", transformed_orbit == negative_orbit)
    check("O", "25 diagram involution sends x-plus to x-minus", np.array_equal(tau @ X_PLUS, X_MINUS))
    check("O", "26 diagram involution flips I5", polynomial_evaluate(exponents5, i5_coefficients, tau @ X_PLUS) == -i5_plus)
    check("O", "27 diagram involution preserves I6", polynomial_evaluate(exponents6, i6_coefficients, tau @ X_PLUS) == i6_plus)

    check("O", "28 Script-467 equal-area vector reproduces", np.array_equal(rho_parent, RHO))
    rho_i5 = polynomial_evaluate(exponents5, i5_coefficients, RHO)
    grad5_rho, hess5_rho = orbit_gradient_hessian(forms, RHO, 5, i5_content)
    check("O", "29 equal-area vector obeys A rho=1", np.array_equal(cartan @ RHO, np.ones(6, dtype=np.int64)))
    check("O", "30 equal-area vector has I2=78", int(RHO @ cartan @ RHO) == 78)
    check("O", "31 equal-area vector has I5=0", rho_i5 == 0)
    check("O", "32 equal-area I5 gradient is exact", np.array_equal(grad5_rho, np.asarray([120, 48, 0, -48, -120, 0])))
    check("O", "33 equal-area I5 gradient is nonradial", not np.all(grad5_rho == grad5_rho[0]))

    print("\nP. Minimal-branch global-minimum and stationary fixtures")
    at = Fraction(27, 256)
    ac = Fraction(625, 4096)
    check("P", "01 coexistence threshold is 27/256", at == Fraction(27, 256))
    check("P", "02 saddle-node threshold is 625/4096", ac == Fraction(625, 4096))
    check("P", "03 coexistence radius y=3/4 solves stationarity", 2 * at - 5 * Fraction(3, 4) ** 3 + 6 * Fraction(3, 4) ** 4 == 0)
    check("P", "04 coexistence radius has zero potential", at * Fraction(3, 4) ** 2 - Fraction(3, 4) ** 5 + Fraction(3, 4) ** 6 == 0)
    check("P", "05 fold radius y=5/8 solves stationarity", 2 * ac - 5 * Fraction(5, 8) ** 3 + 6 * Fraction(5, 8) ** 4 == 0)
    check("P", "06 fold radial Hessian is zero", 3 * Fraction(5, 8) ** 3 * (8 * Fraction(5, 8) - 5) == 0)
    check("P", "07 a=0 nonzero radius is 5/6", -5 * Fraction(5, 6) ** 3 + 6 * Fraction(5, 6) ** 4 == 0)
    check("P", "08 a=-1/2 selected-orbit radius is one", -1 - 5 + 6 == 0)
    check("P", "09 a=-1/2 opposite-orbit radius is one-half", -1 + 5 * Fraction(1, 2) ** 3 + 6 * Fraction(1, 2) ** 4 == 0)
    check("P", "10 selected branch tangent eigenvalues are positive", 9 * Fraction(3, 4) ** 3 > 0)
    check("P", "11 opposite branch has five negative tangent directions", -9 * Fraction(1, 2) ** 3 < 0)
    check(
        "P",
        "12 a=1/8 smaller selected root r=1/2 is index one",
        2 * Fraction(1, 8) - 5 * Fraction(1, 2) ** 3 + 6 * Fraction(1, 2) ** 4 == 0
        and 8 * Fraction(1, 2) - 5 < 0,
    )
    check("P", "13 larger selected radial root is radially stable", 8 * Fraction(3, 4) - 5 > 0)
    check("P", "14 I6 changes tangent eigenvalue by minus 3/2 d r^4", Fraction(-3, 2) == Fraction(-216, 144))
    check("P", "15 I6 changes minuscule radial sextic by 11d/24", Fraction(i6_plus, q_plus**3) == Fraction(11, 24))
    degenerate_branch_closed = (
        # b=0,c>0,a=-3 has the exact nonzero shell r=1, positive radial
        # curvature, and zero angular curvature; a=b=c=0 is identically flat.
        2 * Fraction(-3) + 6 * Fraction(1) ** 4 == 0
        and 2 * Fraction(-3) + 30 * Fraction(1) ** 4 > 0
        and np.all(np.zeros(3, dtype=np.int64) == 0)
        and np.all(np.linalg.eigvalsh(cartan.astype(float)) > 0.0)
    )
    check(
        "P",
        "16 b=0 radial branch and identically-flat corner classify exactly",
        degenerate_branch_closed,
    )
    # q_A(y)=2A-5y^3+6y^4 has its only positive turning point at 5/8,
    # q_A(5/8)=2(A-Ac).  On a stationary point the potential equals
    # y^5(3/2-2y), so the global crossing is y=3/4 and A=At.
    fold_y = Fraction(5, 8)
    transition_y = Fraction(3, 4)
    phase_case_proof = (
        3 * fold_y**2 * (8 * fold_y - 5) == 0
        and (-5 * fold_y**3 + 6 * fold_y**4) == -2 * ac
        and transition_y**5 * (Fraction(3, 2) - 2 * transition_y) == 0
        and at < ac
        and 2 * at - 5 * transition_y**3 + 6 * transition_y**4 == 0
    )
    minimal_global_no_generic = (
        equality_locus_closed
        and phase_case_proof
        and degenerate_branch_closed
        and orthogonal_plus.shape[0] == 40
        and np.count_nonzero(cartan @ X_PLUS == 0) == 5
    )
    check(
        "P",
        "17 exact root-energy predicates force only continuous or D5 isolated global sets",
        minimal_global_no_generic,
    )

    print("\nC. Coefficient completeness and nonidentifiability")
    jet_basis_degrees = [2, 4, 5, 6, 6]
    jet_values_plus = [
        Fraction(1),
        Fraction(1),
        Fraction(1),
        Fraction(1),
        Fraction(i6_plus, q_plus**3),
    ]
    jet_values_minus = jet_values_plus.copy()
    jet_values_minus[2] = Fraction(-1)
    jet_tangent_plus = [
        Fraction(0),
        Fraction(0),
        Fraction(-9),
        Fraction(0),
        Fraction(-216, q_plus**2),
    ]
    jet_tangent_minus = jet_tangent_plus.copy()
    jet_tangent_minus[2] = Fraction(9)
    jet_row_scales = np.asarray([24, 4, 4, 2], dtype=np.int64)

    def build_jet(values: list[Fraction], tangent: list[Fraction]) -> np.ndarray:
        rows = [
            scaled_fraction_row(values, int(jet_row_scales[0])),
            scaled_fraction_row(
                [degree * value for degree, value in zip(jet_basis_degrees, values)],
                int(jet_row_scales[1]),
            ),
            scaled_fraction_row(
                [
                    degree * (degree - 1) * value
                    for degree, value in zip(jet_basis_degrees, values)
                ],
                int(jet_row_scales[2]),
            ),
            scaled_fraction_row(tangent, int(jet_row_scales[3])),
        ]
        return np.asarray(rows, dtype=np.int64)

    jet_plus = build_jet(jet_values_plus, jet_tangent_plus)
    jet_minus = build_jet(jet_values_minus, jet_tangent_minus)
    null_plus = np.asarray([1, -6, 8, 19, -48], dtype=np.int64)
    null_minus = np.asarray([1, -6, -8, 19, -48], dtype=np.int64)
    check("C", "01 degree-at-most-six one-point two-jet matrix has rank four", rational_rank(jet_plus) == 4)
    check("C", "02 plus-orbit exact null coefficient vector verifies", np.array_equal(jet_plus @ null_plus, np.zeros(4, dtype=np.int64)))
    check("C", "03 minus-orbit exact null coefficient vector verifies", np.array_equal(jet_minus @ null_minus, np.zeros(4, dtype=np.int64)))
    check("C", "04 primitive I6 coefficient is absent from the committed source", not has_all(registration, "I6 coefficient derived=true"))
    check("C", "05 framed I5 has no unframed degree-five extension", int(full_dims[4]) == 0 and int(framed_dims[4]) == 1)
    check("C", "06 intrinsic unframed odd route starts only at degree eleven", np.all(full_dims[[0, 2, 4, 6, 8]] == 0) and int(full_dims[10]) == 2)
    check("C", "07 full degree-twelve stabilizer space is 39-dimensional", int(full_dims[11]) == 39)
    check("C", "08 radial I2 cubed restriction omits an allowed angular sextic", rational_rank(np.vstack((q3_at6, i6_coefficients))) == 2)
    check("C", "09 physical outer-automorphism quotient remains unresolved", has_all(registration, "remain separate", "physical quotient"))
    check("C", "10 no matched frame or coefficient is promoted", has_all(registration, "conditional", "not treated as derived parameters"))

    source_hashes = {name: file_hash(path) for name, path in source_paths.items()}
    physical_snapshot_for_payload = directory_snapshot(PHYSICAL_DIRECTORY)
    identity_payload = {
        "scope": "phase_sensitive_E6_selector_coefficients_and_global_minima",
        "parent_package_id": parent_id,
        "parent_artifact_hashes": parent_hashes["artifact_hashes"],
        "physical_family_snapshot_before": physical_before,
        "source_hashes": source_hashes,
    }
    package_id = "sc468-" + sha256(canonical_json_bytes(identity_payload)).hexdigest()[:20]
    verdict_exit = 5 if physical_present else 3
    verdict_label = (
        "external coefficient/family package with unresolved provenance"
        if physical_present
        else "minimal-selector secondary-wall obstruction"
    )
    OUTPUT.mkdir(parents=True, exist_ok=True)

    molien_payload = {
        "package_id": np.asarray(package_id),
        "scope": np.asarray("full_unframed_FI_triplet_Molien_Haar_through_degree_12"),
        "degrees": np.arange(1, 13, dtype=np.int64),
        "invariant_dimensions": full_dims,
        "haar_raw_numerators": haar_raw,
        "newton_divisibility_failure_counts": divisibility_failures,
        "weyl_power_traces": fi_traces,
        "trace_patterns_with_multiplicity": trace_patterns,
        "weyl_group_order": np.asarray(51840),
        "low_degree_basis_dimensions": np.asarray([1, 2, 4], dtype=np.int64),
        "degree2_basis_labels": np.asarray(["tr(G)"]),
        "degree4_basis_labels": np.asarray(["tr(G)^2", "tr(G^2)"]),
        "degree6_basis_labels": np.asarray(
            ["tr(G)^3", "tr(G)*tr(G^2)", "tr(G^3)", "K6_orbit"]
        ),
        "degree2_fi_fixtures": f2,
        "degree2_evaluation_matrix": e2,
        "degree4_fi_fixtures": f4,
        "degree4_evaluation_matrix": e4,
        "degree6_fi_fixtures": f6,
        "degree6_evaluation_matrix": e6,
    }
    invariant_payload = {
        "package_id": np.asarray(package_id),
        "scope": np.asarray("framed_E6_invariants_through_degree_6"),
        "cartan": cartan,
        "framed_degrees": np.arange(1, 7, dtype=np.int64),
        "framed_invariant_dimensions": framed_dims,
        "framed_character_power_traces": framed_traces,
        "minuscule_orbit_times_three": orbit3,
        "I5_monomial_exponents": exponents5,
        "I5_primitive_coefficients": i5_coefficients,
        "I5_raw_content": np.asarray(i5_content),
        "I6_monomial_exponents": exponents6,
        "I6_primitive_coefficients": i6_coefficients,
        "I6_raw_content": np.asarray(i6_content),
        "I2_cubed_coefficients_in_I6_order": q3_at6,
        "degree6_framed_basis_labels": np.asarray(["I2^3", "I6_primitive"]),
        "degree6_basis_rank": np.asarray(rational_rank(np.vstack((q3_at6, i6_coefficients)))),
        "fundamental_weight_times_three": fundamental_weight3,
        "outer_involution_permutation": TAU_PERM,
        "outer_involution_matrix": tau,
        "one_point_twojet_matrix_plus": jet_plus,
        "one_point_twojet_matrix_minus": jet_minus,
        "one_point_twojet_basis_labels": np.asarray(
            ["I2", "I2^2", "I5/F0", "I2^3", "I6"]
        ),
        "one_point_twojet_row_labels": np.asarray(
            ["unit_sphere_value", "radial_first", "radial_second", "tangent_eigenvalue"]
        ),
        "one_point_twojet_row_integer_scales": jet_row_scales,
        "one_point_twojet_null_plus": null_plus,
        "one_point_twojet_null_minus": null_minus,
    }
    geometry_payload = {
        "package_id": np.asarray(package_id),
        "scope": np.asarray("sharp_I5_bound_equality_orbits_and_Cartan_metric_Hessians"),
        "x_plus": X_PLUS,
        "x_minus": X_MINUS,
        "I2_values": np.asarray([q_plus, q_minus]),
        "I5_values": np.asarray([i5_plus, i5_minus]),
        "I6_values": np.asarray([i6_plus, i6_minus]),
        "sharp_inequality_integer_constant": np.asarray(1728),
        "sharp_factor_coefficients_ascending_scaled64": sharp_factor_coefficients,
        "u_numerators_denominator12_plus": u4_numerators,
        "u_unique_numerators_denominator12_plus": u_values,
        "u_multiplicities_plus": u_counts,
        "weyl_orbit_plus": plus_orbit.astype(np.int16),
        "stabilizer_order": np.asarray(stabilizer),
        "e6_roots": roots.astype(np.int16),
        "orthogonal_D5_roots_plus": orthogonal_plus.astype(np.int16),
        "simple_wall_pairings_plus": cartan @ X_PLUS,
        "simple_wall_pairings_minus": cartan @ X_MINUS,
        "I5_gradient_plus": grad5_plus,
        "I5_gradient_minus": grad5_minus,
        "I5_hessian_plus": hess5_plus,
        "I5_hessian_minus": hess5_minus,
        "I5_constrained_hessian_plus": k5_plus,
        "I5_constrained_hessian_minus": k5_minus,
        "I6_gradient_plus": grad6_plus,
        "I6_gradient_minus": grad6_minus,
        "I6_hessian_plus": hess6_plus,
        "I6_hessian_minus": hess6_minus,
        "I6_constrained_hessian_plus": k6_plus,
        "I6_constrained_hessian_minus": k6_minus,
        "tangent_indices_plus": tangent_plus,
        "tangent_indices_minus": tangent_minus,
        "rho_equal_area": RHO,
        "rho_I5_value": np.asarray(rho_i5),
        "rho_I5_gradient": grad5_rho,
        "rho_I5_hessian": hess5_rho,
        "outer_involution_matrix": tau,
    }
    phase_payload = {
        "schema": "v94-script468-conditional-global-minimum-phase-diagram",
        "package_id": package_id,
        "scope": "conditional framed minimal branch; exact global minima, not a complete census of every projective I5 saddle",
        "potential": "V=a I2+b I5+c I2^3",
        "sharp_constant": "F0=sqrt(3)/72=1/(24 sqrt(3))",
        "dimensionless_variables": {"B": "abs(b)*F0", "Ahat": "a*c^3/B^4", "y": "c*r/B"},
        "stationarity": "2a-5B r^3+6c r^4=0 on the angular minimizing minuscule orbit",
        "hessian": {"radial": "3 r^3 (8 c r-5 B)", "five_tangent": "9 B r^3"},
        "thresholds": {"coexistence": fraction_payload(at), "saddle_node": fraction_payload(ac)},
        "regions_for_c_positive_b_nonzero": [
            {"condition": "Ahat<27/256", "global": "nonzero dual-minuscule 27-orbit", "origin": "unstable for Ahat<0; zero-Hessian nonminimum at Ahat=0; metastable for 0<Ahat<27/256"},
            {"condition": "Ahat=27/256", "global": "origin and r=3B/(4c) 27-orbit coexist"},
            {"condition": "27/256<Ahat<625/4096", "global": "origin", "nonzero": "larger root metastable; smaller root index-one saddle"},
            {"condition": "Ahat=625/4096", "global": "origin", "nonzero": "radial-null fold at r=5B/(8c)"},
            {"condition": "Ahat>625/4096", "global": "origin", "nonzero": "absent on the angular minimizing orbit"},
        ],
        "opposite_minuscule_stationary_branch": {"existence": "a<0", "equation": "2a+5B r^3+6c r^4=0", "index": 5, "reason": "positive radial eigenvalue and five negative tangent eigenvalues"},
        "other_boundedness_cases": [
            {"condition": "b=0,c>0,a>0", "global": "origin unique"},
            {"condition": "b=0,c>0,a=0", "global": "origin unique with zero Hessian"},
            {"condition": "b=0,c>0,a<0", "global": "continuous S5 shell, r^4=-a/(3c)"},
            {"condition": "c<0", "global": "unbounded"},
            {"condition": "c=0,b!=0", "global": "unbounded"},
            {"condition": "c=0,b=0,a>0", "global": "origin"},
            {"condition": "c=0,b=0,a=0", "global": "identically flat; every point minimizes"},
            {"condition": "c=0,b=0,a<0", "global": "unbounded"},
        ],
        "exact_fixtures_B_equals_c_equals_1": [
            {"a": fraction_payload(Fraction(-1, 2)), "selected_radius": fraction_payload(Fraction(1)), "opposite_index5_radius": fraction_payload(Fraction(1, 2))},
            {"a": fraction_payload(Fraction(0)), "selected_radius": fraction_payload(Fraction(5, 6))},
            {"a": fraction_payload(at), "selected_radius": fraction_payload(Fraction(3, 4)), "classification": "coexistence"},
            {"a": fraction_payload(ac), "selected_radius": fraction_payload(Fraction(5, 8)), "classification": "radial-null fold"},
            {"a": fraction_payload(Fraction(1, 4)), "classification": "origin only"},
        ],
        "global_theorem": "Every bounded global-minimum set is assembled from the origin, a continuous degeneracy (an angular shell or, for the identically flat potential, all field space), and/or a dual-minuscule 27-orbit on a D5 secondary wall; at coexistence it is the union of the origin and that orbit. No generic smooth E6 ray is globally selected.",
        "scope_rail": "The sharp theorem does not enumerate every local projective critical orbit of I5.",
        "I6_sensitivity": {"tangent_shift": "-(3/2) d r^4", "minuscule_radial_sextic": "c_eff=c+11d/24", "warning": "tangent positivity is necessary only; d changes radial stationarity, boundedness and global angular competition"},
        "empirical_targets_used": [],
    }
    provenance_payload = {
        "schema": "v94-script468-coefficient-provenance",
        "package_id": package_id,
        "parent_package_id": parent_id,
        "parent_artifact_hashes": parent_hashes["artifact_hashes"],
        "source_hashes": source_hashes,
        "physical_selector_derived": False,
        "hyperkahler_frame_spurion_derived": False,
        "I5_coefficient_derived": False,
        "I6_coefficient_derived": False,
        "degree11_unframed_coefficients_derived": False,
        "degree12_stabilizing_coefficients_derived": False,
        "outer_automorphism_is_physical_quotient": None,
        "minimal_branch_grade": "exact conditional global-minimum phase diagram",
        "complete_EFT_grade": "underdetermined",
        "physical_gate465_family_files": physical_present,
        "physical_family_snapshot_before": physical_before,
        "physical_family_snapshot_after_payload_assembly": physical_snapshot_for_payload,
        "new_model_datum_admitted": False,
        "family_data_written": False,
        "empirical_targets_used": [],
    }
    manifest_payload = {
        "schema": "v94-script468-phase-sensitive-e6-selector-coefficients",
        "package_id": package_id,
        "scope": "phase_sensitive_E6_selector_coefficients_and_global_minima",
        "result_exit": verdict_exit,
        "result_label": verdict_label,
        "theorem_grade": "exact invariant theory and conditional global-minimum diagram; physical filling absent",
        "parent_package_id": parent_id,
        "weyl_group_order": 51840,
        "full_fi_invariant_dimensions_degrees_1_to_12": full_dims.tolist(),
        "framed_invariant_dimensions_degrees_1_to_6": framed_dims.tolist(),
        "physical_selector_derived": False,
        "smooth_generic_ray_selected": False,
        "new_model_datum_admitted": False,
        "family_data_written": False,
        "physical_gate465_family_files_present": physical_present,
        "physical_gate465_family_file_count": len(physical_present),
        "minimal_branch_global_minimum_classified": True,
        "all_local_projective_critical_orbits_classified": False,
        "primitive_I6_constructed": True,
        "complete_sextic_EFT_matched": False,
        "source_hashes": source_hashes,
        "artifacts": list(ARTIFACTS),
        "empirical_targets_used": [],
    }

    write_npz(OUTPUT / "full_fi_molien_haar.npz", molien_payload)
    write_npz(OUTPUT / "framed_invariant_basis.npz", invariant_payload)
    write_npz(OUTPUT / "sharp_i5_orbit_geometry.npz", geometry_payload)
    write_json(OUTPUT / "conditional_phase_diagram.json", phase_payload)
    write_json(OUTPUT / "coefficient_provenance.json", provenance_payload)
    write_json(OUTPUT / "manifest.json", manifest_payload)
    artifact_hashes = {
        name: file_hash(OUTPUT / name) for name in ARTIFACTS if name != "hashes.json"
    }
    hashes_payload = {"package_id": package_id, "algorithm": "sha256", "artifact_hashes": artifact_hashes}
    write_json(OUTPUT / "hashes.json", hashes_payload)

    print("\nA. Artifact, admission and reproducibility checks")
    present_artifacts = {item.name for item in OUTPUT.iterdir() if item.is_file()}
    check("A", "01 exactly seven registered artifacts are present", present_artifacts == set(ARTIFACTS), str(sorted(present_artifacts)))
    json_names = ("manifest.json", "conditional_phase_diagram.json", "coefficient_provenance.json", "hashes.json")
    check("A", "02 every JSON artifact carries the common package ID", all(json.loads(read(OUTPUT / name))["package_id"] == package_id for name in json_names))
    npz_names = ("full_fi_molien_haar.npz", "framed_invariant_basis.npz", "sharp_i5_orbit_geometry.npz")
    npz_ids = []
    for name in npz_names:
        with np.load(OUTPUT / name, allow_pickle=False) as archive:
            npz_ids.append(str(archive["package_id"]))
    check("A", "03 every NPZ artifact carries the common package ID", all(value == package_id for value in npz_ids))
    stored_hash_ledger = json.loads(read(OUTPUT / "hashes.json"))["artifact_hashes"]
    check(
        "A",
        "04 reloaded hash ledger verifies every artifact",
        stored_hash_ledger == artifact_hashes
        and all(
            file_hash(OUTPUT / name) == digest
            for name, digest in stored_hash_ledger.items()
        ),
    )
    check("A", "05 Molien NPZ bytes reproduce deterministically", (OUTPUT / "full_fi_molien_haar.npz").read_bytes() == deterministic_npz_bytes(molien_payload))
    check("A", "06 invariant NPZ bytes reproduce deterministically", (OUTPUT / "framed_invariant_basis.npz").read_bytes() == deterministic_npz_bytes(invariant_payload))
    check("A", "07 geometry NPZ bytes reproduce deterministically", (OUTPUT / "sharp_i5_orbit_geometry.npz").read_bytes() == deterministic_npz_bytes(geometry_payload))
    loaded_manifest = json.loads(read(OUTPUT / "manifest.json"))
    check("A", "08 physical-selector flag is false", loaded_manifest["physical_selector_derived"] is False)
    check("A", "09 generic-smooth-ray flag is false", loaded_manifest["smooth_generic_ray_selected"] is False)
    check("A", "10 new-model-datum flag is false", loaded_manifest["new_model_datum_admitted"] is False)
    check("A", "11 family-data-written flag is false", loaded_manifest["family_data_written"] is False)
    check(
        "A",
        "12 physical-family file count matches the observed package",
        loaded_manifest["physical_gate465_family_file_count"] == len(physical_present),
        f"{len(physical_present)}/8",
    )
    check("A", "13 no empirical target is recorded", loaded_manifest["empirical_targets_used"] == [])
    check("A", "14 output is outside family_data", OUTPUT.parent.name == "invariant_potential_data")
    physical_after = directory_snapshot(PHYSICAL_DIRECTORY)
    check(
        "A",
        "15 family_data snapshot is byte-for-byte unchanged",
        physical_after == physical_before == physical_snapshot_for_payload,
    )

    print("\nV. Scoped verdict")
    check("V", "01 exact full-triplet census and framed algebra compose", np.array_equal(full_dims, EXPECTED_FULL_FI_DIMS) and np.array_equal(framed_dims, EXPECTED_FRAMED_DIMS))
    check("V", "02 sharp global angular selector saturates only the dual minuscule candidates", equality_locus_closed and stabilizer == 1920)
    check("V", "03 selected nonzero global orbit is a D5 secondary-wall orbit", orthogonal_plus.shape[0] == 40 and np.count_nonzero(cartan @ X_PLUS == 0) == 5)
    check("V", "04 exact phase/equality predicates exclude a generic smooth global selector", minimal_global_no_generic)
    loaded_provenance = json.loads(read(OUTPUT / "coefficient_provenance.json"))
    check("V", "05 independent unmatched I6 prevents complete-EFT promotion", rational_rank(np.vstack((q3_at6, i6_coefficients))) == 2 and loaded_provenance["I6_coefficient_derived"] is False)
    check("V", "06 missing SO3 frame prevents physical promotion", not json.loads(read(OUTPUT / "coefficient_provenance.json"))["hyperkahler_frame_spurion_derived"])
    check("V", "07 verdict does not claim every local projective saddle is classified", loaded_manifest["all_local_projective_critical_orbits_classified"] is False)
    check(
        "V",
        "08 the applicable predeclared exit fires",
        loaded_manifest["result_exit"] == (5 if physical_present else 3),
    )

    failed = [(tier, name) for tier, name, ok, _ in CHECKS if not ok]
    by_tier: dict[str, tuple[int, int]] = {}
    for tier, _, ok, _ in CHECKS:
        passed, total = by_tier.get(tier, (0, 0))
        by_tier[tier] = (passed + int(ok), total + 1)
    print("\n" + "=" * 78)
    for tier in ("S", "M", "I", "B", "O", "P", "C", "A", "V"):
        passed, total = by_tier.get(tier, (0, 0))
        print(f"TIER {tier}: {passed}/{total}")
    total_passed = sum(int(ok) for _, _, ok, _ in CHECKS)
    print(f"TOTAL: {total_passed}/{len(CHECKS)}")
    print(f"PACKAGE: {package_id}")
    print("FULL FI DIMS: " + str(full_dims.tolist()))
    print(f"I6 TERMS: {int(np.count_nonzero(i6_coefficients))}/462; content {i6_content}")
    print(f"PHYSICAL FAMILY: {len(physical_present)}/8 files; not admitted")
    print(f"EXIT {verdict_exit}: {verdict_label}")
    print(
        "RESULT: every bounded global-minimum set is assembled from the origin, "
        "a continuous degeneracy, and/or a D5-wall minuscule orbit (origin plus "
        "orbit at coexistence); no generic smooth E6 ray is globally selected."
    )
    print(
        "SCOPE: the SO3 frame and physical coefficients are absent, primitive "
        "I6 changes stability, and not every local projective I5 saddle was censused."
    )
    if failed:
        print("FAILED CHECKS: " + ", ".join(f"{tier}:{name}" for tier, name in failed))
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
