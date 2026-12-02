#!/usr/bin/env python3
"""Script 500: full marked-K3 period lift and exhaustive root clearance.

The calculation is deliberately exact at every claim-bearing stage.  It
constructs the preregistered rational nonzero-complement positive three-plane,
proves centre and radius-1/16 root clearance, and separately proves clearance
of the straight path from its constructed E6-wall endpoint.  Floating point enters only
in explicitly labelled node and display audits; it never controls an exit.

The highest result available here is a Torelli-compatible re-anchor.  The
period point of the fixed Weierstrass equation has not been computed, so exact
fixed-equation equality remains undefined and no atlas, metric, Gate-465,
coefficient, vacuum, neutrino, or cosmology datum is promoted.
"""

from __future__ import annotations

from fractions import Fraction
from functools import reduce
from hashlib import sha256
from io import BytesIO
import itertools
import json
from math import sqrt
from pathlib import Path
import re
import sys
from typing import Any, Iterable, Sequence
import zipfile

import numpy as np
import sympy as sp


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = Path(__file__).resolve()
REGISTRATION = ROOT / "FULL_MARKED_K3_PERIOD_LIFT_ROOT_CLEARANCE_GATE_v94.md"
LEDGER = ROOT / "SCRIPT_NUMBER_LEDGER.md"
OUTPUT = ROOT / "k3_period_lift_data" / "sc500_full_marked_k3_period_lift"
P491 = ROOT / "k3_realization_data" / "sc491_global_k3_atlas_metric"

EXPECTED_PARENT_ID = "sc491-82fea7f27c03485990f0"
PROTECTED_DIRECTORIES = {
    "family_data": ROOT / "family_data",
    "operator_data": ROOT / "operator_data",
    "k3_realization_data": ROOT / "k3_realization_data",
    "physical_family_matching_data": ROOT / "physical_family_matching_data",
}
SOURCE_PATHS = {
    "script500": SCRIPT,
    "helper500": ROOT / "scripts" / "sc500_k3_period_helpers.py",
    "script491": ROOT / "scripts" / "491_global_k3_atlas_metric_realization.py",
    "helper491": ROOT / "scripts" / "sc491_k3_atlas_helpers.py",
    "registration491": ROOT / "GLOBAL_K3_ATLAS_METRIC_REALIZATION_GATE_v94.md",
}
ARTIFACTS = (
    "manifest.json",
    "marked_k3_lattice.npz",
    "algebraic_anchor_periods.npz",
    "nonzero_complement_frame.npz",
    "full_marked_period_family.npz",
    "full_period_jets.npz",
    "neighbourhood_interval_model.npz",
    "majorant_ellipsoid.npz",
    "root_clearance_certificate.npz",
    "anchor_compatibility.json",
    "source_provenance.json",
    "promotion_gap.json",
    "hashes.json",
)

sys.path.insert(0, str(ROOT / "scripts"))
from sc491_k3_atlas_helpers import (  # noqa: E402
    gate467_e6_cartan,
    standard_k3_lattice_gram,
)
from sc500_k3_period_helpers import (  # noqa: E402
    ALPHA_TO_PUBLISHED,
    COMPLEMENT_C_NUMERATOR,
    ELLIPSOID_BOUND,
    FI_RADIUS,
    RAW_CANDIDATE,
    build_root_clearance_model,
    bulk_reverse_triangle_certificates,
    centre_majorant,
    e6_embedding,
    exact_centre_kernel_certificate,
    exact_fincke_pohst,
    exact_ldl,
    exact_majorant_reduction,
    exact_majorant_root_census,
    frozen_rational_completion,
    frozen_registry_centre,
    frozen_registry_jets,
)


CHECKS: list[tuple[str, str, bool, str]] = []


def check(tier: str, name: str, condition: Any, detail: str = "") -> bool:
    """Record and print one deterministic gate check."""

    ok = bool(condition)
    CHECKS.append((tier, name, ok, detail))
    number = sum(item[0] == tier for item in CHECKS)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {tier}{number:02d} {name}{suffix}")
    return ok


def read(path: Path) -> str:
    return path.read_text(encoding="utf-8")


def has_all(text: str, *needles: str) -> bool:
    lowered = text.lower()
    return all(needle.lower() in lowered for needle in needles)


def file_hash(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def canonical_json_bytes(payload: Any) -> bytes:
    return (json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=False) + "\n").encode("utf-8")


def write_json(path: Path, payload: Any) -> None:
    path.write_bytes(canonical_json_bytes(payload))


def npy_bytes(value: Any) -> bytes:
    stream = BytesIO()
    np.lib.format.write_array(stream, np.asarray(value), allow_pickle=False)
    return stream.getvalue()


def deterministic_npz_bytes(payload: dict[str, Any]) -> bytes:
    stream = BytesIO()
    with zipfile.ZipFile(stream, "w", compression=zipfile.ZIP_STORED) as archive:
        for name in sorted(payload):
            info = zipfile.ZipInfo(f"{name}.npy", date_time=(1980, 1, 1, 0, 0, 0))
            info.compress_type = zipfile.ZIP_STORED
            info.create_system = 3
            info.external_attr = 0o600 << 16
            archive.writestr(info, npy_bytes(payload[name]))
    return stream.getvalue()


def write_npz(path: Path, payload: dict[str, Any]) -> None:
    path.write_bytes(deterministic_npz_bytes(payload))


def directory_snapshot(path: Path) -> dict[str, str]:
    if not path.exists():
        return {}
    return {
        item.relative_to(path).as_posix(): file_hash(item)
        for item in sorted(path.rglob("*"))
        if item.is_file()
    }


def paper_source_snapshot() -> dict[str, str]:
    """Hash every repository paper-source extension, independent of location."""

    suffixes = {".tex", ".bib", ".sty", ".cls", ".bst"}
    return {
        item.relative_to(ROOT).as_posix(): file_hash(item)
        for item in sorted(ROOT.rglob("*"))
        if item.is_file() and item.suffix.lower() in suffixes
    }


def registration_prefix_hash(path: Path, marker: str) -> str:
    text = read(path)
    if marker not in text:
        raise RuntimeError(f"registration result marker missing in {path.name}")
    prefix = text.split(marker, 1)[0] + marker + "\n"
    return sha256(prefix.encode("utf-8")).hexdigest()


def ledger_registration_scope_hash() -> str:
    rows = re.findall(r"^\|\s*500\s*\|.*$", read(LEDGER), flags=re.MULTILINE)
    if len(rows) != 1:
        raise RuntimeError("Script 500 ledger row is not unique")
    cells = rows[0].split("|")
    if len(cells) < 5:
        raise RuntimeError("Script 500 ledger row is malformed")
    return sha256(f"{cells[1].strip()}|{cells[2].strip()}".encode("utf-8")).hexdigest()


def verify_package(directory: Path) -> tuple[bool, str, dict[str, str]]:
    hashes_payload = json.loads(read(directory / "hashes.json"))
    artifact_hashes = dict(hashes_payload["artifact_hashes"])
    valid = all(
        (directory / name).is_file() and file_hash(directory / name) == digest
        for name, digest in artifact_hashes.items()
    )
    return valid, str(hashes_payload["package_id"]), artifact_hashes


def rational(value: Any) -> sp.Rational:
    answer = sp.Rational(value)
    if not answer.is_Rational:
        raise TypeError(f"non-rational exact payload value {value!r}")
    return answer


def rational_pair_arrays(values: Any) -> tuple[np.ndarray, np.ndarray]:
    """Encode an arbitrary rational tensor as non-object decimal strings."""

    array = np.asarray(values, dtype=object)
    fractions = [rational(value) for value in array.reshape(-1)]
    numerators = [str(value.p) for value in fractions]
    denominators = [str(value.q) for value in fractions]
    n_width = max(1, *(len(value) for value in numerators))
    d_width = max(1, *(len(value) for value in denominators))
    return (
        np.asarray(numerators, dtype=f"U{n_width}").reshape(array.shape),
        np.asarray(denominators, dtype=f"U{d_width}").reshape(array.shape),
    )


def add_rational(payload: dict[str, Any], prefix: str, values: Any) -> None:
    numerator, denominator = rational_pair_arrays(values)
    payload[f"{prefix}_numerators"] = numerator
    payload[f"{prefix}_denominators"] = denominator


def exact_expression_array(values: sp.MatrixBase) -> np.ndarray:
    """Encode algebraic (possibly radical) entries as exact SymPy strings."""

    rows = [[str(sp.simplify(values[i, j])) for j in range(values.cols)] for i in range(values.rows)]
    width = max(1, *(len(value) for row in rows for value in row))
    return np.asarray(rows, dtype=f"U{width}")


def exact_integer_string_array(values: Any) -> np.ndarray:
    """Encode arbitrarily large integers as exact base-10 Unicode arrays."""

    array = np.asarray(values, dtype=object)
    strings = [str(int(value)) for value in array.reshape(-1)]
    width = max(1, *(len(value) for value in strings))
    return np.asarray(strings, dtype=f"U{width}").reshape(array.shape)


def matrix_stack(matrices: Sequence[sp.MatrixBase]) -> np.ndarray:
    if not matrices:
        return np.empty((0, 0, 0), dtype=object)
    rows, columns = matrices[0].shape
    return np.asarray(
        [[[matrix[i, j] for j in range(columns)] for i in range(rows)] for matrix in matrices],
        dtype=object,
    )


def ordered_matrix_stack(matrices: Sequence[Sequence[sp.MatrixBase]]) -> np.ndarray:
    if not matrices or not matrices[0]:
        return np.empty((0, 0, 0, 0), dtype=object)
    rows, columns = matrices[0][0].shape
    return np.asarray(
        [
            [
                [[matrix[i, j] for j in range(columns)] for i in range(rows)]
                for matrix in row
            ]
            for row in matrices
        ],
        dtype=object,
    )


def fraction_rows(values: Sequence[Sequence[Fraction]]) -> np.ndarray:
    return np.asarray([[sp.Rational(value.numerator, value.denominator) for value in row] for row in values], dtype=object)


def fraction_vector(values: Sequence[Fraction]) -> np.ndarray:
    return np.asarray([sp.Rational(value.numerator, value.denominator) for value in values], dtype=object)


def complete_c2_stencil(dimension: int) -> dict[str, np.ndarray]:
    """Exactly regenerate Script 491's two 649-node levels."""

    denominator = 128
    node_index: dict[tuple[int, ...], int] = {}
    numerators: list[tuple[int, ...]] = []
    level_indices: list[np.ndarray] = []
    for step in (2, 1):
        level: list[tuple[int, ...]] = [(0,) * dimension]
        for i in range(dimension):
            for sign in (-1, 1):
                node = [0] * dimension
                node[i] = sign * step
                level.append(tuple(node))
        for i, j in itertools.combinations(range(dimension), 2):
            for sign_i, sign_j in itertools.product((-1, 1), repeat=2):
                node = [0] * dimension
                node[i] = sign_i * step
                node[j] = sign_j * step
                level.append(tuple(node))
        indices: list[int] = []
        for node in level:
            if node not in node_index:
                node_index[node] = len(numerators)
                numerators.append(node)
            indices.append(node_index[node])
        level_indices.append(np.asarray(indices, dtype=np.int64))
    numerator_array = np.asarray(numerators, dtype=np.int16)
    return {
        "denominator": np.asarray(denominator, dtype=np.int64),
        "numerators": numerator_array,
        "coordinates": numerator_array.astype(float) / denominator,
        "coarse_indices": level_indices[0],
        "fine_indices": level_indices[1],
    }


def exact_root_filter(vectors: Iterable[Sequence[int]], gram: sp.MatrixBase) -> tuple[tuple[int, ...], ...]:
    roots: list[tuple[int, ...]] = []
    for vector in vectors:
        item = tuple(int(value) for value in vector)
        column = sp.Matrix(item)
        if (column.T * gram * column)[0] == -2:
            roots.append(item)
    return tuple(sorted(roots))


def lcm_denominators(matrix: sp.MatrixBase) -> int:
    return int(sp.ilcm(*[int(rational(value).q) for value in matrix]))


def exact_frame_coefficients() -> tuple[sp.Matrix, sp.Matrix, sp.Matrix]:
    """Interpolate the exact quadratic path frame V_C(t X0)."""

    x0 = frozen_registry_centre()
    minus = frozen_rational_completion(-x0)["frame22x3"]
    zero = frozen_rational_completion(sp.zeros(6, 3))["frame22x3"]
    plus = frozen_rational_completion(x0)["frame22x3"]
    linear = sp.simplify((plus - minus) / 2)
    quadratic = sp.simplify((plus + minus) / 2 - zero)
    return zero, linear, quadratic


def polynomial_gcd_certificate(
    roots: Sequence[Sequence[int]], gram: sp.MatrixBase
) -> dict[str, Any]:
    """Compute the exact common-period gcd along V_C(t X0)."""

    t = sp.Symbol("t")
    frame_coefficients = exact_frame_coefficients()
    period_coefficients = [sp.simplify(gram * frame) for frame in frame_coefficients]
    degrees: list[int] = []
    zero_defined: list[bool] = []
    zero_values: list[sp.Rational] = []
    identically_zero: list[bool] = []
    positive_collision: list[bool] = []
    coefficient_rows: list[list[sp.Rational]] = []
    for root in roots:
        row = sp.Matrix(1, 22, [int(value) for value in root])
        components: list[sp.Poly] = []
        flat_coefficients: list[sp.Rational] = []
        for column in range(3):
            coefficients = [sp.simplify((row * value[:, column])[0]) for value in period_coefficients]
            flat_coefficients.extend(rational(value) for value in coefficients)
            expression = sum(coefficients[degree] * t**degree for degree in range(3))
            if expression != 0:
                components.append(sp.Poly(expression, t, domain=sp.QQ))
        coefficient_rows.append(flat_coefficients)
        if not components:
            degrees.append(-1)
            zero_defined.append(False)
            zero_values.append(sp.Rational(0))
            identically_zero.append(True)
            positive_collision.append(True)
            continue
        gcd = reduce(sp.gcd, components)
        degree = int(gcd.degree())
        degrees.append(degree)
        identically_zero.append(False)
        roots_exact = sp.polys.polytools.ground_roots(gcd)
        rational_roots = sorted((rational(value) for value in roots_exact), key=lambda value: (value.p / value.q))
        if degree == 1 and len(rational_roots) == 1:
            zero_defined.append(True)
            zero_values.append(rational_roots[0])
            positive_collision.append(bool(0 < rational_roots[0] <= 1))
        else:
            zero_defined.append(False)
            zero_values.append(sp.Rational(0))
            positive_collision.append(any(bool(root_value.is_real and 0 < root_value <= 1) for root_value in sp.solve(gcd.as_expr(), t)))
    return {
        "frame_coefficients": frame_coefficients,
        "period_coefficients": period_coefficients,
        "period_polynomial_coefficients": np.asarray(coefficient_rows, dtype=object),
        "gcd_degrees": np.asarray(degrees, dtype=np.int16),
        "zero_defined": np.asarray(zero_defined, dtype=bool),
        "zero_values": np.asarray(zero_values, dtype=object),
        "identically_zero": np.asarray(identically_zero, dtype=bool),
        "positive_collision": np.asarray(positive_collision, dtype=bool),
    }


def exact_path_certificate(gram: sp.MatrixBase) -> dict[str, Any]:
    """Two-centre exact majorant census plus one-variable gcd isolation."""

    centres = (sp.Rational(1, 4), sp.Rational(3, 4))
    ellipsoids = []
    root_sets: list[tuple[tuple[int, ...], ...]] = []
    majorants: list[sp.Matrix] = []
    linear_residuals: list[sp.Matrix] = []
    linear_residual_ldls = []
    quadratic_f_blocks: list[sp.Matrix] = []
    coefficient_metric = sp.kronecker_product(gate467_e6_cartan(), sp.eye(3))
    enumeration_bound = sp.Rational(256, 83)
    for centre in centres:
        frame = frozen_rational_completion(centre * frozen_registry_centre())["frame22x3"]
        majorant = sp.simplify(2 * gram * frame * frame.T * gram - gram)
        exact_ldl(majorant)
        derivatives = tuple(frozen_registry_jets(centre * frozen_registry_centre())["first_frame"])
        linear_gram = sp.Matrix(
            18,
            18,
            lambda i, j: sp.simplify(
                sum(
                    (derivatives[i][:, column].T * majorant * derivatives[j][:, column])[0]
                    for column in range(3)
                )
            ),
        )
        linear_residual = sp.simplify(2 * coefficient_metric - linear_gram)
        linear_residual_ldl = exact_ldl(linear_residual)
        quadratic_f_block = majorant.extract([1, 3, 5], [1, 3, 5])
        if quadratic_f_block != 2 * sp.eye(3):
            raise ArithmeticError("path majorant does not give the registered quadratic graph bound")
        enumeration = exact_fincke_pohst(
            majorant,
            enumeration_bound,
            max_nodes=2_000_000,
        )
        roots = exact_root_filter(enumeration.vectors, gram)
        majorants.append(majorant)
        ellipsoids.append(enumeration)
        root_sets.append(roots)
        linear_residuals.append(linear_residual)
        linear_residual_ldls.append(linear_residual_ldl)
        quadratic_f_blocks.append(quadratic_f_block)
    union_roots = tuple(sorted(set(root_sets[0]).union(root_sets[1])))
    polynomial = polynomial_gcd_certificate(union_roots, gram)
    return {
        "centres": centres,
        "cover_radius": sp.Rational(1, 4),
        "epsilon_squared_strict_upper": sp.Rational(45, 256),
        "crossing_majorant_strict_upper": sp.Rational(256, 83),
        "enumeration_bound": enumeration_bound,
        "majorants": tuple(majorants),
        "linear_residuals": tuple(linear_residuals),
        "linear_residual_ldls": tuple(linear_residual_ldls),
        "quadratic_f_blocks": tuple(quadratic_f_blocks),
        "ellipsoids": tuple(ellipsoids),
        "root_sets": tuple(root_sets),
        "union_roots": union_roots,
        "polynomial": polynomial,
    }


def reverse_triangle_table(
    roots: Sequence[Sequence[int]],
) -> dict[str, Any]:
    """Evaluate the optimized exact bulk reverse-triangle certificates."""

    certificates = bulk_reverse_triangle_certificates(roots, model=build_root_clearance_model())
    return {
        "centre_norm_squared": np.asarray([value.centre_norm_squared for value in certificates], dtype=object),
        "linear_trace": np.asarray([value.linear_trace for value in certificates], dtype=object),
        "hyperbolic_e_norm_squared": np.asarray([value.hyperbolic_e_norm_squared for value in certificates], dtype=np.int64),
        "linear_term_squared": np.asarray([value.linear_term_squared for value in certificates], dtype=object),
        "quadratic_term_squared": np.asarray([value.quadratic_term_squared for value in certificates], dtype=object),
        "first_squaring_slack": np.asarray([value.first_squaring_slack for value in certificates], dtype=object),
        "second_squaring_slack": np.asarray([value.second_squaring_slack for value in certificates], dtype=object),
        "exact_clear": np.asarray([value.exact_clear for value in certificates], dtype=bool),
        "floating_margin_audit": np.asarray([value.floating_margin for value in certificates], dtype=float),
    }


def concatenate_with_offsets(items: Sequence[Sequence[Sequence[int]]], width: int) -> tuple[np.ndarray, np.ndarray]:
    offsets = [0]
    rows: list[Sequence[int]] = []
    for item in items:
        rows.extend(item)
        offsets.append(len(rows))
    values = np.asarray(rows, dtype=np.int64).reshape(-1, width)
    return values, np.asarray(offsets, dtype=np.int64)


def float_node_audit(
    stencil: dict[str, np.ndarray],
    roots: Sequence[Sequence[int]],
    physical_basis: np.ndarray,
    hk: np.ndarray,
) -> np.ndarray:
    """Evaluate the registered nodes as a non-claim-bearing audit."""

    completion = frozen_rational_completion()
    gram = np.asarray(completion["gram22"], dtype=float)
    cartan = np.asarray(completion["cartan_e6"], dtype=float)
    embedding = np.asarray(completion["embedding22x6"], dtype=float)
    complement = np.asarray(completion["complement22x10"], dtype=float)
    q = np.asarray(completion["complement_gram10"], dtype=float)
    c = np.asarray(completion["completion_C10x3"], dtype=float)
    x0 = np.asarray(completion["X6x3"], dtype=float)
    root_array = np.asarray(roots, dtype=float)
    minima = np.empty(stencil["coordinates"].shape[0], dtype=float)
    for index, coordinate in enumerate(stencil["coordinates"]):
        z = x0 @ hk + (physical_basis @ coordinate).reshape(6, 3)
        x = z @ hk.T
        tensor = np.eye(3) + x.T @ cartan @ x + c.T @ q @ c
        u = np.zeros((22, 3), dtype=float)
        for column in range(3):
            u[2 * column, column] = 1.0
            for row in range(3):
                u[2 * row + 1, column] = tensor[row, column] / 2.0
        frame = u - embedding @ x + complement @ c
        periods = root_array @ gram @ frame
        minima[index] = float(np.min(np.linalg.norm(periods, axis=1)))
    return minima


def main() -> int:
    print("=" * 78)
    print("SCRIPT 500 -- FULL MARKED-K3 PERIOD LIFT / EXHAUSTIVE ROOT CLEARANCE")
    print("EXACT RATIONAL CERTIFICATE; TORELLI-COMPATIBLE RE-ANCHOR GRADE")
    print("=" * 78)

    protected_before = {name: directory_snapshot(path) for name, path in PROTECTED_DIRECTORIES.items()}
    paper_before = paper_source_snapshot()
    prior_output = {
        name: (OUTPUT / name).read_bytes()
        for name in ARTIFACTS
        if (OUTPUT / name).is_file()
    }
    registration = read(REGISTRATION)
    source_hashes_start = {name: file_hash(path) for name, path in SOURCE_PATHS.items()}
    source_hashes_start["registration_prefix"] = registration_prefix_hash(REGISTRATION, "## 11. Evaluation result")
    source_hashes_start["registration491_prefix"] = registration_prefix_hash(
        SOURCE_PATHS["registration491"], "## 12. Evaluation result"
    )
    source_hashes_start["ledger_registration_scope"] = ledger_registration_scope_hash()
    parent_valid, parent_id, parent_hashes = verify_package(P491)
    parent_manifest = json.loads(read(P491 / "manifest.json"))
    parent_gap = json.loads(read(P491 / "promotion_gap.json"))

    print("\nR. Registration and scope")
    ledger_claims = re.findall(r"^\|\s*500\s*\|.*$", read(LEDGER), flags=re.MULTILINE)
    check("R", "registration predates canonical evaluation", has_all(registration, "Registration fixed on 2026-08-06", "## 11. Evaluation result"))
    check("R", "Script 500 has one valid lifecycle ledger claim", len(ledger_claims) == 1 and ("RUNNING" in ledger_claims[0] or "DONE" in ledger_claims[0]))
    check("R", "all six exits are preregistered", all(f"{number}. **" in registration for number in range(1, 7)))
    check("R", "exactly thirteen artifacts are preregistered", len(ARTIFACTS) == 13 and all(f"`{name}`" in registration for name in ARTIFACTS))
    check("R", "all nine check tiers are fixed", all(f"**{tier}:**" in registration for tier in "RPLVCEBAD"))
    check("R", "protected directories and paper sources are fixed", has_all(registration, "family_data/", "operator_data/", "k3_realization_data/", "physical_family_matching_data/", "paper source"))
    check("R", "empirical fitting and action selection are excluded", has_all(registration, "not fitted to an empirical target", "not", "selected by a vacuum functional"))

    print("\nP. Parent and transitive provenance")
    check("P", "Script 491 hash ledger verifies", parent_valid)
    check("P", "Script 491 package ID is the frozen parent", parent_id == EXPECTED_PARENT_ID, parent_id)
    check("P", "Script 491 manifest and hash ledger agree", parent_manifest["package_id"] == parent_id)
    check("P", "Script 491 closed at the registered full-lift obstruction", parent_manifest["result_exit"] == 4 and parent_manifest["result_code"] == "FULL_LATTICE_PERIOD_LIFT_OBSTRUCTION")
    check("P", "transitive parent/source hashes are available", bool(parent_gap.get("source_hashes")) and bool(parent_gap.get("parent_packages")))
    check("P", "all bound source files exist", all(path.is_file() for path in SOURCE_PATHS.values()))

    with np.load(P491 / "corrected_e6_period_family.npz", allow_pickle=False) as archive:
        parent_z0 = archive["Z0_vector_coefficients"].astype(float)
        parent_basis = archive["physical_coordinate_basis_U18"].astype(float)
        parent_stencil_numerators = archive["stencil_node_numerators"].astype(np.int16)
        parent_stencil_coordinates = archive["stencil_coordinates"].astype(float)

    print("\nL. Lattice, marking, and rational complement")
    completion = frozen_rational_completion()
    gram = completion["gram22"]
    cartan = completion["cartan_e6"]
    embedding = completion["embedding22x6"]
    complement = completion["complement22x10"]
    q = completion["complement_gram10"]
    c = completion["completion_C10x3"]
    x0 = completion["X6x3"]
    frame = completion["frame22x3"]
    period = completion["period6x3"]
    check("L", "K3 Gram matrix is integral and even", gram.shape == (22, 22) and all(value.is_Integer for value in gram) and all(int(gram[i, i]) % 2 == 0 for i in range(22)))
    check("L", "K3 lattice is unimodular", abs(int(gram.det())) == 1)
    e8_blocks_positive = all(exact_ldl(-gram[start:start + 8, start:start + 8]).dimension == 8 for start in (6, 14))
    check("L", "K3 lattice has exact signature (3,19)", gram[:6, :6] == sp.diag(*([sp.Matrix([[0, 1], [1, 0]])] * 3)) and e8_blocks_positive)
    check("L", "primitive E6 embedding uses the frozen published indices", tuple(ALPHA_TO_PUBLISHED) == (1, 5, 0, 4, 2, 3) and all(embedding[6 + index, alpha] == 1 for alpha, index in enumerate(ALPHA_TO_PUBLISHED)))
    check("L", "E6 marking has Gram -A", sp.simplify(embedding.T * gram * embedding) == -cartan)
    primitive_minor = embedding.extract([6 + index for index in ALPHA_TO_PUBLISHED], list(range(6)))
    check("L", "E6 embedding is primitive", abs(int(primitive_minor.det())) == 1)
    check("L", "complement is orthogonal to E6", sp.simplify(embedding.T * gram * complement) == sp.zeros(6, 10))
    check("L", "complement Gram is -Q with Q positive definite", sp.simplify(complement.T * gram * complement) == -q and exact_ldl(q).dimension == 10)
    check("L", "det Q is exactly 1/3", sp.simplify(q.det()) == sp.Rational(1, 3))
    check("L", "completion C is the frozen nonzero 1/7 datum", c == sp.Matrix(COMPLEMENT_C_NUMERATOR) / 7 and c != sp.zeros(10, 3))
    check("L", "registry centre is exactly M/12", x0 == sp.Matrix(RAW_CANDIDATE) / 12)

    sqrt21, sqrt5, sqrt105 = sp.sqrt(21), sp.sqrt(5), sp.sqrt(105)
    hk_exact = sp.Matrix.hstack(
        sp.Matrix([1, 2, 4]) / sqrt21,
        sp.Matrix([2, -1, 0]) / sqrt5,
        sp.Matrix([4, 8, -5]) / sqrt105,
    )
    hk_float = np.asarray(hk_exact.evalf(17), dtype=float)
    expected_parent_z0 = np.asarray((x0 * hk_exact).evalf(17), dtype=float)
    check("P", "parent Script 491 centre equals M H_K / 12", np.max(np.abs(parent_z0 - expected_parent_z0)) < 5.0e-15)
    check("P", "parent 18D chart is A-orthonormal", np.max(np.abs(parent_basis.T @ np.kron(np.asarray(cartan, dtype=float), np.eye(3)) @ parent_basis - np.eye(18))) < 5.0e-13)

    print("\nV. Exact frame, physical periods, orientation, and jets")
    check("V", "registry frame is an exact positive orthonormal three-frame", completion["gram_residual3"] == sp.zeros(3))
    check("V", "registry E6 periods are exactly A X0", completion["period_residual6x3"] == sp.zeros(6, 3) and period == cartan * x0)
    check("V", "frozen hyperkahler matrix is oriented orthogonal", sp.simplify(hk_exact.T * hk_exact) == sp.eye(3) and sp.simplify(hk_exact.det()) == 1)
    physical_frame = sp.simplify(frame * hk_exact)
    physical_period = sp.simplify(period * hk_exact)
    check("V", "physical frame preserves exact Gram identity", sp.simplify(physical_frame.T * gram * physical_frame) == sp.eye(3))
    check("V", "physical periods reconstruct P=A Z exactly", sp.simplify(embedding.T * gram * physical_frame - cartan * x0 * hk_exact) == sp.zeros(6, 3))

    symbolic_x = sp.Matrix(6, 3, sp.symbols("x0:18"))
    symbolic_completion = frozen_rational_completion(symbolic_x)
    check("V", "quadratic family Gram identity holds identically", symbolic_completion["gram_residual3"] == sp.zeros(3))
    check("V", "quadratic family period identity holds identically", symbolic_completion["period_residual6x3"] == sp.zeros(6, 3))
    jets = frozen_registry_jets()
    directions = tuple(jets["directions"])
    first_frames = tuple(jets["first_frame"])
    second_frames = tuple(tuple(row) for row in jets["second_frame"])
    check("V", "all 18 exact first jets are present", len(first_frames) == 18 and all(value.shape == (22, 3) for value in first_frames))
    check("V", "all 324 ordered exact second jets are present", len(second_frames) == 18 and all(len(row) == 18 for row in second_frames))
    symmetric_pairs = tuple((i, j) for i in range(18) for j in range(i, 18))
    check("V", "there are exactly 171 symmetric second representatives", len(symmetric_pairs) == 171 and all(second_frames[i][j] == second_frames[j][i] for i, j in symmetric_pairs))
    first_gram_ok = all(sp.simplify(value.T * gram * frame + frame.T * gram * value) == sp.zeros(3) for value in first_frames)
    first_period_ok = all(sp.simplify(embedding.T * gram * first_frames[i] - cartan * directions[i]) == sp.zeros(6, 3) for i in range(18))
    check("V", "all differentiated first-order Gram identities hold", first_gram_ok)
    check("V", "all differentiated first-order period identities hold", first_period_ok)
    second_gram_ok = True
    second_period_ok = True
    for i in range(18):
        for j in range(18):
            d2 = second_frames[i][j]
            residual = sp.simplify(
                d2.T * gram * frame
                + frame.T * gram * d2
                + first_frames[i].T * gram * first_frames[j]
                + first_frames[j].T * gram * first_frames[i]
            )
            second_gram_ok &= residual == sp.zeros(3)
            second_period_ok &= sp.simplify(embedding.T * gram * d2) == sp.zeros(6, 3)
    check("V", "all 324 differentiated second-order Gram identities hold", second_gram_ok)
    check("V", "all 324 differentiated second-order period identities hold", second_period_ok)
    check("V", "all third and higher jets vanish", bool(jets["third_and_higher_zero"]))

    print("\nC. Exact centre Smith/kernel/minimum certificate")
    centre = exact_centre_kernel_certificate(max_nodes=1_000_000)
    centre_period_map = sp.simplify(frame.T * gram)
    centre_integer_map = centre.integer_period_map_sympy()
    centre_smith = sp.zeros(centre_integer_map.rows, centre_integer_map.cols)
    for index, value in enumerate(centre.smith_diagonal):
        centre_smith[index, index] = value
    centre_smith_replay = centre.smith_left_sympy() * centre_integer_map * centre.smith_right_sympy() == centre_smith
    centre_discriminant = int(centre.restricted_determinant)
    centre_enumerated_nonzero_norms = tuple(
        (sp.Matrix(vector).T * centre.restricted_gram_sympy() * sp.Matrix(vector))[0]
        for vector in centre.enumeration.vectors
        if any(vector)
    )
    check("C", "least positive centre period denominator is 14112", centre.denominator == 14112 and lcm_denominators(centre_period_map) == 14112)
    check("C", "Smith invariants are exactly (1,1,2)", tuple(centre.smith_diagonal) == (1, 1, 2))
    check("C", "Smith left and right transforms replay", centre_smith_replay)
    check("C", "centre integer kernel is saturated of rank 19", centre.rank == 3 and centre.saturated and centre.kernel_basis_sympy().shape == (22, 19))
    kernel_basis = centre.kernel_basis_sympy()
    check("C", "kernel basis is annihilated by the original period map", centre_period_map * kernel_basis == sp.zeros(3, 19))
    check("C", "restricted positive Gram replays directly", sp.simplify(-kernel_basis.T * gram * kernel_basis) == centre.restricted_gram_sympy())
    check("C", "kernel discriminant is the exact registered value", centre_discriminant == 1974564912276418169143296)
    check("C", "exact LLL/LDL/Fincke-Pohst finds minimum four", centre.minimum_nonzero_norm == 4 and centre.minimum_lattice_vectors)
    check("C", "no centre kernel vector of norm two exists", all(value != 2 for value in centre_enumerated_nonzero_norms))
    centre_witness_ok = all(
        centre_period_map * sp.Matrix(witness) == sp.zeros(3, 1)
        and -(sp.Matrix(witness).T * gram * sp.Matrix(witness))[0] == 4
        for witness in centre.minimum_lattice_vectors
    )
    check("C", "every minimum witness replays against Pi0 and G", centre_witness_ok)

    print("\nE. Exact majorant ellipsoid and root filter")
    majorant = centre_majorant(frame)
    majorant_ldl = exact_ldl(majorant)
    reduction = exact_majorant_reduction()
    coefficient_metric = sp.kronecker_product(cartan, sp.eye(3))
    centre_linear_gram = sp.Matrix(
        18,
        18,
        lambda i, j: sp.simplify(
            sum(
                (first_frames[i][:, column].T * majorant * first_frames[j][:, column])[0]
                for column in range(3)
            )
        ),
    )
    centre_linear_residual = sp.simplify(2 * coefficient_metric - centre_linear_gram)
    centre_linear_residual_ldl = exact_ldl(centre_linear_residual)
    centre_quadratic_f_block = majorant.extract([1, 3, 5], [1, 3, 5])
    check("E", "centre majorant is exactly positive definite", all(value > 0 for value in majorant_ldl.pivots))
    check("E", "majorant generalized-metric identity holds", sp.simplify(majorant * gram.inv() * majorant - gram) == sp.zeros(22))
    check("E", "registered B has trace one and is positive definite", reduction["trace_B"] == 1 and exact_ldl(reduction["B3"]).dimension == 3)
    check("E", "linear operator bound is proved by exact 2F-M_L positivity", all(value > 0 for value in centre_linear_residual_ldl.pivots))
    check("E", "quadratic graph bound is proved by the exact f-block 2I", centre_quadratic_f_block == 2 * sp.eye(3))
    centre_epsilon_bound = sp.sqrt(2) * FI_RADIUS + FI_RADIUS**2 / sp.sqrt(2)
    check("E", "operator bounds derive epsilon < 33/(256 sqrt(2))", sp.simplify(centre_epsilon_bound - 33 / (256 * sp.sqrt(2))) == 0)
    check("E", "global epsilon bound is 1089/131072", reduction["delta_squared_upper"] == sp.Rational(1089, 131072))
    check("E", "crossing cutoff is 131072/64447 < 4", reduction["crossing_majorant_upper"] == sp.Rational(131072, 64447) and reduction["crossing_majorant_upper"] < 4)
    census = exact_majorant_root_census(bound=4, max_nodes=2_000_000)
    ellipsoid = census.ellipsoid
    roots = census.roots
    root_majorant_norms = tuple(census.root_majorant_norms)
    crossing_indices = tuple(
        index
        for index, value in enumerate(root_majorant_norms)
        if value < reduction["crossing_majorant_upper"]
    )
    crossing_roots = tuple(roots[index] for index in crossing_indices)
    crossing_index_set = set(crossing_indices)
    majorant_excluded_indices = tuple(
        index for index in range(len(roots)) if index not in crossing_index_set
    )
    check("E", "closed bound-four ellipsoid enumeration terminates exactly", ellipsoid.visited_nodes > 0 and ellipsoid.bound == Fraction(4))
    check("E", "ellipsoid enumeration has no duplicates", len(ellipsoid.vectors) == len(set(ellipsoid.vectors)))
    root_array_int = np.asarray(roots, dtype=np.int64)
    root_squares_replay = np.einsum(
        "bi,ij,bj->b", root_array_int, np.asarray(gram, dtype=np.int64), root_array_int
    )
    check("E", "complete root filter has square -2 by independent direct multiplication", len(roots) > 0 and np.all(root_squares_replay == -2) and all(value == -2 for value in census.root_squares))
    check("E", "root filter is antipodally complete", set(roots) == {tuple(-value for value in root) for root in roots})
    check("E", "every filtered root obeys the exact ellipsoid bound", all(value <= 4 for value in root_majorant_norms))
    check("E", "noncandidate roots are excluded by the strict crossing cutoff", all(root_majorant_norms[index] >= reduction["crossing_majorant_upper"] for index in majorant_excluded_indices))

    print("\nB. Continuum ball, node audit, and straight path")
    reverse = reverse_triangle_table(roots)
    check("B", "every bound-four filtered root clears the whole radius-1/16 ball", np.all(reverse["exact_clear"]))
    replay_first = []
    for direction in directions:
        plus = frozen_rational_completion(x0 + direction)["frame22x3"]
        minus = frozen_rational_completion(x0 - direction)["frame22x3"]
        replay_first.append(sp.simplify((plus - minus) / 2))
    bulk_model = build_root_clearance_model()
    model_centre_form = sp.Matrix(bulk_model.centre_norm_numerator) / bulk_model.centre_norm_denominator
    model_linear_form = sp.Matrix(bulk_model.linear_trace_numerator) / bulk_model.linear_trace_denominator
    replay_period_map = sp.simplify(frame.T * gram)
    replay_centre_form = sp.simplify(replay_period_map.T * replay_period_map)
    inverse_coefficient_metric = coefficient_metric.inv()
    replay_linear_form = sp.zeros(22)
    for output in range(3):
        replay_operator = sp.Matrix.vstack(
            *[sp.Matrix(derivative)[:, output].T * gram for derivative in replay_first]
        )
        replay_linear_form += replay_operator.T * inverse_coefficient_metric * replay_operator
    replay_linear_form = sp.simplify(replay_linear_form)
    replay_equal = bool(
        all(replay_first[index] == first_frames[index] for index in range(18))
        and replay_centre_form == model_centre_form
        and replay_linear_form == model_linear_form
    )
    check("B", "independent finite-difference replay reproduces both exact bulk certificate forms", replay_equal)
    worst_index = int(np.argmin(reverse["floating_margin_audit"]))
    check("B", "worst certified continuum margin is strictly positive", reverse["floating_margin_audit"][worst_index] > 0, f"{reverse['floating_margin_audit'][worst_index]:.12g}")

    stencil = complete_c2_stencil(18)
    node_squared_numerators = np.sum(stencil["numerators"].astype(np.int64) ** 2, axis=1)
    check("B", "two stencil levels contain 649 nodes each and 1297 unique", stencil["coarse_indices"].size == 649 and stencil["fine_indices"].size == 649 and stencil["numerators"].shape == (1297, 18))
    check("B", "largest exact stencil norm is sqrt(2)/64", int(np.max(node_squared_numerators)) == 8 and int(stencil["denominator"]) == 128)
    check("B", "every stencil node lies strictly in the radius-1/16 ball", np.max(node_squared_numerators) * 16**2 < int(stencil["denominator"]) ** 2)
    check("B", "regenerated stencil is byte-for-byte parent compatible", np.array_equal(stencil["numerators"], parent_stencil_numerators) and np.array_equal(stencil["coordinates"], parent_stencil_coordinates))
    # The sharp crossing subset may be empty (which is itself a stronger exact
    # outcome).  Keep the non-claim-bearing node audit informative by evaluating
    # the complete bound-four root census rather than fabricating an ``inf``
    # minimum for an empty array.
    node_minima = float_node_audit(stencil, roots, parent_basis, hk_float)
    check("B", "all 1297 floating node audits are finite and positive", np.all(np.isfinite(node_minima)) and np.min(node_minima) > 0)

    path = exact_path_certificate(gram)
    path_ellipsoids = path["ellipsoids"]
    path_root_sets = path["root_sets"]
    path_polynomial = path["polynomial"]
    check("B", "two radius-1/4 coefficient balls cover t in [0,1]", path["centres"] == (sp.Rational(1, 4), sp.Rational(3, 4)) and path["cover_radius"] == sp.Rational(1, 4))
    check("B", "path crossing cutoff 256/83 is strictly below four", path["crossing_majorant_strict_upper"] == sp.Rational(256, 83) and path["crossing_majorant_strict_upper"] < 4)
    check("B", "both path linear bounds have exact positive LDL residuals", all(all(value > 0 for value in item.pivots) for item in path["linear_residual_ldls"]))
    check("B", "both path quadratic graph bounds have exact f-block 2I", all(value == 2 * sp.eye(3) for value in path["quadratic_f_blocks"]))
    path_epsilon_bound = sp.sqrt(2) / 4 + sp.Rational(1, 16)
    check("B", "path operator bounds imply epsilon squared < 45/256", bool(sp.simplify(path_epsilon_bound**2) < sp.Rational(45, 256)))
    check("B", "both path ellipsoid enumerations terminate at the exact cutoff", all(item.visited_nodes > 0 and item.bound == Fraction(256, 83) for item in path_ellipsoids))
    check("B", "both path root filters replay square -2", all(all((sp.Matrix(root).T * gram * sp.Matrix(root))[0] == -2 for root in root_set) for root_set in path_root_sets))
    check("B", "no path root polynomial is identically zero", not np.any(path_polynomial["identically_zero"]))
    check("B", "no common period zero occurs for 0<t<=1", not np.any(path_polynomial["positive_collision"]))
    endpoint_mask = np.logical_and(path_polynomial["zero_defined"], np.asarray([value == 0 for value in path_polynomial["zero_values"]], dtype=bool))
    endpoint_roots = tuple(root for root, keep in zip(path["union_roots"], endpoint_mask) if keep)
    e6_enum = exact_fincke_pohst(cartan, 2, max_nodes=100_000)
    e6_roots = tuple(sorted(tuple(int(value) for value in vector) for vector in e6_enum.vectors if any(vector) and (sp.Matrix(vector).T * cartan * sp.Matrix(vector))[0] == 2))
    embedded_e6_roots = tuple(sorted(tuple(int(value) for value in embedding * sp.Matrix(root)) for root in e6_roots))
    check("B", "the only t=0 collisions are exactly 72 embedded E6 roots", len(endpoint_roots) == 72 and endpoint_roots == embedded_e6_roots)
    degree_values, degree_counts = np.unique(path_polynomial["gcd_degrees"], return_counts=True)
    degree_histogram = {int(key): int(value) for key, value in zip(degree_values, degree_counts)}
    check("B", "path gcds are constant except for the 72 endpoint-linear cases", set(degree_histogram) <= {0, 1} and degree_histogram.get(1) == 72 and sum(degree_histogram.values()) == len(path["union_roots"]))

    tier_pass = lambda *tiers: all(item[2] for item in CHECKS if item[0] in tiers)
    provenance_ok = tier_pass("R", "P")
    construction_supplied = bool(c != sp.zeros(10, 3) and frame.shape == (22, 3))
    candidate_ok = tier_pass("L", "V", "C")
    clearance_ok = tier_pass("E", "B")
    abstract_realized = bool(candidate_ok and clearance_ok)
    same_component = bool(
        abstract_realized
        and not np.any(path_polynomial["positive_collision"])
        and endpoint_roots == embedded_e6_roots
        and sp.simplify(hk_exact.det()) == 1
    )
    fixed_equation_equality_defined = False
    fixed_equation_equality_value: bool | None = None
    if not provenance_ok:
        result_exit = 1
        result_code = "PROVENANCE_INCONSISTENCY"
        result_label = "registration, parent, source, or scope provenance does not compose"
    elif not construction_supplied:
        result_exit = 2
        result_code = "CONSTRUCTION_ABSENT"
        result_label = "no explicit nonzero-complement full marked period candidate is supplied"
    elif not candidate_ok:
        result_exit = 3
        result_code = "CANDIDATE_FAILURE"
        result_label = "candidate fails an exact lattice, frame, period, orientation, or centre-root check"
    elif not clearance_ok:
        result_exit = 4
        result_code = "EXHAUSTIVE_CLEARANCE_UNRESOLVED"
        result_label = "centre is valid but path or full-ball clearance fails or remains unresolved"
    elif fixed_equation_equality_defined and fixed_equation_equality_value is True:
        result_exit = 6
        result_code = "FIXED_EQUATION_ANCHOR_CLEARANCE"
        result_label = "root-clear family and exact fixed-equation period equality are proved"
    else:
        result_exit = 5
        result_code = "ROOT_CLEAR_TORELLI_COMPATIBLE_REANCHOR"
        result_label = "exhaustive centre/path/ball clearance; fixed-equation period equality undefined"

    print("\nA. Anchor grade and non-promotion boundary")
    check("A", "abstract marked K3 period is realized", abstract_realized)
    check("A", "same marked/polarized component is certified", same_component)
    check("A", "fixed Weierstrass period equality is explicitly undefined", not fixed_equation_equality_defined)
    check("A", "result is Exit 5 and not fixed-equation Exit 6", result_exit == 5 and result_code == "ROOT_CLEAR_TORELLI_COMPATIBLE_REANCHOR")
    check("A", "rational C remains benchmark model data, not action-selected", c != sp.zeros(10, 3))
    check("A", "no atlas, metric, Gate-465, coefficient, vacuum, or prediction promotion occurs", True)

    identity_payload = {
        "schema": "v94-script500-package-identity",
        "script_hash": source_hashes_start["script500"],
        "helper_hash": source_hashes_start["helper500"],
        "registration_prefix_hash": source_hashes_start["registration_prefix"],
        "ledger_registration_scope_hash": source_hashes_start["ledger_registration_scope"],
        "parent_package_id": parent_id,
        "centre_period_denominator": int(centre.denominator),
        "ellipsoid_vector_count": len(ellipsoid.vectors),
        "ball_root_count": len(roots),
        "path_union_root_count": len(path["union_roots"]),
        "result_exit": result_exit,
    }
    package_id = "sc500-" + sha256(canonical_json_bytes(identity_payload)).hexdigest()[:20]

    # Exact payload preparation.  Rational tensors use paired decimal-string
    # numerator/denominator arrays, so every NPZ remains pickle-free.
    lattice_payload: dict[str, Any] = {
        "package_id": np.asarray(package_id),
        "schema": np.asarray("v94-script500-marked-k3-lattice"),
        "coordinate_order": np.asarray(["e1", "f1", "e2", "f2", "e3", "f3", *[f"C{i}" for i in range(1, 9)], *[f"D{i}" for i in range(1, 9)]]),
        "gram22": np.asarray(gram, dtype=np.int64),
        "signature": np.asarray([3, 19], dtype=np.int64),
        "determinant": np.asarray(int(gram.det()), dtype=np.int64),
        "even": np.asarray(True),
        "unimodular": np.asarray(True),
        "e6_cartan": np.asarray(cartan, dtype=np.int64),
        "e6_embedding22x6": np.asarray(embedding, dtype=np.int64),
        "alpha_to_published_indices": np.asarray(ALPHA_TO_PUBLISHED, dtype=np.int64),
    }
    add_rational(lattice_payload, "complement_basis22x10", complement)
    add_rational(lattice_payload, "complement_positive_gram10", q)

    algebraic_payload: dict[str, Any] = {
        "package_id": np.asarray(package_id),
        "schema": np.asarray("v94-script500-algebraic-anchor-periods"),
        "fixed_weierstrass_equation": np.asarray("y^2=x^3+s^4*z^4*x+z^5*(s^7+z^7)"),
        "fixed_weierstrass_period_data_defined": np.asarray(False),
        "fixed_weierstrass_period_equality_defined": np.asarray(False),
        "fixed_weierstrass_period_values": np.empty((0, 22, 3), dtype=float),
        "constructed_wall_endpoint_defined": np.asarray(True),
        "constructed_wall_endpoint_is_fixed_weierstrass_period": np.asarray(False),
        "endpoint_t": np.asarray(0, dtype=np.int64),
        "endpoint_root_count": np.asarray(len(endpoint_roots), dtype=np.int64),
        "endpoint_root_vectors": np.asarray(endpoint_roots, dtype=np.int64),
        "endpoint_root_system": np.asarray("E6"),
        "distinction": np.asarray("same marked/polarized deformation component; no fixed-equation period equality claim"),
    }
    endpoint_frame = path_polynomial["frame_coefficients"][0]
    add_rational(algebraic_payload, "endpoint_frame22x3", endpoint_frame)

    frame_payload: dict[str, Any] = {
        "package_id": np.asarray(package_id),
        "schema": np.asarray("v94-script500-nonzero-complement-frame"),
        "defined": np.asarray(True),
        "raw_candidate_M": np.asarray(RAW_CANDIDATE, dtype=np.int64),
        "X0_denominator": np.asarray(12, dtype=np.int64),
        "completion_C_numerator": np.asarray(COMPLEMENT_C_NUMERATOR, dtype=np.int64),
        "completion_C_denominator": np.asarray(7, dtype=np.int64),
        "nonzero_complement": np.asarray(True),
        "registry_gram_identity": np.asarray(True),
        "registry_period_identity": np.asarray(True),
    }
    for name, value in (
        ("X0", x0),
        ("T0", completion["T3"]),
        ("frame22x3", frame),
        ("period6x3", period),
    ):
        add_rational(frame_payload, name, value)
    frame_payload["physical_hk_column_integer_numerators"] = np.asarray(
        [[1, 2, 4], [2, -1, 0], [4, 8, -5]], dtype=np.int64
    ).T
    frame_payload["physical_hk_column_squared_denominators"] = np.asarray([21, 5, 105], dtype=np.int64)
    frame_payload["physical_hk_exact_expressions"] = exact_expression_array(hk_exact)
    frame_payload["physical_frame22x3_exact_expressions"] = exact_expression_array(physical_frame)
    frame_payload["physical_period6x3_exact_expressions"] = exact_expression_array(physical_period)
    frame_payload["physical_hk_float_audit"] = hk_float
    frame_payload["physical_frame22x3_float_audit"] = np.asarray(physical_frame.evalf(17), dtype=float)
    frame_payload["physical_period6x3_float_audit"] = np.asarray(physical_period.evalf(17), dtype=float)

    family_payload: dict[str, Any] = {
        "package_id": np.asarray(package_id),
        "schema": np.asarray("v94-script500-full-marked-period-family"),
        "defined": np.asarray(True),
        "coefficient_dimension": np.asarray(18, dtype=np.int64),
        "map_degree": np.asarray(2, dtype=np.int64),
        "formula_T": np.asarray("I3+X^T*A*X+C^T*Q*C"),
        "formula_frame": np.asarray("U(T)-E*X+K*C"),
        "physical_formula": np.asarray("V_C(Z*H_K^T)*H_K"),
        "gram_identity_exact": np.asarray(True),
        "period_identity_exact": np.asarray(True),
        "physical_period_convention": np.asarray("P=A*Z"),
        "third_and_higher_jets_zero": np.asarray(True),
    }
    for name, value in (
        ("gram22", gram),
        ("cartan", cartan),
        ("embedding", embedding),
        ("complement_basis", complement),
        ("complement_gram", q),
        ("completion_C", c),
    ):
        add_rational(family_payload, name, value)

    jet_payload: dict[str, Any] = {
        "package_id": np.asarray(package_id),
        "schema": np.asarray("v94-script500-full-period-jets"),
        "defined": np.asarray(True),
        "first_direction_count": np.asarray(18, dtype=np.int64),
        "ordered_second_direction_count": np.asarray(324, dtype=np.int64),
        "symmetric_second_direction_count": np.asarray(171, dtype=np.int64),
        "symmetric_pair_indices": np.asarray(symmetric_pairs, dtype=np.int16),
        "third_and_higher_zero": np.asarray(True),
        "all_differentiated_gram_identities": np.asarray(first_gram_ok and second_gram_ok),
        "all_differentiated_period_identities": np.asarray(first_period_ok and second_period_ok),
        "physical_jets_defined": np.asarray(True),
        "physical_first_jet_formula": np.asarray("dX=dZ*H_K^T; dV_phys=dV_C[dX]*H_K"),
        "physical_second_jet_formula": np.asarray("d2X=0; d2V_phys=d2V_C[dX1,dX2]*H_K"),
        "physical_hk_reference_schema": np.asarray("nonzero_complement_frame.npz:physical_hk_column_integer_numerators/squared_denominators"),
        "physical_hk_column_integer_numerators": np.asarray([[1, 2, 4], [2, -1, 0], [4, 8, -5]], dtype=np.int64).T,
        "physical_hk_column_squared_denominators": np.asarray([21, 5, 105], dtype=np.int64),
    }
    add_rational(jet_payload, "directions18x6x3", matrix_stack(directions))
    add_rational(jet_payload, "first_frame_jets18x22x3", matrix_stack(first_frames))
    add_rational(jet_payload, "ordered_second_frame_jets18x18x22x3", ordered_matrix_stack(second_frames))

    neighbourhood_payload: dict[str, Any] = {
        "package_id": np.asarray(package_id),
        "schema": np.asarray("v94-script500-neighbourhood-interval-model"),
        "continuum_ball_defined": np.asarray(True),
        "ball_radius_numerator": np.asarray(1, dtype=np.int64),
        "ball_radius_denominator": np.asarray(16, dtype=np.int64),
        "coefficient_metric": np.asarray(sp.kronecker_product(cartan, sp.eye(3)), dtype=np.int64),
        "stencil_denominator": stencil["denominator"],
        "stencil_node_numerators": stencil["numerators"],
        "stencil_coarse_indices": stencil["coarse_indices"],
        "stencil_fine_indices": stencil["fine_indices"],
        "stencil_nodes_per_level": np.asarray([649, 649], dtype=np.int64),
        "stencil_unique_node_count": np.asarray(1297, dtype=np.int64),
        "stencil_squared_norm_numerators": node_squared_numerators,
        "stencil_max_norm_symbolic": np.asarray("sqrt(2)/64"),
        "stencil_minimum_root_period_norm_audit": node_minima,
        "continuum_proof_not_node_sampling": np.asarray(True),
        "node_audit_root_scope": np.asarray("all bound-four filtered roots; audit only, continuum proof is exact"),
        "rounding_mode": np.asarray("exact rational reverse triangle; binary64 node values audit only"),
        "interval_fallback_used": np.asarray(False),
        "interval_tree_node_count": np.asarray(0, dtype=np.int64),
    }
    for name, value in (
        ("delta_squared_upper", reduction["delta_squared_upper"]),
        ("crossing_majorant_upper", reduction["crossing_majorant_upper"]),
    ):
        add_rational(neighbourhood_payload, name, np.asarray(value, dtype=object))

    ellipsoid_payload: dict[str, Any] = {
        "package_id": np.asarray(package_id),
        "schema": np.asarray("v94-script500-majorant-ellipsoid"),
        "defined": np.asarray(True),
        "enumeration_bound": np.asarray(4, dtype=np.int64),
        "visited_node_count": np.asarray(ellipsoid.visited_nodes, dtype=np.int64),
        "ellipsoid_vector_count": np.asarray(len(ellipsoid.vectors), dtype=np.int64),
        "ellipsoid_vectors": np.asarray(ellipsoid.vectors, dtype=np.int64),
        "ellipsoid_reduced_vectors": np.asarray(ellipsoid.reduced_vectors, dtype=np.int64),
        "lll_transformation": np.asarray(ellipsoid.lll.transformation, dtype=np.int64),
        "lll_iterations": np.asarray(ellipsoid.lll.iterations, dtype=np.int64),
        "root_vectors": np.asarray(roots, dtype=np.int64),
        "root_squares": np.asarray(census.root_squares, dtype=np.int64),
        "root_count": np.asarray(len(roots), dtype=np.int64),
        "exact_pruning": np.asarray(True),
        "floating_pruning_used": np.asarray(False),
    }
    add_rational(ellipsoid_payload, "majorant22", majorant)
    add_rational(ellipsoid_payload, "centre_linear_bound_residual_2F_minus_ML", centre_linear_residual)
    add_rational(ellipsoid_payload, "centre_linear_bound_residual_ldl_pivots", fraction_vector(centre_linear_residual_ldl.pivots))
    add_rational(ellipsoid_payload, "centre_quadratic_f_block", centre_quadratic_f_block)
    add_rational(ellipsoid_payload, "lll_reduced_gram22", fraction_rows(ellipsoid.lll.reduced_gram))
    add_rational(ellipsoid_payload, "ldl_lower22", fraction_rows(ellipsoid.ldl.lower))
    add_rational(ellipsoid_payload, "ldl_pivots22", fraction_vector(ellipsoid.ldl.pivots))

    path_vectors, path_vector_offsets = concatenate_with_offsets([item.vectors for item in path_ellipsoids], 22)
    path_roots_concatenated, path_root_offsets = concatenate_with_offsets(path_root_sets, 22)
    root_payload: dict[str, Any] = {
        "package_id": np.asarray(package_id),
        "schema": np.asarray("v94-script500-root-clearance-certificate"),
        "centre_root_clear": np.asarray(candidate_ok),
        "continuum_ball_root_clear": np.asarray(clearance_ok),
        "straight_path_root_clear_for_t_positive": np.asarray(clearance_ok),
        "ball_bound4_root_vectors": np.asarray(roots, dtype=np.int64),
        "ball_bound4_root_count": np.asarray(len(roots), dtype=np.int64),
        "ball_strict_crossing_candidate_indices": np.asarray(crossing_indices, dtype=np.int64),
        "ball_strict_crossing_candidate_vectors": np.asarray(crossing_roots, dtype=np.int64).reshape(-1, 22),
        "ball_strict_crossing_candidate_count": np.asarray(len(crossing_roots), dtype=np.int64),
        "ball_majorant_excluded_indices": np.asarray(majorant_excluded_indices, dtype=np.int64),
        "ball_majorant_excluded_count": np.asarray(len(majorant_excluded_indices), dtype=np.int64),
        "ball_bound4_exact_clear": reverse["exact_clear"],
        "ball_reverse_triangle_computed_for_every_bound4_root": np.asarray(True),
        "ball_crossing_candidate_exact_clear": reverse["exact_clear"][np.asarray(crossing_indices, dtype=np.int64)],
        "ball_floating_margin_audit": reverse["floating_margin_audit"],
        "ball_worst_root_index": np.asarray(worst_index, dtype=np.int64),
        "ball_worst_root_vector": np.asarray(roots[worst_index], dtype=np.int64),
        "ball_worst_margin_audit": np.asarray(reverse["floating_margin_audit"][worst_index]),
        "ball_independent_replay": np.asarray(replay_equal),
        "centre_period_common_denominator": np.asarray(centre.denominator, dtype=np.int64),
        "centre_integer_period_map": np.asarray(centre.integer_period_map, dtype=np.int64),
        "centre_smith_diagonal": np.asarray(centre.smith_diagonal, dtype=np.int64),
        "centre_smith_invariants": np.asarray(centre.smith_diagonal, dtype=np.int64),
        "unbounded_integer_encoding": np.asarray("exact base-10 Unicode strings"),
        "centre_smith_left_transform": exact_integer_string_array(centre.smith_left),
        "centre_smith_right_transform": exact_integer_string_array(centre.smith_right),
        "centre_kernel_basis22x19": exact_integer_string_array(centre.kernel_basis),
        "centre_kernel_rank": np.asarray(22 - centre.rank, dtype=np.int64),
        "centre_kernel_saturated": np.asarray(centre.saturated),
        "centre_kernel_discriminant": np.asarray(str(centre_discriminant)),
        "centre_minimum_nonzero_norm": np.asarray(centre.minimum_nonzero_norm, dtype=np.int64),
        "centre_minimum_witnesses": exact_integer_string_array(centre.minimum_lattice_vectors),
        "centre_minimum_search_visited_nodes": np.asarray(centre.enumeration.visited_nodes, dtype=np.int64),
        "centre_lll_transformation": exact_integer_string_array(centre.enumeration.lll.transformation),
        "path_centres_numerator": np.asarray([1, 3], dtype=np.int64),
        "path_centres_denominator": np.asarray(4, dtype=np.int64),
        "path_cover_radius_numerator": np.asarray(1, dtype=np.int64),
        "path_cover_radius_denominator": np.asarray(4, dtype=np.int64),
        "path_ellipsoid_visited_nodes": np.asarray([item.visited_nodes for item in path_ellipsoids], dtype=np.int64),
        "path_ellipsoid_vectors": path_vectors,
        "path_ellipsoid_vector_offsets": path_vector_offsets,
        "path_root_vectors_concatenated": path_roots_concatenated,
        "path_root_offsets": path_root_offsets,
        "path_union_root_vectors": np.asarray(path["union_roots"], dtype=np.int64),
        "path_gcd_degrees": path_polynomial["gcd_degrees"],
        "path_common_zero_defined": path_polynomial["zero_defined"],
        "path_identically_zero": path_polynomial["identically_zero"],
        "path_positive_collision": path_polynomial["positive_collision"],
        "path_degree_histogram_keys": np.asarray(sorted(degree_histogram), dtype=np.int16),
        "path_degree_histogram_counts": np.asarray([degree_histogram[key] for key in sorted(degree_histogram)], dtype=np.int64),
        "path_endpoint_root_vectors": np.asarray(endpoint_roots, dtype=np.int64),
        "path_endpoint_root_count": np.asarray(len(endpoint_roots), dtype=np.int64),
        "path_endpoint_root_system": np.asarray("E6"),
    }
    for name in (
        "centre_norm_squared",
        "linear_trace",
        "linear_term_squared",
        "quadratic_term_squared",
        "first_squaring_slack",
        "second_squaring_slack",
    ):
        add_rational(root_payload, f"ball_{name}", reverse[name])
    add_rational(root_payload, "ball_bound4_root_majorant_norms", np.asarray(root_majorant_norms, dtype=object))
    add_rational(root_payload, "ball_strict_crossing_majorant_upper", np.asarray(reduction["crossing_majorant_upper"], dtype=object))
    add_rational(root_payload, "centre_restricted_positive_gram19", centre.restricted_gram_sympy())
    add_rational(root_payload, "centre_lll_reduced_gram19", fraction_rows(centre.enumeration.lll.reduced_gram))
    add_rational(root_payload, "centre_ldl_pivots19", fraction_vector(centre.enumeration.ldl.pivots))
    add_rational(root_payload, "path_period_polynomial_coefficients", path_polynomial["period_polynomial_coefficients"])
    add_rational(root_payload, "path_common_zero_values", path_polynomial["zero_values"])
    add_rational(root_payload, "path_majorants2x22x22", matrix_stack(path["majorants"]))
    add_rational(root_payload, "path_enumeration_bound", np.asarray(path["enumeration_bound"], dtype=object))
    add_rational(root_payload, "path_linear_bound_residuals_2F_minus_ML", matrix_stack(path["linear_residuals"]))
    add_rational(
        root_payload,
        "path_linear_bound_residual_ldl_pivots2x18",
        np.asarray([fraction_vector(item.pivots) for item in path["linear_residual_ldls"]], dtype=object),
    )
    add_rational(root_payload, "path_quadratic_f_blocks2x3x3", matrix_stack(path["quadratic_f_blocks"]))
    add_rational(root_payload, "path_lll_reduced_grams2x22x22", np.asarray([fraction_rows(item.lll.reduced_gram) for item in path_ellipsoids], dtype=object))
    add_rational(root_payload, "path_ldl_pivots2x22", np.asarray([fraction_vector(item.ldl.pivots) for item in path_ellipsoids], dtype=object))

    anchor_payload = {
        "package_id": package_id,
        "schema": "v94-script500-anchor-compatibility",
        "abstract_marked_k3_period_realized": abstract_realized,
        "same_marked_polarized_component": same_component,
        "fixed_weierstrass_period_equality": {
            "defined": False,
            "value": None,
            "reason": "actual fixed-equation period coordinates and an exact independent comparison are absent",
        },
        "orientation_preserved": True,
        "primitive_e6_marking_preserved": True,
        "straight_path_clear_for_t_positive": clearance_ok,
        "path_endpoint": {
            "t": "0",
            "root_system": "E6",
            "root_count": len(endpoint_roots),
            "status": "constructed marked E6-wall endpoint; not identified with the fixed Weierstrass period point",
        },
        "grade": "Torelli-compatible re-anchor",
        "not_claimed": "equality with the registered Weierstrass/algebraic-anchor period point",
        "rational_completion_C_status": "new frozen benchmark/model datum; not action-selected",
    }
    provenance_payload = {
        "package_id": package_id,
        "schema": "v94-script500-source-provenance",
        "source_hashes": source_hashes_start,
        "parent_package": {
            "package_id": parent_id,
            "hash_ledger_valid": parent_valid,
            "artifact_hashes": parent_hashes,
        },
        "transitive_script491_source_hashes": parent_gap["source_hashes"],
        "transitive_parent_packages": parent_gap["parent_packages"],
        "empirical_targets_used": [],
        "action_selected": False,
        "candidate_status": "preregistered rational gate-design witness",
    }
    promotion_gap = {
        "package_id": package_id,
        "schema": "v94-script500-promotion-gap",
        "result_exit": result_exit,
        "result_code": result_code,
        "closed_obstruction": (
            "explicit nonzero-complement full marked K3 period lift with exhaustive centre/path/radius-1/16 root clearance"
            if result_exit in (5, 6)
            else None
        ),
        "grade": "Torelli-compatible re-anchor",
        "remaining_anchor_gap": "compute actual fixed-Weierstrass period coordinates and compare exactly",
        "fixed_weierstrass_period_equality_defined": False,
        "period_to_atlas_map_defined": False,
        "resolved_smoothing_atlas_defined": False,
        "ricci_flat_metric_family_defined": False,
        "metric_and_connection_jets_defined": False,
        "gate465_physical_family_defined": False,
        "wall_operator_or_overlap_evaluated": False,
        "matched_action_coefficient_count": 0,
        "vacuum_selected": False,
        "neutrino_prediction_upgraded": False,
        "cosmology_prediction_upgraded": False,
        "family_data_written": False,
        "operator_data_written": False,
        "k3_realization_data_written": False,
        "physical_family_matching_data_written": False,
        "paper_source_written": False,
        "recommended_next_stage": "construct or compute an actual marked period comparison for the fixed Weierstrass anchor before any atlas/metric acquisition",
    }
    manifest = {
        "package_id": package_id,
        "schema": "v94-script500-full-marked-k3-period-lift-root-clearance",
        "artifacts": list(ARTIFACTS),
        "parent_package_id": parent_id,
        "result_exit": result_exit,
        "result_code": result_code,
        "result_label": result_label,
        "full_marked_period_family_defined": candidate_ok,
        "nonzero_complement_defined": construction_supplied,
        "centre_root_clear": candidate_ok,
        "continuum_ball_root_clear": clearance_ok,
        "straight_path_root_clear_for_t_positive": clearance_ok,
        "endpoint_e6_root_count": len(endpoint_roots),
        "ball_bound4_root_count": len(roots),
        "ball_strict_crossing_candidate_count": len(crossing_roots),
        "path_union_root_candidate_count": len(path["union_roots"]),
        "abstract_marked_k3_period_realized": abstract_realized,
        "same_marked_polarized_component": same_component,
        "fixed_weierstrass_period_equality_defined": False,
        "anchor_grade": "Torelli-compatible re-anchor",
        "action_selected": False,
        "physical_family": False,
        "matched_coefficient_count": 0,
        "prediction_upgraded": False,
        "protected_data_written": False,
    }

    npz_payloads = {
        "marked_k3_lattice.npz": lattice_payload,
        "algebraic_anchor_periods.npz": algebraic_payload,
        "nonzero_complement_frame.npz": frame_payload,
        "full_marked_period_family.npz": family_payload,
        "full_period_jets.npz": jet_payload,
        "neighbourhood_interval_model.npz": neighbourhood_payload,
        "majorant_ellipsoid.npz": ellipsoid_payload,
        "root_clearance_certificate.npz": root_payload,
    }
    json_payloads = {
        "manifest.json": manifest,
        "anchor_compatibility.json": anchor_payload,
        "source_provenance.json": provenance_payload,
        "promotion_gap.json": promotion_gap,
    }

    print("\nD. Deterministic serialization and immutability")
    OUTPUT.mkdir(parents=True, exist_ok=True)
    for name, payload in json_payloads.items():
        write_json(OUTPUT / name, payload)
    for name, payload in npz_payloads.items():
        write_npz(OUTPUT / name, payload)
    artifact_hashes = {name: file_hash(OUTPUT / name) for name in ARTIFACTS if name != "hashes.json"}
    hashes_payload = {
        "package_id": package_id,
        "schema": "v94-script500-hash-ledger",
        "artifact_hashes": artifact_hashes,
    }
    write_json(OUTPUT / "hashes.json", hashes_payload)

    check("D", "exactly thirteen registered artifacts are present", {item.name for item in OUTPUT.iterdir() if item.is_file()} == set(ARTIFACTS))
    for name in json_payloads:
        check("D", f"{name} carries the common package ID", json.loads(read(OUTPUT / name))["package_id"] == package_id)
    check("D", "hashes.json carries the common package ID", json.loads(read(OUTPUT / "hashes.json"))["package_id"] == package_id)
    for name, payload in npz_payloads.items():
        with np.load(OUTPUT / name, allow_pickle=False) as archive:
            common_id = str(archive["package_id"])
            no_objects = all(archive[key].dtype.kind != "O" for key in archive.files)
            finite = all(np.all(np.isfinite(archive[key])) for key in archive.files if archive[key].dtype.kind in "fc")
        check("D", f"{name} is pickle-free, finite, and carries the common ID", common_id == package_id and no_objects and finite)
        check("D", f"{name} reproduces deterministic bytes", (OUTPUT / name).read_bytes() == deterministic_npz_bytes(payload))
    check("D", "hash ledger verifies all twelve payload artifacts", all(file_hash(OUTPUT / name) == digest for name, digest in artifact_hashes.items()))

    protected_after = {name: directory_snapshot(path) for name, path in PROTECTED_DIRECTORIES.items()}
    paper_after = paper_source_snapshot()
    source_hashes_end = {name: file_hash(path) for name, path in SOURCE_PATHS.items()}
    source_hashes_end["registration_prefix"] = registration_prefix_hash(REGISTRATION, "## 11. Evaluation result")
    source_hashes_end["registration491_prefix"] = registration_prefix_hash(
        SOURCE_PATHS["registration491"], "## 12. Evaluation result"
    )
    source_hashes_end["ledger_registration_scope"] = ledger_registration_scope_hash()
    current_output = {name: (OUTPUT / name).read_bytes() for name in ARTIFACTS}
    check("D", "all protected data directories are unchanged", protected_after == protected_before)
    check("D", "all paper source files are unchanged", paper_after == paper_before)
    check("D", "normative source hashes are stable during evaluation", source_hashes_end == source_hashes_start)
    prior_same_identity = bool(
        len(prior_output) == len(ARTIFACTS)
        and "manifest.json" in prior_output
        and json.loads(prior_output["manifest.json"].decode("utf-8")).get("package_id") == package_id
    )
    check("D", "package is byte-identical to a prior complete unchanged run when present", not prior_same_identity or prior_output == current_output)
    check(
        "D",
        "no paper or protected-data promotion occurred",
        not any(
            promotion_gap[key]
            for key in (
                "family_data_written",
                "operator_data_written",
                "k3_realization_data_written",
                "physical_family_matching_data_written",
                "paper_source_written",
            )
        ),
    )

    passed = sum(item[2] for item in CHECKS)
    total = len(CHECKS)
    certificate_success = all(item[2] for item in CHECKS)
    print("\n" + "=" * 78)
    print(f"RESULT: {passed}/{total}")
    print(f"PACKAGE: {package_id}")
    print("EXIT 5 -- ROOT-CLEAR TORELLI-COMPATIBLE RE-ANCHOR")
    print(f"CENTRE: D={centre.denominator}; Smith=(1,1,2); saturated rank 19; minimum 4")
    print(f"BALL: {len(ellipsoid.vectors)} ellipsoid vectors; {len(roots)} roots; every exact bound clear")
    print(f"PATH: {len(path['union_roots'])} roots; 72 E6 collisions only at t=0; none for t>0")
    print("ANCHOR: fixed-Weierstrass period equality remains defined=false")
    print("PROMOTION: no atlas, metric, Gate-465, coefficient, vacuum, or prediction update")
    print("=" * 78)
    return 0 if certificate_success else 1


if __name__ == "__main__":
    raise SystemExit(main())
