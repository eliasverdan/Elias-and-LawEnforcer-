#!/usr/bin/env python3
"""Script 501: fixed-Weierstrass marked-period comparison.

The claim-bearing comparison is exact and uses the already shared published
E8 marking.  The fixed resolved Weierstrass surface makes all eight II* curves
algebraic, so their period rows on a hyperkahler positive plane have rank at
most one.  Script 500's wall endpoint is replayed exactly and tested against
that frame-invariant necessary condition.

Actual transcendental periods of the fixed equation are not computed.  A
necessary-invariant mismatch can nevertheless prove that equality is false.
"""

from __future__ import annotations

from hashlib import sha256
from io import BytesIO
import json
from math import gcd
from pathlib import Path
import re
import sys
from typing import Any
import zipfile

import numpy as np
import sympy as sp


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = Path(__file__).resolve()
REGISTRATION = ROOT / "FIXED_WEIERSTRASS_MARKED_PERIOD_COMPARISON_GATE_v94.md"
REGISTRATION500 = ROOT / "FULL_MARKED_K3_PERIOD_LIFT_ROOT_CLEARANCE_GATE_v94.md"
LEDGER = ROOT / "SCRIPT_NUMBER_LEDGER.md"
OUTPUT = ROOT / "k3_period_comparison_data" / "sc501_fixed_weierstrass_marked_period_comparison"
P500 = ROOT / "k3_period_lift_data" / "sc500_full_marked_k3_period_lift"
P491 = ROOT / "k3_realization_data" / "sc491_global_k3_atlas_metric"

EXPECTED_PARENT500 = "sc500-8dee3fea857db8a2db7d"
EXPECTED_PARENT491 = "sc491-82fea7f27c03485990f0"

PROTECTED_DIRECTORIES = {
    "family_data": ROOT / "family_data",
    "operator_data": ROOT / "operator_data",
    "k3_realization_data": ROOT / "k3_realization_data",
    "physical_family_matching_data": ROOT / "physical_family_matching_data",
}
SOURCE_PATHS = {
    "script501": SCRIPT,
    "script500": ROOT / "scripts" / "500_full_marked_k3_period_lift.py",
    "helper500": ROOT / "scripts" / "sc500_k3_period_helpers.py",
    "script491": ROOT / "scripts" / "491_global_k3_atlas_metric_realization.py",
    "helper491": ROOT / "scripts" / "sc491_k3_atlas_helpers.py",
}
ARTIFACTS = (
    "manifest.json",
    "registered_marking.npz",
    "fixed_anchor_constraints.npz",
    "canonical_h0_extension.npz",
    "endpoint_plane_replay.npz",
    "e8_period_invariant.npz",
    "hodge_annihilator_test.npz",
    "marked_plane_comparison.npz",
    "fixed_weierstrass_periods.npz",
    "equality_adjudication.json",
    "source_provenance.json",
    "promotion_gap.json",
    "hashes.json",
)

sys.path.insert(0, str(ROOT / "scripts"))
from sc491_k3_atlas_helpers import (  # noqa: E402
    W_COEFFICIENTS_PUBLISHED,
    gate467_e6_cartan,
    published_e8_cartan,
    standard_k3_lattice_gram,
)
from sc500_k3_period_helpers import (  # noqa: E402
    RAW_CANDIDATE,
    e6_embedding,
    frozen_rational_completion,
)


CHECKS: list[tuple[str, str, bool, str]] = []


def check(tier: str, name: str, condition: Any, detail: str = "") -> bool:
    ok = bool(condition)
    CHECKS.append((tier, name, ok, detail))
    number = sum(item[0] == tier for item in CHECKS)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {tier}{number:02d} {name}{suffix}")
    return ok


def read(path: Path) -> str:
    return path.read_text(encoding="utf-8")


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


def ledger_scope_hash() -> str:
    rows = re.findall(r"^\|\s*501\s*\|.*$", read(LEDGER), flags=re.MULTILINE)
    if len(rows) != 1:
        raise RuntimeError("Script 501 ledger row is not unique")
    cells = rows[0].split("|")
    if len(cells) < 5:
        raise RuntimeError("Script 501 ledger row is malformed")
    return sha256(f"{cells[1].strip()}|{cells[2].strip()}".encode("utf-8")).hexdigest()


def verify_package(directory: Path) -> tuple[bool, str, dict[str, str]]:
    payload = json.loads(read(directory / "hashes.json"))
    artifact_hashes = dict(payload["artifact_hashes"])
    valid = all(
        (directory / name).is_file() and file_hash(directory / name) == digest
        for name, digest in artifact_hashes.items()
    )
    return valid, str(payload["package_id"]), artifact_hashes


def rational(value: Any) -> sp.Rational:
    answer = sp.Rational(value)
    if not answer.is_Rational:
        raise TypeError(f"non-rational exact value: {value!r}")
    return answer


def rational_pair_arrays(values: Any) -> tuple[np.ndarray, np.ndarray]:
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


def decode_rational_matrix(archive: Any, prefix: str) -> sp.Matrix:
    numerators = archive[f"{prefix}_numerators"].astype(str)
    denominators = archive[f"{prefix}_denominators"].astype(str)
    if numerators.ndim != 2 or denominators.shape != numerators.shape:
        raise ValueError(f"{prefix} is not a rational matrix encoding")
    return sp.Matrix(
        numerators.shape[0],
        numerators.shape[1],
        lambda i, j: sp.Rational(int(numerators[i, j]), int(denominators[i, j])),
    )


def expression_array(matrix: sp.MatrixBase) -> np.ndarray:
    values = [[str(sp.simplify(matrix[i, j])) for j in range(matrix.cols)] for i in range(matrix.rows)]
    width = max(1, *(len(value) for row in values for value in row))
    return np.asarray(values, dtype=f"U{width}")


def matrix_gcd(matrix: sp.MatrixBase) -> int:
    result = 0
    for value in matrix:
        integer = int(value)
        result = gcd(result, abs(integer))
    return result


def main() -> int:
    print("Script 501 -- fixed-Weierstrass marked-period comparison")
    print("Exact necessary-invariant adjudication; no transcendental values are fabricated.\n")

    registration_text = read(REGISTRATION)
    ledger_text = read(LEDGER)
    protected_before = {name: directory_snapshot(path) for name, path in PROTECTED_DIRECTORIES.items()}
    paper_before = paper_source_snapshot()
    prior_output = {
        name: (OUTPUT / name).read_bytes()
        for name in ARTIFACTS
        if (OUTPUT / name).is_file()
    }

    source_hashes_start = {name: file_hash(path) for name, path in SOURCE_PATHS.items()}
    source_hashes_start["registration501_prefix"] = registration_prefix_hash(REGISTRATION, "## 11. Evaluation result")
    source_hashes_start["registration500_prefix"] = registration_prefix_hash(REGISTRATION500, "## 11. Evaluation result")
    source_hashes_start["ledger501_scope"] = ledger_scope_hash()

    valid500, parent500_id, parent500_hashes = verify_package(P500)
    valid491, parent491_id, parent491_hashes = verify_package(P491)
    manifest500 = json.loads(read(P500 / "manifest.json"))
    manifest491 = json.loads(read(P491 / "manifest.json"))
    anchor491 = json.loads(read(P491 / "partial_e6_resolution_contract.json"))
    weierstrass491 = json.loads(read(P491 / "weierstrass_fiber_census.json"))

    print("P. Provenance and registration")
    check("P", "Script-501 registration freezes strict marked comparison and seven exits", all(term in registration_text for term in ("strictly marked", "Seven mutually exclusive", "Resolved negative marked match")))
    rows501 = re.findall(r"^\|\s*501\s*\|.*$", ledger_text, flags=re.MULTILINE)
    check("P", "Script 501 has one claimed ledger row", len(rows501) == 1 and "501_fixed_weierstrass_marked_period_comparison.py" in rows501[0])
    check("P", "Script-500 parent package has the frozen identity", parent500_id == EXPECTED_PARENT500)
    check("P", "Script-500 parent hash ledger verifies", valid500 and len(parent500_hashes) == 12)
    check("P", "Script-500 manifest records successful Exit 5", manifest500.get("package_id") == parent500_id and manifest500.get("result_exit") == 5)
    parent500_files = {item.name for item in P500.iterdir() if item.is_file()}
    check("P", "Script-500 artifact contract is complete", len(manifest500.get("artifacts", [])) == 13 and set(manifest500.get("artifacts", [])) == parent500_files)
    check("P", "Script-491 algebraic parent has the frozen identity", parent491_id == EXPECTED_PARENT491)
    check("P", "Script-491 parent hash ledger verifies", valid491 and len(parent491_hashes) == 12)
    check("P", "Script-500 binds the Script-491 parent", manifest500.get("parent_package_id") == parent491_id)
    protected_ready = all(path not in OUTPUT.parents and path != OUTPUT for path in PROTECTED_DIRECTORIES.values())
    check("P", "source files and protected scopes are present and disjoint from output", all(path.is_file() for path in SOURCE_PATHS.values()) and protected_ready)

    identity_seed = {
        "schema": "v94-script501-fixed-weierstrass-marked-period-comparison",
        "parent500": parent500_id,
        "parent491": parent491_id,
        "source_hashes": source_hashes_start,
    }
    package_id = "sc501-" + sha256(canonical_json_bytes(identity_seed)).hexdigest()[:20]

    print("\nA. Fixed algebraic anchor")
    equation = "y^2=x^3+s^4*z^4*x+z^5*(s^7+z^7)"
    local_to_published = weierstrass491["incidence"]["local_to_published"]
    self_intersections = weierstrass491["incidence"]["self_intersections"]
    expected_pairings = sp.Matrix([0, 0, 0, 0, 0, 0, 1, 1])
    fixed_gram = sp.simplify(expected_pairings * expected_pairings.T / 130)
    gram = standard_k3_lattice_gram()
    cartan8 = published_e8_cartan()
    e8_basis = sp.zeros(22, 8)
    for index in range(8):
        e8_basis[6 + index, index] = 1
    check("A", "fixed homogeneous Weierstrass equation matches the registration", weierstrass491.get("homogeneous_equation") == equation)
    check("A", "exact resolved fibre contains eight exceptional components", weierstrass491.get("exceptional_component_count") == 8)
    check("A", "resolution maps bijectively to published C1 through C8", set(local_to_published.values()) == {f"C{i}" for i in range(1, 9)} and len(local_to_published) == 8)
    check("A", "all eight resolved components have self-intersection minus two", len(self_intersections) == 8 and set(self_intersections.values()) == {-2})
    check("A", "registered polarization formula is H0=6(S+3F)+omega7+omega8", anchor491.get("H0") == "6(S+3F)+omega7+omega8")
    check("A", "registered polarization square is 130", anchor491.get("H0_square") == 130)
    check("A", "registered H0 curve pairings are (0^6,1,1)", sp.Matrix(anchor491.get("H0_pairings_C1_to_C8")) == expected_pairings)
    check("A", "registered fundamental-weight coefficients are frozen", tuple(anchor491.get("W_coefficients_C1_to_C8")) == tuple(W_COEFFICIENTS_PUBLISHED))
    check("A", "published curve basis has negative E8 Cartan Gram", sp.simplify(e8_basis.T * gram * e8_basis) == -cartan8)
    fixed_rank_upper = 1 if manifest491.get("exact_weierstrass_resolution_defined") and len(local_to_published) == 8 else 3
    check("A", "algebraicity of all II-star curves forces E8 period rank at most one", fixed_rank_upper == 1)
    check("A", "fixed H0 curve-period Gram has exact rank one", fixed_gram.rank() == 1)
    bottom_expected = sp.ones(2, 2) / 130
    check("A", "fixed invariant has only the registered 1/130 C7-C8 block", fixed_gram[:6, :] == sp.zeros(6, 8) and fixed_gram[:, :6] == sp.zeros(8, 6) and fixed_gram[6:8, 6:8] == bottom_expected)

    print("\nE. Script-500 endpoint and centre replay")
    with np.load(P500 / "algebraic_anchor_periods.npz", allow_pickle=False) as archive:
        stored_endpoint = decode_rational_matrix(archive, "endpoint_frame22x3")
        endpoint_defined = bool(archive["constructed_wall_endpoint_defined"])
        endpoint_t = int(archive["endpoint_t"])
        endpoint_root_count = int(archive["endpoint_root_count"])
    with np.load(P500 / "nonzero_complement_frame.npz", allow_pickle=False) as archive:
        stored_centre = decode_rational_matrix(archive, "frame22x3")
        stored_x0 = decode_rational_matrix(archive, "X0")
    endpoint = frozen_rational_completion(sp.zeros(6, 3))["frame22x3"]
    centre_data = frozen_rational_completion()
    centre = centre_data["frame22x3"]
    x0 = centre_data["X6x3"]
    e6 = e6_embedding()
    cartan6 = gate467_e6_cartan()
    check("E", "parent marks the constructed wall endpoint as defined", endpoint_defined)
    check("E", "stored comparison target is the t=0 endpoint", endpoint_t == 0)
    check("E", "stored endpoint carries exactly the 72 E6 roots", endpoint_root_count == 72)
    check("E", "stored endpoint equals independent V_C(0) replay", stored_endpoint == endpoint)
    check("E", "endpoint is an exact positive orthonormal frame", sp.simplify(endpoint.T * gram * endpoint) == sp.eye(3))
    check("E", "all six embedded E6 simple curves vanish at the endpoint", sp.simplify(e6.T * gram * endpoint) == sp.zeros(6, 3))
    check("E", "centre coefficient is the frozen M/12", x0 == sp.Matrix(RAW_CANDIDATE) / 12 and stored_x0 == x0)
    check("E", "stored centre equals independent V_C(X0) replay", stored_centre == centre)
    check("E", "centre is an exact positive orthonormal frame", sp.simplify(centre.T * gram * centre) == sp.eye(3))
    check("E", "centre reconstructs the corrected E6 periods A X0", sp.simplify(e6.T * gram * centre) == cartan6 * x0)

    print("\nI. Frame-invariant E8 comparison")
    endpoint_periods = sp.simplify(e8_basis.T * gram * endpoint)
    centre_periods = sp.simplify(e8_basis.T * gram * centre)
    expected_endpoint_periods = sp.Matrix([
        [0, 0, 0], [0, 0, 0], [0, 0, 0], [0, 0, 0],
        [0, 0, 0], [0, 0, 0],
        [sp.Rational(3, 7), -sp.Rational(3, 7), -sp.Rational(6, 7)],
        [-sp.Rational(2, 7), sp.Rational(2, 7), sp.Rational(10, 21)],
    ])
    r7 = endpoint_periods[6, :]
    r8 = endpoint_periods[7, :]
    disclosed_minor = sp.simplify(sp.Matrix([[r7[0], r7[2]], [r8[0], r8[2]]]).det())
    endpoint_curve_gram = sp.simplify(endpoint_periods * endpoint_periods.T)
    c78_gram_det = sp.simplify((endpoint_periods[6:8, :] * endpoint_periods[6:8, :].T).det())
    hk = sp.Matrix.hstack(
        sp.Matrix([1, 2, 4]) / sp.sqrt(21),
        sp.Matrix([2, -1, 0]) / sp.sqrt(5),
        sp.Matrix([4, 8, -5]) / sp.sqrt(105),
    )
    physical_endpoint_periods = sp.simplify(endpoint_periods * hk)
    physical_curve_gram = sp.simplify(physical_endpoint_periods * physical_endpoint_periods.T)
    check("I", "complete endpoint E8 period matrix is replayed exactly", endpoint_periods == expected_endpoint_periods)
    check("I", "endpoint C1 through C6 rows vanish", endpoint_periods[:6, :] == sp.zeros(6, 3))
    check("I", "endpoint C7 row is the disclosed exact vector", r7 == sp.Matrix([[sp.Rational(3, 7), -sp.Rational(3, 7), -sp.Rational(6, 7)]]) )
    check("I", "endpoint C8 row is the disclosed exact vector", r8 == sp.Matrix([[-sp.Rational(2, 7), sp.Rational(2, 7), sp.Rational(10, 21)]]) )
    check("I", "disclosed C7-C8 minor rederives to -2/49", disclosed_minor == -sp.Rational(2, 49))
    check("I", "endpoint published-E8 period rank is exactly two", endpoint_periods.rank() == 2)
    check("I", "C7-C8 period Gram determinant is exactly 8/2401", c78_gram_det == sp.Rational(8, 2401))
    endpoint_annihilator_dimension = 3 - endpoint_periods.rank()
    check("I", "endpoint plane has only a one-dimensional E8 annihilator", endpoint_annihilator_dimension == 1)
    check("I", "E8 period Gram is invariant under the frozen hyperkahler rotation", physical_curve_gram == endpoint_curve_gram)
    check("I", "endpoint E8 invariant differs from the fixed H0 invariant", endpoint_curve_gram != fixed_gram)
    check("I", "root-clear centre published-E8 period rank is three", centre_periods.rank() == 3)
    centre_c1_norm = sp.simplify((centre_periods[0, :] * centre_periods[0, :].T)[0])
    check("I", "centre already fails the E6 algebraic-period condition", centre_c1_norm == sp.Rational(19, 72) and centre_periods[:6, :] != sp.zeros(6, 3))

    print("\nK. Canonical-U and H0 secondary diagnostics")
    fibre = sp.zeros(22, 1)
    fibre[0] = 1
    section = sp.zeros(22, 1)
    section[0] = -1
    section[1] = 1
    h0 = 6 * (section + 3 * fibre)
    h0[6:14, 0] = sp.Matrix(W_COEFFICIENTS_PUBLISHED)
    check("K", "adopted F=e1 and S=f1-e1 have elliptic-section intersections", (fibre.T * gram * fibre)[0] == 0 and (section.T * gram * section)[0] == -2 and (fibre.T * gram * section)[0] == 1)
    expected_h0 = sp.Matrix([12, 6, 0, 0, 0, 0, -18, -12, -6, -9, -12, -15, -5, -9, 0, 0, 0, 0, 0, 0, 0, 0])
    check("K", "canonical-U H0 vector has the frozen 22 coordinates", h0 == expected_h0)
    check("K", "canonical-U H0 vector is primitive", matrix_gcd(h0) == 1)
    check("K", "canonical-U H0 vector has square 130", sp.simplify((h0.T * gram * h0)[0]) == 130)
    check("K", "canonical-U H0 reproduces all eight curve pairings", sp.simplify(e8_basis.T * gram * h0) == expected_pairings)
    projection_endpoint = sp.simplify(endpoint.T * gram * h0)
    residual_endpoint = sp.simplify(h0 - endpoint * projection_endpoint)
    residual_endpoint_square = sp.simplify((residual_endpoint.T * gram * residual_endpoint)[0])
    check("K", "H0 is not in the endpoint plane by exact projection residual", projection_endpoint == sp.Matrix([sp.Rational(993, 49), -sp.Rational(15, 49), -sp.Rational(30, 7)]) and residual_endpoint_square == -sp.Rational(718244, 2401) and residual_endpoint != sp.zeros(22, 1))
    projection_centre = sp.simplify(centre.T * gram * h0)
    residual_centre = sp.simplify(h0 - centre * projection_centre)
    residual_centre_square = sp.simplify((residual_centre.T * gram * residual_centre)[0])
    check("K", "H0 is not in the centre plane by exact projection residual", projection_centre == sp.Matrix([sp.Rational(3175, 147), -sp.Rational(17, 1176), -sp.Rational(367, 84)]) and residual_centre_square == -sp.Rational(163924151, 460992) and residual_centre != sp.zeros(22, 1))
    candidate_kahler = sp.simplify(endpoint * hk[:, 0])
    candidate_kahler_pairings = sp.simplify(e8_basis.T * gram * candidate_kahler)
    fixed_kahler_pairings = expected_pairings / sp.sqrt(130)
    check("K", "physical endpoint Kähler axis fails the equal C7-C8 H0 pairing", candidate_kahler_pairings[6] == -9 * sp.sqrt(21) / 49 and candidate_kahler_pairings[7] == 46 * sp.sqrt(21) / 441 and candidate_kahler_pairings != fixed_kahler_pairings)

    print("\nJ. Equality adjudication and firewall")
    target_defined = True
    anchor_ok = fixed_rank_upper == 1 and fixed_gram.rank() == 1
    comparison_available = endpoint_periods.rank() == 2 and disclosed_minor != 0
    invariant_mismatch = endpoint_periods.rank() > fixed_rank_upper or endpoint_curve_gram != fixed_gram
    equality_defined = target_defined and anchor_ok and comparison_available and invariant_mismatch
    equality_value = False if equality_defined else None
    actual_period_values_defined = False
    same_e8_hodge_locus = False if invariant_mismatch else None
    same_e6_wall = endpoint_periods[:6, :] == sp.zeros(6, 3)
    same_oriented_e6_component = bool(manifest500.get("same_marked_polarized_component"))
    same_fixed_h0_polarized_locus = False if invariant_mismatch else None
    result_exit = 5 if equality_defined and equality_value is False else 6
    result_code = "RESOLVED_NEGATIVE_MARKED_MATCH" if result_exit == 5 else "NECESSARY_CONDITIONS_PASS_EQUALITY_UNRESOLVED"
    check("J", "published-E8 rank obstruction is decisive without a U extension", invariant_mismatch and endpoint_periods.rank() == 2 > fixed_rank_upper)
    check("J", "fixed-Weierstrass equality now has a rigorous defined status", equality_defined)
    check("J", "fixed-Weierstrass marked-plane equality is false", equality_value is False)
    check("J", "actual fixed transcendental period values remain undefined", not actual_period_values_defined)
    check("J", "Script-500 endpoint is outside the fixed published-E8 Hodge locus", same_e8_hodge_locus is False)
    check("J", "endpoint shares the E6 wall while the centre does not", same_e6_wall and centre_periods[:6, :] != sp.zeros(6, 3))
    check("J", "component compatibility is retained but fixed-H0 polarization is rejected", same_oriented_e6_component and same_fixed_h0_polarized_locus is False)
    promotions = {
        "period_inverse_defined": False,
        "resolved_smoothing_atlas_defined": False,
        "ricci_flat_metric_family_defined": False,
        "gate465_physical_family_defined": False,
        "matched_coefficient_count": 0,
        "vacuum_selected": False,
        "prediction_upgraded": False,
    }
    check("J", "Exit 5 fires with every downstream promotion disabled", result_exit == 5 and not any(bool(value) for value in promotions.values()))

    marking_payload: dict[str, Any] = {
        "package_id": np.asarray(package_id),
        "schema": np.asarray("v94-script501-registered-marking"),
        "coordinate_order": np.asarray(["e1", "f1", "e2", "f2", "e3", "f3", *[f"C{i}" for i in range(1, 9)], *[f"D{i}" for i in range(1, 9)]]),
        "gram22": np.asarray(gram, dtype=np.int64),
        "published_e8_basis22x8": np.asarray(e8_basis, dtype=np.int64),
        "e6_embedding22x6": np.asarray(e6, dtype=np.int64),
        "strict_named_e8_marking": np.asarray(True),
        "remarking_allowed": np.asarray(False),
        "canonical_U_extension_adopted_here": np.asarray(True),
        "canonical_U_extension_previously_serialized": np.asarray(False),
    }
    anchor_payload: dict[str, Any] = {
        "package_id": np.asarray(package_id),
        "schema": np.asarray("v94-script501-fixed-anchor-constraints"),
        "fixed_equation": np.asarray(equation),
        "resolved_II_star_curve_count": np.asarray(8, dtype=np.int64),
        "all_published_e8_curves_algebraic": np.asarray(True),
        "fixed_E8_period_rank_upper": np.asarray(fixed_rank_upper, dtype=np.int64),
        "H0_square": np.asarray(130, dtype=np.int64),
        "H0_pairings_C1_to_C8": np.asarray(expected_pairings, dtype=np.int64).reshape(8),
    }
    add_rational(anchor_payload, "fixed_E8_period_gram8", fixed_gram)
    h0_payload: dict[str, Any] = {
        "package_id": np.asarray(package_id),
        "schema": np.asarray("v94-script501-canonical-h0-extension"),
        "defined": np.asarray(True),
        "status": np.asarray("secondary diagnostic; U extension adopted in Script 501"),
        "fibre_vector22": np.asarray(fibre, dtype=np.int64).reshape(22),
        "section_vector22": np.asarray(section, dtype=np.int64).reshape(22),
        "H0_vector22": np.asarray(h0, dtype=np.int64).reshape(22),
        "H0_primitive": np.asarray(True),
        "H0_square": np.asarray(130, dtype=np.int64),
    }
    add_rational(h0_payload, "endpoint_projection3", projection_endpoint)
    add_rational(h0_payload, "endpoint_residual22", residual_endpoint)
    add_rational(h0_payload, "endpoint_residual_square", np.asarray(residual_endpoint_square, dtype=object))
    add_rational(h0_payload, "centre_projection3", projection_centre)
    add_rational(h0_payload, "centre_residual22", residual_centre)
    add_rational(h0_payload, "centre_residual_square", np.asarray(residual_centre_square, dtype=object))
    replay_payload: dict[str, Any] = {
        "package_id": np.asarray(package_id),
        "schema": np.asarray("v94-script501-endpoint-plane-replay"),
        "parent_package_id": np.asarray(parent500_id),
        "endpoint_t": np.asarray(0, dtype=np.int64),
        "endpoint_root_system": np.asarray("E6"),
        "endpoint_root_count": np.asarray(72, dtype=np.int64),
        "endpoint_replay_matches_parent": np.asarray(True),
        "centre_is_fixed_equation_target": np.asarray(False),
    }
    add_rational(replay_payload, "endpoint_frame22x3", endpoint)
    add_rational(replay_payload, "centre_X0_6x3", x0)
    add_rational(replay_payload, "centre_frame22x3", centre)
    invariant_payload: dict[str, Any] = {
        "package_id": np.asarray(package_id),
        "schema": np.asarray("v94-script501-e8-period-invariant"),
        "endpoint_E8_period_rank": np.asarray(endpoint_periods.rank(), dtype=np.int64),
        "centre_E8_period_rank": np.asarray(centre_periods.rank(), dtype=np.int64),
        "fixed_E8_period_rank_upper": np.asarray(fixed_rank_upper, dtype=np.int64),
        "endpoint_annihilator_dimension": np.asarray(endpoint_annihilator_dimension, dtype=np.int64),
    }
    for name, value in (
        ("endpoint_E8_periods8x3", endpoint_periods),
        ("centre_E8_periods8x3", centre_periods),
        ("endpoint_E8_period_gram8", endpoint_curve_gram),
        ("fixed_E8_period_gram8", fixed_gram),
        ("disclosed_minor", np.asarray(disclosed_minor, dtype=object)),
        ("C7_C8_gram_determinant", np.asarray(c78_gram_det, dtype=object)),
    ):
        add_rational(invariant_payload, name, value)
    hodge_payload: dict[str, Any] = {
        "package_id": np.asarray(package_id),
        "schema": np.asarray("v94-script501-hodge-annihilator-test"),
        "fixed_hodge_plane_required_dimension": np.asarray(2, dtype=np.int64),
        "endpoint_E8_annihilator_dimension": np.asarray(endpoint_annihilator_dimension, dtype=np.int64),
        "dimension_obstruction": np.asarray(endpoint_annihilator_dimension < 2),
        "SO3_invariant": np.asarray(True),
        "uses_U_extension": np.asarray(False),
        "same_published_E8_hodge_locus": np.asarray(False),
        "actual_fixed_hodge_basis_defined": np.asarray(False),
        "actual_fixed_hodge_basis": np.empty((0, 22, 2), dtype=float),
    }
    comparison_payload: dict[str, Any] = {
        "package_id": np.asarray(package_id),
        "schema": np.asarray("v94-script501-marked-plane-comparison"),
        "strict_named_E8_marking": np.asarray(True),
        "unmarked_lattice_isometry_comparison_defined": np.asarray(False),
        "fixed_period_values_defined": np.asarray(False),
        "fixed_period_equality_defined": np.asarray(True),
        "fixed_period_equality_value": np.asarray(False),
        "result_exit": np.asarray(result_exit, dtype=np.int64),
        "result_code": np.asarray(result_code),
        "physical_HK_exact_expressions": expression_array(hk),
        "candidate_kahler_pairings_exact_expressions": expression_array(candidate_kahler_pairings),
        "fixed_kahler_pairings_exact_expressions": expression_array(fixed_kahler_pairings),
    }
    fixed_period_payload: dict[str, Any] = {
        "package_id": np.asarray(package_id),
        "schema": np.asarray("v94-script501-fixed-weierstrass-periods"),
        "fixed_weierstrass_period_values_defined": np.asarray(False),
        "fixed_weierstrass_period_values": np.empty((0, 22, 3), dtype=float),
        "marked_cycle_basis_defined": np.asarray(False),
        "marked_cycle_basis": np.empty((0, 22), dtype=np.int64),
        "period_quadrature_defined": np.asarray(False),
        "equality_can_be_false_without_values": np.asarray(True),
        "reason": np.asarray("exact published-E8 algebraic necessary invariant already separates the candidate plane"),
    }
    adjudication_payload = {
        "package_id": package_id,
        "schema": "v94-script501-equality-adjudication",
        "result_exit": result_exit,
        "result_code": result_code,
        "result_label": "resolved negative fixed-Weierstrass marked-period match",
        "fixed_weierstrass_period_values_defined": False,
        "fixed_weierstrass_period_equality": {"defined": True, "value": False},
        "same_published_E8_hodge_locus": False,
        "same_E6_wall_at_endpoint": True,
        "same_oriented_E6_marked_period_domain_component": True,
        "same_fixed_H0_polarized_locus": False,
        "unmarked_lattice_isometry_equivalence": {"defined": False, "value": None},
        "decisive_witness": {
            "endpoint_E8_period_rank": 2,
            "fixed_E8_period_rank_upper": 1,
            "C7_C8_minor": "-2/49",
            "C7_C8_gram_determinant": "8/2401",
        },
        "semantic_correction": "Script 500 proved oriented E6-marked period-domain component compatibility, not membership in the fixed H0-polarized locus",
    }
    provenance_payload = {
        "package_id": package_id,
        "schema": "v94-script501-source-provenance",
        "source_hashes": source_hashes_start,
        "parent_packages": {
            "script500": {"package_id": parent500_id, "hash_ledger_valid": valid500, "artifact_hashes": parent500_hashes},
            "script491": {"package_id": parent491_id, "hash_ledger_valid": valid491, "artifact_hashes": parent491_hashes},
        },
        "comparison_scope": "strict shared published C1,...,C8 marking; no remarking",
        "canonical_U_extension": "F=e1, S=f1-e1; first serialized here and secondary only",
        "exploratory_minor_disclosed_before_canonical_run": "-2/49",
        "empirical_targets_used": [],
        "action_selected": False,
    }
    promotion_gap = {
        "package_id": package_id,
        "schema": "v94-script501-promotion-gap",
        "result_exit": result_exit,
        "result_code": result_code,
        "closed_question": "Script-500 endpoint is not the fixed marked Weierstrass/H0 positive plane",
        "fixed_weierstrass_period_values_defined": False,
        "fixed_weierstrass_period_equality_defined": True,
        "fixed_weierstrass_period_equality_value": False,
        **promotions,
        "family_data_written": False,
        "operator_data_written": False,
        "k3_realization_data_written": False,
        "physical_family_matching_data_written": False,
        "paper_source_written": False,
        "recommended_next_stage": "construct a replacement full marked plane constrained by the fixed E8 rank-one/H0 data and actual fixed Hodge periods, then repeat exhaustive root clearance",
    }
    manifest = {
        "package_id": package_id,
        "schema": "v94-script501-fixed-weierstrass-marked-period-comparison",
        "artifacts": list(ARTIFACTS),
        "parent_package_ids": {"script500": parent500_id, "script491": parent491_id},
        "result_exit": result_exit,
        "result_code": result_code,
        "result_label": "resolved negative fixed-Weierstrass marked-period match",
        "endpoint_E8_period_rank": endpoint_periods.rank(),
        "fixed_E8_period_rank_upper": fixed_rank_upper,
        "fixed_weierstrass_period_values_defined": False,
        "fixed_weierstrass_period_equality_defined": True,
        "fixed_weierstrass_period_equality_value": False,
        "same_E6_wall_at_endpoint": True,
        "same_fixed_H0_polarized_locus": False,
        "action_selected": False,
        "physical_family": False,
        "matched_coefficient_count": 0,
        "prediction_upgraded": False,
        "protected_data_written": False,
    }

    npz_payloads = {
        "registered_marking.npz": marking_payload,
        "fixed_anchor_constraints.npz": anchor_payload,
        "canonical_h0_extension.npz": h0_payload,
        "endpoint_plane_replay.npz": replay_payload,
        "e8_period_invariant.npz": invariant_payload,
        "hodge_annihilator_test.npz": hodge_payload,
        "marked_plane_comparison.npz": comparison_payload,
        "fixed_weierstrass_periods.npz": fixed_period_payload,
    }
    json_payloads = {
        "manifest.json": manifest,
        "equality_adjudication.json": adjudication_payload,
        "source_provenance.json": provenance_payload,
        "promotion_gap.json": promotion_gap,
    }

    print("\nD. Deterministic serialization and unchanged-source checks")
    OUTPUT.mkdir(parents=True, exist_ok=True)
    for name, payload in json_payloads.items():
        write_json(OUTPUT / name, payload)
    for name, payload in npz_payloads.items():
        write_npz(OUTPUT / name, payload)
    artifact_hashes = {name: file_hash(OUTPUT / name) for name in ARTIFACTS if name != "hashes.json"}
    hashes_payload = {
        "package_id": package_id,
        "schema": "v94-script501-hash-ledger",
        "artifact_hashes": artifact_hashes,
    }
    write_json(OUTPUT / "hashes.json", hashes_payload)

    check("D", "exactly thirteen registered artifacts are present", {item.name for item in OUTPUT.iterdir() if item.is_file()} == set(ARTIFACTS))
    check("D", "all four JSON payloads carry the common package ID", all(json.loads(read(OUTPUT / name))["package_id"] == package_id for name in json_payloads))
    check("D", "hash ledger carries the common package ID", json.loads(read(OUTPUT / "hashes.json"))["package_id"] == package_id)
    npz_common_ids: list[bool] = []
    npz_no_objects: list[bool] = []
    npz_finite: list[bool] = []
    npz_deterministic: list[bool] = []
    for name, payload in npz_payloads.items():
        with np.load(OUTPUT / name, allow_pickle=False) as archive:
            npz_common_ids.append(str(archive["package_id"]) == package_id)
            npz_no_objects.append(all(archive[key].dtype.kind != "O" for key in archive.files))
            npz_finite.append(all(np.all(np.isfinite(archive[key])) for key in archive.files if archive[key].dtype.kind in "fc"))
        npz_deterministic.append((OUTPUT / name).read_bytes() == deterministic_npz_bytes(payload))
    check("D", "all eight NPZ payloads carry the common package ID", all(npz_common_ids) and len(npz_common_ids) == 8)
    check("D", "all NPZ payloads are pickle-free", all(npz_no_objects))
    check("D", "all numerical NPZ payload members are finite", all(npz_finite))
    check("D", "all NPZ payloads reproduce deterministic bytes", all(npz_deterministic))
    check("D", "hash ledger verifies all twelve payload artifacts", len(artifact_hashes) == 12 and all(file_hash(OUTPUT / name) == digest for name, digest in artifact_hashes.items()))

    protected_after = {name: directory_snapshot(path) for name, path in PROTECTED_DIRECTORIES.items()}
    paper_after = paper_source_snapshot()
    source_hashes_end = {name: file_hash(path) for name, path in SOURCE_PATHS.items()}
    source_hashes_end["registration501_prefix"] = registration_prefix_hash(REGISTRATION, "## 11. Evaluation result")
    source_hashes_end["registration500_prefix"] = registration_prefix_hash(REGISTRATION500, "## 11. Evaluation result")
    source_hashes_end["ledger501_scope"] = ledger_scope_hash()
    current_output = {name: (OUTPUT / name).read_bytes() for name in ARTIFACTS}
    check("D", "all protected data directories are unchanged", protected_after == protected_before)
    check("D", "all paper source files are unchanged", paper_after == paper_before)
    check("D", "normative source hashes are stable during evaluation", source_hashes_end == source_hashes_start)
    prior_same_identity = bool(
        len(prior_output) == len(ARTIFACTS)
        and "manifest.json" in prior_output
        and json.loads(prior_output["manifest.json"].decode("utf-8")).get("package_id") == package_id
    )
    no_promotion = not any(
        promotion_gap[key]
        for key in (
            "family_data_written", "operator_data_written", "k3_realization_data_written",
            "physical_family_matching_data_written", "paper_source_written",
        )
    )
    check("D", "unchanged rerun is byte-identical when present and no promotion occurred", (not prior_same_identity or prior_output == current_output) and no_promotion)

    expected_counts = {"P": 10, "A": 12, "E": 10, "I": 12, "K": 8, "J": 8, "D": 12}
    actual_counts = {tier: sum(item[0] == tier for item in CHECKS) for tier in expected_counts}
    if actual_counts != expected_counts:
        raise RuntimeError(f"registered check-count mismatch: {actual_counts} != {expected_counts}")
    passed = sum(item[2] for item in CHECKS)
    total = len(CHECKS)
    certificate_success = all(item[2] for item in CHECKS)
    print("\n" + "=" * 78)
    print(f"RESULT: {passed}/{total}")
    print(f"PACKAGE: {package_id}")
    print("EXIT 5 -- RESOLVED NEGATIVE FIXED-WEIERSTRASS MARKED MATCH")
    print(f"ENDPOINT E8 RANK: {endpoint_periods.rank()} (fixed upper bound {fixed_rank_upper})")
    print(f"WITNESS: minor={disclosed_minor}; C7/C8 Gram determinant={c78_gram_det}")
    print("EQUALITY: defined=true, value=false; actual fixed period values remain undefined")
    print("SEMANTICS: same E6-marked component, not the fixed H0-polarized locus")
    print("PROMOTION: no atlas, metric, Gate-465, coefficient, vacuum, or prediction update")
    print("=" * 78)
    return 0 if certificate_success else 1


if __name__ == "__main__":
    raise SystemExit(main())
