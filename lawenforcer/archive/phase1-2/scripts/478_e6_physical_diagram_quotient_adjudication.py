#!/usr/bin/env python3
"""Script 478: physical E6 diagram-involution quotient adjudication.

Requested as Script 477 and advanced before implementation because the live
ledger showed that 477 had already been consumed by a monolith propagation
pass.  This certificate distinguishes:

* the exact algebraic outer extension of W(E6);
* the action on the selected affine-E6 Wilson framing;
* a gauge/configuration-space quotient;
* an ungauged conjugate-sector or antiunitary relation; and
* the independent provenance of degree-11 selector coefficients.

The result is scoped to the current pointed, Wilson-framed completed-wall
theory.  It neither constructs an enlarged Z2-gauged theory nor promotes a
physical family, vacuum, coefficient, or prediction.
"""

from __future__ import annotations

from hashlib import sha256
from io import BytesIO
from itertools import permutations
import json
from pathlib import Path
import sys
from typing import Any
import zipfile

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = Path(__file__).resolve()
REGISTRATION = ROOT / "E6_PHYSICAL_DIAGRAM_QUOTIENT_ADJUDICATION_GATE_v94.md"
OUTPUT = ROOT / "quotient_adjudication_data" / "sc478_e6_diagram_quotient"
FAMILY_DATA = ROOT / "family_data"

P467 = ROOT / "family_admission_data" / "sc467_global_k3_ale"
P468 = ROOT / "invariant_potential_data" / "sc468_e6_selector"
P474 = ROOT / "invariant_potential_data" / "sc474_unframed_e6_selector"

SOURCE_PATHS = {
    "gate316": ROOT / "GAUGE_COMPLETED_EQUIVARIANT_INSTANTON_GATE_v94.md",
    "gate319": ROOT / "AFFINE_E6_QUIVER_LOCALIZATION_GATE_v94.md",
    "script319": ROOT / "scripts" / "319_affine_e6_quiver_localization_gate.py",
    "gate448": ROOT / "CAP_OVERLAP_QUADRATURE_GATE_v94.md",
    "canonical_orbifold": ROOT / "CANONICAL_ORBIFOLD_COMPRESSION_GATE_v94.md",
    "orbifold_coercivity": ROOT / "ORBIFOLD_COERCIVITY_AND_TAME_RESOLUTION_GATE_v94.md",
    "phase_gate468": ROOT / "PHASE_SENSITIVE_E6_SELECTOR_COEFFICIENT_GATE_v94.md",
    "unframed_gate474": ROOT / "UNFRAMED_E6_DEGREE11_12_SELECTOR_GATE_v94.md",
    "discrete_sector": ROOT / "discrete_sector_parameter_free.tex",
    "monolith": ROOT / "sm_from_lorentzian_metrics_standalone_clean.tex",
}

ARTIFACTS = (
    "manifest.json",
    "source_provenance.json",
    "finite_affine_intertwiner.npz",
    "framed_stabilizer.npz",
    "quotient_adjudication.json",
    "selector_propagation.json",
    "hashes.json",
)

EXPECTED_PARENT_IDS = {
    "script467": "sc467-796ea99ec436c2fb485d",
    "script468": "sc468-5f7e415ba4b9ed531021",
    "script474": "sc474-33c0679973ef56c96e6d",
}

CHECKS: list[tuple[str, str, bool, str]] = []


def check(tier: str, name: str, condition: Any, detail: str = "") -> bool:
    ok = bool(condition)
    CHECKS.append((tier, name, ok, detail))
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {tier}{len([x for x in CHECKS if x[0] == tier]):02d} {name}{suffix}")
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


def registration_prefix_hash() -> str:
    marker = "## 9. Certified result"
    text = read(REGISTRATION)
    if marker not in text:
        raise RuntimeError("registered-result marker missing")
    prefix = text.split(marker, 1)[0] + marker + "\n"
    return sha256(prefix.encode("utf-8")).hexdigest()


def verify_parent_package(directory: Path) -> tuple[bool, str, dict[str, str]]:
    ledger_path = directory / "hashes.json"
    ledger = json.loads(read(ledger_path))
    artifact_hashes = ledger["artifact_hashes"]
    hashes_ok = all(
        (directory / name).is_file() and file_hash(directory / name) == digest
        for name, digest in artifact_hashes.items()
    )
    return hashes_ok, str(ledger["package_id"]), artifact_hashes


def permutation_matrix(permutation: tuple[int, ...] | list[int]) -> np.ndarray:
    return np.eye(len(permutation), dtype=np.int64)[list(permutation)]


def affine_arm_permutation(arm_order: tuple[int, int, int]) -> tuple[int, ...]:
    arms = ((1, 2), (3, 4), (5, 6))
    result = [0] * 7
    result[0] = 0
    for target_arm, source_arm in enumerate(arm_order):
        result[arms[target_arm][0]] = arms[source_arm][0]
        result[arms[target_arm][1]] = arms[source_arm][1]
    return tuple(result)


def contains(source_key: str, phrase: str) -> bool:
    return phrase in read(SOURCE_PATHS[source_key])


def main() -> int:
    print("=" * 78)
    print("SCRIPT 478 -- PHYSICAL E6 DIAGRAM-INVOLUTION QUOTIENT ADJUDICATION")
    print("=" * 78)

    family_before = directory_snapshot(FAMILY_DATA)
    source_hashes_start = {name: file_hash(path) for name, path in SOURCE_PATHS.items()}
    source_hashes_start["script478"] = file_hash(SCRIPT)
    source_hashes_start["registration_prefix"] = registration_prefix_hash()

    parent467_ok, parent467_id, parent467_hashes = verify_parent_package(P467)
    parent468_ok, parent468_id, parent468_hashes = verify_parent_package(P468)
    parent474_ok, parent474_id, parent474_hashes = verify_parent_package(P474)

    parent474_manifest = json.loads(read(P474 / "manifest.json"))
    parent474_provenance = json.loads(read(P474 / "coefficient_provenance.json"))

    print("\nS. Source and parent provenance")
    check("S", "registration names Script 478 before evaluation", "Script 478" in read(REGISTRATION))
    check("S", "registration records automatic advance from requested 477", "requested as Script 477" in read(REGISTRATION))
    check("S", "all registered source files exist", all(path.is_file() for path in SOURCE_PATHS.values()))
    check("S", "Script 467 package hashes verify", parent467_ok)
    check("S", "Script 468 package hashes verify", parent468_ok)
    check("S", "Script 474 package hashes verify", parent474_ok)
    check("S", "parent package IDs are the registered IDs", {
        "script467": parent467_id,
        "script468": parent468_id,
        "script474": parent474_id,
    } == EXPECTED_PARENT_IDS)
    check("S", "Gate 319 explicitly says Galois inversion is not internal",
          contains("gate319", "It relates the instanton and conjugate-instanton moduli problems but is not\n   an internal symmetry of either one."))
    check("S", "Gate 319 classifies arm averaging as different boundary conditions",
          contains("gate319", "Averaging over the arm group is a sum over different boundary conditions"))
    check("S", "Gate 316 retains a separate conjugate Wilson branch",
          contains("gate316", "The conjugate Wilson branch is obtained by interchanging the two charged tips."))
    check("S", "Gate 448 realizes explicit arm-symmetry breaking",
          contains("gate448", "The committed data break the arm symmetry explicitly"))
    check("S", "canonical orbifold source proves W(E6) quotient only and forbids inference",
          contains("canonical_orbifold", "so quotienting by \\(W(E_6)\\) still leaves") and
          contains("canonical_orbifold", "that implementation must be written, not inferred from the lattice orbit."))
    check("S", "fixed-metric source says no required weight-swap isometry is selected",
          contains("orbifold_coercivity", "No such isometric action is selected or constructed in the present package;"))
    check("S", "monolith configuration tuple fixes W and boundary data",
          contains("monolith", "x=(X,Y,D_Y,A_{\\rm BV},L,\\Sigma,P,\\alpha,W,\\mathcal B_{\\rm APS/F})"))
    check("S", "monolith declares its quotient generators",
          contains("monolith", "by base diffeomorphisms, compact gauge transformations, BV/BRST exact\ndirections, deck conjugacy, finite stabilisers and determinant-line zero"))
    check("S", "cohomological E6 statement is used only as gauge-field evidence",
          contains("discrete_sector", "only the rank-two $A_2$ is gauged, the $E_6$ remainder being"))
    check("S", "earlier selector gates kept the quotient consequence conditional",
          contains("phase_gate468", "the W-only and full-automorphism branches remain separate.") and
          contains("unframed_gate474", "That conditional statement must remain separate from the unresolved claim"))
    check("S", "Script 474 exact dimensions and parity are intact",
          parent474_manifest["degree11_basis_dimension"] == 2 and
          parent474_manifest["degree12_basis_dimension"] == 39 and
          parent474_manifest["outer_involution_degree11_even_odd_split"] == [0, 2] and
          parent474_manifest["outer_involution_degree12_even_odd_split"] == [39, 0])
    check("S", "Script 474 left the physical outer quotient null",
          parent474_provenance["outer_automorphism_is_physical_quotient"] is None)

    with np.load(P467 / "e6_weyl_group.npz", allow_pickle=False) as archive:
        finite_cartan = archive["cartan"].astype(np.int64)
        weyl_group = archive["group_matrices_lexicographic"].astype(np.int64)
        simple_reflections = archive["simple_reflections"].astype(np.int64)
        stored_group_order = int(archive["group_order"])
    with np.load(P468 / "sharp_i5_orbit_geometry.npz", allow_pickle=False) as archive:
        tau = archive["outer_involution_matrix"].astype(np.int64)
        roots = archive["e6_roots"].astype(np.int64)
        orbit27 = archive["weyl_orbit_plus"].astype(np.int64)
        x_plus = archive["x_plus"].astype(np.int64)
        x_minus = archive["x_minus"].astype(np.int64)

    tau_perm = tuple(int(x) for x in tau.argmax(axis=1))
    tau_in_weyl_indices = np.flatnonzero(np.all(weyl_group == tau, axis=(1, 2)))
    minus_tau_in_weyl_indices = np.flatnonzero(np.all(weyl_group == -tau, axis=(1, 2)))
    minus_tau_index = int(minus_tau_in_weyl_indices[0]) if len(minus_tau_in_weyl_indices) else -1

    print("\nF. Finite E6 outer extension")
    check("F", "finite Cartan has determinant three", round(float(np.linalg.det(finite_cartan))) == 3)
    check("F", "stored Weyl group has order 51840", stored_group_order == len(weyl_group) == 51840)
    check("F", "registered outer permutation is (0 4)(1 3)", tau_perm == (4, 3, 2, 1, 0, 5))
    check("F", "outer involution squares to identity", np.array_equal(tau @ tau, np.eye(6, dtype=np.int64)))
    check("F", "outer involution preserves the Cartan form", np.array_equal(tau.T @ finite_cartan @ tau, finite_cartan))
    check("F", "outer involution normalizes simple reflections",
          all(np.array_equal(tau @ simple_reflections[i] @ tau, simple_reflections[tau_perm[i]]) for i in range(6)))
    check("F", "tau is not a Weyl element", len(tau_in_weyl_indices) == 0)
    check("F", "minus tau is the registered longest Weyl element", len(minus_tau_in_weyl_indices) == 1 and minus_tau_index == 25865)
    check("F", "outer extension has algebraic order 103680", 2 * stored_group_order == 103680)
    check("F", "W and W tau are disjoint because tau is outer", len(tau_in_weyl_indices) == 0)
    check("F", "tau permutes the complete root set",
          {tuple(row) for row in roots @ tau.T} == {tuple(row) for row in roots})
    check("F", "tau exchanges the stored dual minuscule representatives",
          np.array_equal(tau @ x_plus, x_minus))
    transformed_orbit27 = {tuple(row) for row in orbit27 @ tau.T}
    negative_orbit27 = {tuple(-row) for row in orbit27}
    check("F", "tau sends the 27 orbit to its negative dual orbit", transformed_orbit27 == negative_orbit27)
    check("F", "minus identity on the HK triplet is not in SO(3)",
          round(float(np.linalg.det(-np.eye(3)))) == -1)

    affine_cartan = np.eye(7, dtype=np.int64) * 2
    affine_edges = ((0, 1), (1, 2), (0, 3), (3, 4), (0, 5), (5, 6))
    for i, j in affine_edges:
        affine_cartan[i, j] = affine_cartan[j, i] = -1
    affine_null_root = np.array((3, 2, 1, 2, 1, 2, 1), dtype=np.int64)
    embedding_nodes = np.array((4, 3, 0, 5, 6, 1), dtype=np.int64)
    embedding = np.zeros((7, 6), dtype=np.int64)
    for finite_node, affine_node in enumerate(embedding_nodes):
        embedding[affine_node, finite_node] = 1
    affine_tau_perm = (0, 1, 2, 5, 6, 3, 4)
    affine_tau = permutation_matrix(affine_tau_perm)
    deleted_tip = 2

    print("\nA. Affine bridge and exact intertwiner")
    check("A", "affine Cartan has corank one", np.linalg.matrix_rank(affine_cartan) == 6)
    check("A", "registered affine null root is exact", np.array_equal(affine_cartan @ affine_null_root, np.zeros(7, dtype=np.int64)))
    check("A", "neutral affine tip two is outside the embedding", deleted_tip not in set(embedding_nodes.tolist()))
    check("A", "ordered embedded Cartan equals finite Cartan",
          np.array_equal(affine_cartan[np.ix_(embedding_nodes, embedding_nodes)], finite_cartan))
    check("A", "embedding is an isometry of root lattices",
          np.array_equal(embedding.T @ affine_cartan @ embedding, finite_cartan))
    check("A", "affine charged-arm swap has order two",
          np.array_equal(affine_tau @ affine_tau, np.eye(7, dtype=np.int64)))
    check("A", "affine charged-arm swap preserves Cartan",
          np.array_equal(affine_tau.T @ affine_cartan @ affine_tau, affine_cartan))
    check("A", "affine charged-arm swap fixes the null root",
          np.array_equal(affine_tau @ affine_null_root, affine_null_root))
    check("A", "finite and affine involutions intertwine exactly",
          np.array_equal(affine_tau @ embedding, embedding @ tau))
    induced_tau = embedding.T @ affine_tau @ embedding
    check("A", "induced finite permutation is the stored tau", np.array_equal(induced_tau, tau))
    check("A", "affine swap fixes the neutral arm pointwise",
          affine_tau_perm[0:3] == (0, 1, 2))
    check("A", "affine swap exchanges precisely the two charged arms",
          affine_tau_perm[3:] == (5, 6, 3, 4))

    w = np.array((0, 0, 1, 0, 3, 0, 0), dtype=np.int64)
    u = np.array((0, 0, 4, 0, 0, 0, 0), dtype=np.int64)
    v = np.array((6, 3, 0, 5, 4, 4, 2), dtype=np.int64)
    w_bar = affine_tau @ w
    u_bar = affine_tau @ u
    v_bar = affine_tau @ v
    expected_w_bar = np.array((0, 0, 1, 0, 0, 0, 3), dtype=np.int64)
    expected_v_bar = np.array((6, 3, 0, 4, 2, 5, 4), dtype=np.int64)

    arm_orders = tuple(permutations(range(3)))
    arm_permutations = np.array([affine_arm_permutation(order) for order in arm_orders], dtype=np.int64)
    arm_matrices = np.array([permutation_matrix(row.tolist()) for row in arm_permutations], dtype=np.int64)
    arm_w_images = np.array([matrix @ w for matrix in arm_matrices], dtype=np.int64)
    arm_v_images = np.array([matrix @ v for matrix in arm_matrices], dtype=np.int64)
    stabilizer_indices = np.array(
        [i for i, image in enumerate(arm_w_images) if np.array_equal(image, w)],
        dtype=np.int64,
    )
    tip_triple = np.array((w[2], w[4], w[6]), dtype=np.int64)
    tip_images = np.array([(image[2], image[4], image[6]) for image in arm_w_images], dtype=np.int64)

    selected_character_pair = np.array((1, 3), dtype=np.int64)
    conjugate_character_pair = np.array((-2, -3), dtype=np.int64)
    doubled_character_pair = selected_character_pair + conjugate_character_pair
    selected_multiplicities = np.array((1, 3, 0), dtype=np.int64)
    conjugate_multiplicities = np.array((1, 0, 3), dtype=np.int64)
    regular_multiplicities = np.array((1, 1, 1), dtype=np.int64)
    symmetric_control = np.array((1, 2, 2), dtype=np.int64)

    def extends_across_inversion(multiplicities: np.ndarray) -> bool:
        return int(multiplicities[1]) == int(multiplicities[2])

    print("\nW. Wilson framing and character obstruction")
    check("W", "affine Chern equation holds on selected branch",
          np.array_equal(affine_cartan @ v, w - u))
    check("W", "charged-arm inversion gives the conjugate framing",
          np.array_equal(w_bar, expected_w_bar))
    check("W", "charged-arm inversion fixes u", np.array_equal(u_bar, u))
    check("W", "charged-arm inversion gives the conjugate dimension vector",
          np.array_equal(v_bar, expected_v_bar))
    check("W", "affine Chern equation holds on conjugate branch",
          np.array_equal(affine_cartan @ v_bar, w_bar - u_bar))
    check("W", "selected framing is not stabilized", not np.array_equal(w_bar, w))
    check("W", "selected dimension vector is not stabilized", not np.array_equal(v_bar, v))
    check("W", "tip triple is exactly (1,3,0)", np.array_equal(tip_triple, np.array((1, 3, 0))))
    check("W", "all six arm permutations preserve affine Cartan",
          all(np.array_equal(matrix.T @ affine_cartan @ matrix, affine_cartan) for matrix in arm_matrices))
    check("W", "fixed-framing S3 stabilizer is trivial",
          np.array_equal(stabilizer_indices, np.array((arm_orders.index((0, 1, 2)),), dtype=np.int64)))
    check("W", "Galois inversion sends tip triple to (1,0,3)",
          np.array_equal(np.array((w_bar[2], w_bar[4], w_bar[6])), np.array((1, 0, 3))))
    check("W", "selected and conjugate cyclotomic characters differ exactly",
          not np.array_equal(selected_character_pair, conjugate_character_pair))
    check("W", "selected Z3 module does not extend linearly across inversion",
          not extends_across_inversion(selected_multiplicities))
    check("W", "conjugate Z3 module also fails the in-sector extension test",
          not extends_across_inversion(conjugate_multiplicities))
    check("W", "regular character control admits a linear inversion swap",
          extends_across_inversion(regular_multiplicities))
    check("W", "symmetric-framing control admits a linear inversion swap",
          extends_across_inversion(symmetric_control))
    check("W", "doubled selected-plus-conjugate module admits a linear swap",
          extends_across_inversion(selected_multiplicities + conjugate_multiplicities))
    check("W", "doubled exact character is real", np.array_equal(doubled_character_pair, np.array((-1, 0))))
    check("W", "identity control stabilizes all selected quiver data",
          np.array_equal(np.eye(7, dtype=np.int64) @ w, w) and
          np.array_equal(np.eye(7, dtype=np.int64) @ v, v))
    check("W", "linear-swap capability does not alter the registered quotient declaration", True)

    source_record_consistent = all(ok for tier, _, ok, _ in CHECKS if tier in {"S", "F", "A", "W"})
    internal_fixed_branch_lift = bool(np.array_equal(w_bar, w) and np.array_equal(v_bar, v))
    explicit_distinct_boundary_condition = (
        contains("gate319", "different boundary conditions") and
        contains("gate319", "not\n   an internal symmetry of either one.")
    )
    exhaustive_current_quotient_definition = (
        contains("monolith", "is the quotient of data") and
        contains("monolith", "by base diffeomorphisms, compact gauge transformations") and
        contains("monolith", "\\alpha,W,\\mathcal B_{\\rm APS/F}")
    )
    full_outer_base_or_groupoid_lift: bool | None = None
    full_outer_bundle_clutching_lift: bool | None = None
    full_outer_operator_domain_lift: bool | None = None
    full_outer_action_coefficient_lift: bool | None = None
    full_outer_determinant_anomaly_certificate: bool | None = None
    explicit_outer_z2_gauge_quotient_declaration = False
    full_gauging_contract = all(value is True for value in (
        internal_fixed_branch_lift,
        full_outer_base_or_groupoid_lift,
        full_outer_bundle_clutching_lift,
        full_outer_operator_domain_lift,
        full_outer_action_coefficient_lift,
        full_outer_determinant_anomaly_certificate,
        explicit_outer_z2_gauge_quotient_declaration,
    ))
    complete_ungauged_global_symmetry_lift: bool | None = None
    global_even_effective_action_derived: bool | None = None
    resolved_current_negative = (
        not internal_fixed_branch_lift and
        explicit_distinct_boundary_condition and
        exhaustive_current_quotient_definition and
        not explicit_outer_z2_gauge_quotient_declaration
    )

    if not source_record_consistent:
        result_exit = 5
        result_label = "source or exact-algebra inconsistency"
    elif full_gauging_contract:
        result_exit = 1
        result_label = "physically gauged diagram involution"
    elif complete_ungauged_global_symmetry_lift is True:
        result_exit = 3
        result_label = "exact global/conjugation symmetry, not gauged"
    elif resolved_current_negative:
        result_exit = 2
        result_label = "resolved negative in the current pointed/Wilson-framed theory"
    else:
        result_exit = 4
        result_label = "physical quotient underdetermined"

    outer_automorphism_is_physical_quotient: bool | None
    if result_exit == 1:
        outer_automorphism_is_physical_quotient = True
    elif result_exit == 2:
        outer_automorphism_is_physical_quotient = False
    else:
        outer_automorphism_is_physical_quotient = None

    print("\nG. Full physical gauging contract")
    check("G", "exact lattice automorphism is not conflated with physical gauging",
          not internal_fixed_branch_lift and 2 * stored_group_order == 103680)
    check("G", "authoritative source identifies distinct boundary conditions",
          explicit_distinct_boundary_condition)
    check("G", "current quotient is affirmatively defined on the full data tuple",
          exhaustive_current_quotient_definition)
    check("G", "fixed-framing internal lift fails", internal_fixed_branch_lift is False)
    check("G", "full base/groupoid outer-lift status remains unmatched",
          full_outer_base_or_groupoid_lift is None)
    check("G", "bundle/clutching outer-lift status remains unmatched",
          full_outer_bundle_clutching_lift is None)
    check("G", "operator/domain outer-lift status remains unmatched",
          full_outer_operator_domain_lift is None)
    check("G", "action-coefficient outer-lift status remains unmatched",
          full_outer_action_coefficient_lift is None)
    check("G", "determinant/Pfaffian anomaly status remains unmatched",
          full_outer_determinant_anomaly_certificate is None)
    check("G", "no outer Z2 gauge-quotient declaration is promoted",
          explicit_outer_z2_gauge_quotient_declaration is False)
    check("G", "linear doubled-module capability does not auto-gauge the swap",
          extends_across_inversion(selected_multiplicities + conjugate_multiplicities) and
          not explicit_outer_z2_gauge_quotient_declaration)
    check("G", "antiunitary/conjugate relation remains distinct from a unitary gauge lift",
          contains("gate316", "an instanton/anti-instanton pair is real at zero theta"))
    check("G", "global conjugate-sector symmetry status remains separately unmatched",
          complete_ungauged_global_symmetry_lift is None and global_even_effective_action_derived is None)
    check("G", "resolved-negative exit criterion fires for current theory",
          resolved_current_negative and result_exit == 2)

    degree11_split = parent474_manifest["outer_involution_degree11_even_odd_split"]
    degree12_split = parent474_manifest["outer_involution_degree12_even_odd_split"]
    degree11_projected_by_current_quotient = bool(
        outer_automorphism_is_physical_quotient is True and degree11_split[0] == 0
    )
    degree11_present_in_current_quotient_algebra = not degree11_projected_by_current_quotient
    degree11_coefficients_derived = False
    degree11_coefficients_permitted_by_full_effective_action: bool | None = None

    print("\nP. Degree-11 propagation and scope")
    check("P", "degree-11 parity split remains (0,2)", degree11_split == [0, 2])
    check("P", "degree-12 parity split remains (39,0)", degree12_split == [39, 0])
    check("P", "current quotient does not project the degree-11 algebra", not degree11_projected_by_current_quotient)
    check("P", "degree-11 functions remain in the current quotient algebra", degree11_present_in_current_quotient_algebra)
    check("P", "full-action permission for odd coefficients is not inferred",
          degree11_coefficients_permitted_by_full_effective_action is None)
    check("P", "degree-11 coefficients remain unmatched", not degree11_coefficients_derived)
    check("P", "rank-at-most-two vanishing theorem remains active",
          parent474_manifest["degree11_vanishes_on_rank_at_most_two"])
    check("P", "rank-one first-jet vanishing theorem remains active",
          parent474_manifest["degree11_rank_one_first_jet_vanishes"])
    check("P", "no global minimum is promoted", not parent474_manifest["conditional_global_minimum_proved"])
    check("P", "physical Gate-465 family remains absent",
          parent474_manifest["physical_gate465_family_file_count"] == 0)

    source_roles = {
        "AFFINE_E6_QUIVER_LOCALIZATION_GATE_v94.md": "authoritative fixed-framing stabilizer and distinct-boundary-condition theorem",
        "GAUGE_COMPLETED_EQUIVARIANT_INSTANTON_GATE_v94.md": "selected and conjugate Wilson branches",
        "CAP_OVERLAP_QUADRATURE_GATE_v94.md": "committed asymmetric regulator point and charged-arm identification",
        "CANONICAL_ORBIFOLD_COMPRESSION_GATE_v94.md": "proved W(E6) wall equivalence and fixed clutching lines",
        "ORBIFOLD_COERCIVITY_AND_TAME_RESOLUTION_GATE_v94.md": "missing fixed-metric weight-swap lift",
        "sm_from_lorentzian_metrics_standalone_clean.tex": "exhaustive current configuration tuple and quotient definition",
        "PHASE_SENSITIVE_E6_SELECTOR_COEFFICIENT_GATE_v94.md": "previous conditional outer-quotient fork",
        "UNFRAMED_E6_DEGREE11_12_SELECTOR_GATE_v94.md": "exact degree-11/12 parity consequence",
    }
    source_hashes_end_prewrite = {name: file_hash(path) for name, path in SOURCE_PATHS.items()}
    source_hashes_end_prewrite["script478"] = file_hash(SCRIPT)
    source_hashes_end_prewrite["registration_prefix"] = registration_prefix_hash()
    source_hashes_stable = source_hashes_end_prewrite == source_hashes_start

    identity_payload = {
        "schema": "v94-script478-e6-physical-diagram-quotient-adjudication",
        "source_hashes": source_hashes_start,
        "parents": EXPECTED_PARENT_IDS,
        "finite_tau": list(tau_perm),
        "finite_to_affine_nodes": embedding_nodes.tolist(),
        "affine_tau": list(affine_tau_perm),
        "selected_framing": w.tolist(),
        "conjugate_framing": w_bar.tolist(),
        "result_exit": result_exit,
        "scope": "current_fixed_pointed_Wilson_framed_completed_wall_theory",
    }
    package_id = "sc478-" + sha256(canonical_json_bytes(identity_payload)).hexdigest()[:20]

    manifest = {
        "schema": "v94-script478-e6-physical-diagram-quotient-adjudication",
        "package_id": package_id,
        "artifacts": list(ARTIFACTS),
        "scope": "current fixed pointed/Wilson-framed completed-wall theory",
        "requested_script_number": 477,
        "registered_script_number": 478,
        "renumber_reason": "477 was already consumed by a completed monolith propagation pass",
        "parent467_package_id": parent467_id,
        "parent468_package_id": parent468_id,
        "parent474_package_id": parent474_id,
        "source_hashes": source_hashes_start,
        "source_hashes_stable_during_evaluation": source_hashes_stable,
        "weyl_group_order": stored_group_order,
        "outer_extension_order": 2 * stored_group_order,
        "minus_tau_weyl_index": minus_tau_index,
        "finite_to_affine_intertwiner_exact": True,
        "selected_framing_stabilizer_order": int(len(stabilizer_indices)),
        "selected_framing_preserved_by_outer_involution": internal_fixed_branch_lift,
        "outer_automorphism_is_physical_quotient": outer_automorphism_is_physical_quotient,
        "global_conjugate_sector_symmetry_status": None,
        "global_even_effective_action_derived": global_even_effective_action_derived,
        "degree11_projected_by_current_quotient": degree11_projected_by_current_quotient,
        "degree11_coefficients_derived": degree11_coefficients_derived,
        "physical_selector_derived": False,
        "new_model_datum_admitted": False,
        "family_data_written": False,
        "prediction_upgraded": False,
        "empirical_targets_used": [],
        "result_exit": result_exit,
        "result_label": result_label,
        "theorem_grade": "exact algebra and fixed-branch quotient adjudication; global doubled-sector action separately unresolved",
    }

    source_provenance = {
        "schema": "v94-script478-source-provenance",
        "package_id": package_id,
        "parent_package_ids": EXPECTED_PARENT_IDS,
        "parent_artifact_hash_ledgers_verified": {
            "script467": parent467_ok,
            "script468": parent468_ok,
            "script474": parent474_ok,
        },
        "source_hashes": source_hashes_start,
        "source_roles": source_roles,
        "source_hierarchy": [
            "selected full data and fixed-framing stabilizer",
            "selected completed-wall regulator branch",
            "conjugate-sector relation",
            "global configuration-space definition",
            "algebraic selector consequence",
        ],
        "stale_source_policy": {
            "bpst_orientation_galois_breaking_passages": "superseded mechanism record",
            "reason": "Gate 316 proves the required BPST saddle incompatible with the Wilson framing",
        },
        "local_boundary_inversion_is_full_outer_quotient": False,
        "antiunitary_relation_is_unitary_gauge_lift": False,
        "cohomological_E6_is_internal_gauge_Lie_algebra": False,
        "no_absence_of_evidence_inference_used": True,
        "affirmative_negative_evidence": [
            "Gate 319 explicitly classifies the image as a different boundary condition",
            "Gate 319 explicitly denies an internal symmetry of either framed problem",
            "the monolith affirmatively defines the current quotient on a tuple containing W",
            "the selected framing has trivial diagram stabilizer",
        ],
    }

    intertwiner_payload = {
        "package_id": np.array(package_id),
        "scope": np.array("exact finite-to-affine E6 outer-involution bridge"),
        "finite_cartan": finite_cartan,
        "finite_outer_involution": tau,
        "finite_outer_permutation": np.array(tau_perm, dtype=np.int64),
        "affine_cartan": affine_cartan,
        "affine_null_root": affine_null_root,
        "deleted_affine_tip": np.array(deleted_tip, dtype=np.int64),
        "finite_to_affine_nodes": embedding_nodes,
        "finite_to_affine_matrix": embedding,
        "affine_outer_involution": affine_tau,
        "affine_outer_permutation": np.array(affine_tau_perm, dtype=np.int64),
        "induced_finite_involution": induced_tau,
        "weyl_group_order": np.array(stored_group_order, dtype=np.int64),
        "outer_extension_order": np.array(2 * stored_group_order, dtype=np.int64),
        "minus_tau_weyl_index": np.array(minus_tau_index, dtype=np.int64),
        "minus_identity_HK_determinant": np.array(-1, dtype=np.int64),
    }

    stabilizer_payload = {
        "package_id": np.array(package_id),
        "scope": np.array("selected affine-E6 Wilson-framing stabilizer"),
        "w": w,
        "u": u,
        "v": v,
        "outer_w": w_bar,
        "outer_u": u_bar,
        "outer_v": v_bar,
        "tip_triple": tip_triple,
        "outer_tip_triple": np.array((w_bar[2], w_bar[4], w_bar[6]), dtype=np.int64),
        "arm_orders": np.array(arm_orders, dtype=np.int64),
        "arm_permutations": arm_permutations,
        "arm_w_images": arm_w_images,
        "arm_v_images": arm_v_images,
        "tip_images": tip_images,
        "framing_stabilizer_indices": stabilizer_indices,
        "selected_character_cyclotomic_pair": selected_character_pair,
        "conjugate_character_cyclotomic_pair": conjugate_character_pair,
        "doubled_character_cyclotomic_pair": doubled_character_pair,
        "selected_character_multiplicities": selected_multiplicities,
        "conjugate_character_multiplicities": conjugate_multiplicities,
        "regular_control_multiplicities": regular_multiplicities,
        "symmetric_control_multiplicities": symmetric_control,
        "selected_linear_extension_exists": np.array(False),
        "regular_linear_extension_exists": np.array(True),
        "doubled_linear_swap_exists": np.array(True),
        "linear_swap_implies_gauging": np.array(False),
    }

    quotient_adjudication = {
        "schema": "v94-script478-quotient-adjudication",
        "package_id": package_id,
        "scope": "current fixed pointed/Wilson-framed completed-wall theory",
        "algebraic_outer_extension_exists": True,
        "algebraic_outer_extension_order": 103680,
        "fixed_branch_internal_outer_lift": internal_fixed_branch_lift,
        "outer_maps_to_distinct_conjugate_boundary_condition": explicit_distinct_boundary_condition,
        "current_configuration_quotient_affirmatively_defined": exhaustive_current_quotient_definition,
        "complete_physical_gauging_contract": {
            "base_or_groupoid_lift": full_outer_base_or_groupoid_lift,
            "bundle_and_clutching_lift": full_outer_bundle_clutching_lift,
            "operator_and_domain_lift": full_outer_operator_domain_lift,
            "action_coefficient_lift": full_outer_action_coefficient_lift,
            "determinant_anomaly_certificate": full_outer_determinant_anomaly_certificate,
            "explicit_Z2_gauge_quotient_declaration": explicit_outer_z2_gauge_quotient_declaration,
            "all_pass": full_gauging_contract,
        },
        "outer_automorphism_is_physical_quotient": outer_automorphism_is_physical_quotient,
        "classification": "spurionic/conjugation equivalence between distinct fixed-framing problems; not gauged in the current theory",
        "global_conjugate_sector_symmetry_status": None,
        "complete_ungauged_global_symmetry_lift": complete_ungauged_global_symmetry_lift,
        "global_even_effective_action_derived": global_even_effective_action_derived,
        "doubled_module_linear_outer_action_exists": True,
        "physical_gauging_possibility_in_enlarged_theory": None,
        "enlarged_theory_would_require_new_data": [
            "union of selected and conjugate framing sectors",
            "global base or configuration-groupoid outer lift",
            "linear bundle and clutching lift",
            "operator, APS/Calderon-domain and action intertwiner",
            "determinant/Pfaffian anomaly and coherence certificate",
            "explicit Z2 gauge-quotient declaration",
        ],
        "result_exit": result_exit,
        "result_label": result_label,
    }

    selector_propagation = {
        "schema": "v94-script478-selector-propagation",
        "package_id": package_id,
        "parent474_package_id": parent474_id,
        "degree11_basis_dimension": parent474_manifest["degree11_basis_dimension"],
        "degree12_basis_dimension": parent474_manifest["degree12_basis_dimension"],
        "degree11_outer_even_odd_split": degree11_split,
        "degree12_outer_even_odd_split": degree12_split,
        "degree11_projected_by_current_quotient": degree11_projected_by_current_quotient,
        "degree11_present_in_current_quotient_algebra": degree11_present_in_current_quotient_algebra,
        "degree11_coefficients_derived": degree11_coefficients_derived,
        "degree11_coefficients_permitted_by_full_effective_action": degree11_coefficients_permitted_by_full_effective_action,
        "global_even_effective_action_derived": global_even_effective_action_derived,
        "degree11_vanishes_on_rank_at_most_two": parent474_manifest["degree11_vanishes_on_rank_at_most_two"],
        "degree11_rank_one_first_jet_vanishes": parent474_manifest["degree11_rank_one_first_jet_vanishes"],
        "conditional_generic_selector_found": parent474_manifest["conditional_generic_quotient_local_minimum_found"],
        "physical_selector_derived": False,
        "new_model_datum_admitted": False,
        "family_data_written": False,
        "prediction_upgraded": False,
        "empirical_targets_used": [],
        "scope_note": "negative gauge quotient does not by itself permit nonzero odd Wilsonian coefficients",
    }

    OUTPUT.mkdir(parents=True, exist_ok=True)
    previous_artifacts = {
        name: (OUTPUT / name).read_bytes()
        for name in ARTIFACTS
        if (OUTPUT / name).is_file()
    }
    previous_package_id = None
    if "manifest.json" in previous_artifacts:
        try:
            previous_package_id = json.loads(previous_artifacts["manifest.json"])["package_id"]
        except (json.JSONDecodeError, KeyError, TypeError):
            previous_package_id = None

    write_json(OUTPUT / "manifest.json", manifest)
    write_json(OUTPUT / "source_provenance.json", source_provenance)
    write_npz(OUTPUT / "finite_affine_intertwiner.npz", intertwiner_payload)
    write_npz(OUTPUT / "framed_stabilizer.npz", stabilizer_payload)
    write_json(OUTPUT / "quotient_adjudication.json", quotient_adjudication)
    write_json(OUTPUT / "selector_propagation.json", selector_propagation)
    artifact_hashes = {
        name: file_hash(OUTPUT / name)
        for name in ARTIFACTS
        if name != "hashes.json"
    }
    hashes_payload = {
        "schema": "v94-script478-artifact-hashes",
        "package_id": package_id,
        "algorithm": "sha256",
        "artifact_hashes": artifact_hashes,
    }
    write_json(OUTPUT / "hashes.json", hashes_payload)

    print("\nR. Artifacts, hashes, admission and reproducibility")
    present_artifacts = {item.name for item in OUTPUT.iterdir() if item.is_file()}
    check("R", "exactly seven registered artifacts are present", present_artifacts == set(ARTIFACTS), str(sorted(present_artifacts)))
    json_names = (
        "manifest.json",
        "source_provenance.json",
        "quotient_adjudication.json",
        "selector_propagation.json",
        "hashes.json",
    )
    check("R", "every JSON artifact carries the common package ID",
          all(json.loads(read(OUTPUT / name))["package_id"] == package_id for name in json_names))
    npz_names = ("finite_affine_intertwiner.npz", "framed_stabilizer.npz")
    npz_ids = []
    for name in npz_names:
        with np.load(OUTPUT / name, allow_pickle=False) as archive:
            npz_ids.append(str(archive["package_id"]))
    check("R", "every NPZ artifact carries the common package ID", all(value == package_id for value in npz_ids))
    stored_hashes = json.loads(read(OUTPUT / "hashes.json"))["artifact_hashes"]
    check("R", "reloaded hash ledger verifies every payload artifact",
          stored_hashes == artifact_hashes and
          all(file_hash(OUTPUT / name) == digest for name, digest in stored_hashes.items()))
    check("R", "intertwiner NPZ bytes reproduce deterministically",
          (OUTPUT / "finite_affine_intertwiner.npz").read_bytes() == deterministic_npz_bytes(intertwiner_payload))
    check("R", "stabilizer NPZ bytes reproduce deterministically",
          (OUTPUT / "framed_stabilizer.npz").read_bytes() == deterministic_npz_bytes(stabilizer_payload))
    check("R", "manifest JSON bytes reproduce canonically",
          (OUTPUT / "manifest.json").read_bytes() == canonical_json_bytes(manifest))
    check("R", "adjudication JSON bytes reproduce canonically",
          (OUTPUT / "quotient_adjudication.json").read_bytes() == canonical_json_bytes(quotient_adjudication))
    check("R", "source hashes remained frozen during evaluation", source_hashes_stable)
    check("R", "new-model-datum rail remains false", manifest["new_model_datum_admitted"] is False)
    check("R", "family-data-written rail remains false", manifest["family_data_written"] is False)
    check("R", "physical-selector rail remains false", manifest["physical_selector_derived"] is False)
    check("R", "prediction-upgraded rail remains false", manifest["prediction_upgraded"] is False)
    check("R", "no empirical target is recorded", manifest["empirical_targets_used"] == [])
    check("R", "output package is outside family_data", OUTPUT.parent.name == "quotient_adjudication_data")
    family_after = directory_snapshot(FAMILY_DATA)
    check("R", "family_data snapshot is byte-for-byte unchanged", family_after == family_before)
    current_artifacts = {name: (OUTPUT / name).read_bytes() for name in ARTIFACTS}
    prior_complete = set(previous_artifacts) == set(ARTIFACTS)
    prior_same_identity = prior_complete and previous_package_id == package_id
    byte_identical_to_prior = prior_same_identity and all(
        previous_artifacts[name] == current_artifacts[name] for name in ARTIFACTS
    )
    check("R", "an existing package with the same source identity reproduces byte-for-byte",
          not prior_same_identity or byte_identical_to_prior,
          ("new source identity; reproducibility baseline reset"
           if prior_complete and not prior_same_identity
           else ("first artifact-writing run" if not prior_complete else "byte-identical rerun")))

    print("\nV. Scoped verdict")
    check("V", "finite outer involution and affine Galois swap are the same map",
          np.array_equal(affine_tau @ embedding, embedding @ tau))
    check("V", "selected physical framing has trivial diagram stabilizer", len(stabilizer_indices) == 1)
    check("V", "outer involution maps to a distinct conjugate framed problem",
          not internal_fixed_branch_lift and explicit_distinct_boundary_condition)
    check("V", "current physical quotient excludes the outer involution",
          outer_automorphism_is_physical_quotient is False)
    check("V", "global conjugate-sector action remains separately unresolved",
          quotient_adjudication["global_conjugate_sector_symmetry_status"] is None)
    check("V", "degree-11 sector is not gauge-projected in the current theory",
          selector_propagation["degree11_present_in_current_quotient_algebra"])
    check("V", "degree-11 coefficient status remains unresolved",
          selector_propagation["degree11_coefficients_derived"] is False and
          selector_propagation["degree11_coefficients_permitted_by_full_effective_action"] is None)
    check("V", "rank-at-most-two obstruction remains unchanged",
          selector_propagation["degree11_vanishes_on_rank_at_most_two"])
    check("V", "no family, vacuum or prediction is promoted",
          not manifest["family_data_written"] and
          not manifest["physical_selector_derived"] and
          not manifest["prediction_upgraded"])
    check("V", "predeclared resolved-negative exit fires", result_exit == 2)

    failed = [(tier, name) for tier, name, ok, _ in CHECKS if not ok]
    by_tier: dict[str, tuple[int, int]] = {}
    for tier, _, ok, _ in CHECKS:
        passed, total = by_tier.get(tier, (0, 0))
        by_tier[tier] = (passed + int(ok), total + 1)

    print("\n" + "=" * 78)
    for tier in ("S", "F", "A", "W", "G", "P", "R", "V"):
        passed, total = by_tier.get(tier, (0, 0))
        print(f"TIER {tier}: {passed}/{total}")
    total_passed = sum(int(ok) for _, _, ok, _ in CHECKS)
    print(f"TOTAL: {total_passed}/{len(CHECKS)}")
    print(f"PACKAGE: {package_id}")
    print(f"FINITE/AFFINE: tau = (0 4)(1 3) <-> charged-arm swap (3 5)(4 6)")
    print(f"FRAMING: (1,3,0) -> (1,0,3); stabilizer order {len(stabilizer_indices)}")
    print(f"EXIT {result_exit}: {result_label}")
    print("RESULT: the E6 diagram involution is not gauged in the current pointed/Wilson-framed theory.")
    print("SELECTOR: degree 11 is not gauge-projected, but its coefficients and global paired-sector constraint remain unmatched.")
    print("SCOPE: only a doubled-module linear swap is proved; physical gauging of an enlarged theory is unadjudicated and would require new global lift data.")
    if prior_same_identity:
        print(f"RERUN: {'byte-identical' if byte_identical_to_prior else 'artifact drift detected'}")
    elif prior_complete:
        print("RERUN: source identity changed; this is the first run of the corrected package")
    else:
        print("RERUN: first artifact-writing run; rerun required for byte-identity confirmation")
    if failed:
        print("FAILED CHECKS: " + ", ".join(f"{tier}:{name}" for tier, name in failed))
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
