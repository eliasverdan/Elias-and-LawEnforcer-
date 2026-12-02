#!/usr/bin/env python3
"""Validate a Gate-761A maximal Gaussian Card-A JSON document.

The bundled JSON schema closes the serialized field/block manifest.  This
script additionally checks constraints JSON Schema cannot express directly:
matrix symmetry and Hermiticity, positive-semidefinite fermion contact forms,
ordered bulk spectra, exact raw-coordinate counts, regulator conditionals,
the eight preregistered engine tests, evidence hashes, and stop-rule logic.

It intentionally contains no physical benchmark, optimizer, likelihood or
default coefficient card.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import sys
from pathlib import Path
from typing import Any, Iterable


SCHEMA_NAME = "GATE761A_MAXIMAL_GAUSSIAN_CARD.schema.json"
SCHEMA_VERSION = "gate761a-maximal-gaussian-card-a/1.0"
ENGINE_TESTS = (
    "T1_manifest_closure",
    "T2_decoupling",
    "T3_analytic_anchors",
    "T4_basis_covariance",
    "T5_large_gauge",
    "T6_ultraviolet_control",
    "T7_domain_stability",
    "T8_neutral_completeness",
)
COUNT_SIGNATURE = {
    "bulk_gauge": 6,
    "tangential_gauge": 10,
    "normal_gauge": 30,
    "bulk_masses": 12,
    "boundary_fermion_kinetics": 180,
    "junction_masses": 132,
    "continuous_subtotal_before_lengths_cp_topology": 370,
    "lengths": 2,
}
COUNT_SIGNATURE_TEXT = (
    "bulk_gauge=6;tangential_gauge=10;normal_gauge=30;bulk_masses=12;"
    "boundary_fermion_kinetics=180;junction_masses=132"
)
T2_MAX_RELATIVE_ERROR = 1.0e-10
T3_MAX_DTN_RELATIVE_ERROR = 1.0e-10
T3_MAX_ROOT_RELATIVE_ERROR = 1.0e-9
T6_MAX_CUTOFF_STABILITY_TOLERANCE = 1.0e-7


def _reject_nonfinite(token: str) -> None:
    raise ValueError(f"non-finite JSON number {token!r} is forbidden")


def load_json(path: Path) -> Any:
    with path.open("r", encoding="utf-8") as handle:
        return json.load(handle, parse_constant=_reject_nonfinite)


def is_number(value: Any) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool)


def is_integer(value: Any) -> bool:
    return isinstance(value, int) and not isinstance(value, bool)


class MiniSchemaValidator:
    """Small Draft-2020-12 subset sufficient for the checked-in schema."""

    def __init__(self, root: dict[str, Any]):
        self.root = root

    def validate(self, value: Any) -> list[str]:
        errors: list[str] = []
        self._walk(value, self.root, "$", errors)
        return errors

    def _resolve(self, ref: str) -> dict[str, Any]:
        if not ref.startswith("#/"):
            raise ValueError(f"only local schema references are supported: {ref}")
        node: Any = self.root
        for token in ref[2:].split("/"):
            token = token.replace("~1", "/").replace("~0", "~")
            node = node[token]
        if not isinstance(node, dict):
            raise ValueError(f"schema reference does not resolve to an object: {ref}")
        return node

    @staticmethod
    def _type_ok(value: Any, kind: str) -> bool:
        return {
            "object": isinstance(value, dict),
            "array": isinstance(value, list),
            "string": isinstance(value, str),
            "number": is_number(value),
            "integer": is_integer(value),
            "boolean": isinstance(value, bool),
            "null": value is None,
        }.get(kind, False)

    def _walk(
        self,
        value: Any,
        schema: dict[str, Any] | bool,
        path: str,
        errors: list[str],
    ) -> None:
        if schema is False:
            errors.append(f"{path}: additional array items are forbidden")
            return
        if schema is True:
            return

        if "$ref" in schema:
            self._walk(value, self._resolve(schema["$ref"]), path, errors)

        for sub in schema.get("allOf", []):
            self._walk(value, sub, path, errors)

        if "oneOf" in schema:
            branch_errors: list[list[str]] = []
            matches = 0
            for branch in schema["oneOf"]:
                trial: list[str] = []
                self._walk(value, branch, path, trial)
                branch_errors.append(trial)
                if not trial:
                    matches += 1
            if matches != 1:
                details = "; ".join(" | ".join(x[:2]) for x in branch_errors)
                errors.append(f"{path}: expected exactly one oneOf branch, got {matches} ({details})")
                return

        if "const" in schema and value != schema["const"]:
            errors.append(f"{path}: expected constant {schema['const']!r}, got {value!r}")
        if "enum" in schema and value not in schema["enum"]:
            errors.append(f"{path}: value {value!r} is not in {schema['enum']!r}")

        declared_type = schema.get("type")
        if declared_type is not None:
            kinds = declared_type if isinstance(declared_type, list) else [declared_type]
            if not any(self._type_ok(value, kind) for kind in kinds):
                errors.append(f"{path}: expected type {kinds!r}, got {type(value).__name__}")
                return

        if isinstance(value, dict):
            required = schema.get("required", [])
            for key in required:
                if key not in value:
                    errors.append(f"{path}: missing required property {key!r}")
            properties = schema.get("properties", {})
            if schema.get("additionalProperties") is False:
                for key in value:
                    if key not in properties:
                        errors.append(f"{path}: unexpected property {key!r}")
            for key, child_schema in properties.items():
                if key in value:
                    self._walk(value[key], child_schema, f"{path}.{key}", errors)

        if isinstance(value, list):
            if "minItems" in schema and len(value) < schema["minItems"]:
                errors.append(f"{path}: has {len(value)} items; minimum is {schema['minItems']}")
            if "maxItems" in schema and len(value) > schema["maxItems"]:
                errors.append(f"{path}: has {len(value)} items; maximum is {schema['maxItems']}")
            if schema.get("uniqueItems"):
                fingerprints = [json.dumps(x, sort_keys=True) for x in value]
                if len(set(fingerprints)) != len(fingerprints):
                    errors.append(f"{path}: array entries must be unique")
            prefix = schema.get("prefixItems", [])
            for index, child_schema in enumerate(prefix):
                if index < len(value):
                    self._walk(value[index], child_schema, f"{path}[{index}]", errors)
            items = schema.get("items")
            if items is not None:
                start = len(prefix) if prefix else 0
                for index in range(start, len(value)):
                    self._walk(value[index], items, f"{path}[{index}]", errors)

        if isinstance(value, str):
            if "minLength" in schema and len(value) < schema["minLength"]:
                errors.append(f"{path}: string is shorter than {schema['minLength']}")
            if "pattern" in schema and re.search(schema["pattern"], value) is None:
                errors.append(f"{path}: does not match /{schema['pattern']}/")

        if is_number(value):
            if not math.isfinite(float(value)):
                errors.append(f"{path}: number is not finite")
            if "minimum" in schema and value < schema["minimum"]:
                errors.append(f"{path}: {value} is below minimum {schema['minimum']}")
            if "exclusiveMinimum" in schema and value <= schema["exclusiveMinimum"]:
                errors.append(f"{path}: {value} is not greater than {schema['exclusiveMinimum']}")
            if "maximum" in schema and value > schema["maximum"]:
                errors.append(f"{path}: {value} exceeds maximum {schema['maximum']}")
            if "exclusiveMaximum" in schema and value >= schema["exclusiveMaximum"]:
                errors.append(f"{path}: {value} is not below {schema['exclusiveMaximum']}")


class SemanticValidator:
    def __init__(
        self,
        card: dict[str, Any],
        repo_root: Path,
        algebra_tolerance: float,
        positive_margin: float,
        level: str,
    ):
        self.card = card
        self.repo_root = repo_root.resolve()
        self.tol = algebra_tolerance
        self.positive_margin = positive_margin
        self.level = level
        self.errors: list[str] = []
        self.warnings: list[str] = []

    def error(self, path: str, message: str) -> None:
        self.errors.append(f"{path}: {message}")

    def warning(self, path: str, message: str) -> None:
        self.warnings.append(f"{path}: {message}")

    @staticmethod
    def _complex_matrix(block: dict[str, Any]) -> list[list[complex]]:
        real = block["real"]
        imag = block["imag"]
        return [
            [complex(float(real[i][j]), float(imag[i][j])) for j in range(len(real[i]))]
            for i in range(len(real))
        ]

    @staticmethod
    def _scale(matrix: list[list[complex]]) -> float:
        return max(1.0, *(abs(value) for row in matrix for value in row))

    def _check_real_symmetric(self, matrix: list[list[float]], path: str) -> None:
        scale = max(1.0, *(abs(float(value)) for row in matrix for value in row))
        worst = max(
            abs(float(matrix[i][j]) - float(matrix[j][i]))
            for i in range(len(matrix))
            for j in range(len(matrix))
        )
        if worst > self.tol * scale:
            self.error(path, f"must be real symmetric; max transpose error {worst:.3e}")

    def _check_hermitian(self, block: dict[str, Any], path: str, positive: bool) -> None:
        matrix = self._complex_matrix(block)
        scale = self._scale(matrix)
        worst = max(
            abs(matrix[i][j] - matrix[j][i].conjugate())
            for i in range(len(matrix))
            for j in range(len(matrix))
        )
        if worst > self.tol * scale:
            self.error(path, f"must be Hermitian; max adjoint error {worst:.3e}")
            return
        if positive:
            self._check_positive_semidefinite(matrix, path)

    def _check_complex_symmetric(self, block: dict[str, Any], path: str) -> None:
        matrix = self._complex_matrix(block)
        scale = self._scale(matrix)
        worst = max(
            abs(matrix[i][j] - matrix[j][i])
            for i in range(len(matrix))
            for j in range(len(matrix))
        )
        if worst > self.tol * scale:
            self.error(path, f"must be complex symmetric; max transpose error {worst:.3e}")

    def _check_positive_semidefinite(self, matrix: list[list[complex]], path: str) -> None:
        """Semidefinite-aware complex Cholesky test.

        A zero contact matrix is an allowed decoupling limit.  Strict
        positivity of the full bulk-plus-boundary response belongs to T7.
        """
        n = len(matrix)
        lower = [[0j for _ in range(n)] for _ in range(n)]
        scale = self._scale(matrix)
        allowed_negative = self.positive_margin * scale
        for i in range(n):
            for j in range(i + 1):
                residual = matrix[i][j] - sum(
                    lower[i][k] * lower[j][k].conjugate() for k in range(j)
                )
                if i == j:
                    if abs(residual.imag) > self.tol * scale:
                        self.error(path, f"Cholesky pivot {i} has imaginary part {residual.imag:.3e}")
                        return
                    if residual.real < -allowed_negative:
                        self.error(
                            path,
                            f"is not positive semidefinite: pivot {i}={residual.real:.3e}",
                        )
                        return
                    lower[i][j] = math.sqrt(max(0.0, residual.real))
                else:
                    if abs(lower[j][j]) <= math.sqrt(allowed_negative):
                        if abs(residual) > self.tol * scale:
                            self.error(path, f"singular PSD pivot {j} has nonzero residual coupling {abs(residual):.3e}")
                            return
                        lower[i][j] = 0j
                    else:
                        lower[i][j] = residual / lower[j][j]

    def _check_bulk_fermions(self) -> None:
        expected = {
            "Psi_L": ("I_w", "(4,2,1)"),
            "Psi_R": ("I_w", "(4,1,2)"),
            "Q": ("I_H", "(3,4)_(1/6)"),
            "L_m": ("I_H", "(1,4)_(-1/2)"),
        }
        for name, (support, representation) in expected.items():
            block = self.card["bulk_fermions"][name]
            path = f"$.bulk_fermions.{name}"
            if block["support"] != support:
                self.error(path + ".support", f"must be {support!r}")
            if block["representation"] != representation:
                self.error(path + ".representation", f"must be {representation!r}")
            masses = block["mass_eigenvalues"]
            for i in range(2):
                if float(masses[i]) > float(masses[i + 1]) + self.tol:
                    self.error(path + ".mass_eigenvalues", "must be nondecreasing")
                    break

    def _fermion_kinetic_blocks(self) -> Iterable[tuple[str, dict[str, Any]]]:
        ledger = self.card["boundary_fermion_kinetics"]
        for name in ("Psi_L", "Psi_R"):
            yield f"$.boundary_fermion_kinetics.short_far.{name}", ledger["short_far"][name]
        for side in ("high_nonneutral", "long_nonneutral"):
            for name in ("q", "u", "d", "ell", "e"):
                yield f"$.boundary_fermion_kinetics.junction.{side}.{name}", ledger["junction"][side][name]
        yield "$.boundary_fermion_kinetics.junction.neutral_6x6", ledger["junction"]["neutral_6x6"]
        for name in ("Q_2_1", "Q_1_2", "L_m_2_1", "L_m_1_2"):
            yield f"$.boundary_fermion_kinetics.long_far.{name}", ledger["long_far"][name]

    def _check_matrices(self) -> None:
        junction = self.card["boundary_gauge"]["normal"]["junction"]
        self._check_real_symmetric(junction["octet_8_1_0"]["matrix"], "$.boundary_gauge.normal.junction.octet_8_1_0.matrix")
        self._check_real_symmetric(junction["weak_triplet_1_3_0"]["matrix"], "$.boundary_gauge.normal.junction.weak_triplet_1_3_0.matrix")
        self._check_real_symmetric(junction["neutral_singlet_1_1_0"]["matrix"], "$.boundary_gauge.normal.junction.neutral_singlet_1_1_0.matrix")
        self._check_hermitian(junction["charged_singlet_1_1_1"]["matrix"], "$.boundary_gauge.normal.junction.charged_singlet_1_1_1.matrix", positive=False)

        blocks = list(self._fermion_kinetic_blocks())
        if len(blocks) != 17:
            self.error("$.boundary_fermion_kinetics", f"expected 17 serialized matrices, found {len(blocks)}")
        for path, block in blocks:
            self._check_hermitian(block, path, positive=True)

        neutral_mass = self.card["junction_masses"]["neutral_6x6"]
        self._check_complex_symmetric(neutral_mass, "$.junction_masses.neutral_6x6")

    def _check_metadata(self) -> None:
        metadata = self.card["metadata"]
        role = metadata["card_role"]
        origin = metadata["coordinate_origin"]
        used = metadata["observables_used_to_select"]
        if role.startswith("synthetic_"):
            if origin != "synthetic":
                self.error("$.metadata.coordinate_origin", "a synthetic card role requires coordinate_origin='synthetic'")
            if used:
                self.error("$.metadata.observables_used_to_select", "synthetic validation/search cards may not be selected with observed data")
        if role == "matched_coordinate_evaluation" and origin != "matched":
            self.error("$.metadata.coordinate_origin", "matched_coordinate_evaluation requires coordinate_origin='matched'")

    def _check_boundary_realization(self) -> None:
        realization = self.card["regulator"]["boundary_realization"]
        mode = realization["mode"]
        contingent = ("thickness_over_L", "profile_id", "zero_thickness_limit_order")
        if mode == "closed_quadratic_form":
            for key in contingent:
                if realization[key] is not None:
                    self.error(f"$.regulator.boundary_realization.{key}", "must be null in closed_quadratic_form mode")
        elif mode == "smooth_thickness":
            thickness = realization["thickness_over_L"]
            if not is_number(thickness) or float(thickness) <= 0:
                self.error("$.regulator.boundary_realization.thickness_over_L", "must be positive in smooth_thickness mode")
            for key in ("profile_id", "zero_thickness_limit_order"):
                if not isinstance(realization[key], str) or not realization[key].strip():
                    self.error(f"$.regulator.boundary_realization.{key}", "must be a nonempty string in smooth_thickness mode")
        if self.level == "engine-ready" and not realization["normal_derivative_reduction_checked"]:
            self.error("$.regulator.boundary_realization.normal_derivative_reduction_checked", "must be true at engine-ready level")

    def _check_evidence(self, evidence: Any, path: str) -> None:
        if not isinstance(evidence, dict):
            self.error(path, "passing records require a non-null evidence object")
            return
        artifact = Path(evidence["artifact"])
        resolved = artifact if artifact.is_absolute() else self.repo_root / artifact
        try:
            resolved = resolved.resolve()
        except OSError as exc:
            self.error(path + ".artifact", f"cannot resolve artifact: {exc}")
            return
        try:
            resolved.relative_to(self.repo_root)
        except ValueError:
            self.error(path + ".artifact", "evidence must resolve inside the repository root")
            return
        if not resolved.is_file():
            self.error(path + ".artifact", f"evidence file does not exist: {resolved}")
            return
        digest = hashlib.sha256(resolved.read_bytes()).hexdigest()
        if digest != evidence["sha256"]:
            self.error(path + ".sha256", f"hash mismatch: card={evidence['sha256']}, actual={digest}")

    @staticmethod
    def _two_distinct_positive(values: Any, integers: bool = False) -> bool:
        if not isinstance(values, list) or len(values) != 2:
            return False
        if integers and not all(is_integer(x) for x in values):
            return False
        if not all(is_number(x) and float(x) > 0 for x in values):
            return False
        return float(values[0]) != float(values[1])

    def _check_validation(self) -> None:
        validation = self.card["validation"]
        if validation["T1_manifest_closure"]["count_signature"] != COUNT_SIGNATURE_TEXT:
            self.error("$.validation.T1_manifest_closure.count_signature", "count signature is not canonical")

        for test_id in ENGINE_TESTS:
            test = validation[test_id]
            if test["status"] == "pass":
                self._check_evidence(test["evidence"], f"$.validation.{test_id}.evidence")

        test = validation["T2_decoupling"]
        if test["status"] == "pass":
            error = test["max_relative_error"]
            if (
                not is_number(error)
                or float(error) < 0
                or float(error) > T2_MAX_RELATIVE_ERROR
            ):
                self.error(
                    "$.validation.T2_decoupling.max_relative_error",
                    f"pass requires 0 <= error <= {T2_MAX_RELATIVE_ERROR:.1e}",
                )
            if test["theta_zero_sign_reproduced"] is not True:
                self.error("$.validation.T2_decoupling.theta_zero_sign_reproduced", "pass requires true")

        test = validation["T3_analytic_anchors"]
        if test["status"] == "pass":
            limits = {
                "max_dtn_relative_error": T3_MAX_DTN_RELATIVE_ERROR,
                "max_root_relative_error": T3_MAX_ROOT_RELATIVE_ERROR,
            }
            for key, limit in limits.items():
                error = test[key]
                if (
                    not is_number(error)
                    or float(error) < 0
                    or float(error) > limit
                ):
                    self.error(
                        f"$.validation.T3_analytic_anchors.{key}",
                        f"pass requires 0 <= error <= {limit:.1e}",
                    )

        test = validation["T4_basis_covariance"]
        if test["status"] == "pass":
            error = test["max_relative_error"]
            if not is_number(error) or float(error) < 0 or float(error) > float(test["tolerance"]):
                self.error("$.validation.T4_basis_covariance.max_relative_error", "pass requires 0 <= error <= 1e-10")

        test = validation["T5_large_gauge"]
        if test["status"] == "pass":
            for key in ("even_error", "periodicity_error"):
                error = test[key]
                if not is_number(error) or float(error) < 0 or float(error) > float(test["tolerance"]):
                    self.error(f"$.validation.T5_large_gauge.{key}", "pass requires 0 <= error <= 1e-10")

        test = validation["T6_ultraviolet_control"]
        if test["status"] == "pass":
            if not isinstance(test["predicted_falloff"], str) or not test["predicted_falloff"].strip():
                self.error("$.validation.T6_ultraviolet_control.predicted_falloff", "pass requires a stated falloff")
            error = test["cutoff_stability_error"]
            tolerance = test["cutoff_stability_tolerance"]
            if (
                not is_number(error)
                or not is_number(tolerance)
                or float(error) < 0
                or float(tolerance) <= 0
                or float(tolerance) > T6_MAX_CUTOFF_STABILITY_TOLERANCE
                or float(error) > float(tolerance)
            ):
                self.error(
                    "$.validation.T6_ultraviolet_control",
                    "pass requires 0 <= cutoff error <= declared tolerance "
                    f"<= {T6_MAX_CUTOFF_STABILITY_TOLERANCE:.1e}",
                )
            if not self._two_distinct_positive(test["cutoffs_times_L"]):
                self.error("$.validation.T6_ultraviolet_control.cutoffs_times_L", "pass requires two distinct positive cutoffs")

        test = validation["T7_domain_stability"]
        if test["status"] == "pass":
            if not is_number(test["min_euclidean_kinetic_eigenvalue"]) or float(test["min_euclidean_kinetic_eigenvalue"]) <= 0:
                self.error("$.validation.T7_domain_stability.min_euclidean_kinetic_eigenvalue", "pass requires a positive margin")
            if test["contour_zero_free"] is not True:
                self.error("$.validation.T7_domain_stability.contour_zero_free", "pass requires true")
            if not is_number(test["first_unwanted_pole_times_L"]) or float(test["first_unwanted_pole_times_L"]) <= 0:
                self.error("$.validation.T7_domain_stability.first_unwanted_pole_times_L", "pass requires a positive pole gap")

        test = validation["T8_neutral_completeness"]
        if test["status"] == "pass":
            for key in ("high_high_nonzero_exercised", "long_long_nonzero_exercised", "relative_phase_exercised", "eta_branch_exercised"):
                if test[key] is not True:
                    self.error(f"$.validation.T8_neutral_completeness.{key}", "pass requires true")
            neutral = self._complex_matrix(self.card["junction_masses"]["neutral_6x6"])
            high_high_norm = max(abs(neutral[i][j]) for i in range(3) for j in range(3))
            long_long_norm = max(abs(neutral[i][j]) for i in range(3, 6) for j in range(3, 6))
            real_norm = max(abs(value.real) for row in neutral for value in row)
            imaginary_norm = max(abs(value.imag) for row in neutral for value in row)
            if high_high_norm <= self.tol:
                self.error(
                    "$.junction_masses.neutral_6x6",
                    "T8 pass requires a nonzero high-high Majorana block",
                )
            if long_long_norm <= self.tol:
                self.error(
                    "$.junction_masses.neutral_6x6",
                    "T8 pass requires a nonzero long-long Majorana block",
                )
            if real_norm <= self.tol or imaginary_norm <= self.tol:
                self.error(
                    "$.junction_masses.neutral_6x6",
                    "T8 pass requires the validation matrix to exercise both real and imaginary data",
                )

        if self.level == "engine-ready":
            for test_id in ENGINE_TESTS:
                if validation[test_id]["status"] != "pass":
                    self.error(f"$.validation.{test_id}.status", "engine-ready level requires pass")

    def _check_open_breaking(self) -> None:
        record = self.card["open_breaking"]
        if record["status"] != "pass":
            return
        self._check_evidence(record["evidence"], "$.open_breaking.evidence")
        if self.card["metadata"]["card_role"] != "synthetic_open_breaking_search":
            self.error("$.metadata.card_role", "an open-breaking pass requires synthetic_open_breaking_search")
        if record["observed_data_used"]:
            self.error("$.open_breaking.observed_data_used", "must be empty")
        if not isinstance(record["coordinate_norm_id"], str) or not record["coordinate_norm_id"].strip():
            self.error("$.open_breaking.coordinate_norm_id", "pass requires a named norm")
        positive_fields = ("radius", "higgs_curvature_margin", "kernel_margin", "pole_margin_times_L")
        for key in positive_fields:
            if not is_number(record[key]) or float(record[key]) <= 0:
                self.error(f"$.open_breaking.{key}", "pass requires a positive number")
        theta = record["theta_star"]
        if not is_number(theta) or not (0 < float(theta) < math.pi):
            self.error("$.open_breaking.theta_star", "pass requires 0 < theta_star < pi")
        if not self._two_distinct_positive(record["quadrature_resolutions"], integers=True):
            self.error("$.open_breaking.quadrature_resolutions", "pass requires two distinct positive integer resolutions")
        if not self._two_distinct_positive(record["cutoffs_times_L"]):
            self.error("$.open_breaking.cutoffs_times_L", "pass requires two distinct positive cutoffs")

    def _check_outcome(self) -> None:
        outcome = self.card["outcome"]
        status = outcome["status"]
        all_pass = all(self.card["validation"][test_id]["status"] == "pass" for test_id in ENGINE_TESTS)
        reentry = outcome["gate761_reentry_licensed"]

        if status in ("engine_pass", "open_breaking_witness"):
            if not all_pass:
                self.error("$.outcome.status", f"{status} requires all eight engine tests to pass")
            if reentry is not True:
                self.error("$.outcome.gate761_reentry_licensed", f"{status} requires true")
        elif status == "not_evaluable":
            if reentry is not False:
                self.error("$.outcome.gate761_reentry_licensed", "not_evaluable requires false")
        elif status == "structural_no_breaking":
            if reentry is not False:
                self.error("$.outcome.gate761_reentry_licensed", "structural_no_breaking does not license Gate-761 re-entry")
            self._check_evidence(outcome["proof_evidence"], "$.outcome.proof_evidence")

        if status == "open_breaking_witness" and self.card["open_breaking"]["status"] != "pass":
            self.error("$.open_breaking.status", "open_breaking_witness requires pass")
        if self.card["open_breaking"]["status"] == "pass" and status != "open_breaking_witness":
            self.error("$.outcome.status", "an open-breaking pass requires open_breaking_witness")
        if status == "engine_pass" and self.card["open_breaking"]["status"] == "pass":
            self.error("$.outcome.status", "use open_breaking_witness when the open-ball record passes")
        if outcome["gate762_licensed"] is not False:
            self.error("$.outcome.gate762_licensed", "Gate 761A can never license Gate 762")

    def run(self) -> tuple[list[str], list[str]]:
        self._check_metadata()
        self._check_bulk_fermions()
        self._check_matrices()
        self._check_boundary_realization()
        self._check_validation()
        self._check_open_breaking()
        self._check_outcome()
        return self.errors, self.warnings


def contract_payload() -> dict[str, Any]:
    return {
        "schema_version": SCHEMA_VERSION,
        "coordinate_counts": COUNT_SIGNATURE,
        "boundary_fermion_species_slots": 18,
        "boundary_fermion_serialized_matrices": 17,
        "neutral_kinetic": "Hermitian-positive-semidefinite-contact-6x6;strict-full-response-tested-by-T7",
        "neutral_mass": "complex-symmetric-6x6",
        "junction_normal_cross_edge_blocks": {
            "real_symmetric_2x2": ["octet_8_1_0", "weak_triplet_1_3_0"],
            "real_symmetric_4x4": ["neutral_singlet_1_1_0"],
            "Hermitian_2x2": ["charged_singlet_1_1_1"],
        },
        "engine_tests": list(ENGINE_TESTS),
        "fixed_engine_thresholds": {
            "T2_max_relative_error": T2_MAX_RELATIVE_ERROR,
            "T3_max_dtn_relative_error": T3_MAX_DTN_RELATIVE_ERROR,
            "T3_max_root_relative_error": T3_MAX_ROOT_RELATIVE_ERROR,
            "T6_max_cutoff_stability_tolerance": (
                T6_MAX_CUTOFF_STABILITY_TOLERANCE
            ),
        },
        "gate762_licensed": False,
    }


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("card", nargs="?", type=Path, help="Card-A JSON document")
    parser.add_argument(
        "--schema",
        type=Path,
        default=Path(__file__).with_name(SCHEMA_NAME),
        help="JSON schema path",
    )
    parser.add_argument(
        "--repo-root",
        type=Path,
        default=Path(__file__).resolve().parents[1],
        help="repository root used for evidence paths",
    )
    parser.add_argument("--level", choices=("structural", "engine-ready"), default="structural")
    parser.add_argument("--algebra-tolerance", type=float, default=1.0e-10)
    parser.add_argument("--positive-margin", type=float, default=1.0e-12)
    parser.add_argument("--json", action="store_true", dest="json_output")
    parser.add_argument("--print-contract", action="store_true")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    if args.algebra_tolerance <= 0 or args.positive_margin <= 0:
        print("tolerances must be positive", file=sys.stderr)
        return 2

    if args.print_contract:
        print(json.dumps(contract_payload(), indent=2, sort_keys=True))
        if args.card is None:
            return 0
    if args.card is None:
        print("a card path is required unless --print-contract is used", file=sys.stderr)
        return 2

    try:
        schema = load_json(args.schema)
        card = load_json(args.card)
    except (OSError, ValueError, json.JSONDecodeError) as exc:
        print(f"input error: {exc}", file=sys.stderr)
        return 2

    schema_errors = MiniSchemaValidator(schema).validate(card)
    semantic_errors: list[str] = []
    warnings: list[str] = []
    if not schema_errors:
        semantic_errors, warnings = SemanticValidator(
            card=card,
            repo_root=args.repo_root,
            algebra_tolerance=args.algebra_tolerance,
            positive_margin=args.positive_margin,
            level=args.level,
        ).run()

    errors = schema_errors + semantic_errors
    result = {
        "card": str(args.card),
        "schema": str(args.schema),
        "level": args.level,
        "valid": not errors,
        "errors": errors,
        "warnings": warnings,
        "coordinate_counts": COUNT_SIGNATURE,
    }
    if args.json_output:
        print(json.dumps(result, indent=2, sort_keys=True))
    else:
        verdict = "PASS" if not errors else "FAIL"
        print(f"{verdict} / GATE761A-CARD-{args.level.upper()}")
        print(
            "counts: bulk gauge 6; tangential gauge 10; normal gauge 30; "
            "bulk masses 12; boundary fermion kinetics 180; junction masses 132"
        )
        for warning in warnings:
            print(f"WARNING: {warning}")
        for error in errors:
            print(f"ERROR: {error}")
    return 0 if not errors else 1


if __name__ == "__main__":
    raise SystemExit(main())
