#!/usr/bin/env python3
"""Adversarial self-tests for the Gate-761A Card-A validator."""

from __future__ import annotations

import copy
import hashlib
import importlib.util
import json
from pathlib import Path
from typing import Any


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
VALIDATOR_PATH = HERE / "validate_gate761a_card.py"
SCHEMA_PATH = HERE / "GATE761A_MAXIMAL_GAUSSIAN_CARD.schema.json"
CARD_PATH = HERE / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
EVIDENCE_PATH = HERE / "GATE761A_FERMION_SCHUR_ALGEBRA_CHECK.py"


def load_validator():
    spec = importlib.util.spec_from_file_location("gate761a_validator", VALIDATOR_PATH)
    if spec is None or spec.loader is None:
        raise RuntimeError("cannot load Gate-761A validator")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


VALIDATOR = load_validator()


def validate(card: dict[str, Any], level: str = "structural") -> list[str]:
    schema = VALIDATOR.load_json(SCHEMA_PATH)
    errors = VALIDATOR.MiniSchemaValidator(schema).validate(card)
    if errors:
        return errors
    semantic = VALIDATOR.SemanticValidator(
        card=card,
        repo_root=ROOT,
        algebra_tolerance=1.0e-10,
        positive_margin=1.0e-12,
        level=level,
    )
    semantic_errors, _ = semantic.run()
    return semantic_errors


def evidence(record_id: str) -> dict[str, str]:
    return {
        "artifact": str(EVIDENCE_PATH.relative_to(ROOT)).replace("\\", "/"),
        "sha256": hashlib.sha256(EVIDENCE_PATH.read_bytes()).hexdigest(),
        "record_id": record_id,
    }


def require_error(
    baseline: dict[str, Any],
    label: str,
    mutate,
    expected_fragment: str,
    *,
    level: str = "structural",
) -> dict[str, Any]:
    candidate = copy.deepcopy(baseline)
    mutate(candidate)
    errors = validate(candidate, level=level)
    matched = any(expected_fragment in item for item in errors)
    if not matched:
        raise AssertionError(
            f"negative control {label!r} was not caught by {expected_fragment!r}: {errors}"
        )
    return {"label": label, "caught": True, "error_count": len(errors)}


def mark_pass(card: dict[str, Any], test_id: str) -> dict[str, Any]:
    record = card["validation"][test_id]
    record["status"] = "pass"
    record["evidence"] = evidence(test_id)
    return record


def main() -> None:
    baseline = VALIDATOR.load_json(CARD_PATH)
    baseline_errors = validate(baseline)
    if baseline_errors:
        raise AssertionError(f"baseline structural fixture failed: {baseline_errors}")

    controls = []
    controls.append(
        require_error(
            baseline,
            "non-Hermitian kinetic contact",
            lambda card: card["boundary_fermion_kinetics"]["junction"][
                "high_nonneutral"
            ]["ell"]["imag"][1].__setitem__(0, 0.7),
            "must be Hermitian",
        )
    )
    controls.append(
        require_error(
            baseline,
            "negative kinetic contact",
            lambda card: card["boundary_fermion_kinetics"]["junction"][
                "long_nonneutral"
            ]["e"]["real"][0].__setitem__(0, -1.0),
            "is not positive semidefinite",
        )
    )

    def loose_t2(card: dict[str, Any]) -> None:
        record = mark_pass(card, "T2_decoupling")
        record["max_relative_error"] = 1.0e-4
        record["theta_zero_sign_reproduced"] = True

    controls.append(
        require_error(
            baseline,
            "loose decoupling error",
            loose_t2,
            "pass requires 0 <= error <= 1.0e-10",
        )
    )

    def loose_t3(card: dict[str, Any]) -> None:
        record = mark_pass(card, "T3_analytic_anchors")
        record["max_dtn_relative_error"] = 1.0e-5
        record["max_root_relative_error"] = 1.0e-5

    controls.append(
        require_error(
            baseline,
            "loose analytic anchors",
            loose_t3,
            "pass requires 0 <= error <= 1.0e-10",
        )
    )

    def loose_t6(card: dict[str, Any]) -> None:
        record = mark_pass(card, "T6_ultraviolet_control")
        record["predicted_falloff"] = "exponential"
        record["cutoff_stability_error"] = 1.0e-3
        record["cutoff_stability_tolerance"] = 1.0
        record["cutoffs_times_L"] = [8.0, 12.0]

    controls.append(
        require_error(
            baseline,
            "self-selected loose UV tolerance",
            loose_t6,
            "declared tolerance <= 1.0e-07",
        )
    )

    def false_t8(card: dict[str, Any]) -> None:
        record = mark_pass(card, "T8_neutral_completeness")
        for key in (
            "high_high_nonzero_exercised",
            "long_long_nonzero_exercised",
            "relative_phase_exercised",
            "eta_branch_exercised",
        ):
            record[key] = True
        neutral = card["junction_masses"]["neutral_6x6"]
        for row in range(3):
            for column in range(3):
                neutral["real"][row][column] = 0.0
                neutral["imag"][row][column] = 0.0

    controls.append(
        require_error(
            baseline,
            "asserted T8 with zero high-high block",
            false_t8,
            "requires a nonzero high-high Majorana block",
        )
    )
    controls.append(
        require_error(
            baseline,
            "engine-pass outcome without engine tests",
            lambda card: card["outcome"].update(
                {"status": "engine_pass", "gate761_reentry_licensed": True}
            ),
            "engine_pass requires all eight engine tests to pass",
        )
    )
    controls.append(
        require_error(
            baseline,
            "Gate-762 licence escalation",
            lambda card: card["outcome"].__setitem__("gate762_licensed", True),
            "expected constant False",
        )
    )
    engine_ready_errors = validate(baseline, level="engine-ready")
    if len(engine_ready_errors) != 9:
        raise AssertionError(
            f"expected nine engine-ready blockers, found {len(engine_ready_errors)}: "
            f"{engine_ready_errors}"
        )

    payload = {
        "baseline_structural_valid": True,
        "negative_controls": controls,
        "negative_controls_passed": len(controls),
        "engine_ready_blocker_count": len(engine_ready_errors),
        "engine_ready_blockers": engine_ready_errors,
        "result": "PASS / VALIDATOR-FAILS-CLOSED-ON-REGISTERED-CONTROLS",
    }
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
