#!/usr/bin/env python3
"""Disproof pilot for descending selected projective Schur charts to u.

The reviewed 48 by 48 projective BFV/Forman characteristic is left frozen.
For the preregistered closest parent in each of residual strips 6--9, this
script fixes the deterministic midpoint complete-pivot order and tests its
46+2 and fallback 44+4 Schur residuals under theta reflection and a 2*pi
Wilson shift.  Only if those residuals are ordinary single-valued analytic
matrices in u=sin(theta/2)^2 would a q,u interval pilot be licensed.

No full atlas is run.  No coefficient or proof ceiling is changed.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import sys
from typing import Any

import numpy as np


AUDIT_DIR = Path(__file__).resolve().parent
REPO_ROOT = AUDIT_DIR.parent
LOCAL_DEPS = REPO_ROOT / "tmp" / "gate761a_interval_deps"
if LOCAL_DEPS.exists():
    sys.path.insert(0, str(LOCAL_DEPS))

import mpmath

PROJECTIVE_CERTIFICATE_PATH = (
    AUDIT_DIR / "GATE761B_NEUTRAL_PROJECTIVE_BFV_FORMAN_PILOT_CERTIFICATE.py"
)
PROJECTIVE_RESULT_PATH = (
    AUDIT_DIR / "GATE761B_NEUTRAL_PROJECTIVE_BFV_FORMAN_PILOT_RESULT.json"
)
OUTPUT_PATH = (
    AUDIT_DIR / "GATE761B_NEUTRAL_PROJECTIVE_SCHUR_U_DESCENT_OBSTRUCTION_RESULT.json"
)


def load_module(name: str, path: Path) -> Any:
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest().upper()


def load_json(path: Path) -> dict[str, Any]:
    with path.open("r", encoding="utf-8") as handle:
        return json.load(handle)


def finite_or_none(value: float) -> float | None:
    return float(value) if math.isfinite(value) else None


projective = load_module("gate761b_u_descent_projective", PROJECTIVE_CERTIFICATE_PATH)
core = projective.core
Ball = core.Ball
Box = core.Box


REFLECTION_MINUS = {
    3, 9, 10, 11, 15, 21, 22, 23,
    27, 33, 34, 35, 39, 45, 46, 47,
}
PERIOD_LEFT_MINUS = {42, 43, 44, 45, 46, 47}
PERIOD_RIGHT_MINUS = {30, 31, 32, 33, 34, 35}
TWO_PI_REFLECTION_LEFT_MINUS = {
    3, 9, 10, 11, 15, 21, 22, 23,
    27, 33, 34, 35, 39, 42, 43, 44,
}
TWO_PI_REFLECTION_RIGHT_MINUS = {
    3, 9, 10, 11, 15, 21, 22, 23,
    27, 30, 31, 32, 39, 45, 46, 47,
}


def sign_vector(minus: set[int]) -> np.ndarray:
    result = np.ones(48, dtype=float)
    result[list(sorted(minus))] = -1.0
    return result


TRANSITIONS = {
    "minus_theta": (sign_vector(REFLECTION_MINUS), sign_vector(REFLECTION_MINUS)),
    "theta_plus_2pi": (
        sign_vector(PERIOD_LEFT_MINUS),
        sign_vector(PERIOD_RIGHT_MINUS),
    ),
    "two_pi_minus_theta": (
        sign_vector(TWO_PI_REFLECTION_LEFT_MINUS),
        sign_vector(TWO_PI_REFLECTION_RIGHT_MINUS),
    ),
}


def complete_pivot_order(matrix: np.ndarray) -> tuple[list[int], list[int]]:
    work = np.asarray(matrix, dtype=complex).copy()
    rows = list(range(work.shape[0]))
    columns = list(range(work.shape[1]))
    for step in range(work.shape[0]):
        trailing = np.abs(work[step:, step:])
        flat = int(np.argmax(trailing))
        local_row, local_column = np.unravel_index(flat, trailing.shape)
        row = step + int(local_row)
        column = step + int(local_column)
        if row != step:
            work[[step, row], :] = work[[row, step], :]
            rows[step], rows[row] = rows[row], rows[step]
        if column != step:
            work[:, [step, column]] = work[:, [column, step]]
            columns[step], columns[column] = columns[column], columns[step]
        pivot = work[step, step]
        if abs(pivot) <= 1.0e-15:
            break
        if step + 1 < work.shape[0]:
            multipliers = work[step + 1 :, step] / pivot
            work[step + 1 :, step + 1 :] -= np.outer(
                multipliers, work[step, step + 1 :]
            )
            work[step + 1 :, step] = multipliers
    return rows, columns


def sliced(value: Ball, rows: list[int], columns: list[int]) -> Ball:
    index = np.ix_(rows, columns)
    return Ball(value.c[index], value.r[index])


def fixed_schur(
    value: Ball, pivot_rows: list[int], pivot_columns: list[int]
) -> tuple[Ball | None, float, list[int], list[int]]:
    all_indices = list(range(value.c.shape[0]))
    row_set = set(pivot_rows)
    column_set = set(pivot_columns)
    residual_rows = [index for index in all_indices if index not in row_set]
    residual_columns = [index for index in all_indices if index not in column_set]
    hh = sliced(value, pivot_rows, pivot_columns)
    hl = sliced(value, pivot_rows, residual_columns)
    lh = sliced(value, residual_rows, pivot_columns)
    ll = sliced(value, residual_rows, residual_columns)
    solved, pivot_rho = core.solve_left_ball(hh, core.negate(hl))
    if solved is None:
        return None, float(pivot_rho), residual_rows, residual_columns
    schur = core.subtract(ll, core.matmul(lh, solved))
    return schur, float(pivot_rho), residual_rows, residual_columns


def signed_ball(value: Ball, row_signs: np.ndarray, column_signs: np.ndarray) -> Ball:
    return Ball(
        row_signs[:, None] * value.c * column_signs[None, :],
        value.r.copy(),
    )


def maximum_nonzero_lower(value: Ball) -> tuple[float, list[int]]:
    lower = np.maximum(0.0, np.abs(value.c) - value.r)
    flat = int(np.argmax(lower))
    row, column = np.unravel_index(flat, lower.shape)
    return float(lower[row, column]), [int(row), int(column)]


def zero_contained(value: Ball) -> bool:
    return bool(np.all(np.abs(value.c) <= value.r))


def point_matrix(
    q_value: float, theta: float, configuration: dict[str, Any]
) -> Ball:
    return projective.projective_forman_48_dual(
        Box(q_value, q_value, theta, theta, 0), configuration
    ).v


def relative_matrix_error(left: np.ndarray, right: np.ndarray) -> float:
    return float(
        np.linalg.norm(left - right)
        / max(1.0, np.linalg.norm(left), np.linalg.norm(right))
    )


def same_pivot_sets(
    base_rows: list[int],
    base_columns: list[int],
    candidate: np.ndarray,
    rank: int,
) -> bool:
    rows, columns = complete_pivot_order(candidate)
    return bool(
        sorted(rows[:rank]) == sorted(base_rows[:rank])
        and sorted(columns[:rank]) == sorted(base_columns[:rank])
    )


def pivot_scaling_diagnostic(
    q_value: float,
    configuration: dict[str, Any],
    pivot_rows: list[int],
    pivot_columns: list[int],
) -> dict[str, Any]:
    entries: list[dict[str, float]] = []
    for theta in (0.1, 0.03, 0.01, 0.003, 0.001, 0.0003, 0.0001):
        matrix = point_matrix(q_value, theta, configuration).c
        pivot = matrix[np.ix_(pivot_rows, pivot_columns)]
        _, log_abs = np.linalg.slogdet(pivot)
        u_value = math.sin(0.5 * theta) ** 2
        entries.append(
            {
                "theta": theta,
                "u": u_value,
                "log_abs_det_pivot": float(log_abs),
                "log_abs_det_pivot_minus_log_u": float(log_abs - math.log(u_value)),
            }
        )
    normalized = [entry["log_abs_det_pivot_minus_log_u"] for entry in entries]
    return {
        "entries": entries,
        "last_four_normalized_span": float(max(normalized[-4:]) - min(normalized[-4:])),
        "interpretation": "point diagnostic consistent with det(pivot) proportional to u",
    }


def rank_record(
    strip: int,
    rank: int,
    q_value: float,
    theta: float,
    configuration: dict[str, Any],
    base_rows: list[int],
    base_columns: list[int],
) -> dict[str, Any]:
    pivot_rows = sorted(base_rows[:rank])
    pivot_columns = sorted(base_columns[:rank])
    plus_matrix = point_matrix(q_value, theta, configuration)
    minus_matrix = point_matrix(q_value, -theta, configuration)
    period_matrix = point_matrix(q_value, theta + 2.0 * math.pi, configuration)
    reflected_matrix = point_matrix(q_value, 2.0 * math.pi - theta, configuration)

    plus, plus_rho, residual_rows, residual_columns = fixed_schur(
        plus_matrix, pivot_rows, pivot_columns
    )
    minus, minus_rho, _, _ = fixed_schur(
        minus_matrix, pivot_rows, pivot_columns
    )
    period, period_rho, _, _ = fixed_schur(
        period_matrix, pivot_rows, pivot_columns
    )
    reflected, reflected_rho, _, _ = fixed_schur(
        reflected_matrix, pivot_rows, pivot_columns
    )
    if any(value is None for value in (plus, minus, period, reflected)):
        raise AssertionError(f"selected strip {strip} rank {rank} pivot was not regular")
    assert plus is not None and minus is not None
    assert period is not None and reflected is not None

    direct_reflection_difference = core.subtract(minus, plus)
    direct_period_difference = core.subtract(period, plus)
    direct_two_pi_reflection_difference = core.subtract(reflected, plus)
    reflection_lower, reflection_entry = maximum_nonzero_lower(
        direct_reflection_difference
    )
    period_lower, period_entry = maximum_nonzero_lower(direct_period_difference)
    two_pi_reflection_lower, two_pi_reflection_entry = maximum_nonzero_lower(
        direct_two_pi_reflection_difference
    )

    covariance: dict[str, Any] = {}
    targets = {
        "minus_theta": minus,
        "theta_plus_2pi": period,
        "two_pi_minus_theta": reflected,
    }
    for name, target in targets.items():
        full_left, full_right = TRANSITIONS[name]
        residual_left = full_left[residual_rows]
        residual_right = full_right[residual_columns]
        difference = core.subtract(
            target, signed_ball(plus, residual_left, residual_right)
        )
        covariance[name] = {
            "residual_row_signs": [int(value) for value in residual_left],
            "residual_column_signs": [int(value) for value in residual_right],
            "determinant_transition_multiplier": int(
                round(float(np.prod(residual_left) * np.prod(residual_right)))
            ),
            "zero_contained_in_interval_difference": zero_contained(difference),
            "maximum_interval_difference_upper": float(
                np.max(np.abs(difference.c) + difference.r)
            ),
        }

    zero_matrix = point_matrix(q_value, 0.0, configuration)
    zero_pivot = sliced(zero_matrix, pivot_rows, pivot_columns)
    zero_rho, zero_condition, zero_margin = core.rump_bound(zero_pivot)

    u_plus = math.sin(0.5 * theta) ** 2
    u_minus = math.sin(-0.5 * theta) ** 2
    u_period = math.sin(0.5 * (theta + 2.0 * math.pi)) ** 2
    u_two_pi_reflection = math.sin(0.5 * (2.0 * math.pi - theta)) ** 2
    return {
        "strip": strip,
        "rank": rank,
        "pivot_rows": pivot_rows,
        "pivot_columns": pivot_columns,
        "residual_rows": residual_rows,
        "residual_columns": residual_columns,
        "u_values": {
            "plus_theta": u_plus,
            "minus_theta": u_minus,
            "theta_plus_2pi": u_period,
            "two_pi_minus_theta": u_two_pi_reflection,
        },
        "u_numeric_differences_from_plus": {
            "minus_theta": abs(u_minus - u_plus),
            "theta_plus_2pi": abs(u_period - u_plus),
            "two_pi_minus_theta": abs(u_two_pi_reflection - u_plus),
        },
        "same_u_mathematical_identities": True,
        "pivot_rho": {
            "plus_theta": plus_rho,
            "minus_theta": minus_rho,
            "theta_plus_2pi": period_rho,
            "two_pi_minus_theta": reflected_rho,
        },
        "fresh_deterministic_pivot_sets_same": {
            "minus_theta": same_pivot_sets(
                base_rows, base_columns, minus_matrix.c, rank
            ),
            "theta_plus_2pi": same_pivot_sets(
                base_rows, base_columns, period_matrix.c, rank
            ),
            "two_pi_minus_theta": same_pivot_sets(
                base_rows, base_columns, reflected_matrix.c, rank
            ),
            "theta_zero": same_pivot_sets(
                base_rows, base_columns, zero_matrix.c, rank
            ),
        },
        "ordinary_matrix_invariance": {
            "minus_theta_nonzero_lower": reflection_lower,
            "minus_theta_witness_entry": reflection_entry,
            "theta_plus_2pi_nonzero_lower": period_lower,
            "theta_plus_2pi_witness_entry": period_entry,
            "two_pi_minus_theta_nonzero_lower": two_pi_reflection_lower,
            "two_pi_minus_theta_witness_entry": two_pi_reflection_entry,
        },
        "signed_covariance": covariance,
        "theta_zero_fixed_pivot": {
            "rump_rho": finite_or_none(zero_rho),
            "condition_infinity": finite_or_none(zero_condition),
            "relative_singular_margin": float(zero_margin),
            "rump_rho_was_nonfinite": not math.isfinite(zero_rho),
            "certified_regular_below_0_90": bool(zero_rho < 0.90),
        },
        "pivot_u_scaling_diagnostic": pivot_scaling_diagnostic(
            q_value, configuration, pivot_rows, pivot_columns
        ) if strip == 6 else None,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=OUTPUT_PATH)
    arguments = parser.parse_args()
    core.iv.dps = 40

    neutral = projective.load_module(
        "gate761b_u_descent_neutral", projective.NEUTRAL_PATH
    )
    parent = projective.load_module(
        "gate761b_u_descent_parent", projective.PARENT_PATH
    )
    configuration = neutral.load_configuration(
        projective.load_json(projective.CARD_PATH), parent
    )
    reviewed = load_json(PROJECTIVE_RESULT_PATH)
    reviewed_dependency_hashes = {
        "certificate": sha256(PROJECTIVE_CERTIFICATE_PATH),
        "card": sha256(projective.CARD_PATH),
        "interval_core_source": sha256(projective.INTERVAL_CORE_PATH),
        "neutral_engine_source": sha256(projective.NEUTRAL_PATH),
        "parent_engine_source": sha256(projective.PARENT_PATH),
        "rescaled_transfer_source": sha256(projective.RESCALED_PATH),
    }
    reviewed_hashes_match = all(
        reviewed["hashes"].get(name) == value
        for name, value in reviewed_dependency_hashes.items()
    )
    if not reviewed_hashes_match:
        raise AssertionError("reviewed projective result has stale dependencies")
    parent_records = reviewed["pilot"]["bounded_q_only_depth_four"]["records"]
    selected = [record for record in parent_records if int(record["strip"]) >= 6]
    if [int(record["strip"]) for record in selected] != [6, 7, 8, 9]:
        raise AssertionError("expected preregistered closest parents for strips 6--9")

    records: list[dict[str, Any]] = []
    full_transition_errors: dict[str, float] = {name: 0.0 for name in TRANSITIONS}
    for parent_record in selected:
        strip = int(parent_record["strip"])
        cell = parent_record["source_cell"]
        q_value = 0.5 * (float(cell["q0"]) + float(cell["q1"]))
        theta = 0.5 * (float(cell["theta0"]) + float(cell["theta1"]))
        base = point_matrix(q_value, theta, configuration).c
        base_rows, base_columns = complete_pivot_order(base)
        transformed_points = {
            "minus_theta": point_matrix(q_value, -theta, configuration).c,
            "theta_plus_2pi": point_matrix(
                q_value, theta + 2.0 * math.pi, configuration
            ).c,
            "two_pi_minus_theta": point_matrix(
                q_value, 2.0 * math.pi - theta, configuration
            ).c,
        }
        for name, target in transformed_points.items():
            left, right = TRANSITIONS[name]
            expected = left[:, None] * base * right[None, :]
            full_transition_errors[name] = max(
                full_transition_errors[name],
                relative_matrix_error(target, expected),
            )
        for rank in (46, 44):
            record = rank_record(
                strip,
                rank,
                q_value,
                theta,
                configuration,
                base_rows,
                base_columns,
            )
            record["source_cell"] = {
                name: float(cell[name])
                for name in ("q0", "q1", "theta0", "theta1")
            }
            record["midpoint"] = {"q": q_value, "theta": theta}
            records.append(record)

    strip6 = [record for record in records if record["strip"] == 6]
    both_ranks_disprove = all(
        record["ordinary_matrix_invariance"]["minus_theta_nonzero_lower"] > 0.0
        and record["ordinary_matrix_invariance"]["theta_plus_2pi_nonzero_lower"] > 0.0
        and record["same_u_mathematical_identities"]
        and record["pivot_rho"]["plus_theta"] < 0.90
        and record["pivot_rho"]["minus_theta"] < 0.90
        and record["fresh_deterministic_pivot_sets_same"]["minus_theta"]
        and record["fresh_deterministic_pivot_sets_same"]["theta_plus_2pi"]
        and record["signed_covariance"]["minus_theta"][
            "zero_contained_in_interval_difference"
        ]
        and record["signed_covariance"]["theta_plus_2pi"][
            "zero_contained_in_interval_difference"
        ]
        for record in strip6
    )
    full_covariance_pass = all(value <= 5.0e-13 for value in full_transition_errors.values())
    all_residual_determinant_multipliers_positive = all(
        transition["determinant_transition_multiplier"] == 1
        for record in records
        for transition in record["signed_covariance"].values()
    )
    result_pass = bool(
        both_ranks_disprove
        and full_covariance_pass
        and all_residual_determinant_multipliers_positive
        and reviewed_hashes_match
    )

    payload = {
        "result": (
            "PASS_DISPROOF_SELECTED_SCHUR_ORDINARY_MATRIX_U_DESCENT__NO_Q_U_PILOT_RUN"
            if result_pass
            else "FAIL_TO_CERTIFY_U_DESCENT_OBSTRUCTION"
        ),
        "scope": (
            "Preregistered closest parent in each of strips 6--9; fixed "
            "midpoint complete-pivot 46+2 and 44+4 charts; no atlas run."
        ),
        "decision": {
            "selected_schur_residual_is_single_valued_analytic_matrix_in_u": False,
            "ordinary_matrix_q_u_interval_pilot_licensed": False,
            "ordinary_matrix_q_u_interval_pilot_run": False,
            "determinant_or_invariant_u_descent_disproved": False,
            "bundle_or_projective_u_descent_disproved": False,
            "all_tested_signed_transition_determinant_multipliers": 1,
            "reason": (
                "On strip 6, both the 46+2 chart and the 44+4 fallback are "
                "regular at plus/minus theta with unchanged deterministic "
                "pivot sets, but their residual matrices differ at the same "
                "u.  They are related only by nontrivial signed row/column "
                "transitions.  The fixed pivots also lose certified "
                "regularity at u=0."
            ),
        },
        "exact_wilson_transition_ledger": {
            "derivation": (
                "The displayed signs follow from U(-theta)=C U(theta) C, "
                "U(theta+2pi)=-U(theta), and the frozen 48x48 row/column "
                "ordering.  Complete-pivot Schur complements inherit the "
                "restricted row/column signs whenever the pivot set is fixed."
            ),
            "full_48_relative_errors": full_transition_errors,
            "reflection_minus_indices": sorted(REFLECTION_MINUS),
            "period_left_minus_indices": sorted(PERIOD_LEFT_MINUS),
            "period_right_minus_indices": sorted(PERIOD_RIGHT_MINUS),
            "two_pi_reflection_left_minus_indices": sorted(
                TWO_PI_REFLECTION_LEFT_MINUS
            ),
            "two_pi_reflection_right_minus_indices": sorted(
                TWO_PI_REFLECTION_RIGHT_MINUS
            ),
        },
        "records": records,
        "proof_summary": {
            "strip6_both_ranks_interval_disprove_ordinary_u_invariance": both_ranks_disprove,
            "full_48_signed_covariance_diagnostic_pass": full_covariance_pass,
            "all_residual_transition_determinant_multipliers_are_plus_one": (
                all_residual_determinant_multipliers_positive
            ),
            "reviewed_projective_dependency_hashes_match": reviewed_hashes_match,
            "no_zero_claim": True,
            "no_coefficient_or_threshold_change": True,
        },
        "interpretation": {
            "proved": (
                "The selected strip-6 46+2 and 44+4 Schur residuals are "
                "twisted Wilson-covariant matrices, not ordinary "
                "single-valued analytic matrices of u."
            ),
            "not_proved": (
                "This does not prove a physical zero and does not exclude a "
                "different symmetry-adapted chart, a bundle/projective "
                "descent, or a direct invariant determinant treatment.  In "
                "fact every tested signed transition has determinant "
                "multiplier +1.  The neutral compact theorem remains open."
            ),
        },
        "hashes": {
            "certificate": sha256(Path(__file__).resolve()),
            "reviewed_projective_certificate": sha256(PROJECTIVE_CERTIFICATE_PATH),
            "reviewed_projective_result": sha256(PROJECTIVE_RESULT_PATH),
            "card": sha256(projective.CARD_PATH),
            "interval_core_source": sha256(projective.INTERVAL_CORE_PATH),
            "neutral_engine_source": sha256(projective.NEUTRAL_PATH),
            "parent_engine_source": sha256(projective.PARENT_PATH),
            "rescaled_transfer_source": sha256(projective.RESCALED_PATH),
        },
        "runtime": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "mpmath": mpmath.__version__,
            "mpmath_interval_dps": 40,
        },
    }
    arguments.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "result": payload["result"],
        "strip6_rank46_reflection_lower": strip6[0]["ordinary_matrix_invariance"]["minus_theta_nonzero_lower"],
        "strip6_rank44_reflection_lower": strip6[1]["ordinary_matrix_invariance"]["minus_theta_nonzero_lower"],
        "q_u_interval_pilot_run": False,
        "output": str(arguments.output),
    }, indent=2))
    if not result_pass:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
