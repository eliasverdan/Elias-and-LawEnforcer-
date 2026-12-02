#!/usr/bin/env python3
"""No-fit normalization anchor for the Gate-761B fermion potential.

The charged engine returns one reduced first-order response per family.  The
neutral engine explicitly duplicates the two Euclidean spin components before
taking the Nambu Pfaffian.  In the common bare, number-conserving limit its
log-Pfaffian response must therefore be exactly twice the charged response.

This is a bookkeeping test only.  It performs no integration, minimization or
parameter adjustment.
"""

from __future__ import annotations

import importlib.util
import json
import math
from pathlib import Path
from typing import Any


TOLERANCE = 1.0e-10
Q_VALUES = (0.03, 0.20, 0.80, 2.50, 7.00)
THETA_VALUES = (0.20, 0.70, 1.30, 2.20, math.pi)


def load_module(name: str, path: Path) -> Any:
    specification = importlib.util.spec_from_file_location(name, path)
    if specification is None or specification.loader is None:
        raise RuntimeError(f"could not import {path}")
    module = importlib.util.module_from_spec(specification)
    specification.loader.exec_module(module)
    return module


def main() -> None:
    audit_dir = Path(__file__).resolve().parent
    charged = load_module(
        "gate761b_charged_anchor_parent",
        audit_dir / "GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py",
    )
    neutral = load_module(
        "gate761b_neutral_anchor_parent",
        audit_dir / "GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py",
    )

    with (audit_dir / "GATE761A_SYNTHETIC_VALIDATION_CARD.json").open(
        "r", encoding="utf-8"
    ) as handle:
        card = json.load(handle)

    charged_configuration = charged.zero_contacts_and_bridges(
        charged.load_configuration(card)
    )
    neutral_configuration = neutral.bare_configuration(
        neutral.load_configuration(card, charged)
    )

    rows: list[dict[str, float]] = []
    maximum_error = 0.0
    maximum_contribution_error = 0.0
    for q_value in Q_VALUES:
        for theta in THETA_VALUES:
            charged_response = charged.direct_log_ratio(
                q_value, theta, charged_configuration
            )
            neutral_response = neutral.direct_log_ratio(
                q_value, theta, neutral_configuration, charged
            )
            doubling_error = abs(neutral_response - 2.0 * charged_response)
            contribution_error = abs(
                (-neutral_response) - (-2.0 * charged_response)
            )
            maximum_error = max(maximum_error, doubling_error)
            maximum_contribution_error = max(
                maximum_contribution_error, contribution_error
            )
            rows.append(
                {
                    "q": q_value,
                    "theta": theta,
                    "charged_response": charged_response,
                    "neutral_log_pfaffian_response": neutral_response,
                    "doubling_error": doubling_error,
                }
            )

    passed = (
        maximum_error <= TOLERANCE
        and maximum_contribution_error <= TOLERANCE
    )
    result = {
        "status": "PASS" if passed else "FAIL",
        "purpose": "fermion multiplicity bookkeeping only",
        "evaluations": len(rows),
        "identity_tested": "R_N_bare = 2 R_D_bare",
        "potential_weight_tested": "-R_N_bare = -2 R_D_bare",
        "maximum_absolute_doubling_error": maximum_error,
        "maximum_absolute_contribution_error": maximum_contribution_error,
        "tolerance": TOLERANCE,
        "potential_integrated": False,
        "minimum_searched": False,
        "observed_data_used": False,
        "rows": rows,
    }
    print(json.dumps(result, indent=2, sort_keys=True))
    if not passed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
