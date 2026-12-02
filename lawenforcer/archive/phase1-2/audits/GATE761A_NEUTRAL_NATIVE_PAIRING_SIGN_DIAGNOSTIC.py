#!/usr/bin/env python3
"""Run the frozen Gate-761A neutral magnitude tests with one derived sign repair.

The frozen engine is imported without modification.  Only the lower
charge-conjugate Majorana pairing is replaced by the sign required in the
already-fixed native Euclidean Weyl/Grassmann order.  This is a no-fit
diagnostic, not a new frozen protocol and not a physical Real-map completion.
"""

from __future__ import annotations

import contextlib
import importlib.util
import io
import json
from pathlib import Path
from typing import Any

import numpy as np


def load_engine(path: Path) -> Any:
    spec = importlib.util.spec_from_file_location("gate761a_neutral_frozen", path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load frozen engine from {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def main() -> None:
    script_path = Path(__file__).resolve()
    engine_path = script_path.with_name(
        "GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py"
    )
    engine = load_engine(engine_path)
    original_local_ledger = engine.local_ledger

    def native_sign_local_ledger(
        q_value: float, configuration: dict[str, Any]
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        _, kinetic, mass = original_local_ledger(q_value, configuration)
        epsilon = np.array(
            [[0.0, 1.0], [-1.0, 0.0]], dtype=complex
        )
        kinetic_spin = np.kron(
            np.eye(engine.SPIN_DIMENSION, dtype=complex), kinetic
        )
        pairing = np.kron(epsilon, mass)
        # In the fixed (particle,hole) Grassmann order, Hermitian/Real
        # conjugation reverses the two odd factors.
        pairing_conjugate = -np.kron(epsilon.conj(), mass.conj())
        action = np.block(
            [[pairing, -kinetic_spin.T], [kinetic_spin, pairing_conjugate]]
        )
        return action, kinetic, mass

    engine.local_ledger = native_sign_local_ledger
    captured = io.StringIO()
    frozen_exit_code = 0
    with contextlib.redirect_stdout(captured):
        try:
            engine.main()
        except SystemExit as exc:
            frozen_exit_code = int(exc.code or 0)

    frozen_payload = json.loads(captured.getvalue())
    result = {
        "status": (
            "DIAGNOSTIC-PASS"
            if frozen_exit_code == 0
            else "DIAGNOSTIC-FAIL"
        ),
        "override": {
            "coefficient_changes": 0,
            "only_change": "A22: +epsilon* tensor M* -> -epsilon* tensor M*",
            "basis": "native charged/Weyl p4 singular-value frame",
            "frozen_engine_edited": False,
            "new_protocol_frozen": False,
            "physical_Real_map_derived": False,
        },
        "frozen_engine_exit_code_under_override": frozen_exit_code,
        "frozen_test_payload_under_override": frozen_payload,
    }
    print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))
    if frozen_exit_code != 0:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
