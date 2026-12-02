#!/usr/bin/env python3
"""Ultraviolet neutral zero exclusion under the lepton boundary sign convention v2.

This wrapper loads the frozen ``GATE761A_NEUTRAL_UV_COMPACTIFIED_CERTIFICATE.py``
by hash, installs the v2 convention on the interval core that the frozen
certificate imports as ``base`` (the frozen file is not edited), and reruns
its ``s = 1/q`` compactified atlas on ``q >= Q`` for the requested ``Q``.

The frozen certificate validates its rescaled block against the v1 neutral
engine, which is not the v2 operator.  This wrapper therefore replaces that
check by the v2-consistent one: at finite-``q`` probes the compactified
block must contain ``X_reduced(q, theta) / q`` computed by the frozen core's
reduced chart with v2 installed, and at the ``s = 0`` endpoint it must reduce
to the fixed junction kinetic block, exactly as in the frozen validation.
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

import mpmath  # noqa: E402

UV_PATH = AUDIT_DIR / "GATE761A_NEUTRAL_UV_COMPACTIFIED_CERTIFICATE.py"
CORE_PATH = AUDIT_DIR / "GATE761A_NEUTRAL_24X24_INTERVAL_CERTIFICATE.py"
NEUTRAL_PATH = AUDIT_DIR / "GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py"
PARENT_PATH = AUDIT_DIR / "GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py"
CARD_PATH = AUDIT_DIR / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
CONVENTION_PATH = AUDIT_DIR / "GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2.py"

EXPECTED_HASHES = {
    "GATE761A_NEUTRAL_UV_COMPACTIFIED_CERTIFICATE.py": "6D5F2DDF138C5BC48C79AEE84ED3133F73189738A7FFC4524E140EB501083F2F",
    "GATE761A_NEUTRAL_24X24_INTERVAL_CERTIFICATE.py": "EFD67C329565535F7B20C9453A1223853713BB671E830D2A02956E4A8BC53232",
    "GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py": "C72769098C2FB79DF2F0F80863675145B3E726AF036C640910CD5EEF649B05AB",
    "GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py": "F16286EFEEC12CDA26ED5024D71B89ABA8327C3D733C92C6A58768D0D9F1A8AD",
    "GATE761A_SYNTHETIC_VALIDATION_CARD.json": "B73C7D290CACA0716C105DFF84A49F794F2CE8896D98993A60790A4E56DF5C65",
    "GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2.py": "4C5CCF441DE6E77127BC655063D709153B5DCA3AA0B0CBD8F4B759CA7866FF07",
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest().upper()


def load_module(name: str, path: Path) -> Any:
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def validate_v2(uv: Any, configuration: dict[str, Any]) -> dict[str, Any]:
    base = uv.base
    entries = []
    passed = True
    for q_value, theta in ((8.0, 0.0), (8.0, math.pi), (11.0, 0.7), (20.0, 1.17), (100.0, math.pi)):
        enclosure, d_rho = uv.uv_normalized_x(uv.UVBox(1.0 / q_value, 1.0 / q_value, theta, theta, 0), configuration)
        reduced, core_d_rho = base.reduced_x_ball(base.Box(q_value, q_value, theta, theta, 0), configuration)
        if enclosure is None or reduced is None:
            contained, maximum_error, minimum_slack = False, math.inf, -math.inf
        else:
            reference = reduced.c / q_value
            error = np.abs(reference - enclosure.c)
            # both sides are outward enclosures; containment up to the reference radius
            slack = enclosure.r + reduced.r / q_value - error
            contained = bool(np.all(slack >= 0.0))
            maximum_error = float(np.max(error))
            minimum_slack = float(np.min(slack))
        passed = passed and contained
        entries.append({"q": q_value, "theta": theta, "contained": contained, "maximum_absolute_formula_error": maximum_error,
                        "minimum_enclosure_slack": minimum_slack, "uv_D_rump_rho": d_rho, "core_reduced_D_rump_rho": core_d_rho})
    endpoint, endpoint_d_rho = uv.uv_normalized_x(uv.UVBox(0.0, 0.0, 0.0, 0.0, 0), configuration)
    kinetic = base.local_kinetic_base(configuration)
    expected = np.block([[np.zeros_like(kinetic), -kinetic.T], [kinetic, np.zeros_like(kinetic)]])
    if endpoint is None:
        endpoint_contained, endpoint_error = False, math.inf
    else:
        difference = np.abs(expected - endpoint.c)
        endpoint_contained = bool(np.all(endpoint.r - difference >= 0.0))
        endpoint_error = float(np.max(difference))
    passed = passed and endpoint_contained
    installed = np.allclose(base.right_polarization(-1).c, np.block([[np.zeros((3, 3)), np.eye(3)], [-np.eye(3), np.zeros((3, 3))]]))
    return {"pass": bool(passed and installed), "v2_polarization_installed": bool(installed), "reference": "frozen core reduced chart with v2 installed, divided by q",
            "finite_q_probes": entries, "s_zero_endpoint": {"contained": endpoint_contained, "maximum_absolute_formula_error": endpoint_error, "D_rump_rho": endpoint_d_rho}}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--q-uv", type=float, default=8.0)
    parser.add_argument("--s-parts", type=int, default=16)
    parser.add_argument("--theta-parts", type=int, default=64)
    parser.add_argument("--max-depth", type=int, default=16)
    parser.add_argument("--max-boxes", type=int, default=100000)
    parser.add_argument("--output", type=Path, required=True)
    arguments = parser.parse_args()

    actual = {name: sha256(AUDIT_DIR / name) for name in EXPECTED_HASHES}
    mismatched = [name for name, expected in EXPECTED_HASHES.items() if expected is not None and actual[name] != expected]
    if mismatched:
        raise AssertionError(f"frozen inputs changed: {mismatched}")

    uv = load_module("gate761b_v2_uv_frozen", UV_PATH)
    convention = load_module("gate761b_v2_uv_convention", CONVENTION_PATH)
    uv.iv.dps = 40
    neutral = load_module("gate761b_v2_uv_neutral", NEUTRAL_PATH)
    parent = load_module("gate761b_v2_uv_parent", PARENT_PATH)
    with CARD_PATH.open("r", encoding="utf-8") as handle:
        card = json.load(handle)
    configuration = neutral.load_configuration(card, parent)
    uv.base.corrected_local_ledger(neutral)
    convention.install_neutral(uv.base)

    validation = validate_v2(uv, configuration)
    if not validation["pass"]:
        raise AssertionError(json.dumps(validation, indent=2))
    result = uv.certify(configuration, q_uv=arguments.q_uv, s_parts=arguments.s_parts, theta_parts=arguments.theta_parts,
                        max_depth=arguments.max_depth, max_boxes=arguments.max_boxes, progress_every=0)
    payload = {
        "result": ("CERTIFIED-NEUTRAL-V2-UNIFORM-UV-ZERO-FREE" if result["complete"] else "PARTIAL-NEUTRAL-V2-UV-CERTIFICATE"),
        "convention": convention.CONVENTION_ID,
        "domain": {"q": [arguments.q_uv, "infinity"], "theta": [0.0, math.pi]},
        "method": "frozen s=1/q compactified rescaled reduced 24x24 block with v2 polarizations installed on its interval core; frozen file unchanged",
        "formula_validation": validation,
        "certificate": result,
        "freeze": {"canonical_edits": 0, "card_changes": 0, "threshold_changes": 0, "frozen_files_edited": 0},
        "hashes": {**actual, Path(__file__).name: sha256(Path(__file__).resolve())},
        "runtime": {"python": sys.version.split()[0], "numpy": np.__version__, "mpmath": mpmath.__version__},
    }
    arguments.output.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({"result": payload["result"], "partition": result["partition"], "validation_pass": validation["pass"]}, indent=2))
    if not result["complete"]:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
