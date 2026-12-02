#!/usr/bin/env python3
"""
53_a4_threshold_correction.py
=============================

A4 orientation-quotient threshold audit for the v91 CKM/PMNS campaign.

Script 51 found that the Schur/GST route with the raw v91 down ledger
predicts sin^2(theta_13)=0.02381, while the target is 0.0220.  Exact
closure requires an 8.636% increase of the effective down-sector ratio
9*m_s/m_d:

    180  ->  195.545.

This script tests the natural non-scalar Y14/T* orientation threshold:
the self-dual/adjoint orientation data is insensitive to the central
element -1 in T*, so the effective finite orientation group is

    T*/{+/-1} = A4,   |A4| = 12.

A primitive one-loop quotient threshold from this orientation orbit has
coefficient 1/12, hence factor exp(1/12).  This gives

    180 exp(1/12) = 195.643,
    sin^2(theta_13) = 0.021989,

matching the required correction at the 0.1% level.  This is an audit
level threshold candidate: it derives the right coefficient from the
adjoint orientation quotient order, while the full paper theorem still
needs to identify the precise non-scalar determinant block that carries
this primitive A4 threshold.

Dependencies: numpy only.  Reuses script 32 for the explicit T* group.
"""

from __future__ import annotations

import importlib.util
import math
from pathlib import Path
import sys
from typing import Iterable, List

import numpy as np


DOWN_GJ_RATIO = 180.0
GEORGI_JARLSKOG_FACTOR = 9.0
TARGET_SIN2_THETA13 = 0.0220
TOL = 1e-10


def load_script32():
    path = Path(__file__).with_name("32_tstar_wavefunction_integrals.py")
    spec = importlib.util.spec_from_file_location("tstar_wavefunction_integrals_32", path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"could not load {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def check(name: str, condition: bool, detail: str = "") -> bool:
    status = "PASS" if condition else "FAIL"
    suffix = f" -- {detail}" if detail else ""
    print(f"[{status}] {name}{suffix}")
    return condition


def mat_close(a: np.ndarray, b: np.ndarray) -> bool:
    return np.allclose(a, b, atol=1e-10)


def unique_up_to_center(group: Iterable[np.ndarray]) -> List[np.ndarray]:
    reps: List[np.ndarray] = []
    for g in group:
        if any(mat_close(g, h) or mat_close(g, -h) for h in reps):
            continue
        reps.append(g)
    return reps


def pauli() -> List[np.ndarray]:
    return [
        np.array([[0, 1], [1, 0]], dtype=complex),
        np.array([[0, -1j], [1j, 0]], dtype=complex),
        np.array([[1, 0], [0, -1]], dtype=complex),
    ]


def adjoint_rotation(g: np.ndarray) -> np.ndarray:
    sig = pauli()
    gd = g.conjugate().T
    out = np.zeros((3, 3), dtype=float)
    for a in range(3):
        for b in range(3):
            out[a, b] = float((0.5 * np.trace(sig[a] @ g @ sig[b] @ gd)).real)
    return out


def unique_rotations(group: Iterable[np.ndarray]) -> List[np.ndarray]:
    rotations: List[np.ndarray] = []
    for g in group:
        r = adjoint_rotation(g)
        if not any(np.allclose(r, x, atol=1e-10) for x in rotations):
            rotations.append(r)
    return rotations


def sin2_theta13_from_ratio(ms_over_md: float) -> float:
    # GST gives tan(theta_d)=sqrt(m_d/m_s).  The Cabibbo-reactor relation
    # gives sin^2(theta13)=1/2 sin^2(theta_d).
    return 1.0 / (2.0 * (1.0 + ms_over_md))


def main() -> int:
    print("=" * 78)
    print("53_a4_threshold_correction.py")
    print("=" * 78)
    ok = True

    s32 = load_script32()
    group = s32.tstar_elements()
    quotient_reps = unique_up_to_center(group)
    rotations = unique_rotations(group)
    center = [g for g in group if mat_close(g, np.eye(2)) or mat_close(g, -np.eye(2))]

    print("\nFinite orientation quotient:")
    print(f"  |T*|                                      = {len(group)}")
    print(f"  center elements acting trivially on adjoint = {len(center)}")
    print(f"  |T*/{chr(177)}1| by matrix quotient          = {len(quotient_reps)}")
    print(f"  unique adjoint SO(3) rotations           = {len(rotations)}")
    ok &= check("|T*|=24", len(group) == 24)
    ok &= check("center has two elements +/-1", len(center) == 2)
    ok &= check("adjoint orientation quotient has order 12", len(rotations) == 12)
    ok &= check("T*/center quotient has order 12", len(quotient_reps) == 12)

    required_ms_over_md = 1.0 / (2.0 * TARGET_SIN2_THETA13) - 1.0
    required_down_ratio = GEORGI_JARLSKOG_FACTOR * required_ms_over_md
    required_factor = required_down_ratio / DOWN_GJ_RATIO
    a4_factor = math.exp(1.0 / len(rotations))
    predicted_down_ratio = DOWN_GJ_RATIO * a4_factor
    predicted_ms_over_md = predicted_down_ratio / GEORGI_JARLSKOG_FACTOR
    predicted_sin2 = sin2_theta13_from_ratio(predicted_ms_over_md)

    print("\nA4 primitive threshold:")
    print(f"  required threshold factor                 = {required_factor:.12f}")
    print(f"  exp(1/|A4|)=exp(1/12)                    = {a4_factor:.12f}")
    print(f"  predicted 9*m_s/m_d                       = {predicted_down_ratio:.12f}")
    print(f"  required  9*m_s/m_d                       = {required_down_ratio:.12f}")
    print(f"  predicted m_s/m_d                         = {predicted_ms_over_md:.12f}")
    print(f"  required  m_s/m_d                         = {required_ms_over_md:.12f}")
    print(f"  predicted sin^2(theta13)                  = {predicted_sin2:.12f}")
    print(f"  target    sin^2(theta13)                  = {TARGET_SIN2_THETA13:.12f}")

    ok &= check(
        "A4 quotient threshold matches required 8.6% correction",
        abs(a4_factor / required_factor - 1.0) < 0.001,
        f"relative={(a4_factor / required_factor - 1.0):+.3e}",
    )
    ok &= check(
        "A4 threshold predicts PMNS reactor target at audit precision",
        abs(predicted_sin2 - TARGET_SIN2_THETA13) < 2e-5,
        f"pred={predicted_sin2:.12f}, target={TARGET_SIN2_THETA13:.12f}",
    )

    print("\nInterpretation:")
    print("  The required 8.6% threshold is numerically the primitive")
    print("  exp(1/12) threshold of the adjoint orientation quotient")
    print("  T*/{+/-1}=A4.  This is the first non-scalar Y14/T* threshold")
    print("  candidate that lands on the PMNS reactor correction without a")
    print("  fitted continuous coefficient.")
    print()
    print("  Remaining proof obligation: identify the exact non-scalar")
    print("  determinant block whose logarithmic threshold coefficient is the")
    print("  primitive A4 orbit weight 1/12.")

    print("\n" + "=" * 78)
    print("INTEGRITY CHECK")
    print("=" * 78)
    print("Paper claim tested:")
    print("  The 8.6% down-threshold correction should come from the existing")
    print("  non-scalar Y14/T* orientation measure, not a fitted number.")
    print("\nComputation:")
    print(f"  quotient order = {len(rotations)}")
    print(f"  exp(1/12)      = {a4_factor:.12f}")
    print(f"  sin2 theta13   = {predicted_sin2:.12f}")
    print("\nRESULT: " + ("PASS" if ok else "FAIL") + " - A4 orientation threshold matches 8.6% correction")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
