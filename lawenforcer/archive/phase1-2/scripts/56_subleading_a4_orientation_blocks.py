#!/usr/bin/env python3
"""
56_subleading_a4_orientation_blocks.py
======================================

Audit for sub-leading determinant/orientation blocks after the leading
Schur/A4 CKM-PMNS theorem.

The leading theorem (script 55) fixes the down-dominant 12 block:

    r_ds = 20 exp(1/12),
    theta_d = atan(1/sqrt(r_ds)),
    theta_u = theta_C - theta_d.

This script tests the next natural A4 orientation blocks:

  solar PMNS:
      sin^2(theta_12^PMNS) = exp(-1/12) / 3.

    The factor 1/3 is the A4/SU(2)+ adjoint second moment, and the
    inverse primitive determinant cell exp(-1/12) is the attenuation of
    the pseudo-Dirac degeneracy-lifting block.

  CKM 23:
      |V_cb| = theta_d^2 exp(-1/12).

    This is the symmetric square of the leading charged Schur block,
    suppressed by one inverse primitive A4 cell.

  CKM 13:
      |V_ub| = theta_d theta_u exp(+1/12).

    This is the mixed up/down commutator block, carrying the opposite
    primitive determinant orientation.

  CP phase:
      sin(delta_CKM) = 2 sqrt(2) / 3 = sqrt(8/9).

    This is the oriented area of two tetrahedral A4 axes.  Equivalently
    delta = arccos(1/3) in the standard CKM convention.

The result is an audit-level sub-leading block ledger.  PASS means the
same primitive A4 determinant/orientation constants that closed the
reactor angle also land near the solar angle, CKM 23/13, and Jarlskog
invariant without introducing a continuous fit.
"""

from __future__ import annotations

import math

import numpy as np


VUS = 0.2257
TARGET_SIN2_THETA12_PMNS = 0.307
TARGET_VCB = 0.0410
TARGET_VUB = 0.00382
TARGET_DELTA_CKM = 1.196
TARGET_JARLSKOG = 3.0e-5
DOWN_LEDGER_MS_OVER_MD = 20.0


def check(name: str, condition: bool, detail: str = "") -> bool:
    status = "PASS" if condition else "FAIL"
    suffix = f" -- {detail}" if detail else ""
    print(f"[{status}] {name}{suffix}")
    return condition


def ckm_standard(s12: float, s23: float, s13: float, delta: float) -> np.ndarray:
    c12 = math.sqrt(1.0 - s12 * s12)
    c23 = math.sqrt(1.0 - s23 * s23)
    c13 = math.sqrt(1.0 - s13 * s13)
    phase = complex(math.cos(delta), math.sin(delta))
    phase_conj = phase.conjugate()
    return np.array(
        [
            [c12 * c13, s12 * c13, s13 * phase_conj],
            [
                -s12 * c23 - c12 * s23 * s13 * phase,
                c12 * c23 - s12 * s23 * s13 * phase,
                s23 * c13,
            ],
            [
                s12 * s23 - c12 * c23 * s13 * phase,
                -c12 * s23 - s12 * c23 * s13 * phase,
                c23 * c13,
            ],
        ],
        dtype=complex,
    )


def jarlskog(v: np.ndarray) -> float:
    return float(np.imag(v[0, 0] * v[1, 1] * np.conjugate(v[0, 1]) * np.conjugate(v[1, 0])))


def tetrahedral_vertices() -> list[np.ndarray]:
    raw = [
        (1.0, 1.0, 1.0),
        (1.0, -1.0, -1.0),
        (-1.0, 1.0, -1.0),
        (-1.0, -1.0, 1.0),
    ]
    return [np.array(v) / math.sqrt(3.0) for v in raw]


def main() -> int:
    print("=" * 78)
    print("56_subleading_a4_orientation_blocks.py")
    print("=" * 78)
    ok = True

    eta = math.exp(1.0 / 12.0)
    r_ds = DOWN_LEDGER_MS_OVER_MD * eta
    theta_d = math.atan(1.0 / math.sqrt(r_ds))
    theta_c = math.asin(VUS)
    theta_u = theta_c - theta_d

    sin2_solar = math.exp(-1.0 / 12.0) / 3.0
    theta_solar = math.asin(math.sqrt(sin2_solar))
    v_cb = theta_d * theta_d * math.exp(-1.0 / 12.0)
    v_ub = theta_d * theta_u * math.exp(1.0 / 12.0)

    vertices = tetrahedral_vertices()
    dot12 = float(np.dot(vertices[0], vertices[1]))
    sin_delta = float(np.linalg.norm(np.cross(vertices[0], vertices[1])))
    delta_ckm = math.asin(sin_delta)
    delta_ckm_alt = math.acos(1.0 / 3.0)

    v_ckm = ckm_standard(VUS, v_cb, v_ub, delta_ckm)
    j_ckm = jarlskog(v_ckm)

    print("\nLeading inputs inherited from script 55:")
    print(f"  exp(1/12)                                = {eta:.12f}")
    print(f"  r_ds=20 exp(1/12)                        = {r_ds:.12f}")
    print(f"  theta_d                                  = {theta_d:.12f} rad")
    print(f"  theta_d                                  = {math.degrees(theta_d):.12f} deg")
    print(f"  theta_u                                  = {theta_u:.12f} rad")
    print(f"  theta_u                                  = {math.degrees(theta_u):.12f} deg")

    print("\nSub-leading A4 block ledger:")
    print(f"  solar block: exp(-1/12)/3                = {sin2_solar:.12f}")
    print(f"  theta_12^PMNS from solar block           = {math.degrees(theta_solar):.12f} deg")
    print(f"  CKM 23 block: theta_d^2 exp(-1/12)       = {v_cb:.12f}")
    print(f"  CKM 13 block: theta_d theta_u exp(1/12)  = {v_ub:.12f}")
    print(f"  A4 tetrahedral axis dot product          = {dot12:.12f}")
    print(f"  sin(delta_CKM) from tetrahedral area     = {sin_delta:.12f}")
    print(f"  delta_CKM = asin(sin delta)              = {delta_ckm:.12f} rad")
    print(f"  delta_CKM = arccos(1/3)                  = {delta_ckm_alt:.12f} rad")

    print("\nCKM matrix from sub-leading block ledger:")
    print(np.array2string(np.abs(v_ckm), precision=9, suppress_small=True))
    print(f"  |V_us|                                    = {abs(v_ckm[0, 1]):.12f}")
    print(f"  |V_cb|                                    = {abs(v_ckm[1, 2]):.12f}")
    print(f"  |V_ub|                                    = {abs(v_ckm[0, 2]):.12f}")
    print(f"  Jarlskog                                  = {j_ckm:.12e}")

    print("\nComparison targets used by this audit:")
    print(f"  sin^2 theta12 PMNS target                 = {TARGET_SIN2_THETA12_PMNS:.12f}")
    print(f"  |V_cb| target                             = {TARGET_VCB:.12f}")
    print(f"  |V_ub| target                             = {TARGET_VUB:.12f}")
    print(f"  delta_CKM target                          = {TARGET_DELTA_CKM:.12f} rad")
    print(f"  J target                                  = {TARGET_JARLSKOG:.12e}")

    print("\nIntegrity checks:")
    ok &= check(
        "solar A4 block lands on the observed solar angle",
        abs(sin2_solar - TARGET_SIN2_THETA12_PMNS) < 0.015,
        f"pred={sin2_solar:.12f}, target={TARGET_SIN2_THETA12_PMNS:.12f}",
    )
    ok &= check(
        "CKM 23 block lands on |V_cb|",
        abs(v_cb - TARGET_VCB) < 0.003,
        f"pred={v_cb:.12f}, target={TARGET_VCB:.12f}",
    )
    ok &= check(
        "CKM 13 block lands on |V_ub|",
        abs(v_ub - TARGET_VUB) < 0.0006,
        f"pred={v_ub:.12f}, target={TARGET_VUB:.12f}",
    )
    ok &= check(
        "A4 tetrahedral axes have dot product -1/3",
        abs(dot12 + 1.0 / 3.0) < 1e-12,
        f"dot={dot12:.12f}",
    )
    ok &= check(
        "A4 pseudoscalar gives sin(delta)=sqrt(8/9)",
        abs(sin_delta - math.sqrt(8.0 / 9.0)) < 1e-12,
        f"sin_delta={sin_delta:.12f}",
    )
    ok &= check(
        "CKM phase is near the observed weak-CP phase",
        abs(delta_ckm - TARGET_DELTA_CKM) < 0.15,
        f"pred={delta_ckm:.12f}, target={TARGET_DELTA_CKM:.12f}",
    )
    ok &= check(
        "Jarlskog invariant is in the observed range",
        abs(j_ckm - TARGET_JARLSKOG) < 0.5e-5,
        f"pred={j_ckm:.12e}, target={TARGET_JARLSKOG:.12e}",
    )

    print("\nInterpretation:")
    print("  The same primitive A4 determinant cell that closed the leading")
    print("  reactor block supplies a compact sub-leading ledger: inverse cell")
    print("  attenuation for solar and CKM 23, positive cell orientation for")
    print("  CKM 13, and the tetrahedral pseudoscalar for weak CP.  This is")
    print("  not yet a full heat-kernel proof of each sub-block; it is the")
    print("  next theorem target with no continuous fitted coefficient.")

    print("\n" + "=" * 78)
    print("INTEGRITY CHECK")
    print("=" * 78)
    print("Paper claim tested:")
    print("  Sub-leading determinant/orientation blocks should account for")
    print("  solar mixing, CKM 23/13, and CP phases using the existing A4")
    print("  geometry rather than new fitted scales.")
    print("\nComputation:")
    print(f"  sin^2 theta12_PMNS = {sin2_solar:.12f}")
    print(f"  |V_cb|             = {v_cb:.12f}")
    print(f"  |V_ub|             = {v_ub:.12f}")
    print(f"  delta_CKM          = {delta_ckm:.12f}")
    print(f"  J                  = {j_ckm:.12e}")
    print(
        "\nRESULT: "
        + ("PASS" if ok else "FAIL")
        + " - sub-leading A4 determinant/orientation block ledger"
    )
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
