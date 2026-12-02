#!/usr/bin/env python3
"""
52_schur_rank_one_coupling_derivation.py
========================================

Rank-one Schur coupling audit for the v91 CKM/PMNS campaign.

Scripts 49--51 identify the viable bypass around the direct scalar
rho_3 obstruction: CKM/PMNS mixing should be a second-order
Schur-complement/GST effect, not a direct off-diagonal overlap.

This script derives the geometric-mean Schur coupling relation from
the structure already present in the exact Y14/T* operator maps:

  * the rho_3 T* four-point maps are rank one;
  * a rank-one heavy-channel coupling vector v=(x_d,x_s) gives
        Delta M = v v^dagger / M0;
  * if its diagonal entries are the light down-sector entries
        |x_d|^2/M0 = m_d, |x_s|^2/M0 = m_s,
    then the off-diagonal entry is forced to be
        x_d x_s^*/M0 = sqrt(m_d m_s) e^{i phi}.

Thus the GST geometric mean is not an independent fit once the heavy
Schur channel is rank one and its diagonal components are the already
fixed down-sector entries.  The remaining theorem target is to identify
this rank-one heavy channel with the non-scalar Y14/T* operator measure
and to derive the small threshold correction audited in script 53.

Dependencies: numpy only.  Reuses scripts 32 and 33 dynamically.
"""

from __future__ import annotations

import importlib.util
import math
from pathlib import Path
import sys
from typing import Tuple

import numpy as np


TOL = 1e-10
DOWN_GJ_RATIO = 180.0
GEORGI_JARLSKOG_FACTOR = 9.0


def load_module(filename: str, module_name: str):
    path = Path(__file__).with_name(filename)
    spec = importlib.util.spec_from_file_location(module_name, path)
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


def exact_rho3_ranks() -> Tuple[int, int, int, Tuple[float, ...], Tuple[float, ...]]:
    s32 = load_module("32_tstar_wavefunction_integrals.py", "tstar_wavefunction_integrals_32")
    s33 = load_module("33_tstar_prefactor_operator.py", "tstar_prefactor_operator_33")
    group = s32.tstar_elements()
    q8 = s32.commutator_subgroup(group)
    charges = s32.quotient_charge_map(group, q8)
    profile = (2, "3", 0)
    neutral = (profile, (0, "1", 0), (1, "2", 0), (1, "2", 0))
    charged_12 = (profile, (4, "1", 1), (3, "2", 2), (1, "2", 0))
    charged_21 = (profile, (4, "1", 2), (3, "2", 1), (1, "2", 0))
    _, r0 = s33.exact_npoint_matrix(s32, neutral, group, charges)
    _, r12 = s33.exact_npoint_matrix(s32, charged_12, group, charges)
    _, r21 = s33.exact_npoint_matrix(s32, charged_21, group, charges)
    return r0.rank, r12.rank, r21.rank, r12.singular_values, r21.singular_values


def mixing_angle_2x2(mat: np.ndarray) -> float:
    a = float(mat[0, 0].real)
    d = float(mat[1, 1].real)
    b = abs(mat[0, 1])
    return 0.5 * math.atan2(2.0 * b, d - a)


def main() -> int:
    print("=" * 78)
    print("52_schur_rank_one_coupling_derivation.py")
    print("=" * 78)
    ok = True

    rank_n, rank_12, rank_21, sv12, sv21 = exact_rho3_ranks()
    print("\nExact Y14/T* rho_3 operator ranks:")
    print(f"  neutral rank      = {rank_n}")
    print(f"  charged_12 rank   = {rank_12}; singular values = {sv12}")
    print(f"  charged_21 rank   = {rank_21}; singular values = {sv21}")
    ok &= check("neutral rho_3 operator map is rank one", rank_n == 1)
    ok &= check("charged_12 rho_3 operator map is rank one", rank_12 == 1)
    ok &= check("charged_21 rho_3 operator map is rank one", rank_21 == 1)

    ms_over_md = DOWN_GJ_RATIO / GEORGI_JARLSKOG_FACTOR
    md = 1.0 / ms_over_md
    ms = 1.0
    m0 = 137.0
    phase = 0.37
    xd = math.sqrt(m0 * md)
    xs = math.sqrt(m0 * ms) * complex(math.cos(phase), math.sin(phase))
    v = np.array([[xd], [xs]], dtype=complex)
    delta_m = (v @ v.conjugate().T) / m0
    gst = delta_m - md * np.eye(2)
    theta = mixing_angle_2x2(gst)
    expected_offdiag = math.sqrt(md * ms)

    print("\nRank-one Schur coupling:")
    print(f"  m_s/m_d from v91 down ledger       = {ms_over_md:.12f}")
    print(f"  choose M0/m_s                      = {m0:.12f}")
    print(f"  |x_d|^2/M0                         = {abs(xd)**2 / m0:.12f}")
    print(f"  |x_s|^2/M0                         = {abs(xs)**2 / m0:.12f}")
    print(f"  |x_d x_s^*|/M0                     = {abs(delta_m[0, 1]):.12f}")
    print(f"  sqrt(m_d m_s)                      = {expected_offdiag:.12f}")
    print(f"  theta_GST after subtracting m_d I  = {theta:.12f}")
    print("  Delta M =")
    print(np.array2string(delta_m, precision=6, suppress_small=True))

    ok &= check(
        "rank-one Schur diagonal entries reproduce m_d and m_s",
        abs(delta_m[0, 0].real - md) < TOL and abs(delta_m[1, 1].real - ms) < TOL,
    )
    ok &= check(
        "rank-one Schur off-diagonal is forced to sqrt(m_d m_s)",
        abs(abs(delta_m[0, 1]) - expected_offdiag) < TOL,
    )
    ok &= check(
        "Schur/GST angle is independent of the arbitrary heavy scale",
        abs(theta - math.atan(math.sqrt(md / ms))) < TOL,
    )

    print("\nInterpretation:")
    print("  Once the heavy Schur channel is rank one, the GST geometric mean")
    print("  follows algebraically from its diagonal components.  The exact")
    print("  rho_3 T* maps already have rank one, so the remaining physics")
    print("  theorem is not the GST relation itself; it is the identification")
    print("  of the relevant non-scalar heavy channel and its diagonal entries")
    print("  with the down-sector masses.")

    print("\n" + "=" * 78)
    print("INTEGRITY CHECK")
    print("=" * 78)
    print("Paper claim tested:")
    print("  The Schur heavy-sector couplings should derive the GST geometric")
    print("  mean rather than introduce a new fitted off-diagonal entry.")
    print("\nComputation:")
    print(f"  |x_d x_s^*|/M0 = {abs(delta_m[0, 1]):.12f}")
    print(f"  sqrt(m_d m_s)  = {expected_offdiag:.12f}")
    print("\nRESULT: " + ("PASS" if ok else "FAIL") + " - rank-one Schur channel derives GST coupling relation")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
