#!/usr/bin/env python3
"""
50_orientation_odd_insertion_scan.py
====================================

Orientation-sector scan for the v91 CKM/PMNS matrix campaign.

Script 49 showed that the scalar rho_3 profile insertion builds exact
off-diagonal T* maps but does not choose the two atmospheric conjugates.
This script asks the next, sharper question:

    Does keeping a non-scalar profile orientation -- scalar, antisymmetric
    vector, or symmetric-traceless tensor in the 3 x 3 profile coefficient
    space -- break charged_12/charged_21 degeneracy?

Answer: no.  The profile quadratic forms are identical as matrices, so
every orientation sector, including the orientation-odd antisymmetric
sector, gives equal charged_12 and charged_21 norms.  This rules out
the current single-rho_3 Peter-Weyl/Haar operator family as the source
of the mu/tau ordering.

Dependencies: numpy only.  Reuses scripts 32 and 33 dynamically.
"""

from __future__ import annotations

import importlib.util
import math
from pathlib import Path
import sys
from typing import Dict, List, Tuple

import numpy as np


TOL = 1e-10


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


def profile_form_for(s33, matrix: np.ndarray, left_dims: Tuple[int, ...], right_dims: Tuple[int, ...]) -> np.ndarray:
    return s33.profile_quadratic_form(
        matrix,
        left_dims[0],
        math.prod(left_dims[1:]),
        right_dims[0],
        math.prod(right_dims[1:]),
    )


def operator_forms() -> Dict[str, np.ndarray]:
    s32 = load_module("32_tstar_wavefunction_integrals.py", "tstar_wavefunction_integrals_32")
    s33 = load_module("33_tstar_prefactor_operator.py", "tstar_prefactor_operator_33")
    group = s32.tstar_elements()
    q8 = s32.commutator_subgroup(group)
    charges = s32.quotient_charge_map(group, q8)

    profile = (2, "3", 0)
    probes = {
        "neutral": (profile, (0, "1", 0), (1, "2", 0), (1, "2", 0)),
        "charged_12": (profile, (4, "1", 1), (3, "2", 2), (1, "2", 0)),
        "charged_21": (profile, (4, "1", 2), (3, "2", 1), (1, "2", 0)),
    }
    forms: Dict[str, np.ndarray] = {}
    print("\nExact rho_3 operator profile forms:")
    for name, sectors in probes.items():
        matrix, result = s33.exact_npoint_matrix(s32, sectors, group, charges)
        form = profile_form_for(s33, matrix, result.left_dims, result.right_dims)
        forms[name] = form
        print(
            f"  {name:10s} left={result.left_dims} right={result.right_dims} "
            f"rank={result.rank} ||O||_F={result.frobenius:.12g} "
            f"Tr(A)={np.trace(form).real:.12g}"
        )
    return forms


def vec(mat: np.ndarray) -> np.ndarray:
    return mat.reshape(9).astype(complex)


def normalized(items: List[np.ndarray]) -> np.ndarray:
    basis: List[np.ndarray] = []
    for item in items:
        v = vec(item)
        for b in basis:
            v = v - np.vdot(b, v) * b
        norm = np.linalg.norm(v)
        if norm > 1e-12:
            basis.append(v / norm)
    return np.column_stack(basis)


def profile_subspaces() -> Dict[str, np.ndarray]:
    e = []
    for i in range(3):
        for j in range(3):
            m = np.zeros((3, 3), dtype=float)
            m[i, j] = 1.0
            e.append(m)

    scalar = normalized([np.eye(3)])
    antisymmetric = normalized(
        [
            e[1] - e[3],
            e[2] - e[6],
            e[5] - e[7],
        ]
    )
    symmetric_traceless = normalized(
        [
            np.diag([1.0, -1.0, 0.0]),
            np.diag([1.0, 1.0, -2.0]),
            e[1] + e[3],
            e[2] + e[6],
            e[5] + e[7],
        ]
    )
    full = np.eye(9, dtype=complex)
    return {
        "scalar J=0": scalar,
        "orientation-odd antisymmetric J=1": antisymmetric,
        "symmetric-traceless J=2": symmetric_traceless,
        "full profile space": full,
    }


def subspace_trace(form: np.ndarray, basis: np.ndarray) -> float:
    block = basis.conjugate().T @ form @ basis
    return float(np.trace(block).real)


def main() -> int:
    print("=" * 78)
    print("50_orientation_odd_insertion_scan.py")
    print("=" * 78)
    ok = True

    forms = operator_forms()
    diff = forms["charged_12"] - forms["charged_21"]
    diff_norm = np.linalg.norm(diff)
    charged_norm = np.linalg.norm(forms["charged_12"])
    relative_diff = diff_norm / charged_norm

    print("\nGlobal profile-form comparison:")
    print(f"  ||A_12 - A_21||_F / ||A_12||_F = {relative_diff:.3e}")
    ok &= check(
        "charged_12 and charged_21 profile forms are identical",
        relative_diff < 1e-12,
        f"relative={relative_diff:.3e}",
    )

    print("\nOrientation-sector scan:")
    print("  sector                              dim   c12/c21       c12/neutral    asymmetry")
    max_asymmetry = 0.0
    for name, basis in profile_subspaces().items():
        n = subspace_trace(forms["neutral"], basis)
        c12 = subspace_trace(forms["charged_12"], basis)
        c21 = subspace_trace(forms["charged_21"], basis)
        ratio_12_21 = math.sqrt(c12 / c21) if c21 > TOL else math.nan
        ratio_12_n = math.sqrt(c12 / n) if n > TOL else math.nan
        asymmetry = abs(c12 - c21) / (c12 + c21) if c12 + c21 > TOL else 0.0
        max_asymmetry = max(max_asymmetry, asymmetry)
        print(
            f"  {name:<35s} {basis.shape[1]:3d}   "
            f"{ratio_12_21:<12.9g} {ratio_12_n:<13.9g} {asymmetry:.3e}"
        )

    ok &= check(
        "orientation-odd sector does not break conjugate degeneracy",
        max_asymmetry < 1e-12,
        f"max asymmetry={max_asymmetry:.3e}",
    )
    ok &= check(
        "no orientation sector supplies an O(lambda) channel asymmetry",
        max_asymmetry < 0.01,
        "Cabibbo-sized asymmetry would be O(0.2)",
    )

    print("\nInterpretation:")
    print("  Keeping fixed profile orientations inside the single-rho_3")
    print("  Peter-Weyl/Haar operator family still does not distinguish the")
    print("  two atmospheric conjugates.  The obstruction is basis-independent")
    print("  because the full profile quadratic forms are identical, not merely")
    print("  because a scalar average was taken.")
    print()
    print("  Next mechanism to try: a Schur/GST heavy-sector construction,")
    print("  where the Cabibbo-sized entry is generated as a second-order")
    print("  effective operator rather than as a direct scalar rho_3 overlap.")

    print("\n" + "=" * 78)
    print("INTEGRITY CHECK")
    print("=" * 78)
    print("Paper claim tested:")
    print("  A non-scalar orientation sector might break the mu/tau conjugate")
    print("  degeneracy left by scalar rho_3 averaging.")
    print("\nComputation:")
    print(f"  Full profile-form relative difference = {relative_diff:.3e}")
    print(f"  Largest orientation-sector asymmetry  = {max_asymmetry:.3e}")
    print("\nRESULT: " + ("PASS" if ok else "FAIL") + " - orientation-odd rho_3 scan gives no conjugate splitting")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
