#!/usr/bin/env python3
"""
54_a4_determinant_block_identification.py
========================================

Historical audit of the primitive A4 quotient weight 1/12.

SC305 corrects this script's original non-scalar-block interpretation. For
the displayed common-channel operator C(n)=(n_a sigma_a)U, the Pauli square is
|n|^2 U^dagger U and has no trace-free symmetric orientation coefficient.
The n n^T object below is therefore an externally retained orientation
moment, not C(n)^dagger C(n). The group-order, orbit, second-moment, and
quotient-weight computations remain valid; identification of a non-scalar
Dirac block does not.

Scripts 52--53 asked whether a full-operator block could be both non-scalar
in the Y14 self-dual/adjoint orientation leg and normalized by one primitive
orbit of T*/{+/-1}=A4. This script correctly establishes the latter fact for
an external primitive orientation: its stabilizer is trivial and its
quotient-measure weight is 1/12. It does not establish the former.

The A4 orbit average obeys

    (1/12) sum_{R in A4} R n n^T R^T = I_3/3,

the same second moment used in script 39's SU(2)_+ Haar orientation
normalization. This validates the scalar moment and the cell weight only.

Dependencies: numpy only.  Reuses scripts 32, 33, and 52 dynamically.
"""

from __future__ import annotations

import importlib.util
import math
from pathlib import Path
import sys
from typing import Iterable, List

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


def mat_close(a: np.ndarray, b: np.ndarray, tol: float = TOL) -> bool:
    return np.allclose(a, b, atol=tol)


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
        if not any(mat_close(r, x) for x in rotations):
            rotations.append(r)
    return rotations


def stabilizer_size(rotations: Iterable[np.ndarray], n: np.ndarray) -> int:
    return sum(1 for r in rotations if mat_close(r @ n, n))


def orbit(rotations: Iterable[np.ndarray], n: np.ndarray) -> List[np.ndarray]:
    out: List[np.ndarray] = []
    for r in rotations:
        v = r @ n
        if not any(mat_close(v, w) for w in out):
            out.append(v)
    return out


def orbit_projector_average(rotations: Iterable[np.ndarray], n: np.ndarray) -> np.ndarray:
    rotations = list(rotations)
    avg = np.zeros((3, 3), dtype=float)
    for r in rotations:
        v = r @ n
        avg += np.outer(v, v)
    return avg / len(rotations)


def pauli_square(n: np.ndarray) -> np.ndarray:
    sig = pauli()
    insertion = sum(float(n[a]) * sig[a] for a in range(3))
    return insertion.conjugate().T @ insertion


def exact_rho3_ranks() -> tuple[int, int, int]:
    s52 = load_module("52_schur_rank_one_coupling_derivation.py", "schur_rank_one_52")
    rank_n, rank_12, rank_21, _, _ = s52.exact_rho3_ranks()
    return rank_n, rank_12, rank_21


def main() -> int:
    print("=" * 78)
    print("54_a4_determinant_block_identification.py")
    print("=" * 78)
    ok = True

    s32 = load_module("32_tstar_wavefunction_integrals.py", "tstar_wavefunction_integrals_32")
    group = s32.tstar_elements()
    rotations = unique_rotations(group)
    center = [g for g in group if mat_close(g, np.eye(2)) or mat_close(g, -np.eye(2))]

    primitive = np.array([1.0, math.sqrt(2.0), math.sqrt(5.0)])
    primitive = primitive / np.linalg.norm(primitive)
    axis = np.array([1.0, 0.0, 0.0])
    tetrahedral_vertex = np.array([1.0, 1.0, 1.0])
    tetrahedral_vertex = tetrahedral_vertex / np.linalg.norm(tetrahedral_vertex)

    primitive_orbit = orbit(rotations, primitive)
    primitive_stabilizer = stabilizer_size(rotations, primitive)
    axis_orbit = orbit(rotations, axis)
    vertex_orbit = orbit(rotations, tetrahedral_vertex)
    projector_avg = orbit_projector_average(rotations, primitive)
    nonscalar_avg = projector_avg - np.eye(3) / 3.0

    p_square = pauli_square(primitive)
    p_eigs = np.linalg.eigvalsh(0.5 * (p_square + p_square.conjugate().T)).real

    rank_n, rank_12, rank_21 = exact_rho3_ranks()
    primitive_weight = 1.0 / len(rotations)
    threshold = math.exp(primitive_weight)

    print("\nFinite orientation orbit:")
    print(f"  |T*|                                      = {len(group)}")
    print(f"  center elements acting trivially on adjoint = {len(center)}")
    print(f"  unique adjoint rotations |T*/center|      = {len(rotations)}")
    print(f"  primitive stabilizer in A4                = {primitive_stabilizer}")
    print(f"  primitive orbit size                      = {len(primitive_orbit)}")
    print(f"  axis orbit size (non-primitive check)     = {len(axis_orbit)}")
    print(f"  tetrahedral-vertex orbit size check       = {len(vertex_orbit)}")
    print(f"  primitive quotient weight                 = {primitive_weight:.12f}")
    print()

    print("External orientation moment versus the Pauli/Schur square:")
    print("  C(n) = n_a sigma_a U_rho3")
    print("  raw n n^T is an external coefficient-space moment, not C(n)^dagger C(n)")
    print(f"  Pauli square eigenvalues                  = {tuple(float(x) for x in p_eigs)}")
    print(f"  ||(1/12) sum_R R n n^T R^T - I/3||_F      = {np.linalg.norm(projector_avg - np.eye(3)/3.0):.3e}")
    print(f"  ||A4 average of trace-free non-scalar||_F = {np.linalg.norm(nonscalar_avg):.3e}")
    print()

    print("Rank-one heavy-channel compatibility:")
    print(f"  neutral rho_3 four-point rank             = {rank_n}")
    print(f"  charged_12 rho_3 four-point rank          = {rank_12}")
    print(f"  charged_21 rho_3 four-point rank          = {rank_21}")
    print()

    print("Threshold carried by one primitive block:")
    print(f"  log threshold coefficient                 = 1/12 = {primitive_weight:.12f}")
    print(f"  exp(1/12)                                 = {threshold:.12f}")

    print("\nIntegrity checks:")
    ok &= check("|T*|=24", len(group) == 24)
    ok &= check("center has two elements +/-1", len(center) == 2)
    ok &= check("adjoint orientation quotient has order 12", len(rotations) == 12)
    ok &= check(
        "the selected orientation is primitive",
        primitive_stabilizer == 1 and len(primitive_orbit) == 12,
        f"stabilizer={primitive_stabilizer}, orbit={len(primitive_orbit)}",
    )
    ok &= check(
        "special high-symmetry directions would not give the primitive coefficient",
        len(axis_orbit) < 12 and len(vertex_orbit) < 12,
        f"axis={len(axis_orbit)}, vertex={len(vertex_orbit)}",
    )
    ok &= check(
        "A4 orbit average reproduces the SU(2)+ Haar second moment I/3",
        np.linalg.norm(projector_avg - np.eye(3) / 3.0) < 1e-12,
    )
    ok &= check(
        "the trace-free part of the external orientation moment averages to zero",
        np.linalg.norm(nonscalar_avg) < 1e-12,
    )
    ok &= check(
        "Pauli/Weitzenbock square is positive and canonically normalized",
        np.allclose(p_eigs, np.array([1.0, 1.0]), atol=1e-12),
        f"eigs={tuple(float(x) for x in p_eigs)}",
    )
    ok &= check(
        "rho_3 heavy Schur maps are rank one",
        (rank_n, rank_12, rank_21) == (1, 1, 1),
        f"ranks={(rank_n, rank_12, rank_21)}",
    )
    ok &= check(
        "primitive logarithmic coefficient is 1/12",
        abs(primitive_weight - 1.0 / 12.0) < 1e-15,
        f"weight={primitive_weight:.12f}",
    )

    print("\nAdjudicated block status (SC305):")
    print("  The center-even quotient has A4=T*/{+/-1}, and a primitive")
    print("  orientation has one-cell weight 1/12.  However, the common-channel")
    print("  Pauli/Schur square is scalar in orientation: C(n)^dagger C(n)=")
    print("  |n|^2 U_rho3^dagger U_rho3.  This script therefore audits the")
    print("  quotient weight only; it does not identify a non-scalar 3_s block.")

    print("\n" + "=" * 78)
    print("INTEGRITY CHECK")
    print("=" * 78)
    print("Paper claim tested:")
    print("  A primitive center-even orientation cell has quotient weight 1/12;")
    print("  whether an operator channel carries a non-scalar tensor is separate.")
    print("\nComputation:")
    print("  sector = center-even charged rho_3 quotient cell")
    print(f"  primitive A4 orbit size = {len(primitive_orbit)}")
    print(f"  coefficient = {primitive_weight:.12f}")
    print(f"  exp(coefficient) = {threshold:.12f}")
    print(
        "\nRESULT: "
        + ("PASS" if ok else "FAIL")
        + " - primitive A4 quotient weight audited (non-scalar claim superseded by SC305)"
    )
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
