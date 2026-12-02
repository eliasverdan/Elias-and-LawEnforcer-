#!/usr/bin/env python3
"""
57_subleading_a4_heat_kernel_blocks.py
======================================

Heat-kernel sign, orientation, and sector-placement audit for the
sub-leading A4 blocks in the non-scalar Y^14 determinant.

Scripts 54--56 left one sharp proof obligation: the same primitive A4
cell that fixes the leading Schur/A4 threshold must be placed inside
the full non-scalar Y^14 determinant with the correct heat-kernel sign
for each sub-leading flavour block.

The local model for every sector block is the chiral Dirac square

    D_s(lambda,n) = [[ lambda P_s, C_s(n)^* ],
                     [ C_s(n),   -lambda P_s ]]

with C_s(n)=n_a sigma_a U_s after projection to the relevant T* sector.
The anticommutation with the unperturbed chirality gives

    D_s(lambda,n)^2 = (lambda^2 P_s + C_s(n)^* C_s(n)) on each side,

so a direct determinant cell contributes a positive logarithm.  An
inverse Schur/resolvent placement contributes the same local positive
square in the denominator, hence the opposite logarithmic sign.  The
primitive A4 quotient cell has absolute logarithmic weight 1/12.

The sector placements checked here are:

  solar PMNS (conditional observable assignment, not an operator theorem):
      pseudo-Dirac neutrino inverse-Schur arithmetic, A4 scalar moment I/3,
      coefficient -1/12, giving exp(-1/12)/3. SC305 proves that this scalar
      moment cannot generate the required 3_s Majorana bridge.

  CKM 23:
      charged down/lepton symmetric-square block, inverse determinant
      cell, coefficient -1/12, giving theta_d^2 exp(-1/12).

  CKM 13:
      mixed up/down commutator block, direct determinant cell,
      coefficient +1/12, giving theta_d theta_u exp(+1/12).

  weak CP:
      anti-Hermitian commutator/orientation block, positive A4
      pseudoscalar orientation, giving sin(delta)=sqrt(8/9) and
      positive J in the standard CKM convention.
"""

from __future__ import annotations

from dataclasses import dataclass
import itertools
import math

import numpy as np


VUS = 0.2257
TARGET_SIN2_THETA12_PMNS = 0.307
TARGET_VCB = 0.0410
TARGET_VUB = 0.00382
TARGET_DELTA_CKM = 1.196
TARGET_JARLSKOG = 3.0e-5
DOWN_LEDGER_MS_OVER_MD = 20.0
A4_CELL = 1.0 / 12.0
TOL = 1e-12


@dataclass(frozen=True)
class BlockPlacement:
    name: str
    sector: str
    orientation: str
    heat_kernel_placement: str
    coefficient: float | None
    formula: str
    value: float
    target: float | None = None


def check(name: str, condition: bool, detail: str = "") -> bool:
    status = "PASS" if condition else "FAIL"
    suffix = f" -- {detail}" if detail else ""
    print(f"[{status}] {name}{suffix}")
    return condition


def signed_permutation_a4_rotations() -> list[np.ndarray]:
    """Return the 12 rotation matrices preserving the tetrahedron."""
    raw_vertices = {
        (1, 1, 1),
        (1, -1, -1),
        (-1, 1, -1),
        (-1, -1, 1),
    }
    rotations: list[np.ndarray] = []
    for perm in itertools.permutations(range(3)):
        for signs in itertools.product((-1, 1), repeat=3):
            mat = np.zeros((3, 3), dtype=float)
            for row, col in enumerate(perm):
                mat[row, col] = signs[row]
            if round(np.linalg.det(mat)) != 1:
                continue
            image = {tuple(int(round(x)) for x in mat @ np.array(v)) for v in raw_vertices}
            if image == raw_vertices:
                rotations.append(mat)
    return rotations


def tetrahedral_vertices() -> list[np.ndarray]:
    raw = [
        (1.0, 1.0, 1.0),
        (1.0, -1.0, -1.0),
        (-1.0, 1.0, -1.0),
        (-1.0, -1.0, 1.0),
    ]
    return [np.array(v) / math.sqrt(3.0) for v in raw]


def orbit(rotations: list[np.ndarray], n: np.ndarray) -> list[np.ndarray]:
    out: list[np.ndarray] = []
    for r in rotations:
        v = r @ n
        if not any(np.allclose(v, w, atol=TOL) for w in out):
            out.append(v)
    return out


def stabilizer_size(rotations: list[np.ndarray], n: np.ndarray) -> int:
    return sum(1 for r in rotations if np.allclose(r @ n, n, atol=TOL))


def orbit_projector_average(rotations: list[np.ndarray], n: np.ndarray) -> np.ndarray:
    avg = np.zeros((3, 3), dtype=float)
    for r in rotations:
        v = r @ n
        avg += np.outer(v, v)
    return avg / len(rotations)


def tetrahedral_second_moment() -> np.ndarray:
    avg = np.zeros((3, 3), dtype=float)
    for v in tetrahedral_vertices():
        avg += np.outer(v, v)
    return avg / 4.0


def chiral_block_square(lambda_value: float, coupling: float) -> tuple[np.ndarray, np.ndarray]:
    block = np.array(
        [
            [lambda_value, coupling],
            [coupling, -lambda_value],
        ],
        dtype=float,
    )
    return block, block @ block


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


def main() -> int:
    print("=" * 78)
    print("57_subleading_a4_heat_kernel_blocks.py")
    print("=" * 78)
    ok = True

    eta = math.exp(A4_CELL)
    inv_eta = math.exp(-A4_CELL)
    r_ds = DOWN_LEDGER_MS_OVER_MD * eta
    theta_d = math.atan(1.0 / math.sqrt(r_ds))
    theta_c = math.asin(VUS)
    theta_u = theta_c - theta_d

    sin2_solar = inv_eta / 3.0
    v_cb = theta_d * theta_d * inv_eta
    v_ub = theta_d * theta_u * eta

    vertices = tetrahedral_vertices()
    dot12 = float(np.dot(vertices[0], vertices[1]))
    sin_delta = float(np.linalg.norm(np.cross(vertices[0], vertices[1])))
    delta_ckm = math.acos(1.0 / 3.0)
    cp_orientation = float(np.dot(np.cross(vertices[0], vertices[1]), vertices[2]))
    v_ckm = ckm_standard(VUS, v_cb, v_ub, delta_ckm)
    j_ckm = jarlskog(v_ckm)

    rotations = signed_permutation_a4_rotations()
    primitive = np.array([1.0, math.sqrt(2.0), math.sqrt(5.0)])
    primitive = primitive / np.linalg.norm(primitive)
    primitive_orbit = orbit(rotations, primitive)
    primitive_stabilizer = stabilizer_size(rotations, primitive)
    primitive_second_moment = orbit_projector_average(rotations, primitive)
    tetra_second_moment = tetrahedral_second_moment()

    lambda_value = 3.5
    coupling = 0.2
    _, square = chiral_block_square(lambda_value, coupling)
    expected_square = (lambda_value * lambda_value + coupling * coupling) * np.eye(2)
    direct_log = 0.5 * math.log1p((coupling * coupling) / (lambda_value * lambda_value))
    inverse_log = -direct_log

    placements = [
        BlockPlacement(
            name="solar PMNS 12",
            sector="conditional neutrino pseudo-Dirac inverse-Schur assignment",
            orientation="A4 adjoint scalar second moment I_3/3",
            heat_kernel_placement="inverse determinant cell",
            coefficient=-A4_CELL,
            formula="sin^2(theta12_PMNS)=exp(-1/12)/3",
            value=sin2_solar,
            target=TARGET_SIN2_THETA12_PMNS,
        ),
        BlockPlacement(
            name="CKM 23",
            sector="charged down/lepton symmetric-square left block",
            orientation="center-even A4 symmetric square of the leading rho_3 Schur channel",
            heat_kernel_placement="inverse determinant cell",
            coefficient=-A4_CELL,
            formula="|V_cb|=theta_d^2 exp(-1/12)",
            value=v_cb,
            target=TARGET_VCB,
        ),
        BlockPlacement(
            name="CKM 13",
            sector="mixed up/down commutator left block",
            orientation="mixed primitive A4 cell between down Schur and residual up rotations",
            heat_kernel_placement="direct determinant cell",
            coefficient=A4_CELL,
            formula="|V_ub|=theta_d theta_u exp(+1/12)",
            value=v_ub,
            target=TARGET_VUB,
        ),
        BlockPlacement(
            name="weak CP",
            sector="anti-Hermitian CKM commutator/orientation block",
            orientation="positive A4 tetrahedral pseudoscalar",
            heat_kernel_placement="orientation phase, not a real logarithmic mass cell",
            coefficient=None,
            formula="delta=arccos(1/3), J>0",
            value=j_ckm,
            target=TARGET_JARLSKOG,
        ),
    ]

    print("\nLocal heat-kernel sign model:")
    print("  D_s(lambda,n) = [[lambda P_s, C_s(n)^*], [C_s(n), -lambda P_s]]")
    print("  direct cell coefficient                  = +1/12")
    print("  inverse Schur/resolvent coefficient      = -1/12")
    print(f"  sample D_s^2 off-diagonal norm           = {np.linalg.norm(square - expected_square):.3e}")
    print(f"  sample direct determinant logarithm       = {direct_log:.12e}")
    print(f"  sample inverse determinant logarithm      = {inverse_log:.12e}")

    print("\nA4 orientation normalization:")
    print(f"  |A4| from signed tetrahedral rotations    = {len(rotations)}")
    print(f"  primitive stabilizer                      = {primitive_stabilizer}")
    print(f"  primitive orbit size                      = {len(primitive_orbit)}")
    print(f"  primitive logarithmic cell                = {A4_CELL:.12f}")
    print(f"  ||primitive second moment - I/3||_F       = {np.linalg.norm(primitive_second_moment - np.eye(3)/3.0):.3e}")
    print(f"  ||tetrahedral second moment - I/3||_F     = {np.linalg.norm(tetra_second_moment - np.eye(3)/3.0):.3e}")

    print("\nInherited leading inputs:")
    print(f"  exp(+1/12)                                = {eta:.12f}")
    print(f"  exp(-1/12)                                = {inv_eta:.12f}")
    print(f"  r_ds=20 exp(1/12)                         = {r_ds:.12f}")
    print(f"  theta_d                                   = {theta_d:.12f} rad")
    print(f"  theta_d                                   = {math.degrees(theta_d):.12f} deg")
    print(f"  theta_u                                   = {theta_u:.12f} rad")
    print(f"  theta_u                                   = {math.degrees(theta_u):.12f} deg")

    print("\nSub-leading block placements:")
    for block in placements:
        coeff = "phase" if block.coefficient is None else f"{block.coefficient:+.12f}"
        target = "n/a" if block.target is None else f"{block.target:.12g}"
        print(f"  {block.name}:")
        print(f"    sector       = {block.sector}")
        print(f"    orientation  = {block.orientation}")
        print(f"    placement    = {block.heat_kernel_placement}")
        print(f"    coefficient  = {coeff}")
        print(f"    formula      = {block.formula}")
        print(f"    value        = {block.value:.12g}")
        print(f"    target       = {target}")

    print("\nCP orientation:")
    print(f"  tetrahedral axis dot product              = {dot12:.12f}")
    print(f"  sin(delta_CKM) from oriented area         = {sin_delta:.12f}")
    print(f"  positive triple orientation              = {cp_orientation:.12f}")
    print(f"  delta_CKM=arccos(1/3)                    = {delta_ckm:.12f} rad")
    print(f"  Jarlskog                                  = {j_ckm:.12e}")

    print("\nIntegrity checks:")
    ok &= check(
        "chiral Y14 sector block squares to a positive diagonal operator",
        np.linalg.norm(square - expected_square) < TOL,
        f"norm={np.linalg.norm(square - expected_square):.3e}",
    )
    ok &= check(
        "direct determinant cell has positive heat-kernel logarithm",
        direct_log > 0.0,
        f"direct={direct_log:.3e}",
    )
    ok &= check(
        "inverse Schur/resolvent placement has the opposite logarithmic sign",
        inverse_log < 0.0 and abs(inverse_log + direct_log) < TOL,
        f"inverse={inverse_log:.3e}",
    )
    ok &= check("finite orientation quotient has order |A4|=12", len(rotations) == 12)
    ok &= check(
        "primitive A4 orientation has trivial stabilizer and weight 1/12",
        primitive_stabilizer == 1 and len(primitive_orbit) == 12,
        f"stabilizer={primitive_stabilizer}, orbit={len(primitive_orbit)}",
    )
    ok &= check(
        "A4 primitive orbit average reproduces I_3/3",
        np.linalg.norm(primitive_second_moment - np.eye(3) / 3.0) < TOL,
    )
    ok &= check(
        "tetrahedral vertex second moment also reproduces I_3/3",
        np.linalg.norm(tetra_second_moment - np.eye(3) / 3.0) < TOL,
    )
    ok &= check(
        "conditional solar arithmetic uses the assigned inverse coefficient -1/12",
        placements[0].coefficient == -A4_CELL and abs(sin2_solar - TARGET_SIN2_THETA12_PMNS) < 0.015,
        f"pred={sin2_solar:.12f}",
    )
    ok &= check(
        "CKM 23 block uses inverse coefficient -1/12 in charged sector",
        placements[1].coefficient == -A4_CELL and abs(v_cb - TARGET_VCB) < 0.003,
        f"pred={v_cb:.12f}",
    )
    ok &= check(
        "CKM 13 block uses direct coefficient +1/12 in mixed sector",
        placements[2].coefficient == A4_CELL and abs(v_ub - TARGET_VUB) < 0.0006,
        f"pred={v_ub:.12f}",
    )
    ok &= check(
        "A4 pseudoscalar orientation is positive in the chosen CKM convention",
        cp_orientation > 0.0 and j_ckm > 0.0,
        f"orientation={cp_orientation:.12f}, J={j_ckm:.3e}",
    )
    ok &= check(
        "A4 pseudoscalar gives sin(delta)=sqrt(8/9)",
        abs(sin_delta - math.sqrt(8.0 / 9.0)) < TOL,
        f"sin_delta={sin_delta:.12f}",
    )
    ok &= check(
        "CKM phase and Jarlskog remain in the observed range",
        abs(delta_ckm - TARGET_DELTA_CKM) < 0.15 and abs(j_ckm - TARGET_JARLSKOG) < 0.5e-5,
        f"delta={delta_ckm:.12f}, J={j_ckm:.12e}",
    )

    print("\nInterpretation:")
    print("  The heat-kernel square fixes the real determinant sign locally:")
    print("  direct non-scalar Y14 cells carry +1/12, while inverse")
    print("  Schur/resolvent placements carry -1/12.  With the canonical A4")
    print("  quotient normalization, the solar formula has the assigned inverse")
    print("  sign arithmetically.  SC305 shows that I3/3 does not construct its")
    print("  Majorana 3_s operator.  CKM 23 is assigned to the charged")
    print("  symmetric-square inverse sector, CKM 13 in the direct mixed")
    print("  up/down sector, and weak CP in the positive A4 pseudoscalar")
    print("  orientation sector.")

    print("\n" + "=" * 78)
    print("INTEGRITY CHECK")
    print("=" * 78)
    print("Paper claim tested:")
    print("  The listed formulas have definite local sign arithmetic.  Their")
    print("  operator placements are separate proof obligations; the solar")
    print("  placement is explicitly obstructed in the common-channel ansatz.")
    print("\nComputation:")
    print(f"  solar coefficient = -1/12, value = {sin2_solar:.12f}")
    print(f"  CKM 23 coefficient = -1/12, value = {v_cb:.12f}")
    print(f"  CKM 13 coefficient = +1/12, value = {v_ub:.12f}")
    print(f"  CP orientation positive, delta = {delta_ckm:.12f}, J = {j_ckm:.12e}")
    print(
        "\nRESULT: "
        + ("PASS" if ok else "FAIL")
        + " - sub-leading A4 sign arithmetic audited; placements remain conditional"
    )
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
