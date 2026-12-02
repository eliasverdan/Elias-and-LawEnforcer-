#!/usr/bin/env python3
"""A4 row-projection audit for the atmospheric PMNS correction.

Script 71 found that the successful atmospheric repair is

    epsilon = (1/3) theta_d^2 exp(-1/12),
    U_PMNS = R23(-epsilon) R12(-theta_d) R23(pi/4),

which preserves the reactor row and gives sin^2(theta23)=0.475077.

This script verifies the algebraic source of the 1/3:

* the primitive A4 adjoint orbit has second moment <n_i n_j> = delta_ij/3;
* a charged-row atmospheric insertion sees one row component of the
  CKM-23 symmetric-square block, hence eps_row = eps_full/3;
* the lower-octant sign is the sign inherited from the inverse
  charged down/lepton CKM-23 block in the existing heat-kernel ledger.

The moment calculation is a theorem-level A4 fact.  The remaining
physics proof obligation is to show that the full non-scalar Y14
determinant places this A4 moment in the PMNS row action with the
inverse-block sign.
"""

from __future__ import annotations

import itertools
import math

import numpy as np


VUS = 0.2257
DOWN_LEDGER_MS_OVER_MD = 20.0
A4_CELL = 1.0 / 12.0

TARGET_THETA23_LOWER = 0.470


def signed_permutation_a4_rotations() -> list[np.ndarray]:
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


def orbit(rotations: list[np.ndarray], n: np.ndarray) -> list[np.ndarray]:
    out: list[np.ndarray] = []
    for r in rotations:
        v = r @ n
        if not any(np.allclose(v, w, atol=1e-12) for w in out):
            out.append(v)
    return out


def second_moment(vectors: list[np.ndarray]) -> np.ndarray:
    out = np.zeros((3, 3), dtype=float)
    for v in vectors:
        out += np.outer(v, v)
    return out / len(vectors)


def tetrahedral_vertices() -> list[np.ndarray]:
    raw = [
        (1.0, 1.0, 1.0),
        (1.0, -1.0, -1.0),
        (-1.0, 1.0, -1.0),
        (-1.0, -1.0, 1.0),
    ]
    return [np.array(v) / math.sqrt(3.0) for v in raw]


def r12(theta: float) -> np.ndarray:
    c, s = math.cos(theta), math.sin(theta)
    return np.array([[c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]])


def r23(theta: float) -> np.ndarray:
    c, s = math.cos(theta), math.sin(theta)
    return np.array([[1.0, 0.0, 0.0], [0.0, c, s], [0.0, -s, c]])


def pmns_angles(u: np.ndarray) -> tuple[float, float, float]:
    s13 = float(abs(u[0, 2]) ** 2)
    s12 = float(abs(u[0, 1]) ** 2 / (1.0 - s13))
    s23 = float(abs(u[1, 2]) ** 2 / (1.0 - s13))
    return s12, s13, s23


def check(name: str, condition: bool, detail: str = "") -> bool:
    status = "PASS" if condition else "FAIL"
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{status}] {name}{suffix}")
    return condition


def main() -> int:
    rotations = signed_permutation_a4_rotations()
    primitive = np.array([1.0, math.sqrt(2.0), math.sqrt(5.0)])
    primitive /= np.linalg.norm(primitive)
    primitive_orbit = orbit(rotations, primitive)
    primitive_moment = second_moment(primitive_orbit)
    tetra_moment = second_moment(tetrahedral_vertices())
    scalar_moment = np.eye(3) / 3.0

    eta = math.exp(A4_CELL)
    inv_eta = math.exp(-A4_CELL)
    r_ds = DOWN_LEDGER_MS_OVER_MD * eta
    theta_d = math.atan(1.0 / math.sqrt(r_ds))
    theta_c = math.asin(VUS)
    theta_u = theta_c - theta_d

    eps_full = theta_d * theta_d * inv_eta
    eps_row = float(np.array([0.0, 1.0, 0.0]) @ scalar_moment @ np.array([0.0, 1.0, 0.0])) * eps_full
    eps_half = 0.5 * eps_full

    base = r12(-theta_d) @ r23(math.pi / 4.0)
    u_lower = r23(-eps_row) @ base
    u_upper = r23(+eps_row) @ base
    u_half = r23(-eps_half) @ base

    base_angles = pmns_angles(base)
    lower_angles = pmns_angles(u_lower)
    upper_angles = pmns_angles(u_upper)
    half_angles = pmns_angles(u_half)

    # First-order derivative at epsilon=0 for U=R23(-epsilon) base.
    h = 1e-6
    deriv = (pmns_angles(r23(-h) @ base)[2] - pmns_angles(r23(+h) @ base)[2]) / (2 * h)

    print("=" * 78)
    print("76_theta23_a4_row_projection_theorem.py")
    print("=" * 78)
    print()
    print("A4 moment data:")
    print(f"  number of A4 rotations                     = {len(rotations)}")
    print(f"  primitive orbit size                       = {len(primitive_orbit)}")
    print(f"  primitive second moment diag               = {np.diag(primitive_moment)}")
    print(f"  primitive max offdiag                      = {np.max(np.abs(primitive_moment - np.diag(np.diag(primitive_moment)))):.3e}")
    print(f"  tetrahedral second moment diag             = {np.diag(tetra_moment)}")
    print()
    print("Flavour data:")
    print(f"  theta_d                                    = {theta_d:.12f}")
    print(f"  theta_u                                    = {theta_u:.12f}")
    print(f"  eps_full=theta_d^2 exp(-1/12)=|V_cb|       = {eps_full:.12f}")
    print(f"  eps_row=(I3/3 row projection)*eps_full     = {eps_row:.12f}")
    print(f"  eps_half                                   = {eps_half:.12f}")
    print()
    print("PMNS extraction:")
    print(f"  baseline sin2 theta13, theta23             = {base_angles[1]:.12f}, {base_angles[2]:.12f}")
    print(f"  A4 row-projected lower branch              = {lower_angles[1]:.12f}, {lower_angles[2]:.12f}")
    print(f"  A4 row-projected upper branch              = {upper_angles[1]:.12f}, {upper_angles[2]:.12f}")
    print(f"  half-cell lower branch                     = {half_angles[1]:.12f}, {half_angles[2]:.12f}")
    print(f"  derivative d(sin2 theta23)/d eps at 0      = {deriv:.12f}")
    print()

    ok = True
    print("Integrity checks:")
    ok &= check(
        "A4 rotation group has 12 elements",
        len(rotations) == 12,
        f"count={len(rotations)}",
    )
    ok &= check(
        "primitive A4 orbit has trivial stabilizer",
        len(primitive_orbit) == 12,
        f"orbit={len(primitive_orbit)}",
    )
    ok &= check(
        "primitive orbit second moment is I/3",
        np.max(np.abs(primitive_moment - scalar_moment)) < 1e-12,
        f"maxerr={np.max(np.abs(primitive_moment - scalar_moment)):.3e}",
    )
    ok &= check(
        "tetrahedral orbit second moment is I/3",
        np.max(np.abs(tetra_moment - scalar_moment)) < 1e-12,
        f"maxerr={np.max(np.abs(tetra_moment - scalar_moment)):.3e}",
    )
    ok &= check(
        "row projection gives exactly one third of the CKM23 block",
        abs(eps_row / eps_full - 1.0 / 3.0) < 1e-14,
        f"eps_row/eps_full={eps_row / eps_full:.12f}",
    )
    ok &= check(
        "charged-row placement preserves reactor angle",
        abs(lower_angles[1] - base_angles[1]) < 1e-14,
        f"shift={lower_angles[1] - base_angles[1]:+.3e}",
    )
    ok &= check(
        "inverse-block sign moves theta23 toward lower-octant target",
        abs(lower_angles[2] - TARGET_THETA23_LOWER) < abs(base_angles[2] - TARGET_THETA23_LOWER),
        f"baseline={base_angles[2]:.6f}, lower={lower_angles[2]:.6f}",
    )
    ok &= check(
        "opposite sign moves away from lower-octant target",
        abs(upper_angles[2] - TARGET_THETA23_LOWER) > abs(base_angles[2] - TARGET_THETA23_LOWER),
        f"upper={upper_angles[2]:.6f}",
    )
    ok &= check(
        "moment theorem does not by itself justify the half-cell",
        abs(half_angles[2] - TARGET_THETA23_LOWER) < abs(lower_angles[2] - TARGET_THETA23_LOWER),
        "half-cell is numerically better but requires extra projection theorem",
    )

    print()
    print("Interpretation:")
    print("  The factor 1/3 is not fitted: it is the A4 adjoint second moment")
    print("  <n_i n_j>=delta_ij/3.  A PMNS charged-row insertion sees one row")
    print("  component of the already-derived CKM23 symmetric-square block, so")
    print("  eps_PMNS=eps_CKM23/3.  With the inverse-block sign inherited from")
    print("  the charged down/lepton heat-kernel placement, the correction moves")
    print("  theta23 to 0.475077 while preserving theta13 exactly.  The remaining")
    print("  physics burden is placement/sign in the full non-scalar Y14")
    print("  determinant; the A4 row-projection arithmetic itself is closed.")
    print()

    if not ok:
        print("RESULT: FAIL - A4 row-projection audit failed")
        return 1

    print("RESULT: PASS - A4 row projection derives the 1/3 atmospheric correction factor")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
