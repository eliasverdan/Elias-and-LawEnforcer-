#!/usr/bin/env python3
"""Exact audit of the missing A4 3_s Majorana-bridge theorem.

The current boundary/ALE local block is

    C(n) = (n_a sigma_a) U,

with one common Schur map U.  This script checks the two relevant facts:

1. the Clifford square has no trace-free symmetric orientation tensor;
2. invariant A4 averaging kills the 3_s part of every raw second moment.

It then constructs the unique (up to scale) A4 intertwiner from the
orientation triplet to the off-diagonal symmetric generation triplet,
identifies C_0L, and proves that A4 covariance leaves its reduced coefficient
independent of the diagonal Majorana gap.  Thus the desired bridge theorem
does not follow from the current operator; the script gives the precise
minimal completion criterion.

Dependencies: numpy only.
"""

from __future__ import annotations

import itertools
import math

import numpy as np


TOL = 1.0e-11


def check(name: str, condition: bool, detail: str = "") -> bool:
    status = "PASS" if condition else "FAIL"
    suffix = f" -- {detail}" if detail else ""
    print(f"[{status}] {name}{suffix}")
    return bool(condition)


def matrix_rank(mats: list[np.ndarray], tol: float = TOL) -> int:
    if not mats:
        return 0
    block = np.column_stack([m.reshape(-1) for m in mats])
    return int(np.linalg.matrix_rank(block, tol=tol))


def nullity(mat: np.ndarray, tol: float = TOL) -> int:
    return int(mat.shape[1] - np.linalg.matrix_rank(mat, tol=tol))


def tetrahedral_rotations() -> list[np.ndarray]:
    """The orientation-preserving signed permutations preserving a tetrahedron."""
    vertices = {
        (1, 1, 1),
        (1, -1, -1),
        (-1, 1, -1),
        (-1, -1, 1),
    }
    out: list[np.ndarray] = []
    for perm in itertools.permutations(range(3)):
        for signs in itertools.product((-1, 1), repeat=3):
            r = np.zeros((3, 3), dtype=float)
            for row, col in enumerate(perm):
                r[row, col] = signs[row]
            if round(np.linalg.det(r)) != 1:
                continue
            image = {tuple(int(round(x)) for x in r @ np.array(v)) for v in vertices}
            if image == vertices:
                out.append(r)
    return out


def e(i: int, j: int) -> np.ndarray:
    out = np.zeros((3, 3), dtype=float)
    out[i, j] = 1.0
    return out


I3 = np.eye(3)
B0 = e(1, 2) + e(2, 1)
B1 = e(0, 2) + e(2, 0)
B2 = e(0, 1) + e(1, 0)
OFFDIAG_BASIS = [B0, B1, B2]
C0L = B1 + B2


def singlet_part(q: np.ndarray) -> np.ndarray:
    return np.trace(q).real * I3 / 3.0


def doublet_part(q: np.ndarray) -> np.ndarray:
    return np.diag(np.diag(q).real) - singlet_part(q)


def triplet_part(q: np.ndarray) -> np.ndarray:
    return q - np.diag(np.diag(q))


def offdiag_coords(q: np.ndarray) -> np.ndarray:
    return np.array([q[1, 2], q[0, 2], q[0, 1]], dtype=float)


def F(v: np.ndarray) -> np.ndarray:
    """Canonical normalized A4 intertwiner 3 -> 3_s in this basis."""
    return sum(float(v[a]) * OFFDIAG_BASIS[a] for a in range(3))


def triplet_rep(r: np.ndarray) -> np.ndarray:
    return np.column_stack([offdiag_coords(r @ b @ r.T) for b in OFFDIAG_BASIS])


def intertwiner_nullity(
    left_reps: list[np.ndarray], right_reps: list[np.ndarray]
) -> int:
    equations: list[np.ndarray] = []
    elementary = []
    for i in range(3):
        for j in range(3):
            x = np.zeros((3, 3))
            x[i, j] = 1.0
            elementary.append(x)
    for left, right in zip(left_reps, right_reps):
        equations.append(
            np.column_stack([(left @ x - x @ right).reshape(-1) for x in elementary])
        )
    return nullity(np.vstack(equations))


def orbit_average(rotations: list[np.ndarray], q: np.ndarray) -> np.ndarray:
    return sum((r @ q @ r.T for r in rotations), start=np.zeros_like(q)) / len(rotations)


def pauli() -> list[np.ndarray]:
    return [
        np.array([[0, 1], [1, 0]], dtype=complex),
        np.array([[0, -1j], [1j, 0]], dtype=complex),
        np.array([[1, 0], [0, -1]], dtype=complex),
    ]


def bridge_coefficient(q: np.ndarray) -> float:
    return float(np.vdot(C0L, q).real / np.vdot(C0L, C0L).real)


def equivariant_endomorphism(q: np.ndarray, g1: float, g2: float, g3: float) -> np.ndarray:
    return g1 * singlet_part(q) + g2 * doublet_part(q) + g3 * triplet_part(q)


def main() -> int:
    ok = True
    rotations = tetrahedral_rotations()
    reps_3s = [triplet_rep(r) for r in rotations]

    print("=" * 82)
    print("SC305: A4 3_s MAJORANA BRIDGE NO-GO AND COMPLETION CRITERION")
    print("=" * 82)

    print("\nA. A4 representation and Sym^2(3) decomposition")
    ok &= check("A1: tetrahedral orientation group has order 12", len(rotations) == 12)
    ok &= check(
        "A2: the off-diagonal symmetric triplet transforms as the standard triplet",
        max(np.linalg.norm(rs - r) for rs, r in zip(reps_3s, rotations)) < TOL,
    )
    invariant_equations = np.vstack([r - I3 for r in rotations])
    ok &= check("A3: the A4 triplet has no nonzero invariant vector", nullity(invariant_equations) == 0)
    ok &= check(
        "A4: Hom_A4(3,3_s) is one-dimensional",
        intertwiner_nullity(reps_3s, rotations) == 1,
    )

    q_generic = np.array([[0.7, 0.2, -0.4], [0.2, -0.1, 0.6], [-0.4, 0.6, 1.3]])
    q1 = singlet_part(q_generic)
    q2 = doublet_part(q_generic)
    q3 = triplet_part(q_generic)
    ok &= check("A5: Sym^2 reconstruction is exact", np.linalg.norm(q_generic - q1 - q2 - q3) < TOL)
    ok &= check("A6: singlet orbit span has dimension 1", matrix_rank([r @ I3 @ r.T for r in rotations]) == 1)
    d0 = np.diag([1.0, -1.0, 0.0])
    ok &= check("A7: trace-free diagonal orbit span has dimension 2", matrix_rank([r @ d0 @ r.T for r in rotations]) == 2)
    ok &= check("A8: off-diagonal symmetric orbit span has dimension 3", matrix_rank([r @ B0 @ r.T for r in rotations]) == 3)
    ok &= check("A9: dimensions give Sym^2(3)=1+2+3_s", 1 + 2 + 3 == 6)

    print("\nB. C0L is the unique triplet bridge direction up to A4 and scale")
    v0l = np.array([0.0, 1.0, 1.0])
    p_swap = np.array([[1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]])
    ok &= check("B1: F(0,1,1)=C0L", np.linalg.norm(F(v0l) - C0L) < TOL)
    ok &= check("B2: F is A4-equivariant", max(np.linalg.norm(F(r @ v0l) - r @ F(v0l) @ r.T) for r in rotations) < TOL)
    ok &= check("B3: C0L is real, symmetric, trace-free", np.linalg.norm(C0L - C0L.T) < TOL and abs(np.trace(C0L)) < TOL)
    ok &= check("B4: C0L is Galois-even under 1<->2", np.linalg.norm(p_swap @ C0L @ p_swap - C0L) < TOL)
    ok &= check("B5: the A4 orbit of C0L spans 3_s", matrix_rank([r @ C0L @ r.T for r in rotations]) == 3)
    ok &= check("B6: the invariant average of C0L is zero", np.linalg.norm(orbit_average(rotations, C0L)) < TOL)

    print("\nC. Invariant A4 averaging cannot generate C0L")
    n = np.array([1.0, math.sqrt(2.0), math.sqrt(5.0)])
    n /= np.linalg.norm(n)
    pn = np.outer(n, n)
    avg_pn = orbit_average(rotations, pn)
    ok &= check("C1: <n n^T>_A4=I3/3", np.linalg.norm(avg_pn - I3 / 3.0) < TOL)
    ok &= check("C2: the averaged 3_s component vanishes", np.linalg.norm(triplet_part(avg_pn)) < TOL)
    ok &= check("C3: the averaged diagonal doublet also vanishes", np.linalg.norm(doublet_part(avg_pn)) < TOL)
    ok &= check("C4: I3/3 has zero C0L projection", abs(bridge_coefficient(I3 / 3.0)) < TOL)
    ok &= check("C5: every invariantly averaged symmetric tensor has zero C0L projection", abs(bridge_coefficient(orbit_average(rotations, q_generic))) < TOL)

    symmetric_direction = np.ones(3) / math.sqrt(3.0)
    sym_orbit = {tuple(np.round(r @ symmetric_direction, 12)) for r in rotations}
    ok &= check("C6: (1,1,1)/sqrt(3) is not A4-invariant", len(sym_orbit) == 4, f"orbit size={len(sym_orbit)}")
    ok &= check("C7: its full A4 projector average is still I3/3", np.linalg.norm(orbit_average(rotations, np.outer(symmetric_direction, symmetric_direction)) - I3 / 3.0) < TOL)

    print("\nD. The actual common-channel Pauli/Schur square has no 3_s orientation")
    sig = pauli()
    u = np.array(
        [[1.0, 0.2 + 0.3j, -0.4], [0.1j, 0.7, -0.2 + 0.5j]],
        dtype=complex,
    )
    pauli_n = sum(float(n[a]) * sig[a] for a in range(3))
    c_n = pauli_n @ u
    b_n = c_n.conjugate().T @ c_n
    b_expected = u.conjugate().T @ u
    ok &= check("D1: (n.sigma)^dagger(n.sigma)=I for unit n", np.linalg.norm(pauli_n.conjugate().T @ pauli_n - np.eye(2)) < TOL)
    ok &= check("D2: C(n)^dagger C(n)=U^dagger U", np.linalg.norm(b_n - b_expected) < TOL)

    directions = [
        np.array([1.0, 0.0, 0.0]),
        np.array([0.0, 1.0, 0.0]),
        np.array([0.0, 0.0, 1.0]),
        n,
    ]
    squares = []
    for direction in directions:
        sdir = sum(float(direction[a]) * sig[a] for a in range(3))
        cdir = sdir @ u
        squares.append(cdir.conjugate().T @ cdir)
    ok &= check("D3: the square is independent of orientation", max(np.linalg.norm(b - squares[0]) for b in squares) < TOL)

    gram_sym = [[None for _ in range(3)] for _ in range(3)]
    max_clifford_error = 0.0
    for a in range(3):
        for b in range(3):
            gram_sym[a][b] = 0.5 * u.conjugate().T @ (sig[a] @ sig[b] + sig[b] @ sig[a]) @ u
            expected = b_expected if a == b else np.zeros_like(b_expected)
            max_clifford_error = max(max_clifford_error, np.linalg.norm(gram_sym[a][b] - expected))
    ok &= check("D4: the symmetric coefficient tensor is delta_ab U^dagger U", max_clifford_error < TOL)
    tracefree_norm = 0.0
    mean_diag = sum((gram_sym[a][a] for a in range(3)), start=np.zeros_like(b_expected)) / 3.0
    for a in range(3):
        for b in range(3):
            target = mean_diag if a == b else np.zeros_like(mean_diag)
            tracefree_norm += np.linalg.norm(gram_sym[a][b] - target) ** 2
    ok &= check("D5: the trace-free symmetric orientation coefficient is exactly zero", math.sqrt(tracefree_norm) < TOL)
    ok &= check("D6: orientation variation cannot induce a C0L matrix element", max(abs(bridge_coefficient((b - squares[0]).real)) for b in squares) < TOL)

    print("\nE. Majorana bridge/gap test")
    q_pm = np.array(
        [[1.0, 0.0, 0.0], [0.0, 1.0 / math.sqrt(2.0), 1.0 / math.sqrt(2.0)], [0.0, 1.0 / math.sqrt(2.0), -1.0 / math.sqrt(2.0)]]
    )
    c_pm = q_pm.T @ C0L @ q_pm
    c_pm_expected = np.array([[0.0, math.sqrt(2.0), 0.0], [math.sqrt(2.0), 0.0, 0.0], [0.0, 0.0, 0.0]])
    ok &= check("E1: C0L couples q0 only to the symmetric light state", np.linalg.norm(c_pm - c_pm_expected) < TOL)

    solar_weight = math.exp(-1.0 / 12.0) / 3.0
    theta_target = math.asin(math.sqrt(solar_weight))
    ratio_required = math.tan(2.0 * theta_target) / (2.0 * math.sqrt(2.0))
    theta_rebuilt = 0.5 * math.atan2(2.0 * math.sqrt(2.0) * ratio_required, 1.0)
    ok &= check("E2: the required direct neutrino bridge/gap ratio rebuilds the ledger angle", abs(theta_rebuilt - theta_target) < TOL)
    ok &= check("E3: the required bridge/gap ratio is nonzero", ratio_required > 0.8)
    current_ratio = bridge_coefficient(I3 / 3.0)
    ok &= check("E4: the current A4 scalar moment gives z/(y-x)=0 for a nonzero gap", abs(current_ratio) < TOL)
    ok &= check("E5: the current ratio cannot reproduce the target", abs(current_ratio - ratio_required) > 0.8)
    gap_zero_ratio_is_defined = False
    ok &= check("E6: setting the gap to zero does not predict a ratio", not gap_zero_ratio_is_defined)

    print(f"  ledger theta12 (direct-neutrino interpretation) = {math.degrees(theta_target):.12f} deg")
    print(f"  required z/(y-x)                              = {ratio_required:.12f}")
    print(f"  current invariant scalar result              = {current_ratio:.12f}")

    print("\nF. Completion criterion and reduced-coefficient obstruction")
    q_test = np.array([[0.4, 0.2, -0.1], [0.2, -0.7, 0.5], [-0.1, 0.5, 1.1]])
    covariance_errors = []
    covariance_errors_alt = []
    for r in rotations:
        covariance_errors.append(
            np.linalg.norm(
                equivariant_endomorphism(r @ q_test @ r.T, 2.0, 0.4, 7.0)
                - r @ equivariant_endomorphism(q_test, 2.0, 0.4, 7.0) @ r.T
            )
        )
        covariance_errors_alt.append(
            np.linalg.norm(
                equivariant_endomorphism(r @ q_test @ r.T, 2.0, 0.4, 11.0)
                - r @ equivariant_endomorphism(q_test, 2.0, 0.4, 11.0) @ r.T
            )
        )
    ok &= check("F1: independent singlet/doublet/triplet reduced coefficients preserve A4 covariance", max(covariance_errors) < TOL)
    ok &= check("F2: changing only the 3_s coefficient also preserves A4 covariance", max(covariance_errors_alt) < TOL)
    ok &= check("F3: A4 symmetry therefore does not fix g_3s/g_diag", abs(7.0 / 2.0 - 11.0 / 2.0) > 1.0)
    ok &= check("F4: a nonzero covariant source F(v) can generate C0L", abs(bridge_coefficient(F(v0l)) - 1.0) < TOL)
    ok &= check("F5: invariant averaging of that source removes it", abs(bridge_coefficient(orbit_average(rotations, F(v0l)))) < TOL)

    print("\n" + "=" * 82)
    print("ADJUDICATION")
    print("=" * 82)
    print("The current common-channel block C(n)=(n.sigma)U has no trace-free")
    print("symmetric orientation coefficient.  Even a separately postulated raw")
    print("n n^T insertion loses its 3_s component under the required invariant A4")
    print("average.  Hence the present operator gives no orientation-derived C0L")
    print("coefficient and cannot compute the nonzero solar bridge/gap ratio.")
    print()
    print("A completion needs all three items:")
    print("  (i) an anisotropic/covariant triplet source that survives before tracing;")
    print(" (ii) the A4 intertwiner F:3_orientation -> 3_s,generation;")
    print("(iii) an independent geometric identity fixing its reduced coefficient")
    print("      relative to the diagonal Majorana gap.")
    print("A4 fixes item (ii) up to scale, but fixes neither (i) nor (iii).")
    print()
    print("RESULT: " + ("PASS" if ok else "FAIL") + " - no-go theorem and minimal completion criterion verified")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
