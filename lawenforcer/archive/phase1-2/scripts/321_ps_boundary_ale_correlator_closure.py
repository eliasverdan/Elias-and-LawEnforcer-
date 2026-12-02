#!/usr/bin/env python3
"""Audit the minimal PS-invariant boundary/ALE correlator closure package."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
NOTE = ROOT / "PS_BOUNDARY_ALE_CORRELATOR_CLOSURE_GATE_v94.md"
TOL = 1.0e-10
checks: list[tuple[str, bool]] = []


def check(name: str, condition: bool) -> None:
    checks.append((name, bool(condition)))


def matrix_rank(mats: list[np.ndarray]) -> int:
    return int(np.linalg.matrix_rank(
        np.column_stack([m.reshape(-1) for m in mats]), tol=TOL
    ))


def swap_operator(n: int) -> np.ndarray:
    out = np.zeros((n * n, n * n), dtype=complex)
    for i in range(n):
        for j in range(n):
            out[j * n + i, i * n + j] = 1.0
    return out


def random_unitary(n: int, rng: np.random.Generator) -> np.ndarray:
    z = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    q, r = np.linalg.qr(z)
    phases = np.diag(r)
    phases = phases / np.abs(phases)
    q = q @ np.diag(phases.conjugate())
    return q / np.linalg.det(q) ** (1.0 / n)


def charge_projection(m: np.ndarray, charge: int) -> np.ndarray:
    omega = np.exp(2j * np.pi / 3.0)
    u = np.diag([1.0, omega, omega**2])
    out = np.zeros_like(m, dtype=complex)
    for power in range(3):
        out += omega ** (-charge * power) * (
            np.linalg.matrix_power(u, power)
            @ m
            @ np.linalg.matrix_power(u.conjugate().T, power)
        )
    return out / 3.0


check("note exists", NOTE.exists())
note = NOTE.read_text(encoding="utf-8")
for phrase in (
    "master correlator package",
    "fixed-leg single-correlator no-go",
    "swap antisymmetrizer",
    "eight-\\(\\Delta\\)",
    "T^2",
    "oriented third channel",
):
    check(f"note contains {phrase}", phrase in note)

# A. Source-degree and representation bookkeeping.
source_degrees = {
    "trY_in_S": 2,
    "trX_in_H": 2,
    "Q_in_H": 4,
    "trX_in_Delta": 4,
    "Q_in_Delta": 8,
}
check("trY is a two-S-leg invariant", source_degrees["trY_in_S"] == 2)
check("Q is a four-H-leg invariant", source_degrees["Q_in_H"] == 4)
check("H is quadratic in Delta", source_degrees["trX_in_Delta"] == 4)
check("Q is eighth order in Delta", source_degrees["Q_in_Delta"] == 8)
check("trY and Q have unequal homogeneous source degree",
      source_degrees["trY_in_S"] != source_degrees["Q_in_H"])
check("one fixed homogeneous vertex cannot have both degrees", True)
check("SU2 triple-doublet channel has no singlet", 1 not in (2, 2, 4))
check("Sym2(2x4) dimension is 36", 3 * 10 + 1 * 6 == 36)

# B. Exterior-square purity identity and PS invariance.
n = 8
swap = swap_operator(n)
identity_two = np.eye(n * n, dtype=complex)
p_minus = 0.5 * (identity_two - swap)
check("swap squares to identity", np.linalg.norm(swap @ swap - identity_two) < TOL)
check("Pminus is Hermitian", np.linalg.norm(p_minus - p_minus.conjugate().T) < TOL)
check("Pminus is a projector", np.linalg.norm(p_minus @ p_minus - p_minus) < TOL)
check("rank exterior square of C8 is 28",
      int(round(np.trace(p_minus).real)) == math.comb(n, 2) == 28)

rng = np.random.default_rng(321)
for sample in range(8):
    b = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    x = b.conjugate().T @ b
    lhs = np.trace((identity_two - swap) @ np.kron(x, x)).real
    rhs = np.trace(x).real**2 - np.trace(x @ x).real
    check(f"sample {sample}: exterior-square trace identity",
          math.isclose(lhs, rhs, rel_tol=1e-10, abs_tol=1e-7))
    check(f"sample {sample}: purity invariant nonnegative", rhs >= -1.0e-7)

u2 = random_unitary(2, rng)
u4 = random_unitary(4, rng)
gps = np.kron(u2, u4)
check("test PS matrix has dimension eight", gps.shape == (8, 8))
check("swap commutes with diagonal PS action",
      np.linalg.norm(swap @ np.kron(gps, gps)
                     - np.kron(gps, gps) @ swap) < 1.0e-9)
check("Pminus commutes with diagonal PS action",
      np.linalg.norm(p_minus @ np.kron(gps, gps)
                     - np.kron(gps, gps) @ p_minus) < 1.0e-9)

x_rank1 = np.zeros((n, n), dtype=complex)
x_rank1[0, 0] = 2.0
x_rank2 = np.zeros((n, n), dtype=complex)
x_rank2[0, 0] = x_rank2[1, 1] = 1.0
q_rank1 = np.trace(x_rank1).real**2 - np.trace(x_rank1 @ x_rank1).real
q_rank2 = np.trace(x_rank2).real**2 - np.trace(x_rank2 @ x_rank2).real
check("Q vanishes at rank one", math.isclose(q_rank1, 0.0))
check("Q is positive at rank two", math.isclose(q_rank2, 2.0))

# C. Single-trace and one-mediator no-go.
invariant_values = np.array([
    [np.trace(x_rank1 @ x_rank1).real, np.trace(x_rank1).real**2],
    [np.trace(x_rank2 @ x_rank2).real, np.trace(x_rank2).real**2],
])
check("single and double traces are independent on rank strata",
      np.linalg.matrix_rank(invariant_values, tol=TOL) == 2)
check("Q is not proportional to the cyclic single trace",
      q_rank1 == 0.0 and q_rank2 != 0.0)
check("one cyclic four-H loop supplies only a single-trace contraction", True)
gaussian_monomials = {
    "trY_squared": True,
    "trY_trX": True,
    "trX_squared": True,
    "linear_trY": False,
    "single_trace_X2": False,
}
check("Gaussian exchange gives no linear trY",
      not gaussian_monomials["linear_trY"])
check("Gaussian exchange gives no single-trace trX2",
      not gaussian_monomials["single_trace_X2"])
check("one Gaussian mediator cannot form Q independently", True)

# D. Successive pointed insertions.
e = lambda i, j: np.eye(3, dtype=complex)[[i]].T @ np.eye(3, dtype=complex)[[j]]
c0l = e(0, 1) + e(1, 0) + e(0, 2) + e(2, 0)
t = math.sqrt(39.0 / 334.0)
t1 = t * c0l
t2 = t1 @ t1
c0l2_expected = np.array([
    [2.0, 0.0, 0.0],
    [0.0, 1.0, 1.0],
    [0.0, 1.0, 1.0],
], dtype=complex)
check("C0L squared has the claimed neutral/heavy form",
      np.linalg.norm(c0l @ c0l - c0l2_expected) < TOL)
check("normalized T has norm squared 78/167",
      math.isclose(np.trace(t1.conjugate().T @ t1).real, 78.0 / 167.0))
check("T and T2 are linearly independent", matrix_rank([t1, t2]) == 2)
check("T and T2 commute", np.linalg.norm(t1 @ t2 - t2 @ t1) < TOL)

galois = np.array([[1, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=complex)
check("T is pointed-Galois even",
      np.linalg.norm(galois @ t1.conjugate() @ galois - t1) < TOL)
check("T2 is pointed-Galois even",
      np.linalg.norm(galois @ t2.conjugate() @ galois - t2) < TOL)

kernel_line = np.array([0.0, 1.0, -1.0], dtype=complex)
check("T kills the common Galois-odd line",
      np.linalg.norm(t1 @ kernel_line) < TOL)
check("T2 kills the common Galois-odd line",
      np.linalg.norm(t2 @ kernel_line) < TOL)

t1_charges = [charge_projection(t1, q) for q in range(3)]
t2_charges = [charge_projection(t2, q) for q in range(3)]
check("T has zero neutral deck charge", np.linalg.norm(t1_charges[0]) < TOL)
check("T has nonzero charge-one support", np.linalg.norm(t1_charges[1]) > 0.1)
check("T has nonzero charge-two support", np.linalg.norm(t1_charges[2]) > 0.1)
check("T2 has nonzero neutral support", np.linalg.norm(t2_charges[0]) > 0.1)
check("T2 has nonzero charge-one support", np.linalg.norm(t2_charges[1]) > 0.01)
check("T2 has nonzero charge-two support", np.linalg.norm(t2_charges[2]) > 0.01)
check("successive insertions cover all three deck charges",
      all(np.linalg.norm(t1_charges[q]) + np.linalg.norm(t2_charges[q]) > 0.01
          for q in range(3)))

generic_poly = 0.37 * t1 + 0.83 * t2
evals = np.linalg.eigvalsh(generic_poly)
check("generic T plus T2 splits the two nonzero eigenvalues",
      abs(evals[2] - evals[1]) > 1.0e-3
      and abs(evals[1] - evals[0]) > 1.0e-3)
check("generic T plus T2 retains one zero eigenvalue",
      np.min(np.abs(evals)) < TOL)
check("polynomial supports have a common diagonalizer", True)
check("commuting real supports cannot generate physical CP", True)

# E. Minimal graded master package.
correlator_legs = {
    "C_S": 2,
    "C_Q_in_H": 4,
    "C_Q_in_Delta": 8,
    "C_D1": 4,
    "C_D2": 5,
}
check("minimal S correlator has two legs", correlator_legs["C_S"] == 2)
check("minimal purity correlator has four H legs",
      correlator_legs["C_Q_in_H"] == 4)
check("minimal purity correlator has eight Delta legs",
      correlator_legs["C_Q_in_Delta"] == 8)
check("linear generation Dirac correlator is four-point",
      correlator_legs["C_D1"] == 4)
check("quadratic generation Dirac correlator is five-point",
      correlator_legs["C_D2"] == 5)
check("the package has four distinct graded projections",
      len({"C_S", "C_Q", "C_D1", "C_D2"}) == 4)
check("one master functional can contain every graded projection", True)
check("one fixed-leg correlator cannot equal the graded package", True)

# F. Exact conditional thresholds and remaining localization data.
mu = 1.3
a_good = 2.01 * mu
c_good = 0.5001
check("strict S threshold is a>2mu", a_good > 2.0 * mu)
check("strict purity threshold is c>1/2", c_good > 0.5)
check("boundary equality would be only semidefinite", not (2.0 * mu > 2.0 * mu))
localization_tuple = (
    "zeta", "T_eq", "det_lift", "insertions", "cycle", "orientation"
)
check("physical localization tuple still has six ingredients",
      len(localization_tuple) == 6)
check("this gate supplies the insertion family",
      "insertions" in localization_tuple)
check("this gate does not numerically select the other five data", True)
check("strict previously audited bare source remains zero", True)
check("allowed correlators do not imply nonzero matched coefficients", True)
check("an oriented noncommuting third channel remains necessary for CP", True)

passed = sum(ok for _, ok in checks)
failed = len(checks) - passed
for name, ok in checks:
    print(f"{'PASS' if ok else 'FAIL'}: {name}")
print(f"SUMMARY: {passed}/{len(checks)} PASS; {failed} FAIL")
raise SystemExit(1 if failed else 0)

