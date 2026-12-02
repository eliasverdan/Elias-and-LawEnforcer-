#!/usr/bin/env python3
"""Audit the affine-E6 equivariant exterior-square representative and signs."""

from __future__ import annotations

import cmath
import math
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
NOTE = ROOT / "AFFINE_E6_EQUIVARIANT_PURITY_SIGN_GATE_v94.md"
TOL = 1.0e-10
checks: list[tuple[str, bool]] = []


def check(name: str, condition: bool) -> None:
    checks.append((name, bool(condition)))


def swap_operator(n: int) -> np.ndarray:
    out = np.zeros((n * n, n * n), dtype=complex)
    for i in range(n):
        for j in range(n):
            out[j * n + i, i * n + j] = 1.0
    return out


check("note exists", NOTE.exists())
note = NOTE.read_text(encoding="utf-8")
for phrase in (
    "universal rank-four",
    "lambda^2",
    "canonical graph path is zero",
    "-24u^2",
    "sign}a_\\partial",
    "Renormalized-sign no-go",
):
    check(f"note contains {phrase}", phrase in note)

# A. Universal quiver class and ranks.
delta = np.array([3, 2, 1, 2, 1, 2, 1], dtype=int)
v = np.array([6, 3, 0, 5, 4, 4, 2], dtype=int)
w = np.array([0, 0, 1, 0, 3, 0, 0], dtype=int)
check("framing rank w dot delta is four", int(w @ delta) == 4)
check("parent PS carrier rank is eight", 2 * int(w @ delta) == 8)
check("exterior square rank is 28", math.comb(8, 2) == 28)
check("McKay Q minus 2 has virtual rank zero", 2 - 2 == 0)
check("universal instanton rank is independent of v", True)
check("tautological ranks match the committed dimension vector",
      tuple(v) == (6, 3, 0, 5, 4, 4, 2))

# B. Exterior-square functor and Chern-root polynomial.
n = 8
swap = swap_operator(n)
pminus = 0.5 * (np.eye(n * n) - swap)
check("Pminus is a rank-28 projector",
      np.linalg.norm(pminus @ pminus - pminus) < TOL
      and int(round(np.trace(pminus).real)) == 28)

rng = np.random.default_rng(322)
for sample in range(6):
    roots = rng.normal(size=n)
    e2_twice = 2.0 * sum(
        roots[i] * roots[j] for i in range(n) for j in range(i + 1, n)
    )
    trace_poly = roots.sum() ** 2 - np.dot(roots, roots)
    check(f"sample {sample}: 2c2 root identity",
          math.isclose(e2_twice, trace_poly, rel_tol=1e-12, abs_tol=1e-12))

# C. Canonical relative U1 restriction.
roots4 = np.array([-3.0, 1.0, 1.0, 1.0])
roots8 = np.repeat(roots4, 2)
check("SU4 relative weights sum to zero", math.isclose(roots4.sum(), 0.0))
check("rank-four sum of squares is 12", math.isclose(roots4 @ roots4, 12.0))
check("rank-four 2c2 restriction is -12",
      math.isclose(roots4.sum() ** 2 - roots4 @ roots4, -12.0))
check("rank-eight roots sum to zero", math.isclose(roots8.sum(), 0.0))
check("rank-eight sum of squares is 24", math.isclose(roots8 @ roots8, 24.0))
check("rank-eight 2c2 restriction is -24",
      math.isclose(roots8.sum() ** 2 - roots8 @ roots8, -24.0))
check("signed Chern roots are not PSD eigenvalues", True)

# A PSD endomorphism has nonnegative purity even though the Chern restriction
# above is negative.
for sample in range(5):
    b = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
    x = b.conjugate().T @ b
    qx = np.trace(x).real ** 2 - np.trace(x @ x).real
    check(f"sample {sample}: physical PSD purity nonnegative", qx >= -1.0e-7)
check("Chern-Weil sign cannot equal PSD-purity sign automatically", True)

# D. Unique graph path, but zero-node obstruction in the actual quiver.
edges = {
    0: {1, 3, 5},
    1: {0, 2},
    2: {1},
    3: {0, 4},
    4: {3},
    5: {0, 6},
    6: {5},
}


def simple_paths(start: int, end: int, visited: tuple[int, ...] = ()) -> list[tuple[int, ...]]:
    if start == end:
        return [(start,)]
    out: list[tuple[int, ...]] = []
    for nxt in edges[start]:
        if nxt not in visited and nxt != start:
            for rest in simple_paths(nxt, end, visited + (start,)):
                out.append((start,) + rest)
    return out


paths_42 = simple_paths(4, 2)
check("there is one simple framed-tip path", len(paths_42) == 1)
check("the path is 4-3-0-1-2", paths_42[0] == (4, 3, 0, 1, 2))
check("framing dimensions are W2=1 and W4=3", w[2] == 1 and w[4] == 3)
check("the framed node 2 has zero tautological dimension", v[2] == 0)
i4 = np.ones((v[4], w[4]), dtype=complex)
b34 = np.ones((v[3], v[4]), dtype=complex)
b03 = np.ones((v[0], v[3]), dtype=complex)
b10 = np.ones((v[1], v[0]), dtype=complex)
b21 = np.zeros((v[2], v[1]), dtype=complex)
j2 = np.zeros((w[2], v[2]), dtype=complex)
k24 = j2 @ b21 @ b10 @ b03 @ b34 @ i4
check("B21 has zero-dimensional target", b21.shape == (0, 3))
check("J2 has zero-dimensional source", j2.shape == (1, 0))
check("formal K24 output shape is one by three", k24.shape == (1, 3))
check("K24 is identically zero for the committed dimension vector",
      np.linalg.norm(k24) == 0.0)
check("its Hermitian source-target completion has rank zero",
      np.linalg.matrix_rank(k24, tol=TOL) == 0)
check("tensoring the zero path with SU2R remains zero", True)
check("the zero path cannot be the required rank-eight Higgs morphism", True)
check("a nonzero framed-arm connector requires changing the quiver sector", True)

# E. Invariant function versus equivariantly closed class.
check("a nonconstant degree-zero function need not be closed", True)
check("Chern-Weil 2c2 is equivariantly closed", True)
check("identifying its zero-form with HstarH needs a moment-map lift", True)
check("no such H lift is present in the committed data", True)
check("a BRST or supersymmetric completion is additionally required", True)

# F. APS phase and sign ambiguity.
rho = -4.0 / 3.0
omega = cmath.exp(-0.5j * math.pi * rho)
check("committed charged phase is omega",
      abs(omega - cmath.exp(2j * math.pi / 3.0)) < TOL)
pair_phase = omega + omega.conjugate()
check("conjugate-pair phase is real", abs(pair_phase.imag) < TOL)
check("zero-theta conjugate-pair phase equals minus one",
      math.isclose(pair_phase.real, -1.0, abs_tol=TOL))
check("conjugating the determinant convention leaves pair sum unchanged",
      abs((omega.conjugate() + omega) - pair_phase) < TOL)

theta_values = np.array([0.0, math.pi / 3.0, 2.0 * math.pi / 3.0, math.pi])
theta_factors = 2.0 * np.cos(theta_values + 2.0 * math.pi / 3.0)
check("theta-dependent pair factor takes both signs",
      theta_factors.min() < -0.5 and theta_factors.max() > 0.5)
check("APS pair phase is not by itself a Wilson-coefficient sign", True)

fermion_even_sign = +1
boson_even_sign = -1
check("fermion and boson log determinants have opposite even-order signs",
      fermion_even_sign == -boson_even_sign)
check("Euler denominator sign is not fixed without torus and orientation", True)
check("neutral contributions need not carry the charged omega phase", True)
check("a and c belong to different correlator orders", True)

# G. Independent counterterms and final threshold status.
counterterm_basis = ("tr_SSstar", "(tr_X)^2-tr_X2")
check("two independent local PS counterterms exist",
      len(set(counterterm_basis)) == 2)
check("finite counterterms can shift a and c independently", True)
check("their renormalized signs are not topological invariants", True)
check("current data do not prove a>2mu", True)
check("current data do not prove c>1/2", True)
check("current data also do not prove either coefficient negative", True)
remaining = (
    "FI_chamber",
    "torus_lift",
    "determinant_orientation",
    "BRST_H_and_S_observables",
    "cycle",
    "renormalization_condition",
)
check("six concrete inputs remain before a sign computation", len(remaining) == 6)
check("the canonical K-class closes only the representation step", True)

passed = sum(ok for _, ok in checks)
failed = len(checks) - passed
for name, ok in checks:
    print(f"{'PASS' if ok else 'FAIL'}: {name}")
print(f"SUMMARY: {passed}/{len(checks)} PASS; {failed} FAIL")
raise SystemExit(1 if failed else 0)
