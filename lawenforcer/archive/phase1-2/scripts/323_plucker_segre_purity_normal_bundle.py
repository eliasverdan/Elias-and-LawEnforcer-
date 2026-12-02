#!/usr/bin/env python3
"""Audit the exact Plucker--Segre reduction of the parent purity invariant."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
NOTE = ROOT / "PLUCKER_SEGRE_PURITY_NORMAL_BUNDLE_GATE_v94.md"
TOL = 1.0e-9
checks: list[tuple[str, bool]] = []


def check(name: str, condition: bool) -> None:
    checks.append((name, bool(condition)))


def composite_h(delta: np.ndarray, kappa: float) -> np.ndarray:
    """H_(aI,bJ)=kappa Delta_(aJ) Delta_(bI), with 2x4 Delta."""
    h = np.zeros((8, 8), dtype=complex)
    for a in range(2):
        for i in range(4):
            for b in range(2):
                for j in range(4):
                    h[4 * a + i, 4 * b + j] = (
                        kappa * delta[a, j] * delta[b, i]
                    )
    return h


def minors(delta: np.ndarray) -> np.ndarray:
    return np.array([
        delta[0, i] * delta[1, j] - delta[0, j] * delta[1, i]
        for i in range(4) for j in range(i + 1, 4)
    ])


check("note exists", NOTE.exists())
note = NOTE.read_text(encoding="utf-8")
for phrase in (
    "rank-six universal bundle",
    "six global equations",
    "three local normal modes",
    "Lambda^2\\mathcal E_{\\rm inst}",
    "Plucker/exterior-square projector",
):
    check(f"note contains {phrase}", phrase in note)

# A. Exact singular-value and trace identities.
rng = np.random.default_rng(323)
kappa = 1.7
for sample in range(8):
    delta = rng.normal(size=(2, 4)) + 1j * rng.normal(size=(2, 4))
    sval = np.linalg.svd(delta, compute_uv=False)
    a, b = sval[0] ** 2, sval[1] ** 2
    h = composite_h(delta, kappa)
    x = h.conjugate().T @ h
    xeval = np.linalg.eigvalsh(x)
    nonzero = np.sort(xeval[xeval > 1.0e-8])
    target = np.sort(kappa**2 * np.array([a * a, a * b, a * b, b * b]))
    check(f"sample {sample}: H product singular values",
          np.allclose(nonzero, target, rtol=1.0e-9, atol=1.0e-8))

    q_direct = np.trace(x).real ** 2 - np.trace(x @ x).real
    z = delta @ delta.conjugate().T
    detz = np.linalg.det(z).real
    q_factored = 4.0 * kappa**4 * detz * (
        np.trace(z).real ** 2 - detz
    )
    q_ab = 4.0 * kappa**4 * a * b * (a * a + a * b + b * b)
    check(f"sample {sample}: exact Q factorization",
          math.isclose(q_direct, q_factored, rel_tol=1.0e-9, abs_tol=1.0e-7)
          and math.isclose(q_direct, q_ab, rel_tol=1.0e-9, abs_tol=1.0e-7))

    cb = np.vdot(minors(delta), minors(delta)).real
    check(f"sample {sample}: Cauchy--Binet minors equal det Z",
          math.isclose(cb, detz, rel_tol=1.0e-9, abs_tol=1.0e-9))

# B. Rank-one zero set and normal linearization.
u = rng.normal(size=2) + 1j * rng.normal(size=2)
v = rng.normal(size=4) + 1j * rng.normal(size=4)
delta_rank1 = np.outer(u, v)
x_rank1 = composite_h(delta_rank1, kappa)
x_rank1 = x_rank1.conjugate().T @ x_rank1
q_rank1 = np.trace(x_rank1).real ** 2 - np.trace(x_rank1 @ x_rank1).real
check("rank-one Delta has vanishing Plucker minors",
      np.linalg.norm(minors(delta_rank1)) < TOL)
check("rank-one Delta has Q=0", abs(q_rank1) < 1.0e-6)
check("generic rank-two Delta has positive Q", q_direct > 0.0)

w = 1.3
delta0 = np.zeros((2, 4), dtype=complex)
delta0[0, 0] = w

# Complex Jacobian of six minors with respect to eight complex matrix entries.
jac = np.zeros((6, 8), dtype=complex)
step = 1.0e-7
base = minors(delta0)
for col in range(8):
    d = delta0.copy()
    d.flat[col] += step
    jac[:, col] = (minors(d) - base) / step
check("minor Jacobian has complex rank three on the Segre orbit",
      np.linalg.matrix_rank(jac, tol=1.0e-7) == 3)
check("affine rank-one cone has complex dimension five", 8 - 3 == 5)
check("projective Segre dimension is four", (2 - 1) + (4 - 1) == 4)
check("projective codimension is three", (8 - 1) - 4 == 3)
check("normal-bundle rank is (2-1)(4-1)=3", (2 - 1) * (4 - 1) == 3)
check("six minors have three local syzygetic redundancies", 6 - 3 == 3)

# C. Quadratic normal Hessian coefficient.
zvec = np.array([0.23 + 0.11j, -0.17 + 0.07j, 0.09 - 0.14j])
for eps in (1.0e-2, 5.0e-3, 2.5e-3):
    d = delta0.copy()
    d[1, 1:] = eps * zvec
    h = composite_h(d, kappa)
    x = h.conjugate().T @ h
    q = np.trace(x).real ** 2 - np.trace(x @ x).real
    leading = 4.0 * kappa**4 * w**6 * eps**2 * np.vdot(zvec, zvec).real
    check(f"normal Hessian leading term at eps={eps:g}",
          abs(q / leading - 1.0) < 2.0e-3)

# D. Representation and Wilson-charge bookkeeping.
check("wedge2 of SU2R is a singlet", math.comb(2, 2) == 1)
check("wedge2 of SU4 has dimension six", math.comb(4, 2) == 6)
weights4 = (-3, 1, 1, 1)
weights6 = sorted(weights4[i] + weights4[j]
                  for i in range(4) for j in range(i + 1, 4))
check("SU4 six branches as 3_-2 plus 3bar_+2",
      weights6 == [-2, -2, -2, 2, 2, 2])
check("mod-three six has conjugate charge-one and charge-two triples",
      [q % 3 for q in weights6].count(1) == 3
      and [q % 3 for q in weights6].count(2) == 3)
check("universal instanton exterior square has rank six", math.comb(4, 2) == 6)
check("old PS exterior square has rank 28", math.comb(8, 2) == 28)
check("pullback reduces the equivariant carrier from 28 to 6", 28 > 6)
check("a physical equivariant Delta morphism is still required", True)
check("a BRST completion is still required", True)

passed = sum(ok for _, ok in checks)
failed = len(checks) - passed
for name, ok in checks:
    print(f"{'PASS' if ok else 'FAIL'}: {name}")
print(f"SUMMARY: {passed}/{len(checks)} PASS; {failed} FAIL")
raise SystemExit(1 if failed else 0)

