#!/usr/bin/env python3
"""
439_tstar_exact_scalar_kernel.py
================================

Proof/consistency certificate for the exact untwisted scalar spectrum and
addition kernel on Q = T*\\S^3_R.  This is the scalar-Laplacian object needed
for CMB work; it is deliberately kept distinct from the older Dirac/Schur
counting tower in script 210.

The certificate verifies both normalization conventions:

  normalized quotient measure: image AVERAGE;
  physical Riemannian volume:   image SUM.

Dependencies: numpy only.
"""

from __future__ import annotations

import itertools
import math
from collections import Counter

import numpy as np


TOL = 3.0e-10
PASSED = 0
TOTAL = 0


def check(name: str, condition: bool, detail: str = "") -> None:
    global PASSED, TOTAL
    TOTAL += 1
    if condition:
        PASSED += 1
    status = "PASS" if condition else "FAIL"
    suffix = f" -- {detail}" if detail else ""
    print(f"[{status}] {name}{suffix}")


def close(a, b, tol: float = TOL) -> bool:
    return bool(np.allclose(a, b, atol=tol, rtol=tol))


def quaternion_matrix(q) -> np.ndarray:
    s, i, j, k = [float(x) for x in q]
    return np.array(
        [[s + 1j * i, j + 1j * k],
         [-j + 1j * k, s - 1j * i]], dtype=complex,
    )


def quaternion_product(q, r) -> np.ndarray:
    a, b, c, d = q
    e, f, g, h = r
    return np.array([
        a * e - b * f - c * g - d * h,
        a * f + b * e + c * h - d * g,
        a * g - b * h + c * e + d * f,
        a * h + b * g - c * f + d * e,
    ], dtype=float)


def tstar_quaternions() -> list[np.ndarray]:
    out: list[np.ndarray] = []
    for axis in range(4):
        for sign in (+1.0, -1.0):
            q = np.zeros(4)
            q[axis] = sign
            out.append(q)
    for signs in itertools.product((+1.0, -1.0), repeat=4):
        out.append(0.5 * np.array(signs, dtype=float))
    return out


def qkey(q) -> tuple[float, ...]:
    return tuple(np.round(q, 12))


def sym_power_matrix(n: int, g: np.ndarray) -> np.ndarray:
    """Sym^n(g) in the normalized monomial/Fock basis."""
    a, b = g[0, 0], g[0, 1]
    c, d = g[1, 0], g[1, 1]
    out = np.zeros((n + 1, n + 1), dtype=complex)
    for in_k in range(n + 1):
        n0, n1 = n - in_k, in_k
        in_norm = math.sqrt(math.factorial(n0) * math.factorial(n1))
        for r in range(n0 + 1):
            coef0 = math.comb(n0, r) * a ** (n0 - r) * c ** r
            for s in range(n1 + 1):
                out_k = r + s
                coef1 = math.comb(n1, s) * b ** (n1 - s) * d ** s
                out_norm = math.sqrt(math.factorial(n - out_k) * math.factorial(out_k))
                out[out_k, in_k] += coef0 * coef1 * out_norm / in_norm
    return out


GROUP_Q = tstar_quaternions()
GROUP = [quaternion_matrix(q) for q in GROUP_Q]


def invariant_projector(n: int) -> np.ndarray:
    return sum((sym_power_matrix(n, g) for g in GROUP),
               np.zeros((n + 1, n + 1), dtype=complex)) / len(GROUP)


def molien_multiplicity(n: int) -> int:
    """Coefficient of (1+t^12)/((1-t^6)(1-t^8))."""
    total = 0
    for shift in (0, 12):
        target = n - shift
        if target < 0:
            continue
        for i in range(target // 6 + 1):
            remainder = target - 6 * i
            if remainder % 8 == 0:
                total += 1
    return total


def projector_rank(p: np.ndarray) -> int:
    return int(np.count_nonzero(np.linalg.eigvalsh(0.5 * (p + p.conj().T)) > 0.5))


def invariant_basis(n: int) -> np.ndarray:
    p = invariant_projector(n)
    vals, vecs = np.linalg.eigh(0.5 * (p + p.conj().T))
    return vecs[:, vals > 0.5]


def normalized_modes(n: int, u: np.ndarray) -> np.ndarray:
    """Rows are points when called externally; here return mode vector at u."""
    basis = invariant_basis(n)
    rep = sym_power_matrix(n, u)
    values = []
    for a in range(basis.shape[1]):
        for r in range(n + 1):
            values.append(math.sqrt(n + 1) * np.vdot(basis[:, a], rep[:, r]))
    return np.array(values, dtype=complex)


def kernel_modes(n: int, u: np.ndarray, v: np.ndarray) -> complex:
    return np.vdot(normalized_modes(n, v), normalized_modes(n, u))


def kernel_projector(n: int, u: np.ndarray, v: np.ndarray) -> complex:
    p = invariant_projector(n)
    return (n + 1) * np.trace(p @ sym_power_matrix(n, u @ np.linalg.inv(v)))


def kernel_image_average(n: int, u: np.ndarray, v: np.ndarray) -> complex:
    vinv = np.linalg.inv(v)
    return (n + 1) * sum(
        np.trace(sym_power_matrix(n, g @ u @ vinv)) for g in GROUP
    ) / len(GROUP)


def cover_kernel_normalized(n: int, u: np.ndarray, v: np.ndarray) -> complex:
    return (n + 1) * np.trace(sym_power_matrix(n, u @ np.linalg.inv(v)))


def scalar_degeneracy(n: int) -> int:
    return (n + 1) * molien_multiplicity(n)


def main() -> int:
    print("=" * 78)
    print("439 EXACT T* SCALAR SPECTRUM AND KERNEL CERTIFICATE")
    print("=" * 78)
    print("Scope: proof-level finite group/representation algebra; no CMB data.\n")

    keys = {qkey(q) for q in GROUP_Q}
    check("binary tetrahedral set has 24 distinct unit quaternions",
          len(keys) == 24 and all(abs(np.dot(q, q) - 1.0) < TOL for q in GROUP_Q))
    closure = all(qkey(quaternion_product(q, r)) in keys for q in GROUP_Q for r in GROUP_Q)
    check("the 24 quaternions are closed under multiplication", closure)
    check("fundamental matrices are SU(2)",
          all(close(g.conj().T @ g, np.eye(2)) and abs(np.linalg.det(g) - 1) < TOL for g in GROUP))

    g, h = GROUP[8], GROUP[17]
    check("normalized symmetric powers are a representation",
          all(close(sym_power_matrix(n, g @ h), sym_power_matrix(n, g) @ sym_power_matrix(n, h))
              for n in range(0, 13)))
    check("normalized symmetric powers are unitary",
          all(close(sym_power_matrix(n, g).conj().T @ sym_power_matrix(n, g), np.eye(n + 1))
              for n in range(0, 13)))

    degrees = list(range(0, 31))
    projectors = {n: invariant_projector(n) for n in degrees}
    check("all invariant projectors are Hermitian",
          all(close(p, p.conj().T) for p in projectors.values()))
    check("all invariant projectors are idempotent",
          all(close(p @ p, p) for p in projectors.values()))
    ranks = [projector_rank(projectors[n]) for n in degrees]
    molien = [molien_multiplicity(n) for n in degrees]
    check("projector ranks equal the Molien coefficients through n=30",
          ranks == molien, f"nonzero={[(n, ranks[n]) for n in degrees if ranks[n]]}")

    expected = [(0, 1), (6, 7), (8, 9), (12, 26), (14, 15),
                (16, 17), (18, 38), (20, 42), (22, 23), (24, 75)]
    derived = [(n, scalar_degeneracy(n)) for n in range(25) if scalar_degeneracy(n)]
    check("first scalar degeneracies are derived exactly", derived == expected, f"derived={derived}")
    check("there are no nonconstant invariant scalar modes for n=1,...,5",
          all(scalar_degeneracy(n) == 0 for n in range(1, 6)))
    check("the central element removes every odd scalar level",
          all(molien_multiplicity(n) == 0 for n in range(1, 80, 2)))
    first_eigenvalue = 6 * (6 + 2)
    check("the first nonconstant eigenvalue is lambda=48/R^2 with degeneracy 7",
          first_eigenvalue == 48 and scalar_degeneracy(6) == 7)

    def unit_q(values):
        q = np.array(values, dtype=float)
        q /= np.linalg.norm(q)
        return quaternion_matrix(q)

    u = unit_q([0.73, -0.21, 0.55, 0.34])
    v = unit_q([-0.17, 0.81, 0.24, -0.49])
    probe_levels = [0, 1, 6, 8, 12]
    check("mode-sum and projector kernels agree",
          all(close(kernel_modes(n, u, v), kernel_projector(n, u, v)) for n in probe_levels))
    check("projector and image-average kernels agree",
          all(close(kernel_projector(n, u, v), kernel_image_average(n, u, v)) for n in probe_levels))
    deck = GROUP[11]
    check("kernel is quotient-invariant in its first argument",
          all(close(kernel_projector(n, deck @ u, v), kernel_projector(n, u, v)) for n in probe_levels))
    check("kernel is quotient-invariant in its second argument",
          all(close(kernel_projector(n, u, deck @ v), kernel_projector(n, u, v)) for n in probe_levels))
    check("kernel is Hermitian",
          all(close(kernel_projector(n, u, v), np.conjugate(kernel_projector(n, v, u)))
              for n in probe_levels))
    check("normalized diagonal kernel equals the quotient degeneracy",
          all(close(kernel_projector(n, u, u), scalar_degeneracy(n)) for n in probe_levels))

    n = 12
    p = invariant_projector(n)
    pi_full = np.kron(p, np.eye(n + 1))
    check("full scalar quotient projector is a reproducing projector",
          close(pi_full @ pi_full, pi_full) and close(pi_full, pi_full.conj().T))
    check("full projector rank equals d_n=(n+1)rank(P_n)",
          np.linalg.matrix_rank(pi_full, tol=1e-9) == scalar_degeneracy(n))

    radius = 1.7
    vol_s3 = 2 * np.pi ** 2 * radius ** 3
    vol_q = vol_s3 / 24.0
    physical_from_normalized = kernel_projector(8, u, v) / vol_q
    physical_image_sum = sum(
        cover_kernel_normalized(8, g @ u, v) / vol_s3 for g in GROUP
    )
    check("physical-volume kernel is an image sum (not an average)",
          close(physical_from_normalized, physical_image_sum))

    angles = [round(math.acos(float(np.clip(q[0], -1, 1))) / np.pi, 12) for q in GROUP_Q]
    census = Counter(angles)
    expected_census = Counter({0.0: 1, round(1/3, 12): 8, 0.5: 6,
                               round(2/3, 12): 8, 1.0: 1})
    check("deck-displacement census is (0,pi/3,pi/2,2pi/3,pi)=(1,8,6,8,1)",
          census == expected_census, f"census={dict(sorted(census.items()))}")
    shortest = min(a for a in angles if a > 0) * np.pi
    check("injectivity radius is exactly pi R/6", abs(shortest / 2 - np.pi / 6) < TOL)
    shortest_elements = [q for q in GROUP_Q if abs(math.acos(np.clip(q[0], -1, 1)) - np.pi / 3) < TOL]
    shortest_keys = {qkey(q) for q in shortest_elements}
    shortest_inverse_orbits = {
        tuple(sorted((qkey(q), qkey(np.array([q[0], -q[1], -q[2], -q[3]])))))
        for q in shortest_elements
    }
    check("eight shortest holonomies form four inverse pairs",
          len(shortest_keys) == 8 and len(shortest_inverse_orbits) == 4)

    # Scalar Weyl law: N(n<=N) ~ Vol(Q)/(6 pi^2) (N/R)^3 = N^3/72.
    exact_counting = True
    exact_rows = []
    for kmax in (24, 48, 120, 240, 480):
        lhs = sum(scalar_degeneracy(k) for k in range(kmax + 1))
        rhs = kmax ** 3 // 72 + kmax ** 2 // 12 + kmax // 2 + 1
        exact_rows.append((kmax, lhs, rhs))
        exact_counting &= lhs == rhs
    check("for 24|K the scalar counting polynomial is exact",
          exact_counting, f"rows={exact_rows}")
    cutoff = 480
    counting = sum(scalar_degeneracy(k) for k in range(cutoff + 1))
    ratio = counting / (cutoff ** 3 / 72.0)
    check("scalar counting obeys the quotient Weyl coefficient 1/72",
          abs(ratio - 1.0) < 0.02, f"N={cutoff}, ratio={ratio:.6f}")

    print("\nFirst nonzero untwisted scalar levels (R=1 units):")
    for level, deg in expected:
        print(f"  n={level:2d}  lambda=n(n+2)={level*(level+2):4d}  degeneracy={deg:3d}")
    print("\nNormalization guard:")
    print("  normalized quotient measure -> (1/24) image average")
    print("  physical quotient volume   -> image sum")
    print("=" * 78)
    print(f"RESULT: {'PASS' if PASSED == TOTAL else 'FAIL'} -- {PASSED}/{TOTAL} checks passed")
    return 0 if PASSED == TOTAL else 1


if __name__ == "__main__":
    raise SystemExit(main())
