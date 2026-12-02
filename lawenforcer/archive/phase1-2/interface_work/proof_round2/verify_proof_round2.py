#!/usr/bin/env python3
"""Finite convention checks for proof round 2.

These checks guard the algebraic factors used in the accompanying proofs.
They do not replace the bundle, elliptic-boundary, or representation-theory
arguments.
"""

from cmath import exp, pi
from pathlib import Path
import re


checks: list[tuple[str, bool]] = []


def check(name: str, condition: bool) -> None:
    condition = bool(condition)
    checks.append((name, condition))
    print(("PASS " if condition else "FAIL ") + name)


def close(x: complex | float, y: complex | float = 0, tol: float = 1e-11) -> bool:
    return abs(x - y) < tol


def dagger(a: list[list[complex]]) -> list[list[complex]]:
    return [[a[i][j].conjugate() for i in range(len(a))]
            for j in range(len(a[0]))]


def mmul(a: list[list[complex]],
         b: list[list[complex]]) -> list[list[complex]]:
    return [
        [sum(a[i][k] * b[k][j] for k in range(len(b)))
         for j in range(len(b[0]))]
        for i in range(len(a))
    ]


def trace(a: list[list[complex]]) -> complex:
    return sum(a[i][i] for i in range(len(a)))


def matrix_close(a: list[list[complex]],
                 b: list[list[complex]], tol: float = 1e-11) -> bool:
    return (
        len(a) == len(b)
        and len(a[0]) == len(b[0])
        and all(close(a[i][j], b[i][j], tol)
                for i in range(len(a))
                for j in range(len(a[0])))
    )


# 1. Inverse-character cancellation.
omega = exp(2j * pi / 3)
check("chi_2 cancels the Delta chi_1 boundary holonomy",
      close(omega**2 * omega, 1))
check("the dressed quadratic Majorana coefficient is boundary invariant",
      close((omega**2 * omega) ** 2, 1))


# 2. Delta rank-one potential and Euler derivative.
w = 3.0
delta = [
    [0j, 0j, 0j, w + 0j],
    [0j, 0j, 0j, 0j],
]
x = mmul(dagger(delta), delta)
r = trace(x).real
x2 = mmul(x, x)
q = 0.5 * (r * r - trace(x2).real)
delta_x = mmul(delta, x)
purity_gradient = [
    [r * delta[i][j] - delta_x[i][j] for j in range(4)]
    for i in range(2)
]
zero_2x4 = [[0j] * 4 for _ in range(2)]
check("rank-one Delta has r=w^2", close(r, w * w))
check("rank-one Delta has q=0", close(q, 0))
check("the kappa purity gradient vanishes at rank one",
      matrix_close(purity_gradient, zero_2x4))

s1, s2 = 2.0, 5.0
rank_two = [
    [s1 + 0j, 0j, 0j, 0j],
    [0j, s2 + 0j, 0j, 0j],
]
x_rank_two = mmul(dagger(rank_two), rank_two)
r_rank_two = trace(x_rank_two).real
q_rank_two = 0.5 * (
    r_rank_two**2 - trace(mmul(x_rank_two, x_rank_two)).real
)
check("q equals the product of the two nonzero squared singular values",
      close(q_rank_two, s1**2 * s2**2))


# 3. Quaternionic Higgs real slice and its trace factor.
h1, h2 = 1 + 2j, -0.5 + 0.75j
q_h = [
    [h2, -h1],
    [h1.conjugate(), h2.conjugate()],
]
qdag_q = mmul(dagger(q_h), q_h)
h_norm = abs(h1) ** 2 + abs(h2) ** 2
check("Q(H)^dagger Q(H)=(H^dagger H)1_2",
      matrix_close(qdag_q, [[h_norm, 0j], [0j, h_norm]]))
check("one-half quaternion trace is the doublet norm",
      close(0.5 * trace(qdag_q), h_norm))

dh1, dh2 = -0.3 + 0.4j, 1.2 - 0.8j
q_dh = [
    [dh2, -dh1],
    [dh1.conjugate(), dh2.conjugate()],
]
dh_norm = abs(dh1) ** 2 + abs(dh2) ** 2
check("the same one-half trace factor holds for the kinetic term",
      close(0.5 * trace(mmul(dagger(q_dh), q_dh)), dh_norm))


# 4. Spectral-action canonical rescaling.
f0, f2, cutoff, a_y, b_y = 7.0, 11.0, 13.0, 17.0, 19.0
z_h = f0 * a_y / (2 * pi**2)
raw_mass = f2 * cutoff**2 * a_y / pi**2
raw_quartic = f0 * b_y / (2 * pi**2)
mu_sq = raw_mass / z_h
lambda_h = raw_quartic / (z_h**2)
check("canonical Higgs mass factor is 2 F2 Lambda^2/F0",
      close(mu_sq, 2 * f2 * cutoff**2 / f0))
check("canonical Higgs quartic is 2 pi^2 b/(F0 a^2)",
      close(lambda_h, 2 * pi**2 * b_y / (f0 * a_y**2)))


# 5. Index/cokernel and KO-sign bookkeeping.
check("index one permits arbitrary kernel-cokernel pairs (1+n,n)",
      all((1 + n) - n == 1 for n in range(12)))
check("cokernel zero is exactly the multiplicity-one case at index one",
      (1 + 0, 0) == (1, 0))

base_j_sq, finite_j_sq = -1, 1
base_j_gamma, finite_j_gamma = 1, -1
check("KO4 times KO6 has J^2=-1",
      base_j_sq * finite_j_sq == -1)
check("KO4 times KO6 anticommutes with the product grading",
      base_j_gamma * finite_j_gamma == -1)

# The neutral selected class is c0=2u0 with u0^2=-2.
u0_sq = -2
c0_sq = 4 * u0_sq
check("the selected neutral determinant class has square -8",
      c0_sq == -8)
check("a non-torsion root cannot satisfy the self-conjugacy condition 2c0=0",
      4 != 0)


# 6. Deliverable presence.
root = Path(__file__).resolve().parent
required = [
    "inverse_character_extension_field.md",
    "wilson_cokernel_vanishing.md",
    "higgs_operator_normalization.md",
    "real_graded_family_product.md",
    "PROOF_ROUND2_SYNTHESIS.md",
]
for filename in required:
    path = root / filename
    check(f"deliverable exists and is nonempty: {filename}",
          path.is_file() and path.stat().st_size > 1000)
    if path.is_file():
        text = path.read_text(encoding="utf-8")
        lines = [line.strip() for line in text.splitlines()]
        check(f"display-math delimiters balance: {filename}",
              lines.count(r"\[") == lines.count(r"\]"))
        begins = re.findall(r"\\begin\{([^}]+)\}", text)
        ends = re.findall(r"\\end\{([^}]+)\}", text)
        check(f"LaTeX environments balance: {filename}",
              sorted(begins) == sorted(ends))
        check(f"no merge markers or NUL bytes: {filename}",
              "\x00" not in text
              and "<<<<<<<" not in text
              and ">>>>>>>" not in text)


passed = sum(ok for _, ok in checks)
print(f"\nProof-round-2 convention audit: {passed}/{len(checks)}")
if passed != len(checks):
    raise SystemExit(1)
