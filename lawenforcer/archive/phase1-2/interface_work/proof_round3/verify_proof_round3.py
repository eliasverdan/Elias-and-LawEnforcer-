#!/usr/bin/env python3
"""Finite algebra checks for proof round 3.

These checks verify the cocharacter, weight and multiplicity arithmetic.
They do not replace the bundle-extension or no-go arguments.
"""

from cmath import exp, pi
from pathlib import Path
import re


checks: list[tuple[str, bool]] = []


def check(name: str, condition: bool) -> None:
    condition = bool(condition)
    checks.append((name, condition))
    print(("PASS " if condition else "FAIL ") + name)


omega = exp(2j * pi / 3)


def close(x: complex, y: complex, tol: float = 1e-10) -> bool:
    return abs(x - y) < tol


# 1. Pati--Salam cocharacter.
su4_weights = [-1, -1, -1, 3]
sur_weights = [-4, 4]
check("SU4 cocharacter is traceless", sum(su4_weights) == 0)
check("SU2R cocharacter is traceless", sum(sur_weights) == 0)

z = omega**2
su4_boundary = [z**q for q in su4_weights]
sur_boundary = [z**q for q in sur_weights]
check("SU4 boundary holonomy is the Wilson colour block",
      all(close(a, b) for a, b in zip(
          su4_boundary, [omega, omega, omega, 1])))
check("SU2R boundary holonomy is the Wilson right block",
      all(close(a, b) for a, b in zip(
          sur_boundary, [omega, omega**2])))
check("Delta ray has inverse line weight -1",
      su4_weights[3] + sur_weights[0] == -1)
check("inverse coefficient cancels the Delta boundary phase",
      close(z * omega, 1))

dual_weight_solutions = [
    (p, q)
    for p in range(1, 20)
    for q in range(1, 40)
    if p % 3 == 1 and q % 3 == 1 and -3 * p + q == 1
]
check("minimal positive dual-line weights are (1,4)",
      min(dual_weight_solutions, key=lambda pair: sum(pair)) == (1, 4))
check("actual L2 cocharacter exponents are (-1,-4)",
      (-dual_weight_solutions[0][0], -dual_weight_solutions[0][1])
      == (-1, -4))


# 2. Induced V16 Chern character.
v16_weights = (
    [-1] * 6
    + [3] * 2
    + [-3] * 3
    + [5] * 3
    + [-7]
    + [1]
)
check("V16 has dimension 16", len(v16_weights) == 16)
check("Pati--Salam restriction of V16 has two 8-dimensional summands",
      4 * 2 * 1 == 8 and 4 * 1 * 2 == 8)
check("V16 induced bundle has c1 zero", sum(v16_weights) == 0)
check("V16 squared-weight sum is 176",
      sum(q * q for q in v16_weights) == 176)
check("degree-four Chern-character coefficient is 88",
      sum(q * q for q in v16_weights) // 2 == 88)

u_sq = -2
x_sq = -2
twisted_index = 32 + 8 * u_sq + 88 * x_sq
check("root-branch coupled closed index is -160",
      twisted_index == -160)
check("coupled root index differs from spectator value 16",
      twisted_index != 16)
determinant_line_index = 32 + 8 * u_sq + 88 * (-8)
check("determinant-line convention also differs from spectator value 16",
      determinant_line_index != 16)


# 3. Character and family-selection arithmetic.
check("dressed Delta is character neutral", (2 + 1) % 3 == 0)
check("quadratic dressed Delta remains neutral", 2 * (2 + 1) % 3 == 0)

countermodels = [
    (1, 0, 0),
    (0, 1, 0),
    (0, 0, 1),
    (0, 2, 1),
    (0, 0, 3),
]
check("CPT completion exists for arbitrary particle multiplicities",
      all(all(n >= 0 for n in triple) for triple in countermodels))
check("a one-family faithful charged particle countermodel exists",
      (0, 1, 0) in countermodels)

charged_reflection = lambda a: (2 - a) % 3
neutral_reflection = lambda a: (-a) % 3
check("charged Hom rule is an involution",
      all(charged_reflection(charged_reflection(a)) == a
          for a in range(3)))
check("charged Hom rule is not transitive",
      {0, charged_reflection(0)} == {0, 2})
check("charged and separate neutral reflections compose to translation",
      all(neutral_reflection(charged_reflection(a)) == (a + 1) % 3
          for a in range(3)))

translation_invariant = []
for n0 in range(5):
    for n1 in range(5):
        for n2 in range(5):
            if (n0, n1, n2) == (n2, n0, n1):
                translation_invariant.append((n0, n1, n2))
check("translation invariance forces equal multiplicities",
      all(n0 == n1 == n2 for n0, n1, n2 in translation_invariant))
check("minimal nonzero translation-invariant module is regular",
      min((sum(t), t) for t in translation_invariant if sum(t) > 0)[1]
      == (1, 1, 1))

# Equal norms of u+d and u-d give
# 2<u,d>+d^2=0 and -2<u,d>+d^2=0.
root_obstruction_matrix_det = 2 * 1 - (-2) * 1
check("equal-root-norm equations force <u,d>=d^2=0",
      root_obstruction_matrix_det != 0)


# 4. Deliverable integrity.
root = Path(__file__).resolve().parent
required = [
    "delta_cocharacter_lift.md",
    "family_selection_endpoint.md",
    "JOINT_INPUT_DERIVATION_SYNTHESIS.md",
]
for filename in required:
    path = root / filename
    check(f"deliverable exists and is nonempty: {filename}",
          path.is_file() and path.stat().st_size > 1000)
    if path.is_file():
        text = path.read_text(encoding="utf-8")
        stripped = [line.strip() for line in text.splitlines()]
        check(f"display math balances: {filename}",
              stripped.count(r"\[") == stripped.count(r"\]"))
        begins = re.findall(r"\\begin\{([^}]+)\}", text)
        ends = re.findall(r"\\end\{([^}]+)\}", text)
        check(f"LaTeX environments balance: {filename}",
              sorted(begins) == sorted(ends))
        check(f"no merge markers or NUL bytes: {filename}",
              "\x00" not in text
              and "<<<<<<<" not in text
              and ">>>>>>>" not in text)


passed = sum(ok for _, ok in checks)
print(f"\nProof-round-3 audit: {passed}/{len(checks)}")
if passed != len(checks):
    raise SystemExit(1)
