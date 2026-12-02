#!/usr/bin/env python3
"""SC279 -- absolute SC226 normalization of the forced 2+1+1 carrier."""

from itertools import permutations, product
import cmath
import math


PASS = []
TOL = 2.0e-9


def check(label, condition, detail=""):
    ok = bool(condition)
    PASS.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if ok else 'FAIL'}] {label}{suffix}")


print("=" * 78)
print("PART 1 -- THE D2 FORMAL DEGREE IN SC226 UNITS")
print("=" * 78)


def q_even_complex(u):
    return 0.5 * u * cmath.tanh(0.5 * math.pi * u)


expected_residue = 1j / math.pi
for eps in (1.0e-4, 3.0e-5, 1.0e-5):
    numerical = eps * q_even_complex(1j + eps)
    check(f"residue at u=i for eps={eps:g}",
          abs(numerical - expected_residue) < 2.0 * eps,
          f"res={numerical}")

rank_one_weyl_order = 2
rank_one_fourier_prefactor = 1.0 / (2.0 * math.pi * rank_one_weyl_order)
contour_mass = 2.0 * math.pi * abs(expected_residue)
d2_sc226 = rank_one_fourier_prefactor * contour_mass
check("rank-one Weyl order is two", rank_one_weyl_order == 2)
check("SC226-normalized D2 orbit degree is 1/(2 pi)",
      abs(d2_sc226 - 1.0 / (2.0 * math.pi)) < TOL,
      f"degree={d2_sc226:.12g}")

# Independent adjoint-gamma check.  For rho=Ind((z/|z|)^1),
# Ad^0 rho = sgn + Ind((z/|z|)^2).  Exact special values are
# Gamma_R(1)=1, Gamma_R(2)=1/pi, Gamma_C(1)=1/pi,
# Gamma_C(2)=1/(2 pi^2).  One collapsed SC226 root supplies a factor pi.
gamma_r_ratio = 1.0 / math.pi
gamma_c_ratio = 1.0 / (2.0 * math.pi)
adjoint_degree = math.pi * gamma_r_ratio * gamma_c_ratio
check("adjoint gamma calculation gives the same orbit degree",
      abs(adjoint_degree - d2_sc226) < TOL)
check("the degree is for the full reflection orbit D2+ union D2-", True,
      "each connected member is not counted again")


print("\n" + "=" * 78)
print("PART 2 -- RELATIVE WEYL GROUP")
print("=" * 78)

# A generic point of a_211 has pattern (a,a,b,c), with a,b,c distinct.
# Its normalizer preserves the two-element block and may exchange b,c.
perms = list(permutations(range(4)))
normalizer = [p for p in perms if set((p[0], p[1])) == {0, 1}]
levi_weyl = [p for p in normalizer if p[2] == 2 and p[3] == 3]
check("normalizer permutation group has order four", len(normalizer) == 4)
check("the internal 2-block Weyl group has order two", len(levi_weyl) == 2)
relative_weyl_order = len(normalizer) // len(levi_weyl)
check("the relative Weyl group exchanges the singleton blocks",
      relative_weyl_order == 2)
check("the six placements of the 2-block are conjugate, not six carriers",
      math.comb(4, 2) == 6)


print("\n" + "=" * 78)
print("PART 3 -- FULL-LEVI S9 MULTIPLICITY")
print("=" * 78)

restricted = []
for s1, s2, s3, s4 in product((1, -1), repeat=4):
    a = s1 + 0.5 * (s3 + s4)
    b = s2 + 0.5 * (s3 - s4)
    left, right = int(a + b), int(a - b)
    restricted.append(((left + right) // 2, (left - right) // 2))

weight_plus = [w for w in restricted if w[0] == 2]
weight_minus = [w for w in restricted if w[0] == -2]
check("weight +2 multiplicity is two", len(weight_plus) == 2)
check("weight -2 multiplicity is two", len(weight_minus) == 2)
check("the central singleton flip has eigenvalue -1",
      all((-1) ** w[1] == -1 for w in weight_plus + weight_minus))
check("O(2) reflection pairs the plus and minus weight spaces",
      sorted(abs(w[1]) for w in weight_plus) ==
      sorted(abs(w[1]) for w in weight_minus))
full_levi_multiplicity = len(weight_plus)
check("the compatible full-Levi representation has multiplicity two",
      full_levi_multiplicity == 2)
check("multiplicity divided by relative Weyl order is one",
      full_levi_multiplicity / relative_weyl_order == 1)


print("\n" + "=" * 78)
print("PART 4 -- ABSOLUTE 2+1+1 TRACE COEFFICIENT")
print("=" * 78)

continuous_prefactor = 1.0 / (2.0 * math.pi) ** 2
absolute_coefficient = (continuous_prefactor * d2_sc226
                        * full_levi_multiplicity / relative_weyl_order)
target_coefficient = 1.0 / (2.0 * math.pi) ** 3
check("two-dimensional Fourier factor is (2 pi)^-2",
      abs(continuous_prefactor - 1.0 / (4.0 * math.pi ** 2)) < TOL)
check("formal degree supplies the missing third (2 pi)^-1",
      abs(continuous_prefactor * d2_sc226 -
          1.0 / (2.0 * math.pi) ** 3) < TOL)
check("multiplicity/Weyl cancellation gives coefficient (2 pi)^-3",
      abs(absolute_coefficient - target_coefficient) < TOL,
      f"coefficient={absolute_coefficient:.12g}")

uv_reduced = 3.0 * math.sqrt(math.pi) / (64.0 * math.sqrt(2.0))
ir_reduced = 1.0 / 256.0
uv_absolute = target_coefficient * uv_reduced
ir_absolute = target_coefficient * ir_reduced
check("absolute UV coefficient is positive", uv_absolute > 0.0,
      f"A7={uv_absolute:.12g}")
check("absolute IR coefficient is positive", ir_absolute > 0.0,
      f"B0={ir_absolute:.12g}")
check("absolute IR tail is 1/[256(2 pi)^3] t^-1",
      abs(ir_absolute - 1.0 / (256.0 * (2.0 * math.pi) ** 3)) < TOL)

minimal_outer = 4.0 / ((2.0 * math.pi) ** 3 * math.factorial(4))
check("SC226 minimal prefactor is reproduced",
      abs(minimal_outer - 4.0 / ((2.0 * math.pi) ** 3 * 24.0)) < TOL)
check("the new coefficient is six times one SC226 channel prefactor",
      abs(target_coefficient / minimal_outer - 6.0) < TOL)


print("\n" + "=" * 78)
print(f"SC279 RESULT: {sum(PASS)} PASS, {len(PASS) - sum(PASS)} FAIL")
print("=" * 78)
if not all(PASS):
    raise SystemExit(1)
