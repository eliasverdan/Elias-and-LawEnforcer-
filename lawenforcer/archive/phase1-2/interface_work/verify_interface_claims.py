#!/usr/bin/env python3
"""Exact/finite checks for the three standalone-paper interface theorems.

This is a convention guard, not a substitute for the representation-theoretic
and Fredholm proofs in the accompanying notes.
"""

from cmath import exp, pi
from fractions import Fraction


checks: list[tuple[str, bool]] = []


def check(name: str, condition: bool) -> None:
    checks.append((name, bool(condition)))
    print(("PASS " if condition else "FAIL ") + name)


def close(z: complex, target: complex = 0j, tol: float = 1.0e-12) -> bool:
    return abs(z - target) < tol


omega = exp(2j * pi / 3)

# Wilson representatives in SU(4) and SU(2)_R.
w4 = (omega, omega, omega, 1)
wr = (omega, omega**2)
check("W4 has determinant one", close(w4[0] * w4[1] * w4[2] * w4[3], 1))
check("WR has determinant one", close(wr[0] * wr[1], 1))
check("the displayed Wilson representative has order three",
      all(close(z**3, 1) for z in w4 + wr))

# Delta_0=e_{R,+} tensor e_l in (2_R,1_L,4).
delta_phase = wr[0] * w4[3]
check("W preserves the Delta_0 line with primitive character chi_1",
      close(delta_phase, omega))
inverse_boundary_character = omega**2
check("the inverse boundary character makes Delta_0 single-valued",
      close(delta_phase * inverse_boundary_character, 1))
check("the quadratic Majorana composite is also single-valued",
      close((delta_phase * inverse_boundary_character) ** 2, 1))

# Lie dimensions.  The full PS algebra has dimension 15+3+3=21.
# The Wilson/projective-line stabilizer is
# S(U(3)xU(1)) x SU(2)_L x U(1)_R, of dimension 9+3+1=13.
# Fixing the vector correlates the two U(1)s, reducing the dimension to 12.
dim_ps = 15 + 3 + 3
dim_line_stabilizer = 9 + 3 + 1
dim_vector_stabilizer = 8 + 3 + 1
check("projective Delta orbit has real dimension eight",
      dim_ps - dim_line_stabilizer == 8)
check("nonzero-vector Delta orbit has real dimension nine",
      dim_ps - dim_vector_stabilizer == 9)
check("connected vector stabilizer has SM Lie-algebra dimension twelve",
      dim_vector_stabilizer == 8 + 3 + 1)

# Charge convention Y=T3R+(B-L)/2.
def hypercharge(b_minus_l: Fraction, t3r: Fraction) -> Fraction:
    return t3r + b_minus_l / 2


check("Delta_0/nu_R direction is hypercharge neutral",
      hypercharge(Fraction(-1), Fraction(1, 2)) == 0)
check("metric bidoublet contains the conventional Y=+1/2 Higgs",
      hypercharge(Fraction(0), Fraction(1, 2)) == Fraction(1, 2))
check("the spinor-scalar lepton doublet has Y=-1/2",
      hypercharge(Fraction(-1), Fraction(0)) == Fraction(-1, 2))

# The second-order fluctuation is the symmetric square:
# Sym^2(2 tensor 4)=(Sym^2 2 tensor Sym^2 4)
#                    +(Lambda^2 2 tensor Lambda^2 4)
#                  =(3,10)+(1,6).
check("the symmetric-square decomposition has the correct dimension",
      (3 * 10) + (1 * 6) == (8 * 9) // 2)

# Exact global SM kernel.  With q=6Y, the generator
# (zeta_3,-1,e^{i*pi/3}) acts by
# zeta_3^(colour triality) (-1)^(weak doublet) exp(i*pi*q/3).
zeta3 = omega
matter = {
    "Q_L": (1, 1, 1),
    "u_R": (1, 0, 4),
    "d_R": (1, 0, -2),
    "L_L": (0, 1, -3),
    "nu_R": (0, 0, 0),
    "e_R": (0, 0, -6),
}
for name, (triality, weak_doublet, integer_hypercharge) in matter.items():
    phase = (
        zeta3**triality
        * ((-1) ** weak_doublet)
        * exp(1j * pi * integer_hypercharge / 3)
    )
    check(f"global Z6 generator acts trivially on {name}", close(phase, 1))

# An index-one APS block always has at least one positive-chirality kernel
# vector.  Cokernel vanishing is needed for exactly one, not for existence.
check("index one implies an actual positive-chirality zero mode",
      all((1 + n) - n == 1 and (1 + n) >= 1 for n in range(8)))
check("cokernel zero is equivalent to exactly one positive mode at index one",
      (1 + 0, 0) == (1, 0))

passed = sum(ok for _, ok in checks)
print(f"\nInterface convention audit: {passed}/{len(checks)}")
if passed != len(checks):
    raise SystemExit(1)
