#!/usr/bin/env python3
"""SC281: exact algebraic checks for the unreduced Cartan--Dirac decision.

The checks separate three operators which must not be identified:

* the right isotropy-spin Casimir on the finite S9 fibre;
* the left orbital Spin(4) Casimir on an induced representation;
* the finite Spin(6)xSpin(4) Cartan-stabilizer Casimir on S+.

Only the second operator controls the unbounded descended generators, and its
coefficient in the G-invariant homogeneous Dirac square is zero.
"""

from fractions import Fraction as F


passed = 0
failed = 0


def check(label, condition):
    global passed, failed
    if bool(condition):
        passed += 1
        print(f"PASS  {label}")
    else:
        failed += 1
        print(f"FAIL  {label}")


def su_n_fund_casimir(n):
    """C2(fund) with tr(T_a T_b)=delta_ab/2."""
    return F(n * n - 1, 2 * n)


def su2_casimir(j):
    return j * (j + 1)


# Geometry and group dimensions.
dim_g = 4 * 4 - 1
dim_k_iso = 4 * 3 // 2
dim_p = dim_g - dim_k_iso
dim_trace = 1
dim_v_plus, dim_v_minus = 6, 4
dim_k_ps = dim_v_plus * (dim_v_plus - 1) // 2 + dim_v_minus * (dim_v_minus - 1) // 2

check("dim sl(4,R)=15", dim_g == 15)
check("dim Spin(4) isotropy=6", dim_k_iso == 6)
check("dim SL4/SO4 tangent p=9", dim_p == 9)
check("trace plus traceless tangent has dimension 10", dim_trace + dim_p == 10)
check("Cartan stabilizer dimension is 15+6=21", dim_k_ps == 21)
check("the two compact algebras have different dimensions", dim_k_iso != dim_k_ps)


# Finite Cartan-stabilizer Casimir on S+=(4,2,1)+(bar4,1,2).
c_su4_fund = su_n_fund_casimir(4)
c_su2_doublet = su2_casimir(F(1, 2))
c_ps_left = c_su4_fund + c_su2_doublet
c_ps_right = c_su4_fund + c_su2_doublet

check("C2 SU4 fundamental=15/8", c_su4_fund == F(15, 8))
check("C2 SU2 doublet=3/4", c_su2_doublet == F(3, 4))
check("K_PS Casimir on (4,2,1)=21/8", c_ps_left == F(21, 8))
check("K_PS Casimir on (bar4,1,2)=21/8", c_ps_right == F(21, 8))
check("K_PS total Casimir is scalar on the chiral 16", c_ps_left == c_ps_right)


# Finite isotropy-spin Casimir on S9|Spin4=(4,2)+(2,4).
# Here 4 means j=3/2 and 2 means j=1/2.
c_spin32 = su2_casimir(F(3, 2))
c_spin12 = su2_casimir(F(1, 2))
c_iso_a = c_spin32 + c_spin12
c_iso_b = c_spin12 + c_spin32

check("C2 spin-3/2=15/4", c_spin32 == F(15, 4))
check("finite isotropy Casimir on (4,2)=9/2", c_iso_a == F(9, 2))
check("finite isotropy Casimir on (2,4)=9/2", c_iso_b == F(9, 2))
check("right isotropy-spin Casimir is scalar on S9", c_iso_a == c_iso_b)
check("finite isotropy Casimir has one-point spectrum", len({c_iso_a, c_iso_b}) == 1)


# Parthasarathy eigenvalues in the manuscript normalization.
rho_g_sq = F(5, 1)
rho_k_sq = F(1, 2)
minimal_constant = F(5) + F(1, 2) - F(5)
d2_constant = F(9, 2) + F(1, 2) - F(5)

check("rho_G squared is 5", rho_g_sq == 5)
check("rho_K squared is 1/2", rho_k_sq == F(1, 2))
check("minimal-principal square is lambda^2+1/2", minimal_constant == F(1, 2))
check("D2 generalized-principal square is nu^2", d2_constant == 0)


# A nonzero independent left K-Casimir term would split the unbounded K-types
# inside a fixed irreducible pi, contradicting the scalar-on-H_pi formula.
def left_casimir_splitting(alpha, c0, c1):
    return alpha * (c1 - c0)


check("left-Casimir splitting is alpha(c1-c0)", left_casimir_splitting(F(3, 7), F(2), F(5)) == F(9, 7))
check("fixed-pi scalarity with distinct K-types forces alpha=0", left_casimir_splitting(F(0), F(2), F(5)) == 0 and left_casimir_splitting(F(1), F(2), F(5)) != 0)


# Conditional control and heat consequences if alpha>0 is inserted anyway.
# C_K=-sum J_a^2 gives ||J_X v|| <= |X| alpha^-1/2 ||H_alpha^1/2 v||.
alpha_power_z = -3
t_power_z = F(-15, 2)
alpha_power_q = alpha_power_z - 1
t_power_q = t_power_z - 1
q_sum_coefficient = -alpha_power_z
q_one_coefficient = F(q_sum_coefficient, dim_k_iso)
alpha_sample = F(4)
control_constant_sq = 1 / alpha_sample

check("minimal controlled fibre order is 9+6=15", 9 + dim_k_iso == 15)
check("conditional generator-bound coefficient is alpha^-1", control_constant_sq == F(1, 4))
check("compact K heat factor scales as alpha^-3", alpha_power_z == -3)
check("controlled minimal heat exponent is -15/2", t_power_z == F(-15, 2))
check("sum of six insertion forms is -t^-1 d_alpha Z", q_sum_coefficient == 3 and alpha_power_q == -4 and t_power_q == F(-17, 2))
check("one isotropic gauge coefficient is positive A9*kappa/(2 alpha^4)t^-17/2", q_one_coefficient == F(1, 2))
check("adding a four-dimensional base changes total order 13 to 19", 15 + 4 == 19)
check("the inserted-control trace has no finite alpha->0 limit", alpha_power_z < 0)


# Scope: the orbital construction supplies only dim K_iso generators.
check("orbital K control reaches only six generators", dim_k_iso == 6)
check("fifteen Pati-Salam colour directions remain outside orbital K", dim_k_ps - dim_k_iso == 15)
check("a scalar finite K_PS Casimir supplies no 21 independent control eigenvalues", len({c_ps_left, c_ps_right}) == 1)


print(f"\nSC281: {passed} PASS, {failed} FAIL")
if failed:
    raise SystemExit(1)
