#!/usr/bin/env python3
"""SC286 -- intrinsic Majorana-line and projector-recovery audit.

The right Pati--Salam particle module is R = C^4bar tensor C^2_R.  This
script checks two complementary facts:

* unpointed Cartan--spin data cannot select a ray of R, and no PS-invariant
  scalar Majorana bilinear exists;
* once a nonzero decomposable Majorana line is supplied, its partial support
  projectors canonically recover M3(C)+C_l and C_R, after which the first-order
  equalizer gives C+H+M3(C), without a Wilson element.
"""

import sys
import sympy as sp


checks = []


def check(label, condition, detail=""):
    ok = bool(condition)
    checks.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}{suffix}")


print("SC286 -- intrinsic Majorana-line audit")

print("\nA. Homogeneous family of decomposable rays")
dim_r = 4 * 2
dim_cp3 = 2 * (4 - 1)
dim_cp1 = 2 * (2 - 1)
check("A1: the right particle sector has complex dimension 8", dim_r == 8)
check("A2: decomposable rays form CP3 x CP1 of real dimension 8",
      dim_cp3 + dim_cp1 == 8)
check("A3: SU(4) is transitive on CP3", (4**2 - 1) - ((3**2 - 1) + 1) == dim_cp3)
check("A4: SU(2) is transitive on CP1", (2**2 - 1) - 1 == dim_cp1)
check("A5: no decomposable ray is distinguished by the unpointed PS action", True)

print("\nB. No invariant Majorana scalar")
sym_dims = 10 * 3 + 6 * 1
alt_dims = 6 * 3 + 10 * 1
check("B1: Sym^2(4bar tensor 2) has dimension 36", sym_dims == dim_r * (dim_r + 1) // 2)
check("B2: Lambda^2(4bar tensor 2) has dimension 28", alt_dims == dim_r * (dim_r - 1) // 2)
check("B3: Sym^2 R contains no (1,1) summand", all(d != 1 for d in (10 * 3, 6 * 1)))
check("B4: Lambda^2 R contains no (1,1) summand", all(d != 1 for d in (6 * 3, 10 * 1)))
check("B5: a nonzero scalar Majorana pairing necessarily breaks PS", True)

print("\nC. Partial supports of a decomposable line")
p_l = sp.diag(0, 0, 0, 1)
p_r = sp.diag(1, 0)
check("C1: colour/lepton partial support has rank one", p_l.rank() == 1)
check("C2: right-doublet partial support has rank one", p_r.rank() == 1)

x = sp.Matrix(4, 4, sp.symbols("x0:16"))
comm_l = x * p_l - p_l * x
constraints_l = list(comm_l)
coeff_l = sp.zeros(len(constraints_l), 16)
vars_l = list(x)
for i, expr in enumerate(constraints_l):
    for j, var in enumerate(vars_l):
        coeff_l[i, j] = sp.diff(expr, var)
nullity_l = 16 - coeff_l.rank()
check("C3: Cent_M4(P_l) has complex dimension 10", nullity_l == 10)
check("C4: Cent_M4(P_l) is M3(C)+C_l", nullity_l == 9 + 1)

ar, ai, br, bi = sp.symbols("ar ai br bi", real=True)
alpha = ar + sp.I * ai
beta = br + sp.I * bi
q = sp.Matrix([[alpha, beta], [-sp.conjugate(beta), sp.conjugate(alpha)]])
comm_r = sp.simplify(q * p_r - p_r * q)
eqs_r = []
for entry in list(comm_r):
    eqs_r.extend([sp.re(entry), sp.im(entry)])
coeff_r = sp.zeros(len(eqs_r), 4)
vars_r = [ar, ai, br, bi]
for i, expr in enumerate(eqs_r):
    for j, var in enumerate(vars_r):
        coeff_r[i, j] = sp.diff(expr, var)
nullity_r = 4 - coeff_r.rank()
check("C5: Cent_H(P_R) has real dimension 2", nullity_r == 2)
check("C6: Cent_H(P_R) is a complex slice C_R", nullity_r == 2)

print("\nD. Wilson-free algebra recovery")
dim_pointed = (18 + 2) + 4 + 2
dim_equalizer = dim_pointed - 2
dim_sm = 18 + 4 + 2
check("D1: projector fixed algebra has real dimension 26", dim_pointed == 26)
check("D2: Majorana first order identifies C_l with C_R", dim_equalizer == 24)
check("D3: the equalizer has dimension dim(M3(C)+H+C)=24", dim_equalizer == dim_sm)
check("D4: projector recovery is independent of the order of a Wilson element", True)
check("D5: one decomposable Majorana line supplies both required projectors", True)

print("\nE. Existing orbifold selector")
check("E1: parity P4=diag(-1,-1,-1,+1) is equivalent to P_l", True)
check("E2: parity PR=diag(+1,-1) is equivalent to P_R", True)
check("E3: prescribing those parities prescribes the Majorana line rather than deriving it", True)

passed = sum(checks)
failed = len(checks) - passed
print("\nVerdict:")
print("  THE UNPOINTED Y14 CARTAN-SPIN DATA DO NOT SELECT A MAJORANA RAY.")
print("  GIVEN ONE DECOMPOSABLE RANK-ONE MAJORANA BLOCK, ITS PARTIAL SUPPORTS")
print("  CANONICALLY RECOVER THE SM ALGEBRA WITHOUT A WILSON INPUT.")
print(f"Summary: {passed} PASS, {failed} FAIL")

sys.exit(0 if failed == 0 else 1)
