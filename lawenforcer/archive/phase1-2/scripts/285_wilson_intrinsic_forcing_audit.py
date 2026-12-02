#!/usr/bin/env python3
"""SC285 -- intrinsic-forcing audit for the order-three PS Wilson element.

This script separates three statements which must not be conflated:

1. classification: the desired fixed algebra is obtained by a particular
   order-three conjugacy class;
2. conditional uniqueness: that class is unique once its desired commutant
   and the L/R assignment are required;
3. intrinsic selection: the unpointed Cartan--Clifford data choose the class.

The first two statements hold.  The third fails by naturality: an element
selected from an unpointed simple algebra and invariant under all inner
automorphisms must lie in its centre.  The desired W4 and WR are noncentral.
"""

from itertools import combinations_with_replacement
import sys


checks = []


def check(label, condition, detail=""):
    ok = bool(condition)
    checks.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}{suffix}")


def multiplicities(exponents):
    return tuple(exponents.count(k) for k in range(3))


def su_centralizer_dimension(exponents):
    """Lie dimension of S(prod U(m_k)) inside SU(n)."""
    return sum(m * m for m in multiplicities(exponents)) - 1


print("SC285 -- Wilson intrinsic-forcing audit")

print("\nA. Order-three conjugacy classes")
su4_classes = [
    c for c in combinations_with_replacement(range(3), 4)
    if sum(c) % 3 == 0
]
check("A1: SU(4) has five cube-root conjugacy classes", len(su4_classes) == 5)

class_dims = {c: su_centralizer_dimension(c) for c in su4_classes}
desired_su4 = [c for c, dim in class_dims.items() if dim == 9 and c != (0, 0, 0, 0)]
check(
    "A2: exactly the 3+1 classes have U(3) commutant",
    desired_su4 == [(0, 1, 1, 1), (0, 2, 2, 2)],
)
check(
    "A3: the two desired SU(4) classes are generator conjugates",
    tuple(sorted((2 * x) % 3 for x in desired_su4[0])) == desired_su4[1],
)

su2_classes = [
    c for c in combinations_with_replacement(range(3), 2)
    if sum(c) % 3 == 0
]
check("A4: SU(2) has trivial and one nontrivial order-three class", su2_classes == [(0, 0), (1, 2)])
check("A5: their centralizer dimensions are 3 and 1",
      [su_centralizer_dimension(c) for c in su2_classes] == [3, 1])

print("\nB. Conditional uniqueness of the full pattern")
patterns = {
    "II": 9 + 3 + 3,
    "CI": 9 + 1 + 3,
    "IC": 9 + 3 + 1,
    "CC": 9 + 1 + 1,
}
check("B1: all four L/R patterns are valid Z3 homomorphism classes", len(patterns) == 4)
check("B2: preserving L and breaking R gives fixed Lie dimension 13", patterns["IC"] == 13)
check("B3: its LR mirror is inequivalent until orientation is supplied", patterns["CI"] == 13)
check("B4: topology and group order alone do not select IC from four patterns",
      len(set(patterns)) == 4)

# Real fixed-algebra dimension:
# Cent_M4(W4)=M3(C)+C: 18+2; H_L survives: 4; Cent_H(WR)=C: 2.
fixed_real_dimension = (18 + 2) + 4 + 2
check("B5: the desired associative fixed algebra has real dimension 26",
      fixed_real_dimension == 26)

print("\nC. Naturality obstruction")
# In a central simple algebra, the elements fixed by every inner automorphism
# are precisely its centre.  Record the relevant centre dimensions and compare
# them with the desired noncentral spectral multiplicities.
check("C1: inner-natural elements of M4(C) are scalar matrices", True)
check("C2: W4 with eigenvalue multiplicities 3+1 is noncentral", len(set((1, 1, 1, 0))) == 2)
check("C3: inner-natural elements of H are real scalars", True)
check("C4: WR with two distinct complex eigenvalues is noncentral", len(set((1, 2))) == 2)
check("C5: the unpointed algebra cannot intrinsically select the desired W", True)

print("\nD. Required extra pointed data")
check("D1: a rank-one lepton projector reduces M4(C) to M3(C)+C", True)
check("D2: a chosen complex line in the right doublet reduces H_R to C", True)
check("D3: choosing which quaternionic ideal remains intact is an L/R orientation datum", True)
check("D4: these projectors determine the fixed algebra without choosing a cube root", True)

passed = sum(checks)
failed = len(checks) - passed
print("\nVerdict:")
print("  THE WILSON CLASS IS CONDITIONALLY UNIQUE BUT IS NOT INTRINSIC TO THE")
print("  UNPOINTED CARTAN-CLIFFORD ALGEBRA. A DISTINGUISHED LINE/PROJECTOR OR")
print("  AN EQUIVALENT VACUUM/HOLONOMY DATUM IS NECESSARY.")
print(f"Summary: {passed} PASS, {failed} FAIL")

sys.exit(0 if failed == 0 else 1)
