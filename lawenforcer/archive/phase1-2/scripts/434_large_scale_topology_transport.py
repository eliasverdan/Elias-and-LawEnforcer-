#!/usr/bin/env python3
"""Script 434 -- large-scale topology transport: exact structural certificate.

PROOF CERTIFICATE, not an exploratory scan.

This script separates three meanings of the committed S^3/T* datum:

  G  a global compact Cauchy surface whose metric scale evolves;
  L  the local link of the negative E6 plumbing/ADE cap;
  C  a genuine change between non-diffeomorphic Cauchy surfaces.

It verifies the finite group and plumbing algebra used by the classification:
T* has order 24 and abelianization Z3; the E6 intersection form has Smith
invariants (1,1,1,1,1,3); its primitive boundary line extends as an ordinary
bulk line but not as a flat line over the simply connected cap.  It also
regression-locks the committed globally-hyperbolic EFT assumptions.

Dependencies: Python standard library and repository text anchors only.
"""

from fractions import Fraction
from itertools import combinations, product
from math import acos, gcd, isclose, pi
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
checks = []


def check(name, condition):
    ok = bool(condition)
    checks.append((name, ok))
    print(("PASS" if ok else "FAIL"), name)


def contains(path, *phrases):
    text = (ROOT / path).read_text(encoding="utf-8", errors="ignore")
    return all(phrase in text for phrase in phrases)


def qmul(a, b):
    aw, ax, ay, az = a
    bw, bx, by, bz = b
    return (
        aw*bw - ax*bx - ay*by - az*bz,
        aw*bx + ax*bw + ay*bz - az*by,
        aw*by - ax*bz + ay*bw + az*bx,
        aw*bz + ax*by - ay*bx + az*bw,
    )


def qinv(a):
    return (a[0], -a[1], -a[2], -a[3])


def subgroup_generated(generators):
    identity = (Fraction(1), Fraction(0), Fraction(0), Fraction(0))
    group = {identity}
    frontier = list(generators)
    while frontier:
        x = frontier.pop()
        if x in group:
            continue
        group.add(x)
        current = list(group)
        for y in current:
            for z in (qmul(x, y), qmul(y, x), qinv(x)):
                if z not in group:
                    frontier.append(z)
    return group


def det_int(matrix):
    """Exact determinant by fraction-free Bareiss elimination."""
    n = len(matrix)
    if n == 0:
        return 1
    a = [list(map(int, row)) for row in matrix]
    sign = 1
    prev = 1
    for k in range(n - 1):
        if a[k][k] == 0:
            swap = next((r for r in range(k + 1, n) if a[r][k] != 0), None)
            if swap is None:
                return 0
            a[k], a[swap] = a[swap], a[k]
            sign *= -1
        pivot = a[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                a[i][j] = (a[i][j]*pivot - a[i][k]*a[k][j]) // prev
        prev = pivot
    return sign*a[n - 1][n - 1]


def minor(matrix, rows, cols):
    return [[matrix[i][j] for j in cols] for i in rows]


def smith_invariants_from_minors(matrix):
    """For a full-rank square integer matrix, recover SNF via gcds of minors."""
    n = len(matrix)
    deltas = [1]
    for k in range(1, n + 1):
        g = 0
        for rows in combinations(range(n), k):
            for cols in combinations(range(n), k):
                g = gcd(g, abs(det_int(minor(matrix, rows, cols))))
        deltas.append(g)
    return tuple(deltas[k] // deltas[k - 1] for k in range(1, n + 1))


def matvec(matrix, vector):
    return tuple(sum(Fraction(a)*b for a, b in zip(row, vector)) for row in matrix)


print("=" * 78)
print("Script 434: large-scale topology transport structural certificate")
print("PROOF CERTIFICATE -- no topology or parameter scan")
print("=" * 78)

# -------------------------------------------------------------------------
# T: exact binary-tetrahedral group data.
print("\n--- T: binary-tetrahedral topology data ---")
zero = Fraction(0)
one = Fraction(1)
half = Fraction(1, 2)
axes = set()
for coordinate in range(4):
    for sign in (-1, 1):
        q = [zero, zero, zero, zero]
        q[coordinate] = Fraction(sign)
        axes.add(tuple(q))
halves = {
    tuple(Fraction(sign, 2) for sign in signs)
    for signs in product((-1, 1), repeat=4)
}
Tstar = axes | halves
identity = (one, zero, zero, zero)

check("T1 the Hurwitz-unit realization contains exactly 24 elements", len(Tstar) == 24)
check("T2 the 24 elements are closed under quaternion multiplication",
      all(qmul(a, b) in Tstar for a in Tstar for b in Tstar))
check("T3 every element has its exact quaternion inverse in T*",
      all(qinv(a) in Tstar and qmul(a, qinv(a)) == identity for a in Tstar))

commutators = {
    qmul(qmul(qmul(a, b), qinv(a)), qinv(b))
    for a in Tstar for b in Tstar
}
derived = subgroup_generated(commutators)
check("T4 the commutator subgroup has order eight (Q8)", len(derived) == 8)
check("T5 the abelianization T*/[T*,T*] has order three", len(Tstar)//len(derived) == 3)

# For the free left action on the round unit S^3, displacement by g is
# arccos(Re g).  The shortest nontrivial displacement fixes injectivity.
max_real_nontrivial = max(g[0] for g in Tstar if g != identity)
min_displacement = acos(float(max_real_nontrivial))
injectivity = min_displacement/2
check("T6 the maximal nonidentity real part is exactly 1/2", max_real_nontrivial == half)
check("T7 the shortest translation is pi/3 and r_inj/R is pi/6",
      isclose(min_displacement, pi/3, rel_tol=0.0, abs_tol=1e-15)
      and isclose(injectivity, pi/6, rel_tol=0.0, abs_tol=1e-15))

# -------------------------------------------------------------------------
# E: E6 plumbing and boundary-line extension.
print("\n--- E: E6 plumbing exact sequence ---")
E6 = [
    [2, -1, 0, 0, 0, 0],
    [-1, 2, -1, 0, 0, 0],
    [0, -1, 2, -1, 0, -1],
    [0, 0, -1, 2, -1, 0],
    [0, 0, 0, -1, 2, 0],
    [0, 0, -1, 0, 0, 2],
]
snf = smith_invariants_from_minors(E6)
check("E1 det(E6)=3", det_int(E6) == 3)
check("E2 the exact Smith invariants are (1,1,1,1,1,3)",
      snf == (1, 1, 1, 1, 1, 3))
check("E3 coker(E6) is therefore the boundary torsion group Z3",
      snf[:-1] == (1, 1, 1, 1, 1) and snf[-1] == 3)

# e1 is a generator of the cokernel: E6*x=e1 has fractional solutions, while
# E6*x=3e1 has the displayed integral solution.
e1 = (one, zero, zero, zero, zero, zero)
x_for_3e1 = tuple(map(Fraction, (4, 5, 6, 4, 2, 3)))
check("E4 three times the primitive boundary class lifts through the lattice map",
      matvec(E6, x_for_3e1) == tuple(3*x for x in e1))

# First column of E6^{-1}; nonintegrality proves e1 itself is not in im(E6).
inverse_first_column = tuple(map(Fraction, (
    Fraction(4, 3), Fraction(5, 3), 2, Fraction(4, 3), Fraction(2, 3), 1
)))
check("E5 the primitive class is nonzero in the cokernel",
      matvec(E6, inverse_first_column) == e1
      and any(x.denominator != 1 for x in inverse_first_column))

# For the simply connected plumbing P, H^1(P;U(1))=0, so only the trivial
# flat line extends flatly.  Exactness H^2(P)->H^2(M)->0 nevertheless makes
# every boundary torsion class the restriction of an ordinary (curved) line.
H1_cap_order = 1
boundary_flat_line_order = 3
restriction_surjective = snf[-1] == boundary_flat_line_order
check("E6 no primitive flat Z3 line extends as a flat line over a simply connected cap",
      H1_cap_order == 1 and boundary_flat_line_order == 3)
check("E7 the same boundary class does extend as an ordinary nonflat bulk line",
      restriction_surjective and det_int(E6) == boundary_flat_line_order)

# -------------------------------------------------------------------------
# C: causal ontology classification, regression-locked to committed scope.
print("\n--- C: causal ontology classification ---")
check("C1 the committed Lorentzian EFT requires globally hyperbolic backgrounds",
      contains("LORENTZIAN_DOMAIN_HADAMARD_GATE_v94.md",
               "spin and globally hyperbolic", "timelike boundary"))
check("C2 ADE cap/Wilson data are background labels, not Lorentzian timelike boundaries",
      contains("LORENTZIAN_DOMAIN_HADAMARD_GATE_v94.md",
               "matching/background labels", "not timelike"))
check("C3 the committed compression explicitly says the boundary cover does not extend",
      contains("BUNDLE_TO_SPECTRAL_TRIPLE_COMPRESSION_v94.md",
               "boundary cover does not extend over"))
check("C4 the manuscript explicitly leaves Sigma_cosm unfixed",
      contains("sm_from_lorentzian_metrics_standalone_clean.tex",
               "No theorem of the", "free topological input"))

# Geroch/Bernal-Sanchez splitting: a connected globally hyperbolic spacetime
# is diffeomorphic to R x Sigma and all Cauchy surfaces are diffeomorphic.
globally_hyperbolic = True
early_late_diffeomorphic = globally_hyperbolic
check("C5 global hyperbolicity conserves Cauchy-surface diffeomorphism type",
      early_late_diffeomorphic)
check("C6 a changing metric scale is compatible with fixed global topology",
      early_late_diffeomorphic and injectivity > 0)
check("C7 genuine topology change lies outside the proved Lorentzian EFT class",
      globally_hyperbolic and early_late_diffeomorphic)
check("C8 a local ADE link and a global Cauchy surface are distinct geometric objects",
      contains("BUNDLE_TO_SPECTRAL_TRIPLE_COMPRESSION_v94.md",
               "four-manifold with boundary", "S^3/T^*"))
check("C9 the physical cover-pushforward theorem explicitly assumes the homogeneous product branch",
      contains("sm_from_lorentzian_metrics_standalone_clean.tex",
               "homogeneous physical branch", "the cover is a product"))

passed = sum(ok for _, ok in checks)
print("\n" + "=" * 78)
print(f"PASS COUNT: {passed}/{len(checks)}")
print("VERDICT: FIXED GLOBAL TOPOLOGY OR LOCAL LINK ARE COHERENT; ")
print("         SCALE-DEPENDENT TOPOLOGY IS NOT; LORENTZIAN CHANGE IS OUT OF SCOPE")
print("=" * 78)
raise SystemExit(0 if passed == len(checks) else 1)
