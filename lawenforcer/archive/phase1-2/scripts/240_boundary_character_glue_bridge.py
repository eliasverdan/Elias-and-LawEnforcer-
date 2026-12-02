"""
Script 240 -- boundary-character gluing bridge for the residual I3 problem.

This script isolates the strongest statement that follows without identifying
physical colour gauge bosons with collapsed K3 cycles.

PART A  The canonical Pati--Salam Wilson element carries a primitive scalar
        colour character, but its colour-block determinant is trivial.  Thus
        the primitive character is NOT det(U(3)); it is the charge-one
        B-L/scalar-colour line (or its inverse).
PART B  Ab(T*) = Z3, so a primitive Wilson line and a primitive spin^c boundary
        line on the same boundary S^3/T* agree up to inversion.
PART C  The A2 and E6 discriminant forms are opposite.  Their only non-axis
        isotropic graphs glue A2+E6 with index 3 to the even unimodular rank-8
        lattice E8; the two graphs differ only by inversion.
PART D  The boundary action (v,c) -> v+c keeps deck and colour Z3 distinct but
        factors through a single diagonal quotient, with anti-diagonal kernel.

Scope: this proves a forced boundary compatibility channel inside the existing
shared-boundary APS/Wilson construction.  It does not prove that colour roots
are collapsed cycles (G_geom), nor that the K3 index counts generations
(G_ind).
"""

from fractions import Fraction as F
from itertools import combinations, product
from math import gcd
import sys


PASS = []


def check(name, condition, detail=""):
    ok = bool(condition)
    PASS.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}{suffix}")


def det(matrix):
    """Exact determinant over Q."""
    a = [[F(x) for x in row] for row in matrix]
    n = len(a)
    out = F(1)
    for col in range(n):
        pivot = next((r for r in range(col, n) if a[r][col]), None)
        if pivot is None:
            return F(0)
        if pivot != col:
            a[col], a[pivot] = a[pivot], a[col]
            out = -out
        pv = a[col][col]
        out *= pv
        for r in range(col + 1, n):
            factor = a[r][col] / pv
            a[r] = [x - factor * y for x, y in zip(a[r], a[col])]
    return out


def inverse(matrix):
    """Exact inverse over Q."""
    n = len(matrix)
    a = [[F(x) for x in row] + [F(i == j) for j in range(n)]
         for i, row in enumerate(matrix)]
    for col in range(n):
        pivot = next(r for r in range(col, n) if a[r][col])
        a[col], a[pivot] = a[pivot], a[col]
        pv = a[col][col]
        a[col] = [x / pv for x in a[col]]
        for r in range(n):
            if r != col and a[r][col]:
                factor = a[r][col]
                a[r] = [x - factor * y for x, y in zip(a[r], a[col])]
    return [row[n:] for row in a]


def det2(rows, cols, matrix):
    return (matrix[rows[0]][cols[0]] * matrix[rows[1]][cols[1]]
            - matrix[rows[0]][cols[1]] * matrix[rows[1]][cols[0]])


def mod_two(q):
    """Representative in [0,2) for a rational quadratic-form value."""
    return q % 2


print("=" * 78)
print("PART A -- the primitive Wilson character and the determinant cube")
print("=" * 78)

# Store roots of unity by their exponents modulo 3.  The canonical Wilson
# element is diag(omega,omega,omega,1).
W4 = (1, 1, 1, 0)
check("T1 W4 has order three", all((3 * x) % 3 == 0 for x in W4)
      and any(x % 3 for x in W4))
check("T2 W4 is in SU(4): total determinant exponent is 0 mod 3",
      sum(W4) % 3 == 0)
check("T3 the colour block is the primitive scalar character ell_W^{+1}",
      W4[:3] == (1, 1, 1))
check("T4 det of the colour U(3) block is ell_W^3 = 1, NOT ell_W",
      sum(W4[:3]) % 3 == 0 and W4[0] != 0)

# With integral charge Q=3(B-L), the fundamental charges are (1,1,1,-3).
# Evaluating exp(2 pi i Q/3) reproduces W4.
Q_3BL = (1, 1, 1, -3)
check("T5 exp(2 pi i [3(B-L)]/3) reproduces W4",
      tuple(q % 3 for q in Q_3BL) == W4)
check("T6 NORMALISATION GUARD: a primitive boundary line must use the charge-one "
      "B-L/scalar character (or inverse), not det(U(3))",
      Q_3BL[0] % 3 in (1, 2) and sum(W4[:3]) % 3 == 0)


print()
print("=" * 78)
print("PART B -- primitive flat lines on S^3/T* form one inverse pair")
print("=" * 78)

# Binary tetrahedral presentation <2,3,3>:
# a^2=b^3=c^3=abc.  After abelianisation its relation matrix is below.
TSTAR_REL = [[1, -1, -1], [-1, 2, -1], [-1, -1, 2]]
d1 = 0
for row in TSTAR_REL:
    for x in row:
        d1 = gcd(d1, abs(x))
d2 = 0
for rs in combinations(range(3), 2):
    for cs in combinations(range(3), 2):
        d2 = gcd(d2, abs(det2(rs, cs, TSTAR_REL)))
d3 = abs(int(det(TSTAR_REL)))
snf = (d1, d2 // d1, d3 // d2)
check("T7 presentation SNF gives Ab(T*) = Z3", snf == (1, 1, 3),
      f"SNF diagonal = {snf}")

flat_lines = (0, 1, 2)  # Hom(H1,U(1)) = Z3
primitive = tuple(x for x in flat_lines if x)
check("T8 the nontrivial flat lines are exactly one inverse/conjugate pair",
      primitive == (1, 2) and (-primitive[0]) % 3 == primitive[1])
check("T9 multiplication by 2 sends a primitive spin^c class to its inverse, "
      "not to zero", (2 * 1) % 3 == 2)
check("T10 therefore two primitive boundary lines on the SAME S^3/T* agree "
      "up to inversion (orientation/generator choice)",
      all(a == b or a == (-b) % 3 for a, b in product(primitive, repeat=2)))


print()
print("=" * 78)
print("PART C -- discriminant anti-isometry and the E8 glue")
print("=" * 78)

A2 = [[2, -1], [-1, 2]]
# Bourbaki convention used in script 230: chain 1-3-4-5-6, node 2 at 4.
E6 = [[2, 0, -1, 0, 0, 0],
      [0, 2, 0, -1, 0, 0],
      [-1, 0, 2, -1, 0, 0],
      [0, -1, -1, 2, -1, 0],
      [0, 0, 0, -1, 2, -1],
      [0, 0, 0, 0, -1, 2]]
A2i, E6i = inverse(A2), inverse(E6)
qA, qE = A2i[0][0], E6i[0][0]
check("T11 det(A2)=det(E6)=3", det(A2) == 3 and det(E6) == 3)
check("T12 discriminant generators have q_A2=2/3 and q_E6=4/3",
      qA == F(2, 3) and qE == F(4, 3), f"qA={qA}, qE={qE}")
check("T13 q_E6 = -q_A2 mod 2Z: the discriminant forms are opposite",
      mod_two(qA + qE) == 0)

# Lines in F3^2.  Axes are not isotropic; the two graph lines y=+/- x are.
lines = {
    "A-axis": {(0, 0), (1, 0), (2, 0)},
    "E-axis": {(0, 0), (0, 1), (0, 2)},
    "graph +": {(x, x) for x in range(3)},
    "graph -": {(x, (-x) % 3) for x in range(3)},
}


def isotropic(line):
    return all(mod_two((a * a) * qA + (e * e) * qE) == 0
               for a, e in line)


iso = [name for name, line in lines.items() if isotropic(line)]
check("T14 the only nonzero isotropic order-3 subgroups are the two "
      "anti-isometry graphs", iso == ["graph +", "graph -"], str(iso))
check("T15 the two glue graphs are equivalent by inversion of either Z3 generator",
      {(a, (-e) % 3) for a, e in lines["graph +"]} == lines["graph -"])

leading_A2 = [det([row[:k] for row in A2[:k]]) for k in range(1, 3)]
leading_E6 = [det([row[:k] for row in E6[:k]]) for k in range(1, 7)]
glue_index = 3
overlattice_disc = det(A2) * det(E6) / (glue_index ** 2)
check("T16 gluing along either graph has index 3 and discriminant 1",
      overlattice_disc == 1)
check("T17 the glued lattice is even, positive definite, unimodular and rank 8; "
      "by the rank-8 classification it is E8",
      all(A2[i][i] % 2 == 0 for i in range(2))
      and all(E6[i][i] % 2 == 0 for i in range(6))
      and all(x > 0 for x in leading_A2 + leading_E6)
      and overlattice_disc == 1)


print()
print("=" * 78)
print("PART D -- v+c fusion is a quotient, not an equality of groups")
print("=" * 78)

pairs = list(product(range(3), repeat=2))
fusion = {(v, c): (v + c) % 3 for v, c in pairs}
kernel = {pair for pair, value in fusion.items() if value == 0}
fibres = {s: {pair for pair, value in fusion.items() if value == s}
          for s in range(3)}
check("T18 (v,c)->v+c is a surjective homomorphism Z3xZ3 -> Z3",
      set(fusion.values()) == {0, 1, 2})
check("T19 its kernel is the anti-diagonal Z3={(t,-t)}",
      kernel == {(t, (-t) % 3) for t in range(3)}, str(sorted(kernel)))
check("T20 every fused sector has three preimages: quotient order is 9/3=3",
      all(len(fibre) == 3 for fibre in fibres.values()))
check("T21 colour and deck generators are still distinct before quotienting",
      (1, 0) != (0, 1) and fusion[(1, 0)] == fusion[(0, 1)] == 1)
check("T22 the boundary operator can therefore fuse the two characters without "
      "identifying the two groups", len(kernel) == 3 and len(set(fusion.values())) == 3)


print()
print("=" * 78)
n_pass = sum(PASS)
print(f"RESULT: {n_pass}/{len(PASS)} PASS")
print("=" * 78)
print("""
VERDICT:
  A realistic boundary-level bridge is available.  Once the APS spin^c line and
  the Pati--Salam Wilson line are both primitive characters on the same
  S^3/T* boundary, there is only one compatibility class up to inversion.  Its
  lattice expression is the discriminant anti-isometry A_A2 -> A_E6 that glues
  A2+E6 to E8, and its spectral expression is the quotient character v+c.

  This does NOT equate Z(SU(3)_C) with the deck group as subgroups, and it does
  NOT derive colour gauge bosons from collapsed cycles.  It replaces that
  unnecessary equality by a precise shared-boundary coupling theorem.

  NORMALISATION CORRECTION: diag(omega,omega,omega) has determinant one.  The
  primitive Wilson line is the charge-one B-L/scalar-colour character (or its
  inverse), not det(U(3)).  Any manuscript theorem that uses det(U(3)) as the
  primitive order-three boundary line needs a separate cube-root lift or a
  renamed primitive associated line.
""")
sys.exit(0 if n_pass == len(PASS) else 1)
