"""Exact E8 chamber and divisor calculation for orbifold root rigidity.

This script extends the fixed E6 chamber from proof round 6 to a full E8
positive system by adding a dominant complementary-A2 height.  It then expands
the selected sector roots in the resulting E8 simple basis.  Nonnegative
integral coefficients exhibit the roots as effective ADE divisors in one
common marked II* (E8) configuration.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations, product


PASSED = 0
TOTAL = 0


def check(label: str, condition: bool) -> None:
    global PASSED, TOTAL
    TOTAL += 1
    if not condition:
        raise AssertionError(label)
    PASSED += 1
    print(f"PASS {TOTAL:02d}: {label}")


def dot(u: tuple[Fraction, ...], v: tuple[Fraction, ...]) -> Fraction:
    return sum((x * y for x, y in zip(u, v)), Fraction())


def add(*vectors: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    return tuple(sum(xs, Fraction()) for xs in zip(*vectors))


def scale(c: Fraction, v: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    return tuple(c * x for x in v)


def sub(u: tuple[Fraction, ...], v: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    return tuple(x - y for x, y in zip(u, v))


def e8_roots() -> list[tuple[Fraction, ...]]:
    roots: list[tuple[Fraction, ...]] = []
    for i, j in combinations(range(8), 2):
        for si, sj in product((1, -1), repeat=2):
            v = [Fraction()] * 8
            v[i], v[j] = Fraction(si), Fraction(sj)
            roots.append(tuple(v))
    for signs in product((1, -1), repeat=8):
        if signs.count(-1) % 2 == 0:
            roots.append(tuple(Fraction(s, 2) for s in signs))
    return roots


def simple_roots(
    roots: list[tuple[Fraction, ...]],
    height: tuple[Fraction, ...],
) -> list[tuple[Fraction, ...]]:
    positive = {r for r in roots if dot(r, height) > 0}
    simples = []
    for r in positive:
        if not any(s != r and sub(r, s) in positive for s in positive):
            simples.append(r)
    return sorted(simples)


def invert(a: list[list[Fraction]]) -> list[list[Fraction]]:
    n = len(a)
    aug = [
        row[:] + [Fraction(int(i == j)) for j in range(n)]
        for i, row in enumerate(a)
    ]
    for col in range(n):
        pivot = next(i for i in range(col, n) if aug[i][col])
        aug[col], aug[pivot] = aug[pivot], aug[col]
        factor = aug[col][col]
        aug[col] = [x / factor for x in aug[col]]
        for row in range(n):
            if row == col:
                continue
            factor = aug[row][col]
            aug[row] = [
                x - factor * y for x, y in zip(aug[row], aug[col])
            ]
    return [row[n:] for row in aug]


def coordinates(
    vector: tuple[Fraction, ...],
    basis: list[tuple[Fraction, ...]],
) -> tuple[Fraction, ...]:
    # Matrix columns are basis vectors.
    matrix = [[basis[col][row] for col in range(8)] for row in range(8)]
    inverse = invert(matrix)
    return tuple(
        sum((inverse[i][j] * vector[j] for j in range(8)), Fraction())
        for i in range(8)
    )


def gram(basis: list[tuple[Fraction, ...]]) -> list[list[Fraction]]:
    return [[dot(x, y) for y in basis] for x in basis]


def determinant(matrix: list[list[Fraction]]) -> Fraction:
    rows = [row[:] for row in matrix]
    det = Fraction(1)
    for col in range(len(rows)):
        pivot = next((r for r in range(col, len(rows)) if rows[r][col]), None)
        if pivot is None:
            return Fraction()
        if pivot != col:
            rows[col], rows[pivot] = rows[pivot], rows[col]
            det = -det
        pivot_value = rows[col][col]
        det *= pivot_value
        rows[col] = [x / pivot_value for x in rows[col]]
        for r in range(col + 1, len(rows)):
            factor = rows[r][col]
            rows[r] = [x - factor * y for x, y in zip(rows[r], rows[col])]
    return det


def format_root(root: tuple[Fraction, ...]) -> str:
    return "(" + ", ".join(str(x) for x in root) + ")"


roots = e8_roots()
check("E8 model has 240 roots", len(roots) == 240 and len(set(roots)) == 240)

alpha = tuple(Fraction(x) for x in (1, -1, 0, 0, 0, 0, 0, 0))
beta = tuple(Fraction(x) for x in (0, 1, -1, 0, 0, 0, 0, 0))
q = add(alpha, beta)

roots_e6 = [r for r in roots if dot(r, alpha) == dot(r, beta) == 0]
height_e6 = tuple(Fraction(x) for x in (1, 3, 7, 11, 19, 29, 43, 61))
simple_e6 = simple_roots(roots_e6, height_e6)
check("fixed chamber has six E6 simple roots", len(simple_e6) == 6)

# q is dominant on A2 and orthogonal to E6.  A large coefficient preserves
# the E6 signs while making the selected sector roots positive.
height_e8 = add(height_e6, scale(Fraction(1000), q))
check("extended height is regular for E8", all(dot(r, height_e8) != 0 for r in roots))
simple_e8 = simple_roots(roots, height_e8)
check("extended chamber has eight E8 simple roots", len(simple_e8) == 8)
check(
    "the maximal E6 x A2 subsystem is not parabolic in this finite E8 chamber",
    not set(simple_e6) <= set(simple_e8),
)

gram_e8 = gram(simple_e8)
edges = sum(gram_e8[i][j] == -1 for i in range(8) for j in range(i))
off_diag = {
    gram_e8[i][j] for i in range(8) for j in range(8) if i != j
}
check(
    "simple-root Gram matrix is E8 Cartan type",
    all(gram_e8[i][i] == 2 for i in range(8))
    and off_diag <= {Fraction(0), Fraction(-1)}
    and edges == 7,
)

u0_old = alpha
u1_old = tuple(Fraction(x, 2) for x in (1, 1, -1, -1, 1, 1, 1, 1))
u2_old = tuple(Fraction(x, 2) for x in (1, -1, -1, 1, 1, 1, 1, 1))
old_selected = (u0_old, u1_old, u2_old)

check("old selected classes are E8 roots", all(u in set(roots) for u in old_selected))
check("old selected roots are positive in the finite E8 chamber", all(dot(u, height_e8) > 0 for u in old_selected))

old_coefficients = [coordinates(u, simple_e8) for u in old_selected]
for a, coeffs in enumerate(old_coefficients):
    check(
        f"u_{a} is a nonnegative integral E8 root divisor",
        all(c.denominator == 1 and c >= 0 for c in coeffs),
    )
    reconstructed = tuple(
        sum((coeffs[i] * simple_e8[i][j] for i in range(8)), Fraction())
        for j in range(8)
    )
    check(f"old u_{a} coefficients reconstruct the root", reconstructed == old_selected[a])


def e6_labels(root: tuple[Fraction, ...]) -> tuple[int, ...]:
    return tuple(int(dot(root, s)) for s in simple_e6)


def a2_class(root: tuple[Fraction, ...]) -> int:
    p0, p1 = dot(root, alpha), dot(root, beta)
    return int((2 * p0 + p1) % 3)


a2_root_set = {
    alpha,
    scale(Fraction(-1), alpha),
    beta,
    scale(Fraction(-1), beta),
    add(alpha, beta),
    scale(Fraction(-1), add(alpha, beta)),
}
anti_dominant = [r for r in roots if max(e6_labels(r)) <= 0]
sector_candidates = {
    0: [r for r in anti_dominant if r in a2_root_set],
    1: [r for r in anti_dominant if r not in a2_root_set and a2_class(r) == 1],
    2: [r for r in anti_dominant if r not in a2_root_set and a2_class(r) == 2],
}
check("anti-dominant candidate counts are 6,3,3", [len(sector_candidates[a]) for a in range(3)] == [6, 3, 3])

extensions = []
extra_pool = [r for r in roots if r not in set(simple_e6)]
for x, y in combinations(extra_pool, 2):
    basis = simple_e6 + [x, y]
    g = gram(basis)
    off = {g[i][j] for i in range(8) for j in range(8) if i != j}
    edge_count = sum(g[i][j] == -1 for i in range(8) for j in range(i))
    if (
        off <= {Fraction(0), Fraction(-1)}
        and edge_count == 7
        and determinant(g) == 1
    ):
        positive_by_sector: dict[int, list[tuple[Fraction, ...]]] = {}
        coefficients_by_root: dict[tuple[Fraction, ...], tuple[Fraction, ...]] = {}
        for a in range(3):
            positive_by_sector[a] = []
            for root in sector_candidates[a]:
                coeffs = coordinates(root, basis)
                if all(c.denominator == 1 and c >= 0 for c in coeffs):
                    positive_by_sector[a].append(root)
                    coefficients_by_root[root] = coeffs
        if all(positive_by_sector[a] for a in range(3)):
            extensions.append((basis, positive_by_sector, coefficients_by_root))
            break

check("the fixed E6 curve chamber extends to an E8 curve chamber", bool(extensions))
curve_basis, positive_by_sector, coefficients_by_root = extensions[0]
selected = tuple(positive_by_sector[a][0] for a in range(3))
selected_coefficients = [coefficients_by_root[root] for root in selected]
check("rigid effective roots exist in all three sectors", all(positive_by_sector[a] for a in range(3)))
check("selected completion uses one root in each sector", tuple(a2_class(u) for u in selected) == (0, 1, 2))
check(
    "primitive-sector roots have the pi-nef McKay degrees",
    all(sum(-x for x in e6_labels(selected[a])) == 1 for a in (1, 2))
    and all(x in (0, -1) for a in (1, 2) for x in e6_labels(selected[a])),
)

# On K3 the negative of the E8 Cartan matrix is the intersection matrix of
# eight smooth rational curves.  Every selected root is a nonnegative divisor
# on this negative-definite configuration, so its complete linear system is
# fixed even when its support is reducible.
for a, coeffs in enumerate(selected_coefficients):
    check(
        f"selected u_{a} is an effective fixed E8 divisor",
        all(c.denominator == 1 and c >= 0 for c in coeffs),
    )

# With the negative Cartan form used on K3, every selected divisor has square
# -2.  A divisor supported in a negative-definite ADE configuration is fixed:
# two distinct linearly equivalent effective members would have nonnegative
# intersection, contrary to D^2=-2 after removing common components.
check("selected K3 divisor squares are -2", all(-dot(u, u) == -2 for u in selected))
chi = [2 + (-dot(u, u)) // 2 for u in selected]
check("each selected root line has Euler characteristic one", chi == [1, 1, 1])

print("\nCompatible E8 simple roots (Euclidean-sign convention):")
for i, root in enumerate(simple_e8, start=1):
    tag = " [E6]" if root in simple_e6 else ""
    print(f"  C{i} = {format_root(root)}{tag}")

print("\nOld selected positive-root coefficient vectors in the finite E8 chamber:")
for a, coeffs in enumerate(old_coefficients):
    print(f"  old u_{a} -> {tuple(int(c) for c in coeffs)}")

print("\nRigidity-compatible finite E8 curve chamber:")
for i, root in enumerate(curve_basis, start=1):
    tag = " [contracted E6]" if root in simple_e6 else ""
    print(f"  C{i} = {format_root(root)}{tag}")
print("\nSelected fixed divisors:")
for a, root in enumerate(selected):
    print(
        f"  u_{a} = {format_root(root)}; "
        f"E6 labels={e6_labels(root)}; A2 class={a2_class(root)}; "
        f"coefficients={tuple(int(c) for c in selected_coefficients[a])}"
    )

print(f"\nAll rigidity checks passed: {PASSED}/{TOTAL}.")
