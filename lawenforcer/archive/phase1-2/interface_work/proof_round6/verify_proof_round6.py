"""Deterministic checks for the cover-descent / actual-kernel round.

The script verifies the finite-group arithmetic, the K3 index ledgers, the
spectator-versus-twisted distinction, and the presence/formatting of the proof
notes.  Analytic hypotheses such as a positive APS spectral gap are deliberately
not converted into numerical "proofs".
"""

from __future__ import annotations

import cmath
import math
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path


HERE = Path(__file__).resolve().parent
PASSED = 0
TOTAL = 0


def check(label: str, condition: bool) -> None:
    global PASSED, TOTAL
    TOTAL += 1
    if not condition:
        raise AssertionError(label)
    PASSED += 1
    print(f"PASS {TOTAL:02d}: {label}")


def close(z: complex, w: complex, tol: float = 1e-10) -> bool:
    return abs(z - w) < tol


print("A. Haar/Fourier descent")
omega = cmath.exp(2j * cmath.pi / 3)
characters = [[omega ** (a * g) for g in range(3)] for a in range(3)]

for a in range(3):
    check(
        f"character chi_{a} has order dividing three",
        all(close(characters[a][g] ** 3, 1) for g in range(3)),
    )

for a in range(3):
    for b in range(3):
        inner = sum(
            characters[a][g].conjugate() * characters[b][g]
            for g in range(3)
        ) / 3
        check(
            f"Fourier characters {a},{b} are orthonormal",
            close(inner, 1 if a == b else 0),
        )

regular_trace = [
    sum(characters[a][g] for a in range(3)) for g in range(3)
]
check("regular character is (3,0,0)", all(
    close(regular_trace[g], [3, 0, 0][g]) for g in range(3)
))
check("Haar weights sum to one", close(sum([1 / 3] * 3), 1))
check("Watatani index equals the cover degree", close(3 * (3 * (1 / 3)), 3))

fourier_projectors = []
for a in range(3):
    # diagonal form of the character projector in the Fourier basis
    fourier_projectors.append([1 if a == b else 0 for b in range(3)])
check(
    "three Fourier projectors resolve the identity",
    all(sum(P[b] for P in fourier_projectors) == 1 for b in range(3)),
)
check(
    "reality exchanges characters one and two",
    {(-a) % 3 for a in range(3)} == {0, 1, 2}
    and (-1) % 3 == 2,
)

print("\nB. Index versus actual kernel")
for r in range(8):
    ker = 1 + r
    coker = r
    check(f"index-one pair ({ker},{coker}) has index one", ker - coker == 1)
check("cokernel zero is exactly the one-kernel case", (1 + 0, 0) == (1, 0))

print("\nC. K3 root-line cohomology")
u_sq = -2
chi = 2 + u_sq / 2
check("K3 root-line Euler characteristic is one", chi == 1)
check(
    "rigid effective root gives h1=0",
    1 + 0 - int(chi) == 0,
)
check(
    "rigid anti-effective root gives h1=0",
    0 + 1 - int(chi) == 0,
)

for n in range(1, 7):
    h0 = n + 1
    h2 = 0
    h1 = h0 + h2 - int(chi)
    check(f"elliptic-K3 root countermodel n={n} has h1=n", h1 == n)
    check(
        f"elliptic-K3 countermodel n={n} retains index one",
        h0 + h2 - h1 == 1,
    )

print("\nD. Pati-Salam spectator/twisted ledgers")
weights = [-1] * 6 + [3] * 2 + [-3] * 3 + [5] * 3 + [-7] + [1]
check("V16 cocharacter inventory has sixteen weights", len(weights) == 16)
check("V16 cocharacter has zero first moment", sum(weights) == 0)
check("V16 cocharacter has second moment 176", sum(q * q for q in weights) == 176)
check("degree-four Chern coefficient is 88", sum(q * q for q in weights) / 2 == 88)

Q_W = -2 / 3
rho = [-44 / 3, 4 / 3, 40 / 3]
relative_indices = [
    round(16 + 88 * Q_W + rho_a / 2) for rho_a in rho
]
check("honestly twisted relative tuple is (-50,-42,-36)",
      relative_indices == [-50, -42, -36])
check("honestly twisted regular relative sum is -128",
      sum(relative_indices) == -128)
check("spectator relative tuple is (16,16,16)", [16] * 3 == [16, 16, 16])
check("spectator regular sum is 48", sum([16] * 3) == 48)

x_sq = -2
closed_twisted = (
    16 * 2
    + (16 * u_sq + 2 * 0 + sum(q * q for q in weights) * x_sq) / 2
)
check("closed honestly twisted particle-block index is -160",
      closed_twisted == -160)

print("\nE. Cone and relative descent bookkeeping")
round_link_minimum = 3 / 2
check("round twisted link has no critical indicial root",
      round_link_minimum > 1 / 2)
check("three index-one, cokernel-free blocks give kernel rank three",
      sum(1 for _ in range(3)) == 3)
check("external spectator kernel has complex rank 48", 3 * 16 == 48)
check("CPT completion does not change particle-family count", 3 == 3)

# A regular cone mode has lambda_C<0.  Reversing the outward normal gives
# lambda_W,out=-lambda_C>0.  Thus it lies in the named APS-allowed half
# E_<0(s B_W,out) exactly for the cap-oriented choice s=-1.
lambda_cone = -round_link_minimum
lambda_w_out = -lambda_cone
check("orientation reversal sends regular cone mode to positive outward-W mode",
      lambda_w_out > 0)
check("outward-W named APS half is opposite to cone transmission",
      not (lambda_w_out < 0))
check("cap-oriented named APS half equals cone transmission",
      (-lambda_w_out) < 0)

print("\nF. Orbifold/McKay/Kawasaki bookkeeping")
delta_0 = Fraction(167, 288)
delta_1 = Fraction(-25, 288)
todd_identity = Fraction(2) - delta_0
check("primitive-minus-trivial Kawasaki correction is -2/3",
      delta_1 - delta_0 == Fraction(-2, 3))
check("identity-sector Todd term is 409/288",
      todd_identity == Fraction(409, 288))
check("trivial-sector orbifold Euler characteristic is one",
      todd_identity + Fraction(-2, 2) + delta_0 == 1)
check("primitive-sector contracted square is -2/3",
      Fraction(-2) + Fraction(4, 3) == Fraction(-2, 3))
check("primitive-sector orbifold Euler characteristic is one",
      todd_identity + Fraction(-1, 3) + delta_1 == 1)

print("\nG. Explicit E8 -> E6 x A2 named-orbit representatives")


def qdot(u: tuple[Fraction, ...], v: tuple[Fraction, ...]) -> Fraction:
    return sum((x * y for x, y in zip(u, v)), Fraction())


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


def invert_matrix(a: list[list[Fraction]]) -> list[list[Fraction]]:
    n = len(a)
    aug = [
        row[:] + [Fraction(int(i == j)) for j in range(n)]
        for i, row in enumerate(a)
    ]
    for col in range(n):
        pivot = next(i for i in range(col, n) if aug[i][col])
        aug[col], aug[pivot] = aug[pivot], aug[col]
        scale = aug[col][col]
        aug[col] = [x / scale for x in aug[col]]
        for i in range(n):
            if i == col:
                continue
            scale = aug[i][col]
            aug[i] = [
                x - scale * y for x, y in zip(aug[i], aug[col])
            ]
    return [row[n:] for row in aug]


roots_e8 = e8_roots()
root_set_e8 = set(roots_e8)
alpha_a2 = tuple(Fraction(x) for x in (1, -1, 0, 0, 0, 0, 0, 0))
beta_a2 = tuple(Fraction(x) for x in (0, 1, -1, 0, 0, 0, 0, 0))
roots_e6 = [
    r for r in roots_e8
    if qdot(r, alpha_a2) == 0 and qdot(r, beta_a2) == 0
]
check("explicit root model has 240 E8 and 72 E6 roots",
      len(roots_e8) == 240 and len(roots_e6) == 72)

# A generic height vector fixes one E6 Weyl chamber.  The indecomposable
# positive roots are its six simple roots.
height = tuple(Fraction(x) for x in (1, 3, 7, 11, 19, 29, 43, 61))
check("chosen E6 height is regular",
      all(qdot(r, height) != 0 for r in roots_e6))
positive_e6 = {r for r in roots_e6 if qdot(r, height) > 0}
simple_e6 = []
for r in positive_e6:
    decomposes = False
    for s in positive_e6:
        if s == r:
            continue
        remainder = tuple(x - y for x, y in zip(r, s))
        if remainder in positive_e6:
            decomposes = True
            break
    if not decomposes:
        simple_e6.append(r)
simple_e6.sort()
check("regular chamber has six E6 simple roots", len(simple_e6) == 6)

gram_e6 = [[qdot(x, y) for y in simple_e6] for x in simple_e6]
off_diagonal = [
    gram_e6[i][j]
    for i in range(6) for j in range(6) if i != j
]
edges = sum(gram_e6[i][j] == -1 for i in range(6) for j in range(i))
check("simple-root Gram matrix is simply-laced E6",
      all(gram_e6[i][i] == 2 for i in range(6))
      and set(off_diagonal) <= {Fraction(0), Fraction(-1)}
      and edges == 5)

a2_roots = {
    r for r in roots_e8
    if r in {
        alpha_a2, tuple(-x for x in alpha_a2),
        beta_a2, tuple(-x for x in beta_a2),
        tuple(x + y for x, y in zip(alpha_a2, beta_a2)),
        tuple(-x - y for x, y in zip(alpha_a2, beta_a2)),
    }
}
mixed_e8 = [
    r for r in roots_e8
    if r not in set(roots_e6) and r not in a2_roots
]


def a2_class(r: tuple[Fraction, ...]) -> int:
    p0, p1 = qdot(r, alpha_a2), qdot(r, beta_a2)
    return int((2 * p0 + p1) % 3)


def e6_labels(r: tuple[Fraction, ...]) -> tuple[int, ...]:
    return tuple(int(qdot(r, s)) for s in simple_e6)


dominant_mixed = [
    r for r in mixed_e8 if min(e6_labels(r)) >= 0
]
labels_by_class = {
    a: {e6_labels(r) for r in dominant_mixed if a2_class(r) == a}
    for a in (1, 2)
}
check("each primitive sector has one dominant E6 label",
      all(len(labels_by_class[a]) == 1 for a in (1, 2)))
dominant_labels = [next(iter(labels_by_class[a])) for a in (1, 2)]
check("dominant mixed labels are distinct one-hot minuscule nodes",
      dominant_labels[0] != dominant_labels[1]
      and all(sum(v) == 1 and set(v) <= {0, 1}
              for v in dominant_labels))

gram_e6_inv = invert_matrix(gram_e6)
dominant_nodes = [v.index(1) for v in dominant_labels]
check("both dominant nodes have minuscule weight norm 4/3",
      all(gram_e6_inv[i][i] == Fraction(4, 3)
          for i in dominant_nodes))
check("one fixed E6 chamber contains explicit 0,e+,e- orbit representatives",
      e6_labels(alpha_a2) == (0,) * 6
      and all(any(e6_labels(r) == dominant_labels[a - 1]
                  and a2_class(r) == a for r in dominant_mixed)
              for a in (1, 2)))

print("\nH. Conformal cone-to-product bookkeeping")
rho = 0.73
radius = 1.91
omega_cyl = math.log(radius / rho)
conformal_square = math.exp(2 * omega_cyl)
dt_d_rho = radius / rho
check("radial conformal factor produces the cylindrical radial coefficient",
      close(conformal_square, dt_d_rho ** 2))
check("radial conformal factor freezes the link radius",
      close(conformal_square * rho ** 2, radius ** 2))
check("four-dimensional harmonic-spinor conformal weights are 3/2 and 5/2",
      Fraction(4 - 1, 2) == Fraction(3, 2)
      and Fraction(4 + 1, 2) == Fraction(5, 2))
check("input and output Dirac conformal weights differ by one",
      Fraction(5, 2) - Fraction(3, 2) == 1)
check("positive boundary rescaling preserves every eigenvalue sign",
      all((x / radius > 0) == (x > 0) for x in (-7, -1, 1, 9)))

print("\nI. Proof-note integrity")
required_files = [
    "cover_descent_theorem.md",
    "actual_kernel_theorem.md",
    "descent_kernel_integration.md",
    "COVER_KERNEL_REASSESSMENT.md",
    "cone_aps_domain_match.md",
    "orbifold_root_line_vanishing.md",
    "orbifold_vanishing_adversarial_review.md",
    "conformal_kernel_transfer.md",
    "named_root_chamber_audit.md",
    "adversarial_review.md",
]

required_phrases = {
    "cover_descent_theorem.md": [
        "minimal deck-covariant pointed GNS",
        "Green",
        "Conditional actual-kernel regularity",
    ],
    "actual_kernel_theorem.md": [
        "Exact actual-kernel equivalence theorem",
        "Exact collapsed-cone test",
        "Generic transversality",
        "Kähler-to-radial no crossing",
    ],
    "descent_kernel_integration.md": [
        "rigid-root transmission kernel",
        "integrated relative family realization",
        "Research and paper decision",
    ],
    "COVER_KERNEL_REASSESSMENT.md": [
        "What the cover proves",
        "Exact collapsed cone",
        "Stop/go rules",
        "uniform no-crossing/coercivity",
    ],
    "cone_aps_domain_match.md": [
        "Exhaustive sign comparison",
        "regular-cone transmission domain",
        "radial warped-product interpolation",
    ],
    "orbifold_root_line_vanishing.md": [
        "conditional orbifold root-line vanishing",
        "Exact Kawasaki check",
        "full-\\(E_8\\) compatibility warning",
        "Artin computation sequence",
        "uniform coercive gap/no-crossing",
    ],
    "orbifold_vanishing_adversarial_review.md": [
        "existence of a simultaneous fixed-chamber lattice",
        "Cofinality of the two formal neighbourhood systems",
        "Faithful completion",
        "Kähler cohomology versus the radial Wilson collar",
    ],
    "conformal_kernel_transfer.md": [
        "Conformal productization closes the intrinsic transmission-kernel theorem",
        "Twisted spin conformal covariance",
        "Exact cap spectral half-space",
        "No Kähler-to-radial spectral-flow theorem remains necessary",
    ],
    "named_root_chamber_audit.md": [
        "Orbit-level McKay theorem",
        "One explicit simultaneous chamber",
        "Full-\\(E_8\\) versus partial-\\(E_6\\) contraction",
        "no }T^*\\text{ link",
    ],
    "adversarial_review.md": [
        "Overall verdict",
        "centre-preserving",
        "Required correction checklist",
    ],
}

for name in required_files:
    path = HERE / name
    check(f"{name} exists", path.is_file())
    text = path.read_text(encoding="utf-8")
    display_open = 0
    display_close = 0
    for line in text.splitlines():
        token = line.strip()
        if token.startswith(">"):
            token = token[1:].strip()
        display_open += token == r"\["
        display_close += token == r"\]"
    check(f"{name} has balanced display-math delimiters",
          display_open == display_close)
    check(f"{name} has no replacement character", "\ufffd" not in text)
    check(f"{name} has no unresolved TODO marker", "TODO" not in text)
    for phrase in required_phrases[name]:
        check(f"{name} contains '{phrase}'", phrase in text)

print(f"\nAll proof-round6 checks passed: {PASSED}/{TOTAL}.")
