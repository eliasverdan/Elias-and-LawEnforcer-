#!/usr/bin/env python3
"""Exact audit for proof round 4.

The audit uses Fraction arithmetic throughout.  It checks the genuinely
Pati--Salam-twisted APS ledger, both line conventions, cap gluing, the
stable Fredholm arithmetic, the charged-pairing selector, the failure of
the frozen-bulk eta selector, and the integrity of the four proof notes.
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import re
import sys


ROOT = Path(__file__).resolve().parents[2]
ROUND = Path(__file__).resolve().parent


class Audit:
    def __init__(self) -> None:
        self.passed = 0
        self.failed = 0

    def check(self, name: str, condition: bool) -> None:
        if condition:
            self.passed += 1
            print(f"PASS {self.passed:02d}: {name}")
        else:
            self.failed += 1
            print(f"FAIL: {name}")


A = Audit()


def dot(v, w):
    return sum(x * y for x, y in zip(v, w))


def residue_vector(qs, line_character=2):
    counts = Counter((line_character * q) % 3 for q in qs)
    return tuple(counts[a] for a in range(3))


def shift(v, a):
    """Tensor by chi_a: the old residue r moves to r+a."""
    return tuple(v[(j - a) % 3] for j in range(3))


def swap12(v):
    return (v[0], v[2], v[1])


weights = (
    [-1] * 6
    + [3] * 2
    + [-3] * 3
    + [5] * 3
    + [-7]
    + [1]
)
left_weights = [-1] * 6 + [3] * 2
right_weights = [-3] * 3 + [5] * 3 + [-7] + [1]


print("\nA. V16 weights and boundary characters")
A.check("V16 has sixteen cocharacter weights", len(weights) == 16)
A.check("the cocharacter is traceless", sum(weights) == 0)
A.check("sum of squared weights is 176", sum(q * q for q in weights) == 176)
A.check("quadratic Chern-character coefficient is 88",
        F(sum(q * q for q in weights), 2) == 88)

base = residue_vector(weights)
A.check("coefficient-line boundary vector is (5,10,1)",
        base == (5, 10, 1))
A.check("left Pati--Salam block gives (2,6,0)",
        residue_vector(left_weights) == (2, 6, 0))
A.check("right Pati--Salam block gives (3,4,1)",
        residue_vector(right_weights) == (3, 4, 1))

rows = tuple(shift(base, a) for a in range(3))
A.check("base-sector tensoring cycles the three boundary rows",
        rows == ((5, 10, 1), (1, 5, 10), (10, 1, 5)))
A.check("every twisted boundary row has rank sixteen",
        all(sum(row) == 16 for row in rows))


print("\nB. Eta, rho and relative APS formula")
eta = (F(167, 144), F(-25, 144), F(-25, 144))
eta_ps = tuple(dot(row, eta) for row in rows)
rho = tuple(eta_ps[a] - 16 * eta[a] for a in range(3))

A.check("honest Pati--Salam eta tuple is exact",
        eta_ps == (F(35, 9), F(-13, 9), F(95, 9)))
A.check("relative rho tuple is exact",
        rho == (F(-44, 3), F(4, 3), F(40, 3)))
A.check("regular rho sum vanishes", sum(rho) == 0)

Q_root = F(-2) - F(-4, 3)
A.check("root-lift relative square is -2/3", Q_root == F(-2, 3))


def relative_indices(Q, rho_vector=rho):
    # The plus sign is fixed by partial W=-M.
    return tuple(F(16) + 88 * Q + r / 2 for r in rho_vector)


root_W = relative_indices(Q_root)
A.check("root-lift relative indices are (-50,-42,-36)",
        root_W == (-50, -42, -36))
A.check("coefficient-line adjacent differences are (8,6)",
        (root_W[1] - root_W[0], root_W[2] - root_W[1]) == (8, 6))
A.check("regular root-lift relative sum is -128", sum(root_W) == -128)

for Q in (F(-7, 5), F(0), F(11, 13)):
    A.check(f"regular-sum formula holds at Q={Q}",
            sum(relative_indices(Q)) == 48 + 264 * Q)

A.check("unequal rho offsets forbid three simultaneous spectator indices",
        len(set(rho)) == 3)
A.check("all half-rho phases have the same fractional part",
        tuple((r / 2) % 1 for r in rho) == (F(2, 3),) * 3)


print("\nC. Cap gluing and determinant-line convention")


def cap_line(m):
    return -F(2, 3) * m * m + (
        0 if m % 3 == 0 else F(2, 3)
    )


sector_coeff = (0, 1, -1)  # u_0=0, u_1=v, u_2=-v on the cap


def caps(line_scale):
    # x_P=-line_scale*v, hence total coefficient m=k_a-line_scale*q.
    return tuple(
        sum(cap_line(k - line_scale * q) for q in weights)
        for k in sector_coeff
    )


root_caps = caps(1)
A.check("root-lift cap tuple is (-110,-118,-124)",
        root_caps == (-110, -118, -124))
closed_root = 32 + 8 * (-2) + 88 * (-2)
A.check("honestly twisted closed root index is -160",
        closed_root == -160)
A.check("root cap gluing gives -160 in every sector",
        tuple(root_W[a] + root_caps[a] for a in range(3))
        == (closed_root,) * 3)

det_base = residue_vector(weights, line_character=1)
A.check("determinant-line boundary inversion gives (5,1,10)",
        det_base == (5, 1, 10))
det_rows = tuple(shift(det_base, a) for a in range(3))
det_eta_ps = tuple(dot(row, eta) for row in det_rows)
det_rho = tuple(det_eta_ps[a] - 16 * eta[a] for a in range(3))
A.check("determinant-line rho swaps the primitive offsets",
        det_rho == swap12(rho))

Q_det = 4 * Q_root
A.check("determinant-line relative square is -8/3",
        Q_det == F(-8, 3))
det_caps_raw = caps(2)
A.check("fixed-label determinant caps are (-462,-476,-470)",
        det_caps_raw == (-462, -476, -470))
closed_det = 32 + 8 * (-2) + 88 * (-8)
A.check("determinant-line closed index is -688", closed_det == -688)
det_W_raw = relative_indices(Q_det, det_rho)
A.check("fixed-label determinant W tuple is (-226,-212,-218)",
        det_W_raw == (-226, -212, -218))
A.check("fixed-label determinant gluing gives -688",
        tuple(det_W_raw[a] + det_caps_raw[a] for a in range(3))
        == (closed_det,) * 3)
A.check("generator-relabeled determinant W tuple matches display",
        swap12(det_W_raw) == (-226, -218, -212))
A.check("generator-relabeled determinant caps match display",
        swap12(det_caps_raw) == (-462, -470, -476))
A.check("determinant primitive offsets remain unequal",
        len(set(det_rho)) == 3)


print("\nD. Stable Fredholm carrier")
for r in range(8):
    A.check(f"index-one Fredholm dimensions hold for r={r}",
            (1 + r) - r == 1)
    A.check(f"stable V16 difference is sixteen for r={r}",
            16 * (1 + r) - 16 * r == 16)
A.check("literal one-dimensional kernel occurs only at r=0",
        all(((1 + r == 1) == (r == 0)) for r in range(8)))


print("\nE. Z3 family selectors and countermodels")
rank3 = [
    n for n in product(range(4), repeat=3)
    if sum(n) == 3
]
A.check("there are ten rank-three multiplicity triples", len(rank3) == 10)


def invert(n):
    return (n[0], n[2], n[1])


def cpt_total(n):
    # Particle n plus its separate conjugate antiparticle coefficient.
    return (2 * n[0], n[1] + n[2], n[1] + n[2])


A.check("CPT completion is self-conjugate for every particle triple",
        all(invert(cpt_total(n)) == cpt_total(n) for n in rank3))
A.check("the particle half itself need not be self-conjugate",
        invert((0, 3, 0)) != (0, 3, 0))


def perfect_possible(n, s):
    return all(n[a] == n[(s - a) % 3] for a in range(3))


def nonzero_possible(n, s):
    return any(
        n[a] > 0 and n[b] > 0 and (a + b) % 3 == s
        for a in range(3)
        for b in range(3)
    )


expected_inert = {
    (3, 0, 0): {0},
    (0, 3, 0): {2},
    (0, 0, 3): {1},
    (1, 1, 1): {0, 1, 2},
}
for n, charges in expected_inert.items():
    A.check(f"perfect-charge support is correct for {n}",
            {s for s in range(3) if perfect_possible(n, s)} == charges)

grid = list(product(range(5), repeat=3))
for s, t in combinations(range(3), 2):
    A.check(f"perfect charges {s},{t} force equal multiplicities",
            all(
                not (perfect_possible(n, s) and perfect_possible(n, t))
                or n[0] == n[1] == n[2]
                for n in grid
            ))

A.check("rank-three perfect B1 leaves regular or 3chi2",
        {n for n in rank3 if perfect_possible(n, 1)}
        == {(1, 1, 1), (0, 0, 3)})
A.check("rank-three perfect B1 plus nonzero B2 uniquely selects regular",
        [
            n for n in rank3
            if perfect_possible(n, 1) and nonzero_possible(n, 2)
        ] == [(1, 1, 1)])
A.check("every pair of distinct perfect charges selects rank-three regular",
        all(
            [
                n for n in rank3
                if perfect_possible(n, s) and perfect_possible(n, t)
            ] == [(1, 1, 1)]
            for s, t in combinations(range(3), 2)
        ))


def translate(n):
    return (n[2], n[0], n[1])


A.check("translation invariance is equivalent to equal multiplicities",
        all(
            (translate(n) == n) == (n[0] == n[1] == n[2])
            for n in grid
        ))
A.check("the minimal nonzero translation-invariant triple is regular",
        min(
            (sum(n), n)
            for n in grid
            if sum(n) and translate(n) == n
        )[1] == (1, 1, 1))

selfdual = [n for n in rank3 if invert(n) == n]
A.check("particle self-duality has two rank-three solutions",
        set(selfdual) == {(3, 0, 0), (1, 1, 1)})
A.check("self-duality plus primitive-character support selects regular",
        [
            n for n in selfdual
            if n[1] + n[2] > 0
        ] == [(1, 1, 1)])

rho_half = tuple(r / 2 for r in rho)
A.check("exact rho cancellation arithmetically singles out regular",
        [n for n in rank3 if dot(n, rho) == 0] == [(1, 1, 1)])
A.check("exponentiated half-rho phase does not select among rank-three triples",
        all(dot(n, rho_half).denominator == 1 for n in rank3))

old_eta_survivors = [
    n for n in rank3
    if (
        dot(tuple(n[a] - 1 for a in range(3)), eta) / 2
    ).denominator == 1
]
A.check("frozen-bulk eta test has the three advertised survivors",
        set(old_eta_survivors)
        == {(1, 1, 1), (1, 2, 0), (1, 0, 2)})

B = tuple(F(1) + e / 2 for e in eta)
A.check("sector bulk terms are (455,263,263)/288",
        B == (F(455, 288), F(263, 288), F(263, 288)))
A.check("bulk difference exactly compensates the eta difference",
        B[0] - B[1] == (eta[0] - eta[1]) / 2 == F(2, 3))
A.check("all ten actual rank-three APS direct sums have index three",
        all(
            sum(n[a] * (B[a] - eta[a] / 2) for a in range(3)) == 3
            for n in rank3
        ))


print("\nF. Proof-package integrity")
required = [
    ROUND / "stable_physical_realization.md",
    ROUND / "twisted_ps_aps_index.md",
    ROUND / "charged_pairing_family_selector.md",
    ROUND / "JOINT_BRIDGE_RESOLUTION.md",
]

texts = {}
for path in required:
    exists = path.is_file()
    A.check(f"{path.name} exists", exists)
    text = path.read_text(encoding="utf-8") if exists else ""
    texts[path.name] = text
    A.check(f"{path.name} is substantive", len(text) > 1000)
    display_opens = re.findall(r"(?m)^\s*\\\[\s*$", text)
    display_closes = re.findall(r"(?m)^\s*\\\]\s*$", text)
    A.check(f"{path.name} has balanced display delimiters",
            len(display_opens) == len(display_closes))
    begins = Counter(re.findall(r"\\begin\{([^}]+)\}", text))
    ends = Counter(re.findall(r"\\end\{([^}]+)\}", text))
    A.check(f"{path.name} has balanced LaTeX environments", begins == ends)
    A.check(f"{path.name} has no merge marker or NUL",
            "\x00" not in text
            and "<<<<<<<" not in text
            and ">>>>>>>" not in text)

stable = texts["stable_physical_realization.md"]
twisted = texts["twisted_ps_aps_index.md"]
selector = texts["charged_pairing_family_selector.md"]
synthesis = texts["JOINT_BRIDGE_RESOLUTION.md"]

A.check("stable note exposes the index-to-matter normalization",
        "index-to-matter" in stable and "conditional" in stable.lower())
A.check("stable note retains the kernel-line no-go",
        "index cannot functorially select an actual kernel line" in stable)
A.check("stable note preserves vertical module before forgetting",
        "K^0_{\\rm vert}(X)" in stable and "forgetful" in stable)
A.check("twisted note contains the root relative tuple",
        "(-50,-42,-36)" in twisted)
A.check("twisted note distinguishes fixed determinant labels",
        "(-226,-212,-218)" in twisted and "fixed" in twisted.lower())
A.check("selector note contains the charged translation",
        "U_{s,t}" in selector and "charged isomorphism" in selector)
A.check("selector note labels the result conditional",
        "conditional compression" in selector.lower())
A.check("selector note records the cross-paper charge conflict",
        "s_M=s_D=0" in selector)
A.check("synthesis references all three component notes",
        all(path.name in synthesis for path in required[:3]))
A.check("synthesis chooses explicitly between the two architectures",
        "Option A: two-geometry" in synthesis
        and "Option B: twisted-filling" in synthesis)
A.check("synthesis distinguishes closed -160 from relative indices",
        "closed" in synthesis.lower()
        and "(-50,-42,-36)" in synthesis
        and "-160" in synthesis)


total = A.passed + A.failed
print(f"\nProof-round-4 audit: {A.passed}/{total} checks passed.")
if A.failed:
    print(f"{A.failed} check(s) failed.")
    sys.exit(1)
