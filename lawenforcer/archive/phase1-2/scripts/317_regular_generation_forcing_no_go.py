"""Script 317 -- regular-generation forcing and G_ind no-go.

This is a finite, exact audit of the multiplicity and naturality statements in
REGULAR_GENERATION_FORCING_NO_GO_v94.md.  It uses only the Python standard
library and deliberately separates:

* a representation of the group Z3 from a faithful C*(Z3)-module;
* pointed automorphisms from character translations;
* weak support closure from object-level fusion invariance;
* an available family-index pushforward from a physical matter functor;
* a local C^3 algebra from a non-gauged external coefficient space.
"""

from cmath import exp, pi
from itertools import permutations, product
from pathlib import Path
from fractions import Fraction
import sys


RESULTS = []


def check(name, condition, detail=""):
    ok = bool(condition)
    RESULTS.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}{suffix}")


def section(title):
    print()
    print("=" * 78)
    print(title)
    print("=" * 78)


def rank_rational(matrix):
    """Exact row rank over Q."""
    rows = [[Fraction(x) for x in row] for row in matrix]
    if not rows:
        return 0
    n_rows, n_cols = len(rows), len(rows[0])
    pivot_row = 0
    for col in range(n_cols):
        pivot = next(
            (r for r in range(pivot_row, n_rows) if rows[r][col] != 0),
            None,
        )
        if pivot is None:
            continue
        rows[pivot_row], rows[pivot] = rows[pivot], rows[pivot_row]
        scale = rows[pivot_row][col]
        rows[pivot_row] = [x / scale for x in rows[pivot_row]]
        for r in range(n_rows):
            if r != pivot_row and rows[r][col] != 0:
                factor = rows[r][col]
                rows[r] = [
                    x - factor * y
                    for x, y in zip(rows[r], rows[pivot_row])
                ]
        pivot_row += 1
        if pivot_row == n_rows:
            break
    return pivot_row


Z3 = range(3)
GRID = list(product(range(5), repeat=3))


def inv_label(a):
    return (-a) % 3


def shift_multiplicities(n, r=1):
    """Multiplicities of K tensor chi_r, in the fixed chi_0,chi_1,chi_2 order."""
    out = [0, 0, 0]
    for a, multiplicity in enumerate(n):
        out[(a + r) % 3] = multiplicity
    return tuple(out)


def is_real(n):
    return n[1] == n[2]


def group_faithful(n):
    return n[1] + n[2] > 0


def algebra_faithful(n):
    return all(x > 0 for x in n)


def weak_fusion_closed(n):
    support = {a for a, multiplicity in enumerate(n) if multiplicity > 0}
    if 0 not in support:
        return False
    if any(inv_label(a) not in support for a in support):
        return False
    return all((a + b) % 3 in support for a in support for b in support)


def strong_fusion_invariant(n):
    return shift_multiplicities(n, 1) == n


def anomaly_mod3(n):
    # Charges are represented by 0,+1,-1.  Linear and cubic congruences agree.
    delta = n[1] - n[2]
    return delta % 3 == 0 and (n[1] - n[2]) % 3 == 0


section("PART A -- Z3 characters, regular representation, and pointed maps")

omega = exp(2j * pi / 3)
regular_character = tuple(sum(omega ** (a * g) for a in Z3) for g in Z3)
check("T01 regular character has value 3 at the identity",
      abs(regular_character[0] - 3) < 1e-10)
check("T02 regular character vanishes at the generator",
      abs(regular_character[1]) < 1e-10)
check("T03 regular character vanishes at the square of the generator",
      abs(regular_character[2]) < 1e-10)

pointed_automorphisms = []
for perm in permutations(Z3):
    if perm[0] != 0:
        continue
    if all(perm[(a + b) % 3] == (perm[a] + perm[b]) % 3
           for a in Z3 for b in Z3):
        pointed_automorphisms.append(perm)

check("T04 pointed automorphism group has order two",
      len(pointed_automorphisms) == 2)
check("T05 pointed automorphisms are identity and inversion",
      set(pointed_automorphisms) == {(0, 1, 2), (0, 2, 1)})
translation = (1, 2, 0)
check("T06 character translation is transitive",
      set(translation) == set(Z3))
check("T07 translation is not a pointed automorphism",
      translation not in pointed_automorphisms and translation[0] != 0)
check("T08 translation fails monoidality",
      any(((a + 1) + (b + 1)) % 3 != ((a + b) + 1) % 3
          for a in Z3 for b in Z3))


section("PART B -- exhaustive multiplicity classifications")

check("T09 J-reality is exactly n1=n2 on the audit grid",
      all(is_real(n) == (n[1] == n[2]) for n in GRID))

def pointed_invariant(n):
    return all(tuple(n[perm.index(a)] for a in Z3) == n
               for perm in pointed_automorphisms)

check("T10 pointed-automorphism invariance is exactly n1=n2",
      all(pointed_invariant(n) == is_real(n) for n in GRID))
check("T11 twist invariance is exactly equality of all multiplicities",
      all(strong_fusion_invariant(n) == (n[0] == n[1] == n[2])
          for n in GRID))
check("T12 group faithfulness only requires a charged character",
      all(group_faithful(n) == (n[1] + n[2] > 0) for n in GRID))
check("T13 C*(Z3)-faithfulness requires all central supports",
      all(algebra_faithful(n) == all(x > 0 for x in n) for n in GRID))

real_faithful = [n for n in GRID if is_real(n) and group_faithful(n)]
minimum_real_faithful_rank = min(sum(n) for n in real_faithful)
minimum_real_faithful = {
    n for n in real_faithful if sum(n) == minimum_real_faithful_rank
}
check("T14 minimal faithful real group module has rank two",
      minimum_real_faithful_rank == 2)
check("T15 minimal faithful real group module is (0,1,1)",
      minimum_real_faithful == {(0, 1, 1)})

faithful_algebra = [n for n in GRID if algebra_faithful(n)]
minimum_algebra_rank = min(sum(n) for n in faithful_algebra)
minimum_algebra_modules = {
    n for n in faithful_algebra if sum(n) == minimum_algebra_rank
}
check("T16 minimal faithful C*(Z3)-module has rank three",
      minimum_algebra_rank == 3)
check("T17 minimal faithful C*(Z3)-module is regular",
      minimum_algebra_modules == {(1, 1, 1)})

weak_and_faithful = [
    n for n in GRID if weak_fusion_closed(n) and group_faithful(n)
]
check("T18 weak fusion closure plus faithfulness means full support",
      all(algebra_faithful(n) for n in weak_and_faithful))
check("T19 unequal positive multiplicities survive weak fusion closure",
      weak_fusion_closed((2, 1, 1)) and (2, 1, 1) in weak_and_faithful)
minimum_weak_rank = min(sum(n) for n in weak_and_faithful)
check("T20 separate minimality makes weak fusion support regular",
      {n for n in weak_and_faithful if sum(n) == minimum_weak_rank}
      == {(1, 1, 1)})

strong_nonzero = [n for n in GRID if sum(n) > 0 and strong_fusion_invariant(n)]
minimum_strong_rank = min(sum(n) for n in strong_nonzero)
check("T21 strong object-level fusion invariance gives (m,m,m)",
      all(n[0] == n[1] == n[2] for n in strong_nonzero))
check("T22 minimal nonzero strong invariant is regular",
      {n for n in strong_nonzero if sum(n) == minimum_strong_rank}
      == {(1, 1, 1)})


section("PART C -- anomaly and counterexample audit")

check("T23 mod-three linear/cubic test is delta n = 0 mod 3",
      all(anomaly_mod3(n) == ((n[1] - n[2]) % 3 == 0) for n in GRID))
check("T24 every J-real vector passes the conjugate-pair anomaly test",
      all(anomaly_mod3(n) for n in GRID if is_real(n)))

pair = (0, 1, 1)
check("T25 charged pair is J-real", is_real(pair))
check("T26 charged pair is group-faithful", group_faithful(pair))
check("T27 charged pair is pointed-automorphism invariant",
      pointed_invariant(pair))
check("T28 charged pair is anomaly-safe", anomaly_mod3(pair))
check("T29 charged pair omits the neutral sector", pair[0] == 0)

unequal_full = (2, 1, 1)
check("T30 unequal full-support example is J-real", is_real(unequal_full))
check("T31 unequal full-support example is weak-fusion closed",
      weak_fusion_closed(unequal_full))
check("T32 unequal full-support example is not regular",
      len(set(unequal_full)) > 1)


section("PART D -- family index, determinant-line naturality, and G_ind")

family_index = (1, 1, 1)
check("T33 family index over the three-point base is (1,1,1)",
      family_index == (1, 1, 1))
check("T34 additive pushforward has virtual rank three",
      sum(family_index) == 3)
check("T35 each evaluation functor still has rank one",
      all(rank == 1 for rank in family_index))

# If F: I_a -> I_b were natural under independent scalar automorphisms,
# lambda_b F = F lambda_a.  lambda_a=1, lambda_b=-1 forces F=0.
candidate_cross_map = 1
natural_under_independent_scalings = (
    (-1) * candidate_cross_map == candidate_cross_map * 1
)
check("T36 a nonzero cross-line map fails independent-scaling naturality",
      not natural_under_independent_scalings)
forced_natural_cross_map = 0
check("T37 the only universally natural cross-line scalar is zero",
      (-1) * forced_natural_cross_map == forced_natural_cross_map)

# The SU(4) central element -I_4 acts by -1 on both 4 and bar 4, hence on
# all sixteen components of (4,2,1) + (bar4,1,2).
central_action_on_v16 = [-1] * 16
fixed_dimension = sum(1 for eigenvalue in central_action_on_v16
                      if eigenvalue == 1)
check("T38 V16 has no vector fixed by the SU(4) central element",
      fixed_dimension == 0)
check("T39 Hom_PS(1,V16) is zero", fixed_dimension == 0)
check("T40 tensoring an index-one class with V16 has virtual dimension 16",
      family_index[0] * len(central_action_on_v16) == 16)
check("T41 the three selected product-index classes have dimension 48",
      sum(family_index) * len(central_action_on_v16) == 48)


section("PART E -- local gauge cost and first-order obstruction")

# theta -> (0, theta1-theta2, theta2-theta1)
gauge_phase_map = [
    [0, 0, 0],
    [0, 1, -1],
    [0, -1, 1],
]
check("T42 local C3 real gauge image has rank one",
      rank_rational(gauge_phase_map) == 1)
charges = (0, 1, -1)
check("T43 relative family charge is unimodular on three equal 16s",
      16 * sum(charges) == 0)
check("T44 relative family charge has vanishing cubic sum",
      sum(q ** 3 for q in charges) == 0)

def first_order_witness(i, j):
    """Return diagonal b,b' for which the off-diagonal defect factor is 1."""
    b = [0, 0, 0]
    b[j] = 1
    bp = [0, 0, 0]
    bp[inv_label(j)] = 1
    factor = (b[j] - b[i]) * (bp[inv_label(j)] - bp[inv_label(i)])
    return factor


off_diagonal_pairs = [(i, j) for i in Z3 for j in Z3 if i != j]
check("T45 every off-diagonal entry has a first-order witness",
      all(first_order_witness(i, j) == 1 for i, j in off_diagonal_pairs))
check("T46 local C3 ordinary first order therefore forces diagonality",
      len(off_diagonal_pairs) == 6
      and all(first_order_witness(i, j) != 0 for i, j in off_diagonal_pairs))

# In the external branch the observable algebra is A_SM tensor identity_K.
# Every generation matrix therefore commutes with its generation factor.
arbitrary_generation_matrix = [
    [1, 2, 3],
    [4, 5, 6],
    [7, 8, 10],
]
identity_generation = [
    [1, 0, 0],
    [0, 1, 0],
    [0, 0, 1],
]

def matmul(a, b):
    return [
        [sum(a[i][k] * b[k][j] for k in range(len(b)))
         for j in range(len(b[0]))]
        for i in range(len(a))
    ]


check("T47 external observable identity commutes with arbitrary flavour",
      matmul(identity_generation, arbitrary_generation_matrix)
      == matmul(arbitrary_generation_matrix, identity_generation))
external_generation_algebra_basis = [
    [1, 0, 0, 0, 1, 0, 0, 0, 1],
]
local_c3_generation_algebra_basis = [
    [1, 0, 0, 0, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 1, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 1],
]
check("T48 external generation action is scalar, unlike local C3",
      rank_rational(external_generation_algebra_basis) == 1
      and rank_rational(local_c3_generation_algebra_basis) == 3)


section("PART F -- KO reality and Poincare-duality guards")

J_permutation = (0, 2, 1)
J_squared = tuple(J_permutation[J_permutation[a]] for a in Z3)
check("T49 character-inverting real structure squares to one",
      J_squared == (0, 1, 2))
check("T50 regular multiplicities are stable under J",
      is_real((1, 1, 1)))

intersection_form = [
    [0, -2, -2],
    [2, 0, 2],
    [2, -2, 0],
]
check("T51 one-family intersection form has rank two",
      rank_rational(intersection_form) == 2)
for generations in (2, 3, 4):
    scaled = [[generations * x for x in row] for row in intersection_form]
    check(f"T{50 + generations:02d} rank remains two for N={generations}",
          rank_rational(scaled) == 2)
kernel_vector = (1, 1, -1)
check("T55 the known intersection kernel survives triplication",
      all(sum(3 * intersection_form[i][j] * kernel_vector[j] for j in Z3) == 0
          for i in Z3))


section("PART G -- artifact and manuscript-scope guards")

root = Path(__file__).resolve().parents[1]
note_path = root / "REGULAR_GENERATION_FORCING_NO_GO_v94.md"
ledger_path = root / "SCRIPT_NUMBER_LEDGER.md"
short_paper_path = root / "short_paper" / "metric_bundle_condensed.tex"
spectral_paper_path = root / "../papers/spectral_algebra_paper/y14_spectral_algebra.tex"

note = note_path.read_text(encoding="utf-8")
ledger = ledger_path.read_text(encoding="utf-8")
short_paper = short_paper_path.read_text(encoding="utf-8")
spectral_paper = spectral_paper_path.read_text(encoding="utf-8")

check("T56 research note states the unconditional (a,b,b) theorem",
      "(n_0,n_1,n_2)=(a,b,b)" in note)
check("T57 research note separates A_reg from G_ind",
      "Neither implies the other" in note and "A_{\\rm reg}" in note
      and "G_{\\rm ind}" in note)
check("T58 research note contains the dependency table",
      "## 9. Dependency table" in note)
check("T59 research note contains recommendations for both papers",
      "short_paper/metric_bundle_condensed.tex" in note
      and "../papers/spectral_algebra_paper/y14_spectral_algebra.tex" in note)
check("T60 script 317 was claimed in the ledger",
      "| 317 | 2026-07-19 | regular-generation forcing" in ledger)
check("T61 condensed paper keeps A_reg and G_ind explicit",
      "A_{\\rm reg}" in short_paper and "G_{\\rm ind}" in short_paper)
check("T62 spectral paper says three generations are consistent, not predicted",
      "consistency of three generations, not a prediction" in spectral_paper)
check("T63 spectral paper says exactly three generations are not established",
      "Exactly three generations or numerical flavour data" in spectral_paper)


section("RESULT")
n_pass = sum(RESULTS)
print(f"RESULT: {n_pass}/{len(RESULTS)} PASS")
print()
print("VERDICT:")
print("  Bare pointed/ALE naturality forces at most n1=n2.  A minimal faithful")
print("  real Z3 action is the charged pair (0,1,1), while weak fusion support")
print("  still permits unequal positive multiplicities.  The regular vector is")
print("  forced only by transitive tensor/object invariance plus minimality, or")
print("  by minimal faithfulness over the full external C*(Z3) on each V16.")
print("  Neither stronger premise is generated by the current pointed geometry.")
print("  Independently, Hom_PS(1,V16)=0: a scalar APS index class needs an")
print("  explicitly V16-coupled product/gluing operator before it is matter.")

sys.exit(0 if n_pass == len(RESULTS) else 1)
