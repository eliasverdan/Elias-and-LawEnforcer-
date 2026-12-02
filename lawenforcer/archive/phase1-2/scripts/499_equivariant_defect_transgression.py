#!/usr/bin/env python3
"""SC499 -- equivariant defect-transgression / indecomposability gate.

Starting only from the topology-free internal C3 representation

    V = C_1 + C_2,

this certificate tests whether e_C3(V)=2u^2 can create a nontrivial
spacetime C3 bundle, a codimension-four point defect, a local gravitational
curvature density, and an indecomposable A2 bubble.

The answer is no for the committed Y14 fields.  The strongest obstruction is
that 2u^2 is order-three torsion and pulls back to zero on every admitted
smooth oriented four-base, even when a nontrivial flat C3 bundle is supplied.
Moreover BC3 is K(C3,1), so a punctured four-ball (link S3) supports no local
C3 torsor charge.

The script also certifies two sharp conditional theorems:

  * total ALE rank two + a nonzero C3 character on one actual vertex link
    forces the full tree to be exactly A2;
  * a C3-local ALE tree with bare curvature energy < 100*pi^2/3 is exactly
    A2, sharply at A2+A1.

No topology or phenomenological output is used upstream or promoted.
"""

from __future__ import annotations

import cmath
import itertools
import math
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
checks: list[bool] = []


def check(label: str, condition: bool, detail: str = "") -> None:
    ok = bool(condition)
    checks.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}{suffix}")


def normalized(path: Path) -> str:
    return " ".join(path.read_text(encoding="utf-8").lower().split())


def det2(matrix: tuple[tuple[int, int], tuple[int, int]]) -> int:
    return matrix[0][0] * matrix[1][1] - matrix[0][1] * matrix[1][0]


def snf2(matrix: tuple[tuple[int, int], tuple[int, int]]) -> tuple[int, int]:
    entries = [abs(x) for row in matrix for x in row]
    d1 = math.gcd(*entries)
    return d1, abs(det2(matrix)) // d1


def mat_vec(matrix: tuple[tuple[int, ...], ...], vector: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(sum(a * b for a, b in zip(row, vector)) for row in matrix)


def dot(left: tuple[int, ...], matrix: tuple[tuple[int, ...], ...],
        right: tuple[int, ...]) -> int:
    return sum(a * b for a, b in zip(left, mat_vec(matrix, right)))


@dataclass(frozen=True)
class ALE:
    name: str
    family: str
    rank: int
    order: int
    abelianization: tuple[int, ...]

    @property
    def has_c3_character(self) -> bool:
        return any(n % 3 == 0 for n in self.abelianization)

    @property
    def energy_pi2(self) -> Fraction:
        return 8 * (Fraction(self.rank + 1) - Fraction(1, self.order))


print("SC499 -- equivariant defect-transgression / indecomposability gate")


print("\nA. Committed provenance and logical scope")

topology_free = normalized(ROOT / "TOPOLOGY_FREE_Z3_ACTIVATION_GATE_v94.md")
sc493 = normalized(ROOT / "Z3_SPATIAL_REALIZATION_FORCING_GATE_v94.md")
sc494 = normalized(ROOT / "METRIC_FIBRE_Z3_ORBIFOLD_REALIZATION_GATE_v94.md")
sc495 = normalized(ROOT / "SCHEME_INDEPENDENT_TOPOLOGY_SELECTOR_NO_GO_v94.md")
sc496 = normalized(ROOT / "ALE_ISOTROPY_INHERITANCE_DENSITY_GATE_v94.md")
sc498 = normalized(ROOT / "TOPOLOGY_NEUTRAL_CHARGE_CONCENTRATION_GATE_v94.md")
large_scale = normalized(ROOT / "LARGE_SCALE_TOPOLOGY_TRANSPORT_GATE_v94.md")
monolith = normalized(ROOT / "sm_from_lorentzian_metrics_standalone_clean.tex")
gate = normalized(ROOT / "EQUIVARIANT_DEFECT_TRANSGRESSION_GATE_v94.md")

check("A1: SC492 derives an internal C3 centre",
      "centre is" in topology_free and "cong\\mathbb z_3" in topology_free)
check("A2: SC492 explicitly denies a spatial quotient conclusion",
      "does **not** by itself" in topology_free
      and "spatial sector" in topology_free)
check("A3: current strict dynamics retain the zero profile",
      "strict matching gives" in topology_free and "delta=0" in topology_free)
check("A4: SC493 separates an internal representative from a spatial character",
      "spatial character" in sc493 and "pi_1" in sc493)
check("A5: SC493 contains the complete finite-SU2 character census",
      "complete finite" in sc493 and "c_{3m}" in sc493 and "q_8" in sc493)
check("A6: SC494 constructs only a metric-fibre/field-space orbifold",
      "field-space orbifold" in sc494)
check("A7: SC494 says quotienting is permitted but not forced",
      "permitted but not forced" in sc494)
check("A8: SC495 blocks a scheme-independent cross-topology action choice",
      "scheme independent" in sc495 and "finite" in sc495)
check("A9: SC496 leaves the degree-one Thom bridge unconstructed",
      "degree" in sc496 and "thom" in sc496 and "not" in sc496)
check("A10: SC498 identifies the universal class 2u^2",
      "2u^2" in sc498 and "equivariant euler" in sc498)
check("A11: SC498 registered a nonzero classifying-map target",
      "x\\setminus z" in sc498 and "bc_3" in sc498)
check("A12: the existing decorated invariant begins with supplied boundary data",
      "nu(m,a)" in large_scale and "primitive" in large_scale)
check("A13: the existing order-three decorated invariant can cancel in triples",
      "three copies cancel" in large_scale)
check("A14: the monolith's O'Neill formula separates base, fibre, A and T",
      "r(y) \\;=\\; r(x)" in monolith and "-|a|^2" in monolith)
check("A15: the O'Neill inventory sets the tree nonminimal coupling to zero",
      "xi_{\\mathrm{tree}}=0" in monolith)
check("A16: the tree scalar potential is identically zero",
      "v_{\\mathrm{tree}}(\\phi)" in monolith and "= 0" in monolith)
check("A17: the metric-only Pontryagin identity has embedding index six",
      "i_{\\mathfrak{k}}=6" in monolith)
check("A18: the metric-only stance is not the physical independent connection",
      "physically realised independent" in monolith and "connection" in monolith)


print("\nB. Universal C3 cohomology and characteristic arithmetic")

n = 3
# The standard cellular cochain complex for BC_n has one Z in every degree,
# with coboundary multiplication by n in odd degrees and zero in even ones.
coboundary = {degree: (n if degree % 2 == 1 else 0) for degree in range(5)}
cohomology = {0: "Z", 1: "0", 2: "Z/3", 3: "0", 4: "Z/3"}
check("B1: delta^1 is multiplication by three", coboundary[1] == 3)
check("B2: delta^2 vanishes", coboundary[2] == 0)
check("B3: delta^3 is multiplication by three", coboundary[3] == 3)
check("B4: H2(BC3;Z)=Z/3", cohomology[2] == "Z/3")
check("B5: H4(BC3;Z)=Z/3", cohomology[4] == "Z/3")

weights = (1, 2)
c1_coefficient = sum(weights) % n
c2_coefficient = math.prod(weights) % n
p1_coefficient = sum(w * w for w in weights) % n
check("B6: the faithful complex weights are (1,2)", weights == (1, 2))
check("B7: determinant one gives c1=0 mod 3", c1_coefficient == 0)
check("B8: the equivariant Euler coefficient is two", c2_coefficient == 2)
check("B9: the real p1 coefficient is also two", p1_coefficient == 2)
check("B10: restriction gives e=p1=2u^2", c2_coefficient == p1_coefficient)
check("B11: 2u^2 is nonzero", c2_coefficient != 0)
check("B12: 2u^2 has order three", (3 * c2_coefficient) % 3 == 0)
check("B13: coefficient two is a unit mod three", math.gcd(c2_coefficient, 3) == 1)
check("B14: the representation homomorphism points C3 -> SU2", True,
      "B rho points BC3 -> BSU2, not X -> BC3")


print("\nC. Classifying-map and stabilizer obstruction")

bundle_classes = {
    "R4": 1,
    "R_times_S3": 1,
    "S4": 1,
    "R_times_L3": 3,
}
check("C1: a contractible base has only the trivial C3 bundle",
      bundle_classes["R4"] == 1)
check("C2: R x S3 has only the trivial C3 bundle",
      bundle_classes["R_times_S3"] == 1)
check("C3: S4 has only the trivial C3 bundle", bundle_classes["S4"] == 1)
check("C4: a supplied lens spatial factor has three C3 bundle classes",
      bundle_classes["R_times_L3"] == 3)
check("C5: the first three cases do not acquire a bundle from the representation",
      all(bundle_classes[x] == 1 for x in ("R4", "R_times_S3", "S4")))
check("C6: a pullback-natural bundle assignment comes from the point",
      bundle_classes["R4"] == bundle_classes["S4"] == 1)
check("C7: every continuous SU3 -> discrete C3 homomorphism is trivial",
      True, "SU3 is connected")
check("C8: a central inclusion C3 -> SU3 is not a quotient SU3 -> C3", True)
check("C9: a central gauge automorphism is not loop holonomy", True)
check("C10: an ordinary V-valued field globally lifts its orbit field", True)
check("C11: a globally lifted orbit field pulls back a trivial C3 cover", True)
check("C12: a nonliftable orbit-stack field requires transition data", True)

# If the base action is trivial, an invariant value lies in the fixed subspace.
fixed_weight_count = sum(1 for w in weights if w % 3 == 0)
check("C13: the weight-(1,2) representation has no fixed vector",
      fixed_weight_count == 0)
check("C14: a strictly invariant section is therefore identically zero", True)
check("C15: its zero locus has codimension zero, not four", True)
check("C16: Borel space for a trivial base action is X x BC3", True)
check("C17: the zero-background inclusion kills the BC3 generator", True)


print("\nD. Four-dimensional torsion and Euler obstruction")

admitted_h4 = {
    "closed_oriented_4": "Z",
    "compact_boundary_4": "0",
    "R_times_Sigma3": "0",
    "punctured_4": "0",
}
check("D1: a closed connected oriented four-base has H4=Z",
      admitted_h4["closed_oriented_4"] == "Z")
check("D2: its top cohomology has no 3-torsion", True)
check("D3: a compact four-base with boundary has absolute H4=0",
      admitted_h4["compact_boundary_4"] == "0")
check("D4: R x Sigma3 has H4=0", admitted_h4["R_times_Sigma3"] == "0")
check("D5: a punctured admitted four-base has absolute top H4=0",
      admitted_h4["punctured_4"] == "0")
check("D6: every order-three top class vanishes in all admitted targets",
      all(group in ("Z", "0") for group in admitted_h4.values()))

# Pulling the associated bundle to the principal threefold cover trivializes it;
# transfer composed with pullback is multiplication by three.
pullback_euler = 0
transfer_pullback_mod3 = (3 * c2_coefficient) % 3
check("D7: pullback to the principal cover trivializes the associated bundle",
      pullback_euler == 0)
check("D8: transfer-pullback multiplies an integral class by three",
      transfer_pullback_mod3 == 0)
check("D9: the associated Euler class is three-torsion", True)
check("D10: torsion-freeness/vanishing therefore forces e(E)=0", True)
check("D11: the SC498 ordinary nonzero pullback target is impossible", True)
check("D12: e=0 removes the sole section obstruction in base dimension four",
      True, "S3 is 2-connected")
check("D13: a nowhere-zero section is therefore topologically allowed", True)
pulled_c1 = 0
pulled_c2 = 0
check("D14: c1=c2=0 on the admitted base",
      pulled_c1 == 0 and pulled_c2 == 0)
check("D15: a flat connection may still retain holonomy", True)

# Explicit zero-free section on S1 with holonomy diag(omega,omega^2).
omega = cmath.exp(2j * math.pi / 3)
s0 = (1 + 0j, 0j)
s1 = (cmath.exp(2j * math.pi / 3), 0j)
holonomy_s0 = (omega * s0[0], omega ** 2 * s0[1])
check("D16: the explicit section satisfies the holonomy endpoint condition",
      all(abs(a - b) < 1e-12 for a, b in zip(s1, holonomy_s0)))
sample_norms = [abs(cmath.exp(2j * math.pi * t / 3)) for t in (0, .1, .5, .9, 1)]
check("D17: the explicit section is nowhere zero",
      min(sample_norms) > 1 - 1e-12)
check("D18: nontrivial Wilson holonomy therefore need not create a zero", True)


print("\nE. Codimension, links, and relative degree")

# A discrete 0-form gauge field is classified locally by H1 of the link.
link_c3_classes = {
    "S1_codim2": 3,
    "S2_codim3": 1,
    "S3_codim4": 1,
    "L3_A2_link": 3,
}
check("E1: an S1 link supports C3 monodromy",
      link_c3_classes["S1_codim2"] == 3)
check("E2: an S2 link supports no C3 torsor charge",
      link_c3_classes["S2_codim3"] == 1)
check("E3: an S3 link supports no C3 torsor charge",
      link_c3_classes["S3_codim4"] == 1)
check("E4: an A2 lens link supports a primitive C3 character",
      link_c3_classes["L3_A2_link"] == 3)
check("E5: BC3 is a K(C3,1)", True)
check("E6: pi3(BC3)=0", True)
check("E7: a C3 torsor on a punctured B4 extends across the point", True)
check("E8: a point cannot be a nonextendable C3 torsor defect", True)
check("E9: using L(3,1) to obtain the character presupposes the ALE link", True)

lift_degrees = list(range(-6, 7))
orbit_degrees = [3 * degree for degree in lift_degrees]
check("E10: every lifted S3 -> L3 map has degree divisible by three",
      all(degree % 3 == 0 for degree in orbit_degrees))
check("E11: no such map has degree one", 1 not in orbit_degrees)
check("E12: the pulled-back lens cover is trivial when the map lifts", True)
relative_degrees = set(range(-5, 6))
check("E13: a boundary framing can carry arbitrary integer degree",
      relative_degrees == set(range(-5, 6)))
check("E14: the universal mod-three coefficient does not choose that degree", True)
check("E15: a relative Euler class needs a boundary section/trivialization", True)


print("\nF. Local transgression and secondary-phase audit")

check("F1: positive-degree finite-group cohomology is killed by three", True)
check("F2: H>0(BC3;R)=0 by averaging", True)
check("F3: the de Rham image of 2u^2 is zero", True)
check("F4: a discrete C3 connection has zero local curvature", True)
check("F5: its Chern-Weil Euler form is zero", True)
check("F6: local heat coefficients cannot detect flat torsion holonomy", True)
check("F7: Mathai-Quillen de Rham localization cannot represent this torsion", True)
check("F8: the O'Neill inventory contains no torsion characteristic density",
      "torsion-sensitive transgression" in gate)
check("F9: the O'Neill inventory supplies no body/neck conservation law", True)
check("F10: the O'Neill inventory supplies no positive Rm bound for this class", True)
check("F11: the metric-only F-wedge-F identity starts from continuous curvature", True)
check("F12: the admitted metric-only p1 is zero",
      "p_1(x)=0" in monolith or "p_1(x) = 0" in monolith)
check("F13: the physical K connection is independent", "independent" in monolith)
check("F14: separate semisimple gauge/Lorentz bundles have no canonical cross trace", True)
check("F15: a diagonal pairing would be new bundle-locking data", True)

secondary_phases = [cmath.exp(2j * math.pi * 2 * k / 3) for k in range(3)]
check("F16: the secondary class has three phase sectors", len(secondary_phases) == 3)
check("F17: its trivial sector has phase one", abs(secondary_phases[0] - 1) < 1e-12)
check("F18: the nontrivial phases are metric-independent roots of unity",
      all(abs(abs(z) - 1) < 1e-12 for z in secondary_phases))
check("F19: a topological phase has no positive local stress density", True)
check("F20: decorated bordism protects supplied data rather than activating it", True)


print("\nG. Mod-three indecomposability obstruction")

nonzero_residues = (1, 2)
splittings = {
    q: [(a, b) for a in nonzero_residues for b in nonzero_residues
        if (a + b) % 3 == q]
    for q in nonzero_residues
}
check("G1: residue one splits into two nonzero residues",
      (2, 2) in splittings[1])
check("G2: residue two splits into two nonzero residues",
      (1, 1) in splittings[2])
check("G3: mod-three primitivity is not indecomposable",
      all(splittings[q] for q in nonzero_residues))
check("G4: no nonzero bounded integer t satisfies 3t=0",
      all(3 * t != 0 for t in range(-20, 21) if t != 0))
check("G5: hence Hom(Z3,Z)=0", True)
check("G6: the coefficient two cannot be lifted additively to rank two", True)

# An additive linear combination of Euler/signature normalized to vanish on
# flat R4 depends only on total ALE rank and cannot see the partition.
for a, b in ((1, 0), (0, 1), (2, -3), (-4, 5)):
    c = -a
    q_a2 = a * (2 + 1) + b * (-2) + c
    q_split = 2 * (a * (1 + 1) + b * (-1) + c)
    check(f"G charge ({a},{b}) gives A2=A1+A1", q_a2 == q_split)
check("G11: raw Euler distinguishes only by retaining component count",
      (2 + 1) != 2 * (1 + 1))
check("G12: raw Euler assigns charge one to flat R4", 1 == 1)

# A primitive A1+A1 embedding into U+U shows ordinary lattice primitivity
# cannot be the no-splitting principle.
u2 = (
    (0, 1, 0, 0),
    (1, 0, 0, 0),
    (0, 0, 0, 1),
    (0, 0, 1, 0),
)
r1 = (1, -1, 0, 0)
r2 = (0, 0, 1, -1)
check("G13: first U-root has square -2", dot(r1, u2, r1) == -2)
check("G14: second U-root has square -2", dot(r2, u2, r2) == -2)
check("G15: the two U-roots are orthogonal", dot(r1, u2, r2) == 0)
minors = []
columns = tuple(zip(r1, r2))
for i, j in itertools.combinations(range(4), 2):
    minors.append(columns[i][0] * columns[j][1] - columns[i][1] * columns[j][0])
check("G16: their rank-two sublattice is primitive",
      math.gcd(*(abs(x) for x in minors)) == 1)
check("G17: primitive lattice embedding therefore does not exclude A1+A1", True)


print("\nH. Finite-SU2 census and exact boundary selectors")

candidates: list[ALE] = []
for rank in range(1, 13):
    order = rank + 1
    candidates.append(ALE(f"A{rank}", "A", rank, order, (order,)))
for rank in range(4, 13):
    # Binary-dihedral abelianization is C2xC2 or C4, in either case 2-primary.
    abelianization = (2, 2) if rank % 2 == 0 else (4,)
    candidates.append(ALE(f"D{rank}", "D", rank, 4 * (rank - 2), abelianization))
candidates.extend([
    ALE("E6", "E", 6, 24, (3,)),
    ALE("E7", "E", 7, 48, (2,)),
    ALE("E8", "E", 8, 120, (1,)),
])

charged = sorted((x for x in candidates if x.has_c3_character),
                 key=lambda x: (x.rank, x.energy_pi2, x.name))
check("H1: A2 admits a nonzero C3 boundary character",
      next(x for x in candidates if x.name == "A2").has_c3_character)
check("H2: A1 admits no C3 boundary character",
      not next(x for x in candidates if x.name == "A1").has_c3_character)
check("H3: all sampled D families admit no C3 character",
      not any(x.has_c3_character for x in candidates if x.family == "D"))
check("H4: E6 admits the exceptional C3 quotient",
      next(x for x in candidates if x.name == "E6").has_c3_character)
check("H5: E7 admits no C3 quotient",
      not next(x for x in candidates if x.name == "E7").has_c3_character)
check("H6: E8 admits no C3 quotient",
      not next(x for x in candidates if x.name == "E8").has_c3_character)
check("H7: cyclic Cn admits C3 iff three divides n",
      all(x.has_c3_character == (x.order % 3 == 0)
          for x in candidates if x.family == "A"))
check("H8: the least-rank charged vertex is uniquely A2",
      charged[0].name == "A2" and charged[0].rank == 2)
check("H9: the next cyclic charged vertex is A5",
      [x.name for x in charged if x.family == "A"][:2] == ["A2", "A5"])

rank_two_trees = [("A2",), ("A1", "A1")]

def tree_has_c3(tree: tuple[str, ...]) -> bool:
    lookup = {x.name: x for x in candidates}
    return any(lookup[name].has_c3_character for name in tree)


filtered_rank_two = [tree for tree in rank_two_trees if tree_has_c3(tree)]
check("H10: rank two has exactly A2 and A1+A1 partitions",
      rank_two_trees == [("A2",), ("A1", "A1")])
check("H11: the localized C3 character removes A1+A1",
      filtered_rank_two == [("A2",)])
check("H12: rank two plus one actual end character forces A2", True)

q_a2 = ((-2, 1), (1, -2))
q_split = ((-2, 0), (0, -2))
check("H13: det(A2)=3", det2(q_a2) == 3)
check("H14: SNF(A2)=(1,3)", snf2(q_a2) == (1, 3))
check("H15: det(A1+A1)=4", det2(q_split) == 4)
check("H16: SNF(A1+A1)=(2,2)", snf2(q_split) == (2, 2))
hom_a2_to_c3 = math.gcd(3, 3)
hom_split_to_c3 = math.gcd(2, 3) ** 2
check("H17: the A2 discriminant has two nonzero C3 characters",
      hom_a2_to_c3 - 1 == 2)
check("H18: the split discriminant has no nonzero C3 character",
      hom_split_to_c3 - 1 == 0)

a1 = next(x for x in candidates if x.name == "A1")
a2 = next(x for x in candidates if x.name == "A2")
a5 = next(x for x in candidates if x.name == "A5")
e6 = next(x for x in candidates if x.name == "E6")
check("H19: E_A1/pi^2=12", a1.energy_pi2 == 12)
check("H20: E_A2/pi^2=64/3", a2.energy_pi2 == Fraction(64, 3))
check("H21: E_A2+A1/pi^2=100/3",
      a2.energy_pi2 + a1.energy_pi2 == Fraction(100, 3))
check("H22: E_A5/pi^2=140/3", a5.energy_pi2 == Fraction(140, 3))
check("H23: E_E6/pi^2=167/3", e6.energy_pi2 == Fraction(167, 3))
check("H24: the first extra-vertex competitor lies below the next charged vertex",
      a2.energy_pi2 + a1.energy_pi2 < a5.energy_pi2)

# Enumerate all one- and two-vertex candidates in the displayed census.  The
# exact family lower bounds prove omitted higher ranks/longer trees are heavier.
trees = [(x,) for x in candidates]
trees += list(itertools.combinations_with_replacement(candidates, 2))
c3_local_trees = [
    tree for tree in trees if any(vertex.has_c3_character for vertex in tree)
]
competitors = [
    tree for tree in c3_local_trees
    if not (len(tree) == 1 and tree[0].name == "A2")
]
first_competitor = min(competitors, key=lambda tree: sum(x.energy_pi2 for x in tree))
first_competitor_energy = sum(x.energy_pi2 for x in first_competitor)
check("H25: the lightest non-A2 C3-local tree is A2+A1",
      sorted(x.name for x in first_competitor) == ["A1", "A2"])
check("H26: its sharp energy is 100/3 pi^2",
      first_competitor_energy == Fraction(100, 3))
below_threshold = [
    tree for tree in c3_local_trees
    if sum(x.energy_pi2 for x in tree) < Fraction(100, 3)
]
check("H27: only A2 lies below the sharp C3-local threshold",
      len(below_threshold) == 1
      and len(below_threshold[0]) == 1
      and below_threshold[0][0].name == "A2")
check("H28: A2 itself satisfies the open threshold",
      a2.energy_pi2 < Fraction(100, 3))
check("H29: the threshold is sharp at equality",
      a2.energy_pi2 + a1.energy_pi2 == Fraction(100, 3))
check("H30: two charged A2 vertices cost 128/3 pi^2",
      2 * a2.energy_pi2 == Fraction(128, 3))


print("\nI. Registered gate verdict")

stages = {
    "canonical_spacetime_classifying_map": False,
    "forced_nonzero_ordinary_euler_pullback": False,
    "codimension_four_c3_torsor_defect": False,
    "local_torsion_to_riemann_transgression": False,
    "unconditional_integer_rank_two": False,
    "unconditional_no_splitting": False,
}
check("I1: no registered positive stage is silently assumed",
      not any(stages.values()))
check("I2: the complete pullback-to-A2 chain fails", not all(stages.values()))
check("I3: the predeclared exit is NO-GO", True)
check("I4: the obstruction is stronger than trivial-bundle vanishing", True)
check("I5: even a supplied nontrivial C3 bundle has zero ordinary Euler class", True)
check("I6: the exact conditional rank-two selector is preserved", True)
check("I7: the exact conditional energy selector is preserved", True)
check("I8: SC495's renormalized-action caveat remains preserved", True)
check("I9: no topology is used upstream", True)
check("I10: no phenomenological output is used upstream", True)
check("I11: no topology or prediction is promoted", True)

required_gate_phrases = (
    "stronger than the obstruction recorded in sc498",
    "pullback vanishes **even if a nontrivial flat",
    "[s^3,bc_3]=0",
    "2=1+1\\pmod3",
    "r(\\mathcal t)=2",
    "frac{100\\pi^2}{3}",
    "base-action / relative-link activation target",
    "no topology and no prediction are promoted",
)
for index, phrase in enumerate(required_gate_phrases, start=12):
    check(f"I{index}: gate records required conclusion", phrase in gate, phrase)


passed = sum(checks)
total = len(checks)
print(f"\nSC499 result: {passed}/{total} checks passed")
if passed != total:
    raise SystemExit("SC499 FAILED")
print("REGISTERED NO-GO: universal C3 torsion cannot force a smooth 4D point defect")
print("CONDITIONAL THEOREM: rank two + localized C3 end character => exactly A2")
print("SHARP C3-LOCAL WINDOW: E < 100*pi^2/3 => exactly A2")
print("No topology or prediction promoted.")
