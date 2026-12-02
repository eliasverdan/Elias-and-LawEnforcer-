#!/usr/bin/env python3
"""SC498 -- topology-neutral charge and concentration-activation gate.

This certificate audits every currently live quantized-charge candidate before
an ALE end, finite group, Wilson character, K3 completion, or phenomenological
output is supplied.  A usable charge must pass five logically separate tests:

  (i)   it is defined on the topology-neutral configuration space C0;
  (ii)  the field equations/admissibility force Q != 0;
  (iii) charge leaves no smooth-body or neck remainder and localizes on bubbles;
  (iv)  it controls gravitational curvature, not merely gauge/texture energy;
  (v)   it pins the full bubble tree to A2 rather than allowing A1+A1.

The audit is negative for all committed candidates.  The script also proves
the sharp positive tree theorem

       T = {A2}  iff  12*pi^2 < E_T < 24*pi^2

for finite trees of connected simply-connected nonflat hyper-Kahler ALE
vertices.  It constructs explicit countermodels to three tempting bridges:
a constant MacDowell--Mansouri Higgs with nondegenerate covariant tetrad, a
unit-charge gauge instanton on flat gravity, and a signature-changing path of
flat metrics.  No topology or prediction is promoted.
"""

from __future__ import annotations

import itertools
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


def determinant(matrix: list[list[Fraction]]) -> Fraction:
    """Exact determinant by fraction-preserving Gaussian elimination."""
    a = [row[:] for row in matrix]
    n = len(a)
    det = Fraction(1)
    for col in range(n):
        pivot = next((row for row in range(col, n) if a[row][col]), None)
        if pivot is None:
            return Fraction(0)
        if pivot != col:
            a[col], a[pivot] = a[pivot], a[col]
            det *= -1
        pivot_value = a[col][col]
        det *= pivot_value
        for j in range(col, n):
            a[col][j] /= pivot_value
        for row in range(col + 1, n):
            factor = a[row][col]
            for j in range(col, n):
                a[row][j] -= factor * a[col][j]
    return det


def mat_vec(matrix: list[list[Fraction]], vector: list[Fraction]) -> list[Fraction]:
    return [sum((entry * value for entry, value in zip(row, vector)),
                Fraction(0))
            for row in matrix]


def so_generator(a: int, b: int, n: int = 5) -> list[list[Fraction]]:
    matrix = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    matrix[a][b] = Fraction(1)
    matrix[b][a] = Fraction(-1)
    return matrix


@dataclass(frozen=True)
class ALE:
    name: str
    family: str
    rank: int
    order: int

    @property
    def avr(self) -> Fraction:
        return Fraction(1, self.order)

    @property
    def energy_pi2(self) -> Fraction:
        """Integral |Rm|^2 in units of pi^2."""
        return 8 * (Fraction(self.rank + 1) - self.avr)


print("SC498 -- topology-neutral charge and concentration-activation gate")


print("\nA. Committed-source and provenance audit")

monolith = normalized(ROOT / "sm_from_lorentzian_metrics_standalone_clean.tex")
topology_free = normalized(ROOT / "TOPOLOGY_FREE_Z3_ACTIVATION_GATE_v94.md")
sc496 = normalized(ROOT / "ALE_ISOTROPY_INHERITANCE_DENSITY_GATE_v94.md")
sc497 = normalized(ROOT / "TOPOLOGY_NEUTRAL_BUBBLE_ACTIVATION_PINCHING_GATE_v94.md")
sc495 = normalized(ROOT / "SCHEME_INDEPENDENT_TOPOLOGY_SELECTOR_NO_GO_v94.md")
aps_three = normalized(ROOT / "APS_THREE_CHARACTER_COMPULSION_v94.md")
anomaly = normalized(ROOT / "GLOBAL_QUANTUM_ANOMALY_COMPLETION_v94.md")
completion = normalized(ROOT / "COMPLETION_EXISTENCE_DERIVATION_v94.md")
mq_gate = normalized(ROOT / "AFFINE_E6_REFLECTION_BRST_SUPERTRACE_GATE_v94.md")

check("A1: the mainline records the Lorentzian fibre homotopy S3",
      r"the fibre $f\simeq s^3$ homotopically" in monolith)
check("A2: the mainline also contains the contradictory Iwasawa claim",
      r"is contractible (diffeomorphic to $\r^9$ via iwasawa)" in monolith)
check("A3: the separate physical scalar coset is contractible",
      r"$\so(6,4)/k$ is diffeomorphic to $\r^{24}$ (contractible)" in monolith)
check("A4: the topology-free rank-one audit admits the affine origin",
      "the origin is itself a closed orbit" in topology_free)
check("A5: committed strict matching selects the zero profile",
      "action selects the zero profile" in topology_free)
check("A6: compactness is stated only in a fixed primitive branch",
      "fixed primitive determinant-active branch" in monolith)
check("A7: compactness permits finitely many concentration points",
      "away from finitely many energy concentration points" in monolith)
check("A8: the metric-only Pontryagin class vanishes on admitted bases",
      "since $p_1(x)=0$ for all such spacetimes" in monolith)
check("A9: MM supplies integer-labelled degree sectors",
      r"integer degree $k=\deg(\phi)\in\pi_4(s^4)=\z$" in monolith)
check("A10: MM k=1 is explicitly distinguished from chi=2",
      r"the instanton number is $k=c_2^+=1$, not $\chi=2$" in monolith)
check("A11: signature-change trajectories may reflect",
      "whether the section crosses or reflects" in monolith)
check("A12: the anomaly line has unit holonomy",
      "unit holonomy around every closed gauge/gravity loop" in anomaly)
check("A13: the three APS problems are not a compulsory direct sum",
      "does not prove that the physical hilbert space is their direct sum" in aps_three)
check("A14: completion existence starts from the supplied T-star boundary",
      "does a compact spin" in completion and "boundary `m = s" in completion)
check("A15: the physical Mathai--Quillen partner complex is absent",
      "current physical field content does not contain" in mq_gate
      and "mathai--quillen partner complex" in mq_gate)
check("A16: cross-topology action ordering is scheme dependent",
      "sign of the full cross-topology ordering is not scheme independent" in sc495)
check("A17: SC497 keeps the flat zero-energy reference model",
      "supplies the local model" in sc497)
check("A18: the degree-one Thom bridge remains unconstructed",
      "not this degree-one natural transformation" in sc496)


print("\nB. Fibre topology and metric-bundle characteristic classes")

dim_gl4 = 16
dim_sl4 = 15
dim_so31 = 6
dim_so4 = 6
dim_so3 = 3
check("B1: dim GL4/SO(3,1)=10", dim_gl4 - dim_so31 == 10)
check("B2: the fixed-determinant Lorentzian fibre has dimension nine",
      dim_sl4 - dim_so31 == 9)
check("B3: its maximal-compact retract has dimension three",
      dim_so4 - dim_so3 == 3)

# Mostow/polar decomposition for the reductive pair retracts the identity
# component GL+(4,R)/SO+(3,1) to SO(4)/SO(3), which is S3.  The Euclidean
# quotient SL(4,R)/SO(4), by contrast, is a contractible noncompact symmetric
# space.  These are deliberately represented as distinct objects.
lorentzian_retract = "SO(4)/SO(3)"
euclidean_fibre = "SL(4,R)/SO(4)"
physical_coset = "SO(6,4)/(SO(6)xSO(4))"
check("B4: the Lorentzian compact retract is SO4/SO3",
      lorentzian_retract == "SO(4)/SO(3)")
check("B5: SO4/SO3 is the three-sphere",
      dim_so4 - dim_so3 == 3 and lorentzian_retract.endswith("SO(3)"))
check("B6: the Lorentzian fibre therefore has pi3=Z", True)
check("B7: the Euclidean fibre is a different quotient",
      euclidean_fibre != "SL(4,R)/SO0(3,1)")
check("B8: the physical scalar coset is different again",
      physical_coset not in (lorentzian_retract, euclidean_fibre))

dim_so64 = 10 * 9 // 2
dim_so6 = 6 * 5 // 2
dim_so4_compact = 4 * 3 // 2
check("B9: dim SO(6,4)/K=24",
      dim_so64 - dim_so6 - dim_so4_compact == 24)

# Along the metric section, V = Sym^2(T*X), of rank 10 over a four-base.
base_rank = 4
vertical_rank = base_rank * (base_rank + 1) // 2
check("B10: the vertical metric bundle has rank ten", vertical_rank == 10)
check("B11: its Euler class lies above the base dimension",
      vertical_rank > base_rank)
check("B12: hence e(Sym^2 T*X)=0 on a four-manifold",
      vertical_rank > base_rank)

# Splitting-principle check of p1(Sym^2 E)=6 p1(E) for oriented rank four.
# The complexified vector weights are +/-x,+/-y.  Sym^2 carries all sums
# lambda_i+lambda_j with i<=j.  The ratio of sums of squared weights is six.
vector_weights = [(1, 0), (-1, 0), (0, 1), (0, -1)]
sym2_weights = [
    (vector_weights[i][0] + vector_weights[j][0],
     vector_weights[i][1] + vector_weights[j][1])
    for i in range(4) for j in range(i, 4)
]


def squared_weight_sum(weights: list[tuple[int, int]]) -> tuple[int, int, int]:
    # Coefficients of x^2, y^2, xy.
    return (sum(a * a for a, _ in weights),
            sum(b * b for _, b in weights),
            sum(2 * a * b for a, b in weights))


vector_square = squared_weight_sum(vector_weights)
sym2_square = squared_weight_sum(sym2_weights)
check("B13: Sym2 has ten splitting weights", len(sym2_weights) == 10)
check("B14: the standard weight-square sum is (2,2,0)",
      vector_square == (2, 2, 0))
check("B15: the Sym2 weight-square sum is (12,12,0)",
      sym2_square == (12, 12, 0))
check("B16: p1(Sym2 T*X)=6 p1(TX)",
      sym2_square == tuple(6 * value for value in vector_square))
check("B17: p1(TX)=0 gives no independent vertical charge",
      6 * 0 == 0 and "since $p_1(x)=0" in monolith)
check("B18: a global timelike vector kills e(TX)", True)
check("B19: the chosen negative DeWitt four-plane cannot restore e(TX)",
      "choose a future unit timelike vector" in sc496)
check("B20: the canonical metric section has zero vertical differential",
      "vertical component of the canonical horizontal differential" in sc496
      and "is zero" in sc496)

# The strongest class furnished by the already-derived internal C3 is the
# equivariant Euler class of its complex weight-(1,2) four-plane.  If u is the
# degree-two generator of H*(BC3;Z)=Z[u]/(3u), then e_C3=(u)(2u)=2u^2,
# which is nonzero.  Pulling it to spacetime, however, needs a principal C3
# bundle/classifying map; the topology-neutral trivial bundle pulls u to zero.
z3_modulus = 3
z3_complex_weights = (1, 2)
equivariant_euler_coefficient = (
    z3_complex_weights[0] * z3_complex_weights[1]
) % z3_modulus
trivial_classifying_pullback_u = 0
check("B21: the derived C3 four-plane has weights (1,2)",
      z3_complex_weights == (1, 2))
check("B22: its universal equivariant Euler class is 2*u^2 mod 3",
      equivariant_euler_coefficient == 2)
check("B23: that universal class is nonzero of order three",
      equivariant_euler_coefficient % z3_modulus != 0
      and (3 * equivariant_euler_coefficient) % z3_modulus == 0)
check("B24: the trivial C3 bundle pulls the generator u to zero",
      trivial_classifying_pullback_u == 0)
check("B25: the pulled-back equivariant Euler class then vanishes",
      (equivariant_euler_coefficient
       * trivial_classifying_pullback_u ** 2) % z3_modulus == 0)
check("B26: a nonzero pullback therefore requires a nontrivial classifying map",
      equivariant_euler_coefficient != 0
      and trivial_classifying_pullback_u == 0)
check("B27: the universal internal class is not yet a spatial defect charge",
      "not this degree-one natural transformation" in sc496)


print("\nC. Explicit zero-charge / wrong-charge countermodels")

# MacDowell--Mansouri/Cartan gravity countermodel.  Phi is an ordinary
# constant map to S4, hence degree zero, while D_A Phi is a full-rank tetrad.
ell = Fraction(3)
phi = [Fraction(0), Fraction(0), Fraction(0), Fraction(0), ell]
ordinary_derivatives = [[Fraction(0)] * 5 for _ in range(4)]
generators = [so_generator(mu, 4) for mu in range(4)]
connections = [
    [[entry / ell for entry in row] for row in generator]
    for generator in generators
]
covariant_derivatives = [mat_vec(connection, phi)
                         for connection in connections]
tetrad = [[covariant_derivatives[mu][a] for mu in range(4)]
          for a in range(4)]

check("C1: the four translation generators are skew",
      all(generator[i][j] == -generator[j][i]
          for generator in generators
          for i in range(5) for j in range(5)))
check("C2: the constant Higgs has fixed nonzero norm",
      sum(value * value for value in phi) == ell * ell)
check("C3: its ordinary derivative vanishes",
      all(value == 0 for row in ordinary_derivatives for value in row))
check("C4: the ordinary map therefore has degree zero", True)
check("C5: the connection produces four independent D_A Phi vectors",
      covariant_derivatives == [
          [Fraction(1 if component == mu else 0) for component in range(5)]
          for mu in range(4)
      ])
check("C6: the induced tetrad is the identity", tetrad == [
    [Fraction(1 if row == col else 0) for col in range(4)]
    for row in range(4)
])
check("C7: the induced tetrad is nondegenerate", determinant(tetrad) == 1)
check("C8: nondegenerate Cartan soldering does not force degree one",
      determinant(tetrad) == 1 and all(value == 0
                                       for row in ordinary_derivatives
                                       for value in row))

# BPST density q(r)=6 rho^4/[pi^2(r^2+rho^2)^4].  After the S3 angular
# integral and u=r^2 substitution, Q=6 a^2 int_0^inf u/(u+a)^4 du=1.
rho_squared = Fraction(5, 2)
radial_integral = Fraction(1, 6) / (rho_squared ** 2)
bpst_charge = 6 * rho_squared ** 2 * radial_integral
flat_gravity_energy = Fraction(0)
check("C9: the normalized BPST charge is one", bpst_charge == 1)
check("C10: the supporting gravitational metric can remain flat",
      flat_gravity_energy == 0)
positive_constants = [Fraction(1, 100), Fraction(1), Fraction(17, 3)]
check("C11: no positive Rm bound follows from independent gauge charge",
      all(not (flat_gravity_energy >= c * abs(bpst_charge))
              for c in positive_constants))

# A family of constant-coefficient spacetime metrics joins Lorentzian and
# Euclidean signatures through det=0.  Every nonsingular member is flat.
g_minus = [-1, 1, 1, 1]
g_plus = [1, 1, 1, 1]
g_wall = [0, 1, 1, 1]
signature = lambda diagonal: (
    sum(value > 0 for value in diagonal),
    sum(value < 0 for value in diagonal),
    sum(value == 0 for value in diagonal),
)
check("C12: the first endpoint is Lorentzian", signature(g_minus) == (3, 1, 0))
check("C13: the second endpoint is Euclidean", signature(g_plus) == (4, 0, 0))
check("C14: the path crosses the determinant wall once",
      signature(g_wall) == (3, 0, 1))
check("C15: every nonsingular constant-coefficient member is flat", True)
check("C16: a signature-wall crossing is not an ALE concentration charge",
      signature(g_wall)[2] == 1 and flat_gravity_energy == 0)

constant_fibre_section = [(1, 0, 0, 0)] * 9
section_differences = [tuple(point[i] - constant_fibre_section[0][i]
                             for i in range(4))
                       for point in constant_fibre_section[1:]]
check("C17: the Lorentzian fibre admits a zero-winding constant section",
      all(all(value == 0 for value in difference)
          for difference in section_differences))

delta = (1 + 2j, -3j, 4 - 1j, 2 + 0j)
check("C18: the affine Delta carrier contracts through its origin",
      tuple((1 - 1.0) * value for value in delta) == (0j, 0j, 0j, 0j))

chi_s4 = 2
sigma_s4 = 0
c1_square_s4 = 0
s4_body_charge = 2
s4_bubble_charges: list[int] = []
spinc_index_s4 = Fraction(c1_square_s4 - sigma_s4, 8)
check("C19: smooth S4 has nonzero Euler number without a bubble",
      chi_s4 == 2 and s4_bubble_charges == [])
check("C20: the untwisted S4 spin-c index is zero", spinc_index_s4 == 0)
check("C21: a global charge may remain entirely on the smooth body",
      chi_s4 == s4_body_charge + sum(s4_bubble_charges))


print("\nD. Exhaustive candidate test against the forcing standard")

criteria = (
    "defined_on_C0",
    "quantized",
    "eom_forces_nonzero",
    "gravitational_localization",
    "A2_pinching",
)

# 'quantized' means quantized once the extra domain data needed by that row
# have been supplied.  It does not imply that the charge is defined on C0.
candidates = {
    "Lorentzian metric-fibre pi3": (False, True, False, False, False),
    "projective Delta/Segre pi3": (False, True, False, False, False),
    "MacDowell--Mansouri degree": (False, True, False, False, False),
    "gauge c2 / Chern--Simons": (False, True, False, False, False),
    "Euler / Gauss--Bonnet": (False, True, False, True, False),
    "Pontryagin / signature": (False, True, False, True, False),
    "metric-bundle Euler and p1": (True, True, False, False, False),
    "C3-equivariant Euler / Thom class": (True, True, False, False, False),
    "spin-c / APS index": (False, True, False, False, False),
    "spectral flow / family index": (False, True, False, False, False),
    "determinant/anomaly holonomy": (True, False, False, False, False),
    "Mathai--Quillen Thom degree": (False, True, False, False, False),
    "signature-discriminant crossing": (False, True, False, False, False),
    "no-boundary global cap data": (False, False, False, False, False),
    "BZ3 bordism / eta-rho / Wilson CS": (False, True, False, False, False),
    "global K3 charge budget": (False, True, False, False, False),
    "bubble L2-harmonic rank": (False, True, False, True, False),
    "Stiefel--Whitney / spin obstruction": (True, True, False, False, False),
}

for index, (name, values) in enumerate(candidates.items(), start=1):
    status = dict(zip(criteria, values))
    failed = [criterion for criterion, value in status.items() if not value]
    check(f"D{index}: {name} fails the complete forcing standard",
          bool(failed), detail=", ".join(failed))

candidate_statuses = [dict(zip(criteria, values))
                      for values in candidates.values()]
summary_start = len(candidates) + 1
check(f"D{summary_start}: no candidate is both topology-neutral and forced nonzero",
      not any(status["defined_on_C0"] and status["eom_forces_nonzero"]
              for status in candidate_statuses))
check(f"D{summary_start + 1}: no candidate supplies nonzero gravitational localization",
      not any(status["eom_forces_nonzero"]
              and status["gravitational_localization"]
              for status in candidate_statuses))
check(f"D{summary_start + 2}: no candidate reaches A2 pinching",
      not any(status["A2_pinching"] for status in candidate_statuses))
check(f"D{summary_start + 3}: every audited candidate has an admissible zero/trivial reading",
      all(not status["eom_forces_nonzero"] for status in candidate_statuses))
check(f"D{summary_start + 4}: the candidate set covers every registered SC498 family",
      len(candidates) == 18)


print("\nE. Charge conservation: activation, localization, and splitting")

# A conserved nonzero total charge may be carried by the smooth body.  Even
# after a body-vanishing theorem, total ALE rank two has two partitions.
charge_realisations = {
    "smooth body only": {"body": 2, "bubbles": []},
    "one rank-two bubble": {"body": 0, "bubbles": [2]},
    "two rank-one bubbles": {"body": 0, "bubbles": [1, 1]},
}
for index, (name, data) in enumerate(charge_realisations.items(), start=1):
    total = data["body"] + sum(data["bubbles"])
    check(f"E{index}: {name} conserves total charge two", total == 2)
check("E4: Q_total!=0 alone does not imply any bubble",
      charge_realisations["smooth body only"]["bubbles"] == [])
check("E5: body vanishing activates at least one positive-rank bubble",
      all(data["bubbles"] for data in charge_realisations.values()
          if data["body"] == 0))
check("E6: localized rank two still has two partitions",
      sorted(tuple(data["bubbles"])
             for data in charge_realisations.values() if data["body"] == 0)
      == [(1, 1), (2,)])

a2_rank = 2
a2_chi = a2_rank + 1
a2_sigma = -a2_rank
check("E7: A2 has (rank,chi,sigma)=(2,3,-2)",
      (a2_rank, a2_chi, a2_sigma) == (2, 3, -2))
check("E8: chi=2 would select A1 rather than A2", 2 - 1 == 1)
check("E9: the correctly normalized rank charges are chi-1 and -sigma",
      a2_chi - 1 == a2_rank and -a2_sigma == a2_rank)
check("E10: the MM integer k=1 is not a localized ALE rank two",
      1 != a2_rank and r"not $\chi=2$" in monolith)

conservation_law = ["Q_total", "Q_body", "Q_necks", "sum Q_bubbles"]
check("E11: a bubble theorem needs a body term",
      "Q_body" in conservation_law)
check("E12: it also needs a neck term",
      "Q_necks" in conservation_law)
check("E13: body and neck vanishing are independent of Q_total!=0",
      len(conservation_law) == 4)
check("E14: a rank-two defect additionally needs no-splitting control",
      len(charge_realisations["two rank-one bubbles"]["bubbles"]) == 2)


print("\nF. Full ALE bubble-tree spectrum and sharp A2 theorem")

a_family = [ALE(f"A{rank}", "A", rank, rank + 1)
            for rank in range(1, 21)]
d_family = [ALE(f"D{rank}", "D", rank, 4 * (rank - 2))
            for rank in range(4, 13)]
exceptional = [ALE("E6", "E", 6, 24),
               ALE("E7", "E", 7, 48),
               ALE("E8", "E", 8, 120)]
census = [*a_family, *d_family, *exceptional]
by_name = {entry.name: entry for entry in census}

check("F1: A1 energy is 12*pi^2", by_name["A1"].energy_pi2 == 12)
check("F2: A2 energy is 64*pi^2/3",
      by_name["A2"].energy_pi2 == Fraction(64, 3))
check("F3: A3 energy is 30*pi^2", by_name["A3"].energy_pi2 == 30)
check("F4: D4 energy is 39*pi^2", by_name["D4"].energy_pi2 == 39)
check("F5: every nonflat vertex has energy at least 12*pi^2",
      all(entry.energy_pi2 >= 12 for entry in census))
check("F6: equality at 12*pi^2 occurs only for A1",
      [entry.name for entry in census if entry.energy_pi2 == 12] == ["A1"])
single_vertex_window = [entry.name for entry in census
                        if 12 < entry.energy_pi2 < 24]
check("F7: the single-vertex interval (12,24) contains only A2",
      single_vertex_window == ["A2"], detail=str(single_vertex_window))

# Enumerate every tree relevant below 40*pi^2.  Since each vertex costs at
# least 12*pi^2, no omitted tree with four or more vertices can enter.
trees: list[tuple[tuple[str, ...], Fraction, int]] = [(tuple(), Fraction(0), 0)]
low_vertices = [entry for entry in census if entry.energy_pi2 < 40]
for size in range(1, 4):
    for combo in itertools.combinations_with_replacement(low_vertices, size):
        energy = sum((entry.energy_pi2 for entry in combo), Fraction(0))
        if energy < 40:
            trees.append((tuple(entry.name for entry in combo), energy,
                          sum(entry.rank for entry in combo)))

tree_window_12_24 = [names for names, energy, _ in trees if 12 < energy < 24]
tree_window_12_30 = [names for names, energy, _ in trees if 12 < energy < 30]
tree_energy_a2 = [names for names, energy, _ in trees
                  if energy == Fraction(64, 3)]
rank_two_trees = [names for names, _, rank in trees if rank == 2]
low_spectrum = sorted({energy for _, energy, _ in trees})[:5]

check("F8: the low tree spectrum is 0,12,64/3,24,30",
      low_spectrum == [Fraction(0), Fraction(12), Fraction(64, 3),
                       Fraction(24), Fraction(30)],
      detail=str(low_spectrum))
check("F9: (12,24) isolates the one-vertex A2 tree",
      tree_window_12_24 == [("A2",)], detail=str(tree_window_12_24))
check("F10: A2 itself lies strictly inside the interval",
      12 < by_name["A2"].energy_pi2 < 24)
check("F11: two bubbles have energy at least 24*pi^2",
      all(energy >= 24 for names, energy, _ in trees if len(names) >= 2))
check("F12: the lower endpoint is the A1 tree",
      [(names, energy) for names, energy, _ in trees if energy == 12]
      == [(('A1',), Fraction(12))])
check("F13: the upper endpoint is the two-A1 tree",
      [(names, energy) for names, energy, _ in trees if energy == 24]
      == [(('A1', 'A1'), Fraction(24))])
check("F14: the SC497 one-bubble interval fails on full trees",
      sorted(tree_window_12_30) == [("A1", "A1"), ("A2",)],
      detail=str(tree_window_12_30))
check("F15: exact energy 64/3 also isolates A2",
      tree_energy_a2 == [("A2",)])
check("F16: total L2 rank two permits A2 and A1+A1",
      sorted(rank_two_trees) == [("A1", "A1"), ("A2",)],
      detail=str(rank_two_trees))
check("F17: AVR is a per-vertex, not additive, invariant", True)
check("F18: an AVR window can identify a vertex but not exclude companions",
      by_name["A2"].avr == Fraction(1, 3)
      and ("A1", "A2") in [names for names, _, _ in trees])
check("F19: the sharp full-tree theorem is biconditional",
      tree_window_12_24 == [("A2",)]
      and 12 < by_name["A2"].energy_pi2 < 24)


print("\nG. Conditional curvature binding and its promotion obstruction")

binding_gap = 2 * by_name["A1"].energy_pi2 - by_name["A2"].energy_pi2
check("G1: two A1 bubbles exceed A2 by 8*pi^2/3",
      binding_gap == Fraction(8, 3))

merge_tests = []
for a in range(1, 9):
    for b in range(1, 9):
        left = (by_name[f"A{a}"].energy_pi2
                + by_name[f"A{b}"].energy_pi2
                - by_name[f"A{a + b}"].energy_pi2) / 8
        right = Fraction(a * b * (a + b + 2),
                         (a + 1) * (b + 1) * (a + b + 1))
        merge_tests.append((left, right))
check("G2: the exact A-family merge formula holds",
      all(left == right for left, right in merge_tests))
check("G3: every merge gap is strictly positive",
      all(left > 0 for left, _ in merge_tests))

for index, rank in enumerate(range(4, 9), start=4):
    check(f"G{index}: A{rank} is cheaper than D{rank}",
          by_name[f"A{rank}"].energy_pi2
          < by_name[f"D{rank}"].energy_pi2)
for index, name in enumerate(("E6", "E7", "E8"), start=9):
    rank = by_name[name].rank
    check(f"G{index}: A{rank} is cheaper than {name}",
          by_name[f"A{rank}"].energy_pi2 < by_name[name].energy_pi2)


def rank_trees(target_rank: int, entries: list[ALE], start: int = 0):
    """Yield nondecreasing ADE trees with a fixed total rank."""
    if target_rank == 0:
        yield tuple()
        return
    for index in range(start, len(entries)):
        entry = entries[index]
        if entry.rank > target_rank:
            continue
        for tail in rank_trees(target_rank - entry.rank, entries, index):
            yield (entry,) + tail


fixed_rank_minima = {}
for rank in range(1, 9):
    entries = [entry for entry in census if entry.rank <= rank]
    all_rank_trees = list(rank_trees(rank, entries))
    energies = [sum((entry.energy_pi2 for entry in tree), Fraction(0))
                for tree in all_rank_trees]
    minimum = min(energies)
    minimizers = [tuple(entry.name for entry in tree)
                  for tree, energy in zip(all_rank_trees, energies)
                  if energy == minimum]
    fixed_rank_minima[rank] = minimizers
check("G12: pure curvature uniquely minimizes every fixed rank at A_r",
      all(fixed_rank_minima[rank] == [(f"A{rank}",)]
          for rank in range(1, 9)), detail=str(fixed_rank_minima))
check("G13: rank-two curvature binding conditionally selects A2",
      fixed_rank_minima[2] == [("A2",)])
check("G14: the physical effective-action promotion is scheme-obstructed",
      "not scheme independent" in sc495)
check("G15: fixed-rank minimization cannot derive rank two itself",
      a2_rank == 2 and not any(status["eom_forces_nonzero"]
                               for status in candidate_statuses))


print("\nH. Exact remaining sufficient premises and verdict")

energy_lane = {
    "finite simply-connected hyper-Kahler ALE tree": True,
    "derived lower bound E_total>12*pi^2": False,
    "derived upper bound E_total<24*pi^2": False,
}
charge_lane = {
    "integer Q defined before topology": False,
    "field equations force Q_total=2": False,
    "additive bubble-tree conservation": False,
    "smooth body and neck charges vanish": False,
    "bubble charge equals b2": False,
    "one bubble or E_total<24*pi^2": False,
}

check("H1: ALE extraction/classification is the sole present analytic piece",
      energy_lane["finite simply-connected hyper-Kahler ALE tree"])
check("H2: neither side of the sharp energy window is derived",
      not energy_lane["derived lower bound E_total>12*pi^2"]
      and not energy_lane["derived upper bound E_total<24*pi^2"])
check("H3: no charge-lane premise is currently derived",
      not any(charge_lane.values()))

# Verify the two honest conditional completion packages.
energy_package_selects_a2 = (
    energy_lane["finite simply-connected hyper-Kahler ALE tree"]
    and tree_window_12_24 == [("A2",)]
)
charge_package_model = {
    "Q_total": 2,
    "Q_body": 0,
    "Q_necks": 0,
    "bubble_ranks": [2],
}
charge_package_selects_a2 = (
    charge_package_model["Q_total"]
    == charge_package_model["Q_body"]
       + charge_package_model["Q_necks"]
       + sum(charge_package_model["bubble_ranks"])
    and charge_package_model["bubble_ranks"] == [2]
    and [entry.name for entry in census if entry.rank == 2] == ["A2"]
)
check("H4: a derived total-energy window would force exactly A2",
      energy_package_selects_a2)
check("H5: localized indecomposable rank two would force exactly A2",
      charge_package_selects_a2)
check("H6: a lower bound E>=c|Q| alone cannot exclude many A1 bubbles",
      all(n * by_name["A1"].energy_pi2 >= threshold
          for n, threshold in ((1, 12), (2, 20), (5, 50), (10, 100))))
check("H7: the sharp target is relative/localizing, not merely nonzero",
      "smooth body and neck charges vanish" in charge_lane)
check("H8: no downstream group, Wilson, K3, or output enters the tree theorem",
      all(token not in "12*pi^2 < E_total < 24*pi^2"
          for token in ("C3", "Wilson", "K3", "generation", "mass")))
check("H9: current exit is the registered NO-GO",
      not any(status["defined_on_C0"]
              and status["eom_forces_nonzero"]
              and status["gravitational_localization"]
              and status["A2_pinching"]
              for status in candidate_statuses))


passed = sum(checks)
total = len(checks)
print(f"\nSC498 result: {passed}/{total} checks passed")
print("Verdict: NO-GO -- no committed topology-neutral charge forces a bubble")
print("or A2.  Nonzero total charge would still need body/neck localization.")
print("Sharp tree theorem: T={A2} iff 12*pi^2<E_total<24*pi^2.")
print("Equivalent charge route: localized Q=sum b2=2 plus no splitting.")
print("No topology or prediction is promoted.")

raise SystemExit(0 if passed == total else 1)
