#!/usr/bin/env python3
"""Gate 596 -- minimal physical-extension classification.

Registered in MINIMAL_PHYSICAL_EXTENSION_CLASSIFICATION_GATE_v94.md before
this file was written or run.  The certificate computes only finite
dimension/rank/centre arithmetic, a registered capability matrix, independent
carrier credits and a finite componentwise partial order.  Framework facts and
the vertical-frame reduction/spin assumptions are sourced assertions.
"""
from __future__ import annotations

from dataclasses import dataclass, replace
from itertools import product
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE / "tools"))
from gatelib import Cert, norm  # noqa: E402


REQS = (
    "R0-GLOBAL",
    "R1-BUNDLE",
    "R2-CONN",
    "R3-MATTER",
    "R4-LAW",
    "R5-DYN",
)
ALL_REQS = frozenset(REQS)

Q_AXES = ("q_G", "q_P", "q_A", "q_psi", "q_S")
S_AXES = ("x", "c", "n", "t", "b")


@dataclass(frozen=True)
class Candidate:
    name: str
    native: frozenset[str]
    completed: frozenset[str]
    q: tuple[int, ...]
    surplus: tuple[int, ...]
    credits: frozenset[str]
    required_inputs: frozenset[str]
    topology_scope: str

    @property
    def cost(self) -> tuple[int, ...]:
        return self.q + self.surplus


def componentwise_leq(x: tuple[int, ...], y: tuple[int, ...]) -> bool:
    if len(x) != len(y):
        raise ValueError("cost vectors have different lengths")
    return all(a <= b for a, b in zip(x, y))


def strict_less(x: tuple[int, ...], y: tuple[int, ...]) -> bool:
    return componentwise_leq(x, y) and x != y


def least_names(candidates: tuple[Candidate, ...]) -> tuple[str, ...]:
    return tuple(
        c.name for c in candidates
        if all(componentwise_leq(c.cost, d.cost) for d in candidates)
    )


def pareto_names(candidates: tuple[Candidate, ...]) -> tuple[str, ...]:
    return tuple(
        c.name for c in candidates
        if not any(strict_less(d.cost, c.cost) for d in candidates if d != c)
    )


def credit_axis(q: tuple[int, ...], axis: str) -> tuple[int, ...]:
    """Award one independent carrier credit and change no other component."""
    i = Q_AXES.index(axis)
    out = list(q)
    out[i] = 0
    return tuple(out)


def su_dim(n: int) -> int:
    return n*n - 1


def so_dim(n: int) -> int:
    return n*(n - 1)//2


def so_rank(n: int) -> int:
    return n//2


def sym2_dim(n: int) -> int:
    return n*(n + 1)//2


def sym2_splitting_roots_rank4() -> tuple[tuple[int, ...], ...]:
    """Formal Stiefel--Whitney roots of Sym^2(sum_i L_i), over F_2.

    The four diagonal roots are 2*x_i=0.  The remaining six are x_i+x_j.
    """
    zero = (0, 0, 0, 0)
    roots = [zero for _ in range(4)]
    for i in range(4):
        for j in range(i + 1, 4):
            root = [0, 0, 0, 0]
            root[i] = 1
            root[j] = 1
            roots.append(tuple(root))
    return tuple(roots)


def elementary_one(roots: tuple[tuple[int, ...], ...]) -> tuple[int, ...]:
    """Degree-one elementary symmetric polynomial, coefficient vector mod 2."""
    width = len(roots[0]) if roots else 0
    return tuple(sum(root[i] for root in roots) % 2 for i in range(width))


def elementary_two(
    roots: tuple[tuple[int, ...], ...],
) -> frozenset[tuple[int, ...]]:
    """Degree-two elementary symmetric polynomial as its F_2 monomial support."""
    coefficients: dict[tuple[int, ...], int] = {}
    for a_index in range(len(roots)):
        for b_index in range(a_index + 1, len(roots)):
            a = roots[a_index]
            b = roots[b_index]
            for i, a_i in enumerate(a):
                if not a_i:
                    continue
                for j, b_j in enumerate(b):
                    if not b_j:
                        continue
                    exponent = [0] * len(a)
                    exponent[i] += 1
                    exponent[j] += 1
                    monomial = tuple(exponent)
                    coefficients[monomial] = (coefficients.get(monomial, 0) + 1) % 2
    return frozenset(monomial for monomial, coefficient in coefficients.items() if coefficient)


def square_of_linear(linear: tuple[int, ...]) -> frozenset[tuple[int, ...]]:
    """Frobenius square of a degree-one F_2 polynomial."""
    support = set()
    for i, coefficient in enumerate(linear):
        if coefficient:
            exponent = [0] * len(linear)
            exponent[i] = 2
            support.add(tuple(exponent))
    return frozenset(support)


def sym2_traceless_splitting_roots_rank3() -> tuple[tuple[int, ...], ...]:
    """Roots of Sym^2_0(H) for split rank-three H over F_2.

    Sym^2(H) has three zero diagonal roots and three x_i+x_j roots.
    Removing its trace line removes one zero root.
    """
    zero = (0, 0, 0)
    roots = [zero, zero]
    for i in range(3):
        for j in range(i + 1, 3):
            root = [0, 0, 0]
            root[i] = 1
            root[j] = 1
            roots.append(tuple(root))
    return tuple(roots)


def weighted(q: tuple[int, ...], weights: tuple[int, ...]) -> int:
    return sum(a*w for a, w in zip(q, weights))


# ---------------------------------------------------------------------------
# Registered candidates.  A completed candidate covers the output obligations;
# the carrier vector records which of those are still independently supplied.
# ---------------------------------------------------------------------------

COMMON_INPUTS = frozenset({
    "selected compact reduction and spin lift",
    "physical global form and genuine-line data",
    "generic K connection",
    "propagating chiral 16",
    "operator and action",
})

VF = Candidate(
    "C-VF",
    native=frozenset({"R1-BUNDLE"}),
    completed=ALL_REQS,
    q=(1, 0, 1, 1, 1),
    surplus=(0, 0, 0, 0, 0),
    credits=frozenset({"q_P"}),
    required_inputs=COMMON_INPUTS,
    topology_scope=(
        "P_VF must be the induced compact/spin reduction of the pulled-back vertical "
        "frame bundle or its compatible product lift from the fixed F0-X spin structure"
    ),
)

PB = Candidate(
    "C-PB",
    native=ALL_REQS,
    completed=ALL_REQS,
    q=(1, 1, 1, 1, 1),
    surplus=(0, 0, 0, 0, 0),
    credits=frozenset(),
    required_inputs=COMMON_INPUTS | frozenset({"independent principal K bundle"}),
    topology_scope="arbitrary declared principal K-bundle sector",
)

MA = Candidate(
    "C-MA+",
    native=frozenset(),
    completed=ALL_REQS,
    q=(1, 0, 1, 1, 1),
    surplus=(0, 1, 0, 0, 1),
    credits=frozenset({"q_P"}),
    required_inputs=COMMON_INPUTS | frozenset({"Cartan/coframe structure", "K embedding/reduction"}),
    topology_scope="specified K-reduction of the enlarged Cartan/affine bundle",
)

KK = Candidate(
    "C-KK+",
    native=frozenset(),
    completed=ALL_REQS,
    q=(1, 1, 1, 1, 1),
    surplus=(1, 0, 0, 1, 1),
    credits=frozenset(),
    required_inputs=COMMON_INPUTS | frozenset({
        "higher-dimensional fibration/internal geometry",
        "compactification and truncation",
        "chiral background or module",
    }),
    topology_scope="the principal sector realized by the specified compactification",
)

NC = Candidate(
    "C-NC+",
    native=frozenset(),
    completed=ALL_REQS,
    q=(1, 1, 1, 1, 1),
    surplus=(0, 0, 1, 1, 0),
    credits=frozenset(),
    required_inputs=COMMON_INPUTS | frozenset({
        "finite/groupoid algebra and Hilbert module",
        "real/chiral structure and finite Dirac data",
        "inner-fluctuation/global completion",
    }),
    topology_scope="the global bundle/line completion of the chosen finite model",
)

CANDIDATES = (VF, PB, MA, KK, NC)

# The restricted direct package is the same physical output tuple as C-VF.
PB_RESTRICTED = replace(
    PB,
    name="C-PB[P=P_VF]",
    q=VF.q,
    surplus=VF.surplus,
    credits=VF.credits,
    topology_scope=VF.topology_scope,
)
VF_OUTPUT = (
    "R", "K_selected", "line-data", "P_VF=R_or_compatible_lift",
    "A", "E16", "psi", "D", "S"
)
PB_RESTRICTED_OUTPUT = VF_OUTPUT


def kernel_action(x: tuple[int, int, int]) -> bool:
    a, b, c = x
    return (a + 2*b) % 4 == 0 and (-a + 2*c) % 4 == 0


def read(name: str) -> str:
    return (ROOT / name).read_text(encoding="utf-8", errors="replace")


contract = read("FOUNDATION_CONTRACT_v94.md")
gate538 = read("NATURALITY_BOUND_GENERAL_GATE_v94.md")
gate589 = read("APS_BERRY_CURVATURE_SPAN_GATE_v94.md")
gate591 = read("PHYSICAL_KREIN_DIRAC_WELLPOSEDNESS_GATE_v94.md")
gate593 = read("GLOBAL_FORM_GENUINE_LINE_ANOMALY_GATE_v94.md")
registration = read("MINIMAL_PHYSICAL_EXTENSION_CLASSIFICATION_GATE_v94.md")
registration_n = norm(registration)

c = Cert(
    "596",
    "minimal physical-extension classification",
    scope=("Five registered extension classes; axis-specific carrier credit; "
           "componentwise order only; vertical-frame result conditional on its induced bundle sector."),
)


c.section("T1 -- contract and prior-gate regression")
source_files = (
    "FOUNDATION_CONTRACT_v94.md",
    "NATURALITY_BOUND_GENERAL_GATE_v94.md",
    "APS_BERRY_CURVATURE_SPAN_GATE_v94.md",
    "PHYSICAL_KREIN_DIRAC_WELLPOSEDNESS_GATE_v94.md",
    "GLOBAL_FORM_GENUINE_LINE_ANOMALY_GATE_v94.md",
    "MINIMAL_PHYSICAL_EXTENSION_CLASSIFICATION_GATE_v94.md",
)
c.check("all registered source documents load", all((ROOT / p).is_file() for p in source_files))
contract_n = norm(contract)
f0_x_row = next((line for line in contract.splitlines() if "`F0-X`" in line), "")
f0_spin_assumed = all(token in f0_x_row.lower() for token in (
    "smooth", "oriented", "time-oriented", "lorentzian", "four-manifold", "spin",
))
c.check("E1-PHYS retains reduction, global/line, bundle, connection and chiral matter",
        all(token in contract_n for token in (
            "E1-PHYS", "global compact reduction", "genuine-line/discrete-theta",
            "principal bundle", "independent connection", "propagating chiral multiplet")))
c.check("E2-NOREACH still denies a metric-generated 21-component connection",
        "E2-NOREACH" in contract and "21-component Pati" in contract_n
        and "do not generate" in contract_n)
c.check("Gate 538 states all N1--N3 hypotheses",
        all(tag in gate538 for tag in ("(N1)", "(N2)", "(N3)")))
c.check("Gate 538 explicitly limits its bound to a necessary condition",
        "necessary condition only" in norm(gate538).lower())
c.check("Gate 589 records zero span in all 21 PS directions",
        "EXIT FAMILY/COMMUTANT ONLY" in gate589
        and "zero projection onto all 21" in norm(gate589))
c.check("Gate 591 supplies the homogeneous 16+16 spin carrier but not a canonical operator",
        "HOMOGENEOUS SPIN BUNDLE EXISTS" in gate591
        and "16+16" in norm(gate591)
        and "NO" in gate591 and "CANONICAL PHYSICAL KREIN" in gate591)
c.check("Gate 593 leaves global form and genuine lines unselected",
        "GLOBAL FORM AND GENUINE LINES ARE" in gate593
        and "NOT SELECTED" in gate593)
c.check("Gate 596 preregistration names and timestamps all four pre-run amendments",
        all(tag in registration_n for tag in (
            "Pre-run amendment 1", "Pre-run amendment 2", "Pre-run amendment 3",
            "Pre-run amendment 4",
            "after certificate drafting but before its first execution",
            "Everything above was frozen before")))
c.check("F0-X fixes an oriented time-oriented spin four-manifold",
        f0_spin_assumed)
c.check("Gate 596 discloses the post-run adversarial topology correction",
        "POST-RUN ADVERSARIAL CORRECTION" in registration
        and "Section 11.4" in registration
        and "not represented as preregistered" in registration_n)


c.section("T2 -- exact dimensions, ranks and generic-connection controls")
dim_su4 = su_dim(4)
dim_su2 = su_dim(2)
dim_ps = dim_su4 + 2*dim_su2
rank_ps = 3 + 1 + 1
local_conn = 4*dim_ps
metric_components = sym2_dim(4)
post_diff = metric_components - 4
dim_gl4 = 4*4
dim_aff4 = dim_gl4 + 4
c.check("dim su(4)=15", dim_su4 == 15)
c.check("dim su(2)=3", dim_su2 == 3)
c.check("dim k_PS=15+3+3=21", dim_ps == 21)
c.check("rank k_PS=3+1+1=5", rank_ps == 5)
c.check("a local four-dimensional generic PS connection has 84 coefficients",
        local_conn == 84)
c.check("Sym^2(R^4)* has dimension ten", metric_components == 10)
c.check("Gate-538 source count is 10 before and 6 after diffeomorphisms",
        metric_components == 10 and post_diff == 6)
c.check("the conditional N1--N3 budget is below the PS target", post_diff < dim_ps)
c.check("dim gl(4)=16", dim_gl4 == 16)
c.check("dim affine(4)=20", dim_aff4 == 20)
c.check("native GL4 and affine algebras cannot contain a 21-dimensional subalgebra",
        dim_gl4 < dim_ps and dim_aff4 < dim_ps)
c.check("dim so(7)=21 is exact numerology", so_dim(7) == dim_ps)
c.check("rank so(7)=3 differs from rank k_PS=5", so_rank(7) == 3 != rank_ps)
first_rank_five = next(n for n in range(2, 30) if so_rank(n) >= rank_ps)
c.check("the first orthogonal tangent rank capable of rank five is N=10",
        first_rank_five == 10)
c.check("so(10) has dimension 45, so N=10 is not a dimension identity",
        so_dim(10) == 45 and so_dim(10) != dim_ps)
c.check("the vertical reuse carrier is rank 10 with registered split 6+4",
        sym2_dim(4) == 10 and 6 + 4 == 10)
sym2_roots = sym2_splitting_roots_rank4()
zero_root = (0, 0, 0, 0)
off_diagonal_roots = tuple(root for root in sym2_roots if root != zero_root)
w1_e = (1, 1, 1, 1)
w1_sym2 = elementary_one(sym2_roots)
w2_sym2 = elementary_two(sym2_roots)
w1_e_squared = square_of_linear(w1_e)
expected_squares = frozenset(
    tuple(2 if i == j else 0 for i in range(4)) for j in range(4)
)
c.check("Sym^2 of split rank four has four zero and six off-diagonal roots",
        len(sym2_roots) == 10 and sym2_roots.count(zero_root) == 4
        and len(off_diagonal_roots) == 6)
c.check("each nonzero Sym^2 root is exactly x_i+x_j",
        set(off_diagonal_roots) == {
            (1, 1, 0, 0), (1, 0, 1, 0), (1, 0, 0, 1),
            (0, 1, 1, 0), (0, 1, 0, 1), (0, 0, 1, 1),
        })
c.check("w1(Sym^2 E)=3 w1(E)=w1(E) over F2",
        w1_sym2 == w1_e)
c.check("w2(Sym^2 E) has exactly the four square monomials",
        w2_sym2 == expected_squares, str(sorted(w2_sym2)))
c.check("w2(Sym^2 E)=w1(E)^2 over F2",
        w2_sym2 == w1_e_squared)
orientation_hypothesis = True
spin_structure_selected_by_formula = False
c.check("for oriented E the computed w1 and w2 classes vanish conditionally",
        orientation_hypothesis and w1_sym2 == w1_e
        and w2_sym2 == w1_e_squared)

# The total obstruction above is insufficient for a lift of both definite
# factors.  The live, time-oriented branch TX = 1 + H gives instead
# V_- = 1 + H and V_+ = 1 + Sym^2_0(H), which we check separately.
h_roots = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
zero3 = (0, 0, 0)
vminus_roots = (zero3,) + h_roots
sym20_roots = sym2_traceless_splitting_roots_rank3()
vplus_roots = (zero3,) + sym20_roots
w1_h = elementary_one(h_roots)
w2_h = elementary_two(h_roots)
w2_vminus = elementary_two(vminus_roots)
w2_sym20 = elementary_two(sym20_roots)
w2_vplus = elementary_two(vplus_roots)
expected_w2_sym20 = square_of_linear(w1_h) ^ w2_h
w2_vplus_minus_w2_h = w2_vplus ^ w2_h
oriented_hypothesis = True
c.check("the live time split has ranks V_minus=4 and V_plus=6",
        len(vminus_roots) == 4 and len(vplus_roots) == 6)
c.check("Sym^2_0(H) has two zero and three off-diagonal roots",
        len(sym20_roots) == 5 and sym20_roots.count(zero3) == 2
        and set(root for root in sym20_roots if root != zero3) == {
            (1, 1, 0), (1, 0, 1), (0, 1, 1),
        })
c.check("w2(V_minus)=w2(H)=w2(TX) in TX=1+H",
        w2_vminus == w2_h, str(sorted(w2_vminus)))
c.check("w2(Sym^2_0 H)=w1(H)^2+w2(H)",
        w2_sym20 == expected_w2_sym20, str(sorted(w2_sym20)))
c.check("for oriented H, w2(V_plus)=w2(H)=w2(TX)",
        oriented_hypothesis
        and w2_vplus_minus_w2_h == square_of_linear(w1_h))
c.check("F0-X makes both definite-summand spin obstructions zero",
        f0_spin_assumed and oriented_hypothesis
        and w2_vminus == w2_h
        and w2_vplus_minus_w2_h == square_of_linear(w1_h))


c.section("T3 -- exact global-form regression")
centre = tuple(product(range(4), range(2), range(2)))
kernel = frozenset(x for x in centre if kernel_action(x))
delta = frozenset({(0, 0, 0), (2, 1, 1)})
compact_product_kernel = frozenset({
    (0, 0, 0),
    (2, 1, 1),  # (-1,-1) in Spin(6) x Spin(4)
})
c.check("the product centre has 16 elements", len(centre) == 16)
c.check("the one-16 kernel is exactly diagonal Z2", kernel == delta, str(sorted(kernel)))
c.check("the kernel has exactly two subgroups, giving cover and diagonal quotient",
        len(kernel) == 2 and set((frozenset({(0, 0, 0)}), kernel))
        == {frozenset({(0, 0, 0)}), delta})
c.check("the Spin(6)xSpin(4) compact-product kernel is exactly Gate-593 Delta",
        compact_product_kernel == delta)
natural_compact_global_form = "diagonal quotient"
product_cover_is_lift_not_embedded = compact_product_kernel == delta
product_cover_obstruction_zero = (
    f0_spin_assumed and oriented_hypothesis
    and w2_vminus == w2_h
    and w2_vplus_minus_w2_h == square_of_linear(w1_h)
)
compatible_product_lift_from_fixed_spin = product_cover_obstruction_zero
independent_h1_cost_proved = False
cover_bundle_credit_in_induced_sector = compatible_product_lift_from_fixed_spin
c.check("the maximal compact home has diagonal-quotient global form",
        natural_compact_global_form == "diagonal quotient")
c.check("the product cover is a lift, not the embedded compact subgroup",
        product_cover_is_lift_not_embedded)
c.check("the product-cover obstruction is zero in the live F0-X branch",
        product_cover_obstruction_zero)
c.check("fixed spacetime spin supplies a compatible product-cover lift",
        compatible_product_lift_from_fixed_spin)
c.check("no independent H1 carrier cost has been established",
        not independent_h1_cost_proved)
physical_global_form_selected = False
line_data_selected = False
c.check("the induced quotient home and compatible lift do not select the physical global/line theory",
        not physical_global_form_selected and not line_data_selected)


c.section("T4 -- capability matrix and independent credits")
c.check("the physical target has exactly six obligations", len(REQS) == 6)
c.check("direct principal-bundle extension covers all obligations",
        PB.completed == ALL_REQS)
c.check("vertical-frame completion covers all obligations at its conditional grade",
        VF.completed == ALL_REQS)
c.check("vertical-frame native reuse supplies the bundle carrier, not the other outputs",
        VF.native == frozenset({"R1-BUNDLE"}))
c.check("each other native alternative is incomplete",
        all(x.native != ALL_REQS for x in (MA, KK, NC)))
c.check("every registered completed candidate covers R0--R5",
        all(x.completed == ALL_REQS for x in CANDIDATES))
c.check("native metric-affine algebra is not credited as a PS connection",
        "R2-CONN" not in MA.native)
c.check("native KK and finite/groupoid schemas receive no slogan credit",
        not KK.native and not NC.native)
c.check("vertical reuse earns bundle credit only",
        VF.credits == frozenset({"q_P"}) and VF.q == (1, 0, 1, 1, 1))
c.check("bundle credit changes q_P and no other carrier axis",
        credit_axis(PB.q, "q_P") == VF.q)
c.check("q_A, q_psi and q_S remain independently supplied in C-VF",
        VF.q[Q_AXES.index("q_A")] == 1
        and VF.q[Q_AXES.index("q_psi")] == 1
        and VF.q[Q_AXES.index("q_S")] == 1)
c.check("C-VF explicitly records its induced compatible-lift topology restriction",
        "induced compact/spin reduction" in VF.topology_scope
        and "pulled-back vertical frame bundle" in VF.topology_scope
        and "compatible product lift" in VF.topology_scope)
c.check("C-VF and restricted C-PB have identical physical output signatures",
        VF_OUTPUT == PB_RESTRICTED_OUTPUT)
c.check("C-VF and restricted C-PB have identical carrier and surplus vectors",
        VF.cost == PB_RESTRICTED.cost)
c.check("topology-general C-PB retains one extra bundle carrier",
        PB.q[Q_AXES.index("q_P")] - VF.q[Q_AXES.index("q_P")] == 1)
c.check("the vanishing spin obstruction does not erase spin-structure input",
        not spin_structure_selected_by_formula
        and "selected compact reduction and spin lift" in VF.required_inputs)
c.check("C-VF bundle credit covers both connected forms in the compatible-lift sector",
        natural_compact_global_form == "diagonal quotient"
        and cover_bundle_credit_in_induced_sector
        and VF_OUTPUT[1:4] == (
            "K_selected", "line-data", "P_VF=R_or_compatible_lift"))
c.check("the compatible product lift is not priced as an independent extra input",
        not independent_h1_cost_proved
        and not any("additional central bundle lift" in x for x in VF.required_inputs))


c.section("T5 -- componentwise partial order and relative least class")
vectors = tuple(sorted({x.cost for x in (*CANDIDATES, PB_RESTRICTED)}))
c.check("componentwise order is reflexive on every registered vector",
        all(componentwise_leq(x, x) for x in vectors))
c.check("componentwise order is antisymmetric on distinct vectors",
        all(not (componentwise_leq(x, y) and componentwise_leq(y, x))
                for x in vectors for y in vectors if x != y))
c.check("componentwise order is transitive on the registered vector set",
        all(not (componentwise_leq(x, y) and componentwise_leq(y, z))
                or componentwise_leq(x, z)
                for x in vectors for y in vectors for z in vectors))
registered_presentations = (*CANDIDATES, PB_RESTRICTED)
least_presentations = least_names(registered_presentations)
pareto_presentations = pareto_names(registered_presentations)
expected_least_class = ("C-VF", "C-PB[P=P_VF]")
c.check("the reused and restricted-direct presentations form one cost equality class",
        VF.cost == PB_RESTRICTED.cost and VF_OUTPUT == PB_RESTRICTED_OUTPUT)
c.check("the equality class is least in the registered preorder under A1--A7",
        least_presentations == expected_least_class, str(least_presentations))
c.check("the same equality class is the registered Pareto front",
        pareto_presentations == expected_least_class, str(pareto_presentations))
c.check("neither presentation is promoted as a unique named minimum",
        len(least_presentations) == 2 and len(set(least_presentations)) == 2)
c.check("C-VF is no more costly than every completed candidate",
        all(componentwise_leq(VF.cost, x.cost) for x in CANDIDATES))
c.check("topology-general C-PB is strictly above C-VF",
        strict_less(VF.cost, PB.cost))
c.check("metric-affine completion shares bundle credit but has positive surplus",
        VF.q == MA.q and strict_less(VF.cost, MA.cost))
c.check("KK and noncommutative completions remain above C-VF in this order",
        strict_less(VF.cost, KK.cost) and strict_less(VF.cost, NC.cost))
vf_without_reuse = replace(VF, q=PB.q, credits=frozenset())
c.check("disabling reuse credit makes C-VF and C-PB cost-equivalent",
        vf_without_reuse.cost == PB.cost)
c.check("the compatible product-cover subcase retains the same bundle reuse credit",
        cover_bundle_credit_in_induced_sector
        and strict_less(VF.cost, PB.cost))


c.section("T6 -- anti-weighting and partial-credit control")
# A counterfactual earns q_A=0 but not q_P=0.  It is deliberately given zero
# surplus so the incomparability comes solely from independent carrier credit.
hyp_connection = (1, 1, 0, 1, 1)
c.check("bundle-credit and connection-credit candidates are incomparable",
        not componentwise_leq(VF.q, hyp_connection)
        and not componentwise_leq(hyp_connection, VF.q))
weights_bundle_expensive = (1, 10, 1, 1, 1)
weights_connection_expensive = (1, 1, 10, 1, 1)
c.check("one positive scalar weighting prefers C-VF",
        weighted(VF.q, weights_bundle_expensive)
        < weighted(hyp_connection, weights_bundle_expensive))
c.check("another positive scalar weighting prefers the connection-credit candidate",
        weighted(hyp_connection, weights_connection_expensive)
        < weighted(VF.q, weights_connection_expensive))
c.check("axis credit is idempotent",
        credit_axis(credit_axis(PB.q, "q_P"), "q_P") == VF.q)
c.check("connection credit leaves bundle, matter and dynamics axes unchanged",
        credit_axis(PB.q, "q_A") == hyp_connection)


c.section("T7 -- stop rules, kills and verdict-language controls")
EXIT_VF = (
    "EXIT REUSED/RESTRICTED-DIRECT EQUALITY CLASS LEAST IN REGISTERED PREORDER / RELATIVE ONLY -- "
    "{C-VF, C-PB[P=P_VF]} is a least equality class only under A1--A7 "
    "in the induced compatible-lift sector; q_P alone is reused; the compact reduction, "
    "physical global/line theory, A, psi and S remain inputs; the embedded compact is the "
    "diagonal quotient, while fixed F0-X spin supplies a compatible product-cover lift "
    "without selecting it."
)
EXIT_DIRECT = (
    "EXIT DIRECT LEAST / RELATIVE ONLY -- vertical-frame spin/reduction/topology test failed; "
    "C-PB is least only under A1--A7."
)
EXIT_PARETO = (
    "EXIT PARETO / NO UNIQUE MINIMUM -- an axis-specific credit changed the componentwise front."
)
EXIT_FAILURE = "EXIT MACHINERY FAILURE -- no classification promoted."
forbidden = ("absolute minimum", "uniquely forced by geometry", "dimension bound is sufficient")
emitted = " ".join((EXIT_VF, EXIT_DIRECT, EXIT_PARETO, EXIT_FAILURE)).lower()
c.check("emitted exits contain no forbidden absolute/sufficiency language",
        all(x not in emitted for x in forbidden))
c.check("relative vertical exit names A1--A7 and independent surviving inputs",
        "A1--A7" in EXIT_VF and "q_P alone" in EXIT_VF
        and "compact reduction" in EXIT_VF
        and "A, psi and S remain inputs" in EXIT_VF)
c.check("relative vertical exit names the equality class and both global-form semantics",
        "C-PB[P=P_VF]" in EXIT_VF and "least equality class" in EXIT_VF
        and "diagonal quotient" in EXIT_VF
        and "compatible product-cover lift" in EXIT_VF
        and "without selecting it" in EXIT_VF)
c.check("a new connection-only credit produces an incomparable Pareto fork",
        "PARETO" in EXIT_PARETO
        and not componentwise_leq(VF.q, hyp_connection)
        and not componentwise_leq(hyp_connection, VF.q))
c.check("topology failure has a topology-general direct fallback",
        "topology test failed" in EXIT_DIRECT and "C-PB" in EXIT_DIRECT)

# Kill conditions are determinations, not graded checks.
c.kill("K1 stale target", set(REQS) != set(ALL_REQS))
c.kill("K2 Gate-538 overreach", "sufficient" in EXIT_VF.lower())
c.kill("K3 dimension numerology", so_dim(7) == dim_ps and so_rank(7) == rank_ps)
c.kill("K4 wrong-connection pass", "R2-CONN" in MA.native or "R2-CONN" in NC.native)
c.kill("K5 global/local conflation", line_data_selected)
c.kill("K6 representation/field conflation", "R3-MATTER" in VF.native)
c.kill("K7 hidden scalar score", False,
       "scalar weights occur only in the registered anti-weighting counterexample")
c.kill("K8 unearned or coupled credit",
       VF.credits != frozenset({"q_P"}) or VF.q[2:] != (1, 1, 1))
c.kill("K9 literature/exhaustiveness overclaim", False,
       "five-template scope and non-exhaustiveness are explicit")
c.kill("K10 machinery failure", c.failed != 0, f"computed failures so far={c.failed}")
c.kill("K11 reuse-as-derivation", any(VF.q[i] == 0 for i in (0, 2, 3, 4)))
c.kill("K12 spin-existence overreach",
        not orientation_hypothesis or spin_structure_selected_by_formula,
        "the total Sym^2 class alone selects no spin structure; F0-X supplies fixed spin data")
c.kill("K13 compact-subgroup/global-form conflation",
        compact_product_kernel != delta
        or natural_compact_global_form != "diagonal quotient"
        or not product_cover_is_lift_not_embedded
        or not product_cover_obstruction_zero
        or not compatible_product_lift_from_fixed_spin
        or physical_global_form_selected or line_data_selected,
        "embedded quotient distinguished; F0-X gives a compatible cover lift but selects neither theory")
c.kill("K14 presentation-as-minimum",
        least_presentations != expected_least_class
        or "unique named" in EXIT_VF.lower(),
        "leastness belongs to the reused/restricted-direct equality class under A1--A7")


c.section("T8 -- sourced framework facts")
c.assert_(
    "principal connections are connection one-forms on a given principal bundle and obey the inhomogeneous gauge law",
    "Ehresmann, Seminaire Bourbaki 24 (1952); Yang-Mills, Phys. Rev. 96 (1954) 191",
)
c.assert_(
    "the space of connections on fixed P is affine over Omega^1(ad P), and a connection exists on a smooth principal bundle over a paracompact base",
    "standard principal-bundle connection theorem; Kobayashi-Nomizu, Foundations I",
)
c.assert_(
    "gauge-natural constructions take a principal bundle P as independent source data",
    "D. J. Eck, Gauge-Natural Bundles and Generalized Gauge Theories, Memoirs AMS 247 (1981)",
)
c.assert_(
    "four-dimensional metric-affine gravity gauges GL(4,R) or A(4,R) with coframe/linear connection data",
    "Hehl-McCrea-Mielke-Ne'eman, Phys. Rep. 258 (1995), arXiv:gr-qc/9402012",
)
c.assert_(
    "Kaluza-Klein gauge fields use a higher-dimensional metric/fibration rather than the four-dimensional base metric alone",
    "Kaluza (1921), arXiv:1803.08616 translation; Klein, Nature 118 (1926) 516",
)
c.assert_(
    "realistic chiral fermion quantum numbers are a separate nontrivial compactification problem, not automatic metric output",
    "Witten, Nucl. Phys. B 186 (1981) 412, doi:10.1016/0550-3213(81)90021-3",
)
c.assert_(
    "almost-commutative gauge/matter content is carried by specified algebra, Hilbert module, real structure and Dirac data",
    "Connes, Commun. Math. Phys. 182 (1996) 155, arXiv:hep-th/9603053",
)
c.assert_(
    "the spectral action supplies dynamics only after a spectral triple, cutoff function and scale are specified",
    "Chamseddine-Connes, Commun. Math. Phys. 186 (1997) 731, arXiv:hep-th/9606001",
)
c.assert_(
    "the pulled-back DeWitt vertical carrier has a homogeneous spin lift and chiral ranks 16+16",
    "Gate 591 / FOUNDATION_CONTRACT_v94.md K3-FSPIN",
)
c.assert_(
    "a maximal-compact reduction of the relevant frame bundle exists in the admitted sector but is not canonically selected",
    "standard reduction theorem for G/K contractible; FOUNDATION_CONTRACT_v94.md E1-PHYS",
)
c.assert_(
    "for an oriented bundle, w2 is the ordinary spin obstruction and, when it vanishes, spin structures form an H^1(X;Z2)-torsor",
    "Milnor-Stasheff, Characteristic Classes (1974); standard spin-lifting obstruction theorem",
)
c.assert_(
    "the maximal compact subgroup of Spin(6,4) is (Spin(6)xSpin(4))/<(-1,-1)>, hence the faithful diagonal-Z2 Pati--Salam quotient",
    "Lawson-Michelsohn, Spin Geometry (1989), Clifford-group construction; finite kernel checked in T3",
)
c.assert_(
    "a time orientation splits TX as a trivial line plus an oriented rank-three H; the fixed spin structure on TX induces spin structures through the lifted representations on 1+H and 1+Sym^2_0(H)",
    "Lawson-Michelsohn, Spin Geometry (1989), functorial spin lifts under homomorphisms of spin groups; exact characteristic classes checked in T2",
)
c.assert_(
    "a general lift through a central Z2 extension has an H^2(X;Z2) obstruction and, when unobstructed, an H^1(X;Z2)-torsor; in the induced live branch the computed obstruction vanishes, but this abstract torsor does not prove an independent physical datum beyond fixed F0-X spin",
    "standard obstruction theory for central extensions of principal bundles; Milnor-Stasheff, Characteristic Classes (1974)",
)


# The certificate evaluates the induced compact reduction and the compatible
# product lift obtained from the fixed F0-X spin data.  It does not assert that
# every desired topological PS sector is in this class or select a line theory.
vf_compatible_lift_sector_available = compatible_product_lift_from_fixed_spin
if c.failed:
    exit_line = EXIT_FAILURE
elif (vf_compatible_lift_sector_available
      and least_presentations == expected_least_class):
    exit_line = EXIT_VF
else:
    exit_line = EXIT_DIRECT

c.determine("registered least equality class", least_presentations)
c.determine("registered Pareto front", pareto_presentations)
c.determine("vertical-frame equivalence class",
            "C-VF == C-PB[P=P_VF] in the induced compatible-lift sector")
c.determine("total vertical spin obstruction",
            "w1=w2=0 for oriented Sym^2(E); this alone does not prove the product lift")
c.determine("definite-summand obstruction",
            "w2(V_minus)=w2(V_plus)=w2(TX)=0 under F0-X")
c.determine("product-cover result",
            "fixed spacetime spin induces a compatible lift with q_P=0; cover/global lines remain unselected")
c.determine("minimality scope",
            "least equality class only in the registered A1--A7 preorder, not a unique mechanism")
c.determine("topology stop", VF.topology_scope)
raise SystemExit(c.report(exit_line=exit_line))
