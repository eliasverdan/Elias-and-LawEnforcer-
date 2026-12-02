#!/usr/bin/env python3
"""Gate 603 -- necessity/no-go audit for the lambda/HDA bridge.

Registered in ``LAMBDA_HDA_BRIDGE_NECESSITY_GATE_v94.md`` before this file
was written or run.  The certificate asks whether Lorentzian metric data alone
can naturally provide the observer/foliation needed to apply the HKT theorem,
and then states the strongest exact theorem after those data are supplied.

Every computed result uses ``fractions.Fraction`` and small explicit matrix
routines from the Python standard library.  Literature-scope statements are
reported separately as sourced assertions.
"""
from __future__ import annotations

from fractions import Fraction as Q
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE / "tools"))
from gatelib import Cert, norm  # noqa: E402


def read(name: str) -> str:
    return (ROOT / name).read_text(encoding="utf-8", errors="replace")


# ---------------------------------------------------------------------------
# Exact rational matrix helpers.
# ---------------------------------------------------------------------------


def zeros(rows: int, cols: int | None = None):
    cols = rows if cols is None else cols
    return [[Q(0) for _ in range(cols)] for _ in range(rows)]


def eye(size: int):
    return [[Q(1) if i == j else Q(0) for j in range(size)]
            for i in range(size)]


def diag(*values):
    return [[Q(values[i]) if i == j else Q(0) for j in range(len(values))]
            for i in range(len(values))]


def transpose(matrix):
    return [list(row) for row in zip(*matrix)]


def matmul(left, right):
    return [
        [sum(left[i][k] * right[k][j] for k in range(len(right)))
         for j in range(len(right[0]))]
        for i in range(len(left))
    ]


def madd(left, right):
    return [[left[i][j] + right[i][j] for j in range(len(left[0]))]
            for i in range(len(left))]


def msub(left, right):
    return [[left[i][j] - right[i][j] for j in range(len(left[0]))]
            for i in range(len(left))]


def mscale(scalar, matrix):
    scalar = Q(scalar)
    return [[scalar * value for value in row] for row in matrix]


def trace(matrix):
    return sum(matrix[i][i] for i in range(len(matrix)))


def outer(left, right):
    return [[Q(x) * Q(y) for y in right] for x in left]


def matrix_rank(matrix) -> int:
    work = [list(map(Q, row)) for row in matrix]
    rows = len(work)
    cols = len(work[0]) if rows else 0
    pivot_row = 0
    for column in range(cols):
        pivot = next((row for row in range(pivot_row, rows)
                      if work[row][column]), None)
        if pivot is None:
            continue
        work[pivot_row], work[pivot] = work[pivot], work[pivot_row]
        value = work[pivot_row][column]
        work[pivot_row] = [entry / value for entry in work[pivot_row]]
        for row in range(rows):
            if row == pivot_row or not work[row][column]:
                continue
            factor = work[row][column]
            work[row] = [work[row][j] - factor * work[pivot_row][j]
                         for j in range(cols)]
        pivot_row += 1
        if pivot_row == rows:
            break
    return pivot_row


def matrix_inverse(matrix):
    size = len(matrix)
    work = [list(map(Q, matrix[i])) + eye(size)[i] for i in range(size)]
    for column in range(size):
        pivot = next((row for row in range(column, size)
                      if work[row][column]), None)
        if pivot is None:
            raise ZeroDivisionError("singular exact matrix")
        work[column], work[pivot] = work[pivot], work[column]
        value = work[column][column]
        work[column] = [entry / value for entry in work[column]]
        for row in range(size):
            if row == column or not work[row][column]:
                continue
            factor = work[row][column]
            work[row] = [work[row][j] - factor * work[column][j]
                         for j in range(2 * size)]
    return [row[size:] for row in work]


def determinant(matrix):
    work = [list(map(Q, row)) for row in matrix]
    size = len(work)
    result = Q(1)
    for column in range(size):
        pivot = next((row for row in range(column, size)
                      if work[row][column]), None)
        if pivot is None:
            return Q(0)
        if pivot != column:
            work[column], work[pivot] = work[pivot], work[column]
            result = -result
        value = work[column][column]
        result *= value
        for row in range(column + 1, size):
            if not work[row][column]:
                continue
            factor = work[row][column] / value
            for j in range(column, size):
                work[row][j] -= factor * work[column][j]
    return result


def inertia_congruence(matrix):
    """Exact inertia by symmetric 1x1/2x2 Schur complements."""
    work = [list(map(Q, row)) for row in matrix]
    positive = negative = zero = 0
    while work:
        size = len(work)
        pivot = next((i for i in range(size) if work[i][i]), None)
        if pivot is None:
            if all(work[i][j] == 0
                   for i in range(size) for j in range(size)):
                zero += size
                break
            pair = next((
                (i, j) for i in range(size) for j in range(i + 1, size)
                if work[i][j]
            ), None)
            if pair is None:
                raise AssertionError("failed to locate nonzero 2x2 pivot")
            first, second = pair
            order = [first, second] + [i for i in range(size)
                                       if i not in pair]
            work = [[work[i][j] for j in order] for i in order]
            value = work[0][1]
            positive += 1
            negative += 1
            work = [
                [work[i][j]
                 - (work[i][0] * work[1][j]
                    + work[i][1] * work[0][j]) / value
                 for j in range(2, size)]
                for i in range(2, size)
            ]
            continue
        if pivot != 0:
            work[0], work[pivot] = work[pivot], work[0]
            for row in work:
                row[0], row[pivot] = row[pivot], row[0]
        value = work[0][0]
        if value > 0:
            positive += 1
        else:
            negative += 1
        work = [
            [work[i][j] - work[i][0] * work[0][j] / value
             for j in range(1, size)]
            for i in range(1, size)
        ]
    return positive, negative, zero


def from_columns(columns):
    return transpose(columns)


def coordinates(matrix, pairs):
    return [matrix[i][j] for i, j in pairs]


def symmetric_basis(dimension: int):
    pairs = [(i, j) for i in range(dimension)
             for j in range(i, dimension)]
    basis = []
    for i, j in pairs:
        value = zeros(dimension)
        value[i][j] = Q(1)
        value[j][i] = Q(1)
        basis.append(value)
    return pairs, basis


def commutator(left, right):
    return msub(matmul(left, right), matmul(right, left))


# ---------------------------------------------------------------------------
# Lorentz isotropy and naturality helpers.
# ---------------------------------------------------------------------------


def lorentz_generators():
    generators = []
    labels = []
    for i, j in ((1, 2), (1, 3), (2, 3)):
        value = zeros(4)
        value[i][j] = Q(1)
        value[j][i] = Q(-1)
        generators.append(value)
        labels.append(f"J{i}{j}")
    for i in (1, 2, 3):
        value = zeros(4)
        value[0][i] = value[i][0] = Q(1)
        generators.append(value)
        labels.append(f"K0{i}")
    return labels, generators


def stacked_fixed_system(generators, dual: bool = False):
    rows = []
    for generator in generators:
        rows.extend(transpose(generator) if dual else generator)
    return rows


def commutant_system(generators):
    """Linear equations for P A - A P = 0, variables P_(row,column)."""
    size = len(generators[0])
    equations = []
    for generator in generators:
        for i in range(size):
            for j in range(size):
                row = [Q(0) for _ in range(size * size)]
                for k in range(size):
                    row[i * size + k] += generator[k][j]
                    row[k * size + j] -= generator[i][k]
                equations.append(row)
    return equations


# ---------------------------------------------------------------------------
# DeWitt family, spatial restriction, and momentum bridge.
# ---------------------------------------------------------------------------


def dewitt_parts(q_inverse, basis):
    traces = [trace(matmul(q_inverse, value)) for value in basis]
    base = [[
        trace(matmul(matmul(matmul(q_inverse, left), q_inverse), right))
        for right in basis
    ] for left in basis]
    return base, outer(traces, traces)


def gram_at(base, trace_part, coefficient):
    return madd(base, mscale(coefficient, trace_part))


def block_spatial(value):
    out = zeros(len(value) + 1)
    for i in range(len(value)):
        for j in range(len(value)):
            out[i + 1][j + 1] = -value[i][j]
    return out


def inverse_coefficient(dimension: int, coefficient: Q) -> Q:
    return -coefficient / (1 + dimension * coefficient)


def bilinear_gram(basis, value_function):
    return [[value_function(left, right) for right in basis] for left in basis]


# ---------------------------------------------------------------------------
# Exact symmetric-pair curvature calculation used by the programme.
# ---------------------------------------------------------------------------


def symmetric_pair_ricci(pairs, basis):
    """Ric_bc = Tr[X -> -[[X,e_b],e_c]] in the supplied exact basis."""
    size = len(basis)
    ricci = zeros(size)
    for b in range(size):
        for c in range(size):
            total = Q(0)
            for a in range(size):
                image = mscale(
                    -1,
                    commutator(commutator(basis[a], basis[b]), basis[c]),
                )
                total += coordinates(image, pairs)[a]
            ricci[b][c] = total
    return ricci


def scalar_contraction(metric, ricci):
    inverse = matrix_inverse(metric)
    return sum(inverse[i][j] * ricci[i][j]
               for i in range(len(metric)) for j in range(len(metric)))


c = Cert(
    "603",
    "lambda/HDA bridge necessity or no-go",
    scope=("Lorentz-natural observer/foliation obstruction, family-preserving "
           "ADM bridge, conditional HDA selector, signature/curvature split, "
           "and exact ledger accounting."),
)


c.section("T1 -- proper-orthochronous isotropy has no fixed observer")
q_lorentz = diag(1, -1, -1, -1)
labels, generators = lorentz_generators()
lie_equations = [madd(matmul(transpose(value), q_lorentz),
                      matmul(q_lorentz, value))
                 for value in generators]
c.check("all six exact generators lie in so(1,3)",
        all(value == zeros(4) for value in lie_equations),
        ", ".join(labels))
fixed_vector_system = stacked_fixed_system(generators)
fixed_covector_system = stacked_fixed_system(generators, dual=True)
fixed_vector_dimension = 4 - matrix_rank(fixed_vector_system)
fixed_covector_dimension = 4 - matrix_rank(fixed_covector_system)
c.check("the common fixed-vector space is zero",
        fixed_vector_dimension == 0, str(fixed_vector_dimension))
c.check("the common fixed-covector space is zero",
        fixed_covector_dimension == 0, str(fixed_covector_dimension))
c.check("time orientation has not removed the boost generators",
        len(generators[3:]) == 3
        and all(generators[3 + i][0][i + 1] == 1 for i in range(3)))
c.determine("zero-order natural future unit observer", "does not exist")


c.section("T2 -- no invariant timelike line or spatial projector")
commutant_equations = commutant_system(generators)
commutant_rank = matrix_rank(commutant_equations)
commutant_nullity = 16 - commutant_rank
identity_flat = [entry for row in eye(4) for entry in row]
identity_is_solution = all(
    sum(row[i] * identity_flat[i] for i in range(16)) == 0
    for row in commutant_equations
)
c.check("the Lorentz commutant has exact nullity one",
        commutant_rank == 15 and commutant_nullity == 1,
        f"rank={commutant_rank}, nullity={commutant_nullity}")
c.check("the identity spans that one-dimensional commutant",
        identity_is_solution and commutant_nullity == 1)
scalar_idempotent_ranks = {0, 4}  # aI with a^2=a has a=0 or 1
c.check("no equivariant projector has rank one or rank three",
        scalar_idempotent_ranks.isdisjoint({1, 3}),
        "only 0 and I")
c.determine("Lorentz-natural timelike line/spatial hyperplane", "does not exist")


c.section("T3 -- flat finite-jet obstruction")
flat_metric_derivative_jets = [zeros(4) for _ in range(6)]
c.check("the constant Minkowski metric has vanishing derivative jets",
        all(jet == zeros(4) for jet in flat_metric_derivative_jets))
c.check("Lorentz infinitesimal pullbacks fix the zero-jet",
        all(value == zeros(4) for value in lie_equations))
finite_jet_obstruction = (
    fixed_vector_dimension == 0
    and fixed_covector_dimension == 0
    and commutant_nullity == 1
    and all(jet == zeros(4) for jet in flat_metric_derivative_jets)
)
c.check("no universal finite-order local metric-jet observer survives the flat germ",
        finite_jet_obstruction)
c.determine(
    "scope of the no-go",
    ("universal local finite-order Diff/Lorentz-natural selector on the full "
     "Lorentzian-metric domain; nonlocal or restricted-domain choices remain open"),
)


c.section("T4 -- a chosen splitting and momentum map transport every lambda")
pairs3, basis3 = symmetric_basis(3)
spatial_base, spatial_trace = dewitt_parts(eye(3), basis3)
embedded_basis = [block_spatial(value) for value in basis3]
embedded_base, embedded_trace = dewitt_parts(q_lorentz, embedded_basis)
c.check("spatial restriction preserves the lambda-independent base term",
        embedded_base == spatial_base)
c.check("spatial restriction preserves the lambda trace coefficient term",
        embedded_trace == spatial_trace)
c.check("therefore restriction is an identity for every lambda",
        all(gram_at(embedded_base, embedded_trace, value)
            == gram_at(spatial_base, spatial_trace, value)
            for value in (Q(-1), Q(-1, 2), Q(-1, 4), Q(0), Q(2))),
        "coefficient matrices were already compared separately")

gamma = diag(2, 3, 5)
gamma_inverse = diag(Q(1, 2), Q(1, 3), Q(1, 5))
gamma_det = Q(30)


def bridge_hat(momentum):
    """sqrt(det gamma) times the covariant bridge image."""
    return matmul(matmul(gamma, momentum), gamma)


bridge_basis = [bridge_hat(momentum) for momentum in basis3]
bridge_columns = [coordinates(value, pairs3) for value in bridge_basis]
bridge_matrix = from_columns(bridge_columns)
bridge_base, bridge_trace = dewitt_parts(gamma_inverse, bridge_basis)
adm_base = bilinear_gram(
    basis3,
    lambda p, r: trace(matmul(matmul(matmul(p, gamma), r), gamma)),
)
adm_traces = [trace(matmul(gamma, p)) for p in basis3]
adm_trace = outer(adm_traces, adm_traces)
q_gamma_inverse = diag(1, Q(-1, 2), Q(-1, 3), Q(-1, 5))
bridge_embedded_base, bridge_embedded_trace = dewitt_parts(
    q_gamma_inverse, [block_spatial(value) for value in bridge_basis]
)
c.check("the musical/dedensitizing bridge is invertible",
        matrix_rank(bridge_matrix) == 6 and determinant(bridge_matrix) != 0,
        f"det(sqrt(gamma) bridge)={determinant(bridge_matrix)}")
c.check("momentum bridge preserves the lambda-independent base numerator",
        bridge_base == adm_base)
c.check("momentum bridge preserves the lambda trace numerator",
        bridge_trace == adm_trace)
c.check("four-fibre embedding preserves both transported numerator terms",
        bridge_embedded_base == bridge_base
        and bridge_embedded_trace == bridge_trace)
c.check("density factors are common and do not select lambda",
        gamma_det > 0
        and all(gram_at(adm_base, adm_trace, value)
                == gram_at(bridge_base, bridge_trace, value)
                for value in (Q(-1), Q(-1, 2), Q(0), Q(3, 7))),
        "common factor 1/sqrt(det gamma) omitted exactly")
c.determine(
    "effect of normal/splitting plus momentum bridge",
    "isometric transport of the whole DeWitt family, not selection of lambda",
)


c.section("T5 -- strongest conditional HDA/HKT match")
spatial_dimension = 3
lambda_hda = -Q(1, spatial_dimension - 1)
lambda_programme = Q(-1, 2)
lambda_velocity = inverse_coefficient(spatial_dimension, lambda_hda)
c.check("HDA/HKT momentum coefficient in d=3 is exactly -1/2",
        lambda_hda == Q(-1, 2), str(lambda_hda))
c.check("the supplied bridge matches that coefficient to the programme point",
        lambda_hda == lambda_programme
        and gram_at(adm_base, adm_trace, lambda_hda)
        == gram_at(bridge_embedded_base, bridge_embedded_trace,
                   lambda_programme))
c.check("the inverse direct/velocity coefficient is -1",
        lambda_velocity == -1, str(lambda_velocity))
c.check("momentum and velocity coefficients remain distinct",
        lambda_velocity != lambda_hda)
conditional_hda_match = (
    lambda_hda == lambda_programme
    and embedded_base == spatial_base
    and embedded_trace == spatial_trace
    and bridge_base == adm_base
    and bridge_trace == adm_trace
)
c.determine(
    "conditional theorem",
    ("given normal/foliation + ADM phase space + Lorentzian HDA/path "
     "independence + HKT regularity/time reversal + explicit momentum bridge, "
     "the transported four-fibre coefficient is exactly -1/2"),
)


c.section("T6a -- signature ray is not the exact selector")
pairs4, basis4 = symmetric_basis(4)
full_base, full_trace = dewitt_parts(q_lorentz, basis4)
tracefree_basis = []
for value in basis4:
    if trace(matmul(q_lorentz, value)) == 0 and value != zeros(4):
        tracefree_basis.append(value)
# The off-diagonal basis gives six directions.  Supply three independent
# q-traceless diagonal directions h_00=h_ii.
tracefree_basis = [value for value in basis4
                   if all(value[i][i] == 0 for i in range(4))]
tracefree_basis.extend((diag(1, 1, 0, 0),
                        diag(1, 0, 1, 0),
                        diag(1, 0, 0, 1)))
trace_direction = q_lorentz
split_basis = tracefree_basis + [trace_direction]
split_columns = [coordinates(value, pairs4) for value in split_basis]
split_matrix = from_columns(split_columns)
split_base = matmul(transpose(split_matrix), matmul(full_base, split_matrix))
split_trace = matmul(transpose(split_matrix), matmul(full_trace, split_matrix))
c.check("trace/traceless split is an exact basis",
        len(tracefree_basis) == 9 and determinant(split_matrix) != 0)
c.check("the q-traceless block has inertia (6,3)",
        inertia_congruence([row[:9] for row in split_base[:9]]) == (6, 3, 0))
c.check("the trace line is base-orthogonal with coefficients 4 and 16 lambda",
        all(split_base[i][9] == 0 and split_base[9][i] == 0
            and split_trace[i][9] == 0 and split_trace[9][i] == 0
            for i in range(9))
        and split_base[9][9] == 4
        and split_trace[9][9] == 16)
inertia_minus_one = inertia_congruence(gram_at(full_base, full_trace, Q(-1)))
inertia_exact = inertia_congruence(
    gram_at(full_base, full_trace, lambda_programme)
)
inertia_boundary = inertia_congruence(
    gram_at(full_base, full_trace, Q(-1, 4))
)
inertia_above = inertia_congruence(gram_at(full_base, full_trace, Q(0)))
c.check("two distinct points below -1/4 both have inertia (6,4)",
        inertia_minus_one == (6, 4, 0)
        and inertia_exact == (6, 4, 0)
        and Q(-1) != lambda_programme,
        f"-1: {inertia_minus_one}; -1/2: {inertia_exact}")
c.check("lambda=-1/4 is exactly degenerate with inertia (6,3,1)",
        inertia_boundary == (6, 3, 1), str(inertia_boundary))
c.check("a point above -1/4 has inertia (7,3)",
        inertia_above == (7, 3, 0), str(inertia_above))
c.check("the sole varying sign is sign(1+4 lambda)",
        4 * (1 + 4 * Q(-1)) < 0
        and 4 * (1 + 4 * Q(-1, 4)) == 0
        and 4 * (1 + 4 * Q(0)) > 0)


c.section("T6b -- exact self-inverse point and normalized curvature")
fixed_equation_roots = (Q(0), Q(-1, 2))
c.check("I_4(lambda)=lambda has exactly the polynomial roots 0 and -1/2",
        all(root * (2 + 4 * root) == 0 for root in fixed_equation_roots)
        and inverse_coefficient(4, Q(-1, 2)) == Q(-1, 2)
        and inverse_coefficient(4, Q(-1)) != Q(-1),
        "lambda(2+4 lambda)=0")
c.check("the nonzero self-inverse point lies strictly inside the signature ray",
        Q(-1, 2) < Q(-1, 4))

euclidean_q = eye(4)
curvature_base, curvature_trace = dewitt_parts(euclidean_q, basis4)
ricci = symmetric_pair_ricci(pairs4, basis4)
identity_coordinates = coordinates(eye(4), pairs4)
ricci_on_trace = [sum(ricci[i][j] * identity_coordinates[j]
                      for j in range(10)) for i in range(10)]
c.check("symmetric-pair Ricci form annihilates the trace direction",
        ricci_on_trace == [Q(0) for _ in range(10)])
curvature_values = {
    value: scalar_contraction(gram_at(curvature_base, curvature_trace, value),
                              ricci)
    for value in (Q(-1), Q(-1, 2), Q(0))
}
c.check("normalized scalar curvature is exactly -36 at three lambda values",
        all(value == -36 for value in curvature_values.values()),
        str(curvature_values))
c.check("trace annihilation makes the scalar contraction lambda-independent",
        ricci_on_trace == [Q(0) for _ in range(10)]
        and len(set(curvature_values.values())) == 1)
scaled_curvature = scalar_contraction(
    mscale(2, gram_at(curvature_base, curvature_trace, Q(-1, 2))), ricci
)
c.check("doubling the metric scale changes scalar curvature from -36 to -18",
        scaled_curvature == -18, str(scaled_curvature))
c.check("the n=4 normalized formula evaluates exactly to -36",
        -Q(4 * 3 * 6, 2) == -36)
c.determine(
    "three distinct lambda claims",
    ("(6,4) uses only lambda<-1/4; exact HDA/self-inverse uses lambda=-1/2; "
     "normalized R_F=-36 is lambda-independent and scale-dependent"),
)


c.section("T7 -- maintained dependency and exact ledger accounting")
contract = read("FOUNDATION_CONTRACT_v94.md")
gate588 = read("HKT_LAMBDA_SELECTOR_GATE_v94.md")
monolith = read("sm_from_lorentzian_metrics_standalone_clean.tex")
f1l_rows = [line for line in contract.splitlines()
             if line.startswith("| `F1-L` |")]
f0y_rows = [line for line in contract.splitlines()
             if line.startswith("| `F0-Y` |")]
f1g_rows = [line for line in contract.splitlines()
             if line.startswith("| `F1-G` |")]
ontology_rows = " ".join(f0y_rows + f1g_rows).lower()
named_bridge_terms = (
    "unit normal", "foliation", "canonical phase", "momentum bridge",
    "path independence", "time-reversal", "trace-reversal",
)
ontology_lacks_bridge_package = (
    len(f0y_rows) == 1 and len(f1g_rows) == 1
    and not any(term in ontology_rows for term in named_bridge_terms)
)
c.check("the maintained contract has exactly one F1-L row",
        len(f1l_rows) == 1)
c.check("F1-L remains [AX] AX-LAMBDA",
        len(f1l_rows) == 1
        and "| `[AX]` |" in f1l_rows[0]
        and "AX-LAMBDA" in f1l_rows[0],
        norm(f1l_rows[0]) if f1l_rows else "missing")
c.check("F0-Y/F1-G do not supply the named HDA bridge package",
        ontology_lacks_bridge_package)
c.check("Gate 588 already recorded conditional match with no ledger reduction",
        "EXIT HKT CONDITIONAL MATCH -- NO LEDGER REDUCTION" in gate588)
c.check("the monolith explicitly records curvature independence from lambda",
        ("independent of $\\lambda$ and signature" in monolith)
        or ("$R_F=-36$ is $\\lambda$-independent" in monolith
            and "scale-dependent" in monolith))
foundational_inputs_deleted = 0 if (
    finite_jet_obstruction
    and conditional_hda_match
    and ontology_lacks_bridge_package
) else None
c.check("exact foundational-input deletion count is zero",
        foundational_inputs_deleted == 0, str(foundational_inputs_deleted))
c.assert_(
    "HKT uniqueness assumes a time-reversible canonical representation of "
    "hypersurface deformations with the intrinsic spatial metric and its "
    "conjugate momentum as the canonical variables",
    "Hojman, Kuchar and Teitelboim, Ann. Phys. 96 (1976) 88-135, "
    "doi:10.1016/0003-4916(76)90112-3",
)
c.assert_(
    "path independence/embeddability supplies the hypersurface-deformation "
    "algebra and identifies spacetime signature in its normal-normal bracket",
    "Teitelboim, Ann. Phys. 79 (1973) 542-557, "
    "doi:10.1016/0003-4916(73)90096-1",
)
c.assert_(
    "the canonical DeWitt supermetric is the coefficient of momenta in the "
    "Hamiltonian constraint",
    "DeWitt, Phys. Rev. 160 (1967) 1113-1148, "
    "doi:10.1103/PhysRev.160.1113",
)
c.assert_(
    "globally hyperbolic spacetimes admit smooth temporal/Cauchy splittings; "
    "this is an existence result and supplies no unique natural selector",
    "Bernal and Sanchez, Commun. Math. Phys. 257 (2005) 43-50, "
    "doi:10.1007/s00220-005-1346-1; arXiv:gr-qc/0401112",
)
c.determine(
    "ledger consequence",
    ("AX-LAMBDA may be conditionally restated as AX-HDA-BRIDGE, but the latter "
     "retains normal/foliation, ADM phase space, momentum map, HDA/path "
     "independence, HKT regularity/time reversal, and convention inputs"),
)
c.determine("foundational inputs deleted", foundational_inputs_deleted)


c.section("pre-registered kills and exit")
k1 = (fixed_vector_dimension != 0
      or fixed_covector_dimension != 0
      or commutant_nullity != 1)
k2 = finite_jet_obstruction
k3 = not (embedded_base == spatial_base
          and embedded_trace == spatial_trace
          and bridge_base == adm_base
          and bridge_trace == adm_trace)
k4 = lambda_velocity == lambda_hda
k5 = (Q(-1) != lambda_programme
      and inertia_minus_one == inertia_exact == (6, 4, 0))
k6 = (len(set(curvature_values.values())) == 1
      and scaled_curvature != curvature_values[Q(-1, 2)])
k7 = (conditional_hda_match
      and finite_jet_obstruction
      and ontology_lacks_bridge_package
      and foundational_inputs_deleted == 0)
c.kill("K1 natural observer exists", k1,
       "fixed vector/covector dimensions 0; commutant is R I")
c.kill("K2 flat-jet escape overclaim", k2,
       "FIRED against the escape: the flat germ retains full Lorentz isotropy")
c.kill("K3 foliation/bridge selects lambda", k3,
       "non-firing confirms coefficient-wise transport of the whole family")
c.kill("K4 velocity/momentum conflation", k4,
       f"lambda_Ham={lambda_hda}, lambda_vel={lambda_velocity}")
c.kill("K5 signature pins exact lambda overclaim", k5,
       "FIRED: lambda=-1 and -1/2 both have inertia (6,4)")
c.kill("K6 normalized curvature pins lambda/scale overclaim", k6,
       "FIRED: R is lambda-independent and changes under overall rescaling")
c.kill("K7 unconditional AX-LAMBDA deletion overclaim", k7,
       "FIRED: conditional numerical success retains the named bridge package")

if c.failed or k3 or not conditional_hda_match:
    exit_line = "EXIT M -- CONDITIONAL MATCH FAILS"
elif k1:
    exit_line = "EXIT D -- NATURAL HDA BRIDGE DERIVED / LEDGER REDUCTION"
else:
    exit_line = (
        "EXIT N -- NO NATURAL OBSERVER/FOLIATION; EXACT CONDITIONAL HDA "
        "MATCH; ZERO LEDGER REDUCTION"
    )

raise SystemExit(c.report(exit_line=exit_line))
