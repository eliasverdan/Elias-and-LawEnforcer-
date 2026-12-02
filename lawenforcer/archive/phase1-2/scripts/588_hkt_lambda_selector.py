#!/usr/bin/env python3
"""Gate 588 -- ADM/HKT versus programme DeWitt-parameter conventions.

Registered in HKT_LAMBDA_SELECTOR_GATE_v94.md before this file was written or
run.  The certificate separates three objects which share notation in much of
the literature:

  * the ADM Hamiltonian co-metric on contravariant momentum densities;
  * its inverse/direct metric on spatial-metric velocities; and
  * the programme metric on the covariant four-metric fibre.

All coefficient, inverse, bridge, eigenvalue and inertia checks use exact
``fractions.Fraction`` arithmetic.  The script has no third-party dependency.
Literature-scope statements are separately marked ASSERT and are not counted
as computations.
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
# Tiny exact polynomial/rational-function ring for T1 and T5.
# Monomials are (degree_d, degree_lambda, degree_scale).
# Equality is checked by polynomial cross multiplication, not sampling.
# ---------------------------------------------------------------------------

Monomial = tuple[int, int, int]
Poly = dict[Monomial, Q]


def pclean(value: Poly) -> Poly:
    return {monomial: Q(coefficient) for monomial, coefficient in value.items()
            if coefficient}


def pconst(value) -> Poly:
    value = Q(value)
    return {} if value == 0 else {(0, 0, 0): value}


def pvar(index: int) -> Poly:
    powers = [0, 0, 0]
    powers[index] = 1
    return {tuple(powers): Q(1)}


def padd(left: Poly, right: Poly) -> Poly:
    out = dict(left)
    for monomial, coefficient in right.items():
        out[monomial] = out.get(monomial, Q(0)) + coefficient
    return pclean(out)


def pneg(value: Poly) -> Poly:
    return {monomial: -coefficient for monomial, coefficient in value.items()}


def pmul(left: Poly, right: Poly) -> Poly:
    out: Poly = {}
    for a, x in left.items():
        for b, y in right.items():
            monomial = tuple(a[i] + b[i] for i in range(3))
            out[monomial] = out.get(monomial, Q(0)) + x * y
    return pclean(out)


def peval_d(value: Poly, dimension: Q | int) -> Q:
    dimension = Q(dimension)
    if any(monomial[1] or monomial[2] for monomial in value):
        raise ValueError("peval_d received lambda/scale dependence")
    return sum(coefficient * dimension ** monomial[0]
               for monomial, coefficient in value.items())


class RF:
    """Unsimplified rational function with exact polynomial equality."""

    def __init__(self, numerator=0, denominator=1):
        self.numerator = numerator if isinstance(numerator, dict) else pconst(numerator)
        self.denominator = denominator if isinstance(denominator, dict) else pconst(denominator)
        self.numerator = pclean(self.numerator)
        self.denominator = pclean(self.denominator)
        if not self.denominator:
            raise ZeroDivisionError("zero polynomial denominator")

    @staticmethod
    def coerce(value) -> "RF":
        return value if isinstance(value, RF) else RF(value)

    def __add__(self, other) -> "RF":
        other = self.coerce(other)
        return RF(
            padd(pmul(self.numerator, other.denominator),
                 pmul(other.numerator, self.denominator)),
            pmul(self.denominator, other.denominator),
        )

    __radd__ = __add__

    def __neg__(self) -> "RF":
        return RF(pneg(self.numerator), self.denominator)

    def __sub__(self, other) -> "RF":
        return self + (-self.coerce(other))

    def __rsub__(self, other) -> "RF":
        return self.coerce(other) - self

    def __mul__(self, other) -> "RF":
        other = self.coerce(other)
        return RF(pmul(self.numerator, other.numerator),
                  pmul(self.denominator, other.denominator))

    __rmul__ = __mul__

    def __truediv__(self, other) -> "RF":
        other = self.coerce(other)
        if not other.numerator:
            raise ZeroDivisionError("zero rational-function divisor")
        return RF(pmul(self.numerator, other.denominator),
                  pmul(self.denominator, other.numerator))

    def __rtruediv__(self, other) -> "RF":
        return self.coerce(other) / self

    def __eq__(self, other) -> bool:
        other = self.coerce(other)
        return pmul(self.numerator, other.denominator) == pmul(
            other.numerator, self.denominator
        )


D = RF(pvar(0))
L = RF(pvar(1))
SCALE = RF(pvar(2))


# ---------------------------------------------------------------------------
# Small exact rational-matrix helpers.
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


def mscale(scalar, matrix):
    scalar = Q(scalar)
    return [[scalar * value for value in row] for row in matrix]


def trace(matrix):
    return sum(matrix[i][i] for i in range(len(matrix)))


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
            if all(work[i][j] == 0 for i in range(size) for j in range(size)):
                zero += size
                break
            # A nonzero symmetric matrix whose diagonal vanishes has an
            # off-diagonal block [[0,b],[b,0]].  It contributes one positive
            # and one negative direction.  Remove it by its exact Schur
            # complement; P^{-1}=[[0,1/b],[1/b,0]].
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


def coordinates(matrix, pairs):
    return [matrix[i][j] for i, j in pairs]


def from_columns(columns):
    return transpose(columns)


def dewitt_value(q_inverse, h, k, coefficient):
    first = trace(matmul(matmul(matmul(q_inverse, h), q_inverse), k))
    return first + coefficient * trace(matmul(q_inverse, h)) * trace(
        matmul(q_inverse, k)
    )


def dewitt_gram(q_inverse, coefficient):
    pairs, basis = symmetric_basis(len(q_inverse))
    gram = [[dewitt_value(q_inverse, h, k, coefficient) for k in basis]
            for h in basis]
    return pairs, basis, gram


def trace_map_matrix(q, q_inverse, pairs, basis):
    columns = []
    for h in basis:
        image = mscale(trace(matmul(q_inverse, h)), q)
        columns.append(coordinates(image, pairs))
    return from_columns(columns)


def principal_submatrix(matrix, indices):
    return [[matrix[i][j] for j in indices] for i in indices]


def block_spatial(value):
    out = zeros(len(value) + 1)
    for i in range(len(value)):
        for j in range(len(value)):
            out[i + 1][j + 1] = -value[i][j]
    return out


def inverse_coefficient(dimension: int, coefficient: Q) -> Q:
    return -coefficient / (1 + dimension * coefficient)


c = Cert(
    "588",
    "HKT lambda selector convention audit",
    scope=("Exact ADM momentum/direct inversion, spatial bridge, Lorentzian-fibre "
           "restriction, and dependency accounting."),
)


c.section("T1 -- inverse/direct coefficient map")
formal_inverse = -L / (1 + D * L)
formal_twice = -formal_inverse / (1 + D * formal_inverse)
formal_fixed = formal_inverse - L
fixed_numerator = pneg(pmul(pvar(1), padd(pmul(pvar(0), pvar(1)), pconst(2))))
fixed_denominator = padd(pconst(1), pmul(pvar(0), pvar(1)))
c.check("I_d(lambda)=-lambda/(1+d lambda) is an involution",
        formal_twice == L, "I_d(I_d(lambda))-lambda = 0")
c.check("direct and inverse trace eigenvalues are reciprocal",
        (1 + D * L) * (1 + D * formal_inverse) == 1,
        "(1+d lambda)(1+d I_d(lambda)) = 1")
c.check("the inverse map has only fixed coefficients 0 and -2/d",
        formal_fixed.numerator == fixed_numerator
        and formal_fixed.denominator == fixed_denominator,
        "I_d(lambda)-lambda = -lambda(d lambda+2)/(d lambda+1)")
c.check("the excluded coefficient lambda=-1/d is exactly the degenerate trace point",
        1 + D * (-1 / D) == 0)
c.check("overall scale does not change the trace/traceless ratio",
        (SCALE * (1 + D * L)) / SCALE == 1 + D * L)
c.determine("coefficient inversion map", "-lambda/(1+d lambda)")


c.section("T2 -- ADM Hamiltonian co-metric and velocity metric in d=3")
lam_ham = Q(-1, 2)
lam_vel = inverse_coefficient(3, lam_ham)
spatial_q = eye(3)
spatial_q_inverse = eye(3)
spatial_pairs, spatial_basis, spatial_zero = dewitt_gram(spatial_q_inverse, Q(0))
_, _, spatial_ham = dewitt_gram(spatial_q_inverse, lam_ham)
_, _, spatial_vel = dewitt_gram(spatial_q_inverse, lam_vel)
ham_operator = matmul(matrix_inverse(spatial_zero), spatial_ham)
vel_operator = matmul(matrix_inverse(spatial_zero), spatial_vel)
spatial_trace_map = trace_map_matrix(
    spatial_q, spatial_q_inverse, spatial_pairs, spatial_basis
)
ham_operator_expected = madd(eye(6), mscale(lam_ham, spatial_trace_map))
vel_operator_expected = madd(eye(6), mscale(lam_vel, spatial_trace_map))
spatial_projector_certificate = (
    matmul(spatial_trace_map, spatial_trace_map)
    == mscale(3, spatial_trace_map)
    and matrix_rank(spatial_trace_map) == 1
)
c.check("ADM Hamiltonian momentum coefficient is exactly -1/2",
        lam_ham == Q(-1, 2), str(lam_ham))
c.check("ADM momentum operator eigenvalues are 1 x5 and -1/2 x1",
        ham_operator == ham_operator_expected
        and spatial_projector_certificate
        and 1 + 3 * lam_ham == Q(-1, 2),
        "{-1/2: 1, 1: 5}")
c.check("pure spatial trace has Hamiltonian norm -3/2",
        dewitt_value(spatial_q_inverse, spatial_q, spatial_q, lam_ham)
        == Q(-3, 2))
c.check("inverse/direct velocity coefficient is exactly -1",
        lam_vel == -1, str(lam_vel))
c.check("velocity operator eigenvalues are 1 x5 and -2 x1",
        vel_operator == vel_operator_expected
        and spatial_projector_certificate
        and 1 + 3 * lam_vel == -2,
        "{-2: 1, 1: 5}")
c.check("Hamiltonian and velocity trace eigenvalues multiply to one",
        (1 + 3 * lam_ham) * (1 + 3 * lam_vel) == 1)
c.check("Hamiltonian and velocity Gram matrices are mutual inverses relative to B_0",
        matmul(ham_operator, vel_operator) == eye(6))
c.determine("ADM Hamiltonian coefficient lambda_Ham", lam_ham)
c.determine("ADM direct/velocity coefficient lambda_vel", lam_vel)


c.section("T3 -- programme four-fibre and its spatial restriction")
lam_programme = Q(-1, 2)
q_minkowski = diag(1, -1, -1, -1)
q_minkowski_inverse = q_minkowski
full_pairs, full_basis, full_programme = dewitt_gram(
    q_minkowski_inverse, lam_programme
)
_, _, full_zero = dewitt_gram(q_minkowski_inverse, Q(0))
full_operator = matmul(matrix_inverse(full_zero), full_programme)
full_trace_map = trace_map_matrix(
    q_minkowski, q_minkowski_inverse, full_pairs, full_basis
)
full_operator_expected = madd(eye(10), mscale(lam_programme, full_trace_map))
full_projector_certificate = (
    matmul(full_trace_map, full_trace_map) == mscale(4, full_trace_map)
    and matrix_rank(full_trace_map) == 1
)
spatial_indices = [index for index, (i, j) in enumerate(full_pairs)
                   if i >= 1 and j >= 1]
spatial_restriction = principal_submatrix(full_programme, spatial_indices)
programme_inverse = inverse_coefficient(4, lam_programme)
c.check("programme coefficient is self-inverse in four dimensions",
        programme_inverse == lam_programme, str(programme_inverse))
c.check("programme four-dimensional trace eigenvalue is -1",
        1 + 4 * lam_programme == -1)
c.check("programme relative operator eigenvalues are 1 x9 and -1 x1",
        full_operator == full_operator_expected
        and full_projector_certificate
        and 1 + 4 * lam_programme == -1,
        "{-1: 1, 1: 9}")
c.check("programme pure four-trace norm is -4",
        dewitt_value(q_minkowski_inverse, q_minkowski, q_minkowski,
                     lam_programme) == -4)
c.check("full Lorentzian fibre Gram inertia is (6,4)",
        inertia_congruence(full_programme) == (6, 4, 0),
        str(inertia_congruence(full_programme)))
c.check("spatial restriction equals B^(3)_{-1/2} exactly",
        spatial_restriction == spatial_ham)
c.check("spatial restriction inertia is (5,1)",
        inertia_congruence(spatial_restriction) == (5, 1, 0),
        str(inertia_congruence(spatial_restriction)))


c.section("T4 -- exact cotangent-to-tangent bridge")
gamma = diag(2, 3, 5)
gamma_inverse = diag(Q(1, 2), Q(1, 3), Q(1, 5))
gamma_det = Q(30)


def bridge_hat(momentum):
    """sqrt(det gamma) times s = gamma . momentum . gamma."""
    return matmul(matmul(gamma, momentum), gamma)


def adm_numerator(momentum_p, momentum_r):
    return (
        trace(matmul(matmul(matmul(momentum_p, gamma), momentum_r), gamma))
        + lam_ham * trace(matmul(gamma, momentum_p))
        * trace(matmul(gamma, momentum_r))
    )


bridge_hat_basis = [bridge_hat(momentum) for momentum in spatial_basis]
bridge_hat_matrix = from_columns([
    coordinates(value, spatial_pairs) for value in bridge_hat_basis
])
# The actual bridge divides each of six coordinates by sqrt(det gamma), so
# det(bridge)=det(bridge_hat)/(det gamma)^3.  No irrational arithmetic remains.
bridge_determinant = determinant(bridge_hat_matrix) / gamma_det ** 3
adm_numerator_gram = [
    [adm_numerator(p, r) for r in spatial_basis] for p in spatial_basis
]
transported_numerator_gram = [
    [dewitt_value(gamma_inverse, s, t, lam_ham)
     for t in bridge_hat_basis]
    for s in bridge_hat_basis
]
q_gamma_inverse = diag(1, Q(-1, 2), Q(-1, 3), Q(-1, 5))
embedded_numerator_gram = [
    [dewitt_value(q_gamma_inverse, block_spatial(s), block_spatial(t),
                  lam_programme)
     for t in bridge_hat_basis]
    for s in bridge_hat_basis
]
c.check("bridge is an invertible linear map for positive gamma",
        bridge_determinant == 30,
        f"test-metric bridge determinant = {bridge_determinant}")
c.check("ADM momentum bilinear equals sqrt(gamma) B_-1/2(s,t)",
        adm_numerator_gram == transported_numerator_gram,
        "common exact factor 1/sqrt(det gamma) removed")
c.check("embedded programme form equals B_-1/2(s,t)",
        embedded_numerator_gram == transported_numerator_gram,
        "common exact factor 1/(det gamma) removed")
c.check("bridge comparison uses the Hamiltonian coefficient, not lambda_vel",
        lam_programme == lam_ham and lam_programme != lam_vel)


c.section("T5 -- dimensional coincidence")
continued_adm = -1 / (D - 1)
spacetime_fixed = -2 / (D + 1)
dimension_difference = continued_adm - spacetime_fixed
dimension_numerator = padd(pvar(0), pconst(-3))
dimension_denominator = pmul(
    padd(pvar(0), pconst(-1)), padd(pvar(0), pconst(1))
)
c.check("dimensionally continued coefficient difference has numerator d_s-3",
        dimension_difference.numerator == dimension_numerator
        and dimension_difference.denominator == dimension_denominator,
        "(d_s-3)/((d_s-1)(d_s+1))")
c.check("the admissible equality occurs only at spatial dimension 3",
        peval_d(dimension_numerator, 3) == 0
        and dimension_numerator == {(1, 0, 0): Q(1), (0, 0, 0): Q(-3)})
c.check("the equality fails in spatial dimensions 2 and 4",
        all(-Q(1, value - 1) + Q(2, value + 1) != 0
            for value in (2, 4)))
c.determine("scope of the d-dimensional comparison",
            "algebraic continuation of the ADM inverse formula; HKT 1976 itself is 3+1")


c.section("T6 -- theorem domain and ledger status")
contract = read("FOUNDATION_CONTRACT_v94.md")
f1l_rows = [line for line in contract.splitlines() if line.startswith("| `F1-L` |")]
f0y_rows = [line for line in contract.splitlines() if line.startswith("| `F0-Y` |")]
f1g_rows = [line for line in contract.splitlines() if line.startswith("| `F1-G` |")]
foundation_rows = " ".join(f0y_rows + f1g_rows).lower()
hda_bridge_terms = ("hypersurface", "canonical phase", "momentum",
                    "path independence", "time-revers", "bridge")
foundation_lacks_hda_bridge = (
    len(f0y_rows) == 1 and len(f1g_rows) == 1
    and not any(term in foundation_rows for term in hda_bridge_terms)
)
c.check("foundation contract has exactly one F1-L row", len(f1l_rows) == 1)
c.check("F1-L remains AX-LAMBDA, not THM",
        len(f1l_rows) == 1
        and "| `[AX]` |" in f1l_rows[0]
        and "AX-LAMBDA" in f1l_rows[0],
        norm(f1l_rows[0]) if f1l_rows else "missing")
c.check("F0-Y/F1-G do not themselves supply an HDA phase space or bridge",
        foundation_lacks_hda_bridge)
c.assert_(
    "HKT uniqueness is a time-reversible canonical representation of hypersurface "
    "deformations with the intrinsic spatial metric and its conjugate momentum as "
    "the sole canonical variables",
    "Hojman, Kuchar and Teitelboim, Ann. Phys. 96 (1976) 88-135, "
    "doi:10.1016/0003-4916(76)90112-3",
)
c.assert_(
    "path independence/embeddability yields the hypersurface-deformation "
    "constraint algebra and exposes spacetime signature in the normal-normal bracket",
    "Teitelboim, Ann. Phys. 79 (1973) 542-557, "
    "doi:10.1016/0003-4916(73)90096-1",
)
c.assert_(
    "the canonical DeWitt supermetric is the coefficient of the momenta in the "
    "Hamiltonian constraint",
    "DeWitt, Phys. Rev. 160 (1967) 1113-1148, doi:10.1103/PhysRev.160.1113",
)
c.determine(
    "dependency consequence",
    ("HKT can replace the bare numerical AX-LAMBDA only by an AX-HDA-BRIDGE: "
     "canonical spatial phase space + Lorentzian HDA/path independence + HKT "
     "regularity/time-reversal assumptions + the explicit bundle bridge"),
)


c.section("pre-registered kills and exit")
k1 = lam_ham != lam_programme
k2 = (spatial_restriction != spatial_ham
      or adm_numerator_gram != transported_numerator_gram
      or embedded_numerator_gram != transported_numerator_gram)
k3 = lam_vel == lam_ham
k4 = (dimension_numerator
      == {(1, 0, 0): Q(1), (0, 0, 0): Q(-3)})
k5 = (len(f1l_rows) == 1
      and "AX-LAMBDA" in f1l_rows[0]
      and foundation_lacks_hda_bridge
      and lam_programme == lam_ham
      and lam_programme != lam_vel)
c.kill("K1 coefficient mismatch", k1,
       f"lambda_Ham={lam_ham}, lambda_programme={lam_programme}")
c.kill("K2 restriction/bridge mismatch", k2,
       "exact restriction and bridge coefficient matrices were tested")
c.kill("K3 direct/inverse conflation", k3,
       f"I_3(-1/2)={lam_vel}; non-firing confirms the distinction")
c.kill("K4 dimension-generic match overclaim", k4,
       "FIRED against the overclaim: equality occurs only for d_s=3")
c.kill("K5 ontology-only selector/deletion overclaim", k5,
       "FIRED against deletion: the theorem's domain and bridge are extra inputs")

if c.failed or k1 or k2:
    exit_line = "EXIT CONVENTION MISMATCH"
else:
    exit_line = "EXIT HKT CONDITIONAL MATCH -- NO LEDGER REDUCTION"

raise SystemExit(c.report(exit_line=exit_line))
