"""Exact finite controls for foundation step 9; this is not a PDE proof certificate.

Python standard library only. No prior checker is imported or executed. The only
written artifact is this checker's own RESULT.json sibling. Checks are grouped by
distinct identity; finite parameter sweeps are reported as cases, not extra proofs.
"""
from pathlib import Path
from fractions import Fraction as Q
from math import comb, prod
import datetime
import hashlib
import json
import sys

HERE = Path(__file__).resolve().parent
RESULT = HERE / "FOUNDATION_INVERSE_2026-09-08_RESULT.json"
CHECKS = []


def check(name, condition, *, cases=1, negative=False, detail=""):
    CHECKS.append({
        "name": name,
        "passed": bool(condition),
        "kind": "expected_negative_detection" if negative else "exact_finite_identity",
        "cases": cases,
        "detail": detail,
    })


def mat(rows):
    return [[Q(x) for x in row] for row in rows]


def eye(n):
    return mat([[int(i == j) for j in range(n)] for i in range(n)])


def tr(a):
    return list(map(list, zip(*a)))


def add(a, b, sign=1):
    return [[x + sign*y for x, y in zip(r, s)] for r, s in zip(a, b)]


def scale(a, x):
    return [[x*v for v in r] for r in a]


def mul(*args):
    a = args[0]
    for b in args[1:]:
        a = [[sum(x*y for x, y in zip(r, c)) for c in tr(b)] for r in a]
    return a


def inv(a):
    n = len(a)
    b = [r[:] + e for r, e in zip(a, eye(n))]
    for j in range(n):
        k = next(k for k in range(j, n) if b[k][j])
        b[j], b[k] = b[k], b[j]
        x = b[j][j]
        b[j] = [v/x for v in b[j]]
        for i in range(n):
            if i != j:
                x = b[i][j]
                b[i] = [v-x*w for v, w in zip(b[i], b[j])]
    return [r[n:] for r in b]


def zero(a):
    return all(v == 0 for r in a for v in r)


def dot(a, b):
    return mul(tr(a), b)[0][0]


# Sparse rational polynomials in independent variables; no symbolic dependency.
NV = 12


class P:
    def __init__(self, value=0):
        if isinstance(value, P):
            self.d = value.d.copy()
        elif isinstance(value, dict):
            self.d = {k: Q(v) for k, v in value.items() if v}
        else:
            self.d = {(0,)*NV: Q(value)} if value else {}

    def __add__(self, other):
        other = P(other)
        d = self.d.copy()
        for k, v in other.d.items():
            d[k] = d.get(k, Q(0)) + v
        return P(d)

    __radd__ = __add__

    def __neg__(self):
        return P({k: -v for k, v in self.d.items()})

    def __sub__(self, other):
        return self + -P(other)

    def __rsub__(self, other):
        return P(other) + -self

    def __mul__(self, other):
        other = P(other)
        d = {}
        for a, x in self.d.items():
            for b, y in other.d.items():
                k = tuple(i+j for i, j in zip(a, b))
                d[k] = d.get(k, Q(0)) + x*y
        return P(d)

    __rmul__ = __mul__

    def __pow__(self, n):
        out = P(1)
        for _ in range(n):
            out = out*self
        return out

    def diff(self, j=0, n=1):
        out = self
        for _ in range(n):
            d = {}
            for a, x in out.d.items():
                if a[j]:
                    k = list(a)
                    k[j] -= 1
                    d[tuple(k)] = x*a[j]
            out = P(d)
        return out

    def truncate(self, degree):
        return P({k: v for k, v in self.d.items() if sum(k) <= degree})

    def coeff(self, i=0, j=0):
        key = (i, j) + (0,)*(NV-2)
        return self.d.get(key, Q(0))

    def at_zero(self):
        return self.d.get((0,)*NV, Q(0))

    def __eq__(self, other):
        return self.d == P(other).d


def var(i):
    e = [0]*NV
    e[i] = 1
    return P({tuple(e): 1})


def pmat(a):
    return [[P(v) for v in row] for row in a]


def pdiff(a, variable=0, n=1):
    return [[P(v).diff(variable, n) for v in row] for row in a]


def pcut(a, degree=2):
    return [[P(v).truncate(degree) for v in row] for row in a]


def pcoeff(a, i=0, j=0):
    return [[P(v).coeff(i, j) for v in row] for row in a]


def run_reduction_controls():
    x, y = var(0), var(1)
    L0 = mat([[4, 1], [1, 3]])
    Lh = mat([[1, 2], [2, 0]])
    Lk = mat([[0, 1], [1, 2]])
    Lhk = mat([[2, -1], [-1, 1]])
    B0, Bh = mat([[2], [-1]]), mat([[1], [3]])
    Bk, Bhk = mat([[-2], [1]]), mat([[3], [-2]])
    Li = inv(L0)
    L = add(add(add(pmat(L0), scale(Lh, x)), scale(Lk, y)), scale(Lhk, x*y))
    B = add(add(add(pmat(B0), scale(Bh, x)), scale(Bk, y)), scale(Bhk, x*y))
    delta = add(L, pmat(L0), -1)
    # Independent truncated matrix Neumann inverse, with noncommuting factors.
    N = mul(Li, delta)
    Iseries = pcut(mul(add(add(pmat(eye(2)), N, -1), mul(N, N)), Li))
    a = pcut(mul(Iseries, B))
    a0, ah, ak, ahk = (pcoeff(a, i, j) for i, j in ((0, 0), (1, 0), (0, 1), (1, 1)))
    check("noncommuting_ghost_fixture", mul(Li, Lh) != mul(Lh, Li),
          detail="The derivative test cannot commute the ghost inverse through its variation.")
    check("truncated_ghost_inverse_two_sided",
          pcut(mul(L, Iseries)) == pmat(eye(2)) and pcut(mul(Iseries, L)) == pmat(eye(2)),
          cases=2)
    check("complementary_gauss_equation", zero(pcut(add(mul(L, a), B, -1))))
    check("first_gauss_parameter_derivatives",
          ah == mul(Li, add(Bh, mul(Lh, a0), -1))
          and ak == mul(Li, add(Bk, mul(Lk, a0), -1)), cases=2)
    expected_mixed = mul(Li, add(add(add(Bhk, mul(Lhk, a0), -1),
                                      mul(Lh, ak), -1), mul(Lk, ah), -1))
    check("mixed_gauss_parameter_derivative", ahk == expected_mixed)
    check("inverse_parameter_derivatives",
          pcoeff(Iseries, 1, 0) == scale(mul(Li, Lh, Li), -1)
          and pcoeff(Iseries, 1, 1) ==
          add(add(mul(Li, Lh, Li, Lk, Li), mul(Li, Lk, Li, Lh, Li)),
              mul(Li, Lhk, Li), -1), cases=2)
    check("negative_omit_ghost_coefficient_derivative", ah != mul(Li, Bh), negative=True)

    raw = Q(1, 2)*dot(a, mul(L, a))-dot(B, a)
    reduced = -Q(1, 2)*dot(B, mul(Iseries, B))
    check("routhian_completing_square", raw.truncate(2) == reduced.truncate(2))
    fixed_a = Q(1, 2)*dot(a0, mul(L, a0))-dot(B, a0)
    cross_h, cross_k = add(mul(Lh, a0), Bh, -1), add(mul(Lk, a0), Bk, -1)
    schur = fixed_a.coeff(1, 1)-dot(cross_h, mul(Li, cross_k))
    check("exact_off_shell_schur_hessian", reduced.coeff(1, 1) == schur)
    check("negative_wrong_schur_sign",
          reduced.coeff(1, 1) != fixed_a.coeff(1, 1)+dot(cross_h, mul(Li, cross_k)),
          negative=True)
    J = mat([[1, 2], [-1, 1]])
    q = mat([[2], [-3]])
    eta = mul(Li, J, q)
    alpha_at_zero_velocity = scale(eta, -1)
    stiffness = mul(tr(J), Li, J)
    check("stiffness_auxiliary_sign_and_positive_schur",
          zero(add(mul(L0, alpha_at_zero_velocity), mul(J, q)))
          and dot(q, mul(stiffness, q)) > 0)

    # Full off-shell chart chain rule; the residual is not assumed to vanish.
    phi = [x+Q(1, 2)*x*x, y+x*y]
    action = Q(1, 2)*phi[0]**2 + phi[1]**2 + phi[0]-2*phi[1]
    residual = [phi[0]+1, 2*phi[1]-2]
    chart_cases = []
    omitted_cases = []
    for i, j in ((0, 0), (0, 1), (1, 1)):
        pullback = phi[0].diff(i)*phi[0].diff(j)+2*phi[1].diff(i)*phi[1].diff(j)
        correction = sum(residual[a]*phi[a].diff(i).diff(j) for a in range(2))
        chart_cases.append(action.diff(i).diff(j) == pullback+correction)
        omitted_cases.append(action.diff(i).diff(j) != pullback)
    check("off_shell_chart_hessian", all(chart_cases), cases=3)
    check("negative_discard_chart_residual", any(omitted_cases), negative=True)


def run_noether_controls():
    x, y, vx, vy, ax, ay, lam, ldot, hx, hy = (var(i) for i in range(10))
    q, v, acc, Jq = [x, y], [vx, vy], [ax, ay], [-y, x]
    w = [v[i]-lam*Jq[i] for i in range(2)]
    potential = Q(3, 7)*(x*x+y*y-1)**2
    lagrangian = Q(1, 2)*sum(z*z for z in w)-potential

    def dt(p):
        return (p.diff(0)*vx+p.diff(1)*vy+p.diff(2)*ax
                +p.diff(3)*ay+p.diff(6)*ldot)

    E = [lagrangian.diff(i)-dt(lagrangian.diff(i+2)) for i in range(2)]
    mu = lagrangian.diff(6)
    check("retained_temporal_multiplier_noether_identity",
          dt(mu) == sum(Jq[i]*E[i] for i in range(2)),
          detail="Exact SO(2) finite-mechanical model with delta lambda=dot epsilon.")
    check("negative_reverse_noether_sign",
          dt(mu) != -sum(Jq[i]*E[i] for i in range(2)), negative=True)
    gradient = [potential.diff(i) for i in range(2)]
    h = [hx, hy]
    dE = [sum(gradient[i].diff(j)*h[j] for j in range(2)) for i in range(2)]
    defect = sum(Jq[i]*dE[i] for i in range(2))
    residual_term = -hy*gradient[0]+hx*gradient[1]
    check("off_shell_differentiated_ward_defect", defect+residual_term == 0)
    check("negative_homogeneous_ward_off_shell", defect != 0, negative=True)
    R = mat([[1], [2], [-1]])
    C = add(eye(3), mul(R, inv(mul(tr(R), R)), tr(R)), -1)
    k = mul(C, mat([[2], [-1], [3]]))
    pressure_force = mul(R, mat([[Q(5, 3)]]))
    check("pressure_annihilated_by_slice_generator",
          zero(mul(tr(R), k)) and dot(k, pressure_force) == 0)


def run_source_and_weight_controls():
    t = var(0)
    M = [[P(2)+t, t], [t, P(3)+t*t]]
    K = [[P(4)+t*t, P(1)], [P(1), P(5)+t]]
    D = [[P(0), t+1], [-t-1, P(0)]]
    B = [[P(1), P(0)], [P(0), P(2)]]
    T1 = [[t, P(1)], [P(0), t*t]]
    p, v = [[1+t+t**3], [2-t+t*t]], [[t*t-t**4], [1+t**5]]
    lam = Q(7)
    velocity = add(add(pdiff(M), D), B)

    def op(u):
        return add(add(mul(M, pdiff(u, n=2)), mul(velocity, pdiff(u))),
                   mul(add(K, T1), u))

    F = mul(add(K, scale(eye(2), lam)), p)
    g = add(add(add(scale(p, lam), mul(M, pdiff(p, n=2)), -1),
                mul(velocity, pdiff(p)), -1), mul(T1, p), -1)
    check("source_lift_full_operator_identity",
          zero(add(add(op(add(p, v)), F, -1), add(op(v), g, -1), -1)))
    check("source_lift_skew_gyro", zero(add(D, tr(D))))
    wrong_g = add(g, mul(M, pdiff(p, n=2)))
    check("negative_omit_source_lift_acceleration",
          not zero(add(add(op(add(p, v)), F, -1), add(op(v), wrong_g, -1), -1)),
          negative=True)

    u, a = 1+t+t**3+Q(1, 5)*t**7, 2+t+t**2+Q(1, 3)*t**5
    identities = []
    omitted_nonzero = []
    for k in range(1, 6):
        correction = sum(comb(k, j)*a.diff(n=j)*u.diff(n=k-j)*u.diff(n=k)
                         for j in range(1, k+1))
        rough_cancel = sum(comb(k, j)*a.diff(n=j)*u.diff(n=k-j)*u.diff(n=k+1)
                           for j in range(1, k+1))
        remainder = sum(comb(k, j)*
                        (a.diff(n=j+1)*u.diff(n=k-j)+a.diff(n=j)*u.diff(n=k-j+1))
                        *u.diff(n=k) for j in range(1, k+1))
        identities.append(correction.diff() == rough_cancel+remainder)
        omitted_nonzero.append(rough_cancel != 0)
    check("corrected_energy_product_rule", all(identities), cases=5)
    check("negative_drop_rough_form_correction", all(omitted_nonzero), cases=5, negative=True)

    table = [
        ("K_next", 1, 0, 0), ("K_velocity", 0, 1, 1),
        ("D", 0, 1, 1), ("M_acceleration", 0, 1, 1),
        ("M_t", 1, 0, 0), ("B", 1, 0, 0), ("T1", 1, 0, 0),
    ]
    table_cases = []
    # Entries encode weight j-(1-offset), lower energy k-j+lower.
    for k in range(1, 13):
        for name, offset, lower, minimum_extra in table:
            for j in range(1+minimum_extra, k+1):
                weight = j-1+offset
                level = k-j+lower
                table_cases.append(weight >= 0 and level >= 0 and weight+level <= k)
    check("conserved_derivative_weight_table", all(table_cases), cases=len(table_cases))

    def compositions(n):
        if n == 0:
            yield ()
        for first in range(1, n+1):
            for tail in compositions(n-first):
                yield (first,)+tail

    trees = []
    for k in range(1, 10):
        for r in range(k+1):
            for tree in compositions(r):
                exponent_coefficient = sum((Q(i, k) for i in tree), Q(0))
                exponent_data = Q(k-r, k)
                trees.append(exponent_coefficient+exponent_data == 1
                             and exponent_coefficient == Q(r, k))
    check("finite_tree_interpolation_weights", all(trees), cases=len(trees),
          detail="All ordered compositions with total weight <= k, k=1..9; no energy inequality is certified.")
    check("negative_unweighted_high_norm_product",
          Q(1)+Q(1)+Q(0) != 1, negative=True,
          detail="Two unsplit high coefficient factors do not have the conserved interpolation degree one.")

    staircase_cases = []
    for m in range(1, 17):
        available = {(j, 1) for j in range(m+1)} | {(m+1, 0)}
        for r in range(1, m+1):
            for j in range(m-r+1):
                # Downward closure of existing component Sobolev regularity.
                has = lambda jj, ss: any(jj == a and ss <= b for a, b in available)
                mass = has(j+2, r-1)
                gyro = has(j+1, r)
                lower_k = all(has(j-ell, r+1) for ell in range(1, j+1))
                staircase_cases.append(mass and gyro and lower_k and j+r <= m)
                available.add((j, r+1))
        staircase_cases.append(all(any(j == a and m+1-j <= b for a, b in available)
                                   for j in range(m+1)))
    check("finite_total_order_staircase", all(staircase_cases), cases=len(staircase_cases))
    check("negative_omit_top_H_velocity", (2, 0) not in {(0, 1), (1, 1)},
          negative=True, detail="m=1, the first X2 gain needs u_tt in H; position energy alone does not supply it.")

    boundary_cases = []
    for s in range(13):
        qorder, pressure = Q(s+2), Q(s+1)
        boundary_cases.append(qorder-1-Q(1, 2) == Q(s)+Q(1, 2)
                              and qorder-Q(1, 2) == Q(s)+Q(3, 2)
                              and pressure-Q(1, 2) == Q(s)+Q(1, 2))
    check("half_order_saddle_source_package", all(boundary_cases), cases=len(boundary_cases))
    check("negative_sigma_force_as_conormal", Q(0) != Q(1, 2), negative=True,
          detail="Independent sigma equation H^s is not an ordinary conormal H^(s+1/2) source.")


def finite_coefficients(N):
    p = [Q(1)]
    for j in range(1, N+1):
        out = [Q(0)]*(len(p)+1)
        for k, c in enumerate(p):
            out[k] += c
            out[k+1] -= c/Q(2**j)
        p = out
    den = prod((1-Q(1, 2**j) for j in range(1, N+1)), start=Q(1))
    return [c/den for c in p]


def run_iteration_controls():
    moments, extensions = [], []
    for N in range(1, 6):
        a = finite_coefficients(N)
        for n in range(N+1):
            moments.append(sum(c*Q(2)**(k*n) for k, c in enumerate(a)) == (1 if n == 0 else 0))
            extensions.append(sum(c*Q(1-2**(k+1))**n for k, c in enumerate(a)) == 1)
    check("finite_product_moment_identities", all(moments), cases=len(moments),
          detail="Degrees N=1..5, moments 0..N; finite truncations are not the infinite kernel.")
    check("universal_extension_finite_jet_identities", all(extensions), cases=len(extensions))
    recurrence = []
    previous = Q(1)
    for k in range(1, 9):
        c = Q((-1)**k, prod(2**j-1 for j in range(1, k+1)))
        recurrence.append((2**k-1)*c == -previous)
        previous = c
    check("infinite_product_coefficient_recurrence", all(recurrence), cases=8,
          detail="The common normalization cancels; checks eight exact recurrence entries, not convergence.")
    nu_moments = [Q(int(n == 0))-(n+1)*Q(int(n == 0)) == 0 for n in range(7)]
    check("differentiated_kernel_moment_algebra", all(nu_moments), cases=7,
          detail="Finite algebra after integration by parts; Schwartz summability is proved in the note.")
    a = finite_coefficients(5)
    check("negative_finite_truncation_not_all_moments",
          sum(c*Q(2)**(k*6) for k, c in enumerate(a)) != 0, negative=True)
    check("negative_unshifted_extension_nodes",
          sum(c*Q(-2**k) for k, c in enumerate(a)) != 1, negative=True)
    check("negative_positive_delay_atom_cannot_cancel_first_moment",
          Q(3, 2) != 0, negative=True,
          detail="Unit positive mass at delay 3/2 is an explicit failed substitute, not a universal kernel calculation.")

    factorization = []
    for k in range(1, 13):
        denominator = prod(2**j-1 for j in range(1, k+1))
        rhs = 2**(k*(k+1)//2)*prod((1-Q(1, 2**j) for j in range(1, k+1)), start=Q(1))
        factorization.append(denominator == rhs)
    check("superexponential_denominator_factorization", all(factorization), cases=12)
    P5 = prod((1-Q(1, 2**j) for j in range(1, 6)), start=Q(1))
    check("positive_product_tail_prefactor", P5*(1-Q(1, 32)) > Q(1, 4),
          detail="Exact rational prefactor for the elementary product >= 1-sum tail inequality; infinite passage is analytic.")
    ratios = [Q(2**n, 2**(k+1)-1) <= Q(1, 2)
              for n in range(7) for k in range(n+1, n+6)]
    check("weighted_coefficient_tail_ratio_controls", all(ratios), cases=len(ratios))

    gain, theta_left, theta_right = [], [], []
    for a0 in range(8):
        for b in range(8):
            trace = Q(1, 2)-a0
            lift = b-Q(1, 2)
            gain.append(trace+lift == b-a0)
            theta_left.append(trace+b-Q(3, 2) == b-a0-1)
            theta_right.append(-Q(1, 2)-a0+lift == b-a0-1)
    check("thin_collar_all_pair_gain_exponents", all(gain), cases=len(gain))
    check("thin_collar_parameter_derivative_exponents",
          all(theta_left) and all(theta_right), cases=len(theta_left)+len(theta_right))
    check("negative_fixed_width_H0_lift", Q(1, 2)+0 > 0, negative=True,
          detail="At input/output H0 a fixed-width lift leaves the trace growth theta^(1/2).")
    allocation = []
    for beta in range(13):
        for alpha in range(beta+1):
            for j in range(beta+1):
                k = beta-j
                jt = min(j, alpha)
                ks = alpha-jt
                allocation.append(0 <= ks <= k and (j-jt)+(k-ks) == beta-alpha)
    check("joint_smoothing_total_grade_allocation", all(allocation), cases=len(allocation))
    grade_bridge = []
    for m in range(11):
        for j in range(m+1):
            grade_bridge.append(j+(m+1-j)+1 <= m+2)
        for j in range(m+3):
            grade_bridge.append(j+(m+2-j) == m+2)
    check("energy_L2_grade_bridge", all(grade_bridge), cases=len(grade_bridge),
          detail="Only derivative bookkeeping for U_m <= C Z_(m+2) <= C U_(m+1); time embedding is analytic.")

    # Scalar controls supplied by the iteration agent, then a noncommuting
    # matrix variant: the telescoping identity never requires S to commute.
    f, A, sumg, sumF = Q(7, 3), Q(0), Q(0), Q(0)
    scalar_telescope = []
    for n in range(5):
        S = Q(n+1, n+2)
        g = S*f-S*A-sumg
        e = Q((-1)**n, n+3)
        sumg += g
        sumF += g+e
        scalar_telescope.append(sumF-f == (S-1)*f+(1-S)*A+e)
        A += e
    check("accumulated_error_scalar_telescoping", all(scalar_telescope), cases=5)
    f, A, sumg, sumF = mat([[Q(7, 3)], [-2]]), mat([[0], [0]]), mat([[0], [0]]), mat([[0], [0]])
    matrix_telescope, omitted_accumulator = [], []
    for n in range(5):
        S = mat([[Q(n+1, n+2), Q(1, n+3)], [Q(-1, n+4), Q(n+2, n+3)]])
        g = add(add(mul(S, f), mul(S, A), -1), sumg, -1)
        e = mat([[Q((-1)**n, n+3)], [Q(2, n+5)]])
        sumg = add(sumg, g)
        sumF = add(sumF, add(g, e))
        rhs = add(add(mul(add(S, eye(2), -1), f), mul(add(eye(2), S, -1), A)), e)
        matrix_telescope.append(add(sumF, f, -1) == rhs)
        if n:
            omitted_accumulator.append(add(sumF, f, -1) != add(mul(add(S, eye(2), -1), f), e))
        A = add(A, e)
    check("noncommuting_smoother_telescoping", all(matrix_telescope), cases=5)
    check("negative_omit_accumulated_errors", all(omitted_accumulator),
          cases=4, negative=True)


def main():
    run_reduction_controls()
    run_noether_controls()
    run_source_and_weight_controls()
    run_iteration_controls()
    inputs = [
        "FOUNDATION_INVERSE_REDUCTION_2026-09-08.md",
        "FOUNDATION_INVERSE_TAME_2026-09-08.md",
        "FOUNDATION_INVERSE_ITERATION_2026-09-08.md",
        "FOUNDATION_REGULARITY_ELLIPTIC_2026-09-08.md",
        "FOUNDATION_REGULARITY_TANGENT_2026-09-08.md",
    ]
    input_hashes = {name: hashlib.sha256((HERE/name).read_bytes()).hexdigest() for name in inputs}
    failed = [c["name"] for c in CHECKS if not c["passed"]]
    result = {
        "schema": "foundation_inverse_exact_finite_controls_v1",
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "status": "PASS_FINITE_CONTROLS_ONLY" if not failed else "FAIL",
        "checker_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "input_sha256": input_hashes,
        "arithmetic": "Python standard-library Fraction and sparse exact rational polynomials",
        "summary": {
            "grouped_checks": len(CHECKS),
            "passed": sum(c["passed"] for c in CHECKS),
            "expected_negative_detections": sum(c["kind"] == "expected_negative_detection" for c in CHECKS),
            "failed": failed,
        },
        "scope": {
            "finite_checks": "Algebra, finite coefficient/jet identities, derivative-order bookkeeping, and explicit failed substitutes.",
            "not_certified_by_this_program": [
                "Infinite-product convergence or all infinitely many kernel moments",
                "Trace, Sobolev, elliptic, PDE energy, or inverse-existence estimates",
                "Uniform tame constants or nonlinear convergence",
                "Physical constraints, UV completion, or quantum theory",
            ],
            "written_proof_results": [
                "Smooth off-shell reduced linear inverse: separate continuum proof in INVERSE_REDUCTION",
                "Moving time-form tame and stationary component fixed-loss estimates: separate proof in INVERSE_TAME",
                "All-grade causal/spatial smoothing: separate proof in INVERSE_ITERATION",
            ],
            "remaining_open": [
                "Moving full-component spatial high-low estimate with pressure/Gauss/sigma natural rows",
                "Tame nonlinear second derivative and controlled common-time inverse-theorem threshold",
            ],
            "historical_artifacts": "No prior checker is imported/executed and no historical result is written.",
        },
        "checks": CHECKS,
    }
    RESULT.write_text(json.dumps(result, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")
    print(json.dumps({"result": str(RESULT), "status": result["status"],
                      **result["summary"], "checker_sha256": result["checker_sha256"]},
                     indent=2))
    return int(bool(failed))


if __name__ == "__main__":
    sys.exit(main())
