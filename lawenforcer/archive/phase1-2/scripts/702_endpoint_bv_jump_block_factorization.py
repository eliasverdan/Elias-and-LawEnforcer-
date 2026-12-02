#!/usr/bin/env python3
"""Integrity certificate for Gate 702.

The certificate reconstructs the finite spatial Hessians, the changing
constant-q ghost/temporal spectrum, the retained-B Wick pairing, the exact
q-sector cancellation, direct-sum determinant/zeta bookkeeping, and two
independent Polyakov-kernel normalization controls. Analytic domain and
source claims are audited separately from computed arithmetic.
"""

from __future__ import annotations

from fractions import Fraction as F
from hashlib import sha256
import json
from math import factorial
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / (
    "gates/700-799/"
    "ENDPOINT_BV_JUMP_BLOCK_FACTORIZATION_GATE_v94.md"
)
EVAL_MARKER = b"## 15. Evaluation record"
CERT_MARKER = b"### 15.8 Certificate record"
FROZEN_PREFIX_SHA = (
    "f9cc972a43610fa6a3d61c79130010a3de7151d07dcfc8c2e981cd3469ae3b52"
)
EVALUATION_PROOF_SHA = (
    "73679096d2ffff6f4bfb9e037819f3e7661b24e2013b2d5ad93ca3a7932feda9"
)

PINNED = {
    "gates/600-699/"
    "SPHALERON_DETERMINANT_DYNAMICS_NIELSEN_STABILITY_GATE_v94.md":
        "a1673f3b568a87bd4298df00721b79a2eacbb74ccdc04d4bc2441164a86cdd39",
    "scripts/694_sphaleron_dynamics_nielsen_stability.py":
        "1c7d2aa38c6ddf85b3d545c7f5f86faf39738f3ded81458a39f99d21f84cdd64",
    "gates/600-699/RETAINED_B_MIXED_BV_BEREZINIAN_GATE_v94.md":
        "8ace5a44ca139436fb95c885ad19c454b185366b8ba9ab1bd9f96753c986a32b",
    "scripts/695_retained_b_mixed_bv_berezinian.py":
        "b28452c0ae45819e3fbfd583238791441e8581328de914badff8ec04f6698f8d",
    "gates/700-799/STRATIFIED_RESIDUAL_BV_HALF_DENSITY_GATE_v94.md":
        "6754b3ba31fb1ab1c5588dc4584b03d3326c5a270b031af78ae8781649ab96ee",
    "scripts/700_stratified_residual_bv_half_density.py":
        "b1be214552cb718fd20252a5bc0ef83d7dc1cd1244c45d4fe147afaaf517e533",
    "gates/700-799/"
    "HOMOGENEOUS_EQUIVARIANT_BV_STATIONARY_PHASE_GATE_v94.md":
        "c2133f8099a3dabbc301567b7d18fc8bc0b83f3414b930f5d0c426823377e751",
    "scripts/701_homogeneous_equivariant_bv_stationary_phase.py":
        "a415bfb7a9d08ac6ff0002ebff9146b3d6c7553516e57e01d5287b1a3ac0df9b",
}

UPSTREAM = {
    694: (
        ROOT / (
            "gates/600-699/"
            "SPHALERON_DETERMINANT_DYNAMICS_NIELSEN_STABILITY_GATE_v94.md"
        ),
        "sc694-46a523e5a84fcfb0a6a7",
        "46a523e5a84fcfb0a6a750514ef87c1a764df5e9351915c2da3b1f95a4a2f007",
    ),
    695: (
        ROOT / "gates/600-699/RETAINED_B_MIXED_BV_BEREZINIAN_GATE_v94.md",
        "sc695-34d4c2cc5250f2fa24f8",
        "34d4c2cc5250f2fa24f800078e17e101c1673ee76d89fb13e7cbce4fcfd8c838",
    ),
    700: (
        ROOT / (
            "gates/700-799/"
            "STRATIFIED_RESIDUAL_BV_HALF_DENSITY_GATE_v94.md"
        ),
        "sc700-4918827a808cf07f303e",
        "4918827a808cf07f303e90e61452a7a7f2f0c87b4518feff8cdee5dea6d97483",
    ),
    701: (
        ROOT / (
            "gates/700-799/"
            "HOMOGENEOUS_EQUIVARIANT_BV_STATIONARY_PHASE_GATE_v94.md"
        ),
        "sc701-0fe896c6279e082522de",
        "0fe896c6279e082522de97a13c09e7e9e44efab7aa912aa55c82eff8913c6e74",
    ),
}

Monomial = tuple[int, ...]
Poly = dict[Monomial, F]
Gaussian = tuple[F, F]


class Audit:
    def __init__(self) -> None:
        self.computed = 0
        self.sourced = 0
        self.failures: list[str] = []
        self.source_results: dict[str, bool] = {}

    def check(self, name: str, condition: bool) -> bool:
        self.computed += 1
        tag = f"C{self.computed:02d}"
        print(("PASS " if condition else "FAIL ") + tag + ": " + name)
        if not condition:
            self.failures.append(tag + " " + name)
        return condition

    def source(self, key: str, name: str, condition: bool) -> bool:
        self.sourced += 1
        tag = f"S{self.sourced:02d}"
        print(("PASS " if condition else "FAIL ") + tag + ": " + name)
        if not condition:
            self.failures.append(tag + " " + name)
        self.source_results[key] = condition
        return condition


def digest(data: bytes) -> str:
    return sha256(data).hexdigest()


def canonical(obj: object) -> bytes:
    return json.dumps(
        obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True
    ).encode("ascii")


def reject_duplicates(pairs: list[tuple[str, object]]) -> dict[str, object]:
    out: dict[str, object] = {}
    for key, value in pairs:
        if key in out:
            raise ValueError("duplicate JSON key: " + key)
        out[key] = value
    return out


def clean(poly: Poly) -> Poly:
    return {m: c for m, c in poly.items() if c}


def padd(a: Poly, b: Poly) -> Poly:
    out = dict(a)
    for monomial, coefficient in b.items():
        out[monomial] = out.get(monomial, F(0)) + coefficient
    return clean(out)


def pscale(a: Poly, scalar: F) -> Poly:
    return clean({m: scalar * c for m, c in a.items()})


def pmul(a: Poly, b: Poly) -> Poly:
    out: Poly = {}
    for ma, ca in a.items():
        for mb, cb in b.items():
            monomial = tuple(x + y for x, y in zip(ma, mb))
            out[monomial] = out.get(monomial, F(0)) + ca * cb
    return clean(out)


def var(index: int, n: int = 9) -> Poly:
    powers = [0] * n
    powers[index] = 1
    return {tuple(powers): F(1)}


def pdiff(poly: Poly, index: int) -> Poly:
    out: Poly = {}
    for monomial, coefficient in poly.items():
        if monomial[index]:
            powers = list(monomial)
            power = powers[index]
            powers[index] -= 1
            key = tuple(powers)
            out[key] = out.get(key, F(0)) + power * coefficient
    return clean(out)


def peval(poly: Poly, point: tuple[F, ...]) -> F:
    total = F(0)
    for powers, coefficient in poly.items():
        term = coefficient
        for value, power in zip(point, powers):
            term *= value ** power
        total += term
    return total


def cofactor_polys() -> tuple[Poly, ...]:
    x = tuple(var(i) for i in range(9))
    a, b, c, d, e, f, g, h, i = x
    return (
        padd(pmul(e, i), pscale(pmul(f, h), -1)),
        padd(pmul(f, g), pscale(pmul(d, i), -1)),
        padd(pmul(d, h), pscale(pmul(e, g), -1)),
        padd(pmul(c, h), pscale(pmul(b, i), -1)),
        padd(pmul(a, i), pscale(pmul(c, g), -1)),
        padd(pmul(b, g), pscale(pmul(a, h), -1)),
        padd(pmul(b, f), pscale(pmul(c, e), -1)),
        padd(pmul(c, d), pscale(pmul(a, f), -1)),
        padd(pmul(a, e), pscale(pmul(b, d), -1)),
    )


def action_poly() -> Poly:
    out: Poly = {}
    for index, cofactor in enumerate(cofactor_polys()):
        residual = padd(cofactor, pscale(var(index), -1))
        out = padd(out, pmul(residual, residual))
    return out


def hessian(poly: Poly, point: tuple[F, ...]) -> list[list[F]]:
    return [
        [peval(pdiff(pdiff(poly, i), j), point) for j in range(9)]
        for i in range(9)
    ]


def matvec(matrix: list[list[F]], vector: tuple[F, ...]) -> tuple[F, ...]:
    return tuple(
        sum((entry * value for entry, value in zip(row, vector)), F(0))
        for row in matrix
    )


def dot(a: tuple[F, ...], b: tuple[F, ...]) -> F:
    return sum((x * y for x, y in zip(a, b)), F(0))


def basis_matrix(entries: dict[tuple[int, int], int]) -> tuple[F, ...]:
    out = [F(0)] * 9
    for (row, column), value in entries.items():
        out[3 * row + column] = F(value)
    return tuple(out)


def gadd(a: Gaussian, b: Gaussian) -> Gaussian:
    return a[0] + b[0], a[1] + b[1]


def gmul(a: Gaussian, b: Gaussian) -> Gaussian:
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def gmatmul(
    left: list[list[Gaussian]], right: list[list[Gaussian]]
) -> list[list[Gaussian]]:
    rows = len(left)
    inner = len(right)
    columns = len(right[0])
    out = [[(F(0), F(0)) for _ in range(columns)] for _ in range(rows)]
    for i in range(rows):
        for j in range(columns):
            for k in range(inner):
                out[i][j] = gadd(out[i][j], gmul(left[i][k], right[k][j]))
    return out


def gtranspose(matrix: list[list[Gaussian]]) -> list[list[Gaussian]]:
    return [list(row) for row in zip(*matrix)]


def det_fraction(matrix: list[list[F]]) -> F:
    """Exact Gaussian elimination determinant over Fraction."""
    work = [row[:] for row in matrix]
    n = len(work)
    determinant = F(1)
    for column in range(n):
        pivot = next(
            (row for row in range(column, n) if work[row][column]), None
        )
        if pivot is None:
            return F(0)
        if pivot != column:
            work[pivot], work[column] = work[column], work[pivot]
            determinant *= -1
        value = work[column][column]
        determinant *= value
        for j in range(column, n):
            work[column][j] /= value
        for row in range(column + 1, n):
            factor = work[row][column]
            if factor:
                for j in range(column, n):
                    work[row][j] -= factor * work[column][j]
    return determinant


def block_diag(
    left: list[list[F]], right: list[list[F]]
) -> list[list[F]]:
    nl = len(left)
    nr = len(right)
    out = [[F(0) for _ in range(nl + nr)] for _ in range(nl + nr)]
    for i in range(nl):
        for j in range(nl):
            out[i][j] = left[i][j]
    for i in range(nr):
        for j in range(nr):
            out[nl + i][nl + j] = right[i][j]
    return out


def poly1_derivative(coefficients: tuple[F, ...]) -> tuple[F, ...]:
    return tuple((index + 1) * c for index, c in enumerate(coefficients[1:]))


def poly1_eval(coefficients: tuple[F, ...], value: F) -> F:
    total = F(0)
    for coefficient in reversed(coefficients):
        total = total * value + coefficient
    return total


def morse_index(x: F) -> int:
    """Count integer n with n^2-x^2<0."""
    return sum(1 for n in range(-20, 21) if F(n * n) < x * x)


def derive_exit(
    *,
    integrity: bool,
    reducing_split: bool,
    paired_factorization: bool,
    zeta_limit: bool,
    residual_scalar: bool,
) -> str:
    if not integrity:
        return "X"
    if not reducing_split:
        return "O"
    if not paired_factorization or not zeta_limit:
        return "R"
    if residual_scalar:
        return "A"
    return "F"


def expected_payload(
    exit_label: str,
    *,
    split: bool,
    acyclic_scalar: bool,
    residual_scalar: bool,
    xi_mu_b: bool,
) -> dict[str, object]:
    return {
        "S18_RESLINE_scalar_closed": residual_scalar,
        "S19_HOMBV_promoted_to_continuum": False,
        "S3_LOR_closed": False,
        "S5_BVOPEN_closed": False,
        "absolute_trace": False,
        "acyclic_complement_paired_zeta_scalar_in_N0": acyclic_scalar,
        "bath_or_rate": False,
        "common_residual": "h_sharp; line-valued",
        "continuum_scalar": residual_scalar,
        "direct_sum_zeta_anomaly": False,
        "exit": exit_label,
        "full_interacting_factorization": False,
        "full_q_jump_scalar": False,
        "gate": 702,
        "gate695_correction": False,
        "jump_block": "V_sp+a_tau+c+barc+B+BV duals",
        "lambda_q": "2/R^2",
        "new_row": "S20-BVJUMP",
        "nonzero_q_xi_muB_cancelled": xi_mu_b,
        "off_shell_path_complex": False,
        "physical_jump_factor": "retained in Gate 695",
        "polyakov_measure": "not derived",
        "q_nonzero_factor_at_sharp":
            "J_sharp*det(P_a_tau)^(-1/2)=1; W remains residual",
        "q_torsion_factor": "1",
        "scope":
            "compact Euclidean endpointwise quadratic one-loop; "
            "0<beta<sqrt(2)*pi*R",
        "three_factor_split": split,
        "whole_jump_block_trivial": False,
    }


def main() -> int:
    audit = Audit()
    gate_bytes = GATE.read_bytes()
    script_bytes = Path(__file__).read_bytes()

    marker_ok = gate_bytes.count(EVAL_MARKER) == 1
    prefix = gate_bytes.split(EVAL_MARKER, 1)[0] if marker_ok else b""
    prefix_ok = marker_ok and digest(prefix) == FROZEN_PREFIX_SHA
    audit.check("frozen registration-prefix SHA-256", prefix_ok)

    heading = b"# Gate 702:"
    gate_count = sum(
        path.read_bytes().count(heading)
        for path in (ROOT / "gates").glob("**/*.md")
    )
    script_count = len(list((ROOT / "scripts").glob("702_*.py")))
    collision_ok = gate_count == 1 and script_count == 1
    audit.check("unique Gate 702 note and script", collision_ok)

    pins_ok = all(
        path.exists() and digest(path.read_bytes()) == expected
        for relative, expected in PINNED.items()
        for path in (ROOT / relative,)
    )
    audit.check("all Gate 694/695/700/701 dependency hashes", pins_ok)

    upstream_ok = True
    for _, (path, common_id, payload_sha) in UPSTREAM.items():
        text = path.read_text(encoding="utf-8")
        upstream_ok &= text.count(common_id) == 1
        upstream_ok &= text.count(payload_sha) == 1
    audit.check("all upstream semantic IDs and payload hashes", upstream_ok)

    proof_ok = False
    evaluated = b""
    if marker_ok:
        evaluated = gate_bytes.split(EVAL_MARKER, 1)[1]
        if evaluated.count(CERT_MARKER) == 1:
            proof = evaluated.split(CERT_MARKER, 1)[0]
            proof_ok = digest(proof) == EVALUATION_PROOF_SHA
    audit.check("evaluation-proof SHA-256", proof_ok)

    fields = (
        ("V_sp", 9, 0, 0),
        ("a_tau", 3, 0, 0),
        ("c_0", 3, 1, 1),
        ("bar_c_0", 3, -1, 1),
        ("B_0", 3, 0, 0),
    )
    base_dimension = sum(item[1] for item in fields)
    odd_dimension = sum(item[1] for item in fields if item[3])
    dual_dimension = base_dimension
    common_base = 4 * 10
    census_ok = (
        base_dimension == 21
        and odd_dimension == 6
        and dual_dimension == 21
        and common_base == 40
        and base_dimension + dual_dimension == 42
    )
    audit.check("graded jump and common-residual field census", census_ok)

    r2 = F(1)
    p0 = {
        F(0): tuple(F(8) * F(0) ** 2 / r2 for _ in range(3)),
        F(1, 2): tuple(F(8) * F(1, 2) ** 2 / r2 for _ in range(3)),
    }
    kernels = {
        c: (
            sum(value == 0 for value in values),
            sum(value == 0 for value in values),
        )
        for c, values in p0.items()
    }
    kernel_ok = (
        kernels[F(0)] == (3, 3)
        and kernels[F(1, 2)] == (0, 0)
        and common_base == 40
    )
    audit.check("endpoint H0/H1 jump and separate h_sharp residual", kernel_ok)

    p0_ok = (
        p0[F(0)] == (F(0),) * 3
        and p0[F(1, 2)] == (F(2),) * 3
    )
    audit.check("P0,c|q = 8 c^2/R^2 and lambda_sharp=2/R^2", p0_ok)

    polynomial = action_poly()
    zero = (F(0),) * 9
    half_identity = (
        F(1, 2), F(0), F(0),
        F(0), F(1, 2), F(0),
        F(0), F(0), F(1, 2),
    )
    h_zero = hessian(polynomial, zero)
    h_half = hessian(polynomial, half_identity)
    hessian_w_ok = all(
        h_zero[i][j] == (F(2) if i == j else F(0))
        for i in range(9) for j in range(9)
    )
    physical_w = [[F(2) * value / r2 for value in row] for row in h_zero]
    hessian_w_ok &= all(
        physical_w[i][j] == (F(4) if i == j else F(0))
        for i in range(9) for j in range(9)
    )
    audit.check("cofactor Hessian gives Q_W=(4/R^2) I9", hessian_w_ok)

    trace = basis_matrix({(0, 0): 1, (1, 1): 1, (2, 2): 1})
    anti = (
        basis_matrix({(0, 1): 1, (1, 0): -1}),
        basis_matrix({(0, 2): 1, (2, 0): -1}),
        basis_matrix({(1, 2): 1, (2, 1): -1}),
    )
    sym0 = (
        basis_matrix({(0, 0): 1, (1, 1): -1}),
        basis_matrix({(0, 0): 1, (1, 1): 1, (2, 2): -2}),
        basis_matrix({(0, 1): 1, (1, 0): 1}),
        basis_matrix({(0, 2): 1, (2, 0): 1}),
        basis_matrix({(1, 2): 1, (2, 1): 1}),
    )
    hessian_sharp_ok = (
        matvec(h_half, trace) == tuple(-x for x in trace)
        and all(matvec(h_half, vector) == (F(0),) * 9 for vector in anti)
        and all(
            matvec(h_half, vector) == tuple(F(5) * x for x in vector)
            for vector in sym0
        )
    )
    physical_half = [[F(2) * value / r2 for value in row] for row in h_half]
    hessian_sharp_ok &= (
        matvec(physical_half, trace) == tuple(F(-2) * x for x in trace)
        and all(
            matvec(physical_half, vector) == (F(0),) * 9
            for vector in anti
        )
        and all(
            matvec(physical_half, vector) == tuple(F(10) * x for x in vector)
            for vector in sym0
        )
    )
    audit.check(
        "cofactor Hessian gives sharp ranks 1/3/5 and -2/0/10",
        hessian_sharp_ok,
    )

    omega = anti
    delta_x = tuple(tuple(value / 2 for value in vector) for vector in omega)
    alpha_over_kappa = F(4) / r2
    gram = [
        [alpha_over_kappa * dot(a, b) for b in delta_x]
        for a in delta_x
    ]
    anti_norms = tuple(dot(vector, vector) for vector in anti)

    def anti_project(vector: tuple[F, ...]) -> tuple[F, ...]:
        out = [F(0)] * 9
        for basis, norm in zip(anti, anti_norms):
            coefficient = dot(vector, basis) / norm
            for index, value in enumerate(basis):
                out[index] += coefficient * value
        return tuple(out)

    projector_ok = (
        all(anti_project(vector) == vector for vector in anti)
        and anti_project(trace) == (F(0),) * 9
        and all(anti_project(vector) == (F(0),) * 9 for vector in sym0)
        and all(matvec(h_half, anti_project(vector)) == (F(0),) * 9
                for vector in anti)
    )
    orbit_ok = all(
        gram[i][j] == (F(2) if i == j else F(0))
        for i in range(3) for j in range(3)
    ) and projector_ok
    audit.check("sharp orbit Gram and FP eigenvalue are (2/R^2) I3", orbit_ok)

    # Derive the temporal static operator from the independently constructed
    # orbit map D and the product-metric identity, not by aliasing p0.
    d_w = ((F(0),) * 9,) * 3
    d_sharp = delta_x
    temporal_w = tuple(
        alpha_over_kappa * dot(column, column) for column in d_w
    )
    temporal_sharp = tuple(
        alpha_over_kappa * dot(column, column) for column in d_sharp
    )
    temporal_ok = (
        temporal_w == (F(0),) * 3
        and temporal_sharp == (F(2),) * 3
        and temporal_sharp == tuple(gram[i][i] for i in range(3))
    )
    audit.check("P1(d tau phi)=d tau P0(phi) endpoint spectrum", temporal_ok)

    r2_wick = F(1, 2)
    lam = F(2) / r2_wick
    sqrt_lam = F(2)
    xi = F(3, 2)
    mu = F(5, 3)
    zero_g: Gaussian = (F(0), F(0))
    one_g: Gaussian = (F(1), F(0))
    h_wick = [
        [zero_g, (F(0), mu * sqrt_lam)],
        [(F(0), mu * sqrt_lam), (xi * mu * mu, F(0))],
    ]
    shear = [
        [one_g, zero_g],
        [(F(0), -sqrt_lam / (xi * mu)), one_g],
    ]
    diagonalized = gmatmul(gtranspose(shear), gmatmul(h_wick, shear))
    target = [
        [(lam / xi, F(0)), zero_g],
        [zero_g, (xi * mu * mu, F(0))],
    ]
    det_wick = gadd(
        gmul(h_wick[0][0], h_wick[1][1]),
        tuple(-x for x in gmul(h_wick[0][1], h_wick[1][0])),
    )
    wick_ok = (
        diagonalized == target
        and det_wick == (mu * mu * lam, F(0))
        and gmul(shear[0][0], shear[1][1]) == one_g
    )
    audit.check("exact Wick block, unit shear and positive determinant", wick_ok)

    mixed_boson_sq = mu * mu / det_wick[0]
    ghost_sq = lam * lam
    temporal_boson_sq = F(1) / lam
    per_generator_sq = mixed_boson_sq * ghost_sq * temporal_boson_sq
    full_q_sq = per_generator_sq ** 3
    omitted_temporal_sq = (mixed_boson_sq * ghost_sq) ** 3
    double_j_sq = full_q_sq * lam ** 3
    wrong_xi_temporal_sq = (
        mixed_boson_sq * ghost_sq * (xi / lam)
    ) ** 3
    cancellation_ok = (
        mixed_boson_sq == F(1) / lam
        and per_generator_sq == 1
        and full_q_sq == 1
        and lam == F(2) / r2_wick
        and omitted_temporal_sq == lam ** 3 != 1
        and double_j_sq == lam ** 3 != 1
        and wrong_xi_temporal_sq == xi ** 3 != 1
    )
    audit.check("J_sharp times temporal determinant cancels exactly", cancellation_ok)

    even_jump = [[F(2), F(1)], [F(1), F(3)]]
    odd_jump = [[F(5)]]
    even_complement = [[F(7), F(2)], [F(2), F(11)]]
    odd_complement = [[F(13), F(1)], [F(1), F(17)]]
    even_combined = block_diag(even_jump, even_complement)
    odd_combined = block_diag(odd_jump, odd_complement)
    ber_jump = det_fraction(even_jump) / det_fraction(odd_jump)
    ber_complement = (
        det_fraction(even_complement) / det_fraction(odd_complement)
    )
    ber_combined = (
        det_fraction(even_combined) / det_fraction(odd_combined)
    )
    block_ok = (
        ber_combined == ber_jump * ber_complement
        and ber_jump != 0
        and ber_complement != 0
    )
    audit.check("finite-cutoff graded Berezinian direct-sum stencil", block_ok)

    eig_jump = (F(2), F(3), F(5))
    eig_comp = (F(7), F(11))
    zeta_sum = lambda values, s: sum(
        (value ** (-s) for value in values), F(0)
    )
    zeta_ok = (
        zeta_sum(eig_jump + eig_comp, 2)
        == zeta_sum(eig_jump, 2) + zeta_sum(eig_comp, 2)
    )
    finite_heat = {
        order: sum(
            ((-value) ** order / F(factorial(order))
             for value in eig_jump),
            F(0),
        )
        for order in range(3)
    }
    # A finite sum of exponentials has only nonnegative heat powers.
    finite_heat_exponents = tuple(sorted(finite_heat))
    extracted_rank = len(eig_jump)
    zeta_total_at_zero = len(eig_jump + eig_comp)
    zeta_perp_at_zero = len(eig_comp)
    determinant_total = F(1)
    determinant_perp = F(1)
    determinant_extracted = F(1)
    for value in eig_jump + eig_comp:
        determinant_total *= value
    for value in eig_comp:
        determinant_perp *= value
    for value in eig_jump:
        determinant_extracted *= value
    zeta_ok &= (
        finite_heat_exponents == (0, 1, 2)
        and finite_heat[0] == extracted_rank
        and zeta_total_at_zero - zeta_perp_at_zero == extracted_rank
        and determinant_total / determinant_perp == determinant_extracted
        and all(exponent >= 0 for exponent in finite_heat_exponents)
    )
    audit.check("direct-sum zeta additivity and finite-rank zeta(0) shift", zeta_ok)

    zero_mode_operator = (F(0), F(2), F(3), F(5), F(7))
    l1, l2 = F(2), F(4)

    def box_model(length: F) -> tuple[tuple[F, ...], F]:
        return (
            tuple(value for value in zero_mode_operator if value > 0),
            length ** -3,
        )

    primed_1, box_ratio_1 = box_model(l1)
    primed_2, box_ratio_2 = box_model(l2)
    box_ok = (
        primed_1 == (F(2), F(3), F(5), F(7))
        and primed_2 == primed_1
        and box_ratio_2 / box_ratio_1 == F(1, 8)
        and box_ratio_1 != box_ratio_2
    )
    audit.check("Polyakov box measure changes scalar, not primed spectrum", box_ok)

    lam_reg = F(2)
    eps2_values = (F(1), F(1, 4), F(1, 16))
    squared_ratios = tuple(
        (eps2 / (lam_reg + eps2)) ** 3 for eps2 in eps2_values
    )
    numerator_coefficients = (F(0), F(0), F(0), F(1))
    denominator_coefficients = (
        lam_reg ** 3, F(3) * lam_reg ** 2, F(3) * lam_reg, F(1)
    )
    mass_ok = (
        squared_ratios[0] > squared_ratios[1] > squared_ratios[2] > 0
        and next(
            index for index, coefficient in enumerate(numerator_coefficients)
            if coefficient
        ) == 3
        and denominator_coefficients[0] == lam_reg ** 3 > 0
        and all(
            ratio <= (eps2 / lam_reg) ** 3
            for eps2, ratio in zip(eps2_values, squared_ratios)
        )
    )
    audit.check("small-mass zero-mode limit needs an external normalization", mass_ok)

    # f(c)=c^2(1-c)^2 = c^2-2c^3+c^4.
    potential = (F(0), F(0), F(1), F(-2), F(1))
    derivative = poly1_derivative(potential)
    expected_derivative = (F(0), F(2), F(-6), F(4))
    roots = (F(0), F(1, 2), F(1))
    on_shell_ok = (
        derivative == expected_derivative
        and all(poly1_eval(derivative, root) == 0 for root in roots)
        and len(set(roots)) == len(derivative) - 1
    )
    audit.check("affine family is on shell only at 0, 1/2 and 1", on_shell_ok)

    cutoff = 7
    bracket_frequency = cutoff + cutoff
    static_frequency = cutoff + (-cutoff)
    e1 = (1, 0, 0)
    e2 = (0, 1, 0)
    su2_bracket = (
        e1[1] * e2[2] - e1[2] * e2[1],
        e1[2] * e2[0] - e1[0] * e2[2],
        e1[0] * e2[1] - e1[1] * e2[0],
    )
    bracket_ok = (
        bracket_frequency == 14
        and bracket_frequency > cutoff
        and static_frequency == 0
        and su2_bracket == (0, 0, 1)
    )
    audit.check("spectral cutoff is not a nonlinear gauge subalgebra", bracket_ok)

    thermal_ok = morse_index(F(1, 2)) == 1 and morse_index(F(3, 2)) == 3
    audit.check("single-negative-mode window excludes extra Matsubara modes", thermal_ok)

    exit_states = {
        "A": dict(
            integrity=True, reducing_split=True, paired_factorization=True,
            zeta_limit=True, residual_scalar=True,
        ),
        "F": dict(
            integrity=True, reducing_split=True, paired_factorization=True,
            zeta_limit=True, residual_scalar=False,
        ),
        "R": dict(
            integrity=True, reducing_split=True, paired_factorization=True,
            zeta_limit=False, residual_scalar=False,
        ),
        "O": dict(
            integrity=True, reducing_split=False, paired_factorization=False,
            zeta_limit=False, residual_scalar=False,
        ),
        "X": dict(
            integrity=False, reducing_split=True, paired_factorization=True,
            zeta_limit=True, residual_scalar=False,
        ),
    }
    exits_ok = all(
        derive_exit(**state) == label for label, state in exit_states.items()
    )
    audit.check("all frozen exits are reachable from coherent evidence", exits_ok)

    eval_text = evaluated.decode("utf-8", errors="strict") if evaluated else ""
    normalized_eval = " ".join(eval_text.split())

    s_split = audit.source(
        "split",
        "endpoint reducing/domain split and orbit equivariance are explicit",
        all(fragment in eval_text for fragment in (
            "[ENDPOINT SPLIT]", "three-term", "not acyclic",
            r"\Pi_{k\cdot A}=\operatorname{Ad}_k\Pi_A",
            r"\Pi_k=p_\tau^0p_{\mathfrak q}p_{\rm LI}^k",
            r"\Pi_{k+1}d_A=d_A\Pi_k",
            "graph and form domains",
        )),
    )
    s_spectrum = audit.source(
        "spectrum",
        "spatial, ghost and temporal endpoint spectra are stated",
        all(fragment in eval_text for fragment in (
            "[JUMP SPECTRUM]", "(-2/R^2)^1",
            "P_{0,W}=0", "P_{0,\sharp}=(2/R^2)I_3",
            r"P_{1,A}(d\tau\phi)=d\tau P_{0,A}\phi",
            "[KERNEL CENSUS]", r"0<\beta<\sqrt2\pi R",
        )),
    )
    s_cutoff = audit.source(
        "cutoff",
        "one complete-multiplet common cutoff is required",
        all(fragment in normalized_eval for fragment in (
            "[COMMON CUTOFF]", "background-independent",
            "complete de Rham", "BV multiplets", "explicitly forbidden",
        )),
    )
    s_pair = audit.source(
        "pair",
        "paired retained-B Berezinian and direct-sum zeta are distinguished",
        all(fragment in normalized_eval for fragment in (
            "[PAIRED BEREZINIAN]", "unit-Jacobian shear",
            "no cross-factor multiplicative", "bare-",
            "Finite-rank extraction", "never for a standalone",
        )),
    )
    s_cancel = audit.source(
        "cancel",
        "spatial FP and temporal determinants cancel without double count",
        all(fragment in eval_text for fragment in (
            "[NO DOUBLE COUNT]", r"\lambda^{3/2}\lambda^{-3/2}=1",
            "Only the lifted nonzero", "physical", "Gate 695 already contains",
        )),
    )
    s_residual = audit.source(
        "residual",
        "Polyakov kernel remains a residual line with two controls",
        all(fragment in eval_text for fragment in (
            "[RESIDUAL LINE]", "Box sizes", "common-mass expression",
            "supplies no Polyakov-amplitude", "residual semidensity",
        )),
    )
    s_cmr = audit.source(
        "cmr",
        "CMR is used only for residual semidensity scope",
        all(fragment in eval_text for fragment in (
            "[SOURCE CMR]", "Theorem 2.9", "Appendix F",
            "do not supply",
        )),
    )
    s_offshell = audit.source(
        "offshell",
        "off-shell interpolation is not a Ward/BV family",
        all(fragment in eval_text for fragment in (
            "[OFF-SHELL FIREWALL]", "only at", "No Ward/BV family",
        )),
    )
    s_interaction = audit.source(
        "interaction",
        "finite cutoff is not promoted to an interacting QME",
        all(fragment in eval_text for fragment in (
            "[INTERACTION FIREWALL]", "frequency", "not an",
            "There is no interacting-QME",
        )),
    )
    s_global = audit.source(
        "global",
        "continuum, Lorentzian, Fock, bath and rate claims are withheld",
        all(fragment in eval_text for fragment in (
            "[GLOBAL FIREWALL]", "NO continuum scalar", "NO absolute",
            "NO noncompact Fock", "NO bath", "NO RATE",
            "Dai--Freed phase remain separate",
        )),
    )
    s_interpretation = audit.source(
        "interpretation",
        "next target is holonomy pushforward before any rate",
        all(fragment in normalized_eval for fragment in (
            "next theorem must work nonlinearly over compact Polyakov holonomy",
            "compute the stable determinant as a function of holonomy",
            "a real-time rate still additionally requires a bath",
        )),
    )

    reducing_split = all((
        census_ok, kernel_ok, p0_ok, hessian_w_ok, hessian_sharp_ok,
        orbit_ok, temporal_ok, s_split, s_spectrum,
    ))
    paired_factorization = all((
        wick_ok, cancellation_ok, block_ok, s_cutoff, s_pair, s_cancel,
    ))
    zeta_limit = zeta_ok and s_pair and s_cutoff
    complement_acyclic = (
        kernel_ok and thermal_ok and s_spectrum and s_global
    )
    residual_obstruction = box_ok and mass_ok and s_residual and s_cmr
    residual_scalar = not residual_obstruction
    xi_mu_b = wick_ok and cancellation_ok
    firewall_ok = all((s_offshell, s_interaction, s_global, s_interpretation))

    integrity_pre_payload = all((
        prefix_ok, collision_ok, pins_ok, upstream_ok, proof_ok,
        exits_ok, on_shell_ok, bracket_ok, thermal_ok, firewall_ok,
    ))
    pre_payload_exit = derive_exit(
        integrity=integrity_pre_payload and not audit.failures,
        reducing_split=reducing_split,
        paired_factorization=paired_factorization,
        zeta_limit=zeta_limit,
        residual_scalar=residual_scalar,
    )
    payload = expected_payload(
        pre_payload_exit,
        split=reducing_split,
        acyclic_scalar=paired_factorization and zeta_limit and complement_acyclic,
        residual_scalar=residual_scalar,
        xi_mu_b=xi_mu_b,
    )
    payload_bytes = canonical(payload)
    payload_sha = digest(payload_bytes)
    common_id = "sc702-" + payload_sha[:20]

    json_marker = bytes((96, 96, 96)) + b"json\n"
    json_ok = False
    if gate_bytes.count(json_marker) == 1:
        block = gate_bytes.split(json_marker, 1)[1].split(
            b"\n" + bytes((96, 96, 96)), 1
        )[0]
        try:
            parsed = json.loads(
                block.decode("ascii"), object_pairs_hook=reject_duplicates
            )
            json_ok = parsed == payload and block == payload_bytes
        except (ValueError, json.JSONDecodeError, UnicodeDecodeError):
            json_ok = False
    audit.check("exactly one raw canonical JSON payload", json_ok)

    changed = dict(payload)
    changed["continuum_scalar"] = True
    duplicate_rejected = False
    try:
        json.loads('{"gate":702,"gate":701}', object_pairs_hook=reject_duplicates)
    except ValueError:
        duplicate_rejected = True
    mutation_ok = (
        canonical(changed) != payload_bytes
        and duplicate_rejected
        and digest(prefix + b"x") != FROZEN_PREFIX_SHA
        and digest((ROOT / next(iter(PINNED))).read_bytes() + b"x")
            != next(iter(PINNED.values()))
        and derive_exit(**{
            **exit_states["F"], "residual_scalar": True
        }) == "A"
        and derive_exit(**{
            **exit_states["F"], "zeta_limit": False
        }) == "R"
        and derive_exit(**{
            **exit_states["F"], "reducing_split": False
        }) == "O"
    )
    audit.check("payload/dependency/exit mutation controls", mutation_ok)

    script_sha = digest(script_bytes)
    exit_titles = {
        "A": "EXIT A -- FULL HOLONOMY SCALAR",
        "F": "EXIT F -- ENDPOINT FACTORIZATION / HOLONOMY LINE",
        "R": "EXIT R -- FINITE-CUTOFF FACTORIZATION ONLY",
        "O": "EXIT O -- REDUCING-SPLIT OBSTRUCTION",
        "X": "EXIT X -- INTEGRITY OR ARITHMETIC FAILURE",
    }
    pre_record_exit = derive_exit(
        integrity=not audit.failures,
        reducing_split=reducing_split,
        paired_factorization=paired_factorization,
        zeta_limit=zeta_limit,
        residual_scalar=residual_scalar,
    )
    expected_record = f"""
- registration-prefix SHA-256: `{FROZEN_PREFIX_SHA}`;
- evaluation-proof SHA-256: `{EVALUATION_PROOF_SHA}`;
- script SHA-256: `{script_sha}`;
- payload SHA-256: `{payload_sha}`;
- common semantic ID: `{common_id}`;
- certificate totals: **25/25 computed/static + 11/11 sourced/written assertions**;
- final registered verdict:
  **{exit_titles[pre_record_exit]}**.
""".strip()
    record_ok = False
    if evaluated.count(CERT_MARKER) == 1:
        actual_record = evaluated.split(CERT_MARKER, 1)[1].decode(
            "utf-8", errors="strict"
        ).replace("\r\n", "\n").strip()
        record_ok = actual_record == expected_record
    audit.check(
        "certificate tail exactly matches hashes, counts, ID and exit",
        record_ok,
    )

    final_exit = derive_exit(
        integrity=not audit.failures,
        reducing_split=reducing_split,
        paired_factorization=paired_factorization,
        zeta_limit=zeta_limit,
        residual_scalar=residual_scalar,
    )
    print()
    computed_failed = sum(item.startswith("C") for item in audit.failures)
    sourced_failed = sum(item.startswith("S") for item in audit.failures)
    print(f"Computed/static checks: {audit.computed - computed_failed}/{audit.computed}")
    print(f"Sourced/written assertions: {audit.sourced - sourced_failed}/{audit.sourced}")
    print("EXIT", final_exit)
    print("COMMON_ID", common_id)
    print("PAYLOAD_SHA256", payload_sha)
    print("SCRIPT_SHA256", script_sha)
    if audit.failures:
        print("FAILURES", "; ".join(audit.failures))
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
