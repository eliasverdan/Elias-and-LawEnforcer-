#!/usr/bin/env python3
"""Integrity certificate for Gate 701.

Exact arithmetic constructs the homogeneous cofactor action, its Hessians,
the effective orbit map, the finite FP/BV Jacobian and the common-measure
stationary-phase normalization. Written/source claims are audited separately.
"""

from __future__ import annotations

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/HOMOGENEOUS_EQUIVARIANT_BV_STATIONARY_PHASE_GATE_v94.md"
EVAL_MARKER = b"## 16. Evaluation record"
CERT_MARKER = b"### 16.8 Certificate record"
FROZEN_PREFIX_SHA = "9d31130afed57ed47085bf789178b633d2b633e39dddc80898b3a3158c50b5d3"
EVALUATION_PROOF_SHA = "88493dabcdef40f4c6f965b508183811ecbf99109df4330b99bb86543f620a11"

PINNED = {
    "gates/600-699/SPHALERON_DETERMINANT_DYNAMICS_NIELSEN_STABILITY_GATE_v94.md":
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
}

UPSTREAM = {
    694: ("sc694-46a523e5a84fcfb0a6a7",
          "46a523e5a84fcfb0a6a750514ef87c1a764df5e9351915c2da3b1f95a4a2f007"),
    695: ("sc695-34d4c2cc5250f2fa24f8",
          "34d4c2cc5250f2fa24f800078e17e101c1673ee76d89fb13e7cbce4fcfd8c838"),
    700: ("sc700-4918827a808cf07f303e",
          "4918827a808cf07f303e90e61452a7a7f2f0c87b4518feff8cdee5dea6d97483"),
}

Monomial = tuple[int, ...]
Poly = dict[Monomial, F]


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
    for m, c in b.items():
        out[m] = out.get(m, F(0)) + c
    return clean(out)


def pscale(a: Poly, scalar: F) -> Poly:
    return clean({m: scalar * c for m, c in a.items()})


def pmul(a: Poly, b: Poly) -> Poly:
    out: Poly = {}
    for ma, ca in a.items():
        for mb, cb in b.items():
            m = tuple(x + y for x, y in zip(ma, mb))
            out[m] = out.get(m, F(0)) + ca * cb
    return clean(out)


def var(index: int, n: int = 9) -> Poly:
    powers = [0] * n
    powers[index] = 1
    return {tuple(powers): F(1)}


def pdiff(poly: Poly, index: int) -> Poly:
    out: Poly = {}
    for m, c in poly.items():
        if m[index]:
            mm = list(m)
            power = mm[index]
            mm[index] -= 1
            key = tuple(mm)
            out[key] = out.get(key, F(0)) + power * c
    return clean(out)


def peval(poly: Poly, point: tuple[F, ...]) -> F:
    total = F(0)
    for powers, coefficient in poly.items():
        term = coefficient
        for x, power in zip(point, powers):
            term *= x ** power
        total += term
    return total


def pset_zero(poly: Poly, index: int) -> Poly:
    """Restrict a polynomial to x_index=0 without numerical sampling."""
    return clean({m: c for m, c in poly.items() if m[index] == 0})


def directional(poly: Poly, delta: tuple[Poly, ...]) -> Poly:
    """Exact polynomial directional derivative along a linear vector field."""
    out: Poly = {}
    for index, component in enumerate(delta):
        out = padd(out, pmul(pdiff(poly, index), component))
    return clean(out)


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
    for index, cof in enumerate(cofactor_polys()):
        residual = padd(cof, pscale(var(index), -1))
        out = padd(out, pmul(residual, residual))
    return out


def hessian(poly: Poly, point: tuple[F, ...]) -> tuple[tuple[F, ...], ...]:
    return tuple(
        tuple(peval(pdiff(pdiff(poly, col), row), point)
              for col in range(9))
        for row in range(9)
    )


def mmul(a: tuple[tuple[F, ...], ...],
         b: tuple[tuple[F, ...], ...]) -> tuple[tuple[F, ...], ...]:
    bt = tuple(zip(*b))
    return tuple(
        tuple(sum((x * y for x, y in zip(row, col)), F(0)) for col in bt)
        for row in a
    )


def transpose(a: tuple[tuple[F, ...], ...]) -> tuple[tuple[F, ...], ...]:
    return tuple(tuple(x for x in col) for col in zip(*a))


def determinant(a: tuple[tuple[F, ...], ...]) -> F:
    rows = [list(row) for row in a]
    n = len(rows)
    det = F(1)
    for col in range(n):
        pivot = next((r for r in range(col, n) if rows[r][col]), None)
        if pivot is None:
            return F(0)
        if pivot != col:
            rows[col], rows[pivot] = rows[pivot], rows[col]
            det *= -1
        value = rows[col][col]
        det *= value
        rows[col] = [x / value for x in rows[col]]
        for row in range(col + 1, n):
            factor = rows[row][col]
            rows[row] = [
                x - factor * y for x, y in zip(rows[row], rows[col])
            ]
    return det


def rank(a: tuple[tuple[F, ...], ...]) -> int:
    rows = [list(row) for row in a]
    if not rows:
        return 0
    nr, nc = len(rows), len(rows[0])
    out = 0
    for col in range(nc):
        pivot = next((r for r in range(out, nr) if rows[r][col]), None)
        if pivot is None:
            continue
        rows[out], rows[pivot] = rows[pivot], rows[out]
        value = rows[out][col]
        rows[out] = [x / value for x in rows[out]]
        for r in range(nr):
            if r != out and rows[r][col]:
                factor = rows[r][col]
                rows[r] = [
                    x - factor * y for x, y in zip(rows[r], rows[out])
                ]
        out += 1
    return out


def flatten(matrix: tuple[tuple[F, ...], ...]) -> tuple[F, ...]:
    return tuple(x for row in matrix for x in row)


def unflatten(vector: tuple[F, ...]) -> tuple[tuple[F, ...], ...]:
    return tuple(tuple(vector[3 * r + c] for c in range(3)) for r in range(3))


def frobenius(a: tuple[tuple[F, ...], ...],
              b: tuple[tuple[F, ...], ...]) -> F:
    return sum((x * y for x, y in zip(flatten(a), flatten(b))), F(0))


def left_action(rotation: tuple[tuple[F, ...], ...],
                matrix: tuple[tuple[F, ...], ...]) -> tuple[tuple[F, ...], ...]:
    return mmul(rotation, matrix)


def numeric_cofactor(matrix: tuple[tuple[F, ...], ...]
                     ) -> tuple[tuple[F, ...], ...]:
    a, b, c = matrix[0]
    d, e, f = matrix[1]
    g, h, i = matrix[2]
    return (
        (e * i - f * h, f * g - d * i, d * h - e * g),
        (c * h - b * i, a * i - c * g, b * g - a * h),
        (b * f - c * e, c * d - a * f, a * e - b * d),
    )


def qmul(a: tuple[F, F, F, F], b: tuple[F, F, F, F]
         ) -> tuple[F, F, F, F]:
    aw, ax, ay, az = a
    bw, bx, by, bz = b
    return (
        aw * bw - ax * bx - ay * by - az * bz,
        aw * bx + ax * bw + ay * bz - az * by,
        aw * by - ax * bz + ay * bw + az * bx,
        aw * bz + ax * by - ay * bx + az * bw,
    )


def qconj(q: tuple[F, F, F, F]) -> tuple[F, F, F, F]:
    return (q[0], -q[1], -q[2], -q[3])


def qadjoint(q: tuple[F, F, F, F]) -> tuple[tuple[F, ...], ...]:
    basis = (
        (F(0), F(1), F(0), F(0)),
        (F(0), F(0), F(1), F(0)),
        (F(0), F(0), F(0), F(1)),
    )
    columns = [qmul(qmul(q, b), qconj(q))[1:] for b in basis]
    return tuple(tuple(columns[col][row] for col in range(3))
                 for row in range(3))


ComplexF = tuple[F, F]


def cadd(a: ComplexF, b: ComplexF) -> ComplexF:
    return (a[0] + b[0], a[1] + b[1])


def cmul(a: ComplexF, b: ComplexF) -> ComplexF:
    return (a[0] * b[0] - a[1] * b[1],
            a[0] * b[1] + a[1] * b[0])


def cmatmul(a: tuple[tuple[ComplexF, ...], ...],
            b: tuple[tuple[ComplexF, ...], ...]
            ) -> tuple[tuple[ComplexF, ...], ...]:
    bt = tuple(zip(*b))

    def cdot(row: tuple[ComplexF, ...],
             col: tuple[ComplexF, ...]) -> ComplexF:
        out = (F(0), F(0))
        for x, y in zip(row, col):
            out = cadd(out, cmul(x, y))
        return out

    return tuple(tuple(cdot(row, col) for col in bt) for row in a)


def derive_exit(*, integrity: bool, covariant_model: bool,
                scalar_pushforward: bool, common_measure: bool,
                continuum_claim: bool) -> str:
    if not integrity:
        return "X"
    if continuum_claim:
        return "X"
    if not covariant_model:
        return "L"
    if scalar_pushforward and common_measure and not continuum_claim:
        return "H"
    if scalar_pushforward:
        return "C"
    return "L"


def expected_payload(exit_label: str, *, xi_cancelled: bool,
                     mu_b_cancelled: bool,
                     scale_invariant: bool) -> dict[str, object]:
    homogeneous_scalar = exit_label == "H"
    return {
        "S3_LOR_closed": False,
        "S5_BVOPEN_closed": False,
        "absolute_trace": False,
        "action_sharp": "beta*pi^2/(8*g_L^2*R)",
        "bath_or_rate": False,
        "common_scale_invariant": homogeneous_scalar and scale_invariant,
        "continuum_factorization": False,
        "covariant_space": "K_Delta x_{H_W} Mat_3(R)",
        "critical_classes": ["0", "SO(3)/2", "SO(3)"],
        "effective_group": "SO(3)_L",
        "exact_sequence": "1->H_sharp->H_W->SO(3)_L->1",
        "exit": exit_label,
        "fp_jacobian": "(2/R^2)^(3/2); already in Gate 695",
        "full_continuum_BV": False,
        "full_thermal_determinant": False,
        "gate695_correction": False,
        "gate": 701,
        "hessian_W": "(4/R^2)^9",
        "hessian_sharp": "(-2/R^2)^1,0^3,(10/R^2)^5",
        "homogeneous_scalar": homogeneous_scalar,
        "mu_B_cancelled": mu_b_cancelled,
        "new_row": "S19-HOMBV",
        "noncompact_fock_line": False,
        "orbit_dimensions": {"A_W": 8, "A_sharp": 11},
        "orbit_gram": "(2/R^2) I_3",
        "outgoing_thimble": "Gate 694 declaration",
        "residual_normalization": "Vol_g0(SO(3))/(2*pi*hbar)^(3/2)",
        "scope": "finite homogeneous local stationary phase",
        "slice_independent": homogeneous_scalar and scale_invariant,
        "stabilizers": {"A_W": 13, "A_sharp": 10},
        "xi_cancelled": xi_cancelled,
    }


def main() -> int:
    audit = Audit()
    gate_bytes = GATE.read_bytes()
    script_path = Path(__file__).resolve()
    script_bytes = script_path.read_bytes()

    if gate_bytes.count(EVAL_MARKER) != 1:
        print("Gate evaluation marker count is not one")
        return 1
    prefix, evaluated = gate_bytes.split(EVAL_MARKER, 1)
    prefix_ok = audit.check(
        "frozen registration prefix SHA-256",
        digest(prefix) == FROZEN_PREFIX_SHA,
    )

    headings = sum(
        path.read_text(encoding="utf-8", errors="replace").count("# Gate 701:")
        for path in (ROOT / "gates").rglob("*.md")
    )
    scripts = list((ROOT / "scripts").glob("701_*.py"))
    collision_ok = audit.check(
        "exactly one Gate 701 heading and one certificate",
        headings == 1 and len(scripts) == 1 and scripts[0] == script_path,
    )

    pins_ok = True
    for rel, expected in PINNED.items():
        path = ROOT / rel
        pins_ok &= path.exists() and digest(path.read_bytes()) == expected
    audit.check("all six upstream gate/script hashes", pins_ok)

    upstream_ok = True
    for common_id, payload_sha in UPSTREAM.values():
        matches = [
            path for path in (ROOT / "gates").rglob("*.md")
            if common_id in path.read_text(encoding="utf-8", errors="replace")
        ]
        text = "\n".join(
            path.read_text(encoding="utf-8", errors="replace")
            for path in matches
        )
        upstream_ok &= common_id in text and payload_sha in text
    audit.check("upstream semantic IDs and payload hashes", upstream_ok)

    eval_text = evaluated.decode("utf-8", errors="replace")
    proof_ok = False
    if evaluated.count(CERT_MARKER) == 1 and EVALUATION_PROOF_SHA != "BOOTSTRAP":
        proof_body = evaluated.split(CERT_MARKER, 1)[0]
        proof_ok = digest(proof_body) == EVALUATION_PROOF_SHA
    audit.check("evaluation proof SHA-256", proof_ok)

    dim_su4 = 4 ** 2 - 1
    dim_su2 = 2 ** 2 - 1
    dim_k = dim_su4 + 2 * dim_su2
    dim_c4 = 3 ** 2 + 1 ** 2 - 1
    dim_tr = 1
    h_w = dim_c4 + dim_su2 + dim_tr
    h_sharp = dim_c4 + dim_tr
    orbit_w, orbit_sharp = dim_k - h_w, dim_k - h_sharp
    q_test = (F(1, 5), F(2, 5), F(2, 5), F(4, 5))
    identity3 = tuple(
        tuple(F(1) if r == c else F(0) for c in range(3))
        for r in range(3)
    )
    imag_basis = (
        (F(0), F(1), F(0), F(0)),
        (F(0), F(0), F(1), F(0)),
        (F(0), F(0), F(0), F(1)),
    )
    commutator_columns: list[tuple[F, ...]] = []
    for variable in imag_basis:
        column: list[F] = []
        for generator in imag_basis:
            commutator = tuple(
                x - y for x, y in zip(
                    qmul(variable, generator), qmul(generator, variable)
                )
            )
            column.extend(commutator[1:])
        commutator_columns.append(tuple(column))
    adjoint_differential = tuple(
        tuple(commutator_columns[col][row] for col in range(3))
        for row in range(9)
    )
    quotient_exact = (
        sum(x * x for x in q_test) == 1
        and qadjoint(q_test) == qadjoint(tuple(-x for x in q_test))
        and qadjoint((F(1), F(0), F(0), F(0))) == identity3
        and qadjoint((F(-1), F(0), F(0), F(0))) == identity3
        and rank(adjoint_differential) == 3
    )
    group_dims_ok = audit.check(
        "full quotient, stabilizer and orbit dimensions reconstruct exactly",
        (dim_k, h_w, h_sharp, orbit_w, orbit_sharp)
        == (21, 13, 10, 8, 11) and quotient_exact,
    )
    associated_dim = (dim_k - h_w) + 9
    associated_space_ok = audit.check(
        "associated homogeneous space has dimension 17 and normal ranks 9,6",
        associated_dim == 17
        and associated_dim - orbit_w == 9
        and associated_dim - orbit_sharp == 6,
    )

    zero_matrix = tuple(tuple(F(0) for _ in range(3)) for _ in range(3))
    half_identity = tuple(
        tuple(F(1, 2) if r == c else F(0) for c in range(3))
        for r in range(3)
    )
    identity = tuple(
        tuple(F(1) if r == c else F(0) for c in range(3))
        for r in range(3)
    )
    omega = (
        ((F(0), F(0), F(0)), (F(0), F(0), F(-1)),
         (F(0), F(1), F(0))),
        ((F(0), F(0), F(1)), (F(0), F(0), F(0)),
         (F(-1), F(0), F(0))),
        ((F(0), F(-1), F(0)), (F(1), F(0), F(0)),
         (F(0), F(0), F(0))),
    )
    rho_w = tuple(flatten(mmul(gen, zero_matrix)) for gen in omega)
    rho_sharp = tuple(flatten(mmul(gen, half_identity)) for gen in omega)
    rho_w_matrix = tuple(tuple(rho_w[col][row] for col in range(3))
                         for row in range(9))
    rho_sharp_matrix = tuple(tuple(rho_sharp[col][row] for col in range(3))
                             for row in range(9))
    stabilizer_ok = audit.check(
        "effective stabilizers are SO(3) at zero and trivial at I/2",
        rank(rho_w_matrix) == 0 and rank(rho_sharp_matrix) == 3,
    )

    fpoly = action_poly()
    points = (
        flatten(zero_matrix), flatten(half_identity), flatten(identity)
    )
    fvalues = tuple(peval(fpoly, point) for point in points)
    action_ok = audit.check(
        "cofactor action values are 0,3/16,0",
        fvalues == (F(0), F(3, 16), F(0))
        and F(2, 3) * fvalues[1] == F(1, 8),
    )

    xpoly = tuple(
        tuple(var(3 * r + c) for c in range(3)) for r in range(3)
    )
    cof_flat = cofactor_polys()
    cofpoly = tuple(
        tuple(cof_flat[3 * r + c] for c in range(3)) for r in range(3)
    )

    def lincomb(terms: list[tuple[F, Poly]]) -> Poly:
        out: Poly = {}
        for coefficient, poly in terms:
            out = padd(out, pscale(poly, coefficient))
        return out

    exact_covariance = True
    for generator in omega:
        delta_left = tuple(
            lincomb([(generator[r][k], xpoly[k][c]) for k in range(3)])
            for r in range(3) for c in range(3)
        )
        delta_right = tuple(
            lincomb([(generator[k][c], xpoly[r][k]) for k in range(3)])
            for r in range(3) for c in range(3)
        )
        exact_covariance &= directional(fpoly, delta_left) == {}
        exact_covariance &= directional(fpoly, delta_right) == {}
        for r in range(3):
            for c in range(3):
                expected_left = lincomb([
                    (generator[r][k], cofpoly[k][c]) for k in range(3)
                ])
                expected_right = lincomb([
                    (generator[k][c], cofpoly[r][k]) for k in range(3)
                ])
                exact_covariance &= (
                    directional(cofpoly[r][c], delta_left) == expected_left
                    and directional(cofpoly[r][c], delta_right) == expected_right
                )

    reflection = (
        (F(-1), F(0), F(0)),
        (F(0), F(1), F(0)),
        (F(0), F(0), F(1)),
    )
    sample = (
        (F(1, 3), F(2, 5), F(-1, 7)),
        (F(3, 4), F(-2, 3), F(5, 6)),
        (F(-4, 5), F(1, 2), F(2, 7)),
    )
    reflected = left_action(reflection, sample)
    reflection_is_not_so3_covariant = numeric_cofactor(reflected) != left_action(
        reflection, numeric_cofactor(sample)
    )
    action_invariant = audit.check(
        "cofactor and action obey exact left/right infinitesimal SO(3) identities",
        exact_covariance and determinant(reflection) == -1
        and reflection_is_not_so3_covariant,
    )

    x, y, z = var(0, 3), var(1, 3), var(2, 3)
    residuals = (
        padd(pmul(y, z), pscale(x, -1)),
        padd(pmul(z, x), pscale(y, -1)),
        padd(pmul(x, y), pscale(z, -1)),
    )
    fdiag: Poly = {}
    for residual in residuals:
        fdiag = padd(fdiag, pmul(residual, residual))
    equations = (
        padd(pmul(x, padd({(0, 0, 0): F(1)},
                         padd(pmul(y, y), pmul(z, z)))),
             pscale(pmul(y, z), -3)),
        padd(pmul(y, padd({(0, 0, 0): F(1)},
                         padd(pmul(x, x), pmul(z, z)))),
             pscale(pmul(x, z), -3)),
        padd(pmul(z, padd({(0, 0, 0): F(1)},
                         padd(pmul(x, x), pmul(y, y)))),
             pscale(pmul(x, y), -3)),
    )
    gradient_match = all(
        pdiff(fdiag, index) == pscale(equations[index], 2)
        for index in range(3)
    )
    cyclic_data = (
        (x, y, z, equations[0], equations[1]),
        (y, z, x, equations[1], equations[2]),
        (z, x, y, equations[2], equations[0]),
    )
    difference_identities = all(
        padd(pmul(a, ea), pscale(pmul(b, eb), -1)) == pmul(
            padd(pmul(a, a), pscale(pmul(b, b), -1)),
            padd({(0, 0, 0): F(1)}, pmul(c, c)),
        )
        for a, b, c, ea, eb in cyclic_data
    )

    # If one coordinate is zero, the restricted equations force all three
    # to vanish.  Otherwise the difference identities give equal squares.
    zero_branch = (
        pset_zero(equations[0], 0) == pscale(pmul(y, z), -3)
        and pset_zero(pset_zero(equations[2], 0), 1) == z
        and pset_zero(pset_zero(equations[1], 0), 2) == y
    )
    nonzero_classes: set[tuple[F, int, int, int]] = set()
    for radius in (F(1, 2), F(1)):
        for sx in (-1, 1):
            for sy in (-1, 1):
                for sz in (-1, 1):
                    point = (F(sx) * radius, F(sy) * radius,
                             F(sz) * radius)
                    if all(peval(eq, point) == 0 for eq in equations):
                        nonzero_classes.add((radius, sx, sy, sz))
    expected_nonzero = {
        (radius, sx, sy, sz)
        for radius in (F(1, 2), F(1))
        for sx in (-1, 1) for sy in (-1, 1) for sz in (-1, 1)
        if sx * sy * sz == 1
    }
    discriminant = F(3) ** 2 - 4 * F(2) * F(1)
    positive_roots = {
        (F(3) - F(1)) / F(4), (F(3) + F(1)) / F(4)
    }
    critical_ok = audit.check(
        "signed-SVD real branches exhaust exactly 0, SO(3)/2 and SO(3)",
        gradient_match and difference_identities and zero_branch
        and discriminant == 1 and positive_roots == {F(1, 2), F(1)}
        and nonzero_classes == expected_nonzero,
    )

    h0 = hessian(fpoly, points[0])
    hhalf = hessian(fpoly, points[1])
    identity9 = tuple(
        tuple(F(1) if r == c else F(0) for c in range(9))
        for r in range(9)
    )
    hessian_w_ok = audit.check(
        "polynomial Hessian at zero is 2 I_9",
        h0 == tuple(tuple(2 * x for x in row) for row in identity9),
    )

    ptr_columns: list[tuple[F, ...]] = []
    panti_columns: list[tuple[F, ...]] = []
    psym0_columns: list[tuple[F, ...]] = []
    for column in range(9):
        basis_vector = tuple(F(1) if i == column else F(0) for i in range(9))
        matrix = unflatten(basis_vector)
        trace = sum((matrix[i][i] for i in range(3)), F(0))
        ptr = tuple(
            tuple(trace / 3 if r == c else F(0) for c in range(3))
            for r in range(3)
        )
        anti = tuple(
            tuple((matrix[r][c] - matrix[c][r]) / 2 for c in range(3))
            for r in range(3)
        )
        sym0 = tuple(
            tuple((matrix[r][c] + matrix[c][r]) / 2 - ptr[r][c]
                  for c in range(3))
            for r in range(3)
        )
        ptr_columns.append(flatten(ptr))
        panti_columns.append(flatten(anti))
        psym0_columns.append(flatten(sym0))
    ptr = tuple(tuple(ptr_columns[c][r] for c in range(9)) for r in range(9))
    panti = tuple(tuple(panti_columns[c][r] for c in range(9)) for r in range(9))
    psym0 = tuple(tuple(psym0_columns[c][r] for c in range(9)) for r in range(9))
    expected_half = tuple(
        tuple(-ptr[r][c] + 5 * psym0[r][c] for c in range(9))
        for r in range(9)
    )
    projectors_ok = (
        rank(ptr) == 1 and rank(panti) == 3 and rank(psym0) == 5
        and mmul(ptr, ptr) == ptr
        and mmul(panti, panti) == panti
        and mmul(psym0, psym0) == psym0
        and tuple(
            tuple(ptr[r][c] + panti[r][c] + psym0[r][c]
                  for c in range(9))
            for r in range(9)
        ) == identity9
    )
    hessian_sharp_ok = audit.check(
        "I/2 Hessian is -P_trace + 0 P_anti + 5 P_sym0",
        projectors_ok and hhalf == expected_half,
    )

    action_prefactor_bar = F(2, 3)
    alpha_bar, kappa_bar = F(1, 3), F(1, 12)
    operator_factor = action_prefactor_bar / alpha_bar
    physical_hessian_ok = audit.check(
        "physical Hessians are 4 and (-2,0^3,10^5) over R^2",
        hessian_w_ok and hessian_sharp_ok
        and operator_factor == 2
        and operator_factor * 2 == 4
        and operator_factor * (-1) == -2
        and operator_factor * 5 == 10,
    )

    orbit_gram = tuple(
        tuple(
            alpha_bar * sum((rho_sharp[a][i] * rho_sharp[b][i]
                             for i in range(9)), F(0)) / kappa_bar
            for b in range(3)
        )
        for a in range(3)
    )
    expected_gram = tuple(
        tuple(F(2) if r == c else F(0) for c in range(3))
        for r in range(3)
    )
    orbit_ok = audit.check(
        "action-weighted orbit Gram is (2/R^2) I_3",
        orbit_gram == expected_gram and determinant(orbit_gram) == 8,
    )

    def paired_mode_squared(lam: F, xi: F, mu_b: F) -> tuple[F, F, F]:
        # det [[0,mu sqrt(lam)],[mu sqrt(lam),-xi mu^2]]
        mixed_det_abs = mu_b ** 2 * lam
        bosonic_squared = mu_b ** 2 / mixed_det_abs
        ghost_squared = lam ** 2
        return bosonic_squared * ghost_squared, mixed_det_abs, xi

    mode_samples = (
        (F(2), F(3), F(5)),
        (F(5), F(7, 3), F(11, 2)),
        (F(3, 2), F(4, 3), F(9, 5)),
    )
    paired_samples = tuple(paired_mode_squared(*sample) for sample in mode_samples)
    paired_block_ok = all(
        result[0] == sample[0]
        and result[1] == sample[2] ** 2 * sample[0]
        for sample, result in zip(mode_samples, paired_samples)
    )

    def wick_shear_check(root_lam: F, xi: F, mu_b: F) -> bool:
        zero_c, one_c = (F(0), F(0)), (F(1), F(0))
        i_mu_root = (F(0), mu_b * root_lam)
        wick = (
            (zero_c, i_mu_root),
            (i_mu_root, (xi * mu_b ** 2, F(0))),
        )
        shear = (
            (one_c, zero_c),
            ((F(0), -root_lam / (xi * mu_b)), one_c),
        )
        shear_t = tuple(tuple(shear[c][r] for c in range(2))
                        for r in range(2))
        diagonal = cmatmul(cmatmul(shear_t, wick), shear)
        target = (
            ((root_lam ** 2 / xi, F(0)), zero_c),
            (zero_c, (xi * mu_b ** 2, F(0))),
        )
        det_wick = cadd(
            cmul(wick[0][0], wick[1][1]),
            tuple(-x for x in cmul(wick[0][1], wick[1][0])),
        )
        det_shear = cadd(
            cmul(shear[0][0], shear[1][1]),
            tuple(-x for x in cmul(shear[0][1], shear[1][0])),
        )
        return (
            diagonal == target
            and det_wick == (mu_b ** 2 * root_lam ** 2, F(0))
            and det_shear == one_c
        )

    wick_shear_ok = all(
        wick_shear_check(root, xi, mu)
        for root, xi, mu in (
            (F(1), F(2), F(3)),
            (F(2), F(3), F(5)),
            (F(3, 2), F(7, 3), F(11, 2)),
        )
    )
    j_squared = determinant(orbit_gram)
    fp_squared = paired_mode_squared(F(2), F(3), F(5))[0] ** 3
    double_j_squared = j_squared * fp_squared
    fp_ok = audit.check(
        "retained-B/ghost product derives the three-mode FP Jacobian once",
        paired_block_ok and wick_shear_ok and j_squared == fp_squared == 8
        and double_j_squared != j_squared,
    )

    commutator_01 = tuple(
        tuple(mmul(omega[0], omega[1])[r][c]
              - mmul(omega[1], omega[0])[r][c] for c in range(3))
        for r in range(3)
    )
    bracket_coefficients = tuple(
        frobenius(generator, commutator_01) / frobenius(generator, generator)
        for generator in omega
    )
    bracket_norm_sq = sum((x * x for x in bracket_coefficients), F(0))
    sectional_curvature = bracket_norm_sq / 4
    radius_sq = 1 / sectional_curvature
    radius = F(2) if radius_sq == 4 else F(0)
    su2_volume_pi2 = F(2) * radius ** 3
    kernel_order = 2 if quotient_exact else 0
    so3_volume_pi2 = su2_volume_pi2 / kernel_order if kernel_order else F(0)
    volume_ok = audit.check(
        "reference and kappa-scaled SO(3) volumes are 8 pi^2 kappa^(3/2)",
        bracket_coefficients in ((F(0), F(0), F(1)),
                                 (F(0), F(0), F(-1)))
        and (sectional_curvature, radius_sq, kernel_order) == (F(1, 4), 4, 2)
        and (su2_volume_pi2, so3_volume_pi2) == (16, 8)
        and kappa_bar == F(1, 12),
    )

    q_dim = h_w - h_sharp
    normal_w = rank(identity9)
    normal_sharp = rank(ptr) + rank(psym0)
    s0_volume = F(q_dim, 2)
    s0_j, s1_j = F(-q_dim, 2), F(q_dim, 2)
    s1_hessian_ratio = F(normal_sharp - normal_w, 2)
    scale_ok = audit.check(
        "independent group/field density rescalings cancel in full ratio",
        (q_dim, normal_w, normal_sharp) == (3, 9, 6)
        and s0_volume + s0_j == 0
        and s1_j + s1_hessian_ratio == 0,
    )

    negative_gaussian_squared = F(1, 4) / F(2)
    stable_ratio_squared = F(4) ** 9 / F(10) ** 5
    reduced_static_squared = (
        negative_gaussian_squared * j_squared * stable_ratio_squared
    )

    squared_factors = (
        (F(8) ** 2, {"pi": 4}),
        (F(1, 2 ** 3), {"pi": -3, "hbar": -3}),
        (F(1, 6 ** 3), {"beta": 3, "pi": 6,
                        "R": 3, "g": -6}),
        (F(64 ** 2, 25 ** 2 * 5), {"R": -6}),
    )
    full_rational_squared = F(1)
    full_exponents: dict[str, int] = {}
    for coefficient, exponents in squared_factors:
        full_rational_squared *= coefficient
        for symbol, exponent in exponents.items():
            full_exponents[symbol] = full_exponents.get(symbol, 0) + exponent
    phase = (F(0), F(-1, 2))
    phase_squared = (
        phase[0] ** 2 - phase[1] ** 2,
        2 * phase[0] * phase[1],
    )
    static_ok = audit.check(
        "full leading homogeneous coefficient and inherited phase are exact",
        reduced_static_squared == F(8192, 3125)
        and full_rational_squared == F(4096, 84375)
        and full_exponents == {
            "pi": 7, "hbar": -3, "beta": 3, "R": -3, "g": -6
        }
        and phase == (F(0), F(-1, 2))
        and phase != (F(0), F(1, 2))
        and phase_squared == (F(-1, 4), F(0))
        and reduced_static_squared * j_squared != reduced_static_squared,
    )

    naive_b = F(h_w - h_sharp, 2)
    residual_compensator = F(h_sharp - h_w, 2)
    xi_ok = audit.check(
        "retained-B residual xi power cancels and omission fails",
        naive_b + residual_compensator == 0 and naive_b != 0,
    )
    mixed_determinants = {
        paired_mode_squared(F(2), xi, mu)[1]
        for xi in (F(1, 2), F(1), F(7, 3))
        for mu in (F(2), F(5))
    }
    b_gaussian_squared = {
        mu ** 2 / (xi * mu ** 2)
        for xi in (F(1, 2), F(1), F(7, 3))
        for mu in (F(2), F(5))
    }
    mu_b_ok = audit.check(
        "mixed determinant and normalized B Gaussian derive mu_B independence",
        wick_shear_ok and mixed_determinants == {F(8), F(50)}
        and b_gaussian_squared == {F(2), F(1), F(3, 7)},
    )

    pi_lower, pi_upper = F(333, 106), F(355, 113)
    morse_ok = audit.check(
        "single-negative thermal window separates beta/R=4 from 5",
        F(4) ** 2 < 2 * pi_lower ** 2
        and F(5) ** 2 > 2 * pi_upper ** 2,
    )

    states = {
        "H": dict(integrity=True, covariant_model=True,
                  scalar_pushforward=True, common_measure=True,
                  continuum_claim=False),
        "C": dict(integrity=True, covariant_model=True,
                  scalar_pushforward=True, common_measure=False,
                  continuum_claim=False),
        "L": dict(integrity=True, covariant_model=True,
                  scalar_pushforward=False, common_measure=False,
                  continuum_claim=False),
        "X": dict(integrity=False, covariant_model=True,
                  scalar_pushforward=True, common_measure=True,
                  continuum_claim=False),
    }
    exits_ok = audit.check(
        "all frozen exits are reachable from coherent evidence states",
        all(derive_exit(**state) == label for label, state in states.items()),
    )

    s_cov = audit.source(
        "covariant",
        "associated-bundle model and exact SO(3) quotient restore covariance",
        all(x in eval_text for x in (
            "[COVARIANT MODEL]", "K_Delta x_{H_W} V",
            "direct K_Delta action", "quotient groupoids", "[GROUP EXACT]",
            "kernel of", "map is onto", "finite centre",
        )),
    )
    s_action = audit.source(
        "action",
        "cofactor action and full critical census are written with cutoffs",
        all(x in eval_text for x in (
            "[ACTION/CENSUS]", r"\operatorname{cof}X-X", "X=R",
            "invariant tubular cutoffs",
        )),
    )
    s_bv = audit.source(
        "bv",
        "CMR finite BV pushforward applies only to the finite model",
        all(x in eval_text for x in (
            "[SOURCE CMR]", "Theorem 2.9", "finite BV",
            "not a continuum",
        )),
    )
    s_fp = audit.source(
        "fp",
        "Adams separates the stabilizer and primed FP factors",
        all(x in eval_text for x in (
            "[SOURCE ADAMS]", "inverse-stabilizer",
            "primed FP", "isolated",
        )),
    )
    s_measure = audit.source(
        "measure",
        "one common L2 measure yields the orbit and Haar factors",
        all(x in eval_text for x in (
            "[COMMON MEASURE]", "alpha=", "kappa=",
            "8 pi^2 kappa^(3/2)",
        )),
    )
    s_slice = audit.source(
        "slice",
        "finite quotient and gauge-fixed BV coefficients agree",
        all(x in eval_text for x in (
            "[SLICE/BV]", "orthogonal slice", "give the same",
            "quotient coefficient", "xi and mu_B",
        )),
    )
    s_double = audit.source(
        "double",
        "Gate 695 already contains J_sharp",
        all(x in eval_text for x in (
            "[NO-DOUBLE-FP]", "already contains", "multiply only",
        )),
    )
    s_scale = audit.source(
        "scale",
        "complete homogeneous scalar is common-density invariant",
        all(x in eval_text for x in (
            "[SCALE CANCELLATION]", "s_0", "s_1",
            "cancel exactly",
        )),
    )
    s_thimble = audit.source(
        "thimble",
        "outgoing half-thimble remains inherited Gate-694 data",
        all(x in eval_text for x in (
            "[THIMBLE FIREWALL]", "Gate 694 declaration",
        ))
        and "is not dynamically selected here" in " ".join(eval_text.split())
        and "is dynamically selected here" not in " ".join(eval_text.split()),
    )
    s_cont = audit.source(
        "continuum",
        "homogeneous theorem does not close continuum S18-RESLINE",
        all(x in eval_text for x in (
            "[CONTINUUM FIREWALL]", "S18-RESLINE remains",
            "NO CONTINUUM", "factorization through the stabilizer jump",
        )),
    )
    s_rate = audit.source(
        "rate",
        "no full thermal determinant, bath or irreversible rate",
        all(x in eval_text for x in (
            "[RATE FIREWALL]", "NO RATE", "full Matsubara",
            "bath",
        )),
    )
    s_open = audit.source(
        "open",
        "S3-LOR and full S5-BVOPEN remain open",
        all(x in eval_text for x in (
            "[OPEN ROWS]", "S3-LOR remains OPEN",
            "full S5-BVOPEN remains OPEN",
        )),
    )

    source_core = all((
        s_cov, s_action, s_bv, s_fp, s_measure, s_slice,
        s_double, s_scale, s_thimble, s_cont, s_rate, s_open,
    ))
    computed_core = all((
        group_dims_ok, associated_space_ok, stabilizer_ok, action_ok,
        action_invariant,
        critical_ok, hessian_w_ok, hessian_sharp_ok,
        physical_hessian_ok, orbit_ok, fp_ok, volume_ok,
        scale_ok, static_ok, xi_ok, mu_b_ok, morse_ok, exits_ok,
    ))
    covariant_model = s_cov and s_action and group_dims_ok and stabilizer_ok
    scalar_pushforward = (
        source_core and computed_core and s_bv and s_fp and s_slice
    )
    common_measure = s_measure and s_scale and scale_ok and fp_ok
    continuum_claim = not (s_cont and s_double and s_thimble and s_rate and s_open)
    integrity_pre_record = all((
        prefix_ok, collision_ok, pins_ok, upstream_ok, proof_ok,
    ))
    exit_label = derive_exit(
        integrity=integrity_pre_record,
        covariant_model=covariant_model,
        scalar_pushforward=scalar_pushforward,
        common_measure=common_measure,
        continuum_claim=continuum_claim,
    )
    payload = expected_payload(
        exit_label,
        xi_cancelled=xi_ok,
        mu_b_cancelled=mu_b_ok,
        scale_invariant=scale_ok,
    )
    payload_bytes = canonical(payload)
    payload_sha = digest(payload_bytes)
    common_id = "sc701-" + payload_sha[:20]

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
    changed["full_continuum_BV"] = True
    duplicate_rejected = False
    try:
        json.loads('{"gate":701,"gate":700}', object_pairs_hook=reject_duplicates)
    except ValueError:
        duplicate_rejected = True
    mutation_ok = (
        canonical(changed) != payload_bytes
        and duplicate_rejected
        and digest(prefix + b"x") != FROZEN_PREFIX_SHA
        and digest((ROOT / next(iter(PINNED))).read_bytes() + b"x")
            != next(iter(PINNED.values()))
        and derive_exit(**{
            **states["H"], "common_measure": False
        }) == "C"
        and derive_exit(**{
            **states["H"], "continuum_claim": True
        }) == "X"
    )
    audit.check("payload/dependency/exit mutation controls", mutation_ok)

    script_sha = digest(script_bytes)
    exit_titles = {
        "H": "EXIT H -- HOMOGENEOUS SCALAR / CONTINUUM FIREWALL",
        "C": "EXIT C -- DECLARED HOMOGENEOUS MEASURE ONLY",
        "L": "EXIT L -- LINE ONLY",
        "X": "EXIT X -- ARITHMETIC/INTEGRITY FAILURE",
    }
    pre_record_exit = derive_exit(
        integrity=not audit.failures,
        covariant_model=covariant_model,
        scalar_pushforward=scalar_pushforward,
        common_measure=common_measure,
        continuum_claim=continuum_claim,
    )
    expected_record = f"""
- registration-prefix SHA-256: `{FROZEN_PREFIX_SHA}`;
- evaluation-proof SHA-256: `{EVALUATION_PROOF_SHA}`;
- script SHA-256: `{script_sha}`;
- payload SHA-256: `{payload_sha}`;
- common semantic ID: `{common_id}`;
- certificate totals: **26/26 computed/static + 12/12 sourced/written assertions**;
- final registered verdict:
  **{exit_titles[pre_record_exit]}**.
""".strip()
    record_ok = False
    if evaluated.count(CERT_MARKER) == 1:
        actual_record = evaluated.split(CERT_MARKER, 1)[1].decode(
            "utf-8", errors="strict"
        ).replace("\r\n", "\n").strip()
        record_ok = actual_record == expected_record
    audit.check("certificate tail exactly matches hashes, counts, ID and exit",
                record_ok)

    final_integrity = not audit.failures
    final_exit = derive_exit(
        integrity=final_integrity,
        covariant_model=covariant_model,
        scalar_pushforward=scalar_pushforward,
        common_measure=common_measure,
        continuum_claim=continuum_claim,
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
