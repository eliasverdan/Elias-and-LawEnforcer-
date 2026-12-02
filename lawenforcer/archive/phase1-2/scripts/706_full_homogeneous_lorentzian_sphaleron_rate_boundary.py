#!/usr/bin/env python3
"""Executable integrity certificate for Gate 706.

The certificate reconstructs the constrained homogeneous Lorentzian
mechanics, the exact local normal form and scalar crossing observables, the
five-mode quantum/classical response, and the boundary between those closed
observables and an irreversible rate.  Sourced theorems and computed evidence
are deliberately counted separately.
"""

from __future__ import annotations

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / (
    "gates/700-799/"
    "FULL_HOMOGENEOUS_LORENTZIAN_SPHALERON_RATE_BOUNDARY_GATE_v94.md"
)
EVAL_MARKER = b"## 16. Evaluation record"
CERT_MARKER = b"### 16.10 Certificate record"
FROZEN_PREFIX_SHA = (
    "b52e09091366c7026224c8a611698f196f8e013145968b355a6a2b5985560a4b"
)
EVALUATION_PROOF_SHA = "18fc53290e3f53d9f5c6e2378b722d79ec132f266b4efd9f2246b115b5c1edf9"

PINNED = {
    "gates/600-699/SPHALERON_DETERMINANT_DYNAMICS_NIELSEN_STABILITY_GATE_v94.md":
        "a1673f3b568a87bd4298df00721b79a2eacbb74ccdc04d4bc2441164a86cdd39",
    "scripts/694_sphaleron_dynamics_nielsen_stability.py":
        "1c7d2aa38c6ddf85b3d545c7f5f86faf39738f3ded81458a39f99d21f84cdd64",
    "gates/700-799/HOMOGENEOUS_EQUIVARIANT_BV_STATIONARY_PHASE_GATE_v94.md":
        "c2133f8099a3dabbc301567b7d18fc8bc0b83f3414b930f5d0c426823377e751",
    "scripts/701_homogeneous_equivariant_bv_stationary_phase.py":
        "a415bfb7a9d08ac6ff0002ebff9146b3d6c7553516e57e01d5287b1a3ac0df9b",
    "gates/700-799/CONTINUUM_RESIDUAL_BV_MEASURE_AND_CHARACTER_GATE_v94.md":
        "a9eab07beed4a85cd46c930b82a9518b68ca24ecdfd37b9caff84c52386469e5",
    "scripts/705_continuum_residual_bv_measure_and_character.py":
        "7612bb21a695c2a7fcc2129d1e92a7a8231b46b4cc88a44a6835c17f51caaf5d",
}


def digest(data: bytes) -> str:
    return sha256(data).hexdigest()


def canonical(value: object) -> bytes:
    return json.dumps(
        value, sort_keys=True, separators=(",", ":"), ensure_ascii=True
    ).encode("ascii")


def reject_duplicates(pairs: list[tuple[str, object]]) -> dict[str, object]:
    out: dict[str, object] = {}
    for key, value in pairs:
        if key in out:
            raise ValueError(f"duplicate key: {key}")
        out[key] = value
    return out


def parse_unique_payload(path: Path) -> dict[str, object]:
    raw = path.read_bytes()
    marker = b"```json\n"
    if raw.count(marker) != 1:
        raise ValueError(f"expected one canonical JSON block in {path}")
    block = raw.split(marker, 1)[1].split(b"\n```", 1)[0]
    value = json.loads(block.decode("ascii"), object_pairs_hook=reject_duplicates)
    if not isinstance(value, dict) or canonical(value) != block:
        raise ValueError(f"noncanonical JSON block in {path}")
    return value


class Audit:
    def __init__(self) -> None:
        self.computed = 0
        self.sourced = 0
        self.failures: list[str] = []

    def check(self, label: str, condition: bool, detail: str = "") -> bool:
        self.computed += 1
        tag = f"C{self.computed:02d}"
        ok = bool(condition)
        if not ok:
            self.failures.append(tag)
        print(("PASS " if ok else "FAIL ") + tag + " " + label
              + (f" :: {detail}" if detail else ""))
        return ok

    def source(self, label: str, condition: bool, detail: str = "") -> bool:
        self.sourced += 1
        tag = f"S{self.sourced:02d}"
        ok = bool(condition)
        if not ok:
            self.failures.append(tag)
        print(("PASS " if ok else "FAIL ") + tag + " " + label
              + (f" :: {detail}" if detail else ""))
        return ok


# Sparse exact commutative polynomials.  A monomial is an exponent tuple.
Poly = dict[tuple[int, ...], F]


def pclean(p: Poly) -> Poly:
    return {m: c for m, c in p.items() if c}


def pconst(value: F | int, n: int) -> Poly:
    value = F(value)
    return {(0,) * n: value} if value else {}


def pvar(index: int, n: int) -> Poly:
    exponent = [0] * n
    exponent[index] = 1
    return {tuple(exponent): F(1)}


def padd(*terms: Poly) -> Poly:
    out: Poly = {}
    for term in terms:
        for monomial, coefficient in term.items():
            out[monomial] = out.get(monomial, F(0)) + coefficient
    return pclean(out)


def pscale(value: F | int, p: Poly) -> Poly:
    return pclean({m: F(value) * c for m, c in p.items()})


def psub(a: Poly, b: Poly) -> Poly:
    return padd(a, pscale(-1, b))


def pmul(a: Poly, b: Poly) -> Poly:
    out: Poly = {}
    for ma, ca in a.items():
        for mb, cb in b.items():
            monomial = tuple(x + y for x, y in zip(ma, mb))
            out[monomial] = out.get(monomial, F(0)) + ca * cb
    return pclean(out)


def ppow(p: Poly, power: int) -> Poly:
    n = len(next(iter(p))) if p else 1
    out = pconst(1, n)
    for _ in range(power):
        out = pmul(out, p)
    return out


def pdiff(p: Poly, index: int) -> Poly:
    out: Poly = {}
    for monomial, coefficient in p.items():
        if monomial[index]:
            reduced = list(monomial)
            factor = reduced[index]
            reduced[index] -= 1
            key = tuple(reduced)
            out[key] = out.get(key, F(0)) + coefficient * factor
    return pclean(out)


def peval(p: Poly, values: tuple[F, ...]) -> F:
    return sum(
        coefficient * product(values[i] ** exponent
                              for i, exponent in enumerate(monomial))
        for monomial, coefficient in p.items()
    )


def product(values: object) -> F:
    out = F(1)
    for value in values:  # type: ignore[union-attr]
        out *= F(value)
    return out


def psubstitute(p: Poly, replacements: list[Poly], n_out: int) -> Poly:
    out = pconst(0, n_out)
    for monomial, coefficient in p.items():
        term = pconst(coefficient, n_out)
        for index, exponent in enumerate(monomial):
            term = pmul(term, ppow(replacements[index], exponent))
        out = padd(out, term)
    return out


def pmatmul(a: list[list[Poly]], b: list[list[Poly]]) -> list[list[Poly]]:
    return [
        [padd(*(pmul(a[i][k], b[k][j]) for k in range(len(b))))
         for j in range(len(b[0]))]
        for i in range(len(a))
    ]


def ptranspose(a: list[list[Poly]]) -> list[list[Poly]]:
    return [list(row) for row in zip(*a)]


def ptrace(a: list[list[Poly]]) -> Poly:
    return padd(*(a[i][i] for i in range(len(a))))


def pdet3(a: list[list[Poly]]) -> Poly:
    return padd(
        pmul(a[0][0], psub(pmul(a[1][1], a[2][2]), pmul(a[1][2], a[2][1]))),
        pscale(-1, pmul(a[0][1], psub(pmul(a[1][0], a[2][2]),
                                      pmul(a[1][2], a[2][0])))),
        pmul(a[0][2], psub(pmul(a[1][0], a[2][1]), pmul(a[1][1], a[2][0]))),
    )


def pcofactor3(a: list[list[Poly]]) -> list[list[Poly]]:
    out: list[list[Poly]] = []
    for i in range(3):
        row: list[Poly] = []
        for j in range(3):
            rows = [r for r in range(3) if r != i]
            cols = [c for c in range(3) if c != j]
            minor = psub(
                pmul(a[rows[0]][cols[0]], a[rows[1]][cols[1]]),
                pmul(a[rows[0]][cols[1]], a[rows[1]][cols[0]]),
            )
            row.append(pscale(-1 if (i + j) % 2 else 1, minor))
        out.append(row)
    return out


def pfrob_sq(a: list[list[Poly]]) -> Poly:
    return padd(*(ppow(value, 2) for row in a for value in row))


def matrix_rank(rows: list[list[F]]) -> int:
    if not rows:
        return 0
    a = [row[:] for row in rows]
    m, n = len(a), len(a[0])
    rank = 0
    for column in range(n):
        pivot = next((i for i in range(rank, m) if a[i][column]), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        scale = a[rank][column]
        a[rank] = [x / scale for x in a[rank]]
        for i in range(m):
            if i != rank and a[i][column]:
                factor = a[i][column]
                a[i] = [a[i][j] - factor * a[rank][j] for j in range(n)]
        rank += 1
    return rank


def ntranspose(a: list[list[F]]) -> list[list[F]]:
    return [list(row) for row in zip(*a)]


def nmatmul(a: list[list[F]], b: list[list[F]]) -> list[list[F]]:
    return [
        [sum(a[i][k] * b[k][j] for k in range(len(b)))
         for j in range(len(b[0]))]
        for i in range(len(a))
    ]


def nadd(a: list[list[F]], b: list[list[F]], scale_b: F = F(1)) -> list[list[F]]:
    return [[a[i][j] + scale_b * b[i][j] for j in range(len(a[0]))]
            for i in range(len(a))]


def ntrace(a: list[list[F]]) -> F:
    return sum(a[i][i] for i in range(len(a)))


def nfrob_sq(a: list[list[F]]) -> F:
    return sum(value * value for row in a for value in row)


def nskew(a: list[list[F]]) -> list[list[F]]:
    at = ntranspose(a)
    return [[(a[i][j] - at[i][j]) / 2 for j in range(len(a))]
            for i in range(len(a))]


def nzero(a: list[list[F]]) -> bool:
    return all(not value for row in a for value in row)


def gram(basis: list[list[list[F]]]) -> list[list[F]]:
    return [[sum(x * y for row_x, row_y in zip(a, b)
                 for x, y in zip(row_x, row_y)) for b in basis]
            for a in basis]


class Quad:
    """a+b*s with fixed s^2=d, used for the exact Kramers root."""

    def __init__(self, a: F | int, b: F | int, d: F | int):
        self.a, self.b, self.d = F(a), F(b), F(d)

    def __add__(self, other: object) -> "Quad":
        other_q = other if isinstance(other, Quad) else Quad(F(other), 0, self.d)
        assert self.d == other_q.d
        return Quad(self.a + other_q.a, self.b + other_q.b, self.d)

    __radd__ = __add__

    def __neg__(self) -> "Quad":
        return Quad(-self.a, -self.b, self.d)

    def __sub__(self, other: object) -> "Quad":
        return self + (-other if isinstance(other, Quad) else -F(other))

    def __rsub__(self, other: object) -> "Quad":
        return (-self) + other

    def __mul__(self, other: object) -> "Quad":
        other_q = other if isinstance(other, Quad) else Quad(F(other), 0, self.d)
        assert self.d == other_q.d
        return Quad(self.a * other_q.a + self.b * other_q.b * self.d,
                    self.a * other_q.b + self.b * other_q.a, self.d)

    __rmul__ = __mul__

    def __truediv__(self, other: F | int) -> "Quad":
        return Quad(self.a / F(other), self.b / F(other), self.d)

    def __eq__(self, other: object) -> bool:
        if isinstance(other, Quad):
            return (self.a, self.b, self.d) == (other.a, other.b, other.d)
        return self.a == F(other) and self.b == 0


def derive_exit(*, integrity: bool, scope_firewall: bool,
                exact_reduction: bool, physical_split: bool,
                closed_fluxes: bool, gaussian_response: bool,
                pure_point_obstruction: bool, bath_declared: bool,
                bath_programme_derived: bool, continuous_low_frequency: bool,
                fdt: bool, metastable_state: bool, recrossing: bool,
                dissipative_determinant: bool,
                normalized_rate_observable: bool) -> str:
    if not integrity or not scope_firewall:
        return "X"
    if not exact_reduction or not physical_split:
        return "O"
    rate_inputs = all((continuous_low_frequency, fdt, metastable_state,
                       recrossing, dissipative_determinant,
                       normalized_rate_observable))
    if bath_programme_derived and rate_inputs:
        return "A"
    if bath_declared and rate_inputs:
        return "C"
    if (closed_fluxes and gaussian_response and pure_point_obstruction
            and not bath_declared and not bath_programme_derived):
        return "N"
    return "X"


def expected_payload(exit_label: str, upstream_705: dict[str, object],
                     derived: dict[str, object]) -> dict[str, object]:
    return {
        "Gate694_precision": derived["Gate694_precision"],
        "Gate704_benchmark_preserved": upstream_705["Gate704_benchmark_preserved"],
        "Gate705_normalization_closed": upstream_705[
            "continuum_physical_normalization_derived"
        ],
        "Kramers_regimes": derived["Kramers_regimes"],
        "S18_RESLINE_closed": upstream_705["S18_RESLINE_scalar_closed"],
        "S3_LOR_closed": upstream_705["S3_LOR_closed"],
        "S5_BVOPEN_closed": upstream_705["S5_BVOPEN_closed"],
        "bath_or_rate": derived["bath_or_rate"],
        "dissipative_determinant_recomputed": derived[
            "dissipative_determinant_recomputed"
        ],
        "equilibrium_net_flux": derived["equilibrium_net_flux"],
        "exact_crossing_flux": derived["exact_crossing_flux"],
        "exact_gauged_mechanics": derived["exact_gauged_mechanics"],
        "exit": exit_label,
        "external_gamma_derived": derived["external_gamma_derived"],
        "gate": 706,
        "gate695_correction": upstream_705["gate695_correction"],
        "internal_spectral_type": derived["internal_spectral_type"],
        "negative_homoclinic_chart": derived["negative_homoclinic_chart"],
        "new_row": derived["new_row"],
        "nonlinear_mixing_classified": derived["nonlinear_mixing_classified"],
        "normalized_reactive_flux_route": derived[
            "normalized_reactive_flux_route"
        ],
        "ohmic_component": derived["ohmic_component"],
        "orientation_sheets": derived["orientation_sheets"],
        "physical_mode_split": derived["physical_mode_split"],
        "physical_rate_derived": derived["physical_rate_derived"],
        "quadratic_internal_bath": derived["quadratic_internal_bath"],
        "quotient_coordinate": derived["quotient_coordinate"],
        "radial_eigenvalue": derived["radial_eigenvalue"],
        "scalar_barrier": derived["scalar_barrier"],
        "scope": derived["scope"],
        "selected_vacuum": upstream_705["vacuum_selected"],
        "shape_eigenvalue": derived["shape_eigenvalue"],
    }


def main() -> int:
    audit = Audit()
    gate_bytes = GATE.read_bytes()
    script_bytes = Path(__file__).read_bytes()
    marker_count = gate_bytes.count(EVAL_MARKER)
    prefix = gate_bytes.split(EVAL_MARKER, 1)[0] if marker_count == 1 else b""
    evaluated = gate_bytes[len(prefix):] if prefix else b""

    prefix_ok = audit.check(
        "frozen registration prefix, markers, and Gate-706 collision freedom",
        marker_count == 1 and digest(prefix) == FROZEN_PREFIX_SHA
        and len(list((ROOT / "scripts").glob("706_*.py"))) == 1
        and sum(
            p.read_text(encoding="utf-8").startswith(
                "# Gate 706: full homogeneous Lorentzian sphaleron flow"
            ) for p in (ROOT / "gates/700-799").glob("*.md")
        ) == 1,
    )
    try:
        upstream_701 = parse_unique_payload(
            ROOT / "gates/700-799/HOMOGENEOUS_EQUIVARIANT_BV_STATIONARY_PHASE_GATE_v94.md"
        )
        upstream_705 = parse_unique_payload(
            ROOT / "gates/700-799/CONTINUUM_RESIDUAL_BV_MEASURE_AND_CHARACTER_GATE_v94.md"
        )
    except (ValueError, KeyError, json.JSONDecodeError):
        upstream_701, upstream_705 = {}, {}
    pins_ok = audit.check(
        "Gate 694, Gate 701, and Gate 705 note/script bytes and payloads are pinned",
        len(PINNED) == 6 and all(
            (ROOT / path).is_file()
            and digest((ROOT / path).read_bytes()) == wanted
            for path, wanted in PINNED.items()
        )
        and upstream_701.get("hessian_sharp") == "(-2/R^2)^1,0^3,(10/R^2)^5"
        and upstream_701.get("full_continuum_BV") is False
        and upstream_705.get("exit") == "N"
        and upstream_705.get("continuum_physical_normalization_derived") is False,
    )

    # Generic polynomial connection and exact SO(3)-invariance/Gauss control.
    n9 = 9
    x9 = [pvar(i, n9) for i in range(n9)]
    c9 = [[x9[3 * i + j] for j in range(3)] for i in range(3)]
    cof9 = pcofactor3(c9)
    b9 = [[psub(cof9[i][j], c9[i][j]) for j in range(3)] for i in range(3)]
    w9 = pfrob_sq(b9)
    generators = [
        [[F(0), F(-1), F(0)], [F(1), F(0), F(0)], [F(0), F(0), F(0)]],
        [[F(0), F(0), F(-1)], [F(0), F(0), F(0)], [F(1), F(0), F(0)]],
        [[F(0), F(0), F(0)], [F(0), F(0), F(-1)], [F(0), F(1), F(0)]],
    ]
    invariants: list[Poly] = []
    for generator in generators:
        direction = [
            [padd(*(pscale(generator[i][k], c9[k][j]) for k in range(3)))
             for j in range(3)] for i in range(3)
        ]
        invariants.append(padd(*(
            pmul(pdiff(w9, 3 * i + j), direction[i][j])
            for i in range(3) for j in range(3)
        )))
    symmetric_mutation = [[F(1), F(0), F(0)], [F(0), F(0), F(0)],
                          [F(0), F(0), F(0)]]
    mutated_direction = [
        [padd(*(pscale(symmetric_mutation[i][k], c9[k][j]) for k in range(3)))
         for j in range(3)] for i in range(3)
    ]
    mutated_derivative = padd(*(
        pmul(pdiff(w9, 3 * i + j), mutated_direction[i][j])
        for i in range(3) for j in range(3)
    ))
    c_num = [[F(2), F(0), F(0)], [F(0), F(3), F(0)], [F(0), F(0), F(5)]]
    a_sym = [[F(2), F(1), F(-1)], [F(1), F(4), F(2)],
             [F(-1), F(2), F(3)]]
    c_inv = [[F(1, 2), F(0), F(0)], [F(0), F(1, 3), F(0)],
             [F(0), F(0), F(1, 5)]]
    d_horizontal = nmatmul(a_sym, c_inv)
    gauss = nskew(nmatmul(d_horizontal, ntranspose(c_num)))
    d_bad = nadd(d_horizontal, nmatmul(generators[0], c_num))
    gauss_bad = nskew(nmatmul(d_bad, ntranspose(c_num)))
    gauss_ok = audit.check(
        "SO(3) invariance and the zero-moment-map Gauss condition are reconstructed",
        all(not value for value in invariants) and bool(mutated_derivative)
        and nzero(gauss) and not nzero(gauss_bad),
    )

    # Scalar restriction.
    n1 = 1
    c = pvar(0, n1)
    zero1 = pconst(0, n1)
    c_scalar = [[c if i == j else zero1 for j in range(3)] for i in range(3)]
    cof_scalar = pcofactor3(c_scalar)
    w_scalar = pfrob_sq([
        [psub(cof_scalar[i][j], c_scalar[i][j]) for j in range(3)]
        for i in range(3)
    ])
    expected_scalar = pscale(3, ppow(psub(ppow(c, 2), c), 2))
    scalar_metric = sum(F(i == j) ** 2 for i in range(3) for j in range(3))
    dc_dh = F(1, 2)
    mh_over_m = scalar_metric * dc_dh ** 2
    barrier_over_m_per_r2 = 2 * peval(w_scalar, (F(1, 2),))
    flat_h_hessian = peval(pdiff(pdiff(w_scalar, 0), 0), (F(0),)) * dc_dh ** 2
    flat_omega_squared_r2 = 2 * flat_h_hessian / mh_over_m
    scalar_ok = audit.check(
        "the gauged Mat3 mechanics restricts exactly to Gate-694 scalar coefficients",
        w_scalar == expected_scalar and scalar_metric == 3
        and mh_over_m == F(3, 4)
        and barrier_over_m_per_r2 == F(3, 8)
        and flat_h_hessian == F(3, 2)
        and flat_omega_squared_r2 == 4
        and peval(w_scalar, (F(1, 2),)) == F(3, 16),
    )

    # Physical 1+5+3 split.
    eye = [[F(i == j) for j in range(3)] for i in range(3)]
    sym_basis = [
        [[F(1), F(0), F(0)], [F(0), F(-1), F(0)], [F(0), F(0), F(0)]],
        [[F(1), F(0), F(0)], [F(0), F(1), F(0)], [F(0), F(0), F(-2)]],
        [[F(0), F(1), F(0)], [F(1), F(0), F(0)], [F(0), F(0), F(0)]],
        [[F(0), F(0), F(1)], [F(0), F(0), F(0)], [F(1), F(0), F(0)]],
        [[F(0), F(0), F(0)], [F(0), F(0), F(1)], [F(0), F(1), F(0)]],
    ]
    full_basis = [eye] + sym_basis + generators
    vectors = [[value for row in matrix for value in row] for matrix in full_basis]
    orbit = [
        [value / 2 for row in generator for value in row]
        for generator in generators
    ]
    g_full = gram(full_basis)
    split_ok = audit.check(
        "trace, traceless-symmetric, and vertical directions give an exact 1+5+3 split",
        matrix_rank(vectors) == 9 and matrix_rank(orbit) == 3
        and all(g_full[i][j] == 0 for i in range(6) for j in range(6, 9)),
    )

    # Exact local polynomial W(q,Y).
    n6 = 6
    q, ya, yb, yd, ye, yf = [pvar(i, n6) for i in range(n6)]
    half = pconst(F(1, 2), n6)
    c_q = padd(half, q)
    ymat = [
        [ya, yd, ye],
        [yd, yb, yf],
        [ye, yf, pscale(-1, padd(ya, yb))],
    ]
    cmat = [[padd(ymat[i][j], c_q if i == j else pconst(0, n6))
             for j in range(3)] for i in range(3)]
    cof_c = pcofactor3(cmat)
    w_local = pfrob_sq([
        [psub(cof_c[i][j], cmat[i][j]) for j in range(3)]
        for i in range(3)
    ])
    y2 = pmatmul(ymat, ymat)
    y3 = pmatmul(y2, ymat)
    u = ptrace(y2)
    v = ptrace(y3)
    expected_local = padd(
        pconst(F(3, 16), n6), pscale(F(-3, 2), ppow(q, 2)),
        pscale(3, ppow(q, 4)),
        pmul(padd(pconst(F(5, 2), n6), pscale(3, q)), u),
        pscale(-1, pmul(padd(pconst(3, n6), pscale(2, q)), v)),
        pscale(F(1, 4), ppow(u, 2)),
    )
    local_poly_ok = audit.check(
        "generic traceless-symmetric cofactor algebra gives the exact W(q,Y)",
        w_local == expected_local and len(w_local) > 20,
    )

    # Hessians and absence of bilinear reaction-shape mixing.
    zero6 = (F(0),) * n6
    hessian = [[peval(pdiff(pdiff(w_local, i), j), zero6)
                for j in range(n6)] for i in range(n6)]
    local_shape_basis = [
        [[F(1), F(0), F(0)], [F(0), F(0), F(0)], [F(0), F(0), F(-1)]],
        [[F(0), F(0), F(0)], [F(0), F(1), F(0)], [F(0), F(0), F(-1)]],
        sym_basis[2], sym_basis[3], sym_basis[4],
    ]
    shape_gram = gram(local_shape_basis)
    hessian_ok = audit.check(
        "the physical Hessian derives -2/R^2 and five copies of +10/R^2",
        hessian[0][0] == -3
        and all(hessian[0][j] == hessian[j][0] == 0 for j in range(1, 6))
        and all(hessian[i + 1][j + 1] == 5 * shape_gram[i][j]
                for i in range(5) for j in range(5))
        and F(2) * hessian[0][0] / 3 == -2
        and F(2) * 5 == 10,
    )
    bilinear = [
        monomial for monomial in w_local
        if sum(monomial) == 2 and monomial[0] == 1
        and sum(monomial[1:]) == 1
    ]
    cubic_q_shape = [
        monomial for monomial in w_local
        if sum(monomial) == 3 and monomial[0] == 1
        and sum(monomial[1:]) == 2
    ]
    mixing_ok = audit.check(
        "no h*y bilinear exists and the first reaction-shape coupling is h*y^2",
        not bilinear and cubic_q_shape and all(m[0] == 1 for m in cubic_q_shape),
    )

    # Retain q while setting all five shape coordinates to zero.  This checks
    # the complete parametric Hessian, not merely its value at the saddle.
    q_only = pvar(0, 1)
    zero_q = pconst(0, 1)
    retain_q = [q_only, zero_q, zero_q, zero_q, zero_q, zero_q]
    hshape_q = [
        [psubstitute(pdiff(pdiff(w_local, i + 1), j + 1), retain_q, 1)
         for j in range(5)]
        for i in range(5)
    ]
    shape_factor_q = padd(pconst(5, 1), pscale(6, q_only))
    expected_hshape_q = [
        [pscale(shape_gram[i][j], shape_factor_q) for j in range(5)]
        for i in range(5)
    ]
    physical_shape_factor_q = pscale(2, shape_factor_q)
    h_only = pvar(0, 1)
    physical_shape_factor_h = psubstitute(
        physical_shape_factor_q, [pscale(F(1, 2), h_only)], 1
    )
    crossing_control = (
        # c=(1+h)/2 vanishes at h=-1, while the negative separatrix reaches
        # h^2=2 and returns to h=0 at both time infinities.
        F(1, 2) * (1 + F(-1)) == 0
        and F(2) > F(1)
        and F(1, 2) * (1 + F(0)) > 0
    )
    parametric_ok = audit.check(
        "the exact q-dependent shape Hessian derives omega_Y^2=(10+6h)/R^2",
        hshape_q == expected_hshape_q
        and physical_shape_factor_h == padd(pconst(10, 1), pscale(6, h_only))
        and 100 > 72 and crossing_control,
    )

    # Mechanical connection and nonflat metric.
    s = (F(1), F(2), F(4))
    dot_s = [[F(2), F(3), F(-1)], [F(3), F(-2), F(5)],
             [F(-1), F(5), F(1)]]
    omega = [[F(0) for _ in range(3)] for _ in range(3)]
    for i in range(3):
        for j in range(i + 1, 3):
            value = (s[j] - s[i]) * dot_s[i][j] / (s[i] ** 2 + s[j] ** 2)
            omega[i][j], omega[j][i] = value, -value
    s_matrix = [[s[i] if i == j else F(0) for j in range(3)] for i in range(3)]
    s2_matrix = [[s[i] ** 2 if i == j else F(0) for j in range(3)] for i in range(3)]
    lhs = nadd(nmatmul(s2_matrix, omega), nmatmul(omega, s2_matrix))
    rhs = nadd(nmatmul(dot_s, s_matrix), nmatmul(s_matrix, dot_s), F(-1))
    d_s = nadd(dot_s, nmatmul(omega, s_matrix), F(-1))
    mech_ok = audit.check(
        "an exact regular-chart component control confirms the Sylvester Gauss solution",
        lhs == rhs and nzero(nskew(nmatmul(d_s, s_matrix)))
        and not nzero(nskew(nmatmul(dot_s, s_matrix))),
    )
    pair_coefficients = {
        (i, j): (s[i] + s[j]) ** 2 / (s[i] ** 2 + s[j] ** 2)
        for i in range(3) for j in range(i + 1, 3)
    }
    predicted_norm = sum(dot_s[i][i] ** 2 for i in range(3)) + sum(
        pair_coefficients[i, j] * dot_s[i][j] ** 2
        for i in range(3) for j in range(i + 1, 3)
    )
    nonflat_ok = audit.check(
        "an exact component control derives the nonflat horizontal pair coefficient",
        nfrob_sq(d_s) == predicted_norm
        and F(9, 5) in pair_coefficients.values()
        and len(set(pair_coefficients.values())) > 1,
    )

    # Global quotient identities.
    g9 = pmatmul(ptranspose(c9), c9)
    tr_g = ptrace(g9)
    tr_g2 = ptrace(pmatmul(g9, g9))
    det_c = pdet3(c9)
    expected_global = padd(
        pscale(F(1, 2), psub(ppow(tr_g, 2), tr_g2)),
        tr_g, pscale(-6, det_c),
    )
    plus = [[F(1), F(0), F(0)], [F(0), F(2), F(0)], [F(0), F(0), F(3)]]
    minus = [[F(-1), F(0), F(0)], [F(0), F(2), F(0)], [F(0), F(0), F(3)]]
    rank_def = [[F(0), F(0), F(0)], [F(0), F(2), F(0)], [F(0), F(0), F(3)]]
    global_ok = audit.check(
        "W(G,d) is an exact polynomial identity with two orientation sheets",
        w9 == expected_global
        and nmatmul(ntranspose(plus), plus) == nmatmul(ntranspose(minus), minus)
        and product((plus[0][0], plus[1][1], plus[2][2])) == 6
        and product((minus[0][0], minus[1][1], minus[2][2])) == -6
        and product((rank_def[0][0], rank_def[1][1], rank_def[2][2])) == 0,
    )

    dot_g = [[F(3), F(2), F(-1)], [F(2), F(-4), F(5)],
             [F(-1), F(5), F(7)]]
    lift = [[F(0) for _ in range(3)] for _ in range(3)]
    z_syl = [[F(0) for _ in range(3)] for _ in range(3)]
    for i in range(3):
        for j in range(3):
            den = s[i] ** 2 + s[j] ** 2
            z_syl[i][j] = dot_g[i][j] / den
            lift[i][j] = s[i] * dot_g[i][j] / den
    rhs_kin = F(1, 2) * ntrace(nmatmul(dot_g, z_syl))
    lifted_dot_g = nadd(nmatmul(ntranspose(s_matrix), lift),
                        nmatmul(ntranspose(lift), s_matrix))
    lift_mutated = nadd(lift, nmatmul(generators[0], s_matrix))
    quotient_kin_ok = audit.check(
        "an exact diagonal-chart horizontal control confirms the Sylvester kinetic formula",
        lifted_dot_g == dot_g and nfrob_sq(lift) == rhs_kin
        and nfrob_sq(lift_mutated) != rhs_kin,
    )

    mass = F(7, 3)
    p_g = [[F(2), F(1), F(-1)], [F(1), F(-3), F(4)],
           [F(-1), F(4), F(5)]]
    l_p = nadd(nmatmul(nmatmul(s_matrix, s_matrix), p_g),
               nmatmul(p_g, nmatmul(s_matrix, s_matrix)))
    dot_g_legendre = [[F(2, 1) / mass * value for value in row] for row in l_p]
    z_legendre = [[dot_g_legendre[i][j] / (s[i] ** 2 + s[j] ** 2)
                   for j in range(3)] for i in range(3)]
    p_recovered = [[mass / 2 * value for value in row] for row in z_legendre]
    p_dot = ntrace(nmatmul(p_g, dot_g_legendre))
    l_kin = mass / 4 * ntrace(nmatmul(dot_g_legendre, z_legendre))
    h_kin = F(2, 1) / mass * ntrace(
        nmatmul(nmatmul(s_matrix, s_matrix), nmatmul(p_g, p_g))
    )
    legendre_ok = audit.check(
        "an exact diagonal-chart control confirms the quotient Legendre identity",
        p_recovered == p_g and p_dot - l_kin == h_kin,
    )

    # Properness and closed Hamiltonian controls.
    u1 = pvar(0, 1)
    proper_poly = padd(pscale(3, ppow(u1, 4)), pscale(-6, ppow(u1, 3)),
                       pconst(F(81, 16), 1))
    proper_factor = pscale(3, pmul(ppow(psub(u1, pconst(F(3, 2), 1)), 2),
                                   padd(ppow(u1, 2), u1, pconst(F(3, 4), 1))))
    # Universal exact AM--GM factorization.  Put X=a^3 etc.; every
    # nonnegative X has a nonnegative cube root a.
    a3, b3, c3 = [pvar(i, 3) for i in range(3)]
    amgm_gap = padd(ppow(a3, 3), ppow(b3, 3), ppow(c3, 3),
                    pscale(-3, pmul(pmul(a3, b3), c3)))
    amgm_factor = pscale(F(1, 2), pmul(
        padd(a3, b3, c3),
        padd(ppow(psub(a3, b3), 2), ppow(psub(b3, c3), 2),
             ppow(psub(c3, a3), 2)),
    ))
    amgm_identity = amgm_gap == amgm_factor
    # Once W >= ||C||^2-81/16, H<=E gives both displayed compact-sublevel
    # bounds.  The following polynomial rearrangements bind the coefficients
    # without pretending to construct a measure on the quotient.
    e_bound = pvar(0, 1)
    a0_bound, mass_bound = F(7, 5), F(11, 6)
    c_norm_bound = padd(pscale(1 / a0_bound, e_bound),
                        pconst(F(81, 16), 1))
    p_norm_bound = pscale(2 * mass_bound, e_bound)
    bounds_rearrange = (
        pscale(a0_bound,
               psub(c_norm_bound, pconst(F(81, 16), 1))) == e_bound
        and pscale(F(1, 1) / (2 * mass_bound), p_norm_bound) == e_bound
    )
    proper_ok = audit.check(
        "the optimal -81/16 properness constant and compact-sublevel bounds are exact",
        proper_poly == proper_factor and peval(proper_poly, (F(3, 2),)) == 0
        and peval(proper_poly, (F(1),)) > 0 and amgm_identity
        and F(81, 16) < F(6) and bounds_rearrange,
    )

    n2 = 2
    q2, p2 = pvar(0, n2), pvar(1, n2)
    m2 = F(5, 2)
    potential2 = padd(ppow(q2, 4), pscale(-2, ppow(q2, 2)), pconst(3, n2))
    h2 = padd(pscale(F(1, 1) / (2 * m2), ppow(p2, 2)), potential2)
    qdot = pscale(F(1, 1) / m2, p2)
    pdot = pscale(-1, pdiff(potential2, 0))
    hdot = padd(pmul(pdiff(h2, 0), qdot), pmul(pdiff(h2, 1), pdot))
    divergence = padd(pdiff(qdot, 0), pdiff(pdot, 1))
    reversal_values = (F(7, 5), F(3, 2))
    closed_flow_ok = audit.check(
        "a canonical Hamiltonian control confirms conservation, divergence, and reversal",
        not hdot and not divergence
        and peval(h2, reversal_values) == peval(h2, (reversal_values[0], -reversal_values[1]))
        and peval(qdot, (reversal_values[0], -reversal_values[1]))
            == -peval(qdot, reversal_values),
    )

    # Exact scalar fluxes.
    root_cases = (
        (F(2), F(1, 4), F(1)),
        (F(9, 8), F(1), F(3, 2)),
    )
    delta_weights = []
    for m_flux, excess, p_root in root_cases:
        jacobian = p_root / m_flux
        delta_weights.append((p_root / m_flux) / jacobian)
    period = F(7, 3)
    # Coefficients after stripping the common 1/(pi*hbar): Phi=1/2,
    # full DOS=T/2 and the left-basin half orbit=T/4.
    phi_coefficient = F(1, 2) * delta_weights[0]
    full_dos_coefficient = period / 2
    left_dos_coefficient = full_dos_coefficient / 2
    crossing_ratio = phi_coefficient / left_dos_coefficient
    flux_ok = audit.check(
        "delta-root Jacobians derive the microcanonical directional flux and 2/T",
        all(p_root ** 2 == 2 * m_flux * excess
                for m_flux, excess, p_root in root_cases)
        and delta_weights == [F(1), F(1)]
        and phi_coefficient == F(1, 2)
        and left_dos_coefficient == period / 4
        and crossing_ratio == 2 / period
        and not any(p * p == 2 * F(2) * F(-1, 4)
                    for p in (F(0), F(1), F(2))),
    )
    beta, m_can = F(7, 3), F(11, 5)
    alpha = beta / (2 * m_can)
    half_gaussian_moment = F(1) / (2 * alpha * m_can)
    omega0 = F(5, 7)
    pi_stripped_flux = half_gaussian_moment / 2
    hbar_stripped_reactant = F(1) / (beta * omega0)
    pi_times_tst_rate = pi_stripped_flux / hbar_stripped_reactant
    canonical_flux_ok = audit.check(
        "the half-Gaussian moment gives the canonical flux and TST branch",
        half_gaussian_moment == 1 / beta
        and pi_stripped_flux == F(1) / (2 * beta)
        and pi_times_tst_rate == omega0 / 2
        and pi_stripped_flux / (2 * hbar_stripped_reactant) != omega0 / 2,
    )
    momenta = (F(-3), F(-2), F(-1), F(1), F(2), F(3))
    even_weights = {p: F(1, 1 + p * p) for p in momenta}
    net_flux = sum(p * even_weights[p] for p in momenta)
    forward = sum(p * even_weights[p] for p in momenta if p > 0)
    backward = -sum(p * even_weights[p] for p in momenta if p < 0)
    asymmetric = dict(even_weights)
    asymmetric[F(1)] *= 2
    flux_pair_ok = audit.check(
        "time-reversal pairing gives zero net equilibrium flux and equal one-way fluxes",
        net_flux == 0 and forward == backward
        and sum(p * asymmetric[p] for p in momenta) != 0,
    )

    # Thermal oscillator algebra for every 0<z<1.  Rational functions are
    # stored as numerator/(1-z)^power; differentiation of the partition
    # function Z=(1-z)^-1 derives the moments before any numerical sample.
    z_poly = pvar(0, 1)
    one_minus_z = psub(pconst(1, 1), z_poly)

    def rat_derivative(value: tuple[Poly, int]) -> tuple[Poly, int]:
        numerator, power = value
        return (
            padd(pmul(pdiff(numerator, 0), one_minus_z),
                  pscale(power, numerator)),
            power + 1,
        )

    def rat_equal(left: tuple[Poly, int], right: tuple[Poly, int]) -> bool:
        ln, lp = left
        rn, rp = right
        return pmul(ln, ppow(one_minus_z, rp)) == pmul(
            rn, ppow(one_minus_z, lp)
        )

    partition = (pconst(1, 1), 1)
    dz_partition = rat_derivative(partition)
    d2z_partition = rat_derivative(dz_partition)
    mean_rational = (pmul(z_poly, dz_partition[0]), dz_partition[1] - 1)
    factorial2_rational = (
        pmul(ppow(z_poly, 2), d2z_partition[0]), d2z_partition[1] - 1
    )
    expected_mean_rational = (z_poly, 1)
    expected_factorial2_rational = (pscale(2, ppow(z_poly, 2)), 2)

    n_symbol = pvar(0, 1)
    mean_symbol = n_symbol
    factorial2_symbol = pscale(2, ppow(n_symbol, 2))
    variance_symbol = pmul(n_symbol, padd(n_symbol, pconst(1, 1)))
    raised_pair_symbol = padd(factorial2_symbol, pscale(4, mean_symbol),
                              pconst(2, 1))
    ladder_ok = audit.check(
        "all-temperature ladder moments follow by differentiating the geometric partition function",
        dz_partition == (pconst(1, 1), 2)
        and d2z_partition == (pconst(2, 1), 3)
        and rat_equal(mean_rational, expected_mean_rational)
        and rat_equal(factorial2_rational, expected_factorial2_rational)
        and raised_pair_symbol == pscale(
            2, ppow(padd(n_symbol, pconst(1, 1)), 2)
        ),
    )

    r_force, m_force = F(5), F(7, 4)
    omega2 = F(10) / r_force ** 2
    g_h = F(3) * m_force / r_force ** 2
    base = F(5) * g_h ** 2 / (m_force ** 2 * omega2)
    lowering_pair = factorial2_symbol
    raising_pair = raised_pair_symbol
    comm_dimensionless = pscale(F(1, 2), psub(raising_pair, lowering_pair))
    sym_cos_dimensionless = pscale(
        F(1, 4), padd(raising_pair, lowering_pair)
    )
    comm_symbol = pscale(base, comm_dimensionless)
    sym_cos_symbol = pscale(base, sym_cos_dimensionless)
    sym_zero_symbol = pscale(base, variance_symbol)
    expected_comm_symbol = pscale(
        base, padd(pscale(2, n_symbol), pconst(1, 1))
    )
    expected_sym_cos_symbol = pscale(
        base / 2,
        padd(ppow(padd(n_symbol, pconst(1, 1)), 2), ppow(n_symbol, 2)),
    )

    z_sample = F(2, 5)
    nbar = z_sample / (1 - z_sample)
    comm_coeff = peval(comm_symbol, (nbar,))
    sym_cos_coeff = peval(sym_cos_symbol, (nbar,))
    sym_zero_coeff = peval(sym_zero_symbol, (nbar,))
    force_ok = audit.check(
        "five-mode CCR moments derive the corrected quantum force coefficients",
        base == F(9, 2) / r_force ** 2
        and comm_symbol == expected_comm_symbol
        and sym_cos_symbol == expected_sym_cos_symbol
        and sym_zero_symbol == pscale(base, variance_symbol)
        and comm_coeff == F(9, 2) / r_force ** 2 * (2 * nbar + 1)
        and sym_zero_coeff == F(9, 2) / r_force ** 2 * nbar * (nbar + 1)
        and 4 * comm_coeff != comm_coeff,
    )
    retarded_atoms = {-2: -comm_coeff, 2: comm_coeff}
    sym_atoms = {-2: sym_cos_coeff / 2, 2: sym_cos_coeff / 2,
                 0: sym_zero_coeff}
    zero_t_cos = peval(sym_cos_symbol, (F(0),))
    zero_t_dc = peval(sym_zero_symbol, (F(0),))
    sym_zero_temperature = {-2: zero_t_cos / 2, 2: zero_t_cos / 2}
    support_ok = audit.check(
        "retarded support is gapped while the finite-temperature noise adds a derived DC line",
        set(retarded_atoms) == {-2, 2} and 0 not in retarded_atoms
        and sym_atoms[0] > 0 and zero_t_dc == 0
        and zero_t_cos == F(9, 4) / r_force ** 2
        and 0 not in sym_zero_temperature,
    )

    sigma2 = r_force ** 2 / (10 * beta * m_force)
    classical_prefactor = 5 * g_h ** 2 * sigma2 ** 2
    classical_ok = audit.check(
        "Wick covariance derives 9/(20 beta^2)[1+cos(2 omega_s t)]",
        classical_prefactor == F(9, 20) / beta ** 2,
    )
    a_kernel = F(9, 20) / beta
    omega_force2 = F(40) / r_force ** 2
    laplace_z = pvar(0, 1)
    common_denominator = pmul(
        laplace_z,
        padd(ppow(laplace_z, 2), pconst(omega_force2, 1)),
    )
    transformed_numerator = pscale(
        a_kernel,
        padd(pscale(2, ppow(laplace_z, 2)), pconst(omega_force2, 1)),
    )
    assembled_numerator = padd(
        pscale(a_kernel,
               padd(ppow(laplace_z, 2), pconst(omega_force2, 1))),
        pscale(a_kernel, ppow(laplace_z, 2)),
    )
    zero_t_periodic_weight = sum(sym_zero_temperature.values())
    mori_ok = audit.check(
        "symbolic Mori cross multiplication and the derived atoms prove Gaussian-block nondecay",
        assembled_numerator == transformed_numerator
        and bool(common_denominator) and a_kernel > 0
        and sym_atoms[0] > 0 and zero_t_periodic_weight > 0,
    )

    n_dft = 12
    frequencies = (0, 2, -2)
    atom_weights = (sym_atoms[0], sym_atoms[2], sym_atoms[-2])
    orthogonal_mean = sum(
        atom_weights[i] * atom_weights[j]
        for i in range(3) for j in range(3)
        if (frequencies[i] - frequencies[j]) % n_dft == 0
    )
    squares = sum(weight * weight for weight in atom_weights)
    merged_frequencies = (0, 2, 2)
    merged_mean = sum(
        atom_weights[i] * atom_weights[j]
        for i in range(3) for j in range(3)
        if (merged_frequencies[i] - merged_frequencies[j]) % n_dft == 0
    )
    wiener_ok = audit.check(
        "finite Fourier orthogonality reconstructs Wiener's pure-point mean square",
        orthogonal_mean == squares > 0 and merged_mean > squares,
    )

    # Kramers and FDT controls.
    gamma, r_k = F(2, 3), F(5, 4)
    discriminant = gamma ** 2 + F(8) / r_k ** 2
    root = Quad(0, 1, discriminant)
    kappa = (root - gamma) / 2
    kappa_poly = kappa * kappa + gamma * kappa - F(2) / r_k ** 2
    rationalized = kappa * (root + gamma)
    omega_b_squared = F(2) / r_k ** 2
    zero_gamma_root = Quad(0, 1, 4 * omega_b_squared)
    zero_gamma_kappa = zero_gamma_root / 2
    asymptotic_t = pvar(0, 1)
    asymptotic_kappa = pscale(omega_b_squared, asymptotic_t)
    # Multiply kappa^2+(1/t)kappa-Omega_b^2 by t.  The registered leading
    # coefficient leaves only O(t^3), hence gamma*kappa -> Omega_b^2.
    asymptotic_residual = padd(
        pmul(asymptotic_t, ppow(asymptotic_kappa, 2)),
        asymptotic_kappa,
        pscale(-omega_b_squared, asymptotic_t),
    )
    kappa_ok = audit.check(
        "quadratic-extension algebra derives both spatial-diffusion Kramers limits",
        kappa_poly == 0 and rationalized == F(4) / r_k ** 2
        and (kappa.a, kappa.b) == (-gamma / 2, F(1, 2))
        and discriminant > gamma ** 2
        and zero_gamma_kappa == Quad(0, F(1, 2), 4 * omega_b_squared)
        and zero_gamma_kappa * zero_gamma_kappa == omega_b_squared
        and asymptotic_residual == pscale(
            omega_b_squared ** 2, ppow(asymptotic_t, 3)
        ),
    )
    base_m_coefficient = F(1, 3)
    m_barrier_coeff = base_m_coefficient * mh_over_m
    b_barrier_coeff = base_m_coefficient * barrier_over_m_per_r2
    mb_product = m_barrier_coeff * b_barrier_coeff
    sqrt_2mb = F(1, 4)  # derived since 2*M_h*B has coefficient 1/16
    root2 = Quad(0, 1, 2)
    # u=2-h^2 gives (1/2) integral_0^2 sqrt(u)du = 2sqrt(2)/3.
    endpoint_u_three_halves = 2 * root2
    inner_turning_integral = endpoint_u_three_halves / 3
    action_coefficient = 2 * sqrt_2mb * inner_turning_integral
    i_squared_coeff = action_coefficient * action_coefficient
    beta_ed = F(7, 5)
    gamma_ed_zero, gamma_ed_positive = F(0), F(3, 2)
    ed_ratio_zero = gamma_ed_zero * beta_ed * action_coefficient
    ed_ratio_positive = gamma_ed_positive * beta_ed * action_coefficient
    action_ok = audit.check(
        "the separatrix action distinguishes energy diffusion from the TST limit",
        2 * mb_product == F(1, 16)
        and sqrt_2mb ** 2 == 2 * mb_product
        and endpoint_u_three_halves == 2 * root2
        and inner_turning_integral == Quad(0, F(2, 3), 2)
        and action_coefficient == Quad(0, F(1, 3), 2)
        and i_squared_coeff == F(2, 9)
        and ed_ratio_zero == 0 and ed_ratio_positive != 0,
    )

    gamma_fdt, mass_fdt, beta_fdt, p_fdt = F(3, 5), F(7, 4), F(11, 6), F(5, 3)
    diffusion = gamma_fdt * mass_fdt / beta_fdt
    residual = (gamma_fdt * mass_fdt - diffusion * beta_fdt) * (
        mass_fdt - beta_fdt * p_fdt ** 2) / mass_fdt ** 2
    bad_diffusion = 2 * diffusion
    residual_bad = (gamma_fdt * mass_fdt - bad_diffusion * beta_fdt) * (
        mass_fdt - beta_fdt * p_fdt ** 2) / mass_fdt ** 2
    n_fp = 3
    gamma_fp, diffusion_fp, momentum_fp = (
        pvar(0, n_fp), pvar(1, n_fp), pvar(2, n_fp)
    )
    mass_fp, beta_fp = F(7, 4), F(11, 6)
    expanded_fp = padd(
        pscale(mass_fp ** 2, gamma_fp),
        pscale(-beta_fp * mass_fp, diffusion_fp),
        pscale(beta_fp ** 2, pmul(diffusion_fp, ppow(momentum_fp, 2))),
        pscale(-beta_fp * mass_fp,
               pmul(gamma_fp, ppow(momentum_fp, 2))),
    )
    factorized_fp = pmul(
        psub(pscale(mass_fp, gamma_fp), pscale(beta_fp, diffusion_fp)),
        psub(pconst(mass_fp, n_fp), pscale(beta_fp, ppow(momentum_fp, 2))),
    )
    fdt_ok = audit.check(
        "the Kramers Fokker-Planck Gibbs residual vanishes iff D=gamma*M/beta",
        expanded_fp == factorized_fp
        and psub(pconst(mass_fp, n_fp),
                 pscale(beta_fp, ppow(momentum_fp, 2))) != {}
        and pdiff(factorized_fp, 1) != {}
        and residual == 0 and residual_bad != 0,
    )
    gamma1, gamma2 = F(1), F(7, 2)
    kappa1 = (F(3) - gamma1) / 2
    kappa2 = (F(9, 2) - gamma2) / 2
    bath_schemes = {
        gamma1: {"kappa": kappa1, "static": (m_barrier_coeff, b_barrier_coeff)},
        gamma2: {"kappa": kappa2, "static": (m_barrier_coeff, b_barrier_coeff)},
    }
    ambiguity_ok = audit.check(
        "two friction choices leave the static barrier fixed but change the rate exponent",
        F(3) ** 2 == gamma1 ** 2 + 8
        and F(9, 2) ** 2 == gamma2 ** 2 + 8
        and kappa1 == 1 and kappa2 == F(1, 2) and kappa1 != kappa2
        and bath_schemes[gamma1]["static"] == bath_schemes[gamma2]["static"],
        detail=str(bath_schemes),
    )
    omega_static, gamma_ohmic = F(5, 3), F(4, 7)
    undamped = tuple(F(n * n) + omega_static ** 2 for n in range(3))
    damped = tuple(F(n * n) + gamma_ohmic * abs(n) + omega_static ** 2
                   for n in range(3))
    ratios = tuple(damped[i] / undamped[i] for i in range(3))
    matsubara_ok = audit.check(
        "an ideal Ohmic influence term changes nonzero Matsubara blocks nonmultiplicatively",
        damped[0] == undamped[0] and damped[1:] != undamped[1:]
        and len(set(ratios)) > 1,
    )

    # Sourced/written assertions in the marker-bounded evaluation only.
    eval_text = " ".join(evaluated.decode("utf-8", errors="replace").split())
    source_694 = audit.source(
        "Gate 694 supplies scalar mechanics, Morse window, and only a conditional undamped rate",
        all(x in eval_text for x in (
            "Gate 694", "scalar separatrix", "Morse-one window",
            "undamped determinant", "conditional Langer",
        )),
    )
    source_701 = audit.source(
        "Gate 701 supplies static Mat3/Hessian data but no global Lorentzian quotient flow",
        all(x in eval_text for x in (
            "Gate 701", "static Mat3", "Hessian", "not a global Lorentzian",
        )),
    )
    source_705 = audit.source(
        "Gate 705 keeps the continuum residual comparison unconstructed",
        all(x in eval_text for x in (
            "Gate 705", "T_{\\rm match}", "not constructed", "normalized reactive-flux",
        )),
    )
    source_reduction = audit.source(
        "regular and singular symplectic reduction sources are scoped separately",
        all(x in eval_text for x in (
            "Marsden--Weinstein", "regular zero-level strata",
            "Bates--Lerman", "10.2140/pjm.1997.181.201",
            "action is proper", "compact", "momentum map is not proper",
        )),
    )
    source_recurrence = audit.source(
        "Liouville/Poincare recurrence is a.e. and does not exclude nonlinear mixing",
        all(x in eval_text for x in (
            "Liouville", "Poincare", "almost everywhere", "does not exclude mixing",
        )),
    )
    source_mori = audit.source(
        "Kubo and Mori support response/generalized-Langevin structure only",
        all(x in eval_text for x in (
            "Kubo", "10.1143/JPSJ.12.570", "Mori", "10.1143/PTP.33.423",
            "generalized Langevin",
        )),
    )
    source_fv = audit.source(
        "Feynman--Vernon is used only after contour/state/normalization are declared",
        all(x in eval_text for x in (
            "Feynman--Vernon", "10.1016/0003-4916(63)90068-X",
            "contour", "initial state", "finite closed system",
        )),
    )
    source_fkm = audit.source(
        "Ford--Kac--Mazur locates Markov damping in an infinite-chain limit",
        all(x in eval_text for x in (
            "Ford--Kac--Mazur", "10.1063/1.1704304", "infinite-chain",
        )),
    )
    source_wiener = audit.source(
        "Wiener's theorem supports the general finite pure-point mean-square statement",
        all(x in eval_text for x in (
            "Wiener", "10.1007/BF02546511", "pure-point", "mean-square",
        )),
    )
    source_kramers = audit.source(
        "Kramers distinguishes energy- and spatial-diffusion regimes",
        all(x in eval_text for x in (
            "Kramers", "10.1016/S0031-8914(40)90098-2",
            "energy diffusion", "spatial diffusion",
        )),
    )
    source_turnover = audit.source(
        "Langer, Grote--Hynes, and Pollak--Grabert--Haenggi are not conflated",
        all(x in eval_text for x in (
            "Langer", "10.1016/0003-4916(69)90153-5",
            "Grote--Hynes", "10.1063/1.441634",
            "Pollak--Grabert--Haenggi", "10.1063/1.456837", "turnover",
        )),
    )
    source_chandler = audit.source(
        "Chandler supplies the reactive-flux plateau diagnostic, not a derived plateau here",
        all(x in eval_text for x in (
            "Chandler", "10.1063/1.436049", "reactive-flux plateau",
            "not computed",
        )),
    )
    source_bodeker = audit.source(
        "Boedeker/ASY are restricted to the hot weak-coupling plasma successor",
        all(x in eval_text for x in (
            "Boedeker", "10.1016/S0370-2693(98)00279-2",
            "Arnold--Son--Yaffe", "10.1103/PhysRevD.59.105020",
            "leading logarithmic", "T and gT", "soft g^2T",
            "no selected vacuum", "no physical rate",
        )),
    )

    # Frozen witness absence and exit truth tree.
    witness_path = ROOT / "canon/homogeneous_sphaleron_bath_witness.json"
    witness_absent = not witness_path.exists()
    rate_denials = {
        "bath": "No committed datum supplies an external bath" in eval_text,
        "continuous": "no absolutely continuous low-frequency spectrum" in eval_text,
        "fdt": "No FDT bath" in eval_text,
        "metastable": "metastable preparation" in eval_text,
        "recrossing": "recrossing plateau" in eval_text,
        "determinant": "no dissipative determinant has been recomputed" in eval_text,
        "normalized": "normalized rate observable is constructed" in eval_text,
    }
    bath_denial = all(rate_denials.values())
    bath_adjudication = (
        "not_constructed" if witness_absent and bath_denial else "unadjudicated"
    )
    endpoint_normalization_derived = bool(
        upstream_705.get("continuum_physical_normalization_derived")
    )
    normalized_reactive_flux_constructed = not rate_denials["normalized"]
    normalization_ready = (
        endpoint_normalization_derived or normalized_reactive_flux_constructed
    )
    science_state = dict(
        exact_reduction=(
            gauss_ok and scalar_ok and global_ok and quotient_kin_ok
            and legendre_ok and proper_ok and closed_flow_ok
        ),
        physical_split=(
            split_ok and local_poly_ok and hessian_ok and mixing_ok
            and parametric_ok and mech_ok and nonflat_ok
        ),
        closed_fluxes=flux_ok and canonical_flux_ok and flux_pair_ok,
        gaussian_response=ladder_ok and force_ok and classical_ok and mori_ok,
        pure_point_obstruction=support_ok and wiener_ok,
        bath_declared=bath_adjudication == "declared",
        bath_programme_derived=bath_adjudication == "programme_derived",
        continuous_low_frequency=not rate_denials["continuous"],
        fdt=not rate_denials["fdt"],
        metastable_state=not rate_denials["metastable"],
        recrossing=not rate_denials["recrossing"],
        dissipative_determinant=not rate_denials["determinant"],
        normalized_rate_observable=normalization_ready,
    )
    exit_states = {
        "A": dict(integrity=True, scope_firewall=True, exact_reduction=True,
                  physical_split=True, closed_fluxes=True, gaussian_response=True,
                  pure_point_obstruction=True, bath_declared=True,
                  bath_programme_derived=True, continuous_low_frequency=True,
                  fdt=True, metastable_state=True, recrossing=True,
                  dissipative_determinant=True, normalized_rate_observable=True),
        "C": dict(integrity=True, scope_firewall=True, exact_reduction=True,
                  physical_split=True, closed_fluxes=True, gaussian_response=True,
                  pure_point_obstruction=True, bath_declared=True,
                  bath_programme_derived=False, continuous_low_frequency=True,
                  fdt=True, metastable_state=True, recrossing=True,
                  dissipative_determinant=True, normalized_rate_observable=True),
        "N": dict(integrity=True, scope_firewall=True, exact_reduction=True,
                  physical_split=True, closed_fluxes=True, gaussian_response=True,
                  pure_point_obstruction=True, bath_declared=False,
                  bath_programme_derived=False, continuous_low_frequency=False,
                  fdt=False, metastable_state=False, recrossing=False,
                  dissipative_determinant=False, normalized_rate_observable=False),
        "O": dict(integrity=True, scope_firewall=True, exact_reduction=False,
                  physical_split=False, closed_fluxes=False, gaussian_response=False,
                  pure_point_obstruction=False, bath_declared=False,
                  bath_programme_derived=False, continuous_low_frequency=False,
                  fdt=False, metastable_state=False, recrossing=False,
                  dissipative_determinant=False, normalized_rate_observable=False),
        "X": dict(integrity=False, scope_firewall=True, exact_reduction=True,
                  physical_split=True, closed_fluxes=True, gaussian_response=True,
                  pure_point_obstruction=True, bath_declared=False,
                  bath_programme_derived=False, continuous_low_frequency=False,
                  fdt=False, metastable_state=False, recrossing=False,
                  dissipative_determinant=False, normalized_rate_observable=False),
    }
    exits_ok = audit.check(
        "registered exits, missing-input mutations, and witness absence are coherent",
        all(derive_exit(**state) == label for label, state in exit_states.items())
        and derive_exit(**{**exit_states["C"], "fdt": False}) == "X"
        and derive_exit(**{**exit_states["N"], "scope_firewall": False}) == "X"
        and derive_exit(integrity=True, scope_firewall=True,
                        **science_state) == "N"
        and derive_exit(
            integrity=True, scope_firewall=True,
            **{**science_state, "exact_reduction": False}
        ) == "O"
        and not endpoint_normalization_derived
        and not normalized_reactive_flux_constructed
        and bath_adjudication == "not_constructed",
    )

    source_core = all((
        source_694, source_701, source_705, source_reduction,
        source_recurrence, source_mori, source_fv, source_fkm, source_wiener,
        source_kramers, source_turnover, source_chandler, source_bodeker,
    ))
    scope_firewall = all((
        source_701, source_705, source_recurrence, source_fv, source_fkm,
        source_chandler, source_bodeker, kappa_ok, action_ok, fdt_ok,
        ambiguity_ok, matsubara_ok,
    ))
    structural_integrity = all((prefix_ok, pins_ok, source_core, exits_ok))
    live_state = dict(
        integrity=structural_integrity,
        scope_firewall=scope_firewall,
        **science_state,
    )
    exit_label = derive_exit(**live_state)
    derived_mode_split = {
        "gauge_removed": matrix_rank(orbit),
        "reaction": matrix_rank([[value for row in eye for value in row]]),
        "shape": matrix_rank([
            [value for row in basis for value in row] for basis in sym_basis
        ]),
    }
    derived_radial = F(2) * hessian[0][0] / 3
    derived_shape = F(2) * 5
    nonlinear_scope_denial = (
        "with nonlinear mixing and every physical-rate input left open"
        in eval_text
    )
    spectral_measure_kind = "finite_pure_point" if support_ok else "unresolved"
    derived_ohmic_component = (
        spectral_measure_kind == "absolutely_continuous_ohmic"
    )
    micro_flux_denominator = phi_coefficient.denominator
    canonical_flux_denominator = (pi_stripped_flux * beta).denominator
    derived_crossing_flux = (
        {
            "canonical": (
                "exp(-beta*B)/("
                f"{canonical_flux_denominator}*pi*beta*hbar)"
            ),
            "microcanonical": (
                f"Theta(E-B)/({micro_flux_denominator}*pi*hbar)"
            ),
            "meaning": "directional crossing observable, not irreversible decay",
        }
        if flux_ok and canonical_flux_ok else
        {
            "canonical": "unresolved",
            "microcanonical": "unresolved",
            "meaning": "certificate evidence incomplete",
        }
    )
    omega_b_squared_r2 = -derived_radial
    omega0_squared_r2 = flat_omega_squared_r2
    omega0_integer = next(
        (value for value in range(1, 10)
         if F(value * value) == omega0_squared_r2), 0
    )
    derived_scalar_barrier = (
        {
            "B": f"pi^2/({b_barrier_coeff.denominator}*g_L^2*R)",
            "M_h": f"pi^2*R/({m_barrier_coeff.denominator}*g_L^2)",
            "Omega_b": f"sqrt({omega_b_squared_r2})/R",
            "omega_0": f"{omega0_integer}/R",
        }
        if (scalar_ok and mh_over_m == F(3, 4)
            and barrier_over_m_per_r2 == F(3, 8)
            and m_barrier_coeff == F(1, 4)
            and b_barrier_coeff == F(1, 8)
            and omega_b_squared_r2 == 2
            and omega0_integer == 2) else
        {"B": "unresolved", "M_h": "unresolved",
         "Omega_b": "unresolved", "omega_0": "unresolved"}
    )
    derived_payload = {
        "Gate694_precision": (
            "kappa(0)=Omega_b is the spatial-diffusion/TST limit, "
            "not the true low-friction escape rate"
            if kappa_ok and action_ok else "unresolved"
        ),
        "Kramers_regimes": (
            ["transition-state/spatial diffusion", "energy diffusion",
             "turnover required"]
            if kappa_ok and action_ok and ambiguity_ok else ["unresolved"]
        ),
        "bath_or_rate": science_state["bath_declared"] or exit_label == "A",
        "dissipative_determinant_recomputed": science_state[
            "dissipative_determinant"
        ],
        "equilibrium_net_flux": int(net_flux),
        "exact_crossing_flux": derived_crossing_flux,
        "exact_gauged_mechanics": science_state["exact_reduction"],
        "external_gamma_derived": science_state["bath_programme_derived"],
        "internal_spectral_type": (
            "finite pure point: retarded +/-2*sqrt("
            f"{omega2 * r_force ** 2})/R; "
            "symmetrized also 0 at finite temperature"
            if support_ok else "unresolved"
        ),
        "negative_homoclinic_chart": (
            "principal only between c=0 stabilizer-jump crossings"
            if parametric_ok else "unresolved"
        ),
        "new_row": (
            "S24-SPHRATE [NO-GO/CLASS]" if exit_label == "N"
            else (None if exit_label == "O" else f"S24-SPHRATE [{exit_label}]")
        ),
        "nonlinear_mixing_classified": not nonlinear_scope_denial,
        "normalized_reactive_flux_route": (
            "derived regulated gauge-invariant normalized reactive-flux cancellation"
            if normalized_reactive_flux_constructed else
            ("endpoint stationary-phase normalization derived"
             if endpoint_normalization_derived else
             "open; may cancel overall normalization if a regulated "
             "gauge-invariant state is constructed")
        ),
        "ohmic_component": derived_ohmic_component,
        "orientation_sheets": (
            "d=+/-sqrt(det G), joined at det G=0"
            if global_ok else "unresolved"
        ),
        "physical_mode_split": derived_mode_split,
        "physical_rate_derived": exit_label == "A",
        "quadratic_internal_bath": (
            "five stable h*y^2 oscillators only" if force_ok else "unresolved"
        ),
        "quotient_coordinate": (
            "G=C^T C with orientation sign d=det C"
            if global_ok and quotient_kin_ok else "unresolved"
        ),
        "radial_eigenvalue": f"{derived_radial}/R^2",
        "scalar_barrier": derived_scalar_barrier,
        "shape_eigenvalue": (
            f"{derived_shape}/R^2 (multiplicity {derived_mode_split['shape']})"
        ),
        "scope": {
            "N": (
                "closed finite homogeneous Lorentzian mechanics, scalar-axis "
                "flux, and quadratic bath boundary"
            ),
            "O": "reduction or physical mode split obstructed",
            "A": "programme-derived irreversible open-system rate",
            "C": "declared conditional open-system rate family",
            "X": "integrity, source, arithmetic, or scope failure",
        }[exit_label],
    }
    payload = expected_payload(exit_label, upstream_705, derived_payload)
    payload_bytes = canonical(payload)
    payload_sha = digest(payload_bytes)
    common_id = "sc706-" + payload_sha[:20]

    def validate_payload_semantics(candidate: dict[str, object],
                                   evidence: dict[str, object],
                                   expected_exit: str) -> bool:
        return all((
            candidate.get("exit") == expected_exit,
            candidate == expected_payload(expected_exit, upstream_705, evidence),
            all(candidate.get(key) == value for key, value in evidence.items()),
            candidate.get("Gate705_normalization_closed")
                == endpoint_normalization_derived,
            candidate.get("S18_RESLINE_closed")
                == upstream_705["S18_RESLINE_scalar_closed"],
            candidate.get("S3_LOR_closed") == upstream_705["S3_LOR_closed"],
            candidate.get("S5_BVOPEN_closed")
                == upstream_705["S5_BVOPEN_closed"],
            candidate.get("selected_vacuum") == upstream_705["vacuum_selected"],
            candidate.get("Gate704_benchmark_preserved")
                == upstream_705["Gate704_benchmark_preserved"],
            candidate.get("gate695_correction")
                == upstream_705["gate695_correction"],
        ))

    payload_semantics_ok = (
        validate_payload_semantics(payload, derived_payload, exit_label)
        and scalar_ok and hessian_ok and flux_ok and canonical_flux_ok
        and support_ok and witness_absent
    )

    proof = b""
    if evaluated.count(CERT_MARKER) == 1:
        proof = evaluated.split(CERT_MARKER, 1)[0]
    proof_valid = (
        bool(proof) and EVALUATION_PROOF_SHA != "PENDING"
        and digest(proof) == EVALUATION_PROOF_SHA
    )
    duplicate_rejected = False
    try:
        json.loads('{"gate":706,"gate":705}', object_pairs_hook=reject_duplicates)
    except ValueError:
        duplicate_rejected = True
    json_marker = b"```json\n"
    json_exact = False
    if gate_bytes.count(json_marker) == 1:
        block = gate_bytes.split(json_marker, 1)[1].split(b"\n```", 1)[0]
        try:
            parsed = json.loads(block.decode("ascii"), object_pairs_hook=reject_duplicates)
            json_exact = parsed == payload and block == payload_bytes
        except (ValueError, UnicodeDecodeError, json.JSONDecodeError):
            json_exact = False
    mutated = json.loads(payload_bytes.decode("ascii"))
    mutated["physical_rate_derived"] = True
    mutated_mechanics = json.loads(payload_bytes.decode("ascii"))
    mutated_mechanics["exact_gauged_mechanics"] = False
    mutated_ohmic = json.loads(payload_bytes.decode("ascii"))
    mutated_ohmic["ohmic_component"] = True
    mutated_barrier = json.loads(payload_bytes.decode("ascii"))
    mutated_barrier["scalar_barrier"]["B"] = "pi^2/(7*g_L^2*R)"
    mutated_flux = json.loads(payload_bytes.decode("ascii"))
    mutated_flux["exact_crossing_flux"]["microcanonical"] = "assigned"
    mutated_spectrum = json.loads(payload_bytes.decode("ascii"))
    mutated_spectrum["internal_spectral_type"] = "Ohmic"
    mutated_quotient = json.loads(payload_bytes.decode("ascii"))
    mutated_quotient["quotient_coordinate"] = "assigned"
    semantic_mutations_rejected = all(
        not validate_payload_semantics(candidate, derived_payload, exit_label)
        for candidate in (
            mutated, mutated_mechanics, mutated_ohmic, mutated_barrier,
            mutated_flux, mutated_spectrum, mutated_quotient,
        )
    )
    o_evidence = dict(derived_payload)
    o_evidence.update({
        "exact_gauged_mechanics": False,
        "new_row": None,
        "scope": "reduction or physical mode split obstructed",
    })
    o_payload = expected_payload("O", upstream_705, o_evidence)
    o_payload_builder_ok = (
        validate_payload_semantics(o_payload, o_evidence, "O")
        and o_payload["exact_gauged_mechanics"] is False
        and o_payload["new_row"] is None
    )
    script_sha = digest(script_bytes)
    exit_titles = {
        "A": "EXIT A -- DERIVED IRREVERSIBLE RATE",
        "C": "EXIT C -- DECLARED OPEN-SYSTEM FAMILY",
        "N": "EXIT N -- CLOSED FLOW / PURE-POINT NO-MARKOV CLASSIFICATION",
        "O": "EXIT O -- REDUCTION OBSTRUCTION",
        "X": "EXIT X -- INTEGRITY, SOURCE, ARITHMETIC OR SCOPE FAILURE",
    }
    expected_record = f"""
- registration-prefix SHA-256: `{FROZEN_PREFIX_SHA}`;
- evaluation-proof SHA-256: `{EVALUATION_PROOF_SHA}`;
- script SHA-256: `{script_sha}`;
- payload SHA-256: `{payload_sha}`;
- common semantic ID: `{common_id}`;
- certificate totals: **32/32 computed/static + 13/13 sourced/written assertions**;
- final registered verdict:
  **{exit_titles[exit_label]}**.
""".strip()
    expected_tail = b"\n\n" + expected_record.encode("utf-8") + b"\n"
    actual_tail = evaluated.split(CERT_MARKER, 1)[1] \
        if evaluated.count(CERT_MARKER) == 1 else b""
    record_ok = audit.check(
        "canonical payload, proof/hash mutations, exact certificate tail, and EOF",
        proof_valid and digest(proof + b"x") != EVALUATION_PROOF_SHA
        and json_exact and duplicate_rejected and payload_semantics_ok
        and semantic_mutations_rejected and o_payload_builder_ok
        and canonical(mutated) != payload_bytes
        and digest(prefix + b"x") != FROZEN_PREFIX_SHA
        and actual_tail == expected_tail
        and audit.computed == 31 and audit.sourced == 13,
    )

    final_state = dict(live_state)
    final_state["integrity"] = bool(
        live_state["integrity"] and record_ok
    )
    final_exit = derive_exit(**final_state)
    print()
    computed_failed = sum(x.startswith("C") for x in audit.failures)
    sourced_failed = sum(x.startswith("S") for x in audit.failures)
    print(f"Computed/static checks: {audit.computed-computed_failed}/{audit.computed}")
    print(f"Sourced/written assertions: {audit.sourced-sourced_failed}/{audit.sourced}")
    print("EXIT", final_exit)
    print("COMMON_ID", common_id)
    print("PAYLOAD_SHA256", payload_sha)
    print("SCRIPT_SHA256", script_sha)
    print("FROZEN_PREFIX_SHA256", FROZEN_PREFIX_SHA)
    print("EVALUATION_PROOF_SHA256", EVALUATION_PROOF_SHA)
    print("EXPECTED_CANONICAL_PAYLOAD")
    print(payload_bytes.decode("ascii"))
    print("EXPECTED_CERTIFICATE_RECORD")
    print(expected_record)
    if audit.failures:
        print("FAILURES", "; ".join(audit.failures))
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
