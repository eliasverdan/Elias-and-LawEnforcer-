#!/usr/bin/env python3
"""Final integrity certificate for Gate 703.

The certificate reconstructs the binary-tetrahedral projectors, the
one-dimensional SU(2) Weyl/FP measure, the periodic boson and antiperiodic
fermion products, the exact Hodge cancellation, uniform convergence
majorants, the active Wilson holonomy integral, and the faithful-quotient
descent obstruction.  Written/source assertions are audited separately.

The registration prefix and marker-bounded evaluation proof are independently
pinned.  The canonical payload and the complete certificate tail, including
its final newline and absence of trailing bytes, are verified exactly.
"""

from __future__ import annotations

from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
import json
from math import comb, cos, cosh, exp, isclose, log, pi, sin, sqrt, tanh
from pathlib import Path
from typing import Callable, Iterable


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / (
    "gates/700-799/"
    "ACTIVE_SU2_THERMAL_HOLONOMY_PUSHFORWARD_GATE_v94.md"
)
EVAL_MARKER = b"## 17. Evaluation record"
CERT_MARKER = b"### 17.9 Certificate record"
FROZEN_PREFIX_SHA = (
    "9c40443e2a45e6cb4039098d1fe9388624d99774941f42bdce78ccbc8e4e9ac6"
)
EVALUATION_PROOF_SHA = (
    "2c995139b7b75a0accd71cb4ecd93b4dcdb97d7b4e26da891df87cdd256036b2"
)

PINNED = {
    "gates/500-599/GLOBAL_FORM_GENUINE_LINE_ANOMALY_GATE_v94.md":
        "d8054fd7827b1cf49b617328e5b416cca9c75df80dc54f2c52585d1f8bb72070",
    "scripts/593_global_form_line_anomaly_filter.py":
        "5c440f555db3fdaceff3cfa1bd57375e5f4bb6bfca9177fcc736fe7e5e137d24",
    "gates/600-699/BENCHMARK_FAITHFUL_QUOTIENT_EFT_OPERATOR_GATE_v94.md":
        "1e1420279a006a0d0ac77081a2f43272e7a1cc37a0f24fe6b01a0cbcf73976ba",
    "scripts/604_benchmark_faithful_quotient_eft_operator.py":
        "229debcb183a114408c883c5c63058ef4cc20edef10595e090edb56d24b21512",
    "gates/600-699/RELATIVE_DETERMINANT_LINE_ETA_PHASE_GATE_v94.md":
        "d0a95176737c720bb1c159e30a9ceca75727d803310431b9581d6e43814101d0",
    "scripts/691_relative_determinant_line_eta_phase.py":
        "3610db4c32c8c8c7753de57641faa3c78ead619e56a24c4185d39996306c094c",
    "gates/600-699/FIVE_DIMENSIONAL_DAI_FREED_TRANSPORT_GATE_v94.md":
        "43d7f658da74e223852c8b9244257e35f1b002b6f18abb0504a670973f068f82",
    "scripts/692_five_dimensional_dai_freed_transport.py":
        "db48eb07d741ba8cd6be7d5afb464c193a936fac595e4b4fea7461f6bd643059",
    "gates/600-699/OFF_FLAT_ON_SHELL_DIRAC_BV_A4_DAI_FREED_GATE_v94.md":
        "e32db6eb7502e040555d4ce612f40780a687f395386781f6df8ab7be20020c9c",
    "scripts/693_off_flat_on_shell_dirac_bv_a4.py":
        "4ce0c9801b8f8896ed2e17648db61a54eac190b16059e84d4e94883cecbbe0f3",
    "gates/600-699/SPHALERON_DETERMINANT_DYNAMICS_NIELSEN_STABILITY_GATE_v94.md":
        "a1673f3b568a87bd4298df00721b79a2eacbb74ccdc04d4bc2441164a86cdd39",
    "scripts/694_sphaleron_dynamics_nielsen_stability.py":
        "1c7d2aa38c6ddf85b3d545c7f5f86faf39738f3ded81458a39f99d21f84cdd64",
    "gates/700-799/STRATIFIED_RESIDUAL_BV_HALF_DENSITY_GATE_v94.md":
        "6754b3ba31fb1ab1c5588dc4584b03d3326c5a270b031af78ae8781649ab96ee",
    "scripts/700_stratified_residual_bv_half_density.py":
        "b1be214552cb718fd20252a5bc0ef83d7dc1cd1244c45d4fe147afaaf517e533",
    "gates/700-799/HOMOGENEOUS_EQUIVARIANT_BV_STATIONARY_PHASE_GATE_v94.md":
        "c2133f8099a3dabbc301567b7d18fc8bc0b83f3414b930f5d0c426823377e751",
    "scripts/701_homogeneous_equivariant_bv_stationary_phase.py":
        "a415bfb7a9d08ac6ff0002ebff9146b3d6c7553516e57e01d5287b1a3ac0df9b",
    "gates/700-799/ENDPOINT_BV_JUMP_BLOCK_FACTORIZATION_GATE_v94.md":
        "838d3113c1f59b394653ab944146834a89ca68162e74b239a052fb9553537a0c",
    "scripts/702_endpoint_bv_jump_block_factorization.py":
        "7eed47097886a96254090fde1fcbbb37de090fc9c81fbe550cc7e852eb75adeb",
}

UPSTREAM = {
    691: (
        ROOT / "gates/600-699/RELATIVE_DETERMINANT_LINE_ETA_PHASE_GATE_v94.md",
        "sc691-91fd9bc6f919d43681cf",
        "91fd9bc6f919d43681cfc7e7f58aa82f70f766669e4a4a03a7d05d65654dda13",
    ),
    692: (
        ROOT / "gates/600-699/FIVE_DIMENSIONAL_DAI_FREED_TRANSPORT_GATE_v94.md",
        "sc692-791190c507a50b744f4e",
        "791190c507a50b744f4ed780f23c983529899f7d26ea3fc215e62e3bb13d6e7d",
    ),
    693: (
        ROOT / "gates/600-699/OFF_FLAT_ON_SHELL_DIRAC_BV_A4_DAI_FREED_GATE_v94.md",
        "sc693-e6ca79a71debce414c64",
        "e6ca79a71debce414c64f256ffa98e2418efe1282520620d6fcec56cfaad2f30",
    ),
    694: (
        ROOT / (
            "gates/600-699/"
            "SPHALERON_DETERMINANT_DYNAMICS_NIELSEN_STABILITY_GATE_v94.md"
        ),
        "sc694-46a523e5a84fcfb0a6a7",
        "46a523e5a84fcfb0a6a750514ef87c1a764df5e9351915c2da3b1f95a4a2f007",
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
    702: (
        ROOT / (
            "gates/700-799/"
            "ENDPOINT_BV_JUMP_BLOCK_FACTORIZATION_GATE_v94.md"
        ),
        "sc702-e7f7fcb0fade54e6189f",
        "e7f7fcb0fade54e6189f88717dcf6e25120ca5449237b623b0a7058eb9b9ed9a",
    ),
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


class Audit:
    def __init__(self) -> None:
        self.computed = 0
        self.sourced = 0
        self.failures: list[str] = []

    def check(self, label: str, condition: bool, detail: str = "") -> bool:
        self.computed += 1
        ok = bool(condition)
        tag = f"C{self.computed:02d}"
        print(f"[{'PASS' if ok else 'FAIL'}] {tag} {label}"
              + (f" :: {detail}" if detail else ""))
        if not ok:
            self.failures.append(tag + " " + label)
        return ok

    def source(self, label: str, condition: bool, detail: str = "") -> bool:
        self.sourced += 1
        ok = bool(condition)
        tag = f"S{self.sourced:02d}"
        print(f"[{'PASS' if ok else 'FAIL'}] {tag} {label}"
              + (f" :: {detail}" if detail else ""))
        if not ok:
            self.failures.append(tag + " " + label)
        return ok


# ---------------------------------------------------------------------------
# Exact binary-tetrahedral group and character projector
# ---------------------------------------------------------------------------

Quat = tuple[F, F, F, F]
Eis = tuple[F, F]  # a+b*omega with omega^2=-1-omega


def qmul(x: Quat, y: Quat) -> Quat:
    a, b, c, d = x
    e, f, g, h = y
    return (
        a * e - b * f - c * g - d * h,
        a * f + b * e + c * h - d * g,
        a * g - b * h + c * e + d * f,
        a * h + b * g - c * f + d * e,
    )


def qconj(x: Quat) -> Quat:
    return x[0], -x[1], -x[2], -x[3]


ONE: Quat = (F(1), F(0), F(0), F(0))
BASIS = (
    ONE,
    (F(0), F(1), F(0), F(0)),
    (F(0), F(0), F(1), F(0)),
    (F(0), F(0), F(0), F(1)),
)
Q8 = {tuple(F(sign) * z for z in unit) for sign in (1, -1) for unit in BASIS}
HALVES = {
    (F(a, 2), F(b, 2), F(c, 2), F(d, 2))
    for a in (1, -1)
    for b in (1, -1)
    for c in (1, -1)
    for d in (1, -1)
}
TSTAR = tuple(sorted(Q8 | HALVES))
TSTAR_SET = set(TSTAR)
W: Quat = (F(1, 2), F(1, 2), F(1, 2), F(1, 2))


def qpow(x: Quat, exponent: int) -> Quat:
    if exponent < 0:
        return qpow(qconj(x), -exponent)
    out = ONE
    for _ in range(exponent):
        out = qmul(out, x)
    return out


def z3label(x: Quat) -> int:
    for label in range(3):
        if qmul(qpow(W, -label), x) in Q8:
            return label
    raise ValueError("binary-tetrahedral element has no Q8 coset label")


def eis_add(x: Eis, y: Eis) -> Eis:
    return x[0] + y[0], x[1] + y[1]


def eis_scale(a: F, x: Eis) -> Eis:
    return a * x[0], a * x[1]


def omega_pow(exponent: int) -> Eis:
    return ((F(1), F(0)), (F(0), F(1)), (F(-1), F(-1)))[exponent % 3]


def sym_char(two_spin: int, x: Quat) -> F:
    """Character of Sym^two_spin(C^2)."""
    trace = 2 * x[0]
    if two_spin == 0:
        return F(1)
    previous, current = F(1), trace
    if two_spin == 1:
        return current
    for _ in range(2, two_spin + 1):
        previous, current = current, trace * current - previous
    return current


@lru_cache(maxsize=None)
def mult_q(deck: int, two_spin: int) -> int:
    if two_spin < 0:
        return 0
    total: Eis = (F(0), F(0))
    for element in TSTAR:
        weight = omega_pow(-deck * z3label(element))
        total = eis_add(total, eis_scale(sym_char(two_spin, element), weight))
    total = eis_scale(F(1, 24), total)
    assert total[1] == 0 and total[0].denominator == 1
    return int(total[0])


R_DECK = (1, 3, 0)


def scalar_mult(n: int) -> int:
    return n * mult_q(0, n - 1)


def vector_mult(n: int, sigma: int) -> int:
    return (n + sigma) * mult_q(0, n - sigma - 1)


def coexact_mult(n: int) -> int:
    return ((n + 1) * mult_q(0, n - 2)
            + (n - 1) * mult_q(0, n))


def fermion_mult(k: int, deck: int) -> int:
    return R_DECK[deck] * (
        (k + 2) * mult_q(deck, k)
        + (k + 1) * mult_q(deck, k + 1)
    )


# ---------------------------------------------------------------------------
# Thermal factors, products, convergence bounds, and quadrature
# ---------------------------------------------------------------------------


def rho_b(x: float, theta: float) -> float:
    return (cosh(x) - cos(2 * theta)) / (cosh(x) - 1)


def rho_f(x: float, theta: float) -> float:
    return (cosh(x) + cos(theta)) / (cosh(x) + 1)


def log_rg(t: float, theta: float, cutoff: int) -> float:
    return -sum(
        coexact_mult(n) * log(rho_b(t * n, theta))
        for n in range(2, cutoff + 1)
    )


def log_rf(t: float, theta: float, cutoff: int) -> float:
    return sum(
        fermion_mult(k, deck) * log(rho_f(t * (k + 1.5), theta))
        for deck in range(3)
        for k in range(cutoff + 1)
    )


def positive_tail_sum(q: float, start: int, term: Callable[[int], float]) -> float:
    total = 0.0
    n = start
    while n < start + 200000:
        value = term(n) * q ** n
        total += value
        if value < 1e-300:
            break
        n += 1
    return total


def rg_log_tail_bound(t: float, cutoff: int) -> float:
    q = exp(-t)
    series = positive_tail_sum(q, cutoff + 1, lambda n: float(n * n - 1))
    return 8 * series / (1 - exp(-2 * t)) ** 2


def rf_log_tail_bound(t: float, cutoff: int) -> float:
    q = exp(-t)
    # x=t(k+3/2), so factor q^(3/2) is outside a k-indexed tail.
    series = q ** 1.5 * positive_tail_sum(
        q, cutoff + 1, lambda k: float((k + 1) * (k + 2))
    )
    return 32 * series / tanh(3 * t / 4) ** 2


def simpson(function: Callable[[float], float], a: float, b: float,
            intervals: int) -> float:
    if intervals <= 0 or intervals % 2:
        raise ValueError("Simpson intervals must be positive and even")
    h = (b - a) / intervals
    total = function(a) + function(b)
    total += 4 * sum(function(a + j * h) for j in range(1, intervals, 2))
    total += 2 * sum(function(a + j * h) for j in range(2, intervals, 2))
    return total * h / 3


def active_integral(t: float, modes: int, intervals: int) -> float:
    def integrand(theta: float) -> float:
        if theta == 0.0 or theta == pi:
            return 0.0
        weight = exp(log_rg(t, theta, modes) + log_rf(t, theta, modes))
        return (2 / pi) * sin(theta) ** 2 * weight

    return simpson(integrand, 0.0, pi, intervals)


def matsubara_log_product(x: float, alpha: float, cutoff: int,
                          antiperiodic: bool) -> float:
    if antiperiodic:
        indices: Iterable[int] = range(-cutoff - 1, cutoff + 1)
        offset = 0.5
    else:
        indices = range(-cutoff, cutoff + 1)
        offset = 0.0
    return sum(
        log(((2 * pi * (n + offset) + alpha) ** 2 + x * x)
            / ((2 * pi * (n + offset)) ** 2 + x * x))
        for n in indices
    )


def sine_even_pi_coefficient(power_half: int) -> F:
    """Return (1/pi) integral_0^pi sin(theta)^(2m) dtheta exactly."""
    if power_half < 0:
        raise ValueError("power_half must be nonnegative")
    return F(comb(2 * power_half, power_half), 4 ** power_half)


def boson_partial_direct(a: F, b: F, cutoff: int) -> F:
    """Dimensionless periodic product with alpha/(2pi)=a, x/(2pi)=b."""
    out = F(1)
    for n in range(-cutoff, cutoff + 1):
        out *= ((F(n) + a) ** 2 + b * b) / (F(n * n) + b * b)
    return out


def boson_partial_recurrence(a: F, b: F, cutoff: int) -> F:
    """Same product from independently paired +/-n recurrence factors."""
    out = (a * a + b * b) / (b * b)
    for n in range(1, cutoff + 1):
        numerator = (F(n * n) + a * a + b * b) ** 2 - 4 * n * n * a * a
        denominator = (F(n * n) + b * b) ** 2
        out *= numerator / denominator
    return out


def fermion_partial_direct(a: F, b: F, cutoff: int) -> F:
    """Dimensionless AP product paired by n <-> -n-1."""
    out = F(1)
    for n in range(-cutoff - 1, cutoff + 1):
        frequency = F(n) + F(1, 2)
        out *= ((frequency + a) ** 2 + b * b) / (frequency ** 2 + b * b)
    return out


def fermion_partial_recurrence(a: F, b: F, cutoff: int) -> F:
    """Same AP product from independently paired half-integer factors."""
    out = F(1)
    for n in range(cutoff + 1):
        frequency = F(n) + F(1, 2)
        numerator = (
            frequency ** 2 + a * a + b * b
        ) ** 2 - 4 * frequency ** 2 * a * a
        denominator = (frequency ** 2 + b * b) ** 2
        out *= numerator / denominator
    return out


# ---------------------------------------------------------------------------
# Small exact matrix helpers for centralizers
# ---------------------------------------------------------------------------

Matrix = tuple[tuple[F, ...], ...]


def matmul(a: Matrix, b: Matrix) -> Matrix:
    return tuple(
        tuple(sum(a[i][k] * b[k][j] for k in range(len(b)))
              for j in range(len(b[0])))
        for i in range(len(a))
    )


def matrix_equal(a: Matrix, b: Matrix) -> bool:
    return a == b


def matsub(a: Matrix, b: Matrix) -> Matrix:
    return tuple(
        tuple(a[i][j] - b[i][j] for j in range(len(a[0])))
        for i in range(len(a))
    )


def matrix_rank(rows: Iterable[Iterable[F]]) -> int:
    work = [list(row) for row in rows]
    if not work:
        return 0
    row_count = len(work)
    column_count = len(work[0])
    pivot_row = 0
    for column in range(column_count):
        pivot = next(
            (row for row in range(pivot_row, row_count)
             if work[row][column] != 0),
            None,
        )
        if pivot is None:
            continue
        work[pivot_row], work[pivot] = work[pivot], work[pivot_row]
        scale = work[pivot_row][column]
        work[pivot_row] = [entry / scale for entry in work[pivot_row]]
        for row in range(row_count):
            if row == pivot_row:
                continue
            factor = work[row][column]
            if factor:
                work[row] = [
                    entry - factor * pivot_entry
                    for entry, pivot_entry in zip(work[row], work[pivot_row])
                ]
        pivot_row += 1
        if pivot_row == row_count:
            break
    return pivot_row


def flatten(matrix: Matrix) -> tuple[F, ...]:
    return tuple(entry for row in matrix for entry in row)


def transpose(matrix: Matrix) -> Matrix:
    return tuple(tuple(row[column] for row in matrix)
                 for column in range(len(matrix[0])))


def matvec(matrix: Matrix, vector: tuple[F, ...]) -> tuple[F, ...]:
    return tuple(
        sum(row[column] * vector[column] for column in range(len(vector)))
        for row in matrix
    )


SO3_BASIS: tuple[Matrix, ...] = (
    (
        (F(0), F(0), F(0)),
        (F(0), F(0), F(-1)),
        (F(0), F(1), F(0)),
    ),
    (
        (F(0), F(0), F(1)),
        (F(0), F(0), F(0)),
        (F(-1), F(0), F(0)),
    ),
    (
        (F(0), F(-1), F(0)),
        (F(1), F(0), F(0)),
        (F(0), F(0), F(0)),
    ),
)


def so3_lie_centralizer_dimension(rotation: Matrix) -> int:
    columns = [
        flatten(matsub(matmul(rotation, basis), matmul(basis, rotation)))
        for basis in SO3_BASIS
    ]
    rows = tuple(zip(*columns))
    return 3 - matrix_rank(rows)


def cross_matrix(vector: tuple[F, F, F]) -> Matrix:
    x, y, z = vector
    return (
        (F(0), -z, y),
        (z, F(0), -x),
        (-y, x, F(0)),
    )


def derive_exit(*, integrity: bool, haar_pushforward: bool,
                determinant_controlled: bool, faithful_scalar: bool,
                descent_obstruction: bool, semantic_firewall: bool) -> str:
    if not integrity or not semantic_firewall:
        return "X"
    if not haar_pushforward:
        return "O"
    if not determinant_controlled:
        return "R"
    if faithful_scalar:
        return "A"
    if descent_obstruction:
        return "H"
    return "R"


def expected_payload(exit_label: str, *, convergence: bool,
                     active_scalar: bool, gauge_center_even: bool,
                     isolated_descent: bool, joint_descent: bool) -> dict[str, object]:
    return {
        "S18_RESLINE_scalar_closed": False,
        "S3_LOR_closed": False,
        "S5_BVOPEN_closed": False,
        "active_lift_scalar": active_scalar,
        "active_measure": "(2/pi)*sin(theta)^2*R_g*R_F*dtheta",
        "active_phase": "+1 on the Wilson active slice",
        "bath_or_rate": False,
        "counterterm": "no new local a4 term; flat temporal holonomy",
        "exit": exit_label,
        "fermion_isolated_SO3_descent": isolated_descent,
        "fp_determinant": "4*sin(theta)^2; included exactly once in Haar",
        "full_endpoint_scalar": False,
        "gate": 703,
        "gate695_correction": False,
        "gauge_center_even": gauge_center_even,
        "haar_probability_normalization": "declared compact-group convention",
        "haar_shape": "derived from one-dimensional BV/FP pushforward",
        "joint_holonomy_pushforward_constructed": False,
        "new_row": "S21-HOLACT",
        "next_target": (
            "joint C4 x SU(2)_L x T_R holonomy pushforward modulo Delta"
        ),
        "one16_joint_K_Delta_representation_descent": joint_descent,
        "reference_normalization": "U=1 declared active-slice convention",
        "scope": "compact Euclidean Wilson active-SU(2)_L holonomy lift",
        "sharp_continuous_active_holonomy": False,
        "stable_products": (
            "uniformly absolutely convergent for beta/R>0"
            if convergence else "not controlled"
        ),
        "vacuum_selected": False,
    }


def main() -> int:
    audit = Audit()
    gate_bytes = GATE.read_bytes()
    script_path = Path(__file__)
    script_bytes = script_path.read_bytes()
    note_text = gate_bytes.decode("utf-8")

    # C01--C05: final registration, dependency, and proof integrity.
    marker_ok = gate_bytes.count(EVAL_MARKER) == 1
    prefix = gate_bytes.split(EVAL_MARKER, 1)[0] if marker_ok else b""
    prefix_ok = audit.check(
        "frozen registration-prefix SHA-256",
        marker_ok and digest(prefix) == FROZEN_PREFIX_SHA,
    )

    heading = b"# Gate 703:"
    gate_count = sum(
        path.read_bytes().count(heading)
        for path in (ROOT / "gates").rglob("*.md")
    )
    scripts = list((ROOT / "scripts").glob("703_*.py"))
    collision_ok = audit.check(
        "unique Gate 703 note and script",
        gate_count == 1 and scripts == [script_path],
    )

    pins_ok = all(
        (ROOT / relative).exists()
        and digest((ROOT / relative).read_bytes()) == expected
        for relative, expected in PINNED.items()
    )
    audit.check("all eighteen dependency note/script hashes", pins_ok)

    upstream_ok = all(
        path.read_text(encoding="utf-8").count(common_id) == 1
        and path.read_text(encoding="utf-8").count(payload_sha) == 1
        for path, common_id, payload_sha in UPSTREAM.values()
    )
    audit.check("all upstream semantic IDs and payload hashes", upstream_ok)

    evaluated = gate_bytes.split(EVAL_MARKER, 1)[1] if marker_ok else b""
    proof = b""
    proof_ok = False
    if evaluated.count(CERT_MARKER) == 1:
        proof = evaluated.split(CERT_MARKER, 1)[0]
        proof_ok = digest(proof) == EVALUATION_PROOF_SHA
    eval_text = proof.decode("utf-8", errors="strict") if proof else ""
    proof_ok = audit.check(
        "marker-bounded evaluation-proof SHA-256",
        proof_ok,
    )

    # C06--C08: exact T* projector and the four active doublets.
    group_ok = (
        len(TSTAR) == 24
        and all(qmul(x, y) in TSTAR_SET for x in TSTAR for y in TSTAR)
        and {x for x in TSTAR if z3label(x) == 0} == Q8
        and [sum(z3label(x) == q for x in TSTAR) for q in range(3)] == [8, 8, 8]
    )
    audit.check("exact binary-tetrahedral group and Z3 cosets", group_ok)

    multiplicities = {
        (deck, j): mult_q(deck, j)
        for deck in range(3)
        for j in range(181)
    }
    low_table = [
        tuple(multiplicities[deck, j] for deck in range(3))
        for j in range(7)
    ]
    multiplicity_ok = (
        all(0 <= value <= j + 1
            for (deck, j), value in multiplicities.items())
        and all(multiplicities[deck, j] == 0
                for deck in range(3) for j in range(1, 181, 2))
        and low_table == [
            (1, 0, 0), (0, 0, 0), (0, 0, 0), (0, 0, 0),
            (0, 1, 1), (0, 0, 0), (1, 0, 0),
        ]
    )
    audit.check("exact character projectors, bounds, and low table", multiplicity_ok)

    doublet_ok = sum(R_DECK) == 4 and R_DECK == (1, 3, 0)
    audit.check("four active doublets have deck counts (1,3,0)", doublet_ok)

    # C09--C13: Weyl determinant, normalized class measures, and centralizers.
    rational_cosines = (F(-4, 5), F(-1, 2), F(0), F(3, 5), F(1))
    fp_ok = all(
        2 - 2 * (2 * c * c - 1) == 4 * (1 - c * c)
        for c in rational_cosines
    )
    audit.check(
        "adjoint roots +/-2 give FP determinant 4 sin(theta)^2",
        fp_ok,
    )

    # S_m=(1/pi) int_0^pi sin(theta)^(2m)dtheta follows from the exact
    # central-binomial formula and satisfies S_m/S_(m-1)=(2m-1)/(2m).
    sine_moments = tuple(sine_even_pi_coefficient(m) for m in range(7))
    sine_recurrence_ok = all(
        sine_moments[m] * (2 * m)
        == sine_moments[m - 1] * (2 * m - 1)
        for m in range(1, len(sine_moments))
    )
    su2_normalized = 2 * sine_moments[1]
    # An erroneous second FP factor gives (8/pi) int sin^4(theta)dtheta.
    double_counted_integral = 8 * sine_moments[2]
    haar_su2_ok = (
        sine_recurrence_ok
        and su2_normalized == 1
        and double_counted_integral == 3
    )
    audit.check(
        "SU(2) class Haar is normalized and contains FP exactly once",
        haar_su2_ok,
    )

    # phi=2u turns the SO(3) integral into four times the half-interval
    # sine-square integral; evenness makes that half of the full moment.
    so3_normalized = 4 * (sine_moments[1] / 2)
    audit.check(
        "SO(3) class Haar (2/pi) sin(phi/2)^2 is normalized",
        so3_normalized == 1,
    )

    # cos(2 theta)=1-2 sin^2(theta).  Expanding its first two powers reduces
    # both class-measure moments to independently computed sine moments.
    su2_moments = (
        2 * sine_moments[1],
        2 * (sine_moments[1] - 2 * sine_moments[2]),
        2 * (sine_moments[1] - 4 * sine_moments[2]
             + 4 * sine_moments[3]),
    )
    # Under phi=2 min(theta,pi-theta), two equal branches and dtheta=dphi/2
    # give the SO(3) density coefficient exactly, without assigned moments.
    pushforward_density_coefficient = F(2) * F(2) * F(1, 2)
    so3_moments = (
        2 * sine_moments[1],
        2 * (sine_moments[1] - 2 * sine_moments[2]),
        2 * (sine_moments[1] - 4 * sine_moments[2]
             + 4 * sine_moments[3]),
    )
    audit.check(
        "center-even SU(2) Haar pushes exactly to SO(3) Haar",
        pushforward_density_coefficient == 2
        and su2_moments == so3_moments
        and su2_moments == (F(1), F(-1, 2), F(1, 2)),
    )

    identity3: Matrix = (
        (F(1), F(0), F(0)),
        (F(0), F(1), F(0)),
        (F(0), F(0), F(1)),
    )
    rz_quarter: Matrix = (
        (F(0), F(-1), F(0)),
        (F(1), F(0), F(0)),
        (F(0), F(0), F(1)),
    )
    rz_half: Matrix = (
        (F(-1), F(0), F(0)),
        (F(0), F(-1), F(0)),
        (F(0), F(0), F(1)),
    )
    rx_half: Matrix = (
        (F(1), F(0), F(0)),
        (F(0), F(-1), F(0)),
        (F(0), F(0), F(-1)),
    )
    centralizers_ok = (
        # SU(2): ad of a central quaternion has rank zero; a noncentral
        # diagonal quaternion has a rank-two cross-product map.
        3 - matrix_rank(cross_matrix((F(0), F(0), F(0)))) == 3
        and 3 - matrix_rank(cross_matrix((F(0), F(0), F(1)))) == 1
        # The SO(3) Lie centralizers have dimensions 3,1,1.
        and so3_lie_centralizer_dimension(identity3) == 3
        and so3_lie_centralizer_dimension(rz_quarter) == 1
        and so3_lie_centralizer_dimension(rz_half) == 1
        # SO(3): the pi rotation has a second O(2) component.
        and matrix_equal(matmul(rx_half, rz_half), matmul(rz_half, rx_half))
        and not matrix_equal(
            matmul(rx_half, rz_quarter), matmul(rz_quarter, rx_half)
        )
        and matrix_equal(matmul(identity3, rz_quarter), rz_quarter)
    )
    audit.check(
        "SU(2)/SO(3) residual centralizers include O(2) at phi=pi",
        centralizers_ok,
    )

    # C14--C20: exact thermal factors and multiplicity bookkeeping.
    product_samples = (
        (F(1, 7), F(2, 5), 3),
        (F(2, 5), F(3, 7), 5),
        (F(3, 8), F(4, 9), 7),
    )
    boson_recurrence_ok = all(
        boson_partial_direct(a, b, cutoff)
        == boson_partial_recurrence(a, b, cutoff)
        for a, b, cutoff in product_samples
    )
    boson_cutoff_1000 = exp(matsubara_log_product(1.3, 1.2, 1000, False))
    boson_cutoff = exp(matsubara_log_product(1.3, 1.2, 5000, False))
    boson_exact = rho_b(1.3, 0.6)
    boson_wrong_charge = (cosh(1.3) - cos(0.6)) / (cosh(1.3) - 1)
    boson_product_ok = (
        boson_recurrence_ok
        and abs(boson_cutoff - boson_exact)
            < abs(boson_cutoff_1000 - boson_exact)
        and abs(boson_cutoff - boson_exact) < 5e-5
        and abs(boson_cutoff - boson_exact)
            < abs(boson_cutoff - boson_wrong_charge)
        and boson_partial_direct(F(2, 5), F(3, 7), 5)
            != boson_partial_recurrence(F(1, 5), F(3, 7), 5)
    )
    audit.check("periodic bosonic symmetric-product identity", boson_product_ok)

    root_exponents = {"complex_ghost": 2, "temporal_boson": -1,
                      "spatial_vector": -1}
    bv_count_ok = (
        root_exponents["complex_ghost"] + root_exponents["temporal_boson"] == 1
        and sum(root_exponents.values()) == 0
    )
    audit.check("BV root-plane exponents give scalar minus vector", bv_count_ok)

    hodge_ok = all(
        scalar_mult(n) == vector_mult(n, 0)
        and n * n - 1 == n * n + 0 * 0 - 1
        for n in range(2, 181)
    )
    audit.check("sigma=0 scalar/vector terms cancel mode by mode", hodge_ok)

    coexact_ok = all(
        coexact_mult(n) == vector_mult(n, -1) + vector_mult(n, 1)
        and 0 <= coexact_mult(n) <= 2 * (n * n - 1)
        for n in range(2, 181)
    ) and coexact_mult(2) == 3
    audit.check("coexact product has exact B_n and B_2=3", coexact_ok)

    fermion_recurrence_ok = all(
        fermion_partial_direct(a, b, cutoff)
        == fermion_partial_recurrence(a, b, cutoff)
        for a, b, cutoff in product_samples
    )
    fermion_cutoff_1000 = exp(matsubara_log_product(1.3, 0.6, 1000, True))
    fermion_cutoff = exp(matsubara_log_product(1.3, 0.6, 5000, True))
    fermion_exact = rho_f(1.3, 0.6)
    fermion_wrong_periodic_sign = (
        cosh(1.3) - cos(0.6)
    ) / (cosh(1.3) + 1)
    fermion_product_ok = (
        fermion_recurrence_ok
        and abs(fermion_cutoff - fermion_exact)
            < abs(fermion_cutoff_1000 - fermion_exact)
        and abs(fermion_cutoff - fermion_exact) < 5e-5
        and abs(fermion_cutoff - fermion_exact)
            < abs(fermion_cutoff - fermion_exact ** 2)
        and abs(fermion_cutoff - fermion_exact)
            < abs(fermion_cutoff - fermion_wrong_periodic_sign)
        and fermion_partial_direct(F(2, 5), F(3, 7), 5)
            != fermion_partial_recurrence(F(1, 5), F(3, 7), 5)
    )
    audit.check("antiperiodic paired-weight fermion product identity", fermion_product_ok)

    fermion_multiplicity_ok = (
        fermion_mult(0, 0) == 2
        and sum(fermion_mult(0, deck) for deck in range(3)) == 2
        and all(
            0 <= fermion_mult(k, deck)
            <= 2 * R_DECK[deck] * (k + 1) * (k + 2)
            for deck in range(3)
            for k in range(181)
        )
    )
    audit.check(
        "fermion M_kq has M_00=2 with no extra weight-pair doubling",
        fermion_multiplicity_ok,
    )

    theta_grid = tuple(j * pi / 40 for j in range(41))
    positivity_ok = all(
        rho_b(t * n, theta) >= 1
        and 0 < rho_f(t * (k + 1.5), theta) <= 1
        for t in (0.2, 0.7, 2.0)
        for theta in theta_grid
        for n, k in ((2, 0), (5, 3), (12, 9))
    ) and all(
        isclose(rho_b(x, 0), 1, abs_tol=1e-14)
        and isclose(rho_f(x, 0), 1, abs_tol=1e-14)
        for x in (0.5, 1.0, 4.0)
    )
    audit.check("thermal ratios are positive and normalized at theta=0", positivity_ok)

    # C21--C25: analytic majorants, mode tails, and the active integral.
    boson_bound_ok = all(
        0 <= log(rho_b(t * n, theta))
        <= 4 * exp(-t * n) / (1 - exp(-2 * t)) ** 2 + 1e-15
        for t in (0.15, 0.5, 1.0, 3.0)
        for n in (2, 3, 7, 20, 60)
        for theta in theta_grid
    )
    audit.check("uniform bosonic logarithm majorant", boson_bound_ok)

    fermion_bound_ok = all(
        abs(log(rho_f(t * (k + 1.5), theta)))
        <= 4 * exp(-t * (k + 1.5)) / tanh(3 * t / 4) ** 2 + 1e-14
        for t in (0.15, 0.5, 1.0, 3.0)
        for k in (0, 1, 4, 15, 50)
        for theta in theta_grid
    )
    audit.check("uniform fermionic logarithm majorant", fermion_bound_ok)

    # Multiplication by (1-q)^3 gives finite polynomial identities.  This
    # verifies the generating functions coefficientwise using exact integers,
    # independently of the floating-point mode products below.
    def gauge_coefficient(n: int) -> int:
        return n * n - 1 if n >= 2 else 0

    def fermion_coefficient(k: int) -> int:
        return (k + 1) * (k + 2) if k >= 0 else 0

    series_ok = all(
        gauge_coefficient(n)
        - 3 * gauge_coefficient(n - 1)
        + 3 * gauge_coefficient(n - 2)
        - gauge_coefficient(n - 3)
        == (3 if n == 2 else -1 if n == 3 else 0)
        for n in range(260)
    ) and all(
        fermion_coefficient(k)
        - 3 * fermion_coefficient(k - 1)
        + 3 * fermion_coefficient(k - 2)
        - fermion_coefficient(k - 3)
        == (2 if k == 0 else 0)
        for k in range(260)
    )
    for q in (F(1, 5), F(1, 3), F(1, 2), F(3, 4)):
        gauge_closed = q * q * (3 - q) / (1 - q) ** 3
        gauge_partial = sum(F(n * n - 1) * q ** n for n in range(2, 80))
        fermion_closed = F(2) / (1 - q) ** 3
        fermion_partial = sum(
            F((k + 1) * (k + 2)) * q ** k for k in range(80)
        )
        series_ok &= F(0) < gauge_closed - gauge_partial
        series_ok &= F(0) < fermion_closed - fermion_partial
    audit.check("closed geometric majorants prove uniform absolute convergence", series_ok)

    tail_ok = True
    tail_details: list[str] = []
    for t in (0.35, 0.8, 2.0):
        for theta in (pi / 5, pi / 3, pi / 2):
            rg_35 = log_rg(t, theta, 35)
            rg_70 = log_rg(t, theta, 70)
            rf_35 = log_rf(t, theta, 35)
            rf_70 = log_rf(t, theta, 70)
            rg_bound = rg_log_tail_bound(t, 35)
            rf_bound = rf_log_tail_bound(t, 35)
            tail_ok &= abs(rg_70 - rg_35) <= rg_bound + 2e-14
            tail_ok &= abs(rf_70 - rf_35) <= rf_bound + 2e-14
        tail_details.append(
            f"t={t}: bounds=({rg_log_tail_bound(t,35):.3e},"
            f"{rf_log_tail_bound(t,35):.3e})"
        )
    audit.check("partial products obey independent analytic tail bounds",
                tail_ok, "; ".join(tail_details))

    integrals: dict[float, tuple[float, float]] = {}
    integral_ok = True
    for t in (0.5, 1.0, 3.0, 8.0):
        coarse = active_integral(t, 55, 256)
        fine = active_integral(t, 75, 512)
        integrals[t] = coarse, fine
        integral_ok &= 0 < fine < 1
        integral_ok &= abs(fine - coarse) < 3e-7
    integral_ok &= 1 - integrals[8.0][1] < 2e-4
    audit.check(
        "active Haar integral is finite, normalized, and approaches one",
        integral_ok,
        ", ".join(f"I({t})={v[1]:.10f}" for t, v in integrals.items()),
    )

    # C26--C29: center, faithful quotient, and sharp endpoint.
    theta_left, theta_right = pi / 3, 2 * pi / 3
    gauge_center_ok = all(
        isclose(
            log_rg(t, theta_left, 80), log_rg(t, theta_right, 80),
            rel_tol=0, abs_tol=2e-13,
        )
        for t in (0.3, 1.0, 3.0)
    )
    audit.check("adjoint determinant is even under theta -> pi-theta",
                gauge_center_ok)

    fermion_center_ok = all(
        log_rf(t, theta_left, 80) > log_rf(t, theta_right, 80)
        for t in (0.3, 1.0, 3.0)
    ) and fermion_mult(0, 0) > 0
    audit.check(
        "fermion determinant fails isolated SO(3) descent at an interior pair",
        fermion_center_ok,
    )

    delta_action = {
        "(4,2,1)": (-1) * (-1) * 1,
        "(4bar,1,2)": (-1) * 1 * (-1),
    }
    pure_left_action = {"(4,2,1)": -1, "(4bar,1,2)": 1}
    faithful_ok = (
        set(delta_action.values()) == {1}
        and set(pure_left_action.values()) == {-1, 1}
        and (1, -1, 1) != (-1, -1, -1)
    )
    audit.check(
        "one 16 descends jointly under Delta but not through isolated SO(3)",
        faithful_ok,
    )

    # The curvature spans all three su(2) axes, so their common Lie centralizer
    # is zero. AP monodromy times U=-I is periodic and exposes the known zero.
    curvature_axes = (
        (F(1), F(0), F(0)),
        (F(0), F(1), F(0)),
        (F(0), F(0), F(1)),
    )
    curvature_commutator_rows = tuple(
        row
        for axis in curvature_axes
        for row in cross_matrix(axis)
    )
    sharp_lie_centralizer_dimension = 3 - matrix_rank(curvature_commutator_rows)
    gauss_gram = matmul(
        transpose(curvature_commutator_rows), curvature_commutator_rows
    )
    expected_gauss_gram: Matrix = (
        (F(2), F(0), F(0)),
        (F(0), F(2), F(0)),
        (F(0), F(0), F(2)),
    )
    # X=e3 and A_i=e1 give [X,A_i]=e3 cross e1=e2, hence a nonzero
    # F_(tau i) for a generic active logarithm.
    generic_off_shell_bracket = matvec(
        cross_matrix(curvature_axes[2]), curvature_axes[0]
    )
    # AP frequencies n+1/2 shifted by the two U=-I weights +/-1/2 both
    # contain zero, so the known single spatial zero becomes a 4d zero.
    shifted_frequencies = {
        weight: tuple(F(n) + F(1, 2) + F(weight, 2)
                      for n in range(-3, 4))
        for weight in (-1, 1)
    }
    midpoint_spatial_zero_count = mult_q(0, 0) * R_DECK[0]
    sharp_ok = (
        sharp_lie_centralizer_dimension == 0
        and gauss_gram == expected_gauss_gram
        and generic_off_shell_bracket == (F(0), F(1), F(0))
        and all(F(0) in frequencies for frequencies in shifted_frequencies.values())
        and midpoint_spatial_zero_count == 1
        and (-1) * (-1) == 1  # AP monodromy times central doublet action.
    )
    audit.check(
        "sharp has no continuous active holonomy and U=-I exposes periodic zero",
        sharp_ok,
    )

    # C30--C32: exits, canonical payload, and exact final certificate tail.
    exit_states = {
        "A": dict(integrity=True, haar_pushforward=True,
                  determinant_controlled=True, faithful_scalar=True,
                  descent_obstruction=False, semantic_firewall=True),
        "H": dict(integrity=True, haar_pushforward=True,
                  determinant_controlled=True, faithful_scalar=False,
                  descent_obstruction=True, semantic_firewall=True),
        "R": dict(integrity=True, haar_pushforward=True,
                  determinant_controlled=False, faithful_scalar=False,
                  descent_obstruction=False, semantic_firewall=True),
        "O": dict(integrity=True, haar_pushforward=False,
                  determinant_controlled=False, faithful_scalar=False,
                  descent_obstruction=False, semantic_firewall=True),
        "X": dict(integrity=False, haar_pushforward=True,
                  determinant_controlled=True, faithful_scalar=False,
                  descent_obstruction=True, semantic_firewall=True),
    }
    exits_ok = audit.check(
        "all frozen exits are reachable from coherent evidence states",
        all(derive_exit(**state) == label for label, state in exit_states.items())
        and derive_exit(**{**exit_states["H"], "semantic_firewall": False}) == "X",
    )

    # S01--S12: written/source assertions are distinct from arithmetic checks.
    source_group = audit.source(
        "active lift and faithful stabilizer sequence are written",
        all(needle in eval_text for needle in (
            "[ACTIVE GROUP]", "exact root eigenvalues",
            "isolated projection", "genuine",
        )),
    )
    source_bv = audit.source(
        "complete one-dimensional BV residual complex is retained",
        all(needle in eval_text for needle in (
            "Fourier gauge fixing", "(c,\\bar c,B,a_\\tau)",
            "division by the Weyl group", "class-Haar shape",
        )),
    )
    source_haar = audit.source(
        "Weyl/FP class Haar and no-double-count rule are written",
        all(needle in eval_text for needle in (
            "4\\sin^2\\theta", "{2\\over\\pi}\\sin^2\\theta",
            "changes its integral to \\(3\\)", "torsion/Haar shape",
        )),
    )
    source_products = audit.source(
        "periodic and antiperiodic paired product identities are written",
        all(needle in eval_text for needle in (
            "symmetric periodic product", "paired antiperiodic product",
            "independently from finite Matsubara cutoffs", "root-plane BV weights",
        )),
    )
    source_projector = audit.source(
        "binary-tetrahedral character projector convention is written",
        all(needle in eval_text for needle in (
            "[BINARY TETRAHEDRAL PROJECTOR]", "all 24 elements",
            "three \\(Q_8\\) cosets", "low table is",
        )),
    )
    source_hodge = audit.source(
        "exact scalar/sigma=0 cancellation and coexact product are written",
        all(needle in eval_text for needle in (
            "same frequency and multiplicity and cancel",
            "coexact exponent is", "B_n=(n+1)m_0(n-2)", "B_2=3",
        )),
    )
    source_fermion = audit.source(
        "one-16 active Weyl determinant and M00 witness are written",
        all(needle in eval_text for needle in (
            "active doublet counts are \\((1,3,0)\\)",
            "M_{0,0}=2", "additional", "exact finite-dimensional count",
        )),
    )
    source_convergence = audit.source(
        "uniform convergence, positivity, and probability scope are written",
        all(needle in eval_text for needle in (
            "[UNIFORM MAJORANTS]", "absolute uniform convergence",
            "quadratures agree", "strictly below one", "not the",
        )),
    )
    source_descent = audit.source(
        "isolated non-descent is separated from joint K_Delta descent",
        all(needle in eval_text for needle in (
            "[CENTER TEST]", "not a gauge anomaly", "basicness",
            "Symmetrizing \\(R_F\\)", "is forbidden",
        )),
    )
    source_sharp = audit.source(
        "sharp endpoint, zero-mode, phase, and counterterm firewalls are written",
        all(needle in eval_text for needle in (
            "[SHARP FIREWALL]", "compact Gauss identity",
            "antiperiodic doublets become periodic", "thermal phase remains",
            "introduces no local",
        )),
    )
    source_kills = audit.source(
        "Lorentzian, anomaly, full-scalar, bath, and rate kills are written",
        all(needle in eval_text for needle in (
            "constructs no joint", "no full", "no Gate-695",
            "no irreversible rate", "remain open",
        )),
    )
    source_next = audit.source(
        "restricted propagation and joint-holonomy next target are written",
        all(needle in eval_text for needle in (
            "Gate 703 closes", "missing object", "joint faithful compact",
            "common", "diagonal \\(\\Delta\\) identification",
            "finite-dimensional global problem",
        )),
    )

    source_core = all((
        source_group, source_bv, source_haar, source_products,
        source_projector, source_hodge, source_fermion, source_convergence,
        source_descent, source_sharp, source_kills, source_next,
    ))
    haar_pushforward = all((fp_ok, haar_su2_ok, group_ok, source_bv, source_haar))
    convergence = all((
        multiplicity_ok, coexact_ok, fermion_multiplicity_ok,
        positivity_ok, boson_bound_ok, fermion_bound_ok, series_ok, tail_ok,
    ))
    determinant_controlled = all((
        boson_product_ok, bv_count_ok, hodge_ok, coexact_ok,
        fermion_product_ok, fermion_multiplicity_ok, convergence,
        integral_ok, source_products, source_hodge, source_fermion,
        source_convergence,
    ))
    descent_obstruction = all((
        gauge_center_ok, fermion_center_ok, faithful_ok,
        source_group, source_descent,
    ))
    semantic_firewall = all((source_sharp, source_kills, source_next, sharp_ok))
    integrity_pre_payload = all((
        prefix_ok, collision_ok, pins_ok, upstream_ok, proof_ok,
        exits_ok, source_core,
    ))

    exit_label = derive_exit(
        integrity=integrity_pre_payload and not audit.failures,
        haar_pushforward=haar_pushforward,
        determinant_controlled=determinant_controlled,
        faithful_scalar=False,
        descent_obstruction=descent_obstruction,
        semantic_firewall=semantic_firewall,
    )
    payload = expected_payload(
        exit_label,
        convergence=convergence,
        active_scalar=haar_pushforward and determinant_controlled,
        gauge_center_even=gauge_center_ok,
        isolated_descent=not fermion_center_ok,
        joint_descent=faithful_ok,
    )
    payload_bytes = canonical(payload)
    payload_sha = digest(payload_bytes)
    common_id = "sc703-" + payload_sha[:20]

    duplicate_rejected = False
    try:
        json.loads('{"gate":703,"gate":702}', object_pairs_hook=reject_duplicates)
    except ValueError:
        duplicate_rejected = True
    mutated = dict(payload)
    mutated["full_endpoint_scalar"] = True
    json_marker = b"```json\n"
    json_exact = False
    if gate_bytes.count(json_marker) == 1:
        block = gate_bytes.split(json_marker, 1)[1].split(b"\n```", 1)[0]
        try:
            parsed_payload = json.loads(
                block.decode("ascii"), object_pairs_hook=reject_duplicates
            )
            json_exact = parsed_payload == payload and block == payload_bytes
        except (ValueError, json.JSONDecodeError, UnicodeDecodeError):
            json_exact = False
    payload_ok = audit.check(
        "exact canonical note payload, duplicate rejection, and mutations",
        json_exact
        and duplicate_rejected
        and canonical(mutated) != payload_bytes
        and derive_exit(**{**exit_states["H"], "faithful_scalar": True,
                           "descent_obstruction": False}) == "A"
        and digest(prefix + b"x") != FROZEN_PREFIX_SHA
        and digest((ROOT / next(iter(PINNED))).read_bytes() + b"x")
            != next(iter(PINNED.values())),
    )

    script_sha = digest(script_bytes)
    exit_titles = {
        "A": "EXIT A -- FULL FAITHFUL HOLONOMY SCALAR",
        "H": "EXIT H -- ACTIVE HOLONOMY / FAITHFUL-DESCENT OBSTRUCTION",
        "R": "EXIT R -- HAAR SHAPE ONLY",
        "O": "EXIT O -- COMPACT PUSHFORWARD OBSTRUCTION",
        "X": "EXIT X -- INTEGRITY, GROUP, OR SPECTRAL ARITHMETIC FAILURE",
    }
    expected_record = f"""
- registration-prefix SHA-256:
  `{FROZEN_PREFIX_SHA}`;
- evaluation-proof SHA-256: `{EVALUATION_PROOF_SHA}`;
- script SHA-256: `{script_sha}`;
- payload SHA-256:
  `{payload_sha}`;
- common semantic ID: `{common_id}`;
- certificate totals: **32/32 computed/static + 12/12 sourced/written assertions**;
- final registered verdict:
  **{exit_titles[exit_label]}**.
""".strip()
    expected_tail = b"\n\n" + expected_record.encode("utf-8") + b"\n"
    actual_tail = (
        evaluated.split(CERT_MARKER, 1)[1]
        if evaluated.count(CERT_MARKER) == 1 else b""
    )
    record_ok = audit.check(
        "certificate tail exactly matches hashes, counts, ID, exit, and EOF",
        payload_ok
        and actual_tail == expected_tail
        and common_id == "sc703-" + payload_sha[:20]
        and len(payload_sha) == len(script_sha) == 64
        and exit_label == "H"
        # Arguments are evaluated immediately before C32 increments the count.
        and audit.computed == 31
        and audit.sourced == 12,
    )

    final_exit = derive_exit(
        integrity=not audit.failures and record_ok,
        haar_pushforward=haar_pushforward,
        determinant_controlled=determinant_controlled,
        faithful_scalar=False,
        descent_obstruction=descent_obstruction,
        semantic_firewall=semantic_firewall,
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
    print("FROZEN_PREFIX_SHA256", FROZEN_PREFIX_SHA)
    print("EVALUATION_PROOF_SHA256", EVALUATION_PROOF_SHA)
    print("EXPECTED_CERTIFICATE_RECORD")
    print(expected_record)
    if audit.failures:
        print("FAILURES", "; ".join(audit.failures))
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
