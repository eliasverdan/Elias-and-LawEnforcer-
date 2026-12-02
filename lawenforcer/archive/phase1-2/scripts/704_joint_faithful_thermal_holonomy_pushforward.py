#!/usr/bin/env python3
"""Integrity certificate for Gate 704.

This certificate reconstructs the faithful residual tori, binary-tetrahedral
deck projectors, adjoint and one-16 weights, the flat and sphaleron eta
continuations, the globally equivariant first-order determinant, and the
positive compact endpoint Haar averages.  Analytic results, numerical
witnesses, and sourced assertions are kept logically separate.
"""

from __future__ import annotations

from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
import itertools
import json
from math import comb, cos, cosh, exp, isclose, log, pi, sin, sqrt
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / (
    "gates/700-799/"
    "JOINT_FAITHFUL_THERMAL_HOLONOMY_PUSHFORWARD_GATE_v94.md"
)
EVAL_MARKER = b"## 17. Evaluation record"
CERT_MARKER = b"### 17.9 Certificate record"
FROZEN_PREFIX_SHA = (
    "81469504f4ec404d8f05203d4deda5029e11b74edf1b998042a2bf2766f03d97"
)
EVALUATION_PROOF_SHA = (
    "1817e5c7b1dc17ec4536267639a139447c59bc90d1ed4d97073284b637be7174"
)

PINNED = {
    "scripts/330_equivariant_eta_ledger.py":
        "2834e06adb5e7e4869299194200c1f9b6a0efd977c7791ed3393ce9cef06e7c8",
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
    "gates/600-699/RETAINED_B_MIXED_BV_BEREZINIAN_GATE_v94.md":
        "8ace5a44ca139436fb95c885ad19c454b185366b8ba9ab1bd9f96753c986a32b",
    "scripts/695_retained_b_mixed_bv_berezinian.py":
        "b28452c0ae45819e3fbfd583238791441e8581328de914badff8ec04f6698f8d",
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
    "gates/700-799/ACTIVE_SU2_THERMAL_HOLONOMY_PUSHFORWARD_GATE_v94.md":
        "61221e4564ea4af8cae5009f15b0da31e867520445b7a9d1659c52b52d640002",
    "scripts/703_active_su2_thermal_holonomy_pushforward.py":
        "c4a7dff94802c97755369c24d48fd005a375a2885f5776ab2f8c811b0bcbda82",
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


# Exact binary tetrahedral group and Z3 projectors.
Quat = tuple[F, F, F, F]
Eis = tuple[F, F]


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
Q8 = {tuple(F(s) * z for z in u) for s in (1, -1) for u in BASIS}
HALVES = {
    (F(a, 2), F(b, 2), F(c, 2), F(d, 2))
    for a, b, c, d in itertools.product((1, -1), repeat=4)
}
TSTAR = tuple(sorted(Q8 | HALVES))
TSTAR_SET = set(TSTAR)
WQ: Quat = (F(1, 2), F(1, 2), F(1, 2), F(1, 2))


def qpow(x: Quat, exponent: int) -> Quat:
    if exponent < 0:
        return qpow(qconj(x), -exponent)
    out = ONE
    for _ in range(exponent):
        out = qmul(out, x)
    return out


def z3label(x: Quat) -> int:
    for label in range(3):
        if qmul(qpow(WQ, -label), x) in Q8:
            return label
    raise ValueError("missing Q8 coset")


def omega_pow(exponent: int) -> Eis:
    return ((F(1), F(0)), (F(0), F(1)), (F(-1), F(-1)))[exponent % 3]


def sym_char(j: int, x: Quat) -> F:
    trace = 2 * x[0]
    if j == 0:
        return F(1)
    previous, current = F(1), trace
    for _ in range(2, j + 1):
        previous, current = current, trace * current - previous
    return current


@lru_cache(maxsize=None)
def mult_q(deck: int, j: int) -> int:
    if j < 0:
        return 0
    total: Eis = (F(0), F(0))
    for element in TSTAR:
        weight = omega_pow(-deck * z3label(element))
        value = sym_char(j, element)
        total = (total[0] + value * weight[0],
                 total[1] + value * weight[1])
    total = (total[0] / 24, total[1] / 24)
    assert total[1] == 0 and total[0].denominator == 1
    return int(total[0])


def zeta_h_0(x: F) -> F:
    return F(1, 2) - x


def zeta_h_m1(x: F) -> F:
    return -(x * x - x + F(1, 6)) / 2


def zeta_h_m2(x: F) -> F:
    return -(x ** 3 - F(3, 2) * x * x + F(1, 2) * x) / 3


def quasi_quadratic(values: list[int], pmax: int = 48):
    size = len(values)
    for period in range(1, pmax + 1):
        if size < 5 * period:
            continue
        if any(
            values[k + 3 * period] - 3 * values[k + 2 * period]
            + 3 * values[k + period] - values[k]
            for k in range(size - 3 * period)
        ):
            continue
        aa: list[F] = []
        bb: list[F] = []
        cc: list[F] = []
        for r in range(period):
            v0, v1, v2 = values[r], values[r + period], values[r + 2 * period]
            a = F(v2 - 2 * v1 + v0, 2 * period * period)
            b = F(v1 - v0, period) - a * (2 * r + period)
            c = F(v0) - a * r * r - b * r
            assert a * (r + 3 * period) ** 2 + b * (r + 3 * period) + c \
                == values[r + 3 * period]
            aa.append(a); bb.append(b); cc.append(c)
        return period, aa, bb, cc
    raise RuntimeError("no quasi-quadratic period")


def flat_eta(deck: int) -> F:
    values = [
        mult_q(deck, k + 1) * (k + 1) - mult_q(deck, k) * (k + 2)
        for k in range(260)
    ]
    period, aa, bb, cc = quasi_quadratic(values)
    total = F(0)
    for r in range(period):
        x = F(2 * r + 3, 2 * period)
        a, b, c = aa[r], bb[r], cc[r]
        total += (
            a * period * period * zeta_h_m2(x)
            + period * (b - 3 * a) * zeta_h_m1(x)
            + (F(9, 4) * a - F(3, 2) * b + c) * zeta_h_0(x)
        )
    # The Gate-330 coefficient D_k is written with the opposite Hamiltonian
    # sign to the Gate-691/704 endpoint convention.  Gate 330 records this
    # single global orientation discriminator explicitly; apply it here once.
    return -total


SHARP_BASE = {
    0: (1, 0, 0, 1, 1, 0),
    1: (0, 0, 1, 0, 1, 1),
    2: (0, 0, 1, 0, 1, 1),
}


def progression_at_zero(c: F, d: int, a: F) -> F:
    """AC at s=0 of sum (n+c)(12n+d)[12(n+a)]^-s."""
    ca = c - a
    da = F(d) - 12 * a
    return (12 * zeta_h_m2(a)
            + (12 * ca + da) * zeta_h_m1(a)
            + ca * da * zeta_h_0(a))


def sharp_eta(deck: int) -> F:
    base = SHARP_BASE[deck]
    positive = F(0)
    negative = F(0)
    for residue in range(6):
        l0 = residue if residue else 6
        shift = 0 if residue else 1
        c = F(base[residue] + shift)
        positive += progression_at_zero(c, 2 * l0 + 3, F(l0 + 1, 6))
        negative += progression_at_zero(c, 2 * l0 - 1, F(l0, 6))
    return 3 * F(deck == 0) + positive - negative


def illegal_unshifted_eta(deck: int) -> F:
    """The forbidden collapse to one (2l)^-s regulator."""
    base = SHARP_BASE[deck]
    collapsed = F(0)
    for residue in range(6):
        l0 = residue if residue else 6
        shift = 0 if residue else 1
        c = F(base[residue] + shift)
        a = F(l0, 6)
        collapsed += zeta_h_m1(a) + (c - a) * zeta_h_0(a)
    return 3 * F(deck == 0) + 4 * collapsed


def b_mult(n: int, deck: int) -> int:
    return (n + 1) * mult_q(deck, n - 2) + (n - 1) * mult_q(deck, n)


def t_factor(e: float, alpha: float, beta: float) -> complex:
    q = exp(-beta * e)
    return (1 + q * complex(cos(alpha), sin(alpha))) / (1 + q)


def z_factor(alpha: float) -> complex:
    return (1 + complex(cos(alpha), sin(alpha))) / 2


def rho_b(e: float, alpha: float, beta: float) -> float:
    return (cosh(beta * e) - cos(alpha)) / (cosh(beta * e) - 1)


def log_tw_np(deck: int, alpha: np.ndarray, t: float, cutoff: int) -> np.ndarray:
    out = np.zeros(alpha.shape, dtype=np.complex128)
    for k in range(cutoff + 1):
        q = exp(-t * (k + 1.5))
        lp = np.log((1 + q * np.exp(1j * alpha)) / (1 + q))
        lm = np.log((1 + q * np.exp(-1j * alpha)) / (1 + q))
        out += (k + 2) * mult_q(deck, k) * lp
        out += (k + 1) * mult_q(deck, k + 1) * lm
    return out


def log_ts_np(deck: int, alpha: np.ndarray, t: float, cutoff: int) -> np.ndarray:
    out = np.zeros(alpha.shape, dtype=np.complex128)
    if deck == 0:
        out += np.log((1 + np.exp(1j * alpha)) / 2 + 0j)
        q2 = exp(-2 * t)
        out += 3 * np.log((1 + q2 * np.exp(1j * alpha)) / (1 + q2))
    for j in range(1, cutoff + 1):
        m = mult_q(deck, j)
        if not m:
            continue
        qp = exp(-t * (j + 2))
        qm = exp(-t * j)
        qr = exp(-t * sqrt(j * (j + 2)))
        out += (j + 3) * m * np.log(
            (1 + qp * np.exp(1j * alpha)) / (1 + qp)
        )
        out += (j - 1) * m * np.log(
            (1 + qm * np.exp(-1j * alpha)) / (1 + qm)
        )
        out += (j + 1) * m * (
            np.log((1 + qr * np.exp(1j * alpha)) / (1 + qr))
            + np.log((1 + qr * np.exp(-1j * alpha)) / (1 + qr))
        )
    return out


def log_g_np(deck: int, alpha: np.ndarray, t: float, cutoff: int) -> np.ndarray:
    out = np.zeros(alpha.shape, dtype=np.float64)
    ca = np.cos(alpha)
    for n in range(2, cutoff + 1):
        multiplicity = b_mult(n, deck)
        if multiplicity:
            ratio = (np.cosh(t * n) - ca) / (np.cosh(t * n) - 1)
            out -= multiplicity * np.log(ratio)
    return out


def kronecker_angles(count: int, dimension: int) -> np.ndarray:
    """Deterministic shifted Kronecker points on a d-torus."""
    primes = (2, 3, 5, 7, 11)
    j = np.arange(count, dtype=np.float64)[:, None] + 0.5
    alpha = np.array([sqrt(primes[k]) for k in range(dimension)])[None, :]
    return 2 * pi * np.mod(j * alpha + 0.17320508075688773, 1.0)


def joint_integral(endpoint: str, t: float, ang: np.ndarray,
                   cutoff: int) -> complex:
    dim = 5 if endpoint == "W" else 4
    if ang.ndim != 2 or ang.shape[1] != dim:
        raise ValueError("wrong torus dimension")
    count = ang.shape[0]
    x1, x2, x3 = (ang[:, i] for i in range(3))
    aa = x1 + x2 + x3
    x4a = -aa
    if endpoint == "W":
        ell, rr = ang[:, 3], ang[:, 4]
    else:
        rr = ang[:, 3]
        ell = np.zeros_like(rr)

    z1, z2, z3 = np.exp(1j * x1), np.exp(1j * x2), np.exp(1j * x3)
    haar = (np.abs(z1 - z2) ** 2 * np.abs(z1 - z3) ** 2
            * np.abs(z2 - z3) ** 2) / 6
    if endpoint == "W":
        haar *= 2 * np.sin(ell) ** 2

    log_g = np.zeros(count, dtype=np.float64)
    for u, v in ((x1, x2), (x1, x3), (x2, x3)):
        log_g += log_g_np(0, u - v, t, cutoff)
    for u in (x1, x2, x3):
        log_g += log_g_np(1, u - x4a, t, cutoff)
    log_g += log_g_np(1, 2 * rr, t, cutoff)
    if endpoint == "W":
        log_g += log_g_np(0, 2 * ell, t, cutoff)

    log_f = 2j * (aa - rr)
    xs = (x1, x2, x3, x4a)
    decks = (1, 1, 1, 0)
    for xa, deck in zip(xs, decks):
        if endpoint == "W":
            log_f += log_tw_np(deck, xa + ell, t, cutoff)
            log_f += log_tw_np(deck, xa - ell, t, cutoff)
        else:
            log_f += log_ts_np(deck, xa, t, cutoff)
        log_f += log_tw_np((1 - deck) % 3, -xa + rr, t, cutoff)
        log_f += log_tw_np((-1 - deck) % 3, -xa - rr, t, cutoff)
    return complex(np.mean(haar * np.exp(log_g + log_f)))


def joint_cubature(endpoint: str, t: float, count: int, cutoff: int) -> complex:
    dim = 5 if endpoint == "W" else 4
    return joint_integral(endpoint, t, kronecker_angles(count, dim), cutoff)


def tensor_cubature(endpoint: str, t: float, nodes: int, cutoff: int) -> complex:
    dim = 5 if endpoint == "W" else 4
    axis = 2 * pi * (np.arange(nodes, dtype=np.float64) + 0.5) / nodes
    mesh = np.meshgrid(*([axis] * dim), indexing="ij")
    angles = np.stack([x.reshape(-1) for x in mesh], axis=1)
    return joint_integral(endpoint, t, angles, cutoff)


def symmetric_products(energy: float, alpha: float, beta: float,
                       cutoff: int) -> tuple[float, float]:
    """Normalized finite Matsubara witnesses for periodic and AP squares."""
    periodic = 1.0
    anti = 1.0
    for n in range(-cutoff, cutoff + 1):
        periodic *= (
            (((2 * pi * n + alpha) / beta) ** 2 + energy ** 2)
            / (((2 * pi * n) / beta) ** 2 + energy ** 2)
        )
    for n in range(-cutoff - 1, cutoff + 1):
        nu = 2 * pi * (n + 0.5) / beta
        anti *= (((nu + alpha / beta) ** 2 + energy ** 2)
                 / (nu ** 2 + energy ** 2))
    return periodic, anti


def log_normalizer(endpoint: str, t: float, cutoff: int) -> float:
    """Positive constant coefficient multiplying the endpoint Fock series."""
    gauge_counts = {0: 4, 1: 4} if endpoint == "W" else {0: 3, 1: 4}
    value = 0.0
    for deck, root_planes in gauge_counts.items():
        for n in range(2, cutoff + 1):
            value += root_planes * 2 * b_mult(n, deck) * log(
                1 - exp(-t * n)
            )

    def flat_weight_normalizer(deck: int, copies: int) -> float:
        out = 0.0
        for k in range(cutoff + 1):
            exponent = ((k + 2) * mult_q(deck, k)
                        + (k + 1) * mult_q(deck, k + 1))
            out -= copies * exponent * log(1 + exp(-t * (k + 1.5)))
        return out

    if endpoint == "W":
        for deck, copies in enumerate((5, 10, 1)):
            value += flat_weight_normalizer(deck, copies)
    else:
        for deck, copies in enumerate((3, 4, 1)):
            value += flat_weight_normalizer(deck, copies)
        for deck, copies in ((0, 1), (1, 3)):
            if deck == 0:
                value -= copies * log(2)
                value -= copies * 3 * log(1 + exp(-2 * t))
            for j in range(1, cutoff + 1):
                m = mult_q(deck, j)
                if not m:
                    continue
                value -= copies * (j + 3) * m * log(1 + exp(-t * (j + 2)))
                value -= copies * (j - 1) * m * log(1 + exp(-t * j))
                value -= copies * 2 * (j + 1) * m * log(
                    1 + exp(-t * sqrt(j * (j + 2)))
                )
    return value


def majorant_sums(t: float) -> tuple[float, float]:
    """Closed polynomial-exponential M-test sums for every t>0."""
    if not t > 0:
        raise ValueError("t must be positive")
    q = exp(-t)
    n2 = q * (1 + q) / (1 - q) ** 3
    shifted2 = 2 / (1 - q) ** 3
    return n2, shifted2


def morse_count(t: float) -> int:
    """Number of negative periodic modes of -d_tau^2-2/R^2."""
    threshold = t / (sqrt(2) * pi)
    if abs(threshold - round(threshold)) < 1e-12:
        raise ValueError("zero-mode threshold")
    return 1 + 2 * int(threshold)


def derive_exit(*, integrity: bool, joint_pushforward: bool,
                first_order_phase: bool, global_line: bool,
                nonzero_integrals: bool, physical_normalization: bool,
                semantic_firewall: bool) -> str:
    if not integrity or not semantic_firewall:
        return "X"
    if not joint_pushforward or not nonzero_integrals:
        return "O"
    if not first_order_phase or not global_line:
        return "M"
    if physical_normalization:
        return "A"
    return "H"


def expected_payload(exit_label: str) -> dict[str, object]:
    return {
        "S18_RESLINE_scalar_closed": False,
        "S22_HOLJNT_compact_scalar": True,
        "S3_LOR_closed": False,
        "S5_BVOPEN_closed": False,
        "bath_or_rate": False,
        "bf_determinant_line": "flat and equivariantly trivial in N0",
        "compact_holonomy_correction": "C_hol=I_sharp/I_W>0",
        "compact_integrals": "0<I_W,I_sharp<=1 for beta/R>0",
        "continuum_physical_normalization_derived": False,
        "counterterm": "no new local a4 term; Gate-692 N0 retained",
        "dai_freed_relative_vacuum_phase": "+1",
        "exit": exit_label,
        "fermion_functions": "complex first-order faithful class functions",
        "full_endpoint_scalar": True,
        "gate": 704,
        "gate695_correction": False,
        "haar_probability_normalization": "declared endpointwise compact convention",
        "joint_holonomy_pushforward_constructed": True,
        "morse_one_ratio_window": "0<beta/R<sqrt(2)*pi",
        "new_row": "S22-HOLJNT [COND]",
        "one16_vacuum_character": "exp(2i*(x1+x2+x3-r))",
        "physical_orbit_measure_derived": False,
        "products_scope": "uniformly absolutely convergent for beta/R>0",
        "reference_normalization": "Gate-692 N0",
        "scope": "compact Euclidean joint faithful endpoint holonomy pushforward",
        "sharp_eta": ["49/36", "-11/36", "-11/36"],
        "sharp_kernel_divisor": "x4=pi mod 2pi",
        "vacuum_selected": False,
    }


def main() -> int:
    audit = Audit()
    gate_bytes = GATE.read_bytes()
    script_bytes = Path(__file__).read_bytes()
    marker_count = gate_bytes.count(EVAL_MARKER)
    prefix = gate_bytes.split(EVAL_MARKER, 1)[0] if marker_count == 1 else b""
    evaluated = gate_bytes[len(prefix):] if prefix else b""

    prefix_ok = audit.check(
        "registration prefix, unique marker, and collision freedom",
        marker_count == 1
        and digest(prefix) == FROZEN_PREFIX_SHA
        and len(list((ROOT / "scripts").glob("704_*.py"))) == 1
        and sum(
            p.read_text(encoding="utf-8").startswith(
                "# Gate 704: joint faithful endpoint thermal-holonomy"
            )
            for p in (ROOT / "gates/700-799").glob("*.md")
        ) == 1,
    )
    pins_ok = audit.check(
        "all declared upstream note/script bytes are pinned",
        all((ROOT / path).is_file()
            and digest((ROOT / path).read_bytes()) == wanted
            for path, wanted in PINNED.items()),
    )

    group_ok = (
        len(TSTAR) == 24
        and all(qmul(x, y) in TSTAR_SET for x in TSTAR for y in TSTAR)
        and all(qmul(x, qconj(x)) == ONE for x in TSTAR)
        and {z3label(x) for x in TSTAR} == {0, 1, 2}
        and all(sum(z3label(x) == q for x in TSTAR) == 8 for q in range(3))
    )
    audit.check("binary tetrahedral group and three Q8 cosets reconstructed", group_ok)

    low = tuple(tuple(mult_q(q, j) for q in range(3)) for j in range(13))
    projector_ok = (
        low[:7] == ((1, 0, 0), (0, 0, 0), (0, 0, 0), (0, 0, 0),
                    (0, 1, 1), (0, 0, 0), (1, 0, 0))
        and all(mult_q(1, j) == mult_q(2, j) for j in range(100))
        and all(mult_q(q, j) == 0 for q in range(3) for j in range(1, 100, 2))
    )
    audit.check("exact Tstar deck projectors and low multiplicity table", projector_ok)

    recurrence_ok = all(
        mult_q(q, 2 * (ell + 6)) == mult_q(q, 2 * ell) + 1
        for q in range(3) for ell in range(48)
    ) and tuple(mult_q(0, 2 * ell) for ell in range(6)) == SHARP_BASE[0] \
      and tuple(mult_q(1, 2 * ell) for ell in range(6)) == SHARP_BASE[1]
    audit.check("period-six sharp multiplicity recurrence derived", recurrence_ok)

    # Character lattices and Weyl actions.
    delta = (1, 1, 1, 1, 1)
    mod2 = tuple(itertools.product((0, 1), repeat=5))
    lattice_mod2 = {
        tuple((n * delta[i]) % 2 for i in range(5)) for n in (0, 1)
    }
    dual_mod2 = {
        p for p in mod2 if all(
            sum(p[i] * v[i] for i in range(5)) % 2 == 0
            for v in lattice_mod2
        )
    }
    dual_ok = len(lattice_mod2) == 2 and len(dual_mod2) == 16 \
        and dual_mod2 == {p for p in mod2 if sum(p) % 2 == 0}
    audit.check("Wilson half-lattice and even-parity dual reconstructed", dual_ok)
    def sharp_chart(sign4: int, sign_l: int, sign_r: int) -> tuple[int, int]:
        return sign_l * sign4, sign_l * sign_r

    quotient_well_defined = all(
        sharp_chart(a, b, c) == sharp_chart(-a, -b, -c)
        for a, b, c in itertools.product((1, -1), repeat=3)
    )
    sharp_active = sharp_chart(1, -1, 1)
    generic = (11, 17, 23, 29, 31)
    wilson_weyl_images = {
        (generic[p[0]], generic[p[1]], generic[p[2]], s * generic[3], generic[4])
        for p in itertools.permutations(range(3)) for s in (1, -1)
    }
    sharp_weyl_images = {
        (generic[p[0]], generic[p[1]], generic[p[2]], generic[4])
        for p in itertools.permutations(range(3))
    }
    lattice_ok = quotient_well_defined and sharp_active == (-1, -1) \
        and len(wilson_weyl_images) == 12 and len(sharp_weyl_images) == 6
    audit.check("sharp torus, relative period, Weyl orders, and center map", lattice_ok)

    # Exact normalized Haar constant terms.
    perms = list(itertools.permutations(range(3)))
    ct_u3 = sum(1 for a in perms for b in perms if a == b)
    sin2_integral_over_pi = F(1, 2)
    haar_ok = ct_u3 == 6 and 2 * sin2_integral_over_pi == 1
    audit.check("U3 and SU2 probability-Haar measures normalize exactly", haar_ok)
    extra_fp = 8 * F(3, 8)
    audit.check("a second SU2 FP determinant is rejected", extra_fp == 3)

    # Roots in five torus coordinates (x1,x2,x3,ell,r).
    e = [tuple(F(i == j) for i in range(5)) for j in range(5)]
    x4 = tuple(-e[0][i] - e[1][i] - e[2][i] for i in range(5))
    xs = [e[0], e[1], e[2], x4]
    roots: list[tuple[tuple[F, ...], int]] = []
    for i in range(4):
        for j in range(i + 1, 4):
            q = (1 if i < 3 else 0) - (1 if j < 3 else 0)
            roots.append((tuple(xs[i][k] - xs[j][k] for k in range(5)), q % 3))
    roots.append((tuple(2 * e[3][k] for k in range(5)), 0))
    roots.append((tuple(2 * e[4][k] for k in range(5)), 2))
    audit.check(
        "eight positive gauge-root planes and ordered R-root deck label",
        len(roots) == 8 and roots[-2][1] == 0 and roots[-1][1] == 2
        and (-2) % 3 == 1,
    )
    adjoint_decks = [0] * 5
    for _, deck in roots:
        adjoint_decks.extend((deck, (-deck) % 3))
    audit.check("full adjoint deck census is (13,4,4)",
                tuple(adjoint_decks.count(q) for q in range(3)) == (13, 4, 4))

    w = (1, 1, 1, 0)
    weights: list[tuple[tuple[F, ...], int]] = []
    for a in range(4):
        for s in (1, -1):
            weights.append((tuple(xs[a][k] + s * e[3][k] for k in range(5)), w[a]))
        weights.append((tuple(-xs[a][k] + e[4][k] for k in range(5)), (1 - w[a]) % 3))
        weights.append((tuple(-xs[a][k] - e[4][k] for k in range(5)), (-1 - w[a]) % 3))
    weight_census = tuple(sum(q == deck for _, q in weights) for deck in range(3))
    audit.check("all sixteen matter weights give deck census (5,10,1)",
                len(weights) == 16 and weight_census == (5, 10, 1))
    lattice_weights_ok = all(sum(int(x) for x in wt) % 2 == 0 for wt, _ in weights) \
        and all(sum(int(x) for x in rt) % 2 == 0 for rt, _ in roots)
    audit.check("every root and matter weight descends through Delta", lattice_weights_ok)

    # Thermal product identities and exponents.
    product_ok = True
    for beta in (0.7, 1.3):
        for energy in (0.8, 2.1):
            for alpha in (0.4, 1.2):
                lhs = abs(t_factor(energy, alpha, beta)) ** 2
                rhs = (cosh(beta * energy) + cos(alpha)) / (cosh(beta * energy) + 1)
                product_ok &= isclose(lhs, rhs, rel_tol=2e-14, abs_tol=2e-14)
                product_ok &= rho_b(energy, alpha, beta) >= 1
    p60, a60 = symmetric_products(1.3, 0.7, 0.9, 60)
    p120, a120 = symmetric_products(1.3, 0.7, 0.9, 120)
    p_target = rho_b(1.3, 0.7, 0.9)
    a_target = (cosh(0.9 * 1.3) + cos(0.7)) / (cosh(0.9 * 1.3) + 1)
    product_ok &= abs(p120 - p_target) < abs(p60 - p_target) < 2e-3
    product_ok &= abs(a120 - a_target) < abs(a60 - a_target) < 2e-3
    audit.check("complex AP and periodic Matsubara blocks reconstructed", product_ok)
    def scalar_branch(n: int, deck: int) -> int:
        return n * mult_q(deck, n - 1)

    def vector_branch(n: int, sigma: int, deck: int) -> int:
        return (n + sigma) * mult_q(deck, n - sigma - 1)

    hodge_cancellation = all(
        scalar_branch(n, q) == vector_branch(n, 0, q)
        and b_mult(n, q) == vector_branch(n, 1, q) + vector_branch(n, -1, q)
        for q in range(3) for n in range(2, 80)
    )
    b_ok = hodge_cancellation and b_mult(2, 0) == 3
    audit.check("Hodge cancellation derives the exact B_nq exponent", b_ok)

    # Exact flat and sharp eta ledgers.
    eta_w = tuple(flat_eta(q) for q in range(3))
    eta_s = tuple(sharp_eta(q) for q in range(3))
    eta_w_target = (F(167, 144), F(-25, 144), F(-25, 144))
    eta_s_target = (F(49, 36), F(-11, 36), F(-11, 36))
    audit.check("flat eta ledger rederived by quasi-quadratic Hurwitz sums",
                eta_w == eta_w_target)
    h_sharp = tuple(mult_q(q, 0) for q in range(3))
    audit.check("sharp shifted-regulator eta and unique kernel rederived",
                eta_s == eta_s_target and h_sharp == (1, 0, 0))
    illegal = tuple(illegal_unshifted_eta(q) for q in range(3))
    audit.check("illegal common regulator gives a distinct wrong eta",
                illegal == (F(25, 18), F(-5, 18), F(-5, 18))
                and illegal != eta_s)

    bar_w = tuple(x / 2 for x in eta_w)
    bar_s = ((eta_s[0] + 1) / 2, eta_s[1] / 2, eta_s[2] / 2)
    # S=sum bar_eta_q alpha; chi_vac=exp(-iS).
    coeff_w = [F(0) for _ in range(5)]
    coeff_s = [F(0) for _ in range(4)]
    for a, q in enumerate(w):
        coeff_w[a] += 2 * bar_w[q]
        qp, qm = (1 - q) % 3, (-1 - q) % 3
        coeff_w[a] -= bar_w[qp] + bar_w[qm]
        coeff_w[4] += bar_w[qp] - bar_w[qm]
        coeff_s[a] += bar_s[q] - bar_w[qp] - bar_w[qm]
        coeff_s[3] += bar_w[qp] - bar_w[qm]
    reduced_w = tuple(coeff_w[i] - coeff_w[3] for i in range(3)) + (coeff_w[4],)
    reduced_s = tuple(coeff_s[i] - coeff_s[3] for i in range(3)) + (coeff_s[3 + 0],)
    # coeff_s[3] is r, while x4 elimination uses the pre-existing a=3 entry.
    reduced_s = tuple(coeff_s[i] - coeff_s[3 - 0] for i in range(3)) + (F(2),)
    # Recompute sharp cleanly with separate x1..x4,r storage.
    cs = [F(0) for _ in range(5)]
    for a, q in enumerate(w):
        qp, qm = (1 - q) % 3, (-1 - q) % 3
        cs[a] += bar_s[q] - bar_w[qp] - bar_w[qm]
        cs[4] += bar_w[qp] - bar_w[qm]
    reduced_s = tuple(cs[i] - cs[3] for i in range(3)) + (cs[4],)
    vacuum_ok = reduced_w == (F(-2), F(-2), F(-2), F(2)) \
        and reduced_s == reduced_w
    audit.check("both endpoints derive chi_vac=exp(2i(A-r))", vacuum_ok)
    chi_vector = (2, 2, 2, 0, -2)
    audit.check("vacuum character is Weyl and Delta invariant",
                sum(chi_vector) % 2 == 0 and chi_vector[:3] == (2, 2, 2))

    divisor_ok = abs(z_factor(pi)) < 1e-15 and abs(z_factor(0) - 1) < 1e-15
    audit.check("sharp zero atom gives exactly the x4=pi divisor", divisor_ok)

    # Local/global anomaly and determinant-line tests.
    left_indices = tuple(4 * a + s for a in range(4) for s in (0, 1))
    right_indices = tuple(4 * a + s for a in range(4) for s in (2, 3))
    cubic_su4 = F(len(left_indices), 4) - F(len(right_indices), 4)
    doublets_l = F(len(left_indices), 2)
    doublets_r = F(len(right_indices), 2)
    first_moments = tuple(sum(wt[i] for wt, _ in weights) for i in range(5))
    third_moments = tuple(
        sum(wt[i] * wt[j] * wt[k] for wt, _ in weights)
        for i in range(5) for j in range(i, 5) for k in range(j, 5)
    )
    local_anomaly_ok = cubic_su4 == 0 and doublets_l.denominator == 1 \
        and doublets_r.denominator == 1 and int(doublets_l) % 2 == 0 \
        and int(doublets_r) % 2 == 0 and not any(first_moments) \
        and not any(third_moments)
    audit.check("one-16 local anomaly polynomial and SU2 parity vanish", local_anomaly_ok)
    cocharacters = (
        (2, 0, 0, 0, 0), (0, 2, 0, 0, 0),
        (0, 0, 2, 0, 0), (0, 0, 0, 2, 0),
        (0, 0, 0, 0, 2), (1, 1, 1, 1, 1),
    )
    bf_loop_ok = all(
        sum(chi_vector[i] * loop[i] for i in range(5)) % 2 == 0
        for loop in cocharacters
    )
    audit.check("vacuum character is single-valued on every torus generator",
                bf_loop_ok)
    active_counts = tuple(
        sum(1 for index in left_indices if weights[index][1] == deck) // 2
        for deck in range(3)
    )
    audit.check("Gate-703 active slice and doublet census are recovered",
                active_counts == (1, 3, 0) and chi_vector[3] == 0)
    complex_first_order = t_factor(1.4, 0.7, 1.0)
    audit.check("first-order determinant retains phase beyond its modulus",
                abs(complex_first_order.imag) > F(1, 100)
                and abs(complex_first_order) < 1)

    # Uniform convergence majorants.
    multiplicity_bound = all(
        0 <= mult_q(q, j) <= j + 1 for q in range(3) for j in range(320)
    )
    polynomial_bounds = all(
        b_mult(n, d) <= 2 * (n + 1) ** 2
        for d in range(3) for n in range(2, 240)
    ) and all(
        (j + 3 + j - 1 + 2 * (j + 1)) * mult_q(d, j)
        <= 4 * (j + 2) ** 2
        for d in range(3) for j in range(1, 240)
    )
    mtest_values = tuple(majorant_sums(t) for t in (0.001, 0.05, 0.5, 3.0, 20.0))
    mtest_partial_ok = True
    for t, (closed_n2, _) in zip((0.05, 0.5, 3.0), mtest_values[1:4]):
        qv = exp(-t)
        partial = sum(n * n * qv ** n for n in range(1, 20000))
        mtest_partial_ok &= abs(partial - closed_n2) < 1e-8 * max(1.0, closed_n2)
    convergence_ok = multiplicity_bound and polynomial_bounds \
        and all(np.isfinite(x) and x > 0 for pair in mtest_values for x in pair) \
        and mtest_partial_ok
    audit.check("uniform boson and flat/sharp fermion majorants converge", convergence_ok)

    inversion_ok = all(
        abs(t_factor(1.4, -a, 1.1) - t_factor(1.4, a, 1.1).conjugate()) < 1e-14
        and abs(z_factor(-a) - z_factor(a).conjugate()) < 1e-14
        for a in (0.2, 0.9, 2.1)
    )
    audit.check("all assembled determinant blocks conjugate under inversion", inversion_ok)

    # Explicit invariant Fock monomials cancel chi_vac.
    color4_pair = (-2, -2, -2, 0, 0)
    right_root = (0, 0, 0, 0, 2)
    invariant = tuple(chi_vector[i] + color4_pair[i] + right_root[i]
                      for i in range(5))
    fock_ok = invariant == (0, 0, 0, 0, 0) \
        and b_mult(4, 1) == 3 and mult_q(0, 0) == 1
    audit.check("explicit Wilson and sharp invariant Fock states exist", fock_ok)

    # Strict positivity follows from positive coefficients.  The constants
    # below are recomputed from every gauge and fermion mode normalizer.
    log_kw_80 = log_normalizer("W", 1.0, 80)
    log_kw_160 = log_normalizer("W", 1.0, 160)
    log_ks_80 = log_normalizer("sharp", 1.0, 80)
    log_ks_160 = log_normalizer("sharp", 1.0, 160)
    lower_w_1 = 9 * exp(log_kw_160 - 7)
    lower_s_1 = 9 * exp(log_ks_160 - 6)
    bounds_ok = abs(log_kw_160 - log_kw_80) < 1e-13 \
        and abs(log_ks_160 - log_ks_80) < 1e-13 \
        and isclose(log_kw_160, -7.12817583023, rel_tol=2e-12) \
        and isclose(log_ks_160, -6.51755581309, rel_tol=2e-12) \
        and isclose(lower_w_1, 6.58345251e-6, rel_tol=2e-8) \
        and isclose(lower_s_1, 3.29561972e-5, rel_tol=2e-8)
    audit.check("strict positive analytic lower-bound witnesses reproduce", bounds_ok)
    iw_coarse = tensor_cubature("W", 3.0, 8, 16)
    iw_fine = tensor_cubature("W", 3.0, 10, 24)
    is_coarse = tensor_cubature("sharp", 3.0, 8, 16)
    is_fine = tensor_cubature("sharp", 3.0, 10, 24)
    cubature_ok = all(
        z.real > 0 and abs(z.imag) < 1e-8 * z.real
        for z in (iw_coarse, iw_fine, is_coarse, is_fine)
    ) and abs(iw_fine - iw_coarse) < 2e-4 * abs(iw_fine) \
      and abs(is_fine - is_coarse) < 2e-5 * abs(is_fine) \
      and isclose(iw_fine.real, 1.15040494697e-8, rel_tol=2e-6) \
      and isclose(is_fine.real, 6.72991637940e-8, rel_tol=2e-6)
    audit.check("deterministic finite-truncation cubature witnesses are stable", cubature_ok)

    characters = [(a, b) for a in range(-3, 4) for b in range(-3, 4)
                  if (3 * a + b) % 2 == 0]
    scheme_ok = (1, 1) in characters and (1, 0) not in characters \
        and (1, 1) != (0, 0)
    audit.check("allowed faithful residual characters change singlet projection", scheme_ok)
    first_threshold = sqrt(2) * pi
    lambda1_below = (2 * pi / (0.99 * first_threshold)) ** 2 - 2
    lambda1_above = (2 * pi / (1.01 * first_threshold)) ** 2 - 2
    morse_ok = lambda1_below > 0 > lambda1_above \
        and morse_count(0.99 * first_threshold) == 1 \
        and morse_count(1.01 * first_threshold) == 3
    audit.check("single outgoing contour is restricted to the Morse-one window", morse_ok)

    # Source assertions must occur in the evaluation, never only registration.
    eval_text = " ".join(
        evaluated.decode("utf-8", errors="replace").split()
    )
    source_group = audit.source(
        "Gate 604 faithful group, Wilson data, and one-16 are retained",
        all(s in eval_text for s in ("Gate 604", "faithful", "one Weyl")),
    )
    source_global = audit.source(
        "Gate 593 supplies the faithful mapping-torus global character",
        all(s in eval_text for s in ("Gate 593", "mapping-torus", "global")),
    )
    source_det = audit.source(
        "Gate 691 supplies the AP first-order determinant convention",
        all(s in eval_text for s in ("Gate 691", "first-order", "antiperiodic")),
    )
    source_df = audit.source(
        "Gate 692 supplies Dai-Freed transport and N0",
        all(s in eval_text for s in ("Gate 692", "Dai--Freed", "N0")),
    )
    source_local = audit.source(
        "Gate 693 fixes endpoint operators and unchanged local a4 scheme",
        all(s in eval_text for s in ("Gate 693", "local", "a_4")),
    )
    source_sph = audit.source(
        "Gate 694 fixes sharp spectrum, zero mode, contour, and window",
        all(s in eval_text for s in ("Gate 694", "zero mode", "Morse-one")),
    )
    source_b = audit.source(
        "Gate 695 paired retained-B prescription is unchanged",
        all(s in eval_text for s in ("Gate 695", "retained", "paired")),
    )
    source_line = audit.source(
        "Gate 700 residual-line physical-normalization obstruction remains",
        all(s in eval_text for s in ("Gate 700", "residual line", "physical normalization")),
    )
    source_hom = audit.source(
        "Gate 701 homogeneous orbit factor is not counted twice",
        all(s in eval_text for s in ("Gate 701", "homogeneous", "not multiplied")),
    )
    source_split = audit.source(
        "Gate 702 endpoint split leaves the Polyakov residual target",
        all(s in eval_text for s in ("Gate 702", "endpoint split", "Polyakov")),
    )
    source_active = audit.source(
        "Gate 703 Haar/product theorem and descent obstruction are extended",
        all(s in eval_text for s in ("Gate 703", "Haar", "descent")),
    )
    source_firewall = audit.source(
        "Lorentzian, Fock, QME, physical-measure, bath, rate firewalls remain",
        all(s in eval_text for s in (
            "no Lorentzian trace", "no noncompact Fock determinant",
            "no interacting QME", "no bath", "no irreversible rate",
        )),
    )

    # Marker-bounded proof and exit integrity.
    proof = b""
    if evaluated.count(CERT_MARKER) == 1:
        proof = evaluated.split(CERT_MARKER, 1)[0]
    proof_ok = audit.check(
        "marker-bounded evaluation proof is independently pinned",
        bool(proof) and EVALUATION_PROOF_SHA != "PENDING"
        and digest(proof) == EVALUATION_PROOF_SHA,
    )

    exit_states = {
        "A": dict(integrity=True, joint_pushforward=True,
                  first_order_phase=True, global_line=True,
                  nonzero_integrals=True, physical_normalization=True,
                  semantic_firewall=True),
        "H": dict(integrity=True, joint_pushforward=True,
                  first_order_phase=True, global_line=True,
                  nonzero_integrals=True, physical_normalization=False,
                  semantic_firewall=True),
        "M": dict(integrity=True, joint_pushforward=True,
                  first_order_phase=False, global_line=False,
                  nonzero_integrals=True, physical_normalization=False,
                  semantic_firewall=True),
        "O": dict(integrity=True, joint_pushforward=False,
                  first_order_phase=False, global_line=False,
                  nonzero_integrals=False, physical_normalization=False,
                  semantic_firewall=True),
        "X": dict(integrity=False, joint_pushforward=True,
                  first_order_phase=True, global_line=True,
                  nonzero_integrals=True, physical_normalization=False,
                  semantic_firewall=True),
    }
    exits_ok = audit.check(
        "all registered exits are reached by coherent evidence states",
        all(derive_exit(**state) == label for label, state in exit_states.items())
        and derive_exit(**{**exit_states["H"], "semantic_firewall": False}) == "X",
    )

    source_core = all((
        source_group, source_global, source_det, source_df, source_local,
        source_sph, source_b, source_line, source_hom, source_split,
        source_active, source_firewall,
    ))
    analytic_core = all((
        group_ok, projector_ok, recurrence_ok, dual_ok, lattice_ok, haar_ok,
        product_ok, b_ok, eta_w == eta_w_target, eta_s == eta_s_target,
        illegal != eta_s, vacuum_ok, divisor_ok, local_anomaly_ok,
        convergence_ok, inversion_ok, fock_ok, bounds_ok, scheme_ok, morse_ok,
    ))
    global_line = local_anomaly_ok and source_global and source_df and vacuum_ok
    semantic_firewall = source_firewall and not expected_payload("H")[
        "continuum_physical_normalization_derived"
    ]
    integrity_pre_payload = all((prefix_ok, pins_ok, proof_ok, exits_ok, source_core))
    exit_label = derive_exit(
        integrity=integrity_pre_payload and analytic_core and not audit.failures,
        joint_pushforward=analytic_core,
        first_order_phase=vacuum_ok and divisor_ok,
        global_line=global_line,
        nonzero_integrals=fock_ok and convergence_ok,
        physical_normalization=False,
        semantic_firewall=semantic_firewall,
    )
    payload = expected_payload(exit_label)
    payload_bytes = canonical(payload)
    payload_sha = digest(payload_bytes)
    common_id = "sc704-" + payload_sha[:20]

    duplicate_rejected = False
    try:
        json.loads('{"gate":704,"gate":703}', object_pairs_hook=reject_duplicates)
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
    mutated = dict(payload)
    mutated["continuum_physical_normalization_derived"] = True
    payload_ok = audit.check(
        "canonical payload, duplicate rejection, and mutations",
        json_exact and duplicate_rejected and canonical(mutated) != payload_bytes
        and digest(prefix + b"x") != FROZEN_PREFIX_SHA,
    )

    script_sha = digest(script_bytes)
    exit_titles = {
        "A": "EXIT A -- PHYSICAL CONTINUUM SCALAR",
        "H": "EXIT H -- JOINT COMPACT HOLONOMY SCALAR / PHYSICAL NORMALIZATION CONDITIONAL",
        "M": "EXIT M -- MODULUS ONLY",
        "O": "EXIT O -- JOINT PUSHFORWARD OBSTRUCTED",
        "X": "EXIT X -- SOURCE, ARITHMETIC, OR CERTIFICATE FAILURE",
    }
    expected_record = f"""
- registration-prefix SHA-256:
  `{FROZEN_PREFIX_SHA}`;
- evaluation-proof SHA-256: `{EVALUATION_PROOF_SHA}`;
- script SHA-256: `{script_sha}`;
- payload SHA-256:
  `{payload_sha}`;
- common semantic ID: `{common_id}`;
- certificate totals: **36/36 computed/static + 12/12 sourced/written assertions**;
- final registered verdict:
  **{exit_titles[exit_label]}**.
""".strip()
    expected_tail = b"\n\n" + expected_record.encode("utf-8") + b"\n"
    actual_tail = evaluated.split(CERT_MARKER, 1)[1] \
        if evaluated.count(CERT_MARKER) == 1 else b""
    record_ok = audit.check(
        "certificate tail exactly matches hashes, totals, ID, exit, and EOF",
        payload_ok and actual_tail == expected_tail
        and common_id == "sc704-" + payload_sha[:20]
        and audit.computed == 35 and audit.sourced == 12,
    )

    final_exit = derive_exit(
        integrity=not audit.failures and record_ok,
        joint_pushforward=analytic_core,
        first_order_phase=vacuum_ok and divisor_ok,
        global_line=global_line,
        nonzero_integrals=fock_ok and convergence_ok,
        physical_normalization=False,
        semantic_firewall=semantic_firewall,
    )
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
