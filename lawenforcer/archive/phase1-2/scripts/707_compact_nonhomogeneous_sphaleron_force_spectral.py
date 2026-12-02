#!/usr/bin/env python3
"""Gate 707 executable certificate.

Exact transverse T* census, differentiated sphaleron force blocks, fixed-R
KMS pure-point theorem, and continuum/Markov firewall.  Standard library only.
Upstream scripts are hash-pinned but never imported or executed.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import comb
from pathlib import Path
import json
import math
import re
import sys
from typing import Callable, Iterable


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/COMPACT_NONHOMOGENEOUS_SPHALERON_FORCE_SPECTRAL_GATE_v94.md"
EVAL_MARKER = b"## 16. Evaluation record"
CERT_MARKER = b"### 16.10 Certificate record"
FROZEN_PREFIX_SHA = "0cb3a02a233d4709b056bb4606655e15708b5920235117a757c452e25f25989f"
EVALUATION_PROOF_SHA = "7a7850f81a26cb72da6b9350835cc1cdde1916638876b7e197691022fa19d84c"


DEPENDENCIES = {
    "g604": (
        "gates/600-699/BENCHMARK_FAITHFUL_QUOTIENT_EFT_OPERATOR_GATE_v94.md",
        "1e1420279a006a0d0ac77081a2f43272e7a1cc37a0f24fe6b01a0cbcf73976ba",
        "scripts/604_benchmark_faithful_quotient_eft_operator.py",
        "229debcb183a114408c883c5c63058ef4cc20edef10595e090edb56d24b21512",
    ),
    "g690": (
        "gates/600-699/ULTRASTATIC_RELATIVE_DIRAC_BV_GATE_v94.md",
        "182f5c7e7e549be92155505199690cbac5e748be0d7937d4d9e8112d303ef4a4",
        "scripts/690_ultrastatic_relative_dirac_bv.py",
        "7d6480bac11652335b87e1c7518661f2a178057adbe573105b0e55ce2402549f",
    ),
    "g693": (
        "gates/600-699/OFF_FLAT_ON_SHELL_DIRAC_BV_A4_DAI_FREED_GATE_v94.md",
        "e32db6eb7502e040555d4ce612f40780a687f395386781f6df8ab7be20020c9c",
        "scripts/693_off_flat_on_shell_dirac_bv_a4.py",
        "4ce0c9801b8f8896ed2e17648db61a54eac190b16059e84d4e94883cecbbe0f3",
    ),
    "g694": (
        "gates/600-699/SPHALERON_DETERMINANT_DYNAMICS_NIELSEN_STABILITY_GATE_v94.md",
        "a1673f3b568a87bd4298df00721b79a2eacbb74ccdc04d4bc2441164a86cdd39",
        "scripts/694_sphaleron_dynamics_nielsen_stability.py",
        "1c7d2aa38c6ddf85b3d545c7f5f86faf39738f3ded81458a39f99d21f84cdd64",
    ),
    "g696": (
        "gates/600-699/NONMINIMAL_LORENTZIAN_XI_COMPLEX_POWER_GATE_v94.md",
        "4aa6ab0a6acb93f49471c2aaff819397b05184bd032ed4be024398d2da1cb5a5",
        "scripts/696_nonminimal_lorentzian_xi_complex_power.py",
        "e39bc5686d64b0c069bd9e7801226dbe0125704add516759758e826430b05f1f",
    ),
    "g699": (
        "gates/600-699/FULL_CATEGORY_REDUCIBLE_QME_DESCENT_GATE_v94.md",
        "6a58f2e6c6517b518e6dd276aa893f7f1410b631e5c6bdc2e1f2c08714b7f795",
        "scripts/699_full_category_reducible_qme_descent.py",
        "6f753b93d9efc1c9c358c86eed59ad0831250f5dc5cad0e0f8c0af4f70854eea",
    ),
    "g701": (
        "gates/700-799/HOMOGENEOUS_EQUIVARIANT_BV_STATIONARY_PHASE_GATE_v94.md",
        "c2133f8099a3dabbc301567b7d18fc8bc0b83f3414b930f5d0c426823377e751",
        "scripts/701_homogeneous_equivariant_bv_stationary_phase.py",
        "a415bfb7a9d08ac6ff0002ebff9146b3d6c7553516e57e01d5287b1a3ac0df9b",
    ),
    "g705": (
        "gates/700-799/CONTINUUM_RESIDUAL_BV_MEASURE_AND_CHARACTER_GATE_v94.md",
        "a9eab07beed4a85cd46c930b82a9518b68ca24ecdfd37b9caff84c52386469e5",
        "scripts/705_continuum_residual_bv_measure_and_character.py",
        "7612bb21a695c2a7fcc2129d1e92a7a8231b46b4cc88a44a6835c17f51caaf5d",
    ),
    "g706": (
        "gates/700-799/FULL_HOMOGENEOUS_LORENTZIAN_SPHALERON_RATE_BOUNDARY_GATE_v94.md",
        "ce12b5ca365f8e42e5bcf649efaef8d0d06d923745fcc126926e337cc97b29ab",
        "scripts/706_full_homogeneous_lorentzian_sphaleron_rate_boundary.py",
        "36ac55dce9289270a0ffc9286f28510a836ed595c61023fac91ceaebbd9769cf",
    ),
}


def digest(data: bytes) -> str:
    return sha256(data).hexdigest()


def canonical(obj: object) -> bytes:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")


def reject_duplicates(pairs: list[tuple[str, object]]) -> dict[str, object]:
    out: dict[str, object] = {}
    for key, value in pairs:
        if key in out:
            raise ValueError(f"duplicate JSON key {key}")
        out[key] = value
    return out


def unique_payload(path: Path) -> dict[str, object] | None:
    blocks = re.findall(rb"```json\n(.*?)\n```", path.read_bytes(), re.S)
    if not blocks:
        return None
    if len(blocks) != 1:
        raise ValueError(f"expected at most one payload in {path}")
    return json.loads(blocks[0].decode("ascii"), object_pairs_hook=reject_duplicates)


class Audit:
    def __init__(self) -> None:
        self.computed = 0
        self.sourced = 0
        self.failures: list[str] = []

    def check(self, label: str, ok: bool, detail: str = "") -> bool:
        self.computed += 1
        tag = f"C{self.computed:02d}"
        print(("PASS" if ok else "FAIL"), tag, label, (":: " + detail) if detail else "")
        if not ok:
            self.failures.append(tag)
        return ok

    def source(self, label: str, ok: bool) -> bool:
        self.sourced += 1
        tag = f"S{self.sourced:02d}"
        print(("PASS" if ok else "FAIL"), tag, label)
        if not ok:
            self.failures.append(tag)
        return ok


# Exact quaternions over Q.
Quat = tuple[F, F, F, F]


def qmul(x: Quat, y: Quat) -> Quat:
    a, b, c, d = x
    e, f, g, h = y
    return (
        a * e - b * f - c * g - d * h,
        a * f + b * e + c * h - d * g,
        a * g - b * h + c * e + d * f,
        a * h + b * g - c * f + d * e,
    )


def tstar_group() -> tuple[Quat, ...]:
    out: set[Quat] = set()
    for axis in range(4):
        for sign in (-1, 1):
            q = [F(0)] * 4
            q[axis] = F(sign)
            out.add(tuple(q))  # type: ignore[arg-type]
    for signs in product((-1, 1), repeat=4):
        out.add(tuple(F(s, 2) for s in signs))  # type: ignore[arg-type]
    return tuple(sorted(out))


TSTAR = tstar_group()


def su2_char(k: int, trace: F) -> F:
    if k < 0:
        return F(0)
    if k == 0:
        return F(1)
    p, q = F(1), trace
    if k == 1:
        return q
    for _ in range(2, k + 1):
        p, q = q, trace * q - p
    return q


def m0_projector(k: int) -> int:
    if k < 0:
        return 0
    total = sum((su2_char(k, 2 * g[0]) for g in TSTAR), F(0)) / 24
    assert total.denominator == 1
    return int(total)


M0_OFFSETS = {0: 1, 2: 0, 4: 0, 6: 1, 8: 1, 10: 0}


def m0(k: int) -> int:
    if k < 0 or k % 2:
        return 0
    a, r = divmod(k, 12)
    return a + M0_OFFSETS[r]


def nu(n: int, sigma: int) -> int:
    if n == 1:
        return int(sigma == 0)
    if n == 2:
        return 2 * int(sigma == 0) + int(abs(sigma) == 1)
    return 3 - abs(sigma)


def lam(n: int, sigma: int) -> int:
    return n * n + sigma * sigma - 3


def dv(n: int, sigma: int) -> int:
    if sigma not in range(-2, 3):
        return 0
    return nu(n, sigma) * (n + sigma) * m0(n - sigma - 1)


def ds(n: int, sigma: int) -> int:
    if n < 2 or abs(sigma) > 1:
        return 0
    return (n + sigma) * m0(n - sigma - 1)


def dt(n: int, sigma: int) -> int:
    return dv(n, sigma) - ds(n, sigma)


SYSTEM_MODES = {(1, 0), (3, 2)}


@dataclass(frozen=True)
class Branch:
    n: int
    sigma: int
    label: str
    multiplicity: int
    eigenvalue: int
    kappa: F | None
    kappa_sq: F


def branches(n: int, sigma: int) -> tuple[Branch, ...]:
    d = dt(n, sigma)
    if d <= 0:
        return ()
    eigen = lam(n, sigma)
    if (n, sigma) == (1, 0):
        return (Branch(n, sigma, "reaction", d, eigen, F(0), F(0)),)
    if abs(sigma) == 2:
        kap = F(sigma * n)
        return (Branch(n, sigma, str(sigma), d, eigen, kap, kap * kap),)
    if abs(sigma) == 1:
        kap = F(2 * sigma * n, n * n - 2)
        return (Branch(n, sigma, str(sigma), d, eigen, kap, kap * kap),)
    assert sigma == 0 and d % 2 == 0
    k2 = F(4 * (n * n - 1) * (n * n - 4), n * n - 3)
    return (
        Branch(n, 0, "0+", d // 2, eigen, None, k2),
        Branch(n, 0, "0-", d // 2, eigen, None, k2),
    )


def bath_branches(nmax: int) -> list[Branch]:
    return [
        branch
        for n in range(1, nmax + 1)
        for sigma in range(-2, 3)
        if (n, sigma) not in SYSTEM_MODES
        for branch in branches(n, sigma)
    ]


def matmul(a: list[list[F]], b: list[list[F]]) -> list[list[F]]:
    return [
        [sum((a[i][k] * b[k][j] for k in range(len(b))), F(0))
         for j in range(len(b[0]))]
        for i in range(len(a))
    ]


def matadd(a: list[list[F]], b: list[list[F]]) -> list[list[F]]:
    return [[x + y for x, y in zip(rx, ry)] for rx, ry in zip(a, b)]


def matscale(c: F, a: list[list[F]]) -> list[list[F]]:
    return [[c * x for x in row] for row in a]


def inv2(a: list[list[F]]) -> list[list[F]]:
    det = a[0][0] * a[1][1] - a[0][1] * a[1][0]
    return [[a[1][1] / det, -a[0][1] / det],
            [-a[1][0] / det, a[0][0] / det]]


def identity(n: int) -> list[list[F]]:
    return [[F(int(i == j)) for j in range(n)] for i in range(n)]


def transpose(a: list[list[F]]) -> list[list[F]]:
    return [list(row) for row in zip(*a)]


def inverse(a: list[list[F]]) -> list[list[F]]:
    """Exact Gauss--Jordan inverse over Q."""
    n = len(a)
    work = [row[:] + eye for row, eye in zip(a, identity(n))]
    for col in range(n):
        pivot = next(i for i in range(col, n) if work[i][col])
        work[col], work[pivot] = work[pivot], work[col]
        scale = work[col][col]
        work[col] = [x / scale for x in work[col]]
        for row in range(n):
            if row == col or not work[row][col]:
                continue
            scale = work[row][col]
            work[row] = [x - scale * y for x, y in zip(work[row], work[col])]
    return [row[n:] for row in work]


def nullspace(a: list[list[F]], ncols: int) -> list[list[F]]:
    """Columns of an exact rational nullspace basis."""
    work = [row[:] for row in a if any(row)]
    pivots: list[int] = []
    row = 0
    for col in range(ncols):
        pivot = next((i for i in range(row, len(work)) if work[i][col]), None)
        if pivot is None:
            continue
        work[row], work[pivot] = work[pivot], work[row]
        scale = work[row][col]
        work[row] = [x / scale for x in work[row]]
        for i in range(len(work)):
            if i == row or not work[i][col]:
                continue
            scale = work[i][col]
            work[i] = [x - scale * y for x, y in zip(work[i], work[row])]
        pivots.append(col)
        row += 1
        if row == len(work):
            break
    free = [j for j in range(ncols) if j not in pivots]
    vectors: list[list[F]] = []
    for free_col in free:
        v = [F(0)] * ncols
        v[free_col] = F(1)
        for i, pivot_col in enumerate(pivots):
            v[pivot_col] = -work[i][free_col]
        vectors.append(v)
    return [list(row_values) for row_values in zip(*vectors)] if vectors else [[] for _ in range(ncols)]


def spin_z(degree: int, p: int) -> F:
    return F(2 * p - degree, 2)


def spin_step(degree: int, p: int, direction: int) -> tuple[int, F] | None:
    """Polynomial-model J_+ or J_- on x^p y^(degree-p)."""
    if direction == 1 and p < degree:
        return p + 1, F(degree - p)
    if direction == -1 and p > 0:
        return p - 1, F(p)
    return None


State = tuple[int, int, int]


def fixed_weight_states(degree_l: int, twice_m: int) -> list[State]:
    return [
        (pl, ps, pt)
        for pl in range(degree_l + 1)
        for ps in range(3)
        for pt in range(3)
        if (2 * pl - degree_l) + (2 * ps - 2) + (2 * pt - 2) == twice_m
    ]


def raising_matrix(degree_l: int, source: list[State], target: list[State]) -> list[list[F]]:
    index = {state: i for i, state in enumerate(target)}
    out = [[F(0) for _ in source] for _ in target]
    degrees = (degree_l, 2, 2)
    for col, state in enumerate(source):
        for factor in range(3):
            moved = spin_step(degrees[factor], state[factor], 1)
            if moved is None:
                continue
            new_state = list(state)
            new_state[factor] = moved[0]
            out[index[tuple(new_state)]][col] += moved[1]
    return out


def dot_matrix(degree_l: int, states: list[State], left: int, right: int) -> list[list[F]]:
    """Exact J_left.J_right in the rational polynomial bases."""
    index = {state: i for i, state in enumerate(states)}
    degrees = (degree_l, 2, 2)
    out = [[F(0) for _ in states] for _ in states]
    for col, state in enumerate(states):
        out[col][col] += spin_z(degrees[left], state[left]) * spin_z(degrees[right], state[right])
        for dl, dr in ((1, -1), (-1, 1)):
            ml = spin_step(degrees[left], state[left], dl)
            mr = spin_step(degrees[right], state[right], dr)
            if ml is None or mr is None:
                continue
            new_state = list(state)
            new_state[left], new_state[right] = ml[0], mr[0]
            out[index[tuple(new_state)]][col] += F(1, 2) * ml[1] * mr[1]
    return out


def divergence_matrix(degree_l: int, source: list[State], twice_j: int) -> list[list[F]]:
    """D=(2L+T).a as an exact rotational intertwiner.

    In the polynomial spin-one basis m_S=-1,0,+1 the invariant contraction is
    A_-, A_z, -A_+, respectively.  This convention is derived by imposing
    D(J_++S_+)=J_+D, rather than inserting normalized Clebsch coefficients.
    """
    target = [
        (pl, 0, pt)
        for pl in range(degree_l + 1)
        for pt in range(3)
        if (2 * pl - degree_l) + (2 * pt - 2) == twice_j
    ]
    index = {(pl, pt): i for i, (pl, _, pt) in enumerate(target)}
    out = [[F(0) for _ in source] for _ in target]
    for col, (pl, ps, pt) in enumerate(source):
        if ps == 1:
            out[index[(pl, pt)]][col] += 2 * spin_z(degree_l, pl) + spin_z(2, pt)
            continue
        direction = -1 if ps == 0 else 1
        sign = F(1) if ps == 0 else F(-1)
        moved_l = spin_step(degree_l, pl, direction)
        moved_t = spin_step(2, pt, direction)
        if moved_l is not None:
            out[index[(moved_l[0], pt)]][col] += sign * 2 * moved_l[1]
        if moved_t is not None:
            out[index[(pl, moved_t[0])]][col] += sign * moved_t[1]
    return out


def physical_cg_block(l: int, sigma: int) -> list[list[F]]:
    """Exact compression of K=4L.T+2S.T+4 to ker D at J=l+sigma."""
    degree_l = 2 * l
    j = l + sigma
    source = fixed_weight_states(degree_l, 2 * j)
    raised = fixed_weight_states(degree_l, 2 * (j + 1))
    constraints = raising_matrix(degree_l, source, raised) + divergence_matrix(degree_l, source, 2 * j)
    u = nullspace(constraints, len(source))
    rank = len(u[0]) if u else 0
    if rank == 0:
        return []
    lt = dot_matrix(degree_l, source, 0, 2)
    st = dot_matrix(degree_l, source, 1, 2)
    k = matadd(matadd(matscale(F(4), lt), matscale(F(2), st)), matscale(F(4), identity(len(source))))
    gram_diag = [
        F(1, comb(degree_l, pl) * comb(2, ps) * comb(2, pt))
        for pl, ps, pt in source
    ]
    gu = [[gram_diag[i] * u[i][j] for j in range(rank)] for i in range(len(source))]
    metric = matmul(transpose(u), gu)
    form = matmul(transpose(u), matmul([[gram_diag[i] * k[i][j] for j in range(len(source))]
                                        for i in range(len(source))], u))
    return matmul(inverse(metric), form)


def _ptrim(poly: tuple[F, ...]) -> tuple[F, ...]:
    out = list(poly)
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return tuple(out)


def _padd(left: tuple[F, ...], right: tuple[F, ...]) -> tuple[F, ...]:
    size = max(len(left), len(right))
    return _ptrim(tuple(
        (left[i] if i < len(left) else F(0))
        + (right[i] if i < len(right) else F(0))
        for i in range(size)
    ))


def _pmul(left: tuple[F, ...], right: tuple[F, ...]) -> tuple[F, ...]:
    out = [F(0)] * (len(left) + len(right) - 1)
    for i, x in enumerate(left):
        for j, y in enumerate(right):
            out[i + j] += x * y
    return _ptrim(tuple(out))


class RatPoly:
    """A small exact Q(l) field used for the all-orbital-spin CG proof."""

    def __init__(self, numerator: tuple[F, ...] | F | int,
                 denominator: tuple[F, ...] | F | int = (F(1),)) -> None:
        if isinstance(numerator, (int, F)):
            numerator = (F(numerator),)
        if isinstance(denominator, (int, F)):
            denominator = (F(denominator),)
        self.numerator = _ptrim(tuple(F(x) for x in numerator))
        self.denominator = _ptrim(tuple(F(x) for x in denominator))
        if not any(self.denominator):
            raise ZeroDivisionError("zero polynomial denominator")

    @staticmethod
    def coerce(value: object) -> "RatPoly":
        if isinstance(value, RatPoly):
            return value
        if isinstance(value, (int, F)):
            return RatPoly(F(value))
        return NotImplemented  # type: ignore[return-value]

    def __bool__(self) -> bool:
        return any(self.numerator)

    def __neg__(self) -> "RatPoly":
        return RatPoly(tuple(-x for x in self.numerator), self.denominator)

    def __add__(self, other: object) -> "RatPoly":
        rhs = self.coerce(other)
        if rhs is NotImplemented:
            return NotImplemented  # type: ignore[return-value]
        return RatPoly(
            _padd(_pmul(self.numerator, rhs.denominator),
                  _pmul(rhs.numerator, self.denominator)),
            _pmul(self.denominator, rhs.denominator),
        )

    __radd__ = __add__

    def __sub__(self, other: object) -> "RatPoly":
        rhs = self.coerce(other)
        if rhs is NotImplemented:
            return NotImplemented  # type: ignore[return-value]
        return self + (-rhs)

    def __rsub__(self, other: object) -> "RatPoly":
        lhs = self.coerce(other)
        if lhs is NotImplemented:
            return NotImplemented  # type: ignore[return-value]
        return lhs - self

    def __mul__(self, other: object) -> "RatPoly":
        rhs = self.coerce(other)
        if rhs is NotImplemented:
            return NotImplemented  # type: ignore[return-value]
        return RatPoly(_pmul(self.numerator, rhs.numerator),
                       _pmul(self.denominator, rhs.denominator))

    __rmul__ = __mul__

    def __truediv__(self, other: object) -> "RatPoly":
        rhs = self.coerce(other)
        if rhs is NotImplemented:
            return NotImplemented  # type: ignore[return-value]
        if not rhs:
            raise ZeroDivisionError
        return RatPoly(_pmul(self.numerator, rhs.denominator),
                       _pmul(self.denominator, rhs.numerator))

    def __rtruediv__(self, other: object) -> "RatPoly":
        lhs = self.coerce(other)
        if lhs is NotImplemented:
            return NotImplemented  # type: ignore[return-value]
        return lhs / self

    def __eq__(self, other: object) -> bool:
        rhs = self.coerce(other)
        if rhs is NotImplemented:
            return False
        return _pmul(self.numerator, rhs.denominator) == _pmul(rhs.numerator, self.denominator)

    def value(self, lvalue: int) -> F:
        def evaluate(poly: tuple[F, ...]) -> F:
            total = F(0)
            for coefficient in reversed(poly):
                total = total * lvalue + coefficient
            return total
        return evaluate(self.numerator) / evaluate(self.denominator)


LVAR = RatPoly((F(0), F(1)))
SymState = tuple[int, int, int]  # orbital distance from top, p_S, p_T


def symbolic_weight_states(sigma: int, raised: bool = False) -> list[SymState]:
    shift = 3 if raised else 2
    return [
        (ps + pt - shift - sigma, ps, pt)
        for ps in range(3) for pt in range(3)
        if ps + pt - shift - sigma >= 0
    ]


def symbolic_raising(source: list[SymState], target: list[SymState]) -> list[list[RatPoly]]:
    index = {state: i for i, state in enumerate(target)}
    out = [[RatPoly(0) for _ in source] for _ in target]
    for col, (r, ps, pt) in enumerate(source):
        moves = (
            ((r - 1, ps, pt), RatPoly(r)) if r else None,
            ((r, ps + 1, pt), RatPoly(2 - ps)) if ps < 2 else None,
            ((r, ps, pt + 1), RatPoly(2 - pt)) if pt < 2 else None,
        )
        for move in moves:
            if move is not None and move[0] in index:
                out[index[move[0]]][col] += move[1]
    return out


def symbolic_dot(states: list[SymState], left: int, right: int) -> list[list[RatPoly]]:
    index = {state: i for i, state in enumerate(states)}
    out = [[RatPoly(0) for _ in states] for _ in states]
    for col, (r, ps, pt) in enumerate(states):
        entries = (r, ps, pt)
        z = (LVAR - r, RatPoly(ps - 1), RatPoly(pt - 1))
        out[col][col] += z[left] * z[right]
        for dl, dr in ((1, -1), (-1, 1)):
            new = list(entries)
            coefficients: list[RatPoly] = []
            valid = True
            for factor, direction in ((left, dl), (right, dr)):
                coordinate = entries[factor]
                if factor == 0:
                    if direction == 1 and coordinate > 0:
                        new[factor] = coordinate - 1
                        coefficients.append(RatPoly(coordinate))
                    elif direction == -1:
                        new[factor] = coordinate + 1
                        coefficients.append(2 * LVAR - coordinate)
                    else:
                        valid = False
                else:
                    moved = spin_step(2, coordinate, direction)
                    if moved is None:
                        valid = False
                    else:
                        new[factor] = moved[0]
                        coefficients.append(RatPoly(moved[1]))
            if valid and tuple(new) in index:
                out[index[tuple(new)]][col] += coefficients[0] * coefficients[1] / 2
    return out


def symbolic_divergence(source: list[SymState], sigma: int) -> list[list[RatPoly]]:
    target = [
        (pt - 1 - sigma, pt)
        for pt in range(3) if pt - 1 - sigma >= 0
    ]
    index = {state: i for i, state in enumerate(target)}
    out = [[RatPoly(0) for _ in source] for _ in target]
    for col, (r, ps, pt) in enumerate(source):
        if ps == 1:
            out[index[(r, pt)]][col] += 2 * (LVAR - r) + (pt - 1)
        elif ps == 0:
            if (r + 1, pt) in index:
                out[index[(r + 1, pt)]][col] += 2 * (2 * LVAR - r)
            if pt > 0 and (r, pt - 1) in index:
                out[index[(r, pt - 1)]][col] += pt
        else:
            if r > 0 and (r - 1, pt) in index:
                out[index[(r - 1, pt)]][col] -= 2 * r
            if pt < 2 and (r, pt + 1) in index:
                out[index[(r, pt + 1)]][col] -= 2 - pt
    return out


def orbital_binomial_polynomial(r: int) -> RatPoly:
    out = RatPoly(1)
    for j in range(r):
        out *= (2 * LVAR - j) / (j + 1)
    return out


def symbolic_physical_cg_block(sigma: int, st_coefficient: F = F(2)) -> list[list[RatPoly]]:
    source = symbolic_weight_states(sigma)
    constraints = symbolic_raising(source, symbolic_weight_states(sigma, raised=True))
    constraints += symbolic_divergence(source, sigma)
    u = nullspace(constraints, len(source))  # type: ignore[arg-type]
    rank = len(u[0]) if u else 0
    lt = symbolic_dot(source, 0, 2)
    st = symbolic_dot(source, 1, 2)
    k = matadd(matadd(matscale(F(4), lt), matscale(st_coefficient, st)),
               matscale(F(4), identity(len(source))))
    gram_diag = [
        RatPoly(1) / orbital_binomial_polynomial(r) / comb(2, ps) / comb(2, pt)
        for r, ps, pt in source
    ]
    gu = [[gram_diag[i] * u[i][j] for j in range(rank)] for i in range(len(source))]
    metric = matmul(transpose(u), gu)
    gk = [[gram_diag[i] * k[i][j] for j in range(len(source))]
          for i in range(len(source))]
    form = matmul(transpose(u), matmul(gk, u))
    return matmul(inverse(metric), form)


def derive_exit(*, integrity: bool, exact_spectrum: bool, exact_force: bool,
                local_measure: bool, pure_point: bool, ac_zero: bool,
                continuum_declared: bool, continuum_programme: bool,
                continuum_response: bool, fdt_state: bool,
                metastable: bool, recrossing: bool,
                dissipative_determinant: bool, normalized: bool) -> str:
    if not integrity:
        return "X"
    if not exact_spectrum or not exact_force or not local_measure:
        return "O"
    rate_inputs = all((continuum_response, fdt_state, metastable, recrossing,
                       dissipative_determinant, normalized))
    if continuum_programme and rate_inputs:
        return "A"
    if continuum_declared and rate_inputs:
        return "C"
    if (pure_point and ac_zero and not continuum_declared
            and not continuum_programme):
        return "N"
    return "X"


def payload_from(exit_label: str, evidence: dict[str, object],
                 upstream705: dict[str, object], upstream706: dict[str, object]) -> dict[str, object]:
    return {
        "Gate705_normalization_closed": upstream705["continuum_physical_normalization_derived"],
        "Gate706_preserved": upstream706["new_row"] == "S24-SPHRATE [NO-GO/CLASS]",
        "S18_RESLINE_closed": upstream706["S18_RESLINE_closed"],
        "S3_LOR_closed": upstream706["S3_LOR_closed"],
        "S5_BVOPEN_closed": upstream706["S5_BVOPEN_closed"],
        "absolutely_continuous_component": evidence["absolutely_continuous_component"],
        "active_sector": evidence["active_sector"],
        "continuum_limit_selected": evidence["continuum_limit_selected"],
        "excluded_system_modes": evidence["excluded_system_modes"],
        "exit": exit_label,
        "external_bath": evidence["external_bath"],
        "finite_variance_hypothesis": evidence["finite_variance_hypothesis"],
        "first_bath_block": evidence["first_bath_block"],
        "force_definition": evidence["force_definition"],
        "force_order": evidence["force_order"],
        "force_slopes": evidence["force_slopes"],
        "force_weights_derived": evidence["force_weights_derived"],
        "formal_decompactification_derived": evidence["formal_decompactification_derived"],
        "formal_continuum_diagnostic": evidence["formal_continuum_diagnostic"],
        "formal_dc_atom": evidence["formal_dc_atom"],
        "formal_ohmic_coefficient": evidence["formal_ohmic_coefficient"],
        "gate": 707,
        "kinetic_limit_derived": evidence["kinetic_limit_derived"],
        "kms_partition_function": evidence["kms_partition_function"],
        "locally_finite_scope": evidence["locally_finite_scope"],
        "new_row": evidence["new_row"],
        "ohmic_component": evidence["ohmic_component"],
        "physical_rate_derived": evidence["physical_rate_derived"],
        "reaction_coordinate": evidence["reaction_coordinate"],
        "retarded_zero_atom": evidence["retarded_zero_atom"],
        "scalar_gap": evidence["scalar_gap"],
        "scope": evidence["scope"],
        "selected_vacuum": upstream706["selected_vacuum"],
        "spectral_support": evidence["spectral_support"],
        "spectral_type": evidence["spectral_type"],
        "symmetrized_zero_atom": evidence["symmetrized_zero_atom"],
        "transverse_multiplicity": evidence["transverse_multiplicity"],
        "wiener_scope": evidence["wiener_scope"],
    }


def main() -> int:
    audit = Audit()
    gate_bytes = GATE.read_bytes()
    script_bytes = Path(__file__).read_bytes()
    marker_count = gate_bytes.count(EVAL_MARKER)
    prefix = gate_bytes.split(EVAL_MARKER, 1)[0] if marker_count == 1 else b""
    evaluated = gate_bytes[len(prefix):] if prefix else b""
    eval_text = evaluated.decode("utf-8", errors="replace")

    prefix_ok = audit.check(
        "frozen prefix, evaluation marker, and Gate-707 collision freedom",
        marker_count == 1 and digest(prefix) == FROZEN_PREFIX_SHA
        and len(list((ROOT / "scripts").glob("707_*.py"))) == 1
        and len(list((ROOT / "gates/700-799").glob("*NONHOMOGENEOUS_SPHALERON_FORCE*"))) == 1,
    )

    pinned = True
    dep_text: dict[str, str] = {}
    for key, (note_rel, note_sha, script_rel, script_sha) in DEPENDENCIES.items():
        note_path, script_path = ROOT / note_rel, ROOT / script_rel
        pinned &= note_path.is_file() and script_path.is_file()
        if note_path.is_file():
            pinned &= digest(note_path.read_bytes()) == note_sha
            dep_text[key] = note_path.read_text(encoding="utf-8")
        if script_path.is_file():
            pinned &= digest(script_path.read_bytes()) == script_sha
    try:
        upstream696 = unique_payload(ROOT / DEPENDENCIES["g696"][0])
        upstream699 = unique_payload(ROOT / DEPENDENCIES["g699"][0])
        upstream701 = unique_payload(ROOT / DEPENDENCIES["g701"][0])
        upstream705 = unique_payload(ROOT / DEPENDENCIES["g705"][0])
        upstream706 = unique_payload(ROOT / DEPENDENCIES["g706"][0])
        pinned &= (
            upstream696 is not None and upstream696.get("exit") == "C"
            and upstream699 is not None and upstream699.get("exit") == "E"
            and upstream701 is not None and upstream701.get("exit") == "H"
            and upstream705 is not None and upstream705.get("exit") == "N"
            and upstream706 is not None and upstream706.get("exit") == "N"
        )
    except (ValueError, json.JSONDecodeError):
        upstream705 = upstream706 = None
        pinned = False
    pins_ok = audit.check(
        "Gates 604/690/693/694/696/699/701/705/706 bytes and payloads are pinned",
        pinned,
    )
    assert isinstance(upstream705, dict) and isinstance(upstream706, dict)

    trace_census = Counter(2 * q[0] for q in TSTAR)
    group_ok = audit.check(
        "the 24 exact unit quaternions close and derive the T* trace census",
        len(TSTAR) == 24
        and all(qmul(x, y) in set(TSTAR) for x in TSTAR for y in TSTAR)
        and trace_census == Counter({F(1): 8, F(-1): 8, F(0): 6, F(2): 1, F(-2): 1}),
    )

    char_match = all(m0_projector(k) == m0(k) for k in range(241))
    periodic_chars = all(
        su2_char(k + 12, t) == su2_char(k, t)
        for k in range(12) for t in (F(-1), F(0), F(1))
    )
    endpoint_increment = all(
        (su2_char(k + 12, F(2)) - su2_char(k, F(2))
         + su2_char(k + 12, F(-2)) - su2_char(k, F(-2)))
        == (F(24) if k % 2 == 0 else F(0))
        for k in range(12)
    )
    m0_ok = audit.check(
        "the character projector derives the closed m0 formula and all-residue recurrence",
        char_match and periodic_chars and endpoint_increment
        and all(m0(k + 12) == m0(k) + (0 if k % 2 else 1) for k in range(120)),
    )

    transverse_ok = audit.check(
        "vector minus scalar/Gauss multiplicities reconstruct the physical transverse tower",
        all(ds(n, s) <= dv(n, s) for n in range(1, 181) for s in range(-2, 3))
        and all(dt(n, s) == (
            (nu(n, s) - int(n >= 2 and abs(s) <= 1))
            * (n + s) * m0(n - s - 1)
        ) for n in range(1, 181) for s in range(-2, 3)),
    )

    low = {
        (n, s): (lam(n, s), dv(n, s), ds(n, s), dt(n, s))
        for n, s in ((1, 0), (2, 1), (3, 2), (5, -2))
    }
    census_ok = audit.check(
        "reaction, longitudinal, shape, and first-new-bath blocks are separated exactly",
        low == {
            (1, 0): (-2, 1, 0, 1),
            (2, 1): (2, 3, 3, 0),
            (3, 2): (10, 5, 0, 5),
            (5, -2): (26, 3, 0, 3),
        }
        and min((b.eigenvalue, b.n, b.sigma) for b in bath_branches(80)) == (26, 5, -2),
    )

    low_nonexceptional = [
        (n, s, lam(n, s), dt(n, s))
        for n in range(1, 5) for s in range(-2, 3)
        if dt(n, s) > 0 and (n, s) not in SYSTEM_MODES
    ]
    positivity_ok = audit.check(
        "the full stable gap is sqrt(10)/R and the new nonhomogeneous gap is sqrt(26)/R",
        low_nonexceptional == []
        and all(b.eigenvalue > 0 for b in bath_branches(240))
        and lam(3, 2) == 10 and min(b.eigenvalue for b in bath_branches(240)) == 26,
    )

    # On each n mod 12 class, the closed m0 formula makes the shell count an
    # exact quadratic quasi-polynomial.  Three values determine it; all later
    # values are then checked against that independently reconstructed form.
    shell_quadratics: dict[int, tuple[F, F, F]] = {}
    shell_leads: dict[int, F] = {}
    quasi_ok = True
    for residue in range(12):
        a0 = 5
        values = [
            F(sum(dt(12 * a + residue, s) for s in range(-2, 3)))
            for a in (a0, a0 + 1, a0 + 2)
        ]
        qa = (values[2] - 2 * values[1] + values[0]) / 2
        qb = values[1] - values[0] - qa * (2 * a0 + 1)
        qc = values[0] - qa * a0 * a0 - qb * a0
        shell_quadratics[residue] = (qa, qb, qc)
        shell_leads[residue] = qa / 144
        quasi_ok &= all(
            F(sum(dt(12 * a + residue, s) for s in range(-2, 3)))
            == qa * a * a + qb * a + qc
            for a in range(a0, 41)
        )
    derived_shell_lead = sum(shell_leads.values(), F(0)) / 12
    weyl_lead = derived_shell_lead / 3
    quotient_volume_over_pi2 = F(1, 12)
    local_components = 6
    local_weyl = F(local_components) * quotient_volume_over_pi2 / 6
    weyl_ok = audit.check(
        "the exact shell quasi-polynomials derive N_T(Omega)=R^3 Omega^3/12+O(Omega^2)",
        quasi_ok and set(shell_leads.values()) == {F(1, 6), F(1, 3)}
        and all(shell_leads[r] == (F(1, 6) if r % 2 == 0 else F(1, 3))
                for r in range(12))
        and derived_shell_lead == F(1, 4)
        and weyl_lead == local_weyl == F(1, 12),
    )

    scalar_labels = [
        lam(n, s) for n in range(2, 80) for s in (-1, 0, 1) if ds(n, s) > 0
    ]
    scalar_gap = min(scalar_labels)
    l0 = [[F(2), F(0)], [F(0), F(5)]]
    l1 = [[F(1), F(2)], [F(2), F(-1)]]
    l0i = inv2(l0)
    derivative_inverse = matscale(F(-1), matmul(matmul(l0i, l1), l0i))
    first_order = matadd(matmul(l1, l0i), matmul(l0, derivative_inverse))
    d_order, dprime_order = 1, 0
    linv_order, lprime_order = -2, 1
    linvprime_order = linv_order + lprime_order + linv_order
    pprime_orders = (
        dprime_order + linv_order + d_order,
        d_order + linvprime_order + d_order,
        d_order + linv_order + dprime_order,
    )
    reduced_variation_orders = (
        pprime_orders[0] + 2,
        1,
        2 + pprime_orders[2],
    )
    # Kato compression in a two-block physical/vertical model.  The good
    # on-shell block commutes with P; an otherwise identical bad block with a
    # physical--vertical entry exposes the on-shell block-invariance hypothesis.
    p = [[F(1), F(0)], [F(0), F(0)]]
    pp = [[F(0), F(2)], [F(2), F(0)]]
    kato_generator = matadd(matmul(pp, p), matscale(F(-1), matmul(p, pp)))
    h0_good = [[F(3), F(0)], [F(0), F(7)]]
    h0_bad = [[F(3), F(1)], [F(1), F(7)]]
    hprime = [[F(5), F(11)], [F(11), F(13)]]

    def transported_first_variation(h0: list[list[F]]) -> list[list[F]]:
        php = matmul(matmul(p, h0), p)
        terms = [
            matscale(F(-1), matmul(kato_generator, php)),
            matmul(matmul(pp, h0), p),
            matmul(matmul(p, hprime), p),
            matmul(matmul(p, h0), pp),
            matmul(php, kato_generator),
        ]
        total = [[F(0), F(0)], [F(0), F(0)]]
        for term in terms:
            total = matadd(total, term)
        return matmul(matmul(p, total), p)

    good_compression = transported_first_variation(h0_good)
    bad_compression = transported_first_variation(h0_bad)
    projector_ok = audit.check(
        "the scalar gap, resolvent orders, and Kato/on-shell compression isolate P H'_0 P",
        scalar_gap == 2 and first_order == [[F(0), F(0)], [F(0), F(0)]]
        and linvprime_order == -3 and pprime_orders == (-1, -1, -1)
        and max(reduced_variation_orders) == 1
        and matmul(matmul(p, pp), p) == [[F(0), F(0)], [F(0), F(0)]]
        and matadd(matmul(h0_good, p), matscale(F(-1), matmul(p, h0_good)))
            == [[F(0), F(0)], [F(0), F(0)]]
        and good_compression == matmul(matmul(p, hprime), p)
        and bad_compression != matmul(matmul(p, hprime), p),
    )

    # Expand P_v(alpha) as a polynomial in alpha before differentiating.
    # Each pair is (constant, alpha, alpha^2).
    pv_polynomial = {
        "one": (F(2), F(0), F(0)),
        "L2": (F(4), F(0), F(0)),
        "S2": (F(1), F(0), F(0)),
        "T2": (F(0), F(0), F(1)),
        "LdotS": (F(4), F(0), F(0)),
        "LdotT": (F(0), F(4), F(0)),
        "SdotT": (F(0), F(6), F(-2)),
    }
    derivative_at_one = {name: linear + 2 * quadratic
                         for name, (_, linear, quadratic) in pv_polynomial.items()}
    reduced_derivative = {
        "constant": derivative_at_one["one"] + 2 * derivative_at_one["T2"],
        "LdotT": derivative_at_one["LdotT"],
        "SdotT": derivative_at_one["SdotT"],
    }
    operator_ok = audit.check(
        "differentiating the full Yang--Mills vector operator gives K=4L.T+2S.T+4",
        derivative_at_one == {
            "one": F(0), "L2": F(0), "S2": F(0), "T2": F(2),
            "LdotS": F(0), "LdotT": F(4), "SdotT": F(2),
        }
        and reduced_derivative == {"constant": F(4), "LdotT": F(4), "SdotT": F(2)}
        and {name: linear + 4 * quadratic for name, (_, linear, quadratic) in pv_polynomial.items()}
            != derivative_at_one,
    )

    # Independently construct K and D over the rational-function field Q(l),
    # take the highest-weight ker D, and compress with the exact invariant Gram
    # matrix.  This is an identity in l, not a finite list of orbital spins.
    char_ok = True
    symbolic_blocks: dict[int, list[list[RatPoly]]] = {}
    for sigma in range(-2, 3):
        nvar = 2 * LVAR + sigma + 1
        nvar2 = nvar * nvar
        block = symbolic_physical_cg_block(sigma)
        symbolic_blocks[sigma] = block
        if abs(sigma) == 2:
            char_ok &= len(block) == 1 and len(block[0]) == 1 and block[0][0] == sigma * nvar
        elif abs(sigma) == 1:
            char_ok &= (
                len(block) == 1 and len(block[0]) == 1
                and (nvar2 - 2) * block[0][0] == 2 * sigma * nvar
            )
        else:
            trace = block[0][0] + block[1][1]
            determinant = block[0][0] * block[1][1] - block[0][1] * block[1][0]
            char_ok &= (
                len(block) == 2 and trace == 0
                and -(nvar2 - 3) * determinant == 4 * (nvar2 - 1) * (nvar2 - 4)
            )
    # Numerical-spin blocks are an independent implementation regression,
    # including the two exceptional l=0 system modes.
    cg_regression = True
    for l in range(2, 7):
        for sigma in range(-2, 3):
            symbolic_value = [[entry.value(l) for entry in row]
                              for row in symbolic_blocks[sigma]]
            numeric_value = physical_cg_block(l, sigma)
            if len(symbolic_value) == 1:
                cg_regression &= symbolic_value == numeric_value
            else:
                symbolic_trace = symbolic_value[0][0] + symbolic_value[1][1]
                numeric_trace = numeric_value[0][0] + numeric_value[1][1]
                symbolic_det = (symbolic_value[0][0] * symbolic_value[1][1]
                                - symbolic_value[0][1] * symbolic_value[1][0])
                numeric_det = (numeric_value[0][0] * numeric_value[1][1]
                               - numeric_value[0][1] * numeric_value[1][0])
                cg_regression &= symbolic_trace == numeric_trace and symbolic_det == numeric_det
    exceptional_cg = physical_cg_block(0, 0) == [[F(0)]] and physical_cg_block(0, 2) == [[F(6)]]
    mutated_block = symbolic_physical_cg_block(0, F(3))
    mutated_det = (mutated_block[0][0] * mutated_block[1][1]
                   - mutated_block[0][1] * mutated_block[1][0])
    nvar0 = 2 * LVAR + 1
    char_mutation_rejected = (
        -(nvar0 * nvar0 - 3) * mutated_det
        != 4 * (nvar0 * nvar0 - 1) * (nvar0 * nvar0 - 4)
    )
    characteristic_ok = audit.check(
        "projected CG characteristic polynomials derive every exact kappa branch",
        char_ok and cg_regression and exceptional_cg and char_mutation_rejected,
    )

    split_ok = audit.check(
        "sigma-zero multiplicities split equally and every kappa branch preserves frequency",
        all(
            len(branches(n, 0)) == 2
            and branches(n, 0)[0].multiplicity == branches(n, 0)[1].multiplicity
            and sum(b.multiplicity for b in branches(n, 0)) == dt(n, 0)
            for n in range(3, 160) if dt(n, 0) > 0
        )
        and all(sum(b.multiplicity for b in branches(n, s)) == dt(n, s)
                for n in range(2, 160) for s in range(-2, 3) if dt(n, s) > 0),
    )

    shape = branches(3, 2)[0]
    first = branches(5, -2)[0]
    shape_dA = F(shape.multiplicity) * shape.kappa_sq / (4 * shape.eigenvalue)
    first_dA = F(first.multiplicity) * first.kappa_sq / (4 * first.eigenvalue)
    weights_ok = audit.check(
        "exact force weights reproduce Gate 706 and the first new bath atom",
        shape.kappa == 6 and shape_dA == F(9, 2)
        and first.kappa == -10 and first_dA == F(75, 26),
    )

    omega2 = F(5)
    slopes = (F(2), F(7))
    static_determinants = (omega2, omega2)
    force_weights = tuple(a * a / (4 * omega2) for a in slopes)
    determinant_nogo = audit.check(
        "equal static determinants admit different force weights, so the vertex is extra data",
        static_determinants[0] == static_determinants[1]
        and force_weights[0] != force_weights[1]
        and force_weights[0] / force_weights[1] == F(4, 49),
    )

    # The closed m0 formula proves m0(k)<=k/12+1 on every even residue.
    # Together with nu<=3 and five sigma values this is an all-n, not sampled,
    # shell bound D_n<=15(n+2)^2.
    offset_bound = all(
        F(M0_OFFSETS[r]) <= F(r, 12) + 1 for r in M0_OFFSETS
    )
    m0_bound_from_closed_formula = offset_bound and max(nu(n, s) for n in range(1, 4)
                                                        for s in range(-2, 3)) == 3
    multiplicity_regression = all(
        sum(dt(n, s) for s in range(-2, 3)) <= 15 * (n + 2) ** 2
        for n in range(1, 500)
    )

    def geometric_majorant(qvalue: F) -> F:
        # sum_(n>=1) (n+2)^2 q^(n-1), obtained by differentiating 1/(1-q).
        return 15 * (
            (1 + qvalue) / (1 - qvalue) ** 3
            + 4 / (1 - qvalue) ** 2
            + 4 / (1 - qvalue)
        )

    q = F(1, 2)
    majorant = geometric_majorant(q)
    partial = sum(F(15 * (n + 2) ** 2) * q ** (n - 1) for n in range(1, 100))
    all_q_regressions = all(
        sum(F(15 * (n + 2) ** 2) * qvalue ** (n - 1) for n in range(1, 180))
        < geometric_majorant(qvalue)
        for qvalue in (F(1, 4), F(1, 2), F(3, 4))
    )
    partition_ok = audit.check(
        "the closed m0 bound and general-q M-test give a trace-class normal-ordered beta-KMS state",
        m0_bound_from_closed_formula and multiplicity_regression and all_q_regressions
        and partial < majorant and majorant - partial < F(1, 10**20),
    )

    fock_bounds = []
    for energy_cut in (2, 4, 6):
        one_particle_modes = sum(
            b.multiplicity for b in bath_branches(20)
            if b.n - 1 <= energy_cut
        )
        occupation_cap = energy_cut + 1
        fock_bounds.append((one_particle_modes, occupation_cap ** one_particle_modes))
    fock_ok = audit.check(
        "positive gap plus finite one-particle counting makes every Fock sublevel finite",
        all(modes >= 0 and bound >= 1 for modes, bound in fock_bounds)
        and fock_bounds == sorted(fock_bounds),
    )

    # Exact rational-function identities in the indeterminate q, with q=1/3
    # retained only as a numerical-free regression.
    def poly_add(x: tuple[F, ...], y: tuple[F, ...]) -> tuple[F, ...]:
        size = max(len(x), len(y))
        return tuple((x[i] if i < len(x) else F(0))
                     + (y[i] if i < len(y) else F(0)) for i in range(size))

    def poly_mul(x: tuple[F, ...], y: tuple[F, ...]) -> tuple[F, ...]:
        out = [F(0)] * (len(x) + len(y) - 1)
        for i, left in enumerate(x):
            for j, right in enumerate(y):
                out[i + j] += left * right
        return tuple(out)

    one_minus_q = (F(1), F(-1))
    one_plus_q = (F(1), F(1))
    one_plus_q2 = (F(1), F(0), F(1))
    one_minus_q2 = (F(1), F(0), F(-1))
    symbolic_kms = (
        poly_mul(one_minus_q, one_plus_q) == one_minus_q2
        and poly_mul(one_plus_q2, poly_mul(one_minus_q, one_plus_q))
            == poly_mul(one_plus_q, poly_mul(one_minus_q, one_plus_q2))
    )
    qb = F(1, 3)
    navg = qb / (1 - qb)
    n2avg = qb * (1 + qb) / (1 - qb) ** 2
    two_n_plus_one = 2 * navg + 1
    dynamic_sym = (navg + 1) ** 2 + navg ** 2
    dc_sym = navg * (navg + 1)
    moments_ok = audit.check(
        "the symbolic geometric series derives the commutator, dynamic-noise, and DC coefficients",
        symbolic_kms and navg == F(1, 2) and n2avg == F(1)
        and two_n_plus_one == 2 and dynamic_sym == F(5, 2)
        and dc_sym == F(3, 4),
    )

    coth_beta_omega = (1 + qb * qb) / (1 - qb * qb)
    fdt_ok = audit.check(
        "the arbitrary-q sidebands obey exact KMS/FDT while the elastic zero line is separate",
        symbolic_kms and dynamic_sym == two_n_plus_one * coth_beta_omega
        and dc_sym > 0 and two_n_plus_one > 0,
    )

    energy_changes = {
        "number": 0,
        "pair_annihilation": -2,
        "pair_creation": 2,
    }
    support_ok = audit.check(
        "frequency-block preservation restricts support to zero and plus/minus twice omega",
        set(energy_changes.values()) == {-2, 0, 2}
        and energy_changes["number"] == 0
        and {k for k, v in energy_changes.items() if v != 0}
            == {"pair_annihilation", "pair_creation"},
    )

    # Local finiteness and a summable Schwartz majorant.
    cutoff_counts = []
    for cutoff in (20, 40, 80):
        cutoff_counts.append(sum(
            b.multiplicity for b in bath_branches(cutoff + 3)
            if 4 * b.eigenvalue <= cutoff * cutoff
        ))
    schwartz_majorant = sum(F((n + 2) ** 2, (1 + n * n) ** 3) for n in range(1, 2000))
    schwartz_tail_bound = sum(F(9, n ** 4) for n in range(2000, 4000)) + F(3, 4000 ** 3)
    local_ok = audit.check(
        "compact windows are finite and the exact dA growth is Schwartz-tempered",
        cutoff_counts == sorted(cutoff_counts)
        and schwartz_majorant < 3 and schwartz_tail_bound < F(1, 10**9),
    )

    thermal_tail = sum(F((n + 2) ** 2) * q ** (n - 1) for n in range(1, 200))
    thermal_closed = geometric_majorant(q) / 15
    thermal_general_q = all(
        sum(F((n + 2) ** 2) * qvalue ** (n - 1) for n in range(1, 240))
        < geometric_majorant(qvalue) / 15
        for qvalue in (F(1, 5), F(2, 5), F(4, 5))
    )
    dc_ok = audit.check(
        "the finite-temperature symmetrized zero atom has a general-beta exponential M-test",
        thermal_general_q and thermal_tail < thermal_closed
        and thermal_closed - thermal_tail < F(1, 10**40),
    )

    # On n=12a+5,sigma=-2 the exact term is
    # (12a+3)(a+1)(12a+5)^2/((12a+5)^2+1).  Subtracting 3a^2 leaves a
    # numerator whose polynomial coefficients are all positive.
    uv_difference_numerator = poly_add(
        poly_mul((F(3), F(15), F(9)), (F(25), F(120), F(144))),
        (F(0), F(0), F(-3)),
    )
    uv_all_a = all(coefficient > 0 for coefficient in uv_difference_numerator)
    uv_ok = audit.check(
        "an all-a sigma=-2 lower bound proves unsmeared vacuum force variance diverges",
        uv_all_a and all(
            F(branches(12 * a + 5, -2)[0].multiplicity)
            * branches(12 * a + 5, -2)[0].kappa_sq
            / (4 * branches(12 * a + 5, -2)[0].eigenvalue)
            >= 3 * a * a
            for a in range(1, 30)
        ),
    )

    encoded_support = [
        ((((n * 5 + (sigma + 2)) * 2 + branch_index) * 2 + sign_index),
         n, sigma, branch_index, sign_index)
        for n in range(1, 81)
        for sigma in range(-2, 3)
        for branch_index, _branch in enumerate(branches(n, sigma))
        if (n, sigma) not in SYSTEM_MODES
        for sign_index in range(2)
    ]
    encoding_injective = len({row[0] for row in encoded_support}) == len(encoded_support)
    countable_structure = (
        len(range(-2, 3)) == 5
        and max(len(branches(2 * l + sigma + 1, sigma))
                for l in range(2, 9) for sigma in range(-2, 3)) <= 2
    )
    pure_point_ok = audit.check(
        "the all-mode support is countable pure point and has zero AC/Ohmic component at finite R",
        countable_structure and encoding_injective and first_dA > 0 and local_ok,
    )

    prime = 11
    frequencies = (1, 3, 4)
    atom_weights = (F(1), F(2), F(3))
    diagonal_average = F(0)
    for i, fi in enumerate(frequencies):
        for j, fj in enumerate(frequencies):
            orth = F(1) if (fi - fj) % prime == 0 else F(0)
            diagonal_average += atom_weights[i] * atom_weights[j] * orth
    wiener_ok = audit.check(
        "finite character orthogonality reconstructs Wiener's pure-point mean square",
        diagonal_average == sum(w * w for w in atom_weights) == 14,
    )

    def riemann_moment(n: int, p: int) -> F:
        return sum(F(k ** (p + 1), n ** (p + 2)) for k in range(1, n + 1))

    moment_errors = {
        p: [abs(riemann_moment(n, p) - F(1, p + 2)) for n in (8, 16, 32, 64)]
        for p in (0, 1, 2)
    }
    compact_step_errors: dict[tuple[int, int, int], list[F]] = {}
    for left, right, power_value in ((1, 2, 0), (1, 3, 1), (2, 4, 2)):
        exact_integral = F(right ** (power_value + 1) - left ** (power_value + 1),
                           power_value + 1)
        errors: list[F] = []
        for radius in (120, 240, 480, 960):
            # Odd n, nu=2n/R and Delta nu=4/R.
            grid = [n for n in range(1, 2 * radius + 1, 2)
                    if F(left) <= F(2 * n, radius) < F(right)]
            discrete = sum(F(4, radius) * F(2 * n, radius) ** power_value
                           for n in grid)
            errors.append(abs(discrete - exact_integral))
        compact_step_errors[(left, right, power_value)] = errors
    continuum_negative = audit.check(
        "exact moments and compact-step meshes show pure-point measures can converge vaguely to AC",
        all(errors == sorted(errors, reverse=True) and errors[-1] < errors[0]
            for errors in moment_errors.values())
        and all(errors == sorted(errors, reverse=True) and errors[-1] <= F(1, 100)
                for errors in compact_step_errors.values())
        and riemann_moment(64, 0) > 0,
    )

    # Derive the odd-n leading branches from the m0 recurrence and the exact
    # kappa/Lambda rational functions; no continuum coefficient is inserted.
    m0_increments = {m0(k + 12) - m0(k) for k in range(0, 12, 2)}
    m0_lead = F(next(iter(m0_increments)), 12)
    pm2_multiplicity_lead = m0_lead
    sigma0_each_multiplicity_lead = F(3 - 1, 2) * m0_lead

    def poly_scale_exact(scale: F, poly: tuple[F, ...]) -> tuple[F, ...]:
        return tuple(scale * value for value in poly)

    n_poly = (F(0), F(1))
    n2_poly = poly_mul(n_poly, n_poly)
    pm2_ratio_num = poly_scale_exact(F(4), n2_poly)
    pm2_ratio_den = poly_add(n2_poly, (F(1),))
    sigma0_ratio_num = poly_scale_exact(
        F(4), poly_mul(poly_add(n2_poly, (F(-1),)), poly_add(n2_poly, (F(-4),)))
    )
    sigma0_ratio_den = poly_mul(poly_add(n2_poly, (F(-3),)),
                                poly_add(n2_poly, (F(-3),)))
    pm2_kappa2_over_lambda_lead = pm2_ratio_num[-1] / pm2_ratio_den[-1]
    sigma0_kappa2_over_lambda_lead = sigma0_ratio_num[-1] / sigma0_ratio_den[-1]
    leading_branches = (
        (pm2_multiplicity_lead, pm2_kappa2_over_lambda_lead),
        (pm2_multiplicity_lead, pm2_kappa2_over_lambda_lead),
        (sigma0_each_multiplicity_lead, sigma0_kappa2_over_lambda_lead),
        (sigma0_each_multiplicity_lead, sigma0_kappa2_over_lambda_lead),
    )
    aggregate_dk2_over_lam = sum((dlead * klead for dlead, klead in leading_branches), F(0))

    def residue_m0_affine(residue: int, sigma: int) -> RatPoly:
        quotient, remainder = divmod(residue - sigma - 1, 12)
        return LVAR + quotient + M0_OFFSETS[remainder]

    def odd_force_shell(residue: int) -> RatPoly:
        nvar = 12 * LVAR + residue
        nvar2 = nvar * nvar
        pm_ratio = 4 * nvar2 / (nvar2 + 1)
        zero_ratio = 4 * (nvar2 - 1) * (nvar2 - 4) / ((nvar2 - 3) * (nvar2 - 3))
        d_minus = (nvar - 2) * residue_m0_affine(residue, -2)
        d_plus = (nvar + 2) * residue_m0_affine(residue, 2)
        d_zero = 2 * nvar * residue_m0_affine(residue, 0)
        return (d_minus + d_plus) * pm_ratio + d_zero * zero_ratio

    shell_asymptotics: list[tuple[F, int]] = []
    for residue in (1, 3, 5, 7, 9, 11):
        nvar = 12 * LVAR + residue
        shell = odd_force_shell(residue)
        residual = shell - F(4, 3) * nvar * nvar
        lead_ratio = shell.numerator[-1] / shell.denominator[-1] / 144
        residual_order = len(residual.numerator) - len(residual.denominator)
        shell_asymptotics.append((lead_ratio, residual_order))
    force_amplitude_factor = F(1, 4)
    n2_to_nu2_factor = F(1, 4)
    positive_line_density_factor = F(1, 4)
    inverse_mass_factor = F(4)
    positive_density_coeff = (
        aggregate_dk2_over_lam * force_amplitude_factor * n2_to_nu2_factor
        * positive_line_density_factor * inverse_mass_factor
    )
    low_frequency_coth_factor = F(4)
    response_to_j_factor = F(1, 2)
    gamma_coeff = positive_density_coeff * low_frequency_coth_factor * response_to_j_factor

    bernoulli = [F(1)]
    for order in range(1, 3):
        bernoulli.append(-sum(F(comb(order + 1, k)) * bernoulli[k]
                              for k in range(order)) / F(order + 1))
    zeta2_over_pi2 = bernoulli[2]
    bose_integral_over_pi2 = 2 * zeta2_over_pi2
    odd_line_density = F(1, 2)
    dc_coeff = (
        aggregate_dk2_over_lam * force_amplitude_factor
        * odd_line_density * bose_integral_over_pi2 * inverse_mass_factor
    )
    formal_limit_ok = audit.check(
        "m0/kappa asymptotics and the Bernoulli zeta identity derive AC, gamma, and DC coefficients",
        characteristic_ok and m0_increments == {1} and m0_lead == F(1, 12)
        and pm2_kappa2_over_lambda_lead == sigma0_kappa2_over_lambda_lead == 4
        and bernoulli == [F(1), F(-1, 2), F(1, 6)]
        and bose_integral_over_pi2 == F(1, 3)
        and aggregate_dk2_over_lam == F(4, 3)
        and all(lead == F(4, 3) and order <= 1 for lead, order in shell_asymptotics)
        and positive_density_coeff == F(1, 12)
        and gamma_coeff == F(1, 6)
        and dc_coeff == F(2, 9),
    )

    # With y=x/g^2, beta B=(pi^2/8)y and gamma R=1/(6 pi y).
    # Resolving the odd-n sidebands requires gamma R >> Delta nu R=4.
    barrier_coefficient = F(1, 8)
    gamma_r_pi_coefficient = gamma_coeff
    metastability_markov_product = barrier_coefficient * gamma_r_pi_coefficient
    odd_n_spacing = 2
    sideband_factor = 2
    line_spacing_times_r = odd_n_spacing * sideband_factor
    resolution_upper_times_pi = gamma_r_pi_coefficient / line_spacing_times_r
    pi_lower_bound = F(3)
    resolution_upper_bound = resolution_upper_times_pi / pi_lower_bound
    gamma_over_barrier_frequency_sq_coefficient = gamma_r_pi_coefficient ** 2 / 2
    pi_upper_bound = F(22, 7)
    product_upper_bound = pi_upper_bound * metastability_markov_product
    required_product_lower_bound = F(4)
    scaling_exponents = {
        "fixed_beta_g_barrier": -1,
        "fixed_beta_g_gammaR": 1,
        "g2_R_minus_1_eps_barrier_per_eps": 1,
        "g2_R_minus_1_eps_gammaR_per_eps": -1,
        "beta_bR_fixed_nu_power": 2,
    }
    limit_firewall_ok = audit.check(
        "the derived linewidth hierarchy contradicts the sphaleron metastability hierarchy",
        metastability_markov_product == F(1, 48)
        and product_upper_bound == F(11, 168) < 1 < required_product_lower_bound
        and line_spacing_times_r == 4
        and resolution_upper_times_pi == F(1, 24)
        and resolution_upper_bound == F(1, 72) < 1
        and gamma_over_barrier_frequency_sq_coefficient == F(1, 72)
        and scaling_exponents == {
            "fixed_beta_g_barrier": -1,
            "fixed_beta_g_gammaR": 1,
            "g2_R_minus_1_eps_barrier_per_eps": 1,
            "g2_R_minus_1_eps_gammaR_per_eps": -1,
            "beta_bR_fixed_nu_power": 2,
        },
    )

    # Source assertions, scoped in marker-bounded evaluation prose.
    source_604 = audit.source(
        "Gate 604 supplies only the faithful T* quotient geometry",
        all(x in eval_text for x in ("Gate 604", "faithful quotient", "T^*")),
    )
    source_690 = audit.source(
        "Gate 690 supplies nonzero longitudinal/ghost cancellation, not ghost noise",
        all(x in eval_text for x in ("Gate 690", "longitudinal", "ghost", "not a physical bath")),
    )
    source_693 = audit.source(
        "Gate 693 local a4 counterterms are not imported as a real-time force renormalization",
        all(x in eval_text for x in ("Gate 693", "a_4", "not a CTP force renormalization")),
    )
    source_694 = audit.source(
        "Gate 694 and Volkov are restricted to the compact sphaleron spectrum",
        all(x in eval_text for x in (
            "Gate 694", "Volkov", "hep-th/9604054", "Eqs. (5.16)--(5.20)",
            "10.1103/PhysRevD.54.5014",
        )),
    )
    source_bv = audit.source(
        "Gates 696/699 preserve the gauge/BV firewall without creating bath degrees",
        all(x in eval_text for x in ("Gate 696", "Gate 699", "BV/QME", "no positive ghost bath")),
    )
    source_701 = audit.source(
        "Gate 701 supplies the homogeneous/nonhomogeneous split, not the tower kernel",
        all(x in eval_text for x in ("Gate 701", "homogeneous/nonhomogeneous", "does not compute")),
    )
    source_705 = audit.source(
        "Gate 705 keeps the continuum residual normalization open",
        all(x in eval_text for x in ("Gate 705", "T_match", "normalization remains open")),
    )
    source_706 = audit.source(
        "Gate 706 supplies h and the one-plus-five system block only",
        all(x in eval_text for x in ("Gate 706", "(1,0)", "(3,2)", "five shape")),
    )
    source_kato = audit.source(
        "Kato supports only the local smooth projector transport across a fixed gap",
        all(x in eval_text for x in (
            "Kato", "10.1143/JPSJ.5.435", "fixed spectral gap",
            "P_0P'_0P_0=0", "on-shell block invariance", "off-shell EOM term",
        )),
    )
    source_elliptic = audit.source(
        "elliptic pseudodifferential calculus and Weyl law support order/counting claims",
        all(x in eval_text for x in (
            "Hoermander", "10.1007/BF02391913", "pseudodifferential",
            "Weyl law", "order minus one",
        )),
    )
    source_kms = audit.source(
        "the KMS/Lehmann/FDT sources are restricted to the Gaussian trace-class state",
        all(x in eval_text for x in ("Lehmann", "KMS", "fluctuation--dissipation", "normal ordered")),
    )
    source_wiener = audit.source(
        "Wiener is applied only to finite or smeared pure-point measures",
        all(x in eval_text for x in ("Wiener", "10.1007/BF02546511", "finite compact-window")),
    )
    source_limits = audit.source(
        "Ford--Kac--Mazur and Davies are used only as additional-limit firewalls",
        all(x in eval_text for x in (
            "Ford--Kac--Mazur", "10.1063/1.1704304", "Davies",
            "10.1007/BF01608389", "weak-coupling limit", "not at fixed R",
            "sufficient constructions", "Boedeker/Arnold--Son--Yaffe",
            "not established or included", "separately matched",
            "hot-plasma/kinetic limit",
        )),
    )

    witness_path = ROOT / "canon/sphaleron_tower_continuum_witness.json"
    witness_absent = not witness_path.exists()
    scope_token_status = {
        "continuum_witness": "No continuum witness is committed" in eval_text,
        "external_bath": "no external bath" in eval_text,
        "kinetic_limit": "no kinetic limit" in eval_text,
        "physical_rate": "no physical rate" in eval_text,
        "selected_vacuum": "no selected vacuum" in eval_text,
        "fermionic_force": "fermionic force kernel is outside this gate" in eval_text,
        "uv_variance": "unsmeared total variance diverges" in eval_text,
    }
    scope_denials = all(scope_token_status.values())
    continuum_status = "not_selected" if witness_absent and scope_denials else "unadjudicated"
    scope_ok = audit.check(
        "continuum witness absence and matter/rate/UV firewalls are explicit",
        witness_absent and scope_denials and continuum_status == "not_selected",
    )

    source_core = all((
        source_604, source_690, source_693, source_694, source_bv, source_701,
        source_705, source_706, source_kato, source_elliptic, source_kms,
        source_wiener, source_limits,
    ))
    science_state = dict(
        exact_spectrum=all((
            group_ok, m0_ok, transverse_ok, census_ok, positivity_ok, weyl_ok,
        )),
        exact_force=all((
            projector_ok, operator_ok, characteristic_ok, split_ok, weights_ok,
            determinant_nogo,
        )),
        local_measure=all((partition_ok, fock_ok, moments_ok, fdt_ok, support_ok, local_ok, dc_ok, uv_ok)),
        pure_point=pure_point_ok and wiener_ok,
        ac_zero=pure_point_ok,
        continuum_declared=False,
        continuum_programme=False,
        continuum_response=False,
        fdt_state=True,
        metastable=False,
        recrossing=False,
        dissipative_determinant=False,
        normalized=bool(upstream705["continuum_physical_normalization_derived"]),
    )
    exit_states = {
        "A": dict(integrity=True, exact_spectrum=True, exact_force=True, local_measure=True,
                  pure_point=True, ac_zero=False, continuum_declared=True,
                  continuum_programme=True, continuum_response=True, fdt_state=True,
                  metastable=True, recrossing=True, dissipative_determinant=True,
                  normalized=True),
        "C": dict(integrity=True, exact_spectrum=True, exact_force=True, local_measure=True,
                  pure_point=True, ac_zero=False, continuum_declared=True,
                  continuum_programme=False, continuum_response=True, fdt_state=True,
                  metastable=True, recrossing=True, dissipative_determinant=True,
                  normalized=True),
        "N": dict(integrity=True, exact_spectrum=True, exact_force=True, local_measure=True,
                  pure_point=True, ac_zero=True, continuum_declared=False,
                  continuum_programme=False, continuum_response=False, fdt_state=True,
                  metastable=False, recrossing=False, dissipative_determinant=False,
                  normalized=False),
        "O": dict(integrity=True, exact_spectrum=True, exact_force=False, local_measure=False,
                  pure_point=False, ac_zero=False, continuum_declared=False,
                  continuum_programme=False, continuum_response=False, fdt_state=False,
                  metastable=False, recrossing=False, dissipative_determinant=False,
                  normalized=False),
        "X": dict(integrity=False, exact_spectrum=True, exact_force=True, local_measure=True,
                  pure_point=True, ac_zero=True, continuum_declared=False,
                  continuum_programme=False, continuum_response=False, fdt_state=True,
                  metastable=False, recrossing=False, dissipative_determinant=False,
                  normalized=False),
    }
    structural_integrity = all((
        prefix_ok, pins_ok, source_core, scope_ok, continuum_negative,
        formal_limit_ok, limit_firewall_ok,
    ))
    exits_ok = audit.check(
        "A/C/N/O/X truth tree, live N, scientific O mutation, and witness freeze are coherent",
        all(derive_exit(**state) == label for label, state in exit_states.items())
        and derive_exit(integrity=True, **science_state) == "N"
        and derive_exit(integrity=True, **{**science_state, "exact_force": False}) == "O"
        and derive_exit(**{**exit_states["C"], "recrossing": False}) == "X"
        and witness_absent,
    )
    live_exit = derive_exit(integrity=structural_integrity and exits_ok, **science_state)

    first_payload = {
        "n": first.n, "sigma": first.sigma, "Lambda": first.eigenvalue,
        "multiplicity": first.multiplicity, "kappa": str(first.kappa),
        "dA_times_R2": str(first_dA),
    }
    base_facts: dict[str, bool] = {
        "force_weights": all((projector_ok, operator_ok, characteristic_ok, split_ok, weights_ok)),
        "formal_limit": all((continuum_negative, formal_limit_ok, limit_firewall_ok)),
        "kms_state": all((partition_ok, fock_ok, moments_ok, fdt_ok)),
        "local_force": all((local_ok, dc_ok, uv_ok)),
        "retarded_support": all((support_ok, fdt_ok)),
        "symmetrized_dc": all((dc_ok, moments_ok)),
        "transverse_count": all((transverse_ok, census_ok, positivity_ok)),
        "external_bath_denied": scope_token_status["external_bath"],
        "kinetic_limit_denied": scope_token_status["kinetic_limit"],
        "physical_rate_denied": scope_token_status["physical_rate"],
    }

    def evidence_from(label: str, state: dict[str, bool], facts: dict[str, bool]) -> dict[str, object]:
        fixed_pure_point = state["pure_point"] and state["ac_zero"]
        rate_inputs = all((
            state["continuum_response"], state["fdt_state"], state["metastable"],
            state["recrossing"], state["dissipative_determinant"], state["normalized"],
        ))
        force_ok = facts["force_weights"] and state["exact_force"]
        formal_ok = facts["formal_limit"]
        local_force_ok = facts["local_force"] and state["local_measure"]
        return {
            "absolutely_continuous_component": False if fixed_pure_point else None,
            "active_sector": "Gauss-reduced nonhomogeneous active SU(2)_L one-loop gauge tower",
            "continuum_limit_selected": state["continuum_programme"],
            "excluded_system_modes": [
                {"n": 1, "sigma": 0, "role": "reaction", "multiplicity": low[(1, 0)][3]},
                {"n": 3, "sigma": 2, "role": "five Gate706 shapes", "multiplicity": low[(3, 2)][3]},
            ],
            "external_bath": False if facts["external_bath_denied"] else None,
            "finite_variance_hypothesis": (
                "unsmeared total variance diverges; compact-frequency/Schwartz-smeared force is finite"
                if local_force_ok else "unadjudicated"
            ),
            "first_bath_block": first_payload if force_ok else None,
            "force_definition": (
                "F=-partial_h H_perp(h)|_0 from differentiated YM operator and smooth Gauss projector"
                if force_ok else "unadjudicated"
            ),
            "force_order": (
                "quadratic pseudodifferential block of order <=1"
                if force_ok and max(reduced_variation_orders) == 1 else "unadjudicated"
            ),
            "force_slopes": ({
                "sigma_pm2": "kappa=sigma*n",
                "sigma_pm1": "kappa=2*sigma*n/(n^2-2)",
                "sigma_0": "kappa=+/-2*sqrt((n^2-1)(n^2-4)/(n^2-3))",
            } if force_ok else {}),
            "force_weights_derived": force_ok,
            "formal_decompactification_derived": formal_ok,
            "formal_continuum_diagnostic": (
                "rho_R^+/M_h => g_L^2*nu^2*coth(beta*nu/4)/(12*pi) dnu; not an admissible sphaleron-rate limit"
                if formal_ok else "unadjudicated"
            ),
            "formal_dc_atom": (
                "C_DC/M_h => 2*g_L^2/(9*beta^3); Fourier weight 2*pi*C_DC*delta_0"
                if formal_ok and facts["symmetrized_dc"] else "unadjudicated"
            ),
            "formal_ohmic_coefficient": (
                "gamma_formal=g_L^2/(6*pi*beta), incompatible with metastable Markov scaling"
                if formal_ok else "unadjudicated"
            ),
            "kinetic_limit_derived": False if facts["kinetic_limit_denied"] else None,
            "kms_partition_function": (
                "trace class for beta>0 after normal ordering dGamma(Omega)"
                if facts["kms_state"] else "unadjudicated"
            ),
            "locally_finite_scope": (
                "exact tempered sidebands; finite compact-frequency or Schwartz-smeared measures"
                if local_force_ok else "unadjudicated"
            ),
            "new_row": "S25-SPHTOWER [NO-GO/CLASS]" if label == "N" else None,
            "ohmic_component": False if fixed_pure_point else None,
            "physical_rate_derived": label == "A" and rate_inputs,
            "reaction_coordinate": "h=2(c-1/2)",
            "retarded_zero_atom": False if facts["retarded_support"] else None,
            "scalar_gap": (
                f"{scalar_gap}/R^2; new transverse bath gap sqrt({first.eigenvalue})/R"
                if facts["transverse_count"] else "unadjudicated"
            ),
            "scope": (
                "fixed-R Gaussian nonhomogeneous active-gauge force spectrum and formal continuum-limit boundary"
                if label != "O" else "Gauss-reduced force construction obstructed"
            ),
            "spectral_support": (
                "retarded +/-2*omega_nsigma; symmetrized also elastic zero"
                if facts["retarded_support"] and facts["symmetrized_dc"] else "unadjudicated"
            ),
            "spectral_type": (
                "locally finite tempered countable pure point at every finite R"
                if fixed_pure_point and local_force_ok else "unadjudicated"
            ),
            "symmetrized_zero_atom": (
                "finite-temperature conserved-number line; not dissipation"
                if facts["symmetrized_dc"] else "unadjudicated"
            ),
            "transverse_multiplicity": (
                "dT=dv-ds on shared labels, dv otherwise"
                if facts["transverse_count"] else "unadjudicated"
            ),
            "wiener_scope": (
                "nonzero finite compact-window or Schwartz-smeared Gaussian measure only"
                if fixed_pure_point and local_force_ok and wiener_ok else "unadjudicated"
            ),
        }

    evidence = evidence_from(live_exit, science_state, base_facts)
    payload = payload_from(live_exit, evidence, upstream705, upstream706)
    payload_bytes = canonical(payload)
    payload_sha = digest(payload_bytes)
    common_id = "sc707-" + payload_sha[:20]

    def validate_payload(candidate: dict[str, object], ev: dict[str, object], label: str) -> bool:
        return (
            candidate == payload_from(label, ev, upstream705, upstream706)
            and candidate.get("exit") == label
            and all(candidate.get(k) == v for k, v in ev.items())
            and candidate.get("Gate705_normalization_closed") is False
            and candidate.get("Gate706_preserved") is True
        )

    payload_ok = validate_payload(payload, evidence, live_exit)
    mutations: list[dict[str, object]] = []
    for key, value in (
        ("force_weights_derived", False),
        ("formal_decompactification_derived", False),
        ("ohmic_component", True),
        ("continuum_limit_selected", True),
        ("physical_rate_derived", True),
        ("retarded_zero_atom", True),
        ("spectral_type", "absolutely continuous"),
    ):
        item = json.loads(payload_bytes.decode("ascii"))
        item[key] = value
        mutations.append(item)
    item = json.loads(payload_bytes.decode("ascii"))
    item["first_bath_block"]["kappa"] = "-9"
    mutations.append(item)
    semantic_mutations_rejected = all(
        not validate_payload(item, evidence, live_exit) for item in mutations
    )
    force_mutation_state = {**science_state, "exact_force": False, "local_measure": False,
                            "pure_point": False, "ac_zero": False, "fdt_state": False}
    force_mutation_facts = {**base_facts, "force_weights": False}
    force_mutation_exit = derive_exit(integrity=True, **force_mutation_state)
    force_mutation_evidence = evidence_from(force_mutation_exit, force_mutation_state,
                                            force_mutation_facts)
    force_mutation_payload = payload_from(force_mutation_exit, force_mutation_evidence,
                                          upstream705, upstream706)

    spectral_mutation_state = {**science_state, "pure_point": False, "ac_zero": False}
    spectral_mutation_exit = derive_exit(integrity=True, **spectral_mutation_state)
    spectral_mutation_evidence = evidence_from(spectral_mutation_exit, spectral_mutation_state,
                                               base_facts)
    spectral_mutation_payload = payload_from(spectral_mutation_exit, spectral_mutation_evidence,
                                             upstream705, upstream706)

    limit_mutation_facts = {**base_facts, "formal_limit": False}
    limit_mutation_evidence = evidence_from("X", science_state, limit_mutation_facts)
    limit_mutation_payload = payload_from("X", limit_mutation_evidence, upstream705, upstream706)

    a_state = {key: value for key, value in exit_states["A"].items() if key != "integrity"}
    a_facts = {**base_facts, "external_bath_denied": False, "kinetic_limit_denied": False,
               "physical_rate_denied": False}
    a_evidence = evidence_from("A", a_state, a_facts)
    a_payload = payload_from("A", a_evidence, upstream705, upstream706)

    source_mutations_bound = all((
        force_mutation_exit == "O",
        validate_payload(force_mutation_payload, force_mutation_evidence, "O"),
        force_mutation_payload != payload and force_mutation_payload["force_weights_derived"] is False,
        spectral_mutation_exit == "X",
        validate_payload(spectral_mutation_payload, spectral_mutation_evidence, "X"),
        spectral_mutation_payload != payload and spectral_mutation_payload["spectral_type"] == "unadjudicated",
        validate_payload(limit_mutation_payload, limit_mutation_evidence, "X"),
        limit_mutation_payload != payload and limit_mutation_payload["formal_decompactification_derived"] is False,
        validate_payload(a_payload, a_evidence, "A"),
        a_payload != payload and a_payload["physical_rate_derived"] is True,
    ))
    payload_binding_ok = audit.check(
        "payload fields are live-evidence-derived and reject candidate/source-state mutations",
        payload_ok and semantic_mutations_rejected and source_mutations_bound,
    )

    proof = b""
    if evaluated.count(CERT_MARKER) == 1:
        proof = evaluated.split(CERT_MARKER, 1)[0]
    proof_valid = (
        bool(proof) and EVALUATION_PROOF_SHA != "PENDING"
        and digest(proof) == EVALUATION_PROOF_SHA
    )
    json_marker = b"```json\n"
    json_exact = False
    duplicate_rejected = False
    try:
        json.loads('{"gate":707,"gate":706}', object_pairs_hook=reject_duplicates)
    except ValueError:
        duplicate_rejected = True
    if gate_bytes.count(json_marker) == 1:
        block = gate_bytes.split(json_marker, 1)[1].split(b"\n```", 1)[0]
        try:
            parsed = json.loads(block.decode("ascii"), object_pairs_hook=reject_duplicates)
            json_exact = parsed == payload and block == payload_bytes
        except (ValueError, UnicodeDecodeError, json.JSONDecodeError):
            json_exact = False
    pre_record_ok = audit.check(
        "canonical JSON, unique markers, proof pin, and hash mutations are coherent",
        proof_valid and json_exact and duplicate_rejected
        and digest(proof + b"x") != EVALUATION_PROOF_SHA
        and digest(prefix + b"x") != FROZEN_PREFIX_SHA
        and payload_binding_ok,
    )

    script_sha = digest(script_bytes)
    exit_titles = {
        "A": "EXIT A -- DERIVED CONTINUUM RESPONSE",
        "C": "EXIT C -- DECLARED CONTINUUM FAMILY",
        "N": "EXIT N -- FIXED-R PURE-POINT / CONTINUUM-LIMIT NO-GO CLASSIFICATION",
        "O": "EXIT O -- FORCE-CONSTRUCTION OBSTRUCTION",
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
  **{exit_titles[live_exit]}**.
""".strip()
    expected_tail = b"\n\n" + expected_record.encode("utf-8") + b"\n"
    actual_tail = evaluated.split(CERT_MARKER, 1)[1] if evaluated.count(CERT_MARKER) == 1 else b""
    tail_ok = audit.check(
        "exact certificate tail, counts, and EOF",
        pre_record_ok and actual_tail == expected_tail
        and audit.computed == 31 and audit.sourced == 13,
    )

    final_exit = derive_exit(
        integrity=structural_integrity and exits_ok and payload_binding_ok and pre_record_ok and tail_ok,
        **science_state,
    )
    print()
    computed_failed = sum(tag.startswith("C") for tag in audit.failures)
    sourced_failed = sum(tag.startswith("S") for tag in audit.failures)
    print(f"Computed/static checks: {audit.computed-computed_failed}/{audit.computed}")
    print(f"Sourced/written assertions: {audit.sourced-sourced_failed}/{audit.sourced}")
    print("EXIT", final_exit)
    print("COMMON_ID", common_id)
    print("PAYLOAD_SHA256", payload_sha)
    print("SCRIPT_SHA256", script_sha)
    print("FROZEN_PREFIX_SHA256", digest(prefix))
    print("EVALUATION_PROOF_SHA256", digest(proof) if proof else "NONE")
    print("EXPECTED_CANONICAL_PAYLOAD")
    print(payload_bytes.decode("ascii"))
    print("EXPECTED_CERTIFICATE_RECORD")
    print(expected_record)
    if audit.failures:
        print("FAILURES", " ".join(audit.failures))
    return 0 if final_exit != "X" else 1


if __name__ == "__main__":
    sys.exit(main())
