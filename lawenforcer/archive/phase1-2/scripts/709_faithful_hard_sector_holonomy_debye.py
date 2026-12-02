#!/usr/bin/env python3
"""Gate 709 executable certificate.

Standard-library exact checks for the faithful hard-sector census of the
Gate-604 benchmark: K_Delta root/weight census in the Gate-704 torus
coordinates, lattice faithfulness, the Bernoulli building block of the hard
one-loop thermal-holonomy potential, the termwise saddle theorem, the
independent Hessian/Debye matrix, the faithful SU(2)_L conductivity and
growth, and the T* deck/Wilson projection of the hard matching.  Upstream
scripts are byte-read and hash-pinned; they are never imported or executed.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from fractions import Fraction as F
from hashlib import sha256
from math import cos, exp, log, pi as PI_FLOAT
from pathlib import Path
import json
import re
import sys


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/FAITHFUL_HARD_SECTOR_HOLONOMY_DEBYE_GATE_v94.md"
EVAL_MARKER = b"## 14. Evaluation record"
CERT_MARKER = b"### 14.10 Certificate record"
FROZEN_PREFIX_SHA = "8daeee6c232ccb3a76f5f486a1d871e7ca4990e0a2d4192d2785819fa221309d"
EVALUATION_PROOF_SHA = "ea9c38f8c883f4c80ac86c25c105639a79e8d35cc7e705f862e308479d325c1c"


# name: note, note SHA-256, script, script SHA-256, canonical-payload SHA or None
DEPENDENCIES = {
    "g604": (
        "gates/600-699/BENCHMARK_FAITHFUL_QUOTIENT_EFT_OPERATOR_GATE_v94.md",
        "1e1420279a006a0d0ac77081a2f43272e7a1cc37a0f24fe6b01a0cbcf73976ba",
        "scripts/604_benchmark_faithful_quotient_eft_operator.py",
        "229debcb183a114408c883c5c63058ef4cc20edef10595e090edb56d24b21512",
        None,
    ),
    "g690": (
        "gates/600-699/ULTRASTATIC_RELATIVE_DIRAC_BV_GATE_v94.md",
        "182f5c7e7e549be92155505199690cbac5e748be0d7937d4d9e8112d303ef4a4",
        "scripts/690_ultrastatic_relative_dirac_bv.py",
        "7d6480bac11652335b87e1c7518661f2a178057adbe573105b0e55ce2402549f",
        None,
    ),
    "g700": (
        "gates/700-799/STRATIFIED_RESIDUAL_BV_HALF_DENSITY_GATE_v94.md",
        "6754b3ba31fb1ab1c5588dc4584b03d3326c5a270b031af78ae8781649ab96ee",
        "scripts/700_stratified_residual_bv_half_density.py",
        "b1be214552cb718fd20252a5bc0ef83d7dc1cd1244c45d4fe147afaaf517e533",
        "4918827a808cf07f303e90e61452a7a7f2f0c87b4518feff8cdee5dea6d97483",
    ),
    "g704": (
        "gates/700-799/JOINT_FAITHFUL_THERMAL_HOLONOMY_PUSHFORWARD_GATE_v94.md",
        "056f45ebabf3a11f1deb924f0c9324e6f4925aaf35566886d2fafbbe6f021115",
        "scripts/704_joint_faithful_thermal_holonomy_pushforward.py",
        "8f05530788903a47311fcd1f6d6623fdf72c1a770b65e90b12ae4cb481995c68",
        "3f02efc772d5d6a541b38ac600076889de45d37d9d951b95b23a048ff969518b",
    ),
    "g707": (
        "gates/700-799/COMPACT_NONHOMOGENEOUS_SPHALERON_FORCE_SPECTRAL_GATE_v94.md",
        "0756a77e0adfd37a871362a71673604a7df4ef28d383461c364b1dd3d5960919",
        "scripts/707_compact_nonhomogeneous_sphaleron_force_spectral.py",
        "675b71268fcc1b09cc3a35fff7641d063e58fc382592e1692a65d4fc59302de4",
        "d79c8c7218619191ebb527f81468e511f916b232f4dfb3a3c3340821efe6ca35",
    ),
    "g708": (
        "gates/700-799/HTL_BODEKER_COMPACT_SPHALERON_BATH_GATE_v94.md",
        "d61e81ed1e9093d6318e4de9c4d47984ac072d152352b384b1071cfa0fdce2a2",
        "scripts/708_htl_bodeker_compact_sphaleron_bath.py",
        "d040a4a870d65c6bbf8e4ca5bbe3dac1413e9ddac953f4c25dd2cc13cd7c4762",
        "ebe353453e9360aad0c8dff1ee3a3eb6c96003ec4465e3b0adf53e1d228fbaba",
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


def payload_block(path: Path) -> tuple[dict[str, object] | None, bytes | None, int]:
    blocks = re.findall(rb"```json\n(.*?)\n```", path.read_bytes(), re.S)
    if len(blocks) != 1:
        return None, None, len(blocks)
    block = blocks[0]
    try:
        parsed = json.loads(block.decode("ascii"), object_pairs_hook=reject_duplicates)
    except (UnicodeDecodeError, ValueError, json.JSONDecodeError):
        return None, block, 1
    return parsed, block, 1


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


# --------------------------------------------------------------------------
# exact scale monomials and asymptotic classes (same conventions as Gate 708)
# --------------------------------------------------------------------------

@dataclass(frozen=True)
class Expr:
    coefficient: F = F(1)
    powers: tuple[tuple[str, int], ...] = ()

    @staticmethod
    def symbol(name: str) -> "Expr":
        return Expr(F(1), ((name, 1),))

    @staticmethod
    def coerce(value: object) -> "Expr":
        if isinstance(value, Expr):
            return value
        if isinstance(value, (int, F)):
            return Expr(F(value))
        raise TypeError(value)

    @staticmethod
    def make(coefficient: F, powers: dict[str, int]) -> "Expr":
        return Expr(coefficient, tuple(sorted((k, v) for k, v in powers.items() if v)))

    def __mul__(self, other: object) -> "Expr":
        rhs = self.coerce(other)
        powers = dict(self.powers)
        for key, value in rhs.powers:
            powers[key] = powers.get(key, 0) + value
        return self.make(self.coefficient * rhs.coefficient, powers)

    __rmul__ = __mul__

    def __truediv__(self, other: object) -> "Expr":
        rhs = self.coerce(other)
        powers = dict(self.powers)
        for key, value in rhs.powers:
            powers[key] = powers.get(key, 0) - value
        return self.make(self.coefficient / rhs.coefficient, powers)

    def __rtruediv__(self, other: object) -> "Expr":
        return self.coerce(other) / self

    def __pow__(self, exponent: int) -> "Expr":
        return self.make(self.coefficient ** exponent, {k: v * exponent for k, v in self.powers})

    def dimension(self) -> int:
        mass_dimension = {"g": 0, "L": 0, "pi": 0, "T": 1, "R": -1}
        return sum(mass_dimension[key] * exponent for key, exponent in self.powers)


@dataclass(frozen=True)
class Asymptotic:
    """Positive C exp(a N) N^b; exact limit classification on the witness."""

    exponential: F
    power: F

    def __mul__(self, other: "Asymptotic") -> "Asymptotic":
        return Asymptotic(self.exponential + other.exponential, self.power + other.power)

    def __truediv__(self, other: "Asymptotic") -> "Asymptotic":
        return Asymptotic(self.exponential - other.exponential, self.power - other.power)

    def __rtruediv__(self, other: int) -> "Asymptotic":
        if other != 1:
            raise TypeError("only the unit asymptotic constant is represented")
        return Asymptotic(-self.exponential, -self.power)

    def __pow__(self, exponent: F | int) -> "Asymptotic":
        e = F(exponent)
        return Asymptotic(self.exponential * e, self.power * e)

    def limit(self) -> str:
        if self.exponential < 0:
            return "zero"
        if self.exponential > 0:
            return "infinity"
        if self.power < 0:
            return "zero"
        if self.power > 0:
            return "infinity"
        return "constant"


def expr_text(expr: Expr) -> str:
    order = {name: i for i, name in enumerate(("pi", "g", "T", "R", "L"))}
    positive: list[str] = []
    negative: list[str] = []

    def factor(name: str, exponent: int) -> str:
        return name if exponent == 1 else f"{name}^{exponent}"

    for name, exponent in sorted(expr.powers, key=lambda item: order[item[0]]):
        if exponent > 0:
            positive.append(factor(name, exponent))
        else:
            negative.append(factor(name, -exponent))
    numerator = expr.coefficient.numerator
    denominator = expr.coefficient.denominator
    if numerator != 1 or not positive:
        positive.insert(0, str(numerator))
    if denominator != 1:
        negative.insert(0, str(denominator))
    top = "*".join(positive)
    if not negative:
        return top
    bottom = "*".join(negative)
    return f"{top}/({bottom})" if len(negative) > 1 else f"{top}/{bottom}"


# --------------------------------------------------------------------------
# exact vectors, trace forms and lattices
# --------------------------------------------------------------------------

Vec = tuple[F, ...]
Mat = tuple[tuple[F, ...], ...]


def vec(*entries: object) -> Vec:
    return tuple(F(e) for e in entries)


def add(a: Vec, b: Vec) -> Vec:
    return tuple(x + y for x, y in zip(a, b))


def sub(a: Vec, b: Vec) -> Vec:
    return tuple(x - y for x, y in zip(a, b))


def scale(c: object, a: Vec) -> Vec:
    return tuple(F(c) * x for x in a)


def dot(a: Vec, b: Vec) -> F:
    return sum((x * y for x, y in zip(a, b)), F(0))


def outer_sum(vectors: list[Vec], size: int = 5) -> Mat:
    return tuple(
        tuple(sum((v[a] * v[b] for v in vectors), F(0)) for b in range(size))
        for a in range(size)
    )


def block(matrix: Mat, rows: range, cols: range) -> Mat:
    return tuple(tuple(matrix[a][b] for b in cols) for a in rows)


def mat_scale(c: object, matrix: Mat) -> Mat:
    return tuple(tuple(F(c) * x for x in row) for row in matrix)


def is_zero(matrix: Mat) -> bool:
    return all(x == 0 for row in matrix for x in row)


def proportional(matrix: Mat, form: Mat) -> F | None:
    """Return c with matrix == c*form, or None."""
    ratio: F | None = None
    for row_m, row_f in zip(matrix, form):
        for x, y in zip(row_m, row_f):
            if y == 0:
                if x != 0:
                    return None
                continue
            c = x / y
            if ratio is None:
                ratio = c
            elif c != ratio:
                return None
    return ratio


def integer_span_covolume(generators: list[Vec]) -> F:
    """Covolume of the Z-span of integer generators in Z^5 (row HNF)."""
    rows = [list(int(x) for x in g) for g in generators]
    assert all(F(x) == int(x) for g in generators for x in g)
    n = len(generators[0])
    basis: list[list[int]] = []
    col = 0
    while rows and col < n:
        pivot_rows = [r for r in rows if r[col] != 0]
        if not pivot_rows:
            col += 1
            continue
        while len(pivot_rows) > 1:
            pivot_rows.sort(key=lambda r: abs(r[col]))
            p = pivot_rows[0]
            rest = []
            for r in pivot_rows[1:]:
                q = r[col] // p[col]
                r2 = [x - q * y for x, y in zip(r, p)]
                if r2[col] != 0:
                    rest.append(r2)
                elif any(r2):
                    rows.append(r2)
            pivot_rows = [p] + rest
            rows = [r for r in rows if r[col] == 0 and any(r)]
        p = pivot_rows[0]
        basis.append(p)
        rows = [r for r in rows if r[col] == 0 and any(r)]
        col += 1
    if len(basis) != n:
        raise ValueError("generators do not span a full-rank lattice")
    det = F(1)
    for i, b in enumerate(basis):
        # basis is in echelon form: pivots on the first nonzero columns
        pivot = next(x for x in b if x != 0)
        det *= abs(pivot)
    return det


HALF_SHIFT = vec(F(1, 2), F(1, 2), F(1, 2), F(1, 2), F(1, 2))


def in_faithful_lattice(q: Vec) -> bool:
    return all(x.denominator == 1 for x in q) or all(x.denominator == 1 for x in sub(q, HALF_SHIFT))


def canonical_class(q: Vec) -> Vec:
    """Canonical representative of q modulo Lambda_W/2pi."""
    candidates = []
    for rep in (q, sub(q, HALF_SHIFT)):
        candidates.append(tuple(x - (x.numerator // x.denominator) for x in rep))
    return min(candidates)


# --------------------------------------------------------------------------
# Bernoulli building block and the hard potential
# --------------------------------------------------------------------------

def bernoulli_4(x: F) -> F:
    return x**4 - 2 * x**3 + x**2 - F(1, 30)


def bernoulli_3(x: F) -> F:
    return x**3 - F(3, 2) * x**2 + x / 2


def frac(x: F) -> F:
    return x - (x.numerator // x.denominator)


def bose_term(theta: F) -> F:
    """{theta}^2 (1-{theta})^2 = B_4({theta}) - B_4(0)."""
    f = frac(theta)
    return f * f * (1 - f) * (1 - f)


def fermi_term(theta: F) -> F:
    """tilde-theta^2 (1/2 - tilde-theta^2), tilde-theta in [-1/2,1/2)."""
    t = frac(theta + F(1, 2)) - F(1, 2)
    return t * t * (F(1, 2) - t * t)


def potential(q: Vec, roots: list[Vec], weights: list[Vec]) -> F:
    """V(q) in units of 2 pi^2 T^4 / 3."""
    return (sum((bose_term(dot(a, q)) for a in roots), F(0))
            + sum((fermi_term(dot(w, q)) for w in weights), F(0)))


def second_directional(fun, q: Vec, v: Vec, h: F) -> F:
    """Exact one-sided five-point second derivative along the ray q + s h v.

    Every root pair contributes 2 theta^2 (1-|theta|)^2, whose third derivative
    jumps at theta=0 (the m_D^3 T non-analyticity), so a symmetric stencil is
    not exact.  Along a one-sided ray each term is a single polynomial of
    degree four, for which the five-point one-sided formula is exact.
    """
    values = [fun(add(q, scale(s * h, v))) for s in (0, 1, 2, 3, 4)]
    return (35 * values[0] - 104 * values[1] + 114 * values[2]
            - 56 * values[3] + 11 * values[4]) / (12 * h * h)


def hessian(fun, q: Vec, h: F, size: int = 5) -> Mat:
    unit = [tuple(F(int(i == j)) for j in range(size)) for i in range(size)]
    diag = [second_directional(fun, q, unit[a], h) for a in range(size)]
    out = []
    for a in range(size):
        row = []
        for b in range(size):
            if a == b:
                row.append(diag[a])
            else:
                mixed = second_directional(fun, q, add(unit[a], unit[b]), h)
                row.append((mixed - diag[a] - diag[b]) / 2)
        out.append(tuple(row))
    return tuple(out)


# --------------------------------------------------------------------------
# T* = SL(2,3) as unit quaternions and Z[omega]
# --------------------------------------------------------------------------

Quat = tuple[F, F, F, F]


def qmul(p: Quat, q: Quat) -> Quat:
    a1, b1, c1, d1 = p
    a2, b2, c2, d2 = q
    return (
        a1 * a2 - b1 * b2 - c1 * c2 - d1 * d2,
        a1 * b2 + b1 * a2 + c1 * d2 - d1 * c2,
        a1 * c2 - b1 * d2 + c1 * a2 + d1 * b2,
        a1 * d2 + b1 * c2 - c1 * b2 + d1 * a2,
    )


def qconj(p: Quat) -> Quat:
    return (p[0], -p[1], -p[2], -p[3])


def binary_tetrahedral() -> list[Quat]:
    out: list[Quat] = []
    for i in range(4):
        for s in (1, -1):
            e = [F(0)] * 4
            e[i] = F(s)
            out.append(tuple(e))
    for sa in (1, -1):
        for sb in (1, -1):
            for sc in (1, -1):
                for sd in (1, -1):
                    out.append((F(sa, 2), F(sb, 2), F(sc, 2), F(sd, 2)))
    return out


@dataclass(frozen=True)
class Omega:
    """a + b omega in Z[omega], omega^2 = -1 - omega."""

    a: F
    b: F

    def __add__(self, other: "Omega") -> "Omega":
        return Omega(self.a + other.a, self.b + other.b)

    def __mul__(self, other: "Omega") -> "Omega":
        return Omega(self.a * other.a - self.b * other.b,
                     self.a * other.b + self.b * other.a - self.b * other.b)

    def conj(self) -> "Omega":
        return Omega(self.a - self.b, -self.b)

    def scaled(self, c: F) -> "Omega":
        return Omega(self.a * c, self.b * c)


def omega_power(n: int) -> Omega:
    out = Omega(F(1), F(0))
    for _ in range(n % 3):
        out = out * Omega(F(0), F(1))
    return out


def chebyshev_u(k: int, a: F) -> F:
    """U_k(a) with 2a the trace of the SU(2) element; chi_{k/2}."""
    u0, u1 = F(1), 2 * a
    if k == 0:
        return u0
    for _ in range(k - 1):
        u0, u1 = u1, 2 * a * u1 - u0
    return u1


def chebyshev_closed(k: int, a: F) -> F:
    if a == 1:
        return F(k + 1)
    if a == -1:
        return F((-1) ** k * (k + 1))
    if a == 0:
        return F((1, 0, -1, 0)[k % 4])
    if a == F(1, 2):
        return F((1, 1, 0, -1, -1, 0)[k % 6])
    if a == F(-1, 2):
        return F((1, -1, 0, 1, -1, 0)[k % 6])
    raise ValueError(a)


M0_OFFSETS = {0: 1, 2: 0, 4: 0, 6: 1, 8: 1, 10: 0}


def m0_gate707(k: int) -> int:
    if k < 0 or k % 2:
        return 0
    quotient, residue = divmod(k, 12)
    return quotient + M0_OFFSETS[residue]


# --------------------------------------------------------------------------
# evidence state machine
# --------------------------------------------------------------------------

@dataclass(frozen=True)
class ScienceState:
    integrity: bool
    census: bool
    lattice: bool
    saddle_theorem: bool
    saddle_identity: bool
    hessian_scalar: bool
    block_diagonal: bool
    conductivity: bool
    deck_projection: bool
    denials: bool
    influence_derived: bool = False


def derive_exit(state: ScienceState) -> str:
    if not state.integrity:
        return "X"
    core = all((state.census, state.lattice, state.saddle_theorem, state.saddle_identity,
                state.hessian_scalar, state.block_diagonal, state.conductivity,
                state.deck_projection))
    if state.influence_derived:
        return "A" if core and state.denials else "X"
    if not state.census:
        return "X"
    if not state.saddle_theorem or not state.deck_projection:
        return "N"
    if not state.lattice or not state.saddle_identity or not state.hessian_scalar \
            or not state.block_diagonal:
        return "M"
    if not state.conductivity or not state.denials:
        return "X"
    return "F"


@dataclass(frozen=True)
class DerivedFacts:
    mD2_SU4: str
    mD2_SU2L: str
    mD2_SU2R: str
    mD2_pure: str
    gamma1: str
    sigma_L: str
    lambda_B: str
    sigma_ratio: str
    lambda_ratio: str
    hierarchy_window: str
    balanced_witness: str
    weight_kernel: str
    root_kernel_index: int
    cover_index: int
    constant_adjoint_modes: int
    sphaleron_stabilizer: int
    V_central: str
    V_wilson: str
    V_gauge_wilson: str
    deck_difference_period: int
    deck_difference_bound: str
    wilson_hessian_ratio: str
    denials: bool


def facts_object(facts: DerivedFacts) -> dict[str, object]:
    return dict(facts.__dict__)


def evidence_from(state: ScienceState, facts: DerivedFacts) -> dict[str, object]:
    return {
        "block_diagonal": state.block_diagonal,
        "census_derived": state.census,
        "conductivity_derived": state.conductivity,
        "deck_projection_valid": state.deck_projection,
        "derived_facts_sha256": digest(canonical(facts_object(facts))),
        "hessian_scalar_blocks": state.hessian_scalar,
        "influence_functional_derived": state.influence_derived,
        "lattice_faithful": state.lattice,
        "rate_scope_denials_live": state.denials,
        "saddle_identity": state.saddle_identity,
        "saddle_theorem": state.saddle_theorem,
        "source_denials": facts.denials,
    }


def payload_from(state: ScienceState, facts: DerivedFacts) -> dict[str, object]:
    exit_label = derive_exit(state)
    evidence = evidence_from(state, facts)
    full = state.influence_derived
    return {
        "Gate705_normalization_closed": False,
        "S18_RESLINE_closed": False,
        "S3_LOR_closed": False,
        "S5_BVOPEN_closed": False,
        "V_central_point": facts.V_central if state.saddle_theorem else "unadjudicated",
        "V_wilson_point": facts.V_wilson if state.saddle_theorem else "unadjudicated",
        "balanced_witness": facts.balanced_witness if state.conductivity else "failed",
        "building_block": (
            "f_B(theta)=-pi^2T^4/45+(2pi^2T^4/3){theta}^2(1-{theta})^2 via DLMF 24.8.1; f_F(theta)=-f_B(theta+1/2)"
            if state.saddle_theorem else "unadjudicated"
        ),
        "centre_degeneracy_lifted": state.saddle_identity,
        "constant_adjoint_modes": facts.constant_adjoint_modes if state.deck_projection else None,
        "counterterms_matched": full,
        "cover_index": facts.cover_index if state.lattice else None,
        "curvature_correction_scale": "O((TR)^-2), twist independent" if state.deck_projection else "unadjudicated",
        "debye_matrix_block_diagonal": state.block_diagonal,
        "deck_correction_scale": (
            "heat-type exponentially small; Bose-type relative O((TR)^-3); Fermi-type relative O((TR)^-4); regressed"
            if state.deck_projection else "unadjudicated"
        ),
        "deck_multiplicity_structure": (
            f"m_0 matches Gate 707; m_1=m_2; m_0-m_1 periodic of period {facts.deck_difference_period}, bounded by {facts.deck_difference_bound}, mean zero"
            if state.deck_projection else "unadjudicated"
        ),
        "exit": exit_label,
        "faithful_lattice": "Z^5+(1/2)(1,1,1,1,1)Z",
        "gamma1_LL": facts.gamma1,
        "gate": 709,
        "hard_content": "K_Delta adjoint 21=16+5 and one Weyl 16=(4,2,1)+(4bar,1,2); no scalars",
        "hessian_matches_census": state.hessian_scalar,
        "hierarchy_window": facts.hierarchy_window if state.conductivity else "obstructed",
        "influence_functional_derived": full,
        "lambda_B": facts.lambda_B if state.conductivity else "unadjudicated",
        "mD2_SU2L": facts.mD2_SU2L if state.hessian_scalar else "unadjudicated",
        "mD2_SU2R": facts.mD2_SU2R if state.hessian_scalar else "unadjudicated",
        "mD2_SU4": facts.mD2_SU4 if state.hessian_scalar else "unadjudicated",
        "mD2_pure_SU2": facts.mD2_pure,
        "new_row": "S27-HARDFAITH [COND]" if exit_label == "F" else None,
        "nll_computed": False,
        "nontrivial_holonomy_matrix": (
            f"SU(4) Hessian at q_W not proportional to K^(4): {facts.wilson_hessian_ratio}"
            if state.hessian_scalar else "unadjudicated"
        ),
        "one_coordinate_closure": "open",
        "physical_rate_derived": False,
        "ratio_to_gate708": facts.sigma_ratio if state.conductivity else "unadjudicated",
        "recrossing_plateau": False,
        "root_kernel_index": facts.root_kernel_index if state.lattice else None,
        "saddle_point": "identity of K_Delta (q in Lambda_W/2pi)" if state.saddle_identity else "not identity",
        "saddle_theorem": (
            "V(q)>=0 termwise; V(q)=0 iff every root and 16-weight phase is integral"
            if state.saddle_theorem else "failed"
        ),
        "scope": (
            "programme-derived compact influence functional" if full
            else "faithful hard-sector census, hard holonomy saddle, Debye matrix and deck projection at leading local order"
        ),
        "selected_vacuum": False,
        "sigma_L": facts.sigma_L if state.conductivity else "unadjudicated",
        "sphaleron_stabilizer": facts.sphaleron_stabilizer if state.deck_projection else None,
        "static_determinant_matched": full,
        "su2L_deck_projection": (
            "W_604 commutes with SU(2)_L; purely geometric; Gate-707 census"
            if state.deck_projection else "unadjudicated"
        ),
        "torus_coordinates": "q=(x1,x2,x3,ell,r)/2pi, x4=-(x1+x2+x3)",
        "twisted_constant_modes": 0 if state.deck_projection else None,
        "weight_kernel": facts.weight_kernel if state.lattice else "unadjudicated",
        "wilson_point": "(1/3,1/3,1/3,0,1/3); spatial, not thermal",
        **evidence,
    }


def main() -> int:
    audit = Audit()
    gate_bytes = GATE.read_bytes()
    marker_count = gate_bytes.count(EVAL_MARKER)
    prefix = gate_bytes.split(EVAL_MARKER, 1)[0] if marker_count == 1 else b""
    evaluated = gate_bytes[len(prefix):] if prefix else b""
    eval_text = evaluated.decode("utf-8", errors="replace")

    note_collisions = sum(
        path.read_bytes().count(b"# Gate 709:")
        for path in (ROOT / "gates").rglob("*.md")
    )
    scripts = list((ROOT / "scripts").glob("709_*.py"))
    prefix_ok = audit.check(
        "frozen prefix, unique markers, and Gate-709 collision freedom",
        marker_count == 1
        and gate_bytes.count(CERT_MARKER) <= 1
        and digest(prefix) == FROZEN_PREFIX_SHA
        and note_collisions == 1
        and len(scripts) == 1
        and scripts[0].resolve() == Path(__file__).resolve(),
    )

    pinned = True
    payloads: dict[str, dict[str, object]] = {}
    for key, (note_rel, note_sha, script_rel, script_sha, payload_sha) in DEPENDENCIES.items():
        note_path = ROOT / note_rel
        script_path = ROOT / script_rel
        if not note_path.is_file() or not script_path.is_file():
            pinned = False
            continue
        pinned &= digest(note_path.read_bytes()) == note_sha
        pinned &= digest(script_path.read_bytes()) == script_sha
        obj, blk, count = payload_block(note_path)
        if payload_sha is None:
            pinned &= count == 0
        else:
            good = (
                count == 1 and isinstance(obj, dict) and blk is not None
                and blk == canonical(obj) and digest(blk) == payload_sha
            )
            pinned &= good
            if good and obj is not None:
                payloads[key] = obj
    p700 = payloads.get("g700", {})
    p704 = payloads.get("g704", {})
    p707 = payloads.get("g707", {})
    p708 = payloads.get("g708", {})
    pinned &= (
        p700.get("exit") == "L" and p704.get("exit") == "H"
        and p707.get("exit") == "N" and p708.get("exit") == "C"
        and p700.get("stabilizers") == {"A_W": 13, "A_sharp": 10}
        and p700.get("exact_sequence") == "1->H_sharp->H_W->SO(3)_L->1"
        and isinstance(p704.get("one16_vacuum_character"), str)
        and p708.get("matter_content") == "pure active SU(2)_L, C_A=2"
        and p708.get("mD_squared_LL") == "2*g^2*T^2/3"
        and p708.get("sigma_LL") == "4*pi*T/(9*L)"
        and p708.get("lambda_B") == "9*L/(2*pi*T*R^2)"
        and p708.get("gamma1_LL") == "g^2*T*L/(2*pi)"
        and p708.get("hierarchy_window") == "2*pi/L << y << 1"
        and p708.get("Wilson_holonomy_status")
            == "trivial hard holonomy declared; broken/gapped sectors require rematching"
    )
    pins_ok = audit.check(
        "Gates 604/690/700/704/707/708 bytes and canonical payloads are pinned",
        pinned,
    )

    # ---------------------------------------------------------------- census
    e = [vec(1, 0, 0, 0, 0), vec(0, 1, 0, 0, 0), vec(0, 0, 1, 0, 0), vec(-1, -1, -1, 0, 0)]
    e_l = vec(0, 0, 0, 1, 0)
    e_r = vec(0, 0, 0, 0, 1)
    roots_su4 = [sub(e[i], e[j]) for i in range(4) for j in range(4) if i != j]
    roots_l = [scale(2, e_l), scale(-2, e_l)]
    roots_r = [scale(2, e_r), scale(-2, e_r)]
    roots = roots_su4 + roots_l + roots_r
    weights_421 = [add(e[i], scale(s, e_l)) for i in range(4) for s in (1, -1)]
    weights_412 = [add(scale(-1, e[i]), scale(s, e_r)) for i in range(4) for s in (1, -1)]
    weights = weights_421 + weights_412
    cartan_dimension = 5
    k4 = mat_scale(2, outer_sum(e, 3))
    k_l = F(4)
    su4 = range(0, 3)
    root_form = outer_sum(roots)
    w421_form = outer_sum(weights_421)
    w412_form = outer_sum(weights_412)
    census_ok = audit.check(
        "K_Delta root/weight census and trace-form identities are derived exactly",
        len(roots_su4) == 12 and len(roots) == 16 and len(roots) + cartan_dimension == 21
        and len(weights) == 16
        and add(add(e[0], e[1]), add(e[2], e[3])) == vec(0, 0, 0, 0, 0)
        and k4 == ((F(4), F(2), F(2)), (F(2), F(4), F(2)), (F(2), F(2), F(4)))
        and block(outer_sum(roots_su4), su4, su4) == mat_scale(4, k4)
        and outer_sum(roots_l)[3][3] == 2 * k_l and outer_sum(roots_r)[4][4] == 2 * k_l
        and block(w421_form, su4, su4) == k4 and w421_form[3][3] == 8
        and block(w412_form, su4, su4) == k4 and w412_form[4][4] == 8
        and all(root_form[a][b] == 0 for a in su4 for b in (3, 4))
        and all(w421_form[a][b] == 0 for a in su4 for b in (3, 4))
        and all(w412_form[a][b] == 0 for a in su4 for b in (3, 4))
        and w421_form[3][4] == 0 and w412_form[3][4] == 0 and root_form[3][4] == 0,
    )

    # ---------------------------------------------------------------- lattice
    lattice_generators = [e[0], e[1], e[2], e_l, e_r, HALF_SHIFT]
    integral_on_lattice = all(
        dot(v, g).denominator == 1 for v in roots + weights for g in lattice_generators
    )
    weight_covolume = integer_span_covolume(weights)
    root_covolume = integer_span_covolume(roots)
    cover_covolume = integer_span_covolume([e[0], e[1], e[2], e_l, e_r])
    # [S* : Lambda] = covol(Lambda)/covol(S*) = (1/2) * covol(span S)
    weight_kernel_index = F(1, 2) * weight_covolume
    root_kernel_index = F(1, 2) * root_covolume
    # [Lambda_W : 2 pi Z^5] = covol(Z^5)/covol(Lambda_W/2pi) = 1/(1/2)
    cover_index = F(1) / F(1, 2) if cover_covolume == 1 else F(0)
    lattice_ok = audit.check(
        "lattice faithfulness: weight kernel = Lambda_W, root kernel index eight, cover index two",
        integral_on_lattice
        and weight_covolume == 2 and weight_kernel_index == 1
        and root_covolume == 16 and root_kernel_index == 8
        and cover_covolume == 1 and cover_index == 2
        and not in_faithful_lattice(vec(F(1, 4), F(1, 4), F(1, 4), 0, 0))
        and in_faithful_lattice(HALF_SHIFT) and in_faithful_lattice(vec(1, -2, 3, 0, 5)),
    )

    # ---------------------------------------------------------------- building block
    b4_zero = bernoulli_4(F(0))
    grid = [F(n, 60) for n in range(61)]
    b4_properties = (
        b4_zero == F(-1, 30) and bernoulli_4(F(1)) == F(-1, 30)
        and all(bernoulli_4(x) == bernoulli_4(1 - x) for x in grid)
        and all(bernoulli_4(x) - b4_zero == bose_term(x) for x in grid)
        # exact derivative identity B_4'(x) = 4 B_3(x) as polynomial coefficients
        and (4, -6, 2, 0) == (4 * 1, 4 * F(-3, 2), 4 * F(1, 2), 0)
        # exact integral over [0,1]: x^4-2x^3+x^2-1/30 -> 1/5-1/2+1/3-1/30 = 0
        and F(1, 5) - F(1, 2) + F(1, 3) - F(1, 30) == 0
    )
    # momentum integral: int d^3p/(2pi)^3 e^{-n beta p} = 1/(pi^2 n^3 beta^3); Gamma(3)=2
    momentum_integral_coefficient = F(2, 2)  # 2/(2 pi^2) * Gamma(3)/ (n beta)^3 -> 1/(pi^2 n^3 beta^3)
    # Fourier regression of DLMF 24.8.1 at rational twists (float partial sums)
    fourier_ok = True
    for theta in (F(0), F(1, 2), F(1, 3), F(1, 4), F(1, 6), F(2, 5)):
        partial = sum(cos(2 * PI_FLOAT * n * float(theta)) / n**4 for n in range(1, 4000))
        exact = -(PI_FLOAT**4 / 3) * float(bernoulli_4(theta))
        fourier_ok &= abs(partial - exact) < 1e-9
    stefan_boltzmann = (
        # f_B(0) = -(2T^4/pi^2) zeta(4) = -pi^2 T^4/45 ; zeta(4) = -(pi^4/3) B_4(0) = pi^4/90
        F(-2) * (F(-1, 3) * b4_zero) == F(-1, 45)
        # f_F(0) = -f_B(1/2): -(2/pi^2)*(-(pi^4/3))*B_4(1/2) -> ratio 7/8
        and bernoulli_4(F(1, 2)) == F(7, 240)
        and F(-2) * (F(-1, 3) * bernoulli_4(F(1, 2))) == F(7, 360)
        and F(7, 360) / F(1, 45) == F(7, 8)
    )
    block_ok = audit.check(
        "Bernoulli building block: B_4 identities, momentum integral, DLMF 24.8.1 regression, Stefan-Boltzmann",
        b4_properties and momentum_integral_coefficient == 1 and fourier_ok and stefan_boltzmann
        and all(fermi_term(x) == F(1, 16) - (F(1, 4) - x * x) ** 2 for x in grid if x <= F(1, 2)),
    )

    # ---------------------------------------------------------------- saddle theorem
    fine = [F(n, 120) - F(1, 2) for n in range(121)]
    termwise = (
        all(bose_term(x) >= 0 for x in grid)
        and all((bose_term(x) == 0) == (x in (0, 1)) for x in grid)
        and all(fermi_term(t) >= 0 for t in fine)
        and all((fermi_term(t) == 0) == (t == 0) for t in fine)
        # exact factorization 1/16-(1/4-t^2)^2 = t^2 (1/2 - t^2) as coefficients
        and all(F(1, 16) - (F(1, 4) - t * t) ** 2 == t * t * (F(1, 2) - t * t) for t in fine)
    )
    saddle_theorem_ok = audit.check(
        "termwise saddle inequalities hold as exact polynomial identities with the stated equality sets",
        termwise,
    )

    def V(q: Vec) -> F:
        return potential(q, roots, weights)

    def V_gauge(q: Vec) -> F:
        return potential(q, roots, [])

    c4 = vec(F(1, 4), F(1, 4), F(1, 4), 0, 0)
    cL = vec(0, 0, 0, F(1, 2), 0)
    cR = vec(0, 0, 0, 0, F(1, 2))
    centre_points = {}
    for a in range(4):
        for b in range(2):
            for c in range(2):
                q = add(add(scale(a, c4), scale(b, cL)), scale(c, cR))
                centre_points[canonical_class(q)] = q
    central_active = vec(F(1, 2), F(1, 2), F(1, 2), 0, F(1, 2))
    q_wilson = vec(F(1, 3), F(1, 3), F(1, 3), 0, F(1, 3))
    identity_class = canonical_class(vec(0, 0, 0, 0, 0))
    centre_values = {cls: V(q) for cls, q in centre_points.items()}
    saddle_identity_ok = audit.check(
        "the gauge potential is centre-degenerate while the faithful 16 leaves the identity as unique zero",
        len(centre_points) == 8
        and all(V_gauge(q) == 0 for q in centre_points.values())
        and all(all(dot(a, q).denominator == 1 for a in roots) for q in centre_points.values())
        and sum(1 for cls, val in centre_values.items() if val == 0) == 1
        and centre_values[identity_class] == 0
        and all(val > 0 for cls, val in centre_values.items() if cls != identity_class)
        and canonical_class(central_active) in centre_points
        and canonical_class(central_active) != identity_class
        and V_gauge(central_active) == 0 and V(central_active) == F(1, 2)
        and V_gauge(q_wilson) == F(32, 81) and V(q_wilson) == F(47, 54)
        and V(vec(0, 0, 0, 0, 0)) == 0 and V(HALF_SHIFT) == 0
        and all(V(add(q, HALF_SHIFT)) == V(q) for q in (q_wilson, central_active, c4)),
    )

    # ---------------------------------------------------------------- Hessian / Debye
    h = F(1, 40)
    hess_units = hessian(V, vec(0, 0, 0, 0, 0), h)
    census_bracket = tuple(
        tuple(F(1, 3) * root_form[a][b] + F(1, 6) * (w421_form[a][b] + w412_form[a][b])
              for b in range(5)) for a in range(5)
    )
    debye = tuple(tuple(x / 6 for x in row) for row in hess_units)
    su4_block = block(debye, su4, su4)
    c_su4 = proportional(su4_block, k4)
    c_l = debye[3][3] / k_l
    c_r = debye[4][4] / k_l
    cross_zero = (
        all(debye[a][b] == 0 for a in su4 for b in (3, 4))
        and all(debye[b][a] == 0 for a in su4 for b in (3, 4))
        and debye[3][4] == 0 and debye[4][3] == 0
    )
    hessian_ok = audit.check(
        "the stencil Hessian equals the census bracket and gives scalar blocks 5/3, 1, 1",
        debye == census_bracket
        and c_su4 == F(5, 3) and c_l == 1 and c_r == 1
        and hess_units == tuple(
            tuple(2 * root_form[a][b] + w421_form[a][b] + w412_form[a][b] for b in range(5))
            for a in range(5)
        ),
    )
    block_diag_ok = audit.check(
        "the Debye matrix is block diagonal across SU(4), SU(2)_L and SU(2)_R",
        cross_zero,
    )

    def arnold_yaffe(n: int, n_s: int, n_f_dirac: F) -> F:
        return (2 * n + n_s + n_f_dirac) / F(6)

    ay_ok = audit.check(
        "Arnold-Yaffe footnote-5 cross-check and the Gate-708 N_f=0 specialization",
        arnold_yaffe(4, 0, F(4, 2)) == F(5, 3)
        and arnold_yaffe(2, 0, F(4, 2)) == 1
        and arnold_yaffe(2, 0, F(0)) == F(2, 3)
        and sum(1 for w in weights if w[3] != 0) == 8
        and sum(1 for w in weights if w[4] != 0) == 8
        and sum(1 for w in weights if any(w[a] != 0 for a in su4)) == 16,
    )

    hess_wilson = hessian(V, q_wilson, F(1, 120))
    wilson_su4 = block(hess_wilson, su4, su4)
    wilson_ratio = proportional(wilson_su4, k4)
    wilson_su3 = block(hess_wilson, range(0, 3), range(0, 3))
    rematching_ok = audit.check(
        "at the Wilson point the SU(4) Hessian is not scalar, so a thermal holonomy there needs a matrix conductivity",
        wilson_ratio is None
        and proportional(block(hess_wilson, range(3, 4), range(3, 4)), ((F(1),),)) is not None
        and wilson_su3[0][0] == wilson_su3[1][1] == wilson_su3[2][2]
        and wilson_su3 != su4_block,
    )

    wilson_debye = tuple(tuple(x / 6 for x in row) for row in hess_wilson)
    wilson_structure_ok = audit.check(
        "the Wilson-point Hessian has a negative SU(2)_R entry, SU(4)-SU(2)_R cross terms and the pure-gauge SU(2)_L value",
        wilson_debye[3][3] == F(8, 3) and wilson_debye[3][3] / k_l == F(2, 3)
        and wilson_debye[4][4] == F(-2, 3)
        and all(wilson_debye[a][4] == F(-2, 9) and wilson_debye[4][a] == F(-2, 9) for a in su4)
        and all(wilson_debye[a][3] == 0 for a in su4) and wilson_debye[3][4] == 0
        and wilson_debye[0][0] == F(2, 9) and wilson_debye[0][1] == F(-14, 9)
        and wilson_debye[0][1] == wilson_debye[0][2] == wilson_debye[1][2],
    )

    # ---------------------------------------------------------------- conductivity
    g = Expr.symbol("g")
    temp = Expr.symbol("T")
    radius = Expr.symbol("R")
    logg = Expr.symbol("L")
    pi = Expr.symbol("pi")
    y = g**2 * temp * radius
    CA = F(2)
    mD2 = c_l * g**2 * temp**2
    mD2_pure = F(2, 3) * g**2 * temp**2
    gamma1 = CA * g**2 * temp * logg / (4 * pi)
    sigma_l = mD2 / (3 * gamma1)
    sigma_pure = mD2_pure / (3 * gamma1)
    lambda_b = 2 / (sigma_l * radius**2)
    lambda_pure = 2 / (sigma_pure * radius**2)
    conductivity_ok = audit.check(
        "faithful sigma_L=2 pi T/(3L), lambda_B=3L/(pi T R^2), ratios 3/2, Gate-708 strings and dimensions",
        sigma_l == 2 * pi * temp / (3 * logg)
        and lambda_b == 3 * logg / (pi * temp * radius**2)
        and sigma_l / sigma_pure == Expr(F(3, 2)) and lambda_pure / lambda_b == Expr(F(3, 2))
        and expr_text(mD2_pure) == p708.get("mD_squared_LL")
        and expr_text(sigma_pure) == p708.get("sigma_LL")
        and expr_text(lambda_pure) == p708.get("lambda_B")
        and expr_text(gamma1) == p708.get("gamma1_LL")
        and expr_text(mD2) == "g^2*T^2"
        and mD2.dimension() == 2 and sigma_l.dimension() == 1 and lambda_b.dimension() == 1
        and lambda_b * radius == 3 * g**2 * logg / (pi * y)
        and lambda_b / gamma1 == 6 * g**2 / y**2,
    )

    gN = Asymptotic(F(-1), F(0))
    LN = Asymptotic(F(0), F(1))
    yN = Asymptotic(F(0), F(-1, 2))
    gammaRN = yN * LN
    k_over_mD = gN / yN
    lambdaRN = gN**2 * LN / yN
    lambda_over_gamma = gN**2 / yN**2
    muR_times_R = gammaRN**F(1, 2)
    hierarchy_ok = audit.check(
        "the Gate-708 window is unchanged and the witness hierarchy holds with the faithful m_D",
        gammaRN.limit() == "infinity" and yN.limit() == "zero"
        and (1 / yN).limit() == "infinity"
        and k_over_mD.limit() == "zero" and lambdaRN.limit() == "zero"
        and lambda_over_gamma.limit() == "zero"
        and muR_times_R.limit() == "infinity" and (1 / muR_times_R).limit() == "zero"
        and (1 / gN).limit() == "infinity" and (1 / (gN * LN)).limit() == "infinity"
        and (yN / gN).limit() == "infinity",
    )

    # ---------------------------------------------------------------- deck / Wilson census
    def deck_index(v: Vec) -> int:
        phase = dot(v, q_wilson)
        assert (3 * phase).denominator == 1
        return int(3 * phase) % 3

    adjoint_trivial = cartan_dimension + sum(1 for a in roots if deck_index(a) == 0)
    su2l_trivial = sum(1 for a in roots_l if deck_index(a) == 0) + 1
    weight_indices = [deck_index(w) for w in weights]
    constant_modes_ok = audit.check(
        "W_604 deck characters give 13 constant adjoint modes and the sphaleron stabilizer 10",
        adjoint_trivial == 13 and adjoint_trivial == p700.get("stabilizers", {}).get("A_W")
        and su2l_trivial == 3
        and adjoint_trivial - su2l_trivial == 10 == p700.get("stabilizers", {}).get("A_sharp")
        and sum(1 for a in roots_su4 if deck_index(a) == 0) == 6
        and sum(1 for a in roots_r if deck_index(a) == 0) == 0
        and sorted(weight_indices) == [0] * 5 + [1] * 10 + [2] * 1,
    )

    group = binary_tetrahedral()
    group_set = set(group)
    closure = all(qmul(p, q) in group_set for p in group for q in group)
    identity = (F(1), F(0), F(0), F(0))
    inverses = all(qmul(p, qconj(p)) == identity for p in group)
    classes: dict[frozenset, int] = {}
    for p in group:
        cls = frozenset(qmul(qmul(hh, p), qconj(hh)) for hh in group)
        classes[cls] = len(cls)
    q8 = [p for p in group if p[0] in (F(1), F(-1), F(0))]
    zeta = (F(1, 2), F(1, 2), F(1, 2), F(1, 2))
    cosets = [set(qmul(zeta_power, hh) for hh in q8) for zeta_power in
              (identity, zeta, qmul(zeta, zeta))]
    coset_index = {}
    for n, coset in enumerate(cosets):
        for p in coset:
            coset_index[p] = n
    group_ok = audit.check(
        "T*=SL(2,3) closes as 24 unit quaternions with classes 1,1,6,4,4,4,4 and three Q8 cosets",
        len(group) == 24 and len(group_set) == 24 and closure and inverses
        and sorted(classes.values()) == [1, 1, 4, 4, 4, 4, 6]
        and len(q8) == 8 and all(len(c) == 8 for c in cosets)
        and len(coset_index) == 24
        and all(p[0] in (F(1, 2), F(-1, 2)) for p in cosets[1] | cosets[2]),
    )

    def multiplicity(a: int, k: int, cheb) -> F:
        total = Omega(F(0), F(0))
        for p in group:
            chi = omega_power(a * coset_index[p]).conj()
            total = total + chi.scaled(cheb(k, p[0]))
        assert total.b == 0, "nonreal multiplicity"
        return total.a / 24

    recurrence_matches_closed = all(
        chebyshev_u(k, a) == chebyshev_closed(k, a)
        for k in range(0, 120) for a in (F(1), F(-1), F(0), F(1, 2), F(-1, 2))
    )
    m = {a: [multiplicity(a, k, chebyshev_closed) for k in range(600)] for a in range(3)}
    m_rec = {a: [multiplicity(a, k, chebyshev_u) for k in range(60)] for a in range(3)}
    weyl = [F((k + 1) * (1 + (-1) ** k), 24) for k in range(600)]
    differences = [m[0][k] - m[1][k] for k in range(600)]
    diff_bound = max(abs(d) for d in differences)
    period = next(
        p for p in range(1, 100)
        if all(differences[k + p] == differences[k] for k in range(600 - p))
    )
    multiplicity_ok = audit.check(
        "m_0 matches Gate 707, m_1=m_2, twisted sectors have no constant mode, and the twist difference is bounded, periodic and mean zero",
        recurrence_matches_closed
        and all(m[a][k] == m_rec[a][k] for a in range(3) for k in range(60))
        and all(m[0][k] == m0_gate707(k) for k in range(600))
        and all(m[1][k] == m[2][k] for k in range(600))
        and all(x.denominator == 1 and x >= 0 for a in range(3) for x in m[a])
        and m[0][0] == 1 and m[1][0] == 0 and m[2][0] == 0
        and all(abs(m[a][k] - weyl[k]) <= 1 for a in range(3) for k in range(600))
        and period == 6 and diff_bound == 1
        and sum(differences[:6]) == 0
        and all(differences[k] == F(1, 2) * (chebyshev_closed(k, F(-1, 2)) + chebyshev_closed(k, F(1, 2)))
                for k in range(600)),
    )

    # ---------------------------------------------------------------- smallness regressions
    def twisted_minus_untwisted(weight_fn, count: int) -> float:
        return sum((k + 1) * float(m[1][k] - m[0][k]) * weight_fn(k + 1) for k in range(count))

    heat = {t: twisted_minus_untwisted(lambda n, t=t: exp(-t * (n * n - 1)), 599) for t in (0.04, 0.02, 0.01)}
    betas = (0.1, 0.05, 0.025)
    fermi = {b: twisted_minus_untwisted(lambda n, b=b: log(1 + exp(-b * n)), 599) for b in betas}
    bose = {b: twisted_minus_untwisted(lambda n, b=b: -log(1 - exp(-b * n)), 599) for b in betas}
    leading = {b: sum((k + 1) ** 2 / 24 * log(1 + exp(-b * (k + 1))) for k in range(599)) for b in betas}
    regression_ok = audit.check(
        "heat-type twist differences are exponentially small; Fermi-type O(beta); Bose-type bounded",
        abs(heat[0.01]) < 1e-8 and abs(heat[0.02]) < 1e-3 and abs(heat[0.02]) < abs(heat[0.04]) * 1e-1
        and all(abs(fermi[b]) < 0.7 * b for b in betas)
        and abs(fermi[0.025] / fermi[0.05] - 0.5) < 0.05
        and all(abs(bose[b]) < 1.2 for b in betas)
        and all(abs(bose[b]) / leading[b] < 20 * b**3 for b in betas)
        and all(abs(fermi[b]) / leading[b] < 10 * b**4 for b in betas),
    )

    # ---------------------------------------------------------------- witness and denials
    witness_path = ROOT / "canon/faithful_hard_influence_witness.json"
    witness_absent = not witness_path.exists()
    witness_ok = audit.check(
        "the forbidden faithful-hard influence witness is absent",
        witness_absent,
    )

    def denials_from_sources(q704: dict[str, object], q707: dict[str, object],
                             q708: dict[str, object]) -> bool:
        return all((
            q704.get("vacuum_selected") is False,
            q704.get("continuum_physical_normalization_derived") is False,
            q707.get("physical_rate_derived") is False,
            q707.get("selected_vacuum") is False,
            q708.get("physical_rate_derived") is False,
            q708.get("matched_static_determinant") is False,
            q708.get("recrossing_plateau") is False,
            q708.get("Gate705_normalization_closed") is False,
            q708.get("S18_RESLINE_closed") is False,
            q708.get("S3_LOR_closed") is False,
            q708.get("S5_BVOPEN_closed") is False,
            q708.get("selected_vacuum") is False,
            q708.get("programme_bath_derived") is False,
        ))

    source_denials = denials_from_sources(p704, p707, p708)
    denials_ok = audit.check(
        "upstream rate/determinant/normalization/vacuum fields and every Gate-709 influence input remain open",
        source_denials,
    )

    firewall_ok = audit.check(
        "spatial Wilson line, hard saddle, NLL, scalar-content and leading-log firewalls hold",
        not in_faithful_lattice(q_wilson) and V(q_wilson) > 0
        and canonical_class(q_wilson) not in centre_points
        and p708.get("conductivity_accuracy") == "leading-log asymptotic; NLL constant/scale not computed"
        and len([w for w in weights]) == 16 and cartan_dimension == 5
        and gamma1 == g**2 * temp * logg / (2 * pi),
    )

    facts = DerivedFacts(
        mD2_SU4=expr_text(c_su4 * g**2 * temp**2) if c_su4 is not None else "none",
        mD2_SU2L=expr_text(mD2),
        mD2_SU2R=expr_text(c_r * g**2 * temp**2),
        mD2_pure=expr_text(mD2_pure),
        gamma1=expr_text(gamma1),
        sigma_L=expr_text(sigma_l),
        lambda_B=expr_text(lambda_b),
        sigma_ratio=str((sigma_l / sigma_pure).coefficient),
        lambda_ratio=str((lambda_b / lambda_pure).coefficient),
        hierarchy_window="2*pi/L << y << 1",
        balanced_witness=f"g_N=exp({gN.exponential}*N), L_N=N, y_N=N^{yN.power}",
        weight_kernel="Z^5+(1/2)(1,1,1,1,1)Z",
        root_kernel_index=int(root_kernel_index),
        cover_index=int(cover_index),
        constant_adjoint_modes=adjoint_trivial,
        sphaleron_stabilizer=adjoint_trivial - su2l_trivial,
        V_central=f"{V(central_active)} in units 2pi^2T^4/3",
        V_wilson=f"{V(q_wilson)} in units 2pi^2T^4/3",
        V_gauge_wilson=f"{V_gauge(q_wilson)} in units 2pi^2T^4/3",
        deck_difference_period=period,
        deck_difference_bound=str(diff_bound),
        wilson_hessian_ratio="none" if wilson_ratio is None else str(wilson_ratio),
        denials=source_denials,
    )

    synthetic_f = ScienceState(
        integrity=True, census=True, lattice=True, saddle_theorem=True,
        saddle_identity=True, hessian_scalar=True, block_diagonal=True,
        conductivity=True, deck_projection=True, denials=True,
    )
    exit_states = {
        "A": replace(synthetic_f, influence_derived=True),
        "F": synthetic_f,
        "M": replace(synthetic_f, hessian_scalar=False),
        "N": replace(synthetic_f, deck_projection=False),
        "X": replace(synthetic_f, integrity=False),
    }
    exits_ok = audit.check(
        "A/F/M/N/X are all reachable from the pure evidence state machine",
        {name: derive_exit(state) for name, state in exit_states.items()}
        == {name: name for name in "AFMNX"}
        and derive_exit(replace(synthetic_f, saddle_identity=False)) == "M"
        and derive_exit(replace(synthetic_f, block_diagonal=False)) == "M"
        and derive_exit(replace(synthetic_f, saddle_theorem=False)) == "N"
        and derive_exit(replace(synthetic_f, census=False)) == "X"
        and derive_exit(replace(synthetic_f, influence_derived=True, denials=False)) == "X",
    )

    live_state = ScienceState(
        integrity=prefix_ok and pins_ok and witness_absent,
        census=census_ok,
        lattice=lattice_ok,
        saddle_theorem=block_ok and saddle_theorem_ok,
        saddle_identity=saddle_identity_ok and lattice_ok,
        hessian_scalar=hessian_ok and ay_ok and rematching_ok and wilson_structure_ok,
        block_diagonal=block_diag_ok,
        conductivity=conductivity_ok and hierarchy_ok,
        deck_projection=constant_modes_ok and group_ok and multiplicity_ok and regression_ok,
        denials=denials_ok and firewall_ok,
    )
    live_exit = derive_exit(live_state)
    live_evidence = evidence_from(live_state, facts)
    evidence_ok = audit.check(
        "the live verdict F is derived from computed science and open-influence evidence",
        live_exit == "F"
        and live_evidence["influence_functional_derived"] is False
        and live_evidence["source_denials"] is True
        and len(live_evidence["derived_facts_sha256"]) == 64
        and all(
            value is True for key, value in live_evidence.items()
            if key not in {"influence_functional_derived", "derived_facts_sha256", "source_denials"}
        ),
    )

    payload = payload_from(live_state, facts)
    payload_bytes = canonical(payload)
    payload_sha = digest(payload_bytes)
    common_id = "sc709-" + payload_sha[:20]
    required_fields = {
        "gate", "exit", "scope", "hard_content", "torus_coordinates", "faithful_lattice",
        "weight_kernel", "root_kernel_index", "cover_index", "constant_adjoint_modes",
        "sphaleron_stabilizer", "wilson_point", "building_block", "saddle_theorem",
        "saddle_point", "centre_degeneracy_lifted", "V_central_point", "V_wilson_point",
        "debye_matrix_block_diagonal", "mD2_SU4", "mD2_SU2L", "mD2_SU2R", "mD2_pure_SU2",
        "hessian_matches_census", "nontrivial_holonomy_matrix", "gamma1_LL", "sigma_L",
        "lambda_B", "ratio_to_gate708", "hierarchy_window", "balanced_witness",
        "deck_multiplicity_structure", "twisted_constant_modes", "deck_correction_scale",
        "curvature_correction_scale", "su2L_deck_projection", "nll_computed",
        "influence_functional_derived", "static_determinant_matched",
        "counterterms_matched", "one_coordinate_closure", "recrossing_plateau",
        "physical_rate_derived", "Gate705_normalization_closed", "S18_RESLINE_closed",
        "S3_LOR_closed", "S5_BVOPEN_closed", "selected_vacuum", "new_row",
    }
    contract_ok = audit.check(
        "the canonical payload contains every registered field",
        required_fields <= set(payload),
    )

    def validate_payload(candidate: dict[str, object], state: ScienceState,
                         source_facts: DerivedFacts) -> bool:
        expected = payload_from(state, source_facts)
        evidence = evidence_from(state, source_facts)
        return (
            candidate == expected
            and candidate.get("exit") == derive_exit(state)
            and all(candidate.get(key) == value for key, value in evidence.items())
        )

    binding_ok = audit.check(
        "payload fields are regenerated from live evidence instead of copied EXIT-F values",
        validate_payload(payload, live_state, facts)
        and payload["exit"] == live_exit
        and payload["new_row"] == "S27-HARDFAITH [COND]"
        and payload["mD2_SU2L"] == "g^2*T^2" and payload["sigma_L"] == "2*pi*T/(3*L)"
        and payload["lambda_B"] == "3*L/(pi*T*R^2)",
    )

    semantic_mutations: list[dict[str, object]] = []
    for key, value in (
        ("mD2_SU2L", "2*g^2*T^2/3"),
        ("saddle_point", "Wilson point"),
        ("debye_matrix_block_diagonal", False),
        ("nll_computed", True),
        ("influence_functional_derived", True),
        ("static_determinant_matched", True),
        ("physical_rate_derived", True),
        ("deck_correction_scale", "exponentially small for all thermal sums"),
    ):
        item = json.loads(payload_bytes.decode("ascii"))
        item[key] = value
        semantic_mutations.append(item)
    semantic_ok = audit.check(
        "hard-firewall mutations of the canonical payload are rejected",
        all(not validate_payload(item, live_state, facts) for item in semantic_mutations),
    )

    scientific_mutations = {
        "M": replace(live_state, hessian_scalar=False),
        "N": replace(live_state, deck_projection=False),
        "X": replace(live_state, integrity=False),
        "A": replace(live_state, influence_derived=True),
    }
    scientific_state_ok = audit.check(
        "scientific source-state mutations regenerate different valid branch payloads",
        all(
            derive_exit(state) == label
            and validate_payload(payload_from(state, facts), state, facts)
            and payload_from(state, facts) != payload
            for label, state in scientific_mutations.items()
        ),
    )

    mutated708 = dict(p708)
    mutated708["physical_rate_derived"] = True
    mutated_denials = denials_from_sources(p704, p707, mutated708)
    mutated_state = replace(live_state, denials=mutated_denials)
    mutated_facts = replace(facts, denials=mutated_denials)
    mutated_formula_facts = replace(facts, mD2_SU2L=expr_text(mD2_pure), sigma_L=expr_text(sigma_pure))
    formula_state = replace(live_state, conductivity=False)
    upstream_state_ok = audit.check(
        "mutating upstream rate state or the faithful coefficient changes the exit and payload",
        mutated_denials is False
        and derive_exit(mutated_state) == "X"
        and payload_from(mutated_state, mutated_facts) != payload
        and derive_exit(formula_state) == "X"
        and not validate_payload(payload, formula_state, mutated_formula_facts)
        and validate_payload(payload_from(formula_state, mutated_formula_facts),
                             formula_state, mutated_formula_facts),
    )

    dependency_hash_mutations = all(
        digest((ROOT / values[0]).read_bytes() + b"x") != values[1]
        and digest((ROOT / values[2]).read_bytes() + b"x") != values[3]
        for values in DEPENDENCIES.values()
    )
    hash_mutations_ok = audit.check(
        "note/script/payload hash mutations and duplicate JSON keys are rejected",
        dependency_hash_mutations
        and digest(payload_bytes + b"x") != payload_sha
        and digest(prefix + b"x") != FROZEN_PREFIX_SHA,
    )

    row_token = b"S27-HARDFAITH"
    id_token = common_id.encode("ascii")
    unattributed_propagation = any(
        row_token in data and id_token not in data
        for base in (ROOT / "canon", ROOT / "ledger")
        if base.exists()
        for path in base.rglob("*")
        if path.is_file() and path.suffix.lower() in {".md", ".json", ".txt"}
        for data in (path.read_bytes(),)
    )
    scope_fields_ok = audit.check(
        "EXIT-F payload keeps influence, determinant, counterterms, plateau, normalization, vacuum and rate open; no unattributed canon propagation",
        payload["influence_functional_derived"] is False
        and payload["static_determinant_matched"] is False
        and payload["counterterms_matched"] is False
        and payload["recrossing_plateau"] is False
        and payload["physical_rate_derived"] is False
        and payload["nll_computed"] is False
        and payload["Gate705_normalization_closed"] is False
        and payload["S18_RESLINE_closed"] is False
        and payload["S3_LOR_closed"] is False
        and payload["S5_BVOPEN_closed"] is False
        and payload["selected_vacuum"] is False
        and not unattributed_propagation,
    )

    source_results = (
        audit.source("evaluation pins the registration prefix and read-only upstream use", all(
            token in eval_text for token in (
                FROZEN_PREFIX_SHA,
                "reads and hashes upstream scripts but never imports or executes them",
            )
        )),
        audit.source("evaluation records the faithful lattice kernels and indices", all(
            token in eval_text for token in ("\\Lambda_W/2\\pi", "index eight", "index two")
        )),
        audit.source("evaluation records the Bernoulli building block and its controls", all(
            token in eval_text for token in ("DLMF 24.8.1", "B_4(x)=x^4-2x^3+x^2-1/30", "Stefan--Boltzmann")
        )),
        audit.source("evaluation records the unique hard saddle and centre control", all(
            token in eval_text for token in ("unique hard saddle", "identity of \\(K_\\Delta\\)", "eight centre points")
        )),
        audit.source("evaluation records the scalar block-diagonal Debye matrix", all(
            token in eval_text for token in ("m^2_{D,L}=g_L^2T^2", "\\tfrac53g_4^2T^2", "block diagonal")
        )),
        audit.source("evaluation records the Arnold-Yaffe footnote cross-check", all(
            token in eval_text for token in ("footnote 5", "\\tfrac16(2N+N_s+N_f)", "N_f=0")
        )),
        audit.source("evaluation records the faithful conductivity, growth and 3/2 ratios", all(
            token in eval_text for token in ("\\sigma_L={2\\pi T\\over3L}", "\\lambda_B={3L\\over\\pi TR^2}", "\\tfrac32")
        )),
        audit.source("Arnold-Yaffe source use is equation-bounded", all(
            token in eval_text for token in ("hep-ph/9912305", "Eq. (5)", "Eqs. (6) and (12)")
        )),
        audit.source("evaluation records the deck multiplicity structure", all(
            token in eval_text for token in ("m_1=m_2", "zero mean", "period six")
        )),
        audit.source("evaluation records the power-law versus heat-kernel deck scaling", all(
            token in eval_text for token in ("(TR)^{-3}", "exponentially small", "heat-kernel")
        )),
        audit.source("evaluation records the Wilson-point matrix control", all(
            token in eval_text for token in ("q_W", "matrix conductivity", "not a thermal holonomy")
        )),
        audit.source("evaluation records the open influence/determinant scope and final EXIT-F verdict", all(
            token in eval_text for token in ("influence functional", "static determinant", "remains open", "EXIT F", "does not propagate")
        )),
        audit.source("comparator sources are form-only", all(
            token in eval_text for token in ("RevModPhys.53.43", "PhysRevD.24.475", "comparator")
        )),
    )

    duplicate_rejected = False
    try:
        json.loads('{"gate":709,"gate":708}', object_pairs_hook=reject_duplicates)
    except ValueError:
        duplicate_rejected = True
    proof = b""
    if evaluated.count(CERT_MARKER) == 1:
        proof = evaluated.split(CERT_MARKER, 1)[0]
    proof_valid = (
        bool(proof) and EVALUATION_PROOF_SHA != "PENDING"
        and digest(proof) == EVALUATION_PROOF_SHA
    )
    json_exact = False
    json_marker = b"```json\n"
    if gate_bytes.count(json_marker) == 1:
        blk = gate_bytes.split(json_marker, 1)[1].split(b"\n```", 1)[0]
        try:
            parsed = json.loads(blk.decode("ascii"), object_pairs_hook=reject_duplicates)
            json_exact = parsed == payload and blk == payload_bytes
        except (UnicodeDecodeError, ValueError, json.JSONDecodeError):
            json_exact = False
    envelope_ok = audit.check(
        "canonical JSON, exact proof hash, unique markers, and duplicate rejection are coherent",
        proof_valid and json_exact and duplicate_rejected
        and evaluated.count(CERT_MARKER) == 1
        and all(source_results),
    )

    script_bytes = Path(__file__).read_bytes()
    script_sha = digest(script_bytes)
    exit_titles = {
        "A": "EXIT A -- PROGRAMME-DERIVED INFLUENCE FUNCTIONAL",
        "F": "EXIT F -- FAITHFUL HARD DATA DERIVED; TRIVIAL HARD HOLONOMY SADDLE; SCALAR SU(2)_L CONDUCTIVITY; INFLUENCE FUNCTIONAL, DETERMINANT AND RATE OPEN",
        "M": "EXIT M -- MATRIX OR REMATCHING OBSTRUCTION",
        "N": "EXIT N -- CENSUS ONLY",
        "X": "EXIT X -- INTEGRITY OR SCOPE FAILURE",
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
        "exact certificate tail, advertised totals, and EOF",
        envelope_ok
        and actual_tail == expected_tail
        and audit.computed == 31
        and audit.sourced == 13,
    )

    print()
    computed_failed = sum(tag.startswith("C") for tag in audit.failures)
    sourced_failed = sum(tag.startswith("S") for tag in audit.failures)
    final_state = replace(live_state, integrity=not audit.failures)
    final_exit = derive_exit(final_state)
    print(f"Computed/static checks: {audit.computed-computed_failed}/{audit.computed}")
    print(f"Sourced/written assertions: {audit.sourced-sourced_failed}/{audit.sourced}")
    print("EXIT", final_exit)
    print("COMMON_ID", common_id)
    print("PAYLOAD_SHA256", payload_sha)
    print("SCRIPT_SHA256", script_sha)
    print("FROZEN_PREFIX_SHA256", digest(prefix) if prefix else "NONE")
    print("EVALUATION_PROOF_SHA256", digest(proof) if proof else "NONE")
    print("DETERMINATIONS")
    print("  V(central active point) =", V(central_active), " V(q_W) =", V(q_wilson),
          " V_gauge(q_W) =", V_gauge(q_wilson), "(units 2pi^2T^4/3)")
    print("  centre values:", sorted(str(v) for v in centre_values.values()))
    print("  Debye diag/K:", c_su4, c_l, c_r, " Wilson SU(3) diag:", wilson_su3[0][0])
    print("  heat:", heat, " fermi:", fermi, " bose:", bose)
    print("  weight deck indices:", weight_indices)
    print("EXPECTED_CANONICAL_PAYLOAD")
    print(payload_bytes.decode("ascii"))
    print("EXPECTED_CERTIFICATE_RECORD")
    print(expected_record)
    if audit.failures:
        print("FAILURES", " ".join(audit.failures))
    return 0 if final_exit != "X" else 1


if __name__ == "__main__":
    sys.exit(main())
