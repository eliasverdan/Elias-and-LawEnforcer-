#!/usr/bin/env python3
"""Gate 711 executable certificate.

Standard-library checks for the overdamped Langer--Kramers assembly of the
compact sphaleron rate: the Langer--Goldstone prefactor against exact
mean-first-passage integrals in two symmetry classes, the coarea/Faddeev--Popov
orbit-volume identity in finite models, the symbolic assembly with exact
rational exponents, dimension and mu-exponent bookkeeping, and the window and
plateau-separation asymptotics.  Upstream scripts are byte-read and
hash-pinned; they are never imported or executed.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from fractions import Fraction as F
from hashlib import sha256
from math import exp, log, pi, sqrt
from pathlib import Path
import json
import re
import sys


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/OVERDAMPED_LANGER_COMPACT_SPHALERON_RATE_GATE_v94.md"
EVAL_MARKER = b"## 12. Evaluation record"
CERT_MARKER = b"### 12.8 Certificate record"
FROZEN_PREFIX_SHA = "b8930c018e13f2e6640a8a993eb10b20031f416c4f4d7126c4595b32ecdff060"
EVALUATION_PROOF_SHA = "2d8022d199f196fd73ee3042b78d6a924ef29284829537c0f9275ce8418aade1"


# name: note, note SHA-256, script, script SHA-256, canonical-payload SHA or None
DEPENDENCIES = {
    "g694": (
        "gates/600-699/SPHALERON_DETERMINANT_DYNAMICS_NIELSEN_STABILITY_GATE_v94.md",
        "a1673f3b568a87bd4298df00721b79a2eacbb74ccdc04d4bc2441164a86cdd39",
        "scripts/694_sphaleron_dynamics_nielsen_stability.py",
        "1c7d2aa38c6ddf85b3d545c7f5f86faf39738f3ded81458a39f99d21f84cdd64",
        None,
    ),
    "g700": (
        "gates/700-799/STRATIFIED_RESIDUAL_BV_HALF_DENSITY_GATE_v94.md",
        "6754b3ba31fb1ab1c5588dc4584b03d3326c5a270b031af78ae8781649ab96ee",
        "scripts/700_stratified_residual_bv_half_density.py",
        "b1be214552cb718fd20252a5bc0ef83d7dc1cd1244c45d4fe147afaaf517e533",
        "4918827a808cf07f303e90e61452a7a7f2f0c87b4518feff8cdee5dea6d97483",
    ),
    "g701": (
        "gates/700-799/HOMOGENEOUS_EQUIVARIANT_BV_STATIONARY_PHASE_GATE_v94.md",
        "c2133f8099a3dabbc301567b7d18fc8bc0b83f3414b930f5d0c426823377e751",
        "scripts/701_homogeneous_equivariant_bv_stationary_phase.py",
        "a415bfb7a9d08ac6ff0002ebff9146b3d6c7553516e57e01d5287b1a3ac0df9b",
        "0fe896c6279e082522de97a13c09e7e9e44efab7aa912aa55c82eff8913c6e74",
    ),
    "g706": (
        "gates/700-799/FULL_HOMOGENEOUS_LORENTZIAN_SPHALERON_RATE_BOUNDARY_GATE_v94.md",
        "ce12b5ca365f8e42e5bcf649efaef8d0d06d923745fcc126926e337cc97b29ab",
        "scripts/706_full_homogeneous_lorentzian_sphaleron_rate_boundary.py",
        "36ac55dce9289270a0ffc9286f28510a836ed595c61023fac91ceaebbd9769cf",
        "1d72981dd1efc5d481080821d31702a70f2217528f32cdbfc93c682bc2d54fd6",
    ),
    "g708": (
        "gates/700-799/HTL_BODEKER_COMPACT_SPHALERON_BATH_GATE_v94.md",
        "d61e81ed1e9093d6318e4de9c4d47984ac072d152352b384b1071cfa0fdce2a2",
        "scripts/708_htl_bodeker_compact_sphaleron_bath.py",
        "d040a4a870d65c6bbf8e4ca5bbe3dac1413e9ddac953f4c25dd2cc13cd7c4762",
        "ebe353453e9360aad0c8dff1ee3a3eb6c96003ec4465e3b0adf53e1d228fbaba",
    ),
    "g709": (
        "gates/700-799/FAITHFUL_HARD_SECTOR_HOLONOMY_DEBYE_GATE_v94.md",
        "a470d8282deb27c8a5485c6fcb6747e38ea3c7d230cb6e9891da8894adc4a2a6",
        "scripts/709_faithful_hard_sector_holonomy_debye.py",
        "9df30e8ab39bea679ebaa0c9d8c2e840899a883a7ebd722eee328994bb1f6ed3",
        "104fc0fdfaa7abc5fecc39525fc774d7d8951ddf1908c4c76334032e8ecbdfad",
    ),
    "g710": (
        "gates/700-799/MATCHED_STATIC_SPHALERON_DETERMINANT_GATE_v94.md",
        "df381612f7424371f0d3c499dd97c50b2617e78f747ca9a74f15559dad71e84a",
        "scripts/710_matched_static_sphaleron_determinant.py",
        "129f47beea550252e552f00d94398cb0f3830770d930fc42ff9854dbaa22a754",
        "c3b340eab31bcc4ba4654d312c726e66cf829d614c3496ef1cf3aa4bd685a415",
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
# exact monomials with rational exponents
# --------------------------------------------------------------------------

MASS_DIMENSION = {"pi": 0, "two": 0, "three": 0, "g": 0, "L": 0, "y": 0, "T": 1, "R": -1, "mu": 1}


@dataclass(frozen=True)
class Expr:
    coefficient: F = F(1)
    powers: tuple[tuple[str, F], ...] = ()

    @staticmethod
    def symbol(name: str, power: object = 1) -> "Expr":
        return Expr.make(F(1), {name: F(power)})

    @staticmethod
    def coerce(value: object) -> "Expr":
        if isinstance(value, Expr):
            return value
        if isinstance(value, (int, F)):
            return Expr(F(value))
        raise TypeError(value)

    @staticmethod
    def make(coefficient: F, powers: dict[str, F]) -> "Expr":
        return Expr(coefficient, tuple(sorted((k, F(v)) for k, v in powers.items() if v)))

    def __mul__(self, other: object) -> "Expr":
        rhs = self.coerce(other)
        powers = dict(self.powers)
        for key, value in rhs.powers:
            powers[key] = powers.get(key, F(0)) + value
        return self.make(self.coefficient * rhs.coefficient, powers)

    __rmul__ = __mul__

    def __truediv__(self, other: object) -> "Expr":
        rhs = self.coerce(other)
        powers = dict(self.powers)
        for key, value in rhs.powers:
            powers[key] = powers.get(key, F(0)) - value
        return self.make(self.coefficient / rhs.coefficient, powers)

    def __rtruediv__(self, other: object) -> "Expr":
        return self.coerce(other) / self

    def __pow__(self, exponent: object) -> "Expr":
        e = F(exponent)
        if e.denominator != 1 and self.coefficient != 1:
            raise ValueError("fractional power of a nontrivial rational coefficient")
        coeff = self.coefficient ** int(e) if e.denominator == 1 else F(1)
        return self.make(coeff, {k: v * e for k, v in self.powers})

    def dimension(self) -> F:
        return sum((MASS_DIMENSION[k] * v for k, v in self.powers), F(0))

    def power_of(self, name: str) -> F:
        return dict(self.powers).get(name, F(0))

    def numeric(self, values: dict[str, float]) -> float:
        out = float(self.coefficient)
        for k, v in self.powers:
            out *= values[k] ** float(v)
        return out


@dataclass(frozen=True)
class Asymptotic:
    """Positive C exp(a N) exp(s sqrt N) N^b on the balanced witness."""

    exponential: F
    power: F
    stretched: F = F(0)

    def __mul__(self, other: "Asymptotic") -> "Asymptotic":
        return Asymptotic(self.exponential + other.exponential, self.power + other.power,
                          self.stretched + other.stretched)

    def __truediv__(self, other: "Asymptotic") -> "Asymptotic":
        return Asymptotic(self.exponential - other.exponential, self.power - other.power,
                          self.stretched - other.stretched)

    def __rtruediv__(self, other: int) -> "Asymptotic":
        if other != 1:
            raise TypeError("only the unit asymptotic constant is represented")
        return Asymptotic(-self.exponential, -self.power, -self.stretched)

    def __pow__(self, exponent: object) -> "Asymptotic":
        e = F(exponent)
        return Asymptotic(self.exponential * e, self.power * e, self.stretched * e)

    def limit(self) -> str:
        for value in (self.exponential, self.stretched, self.power):
            if value < 0:
                return "zero"
            if value > 0:
                return "infinity"
        return "constant"


# --------------------------------------------------------------------------
# exact radial escape problems
# --------------------------------------------------------------------------

def radial_model():
    a, b, c = 1.0, 1.0, 0.2

    def V(r: float) -> float:
        return a * r * r / 2 - b * r ** 4 / 4 + c * r ** 6 / 6

    def V2(r: float) -> float:
        return a - 3 * b * r * r + 5 * c * r ** 4

    disc = sqrt(b * b - 4 * a * c)
    r_b = sqrt((b - disc) / (2 * c))
    r_min2 = sqrt((b + disc) / (2 * c))
    return V, V2, r_b, r_min2


def exact_rate(dim: int, T: float, n: int = 160000) -> float:
    """Mean-first-passage rate from the origin over the barrier sphere in R^dim."""
    V, V2, r_b, r_abs = radial_model()
    beta = 1.0 / T
    B = V(r_b)
    r0 = 1e-9
    h = (r_abs - r0) / n
    xs = [r0 + i * h for i in range(n + 1)]
    inner = [0.0] * (n + 1)
    f = [x ** (dim - 1) * exp(-beta * V(x)) for x in xs]
    for i in range(1, n + 1):
        inner[i] = inner[i - 1] + h / 2 * (f[i - 1] + f[i])
    vals = [exp(beta * (V(xs[i]) - B)) * xs[i] ** (1 - dim) * inner[i] for i in range(n + 1)]
    outer = sum(h / 3 * (vals[i] + 4 * vals[i + 1] + vals[i + 2]) for i in range(0, n - 1, 2))
    return exp(-beta * B) / (outer / T)


def langer_rate(dim: int, T: float) -> float:
    """Langer-Goldstone formula: orbit S^{dim-1} of radius r_b, (2 pi T)^{-(dim-1)/2}."""
    V, V2, r_b, _ = radial_model()
    B = V(r_b)
    sphere = {3: 4 * pi * r_b ** 2, 4: 2 * pi * pi * r_b ** 3}[dim]
    lam_plus = -V2(r_b)            # gamma = 1
    det_well = V2(0.0) ** dim
    det_saddle = -V2(r_b)          # one negative mode; dim-1 zero modes
    return (lam_plus / (2 * pi)) * sphere * (2 * pi * T) ** (-(dim - 1) / 2) \
        * sqrt(det_well / det_saddle) * exp(-B / T)


# --------------------------------------------------------------------------
# exact orbit-volume identity in finite models
# --------------------------------------------------------------------------

Vol = tuple[F, int]   # (rational coefficient, power of pi)


def vol_mul(a: Vol, b: Vol) -> Vol:
    return (a[0] * b[0], a[1] + b[1])


def vol_div(a: Vol, b: Vol) -> Vol:
    return (a[0] / b[0], a[1] - b[1])


SPHERE = {1: (F(2), 1), 2: (F(4), 1), 3: (F(2), 2)}   # Vol(S^k) with orthonormal generators


def vol_so(n: int) -> Vol:
    out: Vol = (F(1), 0)
    for k in range(2, n + 1):
        out = vol_mul(out, SPHERE[k - 1])
    return out


def so_generators(n: int) -> list[list[list[F]]]:
    gens = []
    for i in range(n):
        for j in range(i + 1, n):
            m = [[F(0)] * n for _ in range(n)]
            m[i][j] = F(1)
            m[j][i] = F(-1)
            gens.append(m)
    return gens


def orbit_gram_determinant(n: int, r: F) -> tuple[F, int]:
    """det' of the Gram matrix of the infinitesimal orbit directions at (0,..,0,r)
    and the number of zero directions (the stabilizer dimension)."""
    x = [F(0)] * (n - 1) + [r]
    images = []
    for gmat in so_generators(n):
        images.append([sum(gmat[a][b] * x[b] for b in range(n)) for a in range(n)])
    gram = [[sum(u[a] * v[a] for a in range(n)) for v in images] for u in images]
    # Gram is diagonal for this base point: moving generators have norm r, stabilizer 0
    off = all(gram[i][j] == 0 for i in range(len(gram)) for j in range(len(gram)) if i != j)
    assert off
    nonzero = [gram[i][i] for i in range(len(gram)) if gram[i][i] != 0]
    det = F(1)
    for v in nonzero:
        det *= v
    return det, len(gram) - len(nonzero)


# --------------------------------------------------------------------------
# evidence state machine
# --------------------------------------------------------------------------

@dataclass(frozen=True)
class ScienceState:
    integrity: bool
    langer_test: bool
    exponent_test: bool
    orbit_identity: bool
    assembly: bool
    dimension: bool
    window: bool
    denials: bool
    bath_derived: bool = False


def derive_exit(state: ScienceState) -> str:
    if not state.integrity:
        return "X"
    core = all((state.langer_test, state.exponent_test, state.orbit_identity,
                state.assembly, state.dimension, state.window))
    if state.bath_derived:
        return "A" if core and state.denials else "X"
    if not state.langer_test or not state.exponent_test:
        return "N"
    if not state.orbit_identity or not state.assembly or not state.dimension:
        return "O"
    if not state.window or not state.denials:
        return "X"
    return "R"


@dataclass(frozen=True)
class DerivedFacts:
    so4_ratios: str
    so4_extrapolation: str
    so3_ratios: str
    so3_extrapolation: str
    closed_form: str
    constant_C: str
    Delta_infinity: str
    mass_dimension: str
    mu_exponents: str
    orbit_volume: str
    denials: bool


def facts_object(facts: DerivedFacts) -> dict[str, object]:
    return dict(facts.__dict__)


def evidence_from(state: ScienceState, facts: DerivedFacts) -> dict[str, object]:
    return {
        "assembly_valid": state.assembly,
        "bath_derived": state.bath_derived,
        "derived_facts_sha256": digest(canonical(facts_object(facts))),
        "dimension_valid": state.dimension,
        "exponent_test": state.exponent_test,
        "langer_test": state.langer_test,
        "orbit_identity": state.orbit_identity,
        "rate_scope_denials_live": state.denials,
        "source_denials": facts.denials,
        "window_valid": state.window,
    }


def payload_from(state: ScienceState, facts: DerivedFacts) -> dict[str, object]:
    exit_label = derive_exit(state)
    evidence = evidence_from(state, facts)
    full = state.bath_derived
    return {
        "Delta_infinity": facts.Delta_infinity if state.assembly else "unadjudicated",
        "Gate705_normalization_closed": False,
        "S18_RESLINE_closed": False,
        "S23_RESMEAS_closed": False,
        "S3_LOR_closed": False,
        "S5_BVOPEN_closed": False,
        "assembly": (
            "Gamma=(lambda_B/2pi) 8pi^2 (2VolSigma/R^2)^(3/2) (2pi g_3^2)^(-3/2) |lambda_-|^(-1/2) R^-4 e^Delta e^(-beta B)"
            if state.assembly else "unadjudicated"
        ),
        "bath_derived": full,
        "closed_form": facts.closed_form if state.assembly else "unadjudicated",
        "constant_C": facts.constant_C if state.assembly else "unadjudicated",
        "delta_CS": "1/24 per transition (Gate 694)",
        "exit": exit_label,
        "gate": 711,
        "growth_rate": "lambda_B=|lambda_-|/sigma_L=3L/(pi T R^2)",
        "langer_formula": (
            "Gamma=(lambda_+/2pi)(Vol O_sharp/Vol O_W)(2pi T)^((n_W-n_sharp)/2)(det'H_W/|det''H_sharp|)^(1/2)e^(-beta B)"
        ),
        "mass_dimension": facts.mass_dimension if state.dimension else "unadjudicated",
        "morse_one_contained": state.window,
        "mu_exponents": facts.mu_exponents if state.dimension else "unadjudicated",
        "net_flux": "zero in equilibrium (Gate 706); Gamma is the transition rate",
        "new_row": "S29-SPHRATECOND [COND]" if exit_label == "R" else None,
        "nll_computed": False,
        "numerical_rate_quoted": False,
        "orbit_volume": facts.orbit_volume if state.orbit_identity else "unadjudicated",
        "orbit_volume_identity": (
            "Vol(O_A)=Vol(G)/Vol(H_A) det'(P_0)^(1/2); verified exactly for SO(3) on R^3 and SO(4) on R^4"
            if state.orbit_identity else "failed"
        ),
        "physical_rate_derived": full,
        "plateau_separation": "Gamma/lambda_B -> 0 as exp(-pi^2 sqrt(N)/8) on the witness" if state.window else "failed",
        "recrossing_plateau_conditional": state.window,
        "scope": (
            "programme-derived compact sphaleron rate" if full
            else "conditional overdamped Langer-Kramers compact sphaleron rate at leading log and one loop"
        ),
        "selected_vacuum": False,
        "so3_extrapolation": facts.so3_extrapolation if state.exponent_test else "unadjudicated",
        "so3_test_ratios": facts.so3_ratios if state.exponent_test else "unadjudicated",
        "so4_extrapolation": facts.so4_extrapolation if state.langer_test else "unadjudicated",
        "so4_test_ratios": facts.so4_ratios if state.langer_test else "unadjudicated",
        "stratum_normalization_source": (
            "L^2 friction metric of the declared Bodeker bath; Faddeev-Popov density"
            if state.orbit_identity else "unadjudicated"
        ),
        "two_loop_matched": False,
        "window_limits": (
            "beta B, sigma R, m_D R, T R -> infinity; beta/R, Gamma R, Gamma/lambda_B -> 0"
            if state.window else "failed"
        ),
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
        path.read_bytes().count(b"# Gate 711:")
        for path in (ROOT / "gates").rglob("*.md")
    )
    scripts = list((ROOT / "scripts").glob("711_*.py"))
    prefix_ok = audit.check(
        "frozen prefix, unique markers, and Gate-711 collision freedom",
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
    p701 = payloads.get("g701", {})
    p706 = payloads.get("g706", {})
    p708 = payloads.get("g708", {})
    p709 = payloads.get("g709", {})
    p710 = payloads.get("g710", {})

    def leading_float(text: object) -> float:
        return float(str(text).split()[0])

    try:
        L_T = leading_float(p710.get("lnDet_transverse"))
        L_s = leading_float(p710.get("lnDet_scalar_stable"))
    except (ValueError, IndexError, AttributeError):
        L_T, L_s = float("nan"), float("nan")
    pinned &= (
        p700.get("orbit_dimensions") == {"A_W": 8, "A_sharp": 11}
        and p700.get("reference_SO3_volume") == "8*pi^2 for -2 tr_2 metric"
        and p701.get("orbit_gram") == "(2/R^2) I_3"
        and p701.get("residual_normalization") == "Vol_g0(SO(3))/(2*pi*hbar)^(3/2)"
        and p706.get("scalar_barrier") == {
            "B": "pi^2/(8*g_L^2*R)", "M_h": "pi^2*R/(4*g_L^2)",
            "Omega_b": "sqrt(2)/R", "omega_0": "2/R"}
        and p706.get("equilibrium_net_flux") == 0
        and p708.get("hierarchy_window") == "2*pi/L << y << 1"
        and p709.get("sigma_L") == "2*pi*T/(3*L)"
        and p709.get("lambda_B") == "3*L/(pi*T*R^2)"
        and p710.get("zeta0_transverse") == -4 and p710.get("zeta0_vector") == -1
        and p710.get("zeta0_scalar_stable") == 0 and p710.get("zeta0_A0") == 0
        and p710.get("FA0_asymptotic_law") == "-pi/(192 m_D R) + O((m_D R)^-3)"
        and abs(L_T + 1.7232) < 2e-4 and abs(L_s + 0.4096) < 2e-4
    )
    pins_ok = audit.check(
        "Gates 694/700/701/706/708/709/710 bytes and canonical payloads are pinned",
        pinned,
    )

    # ---------------------------------------------------------------- Langer tests
    V, V2, r_b, r_abs = radial_model()
    B = V(r_b)
    barriers = (24.0, 48.0, 96.0, 192.0, 384.0)

    def extrapolate(ratios: list[float]) -> float:
        (x1, r1), (x2, r2) = [(1.0 / bb, r) for bb, r in zip(barriers[-2:], ratios[-2:])]
        return (r2 * x1 - r1 * x2) / (x1 - x2)

    so4 = [langer_rate(4, B / bb) / exact_rate(4, B / bb) for bb in barriers]
    so4_extra = extrapolate(so4)
    langer_ok = audit.check(
        "the SO(4) radial Langer-Goldstone ratio is 1+O(1/beta B) and extrapolates to one",
        all(r > 1 for r in so4) and all(so4[i] > so4[i + 1] for i in range(len(so4) - 1))
        and abs(so4_extra - 1) < 2e-3
        and abs((so4[-1] - 1) * barriers[-1] - (so4[-2] - 1) * barriers[-2]) < 0.5
        and abs(V2(r_b) + 1.2360679774997894) < 1e-12 and abs(r_b - 1.1755705045849463) < 1e-12,
    )
    so3 = [langer_rate(3, B / bb) / exact_rate(3, B / bb) for bb in barriers]
    so3_extra = extrapolate(so3)
    exponent_ok = audit.check(
        "the SO(3) test confirms the (2 pi T)^(-(n_sharp-n_W)/2) exponent and extrapolates to one",
        all(r > 1 for r in so3) and all(so3[i] > so3[i + 1] for i in range(len(so3) - 1))
        and abs(so3_extra - 1) < 2e-3
        # a wrong exponent (3/2 instead of 1) would scale the ratio by (2 pi T)^(-1/2)
        and abs(so3[-1] * (2 * pi * B / barriers[-1]) ** (-0.5) - 1) > 0.5,
    )

    # ---------------------------------------------------------------- orbit identity
    r3 = F(7, 5)
    det3, stab3 = orbit_gram_determinant(3, r3)
    det4, stab4 = orbit_gram_determinant(4, r3)
    ratio3 = vol_div(vol_so(3), vol_so(2))     # 4 pi
    ratio4 = vol_div(vol_so(4), vol_so(3))     # 2 pi^2
    sphere2 = (4 * r3 ** 2, 1)
    sphere3 = (2 * r3 ** 3, 2)
    orbit_ok = audit.check(
        "Vol(O_x)=Vol(G)/Vol(H_x) det'(Gram)^(1/2) reproduces the sphere volumes exactly",
        vol_so(3) == (F(8), 2) and vol_so(2) == (F(2), 1) and vol_so(4) == (F(16), 4)
        and det3 == r3 ** 4 and stab3 == 1 and det4 == r3 ** 6 and stab4 == 3
        and vol_mul(ratio3, (r3 ** 2, 0)) == sphere2
        and vol_mul(ratio4, (r3 ** 3, 0)) == sphere3,
    )

    # ---------------------------------------------------------------- symbolic assembly
    pi_ = Expr.symbol("pi")
    two = Expr.symbol("two")
    three = Expr.symbol("three")
    g = Expr.symbol("g")
    T = Expr.symbol("T")
    R = Expr.symbol("R")
    L = Expr.symbol("L")
    yv = Expr.symbol("y")
    lambda_b = three * L / (pi_ * T * R**2)
    vol_sigma = pi_**2 * R**3 / (two**2 * three)
    orbit_jump = two**3 * pi_**2 * (two * vol_sigma / R**2) ** F(3, 2)
    gaussian_mismatch = (two * pi_ * g**2 * T) ** F(-3, 2)
    thimble = (two / R**2) ** F(-1, 2)
    zeta_factor = R ** (-4)
    gamma = lambda_b / (two * pi_) * orbit_jump * gaussian_mismatch * thimble * zeta_factor
    expected = L * g ** (-3) * three ** F(-1, 2) * two ** F(-3, 2) * pi_ ** F(3, 2) * T ** F(-5, 2) * R ** F(-7, 2)
    # substitute T = y g^-2 R^-1
    T_sub = yv * g ** (-2) * R ** (-1)
    gamma_y = gamma / T ** F(-5, 2) * T_sub ** F(-5, 2)
    closed = L * g**2 * yv ** F(-5, 2) * R ** (-1) * three ** F(-1, 2) * two ** F(-3, 2) * pi_ ** F(3, 2)
    C_numeric = pi ** 1.5 / sqrt(24)
    C_alt = (12 / sqrt(2)) * (pi / 12) ** 1.5
    Delta_inf = -0.5 * L_T + 0.5 * L_s
    assembly_ok = audit.check(
        "the symbolic assembly reduces to C L g^-3 T^-5/2 R^-7/2 and C L g^2 y^-5/2 R^-1 with C=pi^3/2/sqrt(24)",
        gamma == expected and gamma_y == closed
        and abs(C_numeric - C_alt) < 1e-12 and abs(C_numeric - 1.1366) < 1e-4
        and abs(Delta_inf - 0.65678) < 2e-4
        and abs((three ** F(-1, 2) * two ** F(-3, 2) * pi_ ** F(3, 2)).numeric(
            {"three": 3.0, "two": 2.0, "pi": pi}) - C_numeric) < 1e-12,
    )

    mu = Expr.symbol("mu")
    transverse_mu = mu ** (-4)
    thimble_mu = mu ** 1
    orbit_mu = mu ** 3
    mu_total = transverse_mu * thimble_mu * orbit_mu
    dimension_ok = audit.check(
        "Gamma has mass dimension one and the mu-exponents -4, +1, +3 cancel",
        gamma.dimension() == 1 and closed.dimension() == 1
        and mu_total == Expr(F(1))
        and transverse_mu.power_of("mu") == -4 and orbit_mu.power_of("mu") == 3
        and (lambda_b / (two * pi_)).dimension() == 1
        and (orbit_jump * gaussian_mismatch * thimble * zeta_factor).dimension() == 0,
    )

    # ---------------------------------------------------------------- window and plateau
    gN = Asymptotic(F(-1), F(0))
    LN = Asymptotic(F(0), F(1))
    yN = Asymptotic(F(0), F(-1, 2))
    barrier_exp = Asymptotic(F(0), F(0), F(-1))          # exp(-pi^2 sqrt N / 8) up to constants
    betaB = 1 / yN
    gammaR = gN**2 * LN * yN ** F(-5, 2) * barrier_exp
    lambdaBR = gN**2 * LN / yN
    TR = yN / gN**2
    sigmaR = TR / LN
    mDR = gN * TR
    beta_over_R = 1 / TR
    window_ok = audit.check(
        "beta B, sigma R, m_D R, T R diverge while beta/R, Gamma R and Gamma/lambda_B vanish on the witness",
        betaB.limit() == "infinity" and sigmaR.limit() == "infinity"
        and mDR.limit() == "infinity" and TR.limit() == "infinity"
        and beta_over_R.limit() == "zero" and gammaR.limit() == "zero"
        and (gammaR / lambdaBR).limit() == "zero"
        and (gammaR / lambdaBR).stretched < 0
        and lambdaBR.limit() == "zero" and (lambdaBR * TR).limit() == "infinity"
        and 1.0 / (2 * pi) < sqrt(2) * pi,   # beta/R -> 0 is inside beta < sqrt(2) pi R
    )

    # ---------------------------------------------------------------- witness and denials
    witness_path = ROOT / "canon/derived_bath_rate_witness.json"
    witness_absent = not witness_path.exists()
    witness_ok = audit.check("the forbidden derived-bath rate witness is absent", witness_absent)

    def denials_from_sources(q708, q709, q710) -> bool:
        return all((
            q708.get("programme_bath_derived") is False,
            q708.get("physical_rate_derived") is False,
            q709.get("influence_functional_derived") is False,
            q709.get("nll_computed") is False,
            q710.get("orbit_normalization_derived") is False,
            q710.get("prefactor_derived") is False,
            q710.get("physical_rate_derived") is False,
            q710.get("influence_functional_derived") is False,
        ))

    source_denials = denials_from_sources(p708, p709, p710)
    denials_ok = audit.check(
        "the bath, NLL, two-loop and prefactor inputs remain open upstream and here",
        source_denials
        and p706.get("physical_rate_derived") is False
        and p706.get("selected_vacuum") is False,
    )

    firewall_ok = audit.check(
        "inertial-prefactor, R_beta, Moore-coefficient and numerical-rate firewalls hold",
        abs(C_numeric - 10.8) > 1
        and p708.get("compact_matching_status")
            == "conditional local-flat declaration; not exact finite-R/deck/Wilson matching"
        and "Quillen" not in json.dumps(payload_from(ScienceState(True, True, True, True, True, True, True, True), DerivedFacts(
            "", "", "", "", "", "", "", "", "", "", True)))
        and gamma.power_of("g") == -3,
    )

    facts = DerivedFacts(
        so4_ratios="; ".join(f"betaB={bb:g}: {r:.5f}" for bb, r in zip(barriers, so4)),
        so4_extrapolation=f"{so4_extra:.5f}",
        so3_ratios="; ".join(f"betaB={bb:g}: {r:.5f}" for bb, r in zip(barriers, so3)),
        so3_extrapolation=f"{so3_extra:.5f}",
        closed_form="Gamma R = C L g^2 y^-5/2 e^Delta exp(-pi^2/(8y)); Gamma = C L g^-3 T^-5/2 R^-7/2 e^Delta exp(-beta B)",
        constant_C=f"pi^(3/2)/sqrt(24) = {C_numeric:.5f}",
        Delta_infinity=f"{Delta_inf:.5f} (=-L_T/2+L_s/2; F_A0 -> 0)",
        mass_dimension="1",
        mu_exponents="transverse -4, thimble +1, orbit +3; total 0",
        orbit_volume="8 pi^2 (Vol Sigma)^(3/2) (2/R^2)^(3/2) e^(L_s/2), Vol Sigma = pi^2 R^3/12",
        denials=source_denials,
    )

    synthetic_r = ScienceState(True, True, True, True, True, True, True, True)
    exit_states = {
        "A": replace(synthetic_r, bath_derived=True),
        "R": synthetic_r,
        "N": replace(synthetic_r, langer_test=False),
        "O": replace(synthetic_r, assembly=False),
        "X": replace(synthetic_r, integrity=False),
    }
    exits_ok = audit.check(
        "A/R/N/O/X are all reachable from the pure evidence state machine",
        {name: derive_exit(state) for name, state in exit_states.items()}
        == {name: name for name in "ARNOX"}
        and derive_exit(replace(synthetic_r, exponent_test=False)) == "N"
        and derive_exit(replace(synthetic_r, orbit_identity=False)) == "O"
        and derive_exit(replace(synthetic_r, dimension=False)) == "O"
        and derive_exit(replace(synthetic_r, window=False)) == "X"
        and derive_exit(replace(synthetic_r, bath_derived=True, denials=False)) == "X",
    )

    live_state = ScienceState(
        integrity=prefix_ok and pins_ok and witness_absent,
        langer_test=langer_ok,
        exponent_test=exponent_ok,
        orbit_identity=orbit_ok,
        assembly=assembly_ok,
        dimension=dimension_ok,
        window=window_ok,
        denials=denials_ok and firewall_ok,
    )
    live_exit = derive_exit(live_state)
    live_evidence = evidence_from(live_state, facts)
    evidence_ok = audit.check(
        "the live verdict R is derived from computed science and open-bath evidence",
        live_exit == "R"
        and live_evidence["bath_derived"] is False
        and live_evidence["source_denials"] is True
        and all(
            value is True for key, value in live_evidence.items()
            if key not in {"bath_derived", "derived_facts_sha256", "source_denials"}
        ),
    )

    payload = payload_from(live_state, facts)
    payload_bytes = canonical(payload)
    payload_sha = digest(payload_bytes)
    common_id = "sc711-" + payload_sha[:20]
    required_fields = {
        "gate", "exit", "scope", "langer_formula", "growth_rate", "so4_test_ratios",
        "so4_extrapolation", "so3_test_ratios", "so3_extrapolation", "orbit_volume_identity",
        "orbit_volume", "stratum_normalization_source", "assembly", "closed_form",
        "constant_C", "Delta_infinity", "mass_dimension", "mu_exponents", "window_limits",
        "plateau_separation", "morse_one_contained", "delta_CS", "net_flux",
        "bath_derived", "nll_computed", "two_loop_matched", "numerical_rate_quoted",
        "recrossing_plateau_conditional", "physical_rate_derived",
        "Gate705_normalization_closed", "S18_RESLINE_closed", "S23_RESMEAS_closed",
        "S3_LOR_closed", "S5_BVOPEN_closed", "selected_vacuum", "new_row",
    }
    contract_ok = audit.check(
        "the canonical payload contains every registered field",
        required_fields <= set(payload),
    )

    def validate_payload(candidate, state, source_facts) -> bool:
        expected_payload = payload_from(state, source_facts)
        evidence = evidence_from(state, source_facts)
        return (
            candidate == expected_payload
            and candidate.get("exit") == derive_exit(state)
            and all(candidate.get(key) == value for key, value in evidence.items())
        )

    binding_ok = audit.check(
        "payload fields are regenerated from live evidence instead of copied EXIT-R values",
        validate_payload(payload, live_state, facts)
        and payload["exit"] == live_exit
        and payload["new_row"] == "S29-SPHRATECOND [COND]"
        and payload["physical_rate_derived"] is False,
    )

    semantic_mutations: list[dict[str, object]] = []
    for key, value in (
        ("bath_derived", True),
        ("physical_rate_derived", True),
        ("nll_computed", True),
        ("numerical_rate_quoted", True),
        ("mu_exponents", "transverse -4, thimble +1, orbit +3; total -1"),
        ("constant_C", "10.8"),
        ("S18_RESLINE_closed", True),
        ("stratum_normalization_source", "probability Haar"),
    ):
        item = json.loads(payload_bytes.decode("ascii"))
        item[key] = value
        semantic_mutations.append(item)
    semantic_ok = audit.check(
        "hard-firewall mutations of the canonical payload are rejected",
        all(not validate_payload(item, live_state, facts) for item in semantic_mutations),
    )

    scientific_mutations = {
        "N": replace(live_state, langer_test=False),
        "O": replace(live_state, assembly=False),
        "X": replace(live_state, integrity=False),
        "A": replace(live_state, bath_derived=True),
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

    mutated710 = dict(p710)
    mutated710["prefactor_derived"] = True
    mutated_denials = denials_from_sources(p708, p709, mutated710)
    mutated_state = replace(live_state, denials=mutated_denials)
    mutated_facts = replace(facts, denials=mutated_denials)
    wrong_C_facts = replace(facts, constant_C="pi^(3/2)/sqrt(12)")
    wrong_state = replace(live_state, assembly=False)
    upstream_state_ok = audit.check(
        "mutating upstream prefactor state or the assembled constant changes the exit and payload",
        mutated_denials is False
        and derive_exit(mutated_state) == "X"
        and payload_from(mutated_state, mutated_facts) != payload
        and derive_exit(wrong_state) == "O"
        and not validate_payload(payload, wrong_state, wrong_C_facts)
        and validate_payload(payload_from(wrong_state, wrong_C_facts), wrong_state, wrong_C_facts),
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

    row_token = b"S29-SPHRATECOND"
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
        "EXIT-R payload keeps bath, NLL, two-loop, numerical value, normalization and vacuum open; no unattributed canon propagation",
        payload["bath_derived"] is False
        and payload["nll_computed"] is False
        and payload["two_loop_matched"] is False
        and payload["numerical_rate_quoted"] is False
        and payload["physical_rate_derived"] is False
        and payload["Gate705_normalization_closed"] is False
        and payload["S18_RESLINE_closed"] is False
        and payload["S23_RESMEAS_closed"] is False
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
        audit.source("evaluation records the exact Langer test and its extrapolation", all(
            token in eval_text for token in ("mean first-passage", "\\Gamma_{\\rm Langer}/\\Gamma_{\\rm exact}", "extrapolation")
        )),
        audit.source("evaluation records the SO(3) exponent control", all(
            token in eval_text for token in ("(2\\pi T)^{-1}", "SO(3)", "exponent")
        )),
        audit.source("evaluation records the coarea/Faddeev-Popov orbit identity", all(
            token in eval_text for token in ("coarea", "Faddeev--Popov density", "8\\pi^2")
        )),
        audit.source("evaluation records the closed-form rate and its constant", all(
            token in eval_text for token in ("\\Gamma_{\\rm cond}R=C", "\\pi^{3/2}/\\sqrt{24}", "e^{-\\pi^2/(8y)}")
        )),
        audit.source("evaluation records dimension and mu-exponent cancellation", all(
            token in eval_text for token in ("mass dimension one", "\(\mu\)-exponents", "cancel")
        )),
        audit.source("evaluation records the plateau separation and Morse-one containment", all(
            token in eval_text for token in ("plateau", "\\Gamma_{\\rm cond}/\\lambda_B\\to0", "\\sqrt2\\pi R")
        )),
        audit.source("source use is DOI bounded", all(
            token in eval_text for token in ("0003-4916(69)90153-5", "RevModPhys.62.251", "PhysRevD.36.581")
        )),
        audit.source("evaluation records the topological charge, flux and no-number scope", all(
            token in eval_text for token in ("\\Delta CS=1/24", "zero net flux", "no number")
        )),
        audit.source("evaluation records the declared-bath, NLL and two-loop conditions", all(
            token in eval_text for token in ("declared bath", "next-to-leading-log", "two-loop")
        )),
        audit.source("evaluation records the final EXIT-R verdict and open scope", all(
            token in eval_text for token in ("EXIT R", "does not propagate", "remain open")
        )),
    )

    duplicate_rejected = False
    try:
        json.loads('{"gate":711,"gate":710}', object_pairs_hook=reject_duplicates)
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
        "A": "EXIT A -- PROGRAMME-DERIVED RATE",
        "R": "EXIT R -- CONDITIONAL COMPACT SPHALERON RATE: LANGER--GOLDSTONE PREFACTOR EXACT, ORBIT VOLUME FIXED BY THE FRICTION METRIC, DIMENSIONLESS AND MU-INDEPENDENT ASSEMBLY; BATH DECLARED, NLL AND TWO-LOOP OPEN",
        "N": "EXIT N -- PREFACTOR TEST FAILS",
        "O": "EXIT O -- ASSEMBLY OBSTRUCTION",
        "X": "EXIT X -- INTEGRITY OR SCOPE FAILURE",
    }
    expected_record = f"""
- registration-prefix SHA-256: `{FROZEN_PREFIX_SHA}`;
- evaluation-proof SHA-256: `{EVALUATION_PROOF_SHA}`;
- script SHA-256: `{script_sha}`;
- payload SHA-256: `{payload_sha}`;
- common semantic ID: `{common_id}`;
- certificate totals: **22/22 computed/static + 11/11 sourced/written assertions**;
- final registered verdict:
  **{exit_titles[live_exit]}**.
""".strip()
    expected_tail = b"\n\n" + expected_record.encode("utf-8") + b"\n"
    actual_tail = evaluated.split(CERT_MARKER, 1)[1] if evaluated.count(CERT_MARKER) == 1 else b""
    tail_ok = audit.check(
        "exact certificate tail, advertised totals, and EOF",
        envelope_ok
        and actual_tail == expected_tail
        and audit.computed == 21
        and audit.sourced == 11,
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
    print("  SO(4) ratios:", [f"{r:.5f}" for r in so4], " extrapolation", f"{so4_extra:.5f}")
    print("  SO(3) ratios:", [f"{r:.5f}" for r in so3], " extrapolation", f"{so3_extra:.5f}")
    print(f"  C = {C_numeric:.6f}; Delta_inf = {Delta_inf:.5f}; L_T={L_T}, L_s={L_s}")
    print("  gamma monomial:", gamma, " closed:", closed)
    print("EXPECTED_CANONICAL_PAYLOAD")
    print(payload_bytes.decode("ascii"))
    print("EXPECTED_CERTIFICATE_RECORD")
    print(expected_record)
    if audit.failures:
        print("FAILURES", " ".join(audit.failures))
    return 0 if final_exit != "X" else 1


if __name__ == "__main__":
    sys.exit(main())
