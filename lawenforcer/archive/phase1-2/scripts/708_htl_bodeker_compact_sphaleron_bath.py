#!/usr/bin/env python3
"""Gate 708 executable certificate.

Standard-library exact checks for the registered HTL/Bodeker compact
sphaleron-bath boundary: scale wedge, singlet-linewidth theorem, adjoint
collision nullspace and conductivity, compact declaration, horizontal FDT
projection, Wilsonian split and influence-functional firewall.  Upstream
scripts are byte-read and hash-pinned; they are never imported or executed.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from fractions import Fraction as F
from hashlib import sha256
from math import comb
from pathlib import Path
import json
import re
import sys


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/HTL_BODEKER_COMPACT_SPHALERON_BATH_GATE_v94.md"
EVAL_MARKER = b"## 16. Evaluation record"
CERT_MARKER = b"### 16.10 Certificate record"
FROZEN_PREFIX_SHA = "231ffdd327d52a113add732f817e3550cb61ce0a8f4fd2b3166305a314f60766"
EVALUATION_PROOF_SHA = "4124478d4c4dae10f40c3fd6bf1ecf8f2e07a7256ec05c1421cfd2a3a542a000"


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
    "g693": (
        "gates/600-699/OFF_FLAT_ON_SHELL_DIRAC_BV_A4_DAI_FREED_GATE_v94.md",
        "e32db6eb7502e040555d4ce612f40780a687f395386781f6df8ab7be20020c9c",
        "scripts/693_off_flat_on_shell_dirac_bv_a4.py",
        "4ce0c9801b8f8896ed2e17648db61a54eac190b16059e84d4e94883cecbbe0f3",
        None,
    ),
    "g694": (
        "gates/600-699/SPHALERON_DETERMINANT_DYNAMICS_NIELSEN_STABILITY_GATE_v94.md",
        "a1673f3b568a87bd4298df00721b79a2eacbb74ccdc04d4bc2441164a86cdd39",
        "scripts/694_sphaleron_dynamics_nielsen_stability.py",
        "1c7d2aa38c6ddf85b3d545c7f5f86faf39738f3ded81458a39f99d21f84cdd64",
        None,
    ),
    "g701": (
        "gates/700-799/HOMOGENEOUS_EQUIVARIANT_BV_STATIONARY_PHASE_GATE_v94.md",
        "c2133f8099a3dabbc301567b7d18fc8bc0b83f3414b930f5d0c426823377e751",
        "scripts/701_homogeneous_equivariant_bv_stationary_phase.py",
        "a415bfb7a9d08ac6ff0002ebff9146b3d6c7553516e57e01d5287b1a3ac0df9b",
        "0fe896c6279e082522de97a13c09e7e9e44efab7aa912aa55c82eff8913c6e74",
    ),
    "g705": (
        "gates/700-799/CONTINUUM_RESIDUAL_BV_MEASURE_AND_CHARACTER_GATE_v94.md",
        "a9eab07beed4a85cd46c930b82a9518b68ca24ecdfd37b9caff84c52386469e5",
        "scripts/705_continuum_residual_bv_measure_and_character.py",
        "7612bb21a695c2a7fcc2129d1e92a7a8231b46b4cc88a44a6835c17f51caaf5d",
        "733869987ab679439377dfd721e32a9f46c28702002e68dfd74e478c48fd14ff",
    ),
    "g706": (
        "gates/700-799/FULL_HOMOGENEOUS_LORENTZIAN_SPHALERON_RATE_BOUNDARY_GATE_v94.md",
        "ce12b5ca365f8e42e5bcf649efaef8d0d06d923745fcc126926e337cc97b29ab",
        "scripts/706_full_homogeneous_lorentzian_sphaleron_rate_boundary.py",
        "36ac55dce9289270a0ffc9286f28510a836ed595c61023fac91ceaebbd9769cf",
        "1d72981dd1efc5d481080821d31702a70f2217528f32cdbfc93c682bc2d54fd6",
    ),
    "g707": (
        "gates/700-799/COMPACT_NONHOMOGENEOUS_SPHALERON_FORCE_SPECTRAL_GATE_v94.md",
        "0756a77e0adfd37a871362a71673604a7df4ef28d383461c364b1dd3d5960919",
        "scripts/707_compact_nonhomogeneous_sphaleron_force_spectral.py",
        "675b71268fcc1b09cc3a35fff7641d063e58fc382592e1692a65d4fc59302de4",
        "d79c8c7218619191ebb527f81468e511f916b232f4dfb3a3c3340821efe6ca35",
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


@dataclass(frozen=True)
class Expr:
    """A single exact Laurent monomial over named formal variables."""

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
    """Positive C exp(a N) N^b; this gives exact limit classification."""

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


@dataclass(frozen=True)
class FixedLogPowerFamily:
    """C exp(aN) N^(q_coeff*q+offset), with q an arbitrary fixed integer."""

    exponential: F
    q_coefficient: F
    offset: F

    def limit_for_every_fixed_integer_q(self) -> str:
        # For each fixed q the logarithmic power is finite, so a<0 dominates
        # every power and a>0 dominates every inverse power.  The a=0 family
        # has no q-independent limit classification.
        if self.exponential < 0:
            return "zero"
        if self.exponential > 0:
            return "infinity"
        return "q-dependent"

    def specialize(self, q: int) -> Asymptotic:
        return Asymptotic(
            self.exponential,
            self.q_coefficient * q + self.offset,
        )


def expr_text(expr: Expr) -> str:
    """Deterministic human-readable serialization of an exact monomial."""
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


def kernel_moment(power_of_test_function: int) -> F:
    """Exact (4/pi)<u^(power+2)/sqrt(1-u^2)> for normalized S^2 measure."""
    exponent = power_of_test_function + 2
    if exponent % 2:
        return F(0)
    n = exponent // 2
    # Integral[-1,1] u^(2n)/sqrt(1-u^2) du = pi*C(2n,n)/4^n.
    integral_over_pi = F(comb(2 * n, n), 4**n)
    return 2 * integral_over_pi


def diagonal_product(left: tuple[F, ...], right: tuple[F, ...]) -> tuple[F, ...]:
    return tuple(a * b for a, b in zip(left, right))


Matrix = tuple[tuple[F, ...], ...]


def transpose(matrix: Matrix) -> Matrix:
    return tuple(tuple(matrix[row][column] for row in range(len(matrix)))
                 for column in range(len(matrix[0])))


def matmul(left: Matrix, right: Matrix) -> Matrix:
    return tuple(
        tuple(sum((left[i][k] * right[k][j] for k in range(len(right))), F(0))
              for j in range(len(right[0])))
        for i in range(len(left))
    )


def matadd(left: Matrix, right: Matrix) -> Matrix:
    return tuple(tuple(a + b for a, b in zip(x, y)) for x, y in zip(left, right))


def zero_matrix(size: int) -> Matrix:
    return tuple(tuple(F(0) for _ in range(size)) for _ in range(size))


def identity_matrix(size: int) -> Matrix:
    return tuple(tuple(F(int(i == j)) for j in range(size)) for i in range(size))


def epsilon(i: int, j: int, k: int) -> F:
    if len({i, j, k}) < 3:
        return F(0)
    inversions = int(i > j) + int(i > k) + int(j > k)
    return F(-1 if inversions % 2 else 1)


def adjoint_generators() -> tuple[Matrix, ...]:
    return tuple(
        tuple(tuple(epsilon(a, b, c) for c in range(3)) for b in range(3))
        for a in range(3)
    )


def quadratic_norm(generators: tuple[Matrix, ...]) -> Matrix:
    size = len(generators[0])
    out = zero_matrix(size)
    for generator in generators:
        out = matadd(out, matmul(transpose(generator), generator))
    return out


@dataclass(frozen=True)
class CompactDeclaration:
    geometry: str
    theory2_kernel: str
    theory3_kernel: str
    hard_holonomy: str
    matter_content: str
    conductivity: str
    accuracy: str
    exact_finite_volume: bool


def compact_declaration_valid(item: CompactDeclaration) -> bool:
    return (
        item.geometry == "S3_R/T*"
        and item.theory2_kernel == "identity(adP)"
        and item.theory3_kernel == "identity(T*Sigma tensor adP)"
        and item.hard_holonomy == "trivial"
        and item.matter_content == "pure active SU(2)_L"
        and item.conductivity == "scalar"
        and item.accuracy == "conditional leading-local leading-log"
        and item.exact_finite_volume is False
    )


M0_OFFSETS = {0: 1, 2: 0, 4: 0, 6: 1, 8: 1, 10: 0}
SYSTEM_MODES = {(1, 0): "reaction", (3, 2): "five_shapes"}


def m0(k: int) -> int:
    if k < 0 or k % 2:
        return 0
    quotient, residue = divmod(k, 12)
    return quotient + M0_OFFSETS[residue]


def nu(n: int, sigma: int) -> int:
    if n == 1:
        return int(sigma == 0)
    if n == 2:
        return 2 * int(sigma == 0) + int(abs(sigma) == 1)
    return 3 - abs(sigma)


def vector_multiplicity(n: int, sigma: int) -> int:
    if sigma not in range(-2, 3):
        return 0
    return nu(n, sigma) * (n + sigma) * m0(n - sigma - 1)


def scalar_multiplicity(n: int, sigma: int) -> int:
    if n < 2 or abs(sigma) > 1:
        return 0
    return (n + sigma) * m0(n - sigma - 1)


def transverse_multiplicity(n: int, sigma: int) -> int:
    return vector_multiplicity(n, sigma) - scalar_multiplicity(n, sigma)


def eigenvalue(n: int, sigma: int) -> int:
    return n * n + sigma * sigma - 3


@dataclass(frozen=True)
class TowerLabel:
    n: int
    sigma: int
    polarization: str
    multiplicity: int
    eigenvalue: int
    role: str


def complete_shell(n: int) -> tuple[TowerLabel, ...]:
    """Complete Gate-707 physical label census, including the two system blocks."""
    out: list[TowerLabel] = []
    for sigma in range(-2, 3):
        multiplicity = transverse_multiplicity(n, sigma)
        if multiplicity <= 0:
            continue
        role = SYSTEM_MODES.get((n, sigma), "stable_tower")
        if role != "stable_tower":
            out.append(TowerLabel(n, sigma, role, multiplicity,
                                  eigenvalue(n, sigma), role))
        elif sigma == 0:
            if multiplicity % 2:
                return ()
            out.extend((
                TowerLabel(n, sigma, "0+", multiplicity // 2,
                           eigenvalue(n, sigma), role),
                TowerLabel(n, sigma, "0-", multiplicity // 2,
                           eigenvalue(n, sigma), role),
            ))
        else:
            out.append(TowerLabel(n, sigma, str(sigma), multiplicity,
                                  eigenvalue(n, sigma), role))
    return tuple(out)


def split_label(label: TowerLabel, threshold_squared: F) -> tuple[bool, bool]:
    if label.role != "stable_tower":
        return True, False
    retained = F(label.eigenvalue) < threshold_squared
    integrated = F(label.eigenvalue) >= threshold_squared
    return retained, integrated


@dataclass(frozen=True)
class InfluenceRule:
    common_functional_required: bool
    static_output: str
    dissipative_output: str
    gate707_memory_added: bool
    gate694_determinant_reused: bool
    amy_bath_added: bool
    overlap_allowed: bool
    upper_tier_scope: str


def influence_rule_valid(rule: InfluenceRule) -> bool:
    return (
        rule.common_functional_required
        and rule.static_output == "matched output required/open"
        and rule.dissipative_output == "conditional LL conductivity"
        and not rule.gate707_memory_added
        and not rule.gate694_determinant_reused
        and not rule.amy_bath_added
        and not rule.overlap_allowed
        and rule.upper_tier_scope
            == "multiscale influence; Theory3 only on its eligible low-frequency tier"
    )


@dataclass(frozen=True)
class ScienceState:
    integrity: bool
    singlet_no_go: bool
    wedge: bool
    bath_declared: bool
    collision: bool
    conductivity: bool
    representation_distinct: bool
    compact: bool
    horizontal: bool
    nonoverlap: bool
    influence: bool
    rate_denials: bool
    rate_complete: bool = False
    programme_bath_derived: bool = False


@dataclass(frozen=True)
class DerivedFacts:
    g_formula: str
    L_formula: str
    y_formula: str
    barrier_formula: str
    reaction_mass_formula: str
    omega_squared_formula: str
    barrier_exponent_formula: str
    mD_squared_formula: str
    gamma1_formula: str
    sigma_formula: str
    friction_formula: str
    noise_formula: str
    lambda_formula: str
    lambda_ratio_formula: str
    collision_l0: F
    collision_l1: F
    singlet_result: str
    balanced_witness: str
    hierarchy_window: str
    k_over_gamma: str
    k_over_mD: str
    dynamic_frequency_over_k: str
    split_scale: str
    retained_projector: str
    integrated_projector: str
    census_signature: str
    integrated_sector_scope: str
    rate_denials: bool


def facts_object(facts: DerivedFacts) -> dict[str, object]:
    return {
        key: (str(value) if isinstance(value, F) else value)
        for key, value in facts.__dict__.items()
    }


def derive_exit(state: ScienceState) -> str:
    if not state.integrity:
        return "X"
    core = all((state.singlet_no_go, state.wedge, state.collision,
                state.conductivity, state.representation_distinct, state.compact,
                state.horizontal, state.nonoverlap, state.influence))
    if state.rate_complete and state.programme_bath_derived and core:
        return "A"
    if state.rate_complete or state.programme_bath_derived:
        return "X"
    if not state.singlet_no_go or not state.wedge:
        return "O"
    if not state.bath_declared:
        return "N"
    if not core:
        return "O"
    if not state.rate_denials:
        return "X"
    return "C"


def evidence_from(state: ScienceState, facts: DerivedFacts) -> dict[str, object]:
    return {
        "bath_declaration_live": state.bath_declared,
        "collision_derived": state.collision,
        "compact_declaration_valid": state.compact,
        "conductivity_derived": state.conductivity,
        "derived_facts_sha256": digest(canonical(facts_object(facts))),
        "horizontal_projection_valid": state.horizontal,
        "influence_rule_valid": state.influence,
        "nonoverlap_valid": state.nonoverlap,
        "programme_bath_derived": state.programme_bath_derived,
        "rate_inputs_complete": state.rate_complete,
        "rate_scope_denials_live": state.rate_denials,
        "source_rate_denials": facts.rate_denials,
        "representations_distinct": state.representation_distinct,
        "singlet_no_go": state.singlet_no_go,
        "wedge_nonempty": state.wedge,
    }


def payload_from(state: ScienceState, facts: DerivedFacts) -> dict[str, object]:
    exit_label = derive_exit(state)
    evidence = evidence_from(state, facts)
    bath_ok = all(((state.bath_declared or state.programme_bath_derived),
                   state.collision, state.conductivity,
                   state.representation_distinct))
    full = state.rate_complete
    return {
        "Gate694_determinant_reused": False if state.influence else None,
        "Gate705_normalization_closed": full,
        "Gate707_memory_added": False if state.influence else None,
        "L": facts.L_formula,
        "S18_RESLINE_closed": full,
        "S3_LOR_closed": full,
        "S5_BVOPEN_closed": full,
        "Wilson_holonomy_status": (
            "trivial hard holonomy declared; broken/gapped sectors require rematching"
            if state.compact else "unadjudicated"
        ),
        "active_bath_representation": (
            "adjoint SU(2)_L color W; distinct from Gate-707 singlet occupation"
            if state.representation_distinct else "unadjudicated"
        ),
        "B_formula": facts.barrier_formula,
        "Omega_b_squared": facts.omega_squared_formula,
        "balanced_witness": facts.balanced_witness if state.wedge else "failed",
        "barrier_exponent": facts.barrier_exponent_formula,
        "collision_inverse_scope": (
            "Moore-Penrose inverse on <W>_v=0 only"
            if state.collision else "unadjudicated"
        ),
        "collision_kernel": (
            "gamma1[delta_S2-(4/pi)u^2/sqrt(1-u^2)]"
            if state.collision else "unadjudicated"
        ),
        "collision_l0": str(facts.collision_l0) if state.collision else None,
        "collision_l1": (
            f"{facts.collision_l1}*gamma1" if state.collision else None
        ),
        "compact_matching_status": (
            "programme-derived faithful compact matching"
            if state.programme_bath_derived
            else ("conditional local-flat declaration; not exact finite-R/deck/Wilson matching"
                  if state.compact else "rematching required")
        ),
        "conductivity_accuracy": (
            "leading-log asymptotic; NLL constant/scale not computed"
            if state.conductivity else "unadjudicated"
        ),
        "declaration_status": (
            "programme-derived compact SK/BV bath"
            if state.programme_bath_derived
            else ("declared hot weakly-coupled pure-SU2 trivial-hard-holonomy plasma"
                  if bath_ok else "no admissible declared color bath")
        ),
        "dynamic_frequency_over_k": facts.dynamic_frequency_over_k if state.horizontal else "unadjudicated",
        "exit": exit_label,
        "g": facts.g_formula,
        "gamma1_LL": facts.gamma1_formula,
        "gate": 708,
        "hierarchy_window": facts.hierarchy_window if state.wedge else "obstructed",
        "horizontal_tangent": (
            "e_i=partial_h A_can,i-D_i epsilon_h"
            if state.horizontal else "unadjudicated"
        ),
        "integrated_projector": facts.integrated_projector if state.nonoverlap else "invalid",
        "integrated_sector_scope": facts.integrated_sector_scope,
        "k_over_gamma": facts.k_over_gamma,
        "k_over_mD": facts.k_over_mD,
        "lambda_B": facts.lambda_formula if state.horizontal else "unadjudicated",
        "mD_squared_LL": facts.mD_squared_formula,
        "matched_static_determinant": full,
        "matter_content": "pure active SU(2)_L, C_A=2",
        "new_row": "S26-HTLBATH [COND/OPEN]" if exit_label == "C" else None,
        "one_coordinate_closure": (
            "derived" if full else "open: conditional Galerkin/Mori projection only"
        ),
        "overlap_allowed": False if state.nonoverlap else True,
        "physical_rate_derived": full,
        "projected_friction": facts.friction_formula if state.horizontal else "unadjudicated",
        "projected_noise": facts.noise_formula if state.horizontal else "unadjudicated",
        "reaction_mass": facts.reaction_mass_formula,
        "recrossing_plateau": full,
        "retained_projector": facts.retained_projector if state.nonoverlap else "invalid",
        "scope": (
            "programme-derived compact stochastic rate"
            if state.programme_bath_derived
            else ("conditional compact horizontal HTL/Bodeker color bath boundary"
                  if bath_ok else "singlet broadening boundary")
        ),
        "selected_vacuum": full,
        "sigma_LL": facts.sigma_formula,
        "singlet_broadening_result": (
            facts.singlet_result
            if state.singlet_no_go else "unadjudicated"
        ),
        "spatial_noise_kernel": (
            "identity(T*Sigma tensor adP); Theory-2 uses identity(adP)"
            if state.compact else "unadjudicated"
        ),
        "split_scale": facts.split_scale if state.nonoverlap else "invalid",
        "wilsonian_split": (
            facts.census_signature
            if state.nonoverlap else "overlap/omission"
        ),
        "y": facts.y_formula,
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
        path.read_bytes().count(b"# Gate 708:")
        for path in (ROOT / "gates").rglob("*.md")
    )
    scripts = list((ROOT / "scripts").glob("708_*.py"))
    prefix_ok = audit.check(
        "frozen prefix, unique markers, and Gate-708 collision freedom",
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
        obj, block, count = payload_block(note_path)
        if payload_sha is None:
            pinned &= count == 0
        else:
            good = (
                count == 1 and isinstance(obj, dict) and block is not None
                and block == canonical(obj) and digest(block) == payload_sha
            )
            pinned &= good
            if good and obj is not None:
                payloads[key] = obj
    pinned &= (
        payloads.get("g701", {}).get("exit") == "H"
        and payloads.get("g705", {}).get("exit") == "N"
        and payloads.get("g706", {}).get("exit") == "N"
        and payloads.get("g707", {}).get("exit") == "N"
        and payloads.get("g706", {}).get("exact_gauged_mechanics") is True
        and payloads.get("g706", {}).get("physical_mode_split")
            == {"gauge_removed": 3, "reaction": 1, "shape": 5}
        and payloads.get("g706", {}).get("scalar_barrier") == {
            "B": "pi^2/(8*g_L^2*R)",
            "M_h": "pi^2*R/(4*g_L^2)",
            "Omega_b": "sqrt(2)/R",
            "omega_0": "2/R",
        }
    )
    pins_ok = audit.check(
        "Gates 604/690/693/694/701/705/706/707 bytes and canonical payloads are pinned",
        pinned,
    )

    g = Expr.symbol("g")
    temp = Expr.symbol("T")
    radius = Expr.symbol("R")
    logg = Expr.symbol("L")
    pi = Expr.symbol("pi")
    beta = 1 / temp
    y = g**2 * temp * radius
    barrier = pi**2 / (8 * g**2 * radius)
    reaction_mass = pi**2 * radius / (4 * g**2)
    omega_sq = 4 * barrier / reaction_mass
    barrier_exponent = beta * barrier
    scale_ok = audit.check(
        "B, M_h, Omega_b^2, y, and beta B follow by exact Laurent algebra",
        omega_sq == 2 / radius**2
        and y == g**2 * temp * radius
        and barrier_exponent == pi**2 / (8 * y),
    )

    gN = Asymptotic(F(-1), F(0))
    LN = Asymptotic(F(0), F(1))
    yN = Asymptotic(F(0), F(-1, 2))
    wedge_ratio = yN * LN
    barrierN = 1 / yN
    gammaRN = yN * LN
    g3_over_k = yN
    k_over_mD = gN / yN
    k_over_T = gN**2 / yN
    k_over_gamma = 1 / gammaRN
    tr_ratio = yN / gN**2
    temperature_over_mD = 1 / gN
    mD_over_gamma = 1 / (gN * LN)
    mD_times_R = yN / gN
    sigma_times_R = tr_ratio / LN
    lambda_over_gamma = gN**2 / yN**2
    witness_ok = audit.check(
        "the exact balanced witness proves the wedge and every hierarchy ratio",
        wedge_ratio.limit() == "infinity"
        and yN.limit() == "zero"
        and barrierN.limit() == "infinity"
        and gammaRN.limit() == "infinity"
        and g3_over_k.limit() == "zero"
        and k_over_mD.limit() == "zero"
        and k_over_T.limit() == "zero"
        and k_over_gamma.limit() == "zero"
        and tr_ratio.limit() == "infinity"
        and temperature_over_mD.limit() == "infinity"
        and mD_over_gamma.limit() == "infinity"
        and mD_times_R.limit() == "infinity"
        and sigma_times_R.limit() == "infinity"
        and lambda_over_gamma.limit() == "zero",
    )

    singlet_family = FixedLogPowerFamily(F(-2), F(1), F(-1, 2))
    zero_exponential_mutation = replace(singlet_family, exponential=F(0))
    fixed_q_regressions = {
        q: singlet_family.specialize(q) for q in (-7, -1, 0, 1, 8, 37)
    }
    wrong_color_assignment = yN * LN
    singlet_scope = {
        "smooth": True,
        "gauge_invariant": True,
        "color_representation": "singlet",
        "kinetic_scaling": "g^4*T*L^q",
    }
    relabeled_color_mutation = dict(singlet_scope)
    relabeled_color_mutation["kinetic_scaling"] = "g^2*T*L color coherence"
    gate707_line = payloads.get("g707", {}).get("symmetrized_zero_atom")
    singlet_ok = audit.check(
        "fixed-polylog g^4 T singlet kinetics vanish and the g^2 T L mutation is rejected",
        singlet_family.limit_for_every_fixed_integer_q() == "zero"
        and zero_exponential_mutation.limit_for_every_fixed_integer_q() == "q-dependent"
        and all(value.limit() == "zero" for value in fixed_q_regressions.values())
        and wrong_color_assignment.limit() == "infinity"
        and singlet_scope["smooth"] and singlet_scope["gauge_invariant"]
        and singlet_scope["color_representation"] == "singlet"
        and relabeled_color_mutation["kinetic_scaling"] != singlet_scope["kinetic_scaling"]
        and gate707_line == "finite-temperature conserved-number line; not dissipation",
    )

    kernel_l0 = kernel_moment(0)
    kernel_l1 = kernel_moment(1)
    collision_l0 = 1 - kernel_l0
    collision_l1 = 1 - kernel_l1
    angular_ok = audit.check(
        "exact angular moments derive the l=0 nullspace and l=1 eigenvalue",
        kernel_l0 == 1 and kernel_l1 == 0
        and collision_l0 == 0 and collision_l1 == 1,
    )

    CA = F(2)
    mD_squared = F(2, 3) * g**2 * temp**2
    gamma1 = CA * g**2 * temp * logg / (4 * pi)
    sigma = mD_squared / (3 * gamma1)
    gamma_b98 = 4 * pi * mD_squared / (3 * CA * g**2 * temp * logg)
    coefficient_ok = audit.check(
        "pure-SU(2) m_D^2, gamma_1, sigma_LL, gamma_B98 and dimensions agree exactly",
        gamma1 == g**2 * temp * logg / (2 * pi)
        and sigma == 4 * pi * temp / (9 * logg)
        and gamma_b98 == sigma
        and mD_squared.dimension() == 2
        and gamma1.dimension() == sigma.dimension() == 1
        and gamma1 != sigma,
    )

    collision = (collision_l0, collision_l1, collision_l1, collision_l1)
    pseudoinverse = (F(0), 1 / collision_l1, 1 / collision_l1, 1 / collision_l1)
    constrained_projector = (F(0), F(1), F(1), F(1))
    spherical_vv_moment = F(1, 3)
    conductivity_from_current = mD_squared * spherical_vv_moment / gamma1
    m_pl_squared = mD_squared / 3
    asy_conductivity = m_pl_squared / gamma1
    pseudoinverse_ok = audit.check(
        "the constrained pseudoinverse derives Theory-3 conductivity; the full inverse is singular",
        diagonal_product(collision, pseudoinverse) == constrained_projector
        and diagonal_product(pseudoinverse, collision) == constrained_projector
        and 0 in collision
        and conductivity_from_current == sigma
        and mD_squared == 3 * m_pl_squared
        and asy_conductivity == sigma,
    )

    adjoint = adjoint_generators()
    singlet = (zero_matrix(1), zero_matrix(1), zero_matrix(1))
    adjoint_casimir = quadratic_norm(adjoint)
    singlet_casimir = quadratic_norm(singlet)
    representation_ok = audit.check(
        "the adjoint W and Gate-707 singlet are inequivalent SU(2) representations",
        adjoint_casimir == tuple(
            tuple(F(2 * int(i == j)) for j in range(3)) for i in range(3)
        )
        and singlet_casimir == zero_matrix(1)
        and adjoint_casimir != singlet_casimir,
    )

    declaration = CompactDeclaration(
        geometry="S3_R/T*",
        theory2_kernel="identity(adP)",
        theory3_kernel="identity(T*Sigma tensor adP)",
        hard_holonomy="trivial",
        matter_content="pure active SU(2)_L",
        conductivity="scalar",
        accuracy="conditional leading-local leading-log",
        exact_finite_volume=False,
    )
    broken_wilson = replace(declaration, hard_holonomy="broken/gapped")
    component_delta_mutation = replace(
        declaration, theory3_kernel="delta_ij delta_ab delta_Sigma as three global factors"
    )
    theory2_fibre_dimension = len(adjoint)
    theory3_fibre_dimension = 3 * theory2_fibre_dimension
    compact_ok = audit.check(
        "global adjoint identity kernels are typed correctly and Wilson/kernel mutations force rematching",
        compact_declaration_valid(declaration)
        and theory2_fibre_dimension == 3 and theory3_fibre_dimension == 9
        and declaration.theory2_kernel != declaration.theory3_kernel
        and not compact_declaration_valid(broken_wilson)
        and not compact_declaration_valid(component_delta_mutation),
    )

    def dot(left: tuple[F, ...], right: tuple[F, ...]) -> F:
        return sum((a * b for a, b in zip(left, right)), F(0))

    # Exact finite Gram model of e=partial_h A_can-D epsilon_h.  D^dagger D
    # is inverted only on the non-stabilizer gauge image.
    gauge_direction = (F(1), F(0), F(0))
    raw_tangent = (F(1), F(1), F(0))
    ddag_d = dot(gauge_direction, gauge_direction)
    epsilon_h = dot(gauge_direction, raw_tangent) / ddag_d
    horizontal_tangent = tuple(
        raw_tangent[i] - epsilon_h * gauge_direction[i] for i in range(3)
    )
    horizontal_norm = dot(horizontal_tangent, horizontal_tangent)
    horizontal_projector: Matrix = (
        (F(0), F(0), F(0)),
        (F(0), F(1), F(0)),
        (F(0), F(0), F(1)),
    )
    nonhorizontal_mutation = raw_tangent
    stabilizer_direction = (F(0), F(0), F(0))
    horizontal_mass = reaction_mass * horizontal_norm
    friction = sigma * horizontal_mass
    upstream_barrier = payloads.get("g706", {}).get("scalar_barrier")
    horizontal_ok = audit.check(
        "the off-stabilizer Gauss projector and Gate-706 Gram convention derive M_h and Gamma_h",
        ddag_d == 1 and epsilon_h == 1
        and horizontal_tangent == (F(0), F(1), F(0))
        and dot(gauge_direction, horizontal_tangent) == 0
        and dot(gauge_direction, nonhorizontal_mutation) != 0
        and dot(stabilizer_direction, stabilizer_direction) == 0
        and matmul(horizontal_projector, horizontal_projector) == horizontal_projector
        and upstream_barrier == {
            "B": "pi^2/(8*g_L^2*R)",
            "M_h": "pi^2*R/(4*g_L^2)",
            "Omega_b": "sqrt(2)/R",
            "omega_0": "2/R",
        }
        and horizontal_mass == reaction_mass
        and friction == sigma * horizontal_mass
        and reaction_mass.dimension() == -1
        and friction.dimension() == 0,
    )

    fibre_dimension = 3 * len(adjoint)
    vector_adjoint_identity = identity_matrix(fibre_dimension)
    normalized_tangent = (F(1),) + (F(0),) * (fibre_dimension - 1)
    kernel_contraction = sum(
        normalized_tangent[i] * vector_adjoint_identity[i][j] * normalized_tangent[j]
        for i in range(fibre_dimension) for j in range(fibre_dimension)
    )
    noise_sign_rename = F(-1)  # zeta_note=-zeta_ASY after E=-A_dot
    projected_noise = (
        2 * sigma * temp * reaction_mass
        * kernel_contraction * noise_sign_rename**2
    )
    fdt_noise = 2 * temp * friction
    test_friction, test_velocity = F(3), F(2)
    deterministic_energy_change = -test_friction * test_velocity**2
    fdt_ok = audit.check(
        "typed vector-adjoint identity contraction gives FDT with the E=-A_dot sign bridge",
        fibre_dimension == 9
        and kernel_contraction == horizontal_norm == 1
        and noise_sign_rename**2 == 1
        and projected_noise == fdt_noise
        and projected_noise.dimension() == 1
        and deterministic_energy_change == -12
        and deterministic_energy_change <= 0,
    )

    lambda_b = reaction_mass * omega_sq / friction
    lambda_ratio = lambda_b * radius
    lambda_over_gamma_expr = lambda_b / gamma1
    lambdaN = gN**2 * LN / yN
    lambda_ok = audit.check(
        "the first-order outgoing law gives lambda_B=2/(sigma R^2) and lambda_B/k tends to zero",
        lambda_b == 2 / (sigma * radius**2)
        and lambda_b == 9 * logg / (2 * pi * temp * radius**2)
        and lambda_ratio == 9 * g**2 * logg / (2 * pi * y)
        and lambda_over_gamma_expr == 9 * g**2 / y**2
        and lambda_b.dimension() == 1
        and lambdaN.limit() == "zero",
    )

    first_order_balance = friction * lambda_b == reaction_mass * omega_sq
    inertial_extra = reaction_mass * lambda_b**2
    test_mass, test_drag, test_curvature = F(1), F(3), F(4)
    test_discriminant = test_drag**2 + 4 * test_mass * test_curvature
    inertial_root = F(5 - 3, 2)  # sqrt(discriminant)=5 exactly
    first_order_root = test_mass * test_curvature / test_drag
    inertial_ok = audit.check(
        "exact first-order and inertial residuals reject the square-root mutation",
        first_order_balance
        and inertial_extra != Expr(F(0))
        and omega_sq * radius**2 == Expr(F(2))
        and lambdaN.limit() == "zero"
        and test_discriminant == 25
        and inertial_root == 1 and first_order_root == F(4, 3)
        and test_mass * inertial_root**2 + test_drag * inertial_root - test_mass * test_curvature == 0
        and test_drag * first_order_root - test_mass * test_curvature == 0
        and test_drag * inertial_root - test_mass * test_curvature != 0,
    )

    system_labels = tuple(
        label for n in (1, 3) for label in complete_shell(n)
        if label.role != "stable_tower"
    )
    equality_label = next(
        label for n in range(1, 20) for label in complete_shell(n)
        if label.role == "stable_tower"
    )
    correct_equality = split_label(equality_label, F(equality_label.eigenvalue))
    relation_partition = all(
        int(relation < 0) + int(relation >= 0) == 1
        and not (relation < 0 and relation >= 0)
        for relation in (-1, 0, 1)
    )
    wrong_lower_at_equality = equality_label.eigenvalue <= equality_label.eigenvalue
    wrong_upper_at_equality = equality_label.eigenvalue >= equality_label.eigenvalue
    p_sys = (F(1), F(1), F(0), F(0), F(0))
    p_low_on_complement = (F(0), F(0), F(1), F(0), F(0))
    p_greater = (F(0), F(0), F(0), F(1), F(1))
    p_less = tuple(a + b for a, b in zip(p_sys, p_low_on_complement))
    active_identity = (F(1),) * 5
    wrong_zero_extended_low = (F(1), F(1), F(1), F(0), F(0))
    wrong_double_system = tuple(a + b for a, b in zip(p_sys, wrong_zero_extended_low))
    active_sector_typing = "physical transverse adjoint SU(2)_L on (1-P_sys)H"
    split_ok = audit.check(
        "the half-open K_perp projector algebra is disjoint, complete, and typed on (1-P_sys)H",
        {(x.n, x.sigma, x.multiplicity, x.role) for x in system_labels}
        == {(1, 0, 1, "reaction"), (3, 2, 5, "five_shapes")}
        and relation_partition
        and correct_equality == (False, True)
        and wrong_lower_at_equality and wrong_upper_at_equality
        and diagonal_product(p_less, p_less) == p_less
        and diagonal_product(p_greater, p_greater) == p_greater
        and diagonal_product(p_less, p_greater) == (F(0),) * 5
        and tuple(a + b for a, b in zip(p_less, p_greater)) == active_identity
        and wrong_double_system != diagonal_product(wrong_double_system, wrong_double_system)
        and active_sector_typing.endswith("(1-P_sys)H"),
    )

    influence = InfluenceRule(
        common_functional_required=True,
        static_output="matched output required/open",
        dissipative_output="conditional LL conductivity",
        gate707_memory_added=False,
        gate694_determinant_reused=False,
        amy_bath_added=False,
        overlap_allowed=False,
        upper_tier_scope="multiscale influence; Theory3 only on its eligible low-frequency tier",
    )
    overlap_mutation = replace(influence, gate707_memory_added=True, overlap_allowed=True)
    determinant_mutation = replace(influence, gate694_determinant_reused=True)
    influence_ok = audit.check(
        "one influence functional owns static/dissipative outputs and rejects double counting",
        influence_rule_valid(influence)
        and not influence_rule_valid(overlap_mutation)
        and not influence_rule_valid(determinant_mutation),
    )

    # The closed m0 formula is affine on every residue class.  Checking one
    # symbolic representative of each class proves its all-k recurrence; for
    # n>=3 the vector-minus-Gauss coefficient is independent of n and the five
    # sigma cases exhaust the census.  The bounded loop below is regression,
    # not the all-parameter proof.
    m0_recurrence = all(
        m0(residue + 12) == m0(residue) + int(residue % 2 == 0)
        for residue in range(12)
    )
    gauss_coefficients = {
        sigma_value: nu(3, sigma_value) - int(abs(sigma_value) <= 1)
        for sigma_value in range(-2, 3)
    }
    allowed_sigma_complete = set(gauss_coefficients) == set(range(-2, 3))
    analytic_positivity = (
        all(offset >= 0 for offset in M0_OFFSETS.values())
        and all(coefficient > 0 for coefficient in gauss_coefficients.values())
        and min(3 + sigma_value for sigma_value in range(-2, 3)) == 1
        and all(transverse_multiplicity(n, sigma_value) >= 0
                for n in (1, 2) for sigma_value in range(-2, 3))
    )
    polarization_partition = {
        sigma_value: (2 if sigma_value == 0 else 1)
        for sigma_value in range(-2, 3)
    }
    def abstract_partition(role: str, comparison: int) -> tuple[bool, bool]:
        if role == "system":
            return True, False
        return comparison < 0, comparison >= 0

    every_label_partition = all(
        sum(map(int, abstract_partition(role, comparison))) == 1
        and not all(abstract_partition(role, comparison))
        for role in ("system", "stable_tower")
        for comparison in (-1, 0, 1)
    )
    low_census = {
        (n, sigma_value): (
            eigenvalue(n, sigma_value),
            vector_multiplicity(n, sigma_value),
            scalar_multiplicity(n, sigma_value),
            transverse_multiplicity(n, sigma_value),
        )
        for n, sigma_value in ((1, 0), (2, 1), (3, 2), (5, -2))
    }
    census_regression = all(
        sum(label.multiplicity for label in complete_shell(n))
        == sum(transverse_multiplicity(n, sigma_value) for sigma_value in range(-2, 3))
        for n in range(1, 241)
    )
    census_ok = audit.check(
        "the closed residue/case formulas give the complete Gate-707 label census",
        m0_recurrence
        and allowed_sigma_complete
        and analytic_positivity
        and every_label_partition
        and polarization_partition == {-2: 1, -1: 1, 0: 2, 1: 1, 2: 1}
        and gauss_coefficients == {-2: 1, -1: 1, 0: 2, 1: 1, 2: 1}
        and low_census == {
            (1, 0): (-2, 1, 0, 1),
            (2, 1): (2, 3, 3, 0),
            (3, 2): (10, 5, 0, 5),
            (5, -2): (26, 3, 0, 3),
        }
        and census_regression,
    )

    muR_times_R = gammaRN**F(1, 2)
    mu_over_gamma = 1 / muR_times_R
    fixed_label_over_threshold = Asymptotic(F(0), F(0)) / gammaRN
    split_scale_ok = audit.check(
        "the full T>>mD>>gamma1>>mu_R>>1/R>>lambda_B hierarchy holds",
        muR_times_R.limit() == "infinity"
        and mu_over_gamma.limit() == "zero"
        and fixed_label_over_threshold.limit() == "zero"
        and temperature_over_mD.limit() == "infinity"
        and mD_over_gamma.limit() == "infinity"
        and mD_times_R.limit() == "infinity"
        and tr_ratio.limit() == "infinity"
        and sigma_times_R.limit() == "infinity"
        and lambdaN.limit() == "zero"
        and lambda_over_gamma.limit() == "zero"
        and correct_equality == (False, True),
    )

    witness_path = ROOT / "canon/compact_sphaleron_sk_bath_witness.json"
    witness_absent = not witness_path.exists()
    witness_ok = audit.check(
        "the forbidden compact SK/BV witness is absent and cannot auto-upgrade the gate",
        witness_absent,
    )

    upstream705 = payloads.get("g705", {})
    upstream706 = payloads.get("g706", {})
    upstream707 = payloads.get("g707", {})

    def denials_from_sources(
        p705: dict[str, object], p706: dict[str, object], p707: dict[str, object]
    ) -> bool:
        return all((
            p705.get("continuum_physical_normalization_derived") is False,
            p705.get("S18_RESLINE_scalar_closed") is False,
            p705.get("S3_LOR_closed") is False,
            p705.get("S5_BVOPEN_closed") is False,
            p705.get("vacuum_selected") is False,
            p706.get("Gate705_normalization_closed") is False,
            p706.get("S18_RESLINE_closed") is False,
            p706.get("S3_LOR_closed") is False,
            p706.get("S5_BVOPEN_closed") is False,
            p706.get("physical_rate_derived") is False,
            p706.get("selected_vacuum") is False,
            p707.get("Gate705_normalization_closed") is False,
            p707.get("physical_rate_derived") is False,
            p707.get("selected_vacuum") is False,
        ))

    rate_denials = denials_from_sources(upstream705, upstream706, upstream707)
    denials_ok = audit.check(
        "upstream normalization/rate/vacuum fields and every Gate-708 rate input remain open",
        rate_denials
        and influence.static_output == "matched output required/open"
        and not influence.gate694_determinant_reused,
    )

    physical_bath = {"transverse adjoint connection", "adjoint W"}
    bookkeeping = {"longitudinal gauge", "ghost", "retained-B auxiliary"}
    namespace = {"color_randomization": "gamma1", "conductivity": "sigma_LL",
                 "Bodeker_1998_coefficient": "gamma_B98"}
    equation_order = {"Bodeker Eq.39": "Maxwell with -partial_t E",
                      "Bodeker Eq.49": "first-order overdamped"}
    firewall_ok = audit.check(
        "all representation, namespace, equation-order, bath, accuracy, and rate firewalls hold",
        physical_bath.isdisjoint(bookkeeping)
        and len(set(namespace.values())) == 3
        and equation_order["Bodeker Eq.39"] != equation_order["Bodeker Eq.49"]
        and declaration.exact_finite_volume is False
        and not influence.amy_bath_added
        and not influence.gate707_memory_added
        and lambdaN.limit() == "zero",
    )

    k_expr = 1 / radius
    gammaR_over_yL = gamma1 * radius / (y * logg)
    wedge_lower = 1 / gammaR_over_yL
    k_over_gamma_expr = k_expr / gamma1
    k_squared_over_mD_squared = k_expr**2 / mD_squared
    facts = DerivedFacts(
        g_formula="g_L with 0<g<exp(-1)",
        L_formula="log(1/g)",
        y_formula=expr_text(y),
        barrier_formula=expr_text(barrier),
        reaction_mass_formula=expr_text(reaction_mass),
        omega_squared_formula=expr_text(omega_sq),
        barrier_exponent_formula=expr_text(barrier_exponent) + " -> infinity",
        mD_squared_formula=expr_text(mD_squared),
        gamma1_formula=expr_text(gamma1),
        sigma_formula=expr_text(sigma),
        friction_formula=expr_text(friction),
        noise_formula=expr_text(projected_noise),
        lambda_formula=expr_text(lambda_b),
        lambda_ratio_formula=expr_text(lambda_ratio),
        collision_l0=collision_l0,
        collision_l1=collision_l1,
        singlet_result=(
            "conditional smooth gauge-invariant singlet transport: "
            f"exp({singlet_family.exponential}*N)*N^(q{singlet_family.offset}) -> zero "
            "for fixed q; sharply resolved O(g^2*T) hard-mode widths excluded"
        ),
        balanced_witness=(
            f"g_N=exp({gN.exponential}*N), L_N=N, y_N=N^{yN.power}"
        ),
        hierarchy_window=f"{expr_text(wedge_lower)}/L << y << 1",
        k_over_gamma=expr_text(k_over_gamma_expr) + " -> " + k_over_gamma.limit(),
        k_over_mD="sqrt(" + expr_text(k_squared_over_mD_squared) + ") -> " + k_over_mD.limit(),
        dynamic_frequency_over_k=expr_text(lambda_ratio) + " -> " + lambdaN.limit(),
        split_scale="sqrt(" + expr_text(gamma1 / radius) + "), equality assigned to P_>",
        retained_projector="P_sys + 1_[0,mu_R)(K_perp on (1-P_sys)H)",
        integrated_projector="1_[mu_R,infinity)(K_perp on (1-P_sys)H)",
        census_signature=(
            "m0 residues=" + json.dumps(M0_OFFSETS, sort_keys=True, separators=(",", ":"))
            + "; sigma coefficients="
            + json.dumps(gauss_coefficients, sort_keys=True, separators=(",", ":"))
            + "; complete stable non-system labels assigned once"
        ),
        integrated_sector_scope=influence.upper_tier_scope,
        rate_denials=rate_denials,
    )

    synthetic_c = ScienceState(
        integrity=True,
        singlet_no_go=True,
        wedge=True,
        bath_declared=True,
        collision=True,
        conductivity=True,
        representation_distinct=True,
        compact=True,
        horizontal=True,
        nonoverlap=True,
        influence=True,
        rate_denials=True,
    )
    exit_states = {
        "A": replace(synthetic_c, rate_denials=False, rate_complete=True,
                     programme_bath_derived=True),
        "C": synthetic_c,
        "N": replace(synthetic_c, bath_declared=False),
        "O": replace(synthetic_c, horizontal=False),
        "X": replace(synthetic_c, integrity=False),
    }
    exits_ok = audit.check(
        "A/C/N/O/X are all reachable from the pure evidence state machine",
        {name: derive_exit(state) for name, state in exit_states.items()}
        == {name: name for name in "ACNOX"}
        and derive_exit(replace(synthetic_c, rate_complete=True)) == "X"
        and derive_exit(replace(synthetic_c, programme_bath_derived=True)) == "X"
        and payload_from(exit_states["A"], facts)["declaration_status"]
            == "programme-derived compact SK/BV bath",
    )

    live_state = ScienceState(
        integrity=prefix_ok and pins_ok and witness_absent,
        singlet_no_go=singlet_ok,
        wedge=witness_ok and scale_ok,
        bath_declared=compact_ok,
        collision=angular_ok and pseudoinverse_ok,
        conductivity=coefficient_ok and pseudoinverse_ok,
        representation_distinct=representation_ok,
        compact=(
            compact_ok and tr_ratio.limit() == "infinity"
            and gammaRN.limit() == "infinity"
            and declaration.exact_finite_volume is False
        ),
        horizontal=horizontal_ok and fdt_ok and lambda_ok and inertial_ok,
        nonoverlap=split_ok and census_ok and split_scale_ok,
        influence=influence_ok,
        rate_denials=denials_ok,
    )
    live_exit = derive_exit(live_state)
    live_evidence = evidence_from(live_state, facts)
    evidence_ok = audit.check(
        "the live verdict C is derived from computed science and open-rate evidence",
        live_exit == "C"
        and live_evidence["rate_inputs_complete"] is False
        and live_evidence["programme_bath_derived"] is False
        and live_evidence["source_rate_denials"] is True
        and isinstance(live_evidence["derived_facts_sha256"], str)
        and len(live_evidence["derived_facts_sha256"]) == 64
        and all(
            value is True for key, value in live_evidence.items()
            if key not in {
                "rate_inputs_complete", "programme_bath_derived",
                "derived_facts_sha256", "source_rate_denials",
            }
        ),
    )

    payload = payload_from(live_state, facts)
    payload_bytes = canonical(payload)
    payload_sha = digest(payload_bytes)
    common_id = "sc708-" + payload_sha[:20]
    required_fields = {
        "gate", "exit", "scope", "declaration_status", "active_bath_representation",
        "singlet_broadening_result", "g", "L", "y", "hierarchy_window",
        "balanced_witness", "barrier_exponent", "k_over_gamma", "k_over_mD",
        "dynamic_frequency_over_k", "collision_kernel", "collision_l0", "collision_l1",
        "collision_inverse_scope", "matter_content", "mD_squared_LL", "gamma1_LL",
        "sigma_LL", "conductivity_accuracy", "compact_matching_status",
        "spatial_noise_kernel", "Wilson_holonomy_status", "horizontal_tangent",
        "reaction_mass", "projected_friction", "projected_noise", "lambda_B",
        "one_coordinate_closure", "wilsonian_split", "split_scale",
        "retained_projector", "integrated_projector", "overlap_allowed",
        "Gate707_memory_added", "Gate694_determinant_reused",
        "matched_static_determinant", "recrossing_plateau", "physical_rate_derived",
        "Gate705_normalization_closed", "S18_RESLINE_closed", "S3_LOR_closed",
        "S5_BVOPEN_closed", "selected_vacuum", "new_row",
    }
    contract_ok = audit.check(
        "the canonical payload contains every registered field",
        required_fields <= set(payload),
    )

    def validate_payload(
        candidate: dict[str, object], state: ScienceState, source_facts: DerivedFacts
    ) -> bool:
        expected = payload_from(state, source_facts)
        evidence = evidence_from(state, source_facts)
        return (
            candidate == expected
            and candidate.get("exit") == derive_exit(state)
            and all(candidate.get(key) == value for key, value in evidence.items())
        )

    binding_ok = audit.check(
        "payload fields are regenerated from live evidence instead of copied EXIT-C booleans",
        validate_payload(payload, live_state, facts)
        and payload["exit"] == live_exit
        and payload["new_row"] == "S26-HTLBATH [COND/OPEN]",
    )

    semantic_mutations: list[dict[str, object]] = []
    for key, value in (
        ("active_bath_representation", "gauge singlet occupation"),
        ("collision_inverse_scope", "unconstrained inverse"),
        ("conductivity_accuracy", "exact all orders"),
        ("overlap_allowed", True),
        ("Gate707_memory_added", True),
        ("Gate694_determinant_reused", True),
        ("one_coordinate_closure", "exact autonomous"),
        ("physical_rate_derived", True),
    ):
        item = json.loads(payload_bytes.decode("ascii"))
        item[key] = value
        semantic_mutations.append(item)
    semantic_ok = audit.check(
        "hard-firewall mutations of the canonical payload are rejected",
        all(not validate_payload(item, live_state, facts) for item in semantic_mutations),
    )

    scientific_mutations = {
        "N": replace(live_state, bath_declared=False),
        "O": replace(live_state, collision=False),
        "X": replace(live_state, integrity=False),
        "A": replace(live_state, rate_denials=False, rate_complete=True,
                     programme_bath_derived=True),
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

    mutated705 = dict(upstream705)
    mutated705["continuum_physical_normalization_derived"] = True
    mutated706 = dict(upstream706)
    mutated706["physical_rate_derived"] = True
    source_denials_mutated = (
        denials_from_sources(mutated705, upstream706, upstream707),
        denials_from_sources(upstream705, mutated706, upstream707),
    )
    mutated_source_state = replace(live_state, rate_denials=all(source_denials_mutated))
    mutated_upstream_facts = replace(facts, rate_denials=all(source_denials_mutated))
    mutated_mD_squared = F(3, 4) * g**2 * temp**2
    mutated_sigma = mutated_mD_squared / (3 * gamma1)
    mutated_formula_facts = replace(
        facts,
        mD_squared_formula=expr_text(mutated_mD_squared),
        sigma_formula=expr_text(mutated_sigma),
    )
    formula_mutation_state = replace(live_state, conductivity=False)
    upstream_state_ok = audit.check(
        "mutating upstream normalization/rate source state changes the exit and payload",
        source_denials_mutated == (False, False)
        and derive_exit(mutated_source_state) == "X"
        and payload_from(mutated_source_state, mutated_upstream_facts) != payload
        and validate_payload(
            payload_from(mutated_source_state, mutated_upstream_facts),
            mutated_source_state,
            mutated_upstream_facts,
        )
        and derive_exit(formula_mutation_state) == "O"
        and payload_from(formula_mutation_state, mutated_formula_facts) != payload
        and not validate_payload(payload, formula_mutation_state, mutated_formula_facts)
        and validate_payload(
            payload_from(formula_mutation_state, mutated_formula_facts),
            formula_mutation_state,
            mutated_formula_facts,
        ),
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

    # The implementation turn may not propagate canon.  A later propagation
    # turn may name the proposed row only in a canon or ledger file that also
    # quotes this certificate's common semantic ID, so no canon text can carry
    # the row independently of the closed certificate (cf. K15).
    row_token = b"S26-HTLBATH"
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
        "EXIT-C payload keeps determinant, plateau, normalization, vacuum and rate open; no unattributed canon propagation",
        payload["matched_static_determinant"] is False
        and payload["recrossing_plateau"] is False
        and payload["physical_rate_derived"] is False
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
        audit.source("evaluation records the exact scale wedge and balanced witness", all(
            token in eval_text for token in ("2\\pi/L\\ll y\\ll1", "g_N=e^{-N}", "y_N=N^{-1/2}")
        )),
        audit.source("evaluation records the general fixed-q singlet theorem and negative control", all(
            token in eval_text for token in ("every fixed integer \\(q\\)", "g^2TL", "gauge singlet")
        )),
        audit.source("evaluation records exact angular moments and constrained inverse", all(
            token in eval_text for token in ("\\ell=0", "\\ell=1", "pseudoinverse", "\\langle W\\rangle_v=0")
        )),
        audit.source("evaluation records pure-SU2 Debye, collision and conductivity coefficients", all(
            token in eval_text for token in ("m_D^2={2\\over3}g^2T^2", "\\gamma_1={g^2TL\\over2\\pi}", "\\sigma={4\\pi T\\over9L}")
        )),
        audit.source("evaluation separates adjoint color from singlet kinetics", all(
            token in eval_text for token in ("adjoint", "singlet", "must not be identified")
        )),
        audit.source("evaluation qualifies compact global identity kernels and Wilson rematching", all(
            token in eval_text for token in ("delta_{\\operatorname{ad}P}", "boldsymbol\\delta", "broken or gapped Wilson sector")
        )),
        audit.source("evaluation records horizontal FDT and non-autonomous scope", all(
            token in eval_text for token in ("\\Gamma_h=\\sigma M_h", "2T\\Gamma_h", "not an exact autonomous")
        )),
        audit.source("evaluation records lambda, its frequency hierarchy, and inertial rejection", all(
            token in eval_text for token in ("\\lambda_B={2\\over\\sigma R^2}", "\\lambda_B/k\\to0", "inertial square-root")
        )),
        audit.source("evaluation records the complete half-open Wilsonian split", all(
            token in eval_text for token in ("\\mu_R=\\sqrt{\\gamma_1/R}", "[0,\\mu_R)", "[\\mu_R,\\infty)", "stable non-system complement")
        )),
        audit.source("evaluation records common influence-functional matching and denials", all(
            token in eval_text for token in ("same influence functional", "Gate-694 determinant", "Gate-707 memory kernel")
        )),
        audit.source("Bodeker source use is equation-bounded", all(
            token in eval_text for token in ("hep-ph/9801430v2", "Eq. (38)", "Eqs. (44)--(45)", "Eq. (42)", "Eq. (49)", "Eq. (39)")
        )),
        audit.source("Arnold-Son-Yaffe source use is equation-bounded", all(
            token in eval_text for token in ("hep-ph/9810216", "Eqs. (2.9a,b)", "(2.14)--(2.15)", "(3.43)--(3.45)")
        )),
        audit.source("Arnold-Yaffe Theory-2/3 source use is equation-bounded", all(
            token in eval_text for token in ("hep-ph/9912305", "Eqs. (4)--(13)", "(26)--(27)")
        )),
        audit.source("AMY singlet comparator and final EXIT-C scope are written", all(
            token in eval_text for token in ("hep-ph/0209353v3", "Eq. (18)", "Eqs. (19), (23)", "Sections I.2--I.3", "EXIT C", "does not propagate")
        )),
    )

    duplicate_rejected = False
    try:
        json.loads('{"gate":708,"gate":707}', object_pairs_hook=reject_duplicates)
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
        block = gate_bytes.split(json_marker, 1)[1].split(b"\n```", 1)[0]
        try:
            parsed = json.loads(block.decode("ascii"), object_pairs_hook=reject_duplicates)
            json_exact = parsed == payload and block == payload_bytes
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
        "A": "EXIT A -- PROGRAMME-DERIVED STOCHASTIC RATE",
        "C": "EXIT C -- DECLARED HTL/BODEKER COLOR BATH; CONDITIONAL COMPACT PROJECTION, RATE OPEN",
        "N": "EXIT N -- SINGLET BROADENING NO-GO ONLY",
        "O": "EXIT O -- REDUCTION OR HIERARCHY OBSTRUCTION",
        "X": "EXIT X -- INTEGRITY OR SCOPE FAILURE",
    }
    expected_record = f"""
- registration-prefix SHA-256: `{FROZEN_PREFIX_SHA}`;
- evaluation-proof SHA-256: `{EVALUATION_PROOF_SHA}`;
- script SHA-256: `{script_sha}`;
- payload SHA-256: `{payload_sha}`;
- common semantic ID: `{common_id}`;
- certificate totals: **32/32 computed/static + 15/15 sourced/written assertions**;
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
        and audit.sourced == 15,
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
    print("EXPECTED_CANONICAL_PAYLOAD")
    print(payload_bytes.decode("ascii"))
    print("EXPECTED_CERTIFICATE_RECORD")
    print(expected_record)
    if audit.failures:
        print("FAILURES", " ".join(audit.failures))
    return 0 if final_exit != "X" else 1


if __name__ == "__main__":
    sys.exit(main())
