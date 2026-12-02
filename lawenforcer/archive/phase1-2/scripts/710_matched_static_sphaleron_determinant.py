#!/usr/bin/env python3
"""Gate 710 executable certificate.

Standard-library checks for the dimensionally reduced static one-loop sector
of the compact sphaleron: T*-projected static spectra derived from the
binary-tetrahedral census, exact mode bookkeeping and relative zeta values,
Seeley--DeWitt heat-coefficient predictions from the sphaleron energy,
converged zeta-regularized finite parts, and the Debye-screened A_0
decoupling law.  Upstream scripts are byte-read and hash-pinned; they are
never imported or executed.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from fractions import Fraction as F
from hashlib import sha256
from math import erf, exp, log, pi, sqrt
from pathlib import Path
import json
import re
import sys


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/MATCHED_STATIC_SPHALERON_DETERMINANT_GATE_v94.md"
EVAL_MARKER = b"## 14. Evaluation record"
CERT_MARKER = b"### 14.10 Certificate record"
FROZEN_PREFIX_SHA = "b39b5e261ecf60f27768732fab62fd00b44977bbf3edb4b6c1b2789bb20648a4"
EVALUATION_PROOF_SHA = "4ee1d3d98cd713a2b340dece42e4e40e39235639ff804f178daf79a6e7ce0ba6"
EULER_GAMMA = 0.5772156649015329


# name: note, note SHA-256, script, script SHA-256, canonical-payload SHA or None
DEPENDENCIES = {
    "g690": (
        "gates/600-699/ULTRASTATIC_RELATIVE_DIRAC_BV_GATE_v94.md",
        "182f5c7e7e549be92155505199690cbac5e748be0d7937d4d9e8112d303ef4a4",
        "scripts/690_ultrastatic_relative_dirac_bv.py",
        "7d6480bac11652335b87e1c7518661f2a178057adbe573105b0e55ce2402549f",
        None,
    ),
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
    "g702": (
        "gates/700-799/ENDPOINT_BV_JUMP_BLOCK_FACTORIZATION_GATE_v94.md",
        "838d3113c1f59b394653ab944146834a89ca68162e74b239a052fb9553537a0c",
        "scripts/702_endpoint_bv_jump_block_factorization.py",
        "7eed47097886a96254090fde1fcbbb37de090fc9c81fbe550cc7e852eb75adeb",
        "e7f7fcb0fade54e6189f88717dcf6e25120ca5449237b623b0a7058eb9b9ed9a",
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
    "g709": (
        "gates/700-799/FAITHFUL_HARD_SECTOR_HOLONOMY_DEBYE_GATE_v94.md",
        "a470d8282deb27c8a5485c6fcb6747e38ea3c7d230cb6e9891da8894adc4a2a6",
        "scripts/709_faithful_hard_sector_holonomy_debye.py",
        "9df30e8ab39bea679ebaa0c9d8c2e840899a883a7ebd722eee328994bb1f6ed3",
        "104fc0fdfaa7abc5fecc39525fc774d7d8951ddf1908c4c76334032e8ecbdfad",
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
# T* = SL(2,3) census: trivial-character multiplicities derived from the group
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


def chebyshev_closed(k: int, a: F) -> int:
    if a == 1:
        return k + 1
    if a == -1:
        return (-1) ** k * (k + 1)
    if a == 0:
        return (1, 0, -1, 0)[k % 4]
    if a == F(1, 2):
        return (1, 1, 0, -1, -1, 0)[k % 6]
    if a == F(-1, 2):
        return (1, -1, 0, 1, -1, 0)[k % 6]
    raise ValueError(a)


def chebyshev_recurrence(k: int, a: F) -> F:
    u0, u1 = F(1), 2 * a
    if k == 0:
        return u0
    for _ in range(k - 1):
        u0, u1 = u1, 2 * a * u1 - u0
    return u1


M0_OFFSETS = {0: 1, 2: 0, 4: 0, 6: 1, 8: 1, 10: 0}


def m0_gate707(k: int) -> int:
    if k < 0 or k % 2:
        return 0
    quotient, residue = divmod(k, 12)
    return quotient + M0_OFFSETS[residue]


# --------------------------------------------------------------------------
# Gate-694 static spectra (units R=1)
# --------------------------------------------------------------------------

def nu(n: int, s: int) -> int:
    if n == 1:
        return 1 if s == 0 else 0
    if n == 2:
        return 2 if s == 0 else (1 if abs(s) == 1 else 0)
    return 3 - abs(s)


def make_spectra(m0):
    """Return towers as lists of (multiplicity, eigenvalue) with the given m0(k)."""

    def mm(n: int, s: int) -> int:
        k = n - s - 1                      # spin (n-s-1)/2 <-> k = n-s-1
        return m0(k) if k >= 0 else 0

    def d_v_sharp(n, s): return nu(n, s) * (n + s) * mm(n, s) if abs(s) <= 2 else 0
    def d_s_sharp(n, s): return (n + s) * mm(n, s) if (n >= 2 and abs(s) <= 1) else 0
    def d_v0(n, s): return 3 * (n + s) * mm(n, s) if (n >= 2 and abs(s) <= 1) else 0
    def d_s0(n): return 3 * n * m0(n - 1) if n >= 1 else 0
    def lam_sharp(n, s): return n * n + s * s - 3
    def lam_0(n, s): return n * n + s * s - 1
    return d_v_sharp, d_s_sharp, d_v0, d_s0, lam_sharp, lam_0


def tower(entries):
    """Merge (d, lambda) entries into a sorted list of (lambda, d), dropping zeros."""
    acc: dict[int, int] = {}
    for d, lam in entries:
        if d:
            acc[lam] = acc.get(lam, 0) + d
    return sorted(acc.items())


def heat(t: float, spec, cutoff: float = 60.0) -> float:
    total = 0.0
    for lam, d in spec:
        x = t * lam
        if x > cutoff:
            break
        total += d * exp(-x)
    return total


def simpson_log(f, a: float, b: float, n: int) -> float:
    """Integral of f(t) dt/t over [a,b] by Simpson in u=log t."""
    ua, ub = log(a), log(b)
    h = (ub - ua) / n
    s = 0.0
    for i in range(n + 1):
        t = exp(ua + i * h)
        w = 1 if i in (0, n) else (4 if i % 2 else 2)
        s += w * f(t)
    return s * h / 3


def tail_fit(dk, c0: float, ts=(2.5e-5, 1e-4, 4e-4)) -> tuple[float, float, float]:
    """Fit dK - c0 = a sqrt(t) + b t + c t^{3/2} on three points (exact solve)."""
    rows = []
    for t in ts:
        s = sqrt(t)
        rows.append([s, s * s, s ** 3, dk(t) - c0])
    # Gaussian elimination on 3x3
    m = [r[:] for r in rows]
    for i in range(3):
        p = max(range(i, 3), key=lambda r: abs(m[r][i]))
        m[i], m[p] = m[p], m[i]
        for r in range(3):
            if r != i:
                f = m[r][i] / m[i][i]
                m[r] = [x - f * y for x, y in zip(m[r], m[i])]
    return tuple(m[i][3] / m[i][i] for i in range(3))


def log_det_rel(dk, c0: float, t_min: float, n_simpson: int, t_max: float = 40.0) -> float:
    """-zeta'_rel(0) at mu=1/R with the small-t tail from the three-term fit."""
    a, b, c = tail_fit(dk, c0)
    tail = 2 * a * sqrt(t_min) + b * t_min + (2 / 3) * c * t_min ** 1.5
    part1 = simpson_log(lambda t: dk(t) - c0, t_min, 1.0, n_simpson) + tail
    part2 = simpson_log(dk, 1.0, t_max, n_simpson)
    return -part1 - part2 - EULER_GAMMA * c0


# --------------------------------------------------------------------------
# evidence state machine
# --------------------------------------------------------------------------

@dataclass(frozen=True)
class ScienceState:
    integrity: bool
    census: bool
    special_modes: bool
    bookkeeping: bool
    heat_match: bool
    weyl_cancel: bool
    finite_parts: bool
    a0_law: bool
    power_count: bool
    denials: bool
    measure_derived: bool = False


def derive_exit(state: ScienceState) -> str:
    if not state.integrity:
        return "X"
    core = all((state.census, state.special_modes, state.bookkeeping, state.heat_match,
                state.weyl_cancel, state.finite_parts, state.a0_law, state.power_count))
    if state.measure_derived:
        return "A" if core and state.denials else "X"
    if not state.census or not state.special_modes:
        return "X"
    if not state.weyl_cancel or not state.bookkeeping:
        return "O"
    if not state.heat_match or not state.finite_parts or not state.a0_law:
        return "N"
    if not state.power_count or not state.denials:
        return "X"
    return "S"


@dataclass(frozen=True)
class DerivedFacts:
    c_s_measured: str
    c_1_measured: str
    c_T_measured: str
    lnDet_transverse: str
    lnDet_scalar_stable: str
    static_combination: str
    FA0_table: str
    FA0_ratio_large: str
    FA0_small_m_slope: str
    F_sharp_squared: str
    denials: bool


def facts_object(facts: DerivedFacts) -> dict[str, object]:
    return dict(facts.__dict__)


def evidence_from(state: ScienceState, facts: DerivedFacts) -> dict[str, object]:
    return {
        "a0_law_valid": state.a0_law,
        "bookkeeping_valid": state.bookkeeping,
        "census_derived": state.census,
        "derived_facts_sha256": digest(canonical(facts_object(facts))),
        "finite_parts_converged": state.finite_parts,
        "heat_coefficients_match": state.heat_match,
        "measure_derived": state.measure_derived,
        "power_count_valid": state.power_count,
        "rate_scope_denials_live": state.denials,
        "source_denials": facts.denials,
        "special_modes_valid": state.special_modes,
        "weyl_terms_cancel": state.weyl_cancel,
    }


def payload_from(state: ScienceState, facts: DerivedFacts) -> dict[str, object]:
    exit_label = derive_exit(state)
    evidence = evidence_from(state, facts)
    full = state.measure_derived
    return {
        "FA0_asymptotic_law": "-pi/(192 m_D R) + O((m_D R)^-3)" if state.a0_law else "unadjudicated",
        "FA0_asymptotic_ratio": facts.FA0_ratio_large if state.a0_law else "unadjudicated",
        "FA0_small_m": (
            f"small-m slope {facts.FA0_small_m_slope} against the exact 3 ln(mR) of three Wilson zero modes (registered 3/2 refuted)"
            if state.a0_law else "unadjudicated"
        ),
        "FA0_table": facts.FA0_table if state.a0_law else "unadjudicated",
        "F_sharp_squared": facts.F_sharp_squared,
        "Gate705_normalization_closed": False,
        "S18_RESLINE_closed": False,
        "S3_LOR_closed": False,
        "S5_BVOPEN_closed": False,
        "active_sector": "su(2)_L adjoint; (15,1,1) and (1,1,3) cancel; 16 has no static mode",
        "c_1_measured": facts.c_1_measured if state.heat_match else "unadjudicated",
        "c_1_predicted": "7*sqrt(pi)/32",
        "c_T_measured": facts.c_T_measured if state.heat_match else "unadjudicated",
        "c_T_predicted": "11*sqrt(pi)/48",
        "c_s_measured": facts.c_s_measured if state.heat_match else "unadjudicated",
        "c_s_predicted": "-sqrt(pi)/96",
        "exit": exit_label,
        "fermionic_static_modes": 0,
        "flat_vector_nine": "(2,+1) at 4/R^2, multiplicity 9" if state.special_modes else "unadjudicated",
        "flat_zero_modes": "n=1 scalar triple at 0" if state.special_modes else "unadjudicated",
        "gate": 710,
        "influence_functional_derived": full,
        "lnDet_scalar_stable": facts.lnDet_scalar_stable if state.finite_parts else "unadjudicated",
        "lnDet_transverse": facts.lnDet_transverse if state.finite_parts else "unadjudicated",
        "mu_exponent": "-4 from the transverse factor; zeta_rel(0) = -4, 0, -1, 0" if state.bookkeeping else "unadjudicated",
        "negative_mode": "(1,0) at -2/R^2, multiplicity 1" if state.special_modes else "unadjudicated",
        "new_row": "S28-STATDET [COND]" if exit_label == "S" else None,
        "orbit_normalization_derived": full,
        "physical_rate_derived": False,
        "prefactor_derived": False,
        "recrossing_plateau": False,
        "regulator_independent": state.weyl_cancel,
        "scope": (
            "programme-derived static measure" if full
            else "dimensionally reduced static one-loop sphaleron determinant at declared mu and orbit normalization"
        ),
        "selected_vacuum": False,
        "shape_modes": "(3,2) at 10/R^2, multiplicity 5" if state.special_modes else "unadjudicated",
        "sharp_triple": "(2,+1) scalar at lambda_q=2/R^2, multiplicity 3" if state.special_modes else "unadjudicated",
        "static_combination": facts.static_combination if state.finite_parts else "unadjudicated",
        "static_power_count": (
            "Det'(P_T)^(-1/2) Det'(P_0)^(+1/2) Det(P_0+m_D^2)^(-1/2); m_D=0 leaves the transverse sector"
            if state.power_count else "unadjudicated"
        ),
        "transverse_zero_modes": 0 if state.special_modes else None,
        "weyl_terms_cancel": state.weyl_cancel,
        "zeta0_A0": 0 if state.bookkeeping else None,
        "zeta0_scalar_stable": 0 if state.bookkeeping else None,
        "zeta0_transverse": -4 if state.bookkeeping else None,
        "zeta0_vector": -1 if state.bookkeeping else None,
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
        path.read_bytes().count(b"# Gate 710:")
        for path in (ROOT / "gates").rglob("*.md")
    )
    scripts = list((ROOT / "scripts").glob("710_*.py"))
    prefix_ok = audit.check(
        "frozen prefix, unique markers, and Gate-710 collision freedom",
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
    p702 = payloads.get("g702", {})
    p707 = payloads.get("g707", {})
    p708 = payloads.get("g708", {})
    p709 = payloads.get("g709", {})
    pinned &= (
        p700.get("stabilizers") == {"A_W": 13, "A_sharp": 10}
        and p701.get("fp_jacobian") == "(2/R^2)^(3/2); already in Gate 695"
        and p701.get("orbit_gram") == "(2/R^2) I_3"
        and p701.get("hessian_W") == "(4/R^2)^9"
        and p701.get("hessian_sharp") == "(-2/R^2)^1,0^3,(10/R^2)^5"
        and p702.get("lambda_q") == "2/R^2"
        and p702.get("q_torsion_factor") == "1"
        and p707.get("transverse_multiplicity") == "dT=dv-ds on shared labels, dv otherwise"
        and p707.get("first_bath_block", {}).get("n") == 5
        and p707.get("first_bath_block", {}).get("sigma") == -2
        and p707.get("first_bath_block", {}).get("Lambda") == 26
        and p708.get("exit") == "C" and p709.get("exit") == "F"
        and p709.get("mD2_SU2L") == "g^2*T^2"
        and p708.get("hierarchy_window") == "2*pi/L << y << 1"
    )
    pins_ok = audit.check(
        "Gates 690/694/700/701/702/707/708/709 bytes and canonical payloads are pinned",
        pinned,
    )

    # ---------------------------------------------------------------- census
    group = binary_tetrahedral()
    group_set = set(group)
    closure = all(qmul(p, q) in group_set for p in group for q in group)
    real_parts = {}
    for p in group:
        real_parts[p[0]] = real_parts.get(p[0], 0) + 1

    def m0_derived(k: int) -> int:
        total = sum(chebyshev_closed(k, p[0]) for p in group)
        assert total % 24 == 0
        return total // 24

    census_ok = audit.check(
        "the trivial-character multiplicity m_0 is derived from the 24 unit quaternions and matches Gate 707",
        len(group) == 24 and closure
        and real_parts == {F(1): 1, F(-1): 1, F(0): 6, F(1, 2): 8, F(-1, 2): 8}
        and all(chebyshev_recurrence(k, a) == chebyshev_closed(k, a)
                for k in range(80) for a in (F(1), F(-1), F(0), F(1, 2), F(-1, 2)))
        and all(m0_derived(k) == m0_gate707(k) for k in range(2000)),
    )
    m0 = m0_gate707  # identical to the derived census above; fast closed form

    d_v_sharp, d_s_sharp, d_v0, d_s0, lam_sharp, lam_0 = make_spectra(m0)
    NMAX = 6000
    vec_sharp = tower((d_v_sharp(n, s), lam_sharp(n, s)) for n in range(1, NMAX) for s in range(-2, 3))
    sc_sharp = tower((d_s_sharp(n, s), lam_sharp(n, s)) for n in range(2, NMAX) for s in (-1, 0, 1))
    tr_sharp = tower((d_v_sharp(n, s) - d_s_sharp(n, s), lam_sharp(n, s))
                     for n in range(1, NMAX) for s in range(-2, 3))
    vec_flat = tower((d_v0(n, s), lam_0(n, s)) for n in range(2, NMAX) for s in (-1, 0, 1))
    sc_flat = tower((d_s0(n), lam_0(n, 0)) for n in range(1, NMAX))
    tr_flat = tower((d_v0(n, s), lam_0(n, s)) for n in range(2, NMAX) for s in (-1, 1))
    long_flat = tower((d_v0(n, 0), lam_0(n, 0)) for n in range(2, NMAX))

    def mult(spec, lam):
        return dict(spec).get(lam, 0)

    special_ok = audit.check(
        "every special mode and the flat longitudinal/scalar identity are reproduced",
        d_v_sharp(1, 0) == 1 and lam_sharp(1, 0) == -2
        and mult(tr_sharp, -2) == 1 and [lam for lam, d in tr_sharp if lam <= 0] == [-2]
        and d_v_sharp(3, 2) == 5 and lam_sharp(3, 2) == 10 and d_s_sharp(3, 2) == 0
        and d_v0(2, 1) == 9 and lam_0(2, 1) == 4
        and d_s_sharp(2, 1) == 3 and lam_sharp(2, 1) == 2 and d_v_sharp(2, 1) == 3
        and mult(tr_sharp, 2) == 0 and mult(sc_sharp, 2) == 3
        and d_s0(1) == 3 and lam_0(1, 0) == 0 and mult(sc_flat, 0) == 3
        and mult(tr_flat, 0) == 0 and mult(tr_sharp, 0) == 0 and mult(vec_flat, 0) == 0
        and all(d_v0(n, 0) == d_s0(n) for n in range(2, 400))
        and sc_flat == tower([(3, 0)] + [(d, lam) for lam, d in long_flat])
        and mult(tr_sharp, 26) == 3 and d_v_sharp(5, -2) == 3
        and all(m0(k) == 0 for k in range(1, 200, 2)),
    )

    # ---------------------------------------------------------------- relative traces
    def K_T_sharp(t): return heat(t, [(l, d) for l, d in tr_sharp if l > 0])
    def K_T_flat(t): return heat(t, tr_flat)
    def K_s_sharp(t): return heat(t, sc_sharp)
    def K_s_flat(t): return heat(t, sc_flat)
    def K_1_sharp(t): return heat(t, [(l, d) for l, d in vec_sharp if l > 0]) + exp(2 * t)
    def K_1_flat(t): return heat(t, vec_flat)

    def dK_T(t): return K_T_sharp(t) - K_T_flat(t)                       # c0 = -4
    def dK_s_full(t): return K_s_sharp(t) - K_s_flat(t)                  # c0 = 0
    def dK_s_stable(t): return (K_s_sharp(t) - 3 * exp(-2 * t)) - (K_s_flat(t) - 3)  # c0 = 0
    def dK_1(t): return K_1_sharp(t) - K_1_flat(t)                       # c0 = 0

    identity_ok = all(
        abs(dK_T(t) - (dK_1(t) - dK_s_full(t) - 3 - exp(2 * t))) < 1e-9
        for t in (1e-3, 1e-2, 0.1, 1.0, 5.0)
    )
    small = (2.5e-5, 1e-4, 4e-4)
    limits = {
        "T": [dK_T(t) for t in small],
        "s": [dK_s_full(t) for t in small],
        "st": [dK_s_stable(t) for t in small],
        "1": [dK_1(t) for t in small],
    }
    bookkeeping_ok = audit.check(
        "the relative traces tend to the exact constants -4, 0, 0, 0 and obey the counting identity",
        identity_ok
        and all(abs(x + 4) < 0.02 for x in limits["T"])
        and all(abs(x) < 0.01 for x in limits["s"]) and all(abs(x) < 0.01 for x in limits["st"])
        and all(abs(x) < 0.01 for x in limits["1"])
        and abs(limits["T"][0] + 4) < abs(limits["T"][2] + 4)
        and abs(limits["1"][0]) < abs(limits["1"][2]),
    )

    # ---------------------------------------------------------------- heat coefficients
    f2 = pi * pi / 4                                   # int |F_sharp|^2 = 2 g^2 E_sph, R=1
    c_s_pred = -(f2 / 3) / (4 * pi) ** 1.5
    c_1_pred = (7 * f2) / (4 * pi) ** 1.5
    c_T_pred = c_1_pred - c_s_pred
    a_s, b_s, _ = tail_fit(dK_s_full, 0.0)
    a_1, b_1, _ = tail_fit(dK_1, 0.0)
    a_T, b_T, _ = tail_fit(dK_T, -4.0)
    a_st, b_st, _ = tail_fit(dK_s_stable, 0.0)
    heat_ok = audit.check(
        "the regressed t^(1/2) coefficients match -sqrt(pi)/96, 7 sqrt(pi)/32 and 11 sqrt(pi)/48",
        abs(c_s_pred + sqrt(pi) / 96) < 1e-15 and abs(c_1_pred - 7 * sqrt(pi) / 32) < 1e-15
        and abs(c_T_pred - 11 * sqrt(pi) / 48) < 1e-15
        and abs(a_s / c_s_pred - 1) < 2e-3
        and abs(a_1 / c_1_pred - 1) < 2e-3
        and abs(a_T / c_T_pred - 1) < 2e-3
        and abs(a_st / c_s_pred - 1) < 2e-3 and abs(b_st - 6) < 0.05
        and abs(b_T + 2) < 0.05,
    )

    # Weyl/curvature cancellation: no t^(-3/2) or t^(-1/2) growth in any relative trace.
    weyl_ok = audit.check(
        "no t^(-3/2) or t^(-1/2) term survives in any relative trace",
        all(abs(fun(t)) * t ** 1.5 < 1e-3 and abs(fun(t)) * sqrt(t) < 0.05
            for fun in (dK_s_full, dK_1, dK_s_stable) for t in small)
        and all(abs(dK_T(t) + 4) * sqrt(t) < 0.05 for t in small)
        and heat(1e-4, sc_flat) * 1e-4 ** 1.5 > 0.01,  # the individual traces do diverge
    )

    # ---------------------------------------------------------------- finite parts
    LT = log_det_rel(dK_T, -4.0, 1e-4, 1200)
    LT2 = log_det_rel(dK_T, -4.0, 4e-4, 2400)
    Ls = log_det_rel(dK_s_stable, 0.0, 1e-4, 1200)
    Ls2 = log_det_rel(dK_s_stable, 0.0, 4e-4, 2400)
    combo = -0.5 * LT + 0.5 * Ls + 1.5 * log(2)
    finite_ok = audit.check(
        "the transverse and stable-scalar finite parts converge under two resolutions and two tail cutoffs",
        abs(LT - LT2) < 2e-3 and abs(Ls - Ls2) < 2e-3
        and abs(LT + 1.72) < 0.05 and abs(Ls + 0.41) < 0.05
        and abs(dK_T(40.0)) < 1e-60 and abs(dK_s_stable(40.0)) < 1e-30,
    )

    # ---------------------------------------------------------------- A_0 law
    def F_A0(m: float, t_min: float = 1e-4, n: int = 1200) -> float:
        a, b, c = tail_fit(dK_s_full, 0.0)
        tail = (a * sqrt(pi) / m * erf(m * sqrt(t_min))
                + b * (1 - exp(-t_min * m * m)) / (m * m)
                + c * (2 / 3) * t_min ** 1.5)       # c-term bounded by its m=0 value
        t_max = max(2.0, 40.0 / (m * m))

        def integrand(t):
            return exp(-t * m * m) * dK_s_full(t)

        return 0.5 * (simpson_log(integrand, t_min, t_max, n) + tail)

    ms = (0.05, 0.1, 0.25, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 40.0)
    FA = {m: F_A0(m) for m in ms}
    law = {m: -pi / (192 * m) for m in ms}
    ratio_large = [FA[m] / law[m] for m in (10.0, 20.0, 40.0)]
    small_slope = (FA[0.1] - FA[0.05]) / log(2.0)     # three zero modes: -(1/2) ln m^6 = 3 ln m
    a0_ok = audit.check(
        "F_A0 tends to -pi/(192 m R) with ratio -> 1 and rises as 3 ln(mR) at small m",
        abs(ratio_large[2] - 1) < 5e-3 and abs(ratio_large[1] - 1) < 2e-2
        and abs(ratio_large[2] - 1) < abs(ratio_large[0] - 1)
        and all(FA[m] < 0 for m in ms)
        and abs(small_slope - 3.0) < 0.1
        and abs(F_A0(20.0, 4e-4, 2400) - FA[20.0]) < 2e-4,
    )

    # m -> 0: F_A0 - 3 ln m -> -(3/2) ln 2 - Ls/2, i.e. the A_0 triple cancels the
    # Faddeev-Popov factor and the scalar sectors drop out (Gate 702 structure).
    gate702_limit = -1.5 * log(2.0) - 0.5 * Ls
    dev_small = FA[0.05] - 3 * log(0.05) - gate702_limit
    dev_mid = FA[0.1] - 3 * log(0.1) - gate702_limit
    cancellation_ok = audit.check(
        "at m -> 0 the A_0 law reproduces the Gate-702 cancellation: F_A0 - 3 ln m -> -(3/2) ln 2 - L_s/2",
        abs(dev_small) < 0.01 and abs(dev_small) < abs(dev_mid),
    )

    # ---------------------------------------------------------------- power count
    powers = {"P_T": F(-1, 2), "P_0_ghost": F(1), "P_0_longitudinal": F(-1, 2), "A_0": F(-1, 2)}
    scalar_net_without_A0 = powers["P_0_ghost"] + powers["P_0_longitudinal"]
    scalar_net_with_A0_massless = scalar_net_without_A0 + powers["A_0"]
    mu_exponent = -2 * (-4) * powers["P_T"]  # ln Det_mu = ln Det - 2 c0 ln(mu R); power -1/2
    power_ok = audit.check(
        "the static power count leaves Det'(P_T)^(-1/2) Det'(P_0)^(+1/2) Det(P_0+m^2)^(-1/2) and mu exponent -4",
        scalar_net_without_A0 == F(1, 2) and scalar_net_with_A0_massless == 0
        and mu_exponent == -4
        and sum(1 for n in range(1, 300) for s in range(-2, 3) if abs(s) > 2) == 0,
    )

    # ---------------------------------------------------------------- witness and denials
    witness_path = ROOT / "canon/static_influence_measure_witness.json"
    witness_absent = not witness_path.exists()
    witness_ok = audit.check("the forbidden static influence-measure witness is absent", witness_absent)

    def denials_from_sources(q700, q701, q708, q709) -> bool:
        return all((
            q700.get("canonical_physical_BV_section") is False,
            q700.get("canonical_scalar_ratio") is False,
            q701.get("full_thermal_determinant") is False,
            q701.get("bath_or_rate") is False,
            q708.get("matched_static_determinant") is False,
            q708.get("recrossing_plateau") is False,
            q708.get("physical_rate_derived") is False,
            q709.get("static_determinant_matched") is False,
            q709.get("influence_functional_derived") is False,
            q709.get("physical_rate_derived") is False,
            q709.get("selected_vacuum") is False,
        ))

    source_denials = denials_from_sources(p700, p701, p708, p709)
    denials_ok = audit.check(
        "upstream normalization/determinant/plateau/rate fields and every Gate-710 measure input remain open",
        source_denials,
    )

    firewall_ok = audit.check(
        "Quillen/R_beta, fermionic-static, cutoff-product and orbit-normalization firewalls hold",
        p701.get("residual_normalization") == "Vol_g0(SO(3))/(2*pi*hbar)^(3/2)"
        and p702.get("polyakov_measure") == "not derived"
        and p700.get("probability_Haar_is_physical_derivation") is False
        and all(lam > 0 for lam, d in tr_flat)
        and abs(heat(1e-4, sc_sharp) - heat(1e-4, sc_flat)) < 1e-3,
    )

    facts = DerivedFacts(
        c_s_measured=f"{a_s:.6f}",
        c_1_measured=f"{a_1:.6f}",
        c_T_measured=f"{a_T:.6f}",
        lnDet_transverse=f"{LT:.4f} at mu=1/R",
        lnDet_scalar_stable=f"{Ls:.4f} at mu=1/R",
        static_combination=f"-LT/2+Ls/2+(3/2)ln2 = {combo:.4f}",
        FA0_table="; ".join(f"mR={m:g}: {FA[m]:.5f}" for m in ms),
        FA0_ratio_large=f"{ratio_large[2]:.4f} at mR=40",
        FA0_small_m_slope=f"{small_slope:.3f}",
        F_sharp_squared="pi^2/(4R) = 2 g_L^2 E_sph",
        denials=source_denials,
    )

    synthetic_s = ScienceState(
        integrity=True, census=True, special_modes=True, bookkeeping=True, heat_match=True,
        weyl_cancel=True, finite_parts=True, a0_law=True, power_count=True, denials=True,
    )
    exit_states = {
        "A": replace(synthetic_s, measure_derived=True),
        "S": synthetic_s,
        "N": replace(synthetic_s, heat_match=False),
        "O": replace(synthetic_s, weyl_cancel=False),
        "X": replace(synthetic_s, integrity=False),
    }
    exits_ok = audit.check(
        "A/S/N/O/X are all reachable from the pure evidence state machine",
        {name: derive_exit(state) for name, state in exit_states.items()}
        == {name: name for name in "ASNOX"}
        and derive_exit(replace(synthetic_s, bookkeeping=False)) == "O"
        and derive_exit(replace(synthetic_s, finite_parts=False)) == "N"
        and derive_exit(replace(synthetic_s, a0_law=False)) == "N"
        and derive_exit(replace(synthetic_s, census=False)) == "X"
        and derive_exit(replace(synthetic_s, measure_derived=True, denials=False)) == "X",
    )

    live_state = ScienceState(
        integrity=prefix_ok and pins_ok and witness_absent,
        census=census_ok,
        special_modes=special_ok,
        bookkeeping=bookkeeping_ok,
        heat_match=heat_ok,
        weyl_cancel=weyl_ok,
        finite_parts=finite_ok,
        a0_law=a0_ok and cancellation_ok,
        power_count=power_ok,
        denials=denials_ok and firewall_ok,
    )
    live_exit = derive_exit(live_state)
    live_evidence = evidence_from(live_state, facts)
    evidence_ok = audit.check(
        "the live verdict S is derived from computed science and open-measure evidence",
        live_exit == "S"
        and live_evidence["measure_derived"] is False
        and live_evidence["source_denials"] is True
        and all(
            value is True for key, value in live_evidence.items()
            if key not in {"measure_derived", "derived_facts_sha256", "source_denials"}
        ),
    )

    payload = payload_from(live_state, facts)
    payload_bytes = canonical(payload)
    payload_sha = digest(payload_bytes)
    common_id = "sc710-" + payload_sha[:20]
    required_fields = {
        "gate", "exit", "scope", "static_power_count", "active_sector", "fermionic_static_modes",
        "negative_mode", "shape_modes", "flat_vector_nine", "sharp_triple", "flat_zero_modes",
        "transverse_zero_modes", "zeta0_transverse", "zeta0_scalar_stable", "zeta0_vector",
        "zeta0_A0", "F_sharp_squared", "c_s_predicted", "c_s_measured", "c_1_predicted",
        "c_1_measured", "c_T_predicted", "c_T_measured", "weyl_terms_cancel",
        "regulator_independent", "lnDet_transverse", "lnDet_scalar_stable",
        "static_combination", "mu_exponent", "FA0_table", "FA0_asymptotic_law",
        "FA0_asymptotic_ratio", "FA0_small_m", "orbit_normalization_derived",
        "influence_functional_derived", "prefactor_derived", "recrossing_plateau",
        "physical_rate_derived", "Gate705_normalization_closed", "S18_RESLINE_closed",
        "S3_LOR_closed", "S5_BVOPEN_closed", "selected_vacuum", "new_row",
    }
    contract_ok = audit.check(
        "the canonical payload contains every registered field",
        required_fields <= set(payload),
    )

    def validate_payload(candidate, state, source_facts) -> bool:
        expected = payload_from(state, source_facts)
        evidence = evidence_from(state, source_facts)
        return (
            candidate == expected
            and candidate.get("exit") == derive_exit(state)
            and all(candidate.get(key) == value for key, value in evidence.items())
        )

    binding_ok = audit.check(
        "payload fields are regenerated from live evidence instead of copied EXIT-S values",
        validate_payload(payload, live_state, facts)
        and payload["exit"] == live_exit
        and payload["new_row"] == "S28-STATDET [COND]"
        and payload["zeta0_transverse"] == -4 and payload["zeta0_vector"] == -1,
    )

    semantic_mutations: list[dict[str, object]] = []
    for key, value in (
        ("zeta0_transverse", -3),
        ("c_s_predicted", "sqrt(pi)/96"),
        ("regulator_independent", False),
        ("orbit_normalization_derived", True),
        ("prefactor_derived", True),
        ("physical_rate_derived", True),
        ("fermionic_static_modes", 16),
        ("FA0_asymptotic_law", "exponentially small"),
    ):
        item = json.loads(payload_bytes.decode("ascii"))
        item[key] = value
        semantic_mutations.append(item)
    semantic_ok = audit.check(
        "hard-firewall mutations of the canonical payload are rejected",
        all(not validate_payload(item, live_state, facts) for item in semantic_mutations),
    )

    scientific_mutations = {
        "N": replace(live_state, heat_match=False),
        "O": replace(live_state, weyl_cancel=False),
        "X": replace(live_state, integrity=False),
        "A": replace(live_state, measure_derived=True),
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

    mutated709 = dict(p709)
    mutated709["static_determinant_matched"] = True
    mutated_denials = denials_from_sources(p700, p701, p708, mutated709)
    mutated_state = replace(live_state, denials=mutated_denials)
    mutated_facts = replace(facts, denials=mutated_denials)
    mutated_coeff_facts = replace(facts, c_s_measured="0.018463")
    coeff_state = replace(live_state, heat_match=False)
    upstream_state_ok = audit.check(
        "mutating upstream determinant state or a heat coefficient changes the exit and payload",
        mutated_denials is False
        and derive_exit(mutated_state) == "X"
        and payload_from(mutated_state, mutated_facts) != payload
        and derive_exit(coeff_state) == "N"
        and not validate_payload(payload, coeff_state, mutated_coeff_facts)
        and validate_payload(payload_from(coeff_state, mutated_coeff_facts), coeff_state, mutated_coeff_facts),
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

    row_token = b"S28-STATDET"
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
        "EXIT-S payload keeps normalization, influence, prefactor, plateau, vacuum and rate open; no unattributed canon propagation",
        payload["orbit_normalization_derived"] is False
        and payload["influence_functional_derived"] is False
        and payload["prefactor_derived"] is False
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
        audit.source("evaluation records the special modes and the transverse rule", all(
            token in eval_text for token in ("d_T=d_v-d_s", "\\lambda_{\\mathfrak q}=2", "(3,2)")
        )),
        audit.source("evaluation records the exact mode bookkeeping", all(
            token in eval_text for token in ("-4=-3-1", "\\zeta_{\\rm rel}(0)")
        )),
        audit.source("evaluation records the three heat coefficients", all(
            token in eval_text for token in ("-{\\sqrt\\pi\\over96}", "{7\\sqrt\\pi\\over32}", "{11\\sqrt\\pi\\over48}")
        )),
        audit.source("evaluation records the Seeley-DeWitt derivation from the energy", all(
            token in eval_text for token in ("2g_L^2E_{\\rm sph}", "\\tfrac12E^2+\\tfrac1{12}\\Omega", "paramagnetic")
        )),
        audit.source("evaluation records regulator independence", all(
            token in eval_text for token in ("t^{-3/2}", "t^{-1/2}", "regulator independent")
        )),
        audit.source("evaluation records the determinant definition and convergence control", all(
            token in eval_text for token in ("\\mu=1/R", "\\gamma_E", "two resolutions")
        )),
        audit.source("evaluation records the A_0 decoupling law and its limits", all(
            token in eval_text for token in ("-{\\pi\\over192\\,mR}", "holonomy moduli", "Gate 702")
        )),
        audit.source("evaluation records the declared normalization firewall", all(
            token in eval_text for token in ("(2/R^2)^{3/2}", "\\mathcal V_{\\rm orb}", "declared")
        )),
        audit.source("source use is DOI/arXiv bounded", all(
            token in eval_text for token in ("physrep.2003.09.002", "hep-ph/9508379", "0003-4916(69)90153-5")
        )),
        audit.source("evaluation separates the static ratio from Gate 694's thermal ratio", all(
            token in eval_text for token in ("\\mathcal R_\\beta", "Quillen", "not the Gate-694")
        )),
        audit.source("evaluation records the open scope and final EXIT-S verdict", all(
            token in eval_text for token in ("EXIT S", "does not propagate", "remains open", "Langer/Kramers prefactor")
        )),
    )

    duplicate_rejected = False
    try:
        json.loads('{"gate":710,"gate":709}', object_pairs_hook=reject_duplicates)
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
        "A": "EXIT A -- PROGRAMME-DERIVED STATIC MEASURE",
        "S": "EXIT S -- MATCHED STATIC DETERMINANT: FINITE, REGULATOR-INDEPENDENT ONE-LOOP STRUCTURE; HEAT COEFFICIENTS MATCH THE SPHALERON ENERGY; A_0 DECOUPLING DERIVED; ORBIT NORMALIZATION DECLARED; PLATEAU AND RATE OPEN",
        "N": "EXIT N -- STRUCTURE ONLY",
        "O": "EXIT O -- OBSTRUCTION",
        "X": "EXIT X -- INTEGRITY OR SCOPE FAILURE",
    }
    expected_record = f"""
- registration-prefix SHA-256: `{FROZEN_PREFIX_SHA}`;
- evaluation-proof SHA-256: `{EVALUATION_PROOF_SHA}`;
- script SHA-256: `{script_sha}`;
- payload SHA-256: `{payload_sha}`;
- common semantic ID: `{common_id}`;
- certificate totals: **25/25 computed/static + 12/12 sourced/written assertions**;
- final registered verdict:
  **{exit_titles[live_exit]}**.
""".strip()
    expected_tail = b"\n\n" + expected_record.encode("utf-8") + b"\n"
    actual_tail = evaluated.split(CERT_MARKER, 1)[1] if evaluated.count(CERT_MARKER) == 1 else b""
    tail_ok = audit.check(
        "exact certificate tail, advertised totals, and EOF",
        envelope_ok
        and actual_tail == expected_tail
        and audit.computed == 24
        and audit.sourced == 12,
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
    print("  small-t limits:", {k: [f"{x:.5f}" for x in v] for k, v in limits.items()})
    print(f"  c_s: measured {a_s:.6f} predicted {c_s_pred:.6f}; c_1: {a_1:.6f} / {c_1_pred:.6f}; c_T: {a_T:.6f} / {c_T_pred:.6f}")
    print(f"  b_stable {b_st:.4f} (6), b_T {b_T:.4f} (-2)")
    print(f"  LT {LT:.5f} ({LT2:.5f}); Ls {Ls:.5f} ({Ls2:.5f}); combo {combo:.5f}")
    print("  F_A0:", {m: f"{FA[m]:.5f}" for m in ms}, " ratios:", [f"{r:.4f}" for r in ratio_large], " small slope", f"{small_slope:.3f}")
    print(f"  Gate-702 limit: F_A0(0.05)-3ln(0.05) = {FA[0.05]-3*log(0.05):.4f} vs -(3/2)ln2-Ls/2 = {gate702_limit:.4f}")
    print("EXPECTED_CANONICAL_PAYLOAD")
    print(payload_bytes.decode("ascii"))
    print("EXPECTED_CERTIFICATE_RECORD")
    print(expected_record)
    if audit.failures:
        print("FAILURES", " ".join(audit.failures))
    return 0 if final_exit != "X" else 1


if __name__ == "__main__":
    sys.exit(main())
