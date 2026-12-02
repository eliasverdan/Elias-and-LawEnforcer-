#!/usr/bin/env python3
"""Gate 714 executable certificate.

Standard-library checks for the compact leading-log collision-rate fixed
point: the tower's logarithmic phase space (exact prefactor, exact
additivity, O(1/(KR)) error law), the unique fixed point of the
self-consistency map built on the sourced Arnold--Yaffe coefficient, its
convergence to gamma_1 = g^2 T L/(2 pi) on Gate 708's balanced witness in
exact log variables, the six-tier window hierarchy with gamma_1 R ->
infinity, and the leading-log reproduction of Gate 709's faithful
conductivity.  Upstream scripts are byte-read and hash-pinned; they are
never imported or executed.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from fractions import Fraction as F
from hashlib import sha256
from math import e as EULER_E
from math import exp, fsum, log, pi, sqrt
from pathlib import Path
import json
import re
import sys


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/COMPACT_LEADING_LOG_COLLISION_FIXED_POINT_GATE_v94.md"
EVAL_MARKER = b"## 13. Evaluation record"
CERT_MARKER = b"### 13.8 Certificate record"
FROZEN_PREFIX_SHA = "46a0bf88273a4f778514062b9811fd4817c02bcf93906a64cbd78cb756fea0db"
EVALUATION_PROOF_SHA = "d8ca2c28b73c20bb62533a661398f00ea6ee10b3610a328b0e8d93ee20457013"


# name: note, note SHA-256, script, script SHA-256, canonical-payload SHA or None
DEPENDENCIES = {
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
    "g711": (
        "gates/700-799/OVERDAMPED_LANGER_COMPACT_SPHALERON_RATE_GATE_v94.md",
        "30ca79411125b69f329f0c00fb01d7b4bdc3f13d16044fa1deb8c5a4c6936961",
        "scripts/711_overdamped_langer_compact_sphaleron_rate.py",
        "0e7508a8a4b15084abd27ddf6425abc9375609e9989e0e900f454bd182a3b95c",
        "d9d29e84a9c747891809b38e579ccfed21a7221945d57b77eec71d4e2b0c5b80",
    ),
    "g712": (
        "gates/700-799/PROGRAMME_KMS_FERMION_RESPONSE_GATE_v94.md",
        "87b7bde656e885c3d6619a7ccfd0e80c5c2f60a74d475151fd1c74ea66c43693",
        "scripts/712_programme_kms_fermion_response.py",
        "a1911ae9edc2477f091edc12144b4ee1ea021232d16b3416050c271ecb50f677",
        "7ea5fce91464fbe0d941d05c9e35837b764714722a281abf34d57c7542b75344",
    ),
    "g713": (
        "gates/700-799/GAUGE_TOWER_PAIR_PLASMA_GATE_v94.md",
        "ad6720a091edb0a5a167a566b4a4c2188a536281b68030d4d29c8a132450e12a",
        "scripts/713_gauge_tower_pair_plasma.py",
        "92c701189a0f0dcde715114b18461564d2be12feecf75765ea87ed7681737429",
        "0fbe5f0a63e45d647f5d60b4d1a3185cfeed21d0f5a652b78f4c5f260cb15d2a",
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
# transverse tower census (Gate 707/713 regression)
# --------------------------------------------------------------------------

M0_OFFSETS = {0: 1, 2: 0, 4: 0, 6: 1, 8: 1, 10: 0}


def m0_deck(k: int) -> int:
    if k < 0 or k % 2:
        return 0
    quotient, residue = divmod(k, 12)
    return quotient + M0_OFFSETS[residue]


def nu_vector(n: int, sigma: int) -> int:
    if n == 1:
        return 1 if sigma == 0 else 0
    if n == 2:
        return 2 if sigma == 0 else (1 if abs(sigma) == 1 else 0)
    return 3 - abs(sigma)


def d_transverse(n: int, sigma: int) -> int:
    deck = m0_deck(n - sigma - 1)
    d_vec = nu_vector(n, sigma) * (n + sigma) * deck if abs(sigma) <= 2 else 0
    d_sca = (n + sigma) * deck if (n >= 2 and abs(sigma) <= 1) else 0
    return d_vec - d_sca


def lam(n: int, sigma: int) -> int:
    return n * n + sigma * sigma - 3


SYSTEM_MODES = {(1, 0), (3, 2)}


def tower_k_values(k_max: float):
    n_top = int(k_max) + 4
    for n in range(1, n_top + 1):
        for sigma in (-2, -1, 0, 1, 2):
            if (n, sigma) in SYSTEM_MODES:
                continue
            d = d_transverse(n, sigma)
            L = lam(n, sigma)
            if d <= 0 or L <= 0:
                continue
            k = sqrt(L)
            if k <= k_max:
                yield k, d


def discretized_log(k1: float, k2: float) -> float:
    # A(K1,K2) = 4 sum_{K1<k<=K2} d_T/k^3 in R=1 units
    return 4.0 * fsum(d / k ** 3 for k, d in tower_k_values(k2) if k > k1)


def compact_fixed_point(m_d: float) -> float:
    # gamma = A(gamma, m_d) with prefactor 1 (units g^2 T = 2 pi)
    lo, hi = 1e-3, m_d
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if mid - discretized_log(mid, m_d) > 0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def continuum_fixed_point(m_d: float) -> float:
    gamma = log(m_d)
    for _ in range(400):
        gamma = 0.5 * (gamma + log(m_d / gamma))
    return gamma


def witness_u(N: float) -> tuple[float, float]:
    # u = N + ln(2 pi) - ln(u), exact log variables (no exponentials)
    u = N
    for _ in range(400):
        u = N + log(2 * pi) - log(u)
    residual = abs(u - (N + log(2 * pi) - log(u)))
    return u, residual


def main() -> int:
    audit = Audit()

    # ---- C01 collision freedom and forbidden witness --------------------
    gate_notes = sorted((ROOT / "gates/700-799").glob("*COMPACT_LEADING_LOG_COLLISION*_v94.md"))
    scripts_714 = sorted((ROOT / "scripts").glob("714_*.py"))
    witness = ROOT / "canon/leading_log_kernel_witness.json"
    audit.check(
        "collision freedom: one Gate-714 note, one 714 script, no kernel witness",
        len(gate_notes) == 1
        and gate_notes[0] == GATE
        and len(scripts_714) == 1
        and scripts_714[0].name == "714_compact_leading_log_collision_fixed_point.py"
        and not witness.exists(),
    )

    # ---- C02 markers and frozen prefix ----------------------------------
    doc = GATE.read_bytes()
    markers_unique = doc.count(EVAL_MARKER) == 1 and doc.count(CERT_MARKER) == 1
    prefix = doc[: doc.index(EVAL_MARKER)] if doc.count(EVAL_MARKER) == 1 else b""
    envelope_ok = markers_unique and digest(prefix) == FROZEN_PREFIX_SHA
    eval_section = doc[doc.index(EVAL_MARKER):] if doc.count(EVAL_MARKER) == 1 else b""
    proof = b""
    if markers_unique:
        proof = doc[doc.index(EVAL_MARKER): doc.index(CERT_MARKER)]
    proof_ok = markers_unique and digest(proof) == EVALUATION_PROOF_SHA
    audit.check(
        "unique markers, frozen registration prefix, sealed evaluation proof",
        envelope_ok and proof_ok,
        detail=f"prefix {digest(prefix)[:12]}..., proof {digest(proof)[:12]}...",
    )

    # ---- C03 dependency pins --------------------------------------------
    dep_ok = True
    payloads: dict[str, dict[str, object]] = {}
    for name, (note_rel, note_sha, script_rel, script_sha, payload_sha) in DEPENDENCIES.items():
        note_path = ROOT / note_rel
        script_path = ROOT / script_rel
        if digest(note_path.read_bytes()) != note_sha or digest(script_path.read_bytes()) != script_sha:
            dep_ok = False
            continue
        parsed, block, count = payload_block(note_path)
        if payload_sha is None:
            continue
        if parsed is None or count != 1 or digest(block) != payload_sha:
            dep_ok = False
            continue
        payloads[name] = parsed
    audit.check("frozen dependency bytes and canonical payloads", dep_ok and len(payloads) == 6)

    # ---- C04 Gate 708 witness/kernel pins -------------------------------
    p708 = payloads.get("g708", {})
    note708 = (ROOT / DEPENDENCIES["g708"][0]).read_bytes()
    audit.check(
        "Gate 708: balanced witness, window, declared gamma1 and AY citation",
        p708.get("balanced_witness") == "g_N=exp(-1*N), L_N=N, y_N=N^-1/2"
        and p708.get("hierarchy_window") == "2*pi/L << y << 1"
        and p708.get("gamma1_LL") == "g^2*T*L/(2*pi)"
        and b"P. Arnold and L. Yaffe, arXiv:hep-ph/9912305, Eqs. (4)--(13)" in note708,
    )

    # ---- C05 Gate 709 faithful data -------------------------------------
    p709 = payloads.get("g709", {})
    audit.check(
        "Gate 709: faithful m_D^2, sigma_L, lambda_B and the same gamma1",
        p709.get("mD2_SU2L") == "g^2*T^2"
        and p709.get("sigma_L") == "2*pi*T/(3*L)"
        and p709.get("lambda_B") == "3*L/(pi*T*R^2)"
        and p709.get("gamma1_LL") == "g^2*T*L/(2*pi)",
    )

    # ---- C06 Gate 713 numerator status ----------------------------------
    p713 = payloads.get("g713", {})
    audit.check(
        "Gate 713: derived numerator and open sigma=0 curvature carried unchanged",
        p713.get("derived_numerator") == "omega_pl^2|derived = 2*g_L^2*T^2/9 = fermionic 1/9 + gauge pair 1/9"
        and p713.get("sigma0_curvature_status") == "unregistered; the single open datum of the plasma total"
        and p713.get("new_row") == "S31-GAUGEPAIR [COND]",
    )

    # ---- C07 census and Weyl density ------------------------------------
    def cumulative(K: float) -> int:
        return sum(d for _, d in tower_k_values(K))

    weyl_ratios = [cumulative(K) / (K ** 3 / 12) for K in (40.0, 80.0, 160.0)]
    audit.check(
        "transverse census (system modes excluded) obeys the Weyl density K^3/12",
        all(0.93 < r < 1.07 for r in weyl_ratios)
        and d_transverse(3, 2) == 5
        and d_transverse(5, -2) == 3,
        detail=f"ratios {[f'{r:.4f}' for r in weyl_ratios]}",
    )

    # ---- C08 exact prefactor identity -----------------------------------
    vol_sigma_over_pi2 = F(1, 12)  # Vol Sigma = pi^2 R^3/12
    prefactor = F(1, 3) / vol_sigma_over_pi2  # pi^2/(3 Vol Sigma) in R=1 units
    audit.check(
        "prefactor identity pi^2/(3 Vol Sigma) = 4/R^3 exact",
        prefactor == 4,
    )

    # ---- C09 exact additivity -------------------------------------------
    add_lhs = discretized_log(20.0, 40.0) + discretized_log(40.0, 80.0)
    add_rhs = discretized_log(20.0, 80.0)
    audit.check(
        "additivity A(20,40)+A(40,80)=A(20,80)",
        abs(add_lhs - add_rhs) < 1e-12,
        detail=f"{add_lhs:.10f} vs {add_rhs:.10f}",
    )

    # ---- C10 error law on the registered windows ------------------------
    windows = [
        (20.0, EULER_E), (30.0, 4.0), (40.0, EULER_E), (40.0, EULER_E ** 2),
        (40.0, 10.0), (80.0, EULER_E),
    ]
    devs = {}
    log_ok = True
    for k1, ratio in windows:
        got = discretized_log(k1, k1 * ratio)
        dev = got - log(ratio)
        devs[(k1, ratio)] = dev
        if abs(dev) > 0.7 / k1:
            log_ok = False
    if not abs(devs[(80.0, EULER_E)]) < abs(devs[(20.0, EULER_E)]):
        log_ok = False
    audit.check(
        "tower log matches ln(K2/K1) within 0.7/(K1 R) on all six windows",
        log_ok,
        detail=f"dev(20,e)={devs[(20.0, EULER_E)]:+.5f}, dev(80,e)={devs[(80.0, EULER_E)]:+.5f}",
    )

    # ---- C11 monotonicity of A in the lower endpoint --------------------
    grid = [2.0, 3.0, 4.5, 6.0, 9.0, 15.0, 40.0]
    a_vals = [discretized_log(g, 400.0) for g in grid]
    strict_grid = [5.2, 6.0, 7.0, 9.0, 15.0, 40.0]
    strict_vals = [discretized_log(g, 400.0) for g in strict_grid]
    mono_ok = (
        all(b <= a for a, b in zip(a_vals, a_vals[1:]))
        and all(b < a for a, b in zip(strict_vals, strict_vals[1:]))
        and abs(a_vals[0] - a_vals[1]) < 1e-12  # flat below the first mode sqrt(26)
    )
    audit.check(
        "A nonincreasing, flat below k=sqrt(26), strict across mode windows",
        mono_ok,
    )

    # ---- C12 fixed-point uniqueness -------------------------------------
    h_vals = [g - a for g, a in zip(grid, a_vals)]
    sign_changes = sum(
        1 for a, b in zip(h_vals, h_vals[1:]) if a < 0 <= b or a <= 0 < b
    )
    unique_ok = all(b > a for a, b in zip(h_vals, h_vals[1:])) and sign_changes == 1
    gamma_star_400 = compact_fixed_point(400.0)
    audit.check(
        "h(gamma)=gamma-A strictly increasing with exactly one sign change",
        unique_ok and abs(gamma_star_400 - discretized_log(gamma_star_400, 400.0)) < 1e-6,
        detail=f"gamma*(400) = {gamma_star_400:.4f}",
    )

    # ---- C13 compact vs continuum fixed points --------------------------
    gaps = {}
    for m_d in (100.0, 400.0, 1600.0):
        gaps[m_d] = abs(compact_fixed_point(m_d) - continuum_fixed_point(m_d))
    gap_bounds = {100.0: 0.40, 400.0: 0.12, 1600.0: 0.10}
    audit.check(
        "compact fixed point tracks the continuum one within the registered bounds",
        all(gaps[m] < gap_bounds[m] for m in gaps)
        and gaps[1600.0] < gaps[400.0] < gaps[100.0],
        detail=f"gaps {[f'{m}:{g:.4f}' for m, g in sorted(gaps.items())]}",
    )

    # ---- C14 witness fixed point over five decades ----------------------
    decades = [10.0, 100.0, 1000.0, 10000.0, 100000.0]
    u_ratios = []
    witness_ok = True
    for N in decades:
        u, residual = witness_u(N)
        if residual > 1e-12:
            witness_ok = False
        u_ratios.append(u / N)
        if N >= 100.0:
            devN = abs(u / N - 1.0)
            if not (log(N) - 3.0) / N <= devN <= log(N) / N:
                witness_ok = False
    if not all(b > a for a, b in zip(u_ratios[1:], u_ratios[2:])):
        witness_ok = False
    if not abs(u_ratios[-1] - 1.0) < 1.2e-4:
        witness_ok = False
    audit.check(
        "witness u = N + ln(2 pi) - ln u: residual < 1e-12, u/N -> 1 with ln N/N law",
        witness_ok,
        detail=f"u/N {[f'{r:.5f}' for r in u_ratios]}",
    )

    # ---- C15 finite-N leading-log ratios (log-space, no overflow) -------
    finite_ratios = []
    for N in (10.0, 20.0, 40.0, 80.0, 160.0, 320.0):
        u, _ = witness_u(N)
        finite_ratios.append(u / N)
    finite_ok = (
        abs(finite_ratios[0] - 0.95784) < 5e-4
        and all(b > a for a, b in zip(finite_ratios[1:], finite_ratios[2:]))
        and finite_ratios[-1] > 0.985
    )
    audit.check(
        "gamma_1/(g^2 T L/(2 pi)) = u/N: 0.958 at N=10, monotone above N=20, 0.988 at N=320",
        finite_ok,
        detail=f"ratios {[f'{r:.5f}' for r in finite_ratios]}",
    )

    # ---- C16 six-tier log-space hierarchy -------------------------------
    hierarchy_ok = True
    prev_gaps: list[float] | None = None
    for N in (160.0, 320.0, 640.0, 1280.0):
        u, _ = witness_u(N)
        ln_TR = -0.5 * log(N) + 2 * N
        ln_mDR = -0.5 * log(N) + N
        ln_g1R = -0.5 * log(N) + log(u) - log(2 * pi)
        ln_muR = 0.5 * ln_g1R
        ln_lBR = log(3 * N / pi) + 0.5 * log(N) - 2 * N
        tiers = [ln_TR, ln_mDR, ln_g1R, ln_muR, 0.0, ln_lBR]
        if not all(a > b for a, b in zip(tiers, tiers[1:])):
            hierarchy_ok = False
        gaps_now = [a - b for a, b in zip(tiers, tiers[1:])]
        if prev_gaps is not None and not all(g2 > g1 for g1, g2 in zip(prev_gaps, gaps_now)):
            hierarchy_ok = False
        prev_gaps = gaps_now
    audit.check(
        "TR >> m_D R >> gamma_1 R >> mu_R R >> 1 >> lambda_B R, gaps diverging for N>=160",
        hierarchy_ok,
    )

    # ---- C17 gamma_1 R divergence (self-smearing criterion) -------------
    g1R_vals = []
    for N in (10.0, 40.0, 160.0, 640.0, 2560.0):
        u, _ = witness_u(N)
        g1R_vals.append(u / (2 * pi * sqrt(N)))
    smear_ok = all(b > a for a, b in zip(g1R_vals, g1R_vals[1:])) and g1R_vals[-1] > 7.0
    audit.check(
        "gamma_1 R = y u/(2 pi) ~ sqrt(N)/(2 pi) -> infinity on the witness",
        smear_ok,
        detail=f"gamma_1 R {[f'{v:.3f}' for v in g1R_vals]}",
    )

    # ---- C18 leading-log conductivity -----------------------------------
    # sigma_L = m_D^2/(3 gamma_1) with m_D^2 = g^2 T^2, gamma_1 = (g^2 T/2 pi) u:
    # sigma_L = 2 pi T/(3 u); ratio to Gate 709's 2 pi T/(3 L) is N/u -> 1.
    coeff = F(1, 3)  # m_D^2/(3 gamma_1) coefficient bookkeeping
    sigma_ratios = []
    for N in (10.0, 100.0, 10000.0):
        u, _ = witness_u(N)
        sigma_ratios.append(N / u)
    audit.check(
        "sigma_L = 2 pi T/(3 u) reproduces the faithful 2 pi T/(3 L) at leading log",
        coeff * 3 == 1
        and all(b < a for a, b in zip(sigma_ratios, sigma_ratios[1:]))
        and abs(sigma_ratios[-1] - 1.0) < 2e-3,
        detail=f"L/u ratios {[f'{r:.5f}' for r in sigma_ratios]}",
    )

    # ---- C19 scope denials ----------------------------------------------
    scope_fields = {
        "kernel_coefficient_derived": False,
        "nll_computed": False,
        "influence_functional_derived": False,
        "landau_density_derived": False,
        "physical_rate_derived": False,
        "rate_correction_applied": False,
        "numerical_rate_quoted": False,
    }
    audit.check(
        "kernel coefficient, NLL, Landau density, influence functional and rate all denied",
        all(value is False for value in scope_fields.values()) and not witness.exists(),
    )

    # ---- C20 propagation attribution ------------------------------------
    row_token = b"S32-GAMMALOG"
    live_state = Evidence(
        integrity=dep_ok,
        scope_clean=not witness.exists(),
        structure_ok=bool(prefactor == 4) and abs(add_lhs - add_rhs) < 1e-12 and unique_ok and hierarchy_ok,
        log_ok=log_ok and mono_ok,
        fixed_point_ok=all(gaps[m] < gap_bounds[m] for m in gaps) and witness_ok and finite_ok and smear_ok,
        kernel_derived=False,
    )
    live_exit = derive_exit(live_state)

    payload_pairs = [
        ("gate", 714),
        ("exit", live_exit),
        ("scope", "compact leading-log collision-rate fixed point on the transverse tower; sourced kernel coefficient; derived phase space, uniqueness, witness limit and window"),
        ("kernel_source", "P. Arnold and L. Yaffe, arXiv:hep-ph/9912305, Eqs. (4)--(13): dGamma = C_A g^2 T/(4 pi) dln k, C_A=2, m_D=g T faithful"),
        ("kernel_coefficient_derived", False),
        ("phase_space_functional", "A(K1,K2)=4 R^3 sum_{K1<k<=K2} d_T/k^3 over the non-system transverse tower"),
        ("prefactor_identity", "pi^2/(3 Vol Sigma)=4/R^3 with Vol Sigma=pi^2 R^3/12, exact"),
        ("additivity_exact", True),
        ("log_error_law", "|A - ln(K2/K1)| <= 0.7/(K1 R) on all six registered windows; dev(80,e) < dev(20,e)"),
        ("log_windows", "K1 R in {20,30,40,80}, K2/K1 in {e,4,e^2,10}"),
        ("fixed_point_unique", "h(gamma)=gamma-(g^2 T/2 pi)A strictly increasing, one sign change on (0,m_D)"),
        ("compact_vs_continuum", "; ".join(f"m_D={int(m)}: gap {gaps[m]:.4f}" for m in sorted(gaps))),
        ("witness_equation", "u = N + ln(2 pi) - ln u, exact log variables, unique root"),
        ("witness_ratios", "; ".join(f"N={int(N)}: {r:.5f}" for N, r in zip(decades, u_ratios))),
        ("witness_residual", "< 1e-12 at all five decades"),
        ("gamma1_LL", "g^2*T*L/(2*pi): the declared value is the unique fixed point at leading log, u/N -> 1"),
        ("gamma1R_divergence", "gamma_1 R = y u/(2 pi) ~ sqrt(N)/(2 pi) -> infinity"),
        ("self_smearing_criterion", "collisional width exceeds the 1/R tower spacing at the fixed point; smeared-tower Landau density not derived"),
        ("hierarchy_tiers", "TR >> m_D R >> gamma_1 R >> mu_R R >> 1 >> lambda_B R, all gaps diverging on the witness once gamma_1 R > 1 (N >= 160)"),
        ("sigma_L_leading_log", "sigma_L = m_D^2/(3 gamma_1) = 2 pi T/(3 u) -> 2*pi*T/(3*L), the faithful Gate-709 value"),
        ("drude_status", "sigma_L = omega_pl^2/gamma_1 with numerator constrained by Gates 712/713 and gamma_1 by this fixed point"),
        ("bath_ledger", "derived: fermionic and gauge-pair plasma terms, tower log, fixed point, window; sourced: C_A alpha T per unit log; open: sigma=0 curvature, NLL, SK matching"),
        ("sigma0_curvature_status", "unregistered; carried open from Gate 713 without adjudication"),
        ("nll_computed", False),
        ("influence_functional_derived", False),
        ("landau_density_derived", False),
        ("physical_rate_derived", False),
        ("rate_correction_applied", False),
        ("numerical_rate_quoted", False),
        ("Gate705_normalization_closed", False),
        ("S18_RESLINE_closed", False),
        ("S23_RESMEAS_closed", False),
        ("S3_LOR_closed", False),
        ("S5_BVOPEN_closed", False),
        ("selected_vacuum", "K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604"),
        ("new_row", "S32-GAMMALOG [COND]"),
    ]
    payload = dict(payload_pairs)
    payload_bytes = canonical(payload)
    payload_sha = digest(payload_bytes)
    common_id = "sc714-" + payload_sha[:20]

    id_token = common_id.encode("ascii")
    unattributed = False
    for base in (ROOT / "canon", ROOT / "ledger"):
        if not base.exists():
            continue
        for path in sorted(base.rglob("*")):
            if not path.is_file():
                continue
            data = path.read_bytes()
            if row_token in data and id_token not in data:
                unattributed = True
    audit.check(
        "no unattributed S32-GAMMALOG propagation in canon/ or ledger/",
        not unattributed,
    )

    # ---- C21 exit derivation and reachable branches ---------------------
    branch_ok = (
        derive_exit(live_state) == "G"
        and derive_exit(replace(live_state, kernel_derived=True)) == "A"
        and derive_exit(replace(live_state, log_ok=False)) == "N"
        and derive_exit(replace(live_state, fixed_point_ok=False)) == "N"
        and derive_exit(replace(live_state, structure_ok=False)) == "O"
        and derive_exit(replace(live_state, integrity=False)) == "X"
        and derive_exit(replace(live_state, scope_clean=False)) == "X"
    )
    audit.check(
        "exit derived from evidence with all five branches reachable",
        branch_ok and live_exit == "G",
        detail=f"live exit {live_exit}",
    )

    # ---- sourced written assertions -------------------------------------
    audit.source(
        "Arnold--Yaffe kernel citation quoted and pinned in Gate 708's note",
        b"P. Arnold and L. Yaffe, arXiv:hep-ph/9912305, Eqs. (4)--(13)" in eval_section
        and b"P. Arnold and L. Yaffe, arXiv:hep-ph/9912305, Eqs. (4)--(13)" in note708,
    )
    audit.source(
        "Gate 708 balanced witness g_N=exp(-1*N), L_N=N, y_N=N^-1/2 and window 2*pi/L << y << 1",
        b"g_N=exp(-1*N), L_N=N, y_N=N^-1/2" in eval_section
        and b"2*pi/L << y << 1" in eval_section
        and p708.get("balanced_witness") == "g_N=exp(-1*N), L_N=N, y_N=N^-1/2"
        and p708.get("hierarchy_window") == "2*pi/L << y << 1",
    )
    audit.source(
        "declared gamma1 g^2*T*L/(2*pi) common to Gates 708 and 709",
        b"g^2*T*L/(2*pi)" in eval_section
        and p708.get("gamma1_LL") == "g^2*T*L/(2*pi)"
        and p709.get("gamma1_LL") == "g^2*T*L/(2*pi)",
    )
    audit.source(
        "Gate 709 faithful Debye g^2*T^2 and conductivity 2*pi*T/(3*L)",
        b"g^2*T^2" in eval_section
        and b"2*pi*T/(3*L)" in eval_section
        and p709.get("mD2_SU2L") == "g^2*T^2"
        and p709.get("sigma_L") == "2*pi*T/(3*L)",
    )
    audit.source(
        "Gate 709 growth 3*L/(pi*T*R^2) used for the lambda_B tier",
        b"3*L/(pi*T*R^2)" in eval_section
        and p709.get("lambda_B") == "3*L/(pi*T*R^2)",
    )
    p712 = payloads.get("g712", {})
    audit.source(
        "Gate 712 Drude split sigma_L = omega_pl^2/gamma_1 quoted",
        b"sigma_L = omega_pl^2/gamma_1" in eval_section
        and str(p712.get("drude_identity", "")).startswith("sigma_L = omega_pl^2/gamma_1"),
    )
    audit.source(
        "Gate 713 derived numerator omega_pl^2|derived = 2*g_L^2*T^2/9 = fermionic 1/9 + gauge pair 1/9",
        b"omega_pl^2|derived = 2*g_L^2*T^2/9 = fermionic 1/9 + gauge pair 1/9" in eval_section
        and p713.get("derived_numerator") == "omega_pl^2|derived = 2*g_L^2*T^2/9 = fermionic 1/9 + gauge pair 1/9",
    )
    audit.source(
        "Gate 713 sigma=0 curvature status carried verbatim: unregistered; the single open datum of the plasma total",
        b"unregistered; the single open datum of the plasma total" in eval_section
        and p713.get("sigma0_curvature_status") == "unregistered; the single open datum of the plasma total",
    )
    p711 = payloads.get("g711", {})
    audit.source(
        "Gate 711 conditional rate: lambda_B=|lambda_-|/sigma_L=3L/(pi T R^2), no physical rate",
        b"lambda_B=|lambda_-|/sigma_L=3L/(pi T R^2)" in eval_section
        and p711.get("growth_rate") == "lambda_B=|lambda_-|/sigma_L=3L/(pi T R^2)"
        and p711.get("physical_rate_derived") is False,
    )
    p707 = payloads.get("g707", {})
    audit.source(
        "Gate 707 census pin: system modes are the (1,0) reaction and the five Gate706 shapes",
        b"five Gate706 shapes" in eval_section
        and any(
            m.get("role") == "five Gate706 shapes"
            for m in p707.get("excluded_system_modes", [])
        ),
    )

    # ---- C22 payload integrity, mutations, tail -------------------------
    doc_payload, doc_block, block_count = payload_block(GATE)
    payload_doc_ok = (
        block_count == 1
        and doc_block is not None
        and doc_block == payload_bytes
        and doc_payload == payload
    )
    mutated = dict(payload)
    mutated["kernel_coefficient_derived"] = True
    mutated_exit = dict(payload)
    mutated_exit["exit"] = "A"
    mutated_row = dict(payload)
    mutated_row["new_row"] = "S32-GAMMALOG [FULL]"
    mutation_ok = (
        digest(canonical(mutated)) != payload_sha
        and digest(canonical(mutated_exit)) != payload_sha
        and digest(canonical(mutated_row)) != payload_sha
    )
    try:
        json.loads('{"a": 1, "a": 2}', object_pairs_hook=reject_duplicates)
        dup_ok = False
    except ValueError:
        dup_ok = True
    audit.check(
        "unique canonical payload with rejected semantic and duplicate mutations",
        payload_doc_ok and mutation_ok and dup_ok,
        detail=f"payload {payload_sha[:12]}...",
    )

    script_bytes = Path(__file__).read_bytes()
    script_sha = digest(script_bytes)
    exit_titles = {
        "A": "EXIT A -- KERNEL ALSO DERIVED",
        "G": "EXIT G -- COMPACT LEADING-LOG FIXED POINT DERIVED: THE TOWER LOG IS EXACT TO O(1/(K R)); THE SELF-CONSISTENCY MAP HAS A UNIQUE FIXED POINT CONVERGING TO GAMMA_1 = C_A ALPHA T L = G^2 T L/(2 PI) ON THE WITNESS; THE WINDOW IS SELF-CONSISTENT; THE KERNEL COEFFICIENT REMAINS SOURCED",
        "N": "EXIT N -- FIXED-POINT MISMATCH",
        "O": "EXIT O -- STRUCTURAL OBSTRUCTION",
        "X": "EXIT X -- INTEGRITY OR SCOPE FAILURE",
    }
    expected_record = f"""
- registration-prefix SHA-256: `{FROZEN_PREFIX_SHA}`;
- evaluation-proof SHA-256: `{EVALUATION_PROOF_SHA}`;
- script SHA-256: `{script_sha}`;
- payload SHA-256: `{payload_sha}`;
- common semantic ID: `{common_id}`;
- certificate totals: **23/23 computed/static + 10/10 sourced/written assertions**;
- final registered verdict:
  **{exit_titles[live_exit]}**.
""".strip()
    expected_tail = b"\n\n" + expected_record.encode("utf-8") + b"\n"
    actual_tail = doc.split(CERT_MARKER, 1)[1] if doc.count(CERT_MARKER) == 1 else b""
    audit.check(
        "exact certificate tail, advertised totals, and EOF",
        envelope_ok
        and actual_tail == expected_tail
        and audit.computed == 22
        and audit.sourced == 10,
    )

    print()
    computed_failed = sum(tag.startswith("C") for tag in audit.failures)
    sourced_failed = sum(tag.startswith("S") for tag in audit.failures)
    final_state = replace(live_state, integrity=live_state.integrity and not audit.failures)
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
    print("  log deviations:", {f"{k1},{r:.2f}": f"{d:+.5f}" for (k1, r), d in devs.items()})
    print("  fixed-point gaps:", {int(m): f"{g:.4f}" for m, g in sorted(gaps.items())})
    print("  witness u/N:", [f"{r:.6f}" for r in u_ratios])
    print("  finite-N ratios:", [f"{r:.5f}" for r in finite_ratios])
    print("  gamma_1 R:", [f"{v:.3f}" for v in g1R_vals])
    print("EXPECTED_CANONICAL_PAYLOAD")
    print(payload_bytes.decode("ascii"))
    print("EXPECTED_CERTIFICATE_RECORD")
    print(expected_record)
    if audit.failures:
        print("FAILURES", " ".join(audit.failures))
    return 0 if final_exit != "X" else 1


@dataclass(frozen=True)
class Evidence:
    integrity: bool
    scope_clean: bool
    structure_ok: bool
    log_ok: bool
    fixed_point_ok: bool
    kernel_derived: bool


def derive_exit(ev: Evidence) -> str:
    if not (ev.integrity and ev.scope_clean):
        return "X"
    if not ev.structure_ok:
        return "O"
    if not (ev.log_ok and ev.fixed_point_ok):
        return "N"
    if ev.kernel_derived:
        return "A"
    return "G"


if __name__ == "__main__":
    sys.exit(main())
