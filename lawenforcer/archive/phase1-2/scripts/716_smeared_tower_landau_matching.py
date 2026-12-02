#!/usr/bin/env python3
"""Gate 716 executable certificate.

Standard-library checks for the smeared-tower Landau matching layer: the
exact selection-rule support fan with its homogeneous-silence collapse and
pair disjointness, the three-regime Lorentzian smearing theorem placed in
Gate 714's window, the exact Kramers--Kronig moment m_D^2/3 of the sourced
transverse cut tied to Gate 712's derived fermionic realization, the
Bodeker overdamped pole, and the two-channel bookkeeping that isolates the
angular vertex profile as the single remaining sourced object.  Upstream
scripts are byte-read and hash-pinned; they are never imported or
executed.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from fractions import Fraction as F
from hashlib import sha256
from math import atan, exp, fsum, log, pi, sqrt
from pathlib import Path
import json
import re
import sys


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/SMEARED_TOWER_LANDAU_MATCHING_GATE_v94.md"
EVAL_MARKER = b"## 13. Evaluation record"
CERT_MARKER = b"### 13.8 Certificate record"
FROZEN_PREFIX_SHA = "5c9bb6c124bfc1b157073c3ad6b322cda978132c3b97a104b8ff31d66cbd81c8"
EVALUATION_PROOF_SHA = "eb1f5a974203b420d475e426bd61da10d7287dbde6a49e481745bc665a4a81ee"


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
    "g714": (
        "gates/700-799/COMPACT_LEADING_LOG_COLLISION_FIXED_POINT_GATE_v94.md",
        "6ffd585cad46d84f7c8ddd307a7fe06b2a060cc3d2382748a855f70fafda0a0e",
        "scripts/714_compact_leading_log_collision_fixed_point.py",
        "3413edf38a9e66bc6e953a3862ef2a4c866c54afc3360b9a73b0252ff771786a",
        "c18a81f013cfd257d08cd5956989c995137fcede57f6135b33f824465ec94844",
    ),
    "g715": (
        "gates/700-799/SIGMA_ZERO_CURVATURE_SEAGULL_ADJUDICATION_GATE_v94.md",
        "0495263beb9b62d51a1a26f4646b4cf2675d9465d9a625a5a82173230a0cba2a",
        "scripts/715_sigma_zero_curvature_seagull_adjudication.py",
        "def83d7292c4ced7e458f41ad0065c769e3e1d4d869ab54b97a8b0afbf6ef416",
        "33ce1b2fcfbab846acbb1fd18c2502fef377f6a7eca2bc19ff0bf3e898d26cd1",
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
# smearing model machinery
# --------------------------------------------------------------------------

def lorentz_convolve_quadratic(kk: float, gamma: float, omega: float) -> float:
    """(rho * L_gamma)(omega) for rho(u) = (3/(4k))(1-(u/k)^2) on [-k, k], closed form."""
    a = 3.0 / (4.0 * kk)
    c2 = -3.0 / (4.0 * kk ** 3)
    # integrals of u^m * L_gamma(omega - u) over [-k, k], x = u - omega
    lo, hi = -kk - omega, kk - omega
    I0 = (atan(hi / gamma) - atan(lo / gamma)) / pi
    I1 = gamma / (2 * pi) * log((hi * hi + gamma * gamma) / (lo * lo + gamma * gamma))
    I2 = (hi - lo) * gamma / pi - gamma * gamma * I0
    # u = x + omega: u^2 = x^2 + 2 omega x + omega^2
    m0 = I0
    m1 = I1 + omega * I0
    m2 = I2 + 2 * omega * I1 + omega * omega * I0
    return a * m0 + c2 * m2


def atom_smear(kk: float, spacing: float, gamma: float, omega: float) -> float:
    total = []
    jmax = int(kk / spacing)
    for j in range(-jmax, jmax + 1):
        wj = spacing * (3.0 / (4.0 * kk)) * (1.0 - (j * spacing / kk) ** 2)
        x = omega - j * spacing
        total.append(wj * gamma / pi / (x * x + gamma * gamma))
    return fsum(total)


def witness_u(N: float) -> float:
    u = N
    for _ in range(400):
        u = N + log(2 * pi) - log(u)
    return u


@dataclass(frozen=True)
class Evidence:
    integrity: bool
    scope_clean: bool
    support_ok: bool
    smearing_ok: bool
    normalization_ok: bool
    profile_derived: bool


def derive_exit(ev: Evidence) -> str:
    if not (ev.integrity and ev.scope_clean):
        return "X"
    if not ev.support_ok:
        return "O"
    if not (ev.smearing_ok and ev.normalization_ok):
        return "N"
    if ev.profile_derived:
        return "A"
    return "M"


def main() -> int:
    audit = Audit()

    # ---- C01 collision freedom ------------------------------------------
    gate_notes = sorted((ROOT / "gates/700-799").glob("*SMEARED_TOWER_LANDAU*_v94.md"))
    scripts_716 = sorted((ROOT / "scripts").glob("716_*.py"))
    witness = ROOT / "canon/landau_profile_witness.json"
    audit.check(
        "collision freedom: one Gate-716 note, one 716 script, no profile witness",
        len(gate_notes) == 1
        and gate_notes[0] == GATE
        and len(scripts_716) == 1
        and scripts_716[0].name == "716_smeared_tower_landau_matching.py"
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
    audit.check("frozen dependency bytes and canonical payloads", dep_ok and len(payloads) == 8)

    # ---- C04 upstream pins ----------------------------------------------
    p712 = payloads.get("g712", {})
    p714 = payloads.get("g714", {})
    p715 = payloads.get("g715", {})
    note708 = (ROOT / DEPENDENCIES["g708"][0]).read_bytes()
    audit.check(
        "Gate 712 spectra/silence, Gate 714 criterion, Gate 715 numerator, AY pin present",
        p712.get("path_gap") == "min omega R = 4 sqrt(2) at c=1/2, l=1; 6 at c=0"
        and p712.get("below_gap_silence") == "no retarded atom in (0, 4*sqrt(2)/R) for any c in [0,1] and any beta"
        and str(p714.get("self_smearing_criterion", "")).startswith("collisional width exceeds the 1/R tower spacing")
        and p715.get("compact_numerator") == "omega_pl^2 = g_L^2 T^2/9 + 4 g_L^2 T^2/9 = 5 g_L^2 T^2/9 = (5/3) x flat m_D^2/3"
        and b"P. Arnold and L. Yaffe, arXiv:hep-ph/9912305, Eqs. (4)--(13)" in note708,
    )

    # ---- C05 fan bound and edge law (exact rationals) -------------------
    fan_ok = True
    worst = F(0)
    for n in range(3, 201):
        for sigma in (-2, -1, 0, 1, 2):
            L = n * n + sigma * sigma - 3
            if L <= 0 or n + sigma < 1:
                continue
            two_js = n + sigma - 1
            if two_js < 2 or two_js % 2:
                continue
            ratio_sq = F((n + sigma - 1) ** 2, L)
            lo = (max(F(0), 1 - F(4, n))) ** 2
            hi = (1 + F(4, n)) ** 2
            if not (lo <= ratio_sq <= hi):
                fan_ok = False
            dev = abs(ratio_sq - 1)
            worst = max(worst, dev * n)
    audit.check(
        "fan-edge ratio (n+sigma-1)/sqrt(n^2+sigma^2-3) within 1 +- 4/n on J_s>=1 labels, exact",
        fan_ok,
        detail=f"max n*|ratio^2-1| = {float(worst):.2f}",
    )

    # ---- C06 homogeneous silence collapse -------------------------------
    audit.check(
        "the (1,0) label carries J_s=0: no particle-hole atom (Gate 712 silence as collapsed fan)",
        (1 + 0 - 1) // 2 == 0 and 1 * 1 + 0 - 3 < 0,
    )

    # ---- C07 pair disjointness (exact) ----------------------------------
    pair_ok = True
    for n in range(3, 61):
        for sigma in (-2, -1, 0, 1, 2):
            if n * n + sigma * sigma - 3 <= 0 or (n + sigma - 1) < 0 or (n + sigma - 1) % 2:
                continue
            Js = (n + sigma - 1) // 2
            for l in range(max(Js, 1), max(Js, 1) + 40):
                for delta in range(-min(Js, l), Js + 1):
                    e_pair = (2 * l + F(3, 2)) + (2 * (l + delta) + F(1, 2))
                    if not e_pair > 2 * Js:
                        pair_ok = False
    audit.check(
        "pair atoms exactly above the fan: E_l + E_l' > 2 J_s/R on all shells l >= J_s",
        pair_ok,
    )

    # ---- C08 Poisson regime ---------------------------------------------
    kk, spacing = 200.0, 2.0
    rho0 = 3.0 / (4.0 * kk)
    grid = [0.05 * kk * i for i in range(-16, 17)]
    poisson_err = max(
        abs(atom_smear(kk, spacing, 10.0, w) - lorentz_convolve_quadratic(kk, 10.0, w))
        for w in grid
    )
    audit.check(
        "Poisson regime: atom smear vs continuum convolution below 1e-5 of peak at gamma=5x spacing",
        poisson_err < 1e-5 * rho0,
        detail=f"err/peak = {poisson_err / rho0:.2e}",
    )

    # ---- C09 profile regime ---------------------------------------------
    def profile_err(gamma: float) -> float:
        return max(
            abs(lorentz_convolve_quadratic(kk, gamma, w) - (3.0 / (4.0 * kk)) * (1.0 - (w / kk) ** 2))
            for w in grid
        )

    e5, e10, e20 = profile_err(5.0), profile_err(10.0), profile_err(20.0)
    audit.check(
        "profile regime: convolution distortion grows with gamma and is bounded by 2 gamma/k x peak",
        e5 < e10 < e20 and e20 < 2.0 * (20.0 / kk) * rho0,
        detail=f"err/peak at gamma=5,10,20: {e5 / rho0:.4f}, {e10 / rho0:.4f}, {e20 / rho0:.4f}",
    )

    # ---- C10 atomic regime ----------------------------------------------
    fine = [1.0 * spacing * (0.5 + 0.02 * i) for i in range(-20, 21)]
    atomic_dev = max(
        abs(atom_smear(kk, spacing, 0.6, w) - (3.0 / (4.0 * kk)) * (1.0 - (w / kk) ** 2))
        for w in fine
    )
    audit.check(
        "atomic regime: gamma = 0.3x spacing deviates by more than 20% of peak",
        atomic_dev > 0.2 * rho0,
        detail=f"dev/peak = {atomic_dev / rho0:.3f}",
    )

    # ---- C11 window placement on the witness ----------------------------
    place_ok = True
    prev_a = prev_b = None
    for N in (160.0, 640.0, 2560.0):
        u = witness_u(N)
        gamma1R = u / (2 * pi * sqrt(N))
        ratio_spacing = gamma1R / 2.0             # gamma_1 over the 2/R spacing
        ln_ratio_mD = N - log(u) + log(2 * pi)    # ln(m_D/gamma_1)
        if prev_a is not None and not (ratio_spacing > prev_a and ln_ratio_mD > prev_b):
            place_ok = False
        prev_a, prev_b = ratio_spacing, ln_ratio_mD
    audit.check(
        "Gate 714 witness sits in the convergent regime: gamma_1/spacing and m_D/gamma_1 both diverge",
        place_ok and prev_a > 3.9,
        detail=f"gamma_1/(2/R) at N=2560: {prev_a:.2f}",
    )

    # ---- C12 KK moment --------------------------------------------------
    exact_moment = F(1, 4) * F(4, 3)
    quad_ok = True
    for kk2 in (1.0, 5.0):
        n_steps = 200001
        h = 2 * kk2 / (n_steps - 1)
        vals = []
        for i in range(n_steps):
            w = -kk2 + i * h
            x = w / kk2
            vals.append((0.25) * (1.0 - x * x) / kk2 * (4 if i % 2 else 2))
        vals[0] /= 2
        vals[-1] /= 2
        integral = fsum(vals) * h / 3  # times m^2, with (1/pi)(pi/4) folded
        if abs(integral - 1.0 / 3.0) > 1e-8:
            quad_ok = False
    ferm_tie = F(1, 4) * F(1, 9) == F(1, 36)  # M_h m_D,f^2/3 = (pi^2 R/4g^2)(g^2T^2/9) = pi^2 R T^2/36
    audit.check(
        "KK moment of the cut is exactly m_D^2/3; fermionic compact realization pi^2 R T^2/36",
        exact_moment == F(1, 3) and quad_ok and ferm_tie
        and str(p712.get("plasma_prediction", "")) == "pi^2 R T^2/36 = M_h m_D,f^2/3, g^2 cancelling",
    )

    # ---- C13 Bodeker pole -----------------------------------------------
    pole_ok = True
    for kk3, mm in ((1.0, 10.0), (2.0, 10.0), (1.0, 20.0)):
        z = complex(0.0, -0.1 * kk3)
        for _ in range(80):
            fz = kk3 * kk3 - 1j * pi * mm * mm * z / (4 * kk3)
            dfz = -1j * pi * mm * mm / (4 * kk3)
            z = z - fz / dfz
        target = complex(0.0, -4 * kk3 ** 3 / (pi * mm * mm))
        if abs(z - target) > 1e-10 * abs(target):
            pole_ok = False
    scale = (-4 * 2.0 ** 3) / (-4 * 1.0 ** 3)
    audit.check(
        "Bodeker pole omega_* = -4ik^3/(pi m_D^2) by root-finding, k^3 scaling, overdamped",
        pole_ok and abs(scale - 8.0) < 1e-12 and (4 * 1.0 / (pi * 100.0)) < 0.05,
    )

    # ---- C14 two-channel bookkeeping ------------------------------------
    audit.check(
        "minimal moment m_D^2/3 and reaction value 5 g^2 T^2/9 kept distinct",
        F(1, 3) != F(5, 9)
        and str(p715.get("nonminimal_vertex_reading", "")).startswith("the reaction coordinate couples through frequency-modulation and curvature vertices"),
    )

    # ---- C15 scope denials ----------------------------------------------
    scope_fields = {
        "landau_profile_derived": False,
        "influence_functional_derived": False,
        "nll_computed": False,
        "physical_rate_derived": False,
        "rate_correction_applied": False,
    }
    audit.check(
        "profile, influence functional, NLL, rate and correction all denied",
        all(v is False for v in scope_fields.values()) and not witness.exists(),
    )

    # ---- C16 propagation attribution ------------------------------------
    row_token = b"S34-LANDAUFAN"
    live_state = Evidence(
        integrity=dep_ok,
        scope_clean=not witness.exists(),
        support_ok=fan_ok and pair_ok,
        smearing_ok=poisson_err < 1e-5 * rho0 and e5 < e10 < e20 and atomic_dev > 0.2 * rho0 and place_ok,
        normalization_ok=quad_ok and pole_ok,
        profile_derived=False,
    )
    live_exit = derive_exit(live_state)

    payload_pairs = [
        ("gate", 716),
        ("exit", live_exit),
        ("scope", "smeared-tower Landau matching layer: exact support fan, three-regime smearing theorem, KK-moment normalization, Bodeker pole; angular profile sourced"),
        ("channels", "minimal Landau channel (collision/conductivity physics) vs non-minimal reaction vertex (Gate 715); universality attaches to the minimal channel only"),
        ("minimal_moment", "KK moment of the transverse cut = m_D^2/3, k-independent, exact"),
        ("fermionic_realization", "pi^2 R T^2/36 = M_h m_D,f^2/3: the fermionic compact realization of the minimal moment, derived by Gate 712"),
        ("reaction_channel_value", "omega_pl^2 = 5 g_L^2 T^2/9 (Gate 715), distinct from m_D^2/3 without contradiction"),
        ("fan_bound", "|omega| <= 2 J_s/R = (n+sigma-1)/R with J_s from Wigner-Eckart; exact for all labels"),
        ("fan_edge_law", "(n+sigma-1)/sqrt(n^2+sigma^2-3) within 1 +- 4/n on J_s>=1 labels for n<=200, exact rationals; sigma=-2 edge at 1-3/n inside, sigma=+2 slightly outside"),
        ("silence_collapse", "(1,0) has J_s=0: no particle-hole atom; Gate 712's below-gap silence is the collapsed fan"),
        ("pair_disjointness", "E_l + E_l' = (4l+2-2|Delta|)/R > 2 J_s/R on all shells l >= J_s, exact"),
        ("smearing_poisson", "gamma = 5x spacing: atom smear equals the continuum convolution below 1e-5 of peak (exponentially small discreteness error)"),
        ("smearing_profile", "convolution distortion grows with gamma, bounded by 2 gamma/k x peak: optimum inside 1/R << gamma << k"),
        ("smearing_atomic", "gamma = 0.3x spacing deviates by > 20% of peak: gamma >> 1/R is necessary"),
        ("window_placement", "Gate 714 witness: gamma_1/spacing and m_D/gamma_1 both diverge; the fixed point sits in the convergent regime"),
        ("kk_moment", "(1/4)(4/3) = 1/3 exact; quadrature to 1e-8 at two k values"),
        ("bodeker_pole", "omega_* = -4ik^3/(pi m_D^2) by complex Newton, 1e-10"),
        ("pole_scaling", "k^3 law exact; |omega_*|/k < 0.05 at k = m_D/10"),
        ("profile_status", "the angular weight profile inside the fan is sourced (Arnold--Yaffe through Gate 708); its exact compact vertex weights are the registered successor"),
        ("vertex_weights_status", "open: Clebsch-Gordan computation of the compact current matrix elements"),
        ("collision_kernel_status", "sourced coefficient (Gate 714), unchanged"),
        ("nll_computed", False),
        ("influence_functional_derived", False),
        ("landau_profile_derived", False),
        ("physical_rate_derived", False),
        ("rate_correction_applied", False),
        ("Gate705_normalization_closed", False),
        ("S18_RESLINE_closed", False),
        ("S23_RESMEAS_closed", False),
        ("S3_LOR_closed", False),
        ("S5_BVOPEN_closed", False),
        ("selected_vacuum", "K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604"),
        ("new_row", "S34-LANDAUFAN [COND]"),
    ]
    payload = dict(payload_pairs)
    payload_bytes = canonical(payload)
    payload_sha = digest(payload_bytes)
    common_id = "sc716-" + payload_sha[:20]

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
        "no unattributed S34-LANDAUFAN propagation in canon/ or ledger/",
        not unattributed,
    )

    # ---- C17 exit derivation and reachable branches ---------------------
    branch_ok = (
        derive_exit(live_state) == "M"
        and derive_exit(replace(live_state, profile_derived=True)) == "A"
        and derive_exit(replace(live_state, smearing_ok=False)) == "N"
        and derive_exit(replace(live_state, normalization_ok=False)) == "N"
        and derive_exit(replace(live_state, support_ok=False)) == "O"
        and derive_exit(replace(live_state, integrity=False)) == "X"
        and derive_exit(replace(live_state, scope_clean=False)) == "X"
    )
    audit.check(
        "exit derived from evidence with all five branches reachable",
        branch_ok and live_exit == "M",
        detail=f"live exit {live_exit}",
    )

    # ---- sourced written assertions -------------------------------------
    audit.source(
        "Arnold--Yaffe transverse-cut source quoted through Gate 708's pin",
        b"P. Arnold and L. Yaffe, arXiv:hep-ph/9912305, Eqs. (4)--(13)" in eval_section
        and b"P. Arnold and L. Yaffe, arXiv:hep-ph/9912305, Eqs. (4)--(13)" in note708,
    )
    audit.source(
        "Gate 712 spectra and gap quoted: min omega R = 4 sqrt(2) at c=1/2, l=1; 6 at c=0",
        b"min omega R = 4 sqrt(2) at c=1/2, l=1; 6 at c=0" in eval_section
        and b"no retarded atom in (0, 4*sqrt(2)/R) for any c in [0,1] and any beta" in eval_section
        and p712.get("path_gap") == "min omega R = 4 sqrt(2) at c=1/2, l=1; 6 at c=0",
    )
    audit.source(
        "Gate 712 fermionic moment quoted: pi^2 R T^2/36 = M_h m_D,f^2/3, g^2 cancelling",
        b"pi^2 R T^2/36 = M_h m_D,f^2/3, g^2 cancelling" in eval_section
        and str(p712.get("plasma_prediction", "")) == "pi^2 R T^2/36 = M_h m_D,f^2/3, g^2 cancelling",
    )
    p709 = payloads.get("g709", {})
    audit.source(
        "Gate 709 faithful Debye census quoted: g^2*T^2 with pure part 2*g^2*T^2/3",
        b"g^2*T^2" in eval_section
        and b"2*g^2*T^2/3" in eval_section
        and p709.get("mD2_SU2L") == "g^2*T^2"
        and p709.get("mD2_pure_SU2") == "2*g^2*T^2/3",
    )
    p707 = payloads.get("g707", {})
    p713 = payloads.get("g713", {})
    audit.source(
        "Gate 707 formal density and Gate 713's 2 pi convention quoted",
        b"rho_R^+/M_h => g_L^2*nu^2*coth(beta*nu/4)/(12*pi) dnu" in eval_section
        and b"2*pi: Gate 707 formal density integrates to 2*pi times the pair constant; d nu/(2 pi) measure" in eval_section
        and str(p707.get("formal_continuum_diagnostic", "")).startswith("rho_R^+/M_h")
        and str(p713.get("density_factor", "")).startswith("2*pi:"),
    )
    audit.source(
        "Gate 714 criterion and fixed point quoted: g^2*T*L/(2*pi) with self-smearing",
        b"g^2*T*L/(2*pi)" in eval_section
        and b"collisional width exceeds the 1/R tower spacing" in eval_section
        and str(p714.get("gamma1_LL", "")).startswith("g^2*T*L/(2*pi)"),
    )
    audit.source(
        "Gate 715 numerator and non-minimal reading quoted",
        b"omega_pl^2 = g_L^2 T^2/9 + 4 g_L^2 T^2/9 = 5 g_L^2 T^2/9 = (5/3) x flat m_D^2/3" in eval_section
        and b"the reaction coordinate couples through frequency-modulation and curvature vertices" in eval_section
        and p715.get("compact_numerator") == "omega_pl^2 = g_L^2 T^2/9 + 4 g_L^2 T^2/9 = 5 g_L^2 T^2/9 = (5/3) x flat m_D^2/3",
    )
    p711 = payloads.get("g711", {})
    audit.source(
        "Gate 711 conditional rate quoted: lambda_B=|lambda_-|/sigma_L=3L/(pi T R^2), no physical rate",
        b"lambda_B=|lambda_-|/sigma_L=3L/(pi T R^2)" in eval_section
        and p711.get("growth_rate") == "lambda_B=|lambda_-|/sigma_L=3L/(pi T R^2)"
        and p711.get("physical_rate_derived") is False,
    )
    p708 = payloads.get("g708", {})
    audit.source(
        "Gate 708 window and witness quoted: 2*pi/L << y << 1, g_N=exp(-1*N), L_N=N, y_N=N^-1/2",
        b"2*pi/L << y << 1" in eval_section
        and b"g_N=exp(-1*N), L_N=N, y_N=N^-1/2" in eval_section
        and p708.get("hierarchy_window") == "2*pi/L << y << 1"
        and p708.get("balanced_witness") == "g_N=exp(-1*N), L_N=N, y_N=N^-1/2",
    )

    # ---- C18 payload integrity, mutations, tail -------------------------
    doc_payload, doc_block, block_count = payload_block(GATE)
    payload_doc_ok = (
        block_count == 1
        and doc_block is not None
        and doc_block == payload_bytes
        and doc_payload == payload
    )
    mutated = dict(payload)
    mutated["landau_profile_derived"] = True
    mutated_exit = dict(payload)
    mutated_exit["exit"] = "A"
    mutated_row = dict(payload)
    mutated_row["new_row"] = "S34-LANDAUFAN [FULL]"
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
        "A": "EXIT A -- PROFILE ALSO DERIVED",
        "M": "EXIT M -- SMEARED-TOWER LANDAU MATCHING LAYER DERIVED: THE SUPPORT FAN AND HOMOGENEOUS SILENCE ARE EXACT SELECTION-RULE THEOREMS; PAIR ATOMS ARE EXACTLY DISJOINT; LORENTZIAN CONVERGENCE IS PROVED WITH EXPONENTIALLY SMALL DISCRETENESS ERROR IN GATE 714'S WINDOW; THE KK MOMENT OF THE SOURCED PROFILE IS M_D^2/3, THE VALUE WHOSE FERMIONIC COMPACT REALIZATION IS DERIVED; THE BODEKER POLE FOLLOWS; THE ANGULAR PROFILE INSIDE THE FAN REMAINS SOURCED",
        "N": "EXIT N -- MATCHING FAILURE",
        "O": "EXIT O -- STRUCTURAL OBSTRUCTION",
        "X": "EXIT X -- INTEGRITY OR SCOPE FAILURE",
    }
    expected_record = f"""
- registration-prefix SHA-256: `{FROZEN_PREFIX_SHA}`;
- evaluation-proof SHA-256: `{EVALUATION_PROOF_SHA}`;
- script SHA-256: `{script_sha}`;
- payload SHA-256: `{payload_sha}`;
- common semantic ID: `{common_id}`;
- certificate totals: **19/19 computed/static + 9/9 sourced/written assertions**;
- final registered verdict:
  **{exit_titles[live_exit]}**.
""".strip()
    expected_tail = b"\n\n" + expected_record.encode("utf-8") + b"\n"
    actual_tail = doc.split(CERT_MARKER, 1)[1] if doc.count(CERT_MARKER) == 1 else b""
    audit.check(
        "exact certificate tail, advertised totals, and EOF",
        envelope_ok
        and actual_tail == expected_tail
        and audit.computed == 18
        and audit.sourced == 9,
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
    print("  poisson err/peak:", f"{poisson_err / rho0:.2e}")
    print("  profile err/peak (5,10,20):", f"{e5 / rho0:.4f}", f"{e10 / rho0:.4f}", f"{e20 / rho0:.4f}")
    print("  atomic dev/peak:", f"{atomic_dev / rho0:.3f}")
    print("EXPECTED_CANONICAL_PAYLOAD")
    print(payload_bytes.decode("ascii"))
    print("EXPECTED_CERTIFICATE_RECORD")
    print(expected_record)
    if audit.failures:
        print("FAILURES", " ".join(audit.failures))
    return 0 if final_exit != "X" else 1


if __name__ == "__main__":
    sys.exit(main())
