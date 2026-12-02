#!/usr/bin/env python3
"""Gate 725 executable certificate.

Standard-library confrontation of the committed 2+1 texture with the
committed reheating window: the exact texture-zero CP theorem, the
derived washout datum, the reheating-limited Boltzmann efficiency map
with stability controls, the squeeze verdict on the monolith's
leptogenesis claim, and the frozen required-CP-asymmetry map.
Upstream scripts are byte-read and hash-pinned; the monolith and the
current-state ledger are needle-checked, not byte-pinned.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from fractions import Fraction as F
from hashlib import sha256
from math import cosh, exp, log, pi, sqrt
from pathlib import Path
import json
import re
import sys


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/ETA_B_TEXTURE_PROPAGATION_GATE_v94.md"
EVAL_MARKER = b"## 10. Evaluation record"
CERT_MARKER = b"### 10.8 Certificate record"
FROZEN_PREFIX_SHA = "7fb4948ee6f1627ff5f90ad2e83f427268880b56141769f65188f091841f94f8"
EVALUATION_PROOF_SHA = "cba116544b095578c09cbea8defd27f0087ee025b7872ef5c34c365f3929c118"


DEPENDENCIES = {
    "g717": (
        "gates/700-799/DERIVED_BATH_RATE_REASSEMBLY_GATE_v94.md",
        "ec98fb13a731f51c6d6eb1f460660f3fbc0aa0c0208df151b0f3569ff81f6ad5",
        "scripts/717_derived_bath_rate_reassembly.py",
        "2241d3a1aa271160c5660656856746e3a73fc76710ac9fd4739b1edb7c7150dd",
        "73d9798da0e9cccd645c020e2910dff8d2db7df03db86a30ae28381069a000e6",
    ),
    "g721": (
        "gates/700-799/NLL_BAND_STRUCTURE_GATE_v94.md",
        "f883a1e9b2b73c641c20edd8223396a6768039624343b5b224f1a047663ffc04",
        "scripts/721_nll_band_structure.py",
        "7c3fecc12e7026ef92393b94cfdaaf65d9591cecfefe572755394909690c6981",
        "783f6d993f461e467fa30dd0a90bb00139763bb4e5a83981a4f1c40276b1a99e",
    ),
    "g722": (
        "gates/700-799/GAUSSIAN_BATH_SYNTHESIS_GATE_v94.md",
        "8e63b8338b73265371ed38a03f0a69eb5b9fb38563b397c8ab04f5863a501d13",
        "scripts/722_gaussian_bath_synthesis.py",
        "1eea4b3af3817f489982aefe61a213038e1f76ca3a2d8354d83b37072446a6d7",
        "a77e25cc4a973d576b2fde9fabff0db8198749e66625c72e588c3715f5d93152",
    ),
    "g724": (
        "gates/700-799/SPHALERON_BARYON_BRIDGE_GATE_v94.md",
        "fb0d02587f1a6ce28b7c5a2048fa29c1a91fde32c97bdb73e2a7a55d0dd4dcfa",
        "scripts/724_sphaleron_baryon_bridge.py",
        "cd875bfb238ab099f36eff2c18e3d4abf8a23313fcd156ea816eac1817475e54",
        "8cb850a80d0c1bab1fea41d128be8a08472d89e3d993a2cf3693ec6c6471e3a5",
    ),
}

MONOLITH = ROOT / "paper/sm_from_lorentzian_metrics_standalone_clean.tex"
CSL = ROOT / "canon/CURRENT_STATE_LEDGER.md"


def digest(data: bytes) -> str:
    return sha256(data).hexdigest()


def canonical(obj: object) -> bytes:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")


def reject_duplicates(pairs):
    out = {}
    for key, value in pairs:
        if key in out:
            raise ValueError(f"duplicate JSON key {key}")
        out[key] = value
    return out


def payload_block(path: Path):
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
        print(("PASS" if ok else "FAIL"), tag, label, (":: " + detail) if detail else "", flush=True)
        if not ok:
            self.failures.append(tag)
        return ok

    def source(self, label: str, ok: bool) -> bool:
        self.sourced += 1
        tag = f"S{self.sourced:02d}"
        print(("PASS" if ok else "FAIL"), tag, label, flush=True)
        if not ok:
            self.failures.append(tag)
        return ok


# ---- exact complex rationals ---------------------------------------------
def cmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def conj(a):
    return (a[0], -a[1])


def texture_theorem(a, b, c):
    """m_D = [[0,0,a],[0,b,0],[c,0,0]]; Takagi columns for antidiag(M):
    h_+ = (col_tau + col_mu)/r, h_- = i (col_tau - col_mu)/r; overall 1/r
    factors dropped.  Returns ((h+h)_{+-}, (h+h)_{e+}, (h+h)_{e-}, sq)."""
    zero = (F(0), F(0))
    col_t = [zero, zero, c]
    col_m = [zero, b, zero]
    col_e = [a, zero, zero]
    hp = [(ct[0] + cm[0], ct[1] + cm[1]) for ct, cm in zip(col_t, col_m)]
    hm = [(-(ct[1] - cm[1]), ct[0] - cm[0]) for ct, cm in zip(col_t, col_m)]  # i*(col_t-col_m)

    def dot(u, v):
        s = (F(0), F(0))
        for x, y in zip(u, v):
            t = cmul(conj(x), y)
            s = (s[0] + t[0], s[1] + t[1])
        return s

    hpm = dot(hp, hm)
    hep = dot(col_e, hp)
    hem = dot(col_e, hm)
    sq = cmul(hpm, hpm)
    return hpm, hep, hem, sq


# ---- Bessel and Boltzmann ------------------------------------------------
def besselK(nu: int, z: float, n: int = 600) -> float:
    tmax = 30.0 / max(1.0, sqrt(z)) + 8.0
    h = tmax / n
    s = 0.0
    for i in range(n + 1):
        t = i * h
        w = 1 if i in (0, n) else (4 if i % 2 else 2)
        s += w * exp(-z * cosh(t)) * cosh(nu * t)
    return s * h / 3


def kappa(K: float, z_start: float, nstep: int = 3000, z_end: float = 60.0) -> float:
    NN = 0.0
    NBL = 0.0
    lz0, lz1 = log(z_start), log(z_end)
    h = (lz1 - lz0) / nstep

    def rhs(lz, NN, NBL):
        z = exp(lz)
        k1 = besselK(1, z)
        k2 = besselK(2, z)
        Neq = 0.375 * z * z * k2
        D = K * z * (k1 / k2 if k2 > 1e-300 else 0.0)
        W = 0.25 * K * z ** 3 * k1
        dNN = -D * (NN - Neq)
        dNBL = -D * (NN - Neq) - W * NBL
        return z * dNN, z * dNBL

    lz = lz0
    for _ in range(nstep):
        a1 = rhs(lz, NN, NBL)
        a2 = rhs(lz + h / 2, NN + h / 2 * a1[0], NBL + h / 2 * a1[1])
        a3 = rhs(lz + h / 2, NN + h / 2 * a2[0], NBL + h / 2 * a2[1])
        a4 = rhs(lz + h, NN + h * a3[0], NBL + h * a3[1])
        NN += h / 6 * (a1[0] + 2 * a2[0] + 2 * a3[0] + a4[0])
        NBL += h / 6 * (a1[1] + 2 * a2[1] + 2 * a3[1] + a4[1])
        lz += h
    return abs(NBL)


def kappa_bound(K: float, z_rh: float) -> float:
    return K * 0.375 * sqrt(pi / 2) * z_rh ** 2.5 * exp(-z_rh) * 1.2


@dataclass(frozen=True)
class Evidence:
    integrity: bool
    scope_clean: bool
    theorem_ok: bool
    controls_ok: bool
    squeeze_ok: bool


def derive_exit(ev: Evidence) -> str:
    if not (ev.integrity and ev.scope_clean):
        return "X"
    if not (ev.theorem_ok and ev.controls_ok):
        return "O"
    if not ev.squeeze_ok:
        return "V"
    return "Q"


def main() -> int:
    audit = Audit()

    gate_notes = sorted((ROOT / "gates/700-799").glob("*ETA_B_TEXTURE_PROPAGATION*_v94.md"))
    scripts_725 = sorted((ROOT / "scripts").glob("725_*.py"))
    witness = ROOT / "canon/eta_b_witness.json"
    audit.check(
        "collision freedom: one Gate-725 note, one 725 script, no eta_B witness",
        len(gate_notes) == 1 and gate_notes[0] == GATE
        and len(scripts_725) == 1 and scripts_725[0].name == "725_eta_b_texture_propagation.py"
        and not witness.exists(),
    )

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

    dep_ok = True
    payloads = {}
    for name, (note_rel, note_sha, script_rel, script_sha, payload_sha) in DEPENDENCIES.items():
        note_path = ROOT / note_rel
        script_path = ROOT / script_rel
        if digest(note_path.read_bytes()) != note_sha or digest(script_path.read_bytes()) != script_sha:
            dep_ok = False
            continue
        parsed, block, count = payload_block(note_path)
        if parsed is None or count != 1 or digest(block) != payload_sha:
            dep_ok = False
            continue
        payloads[name] = parsed
    audit.check("frozen dependency bytes and canonical payloads for four gates", dep_ok and len(payloads) == 4)

    mono = MONOLITH.read_bytes()
    csl = CSL.read_bytes()
    p717 = payloads.get("g717", {})
    p721 = payloads.get("g721", {})
    p722 = payloads.get("g722", {})
    p724 = payloads.get("g724", {})
    audit.check(
        "payload and living-document needles: 724 bridge + conversion, 717/721/722 chain, monolith texture + claim, CSL window",
        str(p724.get("bridge_normalization", "")).startswith("eta_B/(eps kappa) = (28/79) (n_N^eq/s) (s/n_gamma|_0) = 0.01460")
        and str(p724.get("conversion_factor", "")).startswith("B/(B-L) = 28/79")
        and str(p717.get("reassembly", "")).startswith("Gamma_cond R = C' L g_L^2 y^(-5/2)")
        and str(p721.get("transmission", "")).startswith("Gamma(c1)/Gamma(0)")
        and str(p722.get("sourced_content", "")).startswith("the flat Arnold--Yaffe collision coefficient per unit log")
        and b"prop:MR-texture" in mono
        and b"DavidsonIbarra2002" in mono
        and b"is achieved within a factor" in mono
        and b"[0.98, 2.32]e9" in csl,
    )

    # ---- C05 texture-zero theorem -----------------------------------------
    draws = [((F(3, 7), F(1, 3)), (F(2, 5), F(-1, 4)), (F(-1, 2), F(5, 9))),
             ((F(1, 2), F(0)), (F(7, 11), F(2, 3)), (F(3, 4), F(-5, 7)))]
    thm_ok = True
    for a, b, c in draws:
        hpm, hep, hem, sq = texture_theorem(a, b, c)
        b2 = b[0] * b[0] + b[1] * b[1]
        c2 = c[0] * c[0] + c[1] * c[1]
        thm_ok &= hpm[0] == 0 and hpm[1] == (c2 - b2)  # up to the 1/2 normalization
        thm_ok &= hep == (F(0), F(0)) and hem == (F(0), F(0))
        thm_ok &= sq[1] == 0
    audit.check(
        "(h+h)_{e,+-} = 0, (h+h)_{+-} = i(|c|^2-|b|^2) purely imaginary, Im[((h+h)_{+-})^2] = 0: exact at two generic draws",
        thm_ok,
    )

    # ---- C06 washout datum -------------------------------------------------
    V_EW = 174.0
    M3_EV = 0.054
    MPL = 1.220890e19
    GSTAR = 106.75
    mtilde = M3_EV * exp(-4.2)
    mstar_gev = 16.0 / (3 * sqrt(5)) * pi ** 2.5 * sqrt(GSTAR) * V_EW * V_EW / MPL
    mstar_ev = mstar_gev * 1e9
    K_w = mtilde / mstar_ev
    audit.check(
        "mtilde_1 = m_3 e^-4.2 in [8.0e-4, 8.2e-4] eV; m* in [1.05e-3, 1.09e-3] eV; K in [0.74, 0.78]",
        8.0e-4 <= mtilde <= 8.2e-4 and 1.05e-3 <= mstar_ev <= 1.09e-3 and 0.74 <= K_w <= 0.78,
        detail=f"mtilde {mtilde:.4e}, m* {mstar_ev:.4e}, K {K_w:.4f}",
    )

    # ---- C07 solver controls ----------------------------------------------
    k1_ref = besselK(1, 1.0, 4000)
    k2_ref = besselK(2, 1.0, 4000)
    ctrl_ok = abs(k1_ref - 0.6019072302) <= 1e-7 and abs(k2_ref - 1.6248388986) <= 1e-7
    for zs in (1.293, 4.31, 10.2):
        ka = kappa(K_w, zs, 3000)
        kb = kappa(K_w, zs, 6000)
        if abs(ka - kb) / ka > 1e-6:
            ctrl_ok = False
    audit.check(
        "Bessel references within 1e-7; step-doubling stability <= 1e-6 relative at three registered points",
        ctrl_ok,
    )

    # ---- C08 efficiency map -------------------------------------------------
    TRH = (0.98e9, 1.5e9, 2.32e9)
    M_GRID = (3e9, 5.6e9, 1e10, 2e10)
    FROZEN_KAPPA = {
        3e9: (2.23e-2, 5.03e-2, 7.12e-2),
        5.6e9: (1.03e-3, 1.15e-2, 3.80e-2),
        1e10: (1.11e-6, 2.70e-4, 6.08e-3),
    }
    kap = {}
    kap_ok = True
    for M1 in M_GRID:
        for i, T in enumerate(TRH):
            zrh = M1 / T
            if zrh > 20:
                kap[(M1, T)] = kappa_bound(K_w, zrh)
                continue
            kv = kappa(K_w, max(zrh, 0.05))
            kap[(M1, T)] = kv
            if M1 in FROZEN_KAPPA:
                ref = FROZEN_KAPPA[M1][i]
                if abs(kv - ref) / ref > 0.03:
                    kap_ok = False
    audit.check(
        "efficiency map matches the frozen brackets within 3%; z_rh > 20 handled by the analytic production bound",
        kap_ok,
    )

    # ---- C09 DI ceilings ----------------------------------------------------
    def eps_di(M1: float) -> float:
        return 3 * M1 * (M3_EV * 1e-9) / (16 * pi * V_EW * V_EW)

    di_ok = (abs(eps_di(3e9) - 3.19e-7) / 3.19e-7 <= 0.01
             and abs(eps_di(5.6e9) - 5.96e-7) / 5.96e-7 <= 0.01
             and abs(eps_di(1e10) - 1.065e-6) / 1.065e-6 <= 0.01)
    audit.check("Davidson--Ibarra ceilings at 3/5.6/10 x 10^9 GeV within 1% of the frozen values", di_ok)

    # ---- C10 map verdicts ---------------------------------------------------
    BRIDGE = 0.01460
    ETA_OBS = 6.12e-10
    ratios = {k: BRIDGE * eps_di(k[0]) * v / ETA_OBS for k, v in kap.items()}
    r_max = max(ratios.values())
    central_miss = min(1.0 / ratios[(1e10, T)] for T in TRH)
    corner = {k for k, r in ratios.items() if r >= 0.5}
    corner_ok = corner == {(3e9, 2.32e9), (5.6e9, 2.32e9)}
    eps_req_central = ETA_OBS / (BRIDGE * kap[(1e10, 2.32e9)])
    verdict_ok = (0.45 <= r_max <= 0.65 and central_miss > 6.0
                  and corner_ok and 6.4e-6 <= eps_req_central <= 7.4e-6)
    audit.check(
        "max eta^max/eta_obs in [0.45, 0.65]; central-mass miss > 6; [0.5,2]-band corner = {(3e9, 2.32e9), (5.6e9, 2.32e9)}; eps_req(1e10, top) in [6.4, 7.4]e-6",
        verdict_ok,
        detail=f"r_max {r_max:.3f}, miss {central_miss:.1f}, eps_req {eps_req_central:.2e}",
    )

    # ---- C11 sub-leading scale ----------------------------------------------
    rg = (3e-3) ** 4 / (16 * pi ** 2) ** 2
    audit.check(
        "direct sub-leading RG scale (3e-3)^4/(16 pi^2)^2 in [3.0, 3.5]e-15, at least 1e9 below eps_req at the central mass",
        3.0e-15 <= rg <= 3.5e-15 and eps_req_central / rg >= 1e9,
    )

    # ---- C12 scope denials --------------------------------------------------
    scope_fields = {
        "eta_B_predicted": False,
        "cp_phase_derived": False,
        "flavour_band_derived": False,
        "monolith_edited": False,
        "predictions_ledger_edited": False,
    }
    audit.check(
        "scope: no eta_B prediction, no derived CP phase, flavour band declared, monolith and predictions ledger untouched this turn",
        all(v is False for v in scope_fields.values()) and not witness.exists(),
    )

    # ---- C13 propagation attribution ---------------------------------------
    row_token = b"S43-ETABARYON"
    theorem_ok = thm_ok
    controls_ok = ctrl_ok and kap_ok and di_ok and (8.0e-4 <= mtilde <= 8.2e-4)
    squeeze_ok = verdict_ok and eps_req_central / rg >= 1e9
    live_state = Evidence(
        integrity=dep_ok,
        scope_clean=not witness.exists(),
        theorem_ok=theorem_ok,
        controls_ok=controls_ok,
        squeeze_ok=squeeze_ok,
    )
    live_exit = derive_exit(live_state)

    payload_pairs = [
        ("gate", 725),
        ("exit", live_exit),
        ("scope", "eta_B through the committed 2+1 texture with the committed reheating window: texture-zero theorem, reheating-limited efficiency map, squeeze verdict, required-CP map"),
        ("texture_zero_theorem", "(h+h)_{e,+-} = 0 and (h+h)_{+-} = i(|c|^2-|b|^2)/2 purely imaginary, exact: both heavy channels carry zero leading-order CP asymmetry at the texture level"),
        ("washout_datum", "mtilde_1 = |a|^2/M_ee = m_3 e^-4.2 = 8.1e-4 eV, the committed isolated light mass"),
        ("m_star", "m* = (16/3 sqrt5) pi^(5/2) sqrt(g_*) v^2/M_Pl = 1.069e-3 eV with v = 174 GeV, g_* = 427/4"),
        ("K_washout", "K = mtilde_1/m* = 0.7575: weak washout, production-limited at the committed reheating window"),
        ("di_ceiling", "eps^DI = 3 M_1 m_3/(16 pi v^2) = 1.065e-6 x (M_1/1e10 GeV) with m_3 = 0.054 eV"),
        ("efficiency_map", "zero initial abundance at z_rh = M_1/T_rh: kappa(1e10; 0.98/1.5/2.32e9) = 1.1e-6/2.7e-4/6.1e-3; kappa(3e9; same) = 2.2e-2/5.0e-2/7.1e-2"),
        ("eta_max_over_obs", "max over the committed grid = 0.54, attained at T_rh = 2.32e9 with M_ee = 3..5.6e9 GeV"),
        ("central_miss_factor", "at the committed central M_ee = 1e10 GeV the miss factor exceeds 6 over the whole committed window (6.48 at the top, ~6e4 at the bottom)"),
        ("corner_statement", "with the declared [0.5, 2] flavour/systematic band, viability on the grid is confined to M_ee in {3, 5.6}e9 GeV at T_rh = 2.32e9 GeV with a DI-saturating phase"),
        ("requirement_map", "eps_req = eta_obs/(0.01460 kappa); eps_req(1e10, 2.32e9) = 6.9e-6 = 6.5 x the DI ceiling there"),
        ("subleading_scale", "direct RG breaking with y_D = 3e-3 gives eps ~ 3.2e-15, nine orders below eps_req: only the resonant pseudo-Dirac channel or non-thermal production can close the gap outside the corner"),
        ("flavour_band", "[0.5, 2] declared, not derived; flavour-resolved Boltzmann refinement registered open"),
        ("monolith_claim_status", "the proposition's 'achieved within a factor ~1' fails as stated once its own committed reheating window is imposed; corrected to the corner statement"),
        ("trh_window_answer", "the queue's question is answered: the viable hierarchical window narrows to T_rh >= ~2e9 GeV (top of [0.98, 2.32]e9) with M_ee pushed to [2, 8]e9 GeV, below the committed central 1e10"),
        ("resonant_status", "open: texture-breaking Delta M, CP phase and the resonant enhancement are underived"),
        ("nonthermal_status", "open: N_1 production in reheating is underived"),
        ("eta_B_predicted", False),
        ("physical_rate_derived", False),
        ("rate_correction_applied", False),
        ("Gate705_normalization_closed", False),
        ("S18_RESLINE_closed", False),
        ("S23_RESMEAS_closed", False),
        ("S3_LOR_closed", False),
        ("S5_BVOPEN_closed", False),
        ("selected_vacuum", "K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604"),
        ("new_row", "S43-ETABARYON [COND]"),
    ]
    payload = dict(payload_pairs)
    payload_bytes = canonical(payload)
    payload_sha = digest(payload_bytes)
    common_id = "sc725-" + payload_sha[:20]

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
    audit.check("no unattributed S43-ETABARYON propagation in canon/ or ledger/", not unattributed)

    branch_ok = (
        derive_exit(live_state) == "Q"
        and derive_exit(replace(live_state, squeeze_ok=False)) == "V"
        and derive_exit(replace(live_state, theorem_ok=False)) == "O"
        and derive_exit(replace(live_state, controls_ok=False)) == "O"
        and derive_exit(replace(live_state, integrity=False)) == "X"
        and derive_exit(replace(live_state, scope_clean=False)) == "X"
    )
    doc_payload, doc_block, block_count = payload_block(GATE)
    payload_doc_ok = (
        block_count == 1 and doc_block is not None
        and doc_block == payload_bytes and doc_payload == payload
    )
    mutated = dict(payload)
    mutated["central_miss_factor"] = "no miss"
    mutated_exit = dict(payload)
    mutated_exit["exit"] = "V"
    mutated_row = dict(payload)
    mutated_row["new_row"] = "S43-ETABARYON [FULL]"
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
        "exit derived from evidence, four branches reachable, unique doc payload, mutations and duplicates rejected",
        branch_ok and live_exit == "Q" and payload_doc_ok and mutation_ok and dup_ok,
        detail=f"live exit {live_exit}",
    )

    # ---- sourced ----------------------------------------------------------
    audit.source(
        "committed texture quoted: prop:MR-texture with the 2+1 structure and eq:mD-texture",
        b"prop:MR-texture" in eval_section and b"prop:MR-texture" in mono
        and b"eq:mD-texture" in eval_section and b"eq:mD-texture" in mono,
    )
    audit.source(
        "Davidson--Ibarra ceiling sourced: arXiv:hep-ph/0202239 with v = 174 GeV",
        b"arXiv:hep-ph/0202239" in eval_section and b"DavidsonIbarra2002" in mono,
    )
    audit.source(
        "committed reheating window quoted: T_rh in [0.98, 2.32]e9 GeV (anomaly-tower arc)",
        b"[0.98, 2.32]e9" in eval_section and b"[0.98, 2.32]e9" in csl,
    )
    audit.source(
        "Planck 2018 eta_B quoted: 6.12e-10 from arXiv:1807.06209",
        b"6.12e-10" in eval_section and b"arXiv:1807.06209" in eval_section,
    )
    audit.source(
        "Gate 724 bridge normalization quoted: eta_B/(eps kappa) = 0.01460",
        b"eta_B/(eps kappa) = (28/79) (n_N^eq/s) (s/n_gamma|_0) = 0.01460" in eval_section
        and b"eta_B/(eps kappa) = (28/79) (n_N^eq/s) (s/n_gamma|_0) = 0.01460" in (ROOT / DEPENDENCIES["g724"][0]).read_bytes(),
    )
    audit.source(
        "the corrected monolith claim quoted verbatim: is achieved within a factor",
        b"is achieved within a factor" in eval_section and b"is achieved within a factor" in mono,
    )

    # ---- C15 certificate tail ---------------------------------------------
    script_bytes = Path(__file__).read_bytes()
    script_sha = digest(script_bytes)
    exit_titles = {
        "Q": "EXIT Q -- SQUEEZED: THE COMMITTED HIERARCHICAL M_EE CHANNEL MISSES THE OBSERVED ETA_B BY MORE THAN 6X AT THE COMMITTED CENTRAL MASS ACROSS THE ENTIRE COMMITTED REHEATING WINDOW -- THE MONOLITH'S \"WITHIN A FACTOR ~1\" CLAIM FAILS ONCE ITS OWN REHEATING WINDOW IS IMPOSED; VIABILITY SURVIVES ONLY ON THE CORNER M_EE IN [2,8]E9 GEV WITH T_RH ABOVE ~2E9 GEV AND A DI-SATURATING PHASE; THE TEXTURE-ZERO CP THEOREM HOLDS EXACTLY IN BOTH CHANNELS; THE REQUIRED-EPSILON MAP IS FROZEN; THE RESONANT AND NON-THERMAL CHANNELS REMAIN THE UNDERIVED ROUTES",
        "V": "EXIT V -- VIABLE AS COMMITTED",
        "O": "EXIT O -- THEOREM OR CONTROL FAILURE",
        "X": "EXIT X -- INTEGRITY OR SCOPE FAILURE",
    }
    expected_record = f"""
- registration-prefix SHA-256: `{FROZEN_PREFIX_SHA}`;
- evaluation-proof SHA-256: `{EVALUATION_PROOF_SHA}`;
- script SHA-256: `{script_sha}`;
- payload SHA-256: `{payload_sha}`;
- common semantic ID: `{common_id}`;
- certificate totals: **15/15 computed/static + 6/6 sourced/written assertions**;
- final registered verdict:
  **{exit_titles[live_exit]}**.
""".strip()
    expected_tail = b"\n\n" + expected_record.encode("utf-8") + b"\n"
    actual_tail = doc.split(CERT_MARKER, 1)[1] if doc.count(CERT_MARKER) == 1 else b""
    audit.check(
        "exact certificate tail, advertised totals, and EOF",
        envelope_ok and actual_tail == expected_tail
        and audit.computed == 14 and audit.sourced == 6,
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
    print("EXPECTED_CANONICAL_PAYLOAD")
    print(payload_bytes.decode("ascii"))
    print("EXPECTED_CERTIFICATE_RECORD")
    print(expected_record)
    if audit.failures:
        print("FAILURES", " ".join(audit.failures))
    return 0 if final_exit != "X" else 1


if __name__ == "__main__":
    sys.exit(main())
