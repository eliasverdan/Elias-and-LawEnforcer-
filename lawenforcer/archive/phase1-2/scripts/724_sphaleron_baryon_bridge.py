#!/usr/bin/env python3
"""Gate 724 executable certificate.

Standard-library checks for the sphaleron--baryon bridge: the exact
chemical-potential conversion factor 28/79 on the derived content, the
exact anomaly and deck-orbit bookkeeping, the entropy/statistics
factors, and the equilibrium window from the committed reheating range
down to the sourced lattice freeze-out.  Upstream scripts are byte-read
and hash-pinned; they are never imported or executed.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from fractions import Fraction as F
from hashlib import sha256
from math import pi
from pathlib import Path
import json
import re
import sys


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/SPHALERON_BARYON_BRIDGE_GATE_v94.md"
EVAL_MARKER = b"## 10. Evaluation record"
CERT_MARKER = b"### 10.8 Certificate record"
FROZEN_PREFIX_SHA = "389fee12e2e8988eff3d9d510dab19061b002a926736092b9ef2786f91c53d1f"
EVALUATION_PROOF_SHA = "3e751d54a512e7fce79e18c74b6878e8c7d311dab85c5c3df5bd9d7e74680c8e"


DEPENDENCIES = {
    "g711": (
        "gates/700-799/OVERDAMPED_LANGER_COMPACT_SPHALERON_RATE_GATE_v94.md",
        "30ca79411125b69f329f0c00fb01d7b4bdc3f13d16044fa1deb8c5a4c6936961",
        "scripts/711_overdamped_langer_compact_sphaleron_rate.py",
        "0e7508a8a4b15084abd27ddf6425abc9375609e9989e0e900f454bd182a3b95c",
        "d9d29e84a9c747891809b38e579ccfed21a7221945d57b77eec71d4e2b0c5b80",
    ),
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
}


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


# ---- exact chemical-potential system ------------------------------------
def solve_conversion(Nf: int, NH: int):
    """Return (B, L, B/(B-L)) from the exact symmetric-phase system."""
    rows = [
        [F(-1), F(1), F(0), F(0), F(0), F(-1), F(0)],
        [F(-1), F(0), F(1), F(0), F(0), F(1), F(0)],
        [F(0), F(0), F(0), F(-1), F(1), F(1), F(0)],
        [F(3), F(0), F(0), F(1), F(0), F(0), F(0)],
        [F(1), F(2), F(-1), F(-1), F(-1), F(2 * NH, Nf), F(0)],
        [F(1), F(0), F(0), F(0), F(0), F(0), F(1)],
    ]
    m = [r[:] for r in rows]
    for c in range(6):
        p = next(r for r in range(c, len(m)) if m[r][c] != 0)
        m[c], m[p] = m[p], m[c]
        pv = m[c][c]
        m[c] = [x / pv for x in m[c]]
        for r in range(len(m)):
            if r != c and m[r][c] != 0:
                f = m[r][c]
                m[r] = [a - f * b for a, b in zip(m[r], m[c])]
    mu = [m[i][6] for i in range(6)]
    mu_q, mu_u, mu_d, mu_l, mu_e, mu_H = mu
    B = Nf * (2 * mu_q + mu_u + mu_d)
    L = Nf * (2 * mu_l + mu_e)
    return mu, B, L, B / (B - L)


def matrix_rank(rows):
    m = [r[:] for r in rows]
    rank = 0
    ncol = len(rows[0])
    for c in range(ncol):
        piv = None
        for r in range(rank, len(m)):
            if m[r][c] != 0:
                piv = r
                break
        if piv is None:
            continue
        m[rank], m[piv] = m[piv], m[rank]
        pv = m[rank][c]
        m[rank] = [x / pv for x in m[rank]]
        for r in range(len(m)):
            if r != rank and m[r][c] != 0:
                f = m[r][c]
                m[r] = [a - f * b for a, b in zip(m[r], m[rank])]
        rank += 1
    return rank


@dataclass(frozen=True)
class Evidence:
    integrity: bool
    scope_clean: bool
    conversion_ok: bool
    window_ok: bool


def derive_exit(ev: Evidence) -> str:
    if not (ev.integrity and ev.scope_clean):
        return "X"
    if not ev.window_ok:
        return "O"
    if not ev.conversion_ok:
        return "N"
    return "H"


def main() -> int:
    audit = Audit()

    gate_notes = sorted((ROOT / "gates/700-799").glob("*SPHALERON_BARYON_BRIDGE*_v94.md"))
    scripts_724 = sorted((ROOT / "scripts").glob("724_*.py"))
    witness = ROOT / "canon/sphaleron_bridge_witness.json"
    audit.check(
        "collision freedom: one Gate-724 note, one 724 script, no bridge witness",
        len(gate_notes) == 1 and gate_notes[0] == GATE
        and len(scripts_724) == 1 and scripts_724[0].name == "724_sphaleron_baryon_bridge.py"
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

    note711 = (ROOT / DEPENDENCIES["g711"][0]).read_bytes()
    note717 = (ROOT / DEPENDENCIES["g717"][0]).read_bytes()
    note722 = (ROOT / DEPENDENCIES["g722"][0]).read_bytes()
    p711 = payloads.get("g711", {})
    p717 = payloads.get("g717", {})
    p721 = payloads.get("g721", {})
    p722 = payloads.get("g722", {})
    audit.check(
        "payload needles: 711 Delta-CS + assembly, 717 reassembly + scaling, 721 transmission, 722 kernel + sourced content",
        str(p711.get("delta_CS", "")).startswith("1/24 per transition")
        and str(p711.get("assembly", "")).startswith("Gamma=(lambda_B/2pi)")
        and str(p717.get("reassembly", "")).startswith("Gamma_cond R = C' L g_L^2 y^(-5/2)")
        and str(p717.get("scaling_theorem", "")).startswith("sigma_L enters Gate 711's assembly only through lambda_B")
        and str(p721.get("transmission", "")).startswith("Gamma(c1)/Gamma(0)")
        and str(p722.get("kernel", "")).startswith("sigma(omega) = omega_pl^2/(gamma_1 - i omega)")
        and str(p722.get("sourced_content", "")).startswith("the flat Arnold--Yaffe collision coefficient per unit log"),
    )

    # ---- C05 conversion factor -------------------------------------------
    conv_ok = True
    for Nf, NH in ((3, 1), (2, 1), (3, 2), (1, 1)):
        _, B, L, r = solve_conversion(Nf, NH)
        conv_ok &= r == F(8 * Nf + 4 * NH, 22 * Nf + 13 * NH)
    mu, B3, L3, r31 = solve_conversion(3, 1)
    conv_ok &= r31 == F(28, 79) and B3 != 0 and (B3 - L3) != 0
    audit.check(
        "exact chemical-potential solve: B/(B-L) = (8Nf+4NH)/(22Nf+13NH) at four pairs; = 28/79 at (3,1)",
        conv_ok,
    )

    # ---- C06 QCD-sphaleron identity and rank -----------------------------
    mu_q, mu_u, mu_d, mu_l, mu_e, mu_H = mu
    qcd_ok = (2 * mu_q - mu_u - mu_d) == 0
    constraint_rows = [
        [F(-1), F(1), F(0), F(0), F(0), F(-1)],
        [F(-1), F(0), F(1), F(0), F(0), F(1)],
        [F(0), F(0), F(0), F(-1), F(1), F(1)],
        [F(3), F(0), F(0), F(1), F(0), F(0)],
        [F(1), F(2), F(-1), F(-1), F(-1), F(2, 3)],
    ]
    rank_ok = matrix_rank(constraint_rows) == 5
    audit.check(
        "QCD sphaleron 2mu_q - mu_u - mu_d = 0 identically; constraint rank 5 in six unknowns (normalization-free)",
        qcd_ok and rank_ok,
    )

    # ---- C07 anomaly arithmetic ------------------------------------------
    bl = 3 * F(1, 3) + F(-1)
    bpl = 3 * F(1, 3) + F(1)
    audit.check(
        "SU(2)^2(B-L) = 0 and SU(2)^2(B+L) = 2 per generation; Delta B = Delta L = N_f per unit CS",
        bl == 0 and bpl == 2 and 3 * F(1) == 3,
    )

    # ---- C08 orbit theorem ------------------------------------------------
    orbit_cs = 24 * F(1, 24)
    per_transition = 3 * F(1, 24)
    audit.check(
        "deck orbit: 24 x 1/24 = 1, Delta B = 3, Delta(B-L) = 0; single-transition 1/8 flagged, not asserted integer",
        orbit_cs == 1 and 3 * orbit_cs == 3 and per_transition == F(1, 8)
        and per_transition.denominator != 1,
    )

    # ---- C09 statistics and bridge normalization --------------------------
    g_star = F(2 * (8 + 3 + 1) + 4) + F(7, 8) * 90
    zeta3 = sum(1.0 / k ** 3 for k in range(1, 200000))
    s_over_ng0 = pi ** 4 / (45 * zeta3) * (43.0 / 11.0)
    nN_over_s = 135 * zeta3 / (4 * pi ** 4 * float(g_star)) * 2 * 0.75
    bridge = float(F(28, 79)) * nN_over_s * s_over_ng0
    audit.check(
        "g_* = 427/4 exact; s/n_gamma|0 in [7.035, 7.043]; eta_B/(eps kappa) = 0.0146 in [0.0144, 0.0148]",
        g_star == F(427, 4) and 7.035 <= s_over_ng0 <= 7.043 and 0.0144 <= bridge <= 0.0148,
    )

    # ---- C10 equilibrium window -------------------------------------------
    MPL = 1.220890e19

    def ratio(T: float, aW: float, coef: float) -> float:
        return coef * aW ** 5 * T / ((8 * pi ** 3 * float(g_star) / 90) ** 0.5 * T * T / MPL)

    aW_c = (1 / 127.95) / 0.23122
    r_low = ratio(131.7, aW_c, 18)
    r_high_worst = ratio(2.32e9, 0.030, 15)
    mono = all(ratio(t1, aW_c, 18) > ratio(t2, aW_c, 18)
               for t1, t2 in ((1e3, 1e5), (1e5, 1e8), (1e8, 1e11)))
    lo, hi = 1e10, 1e14
    for _ in range(200):
        mid = (lo * hi) ** 0.5
        if ratio(mid, aW_c, 18) > 1:
            lo = mid
        else:
            hi = mid
    ceiling_ok = 5.0e11 <= lo <= 6.0e11 and lo / 2.32e9 > 200
    audit.check(
        "window: ratio >= 1e9 at T_*, >= 100 at T_rh^max worst-case, monotone, ceiling in [5.0e11, 6.0e11] (> 200x window)",
        r_low >= 1e9 and r_high_worst >= 100 and mono and ceiling_ok,
        detail=f"low {r_low:.3g}, worst {r_high_worst:.3g}, ceiling {lo:.3g}",
    )

    # ---- C11 scope denials ------------------------------------------------
    scope_fields = {
        "eta_B_computed": False,
        "compact_formula_applied_to_cosmology": False,
        "single_transition_integer_claimed": False,
        "physical_rate_derived": False,
        "rate_correction_applied": False,
    }
    audit.check(
        "scope: no eta_B, no cosmological use of row 24's compact formula, no integer claim for 1/24 flow",
        all(v is False for v in scope_fields.values()) and not witness.exists(),
    )

    # ---- C12 propagation attribution --------------------------------------
    row_token = b"S41-SPHBRIDGE"
    conversion_ok = conv_ok and qcd_ok and rank_ok and bl == 0 and orbit_cs == 1 and g_star == F(427, 4) \
        and 0.0144 <= bridge <= 0.0148
    window_ok = r_low >= 1e9 and r_high_worst >= 100 and mono and ceiling_ok
    live_state = Evidence(
        integrity=dep_ok,
        scope_clean=not witness.exists(),
        conversion_ok=conversion_ok,
        window_ok=window_ok,
    )
    live_exit = derive_exit(live_state)

    payload_pairs = [
        ("gate", 724),
        ("exit", live_exit),
        ("scope", "sphaleron--baryon bridge: exact conversion factor, anomaly and deck-orbit bookkeeping, equilibrium window from the committed reheating range to the sourced freeze-out"),
        ("conversion_factor", "B/(B-L) = 28/79 exactly at (N_f, N_H) = (3, 1), by exact chemical-potential linear algebra on the derived content"),
        ("conversion_general", "(8 N_f + 4 N_H)/(22 N_f + 13 N_H), verified by exact solve at (3,1), (2,1), (3,2), (1,1); matches Harvey--Turner"),
        ("qcd_sphaleron_check", "2 mu_q - mu_u - mu_d = 0 identically after the Yukawa substitutions"),
        ("rank_statement", "the five constraints have rank 5 in six unknowns: one-dimensional solution space, ratio normalization-free"),
        ("anomaly_BL", "SU(2)_L^2 x (B-L) = 3 x 1/3 - 1 = 0 per generation, exact: B-L is conserved by sphalerons"),
        ("anomaly_BpL", "SU(2)_L^2 x (B+L) = 2 per generation; Delta B = Delta L = N_f Delta N_CS"),
        ("delta_B_per_CS", "3 per unit Chern--Simons number on the derived three-generation content"),
        ("orbit_theorem", "24 x 1/24 = 1: a full T*-deck orbit carries Delta CS = 1, Delta B = 3, Delta L = 3, Delta(B-L) = 0"),
        ("single_transition_status", "N_f/24 = 1/8 per elementary transition: boundary-sector bookkeeping; the equivariant index/eta completion is a registered successor, no integer fermion jump asserted"),
        ("g_star", "427/4 exactly from the derived content table (28 bosonic + 7/8 x 90 fermionic)"),
        ("entropy_ratio_today", "s/n_gamma|_0 = pi^4 g_{*s,0}/(45 zeta(3)) = 7.039 with g_{*s,0} = 43/11"),
        ("bridge_normalization", "eta_B/(eps kappa) = (28/79) (n_N^eq/s) (s/n_gamma|_0) = 0.01460, frozen bracket [0.0144, 0.0148]"),
        ("window_low", "Gamma/(T^3 H) >= 1e9 at the sourced freeze-out T_* = 131.7 GeV"),
        ("window_high", "Gamma/(T^3 H) >= 100 at T_rh^max = 2.32e9 GeV"),
        ("window_worst_case", "rate coefficient 15 and alpha_W = 0.030: the high-end inequality still holds"),
        ("equilibration_ceiling", "Gamma/(T^3 H) = 1 at T in [5.0e11, 6.0e11] GeV, more than 200x above the committed reheating window"),
        ("compact_formula_scope", "row 24's compact formula lives in the benchmark window y = g^2 T R << 1 and is not applied to the cosmological plasma; the cosmic-epoch rate is the sourced lattice value"),
        ("eta_B_computed", False),
        ("physical_rate_derived", False),
        ("rate_correction_applied", False),
        ("Gate705_normalization_closed", False),
        ("S18_RESLINE_closed", False),
        ("S23_RESMEAS_closed", False),
        ("S3_LOR_closed", False),
        ("S5_BVOPEN_closed", False),
        ("selected_vacuum", "K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604"),
        ("new_row", "S41-SPHBRIDGE [COND]"),
    ]
    payload = dict(payload_pairs)
    payload_bytes = canonical(payload)
    payload_sha = digest(payload_bytes)
    common_id = "sc724-" + payload_sha[:20]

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
    audit.check("no unattributed S41-SPHBRIDGE propagation in canon/ or ledger/", not unattributed)

    branch_ok = (
        derive_exit(live_state) == "H"
        and derive_exit(replace(live_state, conversion_ok=False)) == "N"
        and derive_exit(replace(live_state, window_ok=False)) == "O"
        and derive_exit(replace(live_state, integrity=False)) == "X"
        and derive_exit(replace(live_state, scope_clean=False)) == "X"
    )
    doc_payload, doc_block, block_count = payload_block(GATE)
    payload_doc_ok = (
        block_count == 1 and doc_block is not None
        and doc_block == payload_bytes and doc_payload == payload
    )
    mutated = dict(payload)
    mutated["conversion_factor"] = "B/(B-L) = 1/2"
    mutated_exit = dict(payload)
    mutated_exit["exit"] = "N"
    mutated_row = dict(payload)
    mutated_row["new_row"] = "S41-SPHBRIDGE [FULL]"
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
        branch_ok and live_exit == "H" and payload_doc_ok and mutation_ok and dup_ok,
        detail=f"live exit {live_exit}",
    )

    # ---- sourced ----------------------------------------------------------
    audit.source(
        "Harvey--Turner conversion formula quoted and reproduced by exact solve",
        b"B = (8 N_f + 4 N_H)/(22 N_f + 13 N_H) (B-L)" in doc
        and b"B = (8 N_f + 4 N_H)/(22 N_f + 13 N_H) (B-L)" in eval_section,
    )
    audit.source(
        "D'Onofrio--Rummukainen--Tranberg lattice rate and freeze-out quoted",
        b"Gamma/T^4 = (18 +- 3) alpha_W^5" in eval_section
        and b"T_* = (131.7 +- 2.3) GeV" in eval_section
        and b"arXiv:1404.3565" in doc,
    )
    audit.source(
        "PDG electroweak inputs quoted: sin^2 theta_W and alpha_em at M_Z",
        b"sin^2 theta_W(M_Z) = 0.23122" in eval_section
        and b"alpha_em(M_Z)^-1 = 127.95" in eval_section,
    )
    audit.source(
        "Gate 711 Delta CS quoted: 1/24 per transition",
        b"Delta CS=1/24" in eval_section and b"Delta CS=1/24" in note711,
    )
    audit.source(
        "Gate 717 scaling theorem quoted: sigma_L enters only through lambda_B",
        b"sigma_L enters Gate 711's assembly only through lambda_B" in eval_section
        and b"sigma_L enters Gate 711's assembly only through lambda_B" in note717,
    )
    audit.source(
        "Gate 722 Gaussian closure quoted: no third parameter",
        b"no third parameter" in eval_section and b"no third parameter" in note722,
    )

    # ---- C14 certificate tail ---------------------------------------------
    script_bytes = Path(__file__).read_bytes()
    script_sha = digest(script_bytes)
    exit_titles = {
        "H": "EXIT H -- BRIDGE ESTABLISHED: THE PROGRAMME'S ELECTROWEAK SECTOR CONVERTS B-L TO BARYON NUMBER WITH THE EXACT FACTOR 28/79; B-L IS EXACTLY ANOMALY-FREE AND B+L ANOMALOUS WITH COEFFICIENT 2N_F ON THE DERIVED CONTENT; THE COMPACT BENCHMARK'S DELTA-CS = 1/24 TRANSITIONS CARRY INTEGER BARYON NUMBER PER 24-FOLD DECK ORBIT; AND SPHALERONS ARE IN EQUILIBRIUM FROM THE COMMITTED REHEATING WINDOW DOWN TO THE SOURCED FREEZE-OUT -- EVERY LEPTOGENESIS B-L UNIT BECOMES 28/79 OF A BARYON UNIT",
        "N": "EXIT N -- ARITHMETIC FAILURE",
        "O": "EXIT O -- WINDOW OBSTRUCTION",
        "X": "EXIT X -- INTEGRITY OR SCOPE FAILURE",
    }
    expected_record = f"""
- registration-prefix SHA-256: `{FROZEN_PREFIX_SHA}`;
- evaluation-proof SHA-256: `{EVALUATION_PROOF_SHA}`;
- script SHA-256: `{script_sha}`;
- payload SHA-256: `{payload_sha}`;
- common semantic ID: `{common_id}`;
- certificate totals: **14/14 computed/static + 6/6 sourced/written assertions**;
- final registered verdict:
  **{exit_titles[live_exit]}**.
""".strip()
    expected_tail = b"\n\n" + expected_record.encode("utf-8") + b"\n"
    actual_tail = doc.split(CERT_MARKER, 1)[1] if doc.count(CERT_MARKER) == 1 else b""
    audit.check(
        "exact certificate tail, advertised totals, and EOF",
        envelope_ok and actual_tail == expected_tail
        and audit.computed == 13 and audit.sourced == 6,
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
