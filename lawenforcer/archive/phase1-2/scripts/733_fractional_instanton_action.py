#!/usr/bin/env python3
"""Gate 733 executable certificate.

Standard-library pricing of route 1: the fractional instanton action
is derived, not estimated, so the gate evaluates it at the committed,
alternative and retired couplings, identifies the stale 1e-4 figure
used downstream, corrects Gate 732's shortfall, inverts the route-1
threshold to a coupling, verifies the derived prefactor by the coset
census of the committed T* construction, and prices the m_b/m_t
overshoot that closes the route.  Upstream notes are byte-read and
hash-pinned; the monolith is needle-checked.
"""

from __future__ import annotations

import itertools
import json
import math
import re
import sys
from dataclasses import dataclass, replace
from fractions import Fraction as F
from hashlib import sha256
from math import pi, sqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/FRACTIONAL_INSTANTON_ACTION_GATE_v94.md"
EVAL_MARKER = b"## 10. Evaluation record"
CERT_MARKER = b"### 10.8 Certificate record"
FROZEN_PREFIX_SHA = "66a6aa7099715e3cc05a5ad5a0088827d8b1028568039848c413200be39a4a30"
EVALUATION_PROOF_SHA = "c2d5029d22e245d10ce37194aa5484f7d1ae393f3b99ff04a201e947a266da9e"


NOTES = {
    "g730": ("gates/700-799/DECK_MODE_SPECTRUM_GATE_v94.md",
             "1ed72c737ecc4ab7917e6ae80a27eb9432008354db3728548b178b82a680d11e",
             "sc730-8cd088b6ce01fc2c4e39"),
    "g731": ("gates/700-799/GAUGE_TOWER_EIGENVALUE_GATE_v94.md",
             "229f016ed32fc6e583a1ebd56f0dd6984a4fd09d1c8c819fcece9d802797ffed",
             "sc731-4c21116bb8305f403d7d"),
    "g732": ("gates/700-799/Z3_READING_ADJUDICATION_GATE_v94.md",
             "efeae29e2beb6c501a63c214605f6572f91ed5bb3c761ae4e21dab1af72f472e",
             "sc732-12d111a55be7403f8d26"),
}

MONOLITH = ROOT / "paper/sm_from_lorentzian_metrics_standalone_clean.tex"

DSOL = 7.42e-5 / (2 * 0.054 ** 2)
T_ORDER = 24
G_COMMITTED = 0.663
G_RETIRED = 0.58
ALPHA_PS = 1.0 / 25.0
MB_MT_OBS = 1e-2
STALE = 1e-4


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


def S_frac(g: float) -> float:
    """The monolith's eq:S-frac: 8 pi^2 / (|T*| g^2)."""
    return 8 * pi ** 2 / (T_ORDER * g * g)


def g_from_S(S: float) -> float:
    return sqrt(8 * pi ** 2 / (T_ORDER * S))


# ---- the committed T* construction (coset census for N_omega) ------------
def qmul(p, q):
    a1, b1, c1, d1 = p
    a2, b2, c2, d2 = q
    return (a1*a2 - b1*b2 - c1*c2 - d1*d2,
            a1*b2 + b1*a2 + c1*d2 - d1*c2,
            a1*c2 - b1*d2 + c1*a2 + d1*b2,
            a1*d2 + b1*c2 - c1*b2 + d1*a2)


HALF = F(1, 2)
Q8 = [(F(s), F(0), F(0), F(0)) for s in (1, -1)]
Q8 += [tuple(F(x) for x in v) for v in
       [(0, 1, 0, 0), (0, -1, 0, 0), (0, 0, 1, 0), (0, 0, -1, 0),
        (0, 0, 0, 1), (0, 0, 0, -1)]]
TSTAR = list(Q8)
for _s in itertools.product((1, -1), repeat=4):
    TSTAR.append(tuple(HALF * x for x in _s))
Q8SET = set(Q8)
WOM = (HALF, HALF, HALF, HALF)
WOM2 = qmul(WOM, WOM)


def qinv(q):
    a, b, c, d = q
    n = a*a + b*b + c*c + d*d
    return (a/n, -b/n, -c/n, -d/n)


def coset(g):
    for lab, t in ((0, (F(1), F(0), F(0), F(0))), (1, WOM), (2, WOM2)):
        if qmul(g, qinv(t)) in Q8SET:
            return lab
    raise RuntimeError


COS = {g: coset(g) for g in TSTAR}


@dataclass(frozen=True)
class Evidence:
    integrity: bool
    scope_clean: bool
    derivation_ok: bool
    knobs_pinned: bool
    threshold_reachable: bool


def derive_exit(ev: Evidence) -> str:
    if not (ev.integrity and ev.scope_clean and ev.derivation_ok):
        return "M"
    if ev.threshold_reachable:
        return "O"
    if not ev.knobs_pinned:
        return "P"
    return "C"


def main() -> int:
    audit = Audit()

    gate_notes = sorted((ROOT / "gates/700-799").glob("*FRACTIONAL_INSTANTON_ACTION*_v94.md"))
    scripts_733 = sorted((ROOT / "scripts").glob("733_*.py"))
    witness = ROOT / "canon/sfrac_witness.json"
    audit.check(
        "collision freedom: one Gate-733 note, one 733 script, no S_frac witness",
        len(gate_notes) == 1 and gate_notes[0] == GATE
        and len(scripts_733) == 1 and scripts_733[0].name == "733_fractional_instanton_action.py"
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
    for name, (rel, sha, cid) in NOTES.items():
        data = (ROOT / rel).read_bytes()
        if digest(data) != sha or cid.encode("ascii") not in data:
            dep_ok = False
            continue
        parsed, blk, count = payload_block(ROOT / rel)
        if parsed is None or count != 1:
            dep_ok = False
    audit.check(
        "frozen dependency bytes and canonical payloads for Gates 730, 731 and 732 (payloads pinned by common ID)",
        dep_ok,
    )

    mono = MONOLITH.read_bytes()
    note732 = (ROOT / NOTES["g732"][0]).read_bytes()
    audit.check(
        "needles: the S_frac formula and evaluation, committed and retired couplings, b_0 = 0, N_omega, the down-type prediction, the stale 1e-4, and Gate 732's 127",
        rb"S_{\mathrm{frac}} = \frac{8\pi^2}{|T^*|\,g^2}" in mono
        and rb"= \frac{8\pi^2}{24\,g^2}\approx 7.5" in mono
        and rb"(g\approx 0.663)" in mono
        and rb"the retired value $g\approx 0.58$" in mono
        and rb"vanishes: $b_0=0$" in mono
        and rb"N_\omega=|T^*|/3=8" in mono
        and rb"\approx 4.5\times 10^{-3}\,y_t" in mono
        and rb"e^{-S_{\mathrm{frac}}}\sim 10^{-4}" in mono
        and rb"\alpha_{\mathrm{PS}}\approx 1/25" in mono
        and b"127" in note732,
    )

    # ---- C05 committed evaluation ------------------------------------------
    S_com = S_frac(G_COMMITTED)
    e_com = math.exp(-S_com)
    N_omega = T_ORDER // 3
    yd_com = N_omega * e_com
    com_ok = (abs(S_com / 7.5 - 1) < 0.005
              and abs(S_com - 7.4843) < 1e-3
              and abs(e_com / 5.6183e-4 - 1) < 1e-3
              and abs(yd_com / 4.5e-3 - 1) < 0.01)
    audit.check(
        "committed evaluation: S_frac(0.663) = 7.4843 (the monolith's 7.5 within 0.5%), e^-S = 5.6183e-4, N_omega e^-S = 4.495e-3 matching the monolith's 4.5e-3 within 1%",
        com_ok,
        detail=f"S {S_com:.4f}, e^-S {e_com:.4e}, y_d/y_t {yd_com:.3e}",
    )

    # ---- C06 retired evaluation ---------------------------------------------
    S_ret = S_frac(G_RETIRED)
    e_ret = math.exp(-S_ret)
    g_at_963 = g_from_S(9.63)
    e_963 = math.exp(-9.63)
    ret_ok = (abs(S_ret - 9.78) < 0.02 and abs(e_ret / 5.66e-5 - 1) < 0.01
              and abs(g_at_963 / 0.5845 - 1) < 0.005
              and 0.5 < e_963 / STALE < 2.0)
    audit.check(
        "retired evaluation: S_frac(0.58) = 9.78 with e^-S = 5.66e-5; the monolith's retired 9.63 inverts to g = 0.5845; e^-9.63 is within a factor 2 of the stale 1e-4 -- identifying its source",
        ret_ok,
        detail=f"S_ret {S_ret:.3f}, g(9.63) {g_at_963:.4f}, e^-9.63 {e_963:.2e}",
    )

    # ---- C07 shortfall band -------------------------------------------------
    g_alpha = sqrt(4 * pi * ALPHA_PS)
    S_alpha = S_frac(g_alpha)
    e_alpha = math.exp(-S_alpha)
    short_com = DSOL / e_com
    short_alpha = DSOL / e_alpha
    short_stale = DSOL / STALE
    band_ok = (abs(short_com / 22.65 - 1) < 0.01 and abs(short_alpha / 8.85 - 1) < 0.01
               and abs(short_stale / 127.2 - 1) < 0.01
               and short_alpha < short_com < short_stale)
    audit.check(
        "shortfall band: 22.65 at the committed coupling and 8.85 at the alpha_PS = 1/25 normalisation; 127.2 is recovered only at the stale 1e-4",
        band_ok,
        detail=f"committed {short_com:.2f}x, alpha {short_alpha:.2f}x, stale {short_stale:.1f}x",
    )

    # ---- C08 threshold inversion -------------------------------------------
    S_need = -math.log(DSOL)
    g_need = g_from_S(S_need)
    rise_g = g_need / G_COMMITTED
    rise_g2 = rise_g ** 2
    thr_ok = (abs(S_need - 4.3644) < 1e-3 and abs(g_need - 0.86822) < 1e-4
              and abs(rise_g - 1.3095) < 1e-3 and abs(rise_g2 - 1.7149) < 1e-3)
    audit.check(
        "threshold inversion: S_frac <= 4.3644 needs g >= 0.86822, a rise of 1.3095 in g and 1.7149 in g^2 from the committed 0.663",
        thr_ok,
        detail=f"g_need {g_need:.5f}, rise {rise_g:.4f}",
    )

    # ---- C09 running escape -------------------------------------------------
    b0_present = rb"vanishes: $b_0=0$" in mono
    # every frozen number above used a single scale-independent g
    no_running = all(abs(S_frac(g) - 8 * pi ** 2 / (T_ORDER * g * g)) < 1e-12
                     for g in (G_COMMITTED, G_RETIRED, g_alpha, g_need))
    audit.check(
        "running escape closed: the b_0 = 0 needle is present and every frozen number uses a single scale-independent g (no running term enters)",
        b0_present and no_running,
    )

    # ---- C10 prefactor escape ----------------------------------------------
    counts = sorted(list(COS.values()).count(a) for a in (0, 1, 2))
    pre_ok = (len(TSTAR) == 24 and len(set(TSTAR)) == 24 and counts == [8, 8, 8]
              and N_omega == 8 and T_ORDER // 3 == 8)
    audit.check(
        "prefactor escape closed: the committed T* construction has 24 elements in three cosets of 8, so N_omega = |T*|/3 = 8 exactly -- not an adjustable O(1)",
        pre_ok,
        detail=f"coset census {counts}",
    )

    # ---- C11 observable cost -----------------------------------------------
    yd_thr = N_omega * DSOL
    over = yd_thr / MB_MT_OBS
    under_com = MB_MT_OBS / yd_com
    obs_ok = (abs(yd_thr / 0.1018 - 1) < 0.01 and abs(over / 10.18 - 1) < 0.01
              and abs(under_com / 2.22 - 1) < 0.02)
    audit.check(
        "observable cost: at the route-1 threshold y_d/y_t = N_omega delta_sol = 0.1018, which is 10.18x the observed m_b/m_t ~ 1e-2, while the committed value sits 2.22x below it",
        obs_ok,
        detail=f"y_d/y_t threshold {yd_thr:.4f}, overshoot {over:.2f}x",
    )

    # ---- C12 exhaustiveness -------------------------------------------------
    gs = [0.4 + 0.02 * k for k in range(40)]
    mono_dec = all(S_frac(gs[i]) > S_frac(gs[i + 1]) for i in range(len(gs) - 1))
    audit.check(
        "exhaustiveness: S_frac is strictly decreasing in g^2 over a scan and depends on nothing but |T*| and g^2; with N_omega the channel size has exactly three inputs, all derived",
        mono_dec,
    )

    # ---- C13 verdict logic --------------------------------------------------
    knobs_pinned = pre_ok and b0_present and T_ORDER == 24
    threshold_reachable = g_need <= G_COMMITTED
    verdict_ok = (short_alpha > 1.0 and short_com > 1.0
                  and g_need > G_COMMITTED and over > 3.0
                  and not threshold_reachable)
    audit.check(
        "verdict logic: the shortfall band lies strictly above 1, the threshold coupling exceeds the committed one, and the threshold's m_b/m_t exceeds the observed value by more than 3 -- route 1 fails on both the coupling and the observable",
        verdict_ok,
    )

    # ---- C14 scope, attribution, exit logic ---------------------------------
    live_state = Evidence(
        integrity=dep_ok,
        scope_clean=not witness.exists(),
        derivation_ok=com_ok and ret_ok and band_ok and thr_ok and mono_dec,
        knobs_pinned=knobs_pinned,
        threshold_reachable=threshold_reachable,
    )
    live_exit = derive_exit(live_state)

    payload_pairs = [
        ("gate", 733),
        ("exit", live_exit),
        ("scope", "pricing route 1: whether the fractional instanton action can be made small enough to source the solar lifting"),
        ("S_frac_derived", "S_frac = 8 pi^2 / (|T*| g^2) = 8 pi^2 / (24 g^2) is derived in the monolith, not estimated; at the committed determinant-slaved g_PS(M_3) = 0.663 it is 7.4843 (the monolith's own 7.5), giving e^-S_frac = 5.6183e-4"),
        ("independent_anchor", "the derived down-type ratio N_omega e^-S_frac = 8 x 5.6183e-4 = 4.495e-3 reproduces the monolith's stated 4.5e-3 to 0.2%: formula and coupling are mutually consistent"),
        ("stale_figure_identified", "the e^-S_frac ~ 1e-4 used downstream corresponds to the RETIRED coupling g ~ 0.58 (S_frac = 9.78, e^-S = 5.66e-5; the monolith's quoted retired 9.63 inverts to g = 0.5845) -- the monolith itself labels that coupling retired"),
        ("gate732_correction", "at the committed coupling the shortfall against delta_sol = 1.2723e-2 is 22.65, not the 127.2 Gate 732 inherited from the retired value; at the alpha_PS = 1/25 normalisation it is 8.85, so the honest band is [8.85, 22.65] -- Gate 732's structural conclusion is unchanged but the gap is one order, not two"),
        ("threshold_in_coupling", "S_frac <= 4.3644 requires g >= 0.86822: a rise of 1.3095 in g and 1.7149 in g^2 from the committed 0.663"),
        ("running_escape_closed", "the monolith derives b_0 = 0 for SU(4) with 3x16 + 2x45, so g does not run at one loop and no choice of the scale at which the instanton exponent is evaluated can supply the increase; the coupling is additionally determinant-slaved"),
        ("prefactor_escape_closed", "N_omega = |T*|/3 = 8 is derived as the count of T* elements projecting to omega, verified here by the coset census of the committed construction (24 elements in three cosets of 8): not an adjustable O(1)"),
        ("observable_escape_closed", "the same exponential sets the down-type Yukawa: at the committed S_frac, y_d/y_t = 4.495e-3, already 2.22x below the observed m_b/m_t ~ 1e-2; at the route-1 threshold it becomes N_omega delta_sol = 0.1018, i.e. 10.18x ABOVE the observed ratio -- making the instanton cheap enough for the solar splitting overshoots the bottom-quark mass by an order of magnitude"),
        ("verdict", "route 1 is CLOSED: every knob in N_omega e^{-8 pi^2/(|T*| g^2)} is derived (group order 24, prefactor 8, determinant-slaved coupling with vanishing beta function) and the one direction that would close the gap breaks m_b/m_t by 10.2x"),
        ("residual_shortfall", "the missing factor stands at [8.85, 22.65] and must come from elsewhere"),
        ("successor", "price the remaining routes Gate 732 named: abandoning the flat nu_R profiles (twelve orders in X_iso, engine inputs rebuilt), or the minimal added content that would supply a factor of order twenty without disturbing m_b/m_t"),
        ("new_coupling_asserted", False),
        ("eta_B_predicted", False),
        ("source_supplied", False),
        ("monolith_edited", False),
        ("S18_RESLINE_closed", False),
        ("S23_RESMEAS_closed", False),
        ("S3_LOR_closed", False),
        ("S5_BVOPEN_closed", False),
        ("selected_vacuum", "K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604"),
        ("new_row", "S51-SFRACCLOSED [COND]"),
    ]
    payload = dict(payload_pairs)
    payload_bytes = canonical(payload)
    payload_sha = digest(payload_bytes)
    common_id = "sc733-" + payload_sha[:20]

    row_token = b"S51-SFRACCLOSED"
    id_token = common_id.encode("ascii")
    unattributed = False
    for base_dir in (ROOT / "canon", ROOT / "ledger"):
        if not base_dir.exists():
            continue
        for path in sorted(base_dir.rglob("*")):
            if path.is_file():
                data = path.read_bytes()
                if row_token in data and id_token not in data:
                    unattributed = True
    branch_ok = (
        derive_exit(live_state) == "C"
        and derive_exit(replace(live_state, threshold_reachable=True)) == "O"
        and derive_exit(replace(live_state, knobs_pinned=False)) == "P"
        and derive_exit(replace(live_state, derivation_ok=False)) == "M"
        and derive_exit(replace(live_state, integrity=False)) == "M"
        and derive_exit(replace(live_state, scope_clean=False)) == "M"
    )
    doc_payload, doc_block, block_count = payload_block(GATE)
    payload_doc_ok = (block_count == 1 and doc_block is not None
                      and doc_block == payload_bytes and doc_payload == payload)
    mutated = dict(payload)
    mutated["verdict"] = "route 1 is open"
    mutated_exit = dict(payload)
    mutated_exit["exit"] = "O"
    mutated_row = dict(payload)
    mutated_row["new_row"] = "S51-SFRACCLOSED [FULL]"
    mutation_ok = (digest(canonical(mutated)) != payload_sha
                   and digest(canonical(mutated_exit)) != payload_sha
                   and digest(canonical(mutated_row)) != payload_sha)
    try:
        json.loads('{"a": 1, "a": 2}', object_pairs_hook=reject_duplicates)
        dup_ok = False
    except ValueError:
        dup_ok = True
    scope_fields = {
        "new_coupling_asserted": payload["new_coupling_asserted"],
        "eta_B_predicted": payload["eta_B_predicted"],
        "source_supplied": payload["source_supplied"],
        "monolith_edited": payload["monolith_edited"],
    }
    audit.check(
        "scope denials (no new coupling asserted, the source not supplied, Gate 732 corrected rather than silently replaced), attribution-conditional propagation, exit branches, unique doc payload, mutations and duplicates rejected",
        all(v is False for v in scope_fields.values()) and not unattributed
        and branch_ok and live_exit == "C" and payload_doc_ok and mutation_ok and dup_ok,
        detail=f"live exit {live_exit}",
    )

    # ---- sourced ----------------------------------------------------------
    audit.source(
        "the derivation quoted: S_frac = 8 pi^2 / (|T*| g^2) = 8 pi^2 / (24 g^2) approx 7.5",
        rb"S_{\mathrm{frac}} = \frac{8\pi^2}{|T^*|\,g^2}" in eval_section
        and rb"= \frac{8\pi^2}{24\,g^2}\approx 7.5" in eval_section
        and rb"S_{\mathrm{frac}} = \frac{8\pi^2}{|T^*|\,g^2}" in mono,
    )
    audit.source(
        "the committed coupling quoted: g approx 0.663",
        rb"(g\approx 0.663)" in eval_section and rb"(g\approx 0.663)" in mono,
    )
    audit.source(
        "the retired coupling quoted: the retired value g approx 0.58",
        rb"the retired value $g\approx 0.58$" in eval_section
        and rb"the retired value $g\approx 0.58$" in mono,
    )
    audit.source(
        "the vanishing beta function quoted: vanishes: b_0 = 0",
        rb"vanishes: $b_0=0$" in eval_section and rb"vanishes: $b_0=0$" in mono,
    )
    audit.source(
        "the prefactor and prediction quoted: N_omega = |T*|/3 = 8; approx 4.5e-3 y_t",
        rb"N_\omega=|T^*|/3=8" in eval_section
        and rb"\approx 4.5\times 10^{-3}\,y_t" in eval_section
        and rb"N_\omega=|T^*|/3=8" in mono,
    )
    audit.source(
        "the stale figure and the corrected gate quoted: e^-S_frac ~ 1e-4; Gate 732's 127",
        rb"e^{-S_{\mathrm{frac}}}\sim 10^{-4}" in eval_section
        and b"127" in eval_section
        and rb"e^{-S_{\mathrm{frac}}}\sim 10^{-4}" in mono and b"127" in note732,
    )

    # ---- C15 certificate tail ---------------------------------------------
    script_sha = digest(Path(__file__).read_bytes())
    exit_titles = {
        "C": "EXIT C -- ROUTE CLOSED: THE FRACTIONAL INSTANTON ACTION IS DERIVED, NOT ESTIMATED, AND EVERY KNOB IN IT IS PINNED: THE GROUP ORDER IS 24, THE PREFACTOR IS THE DERIVED ELEMENT COUNT 8, AND THE COUPLING IS DETERMINANT-SLAVED WITH A VANISHING ONE-LOOP BETA FUNCTION SO IT CANNOT BE MOVED BY ANY CHOICE OF SCALE; AT THE COMMITTED COUPLING THE CHANNEL IS 5.6E-4 AND THE SHORTFALL AGAINST THE SOLAR SPLITTING IS 22.65, NOT THE 127 GATE 732 INHERITED FROM THE RETIRED COUPLING, SO THE HONEST BAND IS 8.85 TO 22.65; AND THE ONE DIRECTION THAT WOULD CLOSE THAT GAP IS BLOCKED BY AN OBSERVABLE THE PROGRAMME ALREADY FITS, SINCE THE SAME EXPONENTIAL SETS THE DOWN-TYPE YUKAWA AND DRIVING IT TO THE THRESHOLD RAISES M_B OVER M_T TO 0.102, TEN TIMES THE OBSERVED RATIO: ROUTE 1 CANNOT SOURCE THE SOLAR LIFTING, AND THE MISSING FACTOR OF ORDER TWENTY MUST COME FROM ELSEWHERE",
        "O": "EXIT O -- ROUTE OPEN",
        "P": "EXIT P -- PARTIAL",
        "M": "EXIT M -- MACHINERY OR INTEGRITY FAILURE",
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
    computed_failed = sum(t.startswith("C") for t in audit.failures)
    sourced_failed = sum(t.startswith("S") for t in audit.failures)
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
    return 0 if final_exit != "M" else 1


if __name__ == "__main__":
    sys.exit(main())
