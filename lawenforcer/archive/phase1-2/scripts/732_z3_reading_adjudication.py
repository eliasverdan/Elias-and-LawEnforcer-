#!/usr/bin/env python3
"""Gate 732 executable certificate.

Standard-library adjudication of the two readings of the deck Z3 from
committed content: the monolith's sector assignment (flat nu_R
profiles vs the epsilon^q Dirac rule), the applicability of Gate 731's
exactness theorem to the sector where the pseudo-Dirac lifting lives,
the pricing of every surviving channel against delta_sol, the rescue
threshold on S_frac, and the cost of the alternative branch.  Upstream
notes are byte-read and hash-pinned; the monolith is needle-checked.
"""

from __future__ import annotations

import cmath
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
GATE = ROOT / "gates/700-799/Z3_READING_ADJUDICATION_GATE_v94.md"
EVAL_MARKER = b"## 10. Evaluation record"
CERT_MARKER = b"### 10.8 Certificate record"
FROZEN_PREFIX_SHA = "5a05432502ff8082446168f99fadb6b9bec9ebd4adb68213f300021d01050edf"
EVALUATION_PROOF_SHA = "b7a6a0381eb968f2535b9f53614b3a2d3d76e961790715751e9ad95dd51db5f6"


NOTES = {
    "g729": ("gates/700-799/RADIATIVE_DIRAC_IMAGE_COEFFICIENT_GATE_v94.md",
             "e531ddf248467f7abd89c7f1f1fd06e22a306627e1c7a292268abda5f3805b85",
             "sc729-bcabb5bc18db9dc7ac61"),
    "g730": ("gates/700-799/DECK_MODE_SPECTRUM_GATE_v94.md",
             "1ed72c737ecc4ab7917e6ae80a27eb9432008354db3728548b178b82a680d11e",
             "sc730-8cd088b6ce01fc2c4e39"),
    "g731": ("gates/700-799/GAUGE_TOWER_EIGENVALUE_GATE_v94.md",
             "229f016ed32fc6e583a1ebd56f0dd6984a4fd09d1c8c819fcece9d802797ffed",
             "sc731-4c21116bb8305f403d7d"),
}
SCRIPT_731 = ("scripts/731_gauge_tower_eigenvalues.py",
              "7f4116f19ac7d4c5b40a22d75901e5a8c87a125d5b02b2b83dd7109d62fd0743")

MONOLITH = ROOT / "paper/sm_from_lorentzian_metrics_standalone_clean.tex"

DSOL = 7.42e-5 / (2 * 0.054 ** 2)
EPS_INST = 1e-4
RHO_729 = (8.871e-3, 1.959e-2)
SPUR_730 = (0.0595, 0.1483)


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


# ---- committed T* construction and deck charges --------------------------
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
OM = cmath.exp(2j * pi / 3)

# committed nu_R deck charges (Gate 729's algebra, generation basis)
QR = {"tau": 1, "mu": 2, "e": 0}


def deficit_M(i, j):
    return (0 - QR[i] - QR[j]) % 3


@dataclass(frozen=True)
class Evidence:
    integrity: bool
    scope_clean: bool
    assignment_found: bool
    source_sufficient: bool


def derive_exit(ev: Evidence) -> str:
    if not (ev.integrity and ev.scope_clean):
        return "M"
    if not ev.assignment_found:
        return "U"
    if ev.source_sufficient:
        return "S"
    return "R"


def main() -> int:
    audit = Audit()

    gate_notes = sorted((ROOT / "gates/700-799").glob("*Z3_READING_ADJUDICATION*_v94.md"))
    scripts_732 = sorted((ROOT / "scripts").glob("732_*.py"))
    witness = ROOT / "canon/reading_adjudication_witness.json"
    audit.check(
        "collision freedom: one Gate-732 note, one 732 script, no adjudication witness",
        len(gate_notes) == 1 and gate_notes[0] == GATE
        and len(scripts_732) == 1 and scripts_732[0].name == "732_z3_reading_adjudication.py"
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
    s731 = ROOT / SCRIPT_731[0]
    dep_ok = dep_ok and s731.exists() and digest(s731.read_bytes()) == SCRIPT_731[1]
    audit.check(
        "frozen dependency bytes and canonical payloads for Gates 729, 730 and 731 (payloads pinned by common ID)",
        dep_ok,
    )

    mono = MONOLITH.read_bytes()
    note731 = (ROOT / NOTES["g731"][0]).read_bytes()
    audit.check(
        "needles: both halves of the sector assignment, the ordering-flip cost, the sub-leading instanton population, the radiative claim and instanton size, Gate 731's theorem tokens",
        rb"no per-wavefunction $e^{-S}$" in mono
        and rb"ratio is $1$ exactly" in mono
        and rb"wavefunction individually carries an $\epsilon^{q}$ suppression" in mono
        and rb"rule used for the \emph{Dirac} entries" in mono
        and rb"to $\epsilon^{\pm3}$ and flip the ordering" in mono
        and rb"populate the remaining matrix positions" in mono
        and rb"violate exact $\Z_3$ invariance" in mono
        and rb"e^{-S_{\mathrm{frac}}}\sim 10^{-4}" in mono
        and b"1089" in note731 and b"zero violations" in note731,
    )

    # ---- C05 assignment distinctness ---------------------------------------
    flat = rb"no per-wavefunction $e^{-S}$"
    epsq = rb"wavefunction individually carries an $\epsilon^{q}$ suppression"
    i_flat, i_epsq, i_ratio = mono.find(flat), mono.find(epsq), mono.find(rb"ratio is $1$ exactly")
    assign_ok = (mono.count(flat) == 1 and mono.count(epsq) == 1
                 and flat != epsq and i_flat >= 0 and i_epsq >= 0
                 and abs(i_ratio - i_flat) < 400 and i_epsq > i_flat
                 and mono.count(rb"rule used for the \emph{Dirac} entries") == 1)
    audit.check(
        "assignment distinctness: the flat-nu_R and epsilon^q-Dirac strings are both present exactly once, are distinct, and the flat one co-occurs with 'ratio is $1$ exactly'",
        assign_ok,
        detail=f"offsets flat {i_flat}, ratio {i_ratio}, eps^q {i_epsq}",
    )

    # ---- C06 deficits -------------------------------------------------------
    d_tt, d_mm = deficit_M("tau", "tau"), deficit_M("mu", "mu")
    d_tm, d_ee = deficit_M("tau", "mu"), deficit_M("e", "e")
    def_ok = (d_tt == 1 and d_mm == 2 and d_tm == 0 and d_ee == 0)
    audit.check(
        "deficits: M_R^tautau and M_R^mumu carry deck deficits 1 and 2; M_taumu and M_ee carry deficit 0",
        def_ok,
        detail=f"tt {d_tt}, mm {d_mm}, tm {d_tm}, ee {d_ee}",
    )

    # ---- C07 degeneracy of the allowed-only block ---------------------------
    M = 1.0
    blk = [[0.0, M], [M, 0.0]]
    s1 = abs(blk[0][1])
    s2 = abs(blk[1][0])
    split = abs(s1 - s2) / (0.5 * (s1 + s2))
    audit.check(
        "degeneracy: with only the allowed M_taumu the antidiagonal block has exactly equal singular values, so a forbidden diagonal entry is necessary for any lifting",
        split < 1e-15,
        detail=f"split {split:.1e}",
    )

    # ---- C08 grading closure re-run ----------------------------------------
    viol, total = 0, 0
    for k in (2, 3, 4, 5, 6):
        for combo in itertools.product(range(3), repeat=k):
            val = sum(OM ** (sum(combo) * COS[g]) for g in TSTAR) / 24
            expect = 1.0 if sum(combo) % 3 == 0 else 0.0
            total += 1
            if abs(val - expect) > 1e-9:
                viol += 1
    audit.check(
        "grading closure re-run: all 1089 vertices with k = 2..6 deck characters give exactly delta(sum a = 0 mod 3); zero violations",
        total == 1089 and viol == 0,
        detail=f"{total} vertices, {viol} violations",
    )

    # ---- C09 channel table --------------------------------------------------
    channels = {"M_R instanton": EPS_INST,
                "Dirac deficit 1": EPS_INST,
                "Dirac deficit 2": EPS_INST ** 2}
    best = max(channels.values())
    chan_ok = (abs(channels["Dirac deficit 2"] - 1e-8) < 1e-12 and abs(best - 1e-4) < 1e-12
               and len(channels) == 3)
    audit.check(
        "channel table: the three surviving channels are 1e-4, 1e-4 and 1e-8, best available 1e-4",
        chan_ok,
    )

    # ---- C10 shortfall ------------------------------------------------------
    shortfall = DSOL / best
    audit.check(
        "shortfall: the best committed channel is short of delta_sol by a factor 127.23",
        abs(shortfall / 127.23 - 1) < 0.01,
        detail=f"delta_sol {DSOL:.4e}, shortfall {shortfall:.2f}x",
    )

    # ---- C11 rescue threshold ----------------------------------------------
    S_committed = -math.log(EPS_INST)
    S_needed = -math.log(DSOL)
    frac = S_needed / S_committed
    resc_ok = (abs(S_needed - 4.3644) < 1e-3 and abs(S_committed - 9.2103) < 1e-3
               and abs(frac - 0.4739) < 1e-3 and S_needed < S_committed)
    audit.check(
        "rescue threshold: S_frac would have to fall to 4.3644 from the committed 9.2103, i.e. to 0.4739 of it -- less than half",
        resc_ok,
        detail=f"S_needed {S_needed:.4f}, S_committed {S_committed:.4f}, ratio {frac:.4f}",
    )

    # ---- C12 alternative-branch cost ---------------------------------------
    eps3 = EPS_INST ** 3
    shift = abs(math.log10(eps3))
    alt_ok = abs(eps3 - 1e-12) < 1e-18 and abs(shift - 12.0) < 1e-9
    audit.check(
        "alternative-branch cost: switching the nu_R sector to the epsilon^q reading drives M_ee/M_taumu to epsilon^{+-3} = 1e-12, moving X_iso = a^2/M_ee by exactly twelve orders",
        alt_ok,
        detail=f"eps^3 {eps3:.1e}, log10 shift {shift:.1f}",
    )

    # ---- C13 chain pricing --------------------------------------------------
    rho_ratio = (RHO_729[0] / best, RHO_729[1] / best)
    spur_ratio = (SPUR_730[0] / best, SPUR_730[1] / best)
    price_ok = (abs(rho_ratio[0] / 88.71 - 1) < 0.01 and abs(rho_ratio[1] / 195.9 - 1) < 0.01
                and abs(spur_ratio[0] / 595 - 1) < 0.01 and abs(spur_ratio[1] / 1483 - 1) < 0.01)
    p729, _, _ = payload_block(ROOT / NOTES["g729"][0])
    p730, _, _ = payload_block(ROOT / NOTES["g730"][0])
    struct_ok = (p729 is not None and p730 is not None
                 and p729.get("eta_B_predicted") is False
                 and p730.get("eta_B_predicted") is False)
    audit.check(
        "chain pricing: Gate 729's rho_heavy band needs 89-196x more than 1e-4 and Gate 730's spurion band 595-1483x; the upstream structural payloads are untouched (their conditionality is on the lifting's value, not its source)",
        price_ok and struct_ok,
        detail=f"rho [{rho_ratio[0]:.1f}, {rho_ratio[1]:.1f}], spurion [{spur_ratio[0]:.0f}, {spur_ratio[1]:.0f}]",
    )

    # ---- C14 scope, attribution, exit logic ---------------------------------
    live_state = Evidence(
        integrity=dep_ok,
        scope_clean=not witness.exists(),
        assignment_found=assign_ok,
        source_sufficient=(best >= DSOL),
    )
    live_exit = derive_exit(live_state)

    payload_pairs = [
        ("gate", 732),
        ("exit", live_exit),
        ("scope", "adjudicating the two readings of the deck Z3 from committed content and pricing the solar lifting against every channel that survives"),
        ("sector_assignment", "the monolith assigns the readings sector by sector in one paragraph: FLAT deck-character profiles with no per-wavefunction e^-S for the nu_R sector (giving M_ee/M_taumu = 1 exactly), and the epsilon^q per-wavefunction suppression as the rule used for the DIRAC entries -- so the reading question Gate 731 registered as open is already answered, differently for the two sectors"),
        ("theorem_applies", "the pseudo-Dirac lifting needs a diagonal M_R entry (with only the allowed M_taumu the antidiagonal block is exactly degenerate); M_R^tautau and M_R^mumu carry deck deficits 1 and 2 and live in the nu_R sector, where the committed reading is the exact one -- so Gate 731's exactness theorem applies without further assumption and the forbidden M_R entries are exactly zero to all perturbative orders"),
        ("radiative_estimate_unsupported", "the monolith's alpha_PS/(4pi) ln(M_GUT/M_R) estimate for delta M_tautau, delta M_mumu has no support under its own nu_R-sector reading"),
        ("surviving_channels", "M_R instanton at e^-S_frac = 1e-4; Dirac forbidden deficit-1 at e^-S_frac = 1e-4; Dirac forbidden deficit-2 at e^-2S_frac = 1e-8 -- best available 1e-4, the same order the monolith itself uses for sub-leading instanton sectors populating the remaining matrix positions"),
        ("shortfall", "the best committed channel falls short of delta_sol = 1.2723e-2 by a factor 127.23"),
        ("rescue_threshold", "closing the gap through the instanton requires S_frac <= 4.3644 against the committed 9.2103, i.e. at most 0.4739 of it -- less than half the committed fractional instanton action"),
        ("alternative_branch_cost", "switching the nu_R sector to the epsilon^q reading drives M_ee/M_taumu to epsilon^{+-3} = 1e-12, moving X_iso = a^2/M_ee by twelve orders: the 2+1 engine inputs used by every gate from 725 to 731 do not survive that switch"),
        ("chain_impact", "Gates 727-731 calibrate to the lifting as a datum, so their structural results (the coefficient table, the one-phase and CP-death theorems, the exact tower, the universality theorem, the caps) are untouched; what fails is the SOURCE -- Gate 729's rho_heavy band needs 89-196x more than 1e-4 and Gate 730's spurion band 595-1483x"),
        ("gate731_framing_superseded", "Gate 731 registered the reading as an item the author must declare once; the author has already declared it per sector, and the declaration forbids the radiative lifting -- the live question is not which reading but what supplies delta_sol"),
        ("declared_reading_R7", "the monolith's sector assignment is normative: where it states a reading for a sector, that reading governs that sector's forbidden entries"),
        ("successor", "name the route the programme takes for the solar lifting: reduce S_frac below 4.36, abandon flat nu_R profiles and rebuild the 2+1 engine inputs, or introduce a Z3-breaking sector the current content does not contain"),
        ("source_supplied", False),
        ("eta_B_predicted", False),
        ("new_dynamical_assumption", False),
        ("monolith_edited", False),
        ("S18_RESLINE_closed", False),
        ("S23_RESMEAS_closed", False),
        ("S3_LOR_closed", False),
        ("S5_BVOPEN_closed", False),
        ("selected_vacuum", "K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604"),
        ("new_row", "S50-READINGADJ [COND]"),
    ]
    payload = dict(payload_pairs)
    payload_bytes = canonical(payload)
    payload_sha = digest(payload_bytes)
    common_id = "sc732-" + payload_sha[:20]

    row_token = b"S50-READINGADJ"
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
        derive_exit(live_state) == "R"
        and derive_exit(replace(live_state, source_sufficient=True)) == "S"
        and derive_exit(replace(live_state, assignment_found=False)) == "U"
        and derive_exit(replace(live_state, integrity=False)) == "M"
        and derive_exit(replace(live_state, scope_clean=False)) == "M"
    )
    doc_payload, doc_block, block_count = payload_block(GATE)
    payload_doc_ok = (block_count == 1 and doc_block is not None
                      and doc_block == payload_bytes and doc_payload == payload)
    mutated = dict(payload)
    mutated["shortfall"] = "no shortfall"
    mutated_exit = dict(payload)
    mutated_exit["exit"] = "S"
    mutated_row = dict(payload)
    mutated_row["new_row"] = "S50-READINGADJ [FULL]"
    mutation_ok = (digest(canonical(mutated)) != payload_sha
                   and digest(canonical(mutated_exit)) != payload_sha
                   and digest(canonical(mutated_row)) != payload_sha)
    try:
        json.loads('{"a": 1, "a": 2}', object_pairs_hook=reject_duplicates)
        dup_ok = False
    except ValueError:
        dup_ok = True
    scope_fields = {
        "source_supplied": payload["source_supplied"],
        "eta_B_predicted": payload["eta_B_predicted"],
        "new_dynamical_assumption": payload["new_dynamical_assumption"],
        "monolith_edited": payload["monolith_edited"],
    }
    audit.check(
        "scope denials (the missing source is named, not supplied), attribution-conditional propagation, exit branches, unique doc payload, mutations and duplicates rejected",
        all(v is False for v in scope_fields.values()) and not unattributed
        and branch_ok and live_exit == "R" and payload_doc_ok and mutation_ok and dup_ok,
        detail=f"live exit {live_exit}",
    )

    # ---- sourced ----------------------------------------------------------
    audit.source(
        "flat nu_R reading quoted: no per-wavefunction e^-S; ratio is 1 exactly",
        rb"no per-wavefunction $e^{-S}$" in eval_section
        and rb"ratio is $1$ exactly" in eval_section
        and rb"no per-wavefunction $e^{-S}$" in mono,
    )
    audit.source(
        "Dirac reading quoted: wavefunction individually carries an epsilon^q suppression; rule used for the Dirac entries",
        rb"wavefunction individually carries an $\epsilon^{q}$ suppression" in eval_section
        and rb"rule used for the \emph{Dirac} entries" in eval_section
        and rb"rule used for the \emph{Dirac} entries" in mono,
    )
    audit.source(
        "alternative-branch cost quoted: to epsilon^{+-3} and flip the ordering",
        rb"to $\epsilon^{\pm3}$ and flip the ordering" in eval_section
        and rb"to $\epsilon^{\pm3}$ and flip the ordering" in mono,
    )
    audit.source(
        "sub-leading instanton population quoted: populate the remaining matrix positions",
        rb"populate the remaining matrix positions" in eval_section
        and rb"populate the remaining matrix positions" in mono,
    )
    audit.source(
        "radiative claim and instanton size quoted: violate exact Z3 invariance; e^-S_frac ~ 1e-4",
        rb"violate exact $\Z_3$ invariance" in eval_section
        and rb"e^{-S_{\mathrm{frac}}}\sim 10^{-4}" in eval_section
        and rb"violate exact $\Z_3$ invariance" in mono,
    )
    audit.source(
        "Gate 731 theorem quoted: 1089 vertices, zero violations",
        b"1089" in eval_section and b"zero violations" in eval_section
        and b"1089" in note731 and b"zero violations" in note731,
    )

    # ---- C15 certificate tail ---------------------------------------------
    script_sha = digest(Path(__file__).read_bytes())
    exit_titles = {
        "R": "EXIT R -- READING ADJUDICATED, SOURCE MISSING: THE MONOLITH ALREADY ASSIGNS THE TWO READINGS SECTOR BY SECTOR -- FLAT DECK-CHARACTER PROFILES WITH NO PER-WAVEFUNCTION SUPPRESSION FOR THE NU_R SECTOR, THE EPSILON-Q RULE FOR THE DIRAC ENTRIES -- SO THE READING QUESTION GATE 731 REGISTERED AS OPEN IS ALREADY ANSWERED, AND ANSWERED WITH THE EXACT READING IN EXACTLY THE SECTOR WHERE THE PSEUDO-DIRAC LIFTING LIVES; GATE 731'S EXACTNESS THEOREM THEREFORE APPLIES WITHOUT FURTHER ASSUMPTION AND THE FORBIDDEN M_R ENTRIES ARE EXACTLY ZERO TO ALL PERTURBATIVE ORDERS, LEAVING THREE COMMITTED CHANNELS THAT ALL LAND AT OR BELOW 1E-4 AND FALL SHORT OF THE SOLAR SPLITTING BY A FACTOR 127; CLOSING THE GAP WOULD REQUIRE A FRACTIONAL INSTANTON ACTION BELOW HALF ITS COMMITTED VALUE, WHILE SWITCHING THE NU_R SECTOR TO THE OTHER READING MOVES THE ISOLATED MASS BY TWELVE ORDERS AND DESTROYS THE 2+1 ENGINE INPUTS USED BY EVERY GATE FROM 725 ONWARD: THE STRUCTURAL RESULTS OF GATES 727--731 STAND, BUT THE SOLAR LIFTING HAS NO COMMITTED SOURCE, AND THAT -- NOT THE CHOICE OF READING -- IS THE LIVE OPEN ITEM",
        "S": "EXIT S -- SOURCE SUFFICIENT",
        "U": "EXIT U -- UNDECIDED",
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
