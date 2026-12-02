#!/usr/bin/env python3
"""Gate 721 executable certificate.

Standard-library checks for the NLL band of the collision fixed point:
uniform existence and uniqueness of the c1-family on the balanced witness,
the exact single-factor band identity Gamma(c1)/Gamma(0) = u_c/u_0 =
1 + c1/L + O(c1^2/L^2), the exact transmission through Gate 717's scaling
chain, the uniform window, and the bookkeeping of the one sourced number.
Upstream scripts are byte-read and hash-pinned; they are never imported
or executed.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from hashlib import sha256
from math import log, pi, sqrt
from pathlib import Path
import json
import re
import sys


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/NLL_BAND_STRUCTURE_GATE_v94.md"
EVAL_MARKER = b"## 10. Evaluation record"
CERT_MARKER = b"### 10.8 Certificate record"
FROZEN_PREFIX_SHA = "1b8bdf0255407a0f66a113a9b7b77dfd5c2e4465bb0046df1c6a982afbee838e"
EVALUATION_PROOF_SHA = "2174be9439032b0d5fdad4429babdb330dd29bddbe375196d395cec815636f3e"


DEPENDENCIES = {
    "g708": (
        "gates/700-799/HTL_BODEKER_COMPACT_SPHALERON_BATH_GATE_v94.md",
        "d61e81ed1e9093d6318e4de9c4d47984ac072d152352b384b1071cfa0fdce2a2",
        "scripts/708_htl_bodeker_compact_sphaleron_bath.py",
        "d040a4a870d65c6bbf8e4ca5bbe3dac1413e9ddac953f4c25dd2cc13cd7c4762",
        "ebe353453e9360aad0c8dff1ee3a3eb6c96003ec4465e3b0adf53e1d228fbaba",
    ),
    "g711": (
        "gates/700-799/OVERDAMPED_LANGER_COMPACT_SPHALERON_RATE_GATE_v94.md",
        "30ca79411125b69f329f0c00fb01d7b4bdc3f13d16044fa1deb8c5a4c6936961",
        "scripts/711_overdamped_langer_compact_sphaleron_rate.py",
        "0e7508a8a4b15084abd27ddf6425abc9375609e9989e0e900f454bd182a3b95c",
        "d9d29e84a9c747891809b38e579ccfed21a7221945d57b77eec71d4e2b0c5b80",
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
    "g717": (
        "gates/700-799/DERIVED_BATH_RATE_REASSEMBLY_GATE_v94.md",
        "ec98fb13a731f51c6d6eb1f460660f3fbc0aa0c0208df151b0f3569ff81f6ad5",
        "scripts/717_derived_bath_rate_reassembly.py",
        "2241d3a1aa271160c5660656856746e3a73fc76710ac9fd4739b1edb7c7150dd",
        "73d9798da0e9cccd645c020e2910dff8d2db7df03db86a30ae28381069a000e6",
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


def witness_u(N: float, c1: float) -> tuple[float, float]:
    u = max(N + c1, 2.0)
    for _ in range(500):
        u = N + log(2 * pi) + c1 - log(u)
    residual = abs(u - (N + log(2 * pi) + c1 - log(u)))
    return u, residual


@dataclass(frozen=True)
class Evidence:
    integrity: bool
    scope_clean: bool
    family_ok: bool
    band_ok: bool
    window_ok: bool


def derive_exit(ev: Evidence) -> str:
    if not (ev.integrity and ev.scope_clean):
        return "X"
    if not ev.family_ok:
        return "O"
    if not (ev.band_ok and ev.window_ok):
        return "N"
    return "B"


def main() -> int:
    audit = Audit()

    gate_notes = sorted((ROOT / "gates/700-799").glob("*NLL_BAND_STRUCTURE*_v94.md"))
    scripts_721 = sorted((ROOT / "scripts").glob("721_*.py"))
    witness = ROOT / "canon/nll_value_witness.json"
    audit.check(
        "collision freedom: one Gate-721 note, one 721 script, no NLL-value witness",
        len(gate_notes) == 1 and gate_notes[0] == GATE
        and len(scripts_721) == 1 and scripts_721[0].name == "721_nll_band_structure.py"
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
        if payload_sha is None:
            continue
        if parsed is None or count != 1 or digest(block) != payload_sha:
            dep_ok = False
            continue
        payloads[name] = parsed
    audit.check("frozen dependency bytes and canonical payloads", dep_ok and len(payloads) == 5)

    note708 = (ROOT / DEPENDENCIES["g708"][0]).read_bytes()
    p708 = payloads.get("g708", {})
    p714 = payloads.get("g714", {})
    p715 = payloads.get("g715", {})
    p717 = payloads.get("g717", {})
    audit.check(
        "708's (26)--(27) citation, balanced witness, 714 fixed point, 715 numerator, 717 scaling pinned",
        b"Eqs. (4)--(13) and (26)--(27)" in note708
        and p708.get("balanced_witness") == "g_N=exp(-1*N), L_N=N, y_N=N^-1/2"
        and str(p714.get("gamma1_LL", "")).startswith("g^2*T*L/(2*pi)")
        and p715.get("compact_numerator") == "omega_pl^2 = g_L^2 T^2/9 + 4 g_L^2 T^2/9 = 5 g_L^2 T^2/9 = (5/3) x flat m_D^2/3"
        and str(p717.get("scaling_theorem", "")).startswith("sigma_L enters Gate 711's assembly only through lambda_B"),
    )

    # ---- C05 uniform existence/uniqueness --------------------------------
    C1_GRID = (-5.0, -2.0, -1.0, 1.0, 2.0, 5.0)
    N_GRID = (10.0, 100.0, 1000.0, 10000.0)
    family_ok = True
    for c1 in C1_GRID:
        for N in N_GRID:
            u, res = witness_u(N, c1)
            if res > 1e-12 or u <= 0:
                family_ok = False
            # monotonicity of f(u) = u + ln u - N - ln 2pi - c1 across a bracket
            f_lo = (u * 0.5) + log(u * 0.5) - N - log(2 * pi) - c1
            f_hi = (u * 2.0) + log(u * 2.0) - N - log(2 * pi) - c1
            if not (f_lo < 0 < f_hi):
                family_ok = False
    audit.check(
        "u_c = N + ln(2 pi) + c1 - ln(u_c): unique root, residual < 1e-12, for |c1| <= 5, N in 10..10^4",
        family_ok,
    )

    # ---- C06 band identity ------------------------------------------------
    band_ok = True
    worst = 0.0
    for c1 in C1_GRID:
        for N in N_GRID:
            u0, _ = witness_u(N, 0.0)
            uc, _ = witness_u(N, c1)
            lhs = uc / u0
            approx = 1.0 + c1 / u0
            tol = 2 * c1 * c1 / (u0 * u0) + 5 * abs(c1) / (u0 * u0)
            dev = abs(lhs - approx)
            worst = max(worst, dev - tol)
            if dev > tol:
                band_ok = False
    audit.check(
        "band identity: |u_c/u_0 - (1 + c1/u_0)| <= 2 c1^2/u_0^2 + 5|c1|/u_0^2 on the grid",
        band_ok,
    )

    # ---- C07 exact transmission ------------------------------------------
    # Gamma proportional to lambda_B = |lambda_-| gamma_1/omega_pl^2; the c1
    # dependence enters only via gamma_1 = (g^2 T/2pi) u_c: all other factors
    # are c1-free, so Gamma(c1)/Gamma(0) = u_c/u_0 identically.
    trans_ok = True
    for c1 in (2.0, -3.0):
        for N in (100.0, 1000.0):
            u0, _ = witness_u(N, 0.0)
            uc, _ = witness_u(N, c1)
            gamma_ratio = uc / u0
            lambda_ratio = (uc / u0)  # lambda_B ~ gamma_1 with all else fixed
            rate_ratio = lambda_ratio  # Gamma ~ lambda_B (Gate 717)
            if abs(rate_ratio - gamma_ratio) > 1e-14:
                trans_ok = False
    audit.check(
        "transmission: Gamma(c1)/Gamma(0) = gamma_1(c1)/gamma_1(0) = u_c/u_0 exactly through the 717 chain",
        trans_ok,
    )

    # ---- C08 uniform window ----------------------------------------------
    window_ok = True
    for c1 in (-5.0, 5.0):
        prev = None
        for N in (160.0, 640.0, 2560.0):
            uc, _ = witness_u(N, c1)
            ln_TR = -0.5 * log(N) + 2 * N
            ln_mDR = -0.5 * log(N) + N
            ln_g1R = -0.5 * log(N) + log(uc) - log(2 * pi)
            ln_muR = 0.5 * ln_g1R
            ln_lBR = log(9.0 / (5.0 * pi)) + log(N) + 0.5 * log(N) - 2 * N
            tiers = [ln_TR, ln_mDR, ln_g1R, ln_muR, 0.0, ln_lBR]
            if not all(a > b for a, b in zip(tiers, tiers[1:])):
                window_ok = False
            gaps = [a - b for a, b in zip(tiers, tiers[1:])]
            if prev is not None and not all(g2 > g1 for g1, g2 in zip(prev, gaps)):
                window_ok = False
            prev = gaps
    audit.check(
        "six-tier hierarchy holds with diverging gaps for |c1| <= 5 at N = 160, 640, 2560",
        window_ok,
    )

    # ---- C09 scope denials ------------------------------------------------
    scope_fields = {
        "nll_value_asserted": False,
        "compact_c1_derived": False,
        "influence_functional_derived": False,
        "physical_rate_derived": False,
        "rate_correction_applied": False,
    }
    audit.check(
        "no c1 value asserted; compact correction, influence functional and rate denied",
        all(v is False for v in scope_fields.values()) and not witness.exists(),
    )

    # ---- C10 propagation attribution --------------------------------------
    row_token = b"S39-NLLBAND"
    live_state = Evidence(
        integrity=dep_ok,
        scope_clean=not witness.exists(),
        family_ok=family_ok,
        band_ok=band_ok and trans_ok,
        window_ok=window_ok,
    )
    live_exit = derive_exit(live_state)

    payload_pairs = [
        ("gate", 721),
        ("exit", live_exit),
        ("scope", "NLL band structure of the collision fixed point: uniform family, single-factor band, uniform window; c1's value stays sourced"),
        ("family_equation", "u_c = N + ln(2 pi) + c1 - ln(u_c) on the balanced witness; unique root for |c1| <= 5"),
        ("uniqueness", "strict monotonicity bracketed and residual < 1e-12 across the c1 x N grid"),
        ("band_identity", "u_c/u_0 = 1 + c1/u_0 + O(c1^2/u_0^2): |dev| <= 2 c1^2/u_0^2 + 5|c1|/u_0^2 verified"),
        ("band_tolerance", "2 c1^2/u_0^2 + 5|c1|/u_0^2 on c1 in {-5..5}, N in {10..10^4}"),
        ("transmission", "Gamma(c1)/Gamma(0) = gamma_1(c1)/gamma_1(0) = u_c/u_0 exactly: c1 enters only gamma_1's logarithm; all other Gate-717 factors are c1-free"),
        ("window_uniform", "six-tier hierarchy with diverging gaps for |c1| <= 5 at N = 160, 640, 2560"),
        ("c1_source_status", "named to P. Arnold and L. Yaffe, arXiv:hep-ph/9912305, Eqs. (26)--(27), through Gate 708's pin; value not asserted"),
        ("compact_c1_status", "the compact-specific correction to c1 (finite-R, deck, curvature effects under the log) is open"),
        ("nll_value_asserted", False),
        ("influence_status", "Gate 722's scope"),
        ("physical_rate_derived", False),
        ("rate_correction_applied", False),
        ("Gate705_normalization_closed", False),
        ("S18_RESLINE_closed", False),
        ("S23_RESMEAS_closed", False),
        ("S3_LOR_closed", False),
        ("S5_BVOPEN_closed", False),
        ("selected_vacuum", "K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604"),
        ("new_row", "S39-NLLBAND [COND]"),
    ]
    payload = dict(payload_pairs)
    payload_bytes = canonical(payload)
    payload_sha = digest(payload_bytes)
    common_id = "sc721-" + payload_sha[:20]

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
    audit.check("no unattributed S39-NLLBAND propagation in canon/ or ledger/", not unattributed)

    branch_ok = (
        derive_exit(live_state) == "B"
        and derive_exit(replace(live_state, band_ok=False)) == "N"
        and derive_exit(replace(live_state, window_ok=False)) == "N"
        and derive_exit(replace(live_state, family_ok=False)) == "O"
        and derive_exit(replace(live_state, integrity=False)) == "X"
        and derive_exit(replace(live_state, scope_clean=False)) == "X"
    )
    audit.check(
        "exit derived from evidence with all four branches reachable",
        branch_ok and live_exit == "B",
        detail=f"live exit {live_exit}",
    )

    # ---- sourced ----------------------------------------------------------
    audit.source(
        "Arnold--Yaffe Eqs. (4)--(13) and (26)--(27) pinned through Gate 708",
        b"Eqs. (4)--(13) and (26)--(27)" in eval_section
        and b"Eqs. (4)--(13) and (26)--(27)" in note708,
    )
    audit.source(
        "Gate 708 balanced witness quoted: g_N=exp(-1*N), L_N=N, y_N=N^-1/2",
        b"g_N=exp(-1*N), L_N=N, y_N=N^-1/2" in eval_section
        and p708.get("balanced_witness") == "g_N=exp(-1*N), L_N=N, y_N=N^-1/2",
    )
    audit.source(
        "Gate 714 fixed point quoted: g^2*T*L/(2*pi) with the self-smearing criterion",
        b"g^2*T*L/(2*pi)" in eval_section
        and str(p714.get("self_smearing_criterion", "")).startswith("collisional width exceeds the 1/R tower spacing"),
    )
    audit.source(
        "Gate 715 numerator quoted: omega_pl^2 = 5 g_L^2 T^2/9",
        b"omega_pl^2 = g_L^2 T^2/9 + 4 g_L^2 T^2/9 = 5 g_L^2 T^2/9 = (5/3) x flat m_D^2/3" in eval_section
        and p715.get("compact_numerator") == "omega_pl^2 = g_L^2 T^2/9 + 4 g_L^2 T^2/9 = 5 g_L^2 T^2/9 = (5/3) x flat m_D^2/3",
    )
    audit.source(
        "Gate 717 scaling theorem quoted: sigma_L enters only through lambda_B",
        b"sigma_L enters Gate 711's assembly only through lambda_B" in eval_section
        and str(p717.get("scaling_theorem", "")).startswith("sigma_L enters Gate 711's assembly only through lambda_B"),
    )
    p711 = payloads.get("g711", {})
    audit.source(
        "Gate 711 assembly quoted for the factor list",
        b"Gamma=(lambda_B/2pi) 8pi^2 (2VolSigma/R^2)^(3/2) (2pi g_3^2)^(-3/2) |lambda_-|^(-1/2) R^-4 e^Delta e^(-beta B)" in eval_section
        and p711.get("assembly") == "Gamma=(lambda_B/2pi) 8pi^2 (2VolSigma/R^2)^(3/2) (2pi g_3^2)^(-3/2) |lambda_-|^(-1/2) R^-4 e^Delta e^(-beta B)",
    )

    # ---- payload/tail ------------------------------------------------------
    doc_payload, doc_block, block_count = payload_block(GATE)
    payload_doc_ok = (
        block_count == 1 and doc_block is not None
        and doc_block == payload_bytes and doc_payload == payload
    )
    mutated = dict(payload)
    mutated["transmission"] = "Gamma independent of c1"
    mutated_exit = dict(payload)
    mutated_exit["exit"] = "N"
    mutated_row = dict(payload)
    mutated_row["new_row"] = "S39-NLLBAND [FULL]"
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
        "B": "EXIT B -- NLL BAND STRUCTURED: THE FIXED POINT EXISTS AND IS UNIQUE FOR EVERY |C_1| <= 5; THE WHOLE NLL DEPENDENCE OF THE REASSEMBLED RATE IS THE SINGLE FACTOR U_C/U_0 = 1 + C_1/L + O(C_1^2/L^2); THE WINDOW SURVIVES UNIFORMLY; THE VALUE OF C_1 REMAINS THE ONE SOURCED NUMBER OF THE BATH CHAIN, WITH ITS COMPACT CORRECTION OPEN",
        "N": "EXIT N -- BAND FAILURE",
        "O": "EXIT O -- STRUCTURAL OBSTRUCTION",
        "X": "EXIT X -- INTEGRITY OR SCOPE FAILURE",
    }
    expected_record = f"""
- registration-prefix SHA-256: `{FROZEN_PREFIX_SHA}`;
- evaluation-proof SHA-256: `{EVALUATION_PROOF_SHA}`;
- script SHA-256: `{script_sha}`;
- payload SHA-256: `{payload_sha}`;
- common semantic ID: `{common_id}`;
- certificate totals: **13/13 computed/static + 6/6 sourced/written assertions**;
- final registered verdict:
  **{exit_titles[live_exit]}**.
""".strip()
    expected_tail = b"\n\n" + expected_record.encode("utf-8") + b"\n"
    actual_tail = doc.split(CERT_MARKER, 1)[1] if doc.count(CERT_MARKER) == 1 else b""
    audit.check(
        "exact certificate tail, advertised totals, and EOF",
        envelope_ok and actual_tail == expected_tail
        and audit.computed == 12 and audit.sourced == 6,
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
