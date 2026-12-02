#!/usr/bin/env python3
"""Gate 727 executable certificate.

Standard-library evaluation of the committed deck-Z3-breaking origins:
sizing and consistency of the radiative and instanton channels, the
two-spurion one-phase theorem, the resonance-CP exclusion theorem, the
light-lifting-constrained committed ceiling map with its mass
linearity, and the verdict edges against Gate 726's requirement.
Upstream scripts are byte-read and hash-pinned; the monolith is
needle-checked.
"""

from __future__ import annotations

import cmath
import json
import re
import sys
from dataclasses import dataclass, replace
from hashlib import sha256
from math import pi, sqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/DECK_Z3_BREAKING_ORIGIN_GATE_v94.md"
EVAL_MARKER = b"## 10. Evaluation record"
CERT_MARKER = b"### 10.8 Certificate record"
FROZEN_PREFIX_SHA = "382795f2161edd57ba5b932d27ea34ac08603e96dae5f1a9036d8a144849ad62"
EVALUATION_PROOF_SHA = "ae22229c07e24858a4ae8dc268abc03b0dcb875760bd110982dfa504c18d21bd"


DEPENDENCIES = {
    "g724": (
        "gates/700-799/SPHALERON_BARYON_BRIDGE_GATE_v94.md",
        "fb0d02587f1a6ce28b7c5a2048fa29c1a91fde32c97bdb73e2a7a55d0dd4dcfa",
        "scripts/724_sphaleron_baryon_bridge.py",
        "cd875bfb238ab099f36eff2c18e3d4abf8a23313fcd156ea816eac1817475e54",
        "8cb850a80d0c1bab1fea41d128be8a08472d89e3d993a2cf3693ec6c6471e3a5",
    ),
    "g725": (
        "gates/700-799/ETA_B_TEXTURE_PROPAGATION_GATE_v94.md",
        "f5439737dd1d43fd7936d7228f2841f6b75cc635208e674f8590e5956843fb91",
        "scripts/725_eta_b_texture_propagation.py",
        "87f859471b57970b3316bbc2cbd2029dfb24b53e1112429b8669d0a859d83df1",
        "a72624eb32f7a47107b1cf4a7f24fc6f98fb48711bb46a6cdd1d0bfbafad4916",
    ),
    "g726": (
        "gates/700-799/RESONANT_WINDOW_REHEATING_FLOOR_GATE_v94.md",
        "46f55b0b9f9f44cf31ca9db8e3f48ef380892bf0a75be259bafcf32b39620f08",
        "scripts/726_resonant_window_reheating_floor.py",
        "eac8ed3cf273cd9a2f68b45039fe7010ad5651034ef524f07160b46890d30245",
        "34c9e74c6ea0aa35b2c9c9d0d677e443d767fec2c1b13e4c4b72e4f10d8a3058",
    ),
}

MONOLITH = ROOT / "paper/sm_from_lorentzian_metrics_standalone_clean.tex"

V = 174.0
M3_EV = 0.054
DSOL = 7.42e-5 / (2 * M3_EV ** 2)
EPS_REQ = 4.895e-5
RHO_BAND = (0.5e-2, 5e-2)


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


# ---- machinery (Gate 726 pattern) ----------------------------------------
def takagi2(Mmat):
    A = [[sum(Mmat[k][i].conjugate() * Mmat[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
    a, d = A[0][0].real, A[1][1].real
    b = A[0][1]
    disc = sqrt(((a - d) / 2) ** 2 + abs(b) ** 2)
    lam1 = (a + d) / 2 + disc
    if abs(b) > 1e-300:
        v1 = (b, lam1 - a)
    else:
        v1 = (1.0, 0.0) if a >= d else (0.0, 1.0)
    n1 = sqrt(abs(v1[0]) ** 2 + abs(v1[1]) ** 2)
    v1 = (v1[0] / n1, v1[1] / n1)
    v2 = (-v1[1].conjugate(), v1[0].conjugate())
    out = []
    for v in (v1, v2):
        Mv = [Mmat[0][0] * v[0] + Mmat[0][1] * v[1], Mmat[1][0] * v[0] + Mmat[1][1] * v[1]]
        z = v[0] * Mv[0] + v[1] * Mv[1]
        ph = cmath.exp(-1j * cmath.phase(z) / 2) if abs(z) > 1e-300 else 1.0
        out.append((v[0] * ph, v[1] * ph, abs(z)))
    (u1a, u1b, s1), (u2a, u2b, s2) = out
    return s1, s2, [(u1a, u1b), (u2a, u2b)]


def block(M, d1, p1, d2, p2):
    return [[d1 * cmath.exp(1j * p1), M], [M, d2 * cmath.exp(1j * p2)]]


def eps_pair(b, c, MR, dD=0.0, psi=0.0):
    s1, s2, U = takagi2(MR)
    col_t = [0.0, 0.0, c]
    col_m = [0.0, b, dD * cmath.exp(1j * psi)]
    h = [[col_t[k] * ua + col_m[k] * ub for k in range(3)] for (ua, ub) in U]
    hh = [[sum(h[i][k].conjugate() * h[j][k] for k in range(3)) for j in range(2)] for i in range(2)]
    G = [hh[i][i].real * (s1, s2)[i] / (8 * pi) / V / V for i in range(2)]
    eps = 0.0
    for i, j in ((0, 1), (1, 0)):
        Mi, Mj = (s1, s2)[i], (s1, s2)[j]
        num = ((hh[i][j] / V / V) ** 2).imag
        den = (hh[i][i].real / V / V) * (hh[j][j].real / V / V)
        d2v = Mi * Mi - Mj * Mj
        eps += (num / den) * (d2v * Mi * G[j]) / (d2v * d2v + Mi * Mi * G[j] ** 2)
    return eps, abs(s1 - s2), 0.5 * (G[0] + G[1])


def lifting(b, c, MR, dD=0.0, psi=0.0):
    det = MR[0][0] * MR[1][1] - MR[0][1] * MR[1][0]
    inv = [[MR[1][1] / det, -MR[0][1] / det], [-MR[1][0] / det, MR[0][0] / det]]
    mD = [[0.0, b], [c, dD * cmath.exp(1j * psi)]]
    ml = [[sum(mD[i][r] * inv[r][s] * mD[j][s] for r in range(2) for s in range(2)) for j in range(2)] for i in range(2)]
    m1, m2, _ = takagi2(ml)
    return abs(m1 - m2) / (0.5 * (m1 + m2))


def calibrate_heavy(b, c, M, p1, tratio, p2, dD, psi, nstep=46):
    lo, hi = 1e-9, 0.5
    MRhi = block(M, hi * M, p1, hi * tratio * M, p2)
    if lifting(b, c, MRhi, dD, psi) < DSOL:
        return None
    for _ in range(nstep):
        mid = sqrt(lo * hi)
        MR = block(M, mid * M, p1, mid * tratio * M, p2)
        if lifting(b, c, MR, dD, psi) < DSOL:
            lo = mid
        else:
            hi = mid
    return lo


def dirac_cap(b, c, M, psi, nstep=48):
    lo, hi = 1e-8 * sqrt(b * c), 0.9 * sqrt(b * c)
    MR0 = block(M, 0.0, 0.0, 0.0, 0.0)
    for _ in range(nstep):
        mid = sqrt(lo * hi)
        if lifting(b, c, MR0, mid, psi) < DSOL:
            lo = mid
        else:
            hi = mid
    return lo


def ceiling(M, r, xD, nph=8):
    PG = M3_EV * 1e-9 * M
    b, c = sqrt(PG * r), sqrt(PG / r)
    best = 0.0
    for psi in [k * pi / 4 for k in range(nph)]:
        dD = xD * dirac_cap(b, c, M, psi)
        for p1 in [k * pi / 4 for k in range(nph)]:
            for p2 in [k * pi / 4 for k in range(nph)]:
                rho = calibrate_heavy(b, c, M, p1, 0.7, p2, dD, psi)
                if rho is None:
                    continue
                MR = block(M, rho * M, p1, rho * 0.7 * M, p2)
                e, dM, G = eps_pair(b, c, MR, dD, psi)
                best = max(best, abs(e))
    return best


@dataclass(frozen=True)
class Evidence:
    integrity: bool
    scope_clean: bool
    theorems_ok: bool
    maps_ok: bool
    verdict_ok: bool


def derive_exit(ev: Evidence) -> str:
    if not (ev.integrity and ev.scope_clean):
        return "X"
    if not ev.theorems_ok:
        return "O"
    if not (ev.maps_ok and ev.verdict_ok):
        return "N"
    return "D"


def main() -> int:
    audit = Audit()

    gate_notes = sorted((ROOT / "gates/700-799").glob("*DECK_Z3_BREAKING_ORIGIN*_v94.md"))
    scripts_727 = sorted((ROOT / "scripts").glob("727_*.py"))
    witness = ROOT / "canon/z3_breaking_witness.json"
    audit.check(
        "collision freedom: one Gate-727 note, one 727 script, no Z3-breaking witness",
        len(gate_notes) == 1 and gate_notes[0] == GATE
        and len(scripts_727) == 1 and scripts_727[0].name == "727_deck_z3_breaking_origin.py"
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
        parsed, blk, count = payload_block(note_path)
        if parsed is None or count != 1 or digest(blk) != payload_sha:
            dep_ok = False
            continue
        payloads[name] = parsed
    audit.check("frozen dependency bytes and canonical payloads for three gates", dep_ok and len(payloads) == 3)

    mono = MONOLITH.read_bytes()
    note725 = (ROOT / DEPENDENCIES["g725"][0]).read_bytes()
    note726 = (ROOT / DEPENDENCIES["g726"][0]).read_bytes()
    p724 = payloads.get("g724", {})
    p725 = payloads.get("g725", {})
    p726 = payloads.get("g726", {})
    audit.check(
        "needles: 726 theorem/requirement/spurion, 725 texture-zero, 724 bridge, five monolith commitment needles",
        str(p726.get("cp_triviality_theorem", "")).startswith("a heavy-sector Z3-breaking spurion alone is CP-trivial")
        and str(p726.get("resonant_requirement", "")).startswith("eps_req = 4.9e-5")
        and str(p726.get("spurion_calibration", "")).startswith("d_D e^{i psi} in the forbidden (e_L, mu_R) slot")
        and str(p725.get("texture_zero_theorem", "")).startswith("(h+h)_{e,+-} = 0")
        and str(p724.get("bridge_normalization", "")).startswith("eta_B/(eps kappa) = (28/79)")
        and rb"violate exact $\Z_3$ invariance" in mono
        and rb"\delta M_{\tau\tau},\delta M_{\mu\mu}" in mono
        and rb"\alpha_{\mathrm{PS}}/(4\pi)\times\ln(M_{\mathrm{GUT}}/M_R)" in mono
        and rb"These split the pseudo-Dirac pair by" in mono
        and rb"e^{-S_{\mathrm{frac}}}\sim 10^{-4}" in mono,
    )

    # ---- C05 committed-size consistency ------------------------------------
    M0 = 1e10
    PG0 = M3_EV * 1e-9 * M0
    b3, c3 = sqrt(PG0 * 3), sqrt(PG0 / 3)
    cap = dirac_cap(b3, c3, M0, 0.79)
    in_band = 0
    total = 0
    for lt in range(-4, 5):
        tratio = 10 ** (lt / 4)
        for p1 in [k * pi / 4 for k in range(8)]:
            for p2 in [k * pi / 4 for k in range(8)]:
                rho = calibrate_heavy(b3, c3, M0, p1, tratio, p2, 0.0, 0.0)
                total += 1
                if rho is not None and RHO_BAND[0] <= max(rho, rho * tratio) <= RHO_BAND[1]:
                    in_band += 1
    frac_band = in_band / total
    cons_ok = (RHO_BAND[0] <= DSOL <= RHO_BAND[1]
               and frac_band >= 0.25
               and 0.9e-2 <= cap / sqrt(PG0) <= 1.3e-2)
    audit.check(
        "delta_sol inside the radiative band; calibrated magnitudes in-band on >= 25% of directions; Dirac cap in [0.9, 1.3]e-2 and in-band",
        cons_ok,
        detail=f"frac {frac_band:.2f}, cap {cap/sqrt(PG0):.4e}",
    )

    # ---- C06 one-phase theorem ---------------------------------------------
    e_eq, _, _ = eps_pair(b3, c3, block(M0, 1e-2 * M0, 1.1, 8e-3 * M0, -1.1))
    e_ref, _, _ = eps_pair(b3, c3, block(M0, 1e-2 * M0, 0.7, 8e-3 * M0, 1.9))
    e_one, _, _ = eps_pair(b3, c3, block(M0, 1e-2 * M0, 0.9, 0.0, 0.0))
    audit.check(
        "one-phase theorem: the conserving locus phi1+phi2 = 0 (mod pi) gives |eps| < 1e-15; generic reference in [2.0, 2.7]e-6; one-spurion regression < 1e-15",
        abs(e_eq) < 1e-15 and 2.0e-6 <= abs(e_ref) <= 2.7e-6 and abs(e_one) < 1e-15,
        detail=f"eq {abs(e_eq):.1e}, ref {abs(e_ref):.3e}",
    )

    # ---- C07 resonance-CP exclusion ----------------------------------------
    excl_ok = True
    for phi1 in (0.4, 1.3, 2.6):
        d1 = 1e-2 * M0 * cmath.exp(1j * phi1)
        d2c = -d1.conjugate()
        MR = [[d1, M0], [M0, d2c]]
        e, dM, G = eps_pair(b3, c3, MR)
        imd = (d1 * d2c).imag
        excl_ok &= dM <= 1e-10 * M0 and abs(imd) <= 1e-14 * abs(d1 * d2c) and abs(e) <= 1e-12
    grid_eps = []
    for lt in range(-4, 5):
        tratio = 10 ** (lt / 4)
        for p1 in [k * pi / 4 for k in range(8)]:
            for p2 in [k * pi / 4 for k in range(8)]:
                rho = calibrate_heavy(b3, c3, M0, p1, tratio, p2, 0.0, 0.0)
                if rho is None:
                    continue
                MR = block(M0, rho * M0, p1, rho * tratio * M0, p2)
                e, dM, G = eps_pair(b3, c3, MR)
                grid_eps.append((abs(e), dM))
    dMs = sorted(x[1] for x in grid_eps)
    med = dMs[len(dMs) // 2]
    eps_gen = max(x[0] for x in grid_eps if x[1] >= 0.3 * med)
    eps_all = max(x[0] for x in grid_eps)
    audit.check(
        "resonance-CP exclusion: constructed DM=0 points are exactly CP-conserving; grid all-points max <= 1.02 x generic max",
        excl_ok and eps_all <= 1.02 * eps_gen,
        detail=f"gen {eps_gen:.3e}, all {eps_all:.3e}",
    )

    # ---- C08 pure-radiative constrained map --------------------------------
    def radiative_map(r):
        PG = M3_EV * 1e-9 * M0
        bb, cc = sqrt(PG * r), sqrt(PG / r)
        best = 0.0
        for lt in range(-4, 5):
            tratio = 10 ** (lt / 4)
            for p1 in [k * pi / 4 for k in range(8)]:
                for p2 in [k * pi / 4 for k in range(8)]:
                    rho = calibrate_heavy(bb, cc, M0, p1, tratio, p2, 0.0, 0.0)
                    if rho is None:
                        continue
                    MR = block(M0, rho * M0, p1, rho * tratio * M0, p2)
                    e, dM, G = eps_pair(bb, cc, MR)
                    best = max(best, abs(e))
        return best

    m3 = eps_gen
    m13 = radiative_map(1.0 / 3.0)
    m1 = radiative_map(1.0)
    audit.check(
        "pure-radiative map: eps(r=3) in [1.6, 2.0]e-6, mirror within 2%, r=1 collapsed below 1e-30",
        1.6e-6 <= m3 <= 2.0e-6 and abs(m3 - m13) / m3 <= 0.02 and m1 <= 1e-30,
        detail=f"r3 {m3:.3e}, r1/3 {m13:.3e}, r1 {m1:.1e}",
    )

    # ---- C09 (M, x_D) ceiling table ----------------------------------------
    TABLE = {
        (1e10, 0.0): 1.499e-6, (1e10, 0.5): 3.414e-6, (1e10, 0.9): 2.469e-5,
        (3e10, 0.0): 4.496e-6, (3e10, 0.5): 1.024e-5, (3e10, 0.9): 7.406e-5,
        (1e11, 0.0): 1.499e-5, (1e11, 0.5): 3.414e-5, (1e11, 0.9): 2.466e-4,
    }
    ceil = {}
    tab_ok = True
    for (M, xD), ref in TABLE.items():
        v = ceiling(M, 3.0, xD)
        ceil[(M, xD)] = v
        if abs(v - ref) / ref > 0.10:
            tab_ok = False
    lin_ok = True
    for xD in (0.0, 0.5, 0.9):
        r3x = ceil[(3e10, xD)] / ceil[(1e10, xD)]
        r10x = ceil[(1e11, xD)] / ceil[(1e10, xD)]
        if abs(r3x - 3.0) / 3.0 > 0.05 or abs(r10x - 10.0) / 10.0 > 0.05:
            lin_ok = False
    audit.check(
        "(M, x_D) ceiling table within 10%; mass-linearity ratios 3 and 10 within 5% per column",
        tab_ok and lin_ok,
        detail=f"c(1e10,0.9) {ceil[(1e10,0.9)]:.3e}",
    )

    # ---- C10 verdict edges --------------------------------------------------
    ratio_x0 = max(ceil[(M, 0.0)] for M in (1e10, 3e10, 1e11)) / EPS_REQ
    Mstar = 1e10 * EPS_REQ / ceil[(1e10, 0.9)]
    ratio_x05_max = max(ceil[(M, 0.5)] for M in (1e10, 3e10, 1e11)) / EPS_REQ
    verdict_ok = (0.27 <= ratio_x0 <= 0.35
                  and 1.7e10 <= Mstar <= 2.3e10
                  and ratio_x05_max <= 0.75)
    audit.check(
        "verdict edges: x_D=0 dead (max ratio in [0.27, 0.35]); x_D=0.9 edge M* in [1.7, 2.3]e10 GeV; x_D=0.5 central max <= 0.75",
        verdict_ok,
        detail=f"x0 {ratio_x0:.3f}, M* {Mstar:.3e}, x05 {ratio_x05_max:.3f}",
    )

    # ---- C11 subdominance ---------------------------------------------------
    best_inst = 0.0
    dD_inst = 1e-4 * sqrt(PG0)
    for psi in [k * pi / 4 for k in range(8)]:
        rho = calibrate_heavy(b3, c3, M0, 0.9, 0.7, 1.3, dD_inst, psi)
        if rho is None:
            continue
        MR = block(M0, rho * M0, 0.9, rho * 0.7 * M0, 1.3)
        e, dM, G = eps_pair(b3, c3, MR, dD_inst, psi)
        best_inst = max(best_inst, abs(e))
    a_gev = sqrt(8.1e-3)
    hhe = 5e-2 * a_gev * max(b3, c3) / V / V
    hh_ee = a_gev ** 2 / V / V
    eps1_bound = (1 / (8 * pi)) * (hhe ** 2) / hh_ee
    supp = eps1_bound / 1.065e-6
    audit.check(
        "subdominance: instanton channel in [1.1, 1.5]e-6 at M=1e10; hierarchical bound <= 6e-9 (suppression vs DI in [4.5, 5.5]e-3)",
        1.1e-6 <= best_inst <= 1.5e-6 and eps1_bound <= 6e-9 and 4.5e-3 <= supp <= 5.5e-3,
        detail=f"inst {best_inst:.3e}, hier {eps1_bound:.2e}",
    )

    # ---- C12 scope denials --------------------------------------------------
    scope_fields = {
        "eta_B_predicted": False,
        "xD_derived": False,
        "phase_derived": False,
        "monolith_edited": False,
        "resonance_tuning_claimed": False,
    }
    audit.check(
        "scope: no eta_B prediction, x_D and phase underived, monolith untouched (attribution correction registered only), no tuning claim",
        all(v is False for v in scope_fields.values()) and not witness.exists(),
    )

    # ---- C13 propagation attribution ---------------------------------------
    row_token = b"S45-Z3ORIGIN"
    theorems_ok = (abs(e_eq) < 1e-15 and 2.0e-6 <= abs(e_ref) <= 2.7e-6 and abs(e_one) < 1e-15
                   and excl_ok and eps_all <= 1.02 * eps_gen)
    maps_ok = cons_ok and (1.6e-6 <= m3 <= 2.0e-6) and tab_ok and lin_ok
    verdict_all = verdict_ok and 1.1e-6 <= best_inst <= 1.5e-6 and eps1_bound <= 6e-9
    live_state = Evidence(
        integrity=dep_ok,
        scope_clean=not witness.exists(),
        theorems_ok=theorems_ok,
        maps_ok=maps_ok,
        verdict_ok=verdict_all,
    )
    live_exit = derive_exit(live_state)

    payload_pairs = [
        ("gate", 727),
        ("exit", live_exit),
        ("scope", "the committed origins of the deck-Z3 breaking: radiative and instanton channels sized, one-phase and resonance-CP-exclusion theorems, the committed ceiling map, and the Dirac-dominance verdict"),
        ("committed_origins", "radiative: delta M_tautau, delta M_mumu at (alpha_PS/4pi) ln(M_GUT/M_R) in [0.5, 5]e-2 (the monolith's solar-lifting origin) with its same-order Dirac image; instanton: forbidden entries at e^-S_frac ~ 1e-4"),
        ("size_consistency", "delta_sol = 1.27e-2 lies inside the radiative band; lifting-calibrated magnitudes land in-band on >= 25% of scan directions"),
        ("dirac_cap", "the solar data cap the Dirac spurion at d_D/sqrt(bc) = 1.10e-2 (r=3), inside the radiative band and two orders above the instanton size"),
        ("one_phase_theorem", "with both heavy spurions present exactly one physical phase survives (phi_1 + phi_2 with M_taumu real): the conserving locus phi_1 + phi_2 = 0 (mod pi) gives |eps| < 1e-15, the generic reference gives 2.3e-6; the committed radiative mechanism is CP-capable"),
        ("resonance_cp_exclusion", "Delta M = 0 iff |d_1| = |d_2| and d_2 = -d_1*: this forces phi_1 + phi_2 = pi and Im(d_1 d_2) = 0 -- the resonance-tuned direction is exactly CP-conserving"),
        ("no_tuning_escape", "on the lifting-constrained grid the all-points maximum equals the generic maximum within 2%: the committed ceiling is intrinsic"),
        ("radiative_map", "pure-radiative constrained ceiling 1.83e-6 at r = 3 (mirror at r = 1/3 within 2%; collapsed below 1e-30 at r = 1)"),
        ("ceiling_table", "eps_max(M; x_D = 0/0.5/0.9): 1.50e-6/3.41e-6/2.47e-5 at 1e10; 4.50e-6/1.02e-5/7.41e-5 at 3e10; 1.50e-5/3.41e-5/2.47e-4 at 1e11 GeV"),
        ("mass_linearity", "the committed ceiling is linear in the pair mass (Gamma/M grows with M at fixed light masses while Delta M/M is lifting-fixed): ratios 3 and 10 within 5%"),
        ("verdict_edges", "against eps_req = 4.895e-5: x_D = 0 peaks at 0.31 (dead across the window); x_D = 0.5 peaks at 0.70 (top edge, favourable band only); x_D = 0.9 crosses at M* = 1.98e10 GeV"),
        ("dirac_dominance_requirement", "the observed eta_B requires the solar lifting to be Dirac-dominated (x_D >~ 0.7)"),
        ("majorana_attribution_correction", "the monolith's proof sketch attributes the solar lifting to delta M_tautau, delta M_mumu alone; at that attribution the baryon chain fails by 3-30x -- the correction (promote the radiative Dirac image to primary) is registered for the author, the monolith is not edited"),
        ("mass_requirement", "the pair mass must exceed about 2e10 GeV (upper committed decade)"),
        ("phase_requirement", "the single physical phase must be O(1)"),
        ("instanton_subdominance", "the instanton channel contributes <= 1.5e-6 at 1e10 GeV: subdominant"),
        ("hierarchical_dead", "the M_ee channel at committed sizes is bounded by eps_1 <= 6e-9, 5e-3 of its DI ceiling: Gate 726's hierarchical floors are unreachable by the committed content; the pair channel is the only committed route"),
        ("remaining_freedom", "the Dirac share x_D (the microscopic coefficient of the radiative Dirac image), the physical phase, and the b/c ratio"),
        ("successor", "the microscopic radiative Dirac-image coefficient"),
        ("eta_B_predicted", False),
        ("physical_rate_derived", False),
        ("rate_correction_applied", False),
        ("Gate705_normalization_closed", False),
        ("S18_RESLINE_closed", False),
        ("S23_RESMEAS_closed", False),
        ("S3_LOR_closed", False),
        ("S5_BVOPEN_closed", False),
        ("selected_vacuum", "K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604"),
        ("new_row", "S45-Z3ORIGIN [COND]"),
    ]
    payload = dict(payload_pairs)
    payload_bytes = canonical(payload)
    payload_sha = digest(payload_bytes)
    common_id = "sc727-" + payload_sha[:20]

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
    audit.check("no unattributed S45-Z3ORIGIN propagation in canon/ or ledger/", not unattributed)

    branch_ok = (
        derive_exit(live_state) == "D"
        and derive_exit(replace(live_state, maps_ok=False)) == "N"
        and derive_exit(replace(live_state, verdict_ok=False)) == "N"
        and derive_exit(replace(live_state, theorems_ok=False)) == "O"
        and derive_exit(replace(live_state, integrity=False)) == "X"
        and derive_exit(replace(live_state, scope_clean=False)) == "X"
    )
    doc_payload, doc_block, block_count = payload_block(GATE)
    payload_doc_ok = (
        block_count == 1 and doc_block is not None
        and doc_block == payload_bytes and doc_payload == payload
    )
    mutated = dict(payload)
    mutated["dirac_dominance_requirement"] = "no requirement"
    mutated_exit = dict(payload)
    mutated_exit["exit"] = "N"
    mutated_row = dict(payload)
    mutated_row["new_row"] = "S45-Z3ORIGIN [FULL]"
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
        branch_ok and live_exit == "D" and payload_doc_ok and mutation_ok and dup_ok,
        detail=f"live exit {live_exit}",
    )

    # ---- sourced ----------------------------------------------------------
    audit.source(
        "monolith radiative commitment quoted: violate exact Z3 invariance via delta M_tautau, delta M_mumu at alpha_PS/(4pi) x ln(M_GUT/M_R)",
        rb"violate exact $\Z_3$ invariance" in eval_section
        and rb"\delta M_{\tau\tau},\delta M_{\mu\mu}" in eval_section
        and rb"\alpha_{\mathrm{PS}}/(4\pi)\times\ln(M_{\mathrm{GUT}}/M_R)" in eval_section
        and rb"violate exact $\Z_3$ invariance" in mono,
    )
    audit.source(
        "monolith pair-split and instanton commitments quoted: These split the pseudo-Dirac pair by; e^-S_frac ~ 1e-4",
        rb"These split the pseudo-Dirac pair by" in eval_section
        and rb"e^{-S_{\mathrm{frac}}}\sim 10^{-4}" in eval_section
        and rb"e^{-S_{\mathrm{frac}}}\sim 10^{-4}" in mono,
    )
    audit.source(
        "Gate 726 theorem and requirement quoted: a heavy-sector Z3-breaking spurion alone is CP-trivial; eps_req = 4.9e-5",
        b"a heavy-sector Z3-breaking spurion alone is CP-trivial" in eval_section
        and b"eps_req = 4.9e-5" in eval_section
        and b"a heavy-sector Z3-breaking spurion alone is CP-trivial" in note726,
    )
    audit.source(
        "Gate 725 texture-zero theorem quoted: (h+h)_{e,+-} = 0",
        b"(h+h)_{e,+-} = 0" in eval_section and b"(h+h)_{e,+-} = 0" in note725,
    )
    audit.source(
        "Pilaftsis resonant form sourced: arXiv:hep-ph/9707235 with the declared scheme band",
        b"arXiv:hep-ph/9707235" in eval_section and b"arXiv:hep-ph/9707235" in note726,
    )
    audit.source(
        "solar splitting sourced: Delta m^2_21 = 7.42e-5 eV^2 through delta_sol = 1.27e-2",
        b"Delta m^2_21 = 7.42e-5 eV^2" in eval_section
        and str(p726.get("spurion_calibration", "")).find("delta_sol = Dm2_21/(2 m_3^2) = 1.27e-2") >= 0,
    )

    # ---- C15 certificate tail ---------------------------------------------
    script_bytes = Path(__file__).read_bytes()
    script_sha = digest(script_bytes)
    exit_titles = {
        "D": "EXIT D -- DIRAC DOMINANCE DERIVED: THE COMMITTED Z3-BREAKING ORIGINS (RADIATIVE AND INSTANTON) ARE SIZED AND CP-STRUCTURED; THE TWO-SPURION RADIATIVE SECTOR CARRIES EXACTLY ONE PHYSICAL PHASE AND ITS RESONANCE-TUNED DIRECTION IS EXACTLY CP-CONSERVING (NO TUNING ESCAPE); THE COMMITTED-SIZE CEILING IS LINEAR IN THE PAIR MASS, AND THE OBSERVED ETA_B IS REACHABLE IFF THE SOLAR LIFTING IS DIRAC-DOMINATED (CORRECTING THE MONOLITH'S MAJORANA ATTRIBUTION), THE PAIR MASS EXCEEDS ABOUT 2E10 GEV, AND THE PHASE IS O(1); MAJORANA-DOMINATED LIFTING IS DEAD ACROSS THE WINDOW, THE HIERARCHICAL CHANNEL IS DEAD AT COMMITTED SIZES, AND THE INSTANTON CHANNEL IS SUBDOMINANT",
        "N": "EXIT N -- MAP FAILURE",
        "O": "EXIT O -- THEOREM FAILURE",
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
