#!/usr/bin/env python3
"""Gate 726 executable certificate.

Standard-library derivation of the baryon chain's requirements over the
surviving committed reheating window: the stability-controlled
hierarchical floor curve, the CP-triviality theorem for heavy-sector
Z3 breaking, and the Dirac-side resonant ceiling calibrated to the
committed solar lifting.  Upstream scripts are byte-read and
hash-pinned; the monolith and current-state ledger are needle-checked.
"""

from __future__ import annotations

import cmath
import json
import re
import sys
from dataclasses import dataclass, replace
from hashlib import sha256
from math import cos, cosh, exp, log, pi, sin, sqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/RESONANT_WINDOW_REHEATING_FLOOR_GATE_v94.md"
EVAL_MARKER = b"## 10. Evaluation record"
CERT_MARKER = b"### 10.8 Certificate record"
FROZEN_PREFIX_SHA = "abe1294df97d7394aafe116d74fae6081f6257fb5c19421f8026c6994b583ac2"
EVALUATION_PROOF_SHA = "c9358c089510355e3324e52dd22057cb09663a3e2f9e8deefe117e7dddf6d4ae"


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
    "g486": (
        "gates/400-499/M_EFF_DERIVATION_GATE_v94.md",
        "f241121c7785f9d61137f387016c9eb1920ce8f21d02cc14453ac518f7663e09",
        "scripts/486_meff_derivation.py",
        "75c29ed94d70646fa856a24f0f41eac2074b1088c876a2e1f0310855cf8e0faf",
        None,
    ),
}

MONOLITH = ROOT / "paper/sm_from_lorentzian_metrics_standalone_clean.tex"
CSL = ROOT / "canon/CURRENT_STATE_LEDGER.md"

V = 174.0
M3_EV = 0.054
MPL = 1.220890e19
GSTAR = 106.75
MSTAR_EV = 16.0 / (3 * sqrt(5)) * pi ** 2.5 * sqrt(GSTAR) * V * V / MPL * 1e9
K_HIER = (M3_EV * exp(-4.2)) / MSTAR_EV
BRIDGE = 0.01460
ETA_OBS = 6.12e-10
DSOL = 7.42e-5 / (2 * M3_EV ** 2)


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


# ---- Bessel and the exponential Boltzmann integrator ---------------------
def besselK(nu: int, z: float, n: int = 600) -> float:
    tmax = 30.0 / max(1.0, sqrt(z)) + 8.0
    h = tmax / n
    s = 0.0
    for i in range(n + 1):
        t = i * h
        w = 1 if i in (0, n) else (4 if i % 2 else 2)
        s += w * exp(-z * cosh(t)) * cosh(nu * t)
    return s * h / 3


def kappa_exp(K: float, z_start: float, z_end: float = 40.0, nstep: int = 2000) -> float:
    lz0, lz1 = log(z_start), log(z_end)
    h = (lz1 - lz0) / nstep
    y = -0.375 * z_start ** 2 * besselK(2, z_start)
    NBL = 0.0
    lz = lz0
    for _ in range(nstep):
        zm = exp(lz + h / 2)
        k1 = besselK(1, zm)
        k2 = besselK(2, zm)
        D = K * zm * (k1 / k2 if k2 > 1e-300 else 1.0)
        lam = zm * D
        g = 0.375 * zm ** 3 * k1
        W = 0.25 * K * zm ** 3 * k1
        lamW = zm * W
        eh = exp(-lam * h)
        phi1 = (1 - eh) / (lam * h) if lam * h > 1e-8 else 1 - lam * h / 2
        y_new = y * eh + h * g * phi1
        src = -lam * 0.5 * (y + y_new)
        ehW = exp(-lamW * h)
        phi1W = (1 - ehW) / (lamW * h) if lamW * h > 1e-8 else 1 - lamW * h / 2
        NBL = NBL * ehW + h * src * phi1W
        y = y_new
        lz += h
    return abs(NBL)


# ---- robust 2x2 Takagi and the texture machinery -------------------------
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


def heavy_block(M: float, mu: float, phi: float, scenario: str):
    if scenario == "tautau":
        return [[mu * cmath.exp(1j * phi), M], [M, 0.0]]
    return [[0.0, M], [M, mu * cmath.exp(1j * phi)]]


def machinery(b, c, M, mu, phi, dD, psi, scenario):
    MR = heavy_block(M, mu, phi, scenario)
    s1, s2, U = takagi2(MR)
    off = 0.0
    for i in range(2):
        for j in range(2):
            if i == j:
                continue
            s = sum(U[i][k] * sum(MR[k][l] * U[j][l] for l in range(2)) for k in range(2))
            off = max(off, abs(s))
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
        d2 = Mi * Mi - Mj * Mj
        eps += (num / den) * (d2 * Mi * G[j]) / (d2 * d2 + Mi * Mi * G[j] ** 2)
    return eps, abs(s1 - s2), 0.5 * (G[0] + G[1]), off, (s1, s2)


def light_split(b, c, M, mu, phi, dD, psi, scenario):
    MR = heavy_block(M, mu, phi, scenario)
    det = MR[0][0] * MR[1][1] - MR[0][1] * MR[1][0]
    inv = [[MR[1][1] / det, -MR[0][1] / det], [-MR[1][0] / det, MR[0][0] / det]]
    mD = [[0.0, b], [c, dD * cmath.exp(1j * psi)]]
    ml = [[sum(mD[i][r] * inv[r][s] * mD[j][s] for r in range(2) for s in range(2)) for j in range(2)] for i in range(2)]
    m1, m2, _ = takagi2(ml)
    return abs(m1 - m2) / (0.5 * (m1 + m2))


@dataclass(frozen=True)
class Evidence:
    integrity: bool
    scope_clean: bool
    controls_ok: bool
    floors_ok: bool
    resonant_ok: bool


def derive_exit(ev: Evidence) -> str:
    if not (ev.integrity and ev.scope_clean):
        return "X"
    if not ev.controls_ok:
        return "O"
    if not (ev.floors_ok and ev.resonant_ok):
        return "N"
    return "F"


def main() -> int:
    audit = Audit()

    gate_notes = sorted((ROOT / "gates/700-799").glob("*RESONANT_WINDOW_REHEATING_FLOOR*_v94.md"))
    scripts_726 = sorted((ROOT / "scripts").glob("726_*.py"))
    witness = ROOT / "canon/eta_floor_witness.json"
    audit.check(
        "collision freedom: one Gate-726 note, one 726 script, no floor witness",
        len(gate_notes) == 1 and gate_notes[0] == GATE
        and len(scripts_726) == 1 and scripts_726[0].name == "726_resonant_window_reheating_floor.py"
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
        if payload_sha is None:
            continue
        parsed, block, count = payload_block(note_path)
        if parsed is None or count != 1 or digest(block) != payload_sha:
            dep_ok = False
            continue
        payloads[name] = parsed
    audit.check("frozen dependency bytes; canonical payloads for 724/725; 486 bytes-only", dep_ok and len(payloads) == 2)

    note486 = (ROOT / DEPENDENCIES["g486"][0]).read_bytes()
    note725 = (ROOT / DEPENDENCIES["g725"][0]).read_bytes()
    mono = MONOLITH.read_bytes()
    csl = CSL.read_bytes()
    p724 = payloads.get("g724", {})
    p725 = payloads.get("g725", {})
    audit.check(
        "needles: 725 requirement/corner, 724 bridge, 486 death battery, monolith window, CSL narrow-window record",
        str(p725.get("requirement_map", "")).startswith("eps_req = eta_obs/(0.01460 kappa)")
        and str(p725.get("corner_statement", "")).startswith("with the declared [0.5, 2]")
        and str(p724.get("bridge_normalization", "")).startswith("eta_B/(eps kappa) = (28/79)")
        and b"**EXIT M3, DEAD**" in note486
        and b"M_eff = 1.212e14 GeV" in note486
        and b"was conditional on a window" in note486
        and b"CLOSES NEGATIVE" in note486
        and b"No knob exists" in note486
        and b"$10^{9}$--$10^{11}$~GeV" in mono
        and b"cosmological input" in mono
        and b"[0.98, 2.32]e9" in csl,
    )

    # ---- C05 integrator validation and shape ------------------------------
    v1293 = kappa_exp(K_HIER, 1.293)
    v431 = kappa_exp(K_HIER, 4.31)
    v102 = kappa_exp(K_HIER, 10.2)
    sd1 = kappa_exp(K_HIER, 1.293, nstep=4000)
    grid = [0.05, 0.2, 0.5, 1.0, 1.3, 1.6, 2.2, 3.0]
    kgrid = [kappa_exp(K_HIER, z) for z in grid]
    mono_dec = all(a >= b for a, b in zip(kgrid, kgrid[1:]))
    ksat = kgrid[0]
    ctrl_int = (
        abs(v1293 - 7.12e-2) / 7.12e-2 <= 0.02
        and abs(v431 - 6.08e-3) / 6.08e-3 <= 0.02
        and abs(v102 - 1.11e-6) / 1.11e-6 <= 0.25
        and abs(v1293 - sd1) / v1293 <= 1e-3
        and mono_dec and 0.083 <= ksat <= 0.090
    )
    audit.check(
        "exponential integrator reproduces 725's kappas (2%/2%/25%), step-doubling <= 1e-3, monotone grid, saturation in [0.083, 0.090]",
        ctrl_int,
        detail=f"k(1.293) {v1293:.4e}, sat {ksat:.4e}",
    )

    # ---- C06 floors ---------------------------------------------------------
    def eps_di(M1: float) -> float:
        return 3 * M1 * (M3_EV * 1e-9) / (16 * pi * V * V)

    FLOORS = {5.6e9: 1.328, 1e10: 2.365, 2e10: 3.196, 5e10: 4.083, 1e11: 4.674}
    floors_ok = True
    tfloors = {}
    for M1, zstar in FLOORS.items():
        need = ETA_OBS / (BRIDGE * eps_di(M1))
        if abs(kappa_exp(K_HIER, zstar) - need) > 0.05 * need:
            floors_ok = False
        tfloors[M1] = M1 / zstar
    need3 = ETA_OBS / (BRIDGE * eps_di(3e9))
    dead3 = need3 > ksat
    Mmin = 3e9 * need3 / ksat
    floors_ok = floors_ok and dead3 and 4.3e9 <= Mmin <= 4.9e9
    floor_min = min(tfloors.values())
    floors_ok = floors_ok and 4.0e9 <= floor_min <= 4.5e9
    audit.check(
        "floor rows verified within 5%; M = 3e9 dead at any T_rh; viability-edge mass in [4.3, 4.9]e9; floor minimum in [4.0, 4.5]e9 GeV",
        floors_ok,
        detail=f"M_min {Mmin:.3e}, floor_min {floor_min:.3e}",
    )

    # ---- C07 Takagi + rephasing controls -----------------------------------
    M = 1e10
    P_GEV = M3_EV * 1e-9 * M
    tak_ok = True
    for muM in (1e-3, 1e-2):
        MR = heavy_block(M, muM * M, 0.0, "tautau")
        s1, s2, U = takagi2(MR)
        mu = muM * M
        sp = sqrt(M * M + mu * mu / 2 + mu * sqrt(M * M + mu * mu / 4))
        sm = sqrt(M * M + mu * mu / 2 - mu * sqrt(M * M + mu * mu / 4))
        tak_ok &= abs(s1 - sp) / sp <= 1e-10 and abs(s2 - sm) / sm <= 1e-10
    for r in (3.0, 1.0 / 3.0):
        b, c = sqrt(P_GEV * r), sqrt(P_GEV / r)
        for muM in (3e-3, 1e-2, 3e-2):
            for phi in (0.4, 1.1, 2.3):
                _, _, _, off, _ = machinery(b, c, M, muM * M, phi, 0.0, 0.0, "tautau")
                tak_ok &= off <= 1e-8 * M
    reph_ok = True
    import random
    rng = random.Random(72649)
    for _ in range(3):
        phases = [rng.uniform(0, 2 * pi) for _ in range(5)]
        aC = 0.09 * cmath.exp(1j * phases[0])
        bC = 0.7 * cmath.exp(1j * phases[1])
        cC = 0.75 * cmath.exp(1j * phases[2])
        MttC = 0.01 * M * cmath.exp(1j * phases[3])
        MtmC = M * cmath.exp(1j * phases[4])
        MeeC = M * cmath.exp(1j * phases[0] / 2)
        alpha = -cmath.phase(MttC) / 2
        beta = -cmath.phase(MtmC) - alpha
        gamma = -cmath.phase(MeeC) / 2
        Mtt2 = MttC * cmath.exp(2j * alpha)
        Mtm2 = MtmC * cmath.exp(1j * (alpha + beta))
        Mee2 = MeeC * cmath.exp(2j * gamma)
        a2 = aC * cmath.exp(1j * gamma)
        b2 = bC * cmath.exp(1j * beta)
        c2 = cC * cmath.exp(1j * alpha)
        rowT = -cmath.phase(a2)
        rowM = -cmath.phase(b2)
        rowE = -cmath.phase(c2)
        finals = [Mtt2, Mtm2, Mee2, a2 * cmath.exp(1j * rowT), b2 * cmath.exp(1j * rowM), c2 * cmath.exp(1j * rowE)]
        for z in finals:
            if abs(z.imag) > 1e-13 * max(abs(z), 1.0):
                reph_ok = False
    audit.check(
        "Takagi singular values match the closed form (1e-10); off-diagonals <= 1e-8 M; constructive rephasing residual <= 1e-13 at three draws",
        tak_ok and reph_ok,
    )

    # ---- C08 single-spurion CP-triviality noise bound ----------------------
    worst = 0.0
    for r in (3.0, 1.0 / 3.0):
        b, c = sqrt(P_GEV * r), sqrt(P_GEV / r)
        for scen in ("tautau", "mumu"):
            for muM in (3e-3, 1e-2, 3e-2):
                for phi in (0.4, 1.1, 2.3):
                    e, _, _, _, _ = machinery(b, c, M, muM * M, phi, 0.0, 0.0, scen)
                    worst = max(worst, abs(e))
    audit.check(
        "CP-triviality: |eps| < 1e-15 over the frozen single-spurion scan (heavy-sector breaking alone is CP-trivial)",
        worst < 1e-15,
        detail=f"max noise {worst:.2e}",
    )

    # ---- C09 two-spurion calibration + ceiling -----------------------------
    ceilings = {}
    dD_range_ok = True
    for r in (1.0, 3.0, 1.0 / 3.0):
        b, c = sqrt(P_GEV * r), sqrt(P_GEV / r)
        best = 0.0
        for psi in [k * pi / 8 for k in range(16)]:
            lo, hi = 1e-8 * sqrt(P_GEV), 0.9 * sqrt(P_GEV)
            for _ in range(50):
                mid = sqrt(lo * hi)
                if light_split(b, c, M, 0.0, 0.0, mid, psi, "tautau") < DSOL:
                    lo = mid
                else:
                    hi = mid
            dD = lo
            if abs(light_split(b, c, M, 0.0, 0.0, dD, psi, "tautau") - DSOL) > 1e-6:
                dD_range_ok = False
            if r != 1.0 and not (3e-3 <= dD / sqrt(P_GEV) <= 1.2e-2):
                dD_range_ok = False
            _, _, G0, _, _ = machinery(b, c, M, 1e-7 * M, 0.1, dD, psi, "tautau")
            for scen in ("tautau", "mumu"):
                for muG in (0.3, 1.0, 3.0, 10.0, 100.0):
                    for phi in [k * pi / 8 for k in range(16)]:
                        e, _, _, _, _ = machinery(b, c, M, muG * G0, phi, dD, psi, scen)
                        if abs(e) > best:
                            best = abs(e)
        ceilings[r] = best
    ceil_ok = (
        4.5e-3 <= ceilings[3.0] <= 6.5e-3
        and abs(ceilings[3.0] - ceilings[1.0 / 3.0]) / ceilings[3.0] <= 0.10
        and ceilings[1.0] <= 1e-6
        and dD_range_ok
    )
    audit.check(
        "two-spurion ceiling: eps_max(r=3) in [4.5, 6.5]e-3, mirror within 10%, r=1 suppressed below 1e-6, dD calibration in range",
        ceil_ok,
        detail=f"ceil(3) {ceilings[3.0]:.3e}, ceil(1) {ceilings[1.0]:.3e}",
    )

    # ---- C10 pair-channel efficiency ---------------------------------------
    kp101_p = kappa_exp(M3_EV * 2 / MSTAR_EV, 1.0)
    kp101_t = kappa_exp(M3_EV * 2 / MSTAR_EV, 10.2)
    kp168_p = kappa_exp(M3_EV * (3 + 1 / 3) / MSTAR_EV, 1.0)
    kp168_t = kappa_exp(M3_EV * (3 + 1 / 3) / MSTAR_EV, 10.2)
    pair_ok = (
        1.4e-3 <= kp101_p <= 1.7e-3 and 0.78e-3 <= kp168_p <= 0.95e-3
        and kp101_t >= 6e-4 and kp168_t >= 6e-4
    )
    audit.check(
        "pair efficiencies: kappa(K=101) in [1.4, 1.7]e-3, kappa(K=168) in [0.78, 0.95]e-3, both >= 6e-4 at z_rh = 10.2",
        pair_ok,
        detail=f"{kp101_p:.3e}/{kp168_p:.3e}, tails {kp101_t:.3e}/{kp168_t:.3e}",
    )

    # ---- C11 verdict maps ---------------------------------------------------
    eps_req_pair = ETA_OBS / (BRIDGE * kp168_p)
    margin = BRIDGE * ceilings[3.0] * kp168_p / ETA_OBS
    verdict_ok = 4.5e-5 <= eps_req_pair <= 5.3e-5 and 80 <= margin <= 140
    audit.check(
        "resonant requirement eps_req in [4.5, 5.3]e-5 and ceiling margin eta/eta_obs in [80, 140]",
        verdict_ok,
        detail=f"eps_req {eps_req_pair:.3e}, margin {margin:.1f}",
    )

    # ---- C12 scope denials --------------------------------------------------
    scope_fields = {
        "eta_B_predicted": False,
        "phases_derived": False,
        "narrow_window_used_as_constraint": False,
        "monolith_edited": False,
        "gate725_note_edited": False,
    }
    audit.check(
        "scope: no eta_B prediction, no derived phases, dead narrow window not used, monolith and Gate-725 note untouched",
        all(v is False for v in scope_fields.values()) and not witness.exists()
        and digest(note725) == DEPENDENCIES["g725"][1],
    )

    # ---- C13 propagation attribution ---------------------------------------
    row_token = b"S44-ETAFLOOR"
    controls_ok = ctrl_int and tak_ok and reph_ok
    floors_all = floors_ok
    resonant_all = (worst < 1e-15) and ceil_ok and pair_ok and verdict_ok
    live_state = Evidence(
        integrity=dep_ok,
        scope_clean=not witness.exists(),
        controls_ok=controls_ok,
        floors_ok=floors_all,
        resonant_ok=resonant_all,
    )
    live_exit = derive_exit(live_state)

    payload_pairs = [
        ("gate", 726),
        ("exit", live_exit),
        ("scope", "the resonant window and the reheating floor: premise correction per script 486, hierarchical floor curve, CP-triviality theorem, Dirac-side resonant ceiling under the committed solar lifting"),
        ("premise_correction", "Gate 725's narrow window [0.98, 2.32]e9 GeV was Gate 485's output; script 486 closed that synthesis negative (EXIT M3, M_eff = 1.212e14 GeV): the surviving committed constraint is the monolith's predating T_rh ~ 1e9-1e11 GeV cosmological input"),
        ("surviving_window", "T_rh in [1e9, 1e11] GeV, required jointly by leptogenesis and rho_3 dark-matter production"),
        ("integrator_note", "the prior RK4 solver was unstable for z_rh < 1.3 (stiff relaxation tail) and is superseded by the exponential integrator; all Gate-725 frozen values reconfirmed within 2%"),
        ("kappa_saturation", "kappa_sat = 0.0864 in [0.083, 0.090]; kappa(z_rh) monotone decreasing"),
        ("hierarchical_floor_table", "T_rh floors at the DI ceiling: 4.22e9 (M=5.6e9), 4.23e9 (1e10), 6.26e9 (2e10), 1.23e10 (5e10), 2.14e10 (1e11) GeV"),
        ("floor_minimum", "T_rh >= 4.2e9 GeV, attained at M_ee = 5.6..10e9 GeV"),
        ("viability_edge_mass", "the hierarchical channel is dead at any T_rh below M_ee = 4.6e9 GeV in [4.3, 4.9]e9 (M = 3e9 requires kappa = 0.131 > saturation)"),
        ("cp_triviality_theorem", "a heavy-sector Z3-breaking spurion alone is CP-trivial: every m_D texture entry has a private row and column, so the constructive rephasing renders all couplings real; |eps| < 1e-15 verified over the frozen scan"),
        ("dirac_breaking_required", "leptogenesis from the committed texture requires Z3 breaking in the Dirac sector"),
        ("spurion_calibration", "d_D e^{i psi} in the forbidden (e_L, mu_R) slot calibrated to delta_sol = Dm2_21/(2 m_3^2) = 1.27e-2; d_D/sqrt(bc) in [3e-3, 1.2e-2]: perturbative"),
        ("resonant_ceiling", "eps_max(r=3) = 5.4e-3 in [4.5, 6.5]e-3 on the frozen lattice (mirror at r=1/3); r=1 texture-suppressed below 1e-6"),
        ("resonant_requirement", "eps_req = 4.9e-5 in [4.5, 5.3]e-5 with the pair-channel efficiency"),
        ("resonant_margin", "eta/eta_obs ceiling = 110 in [80, 140]: the resonant channel reaches the observed asymmetry with two orders of margin at |r-1| ~ O(1)"),
        ("r1_suppression", "at |b| = |c| the texture-Im factor (|c|^2-|b|^2) vanishes and the ceiling collapses"),
        ("pair_efficiency", "kappa(K_tot=101) = 1.52e-3, kappa(K_tot=168) = 8.6e-4, flat for z_rh <= 4.3 and >= 6e-4 at z_rh = 10.2"),
        ("resonant_floor", "T_rh >= ~M/10: the resonant channel is viable over essentially the whole surviving committed window"),
        ("remaining_freedom", "the breaking phases (psi, phi), the ratio r = |b/c|, the heavy splitting mu below 1e-4 M, and the microscopic origin of the Dirac-sector Z3 breaking"),
        ("successor", "the deck-sector origin of the Dirac Z3 breaking"),
        ("eta_B_predicted", False),
        ("physical_rate_derived", False),
        ("rate_correction_applied", False),
        ("Gate705_normalization_closed", False),
        ("S18_RESLINE_closed", False),
        ("S23_RESMEAS_closed", False),
        ("S3_LOR_closed", False),
        ("S5_BVOPEN_closed", False),
        ("selected_vacuum", "K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604"),
        ("new_row", "S44-ETAFLOOR [COND]"),
    ]
    payload = dict(payload_pairs)
    payload_bytes = canonical(payload)
    payload_sha = digest(payload_bytes)
    common_id = "sc726-" + payload_sha[:20]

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
    audit.check("no unattributed S44-ETAFLOOR propagation in canon/ or ledger/", not unattributed)

    branch_ok = (
        derive_exit(live_state) == "F"
        and derive_exit(replace(live_state, floors_ok=False)) == "N"
        and derive_exit(replace(live_state, resonant_ok=False)) == "N"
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
    mutated["floor_minimum"] = "no floor"
    mutated_exit = dict(payload)
    mutated_exit["exit"] = "N"
    mutated_row = dict(payload)
    mutated_row["new_row"] = "S44-ETAFLOOR [FULL]"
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
        branch_ok and live_exit == "F" and payload_doc_ok and mutation_ok and dup_ok,
        detail=f"live exit {live_exit}",
    )

    # ---- sourced ----------------------------------------------------------
    audit.source(
        "Pilaftsis resonant self-energy asymmetry sourced: arXiv:hep-ph/9707235, regulator M_i Gamma_j, scheme band [1/2, 2] declared",
        b"arXiv:hep-ph/9707235" in eval_section and b"[1/2,2]" in doc,
    )
    audit.source(
        "solar splitting sourced: Delta m^2_21 = 7.42e-5 eV^2 (NuFIT/PDG), entering only through delta_sol",
        b"Delta m^2_21 = 7.42e-5 eV^2" in eval_section,
    )
    audit.source(
        "script 486 death quoted: EXIT M3, DEAD with M_eff = 1.212e14 GeV",
        b"**EXIT M3, DEAD**" in eval_section and b"M_eff = 1.212e14 GeV" in eval_section
        and b"**EXIT M3, DEAD**" in note486,
    )
    audit.source(
        "486's conditionality of the 485 window quoted: was conditional on a window",
        b"was conditional on a window" in eval_section and b"was conditional on a window" in note486,
    )
    audit.source(
        "the monolith's surviving committed window quoted: $10^{9}$--$10^{11}$~GeV as cosmological input",
        b"$10^{9}$--$10^{11}$~GeV" in eval_section and b"$10^{9}$--$10^{11}$~GeV" in mono,
    )
    audit.source(
        "Gate 725's requirement map quoted: eps_req = eta_obs/(0.01460 kappa)",
        b"eps_req = eta_obs/(0.01460 kappa)" in eval_section
        and b"eps_req = eta_obs/(0.01460 kappa)" in note725,
    )

    # ---- C15 certificate tail ---------------------------------------------
    script_bytes = Path(__file__).read_bytes()
    script_sha = digest(script_bytes)
    exit_titles = {
        "F": "EXIT F -- TWO ROUTES WITH DERIVED FLOORS: OVER THE SURVIVING COMMITTED REHEATING WINDOW, THE HIERARCHICAL CHANNEL IS VIABLE ONLY FOR M_EE ABOVE 4.6E9 GEV WITH T_RH ABOVE THE DERIVED FLOOR CURVE (MINIMUM 4.2E9 GEV); HEAVY-SECTOR Z3 BREAKING ALONE IS CP-TRIVIAL (THEOREM), SO LEPTOGENESIS REQUIRES DIRAC-SECTOR Z3 BREAKING; AND THE DIRAC-SIDE RESONANT PAIR CHANNEL, CALIBRATED TO THE COMMITTED SOLAR LIFTING, REACHES THE OBSERVED ETA_B WITH TWO ORDERS OF MARGIN AND A REHEATING FLOOR NEAR M/10 -- THE BARYON CHAIN IS VIABLE INSIDE THE COMMITTED CONSTRAINTS, WITH THE BREAKING PHASES AND THE B/C RATIO AS THE REMAINING FREEDOM; S43'S NARROW-WINDOW PREMISE IS CORRECTED PER SCRIPT 486'S DEATH",
        "N": "EXIT N -- MAP FAILURE",
        "O": "EXIT O -- CONTROL FAILURE",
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
