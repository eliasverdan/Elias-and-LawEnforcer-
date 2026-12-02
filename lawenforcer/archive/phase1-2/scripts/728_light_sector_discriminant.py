#!/usr/bin/env python3
"""Gate 728 executable certificate.

Standard-library evaluation of the light-sector discriminant of the
deck-Z3-breaking split: exact degenerate-safe Takagi machinery, the
solar-cap law and its Gate-727 cross-regression, the one-dimensional
correlation-line theorem, the viability and non-discrimination maps
over the Dirac share x_D, the e-slot cap against current reactor
precision, and the one-spurion light-sector echo.  Upstream scripts
are byte-read and hash-pinned; the monolith is needle-checked.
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
GATE = ROOT / "gates/700-799/LIGHT_SECTOR_DISCRIMINANT_GATE_v94.md"
EVAL_MARKER = b"## 10. Evaluation record"
CERT_MARKER = b"### 10.8 Certificate record"
FROZEN_PREFIX_SHA = "745a6ea9822610896168936a435a4157a0fe080a80fa797ac92a1e93e12aaf22"
EVALUATION_PROOF_SHA = "6697d5065ae314c4b8c3d4904ac26684b9a6814faad5831a28bca3b9136462a8"


DEPENDENCIES = {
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
    "g727": (
        "gates/700-799/DECK_Z3_BREAKING_ORIGIN_GATE_v94.md",
        "9d0c2c867278fcff2866fb56b99b44a6be1b5efb69d7fdb7e08313b274e36ad5",
        "scripts/727_deck_z3_breaking_origin.py",
        "e36abd2a1d4b624abf7e73524e4d03b78bf52b37171ca7cf51b5a6f57100bdfa",
        "4a7ca58605c8b3efdf3dc32e94ac8cc22bfd567e1bb58b21cffbf6c696f3c05e",
    ),
}

MONOLITH = ROOT / "paper/sm_from_lorentzian_metrics_standalone_clean.tex"

X_ISO = 8.098e-4
P_PAIR = 0.054
DSOL = 7.42e-5 / (2 * 0.054 ** 2)
S2TH13 = 0.0220
SL = sqrt(2 * S2TH13)
CL = sqrt(1 - SL * SL)
S13SIG = 0.00058
S23SIG = 0.02
ROW8_FLOOR_MEV = 1.59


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


# ---- machinery: degenerate-safe Takagi via the real 6x6 embedding --------
def mmul(A, B):
    n, m, k = len(A), len(B[0]), len(B)
    return [[sum(A[i][t] * B[t][j] for t in range(k)) for j in range(m)] for i in range(n)]


def jacobi_real_sym(H):
    n = len(H)
    A = [row[:] for row in H]
    V = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    for _ in range(80):
        off = max(abs(A[p][q]) for p in range(n) for q in range(p + 1, n))
        if off < 1e-18 * max(abs(A[i][i]) for i in range(n)):
            break
        for p in range(n):
            for q in range(p + 1, n):
                if abs(A[p][q]) < 1e-300:
                    continue
                theta = 0.5 * (A[q][q] - A[p][p]) / A[p][q]
                t = (1.0 if theta >= 0 else -1.0) / (abs(theta) + sqrt(theta * theta + 1.0))
                c = 1.0 / sqrt(t * t + 1.0)
                s = t * c
                for k in range(n):
                    akp, akq = A[k][p], A[k][q]
                    A[k][p] = c * akp - s * akq
                    A[k][q] = s * akp + c * akq
                for k in range(n):
                    apk, aqk = A[p][k], A[q][k]
                    A[p][k] = c * apk - s * aqk
                    A[q][k] = s * apk + c * aqk
                for k in range(n):
                    vkp, vkq = V[k][p], V[k][q]
                    V[k][p] = c * vkp - s * vkq
                    V[k][q] = s * vkp + c * vkq
    return [A[i][i] for i in range(n)], V


def takagi3(M):
    """Complex symmetric 3x3: +sigma eigenvectors of [[X,Y],[Y,-X]] give
    v = u + i w with M v* = sigma v, i.e. M = U diag(sigma) U^T."""
    H = [[0.0] * 6 for _ in range(6)]
    for i in range(3):
        for j in range(3):
            H[i][j] = M[i][j].real
            H[i][3 + j] = M[i][j].imag
            H[3 + i][j] = M[i][j].imag
            H[3 + i][3 + j] = -M[i][j].real
    ev, V = jacobi_real_sym(H)
    idx = sorted(range(6), key=lambda i: ev[i], reverse=True)[:3]
    cols = []
    for i in idx:
        v = [V[k][i] + 1j * V[3 + k][i] for k in range(3)]
        nrm = sqrt(sum(abs(x) ** 2 for x in v))
        v = [x / nrm for x in v]
        cols.append((v, ev[i]))
    return cols


def order_states(cols):
    target = [0.0, 1 / sqrt(2), -1 / sqrt(2)]
    best, bi = -1.0, 0
    for i, (v, mass) in enumerate(cols):
        ov = abs(sum(t * x for t, x in zip(target, v)))
        if ov > best:
            best, bi = ov, i
    others = [i for i in range(3) if i != bi]
    others.sort(key=lambda i: cols[i][1])
    return [others[0], others[1], bi]


def observables(m):
    cols = takagi3(m)
    order = order_states(cols)
    Unu = [[cols[j][0][f] for j in order] for f in range(3)]
    Ul = [[CL, SL, 0.0], [-SL, CL, 0.0], [0.0, 0.0, 1.0]]
    Ult = [[Ul[j][i] for j in range(3)] for i in range(3)]
    U = mmul(Ult, Unu)
    s13sq = abs(U[0][2]) ** 2
    s23sq = abs(U[1][2]) ** 2 / (1 - s13sq)
    ml = mmul(Ult, mmul(m, Ul))
    mbb = abs(ml[0][0])
    sigma = sum(c[1] for c in cols)
    mp1, mp2 = cols[order[1]][1], cols[order[2]][1]
    split = abs(mp1 - mp2) / (0.5 * (mp1 + mp2))
    return s13sq, s23sq, mbb, sigma, split


def nu3_e_content(m):
    cols = takagi3(m)
    order = order_states(cols)
    return abs(cols[order[2]][0][0])


def light_matrix(muM1, phi1, muM2, phi2, dP, psiP, dE, psiE, r=1.0):
    b = sqrt(P_PAIR * r)
    c = sqrt(P_PAIR / r)
    a = sqrt(X_ISO)
    m1 = muM1 * cmath.exp(1j * phi1)
    m2 = muM2 * cmath.exp(1j * phi2)
    det = m1 * m2 - 1.0
    inv = [[m2 / det, -1.0 / det], [-1.0 / det, m1 / det]]
    dPc = dP * cmath.exp(1j * psiP) * sqrt(P_PAIR)
    dEc = dE * cmath.exp(1j * psiE) * sqrt(P_PAIR)
    mD = [[a, dEc, 0.0], [0.0, b, 0.0], [0.0, dPc, c]]
    m = [[0.0] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            v = mD[i][0] * mD[j][0]
            for rr in range(1, 3):
                for ss in range(1, 3):
                    v += mD[i][rr] * inv[rr - 1][ss - 1] * mD[j][ss]
            m[i][j] = v
    return m


def bisect_amp(f, target, hi0=0.5):
    lo, hi = 1e-10, hi0
    if f(hi) < target:
        return None
    for _ in range(60):
        mid = sqrt(lo * hi)
        if f(mid) < target:
            lo = mid
        else:
            hi = mid
    return sqrt(lo * hi)


def config_obs(xD, muA, p1, p2, psiP, rhoE, psiE, r, shape=0.7):
    dcap = 0.5 * DSOL * sqrt(r)
    dP = xD * dcap
    m = light_matrix(muA, p1, shape * muA, p2, dP, psiP, rhoE * dP, psiE, r)
    return observables(m)


def grid_rows(xD, rhoE, r, base, nph=5, shape=0.7):
    s13b, s23b, mbbb, sigb = base
    rows, fails = [], 0
    phis = [2 * pi * (k + 0.37) / nph for k in range(nph)]
    for p1 in phis:
        for p2 in phis:
            for psiP in (phis if xD > 0 else [0.0]):
                for psiE in (phis if rhoE > 0 and xD > 0 else [0.0]):
                    if xD >= 1.0:
                        muA = 0.0
                        ob = config_obs(xD, 0.0, p1, p2, psiP, rhoE, psiE, r, shape)
                        if abs(ob[4] - DSOL) > 0.02 * DSOL:
                            fails += 1
                            continue
                    else:
                        f = lambda mu: config_obs(xD, mu, p1, p2, psiP, rhoE, psiE, r, shape)[4]
                        muA = bisect_amp(f, DSOL, hi0=0.1)
                        if muA is None:
                            fails += 1
                            continue
                        ob = config_obs(xD, muA, p1, p2, psiP, rhoE, psiE, r, shape)
                        if abs(ob[4] - DSOL) > 0.02 * DSOL:
                            fails += 1
                            continue
                    rows.append((ob[0] - s13b, ob[1] - s23b, (ob[2] - mbbb) * 1e3, ob[3] - sigb))
    return rows, fails


def med_abs(rows, k):
    a = sorted(abs(x[k]) for x in rows)
    return a[len(a) // 2]


def max_abs(rows, k):
    return max(abs(x[k]) for x in rows)


@dataclass(frozen=True)
class Evidence:
    integrity: bool
    scope_clean: bool
    machinery_ok: bool
    viability_ok: bool
    discriminates: bool


def derive_exit(ev: Evidence) -> str:
    if not (ev.integrity and ev.scope_clean and ev.machinery_ok):
        return "M"
    if not ev.viability_ok:
        return "B"
    if ev.discriminates:
        return "D2"
    return "S"


def main() -> int:
    audit = Audit()

    gate_notes = sorted((ROOT / "gates/700-799").glob("*LIGHT_SECTOR_DISCRIMINANT*_v94.md"))
    scripts_728 = sorted((ROOT / "scripts").glob("728_*.py"))
    witness = ROOT / "canon/nu_discriminant_witness.json"
    audit.check(
        "collision freedom: one Gate-728 note, one 728 script, no discriminant witness",
        len(gate_notes) == 1 and gate_notes[0] == GATE
        and len(scripts_728) == 1 and scripts_728[0].name == "728_light_sector_discriminant.py"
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
    blocks = {}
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
        blocks[name] = blk
    audit.check("frozen dependency bytes and canonical payloads for three gates", dep_ok and len(payloads) == 3)

    mono = MONOLITH.read_bytes()
    note725 = (ROOT / DEPENDENCIES["g725"][0]).read_bytes()
    note727 = (ROOT / DEPENDENCIES["g727"][0]).read_bytes()
    p726 = payloads.get("g726", {})
    p727 = payloads.get("g727", {})
    audit.check(
        "needles: monolith texture/radiative/split commitments; 727 Dirac-dominance and cap; 726 one-spurion CP-triviality; 725 committed engine inputs",
        rb"prop:MR-texture" in mono
        and rb"eq:mD-texture" in mono
        and rb"\alpha_{\mathrm{PS}}/(4\pi)\times\ln(M_{\mathrm{GUT}}/M_R)" in mono
        and rb"These split the pseudo-Dirac pair by" in mono
        and "x_D >~ 0.7" in str(p727.get("dirac_dominance_requirement", ""))
        and "1.10e-2" in str(p727.get("dirac_cap", ""))
        and str(p726.get("cp_triviality_theorem", "")).startswith(
            "a heavy-sector Z3-breaking spurion alone is CP-trivial")
        and b"m_3 e^-4.2" in blocks.get("g725", b"")
        and b"0.054" in note725,
    )

    # ---- C05 baseline regression + machinery certificate -------------------
    m0 = light_matrix(0, 0, 0, 0, 0, 0, 0, 0)
    cols0 = takagi3(m0)
    s13b, s23b, mbbb, sigb, split0 = observables(m0)
    base = (s13b, s23b, mbbb, sigb)

    def residuals(M):
        cols = takagi3(M)
        U = [[cols[j][0][f] for j in range(3)] for f in range(3)]
        Ud = [[U[j][i].conjugate() for j in range(3)] for i in range(3)]
        Uc = [[U[i][j].conjugate() for j in range(3)] for i in range(3)]
        R = mmul(Ud, mmul(M, Uc))
        off = max(abs(R[i][j]) for i in range(3) for j in range(3) if i != j)
        Ut = [[U[j][i] for j in range(3)] for i in range(3)]
        Rec = mmul(U, mmul([[cols[i][1] if i == j else 0.0 for j in range(3)] for i in range(3)], Ut))
        rec = max(abs(Rec[i][j] - M[i][j]) for i in range(3) for j in range(3))
        Uu = mmul(Ud, U)
        uni = max(abs(Uu[i][j] - (1.0 if i == j else 0.0)) for i in range(3) for j in range(3))
        return off, rec, uni

    off0, rec0, uni0 = residuals(m0)
    mt = light_matrix(2.6e-2, 0.9, 1.8e-2, 1.7, 8e-3, 0.6, 4e-3, 2.1, 1.5)
    offt, rect, unit_ = residuals(mt)
    s23_exact = CL * CL * 0.5 / (1 - S2TH13)
    machinery_ok = (
        abs(s13b - 0.0220) < 1e-6 and abs(s23b - 0.48875) < 2e-5
        and abs(s23b - s23_exact) < 1e-12
        and abs(mbbb / (CL * CL * X_ISO) - 1) < 1e-6
        and abs(sigb - (2 * P_PAIR + X_ISO)) < 1e-9
        and split0 < 1e-12 and off0 < 1e-12
        and offt < 1e-12 and rect < 1e-12 and unit_ < 1e-12
        and rec0 < 1e-12 and uni0 < 1e-12
    )
    audit.check(
        "baseline regression (0.0220 / 0.48875 / c_l^2 X / 2P+X, split 0) and Takagi certificate < 1e-12",
        machinery_ok,
        detail=f"s13 {s13b:.6f}, s23 {s23b:.6f}, mbb {mbbb*1e3:.4f} meV, res {offt:.1e}",
    )

    # ---- C06 cap law + 727 cross-regression --------------------------------
    dcap1 = bisect_amp(lambda d: observables(light_matrix(0, 0, 0, 0, d, 0.7, 0, 0, 1.0))[4], DSOL)
    dcap3 = bisect_amp(lambda d: observables(light_matrix(0, 0, 0, 0, d, 0.7, 0, 0, 3.0))[4], DSOL)
    cap_ok = (
        dcap1 is not None and dcap3 is not None
        and abs(dcap1 / (0.5 * DSOL) - 1) < 1e-3
        and abs(dcap3 / (0.5 * DSOL * sqrt(3)) - 1) < 1e-3
        and abs(dcap1 / 6.3616e-3 - 1) < 1e-3
        and abs(dcap3 / 1.1019e-2 - 1) < 1e-3
        and abs(dcap3 / 1.10e-2 - 1) < 5e-3
    )
    audit.check(
        "cap law d_cap(r) = (delta_sol/2) sqrt(r) within 0.1%; frozen values 6.3616e-3 / 1.1019e-2; Gate-727 committed 1.10e-2 within 0.5%",
        cap_ok,
        detail=f"dcap1 {dcap1:.4e}, dcap3 {dcap3:.4e}",
    )

    # ---- grids -------------------------------------------------------------
    XDS = (0.0, 0.5, 0.7, 0.9, 1.0)
    corr = {}
    fails_total = 0
    counts_ok = True
    for xD in XDS:
        for r in (1.0, 3.0):
            rows, fails = grid_rows(xD, 0.0, r, base)
            corr[(xD, r)] = rows
            fails_total += fails
            counts_ok &= len(rows) == (25 if xD == 0.0 else 125)
    ladder = {}
    RHOS = (0.25, 0.5, 0.75, 1.0, 1.25, 1.5)
    for rhoE in RHOS:
        rows, fails = grid_rows(0.9, rhoE, 1.0, base)
        ladder[rhoE] = rows
        fails_total += fails
        counts_ok &= len(rows) == 625
    shapes = {}
    for shape in (0.3, 1.5):
        rows, fails = grid_rows(0.5, 0.0, 1.0, base, shape=shape)
        shapes[shape] = rows
        fails_total += fails
        counts_ok &= len(rows) == 125
    rthird, fails = grid_rows(0.9, 0.0, 1.0 / 3.0, base)
    fails_total += fails
    counts_ok &= len(rthird) == 125
    audit.check(
        "grid integrity: declared counts (25/125/625), zero calibration failures, accepted splits within 2% of delta_sol",
        counts_ok and fails_total == 0,
        detail=f"fails {fails_total}",
    )

    # ---- C08 correlation line ----------------------------------------------
    R_line = CL * CL / (SL * SL * (1 - s13b) ** 2)
    pooled = [row for rows in corr.values() for row in rows]
    offline = max(abs(d23 - R_line * d13) for d13, d23, _, _ in pooled)
    audit.check(
        "correlation line: R = 22.716 within 0.01; pooled off-line residual < 2e-5 over the 1050 configurations (the registration's '1000' undercounted the two x_D = 0 grids)",
        abs(R_line - 22.716) < 0.01 and len(pooled) == 1050 and offline < 2e-5,
        detail=f"R {R_line:.4f}, offline {offline:.2e}, n {len(pooled)}",
    )

    # ---- C09 median ladder + non-discrimination ----------------------------
    MED23_FROZEN = (1.10e-3, 1.83e-3, 2.35e-3, 2.89e-3, 3.18e-3)
    med23 = [med_abs(corr[(xD, 1.0)], 1) for xD in XDS]
    med13 = [med_abs(corr[(xD, 1.0)], 0) for xD in XDS]
    ladder_ok = all(abs(m / f - 1) < 0.02 for m, f in zip(med23, MED23_FROZEN))
    mono_ok = all(med23[i] < med23[i + 1] for i in range(4))
    sep13 = med13[3] - med13[0]
    sep23 = med23[3] - med23[0]
    sep_ok = (
        abs(sep13 / 7.90e-5 - 1) < 0.02 and abs(sep23 / 1.79e-3 - 1) < 0.02
        and sep13 < 0.15 * S13SIG and sep23 < 0.15 * S23SIG
    )
    audit.check(
        "median ladder matches frozen values (2%), strictly increasing; separations 7.90e-5 / 1.79e-3 below 0.15 sigma: non-discrimination",
        ladder_ok and mono_ok and sep_ok,
        detail=f"sep13 {sep13:.3e} ({sep13/S13SIG:.3f} sig), sep23 {sep23:.3e} ({sep23/S23SIG:.3f} sig)",
    )

    # ---- C10 viability ------------------------------------------------------
    gmax13 = max(abs(row[0]) for row in pooled)
    gmax23 = max(abs(row[1]) for row in pooled)
    viability_ok = (
        abs(gmax13 / 8.72e-4 - 1) < 0.02 and abs(gmax23 / 1.98e-2 - 1) < 0.02
        and gmax13 < 3 * S13SIG and gmax23 < 3 * S23SIG
    )
    audit.check(
        "viability: pooled maxima 8.72e-4 (1.50 sigma13) and 1.98e-2 (0.99 sigma23), both below 3 sigma at every share",
        viability_ok,
        detail=f"max13 {gmax13:.3e} ({gmax13/S13SIG:.2f} sig), max23 {gmax23:.3e} ({gmax23/S23SIG:.2f} sig)",
    )

    # ---- C11 rho_E ladder ---------------------------------------------------
    MEDL_FROZEN = (0.32, 0.68, 1.04, 1.41, 1.78, 2.11)
    MAXL_FROZEN = (2.02, 2.54, 3.07, 3.60, 4.13, 4.67)
    medl = [med_abs(ladder[rho], 0) / S13SIG for rho in RHOS]
    maxl = [max_abs(ladder[rho], 0) / S13SIG for rho in RHOS]
    ladder2_ok = (
        all(abs(m - f) < 0.05 for m, f in zip(medl, MEDL_FROZEN))
        and all(abs(m - f) < 0.05 for m, f in zip(maxl, MAXL_FROZEN))
        and all(medl[i] < medl[i + 1] for i in range(5))
        and all(maxl[i] < maxl[i + 1] for i in range(5))
        and maxl[1] < 3.0 < maxl[2]
    )
    audit.check(
        "rho_E ladder: twelve frozen sigma-ratios within 0.05, strictly increasing; worst-phase 3-sigma crossing between rho_E = 0.5 and 0.75",
        ladder2_ok,
        detail=f"med {['%.2f' % m for m in medl]}, max {['%.2f' % m for m in maxl]}",
    )

    # ---- C12 one-spurion echo + block-diagonality ---------------------------
    # magnitudes only: the single removable phase flips the SIGN of the
    # common pair rotation (a two-point +/- orbit in signed shifts)
    spread = 0.0
    for k in range(2):
        vals1 = sorted(abs(row[k]) for row in corr[(1.0, 1.0)])
        vals3 = sorted(abs(row[k]) for row in corr[(1.0, 3.0)])
        spread = max(spread, vals1[-1] - vals1[0], vals3[-1] - vals3[0],
                     abs(vals1[0] - vals3[0]))
    e0 = max(
        nu3_e_content(light_matrix(2e-2, p1, 1.4e-2, p2, 5e-3, ps, 0.0, 0.0))
        for p1, p2, ps in ((0.9, 1.7, 0.6), (2.2, 0.4, 2.8), (0.3, 2.9, 1.4))
    )
    e1 = max(
        nu3_e_content(light_matrix(2e-2, p1, 1.4e-2, p2, 5e-3, ps, 5e-3, pe))
        for p1, p2, ps, pe in ((0.9, 1.7, 0.6, 2.1), (2.2, 0.4, 2.8, 0.9), (0.3, 2.9, 1.4, 0.2))
    )
    rel_spread = spread / med_abs(corr[(1.0, 1.0)], 1)
    audit.check(
        "one-spurion echo: x_D = 1 shift-magnitude collapse first-order-exact (spread < 2e-6 absolute, < 1e-3 relative; the O(delta_sol^2) tail carries the residual phase dependence; signed shifts form the +/- orbit of the removable phase); block-diagonality: |U_e3| < 1e-10 at rho_E = 0 and > 1e-3 with the e-bridge",
        spread < 2e-6 and rel_spread < 1e-3 and e0 < 1e-10 and e1 > 1e-3,
        detail=f"spread {spread:.1e} ({rel_spread:.1e} rel), e0 {e0:.1e}, e1 {e1:.2e}",
    )

    # ---- C13 shape/r stability + dead channels ------------------------------
    ref23 = med23[1]
    shape_ok = True
    for shape, rows in shapes.items():
        ratio = med_abs(rows, 1) / ref23
        shape_ok &= 1 / 2.5 < ratio < 2.5
        shape_ok &= max_abs(rows, 0) < 3 * S13SIG and max_abs(rows, 1) < 3 * S23SIG
    ratio_r = med_abs(rthird, 1) / med23[3]
    shape_ok &= 1 / 2.5 < ratio_r < 2.5
    shape_ok &= max_abs(rthird, 0) < 3 * S13SIG and max_abs(rthird, 1) < 3 * S23SIG
    # dead channels: the frozen 0.088 meV is the committed-shape (0.7)
    # x_D map; shape freedom and the e-slot ladder stretch the reach --
    # recorded separately, all far below meV-scale sensitivity
    gmaxbb = max(abs(row[2]) for row in pooled)
    extra_rows = [row for rows in shapes.values() for row in rows] + rthird \
        + [row for rows in ladder.values() for row in rows]
    reachbb = max(abs(row[2]) for row in extra_rows)
    gmaxsg = max(abs(row[3]) for row in pooled + extra_rows)
    floor_ratio = (mbbb * 1e3) / ROW8_FLOOR_MEV
    dead_ok = (gmaxbb < 0.1 and reachbb < 0.15 and gmaxsg < 2e-4
               and abs(floor_ratio - 0.487) < 0.01)
    audit.check(
        "shape/r stability (factor 2.5, viable) and dead channels: committed-shape x_D map |d m_bb| < 0.1 meV; shape/e-slot reach < 0.15 meV; |d Sigma| < 2e-4 eV; baseline m_bb at 0.487 of the row-8 floor",
        shape_ok and dead_ok,
        detail=f"maxbb {gmaxbb:.3f} meV, reach {reachbb:.3f} meV, maxsg {gmaxsg:.2e} eV, floor {floor_ratio:.3f}",
    )

    # ---- C14 scope, attribution, exit logic ---------------------------------
    live_state = Evidence(
        integrity=dep_ok,
        scope_clean=not witness.exists(),
        machinery_ok=machinery_ok and cap_ok,
        viability_ok=viability_ok and shape_ok,
        discriminates=(sep13 >= S13SIG or sep23 >= S23SIG),
    )
    live_exit = derive_exit(live_state)

    payload_pairs = [
        ("gate", 728),
        ("exit", live_exit),
        ("scope", "the light-sector discriminant of the deck-Z3-breaking split: viability, non-discrimination, the correlation-line signature and the e-slot cap over the Dirac share x_D"),
        ("baseline_values", "s2_13 = 0.0220, s2_23 = 0.48875, m_bb = c_l^2 X_iso = 0.7742 meV, Sigma = 2 P_pair + X_iso = 0.1088 eV"),
        ("takagi_machinery", "degenerate-safe Takagi via the real 6x6 embedding [[X, Y],[Y, -X]]: M v* = sigma v exactly, residuals < 1e-12, no regulator at the exactly degenerate baseline pair"),
        ("cap_law", "the solar cap on the pair-slot Dirac spurion obeys d_cap(r) = (delta_sol/2) sqrt(r): 6.3616e-3 at r = 1, 1.1019e-2 at r = 3, matching Gate 727's committed 1.10e-2 within 0.5%"),
        ("correlation_line", "at rho_E = 0 the angle response is one-dimensional: d s2_23 / d s2_13 = c_l^2/(s_l^2 (1 - s2_13)^2) = 22.72, max off-line residual 1.8e-5 over 1050 calibrated configurations across x_D and r"),
        ("committed_signature", "any observed angle-pair displacement off the correlation line implies an e-row Dirac image (rho_E != 0): at rho_E = 0 the light matrix is exactly block-diagonal and the e-bridge m[e,tau] = d_E c e^{i psi_E} is the unique line-breaking mechanism"),
        ("viability", "every committed share of the solar lifting is experimentally viable: pooled maxima 8.7e-4 in s2_13 (1.50 sigma) and 2.0e-2 in s2_23 (0.99 sigma); nothing reaches 3 sigma at any x_D"),
        ("nondiscrimination", "median separations (x_D = 0.9 vs 0): 7.9e-5 in s2_13 (0.14 sigma) and 1.8e-3 in s2_23 (0.09 sigma): the light sector is silent on the Dirac share at current precision"),
        ("required_precision", "discriminating x_D needs sigma(s2_13) ~ 7.9e-5 (7x beyond current 5.8e-4) or sigma(s2_23) ~ 1.8e-3 (11x beyond current 2e-2)"),
        ("e_slot_cap", "the one current-data handle: at x_D = 0.9 the democratic Dirac image (rho_E = 1) shifts theta13 by 1.41 sigma at median and 3.60 sigma at worst phases; the worst-phase 3-sigma crossing sits between rho_E = 0.5 and 0.75"),
        ("one_spurion_echo", "at x_D = 1 all 125 phase configurations collapse to one shift magnitude at first order (spread 9e-7 absolute, 3e-4 relative, from the O(delta_sol^2) tail; r-independent; signed shifts form the two-point +/- orbit of the single removable phase): the light-sector echo of Gate 726's one-spurion CP-triviality"),
        ("dead_channels", "over the committed-shape x_D map m_bb moves by at most 0.088 meV and Sigma by at most 1.0e-4 eV: both dead for x_D; shape freedom and the e-slot ladder stretch the m_bb reach to at most 0.15 meV, still dead; the baseline m_bb sits at 0.487 of row-8's scan support floor (different provenance, context only)"),
        ("stability", "conclusions stable across mu2/mu1 in {0.3, 0.7, 1.5} and r in {1/3, 1, 3}: medians within a factor 2.5, every grid viable"),
        ("experimental_inputs", "sigma(s2_13) = 5.8e-4 and sigma(s2_23) = 2e-2, registered external inputs"),
        ("remaining_freedom", "x_D itself (light-sector-unmeasurable; the microscopic radiative Dirac-image coefficient remains the named successor), the physical phase, b/c"),
        ("eta_B_predicted", False),
        ("xD_derived", False),
        ("xD_measured", False),
        ("phase_derived", False),
        ("monolith_edited", False),
        ("S18_RESLINE_closed", False),
        ("S23_RESMEAS_closed", False),
        ("S3_LOR_closed", False),
        ("S5_BVOPEN_closed", False),
        ("selected_vacuum", "K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604"),
        ("new_row", "S46-NUDISCRIM [COND]"),
    ]
    payload = dict(payload_pairs)
    payload_bytes = canonical(payload)
    payload_sha = digest(payload_bytes)
    common_id = "sc728-" + payload_sha[:20]

    row_token = b"S46-NUDISCRIM"
    id_token = common_id.encode("ascii")
    unattributed = False
    for base_dir in (ROOT / "canon", ROOT / "ledger"):
        if not base_dir.exists():
            continue
        for path in sorted(base_dir.rglob("*")):
            if not path.is_file():
                continue
            data = path.read_bytes()
            if row_token in data and id_token not in data:
                unattributed = True
    branch_ok = (
        derive_exit(live_state) == "S"
        and derive_exit(replace(live_state, viability_ok=False)) == "B"
        and derive_exit(replace(live_state, discriminates=True)) == "D2"
        and derive_exit(replace(live_state, machinery_ok=False)) == "M"
        and derive_exit(replace(live_state, integrity=False)) == "M"
        and derive_exit(replace(live_state, scope_clean=False)) == "M"
    )
    doc_payload, doc_block, block_count = payload_block(GATE)
    payload_doc_ok = (
        block_count == 1 and doc_block is not None
        and doc_block == payload_bytes and doc_payload == payload
    )
    mutated = dict(payload)
    mutated["nondiscrimination"] = "the light sector measures x_D"
    mutated_exit = dict(payload)
    mutated_exit["exit"] = "B"
    mutated_row = dict(payload)
    mutated_row["new_row"] = "S46-NUDISCRIM [FULL]"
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
    scope_fields = {
        "eta_B_predicted": payload["eta_B_predicted"],
        "xD_derived": payload["xD_derived"],
        "xD_measured": payload["xD_measured"],
        "phase_derived": payload["phase_derived"],
        "monolith_edited": payload["monolith_edited"],
    }
    audit.check(
        "scope denials, attribution-conditional propagation, exit branches, unique doc payload, mutations and duplicates rejected",
        all(v is False for v in scope_fields.values()) and not unattributed
        and branch_ok and live_exit == "S" and payload_doc_ok and mutation_ok and dup_ok,
        detail=f"live exit {live_exit}",
    )

    # ---- sourced ----------------------------------------------------------
    audit.source(
        "monolith texture commitment quoted: prop:MR-texture and eq:mD-texture",
        b"prop:MR-texture" in eval_section and b"eq:mD-texture" in eval_section
        and rb"prop:MR-texture" in mono and rb"eq:mD-texture" in mono,
    )
    audit.source(
        "monolith radiative origin quoted: alpha_PS/(4pi) x ln(M_GUT/M_R)",
        rb"\alpha_{\mathrm{PS}}/(4\pi)\times\ln(M_{\mathrm{GUT}}/M_R)" in eval_section
        and rb"\alpha_{\mathrm{PS}}/(4\pi)\times\ln(M_{\mathrm{GUT}}/M_R)" in mono,
    )
    audit.source(
        "monolith split sizing quoted: These split the pseudo-Dirac pair by",
        rb"These split the pseudo-Dirac pair by" in eval_section
        and rb"These split the pseudo-Dirac pair by" in mono,
    )
    audit.source(
        "Gate 727 Dirac-dominance and committed cap quoted: x_D >~ 0.7; 1.10e-2",
        b"x_D >~ 0.7" in eval_section and b"1.10e-2" in eval_section
        and b"x_D >~ 0.7" in note727 and b"1.10e-2" in note727,
    )
    audit.source(
        "Gate 725 committed engine inputs quoted: m_3 e^-4.2; 0.054",
        b"m_3 e^-4.2" in eval_section and b"0.054" in eval_section
        and b"m_3 e^-4.2" in note725 and b"0.054" in note725,
    )
    pledger = (ROOT / "canon/PREDICTIONS_LEDGER_v94.md").read_bytes()
    audit.source(
        "PREDICTIONS_LEDGER row-8 scan support anchored: 0.00159; 0.00506",
        b"0.00159" in eval_section and b"0.00506" in eval_section
        and b"0.00159" in pledger and b"0.00506" in pledger,
    )

    # ---- C15 certificate tail ---------------------------------------------
    script_bytes = Path(__file__).read_bytes()
    script_sha = digest(script_bytes)
    exit_titles = {
        "S": "EXIT S -- SILENT BUT STRUCTURED: THE LIGHT SECTOR IS SILENT ON THE DIRAC SHARE BUT STRUCTURED ABOUT IT: EVERY COMMITTED SHARE OF THE SOLAR LIFTING IS EXPERIMENTALLY VIABLE (NOTHING REACHES 3 SIGMA), THE SHARE IS UNMEASURABLE AT CURRENT PRECISION (MEDIAN SEPARATIONS BELOW 0.15 SIGMA; DISCRIMINATION NEEDS 7X IN THETA13 OR 11X IN THETA23), THE ANGLE RESPONSE IS ONE-DIMENSIONAL (THE COMMITTED CORRELATION LINE WITH SLOPE 22.7 -- ANY OFF-LINE DISPLACEMENT IMPLIES AN E-ROW DIRAC IMAGE), AND THE ONE CURRENT-DATA HANDLE IS THE E-SLOT: THE DEMOCRATIC DIRAC IMAGE REACHES 3.6 SIGMA IN THETA13 AT WORST PHASES, WITH THE 3-SIGMA CROSSING BETWEEN RHO_E = 0.5 AND 0.75",
        "B": "EXIT B -- SHARE EXCLUDED",
        "D2": "EXIT D2 -- DATA DISCRIMINATE",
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
    return 0 if final_exit != "M" else 1


if __name__ == "__main__":
    sys.exit(main())
