#!/usr/bin/env python3
"""Gate 729 executable certificate.

Standard-library evaluation of the microscopic coefficients of the
radiative deck-Z3 breaking: the committed charge algebra and
forbidden-slot enumeration, the one-loop coefficient table in exact
group-theory fractions, the derived one-phase theorem with its
Z3-orbit conserving locus and resonance-CP coincidence, the b = c
CP-death theorem, the derived shares and in-band consistency, and the
resonant-epsilon verdict of the derived configuration against Gate
726's requirement.  Upstream scripts are byte-read and hash-pinned;
the monolith is needle-checked.
"""

from __future__ import annotations

import cmath
import json
import re
import sys
from dataclasses import dataclass, replace
from fractions import Fraction as F
from hashlib import sha256
from math import pi, sqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/RADIATIVE_DIRAC_IMAGE_COEFFICIENT_GATE_v94.md"
EVAL_MARKER = b"## 10. Evaluation record"
CERT_MARKER = b"### 10.8 Certificate record"
FROZEN_PREFIX_SHA = "f85b4fe7848ca1063d6e0a793431e77e06e92a3b74c68977873b6b4150356b5c"
EVALUATION_PROOF_SHA = "ecba5d832e70bb8c1bfacc4874c159dd0a8ccbb2f85990e7d3f41397e67a1b21"


DEPENDENCIES = {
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
    "g728": (
        "gates/700-799/LIGHT_SECTOR_DISCRIMINANT_GATE_v94.md",
        "b07e44041943f19c0b326f72ee2403b251a06f6d3d9919001f5e90fd78a90795",
        "scripts/728_light_sector_discriminant.py",
        "8e260528f04eace4d4d4af86954634437bff31dd7af5ce7e22a9e7ecaf31ce47",
        "206bf2d572446de22245d9522e766cd8755426d9a53285d0eaf5bf31e4dfe689",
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
V_EW = 174.0
EPS_REQ = 4.895e-5
RHO_BAND = (0.5e-2, 5e-2)
ABC_A = sqrt(X_ISO / P_PAIR)

CL_ = F(21, 8)
CN_ = F(21, 8)
Q2N = F(5, 8)
V4 = F(15, 8)

QL = {"e": 2, "mu": 1, "tau": 0}
QR = {"E": 0, "P1": 1, "P2": 2}
TREE_D = {("e", "E"): "a", ("mu", "P1"): "b", ("tau", "P2"): "c"}
TREE_M = {("P1", "P2"): "M", ("E", "E"): "Mee"}
LN = ["e", "mu", "tau"]
RN = ["E", "P1", "P2"]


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


# ---- machinery: degenerate-safe Takagi (Gate 728, verbatim) --------------
def mmul(A, B):
    n, m, k = len(A), len(B[0]), len(B)
    return [[sum(A[i][t] * B[t][j] for t in range(k)) for j in range(m)] for i in range(n)]


def jacobi_real_sym(H):
    n = len(H)
    A = [row[:] for row in H]
    Vv = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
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
                    vkp, vkq = Vv[k][p], Vv[k][q]
                    Vv[k][p] = c * vkp - s * vkq
                    Vv[k][q] = s * vkp + c * vkq
    return [A[i][i] for i in range(n)], Vv


def takagi3(M):
    H = [[0.0] * 6 for _ in range(6)]
    for i in range(3):
        for j in range(3):
            H[i][j] = M[i][j].real
            H[i][3 + j] = M[i][j].imag
            H[3 + i][j] = M[i][j].imag
            H[3 + i][3 + j] = -M[i][j].real
    ev, Vv = jacobi_real_sym(H)
    idx = sorted(range(6), key=lambda i: ev[i], reverse=True)[:3]
    cols = []
    for i in idx:
        v = [Vv[k][i] + 1j * Vv[3 + k][i] for k in range(3)]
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


# ---- charge algebra and path enumeration ---------------------------------
def deficit_D(i, j):
    return (2 - QL[i] - QR[j]) % 3


def deficit_M(j, k):
    return (0 - QR[j] - QR[k]) % 3


def dphase(deficit):
    return +1 if deficit == 2 else -1


DIRAC_FORB = [(i, j) for i in LN for j in RN if deficit_D(i, j) != 0]
MAJ_FORB = sorted({tuple(sorted((j, k))) for j in RN for k in RN if deficit_M(j, k) != 0})


def paths_MR(j, k):
    coeff = {}
    for x in RN:
        if x == j:
            continue
        s = TREE_M.get(tuple(sorted((x, k))))
        if s:
            coeff[s] = coeff.get(s, F(0)) + F(1, 2) * CN_
    for x in RN:
        if x == k:
            continue
        s = TREE_M.get(tuple(sorted((j, x))))
        if s:
            coeff[s] = coeff.get(s, F(0)) + F(1, 2) * CN_
    for x in RN:
        for y in RN:
            s = TREE_M.get(tuple(sorted((x, y))))
            if not s:
                continue
            if (QR[j] - QR[x]) % 3 == 0 or (QR[k] - QR[y]) % 3 == 0:
                continue
            coeff[s] = coeff.get(s, F(0)) + Q2N
    return coeff


def paths_mD_split(i, j):
    dz = {}
    vx = {}
    for x in LN:
        if x == i:
            continue
        s = TREE_D.get((x, j))
        if s:
            dz[s] = dz.get(s, F(0)) + F(1, 2) * CL_
    for y in RN:
        if y == j:
            continue
        s = TREE_D.get((i, y))
        if s:
            dz[s] = dz.get(s, F(0)) + F(1, 2) * CN_
    for x in LN:
        for y in RN:
            s = TREE_D.get((x, y))
            if not s:
                continue
            if (QL[i] - QL[x]) % 3 == 0 or (QR[j] - QR[y]) % 3 == 0:
                continue
            vx[s] = vx.get(s, F(0)) + V4
    return dz, vx


MR_COEF = {slot: paths_MR(*slot) for slot in MAJ_FORB}
MD_SPLIT = {slot: paths_mD_split(*slot) for slot in DIRAC_FORB}


def sym_val(sym, r):
    if sym == "a":
        return ABC_A
    if sym == "b":
        return sqrt(r)
    if sym == "c":
        return 1 / sqrt(r)
    return 1.0


def build(u, phi, r, sv, dirac_on=True, maj_on=True, drop_EP=False):
    MR = [[0.0 + 0j] * 3 for _ in range(3)]
    MR[0][0] = 1.0
    MR[1][2] = MR[2][1] = 1.0
    if maj_on:
        for (j, k), coeff in MR_COEF.items():
            if drop_EP and "E" in (j, k):
                continue
            s = dphase(deficit_M(j, k))
            val = sum(float(fr) * sym_val(sym, r) for sym, fr in coeff.items())
            z = u * val * cmath.exp(1j * s * phi)
            ja, ka = RN.index(j), RN.index(k)
            if ja == ka:
                MR[ja][ja] += z
            else:
                MR[ja][ka] += z
                MR[ka][ja] += z
    mD = [[0.0 + 0j] * 3 for _ in range(3)]
    for (i, j), sym in TREE_D.items():
        mD[LN.index(i)][RN.index(j)] = sym_val(sym, r)
    if dirac_on:
        for (i, j), (dz, vx) in MD_SPLIT.items():
            s = dphase(deficit_D(i, j))
            val = sum(float(fr) * sym_val(sym, r) for sym, fr in dz.items())
            val += sv * sum(float(fr) * sym_val(sym, r) for sym, fr in vx.items())
            mD[LN.index(i)][RN.index(j)] += u * val * cmath.exp(1j * s * phi)
    return MR, mD


def inv3(A):
    a, b, c = A[0]
    d, e, f = A[1]
    g, h, i = A[2]
    det = a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
    return [[(e * i - f * h) / det, (c * h - b * i) / det, (b * f - c * e) / det],
            [(f * g - d * i) / det, (a * i - c * g) / det, (c * d - a * f) / det],
            [(d * h - e * g) / det, (b * g - a * h) / det, (a * e - b * d) / det]]


def light(u, phi, r, sv, dirac_on=True, maj_on=True):
    MR, mD = build(u, phi, r, sv, dirac_on, maj_on)
    Minv = inv3(MR)
    return [[P_PAIR * sum(mD[i][x] * Minv[x][y] * mD[j][y] for x in range(3) for y in range(3))
             for j in range(3)] for i in range(3)]


def bisect_amp(f, target, hi0=0.05):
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


def split_at(u, phi, r, sv):
    return observables(light(u, phi, r, sv))[4]


def eps_scheme(M, u, phi, r, sv, kG=1.0, drop_EP=False):
    MR_u, mD_u = build(u, phi, r, sv, drop_EP=drop_EP)
    MR = [[MR_u[i][j] * M for j in range(3)] for i in range(3)]
    scale = sqrt(P_PAIR * 1e-9 * M)
    mD = [[mD_u[i][j] * scale for j in range(3)] for i in range(3)]
    cols = takagi3(MR)
    U = [[cols[j][0][f] for j in range(3)] for f in range(3)]
    h = [[sum(mD[f][x] * U[x][k].conjugate() for x in range(3)) for k in range(3)] for f in range(3)]
    hh = [[sum(h[f][i].conjugate() * h[f][j] for f in range(3)) for j in range(3)] for i in range(3)]
    Ms = [cols[k][1] for k in range(3)]
    G = [kG * hh[k][k].real * Ms[k] / (8 * pi) / V_EW / V_EW for k in range(3)]
    eps_k = [0.0] * 3
    for i in range(3):
        for j in range(3):
            if i == j:
                continue
            num = ((hh[i][j] / V_EW / V_EW) ** 2).imag
            den = (hh[i][i].real / V_EW / V_EW) * (hh[j][j].real / V_EW / V_EW)
            d2v = Ms[i] * Ms[i] - Ms[j] * Ms[j]
            eps_k[i] += (num / den) * (d2v * Ms[i] * G[j]) / (d2v * d2v + Ms[i] * Ms[i] * G[j] ** 2)
    return max(abs(e) for e in eps_k), Ms


@dataclass(frozen=True)
class Evidence:
    integrity: bool
    scope_clean: bool
    machinery_ok: bool
    cp_alive: bool
    window_ok: bool


def derive_exit(ev: Evidence) -> str:
    if not (ev.integrity and ev.scope_clean and ev.machinery_ok):
        return "M"
    if not ev.cp_alive:
        return "K"
    if not ev.window_ok:
        return "W"
    return "V"


def main() -> int:
    audit = Audit()

    gate_notes = sorted((ROOT / "gates/700-799").glob("*RADIATIVE_DIRAC_IMAGE*_v94.md"))
    scripts_729 = sorted((ROOT / "scripts").glob("729_*.py"))
    witness = ROOT / "canon/dirac_image_witness.json"
    audit.check(
        "collision freedom: one Gate-729 note, one 729 script, no image witness",
        len(gate_notes) == 1 and gate_notes[0] == GATE
        and len(scripts_729) == 1 and scripts_729[0].name == "729_radiative_dirac_image_coefficient.py"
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
    note728 = (ROOT / DEPENDENCIES["g728"][0]).read_bytes()
    p726 = payloads.get("g726", {})
    p727 = payloads.get("g727", {})
    audit.check(
        "needles: monolith charge-scan/m_D rule/radiative/tree-ratio; 727 requirement and cap; 726 eps_req; 728 engine inputs",
        rb"$(1+2)=0$~\checkmark" in mono
        and rb"eq:MR-texture" in mono
        and rb"q_i + q_j \equiv 2\pmod{3}" in mono
        and rb"eq:mD-texture" in mono
        and rb"virtual exchange of massive" in mono
        and rb"\alpha_{\mathrm{PS}}/(4\pi)\times\ln(M_{\mathrm{GUT}}/M_R)" in mono
        and rb"ratio is $1$ exactly" in mono
        and "x_D >~ 0.7" in str(p727.get("dirac_dominance_requirement", ""))
        and "1.10e-2" in str(p727.get("dirac_cap", ""))
        and str(p726.get("resonant_requirement", "")).startswith("eps_req = 4.9e-5")
        and b"X_iso = 8.098e-4 eV" in note728
        and b"P_pair = 0.054 eV" in note728,
    )

    # ---- C05 charge algebra -------------------------------------------------
    FROZEN_DIRAC = {("e", "P1"): 2, ("e", "P2"): 1, ("mu", "E"): 1,
                    ("mu", "P2"): 2, ("tau", "E"): 2, ("tau", "P1"): 1}
    FROZEN_MAJ = {("E", "P1"): 2, ("E", "P2"): 1, ("P1", "P1"): 1, ("P2", "P2"): 2}
    tree_ok = (deficit_D("e", "E") == 0 and deficit_D("mu", "P1") == 0
               and deficit_D("tau", "P2") == 0 and deficit_M("P1", "P2") == 0
               and deficit_M("E", "E") == 0)
    algebra_ok = (
        {s: deficit_D(*s) for s in DIRAC_FORB} == FROZEN_DIRAC
        and {s: deficit_M(*s) for s in MAJ_FORB} == FROZEN_MAJ
        and tree_ok and len(DIRAC_FORB) == 6 and len(MAJ_FORB) == 4
    )
    audit.check(
        "charge algebra: six forbidden Dirac slots and four forbidden Majorana slots with the frozen deficits; tree slots allowed",
        algebra_ok,
    )

    # ---- C06 coefficient table ----------------------------------------------
    coef_ok = True
    for slot in (("P1", "P1"), ("P2", "P2")):
        coef_ok &= MR_COEF[slot] == {"M": F(21, 8), "Mee": F(5, 8)}
    for slot in (("E", "P1"), ("E", "P2")):
        coef_ok &= MR_COEF[slot] == {"M": F(31, 16), "Mee": F(21, 16)}
    for slot, coeff in MR_COEF.items():
        coef_ok &= sum(coeff.values()) == F(13, 4)
    for (i, j), (dz, vx) in MD_SPLIT.items():
        coef_ok &= sorted(dz.values()) == [F(21, 16), F(21, 16)]
        coef_ok &= list(vx.values()) == [F(15, 8)]
    coef_ok &= MD_SPLIT[("tau", "P1")][0] == {"b": F(21, 16), "c": F(21, 16)}
    coef_ok &= MD_SPLIT[("tau", "P1")][1] == {"a": F(15, 8)}
    coef_ok &= MD_SPLIT[("e", "P1")][0] == {"a": F(21, 16), "b": F(21, 16)}
    coef_ok &= MD_SPLIT[("e", "P1")][1] == {"c": F(15, 8)}
    audit.check(
        "coefficient table: heavy slots 21/8+5/8 and 31/16+21/16 (all 13/4); Dirac slots 21/16 on two couplings + 15/8 vertex on the third; derived shape 1",
        coef_ok,
    )

    # ---- C07 baseline -------------------------------------------------------
    m0 = light(0.0, 0.0, 1.0, +1)
    s13b, s23b, mbbb, sigb, split0 = observables(m0)
    base_ok = (
        abs(s13b - 0.0220) < 1e-6 and abs(s23b - 0.48875) < 2e-5
        and abs(mbbb / (CL * CL * X_ISO) - 1) < 1e-6
        and abs(sigb - (2 * P_PAIR + X_ISO)) < 1e-9 and split0 < 1e-12
    )
    audit.check(
        "baseline: u = 0 reproduces the committed engine (0.0220 / 0.48875 / c_l^2 X / 2P+X, split 0)",
        base_ok,
        detail=f"s13 {s13b:.6f}, s23 {s23b:.6f}",
    )

    # ---- C08 one-phase theorem ----------------------------------------------
    thE, th1, th2 = F(0), F(-1, 2), F(1, 2)
    th = {"E": thE, "P1": th1, "P2": th2}
    resid = {}
    for (j, k) in MAJ_FORB:
        resid[(j, k)] = dphase(deficit_M(j, k)) - (th[j] + th[k])
    reph_ok = (resid[("P1", "P1")] == 0 and resid[("P2", "P2")] == 0
               and resid[("E", "P1")] == F(3, 2) and resid[("E", "P2")] == F(-3, 2))
    GEN_MED = {+1: 2.84 * EPS_REQ, -1: 1.37 * EPS_REQ}   # r = 3 generic medians (F6)
    orbit_ok = True
    cross_ok = True
    for sv in (+1, -1):
        for phi in (0.0, 2 * pi / 3, 4 * pi / 3):
            uc = bisect_amp(lambda u: split_at(u, phi, 3.0, sv), DSOL)
            e1, Ms = eps_scheme(2e10, uc, phi, 3.0, sv)
            if phi == 0.0:
                orbit_ok &= e1 < 1e-18                       # exactly conserving
            else:
                orbit_ok &= e1 < 0.25 * GEN_MED[sv]          # Dirac remnant only
            Msr = sorted(Ms)
            cross_ok &= min(Msr[1] - Msr[0], Msr[2] - Msr[1]) / Msr[0] < 1e-12
    dip_ok = True
    for phi in (pi / 3, pi):
        uc = bisect_amp(lambda u: split_at(u, phi, 3.0, +1), DSOL)
        e1, _ = eps_scheme(2e10, uc, phi, 3.0, +1)
        dip_ok &= e1 > 0.1 * EPS_REQ
    audit.check(
        "one-phase theorem: rephasing residuals (0, 0, +-3phi/2); eps < 1e-18 at phi = 0; nonzero orbit points below 0.25x the generic median (heavy channel off); level-crossing coincidence at all orbit points; pi/3-lattice dips above 0.1x",
        reph_ok and orbit_ok and cross_ok and dip_ok,
    )

    # ---- C09 r = 1 CP-death -------------------------------------------------
    uc = bisect_amp(lambda u: split_at(u, 1.1, 1.0, +1), DSOL)
    MRx, mDx = build(uc, 1.1, 1.0, +1)
    PLx = [0, 2, 1]
    PRx = [0, 2, 1]
    devM = max(abs(MRx[PRx[i]][PRx[j]] - MRx[i][j].conjugate()) for i in range(3) for j in range(3))
    devD = max(abs(mDx[PLx[i]][PRx[j]] - mDx[i][j].conjugate()) for i in range(3) for j in range(3))
    r1_ok = devM < 1e-15 and devD < 1e-15
    for sv in (+1, -1):
        for phi in (0.3, 0.9, pi / 2, 2.8):
            uc = bisect_amp(lambda u: split_at(u, phi, 1.0, sv), DSOL)
            for M in (2e10, 1e11):
                e1, _ = eps_scheme(M, uc, phi, 1.0, sv)
                r1_ok &= e1 < 1e-17
    audit.check(
        "r = 1 CP-death: exchange-conjugation deviation < 1e-15; eps(r=1) < 1e-17 at generic phi, both masses, both signs",
        r1_ok,
        detail=f"devM {devM:.1e}, devD {devD:.1e}",
    )

    # ---- C10 calibration, shares, riders, band ------------------------------
    REG = {(+1, 2.0): (0.611, 1.109, 8.871e-3), (+1, 3.0): (0.581, 1.078, 9.783e-3),
           (-1, 2.0): (0.571, 0.271, 1.523e-2), (-1, 3.0): (0.544, 0.482, 1.959e-2)}
    reg_ok = True
    for (sv, r), (sD_f, rE_f, rho_f) in REG.items():
        uc = bisect_amp(lambda u: split_at(u, pi / 2, r, sv), DSOL)
        reg_ok &= abs(split_at(uc, pi / 2, r, sv) - DSOL) < 0.02 * DSOL
        spD = observables(light(uc, pi / 2, r, sv, dirac_on=True, maj_on=False))[4]
        spM = observables(light(uc, pi / 2, r, sv, dirac_on=False, maj_on=True))[4]
        sD = spD / (spD + spM)
        num = den = 0.0
        for slot, (dz, vx) in MD_SPLIT.items():
            val = sum(float(f) * sym_val(s, r) for s, f in dz.items()) + sv * sum(
                float(f) * sym_val(s, r) for s, f in vx.items())
            if slot == ("e", "P1"):
                num = abs(val)
            if slot == ("tau", "P1"):
                den = abs(val)
        rho = 13.0 / 4.0 * uc
        reg_ok &= abs(sD / sD_f - 1) < 0.02 and abs(num / den / rE_f - 1) < 0.02
        reg_ok &= abs(rho / rho_f - 1) < 0.02 and RHO_BAND[0] <= rho <= RHO_BAND[1]
        reg_ok &= sD < 0.7
    band_lo, band_hi = 1.0, 0.0
    for sv in (+1, -1):
        for r in (1.0, 1.5, 2.0, 3.0):
            for k in range(8):
                phi = 2 * pi * (k + 0.5) / 8
                uc = bisect_amp(lambda u: split_at(u, phi, r, sv), DSOL)
                if uc is None:
                    reg_ok = False
                    continue
                reg_ok &= abs(split_at(uc, phi, r, sv) - DSOL) < 0.02 * DSOL
                spD = observables(light(uc, phi, r, sv, dirac_on=True, maj_on=False))[4]
                spM = observables(light(uc, phi, r, sv, dirac_on=False, maj_on=True))[4]
                sD = spD / (spD + spM)
                band_lo = min(band_lo, sD)
                band_hi = max(band_hi, sD)
    reg_ok &= 0.53 <= band_lo and band_hi <= 0.65
    audit.check(
        "calibration and consistency: registration points (s_D, rho_E, rho_heavy) within 2%, rho in the committed band, s_D < 0.7; full-scan s_D in [0.53, 0.65]",
        reg_ok,
        detail=f"s_D scan [{band_lo:.4f}, {band_hi:.4f}]",
    )

    # ---- C11 epsilon tables -------------------------------------------------
    uc3 = bisect_amp(lambda u: split_at(u, pi / 2, 3.0, +1), DSOL)
    base_eps = None
    lin_ok = True
    for M in (1e10, 2e10, 5e10, 1e11):
        e1, _ = eps_scheme(M, uc3, pi / 2, 3.0, +1)
        val = e1 / (M / 1e10)
        if base_eps is None:
            base_eps = val
        lin_ok &= abs(val / base_eps - 1) < 1e-6
    e_mid, _ = eps_scheme(2e10, uc3, pi / 2, 3.0, +1, kG=1.0)
    e_lo, _ = eps_scheme(2e10, uc3, pi / 2, 3.0, +1, kG=0.5)
    e_hi, _ = eps_scheme(2e10, uc3, pi / 2, 3.0, +1, kG=2.0)
    band_mult_ok = abs(e_lo / e_mid - 0.5) < 0.005 and abs(e_hi / e_mid - 2.0) < 0.02
    TABLE = {(+1, 1.5): (1.02, 0.49, 1.03), (+1, 2.0): (1.77, 0.85, 1.80), (+1, 3.0): (2.84, 1.37, 2.95),
             (-1, 1.5): (0.62, 0.30, 0.63), (-1, 2.0): (1.04, 0.50, 1.04), (-1, 3.0): (1.37, 0.68, 1.49)}
    tab_ok = True
    mins = {}
    for (sv, r), (md_f, mn_f, mx_f) in TABLE.items():
        vals = []
        for k in range(24):
            phi = 2 * pi * (k + 0.5) / 24
            uc = bisect_amp(lambda u: split_at(u, phi, r, sv), DSOL)
            if uc is None:
                tab_ok = False
                continue
            e1, _ = eps_scheme(2e10, uc, phi, r, sv)
            vals.append(e1 / EPS_REQ)
        vals.sort()
        med, mn, mx = vals[len(vals) // 2], vals[0], vals[-1]
        mins[(sv, r)] = mn
        tab_ok &= abs(med / md_f - 1) < 0.02 and abs(mn / mn_f - 1) < 0.02 and abs(mx / mx_f - 1) < 0.02
    Mstar_p = 2e10 / (mins[(+1, 3.0)] * 0.5)
    Mstar_m = 2e10 / (mins[(-1, 3.0)] * 0.5)
    window_ok = Mstar_p < 3.0e10 and Mstar_m < 6.0e10 and Mstar_p < 1e11 and Mstar_m < 1e11
    audit.check(
        "epsilon: M-linearity < 1e-6; scheme band multiplicative [0.5, 2.0]; the eighteen table values within 2%; scheme-conservative crossings below 3.0e10 / 6.0e10 GeV, inside the committed window",
        lin_ok and band_mult_ok and tab_ok and window_ok,
        detail=f"M* {Mstar_p:.2e} / {Mstar_m:.2e}",
    )

    # ---- C12 joint carve-out ------------------------------------------------
    JOINT = {(+1, 1.5): 6, (+1, 2.0): 14, (+1, 3.0): 12, (+1, 5.0): 4,
             (-1, 1.5): 0, (-1, 2.0): 6, (-1, 3.0): 2, (-1, 5.0): 0}
    joint_ok = True
    for (sv, r), frozen_n in JOINT.items():
        n_joint = 0
        for k in range(36):
            phi = 2 * pi * (k + 0.5) / 36
            uc = bisect_amp(lambda u: split_at(u, phi, r, sv), DSOL)
            if uc is None:
                continue
            ob = observables(light(uc, phi, r, sv))
            e1, _ = eps_scheme(2e10, uc, phi, r, sv)
            rho = 13.0 / 4.0 * uc
            if (e1 >= EPS_REQ and abs(ob[0] - s13b) < 3 * S13SIG
                    and abs(ob[1] - s23b) < 3 * S23SIG and RHO_BAND[0] <= rho <= RHO_BAND[1]):
                n_joint += 1
        joint_ok &= n_joint == frozen_n
    audit.check(
        "joint carve-out: the eight joint-viable fractions (6/14/12/4 and 0/6/2/0 out of 36) reproduced exactly",
        joint_ok,
    )

    # ---- C13 supersession: the E-P channel carries the viability -------------
    e_full, _ = eps_scheme(2e10, uc3, pi / 2, 3.0, +1)
    e_noEP, _ = eps_scheme(2e10, uc3, pi / 2, 3.0, +1, drop_EP=True)
    sup_ok = e_noEP < 0.05 * e_full and e_full > EPS_REQ
    audit.check(
        "supersession: removing the E-P slots collapses eps below 5% of full (measured ~2%) while the full configuration clears the requirement",
        sup_ok,
        detail=f"full {e_full/EPS_REQ:.2f}x, no-EP {e_noEP/EPS_REQ:.3f}x",
    )

    # ---- C14 scope, attribution, exit logic ---------------------------------
    live_state = Evidence(
        integrity=dep_ok,
        scope_clean=not witness.exists(),
        machinery_ok=algebra_ok and coef_ok and base_ok and reg_ok,
        cp_alive=reph_ok and orbit_ok and dip_ok and mins.get((+1, 3.0), 0.0) >= 1.0,
        window_ok=window_ok,
    )
    live_exit = derive_exit(live_state)

    payload_pairs = [
        ("gate", 729),
        ("exit", live_exit),
        ("scope", "the microscopic coefficients of the radiative deck-Z3 breaking: charge algebra, one-loop coefficient table, derived phase structure, and the resonant-epsilon verdict of the derived configuration"),
        ("charge_algebra", "deck charges q(tau,mu,e) = (2,1,0); six forbidden Dirac slots and four forbidden Majorana slots (the two E-P mixings omitted from Gate 727's x_D parametrization are radiative slots of the same order); deficit-2 slots carry e^{+i phi}, deficit-1 e^{-i phi}"),
        ("coefficient_table", "exact fractions in units u = (alpha_PS/4pi) ln(M_GUT/M_R) |Delta|/M_V^2: heavy P-diagonals 21/8 M + 5/8 M_ee, E-P mixings 31/16 M + 21/16 M_ee -- all four equal (13/4) u M at the committed M_ee = M, derived Majorana shape 1; each Dirac slot 21/16 on two tree couplings + sigma_v 15/8 on the third"),
        ("one_phase_theorem", "rephasing leaves +-(3/2) phi on the E-P slots: exactly one physical CP phase; the heavy-sector conserving locus is the Z3 orbit phi in {0, 2pi/3, 4pi/3}; the full configuration is exactly conserving at phi = 0 (eps < 1e-18) and identically at r = 1, while the nonzero orbit points retain only a suppressed Dirac-sector remnant (below 0.25x the generic median)"),
        ("resonance_cp_coincidence", "the derived heavy spectrum level-crosses exactly at the orbit points (forced by the 13/4-equality): the resonance-tuned directions coincide with the heavy-sector CP-conserving directions -- Gate 727's exclusion derived from the loop"),
        ("r1_cp_death", "at b = c the configuration equals its own conjugate under (mu<->tau, P1<->P2): CP-dead exactly; the committed b/c asymmetry is the sole CP-activation parameter"),
        ("derived_shares", "the Dirac split-share is s_D in [0.53, 0.65] (about 0.6 at the registration points): the successor question is answered -- x_D ~ 0.6, below Gate 727's 0.7 threshold, which is superseded because the E-P channel carries the resonance (removing the E-P slots collapses eps to ~2% of full)"),
        ("e_slot_rider", "derived rho_E = 1.109/1.078 (sigma_v = +1, r = 2/3) or 0.271/0.482 (sigma_v = -1): the Gate-728 correlation-line displacement is predicted nonzero"),
        ("band_consistency", "the solar calibration puts rho_heavy = (13/4) u in [8.8e-3, 2.0e-2] at the registration points -- inside the monolith's committed radiative band: the consistency loop closes"),
        ("epsilon_verdict", "eps exactly linear in the pair mass; at M = 2e10 the 24-point phi-grid gives median/min 2.84/1.37 (sigma_v = +1, r = 3) and 1.37/0.68 (sigma_v = -1, r = 3) in units of eps_req; scheme-conservative crossings M* < 3.0e10 (+1) and < 6.0e10 (-1) GeV -- both inside the committed 1e10-1e11 window: the observed eta_B is reachable by the committed content with no free share left"),
        ("joint_carveout", "with eps >= eps_req, |d s2_13| < 3 sigma, |d s2_23| < 3 sigma and rho in-band at M = 2e10: joint-viable phi-fractions 6/14/12/4 out of 36 (sigma_v = +1, r = 1.5/2/3/5) and 0/6/2/0 (sigma_v = -1); the viable region predicts correlated theta13 and off-line displacements"),
        ("structural_assumptions", "A1 deck-charged PS gauge harmonics with universal couplings; A2 one complex mass spurion Delta; A3 leading-log Feynman-gauge scheme with sigma_v in {+1,-1} and Gamma-band [1/2,2]; A4 the committed tree reading M_ee = M; A5 group factors C_L = C_N = 21/8, Q2_N = 5/8, V_4 = 15/8"),
        ("successor", "derive the deck-mode spectrum and overlaps from the cover geometry (replacing A1/A2)"),
        ("eta_B_predicted", False),
        ("Trh_claimed", False),
        ("xD_free_parameter", False),
        ("monolith_edited", False),
        ("S18_RESLINE_closed", False),
        ("S23_RESMEAS_closed", False),
        ("S3_LOR_closed", False),
        ("S5_BVOPEN_closed", False),
        ("selected_vacuum", "K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604"),
        ("new_row", "S47-DIRACIMAGE [COND]"),
    ]
    payload = dict(payload_pairs)
    payload_bytes = canonical(payload)
    payload_sha = digest(payload_bytes)
    common_id = "sc729-" + payload_sha[:20]

    row_token = b"S47-DIRACIMAGE"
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
        derive_exit(live_state) == "V"
        and derive_exit(replace(live_state, cp_alive=False)) == "K"
        and derive_exit(replace(live_state, window_ok=False)) == "W"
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
    mutated["epsilon_verdict"] = "unreachable"
    mutated_exit = dict(payload)
    mutated_exit["exit"] = "K"
    mutated_row = dict(payload)
    mutated_row["new_row"] = "S47-DIRACIMAGE [FULL]"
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
        "Trh_claimed": payload["Trh_claimed"],
        "xD_free_parameter": payload["xD_free_parameter"],
        "monolith_edited": payload["monolith_edited"],
    }
    audit.check(
        "scope denials, attribution-conditional propagation, exit branches, unique doc payload, mutations and duplicates rejected",
        all(v is False for v in scope_fields.values()) and not unattributed
        and branch_ok and live_exit == "V" and payload_doc_ok and mutation_ok and dup_ok,
        detail=f"live exit {live_exit}",
    )

    # ---- sourced ----------------------------------------------------------
    audit.source(
        "monolith M_R rule and texture quoted: $(1+2)=0$~\\checkmark; eq:MR-texture",
        rb"$(1+2)=0$~\checkmark" in eval_section and b"eq:MR-texture" in eval_section
        and rb"$(1+2)=0$~\checkmark" in mono and rb"eq:MR-texture" in mono,
    )
    audit.source(
        "monolith m_D rule and texture quoted: q_i + q_j = 2 (mod 3); eq:mD-texture",
        rb"q_i + q_j \equiv 2\pmod{3}" in eval_section and b"eq:mD-texture" in eval_section
        and rb"q_i + q_j \equiv 2\pmod{3}" in mono and rb"eq:mD-texture" in mono,
    )
    audit.source(
        "monolith radiative commitment quoted: virtual exchange of massive; alpha_PS/(4pi) x ln(M_GUT/M_R)",
        rb"virtual exchange of massive" in eval_section
        and rb"\alpha_{\mathrm{PS}}/(4\pi)\times\ln(M_{\mathrm{GUT}}/M_R)" in eval_section
        and rb"virtual exchange of massive" in mono,
    )
    audit.source(
        "monolith committed tree reading quoted: ratio is $1$ exactly",
        rb"ratio is $1$ exactly" in eval_section and rb"ratio is $1$ exactly" in mono,
    )
    audit.source(
        "Gate 727 requirement and cap, Gate 726 requirement quoted: x_D >~ 0.7; 1.10e-2; eps_req = 4.9e-5",
        b"x_D >~ 0.7" in eval_section and b"1.10e-2" in eval_section
        and b"eps_req = 4.9e-5" in eval_section
        and "x_D >~ 0.7" in str(p727.get("dirac_dominance_requirement", ""))
        and str(p726.get("resonant_requirement", "")).startswith("eps_req = 4.9e-5"),
    )
    audit.source(
        "Gate 728 engine inputs quoted: X_iso = 8.098e-4 eV; P_pair = 0.054 eV",
        b"X_iso = 8.098e-4 eV" in eval_section and b"P_pair = 0.054 eV" in eval_section
        and b"X_iso = 8.098e-4 eV" in note728 and b"P_pair = 0.054 eV" in note728,
    )

    # ---- C15 certificate tail ---------------------------------------------
    script_bytes = Path(__file__).read_bytes()
    script_sha = digest(script_bytes)
    exit_titles = {
        "V": "EXIT V -- COEFFICIENTS DERIVED, CHAIN VIABLE: THE RADIATIVE Z3-BREAKING COEFFICIENTS ARE DERIVED AS EXACT GROUP-THEORY FRACTIONS FROM THE COMMITTED CONTENT; ONE PHYSICAL BREAKING PHASE SURVIVES WITH HEAVY-SECTOR CONSERVING LOCUS ON THE Z3 ORBIT AND THE RESONANCE-TUNED DIRECTIONS DERIVED TO COINCIDE WITH IT; THE MECHANISM IS EXACTLY CP-DEAD AT B = C AND THE COMMITTED ASYMMETRY IS ITS SOLE CP-ACTIVATION PARAMETER; THE DIRAC SHARE IS DERIVED AT ABOUT 0.6 AND GATE 727'S 0.7 THRESHOLD IS SUPERSEDED BY THE E--P MIXING CHANNEL; THE SOLAR-CALIBRATED RADIATIVE SIZE LANDS INSIDE THE COMMITTED BAND; AND THE SCHEME-CONSERVATIVE CROSSINGS SIT INSIDE THE COMMITTED MASS WINDOW FOR BOTH VERTEX SIGNS AT R = 3: THE OBSERVED BARYON ASYMMETRY IS REACHABLE BY THE COMMITTED CONTENT WITH NO FREE SHARE LEFT, SUBJECT TO THE REGISTERED STRUCTURAL ASSUMPTIONS AND THE REACTOR CARVE-OUT",
        "K": "EXIT K -- CP-DEAD",
        "W": "EXIT W -- WINDOW FAILURE",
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
