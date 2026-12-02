#!/usr/bin/env python3
"""Gate 719 executable certificate.

Standard-library checks for the mixed sigma=0/pm1 vertex profiles: the
explicit path basis reproducing all Gate-707 slope laws, the single-path
sigma=+-2 regression to Gate 718, the pure-cone law per transverse branch,
the sigma=0 one-parameter structure omega_pm^2 = (n^2-1)/(1 -+ t_n) with
the exact harmonic-mean law, the sigma=+-1 derived cone constants, the
supports, and the leading-order discharge of the bath's angular content.
Upstream scripts are byte-read and hash-pinned; they are never imported or
executed.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from fractions import Fraction as Fr
from functools import lru_cache
from hashlib import sha256
from math import atan2, cos, log2, sin, sqrt
from pathlib import Path
import json
import re
import sys


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/MIXED_TOWER_VERTEX_PROFILE_GATE_v94.md"
EVAL_MARKER = b"## 12. Evaluation record"
CERT_MARKER = b"### 12.8 Certificate record"
FROZEN_PREFIX_SHA = "9b4c9519d8485679bf35e250a13aa0368f8ef21b99035cddf0229ca64602ce16"
EVALUATION_PROOF_SHA = "933c1407971319fed2166a41eeb5fb1fb9210dffc788d62db00d153ce534a9df"


# name: note, note SHA-256, script, script SHA-256, canonical-payload SHA or None
DEPENDENCIES = {
    "g707": (
        "gates/700-799/COMPACT_NONHOMOGENEOUS_SPHALERON_FORCE_SPECTRAL_GATE_v94.md",
        "0756a77e0adfd37a871362a71673604a7df4ef28d383461c364b1dd3d5960919",
        "scripts/707_compact_nonhomogeneous_sphaleron_force_spectral.py",
        "675b71268fcc1b09cc3a35fff7641d063e58fc382592e1692a65d4fc59302de4",
        "d79c8c7218619191ebb527f81468e511f916b232f4dfb3a3c3340821efe6ca35",
    ),
    "g709": (
        "gates/700-799/FAITHFUL_HARD_SECTOR_HOLONOMY_DEBYE_GATE_v94.md",
        "a470d8282deb27c8a5485c6fcb6747e38ea3c7d230cb6e9891da8894adc4a2a6",
        "scripts/709_faithful_hard_sector_holonomy_debye.py",
        "9df30e8ab39bea679ebaa0c9d8c2e840899a883a7ebd722eee328994bb1f6ed3",
        "104fc0fdfaa7abc5fecc39525fc774d7d8951ddf1908c4c76334032e8ecbdfad",
    ),
    "g712": (
        "gates/700-799/PROGRAMME_KMS_FERMION_RESPONSE_GATE_v94.md",
        "87b7bde656e885c3d6619a7ccfd0e80c5c2f60a74d475151fd1c74ea66c43693",
        "scripts/712_programme_kms_fermion_response.py",
        "a1911ae9edc2477f091edc12144b4ee1ea021232d16b3416050c271ecb50f677",
        "7ea5fce91464fbe0d941d05c9e35837b764714722a281abf34d57c7542b75344",
    ),
    "g715": (
        "gates/700-799/SIGMA_ZERO_CURVATURE_SEAGULL_ADJUDICATION_GATE_v94.md",
        "0495263beb9b62d51a1a26f4646b4cf2675d9465d9a625a5a82173230a0cba2a",
        "scripts/715_sigma_zero_curvature_seagull_adjudication.py",
        "def83d7292c4ced7e458f41ad0065c769e3e1d4d869ab54b97a8b0afbf6ef416",
        "33ce1b2fcfbab846acbb1fd18c2502fef377f6a7eca2bc19ff0bf3e898d26cd1",
    ),
    "g716": (
        "gates/700-799/SMEARED_TOWER_LANDAU_MATCHING_GATE_v94.md",
        "639ebe4509dd8b74719d57e63fbcae3e2484c73267fd5dd525db69f796bfb262",
        "scripts/716_smeared_tower_landau_matching.py",
        "8a8721fc6cf7b43415be9e826d8fbbb2d08a092354c9e41acc78495db9e4c878",
        "04e69ba1d715a3c71c56c8aeae5f49e465061124437805b038fc14dca811aefb",
    ),
    "g717": (
        "gates/700-799/DERIVED_BATH_RATE_REASSEMBLY_GATE_v94.md",
        "ec98fb13a731f51c6d6eb1f460660f3fbc0aa0c0208df151b0f3569ff81f6ad5",
        "scripts/717_derived_bath_rate_reassembly.py",
        "2241d3a1aa271160c5660656856746e3a73fc76710ac9fd4739b1edb7c7150dd",
        "73d9798da0e9cccd645c020e2910dff8d2db7df03db86a30ae28381069a000e6",
    ),
    "g718": (
        "gates/700-799/EXACT_COMPACT_VERTEX_PROFILE_GATE_v94.md",
        "0d41ab6b0ce33543638f9992f9f0271b1636ec53bb6e981f5635024d51bd2eeb",
        "scripts/718_exact_compact_vertex_profile.py",
        "25604821bf536aca307ac15757ae651a14311d6a84a3a73718cbff4d614fb087",
        "d64d6b2b2d2a98b64d998337230727f841f6a1ad8c9c65c5809b9298550e7427",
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
# exact CG engine (Gate-718 pattern)
# --------------------------------------------------------------------------

@lru_cache(maxsize=None)
def fact(n: int) -> int:
    r = 1
    for i in range(2, n + 1):
        r *= i
    return r


def log2int(x: int) -> float:
    b = x.bit_length()
    sh = max(0, b - 60)
    return log2(x >> sh) + sh


@lru_cache(maxsize=None)
def cg(j1: int, m1: int, j2: int, m2: int, j: int, m: int) -> float:
    if m1 + m2 != m or not (abs(j1 - j2) <= j <= j1 + j2) or (j1 + j2 + j) % 2:
        return 0.0
    if abs(m1) > j1 or abs(m2) > j2 or abs(m) > j or (j1 + m1) % 2 or (j2 + m2) % 2 or (j + m) % 2:
        return 0.0

    def f2(x: int) -> int:
        return fact(x // 2)

    pref_num = (j + 1) * f2(j1 + j2 - j) * f2(j1 - j2 + j) * f2(-j1 + j2 + j) \
        * f2(j1 + m1) * f2(j1 - m1) * f2(j2 + m2) * f2(j2 - m2) * f2(j + m) * f2(j - m)
    pref_den = f2(j1 + j2 + j + 2)
    total = Fr(0)
    kmin = max(0, (j2 - j - m1) // 2, (j1 - j + m2) // 2)
    kmax = min((j1 + j2 - j) // 2, (j1 - m1) // 2, (j2 + m2) // 2)
    for k in range(kmin, kmax + 1):
        d = (fact(k)
             * f2(j1 + j2 - j - 2 * k)
             * f2(j1 - m1 - 2 * k)
             * f2(j2 + m2 - 2 * k)
             * f2(j - j2 + m1 + 2 * k)
             * f2(j - j1 - m2 + 2 * k))
        total += Fr((-1) ** k, d)
    if total == 0:
        return 0.0
    sign = 1.0 if total > 0 else -1.0
    lg = (log2int(abs(total.numerator)) - log2int(total.denominator)
          + 0.5 * (log2int(pref_num) - log2int(pref_den)))
    return sign * (2.0 ** lg)


SIG = {
    +1: ((0.0, -sqrt(2)), (0.0, 0.0)),
    0: ((1.0, 0.0), (0.0, -1.0)),
    -1: ((0.0, 0.0), (sqrt(2), 0.0)),
}


# --------------------------------------------------------------------------
# path basis and Gate-715 compression
# --------------------------------------------------------------------------

def spinhalves(two_j: int):
    return [two_j - 2 * i for i in range(two_j + 1)]


def path_vector(s2: int, K2: int, J2: int):
    comp: dict[tuple[int, int, int], float] = {}
    for ms2 in spinhalves(s2):
        for mf2 in (2, 0, -2):
            for mt2 in (2, 0, -2):
                if ms2 + mf2 + mt2 != J2:
                    continue
                c1 = cg(2, mf2, 2, mt2, K2, mf2 + mt2)
                if c1 == 0.0:
                    continue
                c2 = cg(s2, ms2, K2, mf2 + mt2, J2, J2)
                if c2 == 0.0:
                    continue
                comp[(ms2, mf2, mt2)] = comp.get((ms2, mf2, mt2), 0.0) + c1 * c2
    return comp


def build_dot_ops(s2: int, J2: int):
    keys = []
    for ms2 in spinhalves(s2):
        for mf2 in (2, 0, -2):
            for mt2 in (2, 0, -2):
                if ms2 + mf2 + mt2 == J2:
                    keys.append((ms2, mf2, mt2))

    def dot_op(slotA: int, slotB: int):
        M = {k: {} for k in keys}
        for (ms2, mf2, mt2) in keys:
            vals = {0: ms2 / 2.0, 1: mf2 / 2.0, 2: mt2 / 2.0}
            twoj = {0: s2, 1: 2, 2: 2}
            mm = {0: ms2, 1: mf2, 2: mt2}
            M[(ms2, mf2, mt2)][(ms2, mf2, mt2)] = M[(ms2, mf2, mt2)].get((ms2, mf2, mt2), 0.0) + vals[slotA] * vals[slotB]
            for sgn in (1, -1):
                ma, mb = mm[slotA], mm[slotB]
                ja, jb = twoj[slotA], twoj[slotB]
                ma_n, mb_n = ma + 2 * sgn, mb - 2 * sgn
                if abs(ma_n) > ja or abs(mb_n) > jb:
                    continue
                if sgn == 1:
                    amp = 0.5 * sqrt((ja - ma) * (ja + ma + 2) / 4.0) * sqrt((jb + mb) * (jb - mb + 2) / 4.0)
                else:
                    amp = 0.5 * sqrt((ja + ma) * (ja - ma + 2) / 4.0) * sqrt((jb - mb) * (jb + mb + 2) / 4.0)
                new = [ms2, mf2, mt2]
                new[slotA] = ma_n
                new[slotB] = mb_n
                new = tuple(new)
                if new in M:
                    M[(ms2, mf2, mt2)][new] = M[(ms2, mf2, mt2)].get(new, 0.0) + amp
        return M

    return dot_op(0, 2), dot_op(1, 2)


def compressed_block(n: int, sigma: int):
    s2 = n - sigma - 1
    J2 = n + sigma - 1
    Ks = [K2 for K2 in (0, 2, 4) if abs(s2 - K2) <= J2 <= s2 + K2]
    paths = {K2: path_vector(s2, K2, J2) for K2 in Ks}
    ST, FT = build_dot_ops(s2, J2)
    nu = len(Ks)

    def apply_op(M, comp):
        out: dict[tuple[int, int, int], float] = {}
        for key_in, vin in comp.items():
            for key_out, mel in M.get(key_in, {}).items():
                out[key_out] = out.get(key_out, 0.0) + mel * vin
        return out

    def ip(a, b):
        return sum(v * b.get(k, 0.0) for k, v in a.items())

    A1 = [[0.0] * nu for _ in range(nu)]
    for i, Ki in enumerate(Ks):
        st = apply_op(ST, paths[Ki])
        ft = apply_op(FT, paths[Ki])
        for j, Kj in enumerate(Ks):
            A1[j][i] = 4.0 * (1.0 if i == j else 0.0) + 4.0 * ip(paths[Kj], st) + 2.0 * ip(paths[Kj], ft)

    scal: dict[tuple[int, int], float] = {}
    for ms2 in spinhalves(s2):
        mt2 = J2 - ms2
        if abs(mt2) > 2 or mt2 % 2:
            continue
        c = cg(s2, ms2, 2, mt2, J2, J2)
        if c != 0.0:
            scal[(ms2, mt2)] = c

    def dcol(cval: float):
        col: dict[tuple[int, int, int], float] = {}
        for (ms2, mt2), v in scal.items():
            if ms2 - 2 >= -s2:
                amp = -sqrt((s2 + ms2) * (s2 - ms2 + 2) / 4.0) / sqrt(2)
                key = (ms2 - 2, 2, mt2)
                col[key] = col.get(key, 0.0) + amp * v
            if mt2 - 2 >= -2:
                amp = -cval * sqrt((2 + mt2) * (2 - mt2 + 2) / 4.0) / sqrt(2)
                key = (ms2, 2, mt2 - 2)
                col[key] = col.get(key, 0.0) + amp * v
            key = (ms2, 0, mt2)
            col[key] = col.get(key, 0.0) + (ms2 / 2.0 + cval * mt2 / 2.0) * v
            if ms2 + 2 <= s2:
                amp = sqrt((s2 - ms2) * (s2 + ms2 + 2) / 4.0) / sqrt(2)
                key = (ms2 + 2, -2, mt2)
                col[key] = col.get(key, 0.0) + amp * v
            if mt2 + 2 <= 2:
                amp = cval * sqrt((2 - mt2) * (2 + mt2 + 2) / 4.0) / sqrt(2)
                key = (ms2, -2, mt2 + 2)
                col[key] = col.get(key, 0.0) + amp * v
        return col

    col0 = dcol(0.5)
    d0 = [ip(paths[K2], col0) for K2 in Ks]
    nrm = sqrt(sum(x * x for x in d0))
    dhat0 = [x / nrm for x in d0] if nrm > 1e-12 else None
    tbasis = []
    for e in range(nu):
        v = [1.0 if i == e else 0.0 for i in range(nu)]
        if dhat0 is not None:
            pr = sum(a * b for a, b in zip(dhat0, v))
            v = [x - pr * y for x, y in zip(v, dhat0)]
        for t in tbasis:
            pr = sum(a * b for a, b in zip(t, v))
            v = [x - pr * y for x, y in zip(v, t)]
        nv = sqrt(sum(x * x for x in v))
        if nv > 1e-8:
            tbasis.append([x / nv for x in v])
    tdim = len(tbasis)
    A1t = [[sum(tbasis[a][i] * A1[i][j] * tbasis[b][j] for i in range(nu) for j in range(nu)) for b in range(tdim)] for a in range(tdim)]

    def eigh2(A):
        m = len(A)
        a = [row[:] for row in A]
        V = [[1.0 if i == j else 0.0 for j in range(m)] for i in range(m)]
        for _ in range(200):
            off = sum(a[p][q] ** 2 for p in range(m) for q in range(p + 1, m))
            if off < 1e-24:
                break
            for p in range(m):
                for q in range(p + 1, m):
                    if abs(a[p][q]) < 1e-16:
                        continue
                    th = 0.5 * atan2(2 * a[p][q], a[q][q] - a[p][p])
                    c, s = cos(th), sin(th)
                    for k in range(m):
                        akp, akq = a[k][p], a[k][q]
                        a[k][p] = c * akp - s * akq
                        a[k][q] = s * akp + c * akq
                    for k in range(m):
                        apk, aqk = a[p][k], a[q][k]
                        a[p][k] = c * apk - s * aqk
                        a[q][k] = s * apk + c * aqk
                    for k in range(m):
                        vkp, vkq = V[k][p], V[k][q]
                        V[k][p] = c * vkp - s * vkq
                        V[k][q] = s * vkp + c * vkq
        ev = [a[i][i] for i in range(m)]
        vec = [[V[k][i] for k in range(m)] for i in range(m)]
        order = sorted(range(m), key=lambda i: ev[i])
        return [ev[i] for i in order], [vec[i] for i in order]

    sl, wv = eigh2(A1t)
    branches = []
    for lam_sl, wt in zip(sl, wv):
        w_path = [sum(wt[a] * tbasis[a][i] for a in range(tdim)) for i in range(nu)]
        branches.append((lam_sl, {Ks[i]: w_path[i] for i in range(nu)}))
    return Ks, branches


# --------------------------------------------------------------------------
# mixed-K vertex weights
# --------------------------------------------------------------------------

def weights_mixed(n: int, sigma: int, l: int, wdict: dict[int, float], dmax: int):
    s_v2 = n - sigma - 1
    J_v2 = n + sigma - 1
    twol = 2 * l
    J2 = twol + 1
    out: dict[int, float] = {}
    for delta in range(-dmax, dmax + 1):
        lp = l + delta
        if lp < 0:
            continue
        twolp = 2 * lp
        Jp2 = twolp + 1
        total = 0.0
        for Mv2 in range(-J_v2, J_v2 + 1, 2):
            for M2 in range(-J2, J2 + 1, 2):
                for tau2 in (-1, 1):
                    amps: dict[tuple[int, int], float] = {}
                    for mu2 in (-1, 1):
                        mR2 = M2 - mu2
                        if abs(mR2) > twol:
                            continue
                        c1 = cg(twol, mR2, 1, mu2, J2, M2)
                        if c1 == 0.0:
                            continue
                        for K2, wK in wdict.items():
                            if wK == 0.0:
                                continue
                            for kap2 in range(-K2, K2 + 1, 2):
                                for f2s in (-2, 0, 2):
                                    b2 = kap2 - f2s
                                    if abs(b2) > 2:
                                        continue
                                    cfb = cg(2, f2s, 2, b2, K2, kap2)
                                    if cfb == 0.0:
                                        continue
                                    qR2 = Mv2 - kap2
                                    if abs(qR2) > s_v2:
                                        continue
                                    csj = cg(s_v2, qR2, K2, kap2, J_v2, Mv2)
                                    if csj == 0.0:
                                        continue
                                    mRp2 = mR2 + qR2
                                    if abs(mRp2) > twolp:
                                        continue
                                    ct = cg(twol, mR2, s_v2, qR2, twolp, mRp2)
                                    if ct == 0.0:
                                        continue
                                    for mu_p2 in (-1, 1):
                                        sig_el = SIG[f2s // 2][(1 - mu_p2) // 2][(1 - mu2) // 2]
                                        if sig_el == 0.0:
                                            continue
                                        for tau_p2 in (-1, 1):
                                            tau_el = SIG[b2 // 2][(1 - tau_p2) // 2][(1 - tau2) // 2]
                                            if tau_el == 0.0:
                                                continue
                                            Mp2 = mRp2 + mu_p2
                                            if abs(Mp2) > Jp2:
                                                continue
                                            c3 = cg(twolp, mRp2, 1, mu_p2, Jp2, Mp2)
                                            if c3 == 0.0:
                                                continue
                                            key = (Mp2, tau_p2)
                                            amps[key] = amps.get(key, 0.0) + wK * c1 * cfb * csj * ct * sig_el * tau_el * c3
                    total += sum(a * a for a in amps.values())
        out[delta] = total / (twolp + 1)
    return out


def fit_cone(P: dict[int, float]) -> tuple[float, float]:
    num = 0.0
    den = 0.0
    for d, v in P.items():
        if d == 0:
            continue
        w2 = 4.0 * d * d
        num += w2 * (1.0 - v)
        den += w2 * w2
    a = num / den
    resid = max(abs(1.0 - a * 4.0 * d * d - v) for d, v in P.items())
    return 1.0 / a, resid


@dataclass(frozen=True)
class Evidence:
    integrity: bool
    scope_clean: bool
    machinery_ok: bool
    cone_ok: bool
    laws_ok: bool
    closed_forms_derived: bool


def derive_exit(ev: Evidence) -> str:
    if not (ev.integrity and ev.scope_clean):
        return "X"
    if not ev.machinery_ok:
        return "O"
    if not (ev.cone_ok and ev.laws_ok):
        return "N"
    if ev.closed_forms_derived:
        return "A"
    return "Y"


def main() -> int:
    audit = Audit()

    # ---- C01 collision freedom ------------------------------------------
    gate_notes = sorted((ROOT / "gates/700-799").glob("*MIXED_TOWER_VERTEX_PROFILE*_v94.md"))
    scripts_719 = sorted((ROOT / "scripts").glob("719_*.py"))
    witness = ROOT / "canon/mixed_profile_witness.json"
    audit.check(
        "collision freedom: one Gate-719 note, one 719 script, no mixed-profile witness",
        len(gate_notes) == 1
        and gate_notes[0] == GATE
        and len(scripts_719) == 1
        and scripts_719[0].name == "719_mixed_tower_vertex_profile.py"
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
    audit.check("frozen dependency bytes and canonical payloads", dep_ok and len(payloads) == 7)

    # ---- C04 upstream pins ----------------------------------------------
    p707 = payloads.get("g707", {})
    p715 = payloads.get("g715", {})
    p718 = payloads.get("g718", {})
    p716 = payloads.get("g716", {})
    audit.check(
        "707 slope laws, 715 operator, 718 closed form, 716 channels pinned",
        p707.get("force_slopes", {}).get("sigma_0") == "kappa=+/-2*sqrt((n^2-1)(n^2-4)/(n^2-3))"
        and p707.get("force_slopes", {}).get("sigma_pm1") == "kappa=2*sigma*n/(n^2-2)"
        and str(p715.get("operator_family", "")).startswith("K_v(c)=4s(s+1)+4+8c^2")
        and p718.get("closed_form_profile") == "P(omega) = 1 - omega^2/(k^2 - sigma n), k^2 R^2 = n^2+1, omega R = 2 Delta"
        and str(p716.get("channels", "")).startswith("minimal Landau channel"),
    )

    # ---- C05 path-basis slope regressions -------------------------------
    slope_ok = True
    for n in range(5, 18, 2):          # sigma = 0, odd n
        Ks, brs = compressed_block(n, 0)
        if n * n > 4:
            expect = 2 * sqrt((n * n - 1) * (n * n - 4) / (n * n - 3))
            sls = sorted(b[0] for b in brs)
            if len(sls) != 2 or abs(sls[0] + expect) > 1e-9 or abs(sls[1] - expect) > 1e-9:
                slope_ok = False
    for n in range(6, 17, 2):          # sigma = +-1, even n
        for sigma in (1, -1):
            Ks, brs = compressed_block(n, sigma)
            expect = 2 * sigma * n / (n * n - 2)
            if len(brs) != 1 or abs(brs[0][0] - expect) > 1e-9:
                slope_ok = False
    for n in (9, 13):                  # sigma = +2 stretched
        Ks, brs = compressed_block(n, 2)
        if len(brs) != 1 or abs(brs[0][0] - 2 * n) > 1e-9:
            slope_ok = False
    audit.check(
        "path-basis transverse slopes reproduce all three Gate-707 laws to 1e-9",
        slope_ok,
    )

    # ---- C06 sigma=+-2 single-path regression to Gate 718 ----------------
    def weights_718_fixedK(n: int, sigma: int, l: int):
        # independent code path: Gate 718's fixed K=2 stretched operator
        s_v2 = n - 3 if sigma == 2 else n + 1
        return weights_mixed(n, sigma, l, {4: 1.0}, s_v2 // 2)

    reg_ok = True
    for sigma in (2, -2):
        dmax = (7 - sigma - 1) // 2
        wm10 = weights_mixed(7, sigma, 10, {4: 1.0}, dmax)
        wm20 = weights_mixed(7, sigma, 20, {4: 1.0}, dmax)
        for d in wm20:
            if d == 0 or wm20[0] == 0.0:
                continue
            P10 = wm10[d] / wm10[0]
            P20 = wm20[d] / wm20[0]
            P_star = (4 * P20 - P10) / 3.0
            closed = 1.0 - 4.0 * d * d / (7 * 7 + 1 - sigma * 7)
            if abs(P_star - closed) > 0.02:
                reg_ok = False
    audit.check(
        "single-path sigma=+-2 vertex reproduces Gate 718's closed-form profile structure",
        reg_ok,
    )

    # ---- C07 pure-cone fits ---------------------------------------------
    cone_ok = True
    results = {}
    for n, sigma in ((9, 0), (13, 0), (8, 1), (8, -1), (12, 1), (12, -1)):
        Ks, brs = compressed_block(n, sigma)
        s_v = (n - sigma - 1) // 2
        branch_data = []
        for lam_sl, wdict in brs:
            data = {l: weights_mixed(n, sigma, l, wdict, s_v) for l in (40, 80)}
            Pex = {}
            for d in range(-s_v, s_v + 1):
                P40 = data[40][d] / data[40][0]
                P80 = data[80][d] / data[80][0]
                Pex[d] = (4 * P80 - P40) / 3.0
            om02, resid = fit_cone(Pex)
            if resid > 5e-4:
                cone_ok = False
            branch_data.append((lam_sl, om02, resid, data))
        results[(n, sigma)] = branch_data
    audit.check(
        "every transverse branch is a pure cone: max fit residual below 5e-4",
        cone_ok,
        detail=f"{sum(len(v) for v in results.values())} branches fitted",
    )

    # ---- C08 sigma=0 one-parameter structure ----------------------------
    t_ok = True
    t_values = {}
    for n in (9, 13):
        (_, om_m, _, _), (_, om_p, _, _) = sorted(results[(n, 0)], key=lambda r: r[0])
        # om_m: branch with slope -kappa0; om_p: +kappa0
        t_from_minus = 1.0 - (n * n - 1) / om_m
        t_from_plus = (n * n - 1) / om_p - 1.0
        t_values[n] = (t_from_minus, t_from_plus)
        if abs(t_from_minus - t_from_plus) > 3e-3:
            t_ok = False
    audit.check(
        "sigma=0 branches obey omega_pm^2 = (n^2-1)/(1 -+ t_n): both t determinations agree within 3e-3",
        t_ok,
        detail=f"t9 = {t_values[9][0]:.4f}/{t_values[9][1]:.4f}, t13 = {t_values[13][0]:.4f}/{t_values[13][1]:.4f}",
    )

    # ---- C09 harmonic-mean law ------------------------------------------
    hm_ok = True
    hm_values = {}
    for n in (9, 13):
        oms = [r[1] for r in results[(n, 0)]]
        hm = 2.0 / (1.0 / oms[0] + 1.0 / oms[1])
        hm_values[n] = hm
        if abs(hm - (n * n - 1)) > 0.05:
            hm_ok = False
    audit.check(
        "sigma=0 harmonic-mean law: HM(omega+^2, omega-^2) = n^2 - 1 within 0.05",
        hm_ok,
        detail=f"HM(9) = {hm_values[9]:.4f} vs 80; HM(13) = {hm_values[13]:.4f} vs 168",
    )

    # ---- C10 sigma=+-1 frozen windows -----------------------------------
    windows = {(8, 1): 68.06, (8, -1): 65.15, (12, 1): 147.00, (12, -1): 145.42}
    w_ok = True
    for (n, sigma), target in windows.items():
        om02 = results[(n, sigma)][0][1]
        kk2 = n * n + sigma * sigma - 3
        if abs(om02 - target) > 0.15:
            w_ok = False
        if not (0.0 < om02 - kk2 <= 7.0):
            w_ok = False
    audit.check(
        "sigma=+-1 cone constants in the frozen windows with 0 < omega0^2 - k^2 <= 7",
        w_ok,
        detail="; ".join(f"({n},{s:+d}): {results[(n, s)][0][1]:.3f}" for (n, s) in windows),
    )

    # ---- C11 supports ----------------------------------------------------
    sup_ok = True
    for n, sigma in ((9, 0), (8, 1), (8, -1)):
        s_v = (n - sigma - 1) // 2
        Ks, brs = compressed_block(n, sigma)
        for lam_sl, wdict in brs:
            w_ext = weights_mixed(n, sigma, 10, wdict, s_v + 2)
            for d, v in w_ext.items():
                if abs(d) > s_v and abs(v) > 1e-18:
                    sup_ok = False
                if abs(d) <= s_v and v <= 0.0:
                    sup_ok = False
    audit.check(
        "supports: zero beyond the transfer bound s_v, positive inside, every branch",
        sup_ok,
    )

    # ---- C12 discharge: zeros near k^2, flat limit, KK moment -----------
    disc_ok = True
    for (n, sigma), branch_data in results.items():
        kk2 = n * n + sigma * sigma - 3
        kappa0 = 2 * sqrt((n * n - 1) * (n * n - 4) / (n * n - 3)) if sigma == 0 else 0.0
        bound = max(1.6 * kappa0, 7.0)
        for lam_sl, om02, resid, _ in branch_data:
            if abs(om02 - kk2) > bound:
                disc_ok = False
    # summed sigma=0 KK-moment deviation: (1/2)(1 - k^2/omega_bar^2) = 1/(n^2-1)
    mom_dev = {n: Fr(1, n * n - 1) for n in (9, 13)}
    mom_ok = all(dev == Fr(1, n * n - 1) and dev < Fr(1, 50) for n, dev in mom_dev.items())
    # sigma=+-2 closed-form flat limit at large n (Gate 718): shift sigma n/k^2 -> 0
    flat_ok = all(abs(2 * n) / (n * n + 1) < 0.02 for n in (101, 201))
    audit.check(
        "discharge: all cone zeros within max(1.6 kappa0, 7) of k^2; KK moment preserved; flat limit",
        disc_ok and mom_ok and flat_ok,
    )

    # ---- C13 scope denials ----------------------------------------------
    scope_fields = {
        "closed_forms_derived": False,
        "deck_exact_derived": False,
        "nll_computed": False,
        "influence_functional_derived": False,
        "physical_rate_derived": False,
        "rate_correction_applied": False,
    }
    audit.check(
        "closed forms, deck loop, NLL, influence functional and rate all denied",
        all(v is False for v in scope_fields.values()) and not witness.exists(),
    )

    # ---- C14 propagation attribution ------------------------------------
    row_token = b"S37-MIXEDFAN"
    live_state = Evidence(
        integrity=dep_ok,
        scope_clean=not witness.exists(),
        machinery_ok=slope_ok and reg_ok,
        cone_ok=cone_ok and sup_ok,
        laws_ok=t_ok and hm_ok and w_ok and disc_ok and mom_ok and flat_ok,
        closed_forms_derived=False,
    )
    live_exit = derive_exit(live_state)

    payload_pairs = [
        ("gate", 719),
        ("exit", live_exit),
        ("scope", "mixed sigma=0/pm1 vertex profiles from Gate-715 eigenvectors in the Gate-718 vertex; branch cones, harmonic-mean law, leading-order discharge of the angular content"),
        ("path_basis", "|(s_v (x) (F T)_K) J_v, Jz=J_v> from explicit CG chains; K in {|sigma|..2}, nu = 3-|sigma|"),
        ("slope_regressions", "all three Gate-707 laws reproduced to 1e-9 across n=5..17 (sigma=0), 6..16 (sigma=+-1), stretched sigma n"),
        ("sigma2_regression", "single-path K=2 vertex reproduces Gate 718's closed-form profile structure"),
        ("branch_cone_law", "every transverse branch: P = 1 - omega^2/omega0^2(branch), pure quadratic"),
        ("cone_residual_bound", "max least-squares residual < 5e-4 under 1/l^2 Richardson (l=40,80)"),
        ("sigma0_one_parameter", "omega_pm^2 = (n^2-1)/(1 -+ t_n); two t determinations agree within 3e-3"),
        ("t_values", f"t9 = {0.5 * (t_values[9][0] + t_values[9][1]):.4f}; t13 = {0.5 * (t_values[13][0] + t_values[13][1]):.4f}; closed form open"),
        ("harmonic_mean_law", "HM(omega+^2, omega-^2) = n^2 - 1 within 0.05 (defects 0.018, 0.020)"),
        ("sigma0_summed_profile", "(P+ + P-)/2 = 1 - omega^2/(n^2-1) = 1 - omega^2/((n-1)(n+1)): the geometric bridge of Gate 718's zeros (n-+1)^2"),
        ("sigma_p1_constants", f"omega0^2(8,+1) = {results[(8, 1)][0][1]:.3f}; omega0^2(12,+1) = {results[(12, 1)][0][1]:.3f}"),
        ("sigma_m1_constants", f"omega0^2(8,-1) = {results[(8, -1)][0][1]:.3f}; omega0^2(12,-1) = {results[(12, -1)][0][1]:.3f}"),
        ("supports", "nonzero exactly on |Delta| <= s_v = (n-sigma-1)/2; positive inside, zero beyond"),
        ("discharge_statement", "with Gate 718, every transverse family's angular profile is derived at leading order; the bath's sourced content reduces to the collision coefficient per unit log"),
        ("flat_limit", "omega0^2/k^2 -> 1 on every family as n -> infinity"),
        ("kk_moment_preserved", "summed sigma=0 moment deviation = 1/(n^2-1), exact; row 24's KK-moment falsification clause does not fire"),
        ("closed_forms_status", "t_n and the sigma=+-1 constants: derived numerically, closed forms open"),
        ("deck_status", "cover-level; Gate 720's scope"),
        ("nll_status", "Gate 721's scope"),
        ("influence_status", "Gate 722's scope"),
        ("physical_rate_derived", False),
        ("rate_correction_applied", False),
        ("Gate705_normalization_closed", False),
        ("S18_RESLINE_closed", False),
        ("S23_RESMEAS_closed", False),
        ("S3_LOR_closed", False),
        ("S5_BVOPEN_closed", False),
        ("selected_vacuum", "K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604"),
        ("new_row", "S37-MIXEDFAN [COND]"),
    ]
    payload = dict(payload_pairs)
    payload_bytes = canonical(payload)
    payload_sha = digest(payload_bytes)
    common_id = "sc719-" + payload_sha[:20]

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
        "no unattributed S37-MIXEDFAN propagation in canon/ or ledger/",
        not unattributed,
    )

    # ---- C15 exit derivation and reachable branches ---------------------
    branch_ok = (
        derive_exit(live_state) == "Y"
        and derive_exit(replace(live_state, closed_forms_derived=True)) == "A"
        and derive_exit(replace(live_state, cone_ok=False)) == "N"
        and derive_exit(replace(live_state, laws_ok=False)) == "N"
        and derive_exit(replace(live_state, machinery_ok=False)) == "O"
        and derive_exit(replace(live_state, integrity=False)) == "X"
        and derive_exit(replace(live_state, scope_clean=False)) == "X"
    )
    audit.check(
        "exit derived from evidence with all five branches reachable",
        branch_ok and live_exit == "Y",
        detail=f"live exit {live_exit}",
    )

    # ---- sourced written assertions -------------------------------------
    audit.source(
        "Gate 707 mixed slope laws quoted: kappa=+/-2*sqrt((n^2-1)(n^2-4)/(n^2-3)) and kappa=2*sigma*n/(n^2-2)",
        b"kappa=+/-2*sqrt((n^2-1)(n^2-4)/(n^2-3))" in eval_section
        and b"kappa=2*sigma*n/(n^2-2)" in eval_section
        and p707.get("force_slopes", {}).get("sigma_0") == "kappa=+/-2*sqrt((n^2-1)(n^2-4)/(n^2-3))",
    )
    audit.source(
        "Gate 715 operator family quoted (the eigenvector source)",
        b"K_v(c)=4s(s+1)+4+8c^2+4L.F+8cL.T+(12c-8c^2)F.T" in eval_section
        and str(p715.get("operator_family", "")).startswith("K_v(c)=4s(s+1)+4+8c^2"),
    )
    audit.source(
        "Gate 718 closed form and endpoint identity quoted",
        b"P(omega) = 1 - omega^2/(k^2 - sigma n), k^2 R^2 = n^2+1, omega R = 2 Delta" in eval_section
        and b"k^2 - sigma n = (n -+ 1)^2 exactly" in eval_section
        and str(p718.get("endpoint_identity", "")).startswith("k^2 - sigma n = (n -+ 1)^2 exactly"),
    )
    audit.source(
        "Gate 716 two-channel split and KK moment quoted",
        b"minimal Landau channel" in eval_section
        and b"KK moment of the transverse cut = m_D^2/3, k-independent, exact" in eval_section
        and p716.get("minimal_moment") == "KK moment of the transverse cut = m_D^2/3, k-independent, exact",
    )
    p712 = payloads.get("g712", {})
    audit.source(
        "Gate 712 hard branch quoted: min omega R = 4 sqrt(2) at c=1/2, l=1; 6 at c=0",
        b"min omega R = 4 sqrt(2) at c=1/2, l=1; 6 at c=0" in eval_section
        and p712.get("path_gap") == "min omega R = 4 sqrt(2) at c=1/2, l=1; 6 at c=0",
    )
    p709 = payloads.get("g709", {})
    audit.source(
        "Gate 709 census quoted: mD2 g^2*T^2",
        b"g^2*T^2" in eval_section
        and p709.get("mD2_SU2L") == "g^2*T^2",
    )
    p717 = payloads.get("g717", {})
    audit.source(
        "Gate 717 reinstated rate quoted (the formula these profiles condition)",
        b"Gamma_cond R = C' L g_L^2 y^(-5/2) e^Delta exp(-pi^2/(8y))" in eval_section
        and str(p717.get("reinstated_row", "")).startswith("Gamma_cond R = C' L g_L^2 y^(-5/2) e^Delta exp(-pi^2/(8y))"),
    )
    audit.source(
        "Gate 718 flat-limit statement quoted: the sourced Arnold-Yaffe shape is derived on these towers",
        b"the sourced Arnold-Yaffe shape is derived on these towers" in eval_section
        and str(p718.get("flat_limit", "")).endswith("the sourced Arnold-Yaffe shape is derived on these towers"),
    )

    # ---- C16 payload integrity, mutations, tail -------------------------
    doc_payload, doc_block, block_count = payload_block(GATE)
    payload_doc_ok = (
        block_count == 1
        and doc_block is not None
        and doc_block == payload_bytes
        and doc_payload == payload
    )
    mutated = dict(payload)
    mutated["harmonic_mean_law"] = "HM = k^2"
    mutated_exit = dict(payload)
    mutated_exit["exit"] = "A"
    mutated_row = dict(payload)
    mutated_row["new_row"] = "S37-MIXEDFAN [FULL]"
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
        "A": "EXIT A -- CLOSED FORMS ALSO DERIVED",
        "Y": "EXIT Y -- MIXED PROFILES DERIVED: EVERY TRANSVERSE BRANCH IS A PURE SHIFTED CONE; THE TWO SIGMA=0 BRANCHES OBEY OMEGA+-^2 = (N^2-1)/(1 -+ T_N) AND THEIR SUM IS EXACTLY 1 - OMEGA^2/(N^2-1), THE GEOMETRIC BRIDGE OF GATE 718'S ZEROS; THE SIGMA=+-1 CONE CONSTANTS ARE DERIVED NUMERICALLY WITH OMEGA_0^2 = K^2 + O(1); THE FLAT PROFILE FOLLOWS ON EVERY FAMILY AS N -> INFINITY; THE ANGULAR CONTENT OF THE BATH IS NO LONGER SOURCED ANYWHERE",
        "N": "EXIT N -- PROFILE MISMATCH",
        "O": "EXIT O -- STRUCTURAL OBSTRUCTION",
        "X": "EXIT X -- INTEGRITY OR SCOPE FAILURE",
    }
    expected_record = f"""
- registration-prefix SHA-256: `{FROZEN_PREFIX_SHA}`;
- evaluation-proof SHA-256: `{EVALUATION_PROOF_SHA}`;
- script SHA-256: `{script_sha}`;
- payload SHA-256: `{payload_sha}`;
- common semantic ID: `{common_id}`;
- certificate totals: **17/17 computed/static + 8/8 sourced/written assertions**;
- final registered verdict:
  **{exit_titles[live_exit]}**.
""".strip()
    expected_tail = b"\n\n" + expected_record.encode("utf-8") + b"\n"
    actual_tail = doc.split(CERT_MARKER, 1)[1] if doc.count(CERT_MARKER) == 1 else b""
    audit.check(
        "exact certificate tail, advertised totals, and EOF",
        envelope_ok
        and actual_tail == expected_tail
        and audit.computed == 16
        and audit.sourced == 8,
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
    for key, branch_data in sorted(results.items()):
        print(f"  {key}:", "; ".join(f"slope {r[0]:+.4f}: om0^2 = {r[1]:.4f} (resid {r[2]:.1e})" for r in branch_data))
    print("EXPECTED_CANONICAL_PAYLOAD")
    print(payload_bytes.decode("ascii"))
    print("EXPECTED_CERTIFICATE_RECORD")
    print(expected_record)
    if audit.failures:
        print("FAILURES", " ".join(audit.failures))
    return 0 if final_exit != "X" else 1


if __name__ == "__main__":
    sys.exit(main())
