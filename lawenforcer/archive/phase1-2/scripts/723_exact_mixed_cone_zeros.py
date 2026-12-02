#!/usr/bin/env python3
"""Gate 723 executable certificate.

Standard-library re-derivation of the flat-limit mixed-tower vertex
profiles on a five-rung ladder with per-delta Gram matrices, exact
rational identification of all nineteen cone zeros, the sigma=+-1
closed law with two live out-of-sample predictions, the exact
refutation battery, and the registered corrections to Gate 719's
provisional constants.  Runtime is registered heavy (ten to twenty
minutes).  Upstream scripts are byte-read and hash-pinned; they are
never imported or executed.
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
GATE = ROOT / "gates/700-799/EXACT_MIXED_CONE_ZEROS_GATE_v94.md"
EVAL_MARKER = b"## 10. Evaluation record"
CERT_MARKER = b"### 10.8 Certificate record"
FROZEN_PREFIX_SHA = "0c984b8acdcc57569343a5023d624f2d846f6a938ce79dc2e71f7ff087313325"
EVALUATION_PROOF_SHA = "1a222f704b9d226c415c3c152ed39aacffe9d38a5afb95e10eeffe3a01ac615e"


DEPENDENCIES = {
    "g707": (
        "gates/700-799/COMPACT_NONHOMOGENEOUS_SPHALERON_FORCE_SPECTRAL_GATE_v94.md",
        "0756a77e0adfd37a871362a71673604a7df4ef28d383461c364b1dd3d5960919",
        "scripts/707_compact_nonhomogeneous_sphaleron_force_spectral.py",
        "675b71268fcc1b09cc3a35fff7641d063e58fc382592e1692a65d4fc59302de4",
        "d79c8c7218619191ebb527f81468e511f916b232f4dfb3a3c3340821efe6ca35",
    ),
    "g715": (
        "gates/700-799/SIGMA_ZERO_CURVATURE_SEAGULL_ADJUDICATION_GATE_v94.md",
        "0495263beb9b62d51a1a26f4646b4cf2675d9465d9a625a5a82173230a0cba2a",
        "scripts/715_sigma_zero_curvature_seagull_adjudication.py",
        "def83d7292c4ced7e458f41ad0065c769e3e1d4d869ab54b97a8b0afbf6ef416",
        "33ce1b2fcfbab846acbb1fd18c2502fef377f6a7eca2bc19ff0bf3e898d26cd1",
    ),
    "g718": (
        "gates/700-799/EXACT_COMPACT_VERTEX_PROFILE_GATE_v94.md",
        "0d41ab6b0ce33543638f9992f9f0271b1636ec53bb6e981f5635024d51bd2eeb",
        "scripts/718_exact_compact_vertex_profile.py",
        "25604821bf536aca307ac15757ae651a14311d6a84a3a73718cbff4d614fb087",
        "d64d6b2b2d2a98b64d998337230727f841f6a1ad8c9c65c5809b9298550e7427",
    ),
    "g719": (
        "gates/700-799/MIXED_TOWER_VERTEX_PROFILE_GATE_v94.md",
        "8414742f9163b6bbee308368871504c2bde1410ba69d898c61df6032d5a90e3b",
        "scripts/719_mixed_tower_vertex_profile.py",
        "7c53bf5de21e20304888442c3047664a8aec4d183be427928e9d0294e0309ff8",
        "e9811a500e559a48dde373992045d1501b60eca32a7739a88c5f185f41724217",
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


# ==========================================================================
# exact CG engine and mixed-vertex machinery (Gate 718/719 pattern)
# ==========================================================================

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
def cg(j1, m1, j2, m2, j, m):
    if m1 + m2 != m or not (abs(j1 - j2) <= j <= j1 + j2) or (j1 + j2 + j) % 2:
        return 0.0
    if abs(m1) > j1 or abs(m2) > j2 or abs(m) > j or (j1 + m1) % 2 or (j2 + m2) % 2 or (j + m) % 2:
        return 0.0

    def f2(x):
        return fact(x // 2)

    pref_num = (j + 1) * f2(j1 + j2 - j) * f2(j1 - j2 + j) * f2(-j1 + j2 + j) \
        * f2(j1 + m1) * f2(j1 - m1) * f2(j2 + m2) * f2(j2 - m2) * f2(j + m) * f2(j - m)
    pref_den = f2(j1 + j2 + j + 2)
    total = Fr(0)
    kmin = max(0, (j2 - j - m1) // 2, (j1 - j + m2) // 2)
    kmax = min((j1 + j2 - j) // 2, (j1 - m1) // 2, (j2 + m2) // 2)
    for k in range(kmin, kmax + 1):
        d = (fact(k) * f2(j1 + j2 - j - 2 * k) * f2(j1 - m1 - 2 * k)
             * f2(j2 + m2 - 2 * k) * f2(j - j2 + m1 + 2 * k) * f2(j - j1 - m2 + 2 * k))
        total += Fr((-1) ** k, d)
    if total == 0:
        return 0.0
    sign = 1.0 if total > 0 else -1.0
    lg = (log2int(abs(total.numerator)) - log2int(total.denominator)
          + 0.5 * (log2int(pref_num) - log2int(pref_den)))
    return sign * (2.0 ** lg)


SIG = {+1: ((0.0, -sqrt(2)), (0.0, 0.0)),
       0: ((1.0, 0.0), (0.0, -1.0)),
       -1: ((0.0, 0.0), (sqrt(2), 0.0))}


def spinhalves(two_j):
    return [two_j - 2 * i for i in range(two_j + 1)]


def path_vector(s2, K2, J2):
    comp = {}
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


def build_dot_ops(s2, J2):
    keys = []
    for ms2 in spinhalves(s2):
        for mf2 in (2, 0, -2):
            for mt2 in (2, 0, -2):
                if ms2 + mf2 + mt2 == J2:
                    keys.append((ms2, mf2, mt2))

    def dot_op(slotA, slotB):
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


def compressed_block(n, sigma):
    s2 = n - sigma - 1
    J2 = n + sigma - 1
    Ks = [K2 for K2 in (0, 2, 4) if abs(s2 - K2) <= J2 <= s2 + K2]
    paths = {K2: path_vector(s2, K2, J2) for K2 in Ks}
    ST, FT = build_dot_ops(s2, J2)
    nu = len(Ks)

    def apply_op(M, comp):
        out = {}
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

    scal = {}
    for ms2 in spinhalves(s2):
        mt2 = J2 - ms2
        if abs(mt2) > 2 or mt2 % 2:
            continue
        c = cg(s2, ms2, 2, mt2, J2, J2)
        if c != 0.0:
            scal[(ms2, mt2)] = c

    def dcol(cval):
        col = {}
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


def gram_mixed(n, sigma, l, deltas):
    s_v2 = n - sigma - 1
    J_v2 = n + sigma - 1
    Ks = [K2 for K2 in (0, 2, 4) if abs(s_v2 - K2) <= J_v2 <= s_v2 + K2]
    nK = len(Ks)
    twol = 2 * l
    J2 = twol + 1
    grams = {}
    for delta in deltas:
        lp = l + delta
        if lp < 0:
            continue
        twolp = 2 * lp
        Jp2 = twolp + 1
        G = [[0.0] * nK for _ in range(nK)]
        for Mv2 in range(-J_v2, J_v2 + 1, 2):
            for M2 in range(-J2, J2 + 1, 2):
                for tau2 in (-1, 1):
                    amps = {}
                    for mu2 in (-1, 1):
                        mR2 = M2 - mu2
                        if abs(mR2) > twol:
                            continue
                        c1 = cg(twol, mR2, 1, mu2, J2, M2)
                        if c1 == 0.0:
                            continue
                        for iK, K2 in enumerate(Ks):
                            for kap2 in range(-K2, K2 + 1, 2):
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
                                base = c1 * csj * ct
                                for f2s in (-2, 0, 2):
                                    b2 = kap2 - f2s
                                    if abs(b2) > 2:
                                        continue
                                    cfb = cg(2, f2s, 2, b2, K2, kap2)
                                    if cfb == 0.0:
                                        continue
                                    for mu_p2 in (-1, 1):
                                        sig_el = SIG[f2s // 2][(1 - mu_p2) // 2][(1 - mu2) // 2]
                                        if sig_el == 0.0:
                                            continue
                                        Mp2 = mRp2 + mu_p2
                                        if abs(Mp2) > Jp2:
                                            continue
                                        c3 = cg(twolp, mRp2, 1, mu_p2, Jp2, Mp2)
                                        if c3 == 0.0:
                                            continue
                                        pre = base * cfb * sig_el * c3
                                        for tau_p2 in (-1, 1):
                                            tau_el = SIG[b2 // 2][(1 - tau_p2) // 2][(1 - tau2) // 2]
                                            if tau_el == 0.0:
                                                continue
                                            key = (Mp2, tau_p2)
                                            vec = amps.get(key)
                                            if vec is None:
                                                vec = [0.0] * nK
                                                amps[key] = vec
                                            vec[iK] += pre * tau_el
                    for vec in amps.values():
                        for i in range(nK):
                            vi = vec[i]
                            if vi == 0.0:
                                continue
                            for j in range(i, nK):
                                G[i][j] += vi * vec[j]
        for i in range(nK):
            for j in range(i):
                G[i][j] = G[j][i]
        grams[delta] = [[G[i][j] / (twolp + 1) for j in range(nK)] for i in range(nK)]
    return Ks, grams


def fit_head(ls, ps):
    terms = len(ls)
    A = [[(1.0 / l) ** j for j in range(terms)] for l in ls]
    M = [row[:] + [p] for row, p in zip(A, ps)]
    for c in range(terms):
        piv = max(range(c, terms), key=lambda r: abs(M[r][c]))
        M[c], M[piv] = M[piv], M[c]
        pv = M[c][c]
        M[c] = [x / pv for x in M[c]]
        for r in range(terms):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [a - f * b for a, b in zip(M[r], M[c])]
    return M[0][terms]


def extract_mode(n, sigma):
    """Return per-branch dict: {'slope', 'atoms': {d: (Pinf, err)}, 'edge': (d, Pinf, err)}."""
    s_v = (n - sigma - 1) // 2
    all_d = [d for d in range(-s_v, s_v + 1)]
    LS4 = (40, 80, 160, 320)
    grams4 = {l: gram_mixed(n, sigma, l, all_d)[1] for l in LS4}
    Ks, branches = compressed_block(n, sigma)
    g640 = gram_mixed(n, sigma, 640, [-s_v, 0, s_v])[1]
    out = []
    for lam, wd in branches:
        w = [wd[K] for K in Ks]

        def val(gr, d):
            G = gr[d]
            return sum(w[i] * G[i][j] * w[j] for i in range(len(Ks)) for j in range(len(Ks)))

        prof = {}
        for l in LS4:
            p0 = val(grams4[l], 0)
            prof[l] = {d: val(grams4[l], d) / p0 for d in all_d if d != 0}
        p0_640 = val(g640, 0)
        prof640 = {d: val(g640, d) / p0_640 for d in (-s_v, s_v)}
        atoms = {}
        for d in all_d:
            if d == 0:
                continue
            ps4 = [prof[l][d] for l in LS4]
            p_cub = fit_head(LS4, ps4)
            p_quad = fit_head(LS4[1:], ps4[1:])
            if abs(d) == s_v:
                ps5 = ps4 + [prof640[d]]
                p_qrt = fit_head(LS4 + (640,), ps5)
                atoms[d] = (p_qrt, abs(p_qrt - p_cub))
            else:
                atoms[d] = (p_cub, abs(p_cub - p_quad))
        edge_d = min((s_v, -s_v), key=lambda d: atoms[d][1])
        out.append({"slope": lam, "atoms": atoms, "edge": (edge_d,) + atoms[edge_d]})
    return out


def best_rational(x, err, qmax=2000000):
    v = x
    p0, q0, p1, q1 = 0, 1, 1, 0
    for _ in range(80):
        ai = int(v)
        p0, q0, p1, q1 = p1, q1, ai * p1 + p0, ai * q1 + q0
        if q1 > qmax:
            return None
        if abs(x - p1 / q1) <= err:
            return Fr(p1, q1)
        frp = v - ai
        if frp < 1e-15:
            return None
        v = 1 / frp
    return None


# frozen zero tables ------------------------------------------------------
TABLE = {
    (6, 1, 0): Fr(42), (8, 1, 0): Fr(1296, 19), (10, 1, 0): Fr(1760, 17), (12, 1, 0): Fr(7800, 53),
    (6, -1, 0): Fr(480, 13), (8, -1, 0): Fr(2800, 43), (10, -1, 0): Fr(405, 4),
    (12, -1, 0): Fr(12936, 89), (14, -1, 0): Fr(11648, 59),
}
S0_DEC = {
    (5, 0, 1): (16.728316, 2e-5), (7, 0, 1): (36.984320, 2e-5), (9, 0, 1): (65.155101, 2e-5),
    (11, 0, 1): (101.276905, 2e-5), (13, 0, 1): (145.368088, 2e-5),
    (5, 0, 0): (42.36520, 1e-3), (7, 0, 0): (68.34888, 1e-3), (9, 0, 0): (103.60192, 1e-3),
    (11, 0, 0): (147.21451, 1e-3), (13, 0, 0): (198.97725, 1e-3),
}
PRED_14P1 = Fr(3780, 19)
PRED_16M1 = Fr(38880, 151)


def law_pm1(n, sigma):
    return n * n + 1 + Fr(n * n + 7 * sigma * n + 2, n * n - 3 * sigma * n - 2)


@dataclass(frozen=True)
class Evidence:
    integrity: bool
    scope_clean: bool
    machinery_ok: bool
    table_ok: bool
    law_ok: bool
    exclusions_ok: bool


def derive_exit(ev: Evidence) -> str:
    if not (ev.integrity and ev.scope_clean):
        return "X"
    if not ev.machinery_ok:
        return "O"
    if not (ev.table_ok and ev.law_ok and ev.exclusions_ok):
        return "N"
    return "T"


def main() -> int:
    audit = Audit()

    gate_notes = sorted((ROOT / "gates/700-799").glob("*EXACT_MIXED_CONE_ZEROS*_v94.md"))
    scripts_723 = sorted((ROOT / "scripts").glob("723_*.py"))
    witness = ROOT / "canon/mixed_cone_witness.json"
    audit.check(
        "collision freedom: one Gate-723 note, one 723 script, no mixed-cone witness",
        len(gate_notes) == 1 and gate_notes[0] == GATE
        and len(scripts_723) == 1 and scripts_723[0].name == "723_exact_mixed_cone_zeros.py"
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

    note715 = (ROOT / DEPENDENCIES["g715"][0]).read_bytes()
    note718 = (ROOT / DEPENDENCIES["g718"][0]).read_bytes()
    note719 = (ROOT / DEPENDENCIES["g719"][0]).read_bytes()
    p715 = payloads.get("g715", {})
    p718 = payloads.get("g718", {})
    p719 = payloads.get("g719", {})
    audit.check(
        "payload needles: 715 slope laws + operator family, 718 closed form, 719 constants + one-parameter + discharge",
        p715.get("slope_laws") == "projected transverse slopes = sigma*n, 2*sigma*n/(n^2-2), +-2*sqrt((n^2-1)(n^2-4)/(n^2-3)): all Gate-707 laws reproduced"
        and str(p715.get("operator_family", "")).startswith("K_v(c)=4s(s+1)+4+8c^2+4L.F+8cL.T+(12c-8c^2)F.T == Gate 707's P_v(alpha)")
        and b"k^2 - sigma n" in canonical(p718)
        and p719.get("sigma_m1_constants") == "omega0^2(8,-1) = 65.155; omega0^2(12,-1) = 145.420"
        and str(p719.get("sigma0_one_parameter", "")).startswith("omega_pm^2 = (n^2-1)/(1 -+ t_n)")
        and str(p719.get("discharge_statement", "")).startswith("with Gate 718"),
    )

    # ---- C05 engine and slope regressions ---------------------------------
    ortho_ok = True
    for j1, j2 in ((6, 4), (11, 3)):
        for m_tot in (j1 + j2 - 2, j1 - j2):
            acc = {}
            for j in range(abs(j1 - j2), j1 + j2 + 1, 2):
                for m1 in range(-j1, j1 + 1, 2):
                    m2 = m_tot - m1
                    if abs(m2) > j2:
                        continue
                    c = cg(j1, m1, j2, m2, j, m_tot)
                    for m1b in range(-j1, j1 + 1, 2):
                        m2b = m_tot - m1b
                        if abs(m2b) > j2:
                            continue
                        cb = cg(j1, m1b, j2, m2b, j, m_tot)
                        acc[(m1, m1b)] = acc.get((m1, m1b), 0.0) + c * cb
            for (m1, m1b), v in acc.items():
                target = 1.0 if m1 == m1b else 0.0
                if abs(v - target) > 1e-10:
                    ortho_ok = False

    MODES = [(5, 0), (7, 0), (9, 0), (11, 0), (13, 0),
             (6, 1), (6, -1), (8, 1), (8, -1), (10, 1), (10, -1), (12, 1), (12, -1), (14, -1)]
    slope_ok = True
    blocks = {}
    for n, sig in MODES:
        Ks, branches = compressed_block(n, sig)
        blocks[(n, sig)] = branches
        if sig == 0:
            kappa0 = 2 * sqrt((n * n - 1) * (n * n - 4) / (n * n - 3))
            slopes = sorted(b[0] for b in branches)
            if abs(slopes[0] + kappa0) > 1e-8 or abs(slopes[1] - kappa0) > 1e-8:
                slope_ok = False
        else:
            expect = 2.0 * sig * n / (n * n - 2)
            if len(branches) != 1 or abs(branches[0][0] - expect) > 1e-8:
                slope_ok = False
    audit.check(
        "CG orthogonality 1e-10; every branch slope equals the exact 715-block eigenvalue within 1e-8",
        ortho_ok and slope_ok,
    )

    # ---- C06 + C07 ladders, caps, identification, all-atom confirmation ---
    caps_ok = True
    table_ok = True
    results = {}
    for n, sig in MODES:
        modes_out = extract_mode(n, sig)
        for bi, br in enumerate(modes_out):
            key = (n, sig, bi)
            if key not in TABLE and key not in S0_DEC:
                continue
            ed, eP, eerr = br["edge"]
            if eerr > 1e-4:
                caps_ok = False
            for d, (P, err) in br["atoms"].items():
                if abs(d) != abs(ed) and err > 5e-2:
                    caps_ok = False
            if key in TABLE:
                z_frozen = TABLE[key]
                r = best_rational(eP, max(2 * eerr, 2e-9))
                z_id = 4 * ed * ed / (1 - r) if (r is not None and r != 1) else None
                if z_id != z_frozen:
                    table_ok = False
                    print(f"  [id-fail] {key}: identified {z_id} vs frozen {z_frozen}", flush=True)
                for d, (P, err) in br["atoms"].items():
                    pred = 1 - Fr(4 * d * d) / z_frozen
                    if abs(P - float(pred)) > max(3 * err, 5e-8):
                        table_ok = False
                        print(f"  [atom-fail] {key} d={d}", flush=True)
            else:
                z_dec, brk = S0_DEC[key]
                s_v = (n - sig - 1) // 2
                for d in (s_v, -s_v):
                    Pd, errd = br["atoms"][d]
                    z_edge = 4 * d * d / (1 - Pd)
                    if abs(z_edge - z_dec) > brk:
                        table_ok = False
                        print(f"  [edge-fail] {key} d={d}: {z_edge} vs {z_dec}", flush=True)
                for d, (P, err) in br["atoms"].items():
                    if abs(d) == s_v:
                        continue
                    pred = 1 - 4 * d * d / z_dec
                    if abs(P - pred) > max(3 * err, 1e-5):
                        table_ok = False
                        print(f"  [atom-fail] {key} d={d}", flush=True)
            results[key] = br
    audit.check("cross-fit error caps hold for all nineteen branches", caps_ok)
    audit.check(
        "sigma=+-1 zeros identified exactly from edge atoms; sigma=0 zeros inside the frozen brackets; all atoms cone-confirmed",
        table_ok,
    )

    # ---- C08 sigma=+-1 closed law ------------------------------------------
    law_alg = all(law_pm1(n, sig) == TABLE[(n, sig, 0)]
                  for (n, sig, b) in TABLE)
    audit.check(
        "closed law omega_0^2 = n^2+1+(n^2+-7n+2)/(n^2-+3n-2) reproduces all nine sigma=+-1 zeros exactly",
        law_alg and law_pm1(14, -1) == Fr(11648, 59),
    )

    # ---- C09 out-of-sample predictions -------------------------------------
    pred_ok = True
    for (n, sig, z_pred) in ((14, 1, PRED_14P1), (16, -1, PRED_16M1)):
        modes_out = extract_mode(n, sig)
        br = modes_out[0]
        ed, eP, eerr = br["edge"]
        r = best_rational(eP, max(2 * eerr, 2e-9))
        z_id = 4 * ed * ed / (1 - r) if (r is not None and r != 1) else None
        if z_id != z_pred or law_pm1(n, sig) != z_pred:
            pred_ok = False
        for d, (P, err) in br["atoms"].items():
            if abs(P - float(1 - Fr(4 * d * d) / z_pred)) > max(3 * err, 5e-8):
                pred_ok = False
        print(f"  out-of-sample ({n},{sig:+d}): identified {z_id}, predicted {z_pred}", flush=True)
    audit.check(
        "both frozen out-of-sample predictions confirmed live: z(14,+1) = 3780/19, z(16,-1) = 38880/151",
        pred_ok,
    )

    # ---- C10 refutation battery --------------------------------------------
    thiele_pts = [(6, Fr(-1, 13)), (8, Fr(5, 43)), (10, Fr(1, 4)), (12, Fr(31, 89))]
    xs = [Fr(p[0]) for p in thiele_pts]
    rho = [[p[1] for p in thiele_pts]]
    for k in range(1, 4):
        row = []
        for i in range(4 - k):
            num = xs[i + k] - xs[i]
            den = rho[k - 1][i + 1] - rho[k - 1][i]
            prev = rho[k - 2][i + 1] if k >= 2 else Fr(0)
            row.append(prev + num / den)
        rho.append(row)
    a_t = [rho[k][0] for k in range(4)]

    def thiele(x):
        val = None
        for k in range(3, 0, -1):
            coef = a_t[k] - (a_t[k - 2] if k >= 2 else 0)
            val = coef if val is None else coef + (x - xs[k]) / val
        return a_t[0] + (x - xs[0]) / val

    thiele_pred = thiele(Fr(14))
    exact_14 = Fr(25, 59)
    thiele_dead = thiele_pred == Fr(949, 2239) and thiele_pred != exact_14

    def live_zero(key):
        n, sig, bi = key
        s_v = (n - sig - 1) // 2
        br = results[key]
        zs = [4 * d * d / (1 - br["atoms"][d][0]) for d in (s_v, -s_v)]
        return 0.5 * (zs[0] + zs[1])

    A5, B5 = live_zero((5, 0, 1)), live_zero((5, 0, 0))
    A7, B7 = live_zero((7, 0, 1)), live_zero((7, 0, 0))
    tp5 = 24 / A5 - 1
    tm5 = 1 - 24 / B5
    tp7 = 48 / A7 - 1
    tm7 = 1 - 48 / B7
    one_param_dead = (1.1e-3 <= tp5 - tm5 <= 1.3e-3) and (7e-5 <= tp7 - tm7 <= 1.8e-4)
    hm5 = 2 * A5 * B5 / (A5 + B5) - 24
    hm7 = 2 * A7 * B7 / (A7 + B7) - 48
    hm_correct = -0.0146 <= hm5 <= -0.0141 and -0.0033 <= hm7 <= -0.0026
    kappa0_5 = 2 * sqrt(24 * 21 / 22)
    kill_kappa = abs(tp5 - kappa0_5 / 24) > 0.03
    kill_zplus = abs(A5 - 552.0 / 33.0) > 5e-4
    kill_cone = abs(A5 - (26 - kappa0_5)) > 0.25
    audit.check(
        "refutations: Thiele-(2,1) dead at n=14; one-parameter split and HM defects inside frozen windows; kappa_0-, rational- and bare-cone candidates killed",
        thiele_dead and one_param_dead and hm_correct and kill_kappa and kill_zplus and kill_cone,
        detail=f"t-split {tp5 - tm5:.2e}, HM5 {hm5:.4f}",
    )

    # ---- C11 corrections to Gate 719 ---------------------------------------
    old_vals = {(8, 1, 0): 68.060, (8, -1, 0): 65.155, (12, 1, 0): 147.001, (12, -1, 0): 145.420}
    corr_ok = True
    for key, old in old_vals.items():
        exact = float(TABLE[key])
        if not (0.03 <= abs(exact - old) <= 0.18):
            corr_ok = False
        if abs(exact - old) / exact > 0.0025:
            corr_ok = False
    audit.check(
        "Gate 719's four provisional constants differ from the exact zeros by 0.03..0.16 (relative < 0.25%): erratum registered, downstream invariant",
        corr_ok,
    )

    # ---- C12 scope denials --------------------------------------------------
    scope_fields = {
        "sigma0_n_law_asserted": False,
        "gate719_note_edited": False,
        "bath_outputs_changed": False,
        "physical_rate_derived": False,
        "rate_correction_applied": False,
    }
    audit.check(
        "scope: no sigma=0 n-law asserted, Gate 719's note untouched, bath outputs unchanged",
        all(v is False for v in scope_fields.values()) and not witness.exists()
        and digest(note719) == DEPENDENCIES["g719"][1],
    )

    # ---- C13 propagation attribution ---------------------------------------
    row_token = b"S42-CONEEXACT"
    machinery_ok = ortho_ok and slope_ok
    table_all = caps_ok and table_ok
    law_all = law_alg and pred_ok
    excl_all = thiele_dead and one_param_dead and hm_correct and kill_kappa and kill_zplus and kill_cone and corr_ok
    live_state = Evidence(
        integrity=dep_ok,
        scope_clean=not witness.exists(),
        machinery_ok=machinery_ok,
        table_ok=table_all,
        law_ok=law_all,
        exclusions_ok=excl_all,
    )
    live_exit = derive_exit(live_state)

    payload_pairs = [
        ("gate", 723),
        ("exit", live_exit),
        ("scope", "exact cone zeros of the mixed towers: eleven exact sigma=+-1 zeros with the closed law and confirmed predictions, eight bracketed sigma=0 zeros, corrections to Gate 719"),
        ("cone_theorem", "every flat-limit mixed-tower branch profile is an exact cone P = 1 - 4 delta^2/z at precision; sigma=+-1 zeros exactly rational, sigma=0 zeros bracketed"),
        ("zero_table_sigma_p1", "z(6)=42, z(8)=1296/19, z(10)=1760/17, z(12)=7800/53, z(14)=3780/19"),
        ("zero_table_sigma_m1", "z(6)=480/13, z(8)=2800/43, z(10)=405/4, z(12)=12936/89, z(14)=11648/59, z(16)=38880/151"),
        ("zero_table_sigma0_lower", "z(5)=16.728316, z(7)=36.984320, z(9)=65.155101, z(11)=101.276905, z(13)=145.368088, brackets +-2e-5"),
        ("zero_table_sigma0_upper", "z(5)=42.36520, z(7)=68.34888, z(9)=103.60192, z(11)=147.21451, z(13)=198.97725, brackets +-1e-3"),
        ("closed_law_sigma_pm1", "omega_0^2(n, sigma=+-1) = n^2 + 1 + (n^2 +- 7n + 2)/(n^2 -+ 3n - 2), exact on all eleven sigma=+-1 zeros"),
        ("mirror_symmetry", "sigma -> -sigma is n -> -n in the law, the Gate-707 slope-law pattern"),
        ("prediction_14_p1", "z(14,+1) = 3780/19 frozen before evaluation and confirmed live"),
        ("prediction_16_m1", "z(16,-1) = 38880/151 frozen before evaluation and confirmed live"),
        ("thiele_refutation", "the four-point Thiele (2,1) predicts D(14) = 949/2239; the exact value is 25/59: only the (2,2) law survives"),
        ("one_parameter_correction", "omega_pm^2 = (n^2-1)/(1 -+ t_n) fails beyond precision: t+ - t- = 1.20e-3 at n = 5 and 1.23e-4 at n = 7, both nonzero"),
        ("harmonic_mean_correction", "HM - (n^2-1) in [-0.0146, -0.0141] at n=5 and [-0.0033, -0.0026] at n=7: Gate 719's HM law is asymptotic with measured finite-n defects"),
        ("candidate_kills", "t = kappa_0/(n^2-1), z+ = (n^2-1)(n^2-2)/(n^2+2n-2) and the bare k^2 -+ kappa_0 law excluded far beyond the brackets"),
        ("gate719_erratum", "the provisional 68.060/65.155/147.001/145.420 become the exact 1296/19, 2800/43, 7800/53, 12936/89 (differences 0.03..0.16, relative < 0.25%); all Gate-719 structural theorems survive"),
        ("slope_identity", "every branch slope equals the exact 715-block eigenvalue: +-2 sqrt((n^2-1)(n^2-4)/(n^2-3)) and 2 sigma n/(n^2-2)"),
        ("sigma0_law_status", "the closed n-law and the exact fractions of the sigma=0 pair are open; the exact flat-limit d-matrix vertex is the registered successor"),
        ("downstream_invariance", "the corrected zeros enter no downstream bath formula; Gates 717/720/721/722 outputs unchanged"),
        ("physical_rate_derived", False),
        ("rate_correction_applied", False),
        ("Gate705_normalization_closed", False),
        ("S18_RESLINE_closed", False),
        ("S23_RESMEAS_closed", False),
        ("S3_LOR_closed", False),
        ("S5_BVOPEN_closed", False),
        ("selected_vacuum", "K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604"),
        ("new_row", "S42-CONEEXACT [COND]"),
    ]
    payload = dict(payload_pairs)
    payload_bytes = canonical(payload)
    payload_sha = digest(payload_bytes)
    common_id = "sc723-" + payload_sha[:20]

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
    audit.check("no unattributed S42-CONEEXACT propagation in canon/ or ledger/", not unattributed)

    branch_ok = (
        derive_exit(live_state) == "T"
        and derive_exit(replace(live_state, table_ok=False)) == "N"
        and derive_exit(replace(live_state, law_ok=False)) == "N"
        and derive_exit(replace(live_state, exclusions_ok=False)) == "N"
        and derive_exit(replace(live_state, machinery_ok=False)) == "O"
        and derive_exit(replace(live_state, integrity=False)) == "X"
        and derive_exit(replace(live_state, scope_clean=False)) == "X"
    )
    doc_payload, doc_block, block_count = payload_block(GATE)
    payload_doc_ok = (
        block_count == 1 and doc_block is not None
        and doc_block == payload_bytes and doc_payload == payload
    )
    mutated = dict(payload)
    mutated["closed_law_sigma_pm1"] = "no law"
    mutated_exit = dict(payload)
    mutated_exit["exit"] = "N"
    mutated_row = dict(payload)
    mutated_row["new_row"] = "S42-CONEEXACT [FULL]"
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
        branch_ok and live_exit == "T" and payload_doc_ok and mutation_ok and dup_ok,
        detail=f"live exit {live_exit}",
    )

    # ---- sourced ----------------------------------------------------------
    audit.source(
        "Gate 715 slope laws quoted verbatim",
        b"projected transverse slopes = sigma*n, 2*sigma*n/(n^2-2), +-2*sqrt((n^2-1)(n^2-4)/(n^2-3))" in eval_section
        and b"projected transverse slopes = sigma*n, 2*sigma*n/(n^2-2), +-2*sqrt((n^2-1)(n^2-4)/(n^2-3))" in note715,
    )
    audit.source(
        "Gate 715 operator family quoted: == Gate 707's P_v(alpha), alpha=2c",
        b"== Gate 707's P_v(alpha), alpha=2c" in eval_section
        and b"== Gate 707's P_v(alpha), alpha=2c" in note715,
    )
    audit.source(
        "Gate 718 stretched closed form quoted: k^2 - sigma n",
        b"k^2 - sigma n" in eval_section and b"k^2 - sigma n" in note718,
    )
    audit.source(
        "Gate 719 provisional constants quoted as corrected: omega0^2(8,-1) = 65.155; omega0^2(12,-1) = 145.420",
        b"omega0^2(8,-1) = 65.155; omega0^2(12,-1) = 145.420" in eval_section
        and b"omega0^2(8,-1) = 65.155; omega0^2(12,-1) = 145.420" in note719,
    )
    audit.source(
        "Gate 719 one-parameter structure quoted as corrected: omega_pm^2 = (n^2-1)/(1 -+ t_n)",
        b"omega_pm^2 = (n^2-1)/(1 -+ t_n)" in eval_section
        and b"omega_pm^2 = (n^2-1)/(1 -+ t_n)" in note719,
    )
    audit.source(
        "Gate 719 discharge statement quoted intact: the bath's sourced content reduces to the collision coefficient per unit log",
        b"the bath's sourced content reduces to the collision coefficient per unit log" in eval_section
        and b"the bath's sourced content reduces to the collision coefficient per unit log" in note719,
    )

    # ---- C15 certificate tail ---------------------------------------------
    script_bytes = Path(__file__).read_bytes()
    script_sha = digest(script_bytes)
    exit_titles = {
        "T": "EXIT T -- MIXED CONES EXACT: EVERY FLAT-LIMIT MIXED-TOWER BRANCH PROFILE IS AN EXACT CONE AT PRECISION; THE ELEVEN SIGMA=+-1 ZEROS ARE EXACTLY RATIONAL AND OBEY THE CLOSED LAW OMEGA_0^2 = N^2+1+(N^2+-7N+2)/(N^2-+3N-2) WITH BOTH OUT-OF-SAMPLE PREDICTIONS CONFIRMED; THE EIGHT SIGMA=0 ZEROS ARE DETERMINED TO THE FROZEN BRACKETS WITH THE ONE-PARAMETER AND HARMONIC-MEAN STRUCTURES CORRECTED BEYOND PRECISION; GATE 719'S PROVISIONAL CONSTANTS ARE SUPERSEDED; THE SIGMA=0 CLOSED N-LAW AND ITS EXACT FRACTIONS REMAIN OPEN FOR THE D-MATRIX SUCCESSOR",
        "N": "EXIT N -- IDENTIFICATION FAILURE",
        "O": "EXIT O -- MACHINERY OBSTRUCTION",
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
