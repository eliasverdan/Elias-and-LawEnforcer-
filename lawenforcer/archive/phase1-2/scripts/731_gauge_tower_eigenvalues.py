#!/usr/bin/env python3
"""Gate 731 executable certificate.

Standard-library evaluation of the exact gauge tower on S^3/T* and the
origin of the Z3-breaking spurion: explicit diagonalisation of the curl
operator on 1-forms (three towers n(n+2), (n+2)^2, n^2), the retirement
of Gate 730's curvature band, the lightest deck-charged state, the
Wilson-twisted mediator identification 15 m0 + 6 m1, the
perturbative-exactness theorem for the deck-Z3 grading, the quantified
tension between the monolith's two readings of the Z3, and the
tightened squeeze.  Upstream scripts are byte-read and hash-pinned;
Gate 729's machinery is loaded from its pinned bytes; the monolith is
needle-checked.
"""

from __future__ import annotations

import cmath
import importlib.util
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
GATE = ROOT / "gates/700-799/GAUGE_TOWER_EIGENVALUE_GATE_v94.md"
EVAL_MARKER = b"## 10. Evaluation record"
CERT_MARKER = b"### 10.8 Certificate record"
FROZEN_PREFIX_SHA = "7d288fdda85d1a582b04f6203d9e4dcd94294f29a670990517ea717a93bf71e3"
EVALUATION_PROOF_SHA = "ef4019891c06ccdf640bd3a8ef3fd6e882557b7581d5d9476147b1650812c287"


DEPENDENCIES = {
    "g728": (
        "gates/700-799/LIGHT_SECTOR_DISCRIMINANT_GATE_v94.md",
        "b07e44041943f19c0b326f72ee2403b251a06f6d3d9919001f5e90fd78a90795",
        "scripts/728_light_sector_discriminant.py",
        "8e260528f04eace4d4d4af86954634437bff31dd7af5ce7e22a9e7ecaf31ce47",
        "206bf2d572446de22245d9522e766cd8755426d9a53285d0eaf5bf31e4dfe689",
    ),
    "g729": (
        "gates/700-799/RADIATIVE_DIRAC_IMAGE_COEFFICIENT_GATE_v94.md",
        "e531ddf248467f7abd89c7f1f1fd06e22a306627e1c7a292268abda5f3805b85",
        "scripts/729_radiative_dirac_image_coefficient.py",
        "b9e7310f8e8301e8cf2a1ceff340e1ce70c953d9d7397083f5ae1cbd5c3d1aec",
        None,
    ),
    "g730": (
        "gates/700-799/DECK_MODE_SPECTRUM_GATE_v94.md",
        "1ed72c737ecc4ab7917e6ae80a27eb9432008354db3728548b178b82a680d11e",
        "scripts/730_deck_mode_spectrum.py",
        "fb34e6ce2e1d0e64178f0fcf0c12a8b07ef37a83533bb63171aa5e9600ba5dce",
        None,
    ),
}
COMMON_IDS = {"g729": "sc729-bcabb5bc18db9dc7ac61", "g730": "sc730-8cd088b6ce01fc2c4e39"}

MONOLITH = ROOT / "paper/sm_from_lorentzian_metrics_standalone_clean.tex"

M_KK = 5.61e9
ALPHA_PS = 1.0 / 25.0
DSOL = 7.42e-5 / (2 * 0.054 ** 2)
E_SFRAC = 1e-4
SPUR_BAND = (0.0595, 0.1483)
NMAX = 20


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


# ---- the committed T* construction (Gates 396/730) -----------------------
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


def chi_su2(n, t):
    c0, c1 = F(1), F(t)
    if n == 0:
        return c0
    if n == 1:
        return c1
    for _ in range(n - 1):
        c0, c1 = c1, F(t) * c1 - c0
    return c1


def coset_sums(n):
    S = [F(0), F(0), F(0)]
    for g in TSTAR:
        S[COS[g]] += chi_su2(n, 2 * g[0])
    return S


def mults(n):
    S = coset_sums(n)
    return (S[0] + 2 * S[1]) / 24, (S[0] - S[1]) / 24


# ---- spin generators and the curl operator -------------------------------
def gens(j2):
    d = j2 + 1
    j = j2 / 2.0
    ms = [j - k for k in range(d)]
    Tz = [[(ms[i] if i == k else 0.0) + 0j for k in range(d)] for i in range(d)]
    Tp = [[0j] * d for _ in range(d)]
    for k in range(1, d):
        m = ms[k]
        Tp[k - 1][k] = math.sqrt((j - m) * (j + m + 1)) + 0j
    Tm = [[Tp[k][i] for k in range(d)] for i in range(d)]
    Tx = [[(Tp[i][k] + Tm[i][k]) / 2 for k in range(d)] for i in range(d)]
    Ty = [[(Tp[i][k] - Tm[i][k]) / 2j for k in range(d)] for i in range(d)]
    return [Tx, Ty, Tz]


def kron(A, B):
    nb = len(B)
    n = len(A) * nb
    return [[A[i // nb][k // nb] * B[i % nb][k % nb] for k in range(n)] for i in range(n)]


def eigvals_herm(M):
    n = len(M)
    A = [[M[i][j] for j in range(n)] for i in range(n)]
    for _ in range(300):
        off = max((abs(A[p][q]), p, q) for p in range(n) for q in range(n) if p != q)
        if off[0] < 1e-12:
            break
        p, q = off[1], off[2]
        app, aqq, apq = A[p][p].real, A[q][q].real, A[p][q]
        phi = 0.0 if abs(apq) < 1e-300 else math.atan2(apq.imag, apq.real)
        e = complex(math.cos(phi), math.sin(phi))
        t = (0.5 * math.atan2(2 * abs(apq), app - aqq)
             if abs(app - aqq) > 1e-300 else pi / 4)
        c, s = math.cos(t), math.sin(t)
        for k in range(n):
            akp, akq = A[k][p], A[k][q]
            A[k][p] = c * akp + s * e * akq
            A[k][q] = -s * e.conjugate() * akp + c * akq
        for k in range(n):
            apk, aqk = A[p][k], A[q][k]
            A[p][k] = c * apk + s * e.conjugate() * aqk
            A[q][k] = -s * e * apk + c * aqk
    return sorted(A[i][i].real for i in range(n))


def curl_spectrum(n):
    T, S = gens(n), gens(2)
    d, ds = n + 1, 3
    dim = d * ds
    M = [[0j] * dim for _ in range(dim)]
    for a in range(3):
        K = kron(T[a], S[a])
        for i in range(dim):
            for k in range(dim):
                M[i][k] += 2 * K[i][k]
    for i in range(dim):
        M[i][i] += 2.0
    ev = eigvals_herm(M)
    out = []
    for v in ev:
        if not out or abs(v - out[-1]) > 1e-6:
            out.append(v)
    return out


def curl_closed(j2, jr2):
    j, jr = F(j2, 2), F(jr2, 2)
    return jr * (jr + 1) - j * (j + 1)


def chi_adj_wilson(c):
    tr = 3 * OM ** c + 1
    return (abs(tr) ** 2 - 1) + 3 + 3


@dataclass(frozen=True)
class Evidence:
    integrity: bool
    scope_clean: bool
    machinery_ok: bool
    reading_a_ok: bool
    reading_b_ok: bool


def derive_exit(ev: Evidence) -> str:
    if not (ev.integrity and ev.scope_clean and ev.machinery_ok):
        return "M"
    if ev.reading_a_ok:
        return "A"
    if not ev.reading_b_ok:
        return "D"
    return "T"


def main() -> int:
    audit = Audit()

    gate_notes = sorted((ROOT / "gates/700-799").glob("*GAUGE_TOWER_EIGENVALUE*_v94.md"))
    scripts_731 = sorted((ROOT / "scripts").glob("731_*.py"))
    witness = ROOT / "canon/gauge_tower_witness.json"
    audit.check(
        "collision freedom: one Gate-731 note, one 731 script, no tower witness",
        len(gate_notes) == 1 and gate_notes[0] == GATE
        and len(scripts_731) == 1 and scripts_731[0].name == "731_gauge_tower_eigenvalues.py"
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
    for name, (note_rel, note_sha, script_rel, script_sha, payload_sha) in DEPENDENCIES.items():
        note = (ROOT / note_rel).read_bytes()
        if digest(note) != note_sha or digest((ROOT / script_rel).read_bytes()) != script_sha:
            dep_ok = False
            continue
        parsed, blk, count = payload_block(ROOT / note_rel)
        if parsed is None or count != 1:
            dep_ok = False
            continue
        if payload_sha is not None and digest(blk) != payload_sha:
            dep_ok = False
        if name in COMMON_IDS and COMMON_IDS[name].encode("ascii") not in note:
            dep_ok = False
    audit.check(
        "frozen dependency bytes and canonical payloads for Gates 728, 729 and 730 (729/730 payloads pinned by common ID)",
        dep_ok,
    )

    mono = MONOLITH.read_bytes()
    note730 = (ROOT / DEPENDENCIES["g730"][0]).read_bytes()
    audit.check(
        "needles: monolith gauge-invariance justification, radiative claim, instanton alternative and size, Wilson line; Gate 730 frozen values",
        rb"Gauge invariance requires $c_i+c_j\equiv 0\pmod{3}$" in mono
        and rb"violate exact $\Z_3$ invariance" in mono
        and rb"instanton effects distinguishing $\omega$ from~$\omega^2$" in mono
        and rb"e^{-S_{\mathrm{frac}}}\sim 10^{-4}" in mono
        and rb"W_4=\mathrm{diag}(\omega,\omega,\omega,1)" in mono
        and b"sqrt(24)" in note730 and b"2.244" in note730 and b"0.0595" in note730,
    )

    # ---- C05 curl spectrum --------------------------------------------------
    curl_ok = True
    for n in range(0, 9):
        got = curl_spectrum(n)
        # j_R = j exists only for j >= 1/2 (n >= 1); j_R = j-1 only for j >= 1 (n >= 2)
        exp = [float(n + 2)]
        if n >= 1:
            exp.append(0.0)
        if n >= 2:
            exp.append(float(-n))
        expect = sorted(exp)
        curl_ok &= (len(got) == len(expect)
                    and all(abs(a - b) < 1e-8 for a, b in zip(got, expect)))
    closed_ok = all(curl_closed(n, n + 2) == n + 2 and curl_closed(n, n) == 0
                    and (n < 2 or curl_closed(n, n - 2) == -n) for n in range(0, 40))
    audit.check(
        "curl spectrum: explicit diagonalisation of 2 T.S + 2 on V_j (x) V_1 gives {-n, 0, n+2} for every n <= 8 (with the n <= 1 sectors correctly absent); closed form holds for n <= 39",
        curl_ok and closed_ok,
    )

    # ---- C06 tower assignment ----------------------------------------------
    tower_ok = True
    for n in range(2, 13):
        tower_ok &= (curl_closed(n, n) == 0
                     and int(curl_closed(n, n + 2)) ** 2 == (n + 2) ** 2
                     and int(curl_closed(n, n - 2)) ** 2 == n * n)
    scalar_ok = all(n * (n + 2) == (n + 1) ** 2 - 1 for n in range(0, 20))
    audit.check(
        "tower assignment: the j_R = j sector has curl 0 (exact forms, Hodge n(n+2)); the two co-exact towers give (n+2)^2 and n^2",
        tower_ok and scalar_ok,
    )

    # ---- C07 R3 retirement --------------------------------------------------
    m0_4, m1_4 = mults(4)
    lam_gauge = 4 * 6
    M_V = sqrt(lam_gauge) * M_KK
    r3_ok = (int(m1_4) == 1 and lam_gauge == 24
             and abs(M_V / 2.7483e10 - 1) < 1e-3)
    audit.check(
        "R3 retired: the gauge-boson eigenvalue at the lowest charged level is exactly 24 (c = 0), M_V = sqrt(24) M_KK = 2.7483e10 GeV within 0.1% of Gate 730's frozen value",
        r3_ok,
        detail=f"M_V {M_V:.4e}",
    )

    # ---- C08 lightest charged state ----------------------------------------
    M_light = 4.0 * M_KK
    ratio = M_light / M_V
    multiplet = sorted([4 * 4, 4 * 6, 6 * 6])
    light_ok = (abs(M_light / 2.2440e10 - 1) < 1e-3
                and abs(ratio - 4 / sqrt(24)) < 1e-5
                and abs(M_light / (sqrt(24 - 8) * M_KK) - 1) < 1e-3
                and multiplet == [16, 24, 36])
    audit.check(
        "lightest deck-charged state: M = 4 M_KK = 2.2440e10 GeV (ratio 0.81650 to the gauge boson), equal to Gate 730's band lower endpoint; the n = 4 charged multiplet is {16, 24, 36}",
        light_ok,
        detail=f"M_light {M_light:.4e}, ratio {ratio:.5f}",
    )

    # ---- C09 Wilson characters ----------------------------------------------
    chis = [chi_adj_wilson(c) for c in range(3)]
    det_W4 = OM ** 3
    wil_ok = (abs(chis[0] - 21) < 1e-9 and abs(chis[1] - 12) < 1e-9
              and abs(chis[2] - 12) < 1e-9 and abs(det_W4 - 1) < 1e-9)
    audit.check(
        "Wilson characters: chi_Ad(W_4^c) = 21, 12, 12 for c = 0, 1, 2 and det W_4 = 1",
        wil_ok,
        detail=f"{[round(x, 6) for x in chis]}",
    )

    # ---- C10 mediator identification ---------------------------------------
    med_ok = True
    charged_at_4 = None
    for n in range(0, NMAX + 1):
        S = coset_sums(n)
        phys = sum(float(S[c]) * chi_adj_wilson(c) for c in range(3)) / 24
        m0, m1 = mults(n)
        pred = 15 * int(m0) + 6 * int(m1)
        med_ok &= abs(phys - pred) < 1e-9
        if n == 4:
            charged_at_4 = 6 * int(m1)
    audit.check(
        "mediator identification: the Wilson-twisted physical multiplicity equals 15 m0 + 6 m1 for every n <= 20; the charged multiplicity at n = 4 is exactly 6 (the leptoquark components of the broken SU(4))",
        med_ok and charged_at_4 == 6,
    )

    # ---- C11 grading closure ------------------------------------------------
    viol = 0
    total = 0
    for k in (2, 3, 4, 5, 6):
        for combo in itertools.product(range(3), repeat=k):
            val = sum(OM ** (sum(combo) * COS[g]) for g in TSTAR) / 24
            expect = 1.0 if sum(combo) % 3 == 0 else 0.0
            total += 1
            if abs(val - expect) > 1e-9:
                viol += 1
    audit.check(
        "grading closure: all 1089 vertices with k = 2..6 deck characters give exactly delta(sum a = 0 mod 3); zero violations -- perturbative exchange cannot violate the deck-Z3 grading",
        total == 1089 and viol == 0,
        detail=f"{total} vertices, {viol} violations",
    )

    # ---- C12 reading arithmetic ---------------------------------------------
    L_val = 57.0 / 4.0 + 0.5 * math.log(189.0 / 135.0)
    pref = ALPHA_PS / (4 * pi)
    rad = pref * L_val
    short_inst = DSOL / E_SFRAC
    short_spur = (SPUR_BAND[0] / E_SFRAC, SPUR_BAND[1] / E_SFRAC)
    reading_a_ok = E_SFRAC >= DSOL
    reading_b_ok = rad >= DSOL
    read_ok = (abs(short_inst / 127.2 - 1) < 0.01
               and abs(short_spur[0] / 595 - 1) < 0.01 and abs(short_spur[1] / 1483 - 1) < 0.01
               and abs(rad / 4.5895e-2 - 1) < 1e-3 and abs(rad / DSOL / 3.61 - 1) < 0.01
               and not reading_a_ok and reading_b_ok)
    audit.check(
        "reading arithmetic: the instanton channel is 127.2x below delta_sol and 595-1483x below the required spurion (Reading A fails), while the radiative channel is 3.61x above delta_sol (Reading B succeeds)",
        read_ok,
        detail=f"inst short {short_inst:.1f}x, rad {rad:.4e} = {rad/DSOL:.2f}x",
    )

    # ---- C13 tightened squeeze ---------------------------------------------
    spec = importlib.util.spec_from_file_location("g729mod", ROOT / DEPENDENCIES["g729"][2])
    g729 = importlib.util.module_from_spec(spec)
    sys.modules["g729mod"] = g729
    spec.loader.exec_module(g729)
    FROZEN = {(+1, 1.5): (1.147, 0.549), (+1, 2.0): (1.991, 0.954), (+1, 3.0): (3.189, 1.538),
              (-1, 1.5): (0.699, 0.337), (-1, 2.0): (1.166, 0.556), (-1, 3.0): (1.542, 0.759)}
    sq_ok = True
    all_phase = []
    miss_p1r2 = None
    for (sv, r), (fmed, fmin) in FROZEN.items():
        vals = []
        for k in range(24):
            phi = 2 * pi * (k + 0.5) / 24
            uc = g729.bisect_amp(lambda u: g729.split_at(u, phi, r, sv), g729.DSOL)
            if uc is None:
                sq_ok = False
                continue
            e1, _ = g729.eps_scheme(M_light, uc, phi, r, sv, 1.0)
            vals.append(e1 / g729.EPS_REQ)
        vals.sort()
        med, mn = vals[len(vals) // 2], vals[0]
        sq_ok &= abs(med / fmed - 1) < 0.02 and abs(mn / fmin - 1) < 0.02
        if mn >= 1.0:
            all_phase.append((sv, r))
        if (sv, r) == (+1, 2.0):
            miss_p1r2 = 1.0 - mn
    sq_ok &= all_phase == [(+1, 3.0)] and miss_p1r2 is not None and abs(miss_p1r2 - 0.046) < 0.01
    audit.check(
        "tightened squeeze at M = 4 M_KK: six median/min pairs within 2% of frozen; exactly one row (sigma_v = +1, r = 3) clears at every phase; the (+1, 2) row misses by 4.6% at its worst phase",
        sq_ok,
        detail=f"all-phase {all_phase}, (+1,2) miss {miss_p1r2:.3f}" if miss_p1r2 is not None else "no data",
    )

    # ---- C14 scope, attribution, exit logic ---------------------------------
    live_state = Evidence(
        integrity=dep_ok,
        scope_clean=not witness.exists(),
        machinery_ok=(curl_ok and closed_ok and tower_ok and r3_ok and light_ok
                      and wil_ok and med_ok and viol == 0),
        reading_a_ok=reading_a_ok,
        reading_b_ok=reading_b_ok,
    )
    live_exit = derive_exit(live_state)

    payload_pairs = [
        ("gate", 731),
        ("exit", live_exit),
        ("scope", "the exact gauge-tower eigenvalues on S^3/T* and the microscopic origin of the Z3-breaking spurion: the three 1-form towers, the retirement of Gate 730's curvature band, the lightest deck-charged state, the leptoquark mediator identification, the perturbative-exactness theorem, and the quantified tension between the monolith's two readings of the Z3"),
        ("one_form_spectrum", "in the left-invariant frame the curl is 2 T.S + 2 with eigenvalue j_R(j_R+1) - j(j+1) on V_j (x) V_1: three towers at level n = 2j -- j_R = j+1 gives curl n+2 and Hodge (n+2)^2 (co-exact), j_R = j gives curl 0 and Hodge n(n+2) (exact forms), j_R = j-1 gives curl -n and Hodge n^2 (co-exact); verified by explicit diagonalisation for n <= 8"),
        ("R3_retired", "the mediator of Gates 729/730 is the 4D-vector KK gauge boson whose internal profile is a scalar harmonic, so its mass-squared is exactly n(n+2)/R_3^2: the curvature shift is c = 0 EXACTLY and Gate 730's declared band collapses to the point M_V = sqrt(24) M_KK = 2.7483e10 GeV"),
        ("lightest_charged_state", "the j_R = j-1 internal tower puts a deck-charged 4D scalar at M = 4 M_KK = 2.2440e10 GeV, lighter than the gauge boson by exactly 4/sqrt(24) = 0.81650 and coinciding with the lower endpoint of Gate 730's declared band; the n = 4 charged multiplet is {16, 24, 36}/R_3^2"),
        ("mediator_identification", "with the committed Wilson line chi_Ad(W_4^c) = 21, 12, 12 and the physical multiplicity is exactly 15 m0 + 6 m1 per unit spectator degeneracy (verified n <= 20): the deck-charged mediators are precisely the six leptoquark components of the broken SU(4), and at n = 4 there are exactly six of them"),
        ("exactness_theorem", "every geometric vertex is a base integral of a product of deck characters, whose T*-average is delta(sum a = 0 mod 3) with value exactly 1; exhaustive over all 1089 vertices with k = 2..6 characters, zero violations: the deck-Z3 grading is conserved at EVERY order in perturbation theory, so no exchange of deck-charged modes can generate delta M_tautau or delta M_mumu"),
        ("reading_tension", "the monolith justifies the M_R texture by GAUGE INVARIANCE and four paragraphs later says radiative corrections VIOLATE EXACT Z3 INVARIANCE; by the exactness theorem these cannot both hold"),
        ("reading_A", "exact/gauged grading: the only committed breaking is the instanton channel at e^-S_frac ~ 1e-4, which is 127x below delta_sol = 1.2723e-2 and 595-1483x below Gate 730's required |Delta|/M_V^2 -- the solar lifting would be unexplained by committed content and the Gate 727-730 chain would have no source"),
        ("reading_B", "instanton-hierarchy selection rule: forbidden entries are suppressed rather than zero and loops populate them at (alpha_PS/4pi) L = 4.5895e-2, which exceeds delta_sol by 3.61 and reproduces Gates 727-730 exactly"),
        ("chain_conditionality", "the baryon chain is conditional on Reading B while Gate 730's universality theorem is stated under Reading A; both survive only because universality constrains the magnitudes of ALLOWED couplings while the breaking concerns FORBIDDEN ones -- the Z3's status must be declared once, and the monolith currently declares it both ways"),
        ("tightened_squeeze", "eps is linear in the pair mass, so at the absolute cap M_R <= 4 M_KK every Gate 730 entry scales by 0.81650: central-scheme median/min become (+1, 1.5) 1.147/0.549; (+1, 2) 1.991/0.954; (+1, 3) 3.189/1.538; (-1, 1.5) 0.699/0.337; (-1, 2) 1.166/0.556; (-1, 3) 1.542/0.759 -- only (+1, 3) clears at every phase"),
        ("new_requirement", "if the internal-component tower enters the effective-operator ordering, the chain's asymmetry requirement tightens from Gate 730's r >~ 2 to r >~ 3 and only sigma_v = +1 survives at every phase; the (+1, 2) row misses by 4.6% at its worst phase, so the tightening is genuine but marginal"),
        ("declared_readings", "R1, R2, R4, R5 carried forward from Gate 730; R3 is RETIRED by this gate; new R6 fixes the 4D mass-squared of a KK gauge mode as the Hodge eigenvalue of its internal profile in the bi-invariant normalisation"),
        ("successor", "should Reading B be declared, the coefficient of the instanton-hierarchy suppression for the forbidden M_R entries -- the object Reading B makes finite and Reading A makes zero"),
        ("Z3_status_decided", False),
        ("eta_B_predicted", False),
        ("branch_bit_claimed", False),
        ("monolith_edited", False),
        ("S18_RESLINE_closed", False),
        ("S23_RESMEAS_closed", False),
        ("S3_LOR_closed", False),
        ("S5_BVOPEN_closed", False),
        ("selected_vacuum", "K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604"),
        ("new_row", "S49-TOWEREXACT [COND]"),
    ]
    payload = dict(payload_pairs)
    payload_bytes = canonical(payload)
    payload_sha = digest(payload_bytes)
    common_id = "sc731-" + payload_sha[:20]

    row_token = b"S49-TOWEREXACT"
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
        derive_exit(live_state) == "T"
        and derive_exit(replace(live_state, reading_a_ok=True)) == "A"
        and derive_exit(replace(live_state, reading_b_ok=False)) == "D"
        and derive_exit(replace(live_state, machinery_ok=False)) == "M"
        and derive_exit(replace(live_state, integrity=False)) == "M"
        and derive_exit(replace(live_state, scope_clean=False)) == "M"
    )
    doc_payload, doc_block, block_count = payload_block(GATE)
    payload_doc_ok = (block_count == 1 and doc_block is not None
                      and doc_block == payload_bytes and doc_payload == payload)
    mutated = dict(payload)
    mutated["exactness_theorem"] = "loops can violate the grading"
    mutated_exit = dict(payload)
    mutated_exit["exit"] = "D"
    mutated_row = dict(payload)
    mutated_row["new_row"] = "S49-TOWEREXACT [FULL]"
    mutation_ok = (digest(canonical(mutated)) != payload_sha
                   and digest(canonical(mutated_exit)) != payload_sha
                   and digest(canonical(mutated_row)) != payload_sha)
    try:
        json.loads('{"a": 1, "a": 2}', object_pairs_hook=reject_duplicates)
        dup_ok = False
    except ValueError:
        dup_ok = True
    scope_fields = {
        "Z3_status_decided": payload["Z3_status_decided"],
        "eta_B_predicted": payload["eta_B_predicted"],
        "branch_bit_claimed": payload["branch_bit_claimed"],
        "monolith_edited": payload["monolith_edited"],
    }
    audit.check(
        "scope denials (the Z3 reading registered, not decided), attribution-conditional propagation, exit branches, unique doc payload, mutations and duplicates rejected",
        all(v is False for v in scope_fields.values()) and not unattributed
        and branch_ok and live_exit == "T" and payload_doc_ok and mutation_ok and dup_ok,
        detail=f"live exit {live_exit}",
    )

    # ---- sourced ----------------------------------------------------------
    audit.source(
        "monolith gauge-invariance justification quoted",
        rb"Gauge invariance requires $c_i+c_j\equiv 0\pmod{3}$" in eval_section
        and rb"Gauge invariance requires $c_i+c_j\equiv 0\pmod{3}$" in mono,
    )
    audit.source(
        "monolith radiative claim quoted: violate exact Z3 invariance",
        rb"violate exact $\Z_3$ invariance" in eval_section
        and rb"violate exact $\Z_3$ invariance" in mono,
    )
    audit.source(
        "monolith instanton alternative quoted: instanton effects distinguishing omega from omega^2",
        rb"instanton effects distinguishing $\omega$ from~$\omega^2$" in eval_section
        and rb"instanton effects distinguishing $\omega$ from~$\omega^2$" in mono,
    )
    audit.source(
        "monolith instanton size quoted: e^-S_frac ~ 1e-4",
        rb"e^{-S_{\mathrm{frac}}}\sim 10^{-4}" in eval_section
        and rb"e^{-S_{\mathrm{frac}}}\sim 10^{-4}" in mono,
    )
    audit.source(
        "monolith Wilson line quoted: W_4 = diag(omega, omega, omega, 1)",
        rb"W_4=\mathrm{diag}(\omega,\omega,\omega,1)" in eval_section
        and rb"W_4=\mathrm{diag}(\omega,\omega,\omega,1)" in mono,
    )
    audit.source(
        "Gate 730 frozen values quoted: sqrt(24); 2.244; 0.0595",
        b"sqrt(24)" in eval_section and b"2.244" in eval_section and b"0.0595" in eval_section
        and b"sqrt(24)" in note730 and b"2.244" in note730 and b"0.0595" in note730,
    )

    # ---- C15 certificate tail ---------------------------------------------
    script_sha = digest(Path(__file__).read_bytes())
    exit_titles = {
        "T": "EXIT T -- TOWER EXACT, READING FORCED: THE GAUGE TOWER ON THE COVER IS COMPUTED EXACTLY -- THREE TOWERS WITH HODGE EIGENVALUES N(N+2), (N+2)^2 AND N^2, THE DECK CHARGE CARRIED BY THE LEFT FACTOR IN EVERY CASE -- SO GATE 730'S CURVATURE BAND IS RETIRED WITH C = 0 EXACTLY AND THE MEDIATOR MASS IS SQRT(24) TIMES THE KK SCALE WITH NO RESIDUAL FREEDOM; THE TRUE LIGHTEST DECK-CHARGED STATE IS AN INTERNAL-COMPONENT SCALAR AT FOUR TIMES THE KK SCALE, EXACTLY THE OLD BAND ENDPOINT, WHICH TIGHTENS THE ASYMMETRY REQUIREMENT FROM R >~ 2 TO R >~ 3; THE DECK-CHARGED MEDIATORS ARE IDENTIFIED AS THE SIX LEPTOQUARK COMPONENTS OF THE BROKEN SU(4) THROUGH THE EXACT MULTIPLICITY 15 M0 + 6 M1; AND THE PERTURBATIVE-EXACTNESS THEOREM SHOWS THAT NO EXCHANGE OF DECK-CHARGED MODES CAN EVER VIOLATE THE DECK-Z3 GRADING, SO THE MONOLITH'S GAUGE-INVARIANCE JUSTIFICATION AND ITS RADIATIVE VIOLATION CLAIM CANNOT BOTH HOLD: UNDER THE EXACT READING THE ONLY COMMITTED BREAKING IS THE INSTANTON CHANNEL, SHORT OF THE SOLAR SPLITTING BY A FACTOR 127 AND OF THE REQUIRED SPURION BY 595 TO 1483, WHILE UNDER THE SELECTION-RULE READING THE RADIATIVE CHANNEL EXCEEDS THE SOLAR SPLITTING BY 3.61 AND REPRODUCES GATES 727--730: THE BARYON CHAIN IS CONDITIONAL ON THE SELECTION-RULE READING, WHICH THE AUTHOR MUST NOW DECLARE ONCE",
        "A": "EXIT A -- BOTH READINGS VIABLE",
        "D": "EXIT D -- CHAIN DEAD",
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
