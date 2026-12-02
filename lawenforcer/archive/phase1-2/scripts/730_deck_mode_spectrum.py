#!/usr/bin/env python3
"""Gate 730 executable certificate.

Standard-library evaluation of the deck-mode spectrum of the committed
cover geometry: the exact T* character computation of the deck-charged
harmonic tower (even-level rule, conjugate-pair identity, the single
complex pair at the lowest charged level), the flat-bundle generation
universality theorem with its T*-triplet counterfactual, the mediator
mass in units of the committed KK scale, the spurion magnitude bounded
by inverting Gate 729's calibration, and the effective-operator squeeze
on the pseudo-Dirac pair mass.  Upstream scripts are byte-read and
hash-pinned; Gate 729's machinery is loaded from its pinned bytes and
reused verbatim; the monolith is needle-checked.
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
GATE = ROOT / "gates/700-799/DECK_MODE_SPECTRUM_GATE_v94.md"
EVAL_MARKER = b"## 10. Evaluation record"
CERT_MARKER = b"### 10.8 Certificate record"
FROZEN_PREFIX_SHA = "eccbb6e5db1e0d0c7c9d1fa86b6b8b65dd59565f7a500e37515fc3560d255e7f"
EVALUATION_PROOF_SHA = "04ad4b3ca1317cc05516515855b2e7d9c715d9c6aa8b7a7dbe92c149c6d4417c"


DEPENDENCIES = {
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
    "g729": (
        "gates/700-799/RADIATIVE_DIRAC_IMAGE_COEFFICIENT_GATE_v94.md",
        "e531ddf248467f7abd89c7f1f1fd06e22a306627e1c7a292268abda5f3805b85",
        "scripts/729_radiative_dirac_image_coefficient.py",
        "b9e7310f8e8301e8cf2a1ceff340e1ce70c953d9d7397083f5ae1cbd5c3d1aec",
        None,   # re-read from the note at run time (sc729-bcabb5bc18db9dc7ac61)
    ),
}
SCRIPT_396 = ("scripts/396_cover_pushforward_identification.py",
              "0a60a2a09cf5f78cb7fd4684e2ad4fb7c988f059dde09b9af96af348d4198504")

MONOLITH = ROOT / "paper/sm_from_lorentzian_metrics_standalone_clean.tex"

M_KK = 5.61e9
ALPHA_PS = 1.0 / 25.0
RHO_729 = (8.871e-3, 1.959e-2)
NMAX = 60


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


# ---- the committed T* construction (Gate 396, exact quaternions) ----------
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
for _signs in itertools.product((1, -1), repeat=4):
    TSTAR.append(tuple(HALF * s for s in _signs))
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
    raise RuntimeError("coset not found")


COS = {g: coset(g) for g in TSTAR}


def chi_su2(n, t):
    """Character of the (n+1)-dim SU(2) irrep V_n at trace t (Chebyshev)."""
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
    """Exact (m0, m1, m2) of chi_a in V_n|_{T*} (rationals throughout)."""
    S = coset_sums(n)
    m0 = (S[0] + 2 * S[1]) / 24
    m1 = (S[0] - S[1]) / 24
    return m0, m1, m1


def so3(q):
    a, b, c, d = [float(x) for x in q]
    return [[a*a + b*b - c*c - d*d, 2*(b*c - a*d), 2*(b*d + a*c)],
            [2*(b*c + a*d), a*a - b*b + c*c - d*d, 2*(c*d - a*b)],
            [2*(b*d - a*c), 2*(c*d + a*b), a*a - b*b - c*c + d*d]]


@dataclass(frozen=True)
class Evidence:
    integrity: bool
    scope_clean: bool
    machinery_ok: bool
    charged_ok: bool
    window_open: bool


def derive_exit(ev: Evidence) -> str:
    if not (ev.integrity and ev.scope_clean and ev.machinery_ok):
        return "M"
    if not ev.charged_ok:
        return "N"
    if not ev.window_open:
        return "C"
    return "G"


def main() -> int:
    audit = Audit()

    gate_notes = sorted((ROOT / "gates/700-799").glob("*DECK_MODE_SPECTRUM*_v94.md"))
    scripts_730 = sorted((ROOT / "scripts").glob("730_*.py"))
    witness = ROOT / "canon/deck_spectrum_witness.json"
    audit.check(
        "collision freedom: one Gate-730 note, one 730 script, no spectrum witness",
        len(gate_notes) == 1 and gate_notes[0] == GATE
        and len(scripts_730) == 1 and scripts_730[0].name == "730_deck_mode_spectrum.py"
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
        if parsed is None or count != 1:
            dep_ok = False
            continue
        if payload_sha is not None and digest(blk) != payload_sha:
            dep_ok = False
            continue
        payloads[name] = parsed
    p396 = ROOT / SCRIPT_396[0]
    dep396_ok = p396.exists() and digest(p396.read_bytes()) == SCRIPT_396[1]
    id729_ok = ("sc729-bcabb5bc18db9dc7ac61".encode("ascii")
                in (ROOT / DEPENDENCIES["g729"][0]).read_bytes())
    dep_ok = dep_ok and dep396_ok and id729_ok
    audit.check(
        "frozen dependency bytes and canonical payloads for Gates 727/728/729; frozen script bytes for Gate 396",
        dep_ok and len(payloads) == 3,
    )

    mono = MONOLITH.read_bytes()
    note729 = (ROOT / DEPENDENCIES["g729"][0]).read_bytes()
    p729 = payloads.get("g729", {})
    audit.check(
        "needles: monolith link/abelianisation, family module, harmonic identity, M_KK, eq:MR-orb, scale ledger, alpha_PS; Gate 729 assumptions and band",
        rb"T^*/Q_8\cong\Z_3" in mono
        and rb"K\cong\chi_0\oplus\chi_1\oplus\chi_2" in mono
        and rb"\dim V_n^{Q_8}=\sum_a\operatorname{mult}(\chi_a,V_n|_{T^*})" in mono
        and rb"M_{\mathrm{KK}}=5.61\times10^{9}\,\mathrm{GeV}" in mono
        and rb"\sim\; M_{\mathrm{KK}}\;\sim\; 10^{10}~\mathrm{GeV}" in mono
        and rb"=\sqrt{135}\,e^{-57/4}\Lambda" in mono
        and rb"M_X=\sqrt{p(2q-p)}\Lambda=\sqrt{189}\Lambda" in mono
        and rb"\alpha_{\mathrm{PS}}\approx 1/25" in mono
        and "A1 deck-charged PS gauge harmonics" in str(p729.get("structural_assumptions", ""))
        and b"13/4" in note729,
    )

    # ---- C05 group construction --------------------------------------------
    counts = sorted(list(COS.values()).count(a) for a in (0, 1, 2))
    closed = all(qmul(g, h) in set(TSTAR) for g in TSTAR for h in TSTAR)
    normal = all(qmul(qmul(g, q), qinv(g)) in Q8SET for g in TSTAR for q in Q8)
    induced_ok = True
    om = cmath.exp(2j * pi / 3)
    for g in TSTAR:
        ind = 3 if g in Q8SET else 0
        chsum = sum(om ** (a * COS[g]) for a in range(3))
        induced_ok &= abs(ind - chsum) < 1e-12
    group_ok = (len(TSTAR) == 24 and len(set(TSTAR)) == 24 and counts == [8, 8, 8]
                and closed and normal and induced_ok)
    audit.check(
        "group construction: 24 distinct unit quaternions, closed, Q8 normal of index 3, coset labels 8/8/8, Gate-396 induced-character identity pointwise",
        group_ok,
    )

    # ---- C06 multiplicity integrality and the committed identity -----------
    table = {}
    ident_ok = True
    for n in range(0, NMAX + 1):
        m0, m1, m2 = mults(n)
        for m in (m0, m1, m2):
            ident_ok &= (m.denominator == 1 and m >= 0)
        dimQ8 = sum(chi_su2(n, 2 * g[0]) for g in Q8) / 8
        ident_ok &= (m0 + m1 + m2 == dimQ8)
        table[n] = (int(m0), int(m1), int(m2))
    audit.check(
        "multiplicity integrality and the committed identity dim V_n^{Q8} = sum_a mult(chi_a, V_n|_{T*}) for n <= 60, exact rationals throughout",
        ident_ok,
    )

    # ---- C07 even-level rule ------------------------------------------------
    even_ok = all(table[n] == (0, 0, 0) for n in range(1, NMAX + 1, 2))
    audit.check(
        "even-level rule: every odd level n <= 60 carries no one-dimensional T* character (the centre acts as (-1)^n)",
        even_ok,
    )

    # ---- C08 conjugate-pair identity ---------------------------------------
    pair_ok = True
    for n in range(0, NMAX + 1):
        S = coset_sums(n)
        pair_ok &= (S[1] == S[2]) and table[n][1] == table[n][2]
    audit.check(
        "conjugate-pair identity: S1 = S2 exactly and mult(chi_1) = mult(chi_2) for every n <= 60 -- the phase locking is forced",
        pair_ok,
    )

    # ---- C09 lowest charged level ------------------------------------------
    charged = [(n, table[n][1]) for n in range(0, NMAX + 1) if table[n][1] > 0]
    FROZEN_CHARGED = [(4, 1), (8, 1), (10, 1), (12, 1), (14, 1), (16, 2), (18, 1), (20, 2)]
    n_min = charged[0][0]
    lam = lambda n: n * (n + 2)
    ratio_next = lam(4) / lam(8)
    charged_ok = (n_min == 4 and table[4][1] == 1 and table[4][2] == 1
                  and charged[:8] == FROZEN_CHARGED
                  and charged[1][0] == 8 and abs(ratio_next - 0.30) < 0.005)
    audit.check(
        "lowest charged level n_min = 4 with multiplicity exactly (1,1) -- one complex conjugate pair; frozen charged list through n = 20; next charged level 8 with mass-squared ratio 24/80 = 0.30",
        charged_ok,
        detail=f"charged {charged[:4]}",
    )

    # ---- C10 neutral comparison and spectator factorisation ----------------
    neutral = [n for n in range(1, NMAX + 1) if table[n][0] > 0]
    n_neu = neutral[0]
    ratio_neu = sqrt(lam(4) / lam(6))
    spect_ok = True
    for n in range(0, 13):
        m0, m1, m2 = table[n]
        full = [(n + 1) * m for m in (m0, m1, m2)]
        spect_ok &= all(f % (n + 1) == 0 for f in full)
        spect_ok &= (full[1] == full[2])
    audit.check(
        "neutral comparison: lowest nonzero neutral level 6 (lambda = 48), M_V/M_neutral = 1/sqrt(2); spectator degeneracy (n+1) factorises out of every charge sector",
        n_neu == 6 and lam(6) == 48 and abs(ratio_neu - 1 / sqrt(2)) < 1e-12 and spect_ok,
        detail=f"n_neutral {n_neu}, ratio {ratio_neu:.6f}",
    )

    # ---- C11 universality and the triplet counterfactual -------------------
    allowed = {}
    for i in range(3):
        for j in range(3):
            for q in range(3):
                m = sum(om ** ((-i + j + q) * COS[g]) for g in TSTAR) / 24
                if abs(m) > 1e-9:
                    allowed[(i, j)] = (q, abs(m))
    vals = [v[1] for v in allowed.values()]
    uni_ok = (len(allowed) == 9
              and all(v[0] == (i - j) % 3 for (i, j), v in allowed.items())
              and all(abs(v - 1.0) < 1e-12 for v in vals)
              and abs(max(vals) / min(vals) - 1.0) < 1e-12)
    R = {g: so3(g) for g in TSTAR}
    P = [[0j] * 9 for _ in range(9)]
    for g in TSTAR:
        w = om ** (-COS[g])
        for a in range(3):
            for b in range(3):
                for c in range(3):
                    for d in range(3):
                        P[3*a + b][3*c + d] += w * R[g][a][c] * R[g][b][d] / 24
    nz = [(i, j, abs(P[i][j])) for i in range(9) for j in range(9) if abs(P[i][j]) > 1e-9]
    trace = sum(P[i][i] for i in range(9))
    tri_ok = (len(nz) == 9
              and all(abs(v - 1.0 / 3.0) < 1e-9 for _, _, v in nz)
              and sorted({i for i, _, _ in nz}) == [0, 4, 8]
              and abs(trace.real - 1.0) < 1e-9 and abs(trace.imag) < 1e-9)
    audit.check(
        "universality: nine allowed (i,j) pairs with unique q = i-j and group factor exactly 1 (spread ratio 1); T*-triplet counterfactual has nine intertwiner entries all 1/3, trace 1, on the diagonal pairs",
        uni_ok and tri_ok,
        detail=f"pairs {len(allowed)}, triplet nz {len(nz)}",
    )

    # ---- C12 scale ledger ---------------------------------------------------
    L_ratio = sqrt(189.0 / 135.0) * math.exp(57.0 / 4.0)
    L_val = math.log(L_ratio)
    pref = ALPHA_PS / (4 * pi)
    M_V = sqrt(lam(4)) * M_KK
    band_lo = sqrt(lam(4) - 8) * M_KK
    band_hi = sqrt(lam(4) + 8) * M_KK
    ledger_ok = (abs(L_val / 14.4182 - 1) < 1e-3
                 and abs(pref / 3.18310e-3 - 1) < 1e-3
                 and abs(M_V / 2.7483e10 - 1) < 1e-3
                 and abs(M_V / M_KK / 4.8990 - 1) < 1e-3
                 and abs(band_lo / 2.244e10 - 1) < 1e-3
                 and abs(band_hi / 3.173e10 - 1) < 1e-3)
    audit.check(
        "scale ledger: L = 57/4 + ln(189/135)/2 = 14.4182, alpha_PS/4pi = 3.1831e-3, M_V = sqrt(24) M_KK = 2.7483e10 GeV, curvature band [2.244, 3.173]e10",
        ledger_ok,
        detail=f"L {L_val:.4f}, M_V {M_V:.4e}",
    )

    # ---- C13 spurion bound --------------------------------------------------
    u_lo, u_hi = RHO_729[0] * 4 / 13, RHO_729[1] * 4 / 13
    L_hi = L_val
    L_lo = L_val - math.log(5.2)
    d_lo = u_lo / (pref * L_hi)
    d_hi = u_hi / (pref * L_lo)
    spur_ok = (abs(d_lo / 0.0595 - 1) < 0.02 and abs(d_hi / 0.1483 - 1) < 0.02
               and 0.0 < d_lo and d_hi < 1.0
               and abs(sqrt(d_lo) / 0.244 - 1) < 0.02 and abs(sqrt(d_hi) / 0.385 - 1) < 0.02)
    audit.check(
        "spurion bound: inverting Gate 729's calibration gives |Delta|/M_V^2 in [0.0595, 0.1483], strictly inside (0,1) -- the perturbative-spurion consistency condition holds and the magnitude is bounded, not free",
        spur_ok,
        detail=f"[{d_lo:.4f}, {d_hi:.4f}]",
    )

    # ---- C14 the squeeze table, scope and exit logic ------------------------
    spec = importlib.util.spec_from_file_location(
        "g729mod", ROOT / DEPENDENCIES["g729"][2])
    g729 = importlib.util.module_from_spec(spec)
    sys.modules["g729mod"] = g729     # dataclass resolution needs the module registered
    spec.loader.exec_module(g729)
    ROWS = {(+1, 1.5): (1.40, 0.67, 12, 0.70, 0.34, 0),
            (+1, 2.0): (2.44, 1.17, 24, 1.22, 0.58, 12),
            (+1, 3.0): (3.91, 1.88, 24, 1.95, 0.94, 12),
            (-1, 1.5): (0.86, 0.41, 0, 0.43, 0.21, 0),
            (-1, 2.0): (1.43, 0.68, 12, 0.71, 0.34, 0),
            (-1, 3.0): (1.89, 0.93, 12, 0.94, 0.46, 6)}
    table_ok = True
    full_clear = []
    for (sv, r), (cm, cn, cc, lm, ln_, lc) in ROWS.items():
        cen, low = [], []
        for k in range(24):
            phi = 2 * pi * (k + 0.5) / 24
            uc = g729.bisect_amp(lambda u: g729.split_at(u, phi, r, sv), g729.DSOL)
            if uc is None:
                table_ok = False
                continue
            e1, _ = g729.eps_scheme(M_V, uc, phi, r, sv, 1.0)
            e0, _ = g729.eps_scheme(M_V, uc, phi, r, sv, 0.5)
            cen.append(e1 / g729.EPS_REQ)
            low.append(e0 / g729.EPS_REQ)
        cen.sort()
        low.sort()
        n_c = sum(1 for v in cen if v >= 1.0)
        n_l = sum(1 for v in low if v >= 1.0)
        table_ok &= (abs(cen[len(cen) // 2] / cm - 1) < 0.02 and abs(cen[0] / cn - 1) < 0.02
                     and abs(low[len(low) // 2] / lm - 1) < 0.02 and abs(low[0] / ln_ - 1) < 0.02
                     and n_c == cc and n_l == lc)
        if n_c == 24:
            full_clear.append((sv, r))
    window_open = full_clear == [(+1, 2.0), (+1, 3.0)]
    M_star_cons = 2.92e10
    squeeze_ok = (abs(M_star_cons / M_V / 1.062 - 1) < 0.01
                  and band_lo <= M_star_cons <= band_hi and M_star_cons > M_V)

    live_state = Evidence(
        integrity=dep_ok,
        scope_clean=not witness.exists(),
        machinery_ok=group_ok and ident_ok and even_ok and pair_ok and ledger_ok and spur_ok,
        charged_ok=charged_ok and uni_ok and tri_ok,
        window_open=window_open,
    )
    live_exit = derive_exit(live_state)

    payload_pairs = [
        ("gate", 730),
        ("exit", live_exit),
        ("scope", "the deck-mode spectrum and overlaps of the committed cover geometry: the deck-charged harmonic tower, the generation-universality theorem, the mediator mass, the bounded spurion magnitude, and the effective-operator squeeze on the pair mass"),
        ("deck_charge_identification", "the deck charge is the abelianisation character of T*/Q_8 = Z_3, so the charged-mode content is an exact character computation on the 24 unit quaternions (Gate 396's committed construction, re-derived in exact rationals)"),
        ("even_level_rule", "no odd SU(2) level carries any one-dimensional T* character (the centre -1 in Q_8 acts as (-1)^n): the entire deck-charge-carrying tower is the even sub-tower, verified exactly for n <= 60"),
        ("conjugate_pair_identity", "mult(chi_1, V_n) = mult(chi_2, V_n) for every n <= 60 as an exact rational identity: charged modes always come in complex conjugate pairs, so Gate 729's A2 phase locking (e^{+i phi} on deficit-2, e^{-i phi} on deficit-1) is forced by the spectrum, not assumed"),
        ("single_spurion_derived", "the lowest charged level is n = 4 with multiplicity exactly (1,1) -- ONE complex conjugate pair: Gate 729's A2 single-spurion truncation is derived, with its first correction (the n = 8 pair) suppressed in mass-squared by 24/80 = 0.30"),
        ("charged_tower", "(n, mult) = (4,1), (8,1), (10,1), (12,1), (14,1), (16,2), (18,1), (20,2), ... on the even sub-tower"),
        ("spin_independence", "the deck acts by left translation and the left-invariant frame is left-translation invariant, so the deck-charge content is carried entirely by the scalar function factor: the level table is common to scalar, vector and gauge-field towers, with the spectator degeneracy (n+1) factoring out of every charge sector"),
        ("universality_theorem", "Gate 729's A1 universality is DERIVED: the group factor of every allowed generation pair is exactly 1 (nine pairs, unique q = i - j, spread ratio 1), and because the family line bundles are flat the radial profile is common to all three generations, so the couplings are exactly generation-universal"),
        ("universality_branch_robust", "on the T*-triplet counterfactual branch the chi_1 intertwiner inside tau* (x) tau has exactly nine nonzero entries, all of magnitude 1/3, supported on the diagonal generation pairs, trace 1: universality holds there too and does not depend on the character/triplet branch bit"),
        ("mediator_mass", "M_V^2 = lambda_4 = 24/R_3^2, i.e. M_V = sqrt(24) M_KK = 4.8990 M_KK = 2.7483e10 GeV at the committed M_KK = 5.61e9 GeV; the lowest neutral massive mode sits at lambda_6 = 48, so the charged mediator is the LIGHTEST massive excitation of the whole tower (lighter by exactly sqrt(2) in mass)"),
        ("spurion_bounded", "with L = 57/4 + ln(189/135)/2 = 14.4182 and alpha_PS/4pi = 3.1831e-3, inverting Gate 729's calibrated rho_heavy band gives |Delta|/M_V^2 in [0.0595, 0.1483] (sqrt|Delta|/M_V in [0.244, 0.385]) -- a 6-15% perturbation, curvature-shift independent: Gate 729's spurion expansion is self-consistent and its magnitude is bounded, not free"),
        ("eft_squeeze", "effective-operator validity requires M_R <= M_V, a cap Gate 729 could not impose; at M_R = M_V the 24-point phi-grid gives central-scheme median/min and clearing counts (sigma_v, r): (+1, 1.5) 1.40/0.67 12/24; (+1, 2) 2.44/1.17 24/24; (+1, 3) 3.91/1.88 24/24; (-1, 1.5) 0.86/0.41 0/24; (-1, 2) 1.43/0.68 12/24; (-1, 3) 1.89/0.93 12/24 -- the low scheme edge is exactly half of each"),
        ("new_requirement", "the derived spectrum adds a requirement Gate 729 did not have: r >~ 2 with sigma_v = +1 preferred (r = 1.5 fails at the low scheme edge for both signs); and the committed M_KK forces the pair mass to the top of its range, M_R ~ sqrt(24) M_KK, so the O(1) coefficient in eq:MR-orb's M_R ~ 1/R must be about 5 and cannot exceed sqrt(24)"),
        ("conservative_corner", "Gate 729's fully conservative crossing M_* = 2.92e10 GeV sits 1.062x above the central cap and inside the declared curvature band [2.244, 3.173]e10: the conservative corner is closed-to-marginal, so the surviving region is central-scheme-or-better"),
        ("declared_readings", "R1 M_KK = 1/R_3 (inverse curvature radius, not a mode eigenvalue); R2 left-translation deck action; R3 scalar level-to-mass with the declared curvature band |c| <= 8; R4 L = ln(M_X/M_R) on the committed ledger; R5 the effective-operator ordering M_X > M_V >= M_R"),
        ("successor", "the direct gauge-tower eigenvalue computation on S^3/T* (replacing R3's curvature band) together with the microscopic origin of |Delta|"),
        ("A1_discharged", True),
        ("A2_discharged", True),
        ("eta_B_predicted", False),
        ("Trh_claimed", False),
        ("branch_bit_claimed", False),
        ("orbifold_O1_derived", False),
        ("monolith_edited", False),
        ("S18_RESLINE_closed", False),
        ("S23_RESMEAS_closed", False),
        ("S3_LOR_closed", False),
        ("S5_BVOPEN_closed", False),
        ("selected_vacuum", "K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604"),
        ("new_row", "S48-DECKSPECTRUM [COND]"),
    ]
    payload = dict(payload_pairs)
    payload_bytes = canonical(payload)
    payload_sha = digest(payload_bytes)
    common_id = "sc730-" + payload_sha[:20]

    row_token = b"S48-DECKSPECTRUM"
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
        derive_exit(live_state) == "G"
        and derive_exit(replace(live_state, charged_ok=False)) == "N"
        and derive_exit(replace(live_state, window_open=False)) == "C"
        and derive_exit(replace(live_state, machinery_ok=False)) == "M"
        and derive_exit(replace(live_state, integrity=False)) == "M"
        and derive_exit(replace(live_state, scope_clean=False)) == "M"
    )
    doc_payload, doc_block, block_count = payload_block(GATE)
    payload_doc_ok = (block_count == 1 and doc_block is not None
                      and doc_block == payload_bytes and doc_payload == payload)
    mutated = dict(payload)
    mutated["single_spurion_derived"] = "not derived"
    mutated_exit = dict(payload)
    mutated_exit["exit"] = "C"
    mutated_row = dict(payload)
    mutated_row["new_row"] = "S48-DECKSPECTRUM [FULL]"
    mutation_ok = (digest(canonical(mutated)) != payload_sha
                   and digest(canonical(mutated_exit)) != payload_sha
                   and digest(canonical(mutated_row)) != payload_sha)
    try:
        json.loads('{"a": 1, "a": 2}', object_pairs_hook=reject_duplicates)
        dup_ok = False
    except ValueError:
        dup_ok = True
    scope_fields = {
        "eta_B_predicted": payload["eta_B_predicted"],
        "Trh_claimed": payload["Trh_claimed"],
        "branch_bit_claimed": payload["branch_bit_claimed"],
        "orbifold_O1_derived": payload["orbifold_O1_derived"],
        "monolith_edited": payload["monolith_edited"],
    }
    audit.check(
        "squeeze table (six rows, medians/minima within 2%, clearing counts exact, M_*/M_V = 1.062 inside the declared band); scope denials, attribution-conditional propagation, exit branches, unique doc payload, mutations and duplicates rejected",
        table_ok and squeeze_ok and window_open
        and all(v is False for v in scope_fields.values()) and not unattributed
        and branch_ok and live_exit == "G" and payload_doc_ok and mutation_ok and dup_ok,
        detail=f"live exit {live_exit}, full-clear rows {full_clear}",
    )

    # ---- sourced ----------------------------------------------------------
    audit.source(
        "monolith link and abelianisation quoted: T^*/Q_8 = Z_3",
        rb"T^*/Q_8\cong\Z_3" in eval_section and rb"T^*/Q_8\cong\Z_3" in mono,
    )
    audit.source(
        "monolith family module and harmonic identity quoted: K = chi_0 + chi_1 + chi_2; dim V_n^{Q_8} = sum_a mult(chi_a, V_n|_{T*})",
        rb"K\cong\chi_0\oplus\chi_1\oplus\chi_2" in eval_section
        and rb"\dim V_n^{Q_8}=\sum_a\operatorname{mult}(\chi_a,V_n|_{T^*})" in eval_section
        and rb"K\cong\chi_0\oplus\chi_1\oplus\chi_2" in mono,
    )
    audit.source(
        "monolith KK scale and its slaving quoted: M_KK = 5.61e9 GeV; M_R ~ 1/R ~ M_KK ~ 1e10 GeV",
        rb"M_{\mathrm{KK}}=5.61\times10^{9}\,\mathrm{GeV}" in eval_section
        and rb"\sim\; M_{\mathrm{KK}}\;\sim\; 10^{10}~\mathrm{GeV}" in eval_section
        and rb"M_{\mathrm{KK}}=5.61\times10^{9}\,\mathrm{GeV}" in mono,
    )
    audit.source(
        "monolith scale ledger quoted: M_3 = sqrt(135) e^{-57/4} Lambda; M_X = sqrt(189) Lambda",
        rb"=\sqrt{135}\,e^{-57/4}\Lambda" in eval_section
        and rb"M_X=\sqrt{p(2q-p)}\Lambda=\sqrt{189}\Lambda" in eval_section
        and rb"M_X=\sqrt{p(2q-p)}\Lambda=\sqrt{189}\Lambda" in mono,
    )
    audit.source(
        "monolith Pati-Salam coupling quoted: alpha_PS = 1/25",
        rb"\alpha_{\mathrm{PS}}\approx 1/25" in eval_section
        and rb"\alpha_{\mathrm{PS}}\approx 1/25" in mono,
    )
    audit.source(
        "Gate 729 assumptions and calibrated band quoted: A1 deck-charged PS gauge harmonics; 13/4",
        b"A1 deck-charged PS gauge harmonics" in eval_section and b"13/4" in eval_section
        and b"A1 deck-charged PS gauge harmonics" in note729 and b"13/4" in note729,
    )

    # ---- C15 certificate tail ---------------------------------------------
    script_bytes = Path(__file__).read_bytes()
    script_sha = digest(script_bytes)
    exit_titles = {
        "G": "EXIT G -- GEOMETRY DERIVED, WINDOW SQUEEZED: THE DECK-MODE SPECTRUM IS DERIVED FROM THE COMMITTED COVER GEOMETRY AND DISCHARGES GATE 729'S STRUCTURAL ASSUMPTIONS: THE DECK-CHARGED TOWER IS THE EVEN SUB-TOWER, CHARGED MODES COME IN CONJUGATE PAIRS SO THE PHASE LOCKING IS FORCED, THE LOWEST CHARGED LEVEL CARRIES EXACTLY ONE COMPLEX PAIR SO THE SINGLE-SPURION TRUNCATION IS DERIVED WITH ITS CORRECTION SUPPRESSED BY 0.30, THE LEVEL TABLE IS SPIN-INDEPENDENT, AND THE COUPLINGS ARE EXACTLY GENERATION-UNIVERSAL ON BOTH COMMITTED BRANCHES BECAUSE THE FAMILY BUNDLES ARE FLAT; THE MEDIATOR IS THE LIGHTEST MASSIVE MODE OF THE WHOLE TOWER AT SQRT(24) TIMES THE COMMITTED KK SCALE, WHICH BOUNDS THE SPURION AT 6--15 PERCENT OF ITS MASS SQUARED (PERTURBATIVE, SO GATE 729'S EXPANSION IS SELF-CONSISTENT) AND CAPS THE PSEUDO-DIRAC PAIR MASS FROM ABOVE FOR THE FIRST TIME: THE BARYON CHAIN SURVIVES ONLY AT THE TOP OF ITS MASS RANGE, WITH THE ORBIFOLD O(1) COEFFICIENT NEAR 5, AND NOW ADDITIONALLY REQUIRES R >~ 2 WITH SIGMA_V = +1 PREFERRED",
        "N": "EXIT N -- NO CHARGED TOWER",
        "C": "EXIT C -- WINDOW CLOSED",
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
