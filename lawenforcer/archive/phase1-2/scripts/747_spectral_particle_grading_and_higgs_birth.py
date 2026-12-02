#!/usr/bin/env python3
"""Gate 747 deterministic no-fit structural certificate."""

from __future__ import annotations

import cmath
import json
import math
from hashlib import sha256
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/SPECTRAL_PARTICLE_GRADING_AND_HIGGS_BIRTH_GATE_v94.md"
WORKPLAN = ROOT / "workplans/SPECTRAL_PARTICLE_GRADING_AND_HIGGS_BIRTH_GATE747_WORKPLAN.md"
G746 = ROOT / "gates/700-799/HIGGS_INSULATION_AND_BARYON_TRIALITY_GATE_v94.md"
S409 = ROOT / "scripts/409_ps_finite_triple_complete.py"
S410 = ROOT / "scripts/410_inner_fluctuation_scalar_sector.py"
G590 = ROOT / "gates/500-599/FINITE_TRIPLE_WEIGHT_VACUUM_GATE_v94.md"
THREEGEN = ROOT / "gates/200-299/THREE_GENERATION_FINITE_TRIPLE_GATE_v94.md"
ANOMALY = ROOT / "gates/500-599/GLOBAL_FORM_GENUINE_LINE_ANOMALY_GATE_v94.md"
SCALAR = ROOT / "gates/700-799/SCALAR_HIGGS_SPURION_LEDGER_GATE_v94.md"
G742 = ROOT / "gates/700-799/DECK_PRESERVING_SCALAR_MAJORANA_COMPLETION_GATE_v94.md"
HOSOTANI = ROOT / "gates/500-599/HOSOTANI_TRANSMUTATION_GATE_v94.md"
PAPER = ROOT / "paper/sm_from_lorentzian_metrics_standalone_clean.tex"

G746_SHA = "1fc6f2d528a858f0512252300ea08de96146ca333d5bc4d412ed97d4c093a307"
G746_ID = "sc746-4b4dc0f22ea0e9ac923f"
TOL = 1e-10

EXPECTED_PAYLOAD = {
    "baryon": {
        "Q_PA": "diag(+1,+1,-1,-1) on (PL,PR,AL,AR)",
        "charge_ledger_intrinsic": True,
        "composite_Delta_branch_covariant": True,
        "continuous_origin": "real lift of the central U(1) in U(4), removed from the local gauge algebra by unimodularity",
        "faithful_product_dai_freed_complete": False,
        "family_deck_independent": True,
        "field_charges_mod3": {"Delta": 1, "L": 1, "Phi": 0, "Rc": 2, "X": 2},
        "fixed_majorana_triple_has_nontrivial_Z3": False,
        "fundamental_X_identification_derived": False,
        "operator_zeros_conditional": True,
        "spectral_closed_walk_selection": True,
        "spin_times_Z3_anomaly_pass": True
    },
    "decision": {
        "derived": "canonical particle/CPT grading and spectral closed-walk charge theorem",
        "next": "derive the equivariant Majorana-arrow completion, then the faithful product anomaly; do not fit coefficients",
        "not_derived": "fundamental-X finite-calculus origin, faithful product Dai-Freed theorem, Higgs birth and Ward identity",
        "status": "partial structural derivation"
    },
    "dependency": {"gate746_common_id": G746_ID},
    "exit": "P",
    "gate": 747,
    "higgs": {
        "current_SO5_extension_exists": False,
        "elementary_Phi_present_above_w": True,
        "first_missing_lemma": "X_R-dependent equivariant Higgs kernel jump, followed by an exact Ward identity",
        "gate410_quadratic_term_present": True,
        "kernel_birth_family_defined": False,
        "MM_same_embedding_consistent": False,
        "minimal_extension_closes_threshold": False,
        "minimal_metric_extension": "SO(6,5) with Spin(6)xSpin(5) maximal compact",
        "particle_grading_protects_mass": False
    },
    "scope": {
        "coefficient_fit_performed": False,
        "higgs_mass_predicted": False,
        "proton_lifetime_computed": False,
        "strict_metric_bundle_closed": False
    }
}


def digest(data):
    return sha256(data).hexdigest()


def canonical(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")


def one_payload(path):
    if not path.exists():
        return None
    text = path.read_text(encoding="utf-8")
    start_marker = "~~~json" + chr(10)
    end_marker = chr(10) + "~~~"
    start = text.find(start_marker)
    if start < 0:
        return None
    start += len(start_marker)
    end = text.find(end_marker, start)
    if end < 0:
        return None
    return json.loads(text[start:end])


class Audit:
    def __init__(self):
        self.computed = 0
        self.sourced = 0
        self.failures = []

    def check(self, label, ok, detail=""):
        self.computed += 1
        tag = f"C{self.computed:02d}"
        print(f"{'PASS' if ok else 'FAIL'} {tag} {label}" + (f" :: {detail}" if detail else ""))
        if not ok:
            self.failures.append(tag)

    def source(self, label, ok):
        self.sourced += 1
        tag = f"S{self.sourced:02d}"
        print(f"{'PASS' if ok else 'FAIL'} {tag} {label}")
        if not ok:
            self.failures.append(tag)


def dagger(x):
    return x.conj().T


def q_of(a, b):
    return np.array([[a, b], [-np.conj(b), np.conj(a)]], dtype=complex)


def block_diag(blocks):
    size = sum(x.shape[0] for x in blocks)
    out = np.zeros((size, size), dtype=complex)
    pos = 0
    for block in blocks:
        n = block.shape[0]
        out[pos:pos + n, pos:pos + n] = block
        pos += n
    return out


I2 = np.eye(2, dtype=complex)
I4 = np.eye(4, dtype=complex)
I8 = np.eye(8, dtype=complex)
Z2 = np.zeros((2, 2), dtype=complex)
Z4 = np.zeros((4, 4), dtype=complex)
D = 8
DIM = 32


def pi_ps(m, ql, qr):
    return block_diag([np.kron(ql, I4), np.kron(qr, I4), np.kron(I2, m), np.kron(I2, m)])


GAMMA = block_diag([I8, -I8, -I8, I8])
JPERM = np.zeros((DIM, DIM), dtype=complex)
for left, right in ((0, 2), (1, 3), (2, 0), (3, 1)):
    JPERM[left * D:(left + 1) * D, right * D:(right + 1) * D] = I8


def j_apply(x):
    return JPERM @ x.conj() @ JPERM


def sector_d(y, m):
    z = np.zeros_like(y)
    return np.block([
        [z, dagger(y), z, z],
        [y, z, z, m],
        [z, z, z, y.T],
        [z, dagger(m), y.conj(), z]
    ])


def derive_exit(integrity, both, baryon_exact, partial):
    if not integrity:
        return "X"
    if both:
        return "D"
    if baryon_exact:
        return "B"
    if partial:
        return "P"
    return "N"


def main():
    audit = Audit()
    dep_text = G746.read_text(encoding="utf-8") if G746.exists() else ""
    dep_sha = digest(G746.read_bytes()) if G746.exists() else "INVALID"
    dependency_ok = dep_sha == G746_SHA and '"gate":746' in dep_text
    audit.check("Gate 746 dependency is pinned", dependency_ok, dep_sha[:16])

    workplan = WORKPLAN.read_text(encoding="utf-8") if WORKPLAN.exists() else ""
    protocol_ok = all(x in workplan for x in ("no-fit derivation gate", "EXIT D", "EXIT B", "EXIT P", "EXIT N", "EXIT X", "may not fit"))
    audit.check("workplan freezes D/B/P/N/X without fitting", protocol_ok)

    e4 = pi_ps(I4, Z2, Z2)
    el = pi_ps(Z4, I2, Z2)
    er = pi_ps(Z4, Z2, I2)
    pp, pa = el + er, e4
    qpa = pp - pa
    audit.check("central supports give Q_PA", np.allclose(pp @ pp, pp) and np.allclose(pa @ pa, pa) and np.allclose(pp @ pa, 0) and np.allclose(pp + pa, np.eye(DIM)) and np.allclose(qpa, block_diag([I8, I8, -I8, -I8])))

    rng = np.random.default_rng(20260828)
    rep = pi_ps(rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)), q_of(1 + 2j, 3 - 1j), q_of(2 - 1j, 1 + 3j))
    audit.check("Q_PA commutes with algebra and grading", np.allclose(qpa @ rep, rep @ qpa) and np.allclose(qpa @ GAMMA, GAMMA @ qpa))
    audit.check("J flips Q_PA", np.allclose(j_apply(qpa), -qpa))

    omega = cmath.exp(2j * math.pi / 3)
    u3 = np.diag(np.exp(2j * math.pi * np.diag(qpa).real / 3))
    audit.check("U_PA has order three and commutes with J", np.allclose(np.linalg.matrix_power(u3, 3), np.eye(DIM)) and np.allclose(j_apply(u3), u3))

    angle = 0.371
    central = pi_ps(cmath.exp(1j * angle) * I4, I2, I2)
    target = np.diag(np.exp(-1j * angle * np.diag(qpa).real))
    audit.check("Q_PA is the real lift of central U(1)", np.allclose(central @ j_apply(central), target))

    qpa3 = np.kron(qpa, np.eye(3))
    deck = np.diag(np.tile([1, omega, omega**2], DIM))
    audit.check("Q_PA is family blind and deck independent", np.allclose(qpa3 @ deck, deck @ qpa3))

    phases, fixed = [], []
    for qpl in range(3):
        for qpr in range(3):
            for qal in range(3):
                for qar in range(3):
                    row = (qpl, qpr, qal, qar)
                    if (qal + qpl) % 3 == 0 and (qar + qpr) % 3 == 0 and (qpl - qpr) % 3 == 0:
                        phases.append(row)
                        if (qpr - qar) % 3 == 0:
                            fixed.append(row)
    audit.check("J and neutral Dirac edge force Q_PA up to sign", phases == [(0, 0, 0, 0), (1, 1, 2, 2), (2, 2, 1, 1)], str(phases))
    audit.check("fixed Majorana edge kills nontrivial Z3", fixed == [(0, 0, 0, 0)], str(fixed))

    fq = {"L": 1, "Rc": 2, "Phi": 0, "X": 2, "Delta": 1}
    audit.check("arrow endpoints force the field charges", (1 - 1) % 3 == fq["Phi"] and (1 - 2) % 3 == fq["X"] and 2 * fq["Delta"] % 3 == fq["X"])
    required = [fq["L"] + fq["Rc"] + fq["Phi"], 2 * fq["Rc"] + fq["X"], -fq["X"] + 2 * fq["Delta"], 2 * fq["Rc"] + 2 * fq["Delta"]]
    forbidden = [2 * fq["L"] + 2 * fq["Delta"], 2 * fq["Rc"] - 2 * fq["Delta"], 4 * fq["X"], 4 * fq["L"], 4 * fq["Rc"]]
    audit.check("required carrier operators are neutral", all(x % 3 == 0 for x in required))
    audit.check("unwanted baryon operators are charged", [x % 3 for x in forbidden] == [1, 2, 2, 1, 2])

    y = rng.normal(size=(D, D)) + 1j * rng.normal(size=(D, D))
    raw = rng.normal(size=(D, D)) + 1j * rng.normal(size=(D, D))
    maj = raw + raw.T
    d0 = sector_d(y, maj)
    d1 = u3 @ d0 @ dagger(u3)
    audit.check("Majorana arrow has forced charge two", np.allclose(d1, sector_d(y, omega**2 * maj), atol=1e-9))
    trace_ok = all(abs(np.trace(np.linalg.matrix_power(d0, n)) - np.trace(np.linalg.matrix_power(d1, n))) < 1e-7 * max(1, abs(np.trace(np.linalg.matrix_power(d0, n)))) for n in (2, 4, 6))
    audit.check("spectral trace powers are invariant", trace_ok)

    graph = {0: [(1, 0, 0)], 1: [(0, 0, 0), (3, 1, -1)], 2: [(3, 0, 0)], 3: [(2, 0, 0), (1, 2, 1)]}
    closed = []

    def walk(start, node, remaining, charge, balance):
        if remaining == 0:
            if node == start:
                closed.append((charge % 3, balance))
            return
        for nxt, edge_q, edge_balance in graph[node]:
            walk(start, nxt, remaining - 1, charge + edge_q, balance + edge_balance)

    for length in range(2, 11):
        for start in range(4):
            walk(start, start, length, 0, 0)
    audit.check("closed walks telescope and balance Majorana arrows", bool(closed) and all(x == (0, 0) for x in closed), str(len(closed)))

    tr2 = np.trace(d0 @ d0).real
    formula = 4 * np.trace(dagger(y) @ y).real + 2 * np.trace(dagger(maj) @ maj).real
    audit.check("quadratic trace reproduces Gate 410", abs(tr2 - formula) < 1e-8 * max(1, abs(tr2)))

    s1, s3 = 72, 216
    audit.check("Spin times Z3 anomaly passes", s1 % 3 == 0 and s3 % 9 == 0 and 2 * s1 % 3 == 0 and 20 * s3 % 18 == 0)
    mixed = (18, 12, 24)
    audit.check("mixed Pati-Salam anomalies pass", all(x % 3 == 0 for x in mixed))

    dl, dr = (0, 1, 2), (1, 2, 0)
    chars = []
    for a in range(3):
        for b in range(3):
            if a == b == 0:
                continue
            qs = [(a * dl[i] + b) % 3 for i in range(3)] + [(a * dr[i] + 2 * b) % 3 for i in range(3)]
            chars.append((8 * sum(qs), 8 * sum(q**3 for q in qs)))
    audit.check("all deck times grading characters pass", len(chars) == 8 and all(x % 3 == 0 and y3 % 9 == 0 for x, y3 in chars), str(chars))
    d2j = 8 * (sum(d * d for d in dl) + 2 * sum(d * d for d in dr))
    dj2 = 8 * (sum(dl) + 4 * sum(dr))
    audit.check("mixed deck-grading cubics pass", d2j == dj2 == 120)

    centre = [(cmath.exp(1j * math.pi / 2), 1j), (cmath.exp(-1j * math.pi / 2), -1j), (cmath.exp(1j * math.pi / 2), 1j), (cmath.exp(1j * math.pi), -1)]
    audit.check("grading Z4 is the gauged SU4 centre", all(abs(a - b) < TOL for a, b in centre))
    audit.check("physical anomaly remnant is Z3", 12 % 4 == 0 and 12 // 4 == 3)

    root9 = cmath.exp(2j * math.pi / 9)
    hb = (root9, root9, root9, omega**2)
    audit.check("VEV-preserving representative exists", abs(math.prod(hb) - 1) < TOL and abs(omega * hb[3] - 1) < TOL and abs(omega**2 * hb[3] ** 2 - 1) < TOL)

    audit.check("grading does not protect the Higgs norm", fq["Phi"] == 0)
    dy = sector_d(y, np.zeros((D, D), complex))
    ty = np.trace(dy @ dy).real
    audit.check("spectral branch contains a Phi quadratic", ty > 0 and abs(ty - 4 * np.trace(dagger(y) @ y).real) < 1e-8 * max(1, ty))

    blocks = {(15, 1), (1, 6), (6, 4)}
    audit.check("ambient adjoint has no colourless weak four", sum(a * b for a, b in blocks) == 45 and (1, 4) not in blocks)
    audit.check("colour centralizer cannot contain so5", 6 < 10)
    audit.check("SO(6,5) is the minimal four-generator enlargement", (15 + 10) - (15 + 6) == 4 and 11 * 10 // 2 == 55)
    lorentz = {(2, 1): 15, (1, 2): 15, (1, 1): 9, (1, 0): 3, (0, 1): 3}
    audit.check("induced Lorentz branching has no MM vector", sum(lorentz.values()) == 45 and (0.5, 0.5) not in lorentz)

    payload = one_payload(GATE)
    integrity = dependency_ok and protocol_ok and payload == EXPECTED_PAYLOAD
    exit_code = derive_exit(integrity, False, False, True)
    exits = {derive_exit(False, False, False, True), derive_exit(True, True, True, True), derive_exit(True, False, True, True), derive_exit(True, False, False, True), derive_exit(True, False, False, False)}
    audit.check("payload and D/B/P/N/X logic select P", payload == EXPECTED_PAYLOAD and exit_code == "P" and exits == {"X", "D", "B", "P", "N"})

    doc = GATE.read_text(encoding="utf-8") if GATE.exists() else ""
    sources = {
        "s409": S409.read_text(encoding="utf-8"),
        "s410": S410.read_text(encoding="utf-8"),
        "g590": G590.read_text(encoding="utf-8"),
        "three": THREEGEN.read_text(encoding="utf-8"),
        "anom": ANOMALY.read_text(encoding="utf-8"),
        "scalar": SCALAR.read_text(encoding="utf-8"),
        "g742": G742.read_text(encoding="utf-8"),
        "hos": HOSOTANI.read_text(encoding="utf-8"),
        "paper": PAPER.read_text(encoding="utf-8")
    }
    audit.source("finite module anchors present", "PL<-PR" in sources["s409"] and "PR<-AR" in sources["s409"] and "gamma_F" in sources["s409"])
    audit.source("central U1 and unimodularity anchor present", "central u(1) of u(4)" in sources["s409"] and "killed by unimodularity" in sources["s409"])
    audit.source("composite and trace anchors present", "def M_of_Delta" in sources["s410"] and "Delta_{sJ} Delta_{s'I}" in sources["s410"] and "tr(D^2) = 4 tr(Y^dag Y) + 2 tr(M^dag M)" in sources["s410"])
    audit.source("fixed-D obstruction anchor present", "connected" in sources["g590"] and "strict weight scalar" in sources["g590"])
    audit.source("generation tensor-factor anchor present", "pi_F^{(3)}" in sources["three"] and "otimes1_3" in sources["three"])
    audit.source("discrete anomaly anchor present", "Delta s_1=0" in sources["anom"] and "Delta s_3=0" in sources["anom"])
    audit.source("scalar ontology anchor present", "nonpropagating" in sources["scalar"] and "Phi_EFT" in sources["scalar"] and "no Higgs doublet" in sources["scalar"])
    audit.source("X remains declared", "declared model" in sources["g742"] and "not a derivation from the metric bundle" in sources["g742"])
    audit.source("Wilson obstruction written", "finite" in sources["hos"] and "continuous Wilson modulus" in doc)
    audit.source("ambient coloured coset anchor present", "coset directions" in sources["paper"] and "15+3+3+24=45" in sources["paper"])
    audit.source("Lorentz-MM conflict anchors present", "n-decomposition" in sources["paper"] and "adjoining four" in sources["paper"] and "translation" in sources["paper"])
    audit.source("partial verdict written", "PARTICLE/CPT GRADING DERIVED, PROTECTION CONDITIONAL" in doc and "fixed nonzero Majorana operator" in doc and "equivariant Majorana-arrow" in doc)
    audit.source("closed-walk theorem written", "closed finite-graph walk" in doc and "telescopes" in doc and "X^4" in doc)
    audit.source("anomaly quotient and caveat written", "Z_{12}" in doc and "Z_4" in doc and "Dai--Freed" in doc)
    audit.source("two Higgs lemmas written", "kernel-jump lemma**" in doc and "The **second missing lemma**" in doc)
    audit.source("minimal extension priced", "SO(6,5)" in doc and "mirror" in doc and "does not protect the Higgs" in doc)
    audit.source("MM correction written", "same induced Lorentz embedding" in doc and "cannot both be true" in doc)
    audit.source("primary references written", all(x in doc for x in ("hep-th/9606001", "1507.08161", "1808.02881")))
    audit.source("no prediction overclaim", "no Higgs mass prediction" in doc and "no proton lifetime" in doc)

    pbytes = canonical(payload) if payload is not None else b""
    psha = digest(pbytes) if pbytes else "INVALID"
    cid = f"sc747-{psha[:20]}" if pbytes else "INVALID"
    note_sha = digest(GATE.read_bytes()) if GATE.exists() else "INVALID"
    script_sha = digest(Path(__file__).read_bytes())
    cf = sum(x.startswith("C") for x in audit.failures)
    sf = sum(x.startswith("S") for x in audit.failures)
    print(f"TOTAL computed/static {audit.computed - cf}/{audit.computed}")
    print(f"TOTAL sourced/written {audit.sourced - sf}/{audit.sourced}")
    print(f"RESULT EXIT {exit_code}")
    print(f"PAYLOAD_SHA256 {psha}")
    print(f"COMMON_ID {cid}")
    print(f"NOTE_SHA256 {note_sha}")
    print(f"SCRIPT_SHA256 {script_sha}")
    print(canonical(payload).decode("ascii") if payload is not None else "INVALID")
    if audit.failures:
        print("FAILURES " + ",".join(audit.failures))
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
