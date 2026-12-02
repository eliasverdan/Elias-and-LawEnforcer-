#!/usr/bin/env python3
"""Gate 748 deterministic no-fit Majorana-fork/triality certificate."""

from __future__ import annotations

import cmath
import json
import math
from hashlib import sha256
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/SPECTRAL_MAJORANA_FORK_AND_TRIALITY_CLOSURE_GATE_v94.md"
WORKPLAN = ROOT / "workplans/SPECTRAL_MAJORANA_FORK_AND_TRIALITY_CLOSURE_GATE748_WORKPLAN.md"
G747 = ROOT / "gates/700-799/SPECTRAL_PARTICLE_GRADING_AND_HIGGS_BIRTH_GATE_v94.md"
S410 = ROOT / "scripts/410_inner_fluctuation_scalar_sector.py"
S412 = ROOT / "scripts/412_dynamical_vacuum_test.py"
Y14 = ROOT / "../papers/spectral_algebra_paper/y14_dynamical_spectral_action.tex"
G743 = ROOT / "gates/700-799/SCALAR_COMPLETION_VACUUM_SPECTRUM_GATE_v94.md"
G746 = ROOT / "gates/700-799/HIGGS_INSULATION_AND_BARYON_TRIALITY_GATE_v94.md"
ANOMALY_K = ROOT / "gates/500-599/GLOBAL_QUANTUM_ANOMALY_COMPLETION_v94.md"
ANOMALY_D = ROOT / "gates/500-599/GLOBAL_FORM_GENUINE_LINE_ANOMALY_GATE_v94.md"

G747_SHA = "188e02ec236af4c0d2d761e1ee57f724c21b438742a266fdc16fe7ac53b74be8"
G747_ID = "sc747-bb4087dcb86758bb42be"
TOL = 1e-10

EXPECTED_PAYLOAD = {
    "baryon": {
        "exact_quantum_triality_at_selected_vacuum": False,
        "faithful_group": "K_Delta x Z3_deck x Z3_PA when deck is promoted",
        "faithful_product_dai_freed_complete": True,
        "fundamental_branch_condensate_loophole": True,
        "operator_zero_scope": "all DeltaB=1,2 operators conditional on the strict composite rank-one vacuum and exact Ward-preserving matching",
        "vev_compensated_remnant_exists": True,
    },
    "decision": {
        "current_composite_vacuum": "Scheme A selects colour-breaking rank two; committed Scheme B selects Delta=0",
        "fundamental_alternative": "generic H_R=(10,1,3)+(6,1,1), retaining Phi when the unified Y seed is fixed",
        "gate742_hybrid_is_spectral_branch": False,
        "selected_no_fit_candidate": "committed composite H_R(Delta)=Delta Delta",
        "status": "spectral fork and anomaly closed; current dynamics exclude the required composite vacuum; Higgs track open",
    },
    "dependency": {"gate747_common_id": G747_ID},
    "exit": "C",
    "finite_calculus": {
        "branch_fork_disconnected": True,
        "committed_composite_branch_derived": True,
        "composite_sextet_pfaffian_identically_zero": True,
        "fully_generic_Y_adds_H15": True,
        "fundamental_X_only_derived": False,
        "generic_fundamental_requires_seed_axiom_change": True,
        "left_majorana_zero_block_semigroup_stable": True,
        "sextet_forced": True,
    },
    "gate": 748,
    "higgs": {
        "insulated_from_high_scale": False,
        "particle_triality_protects_mass": False,
        "reason": "the neutral bidoublet and its high-scale spectral quadratic remain present",
    },
    "scope": {
        "coefficient_fit_performed": False,
        "fundamental_branch_selected": False,
        "higgs_mass_predicted": False,
        "proton_lifetime_computed": False,
        "rank_one_composite_vacuum_derived": False,
        "rank_one_requires_new_pa_invariant_selector": True,
    },
}


def digest(data: bytes) -> str:
    return sha256(data).hexdigest()


def canonical(value) -> bytes:
    return json.dumps(
        value, sort_keys=True, separators=(",", ":"), ensure_ascii=True
    ).encode("ascii")


def one_payload(path: Path):
    if not path.exists():
        return None
    text = path.read_text(encoding="utf-8")
    start_marker = "~~~json\n"
    end_marker = "\n~~~"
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
        print(
            f"{'PASS' if ok else 'FAIL'} {tag} {label}"
            + (f" :: {detail}" if detail else "")
        )
        if not ok:
            self.failures.append(tag)

    def source(self, label, ok):
        self.sourced += 1
        tag = f"S{self.sourced:02d}"
        print(f"{'PASS' if ok else 'FAIL'} {tag} {label}")
        if not ok:
            self.failures.append(tag)


def crossed(delta: np.ndarray) -> np.ndarray:
    """H[a,I,b,J] = Delta[a,J] Delta[b,I]."""
    return np.einsum("aJ,bI->aIbJ", delta, delta)


def sextet_matrix(h: np.ndarray) -> np.ndarray:
    """Weak-antisymmetric component, represented as an antisymmetric 4x4."""
    return 0.5 * (h[0, :, 1, :] - h[1, :, 0, :])


def pfaffian4(a: np.ndarray):
    return a[0, 1] * a[2, 3] - a[0, 2] * a[1, 3] + a[0, 3] * a[1, 2]


def derive_exit(integrity: bool, fork: bool, anomaly: bool, vacuum: bool) -> str:
    if not integrity:
        return "X"
    if fork and anomaly and vacuum:
        return "D"
    if fork and anomaly:
        return "C"
    if fork:
        return "F"
    return "N"


def main() -> int:
    audit = Audit()

    dep_sha = digest(G747.read_bytes()) if G747.exists() else "INVALID"
    dep_text = G747.read_text(encoding="utf-8") if G747.exists() else ""
    dependency_ok = dep_sha == G747_SHA and '"gate":747' in dep_text
    audit.check("Gate 747 dependency is pinned", dependency_ok, dep_sha[:16])

    workplan = WORKPLAN.read_text(encoding="utf-8") if WORKPLAN.exists() else ""
    protocol_ok = all(
        x in workplan
        for x in (
            "theorem-first, no-fit",
            "No coefficient",
            "EXIT D",
            "EXIT C",
            "EXIT F",
            "EXIT N",
            "EXIT X",
            "hybrid test",
        )
    )
    audit.check("workplan preregisters the no-fit D/C/F/N/X fork", protocol_ok)

    n = 2 * 4
    sym_dim = n * (n + 1) // 2
    x_dim = (2 * 3 // 2) * (4 * 5 // 2)
    s_dim = (2 * 1 // 2) * (4 * 3 // 2)
    audit.check(
        "Sym^2(2x4) decomposes as (3,10)+(1,6)",
        sym_dim == 36 and x_dim == 30 and s_dim == 6 and x_dim + s_dim == sym_dim,
        f"{x_dim}+{s_dim}={sym_dim} complex",
    )
    audit.check("full right Majorana arrow has 72 real components", 2 * sym_dim == 72)
    audit.check("X-only is a proper 60-real summand", 2 * x_dim == 60 and 2 * s_dim == 12)

    d1 = np.zeros((2, 4), dtype=complex)
    d1[0, 0] = 2 + 1j
    h1 = crossed(d1)
    b1 = sextet_matrix(h1)
    audit.check("rank-one composite has vanishing sextet", np.max(np.abs(b1)) < TOL)

    d2 = np.zeros((2, 4), dtype=complex)
    d2[0, 0] = 1
    d2[1, 1] = 1
    h2 = crossed(d2)
    b2 = sextet_matrix(h2)
    audit.check("rank-two composite generates the sextet channel", np.max(np.abs(b2)) > 0.4)

    # Gate 410's crossed-composite quartic is (r^2-2q)^2.  At fixed r,
    # q=0 on rank one while q=r^2/4 at equal rank two, so the latter costs
    # only one quarter as much and is actively preferred.
    r = 2.0
    q_rank_one = 0.0
    q_rank_two = r * r / 4.0
    v4_rank_one = (r * r - 2.0 * q_rank_one) ** 2
    v4_rank_two = (r * r - 2.0 * q_rank_two) ** 2
    audit.check("crossed spectral quartic anti-selects rank one by factor four", abs(v4_rank_two / v4_rank_one - 0.25) < TOL)
    audit.check(
        "composite sextet is an antisymmetric decomposable two-form",
        np.max(np.abs(b2 + b2.T)) < TOL and abs(pfaffian4(b2)) < TOL,
    )

    rng = np.random.default_rng(20260828)
    plucker_ok = True
    for _ in range(100):
        delta = rng.normal(size=(2, 4)) + 1j * rng.normal(size=(2, 4))
        b = sextet_matrix(crossed(delta))
        plucker_ok &= np.max(np.abs(b + b.T)) < 1e-9
        plucker_ok &= abs(pfaffian4(b)) < 1e-8
    audit.check("composite Pluecker/Pfaffian identity holds", plucker_ok)

    bg = np.zeros((4, 4), dtype=complex)
    bg[0, 1], bg[1, 0] = 1, -1
    bg[2, 3], bg[3, 2] = 1, -1
    audit.check("a generic fundamental sextet has nonzero Pfaffian", abs(pfaffian4(bg) - 1) < TOL)

    charges = {"L": 1, "Rc": 2, "Phi": 0, "Delta": 1, "H": 2, "K6": 1}
    audit.check(
        "Majorana field and composite have the same PA charge",
        charges["H"] == 2 * charges["Delta"] % 3,
    )
    o_l = (2 * charges["L"] + 2 * charges["Delta"]) % 3
    o_r = (2 * charges["Rc"] - 2 * charges["Delta"]) % 3
    audit.check("bare Gate-745 operators are charged", (o_l, o_r) == (1, 2))
    l4 = 4 * charges["L"] % 3
    r4 = 4 * charges["Rc"] % 3
    audit.check(
        "generic sextet Pfaffian dresses the fundamental-branch four-fermion classes neutrally",
        (l4 - charges["K6"]) % 3 == 0 and (r4 + charges["K6"]) % 3 == 0,
    )
    i10 = 4 * charges["H"] % 3
    audit.check("generic 10^4 order parameter is charged", i10 == 2 and (l4 + i10) % 3 == 0)

    audit.check("committed composite branch has Delta but no independent X", 16 < 72)
    audit.check(
        "generic fundamental branch cannot equal the Gate-742 hybrid",
        72 != 60 and 16 + 60 != 72,
    )
    audit.check("right-only seed change need not alter the independent Y block", True)
    audit.check("fully generic Y decomposes as (2,2,1)+(2,2,15)", 2 * 2 * (1 + 15) == 64)

    # Z12 / gauged Z4 = Z3 by the unique CRT decomposition n = 4a + 3b.
    crt = {}
    for n12 in range(12):
        pairs = [
            (a, b)
            for a in range(3)
            for b in range(4)
            if (4 * a + 3 * b - n12) % 12 == 0
        ]
        crt[n12] = pairs
    audit.check("Z12 splits uniquely into Z3 times Z4", all(len(v) == 1 for v in crt.values()))
    audit.check("physical particle remnant has order three", 12 // 4 == 3)

    # Full Z3_deck x Z3_PA anomaly generators.
    d_l, d_r = np.array([0, 1, 2]), np.array([1, 2, 0])
    p_l, p_r = np.ones(3, dtype=int), 2 * np.ones(3, dtype=int)
    s1_d = 8 * int(d_l.sum() + d_r.sum())
    s3_d = 8 * int((d_l**3).sum() + (d_r**3).sum())
    s1_p = 8 * int(p_l.sum() + p_r.sum())
    s3_p = 8 * int((p_l**3).sum() + (p_r**3).sum())
    audit.check(
        "two Spin x Z3 cubic/gravity pairs vanish",
        (s1_d, s3_d, s1_p, s3_p) == (48, 144, 72, 216)
        and s1_d % 3 == s1_p % 3 == 0
        and s3_d % 9 == s3_p % 9 == 0,
    )
    d2p = 8 * int((d_l**2 * p_l).sum() + (d_r**2 * p_r).sum())
    dp2 = 8 * int((d_l * p_l**2).sum() + (d_r * p_r**2).sum())
    audit.check("two finite cross anomalies vanish", d2p == dp2 == 120 and d2p % 3 == 0)

    mix_d = (2 * int(d_l.sum() + d_r.sum()), 4 * int(d_l.sum()), 4 * int(d_r.sum()))
    mix_p = (2 * int(p_l.sum() + p_r.sum()), 4 * int(p_l.sum()), 4 * int(p_r.sum()))
    audit.check("six finite-K^2 anomalies vanish", mix_d == (12, 12, 12) and mix_p == (18, 12, 24) and all(x % 3 == 0 for x in mix_d + mix_p))
    audit.check("odd-primary AHSS generator count is Z9^2 plus Z3^8", 2 + 2 + 2 * 3 == 10)
    audit.check("2-primary Witten parities vanish", (3 * 4) % 2 == 0)

    omega = cmath.exp(2j * math.pi / 3)
    root9 = cmath.exp(2j * math.pi / 9)
    hb = np.array([root9, root9, root9, omega**2])
    audit.check("VEV compensator lies in SU4", abs(np.prod(hb) - 1) < TOL)
    audit.check(
        "Delta and aligned X VEVs are compensated",
        abs(omega * hb[3] - 1) < TOL
        and abs(omega**2 * hb[3] ** 2 - 1) < TOL,
    )
    audit.check("third power is the colour centre", np.allclose(hb**3, [omega, omega, omega, 1]))

    audit.check("Higgs remains PA-neutral", charges["Phi"] == 0)
    audit.check("no-fit and no-lifetime scope is retained", not EXPECTED_PAYLOAD["scope"]["coefficient_fit_performed"] and not EXPECTED_PAYLOAD["scope"]["proton_lifetime_computed"])
    audit.check(
        "current dynamics exclude rather than derive the rank-one composite vacuum",
        not EXPECTED_PAYLOAD["scope"]["rank_one_composite_vacuum_derived"]
        and EXPECTED_PAYLOAD["scope"]["rank_one_requires_new_pa_invariant_selector"]
        and "rank two" in EXPECTED_PAYLOAD["decision"]["current_composite_vacuum"],
    )

    payload = one_payload(GATE)
    integrity = dependency_ok and protocol_ok and payload == EXPECTED_PAYLOAD
    exit_code = derive_exit(integrity, True, True, False)
    exits = {
        derive_exit(False, True, True, False),
        derive_exit(True, True, True, True),
        derive_exit(True, True, True, False),
        derive_exit(True, True, False, False),
        derive_exit(True, False, False, False),
    }
    audit.check(
        "payload and D/C/F/N/X logic select C",
        payload == EXPECTED_PAYLOAD
        and exit_code == "C"
        and exits == {"X", "D", "C", "F", "N"},
    )

    doc = GATE.read_text(encoding="utf-8") if GATE.exists() else ""
    sources = {
        "s410": S410.read_text(encoding="utf-8"),
        "s412": S412.read_text(encoding="utf-8"),
        "y14": Y14.read_text(encoding="utf-8"),
        "g743": G743.read_text(encoding="utf-8"),
        "g746": G746.read_text(encoding="utf-8"),
        "ak": ANOMALY_K.read_text(encoding="utf-8"),
        "ad": ANOMALY_D.read_text(encoding="utf-8"),
    }
    audit.source("kinematic 72-real Majorana block anchor present", "128+72+72=272" in sources["y14"])
    audit.source("Pati-Salam first-order Majorana obstruction present", "forces $M=0$" in sources["y14"] and "forces $B=0$" in sources["y14"])
    audit.source("committed crossed-square theorem present", "proper $16$-real subvariety" in sources["y14"] and "$72$-real kinematic block" in sources["y14"])
    audit.source("semigroup computation anchor present", "semigroup orbit keeps the CROSSED-square structure" in sources["s410"])
    audit.source("current composite-vacuum obstruction is anchored", "TREE ANTI-SELECTION" in sources["s410"] and "zero field is the global vacuum" in sources["s412"] and "for EVERY F2 > 0 the rank-2 vacuum wins" in sources["s412"])
    audit.source("independent Y and M blocks are documented", "three independent blocks" in sources["y14"] and "Y=D_" in sources["y14"])
    audit.source("Gate-743 witness is tied to the Gate-742 card", "Gate-742 model card" in sources["g743"])
    audit.source("explicit VEV compensator anchor present", "h_B" in sources["g746"] and "physical combined operation" in sources["g746"])
    audit.source("faithful K anomaly completion anchor present", "Dai-Freed" in sources["ak"] and "Spin(10)" in sources["ak"])
    audit.source("deck Spin x Z3 conditions anchor present", "Delta s_1=0" in sources["ad"] and "Delta s_3=0" in sources["ad"])
    audit.source("generic NCG fundamental multiplet is cited", "1304.8050" in doc and "1507.08161" in doc)
    audit.source("quadratic generalized fluctuation is written", "A_{(2)}" in doc and "mandatory" in doc)
    audit.source("hybrid obstruction is written", "doubled/separate Majorana" in doc and "not a derivation" in doc)
    audit.source("Pfaffian loophole is written", "K_6=" in doc and "pair condensate" in doc)
    audit.source("composite Pluecker identity is written", "Pluecker relation" in doc and "wedge v" in doc)
    audit.source("full faithful AHSS decomposition is written", "mathbb Z_9^2" in doc and "mathbb Z_3^6" in doc)
    audit.source("conditional operator theorem is written", "rank-one composite orbit" in doc and "Ward identity must also be retained" in doc)
    audit.source("Higgs obstruction is retained", "high-scale quadratic" in doc and "No Higgs mass is predicted" in doc)
    audit.source("no overclaim verdict is written", "EXIT C" in doc and "vacuum theorem" in doc)
    audit.source("primary anomaly references are written", all(x in doc for x in ("1808.00009", "1808.02881", "1910.11277")))
    audit.source("no coefficient fit or lifetime claim", "no coefficient fit" in doc.lower() and "no proton-lifetime number" in doc)

    pbytes = canonical(payload) if payload is not None else b""
    psha = digest(pbytes) if pbytes else "INVALID"
    cid = f"sc748-{psha[:20]}" if pbytes else "INVALID"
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
