#!/usr/bin/env python3
"""Gate 746 deterministic structural Higgs/baryon certificate.

No parameter fit is performed.  The script checks the Hermitian-norm portal
identity, representation arithmetic, frozen high-scale mismatch, baryon-
triality operator charges, flavour-deck counterexample, elementary anomaly
sums and the VEV-preserving diagonal transformation.  It distinguishes an
algebraically consistent structural target from a theorem already derived by
the metric-bundle programme.
"""

from __future__ import annotations

import cmath
import json
import math
import re
from hashlib import sha256
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/HIGGS_INSULATION_AND_BARYON_TRIALITY_GATE_v94.md"
WORKPLAN = ROOT / "workplans/HIGGS_INSULATION_AND_BARYON_TRIALITY_GATE746_WORKPLAN.md"
GATE745 = ROOT / "gates/700-799/NO_FIT_SCALAR_NATURALNESS_AND_PROTON_GATE_v94.md"
SCALAR_LEDGER = ROOT / "gates/700-799/SCALAR_HIGGS_SPURION_LEDGER_GATE_v94.md"
MONOLITH = ROOT / "paper/sm_from_lorentzian_metrics_standalone_clean.tex"

GATE745_SHA = "a2c1958e43e58f2ebfb424f2e082f1b8fc45a26827748750c9515c5b86e69502"
GATE745_ID = "sc745-29f6dc547b1ae4e4fc88"


EXPECTED_PAYLOAD = {
    "baryon": {
        "candidate": "independent family-blind Z3_J",
        "charges": {"Delta": 1, "L": 1, "Phi": 0, "Rc": 2, "X": 2},
        "diagonal_relabel_sufficient": False,
        "existing_family_deck_sufficient": False,
        "faithful_global_anomaly_audit_complete": False,
        "gate745_dimension5_forbidden": True,
        "geometric_origin_derived": False,
        "perturbative_discrete_anomaly_sums_pass": True,
        "required_vertices_allowed": True,
        "vevs_preserve_diagonal_remnant": True,
        "X4_and_four_fermion_forbidden": True,
    },
    "decision": {
        "current_geometry": "does not yet protect the physical Higgs",
        "selected_branch": "late-emergent shift-protected Higgs plus independent Z3_J",
        "status": "structural target identified, not derived",
        "x_only_heavy_branch": "preferred simplification pending vacuum gate",
    },
    "dependency": {"gate745_common_id": GATE745_ID},
    "exit": "C",
    "gate": 746,
    "heavy_branch": {
        "x_only_alone_protects_higgs": False,
        "x_only_alone_protects_proton": False,
        "x_only_direct_majorana": True,
        "x_only_rep_level_breaking_to_SM": True,
        "x_only_vacuum_certified": False,
    },
    "higgs": {
        "current_metric_flatness_transports_to_physical_higgs": False,
        "current_PS_adjoint_contains_bidoublet": False,
        "current_wilson_line_is_continuous_higgs_modulus": False,
        "fit_performed": False,
        "minimal_representation_target": "SO(5)/SO(4)=(2,2)",
        "ordinary_linear_symmetry_forbids_norm_portal": False,
        "required_mechanism": (
            "H absent above w and emergent below w with exact shift or "
            "large-gauge Ward identity"
        ),
        "w2_threshold_coefficient_derived_zero": False,
    },
    "scope": {
        "new_low_scale_installed": False,
        "new_symmetry_installed": False,
        "proton_lifetime_computed": False,
    },
}


def digest(data: bytes) -> str:
    return sha256(data).hexdigest()


def canonical(obj: object) -> bytes:
    return json.dumps(
        obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True
    ).encode("ascii")


def reject_duplicates(pairs):
    out = {}
    for key, value in pairs:
        if key in out:
            raise ValueError(f"duplicate JSON key {key}")
        out[key] = value
    return out


def payloads(path: Path) -> list[dict]:
    if not path.exists():
        return []
    text = path.read_text(encoding="utf-8")
    blocks = re.findall(r"(?:```|~~~)json\r?\n(.*?)\r?\n(?:```|~~~)", text, re.S)
    out = []
    for block in blocks:
        try:
            value = json.loads(block, object_pairs_hook=reject_duplicates)
        except (ValueError, json.JSONDecodeError):
            continue
        if isinstance(value, dict):
            out.append(value)
    return out


class Audit:
    def __init__(self) -> None:
        self.computed = 0
        self.sourced = 0
        self.failures: list[str] = []

    def check(self, label: str, ok: bool, detail: str = "") -> bool:
        self.computed += 1
        tag = f"C{self.computed:02d}"
        suffix = f" :: {detail}" if detail else ""
        print(f"{'PASS' if ok else 'FAIL'} {tag} {label}{suffix}", flush=True)
        if not ok:
            self.failures.append(tag)
        return ok

    def source(self, label: str, ok: bool) -> bool:
        self.sourced += 1
        tag = f"S{self.sourced:02d}"
        print(f"{'PASS' if ok else 'FAIL'} {tag} {label}", flush=True)
        if not ok:
            self.failures.append(tag)
        return ok


def unordered_masks(charges: tuple[int, ...], scalar_charge: int) -> list[str]:
    names = ("tau", "mu", "e")
    out = []
    for i in range(3):
        for j in range(i, 3):
            if (charges[i] + charges[j] + scalar_charge) % 3 == 0:
                out.append(f"{names[i]}-{names[j]}")
    return out


def close(a: complex, b: complex, tol: float = 1e-12) -> bool:
    return abs(a - b) < tol


def derive_exit(*, integrity: bool, current_derivation: bool, candidate: bool) -> str:
    if not integrity:
        return "X"
    if current_derivation:
        return "D"
    if candidate:
        return "C"
    return "R"


def main() -> int:
    audit = Audit()

    # Dependency and no-fit protocol.
    gate745_payloads = payloads(GATE745)
    gate745_sha = digest(GATE745.read_bytes()) if GATE745.exists() else "INVALID"
    gate745_common = (
        f"sc745-{digest(canonical(gate745_payloads[0]))[:20]}"
        if len(gate745_payloads) == 1
        else "INVALID"
    )
    dependency_ok = audit.check(
        "Gate 745 dependency is unique and hash pinned",
        len(gate745_payloads) == 1
        and gate745_sha == GATE745_SHA
        and gate745_common == GATE745_ID,
        detail=f"matches={len(gate745_payloads)}, id={gate745_common}, note={gate745_sha[:16]}",
    )

    workplan = WORKPLAN.read_text(encoding="utf-8") if WORKPLAN.exists() else ""
    protocol_ok = audit.check(
        "workplan freezes a structural no-fit gate and four exits",
        all(
            token in workplan
            for token in (
                "structural no-fit gate",
                "EXIT D",
                "EXIT C",
                "EXIT R",
                "EXIT X",
                "may not fit a portal",
            )
        ),
    )

    # Hermitian norm identity for every scanned cyclic charge assignment.
    phase_checks = 0
    phase_ok = True
    for modulus in range(2, 41):
        for q_h in range(modulus):
            for q_s in range(modulus):
                q_h_norm = (-q_h + q_h) % modulus
                q_s_norm = (-q_s + q_s) % modulus
                phase_ok &= q_h_norm == q_s_norm == 0
                phase_ok &= (q_h_norm + q_s_norm) % modulus == 0
                phase_checks += 1
    audit.check(
        "ordinary phase charges cannot forbid the product of Hermitian norms",
        phase_ok,
        detail=f"assignments={phase_checks}",
    )

    reps = {
        "Phi": {"SU2L", "SU2R"},
        "Delta": {"SU4", "SU2R"},
        "X": {"SU4", "SU2R"},
        "nu": {"SU4", "SU2L"},
    }
    audit.check(
        "every elementary Higgs candidate shares a gauge factor with a heavy carrier",
        bool(reps["Phi"] & reps["Delta"])
        and bool(reps["Phi"] & reps["X"])
        and bool(reps["nu"] & reps["Delta"]),
        detail=(
            f"Phi-Delta={sorted(reps['Phi'] & reps['Delta'])}, "
            f"Phi-X={sorted(reps['Phi'] & reps['X'])}, "
            f"nu-Delta={sorted(reps['nu'] & reps['Delta'])}"
        ),
    )

    ps_adjoint = {(15, 1, 1), (1, 3, 1), (1, 1, 3)}
    audit.check(
        "the current Pati-Salam adjoint contains no Higgs bidoublet",
        (1, 2, 2) not in ps_adjoint and sum(a * b * c for a, b, c in ps_adjoint) == 21,
        detail=f"adjoint={sorted(ps_adjoint)}",
    )

    dim_so5 = 5 * 4 // 2
    dim_so4 = 4 * 3 // 2
    audit.check(
        "SO(5)/SO(4) has four real coordinates, the dimension of (2,2)",
        dim_so5 == 10 and dim_so4 == 6 and dim_so5 - dim_so4 == 2 * 2,
        detail=f"{dim_so5}-{dim_so4}={dim_so5-dim_so4}",
    )

    w = 5.61e9
    m_h = 125.0
    couplings = (0.458, 0.570, 0.663)
    heavy_masses = tuple(g * g * w / (4.0 * math.pi) for g in couplings)
    mass_ratios = tuple(mass / m_h for mass in heavy_masses)
    audit.check(
        "the frozen one-loop heavy scale remains far above 125 GeV",
        min(heavy_masses) > 9.0e7
        and max(heavy_masses) < 2.1e8
        and min(mass_ratios) > 7.0e5,
        detail="; ".join(f"{m:.6e}/{r:.6e}" for m, r in zip(heavy_masses, mass_ratios)),
    )

    # Family-blind baryon triality.
    q = {"L": 1, "Rc": 2, "Phi": 0, "Delta": 1, "X": 2}
    required = {
        "LRcPhi": q["L"] + q["Rc"] + q["Phi"],
        "RcRcX": 2 * q["Rc"] + q["X"],
        "XdagDeltaDelta": -q["X"] + 2 * q["Delta"],
    }
    audit.check(
        "independent Z3_J preserves every required carrier vertex",
        all(value % 3 == 0 for value in required.values()),
        detail=str({key: value % 3 for key, value in required.items()}),
    )

    forbidden = {
        "LLDeltaDelta": 2 * q["L"] + 2 * q["Delta"],
        "RcRcDeltadagDeltadag": 2 * q["Rc"] - 2 * q["Delta"],
        "X4": 4 * q["X"],
        "L4": 4 * q["L"],
        "Rc4": 4 * q["Rc"],
    }
    expected_forbidden = {
        "LLDeltaDelta": 1,
        "RcRcDeltadagDeltadag": 2,
        "X4": 2,
        "L4": 1,
        "Rc4": 2,
    }
    audit.check(
        "Z3_J forbids the dimension-five, X4 and four-fermion baryon operators",
        {key: value % 3 for key, value in forbidden.items()} == expected_forbidden,
        detail=str({key: value % 3 for key, value in forbidden.items()}),
    )

    audit.check(
        "on gauge singlets J=4B is baryon triality",
        all((4 * baryon - baryon) % 3 == 0 for baryon in range(-60, 61)),
        detail="tested integer DeltaB=-60..60",
    )

    # Existing deck and the tempting diagonal relabelling both fail.
    d_l = (0, 1, 2)
    d_r = (1, 2, 0)
    old_ol = unordered_masks(d_l, 0)
    old_or = unordered_masks(d_r, 0)
    audit.check(
        "the committed family deck leaves the Gate-745 dangerous masks",
        old_ol == ["tau-tau", "mu-e"] and old_or == ["tau-mu", "e-e"],
        detail=f"OL={old_ol}, OR={old_or}",
    )

    qhat_l = tuple((q["L"] + 2 * value) % 3 for value in d_l)
    qhat_r = tuple((q["Rc"] + 2 * value) % 3 for value in d_r)
    diagonal_ol = unordered_masks(qhat_l, 2 * q["Delta"])
    diagonal_or = unordered_masks(qhat_r, -2 * q["Delta"])
    audit.check(
        "a single diagonal relabelling only swaps the dangerous flavour masks",
        qhat_l == qhat_r == (1, 0, 2)
        and diagonal_ol == ["tau-mu", "e-e"]
        and diagonal_or == ["tau-tau", "mu-e"]
        and (4 * qhat_l[1]) % 3 == 0
        and (4 * qhat_r[1]) % 3 == 0,
        detail=f"OL={diagonal_ol}, OR={diagonal_or}, mu4=0",
    )

    # Elementary anomaly arithmetic.  Scalars do not enter chiral anomalies.
    a_su4 = 3 * (2 * 1 + 2 * (-1))
    a_su2l = 3 * 4 * 1
    a_su2r = 3 * 4 * (-1)
    a_grav = 3 * (8 * 1 + 8 * (-1))
    a_cubic = 3 * (8 * 1**3 + 8 * (-1) ** 3)
    audit.check(
        "mixed gauge, gravitational and cubic Z3_J anomaly sums pass",
        a_su4 == 0
        and a_su2l % 3 == 0
        and a_su2r % 3 == 0
        and a_grav == 0
        and a_cubic == 0,
        detail=(
            f"SU4={a_su4}, SU2L={a_su2l}, SU2R={a_su2r}, "
            f"grav={a_grav}, cubic={a_cubic}"
        ),
    )

    # Mixed cubic polynomials for Z3_deck x Z3_J in representatives 0,1,2.
    j_l = (1, 1, 1)
    j_r = (2, 2, 2)
    mixed_d2j = 8 * (
        sum(d * d * j for d, j in zip(d_l, j_l))
        + sum(d * d * j for d, j in zip(d_r, j_r))
    )
    mixed_dj2 = 8 * (
        sum(d * j * j for d, j in zip(d_l, j_l))
        + sum(d * j * j for d, j in zip(d_r, j_r))
    )
    audit.check(
        "ordinary mixed deck-J cubic sums vanish modulo three",
        mixed_d2j == mixed_dj2 == 120 and mixed_d2j % 3 == mixed_dj2 % 3 == 0,
        detail=f"d2J={mixed_d2j}, dJ2={mixed_dj2}",
    )

    # VEV-preserving diagonal transformation.
    omega = cmath.exp(2j * math.pi / 3)
    a = cmath.exp(2j * math.pi / 9)
    h = (a, a, a, omega**2)
    det_h = math.prod(h)
    delta_phase = omega * h[3]
    x_phase = omega**2 * h[3] ** 2
    h_cubed = tuple(value**3 for value in h)
    audit.check(
        "the compensating h_B lies in SU(4) and fixes the Delta and X VEVs",
        close(det_h, 1)
        and close(delta_phase, 1)
        and close(x_phase, 1)
        and all(close(value, omega) for value in h_cubed[:3])
        and close(h_cubed[3], 1),
        detail=(
            f"det={det_h.real:.3g}{det_h.imag:+.3g}i, "
            f"Delta={delta_phase.real:.3g}{delta_phase.imag:+.3g}i, "
            f"X={x_phase.real:.3g}{x_phase.imag:+.3g}i"
        ),
    )

    # X-only representation-level simplification, without a vacuum claim.
    branching_dims = 6 + 3 + 1
    y_neutral = 1 + (-2) / 2
    audit.check(
        "the X-only neutral component has the correct representation arithmetic",
        branching_dims == 10 and y_neutral == 0,
        detail=f"10 -> 6+3+1={branching_dims}, Y={y_neutral:g}",
    )

    gate_payloads = payloads(GATE)
    payload = gate_payloads[0] if len(gate_payloads) == 1 else None
    integrity = dependency_ok and protocol_ok and payload == EXPECTED_PAYLOAD
    exit_code = derive_exit(
        integrity=integrity,
        current_derivation=False,
        candidate=True,
    )
    audit.check(
        "unique payload and preregistered D/C/R/X logic select C",
        len(gate_payloads) == 1
        and payload == EXPECTED_PAYLOAD
        and payload is not None
        and payload.get("exit") == exit_code
        and exit_code == "C"
        and {
            derive_exit(integrity=False, current_derivation=False, candidate=True),
            derive_exit(integrity=True, current_derivation=True, candidate=True),
            derive_exit(integrity=True, current_derivation=False, candidate=True),
            derive_exit(integrity=True, current_derivation=False, candidate=False),
        }
        == {"X", "D", "C", "R"},
        detail=f"payload_blocks={len(gate_payloads)}, exit={exit_code}",
    )

    # Written/source checks.
    doc = GATE.read_text(encoding="utf-8") if GATE.exists() else ""
    ledger = SCALAR_LEDGER.read_text(encoding="utf-8") if SCALAR_LEDGER.exists() else ""
    monolith = MONOLITH.read_text(encoding="utf-8") if MONOLITH.exists() else ""
    gate745 = GATE745.read_text(encoding="utf-8") if GATE745.exists() else ""

    audit.source(
        "executive verdict says candidate rather than derived protection",
        "EXIT C -- STRUCTURAL BRANCH IDENTIFIED, NOT YET DERIVED" in doc
        and "new theorem target, not a reinterpretation" in doc,
    )
    audit.source(
        "the general Hermitian-norm portal no-go is written",
        "A no-go for ordinary scalar charges" in doc
        and "q(H^\\dagger H)=-q_H+q_H=0" in doc,
    )
    audit.source(
        "Gate 745 supplies both Delta and X additive portal sources",
        "\\frac94g_R^4" in gate745
        and "6g_R^4" in gate745
        and "6g_R^4" in doc,
    )
    audit.source(
        "current field ontology separates the metric order parameter and supplied scalar",
        "nonpropagating" in ledger
        and "no Higgs doublet" in ledger
        and "supplied $\\nu$-doublet" in monolith,
    )
    audit.source(
        "current Wilson sector is documented as infinitesimally rigid",
        "H^1(T^*,\\mathfrak{k}_{\\Ad\\rho_W})=0" in monolith
        and "infinitesimally rigid" in monolith,
    )
    audit.source(
        "PS adjoint obstruction and SO5/SO4 target are explicit",
        "(15,1,1)\\oplus(1,3,1)\\oplus(1,1,3)" in doc
        and "SO(5)/SO(4)" in doc
        and "4=(2,2)" in doc,
    )
    audit.source(
        "exact no-fit Higgs Ward/projector criterion is explicit",
        "{\\mathsf P}_{w^{p>0}}" in doc
        and "\\frac{\\delta^2\\Gamma_w}" in doc
        and "arbitrary values of every symmetry-allowed heavy coupling" in doc,
    )
    audit.source(
        "independent Z3_J required and forbidden operator tables are written",
        "Independent baryon triality" in doc
        and "LL\\Delta\\Delta" in doc
        and "(R^c)^4" in doc,
    )
    audit.source(
        "baryon-triality interpretation avoids a proton-lifetime claim",
        "\\Delta B=0\\pmod3" in doc
        and "no proton lifetime is asserted" in re.sub(r"\s+", " ", doc),
    )
    audit.source(
        "local anomaly arithmetic and its global caveat are explicit",
        "A_{SU(4)^2J}=3(2-2)=0" in doc
        and "Dai--Freed anomaly must still be audited" in doc,
    )
    audit.source(
        "the VEV-preserving SU4 compensator and colour-centre cube are explicit",
        "e^{2\\pi i/9}" in doc
        and "h_B^3=\\operatorname{diag}(\\omega,\\omega,\\omega,1)" in doc,
    )
    audit.source(
        "diagonal deck relabelling is explicitly rejected with counterexamples",
        "has merely exchanged one" in doc
        and "L_\\mu^4" in doc
        and "\\{\\tau\\mu,ee\\}" in doc,
    )
    audit.source(
        "X-only branch is labelled a simplification rather than a solution",
        "does **not** by itself protect the Higgs" in doc
        and "global vacuum, coloured Hessian" in doc,
    )
    audit.source(
        "primary references cover pNGB, gauge-Higgs, triality and anomalies",
        all(
            token in doc
            for token in (
                "hep-ph/0412089",
                "hep-ph/0607064",
                "hep-ph/0610026",
                "1808.02881",
            )
        ),
    )

    payload_bytes = canonical(payload) if payload is not None else b""
    payload_sha = digest(payload_bytes) if payload_bytes else "INVALID"
    common_id = f"sc746-{payload_sha[:20]}" if payload_bytes else "INVALID"
    note_sha = digest(GATE.read_bytes()) if GATE.exists() else "INVALID"
    script_sha = digest(Path(__file__).read_bytes())

    computed_failures = sum(tag.startswith("C") for tag in audit.failures)
    sourced_failures = sum(tag.startswith("S") for tag in audit.failures)
    print(
        f"TOTAL computed/static {audit.computed - computed_failures}/{audit.computed}",
        flush=True,
    )
    print(
        f"TOTAL sourced/written {audit.sourced - sourced_failures}/{audit.sourced}",
        flush=True,
    )
    print(f"RESULT EXIT {exit_code}", flush=True)
    print(f"PAYLOAD_SHA256 {payload_sha}", flush=True)
    print(f"COMMON_ID {common_id}", flush=True)
    print(f"NOTE_SHA256 {note_sha}", flush=True)
    print(f"SCRIPT_SHA256 {script_sha}", flush=True)
    print(canonical(payload).decode("ascii") if payload is not None else "INVALID", flush=True)

    if audit.failures:
        print("FAILURES " + ",".join(audit.failures), flush=True)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
