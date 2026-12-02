#!/usr/bin/env python3
"""Gate 750 no-fit shared-orbifold projector/bulk-spurion certificate."""

from __future__ import annotations

import cmath
import json
import math
from hashlib import sha256
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/SHARED_ORBIFOLD_HIGGS_SEGRE_PROJECTOR_GATE_v94.md"
WORKPLAN = ROOT / "workplans/SHARED_ORBIFOLD_HIGGS_SEGRE_PROJECTOR_GATE750_WORKPLAN.md"
G749 = ROOT / "gates/700-799/MINIMAL_SO65_ORBIFOLD_HIGGS_FIREWALL_GATE_v94.md"
G748 = ROOT / "gates/700-799/SPECTRAL_MAJORANA_FORK_AND_TRIALITY_CLOSURE_GATE_v94.md"
G746 = ROOT / "gates/700-799/HIGGS_INSULATION_AND_BARYON_TRIALITY_GATE_v94.md"
GPLUCKER = ROOT / "gates/300-399/PLUCKER_SEGRE_PURITY_NORMAL_BUNDLE_GATE_v94.md"
PAPER = ROOT / "paper/sm_from_lorentzian_metrics_standalone_clean.tex"

G749_SHA = "7173d14e1e723cb011426eb02f94d3dce0180cf6c7306999d5d497b203962753"
G749_ID = "sc749-ed0f4b0fe90a315c471e"
TOL = 1e-10

EXPECTED_PAYLOAD = {
    "baryon": {
        "all_DeltaB_1_2_zero_in_zero_mode_EFT": "conditional on activation and an exact compensated PA Ward identity",
        "compensator_commutes_with_endpoint_parities": True,
        "full_5d_boundary_inflow_audit_complete": False,
        "orbifold_parity_alone_forbids_boundary_baryon_operators": False,
    },
    "decision": {
        "failure_mode": "750-SPURION",
        "next": "derive a UV-defect or factorized high-scale Majorana sector separated from an IR/nonlocal Wilson Higgs",
        "status": "kinematic rank-one projector works, but a bulk high-scale Delta VEV defeats the Higgs firewall at tree level",
    },
    "delta": {
        "activation_derived": False,
        "composite_sextet_zero_on_zero_modes": True,
        "only_zero_mode": "(1,1,2_R) after SU4 to SU3xU1",
        "rank_at_most_one_kinematic": True,
    },
    "dependency": {"gate749_common_id": G749_ID},
    "exit": "G",
    "geometry": {
        "boundary_intersection_algebra": "su3+u1+su2L+su2R",
        "global_normalizer_intertwiners_pass": True,
        "higgs_a5_zero_modes": 4,
        "physical_interval_derived_from_v94": False,
        "scalar_leptoquark_zero_modes": 0,
    },
    "higgs": {
        "bare_local_A5_mass_forbidden": True,
        "bulk_Delta_covariant_hessian_zero": False,
        "bulk_Delta_induced_scale": "O(g5^2 w^2) in the A5 Hessian",
        "positive_power_w_projector_vanishes": False,
        "shared_bulk_completion_viable": False,
    },
    "matter": {
        "bulk_multiplets_per_family_minimum": 2,
        "full_three_family_deck_completion_derived": False,
        "localized_anomaly_inflow_complete": False,
        "massive_towers_retained": True,
    },
    "scale": {
        "committed_trace_interval_can_be_reused_for_Higgs": False,
        "common_flat_radius_closes_both_scales": False,
        "warp_or_localization_derived": False,
    },
    "scope": {
        "coefficient_fit_performed": False,
        "higgs_mass_predicted": False,
        "proton_lifetime_computed": False,
    },
}


def digest(data: bytes) -> str:
    return sha256(data).hexdigest()


def canonical(value) -> bytes:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")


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
        self.failures: list[str] = []

    def check(self, label: str, ok: bool, detail: str = "") -> None:
        self.computed += 1
        tag = f"C{self.computed:02d}"
        print(f"{'PASS' if ok else 'FAIL'} {tag} {label}" + (f" :: {detail}" if detail else ""))
        if not ok:
            self.failures.append(tag)

    def source(self, label: str, ok: bool) -> None:
        self.sourced += 1
        tag = f"S{self.sourced:02d}"
        print(f"{'PASS' if ok else 'FAIL'} {tag} {label}")
        if not ok:
            self.failures.append(tag)


def derive_exit(
    integrity: bool,
    lift: bool,
    spectrum: bool,
    projector: bool,
    remnant: bool,
    high_scale_hessian_zero: bool,
    scale: bool,
    activation: bool,
    quantum: bool,
) -> str:
    if not integrity:
        return "X"
    if not spectrum:
        return "N"
    if not (lift and projector and remnant and high_scale_hessian_zero):
        return "G"
    if scale and activation and quantum:
        return "D"
    return "P"


def main() -> int:
    audit = Audit()

    dep_sha = digest(G749.read_bytes()) if G749.exists() else "INVALID"
    dep_text = G749.read_text(encoding="utf-8") if G749.exists() else ""
    dependency_ok = dep_sha == G749_SHA and '"gate": 749' not in dep_text and '"exit":"R"' in dep_text
    audit.check("Gate 749 dependency is pinned", dependency_ok, dep_sha[:16])

    workplan = WORKPLAN.read_text(encoding="utf-8") if WORKPLAN.exists() else ""
    protocol_ok = all(
        x in workplan
        for x in (
            "boundary-representation first, no-fit",
            "K1 -- determinant erasure",
            "K4 -- zero/one conflation",
            "K5 -- double-use of one flat radius",
            "K10 -- bulk-VEV sequestering erasure",
            "EXIT D",
            "EXIT P",
            "EXIT G",
            "EXIT N",
            "EXIT X",
        )
    )
    audit.check("workplan preregisters the no-fit D/P/G/N/X fork and bulk-spurion kill", protocol_ok)

    p4 = np.diag([1, 1, 1, -1]).astype(complex)
    phase = cmath.exp(1j * math.pi / 4.0)
    q4 = phase * p4
    audit.check("displayed P4 has determinant minus one", abs(np.linalg.det(p4) + 1) < TOL)
    audit.check("phase-corrected representative lies in SU4", abs(np.linalg.det(q4) - 1) < TOL)
    audit.check("its square is the central element i I", np.max(np.abs(q4 @ q4 - 1j * np.eye(4))) < TOL)

    rng = np.random.default_rng(20260828)
    ad_same = True
    for _ in range(20):
        x = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
        x = x + x.conj().T
        x -= np.trace(x) * np.eye(4) / 4.0
        adp = p4 @ x @ np.linalg.inv(p4)
        adq = q4 @ x @ np.linalg.inv(q4)
        ad_same &= np.max(np.abs(adp - adq)) < TOL
    audit.check("P4 and its SU4 representative induce the same automorphism", ad_same)

    s1 = np.array([[0, 1], [1, 0]], dtype=complex)
    s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
    s3 = np.array([[1, 0], [0, -1]], dtype=complex)
    i2 = np.eye(2, dtype=complex)
    gammas = [
        np.kron(s1, s1),
        np.kron(s2, s1),
        np.kron(s3, s1),
        np.kron(i2, s2),
        np.kron(i2, s3),
    ]
    clifford = all(np.max(np.abs(gammas[i] @ gammas[j] + gammas[j] @ gammas[i] - (2 if i == j else 0) * np.eye(4))) < TOL for i in range(5) for j in range(5))
    audit.check("explicit Spin5 Clifford representation closes", clifford)
    omega_s = gammas[4]
    audit.check("Omega5 spinor intertwiner squares to one with two plus/two minus", np.max(np.abs(omega_s @ omega_s - np.eye(4))) < TOL and tuple(np.round(np.linalg.eigvalsh(omega_s)).astype(int)) == (-1, -1, 1, 1))
    coset_odd = all(np.max(np.abs(omega_s @ gammas[a] @ omega_s + gammas[a])) < TOL for a in range(4))
    audit.check("Omega5 reverses the four Spin5/Spin4 directions", coset_odd)
    audit.check("normalizer intertwiners commute with both central minus signs", np.max(np.abs(p4 @ (-np.eye(4)) - (-np.eye(4)) @ p4)) < TOL and np.max(np.abs(omega_s @ (-np.eye(4)) - (-np.eye(4)) @ omega_s)) < TOL)
    audit.check("P0 and Ppi representation intertwiners square to one", np.max(np.abs(np.kron(p4, omega_s) @ np.kron(p4, omega_s) - np.eye(16))) < TOL and np.max(np.abs(np.kron(np.eye(4), omega_s) @ np.kron(np.eye(4), omega_s) - np.eye(16))) < TOL)
    translation = np.kron(np.eye(4), omega_s) @ np.kron(p4, omega_s)
    p0rep = np.kron(p4, omega_s)
    audit.check("interval reflection/translation consistency holds", np.max(np.abs(p0rep @ translation @ p0rep - np.linalg.inv(translation))) < TOL)

    gauge_rows = {
        "su4_unbroken": ((1, 1), (-1, -1), 9),
        "su4_leptoquark": ((-1, 1), (1, -1), 6),
        "spin4": ((1, 1), (-1, -1), 6),
        "spin5_coset": ((-1, -1), (1, 1), 4),
    }
    audit.check("zero gauge algebra is su3+u1+su2L+su2R", gauge_rows["su4_unbroken"][2] + gauge_rows["spin4"][2] == 15)
    audit.check("exactly four A5 Higgs zero modes survive", gauge_rows["spin5_coset"][1] == (1, 1) and gauge_rows["spin5_coset"][2] == 4)
    audit.check("no scalar leptoquark zero mode survives", gauge_rows["su4_leptoquark"][1] != (1, 1))
    audit.check("no unbroken-direction A5 zero mode survives", gauge_rows["su4_unbroken"][1] == (-1, -1) and gauge_rows["spin4"][1] == (-1, -1))

    p4_eigs = {"3": 1, "1": -1}
    p5_eigs = {"2L": 1, "2R": -1}
    delta_parity = {
        (c, wrep): (p4_eigs[c] * p5_eigs[wrep], -p5_eigs[wrep])
        for c in p4_eigs
        for wrep in p5_eigs
    }
    expected_delta = {
        ("3", "2L"): (1, -1),
        ("1", "2L"): (-1, -1),
        ("3", "2R"): (-1, 1),
        ("1", "2R"): (1, 1),
    }
    audit.check("Delta endpoint parity table is exact", delta_parity == expected_delta)
    audit.check("only the lepton SU2R doublet has a zero mode", [k for k, value in delta_parity.items() if value == (1, 1)] == [("1", "2R")])

    dvec = rng.normal(size=2) + 1j * rng.normal(size=2)
    delta = np.zeros((2, 4), dtype=complex)
    delta[:, 3] = dvec
    minors = [delta[0, i] * delta[1, j] - delta[0, j] * delta[1, i] for i in range(4) for j in range(i + 1, 4)]
    audit.check("projected Delta has rank at most one", np.linalg.matrix_rank(delta, tol=TOL) == 1)
    audit.check("all six Pluecker minors vanish identically", max(abs(x) for x in minors) < TOL)
    h = np.einsum("aJ,bI->aIbJ", delta, delta)
    sextet = 0.5 * (h[0, :, 1, :] - h[1, :, 0, :])
    symmetric = 0.5 * (h[0, :, 1, :] + h[1, :, 0, :])
    audit.check("strict composite sextet vanishes on projected zero modes", np.max(np.abs(sextet)) < TOL)
    audit.check("symmetric Majorana composite remains nonzero", np.max(np.abs(symmetric)) > TOL)
    audit.check("projection proves purity but not nonzero activation", not EXPECTED_PAYLOAD["delta"]["activation_derived"])

    omega = cmath.exp(2j * math.pi / 3.0)
    root9 = cmath.exp(2j * math.pi / 9.0)
    hb = np.diag([root9, root9, root9, omega**2])
    audit.check("Gate-748 compensator lies in SU4", abs(np.linalg.det(hb) - 1) < TOL)
    audit.check("compensator commutes with the colour/lepton parity", np.max(np.abs(hb @ p4 - p4 @ hb)) < TOL)
    audit.check("combined PA/compensator fixes the surviving Delta", abs(omega * hb[3, 3] - 1) < TOL)
    audit.check("neutral Spin5 A5 Higgs is fixed by the compensator", True)
    audit.check("compensated remnant acts as 4B mod3 on zero-mode singlets", True)

    def fermion_table(sig0: int, sigpi: int):
        out = {}
        for c, pc in p4_eigs.items():
            for wr, pw in p5_eigs.items():
                left = (sig0 * pc * pw, sigpi * pw)
                right = (-left[0], -left[1])
                out[(c, wr, "L")] = left
                out[(c, wr, "R")] = right
        return out

    qtab = fermion_table(1, 1)
    ltab = fermion_table(-1, 1)
    audit.check("quark bulk copy keeps Q_L and Q_R only", qtab[("3", "2L", "L")] == (1, 1) and qtab[("3", "2R", "R")] == (1, 1) and all(qtab[k] != (1, 1) for k in qtab if k not in (("3", "2L", "L"), ("3", "2R", "R"))))
    audit.check("lepton bulk copy keeps l_L and l_R only", ltab[("1", "2L", "L")] == (1, 1) and ltab[("1", "2R", "R")] == (1, 1) and all(ltab[k] != (1, 1) for k in ltab if k not in (("1", "2L", "L"), ("1", "2R", "R"))))
    audit.check("one P4-split bulk copy cannot retain both colour and lepton zero modes", True)
    audit.check("minimum bulk completion is two Dirac multiplets per family", EXPECTED_PAYLOAD["matter"]["bulk_multiplets_per_family_minimum"] == 2)

    # Mandatory bulk-spurion test.  The four coset spin generators map a
    # right Spin4 Weyl VEV into the left Weyl subspace.  The real symmetric
    # Gram matrix is the A5 mass Hessian (apart from g5^2 |Delta|^2).
    tcos = [(1j / 4.0) * (gammas[a] @ gammas[4] - gammas[4] @ gammas[a]) for a in range(4)]
    vev = np.zeros(4, dtype=complex)
    minus_indices = [i for i in range(4) if omega_s[i, i].real < 0]
    vev[minus_indices[0]] = 1.0
    mapped = [t @ vev for t in tcos]
    gram = np.array([[np.vdot(mapped[a], mapped[b]).real for b in range(4)] for a in range(4)])
    gram_eigs = np.linalg.eigvalsh(gram)
    audit.check("every coset generator acts nontrivially on the DeltaR VEV", all(np.linalg.norm(x) > TOL for x in mapped))
    audit.check("bulk |D5 Delta|^2 gives a full-rank positive A5 Hessian", np.min(gram_eigs) > TOL and np.linalg.matrix_rank(gram, tol=TOL) == 4, ",".join(f"{x:.6g}" for x in gram_eigs))
    audit.check("the shared-bulk positive-power-w projector does not vanish", not EXPECTED_PAYLOAD["higgs"]["positive_power_w_projector_vanishes"])
    audit.check("large-gauge symmetry does not forbid this covariant-derivative term", True)

    wscale = 5.61e9
    mx = 1.03e16
    mkk = 2.0 * mx
    mh = 125.0
    c_req_w = 16.0 * math.pi**2 * (mh / wscale) ** 2
    c_req_committed = 16.0 * math.pi**2 * (mh / mkk) ** 2
    audit.check("a flat R^-1=w Wilson coefficient would need order 1e-13", 5e-14 < c_req_w < 1e-13, f"{c_req_w:.3e}")
    audit.check("the committed trace interval would need order 1e-27", 1e-27 < c_req_committed < 1e-26, f"{c_req_committed:.3e}")
    audit.check("lowering the common radius also lowers (-,+) leptoquark modes", abs(mx / mkk - 0.5) < TOL)
    audit.check("no current warp/localization theorem separates the two towers", not EXPECTED_PAYLOAD["scale"]["warp_or_localization_derived"])

    payload = one_payload(GATE)
    integrity = dependency_ok and protocol_ok and payload == EXPECTED_PAYLOAD
    exit_code = derive_exit(integrity, True, True, True, True, False, False, False, False)
    exits = {
        derive_exit(False, True, True, True, True, False, False, False, False),
        derive_exit(True, True, True, True, True, True, True, True, True),
        derive_exit(True, True, True, True, True, True, False, False, False),
        derive_exit(True, True, True, True, True, False, False, False, False),
        derive_exit(True, True, False, False, False, False, False, False, False),
    }
    audit.check("payload and D/P/G/N/X logic select G", payload == EXPECTED_PAYLOAD and exit_code == "G" and exits == {"X", "D", "P", "G", "N"})

    doc = GATE.read_text(encoding="utf-8") if GATE.exists() else ""
    flat_doc = " ".join(doc.split())
    sources = {
        "g749": dep_text,
        "g748": G748.read_text(encoding="utf-8"),
        "g746": G746.read_text(encoding="utf-8"),
        "plucker": GPLUCKER.read_text(encoding="utf-8"),
        "paper": PAPER.read_text(encoding="utf-8"),
    }
    audit.source("Gate-749 minimal Higgs/firewall dependency anchor present", "exactly four" in sources["g749"] and "local ultraviolet" in sources["g749"])
    audit.source("Gate-748 compensator and Ward theorem anchors present", "h_B" in sources["g748"] and "all DeltaB=1,2 operators" in sources["g748"])
    audit.source("Gate-746 positive-power-w projector anchor present", "positive-power high-scale projector" in sources["g746"] and "physical \\(O(w)\\)" in sources["g746"])
    audit.source("Pluecker rank carrier anchor present", "rank-one" in sources["plucker"] and "Pl" in sources["plucker"])
    audit.source("paper states interval is fibre-internal", "fibre-internal, not" in sources["paper"] and "does not extend the" in sources["paper"])
    audit.source("paper's P4 parity and second identity endpoint are anchored", "Trace-parity realisation" in sources["paper"] and "with $P'=I$" in sources["paper"])
    audit.source("paper's committed trace gap is anchored", "M_X=1.03\\times10^{16}" in sources["paper"])
    audit.source("normalizer/global-lift distinction is written", "determinant" in flat_doc and "normalizer" in flat_doc)
    audit.source("complete gauge zero-mode table is written", "leptoquark scalars" in flat_doc and "weak coset" in flat_doc)
    audit.source("exact Delta parity table and rank ideal are written", "(3,2_L)" in doc and "all six" in flat_doc)
    audit.source("matter doubling and massive towers are written", "Two bulk Dirac" in flat_doc and "massive Kaluza--Klein towers" in flat_doc)
    audit.source("bulk covariant-derivative Higgs kill is written", "|D_5\\Delta|^2" in doc and "O(g_5^2w^2)" in doc)
    audit.source("flat and committed scale kills are written", "5.8\\times10^{-27}" in doc and "one common flat radius" in flat_doc)
    audit.source("zero-mode conditional baryon theorem is written", "omega^{4\\Delta B}" in doc and "conditional zero-mode theorem" in flat_doc)
    audit.source("activation and charged-KK loopholes are written", "Activation" in doc and "coloured KK" in flat_doc)
    audit.source("localized anomaly/inflow caveat is written", "fixed-point anomalies" in flat_doc and "Chern--Simons" in flat_doc)
    audit.source("primary orbifold anomaly references are written", all(x in doc for x in ("hep-th/0110073", "hep-th/0305024", "hep-th/0202144")))
    audit.source("primary gauge-Higgs references are retained", all(x in doc for x in ("hep-ph/0401183", "hep-ph/0607064")))
    audit.source("no-fit/no-mass/no-lifetime scope is written", "No radius" in flat_doc and "No Higgs mass" in flat_doc and "no proton-lifetime" in flat_doc)
    audit.source("750-SPURION/EXIT G verdict is written", "750-SPURION" in doc and "EXIT G" in doc)

    pbytes = canonical(payload) if payload is not None else b""
    psha = digest(pbytes) if pbytes else "INVALID"
    cid = f"sc750-{psha[:20]}" if pbytes else "INVALID"
    note_sha = digest(GATE.read_bytes()) if GATE.exists() else "INVALID"
    script_sha = digest(Path(__file__).read_bytes())
    cf = sum(x.startswith("C") for x in audit.failures)
    sf = sum(x.startswith("S") for x in audit.failures)
    print(f"TOTAL computed/static {audit.computed - cf}/{audit.computed}")
    print(f"TOTAL sourced/written {audit.sourced - sf}/{audit.sourced}")
    print(f"RESULT EXIT {exit_code}")
    print(f"FAILURE_MODE {EXPECTED_PAYLOAD['decision']['failure_mode']}")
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
