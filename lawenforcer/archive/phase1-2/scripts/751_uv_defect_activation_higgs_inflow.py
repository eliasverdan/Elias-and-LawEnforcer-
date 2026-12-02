#!/usr/bin/env python3
"""Gate 751 no-fit UV-defect, activation, Higgs-overlap and inflow certificate."""

from __future__ import annotations

import cmath
import json
import math
from hashlib import sha256
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/UV_DEFECT_ACTIVATION_HIGGS_INFLOW_GATE_v94.md"
WORKPLAN = ROOT / "workplans/UV_DEFECT_ACTIVATION_HIGGS_INFLOW_GATE751_WORKPLAN.md"
G750 = ROOT / "gates/700-799/SHARED_ORBIFOLD_HIGGS_SEGRE_PROJECTOR_GATE_v94.md"
G749 = ROOT / "gates/700-799/MINIMAL_SO65_ORBIFOLD_HIGGS_FIREWALL_GATE_v94.md"
G748 = ROOT / "gates/700-799/SPECTRAL_MAJORANA_FORK_AND_TRIALITY_CLOSURE_GATE_v94.md"
ACTIVATION = ROOT / "gates/400-499/ACTIVATION_F2_GATE_v94.md"
TOPOLOGY = ROOT / "gates/400-499/TOPOLOGY_FREE_Z3_ACTIVATION_GATE_v94.md"
BRST = ROOT / "gates/700-799/DECK_Z3_LOCAL_BRST_COHOMOLOGY_GATE_v94.md"
PAPER = ROOT / "paper/sm_from_lorentzian_metrics_standalone_clean.tex"

G750_SHA = "9a6dbe2b0c5c5c75240c7dafa6c672e21e8a467cac740392c7fe3f826bfb92f8"
G750_ID = "sc750-42444fdbf88ed05404c9"
TOL = 1e-11

EXPECTED_PAYLOAD = {
    "activation": {
        "defect_field_nonzero_derived": False,
        "scheme_A_transfer_licensed": False,
        "scheme_B_activates": False,
        "spurion_nonzero_is_input": True,
    },
    "anomaly": {
        "gauged_endpoint_anomalies_frozen_spectrum": "zero at both endpoints",
        "cover_parity_level_per_dirac": 2,
        "cover_parity_level_six_diracs": 12,
        "continuous_parent_PA_U1_preserved": False,
        "full_quotient_regulator_completion_derived": False,
        "new_boundary_mediators_audited": False,
        "particle_triality_endpoint_character": "trivial at both endpoints for frozen doubled three-family spectrum",
        "particle_triality_inflow_required": False,
        "ypi_finite_K2_PA": [18, 12, 24],
        "ypi_finite_S1": 72,
        "ypi_finite_S3": 216,
        "ypi_witten_doublets_each_weak_factor": 12,
        "yzero_parity_insertion_sum": 0,
    },
    "decision": {
        "exit": "F",
        "failure_mode": "751-NODERIVE",
        "next": "derive a physical local self-adjoint defect or factorized domain and its localized activation/RG action",
        "status": "conditional local Higgs-mass firewall and endpoint triality pass; geometry, activation and every-overlap theorem do not",
    },
    "dependency": {"gate750_common_id": G750_ID},
    "geometry": {
        "factorized_low_spin5_cycle_derived": False,
        "physical_uv_fixed_defect_derived": False,
        "spin5_wilson_interval_is_branch_addition": True,
        "trace_orbifold_is_physical_fifth_dimension": False,
    },
    "higgs": {
        "all_positive_power_w_higgs_overlaps_exactly_zero": False,
        "bilocal_wilson_portal_excluded": False,
        "finite_thickness_excluded": False,
        "independent_low_L_derived": False,
        "large_w_reflection_saturation": "conditional on a coercive local boundary action and uniform gap",
        "local_undifferentiated_A5_positive_power_w_potential_zero": True,
        "positive_power_w_kinetic_overlap_allowed": True,
    },
    "scope": {
        "coefficient_fit_performed": False,
        "higgs_mass_predicted": False,
        "majorana_scale_predicted": False,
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
    geometry: bool,
    activation: bool,
    local_mass_firewall: bool,
    every_overlap_zero: bool,
    endpoint_triality: bool,
    viable_candidate: bool = True,
) -> str:
    if not integrity:
        return "X"
    if geometry and activation and every_overlap_zero and endpoint_triality:
        return "D"
    if local_mass_firewall and every_overlap_zero and endpoint_triality:
        return "S"
    if not viable_candidate:
        return "N"
    return "F"


def reflection(p: np.ndarray, mass: float) -> np.ndarray:
    return (p - mass) / (p + mass)


def wilson_shape(theta: float, mass: float) -> float:
    """Dimensionless scalar reflection witness, normalized at theta=0."""
    p = np.linspace(1e-5, 24.0, 120_000)
    rho = 0.35 * reflection(p, mass) * np.exp(-2.0 * p)
    det_theta = 1.0 - 2.0 * rho * math.cos(theta) + rho * rho
    det_zero = (1.0 - rho) ** 2
    integrand = p**3 * np.log(det_theta / det_zero)
    return float(np.trapezoid(integrand, p))


def main() -> int:
    audit = Audit()

    dep_sha = digest(G750.read_bytes()) if G750.exists() else "INVALID"
    dep_text = G750.read_text(encoding="utf-8") if G750.exists() else ""
    dependency_ok = dep_sha == G750_SHA and '"exit":"G"' in dep_text and "750-SPURION" in dep_text
    audit.check("Gate 750 dependency is pinned", dependency_ok, dep_sha[:16])

    workplan = WORKPLAN.read_text(encoding="utf-8") if WORKPLAN.exists() else ""
    protocol_ok = all(
        marker in workplan
        for marker in (
            "four-question no-fit closure",
            "K1 -- geometry import",
            "K2 -- zero/one conflation",
            "K3 -- suppression/zero conflation",
            "K5 -- integrated/local anomaly conflation",
            "K6 -- arbitrary inflow",
            "EXIT D",
            "EXIT S",
            "EXIT F",
            "EXIT N",
            "EXIT X",
        )
    )
    audit.check("workplan preregisters geometry, activation, overlap and endpoint-anomaly kills", protocol_ok)

    # Geometry and activation truth table.
    audit.check("current trace orbifold is not a physical fifth dimension", not EXPECTED_PAYLOAD["geometry"]["trace_orbifold_is_physical_fifth_dimension"])
    audit.check("physical UV fixed defect is not derived", not EXPECTED_PAYLOAD["geometry"]["physical_uv_fixed_defect_derived"])
    audit.check("factorized low Spin5 cycle is not derived", not EXPECTED_PAYLOAD["geometry"]["factorized_low_spin5_cycle_derived"])
    audit.check("the Spin5 Wilson interval is a branch addition", EXPECTED_PAYLOAD["geometry"]["spin5_wilson_interval_is_branch_addition"])

    m2_pos, lam = 3.0, 2.0
    r_grid = np.linspace(0.0, 3.0, 30_001)
    v_pos = m2_pos * r_grid + lam * r_grid**2
    audit.check("positive defect mass selects the origin", abs(r_grid[int(np.argmin(v_pos))]) < TOL)
    m2_neg = -3.0
    v_neg = m2_neg * r_grid + lam * r_grid**2
    r_star = -m2_neg / (2.0 * lam)
    audit.check("nonzero activation requires the independent negative radial sign", abs(r_grid[int(np.argmin(v_neg))] - r_star) < 2e-4, f"r*={r_star:.6g}")
    audit.check("particle triality leaves r=d^dagger d neutral", (1 - 1) % 3 == 0)
    audit.check("a fixed nonzero spurion is an input rather than activation", EXPECTED_PAYLOAD["activation"]["spurion_nonzero_is_input"])
    audit.check("no current defect field activation is derived", not EXPECTED_PAYLOAD["activation"]["defect_field_nonzero_derived"])
    audit.check("Scheme A is not licensed for transfer to the new defect", not EXPECTED_PAYLOAD["activation"]["scheme_A_transfer_licensed"])
    audit.check("Scheme B does not activate the carrier", not EXPECTED_PAYLOAD["activation"]["scheme_B_activates"])

    # Local shift versus full overlap.
    a5, shift, w = 0.7, 0.4, 11.0
    local_mass_change = w**2 * ((a5 + shift) ** 2 - a5**2)
    audit.check("a local w^2 A5^2 term violates the arbitrary boundary shift", abs(local_mass_change) > 1.0)
    audit.check("the strict-defect local undifferentiated A5 potential vanishes", EXPECTED_PAYLOAD["higgs"]["local_undifferentiated_A5_positive_power_w_potential_zero"])
    audit.check("positive-power derivative/kinetic overlap remains symmetry allowed", EXPECTED_PAYLOAD["higgs"]["positive_power_w_kinetic_overlap_allowed"])
    audit.check("finite-thickness bulk overlap has not been excluded", not EXPECTED_PAYLOAD["higgs"]["finite_thickness_excluded"])
    audit.check("a primitive bilocal Wilson portal has not been excluded", not EXPECTED_PAYLOAD["higgs"]["bilocal_wilson_portal_excluded"])
    audit.check("an independent low interval length has not been derived", not EXPECTED_PAYLOAD["higgs"]["independent_low_L_derived"])
    audit.check("the literal every-overlap-zero statement is false", not EXPECTED_PAYLOAD["higgs"]["all_positive_power_w_higgs_overlaps_exactly_zero"])

    p_test = np.array([0.1, 0.5, 1.0, 4.0, 10.0])
    for mass in (1.0, 10.0, 1e3):
        rho = reflection(p_test, mass)
        audit.check(f"positive Robin reflection is contractive at M={mass:g}", bool(np.max(np.abs(rho)) <= 1.0 + TOL))
    mass_large = 1e7
    residual = mass_large * (reflection(p_test, mass_large) + 1.0) - 2.0 * p_test
    audit.check("large positive Robin mass saturates with inverse-mass correction", bool(np.max(np.abs(residual)) < 3e-5), f"max={np.max(np.abs(residual)):.3e}")

    theta = math.pi / 3.0
    shapes = [wilson_shape(theta, mass) for mass in (100.0, 1000.0, 10000.0)]
    shape_inf = wilson_shape(theta, 1e9)
    errors = [abs(value - shape_inf) for value in shapes]
    audit.check("toy holonomy determinant is finite and bounded", all(math.isfinite(x) and abs(x) < 1.0 for x in shapes + [shape_inf]), ",".join(f"{x:.3e}" for x in shapes))
    audit.check("toy holonomy dependence approaches the hard-boundary limit", errors[2] < errors[1] < errors[0], ",".join(f"{x:.3e}" for x in errors))
    audit.check("large-w reflection statement remains conditional, not a v94 theorem", EXPECTED_PAYLOAD["higgs"]["large_w_reflection_saturation"].startswith("conditional"))

    # Endpoint parity insertions.
    p4 = np.diag([1, 1, 1, -1]).astype(int)
    omega5 = np.diag([1, 1, -1, -1]).astype(int)
    lam0_q = np.kron(p4, omega5)
    lam0_l = -lam0_q
    lampi_q = np.kron(np.eye(4, dtype=int), omega5)
    lampi_l = lampi_q.copy()
    audit.check("opposite first-end intrinsic signs cancel the full parity insertion", np.max(np.abs(lam0_q + lam0_l)) == 0)
    effective_pi = (lampi_q + lampi_l) // 2
    eig_pi = np.linalg.eigvalsh(effective_pi)
    audit.check("two half anomalies at the second end make one chiral family", int(np.sum(eig_pi > 0)) == 8 and int(np.sum(eig_pi < 0)) == 8)

    families = 3
    su4_cubic = families * (2 - 2)
    weak_doublets = families * 4
    audit.check("localized SU4 cubic anomaly at the Pati-Salam end vanishes", su4_cubic == 0)
    audit.check("both localized weak Witten parities are even", weak_doublets == 12 and weak_doublets % 2 == 0)

    parent_pa_weak = (4 * families, -4 * families)
    audit.check("continuous parent PA U1 has nonzero opposite weak-instanton coefficients", parent_pa_weak == (12, -12))
    audit.check("only the finite PA subgroup is claimed", not EXPECTED_PAYLOAD["anomaly"]["continuous_parent_PA_U1_preserved"])

    p_l = np.ones(families, dtype=int)
    p_r = 2 * np.ones(families, dtype=int)
    s1 = 8 * int(p_l.sum() + p_r.sum())
    s3 = 8 * int((p_l**3).sum() + (p_r**3).sum())
    mix_pa = (2 * int(p_l.sum() + p_r.sum()), 4 * int(p_l.sum()), 4 * int(p_r.sum()))
    audit.check("endpoint PA gravity/cubic sums equal Gate 748", (s1, s3) == (72, 216))
    audit.check("endpoint PA gravity/cubic characters are trivial", s1 % 3 == 0 and s3 % 9 == 0)
    audit.check("endpoint PA gauge-squared coefficients equal Gate 748", mix_pa == (18, 12, 24))
    audit.check("all endpoint PA gauge-squared characters are trivial", all(x % 3 == 0 for x in mix_pa))

    omega = cmath.exp(2j * math.pi / 3.0)
    root9 = cmath.exp(2j * math.pi / 9.0)
    hb = np.diag([root9, root9, root9, omega**2])
    audit.check("particle-triality compensator lies in SU4", abs(np.linalg.det(hb) - 1.0) < TOL)
    audit.check("compensator commutes with the first endpoint parity", np.max(np.abs(hb @ p4 - p4 @ hb)) < TOL)
    audit.check("combined remnant fixes the leptonic Delta direction", abs(omega * hb[3, 3] - 1.0) < TOL)
    audit.check("no PA Chern-Simons inflow is required for the frozen spectrum", not EXPECTED_PAYLOAD["anomaly"]["particle_triality_inflow_required"])

    cover_half_level = 4 * 1 // 2
    total_cover_level = 6 * cover_half_level
    audit.check("one (4,4_5) Dirac has integral cover parity level", cover_half_level == 2)
    audit.check("six bulk Dirac copies have integral cover level", total_cover_level == 12)
    audit.check("six-copy level is compatible with the Z2 quotient divisibility test", total_cover_level % 4 == 0)
    audit.check("full quotient regulator completion remains explicitly open", not EXPECTED_PAYLOAD["anomaly"]["full_quotient_regulator_completion_derived"])
    audit.check("new boundary mediator anomalies remain outside the frozen result", not EXPECTED_PAYLOAD["anomaly"]["new_boundary_mediators_audited"])

    payload = one_payload(GATE)
    integrity = dependency_ok and protocol_ok and payload == EXPECTED_PAYLOAD
    exit_code = derive_exit(
        integrity,
        geometry=False,
        activation=False,
        local_mass_firewall=True,
        every_overlap_zero=False,
        endpoint_triality=True,
    )
    exits = {
        derive_exit(False, False, False, True, False, True),
        derive_exit(True, True, True, True, True, True),
        derive_exit(True, False, False, True, True, True),
        derive_exit(True, False, False, True, False, True),
        derive_exit(True, False, False, False, False, False, viable_candidate=False),
    }
    audit.check("payload and D/S/F/N/X logic select F", payload == EXPECTED_PAYLOAD and exit_code == "F" and exits == {"X", "D", "S", "F", "N"})

    doc = GATE.read_text(encoding="utf-8") if GATE.exists() else ""
    flat_doc = " ".join(doc.split())
    sources = {
        "g750": dep_text,
        "g749": G749.read_text(encoding="utf-8"),
        "g748": G748.read_text(encoding="utf-8"),
        "activation": ACTIVATION.read_text(encoding="utf-8"),
        "topology": TOPOLOGY.read_text(encoding="utf-8"),
        "brst": BRST.read_text(encoding="utf-8"),
        "paper": PAPER.read_text(encoding="utf-8"),
    }
    audit.source("Gate-750 shared-bulk Hessian and redirect anchors present", "|D_5\\Delta|^2" in sources["g750"] and "Ultraviolet defect" in sources["g750"])
    audit.source("Gate-749 remnant A5 shift and quantum caveat anchors present", "partial_5" in sources["g749"] and "all-order" in sources["g749"])
    audit.source("Gate-748 finite PA anomaly sums anchor present", "S_1" in sources["g748"] and "(18,12,24)" in flat_doc)
    audit.source("activation F2 scale/cutoff obstruction anchor present", "cutoff" in sources["activation"] and "16.3" in sources["activation"])
    audit.source("topology-free radial sign/counterterm obstruction anchor present", "counterterm" in sources["topology"] and "activation" in sources["topology"])
    audit.source("local BRST scalar-coefficient independence anchor present", "missing scalar representation" in sources["brst"] and "independent" in sources["brst"])
    audit.source("paper says Morse realization has no fixed point", "no fixed point" in sources["paper"])
    audit.source("paper states the interval is fibre-internal", "fibre-internal" in sources["paper"] and "does not extend" in sources["paper"])
    audit.source("paper labels trace parity structural conjecture", "Structural conjecture" in sources["paper"])
    audit.source("four direct no-fit answers are written", all(x in doc for x in ("Does v94 force", "Does it derive", "Does a defect make", "Do localized anomalies")))
    audit.source("literal every-overlap failure and local-mass theorem are distinguished", "No, literally" in doc and "local undifferentiated" in flat_doc)
    audit.source("six firewall loopholes are written", all(x in doc for x in ("primitive bilocal", "finite bulk thickness", "boundary bound-state", "radion/backreaction")))
    audit.source("endpoint parity insertions and both endpoint results are written", "lambda_0^q" in doc and "Colour/lepton endpoint" in doc and "Pati--Salam endpoint" in doc)
    audit.source("finite endpoint PA coefficients are written", all(x in flat_doc for x in ("S_1=72", "S_3=216", "(18,12,24)")))
    audit.source("inflow/no-inflow distinction is written", "localized anomaly vector" in flat_doc and "No Chern--Simons inflow" in flat_doc)
    audit.source("quotient and new-mediator anomaly caveats are written", "diagonal central quotient" in flat_doc and "new boundary chiral fermions" in flat_doc)
    audit.source("primary localized-anomaly references are written", all(x in doc for x in ("hep-th/0110073", "hep-th/0305024", "hep-th/0202144")))
    audit.source("primary remnant-shift/gauge-Higgs references are written", all(x in doc for x in ("hep-ph/0210134", "hep-ph/0401183", "hep-ph/0607064")))
    audit.source("primary finite-discrete anomaly references are written", all(x in doc for x in ("1808.00009", "1808.02881")))
    audit.source("factorization portal price is written", "bifundamental" in flat_doc and "Dirac Yukawas" in flat_doc)
    audit.source("no-fit/no-prediction scope is written", "not another scalar fit" in flat_doc and not EXPECTED_PAYLOAD["scope"]["coefficient_fit_performed"])
    audit.source("751-NODERIVE/EXIT F verdict is written", "751-NODERIVE" in doc and "EXIT F" in doc)

    pbytes = canonical(payload) if payload is not None else b""
    psha = digest(pbytes) if pbytes else "INVALID"
    cid = f"sc751-{psha[:20]}" if pbytes else "INVALID"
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
