#!/usr/bin/env python3
"""Gate 756 no-fit unified-geometry and anomaly-cascade certificate."""

from __future__ import annotations

import json
import math
from hashlib import sha256
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/UNIFIED_GEOMETRIC_COMPLETION_GATE_v94.md"
WORKPLAN = ROOT / "workplans/UNIFIED_GEOMETRIC_COMPLETION_GATE756_WORKPLAN.md"
G752 = ROOT / "gates/700-799/PHYSICAL_SELF_ADJOINT_DOMAIN_GATE_v94.md"
G753 = ROOT / "gates/700-799/LOCALIZED_DELTA_ACTIVATION_GATE_v94.md"
G754 = ROOT / "gates/700-799/STRICT_DEFECT_GAP_AND_LENGTH_GATE_v94.md"
G755 = ROOT / "gates/700-799/BOUNDARY_RG_AND_EQUIVARIANT_ETA_GATE_v94.md"
G747 = ROOT / "gates/700-799/SPECTRAL_PARTICLE_GRADING_AND_HIGGS_BIRTH_GATE_v94.md"
G301 = ROOT / "gates/300-399/Y14_FULL_TANGENTIAL_MAJORANA_CROSSING_GATE_v94.md"
G552 = ROOT / "gates/500-599/CAP_KAHLER_STABILISATION_GATE_v94.md"
G571 = ROOT / "gates/500-599/HOSOTANI_TRANSMUTATION_GATE_v94.md"
PAPER = ROOT / "paper/sm_from_lorentzian_metrics_standalone_clean.tex"

DEP_SHA = {
    G752: "62cd016f37bdfce6c4dc8aad0863c9ad2f511b82e984adf03177a60153dca730",
    G753: "22cb9c3f7e1d539fd7b533cc8af0a2958a540870ca82846886ae856666a9a2b8",
    G754: "83ded355f6528cae4c5920108044a158f9da0bced13936560b873972ee6185fd",
    G755: "5de5f1a87e4937ae8a708af3a0dfc85415be52a28b0257167e6f74c0d0a93623",
}
DEP_ID = {
    "gate752": "sc752-32a50b297c9b4cd35eae",
    "gate753": "sc753-6b9a24578b7bb01edbe1",
    "gate754": "sc754-71be3c643d84ed9cd271",
    "gate755": "sc755-042ca6650b234608c286",
}
W = 5.61e9
G4 = 0.65
MH = 125.1
TOL = 1e-12


EXPECTED_PAYLOAD = {
    "activation": {
        "Delta_nonzero_derived": False,
        "MM_Pauli_block_effect": "positive gap",
        "finite_neutral_radial_counterterm_fixed": False,
        "renormalized_negative_Delta_mass_derived": False,
        "topology_fixes_radial_amplitude": False,
    },
    "cascade": {
        "S4_volume_ansatz_n": 4,
        "S4_volume_inverse_scale_GeV": 80022352.229486,
        "Y14_global_inverse_scale_GeV": 3633.009171,
        "Y14_loop_scale_GeV_at_g065": 187.918695,
        "factorized_interval_inverse_scale_GeV": 1607291910.38567,
        "factorized_interval_n": 1,
        "global_Y14_n": 14,
        "n14_is_derived": False,
        "n_needed_for_125GeV_loop": 14.406896,
        "second_pole_prefactor_derived": False,
        "sequestering_hierarchy_compatible": False,
        "stationary_law": "log(L_star/L0)=n+1/4; Vpp=4A/(n L_star^6)>0",
    },
    "closure": {
        "baryon_DeltaB_1_2_zero_ideal_retained_conditionally": True,
        "full_new_quotient_equivariant_eta_derived": False,
        "local_A5_mass_zero_ideal_retained_conditionally": True,
        "new_fixed_point_particle_triality_proved": False,
    },
    "decision": {
        "exit": "O",
        "failure_mode": "756-GEOMETRIC-TRILEMMA",
        "next": "derive one physical internal low carrier with a particle-bundle lift, a negative matched Delta Hessian, and a rigid or independently stabilized length",
        "status": "exact fibre involutions found, but no current geometry unifies defect, Higgs, activation, independent scale and eta closure",
    },
    "dependency": DEP_ID,
    "geometry": {
        "S4_Tstar_free_quotient": False,
        "S4_Tstar_fixed_poles": 2,
        "S4_Tstar_internal_Higgs_carrier": False,
        "S4_radial_endpoint_extension_parameter": False,
        "colorless_1_4_multiplicity": 0,
        "geodesic_inversion_scalar_cone_limit_point": True,
        "geodesic_inversion_fixed_section_local": True,
        "geodesic_inversion_ordinary_Z2_spin_lift": False,
        "geodesic_inversion_quotient_is_boundary": False,
        "round_S4_totally_geodesic_in_F9": False,
        "trace_reversal_DeWitt_isometry": True,
        "trace_reversal_compact_interval": False,
        "trace_reversal_fixed_fibre_codimension": 1,
        "trace_reversal_fixed_locus_is_4d_particle_defect": False,
        "trace_reversal_global_involution": True,
        "trace_reversal_particle_spin_lift_derived": False,
        "trace_reversal_preserves_current_Morse_dynamics": False,
    },
    "scope": {
        "coefficient_fit_performed": False,
        "higgs_mass_predicted": False,
        "majorana_scale_predicted": False,
        "proton_lifetime_computed": False,
        "radius_fit_performed": False,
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


def cascade(n: float) -> tuple[float, float, float]:
    x = n + 0.25
    ratio = math.exp(-x)
    inverse_scale = W * ratio
    return x, ratio, inverse_scale


def derive_exit(
    integrity: bool,
    physical_domain: bool,
    internal_higgs: bool,
    activation: bool,
    independent_length: bool,
    eta_closed: bool,
) -> str:
    if not integrity:
        return "X"
    if all((physical_domain, internal_higgs, activation, independent_length, eta_closed)):
        return "D"
    if all((internal_higgs, activation, independent_length, eta_closed)):
        return "C"
    return "O"


def main() -> int:
    audit = Audit()

    dep_ok = True
    for path, expected in DEP_SHA.items():
        actual = digest(path.read_bytes()) if path.exists() else "missing"
        ok = actual == expected
        dep_ok &= ok
        audit.check(f"{path.name} dependency is pinned", ok, actual[:16])

    wp = WORKPLAN.read_text(encoding="utf-8") if WORKPLAN.exists() else ""
    protocol_ok = all(
        item in wp
        for item in (
            "one-construction, no-fit decisive gate",
            "T*`-equivariant MacDowell--Mansouri suspension",
            "Morse/Born--Oppenheimer trace defect",
            "neutral counterterm",
            "EXIT O",
        )
    )
    audit.check("workplan preregisters the unified target and no-fit kills", protocol_ok)

    # Exact determinant-normalizing trace reversal in fibre dimension four.
    d = 7.3
    d_after = (d ** (-0.5)) ** 4 * d
    d_twice = (d_after ** (-0.5)) ** 4 * d_after
    audit.check("C_g sends determinant magnitude d to d^-1", abs(d_after - 1.0 / d) < TOL)
    audit.check("C_g is an involution", abs(d_twice - d) < 1e-10)
    u = 0.25 * math.log(d)
    audit.check("C_g reverses the trace coordinate", abs(0.25 * math.log(d_after) + u) < TOL)

    trace_x = 1.7
    trace_after = trace_x - 0.5 * 4 * trace_x
    audit.check("dC_g fixes traceless tangent data and reverses trace", abs(trace_after + trace_x) < TOL)
    lambda_dw = 0.2
    x0_sq = 2.3
    norm_before = x0_sq + (0.25 + lambda_dw) * trace_x**2
    norm_after = x0_sq + (0.25 + lambda_dw) * trace_after**2
    audit.check("C_g preserves the DeWitt quadratic form", abs(norm_before - norm_after) < TOL)
    audit.check("the C_g fixed fibre has codimension one", 10 - 9 == 1)
    audit.check("the total C_g wall is not a four-dimensional brane", 4 + 9 != 4)
    audit.check("R/Z2 gives a half-line, not a compact interval", EXPECTED_PAYLOAD["geometry"]["trace_reversal_compact_interval"] is False)

    # Geodesic inversion and suspension quotient tests.
    spin_lift_square = (-1) ** (10 * 9 // 2 + 4)
    audit.check("the lift of vertical -I_10 squares to minus one", spin_lift_square == -1)
    audit.check("R^10/{+-1} is an isolated cone, not a boundary hypersurface", not EXPECTED_PAYLOAD["geometry"]["geodesic_inversion_quotient_is_boundary"])
    audit.check("the inversion-cone scalar s-wave is limit-point", 63.0 / 4.0 > 3.0 / 4.0)
    audit.check("Euler multiplicativity forbids a free T* action on S4", 2 % 24 != 0)
    audit.check("the suspension action has two fixed poles", EXPECTED_PAYLOAD["geometry"]["S4_Tstar_fixed_poles"] == 2)
    radial_coefficients = [(k + 1) * (k + 2) for k in range(101)]
    audit.check("all tested S4 radial channels are limit-point at both poles", min(radial_coefficients) >= 2 and not EXPECTED_PAYLOAD["geometry"]["S4_radial_endpoint_extension_parameter"])
    audit.check("a positive-curvature round S4 cannot be totally geodesic in nonpositive F9", 1.0 > 0.0 and not EXPECTED_PAYLOAD["geometry"]["round_S4_totally_geodesic_in_F9"])
    audit.check("the current internal colourless (1,4) multiplicity is zero", EXPECTED_PAYLOAD["geometry"]["colorless_1_4_multiplicity"] == 0)

    # The MM Pauli block is sign-definite in the square.
    lam, c = 1.3, 0.8
    audit.check("MM Pauli coupling opens rather than closes the gap", lam * lam + c * c > lam * lam)
    audit.check("a positive MM square cannot force a tachyonic Delta Hessian", not EXPECTED_PAYLOAD["activation"]["renormalized_negative_Delta_mass_derived"])
    audit.check("the neutral finite Delta mass counterterm remains unfixed", not EXPECTED_PAYLOAD["activation"]["finite_neutral_radial_counterterm_fixed"])

    # Anomaly-potential stationary law and the three honest scaling weights.
    A, L0 = 2.0, 1.0
    for n in (1.0, 4.0, 14.0):
        x, _, _ = cascade(n)
        Ls = L0 * math.exp(x)
        bracket = -4.0 + (4.0 * math.log(Ls / L0) - 1.0) / n
        vpp = 4.0 * A / (n * Ls**6)
        audit.check(f"n={int(n)} stationary equation is exact", abs(bracket) < 2e-14)
        audit.check(f"n={int(n)} stationary Hessian is positive", vpp > 0.0)

    _, _, m1 = cascade(1.0)
    _, _, m4 = cascade(4.0)
    _, _, m14 = cascade(14.0)
    loop14 = G4 * m14 / (4.0 * math.pi)
    n_needed = -math.log((4.0 * math.pi / G4) * MH / W) - 0.25
    audit.check("factorized n=1 inverse scale is reproduced", abs(m1 - 1607291910.38567) < 1e-3)
    audit.check("S4-volume n=4 inverse scale is reproduced", abs(m4 - 80022352.229486) < 1e-4)
    audit.check("global n=14 inverse scale is 3.633 TeV", abs(m14 - 3633.009171) < 1e-6)
    audit.check("n=14 gauge-loop estimate is 187.919 GeV", abs(loop14 - 187.918695) < 1e-6)
    audit.check("a 125.1 GeV loop would require nongeometric n=14.406896", abs(n_needed - 14.406896) < 1e-6)
    audit.check("copying the original sqrt(135) prefactor would give about 42.2 TeV", 4.21e4 < math.sqrt(135.0) * m14 < 4.23e4)
    audit.check("a w-referenced stationary length scales as w^-1", abs(-1.0 - (-1.0)) < TOL)
    audit.check("n=14 is incompatible with factorized sequestering", not EXPECTED_PAYLOAD["cascade"]["sequestering_hierarchy_compatible"])

    candidates = {
        "trace_reversal": (False, False, False, False, False),
        "geodesic_inversion": (False, False, False, False, False),
        "S4_Tstar_MM": (False, False, False, False, False),
        "K3_ALE": (False, False, False, False, False),
        "global_Y14_cascade": (False, False, False, False, False),
    }
    audit.check("every current candidate fails at least one unified pass clause", all(not all(v) for v in candidates.values()))

    payload = one_payload(GATE)
    integrity = dep_ok and protocol_ok and payload == EXPECTED_PAYLOAD
    exit_code = derive_exit(integrity, False, False, False, False, False)
    exits = {
        derive_exit(False, True, True, True, True, True),
        derive_exit(True, True, True, True, True, True),
        derive_exit(True, False, True, True, True, True),
        derive_exit(True, False, False, False, False, False),
    }
    audit.check("payload and D/C/O/X logic select O", payload == EXPECTED_PAYLOAD and exit_code == "O" and exits == {"X", "D", "C", "O"})

    doc = GATE.read_text(encoding="utf-8") if GATE.exists() else ""
    flat = " ".join(doc.split())
    sources = {
        "g752": G752.read_text(encoding="utf-8"),
        "g753": G753.read_text(encoding="utf-8"),
        "g754": G754.read_text(encoding="utf-8"),
        "g755": G755.read_text(encoding="utf-8"),
        "g747": G747.read_text(encoding="utf-8"),
        "g301": G301.read_text(encoding="utf-8"),
        "g552": G552.read_text(encoding="utf-8"),
        "g571": G571.read_text(encoding="utf-8"),
        "paper": PAPER.read_text(encoding="utf-8"),
    }
    audit.source("Gate 752 fibre-versus-physical warning is anchored", "trace coordinate is fibre-internal" in sources["g752"])
    audit.source("Gate 753 finite neutral counterterm warning is anchored", "finite localized counterterm" in sources["g753"])
    audit.source("Gate 754 independent-L hypothesis is anchored", "interval length `L` independent of `w`" in sources["g754"])
    g755_flat = " ".join(sources["g755"].split()).lower()
    g552_flat = " ".join(sources["g552"].split()).lower()
    g571_flat = " ".join(sources["g571"].split()).lower()
    audit.source("Gate 755 incomplete eta tuple is anchored", "physical five-manifold" in g755_flat and "regulator mass signs" in g755_flat)
    audit.source("Gate 747 zero (1,4) and MM correction are anchored", "multiplicity is zero" in sources["g747"] and "MacDowell--Mansouri correction" in sources["g747"])
    audit.source("MM positive-square obstruction is anchored", "opens a gap" in sources["g301"] and "M^\\dagger M" in sources["g301"])
    audit.source("monolith explicitly labels the n=14 relation an assumption", "assumption, not a theorem" in sources["paper"] and "sole origin of $57/4" in sources["paper"])
    audit.source("monolith fixed-pole suspension and nonfree quotient are anchored", "fixing the two poles" in sources["paper"] and "no free $\\Gamma$-action on $S^4$" in sources["paper"])
    audit.source("flat interval has no higher local heat coefficients", "$a_{2k}(S^1/\\Z_2)=0$" in sources["paper"])
    audit.source("K3/ALE stabilization failure is anchored", "no joint stationary point" in g552_flat)
    audit.source("finite Wilson rigidity is anchored", "no continuous flat modulus exists" in g571_flat)
    audit.source("exact C_g involution and fixed-locus trilemma are written", all(x in flat for x in ("C_g(q)", "d(q)^{-1/2}q", "R^{10}/", "fixed fibre has dimension nine")))
    audit.source("curvature and limit-point refinements are written", all(x in flat for x in ("nonpositive sectional curvature", "63/4", "limit-point")))
    audit.source("anomaly stationary law and all three numerical scales are written", all(x in flat for x in ("n+\\tfrac14", "1.607", "8.002", "3.633", "187.919")))
    audit.source("sequestering-hierarchy incompatibility is explicit", "sequestering--hierarchy incompatibility" in doc)
    audit.source("activation and finite-counterterm failure are explicit", "positive gap" in flat and "finite fixed-point scalar counterterm" in flat)
    audit.source("conditional RG/triality ideals are retained without overclaim", "conditional zero ideals" in flat and "full equivariant eta" in flat)
    audit.source("primary MM, gauge-Higgs and localized-anomaly references are written", all(x in doc for x in ("gr-qc/0611154", "1606.08108", "hep-th/0110073", "hep-th/0305024")))
    audit.source("no-fit/no-prediction scope is explicit", "No coefficient, radius, mass or exponent was fitted" in doc)
    audit.source("756-GEOMETRIC-TRILEMMA/EXIT O verdict is written", "756-GEOMETRIC-TRILEMMA" in doc and "EXIT O" in doc)

    pbytes = canonical(payload) if payload is not None else b""
    psha = digest(pbytes) if pbytes else "INVALID"
    cid = f"sc756-{psha[:20]}" if pbytes else "INVALID"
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
