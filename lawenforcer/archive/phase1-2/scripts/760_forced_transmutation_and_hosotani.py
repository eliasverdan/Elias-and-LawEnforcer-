#!/usr/bin/env python3
"""Gate 760 forced-transmutation and Hosotani no-fit certificate.

The certificate grants, only for the scale audit, that Gate 759 could pass.
It then recomputes the 4D zero-mode and threshold-proxy beta coefficients,
checks the provenance and scale-map kills, and verifies that a numerical
Hosotani/electroweak prediction is not licensed.  It never promotes a KK
layer or a dimensionful five-dimensional coupling to a derived 4D clock.
"""

from __future__ import annotations

import json
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/FORCED_TRANSMUTATION_AND_HOSOTANI_GATE_v94.md"
G758 = ROOT / "gates/700-799/TWO_DOMAIN_BOUNDARY_DYNAMICS_GATE_v94.md"
WORKPLAN = ROOT / "workplans/FERMION_DOMAIN_AND_FORCED_SCALE_GATES759_760_WORKPLAN.md"
AUDIT_NOTE = ROOT / "audits/GATE760_FORCED_TRANSMUTATION_HOSOTANI_AUDIT.md"


DEPENDENCY_SHA256 = {
    G758: "dd387713e3316bd37daa8f2ada9da236ca6c5b04b1764f1f259906f15f8d2328",
    WORKPLAN: "f826f92651eafa3bb5c274e765e3092ad0d1fb6de55cc3c3fd4c20e8b2e77b7a",
    AUDIT_NOTE: "a924b739c071e498e1fb49ae231185aad5de8ae00d625ba1cab161cc549f7d4c",
}


EXPECTED_PAYLOAD = {
    "beta": {
        "long_dirac_layer_proxy": {
            "Spin5_b0": "3",
            "Spin5_b1": "-48",
            "SU3_b0": "3",
            "SU3_b1": "-50",
            "U1X_b0": "-16/3",
            "physical_4d_running_sector": False,
        },
        "long_mediator_SM_fermion_shifts": {
            "SU2": "-8",
            "SU3": "-8",
            "U1Y": "-40/3",
        },
        "pati_salam_chiral_proxy": {
            "SU2L": "10/3",
            "SU2R": "10/3",
            "SU4": "32/3",
            "physical_below_w": False,
        },
        "pati_salam_dirac_layer_proxy": {
            "SU2L": "-2/3",
            "SU2R": "-2/3",
            "SU4": "20/3",
        },
        "sm_zero_mode": {
            "SU2L": "19/6",
            "SU3c": "7",
            "U1Y": "-41/6",
            "physical_4d_running_sector": True,
        },
        "spin5_group_data": {
            "C2_spinor4": "5/4",
            "CA": "3",
            "T_spinor4": "1/2",
            "dirac_spinors": 12,
        },
    },
    "decision": {
        "exit": "O",
        "failure_mode": "760-NO-FORCED-CLOCK-OR-SCALE-MAP",
        "hosotani_computation_licensed": False,
        "status": "conditional even on a D/C Gate 759, no forced clock, UV exponent, condensate alignment or scale map is derived",
    },
    "dependency": {
        "conditional_gate759_DC_grant_used_for_scale_audit": True,
        "gate758_exit": "R",
        "gate759_pass_claimed_by_gate760": False,
        "gate759_required_for_downstream_computation": True,
        "workplan_frozen_matter_unchanged": True,
    },
    "hosotani": {
        "canonical_Higgs_Hessian_computed": False,
        "coupled_spectral_determinant_defined": True,
        "finite_theta_subtracted_functional_defined": True,
        "independent_parameter_classes": [
            "two lengths and radion/background",
            "six bulk gauge couplings and junction gauge kinetics",
            "fermion bulk mass and kinetic matrices",
            "junction mixing matrices",
            "fermion endpoint projectors",
            "Majorana matrix or derived twist",
            "endpoint F_mu5 kinetics",
            "eta and Chern-Simons branches",
        ],
        "numerical_minimum_computed": False,
        "physical_masses_predicted": False,
    },
    "kills": {
        "K760_AF_required_clock": True,
        "K760_FIT": False,
        "K760_MAP": True,
        "K760_TH": True,
        "K760_UV": True,
        "K760_VAC": True,
        "ordinary_SM_AF_factors_exist": True,
    },
    "matter": {
        "higgs_complex_doublets": 1,
        "long_L_5D_Dirac": 3,
        "long_Q_5D_Dirac": 3,
        "long_mediator_chiral_zero_modes": 0,
        "sm_chiral_families": 3,
    },
    "scale": {
        "five_dimensional_g5_squared_is_length": True,
        "forced_composite_alignment": False,
        "forced_physical_4d_Spin5_clock": False,
        "low_scale_derived": False,
        "map_L_inverse_equals_cLambda_derived": False,
        "pati_salam_survives_below_w": False,
        "sm_SU2_formal_transmutation": "mu0 exp[-48 pi^2/(19 g2^2(mu0))]",
        "sm_SU3_formal_transmutation": "mu0 exp[-8 pi^2/(7 g3^2(mu0))]",
        "uv_couplings_derived": False,
    },
    "scope": {
        "hidden_sector_added": False,
        "higgs_mass_used": False,
        "low_scale_used": False,
        "matter_changed_after_beta_audit": False,
        "neutrino_mass_used": False,
        "numerical_hosotani_run": False,
        "top_mass_used": False,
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
    marker = "~~~json\n"
    start = text.find(marker)
    if start < 0:
        return None
    start += len(marker)
    end = text.find("\n~~~", start)
    if end < 0:
        return None
    return json.loads(text[start:end])


def b0_simple(
    ca: F,
    *,
    weyl_index: F = F(0),
    dirac_index: F = F(0),
    complex_scalar_index: F = F(0),
) -> F:
    return (
        F(11, 3) * ca
        - F(2, 3) * weyl_index
        - F(4, 3) * dirac_index
        - F(1, 3) * complex_scalar_index
    )


def b0_u1(
    *,
    weyl_charge_square_sum: F = F(0),
    dirac_charge_square_sum: F = F(0),
    complex_scalar_charge_square_sum: F = F(0),
) -> F:
    return -(
        F(2, 3) * weyl_charge_square_sum
        + F(4, 3) * dirac_charge_square_sum
        + F(1, 3) * complex_scalar_charge_square_sum
    )


def b1_dirac_same_rep(ca: F, c2_rep: F, total_index: F) -> F:
    return F(34, 3) * ca * ca - (
        F(20, 3) * ca + 4 * c2_rep
    ) * total_index


def derive_exit(
    *,
    integrity: bool,
    required_physical_clock: bool,
    uv_coupling_derived: bool,
    scale_map_derived: bool,
    vacuum_derived: bool,
    only_named_external_normalization: bool = False,
) -> str:
    if not integrity:
        return "X"
    if not required_physical_clock or not scale_map_derived:
        return "O"
    if uv_coupling_derived and vacuum_derived:
        return "D"
    if only_named_external_normalization and vacuum_derived:
        return "C"
    return "R"


class Certificate:
    def __init__(self) -> None:
        self.computed = 0
        self.sourced = 0
        self.failures: list[str] = []

    def check(self, label: str, ok: bool, detail: str = "") -> None:
        self.computed += 1
        tag = f"C{self.computed:02d}"
        print(
            f"{'PASS' if ok else 'FAIL'} {tag} {label}"
            + (f" :: {detail}" if detail else "")
        )
        if not ok:
            self.failures.append(tag)

    def source(self, label: str, ok: bool) -> None:
        self.sourced += 1
        tag = f"S{self.sourced:02d}"
        print(f"{'PASS' if ok else 'FAIL'} {tag} {label}")
        if not ok:
            self.failures.append(tag)


def main() -> int:
    cert = Certificate()

    dependency_ok = True
    for path, expected in DEPENDENCY_SHA256.items():
        actual = digest(path.read_bytes()) if path.exists() else "missing"
        ok = actual == expected
        dependency_ok &= ok
        cert.check(f"{path.name} dependency is pinned", ok, actual[:16])

    workplan = WORKPLAN.read_text(encoding="utf-8") if WORKPLAN.exists() else ""
    workplan_needles = (
        "Gate 760 is evaluated on the Gate-759 field and boundary-condition card as",
        "frozen above.  It does not change the theory.",
        "Matter may not be added or",
        "removed to obtain asymptotic freedom",
        "K760-AF",
        "K760-UV",
        "K760-TH",
        "K760-MAP",
        "K760-VAC",
        "K760-FIT",
        "The full numerical Hosotani/electroweak calculation is run only for",
        "`759 in {D,C}` **and** `760 in {D,C}`",
    )
    protocol_ok = all(needle in workplan for needle in workplan_needles)
    cert.check(
        "the frozen-theory, no-fit and downstream-computation protocol is preregistered",
        protocol_ok,
    )

    # Physical Standard-Model zero-mode beta coefficients.
    b3 = b0_simple(F(3), weyl_index=F(6))
    b2 = b0_simple(
        F(2), weyl_index=F(6), complex_scalar_index=F(1, 2)
    )
    by = b0_u1(
        weyl_charge_square_sum=F(10),
        complex_scalar_charge_square_sum=F(1, 2),
    )
    cert.check("the physical SU(3)c coefficient is 7", b3 == F(7))
    cert.check("the physical SU(2)L coefficient is 19/6", b2 == F(19, 6))
    cert.check("the physical unrescaled-hypercharge coefficient is -41/6", by == F(-41, 6))
    cert.check("ordinary colour and weak isospin are one-loop asymptotically free", b3 > 0 and b2 > 0)
    cert.check("hypercharge is not an infrared transmutation clock", by < 0)
    cert.check(
        "the formal SM transmutation exponent coefficients are 8/7 and 48/19",
        F(8, 1) / b3 == F(8, 7) and F(8, 1) / b2 == F(48, 19),
    )

    # Formal short-edge Pati--Salam 4D projections.
    ps4_chiral = b0_simple(F(4), weyl_index=F(6))
    ps2_chiral = b0_simple(F(2), weyl_index=F(6))
    ps4_dirac = b0_simple(F(4), dirac_index=F(6))
    ps2_dirac = b0_simple(F(2), dirac_index=F(6))
    cert.check("the chiral Pati--Salam proxy gives b4=32/3", ps4_chiral == F(32, 3))
    cert.check("the chiral Pati--Salam proxy gives bL=bR=10/3", ps2_chiral == F(10, 3))
    cert.check("one vectorlike PS KK layer gives b4=20/3", ps4_dirac == F(20, 3))
    cert.check("one vectorlike PS KK layer gives bL=bR=-2/3", ps2_dirac == F(-2, 3))
    cert.check(
        "the formal PS exponent coefficients are 3/4 and 12/5",
        F(8) / ps4_chiral == F(3, 4) and F(8) / ps2_chiral == F(12, 5),
    )

    # Formal long-edge 4D layer.  Q has three colour copies of a Spin(5)
    # spinor, so three Q families plus three L families give 12 spinors.
    nq = nl = 3
    t_fund = F(1, 2)
    ca_spin5 = F(3)
    t_spin5 = F(1, 2)
    c2_spin5 = F(5, 4)
    spin5_dirac_count = 3 * nq + nl
    su3_dirac_index = F(4) * t_fund * nq
    spin5_dirac_index = t_spin5 * spin5_dirac_count
    x_charge_square_sum = F(nq, 3) + F(nl)
    b3_layer = b0_simple(F(3), dirac_index=su3_dirac_index)
    b5_layer = b0_simple(ca_spin5, dirac_index=spin5_dirac_index)
    bx_layer = b0_u1(dirac_charge_square_sum=x_charge_square_sum)
    cert.check("the frozen long layer contains twelve Spin(5) Dirac spinors", spin5_dirac_count == 12)
    cert.check("the frozen long-layer SU(3) proxy coefficient is 3", b3_layer == F(3))
    cert.check("the frozen long-layer Spin(5) proxy coefficient is 3", b5_layer == F(3))
    cert.check("the frozen long-layer U(1)X proxy coefficient is -16/3", bx_layer == F(-16, 3))

    b1_spin5 = b1_dirac_same_rep(ca_spin5, c2_spin5, spin5_dirac_index)
    b1_su3 = b1_dirac_same_rep(F(3), F(4, 3), su3_dirac_index)
    cert.check("the Spin(5) proxy two-loop coefficient is -48", b1_spin5 == F(-48))
    cert.check("the SU(3) proxy two-loop coefficient is -50", b1_su3 == F(-50))
    gstar_over_pi_squared = -F(16) * b5_layer / b1_spin5
    cert.check("the formal Spin(5) two-loop zero has g-star squared equal pi squared", gstar_over_pi_squared == F(1))

    # Three vectorlike SM-family charge patterns from Q+L.
    delta_b3 = -F(4, 3) * F(2) * 3
    delta_b2 = -F(4, 3) * F(2) * 3
    # Per family Sum_Dirac d(other) Y^2 = 10/3.
    delta_by = -F(4, 3) * F(10, 3) * 3
    cert.check("the mediator fermion-only SU(3) shift is -8", delta_b3 == F(-8))
    cert.check("the mediator fermion-only SU(2) shift is -8", delta_b2 == F(-8))
    cert.check("the mediator fermion-only hypercharge shift is -40/3", delta_by == F(-40, 3))

    payload = one_payload(GATE)
    payload_ok = payload == EXPECTED_PAYLOAD
    cert.check("the gate embeds exactly the registered machine-readable payload", payload_ok)

    scale = EXPECTED_PAYLOAD["scale"]
    kills = EXPECTED_PAYLOAD["kills"]
    dependency = EXPECTED_PAYLOAD["dependency"]
    hosotani = EXPECTED_PAYLOAD["hosotani"]
    scope = EXPECTED_PAYLOAD["scope"]
    cert.check(
        "a conditional D/C grant to Gate 759 is not misreported as an actual pass",
        dependency["conditional_gate759_DC_grant_used_for_scale_audit"]
        and not dependency["gate759_pass_claimed_by_gate760"]
        and dependency["gate759_required_for_downstream_computation"],
    )
    cert.check(
        "the physical PS and Spin(5) clock claims remain false",
        not scale["pati_salam_survives_below_w"]
        and not scale["forced_physical_4d_Spin5_clock"],
    )
    cert.check(
        "the UV coupling, composite alignment, scale map and low scale remain underived",
        not scale["uv_couplings_derived"]
        and not scale["forced_composite_alignment"]
        and not scale["map_L_inverse_equals_cLambda_derived"]
        and not scale["low_scale_derived"],
    )
    cert.check(
        "the fatal UV, threshold, map and vacuum kills are recorded",
        kills["K760_UV"]
        and kills["K760_TH"]
        and kills["K760_MAP"]
        and kills["K760_VAC"],
    )
    cert.check(
        "the audit distinguishes ordinary SM asymptotic freedom from the absent required clock",
        kills["ordinary_SM_AF_factors_exist"]
        and kills["K760_AF_required_clock"],
    )
    cert.check("the no-fit kill is not fired", not kills["K760_FIT"])
    cert.check(
        "the exact coupled and theta-subtracted Hosotani functionals are defined",
        hosotani["coupled_spectral_determinant_defined"]
        and hosotani["finite_theta_subtracted_functional_defined"],
    )
    cert.check(
        "no numerical minimum, Higgs Hessian or physical spectrum is claimed",
        not hosotani["numerical_minimum_computed"]
        and not hosotani["canonical_Higgs_Hessian_computed"]
        and not hosotani["physical_masses_predicted"],
    )
    cert.check(
        "the no-fit scope changes no matter and uses no observed datum",
        not any(
            scope[key]
            for key in (
                "hidden_sector_added",
                "higgs_mass_used",
                "low_scale_used",
                "matter_changed_after_beta_audit",
                "neutrino_mass_used",
                "numerical_hosotani_run",
                "top_mass_used",
            )
        ),
    )

    integrity = dependency_ok and protocol_ok and payload_ok
    exit_code = derive_exit(
        integrity=integrity,
        required_physical_clock=False,
        uv_coupling_derived=False,
        scale_map_derived=False,
        vacuum_derived=False,
    )
    decision = EXPECTED_PAYLOAD["decision"]
    cert.check(
        "the deterministic decision logic selects EXIT O and blocks Hosotani computation",
        exit_code == "O"
        and decision["exit"] == "O"
        and decision["failure_mode"] == "760-NO-FORCED-CLOCK-OR-SCALE-MAP"
        and not decision["hosotani_computation_licensed"],
    )

    # Written-record anchors.
    texts = {
        "gate": GATE.read_text(encoding="utf-8") if GATE.exists() else "",
        "g758": G758.read_text(encoding="utf-8") if G758.exists() else "",
        "workplan": workplan,
        "audit": AUDIT_NOTE.read_text(encoding="utf-8") if AUDIT_NOTE.exists() else "",
    }
    flat = {name: " ".join(text.split()) for name, text in texts.items()}
    lower = {name: text.lower() for name, text in flat.items()}
    gate = lower["gate"]
    gate_raw = texts["gate"]

    cert.source(
        "Gate 758 records six independent bulk couplings, junction kinetics and the missing scale map",
        "six factor-resolved bulk coefficients are independent" in lower["g758"]
        and "map_l_inverse_equals_clambda_derived\":false" in lower["g758"],
    )
    cert.source(
        "the workplan freezes three PS families and three Q/L mediator copies without spectators",
        "three copies" in lower["workplan"]
        and r"q_i\sim(3,4)_{1/6}" in lower["workplan"]
        and "no spectator" in lower["workplan"],
    )
    cert.source(
        "the gate separates the 4D zero-mode, KK-threshold and 5D EFT regimes",
        all(
            needle in gate
            for needle in (
                "below `l^{-1}`",
                "at a kk threshold",
                "above compactification",
            )
        ),
    )
    cert.source(
        "the gate writes all physical SM and formal PS beta coefficients",
        all(
            needle in gate_raw
            for needle in ("{19\\over6}", "-{41\\over6}", "32/3", "10/3", "20\\over3", "-{2\\over3}")
        ),
    )
    cert.source(
        "the gate writes the long-layer one- and two-loop proxy coefficients",
        all(needle in gate for needle in ("-48", "-50", "-{16\\over3}", "t(\\mathbf4)=\\frac12")),
    )
    cert.source(
        "the gate explicitly denies physical 4D PS and Spin(5) clocks",
        "pati--salam factors are removed" in gate
        and "`spin(5)` has no unbroken four-dimensional gauge zero mode" in gate,
    )
    cert.source(
        "the gate writes the independent junction matching relation and absent L map",
        r"\Delta_a^{\rm th}" in gate_raw
        and "l^{-1}=c_l lambda" in gate,
    )
    cert.source(
        "the gate defines the coupled spectral determinant and theta-subtracted functional",
        r"\rho_s(-p_E^2;\theta)=\det" in gate_raw
        and r"\rho_s(-p_E^2;\theta)\over\rho_s(-p_E^2;0)" in gate_raw,
    )
    cert.source(
        "the gate records every registered no-fit kill and leaves K760-FIT unfired",
        all(f"`k760-{name}`" in gate for name in ("af", "uv", "th", "map", "vac", "fit"))
        and "does not fire" in gate,
    )
    cert.source(
        "the gate cites primary RG, 5D Casimir and gauge-Higgs determinant sources",
        "hep-ph/0211440" in gate_raw
        and "hep-th/0504002" in gate_raw
        and "hep-th/0703287" in gate_raw
        and "hep-ph/0607064" in gate_raw,
    )
    cert.source(
        "the detailed audit independently records the same hard exit",
        "exit o / 760-no-forced-clock-or-scale-map" in lower["audit"]
        and "computation licence does not activate" in lower["audit"],
    )
    cert.source(
        "the gate ends with the exact registered failure mode",
        "**verdict: exit o / 760-no-forced-clock-or-scale-map.**" in gate,
    )

    payload_bytes = canonical(payload) if payload is not None else b""
    payload_sha = digest(payload_bytes) if payload_bytes else "INVALID"
    common_id = f"sc760-{payload_sha[:20]}" if payload_bytes else "INVALID"
    note_sha = digest(GATE.read_bytes()) if GATE.exists() else "INVALID"
    script_sha = digest(Path(__file__).read_bytes())
    computed_failed = sum(tag.startswith("C") for tag in cert.failures)
    sourced_failed = sum(tag.startswith("S") for tag in cert.failures)
    print(f"TOTAL computed/static {cert.computed - computed_failed}/{cert.computed}")
    print(f"TOTAL sourced/written {cert.sourced - sourced_failed}/{cert.sourced}")
    print(f"RESULT EXIT {exit_code}")
    print(f"FAILURE_MODE {decision['failure_mode']}")
    print(f"PAYLOAD_SHA256 {payload_sha}")
    print(f"COMMON_ID {common_id}")
    print(f"NOTE_SHA256 {note_sha}")
    print(f"SCRIPT_SHA256 {script_sha}")
    print(canonical(payload).decode("ascii") if payload is not None else "INVALID")
    if cert.failures:
        print("FAILURES " + ",".join(cert.failures))
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
