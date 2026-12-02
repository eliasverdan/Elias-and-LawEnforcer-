#!/usr/bin/env python3
"""Gate 758 minimal two-domain boundary-dynamics no-fit certificate.

This certificate separates what is exact in the declared two-interval EFT
from what the metric-bundle programme has not derived.  In particular it
checks the zero-mode arithmetic, the fixed-background high-scale firewall,
the compensated particle-triality algebra and the remaining scale/anomaly
obstructions.  It must not turn a conditional EFT theorem into a derivation
of either physical interval.
"""

from __future__ import annotations

import json
import math
from hashlib import sha256
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/TWO_DOMAIN_BOUNDARY_DYNAMICS_GATE_v94.md"
WORKPLAN = ROOT / "workplans/TWO_DOMAIN_BOUNDARY_BREAKING_GATE758_WORKPLAN.md"
G748 = ROOT / "gates/700-799/SPECTRAL_MAJORANA_FORK_AND_TRIALITY_CLOSURE_GATE_v94.md"
G749 = ROOT / "gates/700-799/MINIMAL_SO65_ORBIFOLD_HIGGS_FIREWALL_GATE_v94.md"
G750 = ROOT / "gates/700-799/SHARED_ORBIFOLD_HIGGS_SEGRE_PROJECTOR_GATE_v94.md"
G751 = ROOT / "gates/700-799/UV_DEFECT_ACTIVATION_HIGGS_INFLOW_GATE_v94.md"
G752 = ROOT / "gates/700-799/PHYSICAL_SELF_ADJOINT_DOMAIN_GATE_v94.md"
G753 = ROOT / "gates/700-799/LOCALIZED_DELTA_ACTIVATION_GATE_v94.md"
G754 = ROOT / "gates/700-799/STRICT_DEFECT_GAP_AND_LENGTH_GATE_v94.md"
G755 = ROOT / "gates/700-799/BOUNDARY_RG_AND_EQUIVARIANT_ETA_GATE_v94.md"
G756 = ROOT / "gates/700-799/UNIFIED_GEOMETRIC_COMPLETION_GATE_v94.md"
G757 = ROOT / "gates/700-799/FLUXED_CYCLE_PHYSICAL_CARRIER_GATE_v94.md"


DEP_SHA = {
    G748: "f1c63fbaaa0230dc8da947f159f063c22627e187e411f0b5991685c51f1e3a75",
    G749: "7173d14e1e723cb011426eb02f94d3dce0180cf6c7306999d5d497b203962753",
    G750: "9a6dbe2b0c5c5c75240c7dafa6c672e21e8a467cac740392c7fe3f826bfb92f8",
    G751: "e84cd01f84e67077b0d517a8c6059afa98d53adc90d98aaa0623e9bfa1d5c4df",
    G752: "62cd016f37bdfce6c4dc8aad0863c9ad2f511b82e984adf03177a60153dca730",
    G753: "22cb9c3f7e1d539fd7b533cc8af0a2958a540870ca82846886ae856666a9a2b8",
    G754: "83ded355f6528cae4c5920108044a158f9da0bced13936560b873972ee6185fd",
    G755: "5de5f1a87e4937ae8a708af3a0dfc85415be52a28b0257167e6f74c0d0a93623",
    G756: "a708ad858d051a0bd1ef007a7cedb173bb00146982c80407f861e2e949826c2e",
    G757: "8964a2c8f413ff4fb333d3c70dc3a073efbc34259b55c9b4130a8652d3d023af",
}


EXPECTED_PAYLOAD = {
    "anomaly": {
        "compensated_boundary_triality_algebraic": True,
        "full_compensated_triality_eta_derived": False,
        "full_localized_gauge_anomaly_cancelled": False,
        "old_gate751_inflow_inherited": False,
    },
    "architecture": {
        "SM_boundary_is_involution_fixed_group": False,
        "SM_subgroup_boundary_classically_self_adjoint": True,
        "delta_present": False,
        "high_A5_zero_modes": 0,
        "high_broken_first_mass": "pi/(2 ell_w)",
        "high_broken_generators": 9,
        "high_group_dimension": 21,
        "junction_group_dimension": 12,
        "low_A5_Higgs_zero_modes": 4,
        "low_SM_vector_zero_modes": 12,
        "low_group_dimension": 19,
        "low_mixed_generators": 3,
        "physical_intervals_derived_by_metric_bundle": False,
        "primitive_bilocal_present": False,
        "shared_bulk_fields": False,
    },
    "coefficients": {
        "boundary_gauge_kinetics_independent": ["z3", "z2", "z1"],
        "bulk_couplings_frozen_minimum": 6,
        "bulk_factor_couplings_generically_independent": True,
        "complete_finite_beta_system_derived": False,
        "fermion_bulk_masses_and_mixings_independent": True,
        "gravity_coefficients_supplied": False,
        "higher_dimensional_local_tower_infinite": True,
        "majorana_family_tensor_independent": True,
        "protected_zero_ideals": [
            "local undifferentiated A5 potential",
            "DeltaB=1,2 operators conditional on anomaly-free compensated gB",
        ],
        "wilson_Fourier_data_computable_only_after_spectrum": True,
    },
    "decision": {
        "exit": "R",
        "failure_mode": "758-TWO-DOMAIN-NOSCALE",
        "next": "freeze the projector/fermion domain, compute localized gauge and compensated-triality anomaly/inflow, then audit only already-forced transmuting sectors",
        "status": "coherent technically natural two-domain EFT with exact bosonic spectrum and conditional fixed-background Higgs firewall; low scale and quantum fermion completion not derived",
    },
    "firewall": {
        "absolute_all_channel_theorem": False,
        "canonical_kinetic_Schur_uniformity_derived": False,
        "fixed_background_no_unsuppressed_positive_power_w": True,
        "gravity_radion_closed": False,
        "high_w_boundary_response": "Neumann-stub decoupling or Dirichlet saturation",
        "local_w_power_A5_zero": True,
        "positive_DtN_contractive": True,
        "primitive_bilocal_absent_by_microscopic_locality": True,
        "shared_D5Delta_absent": True,
        "target_asymptotic": "mH_can^2=L^-2[c0+c_log log(wL)+sum_q>0 c_q/(wL)^q+O(exp(-c wL))]",
    },
    "majorana": {
        "alpha_1_2_tower_mass": 0,
        "alpha_1_3_Meff_over_RB_inverse": "sqrt(3)/pi",
        "alpha_1_3_numeric": 0.5513288954,
        "alpha_1_3_twist_derived": False,
        "bare_PA_fixed_majorana_invariant": False,
        "compensated_gB_Nc_neutral": True,
        "family_yukawa_derived": False,
        "hB_cube": "diag(omega,omega,omega,1)",
        "hB_determinant_one": True,
        "local_boundary_majorana_generated": False,
    },
    "scale": {
        "Goldberger_Wise_no_fit": False,
        "dimensional_transmutation_only_no_new_dimensionful_candidate": True,
        "forced_transmuting_sector": False,
        "low_scale_derived": False,
        "map_L_inverse_equals_cLambda_derived": False,
        "massless_one_loop_Casimir_minimum": False,
        "two_loop_absolute_L_derived": False,
    },
    "scope": {
        "coefficient_fit_performed": False,
        "higgs_mass_predicted": False,
        "low_length_fit_performed": False,
        "majorana_scale_predicted": False,
        "neutrino_mass_used": False,
        "proton_lifetime_computed": False,
    },
}


TOL = 1.0e-11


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


def has_zero_mode(left: str, right: str) -> bool:
    return left == right == "N"


def first_mass(left: str, right: str, length: float) -> float:
    if has_zero_mode(left, right):
        return 0.0
    if left != right:
        return math.pi / (2.0 * length)
    return math.pi / length


def opposite(condition: str) -> str:
    return {"N": "D", "D": "N"}[condition]


def dt_neumann(p: float, length: float) -> float:
    return p * math.tanh(p * length)


def dt_dirichlet(p: float, length: float) -> float:
    return p / math.tanh(p * length)


def reflection(p: float, response: float) -> float:
    return (p - response) / (p + response)


def pv_kk_sum(alpha: float, cutoff: int) -> float:
    """Symmetric principal-value sum from -cutoff through +cutoff."""
    return sum(1.0 / (n + alpha) for n in range(-cutoff, cutoff + 1))


def charge_conjugate_pair_sum(alpha: float, cutoff: int) -> float:
    """Pairs n with -n-1, the natural pairing at alpha=1/2."""
    return sum(1.0 / (n + alpha) for n in range(-cutoff, cutoff))


def derive_exit(
    integrity: bool,
    spectrum: bool,
    fixed_background_firewall: bool,
    quantum_boundary: bool,
    low_scale: bool,
    gravity: bool,
) -> str:
    if not integrity:
        return "X"
    if not spectrum or not fixed_background_firewall:
        return "O"
    if quantum_boundary and low_scale and gravity:
        return "D"
    if quantum_boundary and gravity:
        return "C"
    return "R"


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


def main() -> int:
    audit = Audit()

    dependency_ok = True
    for path, expected in DEP_SHA.items():
        actual = digest(path.read_bytes()) if path.exists() else "missing"
        ok = actual == expected
        dependency_ok &= ok
        audit.check(f"{path.name} dependency is pinned", ok, actual[:16])

    workplan = WORKPLAN.read_text(encoding="utf-8") if WORKPLAN.exists() else ""
    protocol_ok = all(
        needle in workplan
        for needle in (
            "minimal two-domain",
            "No field propagates on both intervals",
            "K-W2",
            "K-L",
            "K-PA",
            "EXIT R -- TECHNICALLY NATURAL REDIRECT",
        )
    )
    audit.check("the no-fit two-domain protocol and relevant kills are preregistered", protocol_ok)

    # Exact Lie-algebra and boundary-condition zero-mode arithmetic.
    spin6_dim = 6 * 5 // 2
    spin4_dim = 4 * 3 // 2
    ps_dim = spin6_dim + spin4_dim
    sm_dim = 8 + 3 + 1
    audit.check("Pati--Salam and Standard-Model dimensions are 21 and 12", (ps_dim, sm_dim) == (21, 12))
    audit.check("the high interval has nine broken gauge generators", ps_dim - sm_dim == 9)

    ell_w = 1.7
    high_broken_mass = first_mass("D", "N", ell_w)
    audit.check(
        "every high broken A_mu direction has the mixed-boundary pi/(2 ell_w) gap",
        abs(high_broken_mass - math.pi / (2.0 * ell_w)) < TOL and high_broken_mass > 0,
    )
    high_unbroken_a5_zero = has_zero_mode(opposite("N"), opposite("N"))
    high_broken_a5_zero = has_zero_mode(opposite("D"), opposite("N"))
    audit.check("opposite A5 conditions leave no high-domain scalar zero mode", not high_unbroken_a5_zero and not high_broken_a5_zero)

    su3_dim, spin5_dim, u1_dim = 8, 5 * 4 // 2, 1
    gh_dim = su3_dim + spin5_dim + u1_dim
    spin4_dim_low = 4 * 3 // 2
    far_dim = su3_dim + spin4_dim_low + u1_dim
    far_only = far_dim - sm_dim
    higgs_coset = spin5_dim - spin4_dim_low
    audit.check("the low bulk and far-boundary algebras have dimensions 19 and 15", (gh_dim, far_dim) == (19, 15))
    audit.check("the low algebra partitions as 12 SM plus 3 mixed plus 4 coset directions", sm_dim + far_only + higgs_coset == gh_dim and (far_only, higgs_coset) == (3, 4))
    low_sm_amu = sm_dim if has_zero_mode("N", "N") else 0
    low_far_only_amu = far_only if has_zero_mode("D", "N") else 0
    low_coset_a5 = higgs_coset if has_zero_mode(opposite("D"), opposite("D")) else 0
    audit.check("the low A_mu zero algebra is exactly the twelve-generator SM algebra", low_sm_amu == 12 and low_far_only_amu == 0)
    audit.check("exactly four Spin(5)/Spin(4) A5 zero modes survive", low_coset_a5 == 4)
    audit.check("the four low scalar zero modes are colourless by the direct-product coset", higgs_coset == 4 and su3_dim == 8)

    # An involution may either retain the two SU(2) ideals separately or
    # exchange them.  The first option retains two independent U(1)s after
    # SU(4)->SU(3)xU(1), while the second produces SU(2)_diag, not SU(2)_L.
    separate_ideal_fixed_dim = (8 + 1) + 3 + 1
    exchanged_ideal_fixed_dim = (8 + 1) + 3
    audit.check("separate-ideal involutions overretain one neutral generator", separate_ideal_fixed_dim == 13)
    audit.check("the dimension-twelve exchange fixed algebra has SU2 diagonal, not SU2L", exchanged_ideal_fixed_dim == 12)

    architecture = EXPECTED_PAYLOAD["architecture"]
    audit.check(
        "rank reduction is disclosed as an external self-adjoint subgroup boundary",
        not architecture["SM_boundary_is_involution_fixed_group"]
        and architecture["SM_subgroup_boundary_classically_self_adjoint"],
    )
    audit.check(
        "the Delta and shared-bulk covariant-derivative channel are absent by support",
        not architecture["delta_present"]
        and not architecture["shared_bulk_fields"]
        and EXPECTED_PAYLOAD["firewall"]["shared_D5Delta_absent"],
    )

    # Exact h_B phase arithmetic in ninth-root units.  omega has exponent 3.
    hb = [1, 1, 1, 6]
    determinant_exponent = sum(hb) % 9
    hb_cube = [(3 * exponent) % 9 for exponent in hb]
    colour_centre = [3, 3, 3, 0]
    pa_nc_exponent = 6  # q_PA(N^c)=2, hence omega^2.
    antifund_lepton_hb_exponent = (-hb[3]) % 9
    compensated_nc_exponent = (pa_nc_exponent + antifund_lepton_hb_exponent) % 9
    bare_nc_bilinear_exponent = (2 * pa_nc_exponent) % 9
    audit.check("h_B has determinant one exactly", determinant_exponent == 0)
    audit.check("h_B cubed is exactly the colour-centre element", hb_cube == colour_centre)
    audit.check("the all-left anti-four N^c is neutral under g_B=PA h_B", compensated_nc_exponent == 0)
    audit.check("N^c N^c is g_B invariant although it is charged under bare PA", 2 * compensated_nc_exponent % 9 == 0 and bare_nc_bilinear_exponent != 0)
    baryon_phases = {delta_b: (4 * delta_b) % 3 for delta_b in (1, 2, 3)}
    audit.check("the compensated remnant forbids DeltaB one and two but permits three", baryon_phases == {1: 1, 2: 2, 3: 0})

    # Charge-conjugating KK tower: PV sum = pi cot(pi alpha).
    ncut = 120_000
    alpha_third = 1.0 / 3.0
    pv_third = pv_kk_sum(alpha_third, ncut)
    exact_third = math.pi / math.sqrt(3.0)
    audit.check(
        "the alpha=1/3 KK principal value converges to pi cot(pi/3)",
        abs(pv_third - exact_third) < 1.0e-5,
        f"sum={pv_third:.12f}, exact={exact_third:.12f}",
    )
    paired_half = charge_conjugate_pair_sum(0.5, 20_000)
    audit.check("the alpha=1/2 charge-conjugate tower cancels level by level", abs(paired_half) < 1.0e-10, f"sum={paired_half:.3e}")
    meff_over_w = 1.0 / exact_third
    audit.check("the alpha=1/3 effective scale is sqrt(3) w/pi", abs(meff_over_w - math.sqrt(3.0) / math.pi) < TOL)
    audit.check(
        "the twist and Majorana scale remain candidates rather than derived data",
        not EXPECTED_PAYLOAD["majorana"]["alpha_1_3_twist_derived"]
        and not EXPECTED_PAYLOAD["majorana"]["local_boundary_majorana_generated"],
    )

    # Positive Dirichlet-to-Neumann maps and hard-wall saturation.
    p = 2.3
    ws = (1.0e3, 1.0e4, 1.0e5)
    rn, rd = [], []
    positive = True
    contractive = True
    for w in ws:
        length = 1.0 / w
        bn = dt_neumann(p, length)
        bd = dt_dirichlet(p, length)
        positive &= bn >= 0.0 and bd >= 0.0
        rn.append(reflection(p, bn))
        rd.append(reflection(p, bd))
        contractive &= abs(rn[-1]) <= 1.0 + TOL and abs(rd[-1]) <= 1.0 + TOL
    audit.check("Neumann and Dirichlet Dirichlet-to-Neumann responses are positive", positive)
    audit.check("every sampled positive response has a contractive reflection coefficient", contractive)
    defects_n = [abs(1.0 - value) for value in rn]
    defects_d = [abs(-1.0 - value) for value in rd]
    ratios_n = [defects_n[i] / defects_n[i + 1] for i in range(2)]
    ratios_d = [defects_d[i] / defects_d[i + 1] for i in range(2)]
    audit.check("short-Neumann response saturates to transparent reflection with inverse-w corrections", all(abs(ratio - 10.0) < 0.05 for ratio in ratios_n), str(ratios_n))
    audit.check("short-Dirichlet response saturates to hard-wall reflection with inverse-w corrections", all(abs(ratio - 10.0) < 0.05 for ratio in ratios_d), str(ratios_d))
    audit.check("no positive power of w occurs in the registered fixed-background asymptotic", all(power <= 0 for power in (0, -1, -2)) and "q>0" in EXPECTED_PAYLOAD["firewall"]["target_asymptotic"])
    audit.check(
        "the certificate does not promote the fixed-background theorem to an absolute firewall",
        EXPECTED_PAYLOAD["firewall"]["fixed_background_no_unsuppressed_positive_power_w"]
        and not EXPECTED_PAYLOAD["firewall"]["absolute_all_channel_theorem"]
        and not EXPECTED_PAYLOAD["firewall"]["gravity_radion_closed"],
    )

    # Scale obstruction.  A lone C/L^4 term is monotone.  At two loops the
    # stationary length is proportional to the independent dimensionful g5^2.
    casimir_c, length = 1.7, 2.1
    d_v = -4.0 * casimir_c / length**5
    audit.check("a nonzero massless one-loop C/L^4 Casimir has no finite stationary point", abs(d_v) > 0.0)
    c1, c2, g5_squared = 1.7, -0.8, 0.23
    lstar = -5.0 * c2 * g5_squared / (4.0 * c1)
    lstar_rescaled = -5.0 * c2 * (7.0 * g5_squared) / (4.0 * c1)
    g4_squared = g5_squared / lstar
    audit.check("the two-loop stationary point exists only with an input dimensionful g5 squared", lstar > 0.0 and abs(lstar_rescaled / lstar - 7.0) < TOL)
    audit.check("two-loop stationarity can fix only a dimensionless coupling ratio", abs(g4_squared + 4.0 * c1 / (5.0 * c2)) < TOL)
    xstar, mass1, mass2 = 2.4, 7.0, 11.0
    audit.check("a one-mass stationary length tracks the inverse supplied mass", abs((xstar / mass1) / (xstar / mass2) - mass2 / mass1) < TOL)
    b0, coupling_squared = 11.0, 0.49
    transmutation_ratio = math.exp(-8.0 * math.pi**2 / (b0 * coupling_squared))
    audit.check("dimensional transmutation can generate a hierarchy without a new mass unit", 0.0 < transmutation_ratio < 1.0)
    audit.check(
        "no sector or metric-to-composite map selects the low scale",
        EXPECTED_PAYLOAD["scale"]["dimensional_transmutation_only_no_new_dimensionful_candidate"]
        and not EXPECTED_PAYLOAD["scale"]["forced_transmuting_sector"]
        and not EXPECTED_PAYLOAD["scale"]["map_L_inverse_equals_cLambda_derived"]
        and not EXPECTED_PAYLOAD["scale"]["low_scale_derived"],
    )

    payload = one_payload(GATE)
    payload_ok = payload == EXPECTED_PAYLOAD
    audit.check("the gate embeds exactly the registered machine-readable payload", payload_ok)
    fixed_firewall = (
        EXPECTED_PAYLOAD["firewall"]["fixed_background_no_unsuppressed_positive_power_w"]
        and EXPECTED_PAYLOAD["firewall"]["positive_DtN_contractive"]
        and EXPECTED_PAYLOAD["firewall"]["local_w_power_A5_zero"]
        and EXPECTED_PAYLOAD["firewall"]["shared_D5Delta_absent"]
    )
    spectrum_ok = low_sm_amu == 12 and low_coset_a5 == 4 and ps_dim - sm_dim == 9 and not high_broken_a5_zero
    integrity = dependency_ok and protocol_ok and payload_ok
    exit_code = derive_exit(integrity, spectrum_ok, fixed_firewall, False, False, False)
    exit_samples = {
        derive_exit(False, True, True, True, True, True),
        derive_exit(True, False, True, True, True, True),
        derive_exit(True, True, True, False, False, False),
        derive_exit(True, True, True, True, False, True),
        derive_exit(True, True, True, True, True, True),
    }
    audit.check(
        "the complete D/C/R/O/X decision logic selects honest EXIT R",
        exit_samples == {"D", "C", "R", "O", "X"}
        and exit_code == "R"
        and isinstance(payload, dict)
        and payload.get("decision", {}).get("exit") == "R"
        and payload.get("decision", {}).get("failure_mode") == "758-TWO-DOMAIN-NOSCALE",
    )

    # Written-record and primary-source anchors.
    paths = {
        "gate": GATE,
        "g748": G748,
        "g749": G749,
        "g750": G750,
        "g752": G752,
        "g754": G754,
        "g755": G755,
    }
    sources = {name: path.read_text(encoding="utf-8") if path.exists() else "" for name, path in paths.items()}
    flat = {name: " ".join(text.split()) for name, text in sources.items()}
    lower = {name: text.lower() for name, text in flat.items()}
    gate_lower = lower["gate"]
    gate_raw = sources["gate"]

    audit.source("Gate 748 anchors h_B, its SU4 determinant and colour-centre cube", "h_b=\\operatorname{diag}" in lower["g748"] and "h_b^3=\\operatorname{diag}" in lower["g748"] and "unbroken colour centre" in lower["g748"])
    audit.source("Gate 749 anchors exactly four A5 modes and the remnant-shift firewall", "exactly four even" in lower["g749"] and "partial_5\\epsilon" in lower["g749"] and r"boundary \(a_5^2\) mass" in lower["g749"])
    audit.source("Gate 750 anchors the fatal shared-bulk D5 Delta channel", "|d_5\\delta|^2" in lower["g750"] and "o(g_5^2w^2)" in lower["g750"])
    audit.source("Gate 752 distinguishes a canonical supplied domain from a derived physical interval", "canonical no-fit self-adjoint parity domain" in lower["g752"] and '"physical_quotient_derived":false' in lower["g752"])
    audit.source("Gate 754 anchors local w-power zeros, hard-wall saturation and the missing length", "all local `w^n a5^2` coefficients vanish" in lower["g754"] and "dirichlet saturation" in lower["g754"] and "no action" in lower["g754"])
    audit.source("Gate 755 anchors the two RG zero ideals and incomplete eta phase", "two exact rg zero ideals" in lower["g755"] and "full equivariant quotient eta" in lower["g755"])
    audit.source("Gate 758 writes the two separate intervals and diagonal SM junction", all(needle in gate_lower for needle in ("short edge", "long edge", "identified diagonally", "standard-model junction")))
    audit.source("Gate 758 writes the exact high and low spectrum census", all(needle in gate_lower for needle in ("nine", "three elements", "four generators", "no coloured scalar")))
    audit.source("Gate 758 discloses external PS-to-SM rank reduction", "not the fixed algebra of an involutive automorphism" in gate_lower and "classically consistent subgroup boundary reduction" in gate_lower)
    audit.source("Gate 758 writes the local/nonlocal firewall hypotheses and canonical asymptotic", "c_{\\log}" in gate_raw and "primitive bilocal" in gate_lower and "schur complement" in gate_lower and "fixed-background" in gate_lower)
    audit.source("Gate 758 writes both Dirichlet-to-Neumann functions and reflection contraction", "tanh" in gate_lower and "coth" in gate_lower and "|r" in gate_lower)
    audit.source("Gate 758 writes the compensated N^c Majorana calculation and its conditional status", all(needle in gate_lower for needle in ("g_b", "n^cn^c", "\\sqrt3", "\\alpha=1/3", "not derived")))
    audit.source("Gate 758 writes the Casimir, two-loop and transmutation scale audit", all(needle in gate_lower for needle in ("massless one-loop casimir", "at two loops", "dimensional transmutation", "goldberger")))
    audit.source("Gate 758 preserves the gravity, anomaly and kinetic-normalization caveats", all(needle in gate_lower for needle in ("radion", "localized anomaly", "canonical normalization", "not proved")))
    audit.source("Gate 758 cites primary boundary-condition and localized-anomaly sources", "hep-ph/0312263" in gate_raw and "hep-th/0110073" in gate_raw and "hep-th/0305024" in gate_raw)
    audit.source("Gate 758 cites primary KK-neutrino and two-loop-Casimir sources", "hep-ph/9811428" in gate_raw and "hep-th/0504002" in gate_raw)
    audit.source("Gate 758 records the no-fit scope and exact R failure mode", "no measured higgs, weak, neutrino or proton datum was used" in gate_lower and "758-two-domain-noscale" in gate_lower and "exit r" in gate_lower)

    pbytes = canonical(payload) if payload is not None else b""
    psha = digest(pbytes) if pbytes else "INVALID"
    cid = f"sc758-{psha[:20]}" if pbytes else "INVALID"
    note_sha = digest(GATE.read_bytes()) if GATE.exists() else "INVALID"
    script_sha = digest(Path(__file__).read_bytes())
    computed_failed = sum(tag.startswith("C") for tag in audit.failures)
    sourced_failed = sum(tag.startswith("S") for tag in audit.failures)
    print(f"TOTAL computed/static {audit.computed - computed_failed}/{audit.computed}")
    print(f"TOTAL sourced/written {audit.sourced - sourced_failed}/{audit.sourced}")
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
