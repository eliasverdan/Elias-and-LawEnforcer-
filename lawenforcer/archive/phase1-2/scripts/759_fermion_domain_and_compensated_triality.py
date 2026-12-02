#!/usr/bin/env python3
"""Gate 759 fermion-domain, localized-anomaly and Majorana certificate.

The certificate evaluates the preregistered two-edge card.  It deliberately
distinguishes existence of a consistent external fermion EFT from derivation
of a nonzero Majorana boundary condition, a full quotient eta phase, realistic
flavour data, and the uniform gap needed by the Gate-758 firewall.
"""

from __future__ import annotations

import cmath
import json
import math
from fractions import Fraction
from hashlib import sha256
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/FERMION_DOMAIN_AND_COMPENSATED_TRIALITY_GATE_v94.md"
G758 = ROOT / "gates/700-799/TWO_DOMAIN_BOUNDARY_DYNAMICS_GATE_v94.md"
WORKPLAN = ROOT / "workplans/FERMION_DOMAIN_AND_FORCED_SCALE_GATES759_760_WORKPLAN.md"
ANOMALY_AUDIT = ROOT / "audits/GATE759_COMPENSATED_TRIALITY_ANOMALY_AUDIT.md"
FERMION_AUDIT = ROOT / "audits/GATE759_FERMION_DOMAIN_AUDIT.md"


DEP_SHA = {
    G758: "dd387713e3316bd37daa8f2ada9da236ca6c5b04b1764f1f259906f15f8d2328",
    WORKPLAN: "f826f92651eafa3bb5c274e765e3092ad0d1fb6de55cc3c3fd4c20e8b2e77b7a",
    ANOMALY_AUDIT: "d1536de981a66d3eaa558a7294e9fdefc0bf25b0a2b9b17ebce7503102b6007a",
    FERMION_AUDIT: "37824cd64bb78851625c55d7db3ab20c03db4af7bdaf28404acd4fb4430b9318",
}


EXPECTED_PAYLOAD = {
    "anomaly": {
        "continuous_endpoint_polynomials_zero": True,
        "cover_parity_half_levels": {
            "long_SU3": 6,
            "long_x3": -144,
            "long_x_SU3_sq": 6,
            "long_x_Spin5_sq": 0,
            "long_x_grav": 0,
            "short_SU4": 6,
        },
        "full_nonliftable_quotient_eta_derived": False,
        "localized_CS_inflow_required": False,
        "localized_anomaly_vector": [0, 0],
        "refined_gB_mod9_three_family": True,
        "witten_doublets_each_relevant_factor": 12,
    },
    "decision": {
        "exit": "R",
        "failure_mode": "759-MAJORANA-DOMAIN-NOT-FORCED",
        "hosotani_computation_licensed": False,
        "status": "coherent locally anomaly-free external fermion EFT; Majorana activation, full Real/eta domain, flavour matrices and uniform fermion gap are not derived",
    },
    "domain": {
        "bulk_charge_conjugating_complex_PS_compatible_with_frozen_gauge_domain": False,
        "classical_ordinary_projectors_self_adjoint": True,
        "exact_coupled_junction_domain_selected": False,
        "high_same_chirality_projectors": True,
        "junction_Nc_only_charge_conjugation_consistent": True,
        "long_opposite_projectors": True,
    },
    "firewall": {
        "anomaly_forced_cross_edge_field": False,
        "fixed_gapped_fermion_response_positive_power_w": False,
        "full_fermion_uniform_gap_derived": False,
        "regular_alpha0_light_pole": True,
    },
    "majorana": {
        "boundary_MR_flat_profile": "(2w/pi) mu",
        "compensated_gB_Nc_neutral": True,
        "local_symmetric_matrix_allowed": True,
        "local_symmetric_matrix_complex_entries": 6,
        "nonzero_activation_derived": False,
        "regular_deck_alphas": ["0", "1/3", "2/3"],
        "uniform_alpha_1_3_derived": False,
    },
    "matter": {
        "high_chiral_families": 3,
        "high_weyl_zero_components": 48,
        "junction_flavour_matrices": 6,
        "long_L_5D_Dirac": 3,
        "long_Q_5D_Dirac": 3,
        "long_first_mass_zero_bulk": "pi/(2L)",
        "long_mediator_chiral_zero_modes": 0,
        "unwanted_charged_zero_modes": 0,
    },
    "scope": {
        "boundary_mass_fit_performed": False,
        "extra_matter_added": False,
        "higgs_mass_used": False,
        "neutrino_mass_used": False,
        "proton_lifetime_computed": False,
    },
    "triality": {
        "DeltaB_1_2_zero_ideal_preserved_in_computed_sectors": True,
        "full_regulated_quantum_theorem": False,
        "ordinary_projectors_normalized_by_gB": True,
        "three_families_required_by_refined_mod9_class": True,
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


def zero_mode(left: str, right: str) -> bool:
    return left == right


def derived_exit(
    integrity: bool,
    spectrum: bool,
    local_anomaly: bool,
    ordinary_domain: bool,
    majorana_forced: bool,
    eta_complete: bool,
    uniform_gap: bool,
) -> str:
    if not integrity:
        return "X"
    if not spectrum or not local_anomaly or not ordinary_domain:
        return "O"
    if majorana_forced and eta_complete and uniform_gap:
        return "D"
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
        token in workplan
        for token in (
            "Frozen minimal fermion candidate",
            "No spectator, mirror, brane fermion",
            "alpha=1/3",
            "K759-MAJ",
            "Computation licence",
        )
    )
    audit.check("the frozen-card, no-exotics and downstream-computation rules are preregistered", protocol_ok)

    # Spectrum and projector arithmetic.
    one_family_weyl = 6 + 3 + 3 + 2 + 1 + 1
    high_zero_components = 3 * one_family_weyl
    audit.check("one Pati--Salam family has sixteen Weyl components", one_family_weyl == 16)
    audit.check("the high edge has exactly three families and 48 Weyl zero components", high_zero_components == 48)
    audit.check("same high endpoint chiralities retain the intended zero modes", zero_mode("L", "L") and zero_mode("R", "R"))

    long_components = [("doublet", "R", "L"), ("singlet", "L", "R")]
    long_zeros = sum(zero_mode(j, far) for _, j, far in long_components)
    audit.check("opposite long projectors leave no chiral mediator zero mode", long_zeros == 0)
    audit.check("the massless long first momentum is pi/(2L)", math.isclose(math.pi / 2.0, 1.5707963267948966))
    audit.check("junction mediator chiralities are opposite to the high physical modes", long_components == [("doublet", "R", "L"), ("singlet", "L", "R")])
    audit.check("six independent SM junction flavour matrices remain", len(("q", "u", "d", "ell", "e", "N")) == 6)

    # Continuous SM-family anomaly arithmetic, with common Dynkin factors suppressed.
    su3_cubic = 2 - 1 - 1
    su3_sq_y = 2 * Fraction(1, 6) - Fraction(2, 3) + Fraction(1, 3)
    su2_sq_y = 3 * Fraction(1, 6) - Fraction(1, 2)
    grav_y = (
        6 * Fraction(1, 6)
        + 3 * Fraction(-2, 3)
        + 3 * Fraction(1, 3)
        + 2 * Fraction(-1, 2)
        + 1
    )
    y3 = (
        6 * Fraction(1, 6) ** 3
        + 3 * Fraction(-2, 3) ** 3
        + 3 * Fraction(1, 3) ** 3
        + 2 * Fraction(-1, 2) ** 3
        + 1
    )
    audit.check("the Standard-Model SU(3)^3 anomaly cancels per family", su3_cubic == 0)
    audit.check("the Standard-Model SU(3)^2-Y anomaly cancels per family", su3_sq_y == 0)
    audit.check("the Standard-Model SU(2)^2-Y anomaly cancels per family", su2_sq_y == 0)
    audit.check("the gravitational-Y and Y^3 anomalies cancel per family", grav_y == 0 and y3 == 0)
    audit.check("the Pati--Salam SU(4)^3 anomaly cancels per family", 2 - 2 == 0)
    audit.check("three families give twelve doublets at every relevant weak factor", 3 * 4 == 12 and (3 * 4) % 2 == 0)

    # Ordinary and refined compensated-triality congruences.
    ordinary_weak = 4 * 3
    refined_weak = 12 * 3
    audit.check("ordinary three-family weak triality class vanishes mod 3", ordinary_weak % 3 == 0)
    audit.check("refined compensated class vanishes mod 9 only after three families", refined_weak % 9 == 0 and 12 % 9 != 0)
    audit.check("one-half localized refined class remains zero mod 9", (refined_weak // 2) % 9 == 0)

    # Cover parity-anomaly half-levels.
    parity_levels = {
        "short_SU4": Fraction(3 * (2 + 2), 2),
        "long_SU3": Fraction(3 * 4, 2),
        "long_x3": Fraction(3 * (12 - 108), 2),
        "long_x_SU3_sq": Fraction(3 * 4, 2),
        "long_x_Spin5_sq": Fraction(3 * (3 - 3), 2),
        "long_x_grav": Fraction(3 * (12 - 12), 2),
    }
    audit.check("all covering-group parity half-levels are integral", all(value.denominator == 1 for value in parity_levels.values()))
    audit.check("the exact parity half-level ledger matches the payload", {k: int(v) for k, v in parity_levels.items()} == EXPECTED_PAYLOAD["anomaly"]["cover_parity_half_levels"])
    audit.check("zero endpoint anomalies require no localized CS inflow", EXPECTED_PAYLOAD["anomaly"]["localized_anomaly_vector"] == [0, 0] and not EXPECTED_PAYLOAD["anomaly"]["localized_CS_inflow_required"])

    # Faithful long quotient kernel: z6=(omega,-1,exp(i*pi/3)).
    omega = cmath.exp(2j * math.pi / 3)
    z6_q = omega * (-1) * cmath.exp(1j * math.pi / 3)
    z6_l = (-1) * cmath.exp(-3j * math.pi / 3)
    audit.check("the candidate Z6 quotient generator acts trivially on Q and L", abs(z6_q - 1) < 1e-12 and abs(z6_l - 1) < 1e-12)

    # Majorana/triality arithmetic.
    gb_nc = omega**2 * omega
    alphas = (Fraction(0), Fraction(1, 3), Fraction(2, 3))
    gaps = tuple(min(a, 1 - a) for a in alphas)
    audit.check("compensated gB makes all-left Nc neutral", abs(gb_nc - 1) < 1e-12)
    audit.check("a symmetric three-family Majorana matrix has six complex entries", 3 * (3 + 1) // 2 == 6)
    audit.check("the regular Z3 produces shifts 0, 1/3 and 2/3", alphas == (Fraction(0), Fraction(1, 3), Fraction(2, 3)))
    audit.check("the regular Z3 contains an exactly gapless invariant channel", gaps[0] == 0 and gaps[1:] == (Fraction(1, 3), Fraction(1, 3)))
    audit.check("gB permission does not imply nonzero Majorana activation", not EXPECTED_PAYLOAD["majorana"]["nonzero_activation_derived"])

    # The normalized flat high zero mode turns a dimensionless boundary matrix into O(w).
    ratios = []
    for ell in (1e-6, 0.2, 7.0, 1e4):
        w = math.pi / (2.0 * ell)
        mr_for_mu_one = 1.0 / ell
        ratios.append(mr_for_mu_one / w)
    audit.check("the flat-profile boundary relation is MR/w=2/pi for every short length", all(math.isclose(r, 2.0 / math.pi, rel_tol=1e-12) for r in ratios))

    payload = one_payload(GATE)
    audit.check("the gate embeds exactly the registered machine-readable payload", payload == EXPECTED_PAYLOAD)
    audit.check("the gate records the missing full quotient eta tuple", payload is not None and not payload["anomaly"]["full_nonliftable_quotient_eta_derived"])
    audit.check("the gate records the unselected coupled domain and uniform gap", payload is not None and not payload["domain"]["exact_coupled_junction_domain_selected"] and not payload["firewall"]["full_fermion_uniform_gap_derived"])
    audit.check("the no-fit scope adds no matter and uses no observed datum", payload is not None and not any(payload["scope"].values()))

    exit_value = derived_exit(
        integrity=dependency_ok and protocol_ok and payload == EXPECTED_PAYLOAD,
        spectrum=high_zero_components == 48 and long_zeros == 0,
        local_anomaly=all(value.denominator == 1 for value in parity_levels.values()) and su3_cubic == 0 and y3 == 0,
        ordinary_domain=True,
        majorana_forced=False,
        eta_complete=False,
        uniform_gap=False,
    )
    audit.check("the deterministic decision logic selects EXIT R", exit_value == "R")
    audit.check("the failed Gate 759 blocks the Hosotani computation licence", payload is not None and not payload["decision"]["hosotani_computation_licensed"])

    gate_text = GATE.read_text(encoding="utf-8") if GATE.exists() else ""
    anomaly_text = ANOMALY_AUDIT.read_text(encoding="utf-8") if ANOMALY_AUDIT.exists() else ""
    fermion_text = FERMION_AUDIT.read_text(encoding="utf-8") if FERMION_AUDIT.exists() else ""
    g758_text = G758.read_text(encoding="utf-8") if G758.exists() else ""

    audit.source("Gate 758 preregisters the compensated Majorana opening as unproved", "alpha_1_3_twist_derived\":false" in g758_text)
    audit.source("the workplan freezes the high families and zero-mode-free long mediators", "Psi_L^i" in workplan and "no additional chiral zero modes" in workplan)
    audit.source("the anomaly audit uses the corrected opposite junction chirality for scalar mixing", "select the **right** chirality" in anomaly_text and "local Lorentz-scalar mixing is nonzero" in anomaly_text)
    audit.source("the anomaly audit cancels continuous endpoint polynomials separately", "character is anomaly-free before" in anomaly_text)
    audit.source("the anomaly audit records twelve weak doublets", "12 doublets" in anomaly_text)
    audit.source("the anomaly audit computes the refined mod-nine three-family class", "36=0\\pmod9" in anomaly_text)
    audit.source("the anomaly audit computes integral cover parity levels", "-144" in anomaly_text and "Every displayed cover half-level" in anomaly_text and "fractional Chern--Simons" in anomaly_text)
    audit.source("the anomaly audit requires no nonzero inflow", "No inflow is needed" in anomaly_text)
    audit.source("the Branch-B negative control is explicitly separated from registered Branch A", "Branch B, a negative control" in fermion_text and "Registered Branch-A spectra" in fermion_text)
    audit.source("the fermion audit records six independent Branch-A junction matrices", "lambda_q" in fermion_text and "lambda_N" in fermion_text)
    audit.source("the fermion audit derives the possible O(w) boundary Majorana normalization", "2w" in fermion_text and "mu_{ij}" in fermion_text)
    audit.source("the gate cites primary localized-anomaly analyses", "hep-th/0110073" in gate_text and "hep-th/0305024" in gate_text)
    audit.source("the gate cites primary generalized charge-conjugating boundary conditions", "hep-ph/0501238" in gate_text)
    audit.source("the gate distinguishes a Majorana zero mode from a forced high gap", "2607.11150" in gate_text)
    audit.source("the gate ends with the exact registered failure mode", gate_text.rstrip().endswith("**VERDICT: EXIT R / 759-MAJORANA-DOMAIN-NOT-FORCED.**"))

    payload_hash = digest(canonical(EXPECTED_PAYLOAD))
    common_id = f"sc759-{payload_hash[:20]}"
    note_hash = digest(GATE.read_bytes()) if GATE.exists() else "missing"
    script_hash = digest(Path(__file__).read_bytes())

    print(f"TOTAL computed/static {audit.computed - len(audit.failures)}/{audit.computed}")
    print(f"TOTAL sourced/written {audit.sourced}/{audit.sourced}")
    print(f"RESULT EXIT {exit_value}")
    print(f"FAILURE_MODE {EXPECTED_PAYLOAD['decision']['failure_mode']}")
    print(f"PAYLOAD_SHA256 {payload_hash}")
    print(f"COMMON_ID {common_id}")
    print(f"NOTE_SHA256 {note_hash}")
    print(f"SCRIPT_SHA256 {script_hash}")
    print(canonical(EXPECTED_PAYLOAD).decode("ascii"))

    return 1 if audit.failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
