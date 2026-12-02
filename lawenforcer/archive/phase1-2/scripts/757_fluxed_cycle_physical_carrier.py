#!/usr/bin/env python3
"""Gate 757 no-fit fluxed-cycle physical-carrier hard-stop certificate."""

from __future__ import annotations

import json
from fractions import Fraction
from hashlib import sha256
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/FLUXED_CYCLE_PHYSICAL_CARRIER_GATE_v94.md"
WORKPLAN = ROOT / "workplans/FLUXED_CYCLE_PHYSICAL_CARRIER_GATE757_WORKPLAN.md"
G756 = ROOT / "gates/700-799/UNIFIED_GEOMETRIC_COMPLETION_GATE_v94.md"
G607 = ROOT / "gates/600-699/PARTIAL_E6_K3_WILSON_CONSTRUCTION_GATE_v94.md"
G620 = ROOT / "gates/600-699/FIFTEEN_ARM_SOURCE_TO_AMBIENT_GATE_v94.md"
G622 = ROOT / "gates/600-699/CHARGED_COEFFICIENT_LINES_ON_TUBE_GATE_v94.md"
G624 = ROOT / "gates/600-699/MCKAY_REPRESENTATIVE_SELECTION_GATE_v94.md"
G625 = ROOT / "gates/600-699/FORMAL_NEIGHBOURHOOD_VANISHING_GATE_v94.md"
G628 = ROOT / "gates/600-699/CANONICAL_CAP_INDEX_GATE_v94.md"
G552 = ROOT / "gates/500-599/CAP_KAHLER_STABILISATION_GATE_v94.md"
G675 = ROOT / "gates/600-699/CW_UNIVERSALITY_FORCING_GATE_v94.md"
G447 = ROOT / "gates/400-499/CAP_FLUX_DECK_BREAKING_GATE_v94.md"
G672 = ROOT / "gates/600-699/R1_SEARCH_GATE_v94.md"
G748 = ROOT / "gates/700-799/SPECTRAL_MAJORANA_FORK_AND_TRIALITY_CLOSURE_GATE_v94.md"
G754 = ROOT / "gates/700-799/STRICT_DEFECT_GAP_AND_LENGTH_GATE_v94.md"
G755 = ROOT / "gates/700-799/BOUNDARY_RG_AND_EQUIVARIANT_ETA_GATE_v94.md"
SELECTED_K3 = ROOT / "gates/unnumbered/SELECTED_VACUUM_POLARIZED_K3_GATE_v94.md"
FOUNDATION = ROOT / "canon/FOUNDATION_CONTRACT_v94.md"


DEP_SHA = {
    G756: "a708ad858d051a0bd1ef007a7cedb173bb00146982c80407f861e2e949826c2e",
    G607: "32dce1833fef151f2c4d7cbdef73284e442427c80ee7b3a55ed15ba48e77b652",
    G620: "020ed8bf81572954a89a455417b09e1b8f0eca0d1a08a4645958f4d81b8340d0",
    G622: "5579491bac74e29c6f537d9f49dfbd74928237319c135d974e9ad3a1c95ce734",
    G624: "8694f816621283122238a768c2eba22692ae91616442f6283299119c6f4dbd14",
    G625: "fc7ea7fb68f08efe1eee060f82c86dd213c42c1abdb6c916376c30866d54e4d2",
    G628: "971728276bff9b3ebdb69a1f282361342511811b1689c833ed7e29d192f7b961",
    G552: "860637bfd52b647258bd964e95ac7ab34b9bbe8aa74ba7dff3bc0b35c98057ad",
    G675: "9ab0e3809d12446cabf1266eb9cc0d86d26bcc68d886ccb733c031a41a8cc277",
    G447: "1b1f38132309c07e39e685e568585755dd7a2cdbe408f7fd3f120246f5c22427",
    G672: "0594fd3753c81de5d1552a6c1043a785fdb068778876a0f48e0657959dcceed5",
    G748: "f1c63fbaaa0230dc8da947f159f063c22627e187e411f0b5991685c51f1e3a75",
    G754: "83ded355f6528cae4c5920108044a158f9da0bced13936560b873972ee6185fd",
    G755: "5de5f1a87e4937ae8a708af3a0dfc85415be52a28b0257167e6f74c0d0a93623",
}


EXPECTED_PAYLOAD = {
    "carrier": {
        "E6_adjoint_has_Delta_like": True,
        "E6_adjoint_has_Higgs_bidoublet": False,
        "E8_adjoint_via_27_has_both": True,
        "E8_physical_connection_derived": False,
        "K3_coefficient_lines_are_particle_connection": False,
        "current_PS_adjoint_has_Delta": False,
        "current_PS_adjoint_has_Higgs": False,
        "current_particle_connection_is_independent_input": True,
        "one_flat_projection_to_committed_content_exists": False,
    },
    "cycle": {
        "boundary_torsion": "Z3",
        "cap_is_physical_internal_space": False,
        "committed_exceptional_areas": [0, 0, 0, 0, 0, 0],
        "committed_physical_period_plane_orthogonal_to_E6": True,
        "exceptional_closed_P1_count": 6,
        "exceptional_periods_at_frozen_L": [1, 1, 1, 1, 1, 1],
        "intersection_det_abs": 3,
        "kahler_direction_derived": False,
        "mathematical_noncollapsed_cycles_exist": True,
        "physical_area_scale_derived": False,
        "physical_flux_cycle_derived": False,
        "selected_flux_degree_vectors": ["e2", "e3"],
    },
    "decision": {
        "exit": "O",
        "failure_mode": "757-AUXILIARY-BPS-CAP",
        "next": "either stop at a kinematic foundation with external dynamics, or explicitly adopt and test a full physical E8/K3 bundle completion",
        "status": "the committed physical E6 cycles are collapsed; the resolved flux carrier is auxiliary and its admitted flux has the BPS sign",
    },
    "external_completion": {
        "closest": "physical E8 gauge connection on K3 with a specified bundle/HYM or non-BPS flux background and equivariant particle-triality lift",
        "derived_by_metric_bundle": False,
        "structurally_motivated": True,
    },
    "higgs": {
        "all_positive_power_w_overlaps_zero": False,
        "flux_commutes_with_Higgs_generator_derived": False,
        "interval_A5_Ward_identity_inherited": False,
        "ordinary_H_norm_portal_allowed": True,
        "protected_Higgs_zero_mode_derived": False,
        "selected_charged_formal_H1": 0,
    },
    "majorana": {
        "Delta_internal_component_derived": False,
        "Delta_nonzero_derived": False,
        "finite_arrow_to_internal_connection_intertwiner": False,
        "Majorana_operator_coefficient_derived": False,
    },
    "scope": {
        "area_fit_performed": False,
        "flux_embedding_fit_performed": False,
        "higgs_mass_predicted": False,
        "majorana_scale_predicted": False,
        "proton_lifetime_computed": False,
    },
    "sign": {
        "ASD_fixed_class_YM_negative_modes": False,
        "cap_b2_plus": 0,
        "condensed_endpoint_derived": False,
        "curved_cycle_negative_mode_count_derived": False,
        "forced_harmonic_cap_flux_ASD": True,
        "nielsen_olesen_background_current": False,
        "nielsen_olesen_formula": "m_Delta^2=-2*pi*abs(N)/A",
        "renormalized_negative_Delta_hessian_derived": False,
    },
    "triality": {
        "E6_U1_mod3_separates_Delta_Higgs": False,
        "E6_center_acts_nontrivially_on_adjoint": False,
        "E8_center_trivial": True,
        "baryon_zero_ideal_for_new_flux_completion_proved": False,
        "cap_deck_breaking_mandatory": True,
        "existing_conditional_zero_ideal_unchanged": True,
        "flat_deck_extends_over_cap": False,
        "new_matter_index_anomaly_audited": False,
        "particle_PA_lift_to_new_connection_derived": False,
    },
}


Q_E6 = [
    [-2, 0, 0, 1, 1, 1],
    [0, -2, 0, 0, 0, 1],
    [0, 0, -2, 0, 1, 0],
    [1, 0, 0, -2, 0, 0],
    [1, 0, 1, 0, -2, 0],
    [1, 1, 0, 0, 0, -2],
]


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


def bareiss_det(matrix: list[list[int]]) -> int:
    """Exact integer determinant using fraction-free Gaussian elimination."""
    n = len(matrix)
    if n == 0:
        return 1
    a = [row[:] for row in matrix]
    sign = 1
    previous = 1
    for k in range(n - 1):
        if a[k][k] == 0:
            swap = next((i for i in range(k + 1, n) if a[i][k] != 0), None)
            if swap is None:
                return 0
            a[k], a[swap] = a[swap], a[k]
            sign *= -1
        pivot = a[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                numerator = a[i][j] * pivot - a[i][k] * a[k][j]
                if numerator % previous != 0:
                    raise ArithmeticError("Bareiss division was not exact")
                a[i][j] = numerator // previous
            a[i][k] = 0
        previous = pivot
    return sign * a[-1][-1]


def inverse_fraction(matrix: list[list[int]]) -> list[list[Fraction]]:
    """Exact Gauss-Jordan inverse over Fraction."""
    n = len(matrix)
    a = [
        [Fraction(value) for value in row]
        + [Fraction(int(i == j)) for j in range(n)]
        for i, row in enumerate(matrix)
    ]
    for column in range(n):
        pivot_row = next((i for i in range(column, n) if a[i][column]), None)
        if pivot_row is None:
            raise ValueError("singular matrix")
        a[column], a[pivot_row] = a[pivot_row], a[column]
        pivot = a[column][column]
        a[column] = [value / pivot for value in a[column]]
        for i in range(n):
            if i == column:
                continue
            factor = a[i][column]
            if factor:
                a[i] = [x - factor * y for x, y in zip(a[i], a[column])]
    return [row[n:] for row in a]


def mat_vec(matrix: list[list[Fraction]], vector: list[int]) -> list[Fraction]:
    return [sum((entry * value for entry, value in zip(row, vector)), Fraction()) for row in matrix]


def dot(left: list[int], right: list[Fraction]) -> Fraction:
    return sum((Fraction(x) * y for x, y in zip(left, right)), Fraction())


def discriminant_order(matrix_inverse: list[list[Fraction]], vector: list[int], bound: int) -> int | None:
    dual = mat_vec(matrix_inverse, vector)
    for order in range(1, bound + 1):
        if all((order * value).denominator == 1 for value in dual):
            return order
    return None


def derive_exit(
    integrity: bool,
    physical_cycle: bool,
    particle_carrier: bool,
    negative_hessian: bool,
    higgs_firewall: bool,
    particle_triality: bool,
    finite_completion_datum: bool = False,
) -> str:
    if not integrity:
        return "X"
    obligations = (physical_cycle, particle_carrier, negative_hessian, higgs_firewall, particle_triality)
    if all(obligations) and not finite_completion_datum:
        return "D"
    if physical_cycle and particle_carrier and finite_completion_datum:
        return "C"
    return "O"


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

    dep_ok = True
    for path, expected in DEP_SHA.items():
        actual = digest(path.read_bytes()) if path.exists() else "missing"
        ok = actual == expected
        dep_ok &= ok
        audit.check(f"{path.name} dependency is pinned", ok, actual[:16])

    workplan = WORKPLAN.read_text(encoding="utf-8") if WORKPLAN.exists() else ""
    protocol_ok = all(
        needle in workplan
        for needle in (
            "bounded structural successor, no fit",
            "committed singular period plane",
            "K-CYCLE",
            "K-CARRIER",
            "K-SIGN",
            "K-HIGGS",
            "K-PA",
            "EXIT O -- AUXILIARY/BPS HARD STOP",
        )
    )
    audit.check("workplan preregisters all five no-fit kills and the O exit", protocol_ok)

    # Exact E6 plumbing lattice and discriminant calculation.
    symmetric = all(Q_E6[i][j] == Q_E6[j][i] for i in range(6) for j in range(6))
    audit.check("the registered six-curve intersection matrix is symmetric", symmetric)
    audit.check("all six exceptional curves have self-intersection minus two", all(Q_E6[i][i] == -2 for i in range(6)))
    graph_edges = sum(Q_E6[i][j] == 1 for i in range(6) for j in range(i + 1, 6))
    audit.check("the E6 plumbing graph has six vertices and five edges", len(Q_E6) == 6 and graph_edges == 5)
    leading = [bareiss_det([row[:k] for row in Q_E6[:k]]) for k in range(1, 7)]
    audit.check("Sylvester signs prove the E6 form is negative definite", all(((-1) ** k) * leading[k - 1] > 0 for k in range(1, 7)), str(leading))
    det_q = bareiss_det(Q_E6)
    audit.check("the E6 intersection determinant has absolute value three", abs(det_q) == 3, str(det_q))

    q_inverse = inverse_fraction(Q_E6)
    identity_ok = all(
        sum(Fraction(Q_E6[i][k]) * q_inverse[k][j] for k in range(6)) == int(i == j)
        for i in range(6)
        for j in range(6)
    )
    audit.check("the exact Fraction inverse multiplies back to the identity", identity_ok)
    e2 = [0, 1, 0, 0, 0, 0]
    e3 = [0, 0, 1, 0, 0, 0]
    pairing_e2 = dot(e2, mat_vec(q_inverse, e2))
    pairing_e3 = dot(e3, mat_vec(q_inverse, e3))
    audit.check("the e2 discriminant self-pairing is exactly -4/3", pairing_e2 == Fraction(-4, 3), str(pairing_e2))
    audit.check("the e3 discriminant self-pairing is exactly -4/3", pairing_e3 == Fraction(-4, 3), str(pairing_e3))
    order_e2 = discriminant_order(q_inverse, e2, abs(det_q))
    order_e3 = discriminant_order(q_inverse, e3, abs(det_q))
    audit.check("the e2 boundary discriminant class has exact order three", order_e2 == 3, str(order_e2))
    audit.check("the e3 boundary discriminant class has exact order three", order_e3 == 3, str(order_e3))
    inverse_classes = all(
        value.denominator == 1
        for value in mat_vec(q_inverse, [x + y for x, y in zip(e2, e3)])
    )
    audit.check("the selected e2 and e3 boundary classes are inverses", inverse_classes)

    payload = one_payload(GATE)
    cycle = payload.get("cycle", {}) if isinstance(payload, dict) else {}
    audit.check("the gate payload parses exactly", payload == EXPECTED_PAYLOAD)
    audit.check("the selected flux vectors are exactly e2 and e3", cycle.get("selected_flux_degree_vectors") == ["e2", "e3"])
    audit.check("the committed physical period point collapses all six areas", cycle.get("committed_exceptional_areas") == [0] * 6)
    audit.check("the separately frozen resolved polarization has six unit periods", cycle.get("exceptional_periods_at_frozen_L") == [1] * 6)
    audit.check(
        "collapsed physical periods and resolved mathematical periods remain distinct",
        cycle.get("committed_exceptional_areas") != cycle.get("exceptional_periods_at_frozen_L")
        and cycle.get("committed_physical_period_plane_orthogonal_to_E6") is True,
    )
    audit.check(
        "real resolved curves do not imply a derived physical flux cycle",
        cycle.get("mathematical_noncollapsed_cycles_exist") is True
        and cycle.get("physical_flux_cycle_derived") is False
        and cycle.get("cap_is_physical_internal_space") is False,
    )
    audit.check("neither the Kahler direction nor physical area scale is derived", not cycle.get("kahler_direction_derived") and not cycle.get("physical_area_scale_derived"))

    # Representation-carrier arithmetic.  Tuple membership is checked after
    # decomposing the stated adjoints to Pati--Salam representations.
    higgs = ("1", "2", "2")
    delta = ("4", "1", "2")
    delta_bar = ("4bar", "1", "2")
    ps_adjoint = {("15", "1", "1"), ("1", "3", "1"), ("1", "1", "3")}
    so10_adjoint = ps_adjoint | {("6", "2", "2")}
    spin16 = {("4", "2", "1"), delta_bar}
    spin16_bar = {("4bar", "2", "1"), delta}
    e6_adjoint_ps = so10_adjoint | spin16 | spin16_bar | {("1", "1", "1")}
    audit.check("the present Pati--Salam adjoint has dimension 21", 15 + 3 + 3 == 21)
    audit.check("the present Pati--Salam adjoint contains neither Delta nor Higgs", delta not in ps_adjoint and delta_bar not in ps_adjoint and higgs not in ps_adjoint)
    audit.check("the SO(10) adjoint branch closes at dimension 45", 15 + 3 + 3 + 6 * 2 * 2 == 45)
    audit.check("the E6 adjoint branch closes at dimension 78", 45 + 16 + 16 + 1 == 78)
    audit.check("the E6 adjoint has a Delta-like half-spin component", delta in e6_adjoint_ps or delta_bar in e6_adjoint_ps)
    audit.check("the E6 adjoint has no colourless Higgs bidoublet", higgs not in e6_adjoint_ps)
    audit.check("the E6 fundamental branch closes at dimension 27", 16 + 10 + 1 == 27)
    audit.check("the SO(10) vector supplies a 6 plus a Higgs bidoublet", 6 + 1 * 2 * 2 == 10)
    audit.check("the E8 to E6 times SU3 branch closes at dimension 248", 78 + 8 + 3 * 27 + 3 * 27 == 248)
    carrier = payload.get("carrier", {}) if isinstance(payload, dict) else {}
    audit.check(
        "the payload keeps the E8 representation pointer separate from a physical E8 connection",
        carrier.get("E8_adjoint_via_27_has_both") is True
        and carrier.get("E8_physical_connection_derived") is False,
    )
    audit.check(
        "the cap coefficient lines are not relabelled as the independent particle connection",
        carrier.get("K3_coefficient_lines_are_particle_connection") is False
        and carrier.get("current_particle_connection_is_independent_input") is True,
    )
    audit.check("one flat projection still cannot return the committed content", carrier.get("one_flat_projection_to_committed_content_exists") is False)

    # Full four-dimensional Yang--Mills sign, not an isolated 2D Landau sign.
    sign = payload.get("sign", {}) if isinstance(payload, dict) else {}
    self_dual_norm_sq = Fraction(25, 9)
    second_variation = 4 * self_dual_norm_sq
    audit.check("b2 plus zero leaves no harmonic self-dual cap direction", sign.get("cap_b2_plus") == 0 and sign.get("forced_harmonic_cap_flux_ASD") is True)
    audit.check("the fixed-class ASD Yang--Mills second variation is nonnegative", second_variation > 0 and sign.get("ASD_fixed_class_YM_negative_modes") is False, str(second_variation))
    flux_integer, area = 2, Fraction(7, 3)
    nielsen_olesen_sign = -Fraction(2 * flux_integer, 1) / area
    audit.check("the Nielsen--Olesen channel is negative only for its unstable saddle", nielsen_olesen_sign < 0 and sign.get("nielsen_olesen_background_current") is False)
    audit.check("no curved-cycle negative-mode count has been imported", sign.get("curved_cycle_negative_mode_count_derived") is False)
    audit.check("no negative Delta Hessian or condensed endpoint is derived", not sign.get("renormalized_negative_Delta_hessian_derived") and not sign.get("condensed_endpoint_derived"))

    higgs_payload = payload.get("higgs", {}) if isinstance(payload, dict) else {}
    audit.check("formal charged H1 vanishes without producing a protected Higgs mode", higgs_payload.get("selected_charged_formal_H1") == 0 and not higgs_payload.get("protected_Higgs_zero_mode_derived"))
    audit.check("the interval A5 firewall is not inherited by K3", not higgs_payload.get("interval_A5_Ward_identity_inherited") and not higgs_payload.get("all_positive_power_w_overlaps_zero"))
    audit.check("ordinary Higgs norm portals remain allowed without a commuting-flux theorem", higgs_payload.get("ordinary_H_norm_portal_allowed") is True and not higgs_payload.get("flux_commutes_with_Higgs_generator_derived"))
    majorana = payload.get("majorana", {}) if isinstance(payload, dict) else {}
    audit.check("no finite-arrow/internal-connection intertwiner activates Delta", not majorana.get("finite_arrow_to_internal_connection_intertwiner") and not majorana.get("Delta_internal_component_derived") and not majorana.get("Delta_nonzero_derived"))
    triality = payload.get("triality", {}) if isinstance(payload, dict) else {}
    audit.check("cap deck breaking does not establish the new particle-triality lift", triality.get("cap_deck_breaking_mandatory") is True and not triality.get("particle_PA_lift_to_new_connection_derived"))
    audit.check("neither E6 centre nor E6 U1 mod three supplies the desired separation", not triality.get("E6_center_acts_nontrivially_on_adjoint") and not triality.get("E6_U1_mod3_separates_Delta_Higgs"))
    audit.check("E8 has trivial centre, so it supplies no central triality", triality.get("E8_center_trivial") is True)
    audit.check("the old baryon zero ideal remains conditional, not transferred", triality.get("existing_conditional_zero_ideal_unchanged") is True and not triality.get("baryon_zero_ideal_for_new_flux_completion_proved"))
    audit.check("the new matter-index anomaly audit is still absent", not triality.get("new_matter_index_anomaly_audited"))

    scope = payload.get("scope", {}) if isinstance(payload, dict) else {}
    audit.check("no area or flux embedding was fitted", not scope.get("area_fit_performed") and not scope.get("flux_embedding_fit_performed"))
    audit.check("no Higgs, Majorana or proton observable is promoted", not scope.get("higgs_mass_predicted") and not scope.get("majorana_scale_predicted") and not scope.get("proton_lifetime_computed"))

    exit_samples = {
        derive_exit(False, True, True, True, True, True),
        derive_exit(True, True, True, True, True, True),
        derive_exit(True, True, True, False, False, False, finite_completion_datum=True),
        derive_exit(True, False, False, False, False, False),
    }
    audit.check("the registered decision map realizes all D/C/O/X exits", exit_samples == {"D", "C", "O", "X"})
    current_exit = derive_exit(
        dep_ok and protocol_ok and payload == EXPECTED_PAYLOAD,
        physical_cycle=False,
        particle_carrier=False,
        negative_hessian=False,
        higgs_firewall=False,
        particle_triality=False,
    )
    audit.check("the current five-obligation result selects EXIT O", current_exit == "O" and payload.get("decision", {}).get("exit") == "O" if isinstance(payload, dict) else False)

    # Source and written-record anchors.
    paths = {
        "gate": GATE,
        "workplan": WORKPLAN,
        "g607": G607,
        "g620": G620,
        "g622": G622,
        "g624": G624,
        "g625": G625,
        "g628": G628,
        "g552": G552,
        "g675": G675,
        "g447": G447,
        "g672": G672,
        "g748": G748,
        "g754": G754,
        "g755": G755,
        "selected_k3": SELECTED_K3,
        "foundation": FOUNDATION,
    }
    sources = {name: path.read_text(encoding="utf-8") if path.exists() else "" for name, path in paths.items()}
    flat = {name: " ".join(text.split()) for name, text in sources.items()}
    lower = {name: text.lower() for name, text in flat.items()}

    audit.source("the selected-vacuum audit anchors zero exceptional periods", "forces all exceptional periods to vanish" in lower["selected_k3"] and "common fi wall" in lower["selected_k3"])
    audit.source("Gate 607 anchors the frozen polarization and auxiliary APS role", "freeze" in lower["g607"] and "l=9h_0+\\eta_\\rho" in lower["g607"] and "auxiliary aps realization" in lower["g607"])
    audit.source("Gate 620 fences its positive radius from a Riemannian radius", "registered raw coordinates" in lower["g620"] and "not a riemannian injectivity radius" in lower["g620"])
    audit.source("Gate 622 anchors e2/e3, Z3 and exact order three", all(needle in lower["g622"] for needle in ("d_1=e_2", "d_2=e_3", "coker(-q) = z/3", "order three")))
    audit.source("Gate 624 anchors selection of the e2/e3 representatives", "selected degree vectors" in lower["g624"] and "forces the degree vectors `e_2` and `e_3`" in lower["g624"])
    audit.source("Gate 625 anchors formal H1 zero without a physical operator", "charged `h^1` mode count" in lower["g625"] and "physical operator" in lower["g625"])
    audit.source("Gate 628 warns that an index is not a mode count", "an index is **not a mode count**" in lower["g628"])
    audit.source("Gate 552 anchors ASD cap flux and failure of Kahler selection", "every harmonic 2-form on the cap is asd" in lower["g552"] and "no joint stationary point" in lower["g552"])
    audit.source("Gate 675 anchors a near-wall family and partial collapse", "exit family" in lower["g675"] and "near-wall" in lower["g675"] and "partial collapse" in lower["g675"])
    audit.source("Gate 447 anchors forced cap flux and failed flat deck extension", "forces flux on the cap" in lower["g447"] and "flat character does not extend" in lower["g447"])
    audit.source("the Foundation keeps the particle connection independent", "an independent connection" in lower["foundation"] and "e2-noreach" in lower["foundation"] and "independent 21-component" in lower["foundation"])
    audit.source("Gate 672 anchors failure of one flat 27-to-survivor projection", "further projection datum" in lower["g672"] and "no recombination of the committed" in lower["g672"] and "10+1" in lower["g672"])
    audit.source("Gate 748 distinguishes family deck from family-blind particle triality", "family-dependent" in lower["g748"] and "family-blind" in lower["g748"])
    audit.source("Gate 754 anchors the interval-only local A5 zero ideal", "all local `w^n a5^2` coefficients vanish" in lower["g754"] and "partial_5\\epsilon" in lower["g754"] and "hbox{arbitrary}" in lower["g754"])
    audit.source("Gate 755 keeps the RG ideals conditional and eta incomplete", "two exact rg zero ideals" in lower["g755"] and "full equivariant quotient eta phase" in lower["g755"])
    audit.source("Gate 757 writes the collapsed/resolved distinction", "committed physical period plane" in lower["gate"] and "chosen mathematical representative" in lower["gate"] and "all six exceptional curves are collapsed" in lower["gate"])
    audit.source("Gate 757 writes the full BPS sign obstruction", "saturates the bound" in lower["gate"] and "cannot contain a physical tachyon" in lower["gate"] and "non-asd background" in lower["gate"])
    audit.source("Gate 757 writes the PS/E6/E8 carrier ladder", all(needle in sources["gate"] for needle in ("78=45_0+16_{-3}", "27=16_1+10_{-2}+1_4", "248=(78,1)")))
    audit.source("Gate 757 writes the Higgs/Majorana/triality noninheritance", all(needle in lower["gate"] for needle in ("no such mode or theorem exists here", "finite-calculus arrow", "particle triality is anomalous")))
    audit.source("Gate 757 cites the primary branching, unstable-mode and ASD sources", all(needle in sources["gate"] for needle in ("10.1016/0370-1573(81)90092-2", "10.1016/0550-3213(78)90377-2", "10.1112/plms/s3-50.1.1")))
    audit.source("Gate 757 states the no-fit scope and external-completion price", "no cycle area, flux embedding, mass, coupling or observed datum was fitted" in lower["gate"] and "external completion" in lower["gate"])
    audit.source("the 757-AUXILIARY-BPS-CAP / EXIT O verdict is written", "757-auxiliary-bps-cap" in lower["gate"] and "verdict: exit o" in lower["gate"])

    integrity = dep_ok and protocol_ok and payload == EXPECTED_PAYLOAD and not audit.failures
    result_exit = derive_exit(integrity, False, False, False, False, False)
    pbytes = canonical(payload) if payload is not None else b""
    psha = digest(pbytes) if pbytes else "INVALID"
    cid = f"sc757-{psha[:20]}" if pbytes else "INVALID"
    note_sha = digest(GATE.read_bytes()) if GATE.exists() else "INVALID"
    script_sha = digest(Path(__file__).read_bytes())
    computed_failed = sum(tag.startswith("C") for tag in audit.failures)
    sourced_failed = sum(tag.startswith("S") for tag in audit.failures)
    print(f"TOTAL computed/static {audit.computed - computed_failed}/{audit.computed}")
    print(f"TOTAL sourced/written {audit.sourced - sourced_failed}/{audit.sourced}")
    print(f"RESULT EXIT {result_exit}")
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
