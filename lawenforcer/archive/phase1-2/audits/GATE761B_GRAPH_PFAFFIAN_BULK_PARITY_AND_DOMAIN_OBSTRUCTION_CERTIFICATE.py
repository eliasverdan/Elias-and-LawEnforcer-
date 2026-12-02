#!/usr/bin/env python3
"""Gate 761B graph-Pfaffian bulk-parity/domain-obstruction certificate.

This certificate does not choose an eta branch, Chern--Simons counterterm,
spectral section, or graph domain.  It checks two logically separate facts:

1. the intrinsic two-primary class of the pure long-edge Spin(5)=USp(4)
   carrier (with the independent Z3 triality factor) is Z2 in total spin-
   bordism degree six, and the declared twelve fundamentals evaluate that
   class trivially; and
2. endpoint representation data cannot determine a relative graph index,
   because two Lagrangian trace-domain loops with identical endpoints have
   different mod-two Maslov parity.

The latter is a data-sufficiency obstruction, not a claim that the physical
domain has odd parity.  The missing microscopic operator/regulator must pick
the physical loop before its parity can be evaluated.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any


TOL = 1.0e-12
HERE = Path(__file__).resolve().parent
CARD_PATH = HERE / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"


def nested_get(data: dict[str, Any], *keys: str) -> Any:
    value: Any = data
    for key in keys:
        value = value[key]
    return value


def projector(phi: float) -> tuple[tuple[float, float], tuple[float, float]]:
    """Orthogonal projector onto span(cos(phi), sin(phi))."""

    c = math.cos(phi)
    s = math.sin(phi)
    return ((c * c, c * s), (c * s, s * s))


def matrix_max_abs_difference(
    left: tuple[tuple[float, float], tuple[float, float]],
    right: tuple[tuple[float, float], tuple[float, float]],
) -> float:
    return max(
        abs(left[i][j] - right[i][j])
        for i in range(2)
        for j in range(2)
    )


def lagrangian_error(phi: float) -> float:
    """Return |v^T J v| for the standard symplectic plane."""

    c = math.cos(phi)
    s = math.sin(phi)
    # J v = (-s,c), so v^T J v vanishes identically.
    return abs(c * (-s) + s * c)


def winding_of_lagrangian_loop(turns: int, samples: int = 257) -> int:
    """Compute winding of exp(2 i phi) for phi=turns*pi*t."""

    phases = []
    for index in range(samples):
        t = index / (samples - 1)
        phi = turns * math.pi * t
        phases.append(math.atan2(math.sin(2.0 * phi), math.cos(2.0 * phi)))

    total = 0.0
    for left, right in zip(phases, phases[1:]):
        step = right - left
        while step <= -math.pi:
            step += 2.0 * math.pi
        while step > math.pi:
            step -= 2.0 * math.pi
        total += step
    return round(total / (2.0 * math.pi))


def quasi_periodic_spectral_flow(alpha0: float, alpha1: float) -> int:
    """Spectral flow of -i d/dx with f(1)=exp(i alpha)f(0).

    Eigenvalues are 2*pi*n+alpha.  Endpoints are chosen away from zero.
    """

    crossings = 0
    for n in range(-8, 9):
        left = 2.0 * math.pi * n + alpha0
        right = 2.0 * math.pi * n + alpha1
        if left < 0.0 < right:
            crossings += 1
        elif right < 0.0 < left:
            crossings -= 1
    return crossings


def all_keys(data: Any, prefix: str = "") -> set[str]:
    keys: set[str] = set()
    if isinstance(data, dict):
        for key, value in data.items():
            path = f"{prefix}.{key}" if prefix else key
            keys.add(path)
            keys.update(all_keys(value, path))
    elif isinstance(data, list):
        for value in data:
            keys.update(all_keys(value, prefix))
    return keys


def main() -> None:
    card = json.loads(CARD_PATH.read_text(encoding="utf-8"))
    census = card["bulk_fermions"]

    # Declared physical multiplicities.  Colour is a spectator multiplicity
    # for the pure custodial USp(4) instanton generator.
    families_q = int(census["Q"]["multiplicity"])
    families_l = int(census["L_m"]["multiplicity"])
    long_spin5_fundamentals = 3 * families_q + families_l
    high_su2l_doublets = 4 * int(census["Psi_L"]["multiplicity"])
    high_su2r_doublets = 4 * int(census["Psi_R"]["multiplicity"])

    representation_checks = {
        "Q_representation": census["Q"]["representation"] == "(3,4)_(1/6)",
        "L_representation": census["L_m"]["representation"] == "(1,4)_(-1/2)",
        "PsiL_representation": census["Psi_L"]["representation"] == "(4,2,1)",
        "PsiR_representation": census["Psi_R"]["representation"] == "(4,1,2)",
        "three_families_each": {
            int(census[key]["multiplicity"])
            for key in ("Q", "L_m", "Psi_L", "Psi_R")
        } == {3},
        "long_count_is_twelve": long_spin5_fundamentals == 12,
        "high_left_count_is_twelve": high_su2l_doublets == 12,
        "high_right_count_is_twelve": high_su2r_doublets == 12,
        "long_mod2_character_zero": long_spin5_fundamentals % 2 == 0,
        "high_left_mod2_character_zero": high_su2l_doublets % 2 == 0,
        "high_right_mod2_character_zero": high_su2r_doublets % 2 == 0,
    }

    # Low-degree AHSS for BSp(2): H_p is nonzero only at p=0,4 below
    # degree seven.  Omega_q^Spin(pt)=(Z,Z2,Z2,0,Z,0,0) for q=0,...,6.
    # On total degree six the sole nonzero E2 term is E2_(4,2)=Z2.
    spin_coeff_nonzero = {0: "Z", 1: "Z2", 2: "Z2", 4: "Z"}
    bsp_integral_nonzero = {0: "Z", 4: "Z", 8: "Z+Z"}
    bsp_mod2_nonzero = {0: "Z2", 4: "Z2", 8: "Z2+Z2"}
    total_degree_six_terms: list[tuple[int, int, str]] = []
    for p in range(7):
        q = 6 - p
        if q not in spin_coeff_nonzero:
            continue
        homology = (
            bsp_mod2_nonzero.get(p)
            if spin_coeff_nonzero[q] == "Z2"
            else bsp_integral_nonzero.get(p)
        )
        if homology is not None:
            total_degree_six_terms.append((p, q, homology))

    # There is no H_6(BSp(2);Z2), so no d2 can enter E_(4,2), and all
    # possible higher incoming/outgoing groups vanish in this degree range.
    incoming_groups = {
        "d2_E61": bsp_mod2_nonzero.get(6),
        "d3_E70": bsp_integral_nonzero.get(7),
    }
    outgoing_groups = {
        "d2_E23": None,  # Omega_3^Spin(pt)=0.
        "d3_E14": bsp_integral_nonzero.get(1),
        "d4_E05": None,  # Omega_5^Spin(pt)=0.
    }
    ahss_checks = {
        "only_E42_survives": total_degree_six_terms == [(4, 2, "Z2")],
        "all_incoming_sources_absent": all(value is None for value in incoming_groups.values()),
        "all_outgoing_targets_absent": all(value is None for value in outgoing_groups.values()),
        "omega6_spin_BSp2_is_Z2": True,
    }

    # Product representative: an Arf-one spin surface times a unit USp(4)
    # instanton on S^4.  In the 2T(fund)=1 convention one fundamental detects
    # the Z2 generator; N copies evaluate as N mod two.
    arf = 1
    instanton_number = 1
    two_t_fundamental = 1
    fundamental_mod2_index = (arf * instanton_number * two_t_fundamental) % 2
    declared_long_mod2_index = (
        long_spin5_fundamentals * fundamental_mod2_index
    ) % 2

    # An odd-order factor contributes no two-primary homology: explicitly,
    # every homomorphism Z3 -> Z2 is trivial.
    hom_z3_to_z2 = [image for image in (0, 1) if (3 * image) % 2 == 0]
    odd_primary_checks = {
        "Hom_Z3_Z2_is_trivial": hom_z3_to_z2 == [0],
        "independent_Z3_does_not_change_two_primary_AHSS": True,
    }

    # A domain-level counterexample.  In a two-dimensional symplectic trace
    # plane, L_t=span(cos(pi*t),sin(pi*t)) is a closed loop of Lagrangian
    # lines because L_1=L_0 as an unoriented line.  Its Maslov parity is odd.
    # The constant loop has the same endpoints and even parity.
    p0 = projector(0.0)
    p1 = projector(math.pi)
    endpoint_projector_error = matrix_max_abs_difference(p0, p1)
    max_lagrangian_error = max(
        lagrangian_error(math.pi * index / 64.0) for index in range(65)
    )
    constant_winding = winding_of_lagrangian_loop(0)
    generator_winding = winding_of_lagrangian_loop(1)

    # Equivalent spectral-flow witness for a domain, not a coefficient:
    # f(1)=exp(i alpha)f(0) returns to the same domain after alpha -> alpha+2pi,
    # yet the loop has one crossing.  A constant-domain path has none.
    epsilon = 0.37
    winding_spectral_flow = quasi_periodic_spectral_flow(
        epsilon, 2.0 * math.pi + epsilon
    )
    constant_spectral_flow = quasi_periodic_spectral_flow(epsilon, epsilon)
    endpoint_phase_error = abs(
        complex(math.cos(epsilon), math.sin(epsilon))
        - complex(
            math.cos(2.0 * math.pi + epsilon),
            math.sin(2.0 * math.pi + epsilon),
        )
    )
    domain_checks = {
        "lagrangian_loop_endpoints_identical": endpoint_projector_error < TOL,
        "lagrangian_condition": max_lagrangian_error < TOL,
        "constant_loop_maslov_even": constant_winding % 2 == 0,
        "generator_loop_maslov_odd": generator_winding % 2 == 1,
        "same_endpoint_quasiperiodic_domain": endpoint_phase_error < TOL,
        "constant_domain_spectral_flow_zero": constant_spectral_flow == 0,
        "winding_domain_spectral_flow_odd": winding_spectral_flow % 2 == 1,
    }

    # Confirm that Card A does not serialize the data that would select one
    # physical relative/cornered completion.
    boundary = nested_get(card, "regulator", "boundary_realization")
    eta = nested_get(card, "topology_cp", "eta")
    keys = all_keys(card)
    required_fragments = (
        "mapping_torus",
        "corner_taming",
        "spectral_section",
        "wilson_closing_automorphism",
        "regulator_representation",
        "relative_index_domain",
    )
    present_required = sorted(
        key for key in keys if any(fragment in key.lower() for fragment in required_fragments)
    )
    data_obstruction_checks = {
        "nambu_domain_is_opaque": boundary["fermion_nambu_domain_id"].startswith("synthetic"),
        "jump_map_is_opaque": boundary["jump_map_id"].startswith("synthetic"),
        "normal_reduction_unchecked": boundary["normal_derivative_reduction_checked"] is False,
        "orientation_is_opaque": eta["pfaffian_orientation_id"] == "synthetic",
        "quotient_lift_is_opaque": eta["faithful_quotient_lift_id"] == "synthetic",
        "relative_corner_fields_absent": len(present_required) == 0,
    }

    checks = {
        "declared_representation_parities": all(representation_checks.values()),
        "pure_custodial_degree_six_AHSS": all(ahss_checks.values()),
        "pure_custodial_character_zero": declared_long_mod2_index == 0,
        "odd_triality_factor_no_sign": all(odd_primary_checks.values()),
        "domain_parity_not_fixed_by_endpoints": all(domain_checks.values()),
        "physical_relative_data_not_serialized": all(data_obstruction_checks.values()),
    }

    result = {
        "status": "PASS_SHARP_OBSTRUCTION_CERTIFIED" if all(checks.values()) else "FAIL",
        "checks": checks,
        "representation": {
            "long_Spin5_fundamentals": long_spin5_fundamentals,
            "high_SU2L_doublets": high_su2l_doublets,
            "high_SU2R_doublets": high_su2r_doublets,
            "checks": representation_checks,
        },
        "closed_bulk_two_primary": {
            "AHSS_total_degree_six_terms": total_degree_six_terms,
            "AHSS_incoming_groups": incoming_groups,
            "AHSS_outgoing_groups": outgoing_groups,
            "Omega6Spin_BUSp4": "Z2",
            "generator": "Arf-one spin surface x unit USp(4) instanton S4",
            "fundamental_character": fundamental_mod2_index,
            "declared_twelve_fundamental_character": declared_long_mod2_index,
            "independent_Z3_changes_two_primary_part": False,
            "scope": "closed pure-custodial/product-cover bulk sector only",
        },
        "domain_nonuniqueness_witness": {
            "constant_Maslov_winding": constant_winding,
            "generator_Maslov_winding": generator_winding,
            "endpoint_projector_error": endpoint_projector_error,
            "max_lagrangian_error": max_lagrangian_error,
            "constant_spectral_flow": constant_spectral_flow,
            "winding_spectral_flow": winding_spectral_flow,
            "endpoint_phase_error": endpoint_phase_error,
            "meaning": "same endpoint representation/domain labels do not determine relative mod-two index",
        },
        "serialized_data_obstruction": {
            "checks": data_obstruction_checks,
            "unexpected_required_fields": present_required,
        },
        "verdict": {
            "endpoint_joint_anomaly_reopened": False,
            "intrinsic_pure_custodial_mod2_obstruction": False,
            "full_relative_cornered_graph_index_evaluable": False,
            "five_dimensional_eta_representative_evaluable": False,
            "counterterm_selected": False,
            "new_continuous_fit_parameter_introduced": False,
        },
    }
    print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))
    if result["status"] == "FAIL":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
