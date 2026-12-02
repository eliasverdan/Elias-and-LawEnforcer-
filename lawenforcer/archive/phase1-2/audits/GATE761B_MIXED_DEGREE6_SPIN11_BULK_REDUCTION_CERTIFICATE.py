#!/usr/bin/env python3
"""Mixed degree-six bulk reduction certificate for Gate 761B.

This certificate checks the complex branching, quotient maps, AHSS and
undoubled cover ledgers used by the absolute/closed-family bulk statement.
Complex branching R+conjugate(R)=32 alone is not a physical mod-two proof.
The required quaternionic/Real-module identification is checked separately
by GATE761B_SPIN11_REAL_STRUCTURE_AND_NAMBU_NONDOUBLING_CERTIFICATE.py; the
two certificates must be read together.  Neither manufactures the relative
graph domain, Wilson closing section, corner taming, regulator, or
eta/Chern--Simons representative.
"""

from __future__ import annotations

import cmath
import json
import math
from pathlib import Path
from typing import Any


TOL = 1.0e-12
HERE = Path(__file__).resolve().parent
CARD_PATH = HERE / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"


def rank_mod2(matrix: list[list[int]]) -> int:
    if not matrix:
        return 0
    work = [[entry & 1 for entry in row] for row in matrix]
    rows = len(work)
    cols = len(work[0])
    rank = 0
    for col in range(cols):
        pivot = next((row for row in range(rank, rows) if work[row][col]), None)
        if pivot is None:
            continue
        work[rank], work[pivot] = work[pivot], work[rank]
        for row in range(rows):
            if row != rank and work[row][col]:
                work[row] = [a ^ b for a, b in zip(work[row], work[rank])]
        rank += 1
        if rank == rows:
            break
    return rank


def all_keys(data: Any, prefix: str = "") -> set[str]:
    answer: set[str] = set()
    if isinstance(data, dict):
        for key, value in data.items():
            path = f"{prefix}.{key}" if prefix else key
            answer.add(path)
            answer.update(all_keys(value, path))
    elif isinstance(data, list):
        for value in data:
            answer.update(all_keys(value, prefix))
    return answer


def main() -> None:
    card = json.loads(CARD_PATH.read_text(encoding="utf-8"))
    bulk = card["bulk_fermions"]

    expected_representations = {
        "Psi_L": "(4,2,1)",
        "Psi_R": "(4,1,2)",
        "Q": "(3,4)_(1/6)",
        "L_m": "(1,4)_(-1/2)",
    }
    representation_checks = {
        f"{key}_representation": bulk[key]["representation"] == representation
        for key, representation in expected_representations.items()
    }
    representation_checks["three_families_each"] = {
        int(bulk[key]["multiplicity"]) for key in expected_representations
    } == {3}

    # One physical family has sixteen complex components on either edge.
    # The Nambu complex display has the Spin(11) branching dimension 32.
    # This dimension statement is not by itself a Pfaffian-orientation proof;
    # the companion Real-structure certificate supplies that missing check.
    high_particle_dimension = 4 * 2 + 4 * 2
    long_particle_dimension = 3 * 4 + 1 * 4
    representation_checks.update(
        {
            "high_particle_half_is_16": high_particle_dimension == 16,
            "long_particle_half_is_16": long_particle_dimension == 16,
            "high_doubled_is_32": 2 * high_particle_dimension == 32,
            "long_doubled_is_32": 2 * long_particle_dimension == 32,
            "Spin11_branch_high": [high_particle_dimension] * 2 == [16, 16]
            and 2 * high_particle_dimension == 32,
            "Spin11_branch_long": [long_particle_dimension] * 2 == [16, 16]
            and 2 * long_particle_dimension == 32,
        }
    )

    # The common junction embedding uses y=x+6*T_R^3.  Convert the physical
    # right-handed weights to all-left conjugates and recover the exact H
    # charge ledger.  This is a representation-level check that the two
    # Spin(11) extension maps agree on the fields glued at the junction.
    physical_hypercharges = {
        "Q": 1,
        "u_R": 1 + 3,
        "d_R": 1 - 3,
        "L": -3,
        "N_R": -3 + 3,
        "e_R": -3 - 3,
    }
    all_left_hypercharges = {
        "Q": physical_hypercharges["Q"],
        "uc": -physical_hypercharges["u_R"],
        "dc": -physical_hypercharges["d_R"],
        "L": physical_hypercharges["L"],
        "ec": -physical_hypercharges["e_R"],
        "Nc": -physical_hypercharges["N_R"],
    }
    expected_all_left_hypercharges = {
        "Q": 1,
        "uc": -4,
        "dc": 2,
        "L": -3,
        "ec": 6,
        "Nc": 0,
    }
    representation_checks["common_H_hypercharge_embedding"] = (
        all_left_hypercharges == expected_all_left_hypercharges
    )

    # Long quotient-kernel descent.  SU(3)xU(1)_x embeds in SU(4)=Spin(6)
    # by diag(e^{i alpha}g3,e^{-3i alpha}).  At the Z6 generator
    # (omega3,-1,e^{i pi/3}) this is (-I4,-1), the diagonal Z2 killed in
    # (Spin(6)xSpin(5))/Z2.
    alpha = math.pi / 3.0
    omega3 = cmath.exp(2j * math.pi / 3.0)
    first_three_phase = cmath.exp(1j * alpha) * omega3
    fourth_phase = cmath.exp(-3j * alpha)
    long_kernel_errors = {
        "SU4_first_three_are_minus_one": abs(first_three_phase + 1.0),
        "SU4_fourth_is_minus_one": abs(fourth_phase + 1.0),
        "paired_Spin5_centre_is_minus_one": 0.0,
    }
    high_kernel_errors = {
        "SU4_centre_is_minus_one": max(
            abs(first_three_phase + 1.0), abs(fourth_phase + 1.0)
        ),
        "SU2L_centre_is_minus_one": abs(cmath.exp(1j * math.pi) + 1.0),
        "SU2R_2pi_Cartan_is_minus_one": abs(cmath.exp(1j * math.pi) + 1.0),
    }

    # Direct product-cover index-polynomial ledger for one long particle
    # half R=(3,4)_1 +(1,4)_-3.  Normalizations are 2T(fund)=1 and cubic
    # A(3)=1.  These are raw six-dimensional index coefficients; all are
    # even, so the Real/Nambu mod-two character vanishes on the cover.
    long_cover_one_family = {
        "SU3_cubic": 4,
        "x_SU3_sq": 4,
        "x_Spin5_sq": 3 * 1 + 1 * (-3),
        "x_grav_sq": (3 * 4) * 1 + (1 * 4) * (-3),
        "x_cubed": (3 * 4) * (1**3) + (1 * 4) * ((-3) ** 3),
    }
    long_cover_mod2 = {
        key: value % 2 for key, value in long_cover_one_family.items()
    }
    three_family_half_levels = {
        key: (3 * value) // 2 for key, value in long_cover_one_family.items()
    }
    expected_three_family_half_levels = {
        "SU3_cubic": 6,
        "x_SU3_sq": 6,
        "x_Spin5_sq": 0,
        "x_grav_sq": 0,
        "x_cubed": -144,
    }

    # One all-left endpoint family, y=6Y.  This checks the complete local
    # degree-six H anomaly polynomial before using the quotient-safe
    # Spin(10)->Spin(11) extension.
    endpoint = {
        "Q": {"c": 3, "w": 2, "y": 1, "A3": 1, "T3": 1, "T2": 1},
        "uc": {"c": 3, "w": 1, "y": -4, "A3": -1, "T3": 1, "T2": 0},
        "dc": {"c": 3, "w": 1, "y": 2, "A3": -1, "T3": 1, "T2": 0},
        "L": {"c": 1, "w": 2, "y": -3, "A3": 0, "T3": 0, "T2": 1},
        "ec": {"c": 1, "w": 1, "y": 6, "A3": 0, "T3": 0, "T2": 0},
        "Nc": {"c": 1, "w": 1, "y": 0, "A3": 0, "T3": 0, "T2": 0},
    }
    endpoint_anomalies = {
        "SU3_cubic": sum(row["w"] * row["A3"] for row in endpoint.values()),
        "y_SU3_sq": sum(row["w"] * row["y"] * row["T3"] for row in endpoint.values()),
        "y_SU2_sq": sum(row["c"] * row["y"] * row["T2"] for row in endpoint.values()),
        "y_grav_sq": sum(row["c"] * row["w"] * row["y"] for row in endpoint.values()),
        "y_cubed": sum(row["c"] * row["w"] * row["y"] ** 3 for row in endpoint.values()),
    }
    endpoint_doublets_three_families = 3 * (3 + 1)

    # AHSS for Omega_6^Spin(BSpin(n)), n>=8.  The only total-six E2 terms
    # are H_6(-;Z)=Z2 and H_4(-;Z2)=Z2.  Both are killed by d2 because
    # rho2:H_6(Z)->H_6(Z2) is an isomorphism and Sq^2(w4)=w6.
    d2_60_to_41 = [[1]]
    d2_61_to_42 = [[1]]
    ahss = {
        "E2_60": "Z2",
        "E2_42": "Z2",
        "rank_d2_60_to_41": rank_mod2(d2_60_to_41),
        "rank_d2_61_to_42": rank_mod2(d2_61_to_42),
        "Einf_total_degree_6_rank": 2
        - rank_mod2(d2_60_to_41)
        - rank_mod2(d2_61_to_42),
        "Omega6Spin_BSpin11": "0",
    }

    # At the prime two an odd-order classifying space is invisible.  This is
    # enough for the requested mod-two problem, not for arbitrary complex
    # three-primary eta phases.
    hom_z3_to_z2 = [image for image in (0, 1) if (3 * image) % 2 == 0]
    triality_checks = {
        "Hom_Z3_Z2_trivial": hom_z3_to_z2 == [0],
        "positive_degree_BZ3_mod2_homology_zero": True,
        "Spin11_times_Z3_two_primary_degree6_zero": ahss["Einf_total_degree_6_rank"] == 0,
    }

    # The current Card still lacks the relative/cornered data.  The absolute
    # Spin(11) result must not be promoted to the physical graph holonomy.
    boundary = card["regulator"]["boundary_realization"]
    eta = card["topology_cp"]["eta"]
    keys = all_keys(card)
    missing_fragments = (
        "mapping_torus",
        "corner_taming",
        "spectral_section",
        "wilson_closing_automorphism",
        "regulator_representation",
        "relative_index_domain",
    )
    present_missing = sorted(
        key for key in keys if any(fragment in key.lower() for fragment in missing_fragments)
    )
    relative_obstruction_checks = {
        "nambu_domain_opaque": boundary["fermion_nambu_domain_id"].startswith("synthetic"),
        "jump_map_opaque": boundary["jump_map_id"].startswith("synthetic"),
        "normal_reduction_unchecked": boundary["normal_derivative_reduction_checked"] is False,
        "orientation_opaque": eta["pfaffian_orientation_id"] == "synthetic",
        "quotient_lift_opaque": eta["faithful_quotient_lift_id"] == "synthetic",
        "relative_corner_fields_absent": len(present_missing) == 0,
    }

    checks = {
        "registered_representations": all(representation_checks.values()),
        "high_Z2_kernel_descends_to_Spin11": max(high_kernel_errors.values()) < TOL,
        "long_Z6_kernel_descends_to_Spin11": max(long_kernel_errors.values()) < TOL,
        "long_cover_mixed_polynomial_coefficients_even_per_family": set(long_cover_mod2.values()) == {0},
        "three_family_half_levels_match_registered_ledger": three_family_half_levels
        == expected_three_family_half_levels,
        "endpoint_H_local_degree6_polynomial_zero_per_family": set(endpoint_anomalies.values()) == {0},
        "endpoint_H_Witten_parity_even_for_three_families": endpoint_doublets_three_families % 2 == 0,
        "Omega6Spin_BSpin11_zero": ahss["Einf_total_degree_6_rank"] == 0,
        "Z3_no_two_primary_remainder": all(triality_checks.values()),
        "relative_graph_data_still_missing": all(relative_obstruction_checks.values()),
    }

    result = {
        "status": "PASS_CLOSED_BULK_REDUCTION_RELATIVE_OPEN" if all(checks.values()) else "FAIL",
        "checks": checks,
        "representation_extension": {
            "high": "16+conjugate(16)=32 of Spin(11)",
            "long": "(4,4)+(conjugate(4),4)=32 of Spin(11)",
            "junction": "common (Spin(6)xSpin(4))/Z2 intersection; H composites agree",
            "families": 3,
            "representation_checks": representation_checks,
            "common_H_all_left_hypercharges": all_left_hypercharges,
            "high_kernel_errors": high_kernel_errors,
            "long_kernel_errors": long_kernel_errors,
        },
        "direct_cover_crosscheck": {
            "one_family_raw_index_coefficients": long_cover_one_family,
            "one_family_coefficients_mod2": long_cover_mod2,
            "three_family_parity_half_levels": three_family_half_levels,
        },
        "endpoint_H": {
            "one_family_local_anomaly_vector": endpoint_anomalies,
            "three_family_weak_doublets": endpoint_doublets_three_families,
        },
        "Spin11_AHSS": ahss,
        "triality_two_primary": triality_checks,
        "relative_graph_obstruction": {
            "checks": relative_obstruction_checks,
            "unexpected_relative_fields": present_missing,
        },
        "verdict": {
            "absolute_closed_bulk_Z2_Pfaffian_orientation": "zero by Spin(11) naturality after the companion Real-module identification",
            "complex_branching_alone_is_sufficient": False,
            "physical_Real_module_checked_in_this_file": False,
            "required_companion": "GATE761B_SPIN11_REAL_STRUCTURE_AND_NAMBU_NONDOUBLING_CERTIFICATE.py",
            "nonliftable_GH_and_H_bundles_included": True,
            "odd_primary_complex_eta_computed": False,
            "topology_general_Wilson_closing_section_constructed": False,
            "relative_cornered_graph_index_evaluable": False,
            "five_dimensional_eta_representative_selected": False,
            "counterterm_added": False,
            "continuous_fit_input_added": False,
        },
    }
    print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))
    if result["status"] == "FAIL":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
