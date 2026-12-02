#!/usr/bin/env python3
"""Check that status repairs preserve rerun diagnostics and reject proof inflation.

Compares actual regenerated numerical results with the pre-edit snapshots.
This validates the repair, not the analytical claims those diagnostics cannot
prove. No Card values or theorem hypotheses are changed.
"""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
BEFORE = ROOT / "tmp/whole_construction_repair_2026-09-07/algebra_certificates"
NUMBERS_CHECKED = 0
MAX_ABSOLUTE_DIFFERENCE = 0.0


def compare(a, b, path="root"):
    global NUMBERS_CHECKED, MAX_ABSOLUTE_DIFFERENCE
    if isinstance(a, dict):
        assert set(a) == set(b), (path, "keys changed")
        for key in a:
            compare(a[key], b[key], f"{path}.{key}")
    elif isinstance(a, list):
        assert len(a) == len(b), (path, "length changed")
        for i, (x, y) in enumerate(zip(a, b)):
            compare(x, y, f"{path}[{i}]")
    elif isinstance(a, (int, float)) and not isinstance(a, bool):
        assert math.isfinite(a) and math.isfinite(b), path
        assert math.isclose(a, b, rel_tol=1e-10, abs_tol=1e-12), (path, a, b)
        NUMBERS_CHECKED += 1
        MAX_ABSOLUTE_DIFFERENCE = max(MAX_ABSOLUTE_DIFFERENCE, abs(a - b))
    else:
        assert a == b, (path, a, b)


def read_pair(stem):
    name = stem + "_RESULT.json"
    return json.loads((BEFORE / name).read_text(encoding="utf-8")), json.loads((HERE / name).read_text(encoding="utf-8"))


def check_status_and_hashes(result):
    assert result["schema_version"] == 2
    assert result["analytical_status"] == "NOT_CERTIFIED"
    assert result["diagnostics_passed"] is True
    assert result["result"].startswith("DIAGNOSTICS_PASS__")
    assert "NOT_CERTIFIED" in result["result"]
    assert not result["result"].startswith(("PASS", "CERTIFIED"))
    assert result["unresolved_proof_obligations"]
    for name, expected in result["hashes"].items():
        actual = hashlib.sha256((HERE / name).read_bytes()).hexdigest().upper()
        assert actual == expected, (name, "hash mismatch")


def main():
    old_uv, uv = read_pair("GATE761B_V2_FERMION_RELATIVE_DETERMINANT_UV_IR_CONTRACT")
    old_w, w = read_pair("GATE761B_V2_LARGE_W_FERMION_RESPONSE_HYPOTHESES")
    for result in (uv, w):
        check_status_and_hashes(result)

    compare(old_uv["transcription_check_relative_error"], uv["transcription_check_relative_error"])
    for key in ("grid_q", "angles", "abs_R_times_exp_2qL", "large_q_log_slope_max_over_angles", "expected_slope"):
        compare(old_uv["ultraviolet"][key], uv["ultraviolet"][key], key)
    compare(old_uv["ultraviolet"]["sup_constants_C_m"], uv["ultraviolet"]["sample_maxima_C_m"])
    compare(old_uv["ultraviolet"]["explicit_tail_bound_q_ge_8"]["value"], uv["ultraviolet"]["sample_envelope_tail_extrapolation_q_ge_8"]["value"])
    compare(old_uv["infrared"]["log_slopes"], uv["infrared"]["log_slopes"])
    compare(old_uv["zero_set_inputs"], uv["zero_set_inputs"])
    assert uv["contract"]["regulator_independence_certified"] is False
    assert uv["ultraviolet"]["continuous_domain_bound_certified"] is False
    assert uv["ultraviolet"]["sample_envelope_tail_extrapolation_q_ge_8"]["is_certified_bound"] is False
    assert "explicit_tail_bound_q_ge_8" not in uv["ultraviolet"]
    assert "sup_constants_C_m" not in uv["ultraviolet"]
    assert uv["infrared"]["asymptotic_remainder_certified"] is False

    for key in ("W_values", "limit_proxy_W", "base_card_recovery_error"):
        compare(old_w["family"][key], w["family"][key], key)
    compare(old_w["H2_passivity"]["minimum_high_response_eigenvalue_over_family_and_grid"],
            w["H2_passivity"]["minimum_bare_high_response_eigenvalue_over_sample_grid"])
    for old_row, row in zip(old_w["H3_quantified_limit"]["rows"], w["H3_quantified_limit"]["rows"]):
        for key in ("W", "s", "window_q_max"):
            compare(old_row[key], row[key], key)
        compare(old_row["sup_norm_diff_times_W_over_W0_over_1_plus_q"],
                row["sample_max_norm_diff_to_finite_proxy_times_W_over_W0_over_1_plus_q"])
    compare(old_w["H4_long_return"]["sup_norm_times_exp_2q_over_grid_j_le_2"],
            w["H4_long_return"]["sample_max_scaled_finite_difference_norm_j_le_2"])
    compare(old_w["H4_long_return"]["rows"], w["H4_long_return"]["rows"][::6])
    for W, old_row in old_w["per_W"].items():
        row = w["per_W"][W]
        for old_key, new_key in (
            ("s", "s"),
            ("high_response_min_eigenvalue", "sampled_bare_high_response_min_eigenvalue"),
            ("origin_nullity_at_1e-10", "near_origin_numerical_nullity"),
            ("light_mass_ratios_over_theta2", "finite_difference_light_mass_ratios_over_theta2"),
        ):
            compare(old_row[old_key], row[new_key], f"{W}.{new_key}")
    for W, old_angles in old_w["lepton_relative_integrals"]["by_W"].items():
        for theta, old_row in old_angles.items():
            row = w["lepton_relative_integrals"]["by_W"][W][theta]
            for old_key, new_key in (("order8", "order8"), ("order16", "order16"),
                                     ("nested_difference", "order_difference"),
                                     ("abs_integrand_mass", "sampled_abs_integrand_mass")):
                compare(old_row[old_key], row[new_key], f"{W}.{theta}.{new_key}")
    compare(old_w["lepton_relative_integrals"]["W_convergence"],
            w["lepton_relative_integrals"]["sampled_W_convergence_diagnostics"])
    assert w["family"]["limit_proxy_error_certified"] is False
    assert w["H2_passivity"]["status"] == "OPEN_FOR_COMPLETE_REDUCED_RESPONSE"
    for key in ("H3_quantified_limit", "H4_long_return"):
        assert w[key]["status"] == "NOT_CERTIFIED"
        assert "pass" not in w[key]
    for key in ("quadrature_error_certified", "omitted_tail_certified", "continuous_W_convergence_certified"):
        assert w["lepton_relative_integrals"][key] is False
    assert w["lepton_relative_integrals"]["q_cutoff"] == 24.0
    print(json.dumps({"result": "PASS_REPAIR_VALIDATION__NO_UNIFORM_THEOREM_CERTIFIED",
                      "numeric_values_compared": NUMBERS_CHECKED,
                      "max_absolute_before_after_difference": MAX_ABSOLUTE_DIFFERENCE,
                      "uv_result": uv["result"], "large_W_result": w["result"]}, indent=2))


if __name__ == "__main__":
    main()
