#!/usr/bin/env python3
"""Run the complete certificate suite of "The finite geometry of the Standard
Model from the bundle of Lorentzian metrics" and verify every audit count.

Usage:    python run_all_certificates.py
Requires: Python 3.11+, numpy, scipy, sympy, mpmath (pinned versions in
          requirements.txt).
Expected: 38 certificates, 520 counted checks, 12 declared inputs, all
          passing (exit code 0). Wall clock is dominated by SC331
          (~5-10 min) and SC334 (~2-4 min). All stochastic scripts use
          fixed seeds; results are BLAS-thread-count independent (set
          OPENBLAS_NUM_THREADS=1 for strict run-to-run determinism of
          timings). The runner invokes scripts with `python -u` because
          the Windows Store Python build can crash at interpreter teardown
          when stdout is a fully buffered pipe -- after all checks pass.

Output lines in each certificate:
  [PASS]/[FAIL] or PASS/FAIL  -- counted verification checks;
  [INPUT]                     -- declared external assumptions (paper
                                 inputs (I1)-(I7); NOT counted as checks);
  [NOTE]                      -- uncounted commentary/cross-references.

The runner writes certificates_manifest.json: per-script sha256, counts,
method class, wall time, and return code, plus the sha256 of the declared
EXTERNAL_INPUTS block of SC302 (paper input I2 provenance).

A configurable per-script timeout (seconds) can be set via the environment
variable CERT_TIMEOUT (default 1800).
"""
import hashlib
import json
import os
import platform
import re
import subprocess
import sys
import time

# name: (counted checks, declared inputs)
EXPECTED = {
    "287_finite_ko6_triple_kinematics.py": (17, 0),
    "289_poincare_orientability_majorana_gate.py": (18, 0),
    "290_finite_one_form_majorana_fluctuation.py": (13, 0),
    "291_three_generation_finite_triple.py": (22, 0),
    "292_product_spectral_action_equivalence.py": (23, 0),
    "294_parent_pati_salam_equivalence.py": (21, 0),
    "298_holonomy_envelope_ps_algebra.py": (16, 0),
    "299_majorana_closed_orbit_selector.py": (20, 0),
    "300_basis_independent_majorana_equalizer.py": (16, 0),
    "301_majorana_activation_no_go.py": (32, 0),
    "302_full_tangential_majorana_crossing_gate.py": (43, 12),
    "320_cone_esa.py": (13, 0),
    "321_ko_anomaly.py": (17, 0),
    "322_generations.py": (8, 0),
    "323_vacuum.py": (11, 0),
    "324_texture_bridge.py": (9, 0),
    "325_ps_vacuum.py": (5, 0),
    "326_lift_fork.py": (5, 0),
    "327_theta13_relation.py": (5, 0),
    "328_ko_signature.py": (6, 0),
    "329_ghp_reality_equivalence.py": (6, 0),
    "330_equivariant_eta_ledger.py": (7, 0),
    "331_gauge_completed_alignment.py": (7, 0),
    "332_pd_repair_scan.py": (6, 0),
    "333_spectral_shadow_test.py": (6, 0),
    "334_committed_normalization_closure.py": (3, 0),
    "335_sigma_boundary_weld.py": (7, 0),
    "336_regular_family_forcing.py": (7, 0),
    "337_chain_relative_duality.py": (6, 0),
    "348_order_zero_cartan_split_gate.py": (10, 0),
    "349_kinematic_intertwiner_gate.py": (8, 0),
    "350_branch_selection_classification.py": (6, 0),
    "351_sector_assignment_classification.py": (7, 0),
    "352_real_ko_dressing.py": (6, 0),
    "396_cover_pushforward_identification.py": (9, 0),
    "400_orbifold_root_divisor_rigidity.py": (24, 0),
    "401_spectral_triplet_three_gate_closure.py": (35, 0),
    "402_hom_line_one_loop_effective_potential.py": (40, 0),
}

# primary verification method per certificate (typed taxonomy; per-check
# detail for mixed scripts is described in the paper's Appendix A)
METHOD = {
    "287_finite_ko6_triple_kinematics.py": "symbolic-exact + one float SVD",
    "289_poincare_orientability_majorana_gate.py": "float linear algebra + one symbolic identity",
    "290_finite_one_form_majorana_fluctuation.py": "float linear algebra",
    "291_three_generation_finite_triple.py": "float linear algebra",
    "292_product_spectral_action_equivalence.py": "exact arithmetic + float linear algebra",
    "294_parent_pati_salam_equivalence.py": "float linear algebra",
    "298_holonomy_envelope_ps_algebra.py": "float linear algebra (algebra closures)",
    "299_majorana_closed_orbit_selector.py": "exact arithmetic + float linear algebra",
    "300_basis_independent_majorana_equalizer.py": "exact arithmetic + float linear algebra",
    "301_majorana_activation_no_go.py": "exact arithmetic + float linear algebra",
    "302_full_tangential_majorana_crossing_gate.py": "float linear algebra + declared inputs",
    "320_cone_esa.py": "symbolic (sympy) + numeric",
    "321_ko_anomaly.py": "exact rational + symbolic",
    "322_generations.py": "integer-rounded float linear algebra",
    "323_vacuum.py": "float minimization cross-checked by exact rational layer (W8)",
    "324_texture_bridge.py": "symbolic + numeric",
    "325_ps_vacuum.py": "float",
    "326_lift_fork.py": "float",
    "327_theta13_relation.py": "exact rational + float ensemble",
    "328_ko_signature.py": "exact residue arithmetic + explicit intertwiners",
    "329_ghp_reality_equivalence.py": "float linear algebra",
    "330_equivariant_eta_ledger.py": "exact rational (Hurwitz continuation) + float validation",
    "331_gauge_completed_alignment.py": "NUMERICAL OPTIMIZATION (seeded)",
    "332_pd_repair_scan.py": "integer-rounded float linear algebra",
    "333_spectral_shadow_test.py": "NUMERICAL QUADRATURE (seeded)",
    "334_committed_normalization_closure.py": "NUMERICAL OPTIMIZATION (seeded)",
    "335_sigma_boundary_weld.py": "symbolic + exact interval arithmetic",
    "336_regular_family_forcing.py": "exact rational",
    "337_chain_relative_duality.py": "exact integer linear algebra",
    "348_order_zero_cartan_split_gate.py": "float linear algebra (algebra closures)",
    "349_kinematic_intertwiner_gate.py": "float linear algebra",
    "350_branch_selection_classification.py": "exact residue arithmetic + explicit intertwiners",
    "351_sector_assignment_classification.py": "exact exhaustive bitmask scans + float brackets",
    "352_real_ko_dressing.py": "float linear algebra (exact integer pairings)",
    "396_cover_pushforward_identification.py": "exact finite-group characters + seeded finite matrices",
    "400_orbifold_root_divisor_rigidity.py": "exact E8 root and chamber enumeration",
    "401_spectral_triplet_three_gate_closure.py": "exact finite algebra + seeded resolvent bounds",
    "402_hom_line_one_loop_effective_potential.py": "closed one-loop formulas + float spectral checks",
}

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = os.path.join(HERE, "../phase1-2/scripts")
TIMEOUT = int(os.environ.get("CERT_TIMEOUT", "1800"))

TOTAL_CHECKS = sum(c for c, _ in EXPECTED.values())
TOTAL_INPUTS = sum(i for _, i in EXPECTED.values())


def counts(out):
    lines = out.splitlines()
    p = sum(1 for l in lines if re.match(r"^\s*(\[PASS\]|PASS\b)", l))
    f = sum(1 for l in lines if re.match(r"^\s*(\[FAIL\]|FAIL\b)", l))
    i = sum(1 for l in lines if re.match(r"^\s*\[INPUT\]", l))
    n = sum(1 for l in lines if re.match(r"^\s*\[NOTE\]", l))
    return p, f, i, n


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        h.update(fh.read())
    return h.hexdigest()


def sc302_inputs_hash():
    path = os.path.join(SCRIPTS, "302_full_tangential_majorana_crossing_gate.py")
    text = open(path, "r", encoding="utf-8").read()
    m = re.search(r"EXTERNAL_INPUTS\s*=\s*\{.*?\n\}", text, re.DOTALL)
    if not m:
        return None
    return hashlib.sha256(m.group(0).encode("utf-8")).hexdigest()


def main():
    total, ok_all = 0, True
    manifest = {"suite": {
        "paper": "The finite geometry of the Standard Model from the bundle"
                 " of Lorentzian metrics",
        "certificates": len(EXPECTED),
        "expected_checks": TOTAL_CHECKS,
        "expected_declared_inputs": TOTAL_INPUTS,
        "python": sys.version,
        "platform": platform.platform(),
        "declared_inputs_block_sha256_sc302": sc302_inputs_hash(),
        "declared_inputs_provenance": "paper input (I2), Appendix B",
    }, "../phase1-2/scripts": []}
    # The Windows Store Python build sporadically dies with an access
    # violation (0xC0000005) in a subprocess even though every check has
    # passed and the same script is clean standalone; retry that one
    # failure signature (never a genuine [FAIL]) a bounded number of times
    # and record the attempts in the manifest.
    CRASH_CODES = {3221225477, -1073741819, -11}
    for name, (exp_c, exp_i) in EXPECTED.items():
        path = os.path.join(SCRIPTS, name)
        attempts = 0
        while True:
            attempts += 1
            t0 = time.time()
            r = subprocess.run([sys.executable, "-u", path],
                               capture_output=True, text=True,
                               timeout=TIMEOUT, cwd=SCRIPTS)
            dt = time.time() - t0
            p, f, i, nnotes = counts(r.stdout + r.stderr)
            if (r.returncode in CRASH_CODES and f == 0 and attempts < 3):
                print(f"{name:52s} interpreter crash rc={r.returncode}"
                      f" (attempt {attempts}) -- retrying")
                continue
            break
        ok = (r.returncode == 0 and f == 0 and p == exp_c and i == exp_i)
        ok_all &= ok
        total += p
        manifest["../phase1-2/scripts"].append({
            "file": name, "sha256": sha256_file(path),
            "expected_checks": exp_c, "passes": p, "fails": f,
            "declared_inputs": i, "notes": nnotes,
            "method": METHOD.get(name, "unclassified"),
            "wall_seconds": round(dt, 2), "returncode": r.returncode,
            "attempts": attempts, "ok": ok,
        })
        print(f"{name:52s} pass={p:3d}/{exp_c:3d} fail={f} inputs={i:2d} "
              f"rc={r.returncode} t={dt:6.1f}s {'OK' if ok else '<<< MISMATCH'}")
    manifest["suite"]["observed_checks"] = total
    manifest["suite"]["suite_pass"] = bool(ok_all and total == TOTAL_CHECKS)
    with open(os.path.join(HERE, "certificates_manifest.json"), "w",
              encoding="utf-8") as fh:
        json.dump(manifest, fh, indent=1)
    print(f"\nGRAND TOTAL: {total} / {TOTAL_CHECKS} counted checks across "
          f"{len(EXPECTED)} certificates (+{TOTAL_INPUTS} declared inputs)")
    print("manifest written: certificates_manifest.json")
    print("SUITE:", "PASS" if (ok_all and total == TOTAL_CHECKS) else "FAIL")
    return 0 if (ok_all and total == TOTAL_CHECKS) else 1


if __name__ == "__main__":
    sys.exit(main())
