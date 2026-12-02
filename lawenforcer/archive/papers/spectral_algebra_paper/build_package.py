#!/usr/bin/env python3
"""Rebuild y14_finite_geometry_package.zip from the repository sources.

Layout inside the zip (top-level folder y14_finite_geometry_package/):
    y14_finite_geometry_extraction.pdf / .tex
    SPECTRAL_TRIPLET_THREE_GATE_CLOSURE_v94.md
    BUNDLE_TO_SPECTRAL_TRIPLE_COMPRESSION_v94.md
    scripts/  (38 certificates, from ../scripts by canonical name list)
    run_all_certificates.py, requirements.txt, verify.yml  (package_src/)
    README.md (package_src/), LICENSE
Prints the zip SHA-256 when done.
"""
import hashlib
import os
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS_DIR = os.path.join(HERE, "../../phase1-2/scripts")
SRC = os.path.join(HERE, "package_src")
OUT = os.path.join(HERE, "y14_finite_geometry_package.zip")
TOP = "y14_finite_geometry_package"

SCRIPT_NAMES = [
    "287_finite_ko6_triple_kinematics.py",
    "289_poincare_orientability_majorana_gate.py",
    "290_finite_one_form_majorana_fluctuation.py",
    "291_three_generation_finite_triple.py",
    "292_product_spectral_action_equivalence.py",
    "294_parent_pati_salam_equivalence.py",
    "298_holonomy_envelope_ps_algebra.py",
    "299_majorana_closed_orbit_selector.py",
    "300_basis_independent_majorana_equalizer.py",
    "301_majorana_activation_no_go.py",
    "302_full_tangential_majorana_crossing_gate.py",
    "320_cone_esa.py",
    "321_ko_anomaly.py",
    "322_generations.py",
    "323_vacuum.py",
    "324_texture_bridge.py",
    "325_ps_vacuum.py",
    "326_lift_fork.py",
    "327_theta13_relation.py",
    "328_ko_signature.py",
    "329_ghp_reality_equivalence.py",
    "330_equivariant_eta_ledger.py",
    "331_gauge_completed_alignment.py",
    "332_pd_repair_scan.py",
    "333_spectral_shadow_test.py",
    "334_committed_normalization_closure.py",
    "335_sigma_boundary_weld.py",
    "336_regular_family_forcing.py",
    "337_chain_relative_duality.py",
    "348_order_zero_cartan_split_gate.py",
    "349_kinematic_intertwiner_gate.py",
    "350_branch_selection_classification.py",
    "351_sector_assignment_classification.py",
    "352_real_ko_dressing.py",
    "396_cover_pushforward_identification.py",
    "400_orbifold_root_divisor_rigidity.py",
    "401_spectral_triplet_three_gate_closure.py",
    "402_hom_line_one_loop_effective_potential.py",
]


def main():
    entries = []
    entries.append((os.path.join(HERE, "y14_finite_geometry_extraction.pdf"),
                    f"{TOP}/y14_finite_geometry_extraction.pdf"))
    entries.append((os.path.join(HERE, "y14_finite_geometry_extraction.tex"),
                    f"{TOP}/y14_finite_geometry_extraction.tex"))
    for n in ("SPECTRAL_TRIPLET_THREE_GATE_CLOSURE_v94.md",
              "BUNDLE_TO_SPECTRAL_TRIPLE_COMPRESSION_v94.md"):
        entries.append((os.path.join(HERE, "..", n), f"{TOP}/{n}"))
    for n in SCRIPT_NAMES:
        entries.append((os.path.join(SCRIPTS_DIR, n), f"{TOP}/scripts/{n}"))
    for n in ("run_all_certificates.py", "requirements.txt", "verify.yml",
              "README.md", "LICENSE"):
        entries.append((os.path.join(SRC, n), f"{TOP}/{n}"))
    for path, _ in entries:
        if not os.path.exists(path):
            raise SystemExit(f"missing: {path}")
    if os.path.exists(OUT):
        os.remove(OUT)
    with zipfile.ZipFile(OUT, "w", zipfile.ZIP_DEFLATED) as z:
        for path, arc in entries:
            z.write(path, arc)
    h = hashlib.sha256(open(OUT, "rb").read()).hexdigest()
    print(f"wrote {OUT}")
    print(f"files: {len(entries)}")
    print(f"sha256: {h}")


if __name__ == "__main__":
    main()
