# IHC: elliptic de Sitter cosmology (published material)

Owner: Elias. Papers by Samuel Peacock and Lauren Hall.

**[🔭 Launch the IHC Observatory](https://eliasverdan.github.io/Elias-and-LawEnforcer-/)**: interactive companion to the IHC papers.

This section holds the **published** IHC material: the five papers as they appear on Zenodo, and the scripts that check their results. Working notes, the audit, journal-submission versions and results found after publication stay in the private working repository and are not copied here.

## Papers

| | Title | Zenodo | Here |
|---|---|---|---|
| 1 | *Elliptic de Sitter Space as the Dominant Non-Orientable No-Boundary Geometry* | [10.5281/zenodo.22962616](https://doi.org/10.5281/zenodo.22962616) (all versions); current [10.5281/zenodo.24446293](https://doi.org/10.5281/zenodo.24446293) | `papers/1_elliptic_de_sitter/revised/` (current version), `preprint/` (first version) |
| 2 | *Gauged Scale Invariance and the Induced Planck Mass on Elliptic de Sitter Space* | [10.5281/zenodo.23119541](https://doi.org/10.5281/zenodo.23119541) | `papers/2_gauged_scale_invariance/` (version 2) |
| 3 | *Inflation from the Twisted Sector of Gauged Scale-Invariant Gravity on Elliptic de Sitter Space* | [10.5281/zenodo.23196318](https://doi.org/10.5281/zenodo.23196318) | `papers/3_twisted_inflaton/` (version 2) |
| 4 | *Fermions and CP on Elliptic de Sitter Space* | [10.5281/zenodo.23300856](https://doi.org/10.5281/zenodo.23300856) | `papers/4_fermions_cp/` |
| 5 | *The Vacuum Energy of Elliptic de Sitter Space and the Framework Against Cosmological Data* | [10.5281/zenodo.23300994](https://doi.org/10.5281/zenodo.23300994) | `papers/5_vacuum_energy_data/` |

Each paper builds with pdflatex → bibtex → pdflatex ×2.

## Layout

| Folder | What it is |
|---|---|
| `papers/` | The papers as published on Zenodo: source, bibliography, PDF |
| `code/`, `fermions_rp4/tests/`, `cosmological_constant/tests/` | Scripts behind the published results, each with its saved output (`.log`), in the same paths as the working repository |
| `observatory/` | The IHC Observatory web app (React + Vite), source for the live site, deployed from this repo at https://eliasverdan.github.io/Elias-and-LawEnforcer-/ by `.github/workflows/observatory.yml` on every push that changes `ihc/observatory/` (the old address under IHC-Inverted-Hypersphere-Cosmology- is down). Run locally: `npm ci && npm run dev`. `scripts/build_chain.py` regenerates the Derivation Chain tab from the working repo's audit and does not run here |
| `notes/`, `audit/`, `archive/` | Kept for the shared layout; the IHC notes and audit are not published here |

## Paper-to-script map

| Result | Script |
|---|---|
| Paper 1, Lemma 2, Remark 4 and Eqs. (5)–(6) (free involutions, odd n, on-shell actions) | `code/elliptic_paper_tests/ihc_ds_route_checks.py` |
| Paper 1, Remark 3 (one-loop phases i⁶ on S⁴, i on RP⁴) | `code/elliptic_paper_tests/phase_check.py` |
| Paper 1, §5.2(iv) (gauged orientations put the late vacuum on S⁴; non-constant twisted saddles in the O(4) class) | `code/weyl_tests/gauged_orientation_test.py` |
| Paper 2, Lemma 2 and Table 2 (derived instances of Principle N) | `code/principleO/principleO_lemmas_test.py` |
| Paper 2, Table 3 (scalar ζ(0) on S⁴ and RP⁴) | `code/induced_gravity_tests/induced_gravity_oneloop.py` |
| Paper 2, Eq. (10) (Weyl-vector ζ(0)) | `code/induced_gravity_tests/proca_zeta_test.py` |
| Paper 2, Prop. 4 (the C² term is generated at one loop; ghost window \|γ\| ≤ 1/4) | `code/induced_gravity_tests/c2_running_test.py` |
| Paper 2, Prop. 5 (general action: θ-terms excluded; C² = β-shift + topology on saddles) | `code/induced_gravity_tests/c2_forcing_test.py` |
| Paper 2, Prop. 6 (renormalisation scale a field; gauge independence) | `code/induced_gravity_tests/mu_gauge_test.py` |
| Paper 2, Prop. 10 and §6 (η ≠ 0 forced; shape condition; tree-level vacuum energy) | `code/induced_gravity_tests/inputs_c1c2_test.py` |
| Papers 2-3: Weyl geometry, Einstein gauge, K(Φ), saddle actions | `code/weyl_tests/weyl_test.py` |
| Paper 3: no odd saddle for η < 1/3 | `code/weyl_tests/weyl_odd_saddles.py` |
| Paper 3: Mukhanov-Sasaki spectra and Figure 1 | `code/weyl_tests/weyl_spectra.py`, `fig_weyl.py` |
| Paper 3: the Higgs channel (Prop. 6); reheating and N\* | `code/weyl_tests/reheating_test.py`, `reheating_selfconsistent.py`; version 2: `code/twisted_inflaton_tests/conformal_benchmark_numbers.py`, `conformal_higgs_N1_test.py` |
| Paper 3: Weyl-vector dark matter (Prop. 7) | `code/weyl_tests/dm_stability.py`, `dm_production.py`, `dm_thermal.py`; version 2: `conformal_dm_mass.py`, `dm_kinetic_mixing_bound.py`, `code/twisted_inflaton_tests/collider_signal_test.py` (mass during inflation) |
| Paper 3: hilltop e-folds, Ω_K and topology; inflaton clumps | `code/twisted_inflaton_tests/total_efolds_test.py`, `resonance_structure_test.py` |
| Paper 3: full-covariance CMB section | `code/cmb_full_covariance/` (`run_fit.py`, `analyse.py`, `fig_profiles.py`) |
| Paper 3: one-loop shift of the plateau height (β remark) | `code/twisted_inflaton_tests/beta_oneloop_check.py` |
| Paper 4, Props. 1–2 (Pin⁺ structures; spectrum and η = ∓¼) | `fermions_rp4/tests/pin_rp4_test.py` |
| Paper 4, Prop. 3 (the sum over structures is required) | `fermions_rp4/tests/pin_slice_test.py` |
| Paper 4, Prop. 4 (phases for light and heavy fermions; counterterms) | `fermions_rp4/tests/pin_k_test.py`, `pin_relative_sign_test.py` |
| Paper 4, §5 (flat gauge sectors; why counting fails) | `fermions_rp4/tests/pin_sm_test.py`, `flat_sectors_test.py`, `gauge_invariant_weight_test.py` (part A; rest superseded) |
| Paper 4, Prop. 5 (gauge-invariant SM weight up to counterterms) | `fermions_rp4/tests/sm_phase_invariant_test.py`, `pin_k_sm_test.py` |
| Paper 4, §5 (the Higgs on the saddle; Higgs stability during and after inflation; the normalisation of ξ_H) | `fermions_rp4/tests/higgs_coupling_test.py`, `higgs_minimal_test.py`, `code/twisted_inflaton_tests/higgs_stability_xi_test.py`, `higgs_normalisation_check.py`, `higgs_postinflation_test.py`, `higgs_postinflation_scan.py`, `higgs_window_consequences.py`, `higgs_window_refined.py`, `higgs_thermalisation_test.py`, `nuR_mass_sources_test.py` |
| Paper 4, Prop. 6 (the identification on elliptic de Sitter space) | `fermions_rp4/tests/pin_lorentz_test.py` |
| Paper 4, Prop. 7 (Principle O requires a CP-invariant action) | `fermions_rp4/tests/theta_cp_test.py` |
| Paper 4, Prop. 8 (CP breaking, domain walls, window for v_CP) | `fermions_rp4/tests/cp_walls_test.py` |
| Paper 4, §8 (θ̄ bounds on c_Φ and c_σ) | `fermions_rp4/tests/theta_bar_operator_test.py` |
| Paper 4, §8 (baryogenesis: leptogenesis feasibility; full reheating history; margin against ξ_H; flavour effects) | `code/twisted_inflaton_tests/leptogenesis_feasibility.py`, `leptogenesis_reheating.py`, `leptogenesis_xi_scan.py`, `leptogenesis_flavoured.py`, `nonthermal_N_test.py` |
| Paper 5, §2 (vacuum energy: integration constant, flat prior, patch measure, predicted magnitude) | `cosmological_constant/tests/lambda_patch_test.py`, `lambda_coeff_test.py`, `lambda_quantisation_test.py`, `code/weyl_tests/lambda_ic_test.py` |
| Paper 5, §§4–8 (CMB, late-universe predictions, joint, w₀w_a and thawing fits, ACT lensing, likelihood split, the two Higgs couplings) | `code/cmb_full_covariance/` (`fit_setup.py`, `run_fit.py`, `thaw_camb.py`, `calib_cov.py`, `predict_late.py`, `queue_paper5.py`, `analyse.py`, `paper5_numbers.py`) |
| Paper 5, §8 (levers on n_s: CP-scalar quartic, tensor chirality, φ-shell tilt) | `code/twisted_inflaton_tests/sigma_quartic_ns.py`, `tensor_chirality.py`, `shell_logperiodic_tilt.py`; note `notes/ns_tension_review_2026-10-08.md` |
| Paper 2, Remark 3 (compactness and weak gravity) | `code/weyl_tests/compactness_wgc_check.py` |
| Papers 3–5: choice of the Higgs curvature coupling (top-mass safety, running, conformal reheating, GW break) | `code/twisted_inflaton_tests/higgs_xi_decision_test.py`, `higgs_xi_robustness_test.py`, `conformal_higgs_N1_test.py`, `xi_H_discriminator_test.py`; note `notes/conformal_higgs_note_2026-10-09.md` |
| Paper 5, Remark 1 (w = −1 derived: the dark-energy inventory) | `code/twisted_inflaton_tests/dark_energy_inventory_test.py`; note `notes/dark_energy_inventory_2026-10-11.md` |
| Paper 5, every number in the data tables (fresh run) | `code/cmb_full_covariance/paper5_numbers.py` (`.log`); note `notes/paper5_fresh_run_2026-10-11.md` |

The CMB fits in `code/cmb_full_covariance/` (papers 3 and 5) need `camb` and `cobaya` with the Planck, ACT and DESI likelihoods installed separately; `fits/` and `summary.json` hold the results behind the published tables.

## Running the code

```bash
pip install -r requirements.txt
cd code/weyl_tests          # run each script from its own folder
python weyl_test.py
```

## Source

Copied on 2 December 2026 from the private working repository: the observatory as at `3a7ada5` (the version live on the site); papers 2–5 and their scripts as at publication (11 October 2026, commit `41ab6b7`; paper sources at `95ad738`), paper 1 and its scripts as in the current Zenodo version (commit `52910f6`).

## Licence

Code: MIT (`LICENSE`). Papers: CC BY 4.0 (`LICENSE-papers`).
