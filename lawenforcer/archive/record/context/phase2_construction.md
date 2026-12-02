# Context pack: phase II construction passes

The 7–10 Sep 2026 passes that repaired the construction, selected one classical model (S2), established its well-posedness, attempted quantisation and matching, and tested predictions and vacuum selection. `audits/` holds 586 files carrying a 7–10 Sep date, which reduce to 167 distinct stems; they are grouped here into six stages, A to F, by the session that produced them. Each pass normally has a REGISTRATION (written before computing), a main note, CHECKS/RESULT files, a REVIEW and a VALIDATION. The main note of each pass is listed below with its one-line verdict, so this pack doubles as the phase-II index.

Nothing after 9 Sep 16:02 is in the canon. The monolith stops at 8 Sep. The working directories in `tmp/` are provenance, and five validators read their `before/` snapshots, so leave them where they are.

## Read first
- `canon/PROGRAMME_STATUS_2026-09-07.md` — the canonical synthesis, newest paragraph first; covers passes up to COMMON_ORIGIN_WILSON (9 Sep 16:02)
- `canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md` — the normative corrections (R_F = −9; strong CP reopened; spectral moments); dated sections up to 8 Sep
- `canon/CLASSICAL_REFERENCE_MODEL_2026-09-08.md` — the specification of the selected model S2 (still the reference)
- `audits/GEOMETRY_DYNAMICS_BRIDGE_AUDIT_2026-09-09.md` — the actual end-state assessment: no derivation from the premises to the action; vacuum-rescue modules paused
- `audits/SPECTRAL_DYNAMICS_REBUILD_2026-09-10.md` — the last phase-II document; §7 gives the closing decision

## Just before phase II: the Gate 761A/B successor stream (1–7 Sep)
- `audits/GATE761B_REMAINING_DYNAMICS_LEDGER.md` — the state of the successor programme when phase II began
- `audits/GATE761_EXISTING_MACHINERY_INVENTORY.md` — an inventory of reusable calculations

## Stage A, 7 Sep: review, repair, construction passes
- `audits/PROGRAMME_TRACTABILITY_REVIEW_2026-09-07.md` — which open problems are tractable after Gate 761
- `audits/WHOLE_CONSTRUCTION_REVIEW_2026-09-07.md` — the construction does not survive as claimed; R_F = −9 not −36; strong CP reopened
- `audits/CONSTRUCTION_REPAIR_AND_REAUDIT_2026-09-07.md` — the repairs and the second audit
- `audits/FIVE_TASK_CONSTRUCTION_RESULTS_2026-09-07.md` — continuous lepton determinants; the physical completion is still underdetermined
- `audits/CONTINUED_CONSTRUCTION_RESULTS_2026-09-07.md` — angular and derivative control, the charged graph operator, new omissions exposed
- `audits/PHYSICAL_COMPLETION_PASS_RESULTS_2026-09-07.md` — neutral domain, varying-background vertices; no single physical theory selected
- `audits/INTERACTING_COMPLETION_PASS_RESULTS_2026-09-07.md` — boundary sigma/BRST, relative residue, anomaly line; the original PQ spectrum fails quality
- `audits/COMMON_ACTION_UV_PASS_RESULTS_2026-09-07.md` — one graph with the Spin(5) Wilson Higgs and PQ; the UV and the vacuum do not follow
- `audits/MONOLITH_STATUS_REVIEW_2026-09-07.md` — the synchronisation that created PROGRAMME_STATUS and the monolith status section
- `audits/PREDICTIVE_POWER_REVIEW_2026-09-07.md` — how far this is from a predictive theory; the weakest link is geometry to action to vacuum
- `audits/FOUNDATIONAL_BRIDGE_REVIEW_2026-09-07.md` — launched the foundation series

## Stage B, 7–8 Sep: the eleven foundation steps (all in the monolith)
- `audits/FOUNDATION_CONFIGURATION_2026-09-07.md` — step 1: conditional field groupoid; no action
- `audits/FOUNDATION_PROPAGATION_2026-09-07.md` — step 2: carrier-only graph branch; unitary causal evolution
- `audits/FOUNDATION_ACTION_2026-09-07.md` — step 3: the reduced action family S2
- `audits/FOUNDATION_EVOLUTION_2026-09-07.md` — step 4: spatial fermion domain; exact nonlinear invariant sector
- `audits/FOUNDATION_COUPLED_2026-09-08.md` — step 5: Grassmann family with backreaction
- `audits/FOUNDATION_NONLINEAR_2026-09-08.md` — step 6: local analytic existence for S2
- `audits/FOUNDATION_SMOOTH_2026-09-08.md` — step 7: smooth colour/gravity sector
- `audits/FOUNDATION_REGULARITY_2026-09-08.md` — step 8: augmented elliptic estimate
- `audits/FOUNDATION_INVERSE_2026-09-08.md` — step 9: off-shell Gauss-reduced linear inverse
- `audits/FOUNDATION_REFERENCE_2026-09-08.md` — step 10: the compact S2 reference and the radion benchmark
- `audits/FOUNDATION_CLOSURE_2026-09-08.md` — step 11: local smooth nonlinear existence and uniqueness (Nash–Moser)
- `benchmarks/classical_reference/` — the radion-messenger workbench (hash-pinned by 11 validators)

## Stage C, 8 Sep: physical, quantum and matching passes (the last monolith builds)
- `audits/RESEARCH_RESULTS_2026-09-08.md` — action nonuniqueness, Kasner singularities; no vacuum or UV
- `audits/PHYSICAL_QUANTUM_NEXT_RESULTS_2026-09-08.md` — e⁻² = 17b/3; the b = 1 reference fails the Thomson holdout
- `audits/PHOTON_MATCHING_RESULTS_2026-09-08.md` — one-loop photon response; the absolute Thomson constant is not fixed
- `audits/REQUIREMENTS_COMPLETION_RESULTS_2026-09-08.md` — a formal one-loop obstruction: an independent mixed-vertex datum is required
- `audits/QUANTUM_CONSTRUCTION_RESULTS_2026-09-08.md` — BV complex; counterterm outside the ansatz; no interacting quantum theory

## Stage D, 8–9 Sep: prediction and flavour tests (not in the monolith)
- `audits/PREDICTION_DELIVERABLE_2026-09-08.md` — [COND/NEG]: m₂/m₁ = 1.439 against 206.77
- `paper/metric_bundle_threshold_test.tex` — the 5-page deliverable of that test
- `audits/FLAVOUR_RESTRICTION_RESULTS_2026-09-08.md` — a rank-one selector exists, but V_ud V_us = 0; no candidate meets all requirements
- `paper/metric_bundle_flavour_selection.tex` — the 5-page supplement
- `audits/FLAVOUR_LOCALITY_RESULTS_2026-09-09.md` — the minimal flavour channel; locality is an added prescription
- `audits/FLAVOUR_ORIENTATION_RESULTS_2026-09-09.md` — orientation selection remains an obstruction

## Stage E, 9 Sep: restricted actions and vacuum selection (not in the monolith)
- `audits/RESTRICTIVE_ACTION_SELECTION_2026-09-09.md` — graph locality makes the dynamics only partly predictive
- `audits/LOCAL_PARENT_NEUTRAL_VACUUM_2026-09-09.md` — no broken vacuum without the Wilson selector
- `audits/SYMMETRY_RESTRICTED_WILSON_2026-09-09.md` — family U(3) gives triply degenerate poles; the holdout fails
- `audits/PARENT_OPERATOR_RESTRICTION_2026-09-09.md` — the common parent (SU(4)×Spin(5))/Z₂ is constructed; no automatic protection
- `audits/PROTECTED_PARENT_JUNCTION_2026-09-09.md` — an H-symmetric junction domain
- `audits/PROTECTED_PARENT_VACUUM_2026-09-09.md` — theorem: EW-symmetric endpoints are selected
- `audits/GAUGE_RESTRICTION_VACUUM_2026-09-09.md` — sin²θ_W = 3/8 is imposed; restrictions alone cannot force breaking
- `audits/COMMON_ORIGIN_WILSON_2026-09-09.md` — the last pass in PROGRAMME_STATUS
- `audits/FAR_MEDIATOR_WILSON_2026-09-09_MATCHING.md` — a vectorlike far mediator; a two-parameter ansatz, not forced
- `audits/BRANCHED_FAR_CAP_2026-09-09.md` — no unavoidable broken vacuum for any branch count
- `audits/BRANCHED_ABSOLUTE_VACUUM_2026-09-09.md` — collapse: negative short-length Casimir divergence
- `audits/GEOMETRY_DYNAMICS_BRIDGE_2026-09-09_ACTION.md` — companion to the bridge audit (see Read first)

## Stage F, 10 Sep: the bridge and the spectral reassessment
- `audits/SIZE_RESPONSE_RESULTS_2026-09-10.md` — size-photon and size-colour responses are independent
- `audits/PHYSICAL_INTERPRETATION_2026-09-10.md` — the frozen graph-EFT interpretation (a scope note)
- `audits/METRIC_BUNDLE_COMMON_DEFORMATION_2026-09-10.md` — fibre homothety is only a conditional candidate
- `audits/SPECTRAL_GAUGE_REASSESSMENT_2026-09-10.md` — reopening the spectral gauge test is justified (a beta-function error)
- `audits/SPECTRAL_RECONSTRUCTION_2026-09-10.md` — the historical spectral scales came from separate ansätze
