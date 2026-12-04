# Spectral route: index

*The batch-by-batch timeline and a map of which document corrects which.
Compiled 2026-09-22 from file dates and the documents themselves, and extended
on 2026-09-23 with the missing-ingredients notes and the two-region test. For
status and how to run the scripts, see [README.md](README.md).*

Types:
- **P**: prompt or handoff
- **N**: narrative note
- **R**: frozen protocol with the results appended
- **S**: plain-language summary
- **M**: promotion memo
- **A**: audit

## Timeline

### Pre-history (phase III; copied in when the folder was created, 16 Sep 22:13)
- `notes/orchestrator_notes.md` (13 Sep)
- `notes/status_report.md` and `notes/design_report.md`: the 14 Sep critique; the charged-graviton argument is in design_report §3
- `notes/fst_result.md` (15 Sep, with a 16 Sep correction), `notes/step2_result.md`, `notes/potential_result.md`
- Scripts: `fst_check.py` → `fst_check4.py` (the finite spectral triple engine), `dirac_menu.py`, `gut_rg.py`, `potential.py`, `scan_x.py`. None of them wrote output to `results/`.

### 16 Sep: handoff and Tests 1–3
- P `HANDOFF_PROMPT.md`
- R `RESULTS_2026-09-16_tests.md`: BBB signature, SM stabiliser, no spacetime datum gives J
- R `RESULTS_2026-09-16_krein_triple.md`: Follow-on A, run in the (2,2)/J₋ pairing
- N `NOTE_2026-09-16_sm_from_complex_structure.md`
- Scripts: `test1_*`, `test2_*`, `test3_*`, `optional_parabolic.py`, `followonA_krein_triple.py`

### 17 Sep: the decisive fermionic action, reading A, CLE
- R `RESULTS_2026-09-17_fermionic_action.md`: two readings survive, and the authors chose **reading A = (6,6) = (J₊, χ₋)**
- N `NOTE_2026-09-17_dynamical_routes.md`: routes 1–5 with their kill criteria
- R `RESULTS_2026-09-17_connes_lott_elsner.md`
- Scripts: `decisive_fermionic_action.py`, `check_vector_action.py`, `cle_action.py`

### 17 Sep daytime to 18 Sep 00:36: Lorentzian and QG follow-up waves (named `_2026-09-18_`, run from chat)
All of these share the prefix `RESULTS_2026-09-18_`.
- Alignment and families: `RESULTS_2026-09-18_vacuum_alignment.md`, `RESULTS_2026-09-18_mag_dewitt_sign.md`, `RESULTS_2026-09-18_cl_three_families.md`
- QG tests Q1–Q4 and Q3b/Q3c: `RESULTS_2026-09-18_qg_tests.md`, `RESULTS_2026-09-18_euclideanisation_uniqueness.md`, `RESULTS_2026-09-18_ccm_finite_dirac.md`, `RESULTS_2026-09-18_ccm_current.md`, `RESULTS_2026-09-18_finite_wick_rotation.md`, `RESULTS_2026-09-18_three_family_alignment.md`
- Framed observer and the join: `RESULTS_2026-09-18_framed_observer.md`, `RESULTS_2026-09-18_alignment_doublet_identity.md`, `RESULTS_2026-09-18_join.md`

### 18 Sep: batches I–IX
| batch | prompt | note | frozen results | summary / memo | engine |
|---|---|---|---|---|---|
| I consolidate + quanta | `HANDOFF_PROMPT_2026-09-18_consolidate_and_quanta.md` | none | `RESULTS_2026-09-18_consolidation_audit.md`, `RESULTS_2026-09-18_quanta_on_the_metric.md` | `SUMMARY_2026-09-18_handoff_return.md`, `PROMOTION_MEMO_2026-09-18.md` | none |
| I-b core + shear | chat | none | `RESULTS_2026-09-18_core_and_shear_followup.md` | `SUMMARY_…_core_and_shear_followup.md`, `PROMOTION_MEMO_2026-09-18_followup.md` | none |
| II core proofs | chat | none | `RESULTS_2026-09-18_core_proofs_II.md` | `SUMMARY_…_core_proofs_II.md`, `PROMOTION_MEMO_2026-09-18_core_proofs_II.md` | `core_model_II.py` |
| III dynamical model | chat | `DYNAMICAL_MODEL_2026-09-18.md` | `RESULTS_2026-09-18_dynamics_III.md` | `SUMMARY_…_dynamics_III.md` | `dynamics_model_III.py` |
| IV benchmark | chat | `BENCHMARK_AND_QUANTUM_2026-09-18.md` | `RESULTS_2026-09-18_benchmark_IV.md` | `SUMMARY_…_benchmark_IV.md` | `benchmark_model_IV.py` |
| V repair | chat | `DYNAMICAL_REPAIR_2026-09-18.md` | `RESULTS_2026-09-18_repair_V.md` | `SUMMARY_…_repair_V.md` | `repair_model_V.py` |
| VI neutrinos | chat | `LOW_SCALE_NEUTRINOS_2026-09-18.md` | `RESULTS_2026-09-18_neutrinos_VI.md` | `SUMMARY_…_neutrinos_VI.md` | `neutrinos_model_VI.py` |
| VII flavour | chat | `FLAVOUR_AND_LOOPS_2026-09-18.md` | `RESULTS_2026-09-18_flavour_VII.md` | `SUMMARY_…_flavour_VII.md` | `flavour_model_VII.py`, `conversion_model_VII.py` |
| VIII matching | chat | `MATCHING_AND_STABILITY_2026-09-18.md` | `RESULTS_2026-09-18_matching_VIII.md` | `SUMMARY_…_matching_VIII.md` | `matching_model_VIII.py` |
| IX manuscript | chat | `MANUSCRIPT_UPDATE_2026-09-18.md` | `RESULTS_2026-09-18_manuscript_IX.md` | none | `manuscript_*_IX.py` (45-page PDF) |

### 21 Sep
| batch | note | frozen results | engine | in the paper? |
|---|---|---|---|---|
| canonical Higgs–singlet | `CANONICAL_HIGGS_TABLES_2026-09-21.md` | `RESULTS_2026-09-21_canonical_higgs.md` | `canonical_higgs_running.py` | yes |
| PS portal | `PS_PORTAL_RESULTS_2026-09-21.md` | `RESULTS_2026-09-21_ps_portal_vacuum_running.md` | `ps_portal_model.py` → `ps_portal_beta.py` → `ps_portal_running.py` | yes (`sec9b_portal.tex`) |
| correlated fluctuations | `CORRELATED_FLUCTUATIONS_2026-09-21.md` | `RESULTS_2026-09-21_correlated_fluctuations.md` | `correlated_model.py` | yes (`sec3b_correlated.tex`); **the last integrated revision** (PDF 11:44) |
| vacuum priorities | `VACUUM_PRIORITIES_2026-09-21.md` | `RESULTS_2026-09-21_vacuum_priorities.md` | `vacuum_general_seed.py` | **no** |
| twisted extension | `TWISTED_EXTENSION_2026-09-21.md` | `RESULTS_2026-09-21_twisted_extension.md` | `twisted_extension.py` | **no** |
| handoff to the independent audit | P `FOLLOW_ON_PROMPT_2026-09-21_independent_audit.md`, P `RESEARCH_HANDOFF_2026-09-21_independent_audit.md` | none | none | n/a |

### 22 Sep: independent audit, stages A–H
| stage | frozen results | script(s) | verdict |
|---|---|---|---|
| A exact cutoff; B kinetic sign; C shape running | `RESULTS_2026-09-22_independent_audit.md` | `audit_exact_cutoff.py`, `audit_kinetic_sign_momentum.py`, `audit_shape_running.py` | A: the exact action is monotone and the tree vacua sit at the cutoff (E1). B: the sign is confirmed. C: the leading-log PASS was **later withdrawn** |
| D coupled one-loop running, linear field | `RESULTS_2026-09-22_coupled_running.md` | `coupled_running.py`, `coupled_running_diag.py` | FAIL: unbounded decuplet after about 2.25 e-folds |
| E cone sigma model | `RESULTS_2026-09-22_cone_sigma_model.md` | `cone_sigma_model.py` | FAIL |
| F RG-improved cone flow | `RESULTS_2026-09-22_cone_rg_flow.md` | `cone_rg_flow.py` | FAIL: no crossing; at degree 4 and g₀² = 0.28 the spread quartic reaches 0 about seven e-folds below the cutoff, and at degree 3 it stays positive to t = −14 |
| G Krein (ρ-adjoint) sector | `RESULTS_2026-09-22_krein_sector.md` | `krein_sector.py` | FAIL: healthy, but η/α = −4 (the a₄ single-trace theorem) |
| H a₆ fibre-curvature splitting | `RESULTS_2026-09-22_a6_curvature_splitting.md` | `a6_curvature_splitting.py` | FAIL: C_R = −(27/16)·1, shape-blind |
| synthesis | `AUDIT_2026-09-22_independent.md`, `CANDIDATES_2026-09-22.md`, `SUMMARY_2026-09-22_return.md` | none | every route inside the construction is exhausted |
| manuscript integration | `MANUSCRIPT_UPDATE_2026-09-22.md` | `audit_integration_delivery.py` (8/8) | the audit's change list applied and the 21 Sep notes integrated; the paper goes 53 → 60 pp |

### 22–23 Sep: missing ingredients (`notes/missing_ingredients_2026-09-22/`)
Four multi-agent stages, each with a brief, lens reports and a checker: a
critic who spot-verified six claims (stage 1) or an adversarial referee who
re-derived the load-bearing numbers (stages 2–4). The consolidated notes are
N `SYNTHESIS.md` (stages 1–2, 22 Sep), N `ADDENDUM_2026-09-23_other_side.md`
(stage 3) and N `ADDENDUM_2026-09-23b_D5.md` (stage 4). Everything else is in
`working/`; the folder's `README.md` indexes it file by file.

| stage | brief | reports (in `working/`) | scripts (in `working/`) | verdict |
|---|---|---|---|---|
| 1 what we missed (22 Sep) | `BRIEF.md` | `A1_implications.md`, `A2_walls.md`, `A3_literature.md`, `A4_critic.md` | `a1_*.py`, `a2/`, `a4_*` | synthesised in `BRIEF2.md`: the walls are one wall ("one wall, one sign" at a₄); missing ingredients M1–M5 |
| 2 what could supply it (22 Sep) | `BRIEF2.md` | `P1_ncg.md`, `P2_qft.md`, `P3_structure.md`, `P4_referee.md` | `stage2/` (with `cle/` and `referee/`); `orch_lock_check.py` (log `results/missing_ingredients_orch_lock_check_run1_output.txt`, at this folder's level) | no principle supplies the signs; the lock theorem for every cutoff, in flat space with constant fields (P4 R1-12); the fix is the Li sign; the identified reading is excluded (P3); Q9 is a compression of sec9, not a supplier |
| 3 connected inputs, the other side (23 Sep) | `BRIEF3.md` | `K_krein_graph.md`, `B_boundary.md`, `O_otherside.md`, `R3_referee.md` | `stage3/` (with `referee/` and `lit/`) | the wall and the boundary are one object, but the boundary's two signs exist only on the doubled Hilbert space; the Majorana-shape input is D5; no input eliminated; no "other side" candidate survived as physics |
| 4 can D5 be derived? (23 Sep) | `BRIEF4.md` | `E_equivalences.md`, `P_principles.md`, `R4_referee.md` | `stage4/` (with `referee/` and `lit/`) | the identification is not new (CCvS, CCM, Reading A); no derivation of D5; the one reduction: D5 is one bit; the cleanest hard-constraint statement |

### 23 Sep: the two-region boundary test
- R `RESULTS_2026-09-23_two_region_boundary.md`: the frozen protocol and its
  results. The sha256 recorded in its Results section, `cf95e1b1…`, is that of
  everything up to and including the marker line (re-checked on 23 Sep).
- Agent reports: `results/two_region_report_modes.md` (its status line still
  reads IN PROGRESS), `results/two_region_report_xcheck.md` and
  `results/two_region_report_galerkin.md` (a draft; sections 3.3–7 were not
  finished). The agents' last step and the workflow's referee were lost to a
  usage cut-off, so the orchestrator did the referee step.
- Scripts: `scripts/two_region_*.py`, 33 in all, in three families (`modes`,
  `galerkin`, `xcheck`) plus `two_region_orchestrator_check.py`. The reusable
  exact engine is `two_region_modes_lib.py`.
- Logs: `results/two_region_*_runN_output.txt`, failed and superseded runs
  kept. For the orchestrator check, run1 failed, run2 is valid for part (A)
  only, and run3 is the valid run for part (B).
- Verdict: **FAIL**. T2 fails for every physical outside, by an exact symmetry
  theorem (U(8) or O(8) ties the SM product line with entangled lines) or by
  Josephson transfer of the outside's orientation. T3 also fails for every
  outside under the both-cutoffs rule, and T1 fails for P_a, P_a(U) and P_c.
  The boundary line is closed, and the protocol's rule sends the vacuum to
  the D5 hard constraint.

### 23 Sep: manuscript revision
- `MANUSCRIPT_UPDATE_2026-09-23.md`: the Reading A revision that takes in the
  22–23 Sep results; the paper goes 60 → 69 pp. QA:
  `scripts/missing_ingredients_delivery.py` (13/13) and the 22 Sep
  `audit_integration_delivery.py` (8/8). See also `../PAPERS.md`.
- S `SUMMARY_2026-09-23_missing_ingredients.md`: the plain-language return for
  22–23 Sep.

## Which document corrects which

Read a document only together with its corrections. "Stands" means no later
document corrects it; it does not mean the 22 Sep audit re-reviewed it. In the
rows added on 23 Sep, `SYNTHESIS.md`, the two `ADDENDUM_2026-09-23*` files and
`working/` are in `notes/missing_ingredients_2026-09-22/`.

| document | corrected or qualified by |
|---|---|
| `RESULTS_2026-09-16_krein_triple.md` | `RESULTS_2026-09-17_fermionic_action.md`: the vanishing holds only in the (2,2) pairing |
| `RESULTS_2026-09-17_fermionic_action.md` | `RESULTS_2026-09-18_core_proofs_II.md`: "both complete" mixed two multiplication rules; the Grassmann prescription |
| `RESULTS_2026-09-18_qg_tests.md` (Q1 uniqueness), `_euclideanisation_uniqueness.md`, `_finite_wick_rotation.md` | `PROMOTION_MEMO_2026-09-18.md` / `_followup.md`: uniqueness is local only; a bijection of menus only. **16 Oct:** `notes/covariant_contours_2026-10-15/NOTE.md` §0 item 3 (theorem CC05.e): Q1's R_phys = R_n and Q4's rigidity stand for ultralocal data (the trace flip, Q4's class), but the physical reading (the Euclideanisation is the observer polarisation, so convergence forces the Cartan datum: Q4.5 and Q4's verdict) does not survive gauge-covariant contours; the Q4 file carries a dated banner |
| `RESULTS_2026-09-18_ccm_current.md` | `RESULTS_2026-09-18_core_and_shear_followup.md`: "exact wherever the weak quantum is constant" is false in general (counterexample) |
| `RESULTS_2026-09-18_framed_observer.md` | `PROMOTION_MEMO_2026-09-18.md` withdrew the Q_em + ½(B−L) claim; `core_and_shear_followup` repaired the conventions |
| `RESULTS_2026-09-18_quanta_on_the_metric.md` | `core_and_shear_followup`: no viable cosmology is established — the observer field has no deterministic evolution and the regular isotropic limit fails (D3). This is not a proof that every anisotropic solution is unstable |
| `RESULTS_2026-09-18_vacuum_alignment.md`, `_three_family_alignment.md`, `_cl_three_families.md` | tree-level Connes–Lott selections; exposed to audit error E1 but **not reviewed** by it |
| `DYNAMICAL_MODEL_2026-09-18.md` and batch III | scope-limited by `CORRELATED_FLUCTUATIONS_2026-09-21.md`: the 80-field EFT is a different theory from the geometric branch. Audit item 13 then marks that PARTIALLY CORRECTED: it holds at tree level, but the composite cone has no protecting symmetry, so the linear Sym²(C⁸) field is the natural arena for loops, which is what stages D and F then test |
| `BENCHMARK_AND_QUANTUM_2026-09-18.md` (IV) | the charged-scalar problem is repaired in V |
| `DYNAMICAL_REPAIR_2026-09-18.md` (V) | its proportional-Dirac Majorana scale is superseded by VI |
| `FLAVOUR_AND_LOOPS_2026-09-18.md` (VII) | **its flavour acceptances are withdrawn** by VIII (corrected vector matching rejects all 77 candidates) |
| `MANUSCRIPT_UPDATE_2026-09-18.md` (IX, 45 pp) | superseded as the paper state by the three 21 Sep revisions (53 pp) |
| `notes/potential_result.md`, `notes/step2_result.md` | `RESULTS_2026-09-21_canonical_higgs.md`: the historical run omitted the scalar running |
| `CORRELATED_FLUCTUATIONS_2026-09-21.md` | the image is **confirmed** (item 1, with the traces, kinetic metric and Hessian in item 2); the "wrong vacuum" verdict is a **truncation artefact** (E1, item 3); the "closure failure" is confirmed but **re-interpreted** (item 12) as one-loop generation of the restricted shape invariants with computed signs — the mechanism, not a failure |
| `VACUUM_PRIORITIES_2026-09-21.md` | the image is confirmed; the obstruction's scope was corrected (audit items 4–5); the exact-cutoff theorem cannot serve as a no-go |
| `TWISTED_EXTENSION_2026-09-21.md` | P1 holds on the Hermitian slice only (confirmed by stage B); P2 is a truncation artefact; the Krein sector is healthy (stage G) |
| the 80-field EFT (III–VIII) | stands as a declared EFT result; the audit left its vacuum theorem, the 2.75e18 ratio and f_D = 260 **unreviewed** (item 14) |
| `PS_PORTAL_RESULTS_2026-09-21.md` | stands as a declared EFT result; it was **outside the audit's scope**, which took three of the other four 21 Sep notes (`CORRELATED_FLUCTUATIONS`, `VACUUM_PRIORITIES`, `TWISTED_EXTENSION`) and their scripts |
| `CANONICAL_HIGGS_TABLES_2026-09-21.md`, `RESULTS_2026-09-21_canonical_higgs.md` | stand as the Higgs-singlet control; also **outside the audit's scope** |
| `RESEARCH_HANDOFF_2026-09-21_independent_audit.md` | its "vacuum FAIL" framing is superseded by the audit; otherwise it is the best background document |
| `RESULTS_2026-09-22_independent_audit.md` (stage C) | its leading-log PASS is withdrawn by stages D and F (`SUMMARY_2026-09-22_return.md`) |
| `AUDIT_2026-09-22_independent.md` §3 (E2, "they run in the stabilising direction") and §4 item 4; `CANDIDATES_2026-09-22.md` §2 ("Criterion C5: PASS") | overtaken by the same files' later stage sections (§5–8 and §5–9) |
| `CANDIDATES_2026-09-22.md` §8 (l.118) and `SUMMARY_2026-09-22_return.md` (l.25): the way out is "a multi-trace or otherwise non-spectral bosonic functional"; the same pointer in Reading A, `sec7_spectral.tex` l.383 and `sec8_status.tex` l.197 of the 22 Sep source | `notes/missing_ingredients_2026-09-22/SYNTHESIS.md` §2.2: imprecise. A double trace alone gives η = 0 on the cone; what is needed is the Li sign, a negative purity-type single-trace coefficient with a dominant double trace, which the paper's own sec9 EFT (`thm:eft-vacuum`) already has |
| `AUDIT_2026-09-22_independent.md` §8 (l.94), "the list of routes inside the construction is exhausted", and the synthesis row of the 22 Sep table above | `SYNTHESIS.md` §2.5: that was established for one functional form, one fibre-curvature structure, two field spaces and one loop. The 22–23 Sep panels closed most of the remaining routes (`SYNTHESIS.md` §4, `ADDENDUM_2026-09-23_other_side.md` §2, `ADDENDUM_2026-09-23b_D5.md` §2), and the two-region test closed the boundary line; one in-class route (the lock theorem on non-constant and curved backgrounds) is still untested |
| `notes/status_report.md` l.55: the Gate 538 naturality bound listed as GENERAL; likewise the gate's own RESULT section (`../gates/500-599/NATURALITY_BOUND_GENERAL_GATE_v94.md`, from l.115) | suspended since 9 Sep by `../audits/GEOMETRY_DYNAMICS_BRIDGE_AUDIT_2026-09-09.md` l.37–54 (four proof problems); flagged again in `SYNTHESIS.md` §2.5. `working/BRIEF2.md` records what survives: the holonomy statement and the flat-germ isotropy argument |
| Reading A `sec:vacuum` (`sec7_spectral.tex` l.197–205 of the 22 Sep source): the ν_R direction "is selected by the order-one axiom", and this choice is not an input | `ADDENDUM_2026-09-23b_D5.md` §1: order one alone admits ν_R e_R, u_R ν_R and u_R e_R Majorana entries, so the selection needs order one with CCM's photon condition; after the lock theorem the choice is an input; and the CCvS local-minimum claim is an unresolved tension that should be stated. The 23 Sep revision is documented in `MANUSCRIPT_UPDATE_2026-09-23.md` |
| `SYNTHESIS.md` §0 item 5 and §3: the list of irreducible inputs | superseded by `ADDENDUM_2026-09-23_other_side.md` §4 (the Majorana-shape sign is D5; no input eliminated) and `ADDENDUM_2026-09-23b_D5.md` §2 (D5 is one bit, stated as a hard constraint) |
| `ADDENDUM_2026-09-23_other_side.md` §1.2: the identification of the vacuum-shape input with D5, presented as a finding of stage 3 | `ADDENDUM_2026-09-23b_D5.md` §1, with a correction box inside §1.2 itself: not new (CCvS arXiv:1304.8050, CCM hep-th/0610241 Prop. 2.11, Reading A `sec7_spectral.tex` l.198–205); only the programme bookkeeping is new |
| `ADDENDUM_2026-09-23_other_side.md` §1.1 (from `working/B_boundary.md`): the boundary F² term has the bulk's sign | `RESULTS_2026-09-23_two_region_boundary.md` (informative, T3 cutoff dependence): true for completely monotone cutoffs only; with smooth steps even the Γ-even bag has a negative wall F² weight for tλ² ≲ 1.2 |

**Unreviewed by the audit:**
- item 7, the twist symbol argument
- item 14, the 80-field theorem and its numbers
- item 15, the fermionic prescription, Wick/Krein, and observer-variation consistency
- a re-derivation of L0

Corrections among the working reports of `notes/missing_ingredients_2026-09-22/`
(for example the referees' OVERSTATED verdicts) are listed in that folder's
`README.md`.

## Scripts that open these documents

37 of the top-level documents are read by scripts: from batch III onwards,
plus `PROMOTION_MEMO_2026-09-18.md`. Most of them are read to hash the frozen
protocol prefix — in the EFT chain through each module's `baseline()`, which
the stage scripts call. So the documents must stay flat at this level, next to
`scripts/`, `results/` and `paper_reading_A/`.

The 23 Sep `two_region_*` scripts name
`RESULTS_2026-09-23_two_region_boundary.md` in their docstrings but do not open
it. They do import `notes/missing_ingredients_2026-09-22/working/stage3/b_common.py`
by absolute path (three of them), so that file must not move either.
