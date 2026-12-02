# Paper plan

*Drafted 13 Nov 2026. Author's decision of 13 Nov: **the crux paper is the base of the big paper.** Progress is logged in
`big_paper/README.md` (13 Nov: the tree and Part III merged, 113 pp). `PAPERS.md` is the register of existing papers; this file is the target set.* *14 Nov (record update): BIG now builds at 115 pp (big.log): 114 after the S3 referee's fixes (7c81044), 115 after the uncommitted 14 Nov requirements-audit edits.*

## The target set

| id | paper | role | base | target | state |
|---|---|---|---|---|---|
| **BIG** | The complete construction, with its branchings | the reference account | `crux_paper/crux.tex` (88 pp, d1bffc9) | 150–200 pp, arXiv + Zenodo archive | building: tree and Part III merged (113 pp) *14 Nov (record update): 115 pp (big.log). Part 0 (the tree) and Part III each refereed once, fixes applied, not re-refereed; the 14 Nov requirements-audit edits are uncommitted and not re-refereed; Parts I, II and IV–VI are still the crux's text (refereed as the crux), without the planned additions or BIG-specific reads; big.tex has no bibitem yet for S3, S4 or S5.* |
| **SHORT** | The most economical version | the paper most people read | written fresh, citing BIG | 15–20 pp | drafted and refereed 13 Nov, fixes applied (16 pp, `short_paper_2026-11/`); title open *14 Nov (record update): title chosen 13 Nov (below, "Titles and AI disclosure"; short.tex l.54-55); the 14 Nov requirements-audit edits are uncommitted and not re-refereed; still 16 pp (short.log).* |
| S1 | GM: one gauge principle fixes the DeWitt metric and the conformal sign | standalone, gr-qc | `gauge_metric_paper/gauge_metric.tex` (31 pp) | as is | ready; post first (endorser) |
| S2 | The LMS contour: the cavity converse and the cone-angle window | standalone, gr-qc / hep-th | `gauge_metric_paper/index_theorem_scoping_2026-11-11/` (CONE.md, ALPHA.md refereed, but their post-referee rewrites (CONE §3, ALPHA) not re-refereed per their DISPOSITIONS; TIED.md refereed 13 Nov: numerical evidence for a truncation artefact only, see referee/DISPOSITIONS_TIED_2026-11-13.txt) + the LMS follow-ups of 15–16 Oct | 20–30 pp | drafted and refereed 13 Nov, fixes applied (21 pp, title accepted 13 Nov: "The LMS contour in a cavity: …"); Section 7 split off as the note S2b (9 pp, `standalone_papers/S2b_cone_angle_note/`, not refereed standalone) *14 Nov (record update): S2's folder is `standalone_papers/S2_lms_contour/`.* |
| S3 | The lock: a gauge-kinetic lock and a vacuum-selection no-go for the spectral action (+ the partner lock, moved from S5 on 13 Nov) | standalone, math-ph / NCG | `spectral_route_2026-09/paper_reading_A_split_2026-10-22/lock/` (21 pp) *14 Nov (record update): 22 pp (lock/main.log and frozen/lock/main.log).* | 20–25 pp | drafted and refereed 13 Nov, fixes applied (18 pp after moving computed §7 to BIG; `standalone_papers/S3_lock/`); Lemma 4.3 credited to Iochum–Levy–Vassilevich; title open *14 Nov (record update): title chosen 13 Nov under the author's delegation (below, "Titles and AI disclosure"; S3.tex l.54-55).* |
| S4 | A Lorentzian real structure for the Pati–Salam triple | standalone, math-ph / NCG | the core of `…/split/fg/` (29 pp) | 15–20 pp | drafted and refereed 13 Nov, fixes applied (19 pp, title accepted 13 Nov: "Real mass shells and the finite Krein structure …"); (J₋,γ_F) credited to Besnard–Brouder 2021 and Bizi *14 Nov (record update): folder `standalone_papers/S4_lorentzian_real_structure/`.* |
| S5 | No natural gauge field from a Lorentzian metric (naturality theorem + Lemmas G, F; partner lock moved to S3) | standalone, math-ph | `notes/lorentzian_naturality_2026-10-12/`, `notes/untested_corners_2026-10-31/` | ~12 pp | drafted and refereed 13 Nov, fixes applied (14 pp, `standalone_papers/S5_naturality/`); framed as folklore with proofs; Cor F premise corrected in BIG and the record |
| S7 | The specification: what a completion must supply (added 16 Nov at the author's request; not in the 13 Nov plan) | standalone, hep-th | `spectral_route_2026-09/notes/spec_paper_plan_2026-11-16/`, `notes/dynamics_blueprint_2026-10/SPEC.md` | 26 pp | drafted 16 Nov, refereed four times; 18 Nov additions from the audit unread (`standalone_papers/S7_specification/`) |
| S8 | Why the space of metrics? A characterisation of the internal space (added 17 Nov at the author's request; not in the 13 Nov plan) | standalone | `notes/widened_naturality_2026-11-17/`, `notes/rival_viability_2026-11-17/`, `notes/minimal_matter_2026-11-17/`, `notes/gauge_sector_2026-11-17/` | 63 pp | drafted 17 Nov, refereed six times and revised for an external report (18 Nov); the sixth round's corrections unread (`standalone_papers/S8_why_metrics/`) |

Dropped from the standalone list: Lemma S (massive spin 2/0 is Stelle's result); the family-number bounds and the
heterotic count (conditional, thin); the SO(10) line (closed); the proton-decay Fierz factor (it corrects our own
record's rate, not the literature); the one-step LR Pati–Salam results as a hep-ph paper (D2: BIG Part V only);
the dynamics-search negatives taken one by one (they read better collected in
BIG Part IV).

Retired: the restatement (rebuilt as the crux); Reading A (REFERENCE, split); the crux as a separate paper (it
becomes BIG; its abstract and introduction feed SHORT). *14 Nov (record update): restatement.tex and its submission draft were edited on 14 Nov at the author's request (requirements audit; uncommitted; both 44 pp by their .log; restatement_paper/README.md); PAPERS.md (14 Nov) lists RS as REFERENCE, retired, and R-fg, R-lock and R-rec as REFERENCE, retired as posting targets through D1 and BIG's part map.*

## BIG: from the crux to the complete construction

Organising spine: **a decision tree.** Every node is marked *forced*, *declared* or *branch*; every branch is carried
to its verdict, with its grade and its source. A tree figure and a one-page node table open the paper.

| BIG part | crux sections kept | added | sources for the additions |
|---|---|---|---|
| 0. Introduction and the tree | §1 | the tree figure and node table | the crux ledger, `notes/framework_design_2026-10-26/`, `notes/premise_audit_2026-10-25/` |
| I. Kinematics (forced) | §2 fibre, §3 why, §4 type, §6 global | GM's proofs in summary (S1 cited for full proofs); the specialness audit in full; Test TT (time direction) | GM; `notes/specialness_audit_2026-10-25/`, `notes/no_new_constants_2026-10-29/`, `notes/test_tt_2026-10-12/`, `notes/time_direction_scoping_2026-10-12/` |
| II. The finite geometry | §5 | fg's reconstruction (the real-structure proofs cited to S4); the literal composition's tachyonic neutrinos; Tests MC, CN | `…/split/fg/`; `notes/module_choice_2026-11-01/`, `notes/carrier_nondegeneracy_2026-11-01/`, `notes/lorentzian_spectral_action_2026-09-26/` |
| III. The branchings | parts of §6, §9, §11 | each branch to its verdict: PS vs the (11,3)/SO(10) cousin; strict vs relaxed K2; vacuum (a) declared vs (b) dynamical; one-step vs two-step; type-I vs type-II seesaw; the W_B sector; the cone (kept open, author 12 Nov) | `notes/fourteen_directions_2026-10/`, `notes/so10_sign_check_2026-10-29/`, `notes/creative_round_so10_2026-10-29/`, `notes/k2_uv_screen_2026-10-11/`, `notes/cone_k2_scoping_2026-11-09/`, `notes/gl_two_step_scoping_2026-11-12/`, `notes/test_bau*`, `notes/wb_uniqueness_2026-11-04/`, `notes/o5_wb_stability_2026-11-03/` |
| IV. Dynamics | §7 gauge, §8 datum, §9 blind, §10 sign, §11 rigid | the lock results, proofs cited to S3; the vacuum line (tilt, e2e, GW, bidoublet, su(16)); the KK, flux, HLS and soldering lines; type 0′; the gauge-loop window with its partial exception; the door table promoted from appendix | `…/split/lock/`, `…/split/record/`; `notes/vacuum_*`, `notes/kk_repair_2026-09-27/`, `notes/ld_fvs_derivations_2026-09-27/`, `notes/hls_scoping_2026-09-28/`, `notes/soldering_2026-10/`, `notes/type0prime_ps_2026-10/`, `notes/gauge_loop_so77_2026-11-05/`, `notes/gl_mechanisms_2026-11-06/` |
| V. What declaring the vacuum gives | §12 numbers, §13 declared | Test M, M-J and M-J-FW, GL-JN to GL-JN4 and the parity defect, BAU, θ̄, DM; every item graded (none is a prediction of the kinematics) | `notes/test_mj_2026-10-01/`, `notes/test_mj_fold_windows_2026-11-12/`, `notes/gl_joint_*`, `notes/parity_partner_check_2026-11-11/`, `notes/theta_bar_scoping_2026-11-11/`, `notes/dm_job_scoping_2026-11-11/` |
| VI. The ledger | §14 ledger, §15 supply, §16 conclusion | the necessary conditions in full; the outside-dynamics entry test | `notes/necessary_conditions_2026-10-28/`, `notes/outside_dynamics_brief_2026-11-08/` |
| Appendices | App A doors, B tests, C sources | the record of closed routes (absorbs R-rec); the certificates | `…/split/record/`, Reading A certificates |

Rules carried over from the crux: own work cited as one `\cite{Record}` (the Zenodo deposit); external references
checked by `crux_paper/tools/inspire_bib.py` and rebuilt by `tools/assemble_bib.py`; unrefereed items marked or left
out; no GU citation; the author's conviction stays out; question (a), the cone, stays open.

Working method (as for the crux): BIG lives in a new folder `big_paper/`, started from a copy of crux.tex so the crux
stays frozen at d1bffc9. Parts are drafted into `working/draft_*.tex`, reviewed and merged one at a time, then three
referee reads by part. Length is set by the parts, not cut to a target.

## SHORT: the economical version

- Inputs: K1, strict K2, a declared vacuum. Nothing else.
- The chain: (P) → λ = −½ → (6,4) → Pati–Salam, one 16, the hypercharges, P = LR parity, T = LR parity × CPT.
- One table: selected / not supplied / declared (the crux's Table 1, reduced).
- One paragraph: why no dynamics is supplied from inside, citing BIG Part IV.
- Plain-language abstract and introduction, adapted from the crux's §1.
- Written after BIG's Parts I–II are stable, so that its citations land. *14 Nov (record update): SHORT was drafted and refereed on 13 Nov (7c81044), while BIG's Parts I–II were still the crux's text without the planned additions; `SOURCES.txt` maps its claims to BIG labels as they stood.*

## Order

1. S1 (GM): post first. Needs the arXiv endorser for gr-qc.
2. S2 (the LMS contour): independent of everything else; TIED.md refereed 13 Nov (headline downgraded); ready to draft. *14 Nov (record update): S2 drafted and refereed 13 Nov (21 pp; Section 7 split off as S2b, 9 pp).*
3. BIG and SHORT together, sharing one Zenodo DOI (the `Record` bibitem placeholder).
4. S3 and S4 (D1 decided 13 Nov: standalones), before or alongside BIG so its citations land.
5. S5 as time allows, after an INSPIRE/MathSciNet novelty pass. *14 Nov (record update): S5 was drafted and refereed on 13 Nov (14 pp); its novelty pass (S5 README, NOVELTY.txt) did not read MathSciNet, Terng 1978 in full, Gilkey's book or the gauge-natural-bundle literature.*

## Decisions (author, all taken 13 Nov)

- **D1. The lock and fg — DECIDED 13 Nov (author: "Yes, standalones").** S3 and S4 own the full proofs; BIG states
  the results and cites them (Part II for S4, Part IV for S3). This settles the lock referee's M1 (overlap): the lock
  owns the lock theorem, Schur convexity, the shapes and the no-go proofs; BIG keeps the doublet wall and the datum.
  The rest of fg (reconstruction context beyond the real structure) goes into BIG Part II. *14 Nov (record update): not yet done in big.tex, which has no bibitem for S3, S4 or S5 (its own-work bibitems are GaugeMetric and Record).*
- **D2. S6 — DECIDED 13 Nov (author: "BIG Part V only").** No hep-ph paper. The declared-vacuum results (Test M,
  M-J, GL-JN, BAU, m_R) stay in BIG Part V, each graded as model building, not as predictions of the kinematics.
- **D3. Where BIG lives — DECIDED 13 Nov (author: "Yes, new big_paper/").** `big_paper/big.tex` is a copy of the
  crux at d1bffc9 (88 pp, clean build), with `tools/` copied; the crux stays frozen. See `big_paper/README.md`.

## Titles and AI disclosure (13 Nov, author: "you can choose the titles … fix the LLM language")

- BIG: *The space of Lorentzian metrics and the Standard Model: the complete construction, its branchings and what it
  leaves to be declared*.
- SHORT: *What the space of Lorentzian metrics selects in the Standard Model, and what it leaves to be declared* (the
  crux's title; the crux is not posted). SHORT and S3 cite BIG under its new title.
- S2, S4: titles accepted by the author. S2b: *The canonical contour with the cone angle free: finite truncations of the
  black hole in a cavity*.
- S3: *A gauge-kinetic lock on the Majorana vacuum of the spectral Pati–Salam model*.
- S5: *No natural gauge field from a Lorentzian metric*.
- Every paper now ends with "Use of generative AI": tools and tasks named, model-based referee reads stated as no
  substitute for peer review, models not authors, the author takes full responsibility. It no longer claims the author
  reviewed every proof. Script: big_paper/working/paper_titles_llm_2026-11-13.py. The GM paper keeps its own approved
  statement; the crux is frozen.
- Left to the author: posting, the Zenodo DOI, the arXiv endorser, final reading.
