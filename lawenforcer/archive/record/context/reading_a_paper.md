# Context pack: Reading A paper

*24 Oct: since 22 Oct Reading A is split into three documents (fg, the lock and the record) in `spectral_route_2026-09/paper_reading_A_split_2026-10-22/`; work on them through the `submission` pack. This pack covers the integrated manuscript, which the split leaves unchanged.*

Everything needed to work on the active manuscript, *The finite geometry of the Lorentzian metric bundle: reconstruction, a classical vacuum, and dynamical tests*. The 22 September 2026 revision (60 pages, the independent-audit revision) incorporated the audit's change list, the two 21 September notes that the earlier revision left out, and the audit stages A–H. The 23 September revision (69 pages, the missing-ingredients revision) takes in the missing-ingredients notes and the two-region test, and is documented in `MANUSCRIPT_UPDATE_2026-09-23.md`; see also `PAPERS.md`.

The open question is not editorial but scientific. The audit and the 22–23 September notes leave an author decision: declare the high-scale vacuum through the D5 hard constraint (one bit) and reduce the dynamical claims, or declare a bosonic functional that evades the lock theorem (no fermion-induced functional supplies the sign without a gauge ghost; what is needed is the Li sign, not merely a multi-trace term) and test it. The 22 September status section stated both options and chose neither. The 23 September revision follows the two-region protocol's FAIL rule: it declares the vacuum through the hard constraint (`ass:vacuum`) and keeps the alternative as a stated option. If the authors choose otherwise, revise that first; it decides what the status section can claim.

Build by hand: `pdflatex main.tex` in `paper_reading_A/` until the log is clean (twice in place, three times from a clean copy), then copy `main.pdf` to `../finite_geometry_reading_A_draft.pdf`. No script runs LaTeX. Snapshot the sources into `results/<batch>_before/` before editing, then run the QA script below.

## The current build and the revisions of 26 and 27 September
- The current build is the 28 Sep gauge-field-origin revision, 82 pages; `finite_geometry_reading_A_draft.pdf` is byte-identical to `paper_reading_A/main.pdf`
- `spectral_route_2026-09/MANUSCRIPT_UPDATE_2026-09-28.md` — the 28 Sep revision: the KK line and Test HLS among the closed routes, the tested flux vacua unstable (Test FVS), the gauge fields elementary with declared kinetic terms, Test M with its Test LD caveat; certificates A.33–A.40; the same batch edits the restatement (Secs 5.1 and 9.3)
- `spectral_route_2026-09/MANUSCRIPT_UPDATE_2026-09-27.md` — the 27 Sep revision: the CCvS tension settled (the Hessian at the physical hierarchy, A.30), the Lorentzian lock rerun (A.29), Austermann's withdrawal and Siegel note cited, the enlarged tangent group (A.31) and the Gauss-block test (A.32); the same batch edits the restatement and P1
- `spectral_route_2026-09/scripts/paper_edits_2026-09-27_delivery.py` — its post-build QA (18 checks, Reading A and P1), including that every label keeps its number against `results/paper_edits_2026-09-27_before/`
- `spectral_route_2026-09/MANUSCRIPT_UPDATE_2026-09-26.md` and `scripts/lorentzian_repair_delivery.py` — the 26 Sep Lorentzian-repair revision (69 → 75 pp) and its QA (15 checks, the record of that build)
- `spectral_route_2026-09/RESULTS_2026-09-27_physical_hierarchy_hessian.md`, `RESULTS_2026-09-26_lorentzian_lock_rerun.md`, `RESULTS_2026-09-27_cm_enlarged_tangent_group.md`, `RESULTS_2026-09-27_sigma2_gauss_lead.md` — the frozen protocols the 27 Sep revision cites

## The revision of 23 September, and what it rests on
- `spectral_route_2026-09/MANUSCRIPT_UPDATE_2026-09-23.md` — what changed in the 23 Sep revision
- `spectral_route_2026-09/notes/missing_ingredients_2026-09-22/SYNTHESIS.md` — the corrections owed (§5 item 3): the "multi-trace" pointer (`sec7_spectral.tex` l.383, `sec8_status.tex` l.197 of the 22 Sep source), the "every route exhausted" wording, and the citations for the shape wall and the coset diagnosis; the lock theorem (§2.1) and the Li sign (§2.2)
- `spectral_route_2026-09/notes/missing_ingredients_2026-09-22/ADDENDUM_2026-09-23b_D5.md` — the `sec:vacuum` corrections (order one only together with CCM's photon condition; "not an input" is too strong after the lock theorem; the CCvS local-minimum tension to state)
- `spectral_route_2026-09/notes/missing_ingredients_2026-09-22/ADDENDUM_2026-09-23_other_side.md` — the vacuum-shape input identified with D5, and the revised input count (§4)
- `spectral_route_2026-09/RESULTS_2026-09-23_two_region_boundary.md` — the two-region boundary test and its FAIL
- `spectral_route_2026-09/notes/missing_ingredients_2026-09-22/working/P4_referee.md` — the lock theorem in full (R1-12)

## The revision of 22 September, and what it says
- `spectral_route_2026-09/MANUSCRIPT_UPDATE_2026-09-22.md` — what changed, item by item, and the one departure from the audit's list
- `spectral_route_2026-09/AUDIT_2026-09-22_independent.md` — the change list (§4) and the stage updates (§5–8)
- `spectral_route_2026-09/SUMMARY_2026-09-22_return.md` — the verdict in one page
- `spectral_route_2026-09/CANDIDATES_2026-09-22.md` — boundary values and shape coefficients

## The manuscript
- `spectral_route_2026-09/paper_reading_A/main.tex` — preamble, abstract, `\input` order, inline bibliography
- `spectral_route_2026-09/paper_reading_A/sec3b_correlated.tex` — the correlated image, the truncated potential and the no-tree-vacuum proposition
- `spectral_route_2026-09/paper_reading_A/sec7_spectral.tex` — the spectral scenarios, `sec:vacuum`, and the three subsections added on 22 Sep: `sec:rg`, `sec:twist`, `sec:a6`
- `spectral_route_2026-09/paper_reading_A/sec8_status.tex` — status, failures, and what a complete account still requires
- `spectral_route_2026-09/paper_reading_A/sec*.tex` — all sections (the section 9 EFT, `thm:eft-vacuum`, already carries the Li sign)
- `spectral_route_2026-09/paper_reading_A/app*.tex` — the certificate register, including A.23–A.26 (A.25 the lock theorem and the vacuum datum, A.26 the two-region calculation)
- `spectral_route_2026-09/scripts/missing_ingredients_delivery.py` — the 23 Sep post-build QA (13 checks): the 22 Sep checks plus the new labels, bibliography entries, A.25/A.26 paths and the unedited sections against `results/missing_ingredients_before/`
- `spectral_route_2026-09/scripts/audit_integration_delivery.py` — the 22 Sep post-build QA: log, labels, references, citations, delivered copy, and that the withdrawn phrasings stay gone; running it overwrites `results/audit_integration_manifest.json`, so restore that file afterwards

## The evidence behind the new sections
- `spectral_route_2026-09/RESULTS_2026-09-22_*.md` — stages A–H, frozen protocols with results
- `spectral_route_2026-09/VACUUM_PRIORITIES_2026-09-21.md` — the general seed; read its vacuum verdicts through audit error E1
- `spectral_route_2026-09/TWISTED_EXTENSION_2026-09-21.md` — the full-grading twist; P1 holds on the Hermitian slice only
- `spectral_route_2026-09/RESULTS_2026-09-21_correlated_fluctuations.md` — the image the paper's section 3b rests on

## Companions and classifications
- `spectral_algebra_paper/y14_cartan_spin_finite_algebra.tex` — the `[Finite]` companion (27 pp, rebuilt 2026-09-22); its thm:variational and premise D5 are the vacuum datum the 23 Sep notes identify
- `series/paper1_kinematic_core.tex` — probably the `[Kinematic]` companion (the title differs; an open question)
- `spectral_route_2026-09/PROMOTION_MEMO_2026-09-18_core_proofs_II.md` — which geometric-core statements are theorems and which are conditional
