# Manuscript update: the physical-hierarchy revision (27 September 2026)

`paper_reading_A/` now carries the pending paper items listed in `../PAPERS.md` on 26–27 September. The same batch
edits the restatement (`../restatement_paper/`) and adds one citation sentence to P1
(`../series/paper1_kinematic_core.tex`).

The Reading A draft goes from 75 to **77 pages** and is dated "27 September 2026 (physical-hierarchy revision)".
The delivered copy `finite_geometry_reading_A_draft.pdf` is byte-identical to the build.

## What changed in Reading A

- **The CCvS tension is settled** (`sec7_spectral.tex`, after `ass:vacuum`; certificate A.30). The paragraph that
  left the Δ-Hessian at the physical hierarchy open now states the result of
  `RESULTS_2026-09-27_physical_hierarchy_hessian.md`.
  - The six shape directions have mass squared −2c₂ + 4c₄(m(e_R)² + m(u_R)²). This is non-negative only once the
    Dirac masses reach the Majorana mass.
  - CCvS's point is exactly marginal, with massless leptons, and its full Hessian has a tachyonic Σ direction.
  - At v/w ~ 10⁻¹² the six directions are tachyons at −2c₂, so the Standard-Model vacuum is a saddle. The constraint of
    `ass:vacuum` restricts the fluctuation space; it is not a choice of background.
  - `sec8_status.tex`'s list of remaining tests drops the Δ-Hessian and gains a superselection form of `ass:vacuum`.
- **The Lorentzian lock rerun** (`rem:lorentzian-lock`; certificate A.29).
  - The "formally inconclusive" qualifier is removed.
  - The remark and A.29 now record `RESULTS_2026-09-26_lorentzian_lock_rerun.md`. It used an analytic derivative
    check and a fresh seed: 0 counterexamples in 90 000 rank-one-preferred cases, label LOCK HOLDS.
- **Austermann's withdrawal** (`sec1_intro.tex`, `main.tex`).
  - The introduction, which credits him with the shared kinematic facts, now cites his 15 Sep correction notice
    (doi:10.5281/zenodo.20447801) and his pre-registered no-go (doi:10.5281/zenodo.22779766).
  - Both withdraw the claim that no gauge group is assumed, the frame-free bidoublet reading and his Gauss-equation
    Yang–Mills term.
  - His no-go also finds the zero centraliser, the first reason of `sec:reading`.
- **His Siegel note** (`rem:euclid`, after `prop:euclid`). The same identity, stated in his no-go record (public
  16 Sep), is cited.
- **The Gauss-block test** (`sec9_dynamics.tex`, after `eq:positive-potential`; certificate A.32).
  - κ(t² − q) = 2κσ₂(G_H) is the squared violation of the rank-one equations, and ‖S‖² that of the product
    equations: the vacuum datum in quadratic form.
  - No Gauss-equation term of the construction supplies them (`RESULTS_2026-09-27_sigma2_gauss_lead.md`).
- **The enlarged tangent group** (`sec8_status.tex`'s closed routes; certificate A.31; bibliography
  `CMunification`). Chamseddine–Mukhanov on SO(7,7) has the indefinite SO(6,4) Yang–Mills form and indefinite-norm
  fermions, both repaired only by a Pati–Salam majorant (`RESULTS_2026-09-27_cm_enlarged_tangent_group.md`).
- **Bookkeeping.**
  - Three bibliography entries: `AustermannNotice`, `AustermannNoGo`, `CMunification`.
  - Certificate entries A.30–A.32, and the rerun paragraph of A.29.
  - The introduction's pointer to the certificates is updated.

No numbered environment was added or removed: every one of the 135 labels keeps its number, so the restatement's
numbered citations of Reading A (Thm. 7.3, Rem. 7.4, Rem. 7.5, Prop. 7.6, Thms. 4.4–4.8, …) still hold.

## QA

`scripts/paper_edits_2026-09-27_delivery.py` passes **18/18** and writes `results/paper_edits_2026-09-27_manifest.json`.
- **Reading A (A1–A14).**
  - The log is clean: no error, undefined reference, overfull box or LaTeX warning.
  - Labels are unique, references and citations resolve, and the delivered copy matches the build.
  - Every label keeps its number.
  - No withdrawn phrase survives. Each of the seven was checked to be present in the pre-edit sources, so the check
    is not vacuous.
  - The new bibliography entries are cited, and every path named in A.29–A.32 exists.
  - The numbers quoted match `results/phh_run.json`, `cmk_run.json`, `llr_rerun.json` and `sgl_tests.json`.
  - Only the seven revised sources changed.
- **P1 (P1–P4).**
  - The log is clean, and the page count is 27 (unchanged).
  - Citations resolve.
  - The phrases that `scripts/585_foundation_contract_audit.py` tests are intact. That script itself points to
    `FOUNDATION_CONTRACT_v94.md` at the root, which moved to `canon/` on 22 Sep, so it does not run as it stands.
  - The source differs from its snapshot only by the added text.
- **The earlier Reading A QA scripts.** `lorentzian_repair_delivery.py` and the ones before it are the record of
  their revisions and were not rerun on this build. Their revision-specific checks (the date line, the set of changed
  sources) are superseded. Before the edit they passed 15/15, and their manifests were rewritten byte-identically.

## Snapshots

- Reading A: `results/paper_edits_2026-09-27_before/` (sources, PDF, log and aux, with `SNAPSHOT_SHA256.json`).
- The restatement: `../restatement_paper/before_2026-09-27/`.
- P1: `../series/before_2026-09-27/`.

## The restatement and P1

- **The restatement** (29 → 29 pp). `restatement_paper/checks/restatement_delivery_2026-09-27.py` passes 11/11.
  - Open problem (a) becomes a settled paragraph, "The local question" (A15), and the remaining problems are
    re-lettered (a)–(c).
  - `rem:lockscope`, open problem (a) (formerly (b)) and the conclusion drop the "formally inconclusive" qualifier.
  - The Austermann credit (§1) cites his withdrawal.
  - The closed routes gain the enlarged tangent group (A16).
  - Appendix row A14 cites the rerun; rows A15 and A16 are new. Three bibliography entries are added.
- **P1** (27 → 27 pp). One sentence after the Austermann credit in the introduction cites his withdrawal, with two
  bibliography entries. P1's status stays REFERENCE; this is a citation correction only.
