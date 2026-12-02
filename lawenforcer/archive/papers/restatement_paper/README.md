# Restatement paper (23–24 September 2026, revised 26–29 September and 7, 10, 12, 14, 15 and 16 October 2026)

*What the space of Lorentzian metrics selects in the Standard Model, and what must be declared*
(L. McCurrach). Status: **DRAFT**, 41 pp. Its submission draft of 22 Oct, a separate copy, is in
`submission_draft_2026-10-22/` (see `CHANGES.md` there).

One paper, in proposition–proof form, on what the space of Lorentzian metrics selects in the Standard
Model, what it cannot supply, and what must be declared. **Since 7 October it carries the kinematic
answer only** (40 → 33 pp; see "Revision of 7 October 2026" below):
- the detail of the dynamics and the pre-registered tests is summarised;
- that detail is cited to the full 40-pp draft of 29 September, which is kept as the snapshot
  `before_2026-10-07/restatement.tex` and cited in the paper as [RSFull];
- the later tests are cited to their own records;
- theorem numbers changed on 7 Oct, and the section below maps old numbers to new.

Main results A–F are stated in Section 1.2.

- **What the fibre selects** (Sections 2–4).
  - The DeWitt inertia (6,4) for a Lorentzian base and λ < −1/4 gives the Pati–Salam compact type,
    not SO(10), which needs a Euclidean base with λ > −1/4.
  - It also gives one chiral 16 with the observed hypercharges.
  - Spacetime parity acts on the fibre as left–right parity (Proposition 3.6).
  - It gives the KO-six real structure and, under the premises D1–D4 of the Cartan paper, the
    spectral Pati–Salam finite *algebra*. The Chamseddine–Connes bimodule is the only carrier that
    admits a quark Yukawa coupling (Remark 4.3, Test MC, 1 Nov), so the module is selected by the
    observed fact that quarks are massive; it is no longer an additional module choice.
  - Every compatible complex structure has type (3,2), and a pure-spinor vacuum leaves exactly the
    Standard Model.
- **The finite geometry and its Lorentzian composition** (Section 5, Proposition 5.1, Main Theorem C).
  - The candidates are the real structures J₊, J₋ and the Krein forms 1, γ_F, χ₊, χ₋.
  - Every admissible finite Dirac operator has real mass shells only for β_F = γ_F.
  - The fibre's own Krein form χ₋ makes the Majorana-type directions tachyonic.
  - (J₋, γ_F) is the unique datum that also keeps the Majorana mass; its fermions are Majorana–Weyl.
- **The gauge bundle: what the fibre fixes and what it does not supply** (Section 6).
  - The Lorentz centraliser is zero and the holonomy of the fibre is Lorentz, so the Pati–Salam bundle is
    separate (Proposition 6.1, Corollary 6.2, Proposition 6.3).
  - Section 6.1, condensed, covers where the gauge fields could come from:
    - Kaluza–Klein reduction on an abstract copy of the null-direction space supplies the gauge fields
      but no viable theory around them;
    - composite majorant vectors are excluded;
    - so the gauge fields are taken to be elementary (Remark 6.5).
  - The global form (Section 6.2):
    - G_F = (Spin(1,3) × PS)/Z2, with (−1)^F = exp(3πi(B−L));
    - it exists on every oriented four-manifold;
    - an elementary (4̄,1,2) scalar is not admissible;
    - Z2 strings form at Pati–Salam breaking (check A23).
- **The spectral action does not select the vacuum** (Section 7). Throughout it, D_F means the Euclidean
  D_E.
  - The homogeneous action, Schur convexity, and the gauge-kinetic lock with its proof (Theorem 7.5).
  - The extensions to curved, compact and flat gauge backgrounds and to Lorentzian signature are stated
    in Remark 7.6 and proved in the full draft: curved and compact backgrounds for completely monotone
    cutoffs (a scan for other admissible ones), flat gauge backgrounds class by class for completely
    monotone cutoffs, and Lorentzian signature for the one-sided cutoff class whose profile vanishes to
    second order.
  - Li's sign (Proposition 7.7).
  - The doublet wall (Proposition 7.8), with the 7 Oct correction that its Peccei–Quinn phase holds for
    one family only (Test DIP).
  - Boundaries (Remark 7.9).
- **The vacuum datum** (Section 8). It is one condition (Assumption 8.7).
  - The local question (Remark 8.8).
  - Topology does not supply the whole datum: the charge bit survives holonomies, fluxes and orbifold
    parities (Propositions 8.9–8.10).
  - The principles examined (Remark 8.11).
- **What the failed routes have in common** (Section 9, new; labelled a diagnosis, not a no-go theorem).
  It sorts them into four classes:
  - the fibre's geometry does not see the Pati–Salam directions;
  - the sign that selects Pati–Salam is general relativity's sign of its non-propagating components;
  - bulk fermion traces are Schur-convex;
  - identifications impose relations that nature does not obey.

  A boundary/topology heuristic is added. Later on 7 Oct the Kac–Moody paragraph was added: no K(E10)
  spinor carries one fibre chirality. It is a theorem (check A26).
- **Conclusion** (Section 10).
  - It covers what the construction selects, what it does not supply and what is declared; input (iii) is
    updated for three families.
  - It sums up what the construction predicts: almost nothing beyond generic left–right-symmetric
    Pati–Salam (details in Appendix A).
  - Open problems: strong CP is added.
- **Appendix A**, the pre-registered tests of the declared construction:
  - Test DIP;
  - Tests A, C and M, with T4, the map and LD;
  - the later completions, BAU to M-Sigma;
  - BAU-D and M-J, described there as frozen but not run. In fact BAU-D was reopened and run on 8 Oct (H2
    DELTA-DEPENDENT/MAJOR, H1 UNDECIDED; commit 6e051c9), and M-J was closed without a run. The submission draft
    corrects the paper.
- **Appendix B**: sources and numerical checks A1–A31 (A29–A30 added 12 Oct, A31 on 16 Oct). A24 (Test DIP), A25 (the later tests), A26 (the
  K(E10) kill test, with the Kac–Moody paragraph), A27 (the volume element) and A28 (the fibre metric characterised
  by the diffeomorphism symmetry) are new; A1–A23 keep the labels of the full draft.

**Before submission:** make the full draft [RSFull] publicly accessible (for example a Zenodo record or an
ancillary file), since the paper cites it for the extensions it summarises (referee item S7).

## Files

| file | what |
|---|---|
| `restatement.tex` | the source; self-contained (inline bibliography, no figures) |
| `restatement.pdf` | the build |
| `checks/restatement_checks.py`, `restatement_checks2.py`, `restatement_checks3.py` and their `*_run1_output.txt` | numerical checks cited as (A1): inertia, centraliser, dressing ranks, φ concavity, doublet coefficients; cone Takagi values, Peccei–Quinn invariance and the doublet quadratic form on the full 32-dimensional space, commutant dimensions; the two-family commutant |
| `checks/referee/REPORT_sources.md` | independent source and citation review |
| `checks/referee/rp1`–`rp5b` and `REPORT_proofs.*` | independent proof and number review (scripts, outputs, write-up) |
| `checks/referee/DISPOSITION.md` | what was done with each review finding |
| `checks/restatement_delivery_2026-09-26.py` and its `_manifest.json` | QA of the 26 Sep revision (13/13) |
| `checks/restatement_checks4.py`, `restatement_checks4_run1_output.txt` | check (A23): the spin–Pati–Salam global form (kernel, admissibility, SM obstruction, w₂(Sym²E) = w₁², π₁ of the vacuum manifold) |
| `checks/restatement_delivery_2026-09-29.py` and its `_manifest.json`; `before_2026-09-29/` | QA of the 29 Sep revision (11/11) and its pre-edit snapshot |
| `before_2026-09-26/` | the sources, PDF and log before the 26 Sep revision |
| `checks/restatement_delivery_2026-09-27.py` and its `_manifest.json` | QA of the 27 Sep revision (11/11) |
| `before_2026-09-27/` | the source, PDF, log and aux before the 27 Sep revision, with `SNAPSHOT_SHA256.json` |
| `checks/cut_2026-10-07_assemble.py`, `checks/cut_2026-10-07/*.tex`, `checks/cut_2026-10-07_manifest.json` | the 7 Oct cut: the recipe that builds `restatement.tex` from the snapshot (kept line ranges with declared substitutions, plus the new text blocks) and its manifest of segment hashes |
| `checks/restatement_delivery_2026-10-07.py` and its `_manifest.json`; `before_2026-10-07/` | QA of the 7 Oct revision (15/15) and its pre-edit snapshot: the full 40-pp draft of 29 Sep, with `SNAPSHOT_SHA256.json` |
| `checks/referee/REPORT_cut_2026-10-07.txt`, `checks/referee/DISPOSITION_cut_2026-10-07.txt` | the independent referee report on the cut (9 must-fix, 16 should-fix, 14 optional) and what was done with each finding |
| `checks/ke10_paragraph_2026-10-07_apply.py` and its `_manifest.json` | the 7 Oct (later) addition: six edits at exact anchors of the committed text of f063dd0, adding the Kac–Moody paragraph, check A26 and seven bibliography entries |
| `checks/restatement_delivery_2026-10-07_ke10.py` and its `_manifest.json` | QA of that addition (12/12) |
| `checks/gauge_metric_2026-10-10_apply.py` and its `_manifest.json`; `checks/gauge_metric_2026-10-10/`; `checks/volume_principle_2026-10-10/` | the 10 Oct addition: twelve edits at exact anchors of the committed text of 72c3ee9 (the Section 2 blocks, Main Theorem A, the abstract, the introduction, Sections 3 and 9, the Conclusion, checks A27–A28, six bibliography entries); the block sources, check scripts and draft notes |
| `checks/restatement_delivery_2026-10-10_gauge.py` and its `_manifest.json` | QA of that addition |
| `checks/gauge_principle_2026-10-12_apply.py` and its `_manifest.json` | the 12 Oct revision: fourteen edits at exact anchors of the committed text (the gauge condition as premise; Remarks rem:lambda, rem:volume, new rem:so4; Section 9; Conclusion; checks A28–A30; two bibliography entries) |
| `checks/restatement_delivery_2026-10-12_principle.py` and its `_manifest.json` | QA of that revision; it replaces the one 10 Oct check that required the old wording of Main Theorem A |
| `checks/observers_2026-10-12_apply.py` and its `_manifest.json` | the 12 Oct (later) edit: three edits at exact anchors of the committed text of ff5f001 (the escape clause of rem:observers, its echo in Section 9, two bibliography entries) |
| `checks/restatement_delivery_2026-10-12_observers.py` and its `_manifest.json` | QA of that edit; it replaces the principle QA's K7 for the current text |
| `checks/wb_sector_2026-10-14_apply.py` and its `_manifest.json` | the 14 Oct edit: seven edits at exact anchors of the committed text of 643f72e (the sentence after prop:chargebit, the outcome list and the W_B row of rem:principles, the Conclusion, check row A25 in two parts, the bibliography entry Completions) |
| `checks/restatement_delivery_2026-10-14_wb.py` and its `_manifest.json` | QA of that edit; it replaces the observers QA's K7 for the current text |
| `checks/martin_citation_2026-10-15_apply.py` and its `_manifest.json` | the 15 Oct edit: two edits at exact anchors of the committed text of a73a233 (one sentence after prop:spinps-fields citing Martin 1992; the bibitem Martin1992) |
| `checks/restatement_delivery_2026-10-15_martin.py` and its `_manifest.json` | QA of that edit; it replaces the W_B QA's K7 for the current text |
| `checks/sign_reading_2026-10-16/` and `checks/sign_reading_2026-10-16_manifest.json` | the 16 Oct edit: seven edits at exact anchors of the committed text of 6efa277 (Remark rem:sign and its Euclidean sentence in rem:lambda, the inventory sentence, the observer's Euclideanisation scoped, a pointer in rem:volume, check row A31, the bibliography entries GaugeMetric and LMS) |
| `checks/restatement_delivery_2026-10-16_sign.py` and its `_manifest.json` | QA of that edit; it replaces the Martin QA's text pin for the current text |

## Build

Run `pdflatex restatement.tex` (MiKTeX) three times from a clean folder, or twice in place, until
the log has no error, no undefined reference and no overfull box.

## Edit of 14 November 2026 (43 → 44 pp): two corrections from the requirements audit

The paper is retired (`PAPER_PLAN.md`: rebuilt as the crux, now BIG), but the audit
(`spectral_route_2026-09/notes/requirements_audit_2026-11-13/NOTE.md` §7, refereed twice) named two of its lines, and
the author asked for the fixes to be made. Applied by hand, in both copies (`restatement.tex` and
`submission_draft_2026-10-22/restatement.tex`); git holds the text before.
- Section `sec:doublet`, after "The splitting of the doublets remains an input in every case": the three-family result
  of Test II-3F (exact degeneracy on the inner-fluctuation span; 5 × 10⁻⁹ to 6 × 10⁻⁵ of the largest eigenvalue of the
  Majorana mixing term, of texture-dependent sign, in the declared content, except with T0, where the up-type doublet
  is heavier by 1.4 × 10⁻³ of it; octets and the (3,2)_{7/6} leptoquarks degenerate with them; a (15,2,2) mass of at least
  10⁻⁶ of it gives a b–τ doublet lowest). The sentence asserting the three-family case had no computation behind it.
- "What is declared", item (v): it read "two tunings of f₂Λ², for m_R/Λ and v/Λ", which is wrong as written. It now
  reads: the two scalar masses that set m_R and v, tuned against the natural mass g·M̄_Pl ≈ 1.3 × 10¹⁸ GeV that the
  spectral action gives the scalars once Newton's constant fixes f₂Λ², by about 10⁻⁹ and 4 × 10⁻³² in mass squared.
  Item (iv) names the colour-octet doublets.
- New bibliography entry `ReqAudit`. Both copies build clean at 44 pages, with no error, undefined reference or
  overfull box. Not refereed after the edit.
- Later on 14 Nov, from Test BNL (`spectral_route_2026-09/notes/box_null_loops_2026-11-14/NOTE.md` §7, refereed, no
  MUST), in both copies:
  - one sentence after the II-3F summary: at one loop the top doublet is still never the lightest, because the scalar
    loop is the same on all these doublets and the gauge loops shift each in proportion to its (15,2,2) fraction (1/4
    for the top doublet, 0 and 1 for two down-type doublets);
  - new bibliography entry `BNL`.
  Both copies still build clean at 44 pages.

## Edit of 16 October 2026 (40 → 41 pp): where the sign comes from, and what it means

**What.** New Remark `rem:sign`, right after Remark `rem:lambda` in Section 2, with five companion edits. Drafted by the
session that brought the record in line with the 15–16 Oct λ-line results (`checks/sign_reading_2026-10-16/`, with
`EDIT_LIST.md`), applied on the author's instruction by `checks/sign_reading_2026-10-16/apply_draft.py --really --scope`:
seven exact-anchor edits on the committed text of 6efa277, with `checks/sign_reading_2026-10-16_manifest.json`.
- **Remark `rem:sign`** (Remark 2.11). Three items:
  - the sign λ < −1/4 needs the full diffeomorphism group: the gauge planes of volume-preserving diffeomorphisms are
    null for every G_λ, adding the Weyl rescalings forces the degenerate λ = −1/n, and both restricted formulations leave
    the (6,3) form on V₀, whose compact type makes the 16 vector-like;
  - read over complex null covectors, the gauge condition gives G_{−1/2} for any nondegenerate complex metric, so it
    holds in Euclidean signature; it fixes the sign, not a contour;
  - for Λ ≤ 0 the sign is the condition for the Liu–Marolf–Santos contour rule to agree with thermodynamics at the level
    of the symbol (ρ > 0 on the window −1 < λ < −1/n; ρ = 1 at −½); for Λ > 0 the conformal-Killing gauge modes on Sⁿ
    break the rule's premise.
- **`rem:lambda`.** The Euclidean sentence now includes condition (a) over complex covectors (S1); the inventory sentence
  takes the gauge-metric paper's fourth-version form (S2); "the observer's Euclideanisation" is scoped to the Wick
  rotation followed by the ultralocal flip of the trace, one contour for every momentum (S6), following the
  covariant-contour note (`../spectral_route_2026-09/notes/covariant_contours_2026-10-15/NOTE.md` §6 item 9).
- **`rem:volume`.** One sentence: what forces the sign of the conformal direction is the full diffeomorphism group (S7).
- **Checks.** Row A31 (the extension study's D5 and D5′, exact; the fourth version's ancillary checks, 134); Section 1.4
  says (A1)–(A31) (S3, S4).
- **Bibliography.** `GaugeMetric` is the fourth version (15 Oct); new entry `LMS` (S5).
- **Layout.** 41 pp (40 before); the log is clean apart from the two underfull boxes the committed build already had.
  `prop:volume` and `rem:volume` move from 2.11, 2.12 to 2.12, 2.13; Section 3 onwards keeps its numbers.
- **Review.** No independent referee pass was run. The remark was checked by hand against the extension report
  (`../gauge_metric_paper/extension_2026-10-15/REPORT.md` D5, D5′) and the gauge-metric paper's fourth version (Prop 3.6,
  Rem 3.7, Thm 6.3, Cor 6.4, Rem 6.5, Sec 10; numbers confirmed in `gauge_metric.aux`).
- **QA:** `checks/restatement_delivery_2026-10-16_sign.py`. It pins the text to 6efa277 plus these seven edits, so it
  replaces the Martin QA's text pin for the current text.

## Edit of 15 October 2026 (40 pp): Martin 1992 cited for the order-parameter rule

**What.** The 14 Oct gauge-bundle survey (`../spectral_route_2026-09/notes/gauge_bundle_mechanisms_2026-10-14/`,
`working/C_uv_k2prime.txt` sec. C2, Martin read in full) found that the paper's rule for the Higgs sector is prior art.
Proposition prop:spinps-fields makes every admissible boson c-even (even SU(4) quadrality), so an elementary (4bar,1,2)
cannot break Pati-Salam and c = exp(3 pi i (B-L)) survives (Corollary cor:spinps-strings). For order parameters this is
the criterion for gauged R-parity of S. P. Martin, Phys. Rev. D 46 (1992) R2769, hep-ph/9207218 (his eq. 6: even
SU(4)_PS quadrality). Applied by `checks/martin_citation_2026-10-15_apply.py`: two exact-anchor edits on the committed
text of a73a233, with a manifest beside it.
- **After Proposition `prop:spinps-fields`.** One sentence: for the order parameters the rule is Martin's criterion for
  gauged R-parity in Pati-Salam form; here it follows from the global form of the fermions rather than being imposed,
  and it applies to every boson.
- **Bibliography.** New entry `Martin1992`, after `WanWang` (it is reference [75]; later entries move up by one).
- **Layout.** The paper stays at 40 pp; the log is clean.
- **QA:** `checks/restatement_delivery_2026-10-15_martin.py`, 12/12. It pins the text to a73a233 plus these two edits, so it
  replaces the W_B QA's K7 for the current text.
- **Record.** The K2 screen note gains a dated addendum
  (`../spectral_route_2026-09/notes/k2_uv_screen_2026-10-11/NOTE.md`, 15 Oct): G2 is prior art, and K2' adds only
  Martin's gauged matter parity.

## Edit of 14 October 2026 (40 pp): the holonomy sector of W_B is a declared alternative

**What.** The restatement recorded the W_B holonomy sector, as a superselection of the six shape directions, as
undecided (Test S, label MARGINAL: "a window opens only at a lower W_R mass, not tested"). Test S-nu tested that
window (`../spectral_route_2026-09/RESULTS_2026-10-13_testS-nu_link_consistent_W_B.md`, frozen e49ee447, refereed,
run 1): OVERLAP, P_U SUPERSELECTED. With each heavy spectrum's leptogenesis computed at its own link W_R mass,
strict passes at 1.0-2.4e13 GeV clear the pre-registered margin up to 26-fold at exact fixed points of the link,
robustly under X-parity P. Applied by `checks/wb_sector_2026-10-14_apply.py`: seven exact-anchor edits on the
committed text of 643f72e, with a manifest beside it.
- **After Proposition `prop:chargebit`.** The W_B holonomy sector, as a superselection, is a declared alternative
  (was: left undecided).
- **Remark `rem:principles`.** The list of outcomes reads "a declared alternative" where it read "undecided"; the
  W_B row gives the OVERLAP with its numbers (the leptogenesis at the spectra's own link W_R mass, 1-2.4e13 GeV, the
  margin cleared up to 26-fold under one X-parity; the sector holds the vacuum metastably).
- **Conclusion.** The sector holds the vacuum as a metastable choice for spectra that make the baryon asymmetry at
  their own link scale. That replaces the datum by further declared inputs (the sector, its compact space and
  stabilisation, brane families and a bulk carrier) rather than deriving it, and the sector's own stability is not
  tested.
- **Check row A25 and the bibliography entry Completions** add Test S-nu (protocol and scripts; dates to 13 Oct).
- **Layout.** The W_B row and the sentence before the remark keep the old line counts, so the table still ends page
  29 and the paper stays at 40 pp.
- **QA:** `checks/restatement_delivery_2026-10-14_wb.py`, 12/12. It pins the text to 643f72e plus these seven edits, so it
  replaces the observers QA's K7 for the current text.

## Edit of 12 October 2026, later (40 pp): the escape clause of the observers remark

**What.** Remark `rem:observers` excluded a physical observer field by GW170817 "unless a symmetry enforces
c₃ = −c₁". The time-direction scoping note of 12 Oct
(`../spectral_route_2026-09/notes/time_direction_scoping_2026-10-12/NOTE.md`, §3; refereed with Test TT) found that
escape open but useless, and the remark now says so. Applied by `checks/observers_2026-10-12_apply.py`: three
exact-anchor edits on the committed text of ff5f001, with a manifest beside it.
- **Remark `rem:observers`.** Three items follow the GW170817 bound.
  - c₃ = −c₁ alone leaves Maxwell's term. With the unit constraint that is electrodynamics in a nonlinear gauge
    (Escobar–Urrutia), so its preferred frame is unobservable.
  - A physical frame needs c₃ = −c₁ imposed against the induced c₃ = 0, a tuning to better than one part in 10⁶. It
    also needs a declared c₂ > c₁. The gravitational bounds then allow it at the lower end of the range, and at the
    upper end only with a further tuning c₂ ≈ c₁ (Oost–Mukohyama–Wang).
  - In the cosmological background it supplies the polarisation again and nothing more. The complex structure needs a
    spatial axis, and an isotropic universe supplies none (Saadeh et al.).
- **Section 9.** The sentence that repeated the escape clause now matches.
- **Bibliography.** Added EscobarUrrutia and SaadehIsotropy.
- **QA:** `checks/restatement_delivery_2026-10-12_observers.py`, 12/12. It pins the text to ff5f001 plus these three
  edits, so it replaces the principle QA's K7 for the current text.

## Revision of 12 October 2026 (39 → 40 pp): the selection rests on the gauge condition

**What.** The selection results use only the sign λ < −1/4. Until now the paper took that sign from general relativity
and characterised the value −1/2 by the gauge condition. The gauge condition is now the premise: it forces the sign
(Corollary `cor:conformalsign`) and fixes the value (Theorem `thm:gauge`). Applied by
`checks/gauge_principle_2026-10-12_apply.py` (fourteen exact-anchor edits; manifest beside it).
- **Referee.** An independent referee report (12 Oct) was applied before the commit:
  - the sign statements no longer assume a positive overall factor;
  - the measure weight is scoped to the cutoff that produces it;
  - rem:so4 says the diffeomorphism-gauge planes and the internal so(4) type meet in V_− but no connection passes
    between them (Corollary cor:separate);
  - the Section 9 heading now reads "the sign of gravity's gauge structure";
  - the companion is cited without a repository path.
- **Abstract, Main Theorem A, Conclusion.** The premise is the gauge condition (pure-gauge directions of light-like
  waves have zero norm, gravitons positive). The sign λ < −1/4 follows; the selection uses only the sign.
- **Remark `rem:lambda`.**
  - The premise is stated explicitly. "The sign of the conformal mode in GR" is now a consequence, not an import.
  - A new bullet, "The chain", cites the companion paper's third version (`../gauge_metric_paper/`):
    - the Fierz–Pauli closure;
    - the canonical reduction for every observer (λ/(1+λ));
    - the one-loop measure, whose weight is log((1−n/2)/(1+nλ));
    - the inventory: each other route adds a dynamics and one choice.
- **Remark `rem:volume`.**
  - The volume Hessian agrees with G_{−1/2} only in the variables g_μν: the inverse metric (the Dirac symbol) gives
    +1/2, and frames give −1.
  - It is off shell.
  - This is Test VH's finding and the companion's Prop. 7.4.
- **New Remark `rem:so4`** in Section 6, after `rem:observers`.
  - The so(4) factor's space V_− receives the diffeomorphism-gauge planes of light-like waves isomorphically, yet
    carries no metric-generated connection.
  - The only so(4)-valued object needs a dynamical observer, which is the Einstein–aether reading bounded in
    `rem:observers`.
  - Source: `../spectral_route_2026-09/notes/so4_soldering_2026-10-12/`.
- **Section 9.** The G_{−1/2} projection maps the lapse-and-shift directions isomorphically onto V_−.
- **Checks.**
  - A28 now cites the companion's 87 ancillary checks.
  - New: A29 (Tests DH and VH) and A30 (the so(4) checks, 31/31).
  - The checks table is split so that it fits the page.
- **Bibliography.** Added GiuliniKiefer and GaugeMetric. The companion is cited without an author, as its draft has no
  author line.
- **QA:** `checks/restatement_delivery_2026-10-12_principle.py`, 11/11. Referee report and disposition:
  `checks/referee/REPORT_principle_2026-10-12.txt`.

## Addition of 10 October 2026 (33 → 39 pp): the fibre metric characterised by the diffeomorphism symmetry

**What.** Section 2 gains a theorem that characterises the DeWitt parameter by a gauge condition. Source:
`../spectral_route_2026-09/notes/lambda_from_geometry_2026-10-10/NOTE.md`.
- **Lemma `lem:quadric` and Theorem `thm:gauge`, in the general form since the second revision.** The gauge plane
  N_k = {k⊙ξ} is the principal symbol of the diffeomorphism action, i.e. the pure-gauge modes of a wave with covector
  k. Let B be a bilinear form on Sym²T*, not assumed symmetric or invariant.
  - B vanishes on N_k for every k in an open set of null covectors (any indefinite signature, n ≥ 3) iff B is a
    multiple of G_{−1/2}.
  - B has a product gauge symbol Φ(k)M(ξ,η), i.e. a minimal ghost operator, iff B = cG^M_{−1/2}. No base metric is
    used.
- **Proposition `prop:gaugestructure`.**
  - N_k^⊥ is the harmonic condition.
  - N_k^⊥/N_k is the positive graviton space, of dimension n(n−3)/2.
  - The inertia is (n(n−3)/2 + n, n), i.e. (6,4) = (2 + 4, 4).
- **Corollary `cor:conformalsign`.** Null gauge planes force the conformal sign: they need n negative directions,
  and the traceless sector supplies only the n − 1 shifts. This is the sign λ < −1/4 that the selection results
  use.
- **Corollary `cor:psgauge`.** The Pati–Salam compact type follows. It depends only on the sign.
- **Second characterisation.** Proposition `prop:volume` and Remark `rem:volume`: the volume element.
- **Premises.**
  - Main Theorem A keeps its hypothesis "λ < −1/4, the sign of the conformal mode". It adds that within this range
    the gauge condition characterises λ = −1/2.
  - The abstract, the introduction, Section 3 (the majorant Σh²), Section 9 (the four negative directions; the
    Kac–Moody clause) and the Conclusion mention the characterisation.
  - Remark `rem:lambda` is rewritten: λ = −1/2 is characterised, not derived. The premise is that the fibre metric is
    the graviton's field-space metric with null gauge modes (the minimal-gauge, or Vilkovisky, choice). Within the
    DeWitt family part (b) is known (Giacchini–de Paula Netto–Shapiro 2020; Vilkovisky 1984).
- **Refereed** (10 Oct). The mathematics is correct. The framing was corrected from "fixed" to "characterised", and
  the prior art was added. Findings and dispositions: `checks/gauge_metric_2026-10-10/DRAFT_NOTES.md`.
- **Revised again after the outside review** of the standalone paper (10 Oct, later; 38 → 39 pp).
  - Theorem `thm:gauge` is in its general form, with Lemma `lem:quadric` and a Step 0 for the antisymmetric part.
  - Corollary `cor:conformalsign` is new.
  - Γ is twice the differential of vol, not its gradient.
  - Remark `rem:volume` explains the volume Hessian: vol is a density of weight one, and the rank-one shears that
    generate N_k have affine Jacobians.
  - Remark `rem:lambda` notes that the observer's six-plane is Sym²R³ = 1 ⊕ 5 under spatial rotations.
- **New checks.**
  - A27: `checks/volume_principle_2026-10-10/`, 21 checks.
  - A28: `checks/gauge_metric_2026-10-10/`, 11 checks, plus the standalone paper's
    `../gauge_metric_paper/ancillary/gauge_metric_checks.py`, 64 checks, for the general form.
  - The range in Section 1.4 is now (A1)–(A28).
- **New bibliography entries:** Gupta 1952, Nakanishi–Ojima 1990, Landau–Lifshitz, Giacchini–de Paula
  Netto–Shapiro 2020, Vilkovisky 1984, Mazur–Mottola 1990.
- **Applied by** `checks/gauge_metric_2026-10-10_apply.py`: twelve edits at exact anchors of the committed text of
  72c3ee9, with a manifest; re-run after each revision of the blocks.
- **QA:** `checks/restatement_delivery_2026-10-10_gauge.py`, 12/12. K8 also reads the standalone paper's check log,
  and K9 checks the new block order and the Γ wording.
- **Standalone version:** `../gauge_metric_paper/gauge_metric.tex` (11 pp; no author line in this version).

## Addition of 7 October 2026, later (33 → 33 pp): the Kac–Moody paragraph

**What.** Section 9 gains one paragraph, "A hidden symmetry of supergravity is not chiral". It records the
K(E10) chirality kill test (`../spectral_route_2026-09/notes/e_series_2026-10/NOTE.md`, committed 380a5d1).
- **The question.** E11's level-zero form induces G_{−1/2} on the metrics, and E10 with a (6,4)-twisted
  involution has so(6,4) at level zero. Is the generation the level-zero shadow of a K(E10) spinor?
- **The answer.** It is not. γ_F is i times a spin lift of −1 ∈ SO₀(V,G), and −1 acts on E10 as
  (−1)^level. So in every representation the level-one generators anticommute with that lift, and no
  invariant subspace carries one fibre chirality.
- **What else changed.**
  - The closing sentence of Section 9 lists this obstruction among the theorems.
  - Check A26 is new, and the range in Section 1.4 is now (A1)–(A26).
  - Seven bibliography entries are new: the research record [KE10Test], and EHTW 2003, Englert–Houart 2004,
    Damour–Henneaux–Nicolai 2003, de Buyl–Henneaux–Paulot 2005, Damour–Kleinschmidt–Nicolai 2006 and
    Kleinschmidt–Nicolai 2013. Their bibliographic data were checked in the test's literature reports.

**How.** `checks/ke10_paragraph_2026-10-07_apply.py` applies six edits at exact anchors to the committed text
of f063dd0, which serves as the pre-edit state (no snapshot folder). It records the edits in
`checks/ke10_paragraph_2026-10-07_manifest.json`.

**QA.** `checks/restatement_delivery_2026-10-07_ke10.py` passes 12/12. It checks:
- the build log is clean, at 33 pp;
- labels, references and citations resolve;
- the text is exactly f063dd0 plus the six declared edits;
- the rows are A1–A26;
- the 7 Oct cut's text-independent checks still hold;
- the snapshot is intact;
- README, PAPERS and START_HERE record the addition.

The 7 Oct script's C7 (the assembly hash) and C10 (rows A1–A25) now fail by design, because the text changed.

## Revision of 7 October 2026 (40 → 33 pp): the cut to the kinematic answer

**Why.** On 7 Oct the authors closed the line of phenomenological completion tests (`../START_HERE.md`,
"Since 27 September") and decided to write up the kinematic answer. The paper keeps three things:
- what the fibre selects;
- what it cannot supply, with the lock theorem proved in its flat setting;
- what must be declared.

A new section diagnoses what the failed routes have in common.

**How.** `checks/cut_2026-10-07_assemble.py` builds the new `restatement.tex` from the snapshot
`before_2026-10-07/restatement.tex` (sha256 9e8afb16…8646, the 29 Sep source, committed be43e4e).
- 24 kept line ranges are copied verbatim, with 29 declared exact substitutions:
  - cross-references to moved material;
  - three subsection labels and two titles;
  - the definition of a majorant;
  - the principles table and the A-row table;
  - two bibliography edits.
- The local question moved from the conclusion into Remark 8.8, with one declared substitution defining Σ.
- The new text blocks are `checks/cut_2026-10-07/*.tex`.
- Moved verbatim:
  - Proposition 6.13 (charge bit) → 8.9;
  - Proposition 6.14 (orbifold parities) → 8.10;
  - Proposition 5.4 (parity) → 3.6.
- The ReadingA bibitem is dated 28 Sep, its gauge-field-origin revision, which renumbered nothing.
- Bibliography: seven entries that are no longer cited are dropped (DFGHM, LWX, Planck2018,
  BondurantFulling, ALMR, JackiwRebbi, Beenakker), and three are added (RSFull, DIP, Completions).

**Old to new numbering.**
- Unchanged:
  - Sections 2–4; Section 3 gains Proposition 3.6 at its end;
  - Main Theorems A and B; A gains one sentence on parity.
- New:
  - Main Theorem C (the Lorentzian composition);
  - Section 9 (the diagnosis);
  - Appendix A (the tests).
- Renumbered:

  | old | new |
  |---|---|
  | Main Theorems C, D, E | D, E, F |
  | Proposition 6.1 (Lorentzian composition) | 5.1 |
  | Proposition 5.4 (parity) | 3.6 |
  | Section 5: Propositions 5.1–5.3, Remark 5.5, Remark 5.15 | Section 6: Propositions 6.1–6.3, Remark 6.4, Remark 6.5 |
  | Propositions 5.16–5.18, Corollary 5.19 (global form) | 6.6–6.9 |
  | Lemma 6.2, Propositions 6.3–6.4, Lemma 6.5 | 7.1–7.4 |
  | Theorem 6.6 (the lock), Remark 6.7 | 7.5, 7.6 |
  | Propositions 6.15 (Li's sign), 6.16 (doublet wall) | 7.7, 7.8 |
  | Section 7: Theorem 7.1 – Assumption 7.7 | Section 8: 8.1–8.7 |
  | Remark 7.8 (principles) | 8.11 |
  | Section 10 (conclusion) | 10 (unchanged) |
  | Appendix A (sources) | Appendix B |

- Removed, summarised and cited to the full draft:

  | full draft | now |
  |---|---|
  | Propositions 5.6–5.14 and Remarks 5.7, 5.12 (KK line, control, flux vacua, composite vectors) | Section 6.1 |
  | Theorem 6.8, Remark 6.9, Proposition 6.10, Remark 6.11 (curved and flat backgrounds) | Remark 7.6 |
  | Section 8 (Lemma 8.1 to Theorem 8.7, boundaries) | Remark 7.9 and a heuristic in Section 9 |
  | Section 9 (Propositions 9.1–9.6, the completions) | Appendix A |
  | Main Theorems F and G | — |

**QA and review.**
- `checks/restatement_delivery_2026-10-07.py` passes 15/15:
  - a clean log;
  - labels, references and citations resolve, and no bibitem is uncited;
  - every kept segment equals the snapshot up to the declared substitutions, in order;
  - every Reading A number and appendix entry cited exists in its current build;
  - the A-labels cited equal the rows A1–A25;
  - the moved material is gone and the retained results are present;
  - the abstract carries no completions;
  - the Peccei–Quinn correction is present;
  - the snapshot is intact;
  - the referee's must-fix items are reflected.
- An independent referee read the first assembly: 9 must-fix, 16 should-fix and 14 optional findings
  (`checks/referee/REPORT_cut_2026-10-07.txt`). All must-fix items were applied, as were nearly all of the
  rest (`checks/referee/DISPOSITION_cut_2026-10-07.txt`). The main corrections:
  - the diagnosis is no longer presented as an explanation or a no-go;
  - the completions statement is right for Tests A, C and the finite-Higgs completion;
  - baryon number is violated through the electroweak anomaly;
  - the Test DIP caveat is stated correctly;
  - Theorem C names its candidate set;
  - D_F in Section 7 is the Euclidean D_E;
  - V₋ is described correctly.
- The delivery checks of 26–29 Sep and `../spectral_route_2026-09/scripts/paper_edits_2026-09-28_delivery.py`
  check their own revisions against the then-current file. They now fail by design (page count, removed
  text); their snapshots hold that evidence.

## Revision of 26 September 2026 (26 → 29 pp)

The revision brings in two groups of pending corrections. A new check,
`checks/restatement_delivery_2026-09-26.py`, passes 13/13. It covers:
- a clean log, and references and citations that resolve;
- no withdrawn phrase surviving, each of which was present before the edit;
- every Reading A theorem number cited existing in its current build, with the renumbered ones
  pointing where intended;
- the T1 text going in verbatim, up to the stated substitutions.

- **The Lorentzian repair** (`spectral_route_2026-09/RESULTS_2026-09-26_lorentzian_spectral_action.md`,
  `RESULTS_2026-09-26_reading_A_lorentzian_repair.md`; Reading A's 26 Sep revision).
  - Proposition 6.1 (`prop:lorentzian`) and the paragraph after it.
  - The input list loses the finite Krein form, with a sentence saying why.
  - Remark 6.7 (`rem:lockscope`) and open problem (b) state the Lorentzian lock with its formal
    INCONCLUSIVE label (removed on 27 Sep, after the rerun).
  - Appendix row A14.
- **Test T1** (`spectral_route_2026-09/RESULTS_2026-09-25_T1_topology_check.md`).
  - The prepared text `spectral_route_2026-09/notes/dynamics_tests_2026-09-25/T1_restatement_insert.tex`
    is Section 6.4, "Flat gauge backgrounds". It contains Propositions 6.10 (class-weighted lock),
    6.13 (charge bit) and 6.14 (orbifold parities), and Remarks 6.11 and 6.12.
  - Only `\H` → `\HH`, `H_F` → `\Hf` and the appendix tag (A T1 → A13) were changed.
  - The curved-background claims in Main Theorem D, the introduction and the conclusion now carry
    Theorem 6.8's hypothesis (gauge fields trivial on the right-handed slots).
  - Appendix row A13.
- **Housekeeping.**
  - Reading A citations are renumbered for its 26 Sep revision: Rem. 7.4 → 7.5 (sector weights)
    and Prop. 7.5 → 7.6 (unit outsides).
  - The Reading A bibitem is now dated 26 Sep.
  - New bibitems BBB and DangWrochna.
  - New macros `\Z` and `\Ad`.
  - Section 6 numbering shifts: the curved-background theorem is now 6.8.

## Revision of 28 September 2026 (29 → 38 pp)

The gauge-field-origin revision (`../spectral_route_2026-09/MANUSCRIPT_UPDATE_2026-09-28.md`).
- **How it was made.** It was drafted and refereed by a write-up workflow
  (`../spectral_route_2026-09/notes/writeup_2026-09-28/`), and applied from the refereed plan after the snapshot
  `before_2026-09-28/`. The delivery checks (`../spectral_route_2026-09/scripts/paper_edits_2026-09-28_delivery.py`)
  pass 17/17.
- **New §5.1, "Where the gauge fields could come from"** (`sec:gaugeorigin`, items from 5.6):
  - Kaluza–Klein on the null-direction space N: the PS isometries and a neutral graviton;
  - no chiral zero modes;
  - the control identity (exploratory), which puts the radii below the 12D Planck length;
  - no geometric Higgs;
  - the tested flux vacua are unstable: Freund–Rubin below the BF bound, and the lumpy (2,0) mode of the two-flux
    vacuum (Test FVS);
  - composite majorant vectors are excluded (Test HLS);
  - conclusion: the gauge fields are elementary, with declared kinetic terms.
- **New §9.3** (`sec:testM`): Test M, T4, the (k_tr, n) map, and Test LD with LD-P (BROKEN, via declared numerical
  deviations; 37 grid points undecided).
- **Updated:** the abstract, main results C and G, the conclusion, the declared inputs, the closed routes and the open
  problems.
- **Appendix rows A17–A22.** The stale (A1)–(A12) range and the open-problem letter are fixed.
- **Bibliography:** seven literature entries and five research-record entries.
- Nothing is renumbered.

## Revision of 27 September 2026 (29 → 29 pp)

The revision applies the pending items of `../PAPERS.md`. `checks/restatement_delivery_2026-09-27.py` passes 11/11:
a clean log; unique labels; resolving references and citations; the new bibliography entries cited; no withdrawn
phrase surviving (each present before the edit); every Reading A theorem number and appendix entry cited existing in
Reading A's current build (27 Sep, 77 pp), with the mapped ones pointing where intended; rows A14–A16 naming existing
files.

- **The local question** (Section 10). Open problem (a), the comparison with CCvS at the physical hierarchy, is
  settled by `spectral_route_2026-09/RESULTS_2026-09-27_physical_hierarchy_hessian.md` and becomes a paragraph of its
  own (A15). The remaining open problems are re-lettered (a)–(c).
- **The Lorentzian lock rerun** (`spectral_route_2026-09/RESULTS_2026-09-26_lorentzian_lock_rerun.md`).
  `rem:lockscope`, the open problem on the lock (now (a)) and the conclusion drop the "formally inconclusive"
  qualifier. Appendix row A14 cites the rerun.
- **Austermann's withdrawal.** The credit in Section 1 cites his 15 Sep correction notice and his pre-registered no-go,
  whose record also states the zero centraliser of Proposition 5.1.
- **The enlarged tangent group** (`spectral_route_2026-09/RESULTS_2026-09-27_cm_enlarged_tangent_group.md`) joins the
  closed routes of Section 10 (A16).
- **Housekeeping.** The Reading A bibitem is dated 27 Sep (physical-hierarchy revision). There are three new
  bibitems: AustermannNotice, AustermannNoGo, CMunification.

## Sources

The paper restates results recorded in:
- `spectral_route_2026-09/paper_reading_A/` (Reading A, 82 pp, 28 Sep revision; split on 22–24 Oct into three
  documents, `spectral_route_2026-09/paper_reading_A_split_2026-10-22/`);
- `spectral_algebra_paper/y14_cartan_spin_finite_algebra.tex` (the Cartan paper, `[Finite]`);
- `spectral_route_2026-09/notes/missing_ingredients_2026-09-22/` (the 22–23 Sep review);
- `spectral_route_2026-09/RESULTS_2026-09-23_two_region_boundary.md` (the frozen two-region
  protocol and its results);
- `spectral_route_2026-09/RESULTS_2026-09-25_T1_topology_check.md` (test T1);
- the two 26 Sep protocols above, the 26 Sep lock rerun, and the 27 Sep Hessian and enlarged-tangent-group
  protocols.

Appendix B of the paper maps each numerical claim to its script.
