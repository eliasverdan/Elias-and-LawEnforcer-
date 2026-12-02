# S8: Why the space of metrics?

*A characterisation of the internal space of one Standard Model generation.* Draft of 17 November 2026, 36 pp.
(Current state, 20 Nov: 62 pp, with the companion note `../S8b_not_supplied/`; the dated sections below are the log.)

- Written at the author's request (17 Nov: "lets then write up the paper"), from `OUTLINE.md`. The framing is the
  record's: a characterisation under stated premises, not a claim about nature.
- `S8.tex` is **generated**. Edit `tools/S8_src.tex`, then run `py -3.11 tools/assemble.py` (it pulls BIG-verbatim
  blocks from `big_paper/big.tex` by line range, applies `REF_FIX`, and builds the bibliography), then
  `pdflatex S8.tex` three times.
  - The BIG line ranges and the BIG result numbers cited (`\cite[...]{Big}`) refer to big.tex/big.aux as of 17 Nov.
    If BIG changes, re-check the ranges in `S8_src.tex` and the numbers.
- Sources:
  - Sections 2–4 and 6–7 come from BIG. Section 5 (diffeomorphisms as the only gauge redundancy) is Test WN:
    `spectral_route_2026-09/notes/widened_naturality_2026-11-17/`.
  - The comparison (Section 9) uses that folder's `working/LITERATURE_WN.txt`.
- Refereed once, 17 Nov (`REFEREE_S8_2026-11-17.txt`, MINOR REVISION, 4/13/17). All items applied except the Record DOI
  (`DISPOSITIONS_S8_2026-11-17.txt`). The applied revision has not been re-read by a referee.
- Open:
  - title and framing confirmation by the author;
  - the Record DOI;
  - three matching corrections in big.tex (listed in the dispositions file).

## Later on 17 Nov

- Revised for an external reviewer (`RESPONSE_REVIEWER_2026-11-17.md`), then read by a second referee
  (`REFEREE2_S8_2026-11-17.txt`; all applied, see the second block of `DISPOSITIONS_S8_2026-11-17.txt`).
- Test RV folded in as Section 4.4 and Main Theorem B (`tools/apply_rv_2026-11-17.py`): the diffeomorphism premise
  replaced by "irreducible second-order free gauge theory in a Feynman gauge". The mathematics was refereed in
  `spectral_route_2026-09/notes/rival_viability_2026-11-17/` (DISPOSITIONS_RV.txt takes precedence). The S8 text of
  that subsection has not been re-read by a referee.
- Edit order of the tools if the source is rebuilt from a `_pre_` copy: apply_referee, apply_reviewer,
  apply_referee2, apply_rv. Normally edit `tools/S8_src.tex` directly.

## 18 Nov

- Gauge-field results folded in (`tools/apply_gauge_2026-11-18.py`; pre-copy `tools/S8_src_pre_gauge_2026-11-18.tex`,
  which already contains the flux-sentence edit below):
  - §8.3, third step: the weak existence statement (a subgroup of K, possibly finite, is gauged if a local symmetry
    protects the fermions).
  - §8.3, new Remark "The gauge fields are not further directions of the internal space" (the classical
    conjugate-families statement applied to a field space with the graviton).
  - §9, graviGUT paragraph: two sentences on pure-connection gravity with an enlarged group.
  - §8.4: the flux sentence now gives the lemma in its universal form, flux (a+b)·w₂(TX), spins in ℤ + (a+b)/2.
  - References added: Wilczek–Zee 1982; Torres-Gomez–Krasnov 2010 (journal data checked on arXiv).
- The mathematics was refereed in `spectral_route_2026-09/notes/gauge_sector_2026-11-17/` (DISPOSITIONS_GS),
  `gauge_first_composite_2026-11-17/` (DISPOSITIONS_GF) and `vertical_spinor_bundle_2026-11-17/` (DISPOSITIONS_VSB).
  **The S8 text of these additions has not been read by a referee.** Build: 42 pp, clean.

## 18 Nov, later

- Fifth referee read (`REFEREE5_S8_2026-11-18.txt`, MINOR; 3 MUST, 10 SHOULD), on the 18 Nov additions. All applied by
  `tools/apply_referee5_2026-11-18.py` (pre-copy `tools/S8_src_pre_referee5_2026-11-18.tex`):
  - the connection-only sentence re-attributed (Torres-Gomez–Krasnov is BF-type; Krasnov 2012 added and checked on
    arXiv) and the doubt of Krasnov–Percacci about fermions stated;
  - "checked by two independent readers" corrected to say what was read;
  - the sentence on vector fields alone given its right reason;
  - smaller: "a local symmetry of the internal structure"; the ℤ₄ acts as ±i and is anomaly-free
    (García-Etxebarria–Montero); the citation of BIG Cor. 15.2 scoped; the parity caveat; the relation to the
    minimal-matter remark; the flux sentence scoped to non-spin spacetimes; pointers in the introduction and the
    scope table.
  The corrections have not been re-read. Build: 42 pp, clean.
- big.tex was edited on 18 Nov. The `%%BIG a-b%%` ranges were re-based by `tools/rebase_big_ranges_2026-11-18.py`
  (pre-copy `tools/S8_src_pre_rebase_2026-11-18.tex`); `assemble.py` now skips a REF_FIX whose correction is already
  in big.tex and removes two sentences that big.tex now carries itself (DEDUPE). S8.tex was checked identical, up to
  whitespace, to the version assembled from the earlier big.tex. No BIG result number moved.
- 18 Nov, last: BIG and SHORT now credit Weinstein beside Austermann, as this paper does (author: "Add the credit").
  One BIG-verbatim sentence here gained the same credit ("were noted by Weinstein and by Austermann"). 42 pp, clean.

## 18 Nov, after an external referee report

The author pasted a journal-style report on the 42 pp version (not stored here) and asked for the points around
Theorem A. Worked in `spectral_route_2026-09/notes/source_form_2026-11-18/` (DISPOSITIONS_SF.txt takes precedence),
refereed once by a separate instance, which proved the main statement and wrote the paper text.
- Applied by `tools/apply_source_2026-11-18.py` (pre-copy `tools/S8_src_pre_source_2026-11-18.tex`):
  - new subsection "The source side" in Section 2: Proposition (nullness on the source side) and Theorem (the
    exchange form: for n ≥ 4 exactly one k-independent form reproduces the on-shell graviton exchange between
    conserved sources, and its inverse is G₋½), with proofs and three stated limits;
  - Remark "The value of λ" rewritten to reconcile "invisible on shell" with that theorem. It is BIG-verbatim text, so
    the range `%%BIG 803-859%%` is now split around it (`803-825`, new remark, `833-859`); big.tex keeps the old remark;
  - a remark at Theorem A: the diffeomorphism premise stated on the sources, and why that is a restatement and not a
    derivation (Weinberg, Deser; the count of currents leaves a rival). One paragraph on helicity two is mine and has
    not been read by a referee;
  - sentences after Theorem B: a condition on the exchange alone does not replace irreducibility;
  - seven references (Weinberg 1964 soft theorems, Deser 1970, Boulware–Deser 1975, van Dam–Veltman, Zakharov,
    Belinfante, Rosenfeld; data confirmed by search, the papers not read at source).
- Small: the sentence before Theorem 4.3 (four of the eleven modules carry no form); tr Y⁵ = 5/9 written inline.
- Numbering: Section 2 gains two numbered statements (the exchange theorem is 2.8; the λ remark moves from 2.9 to
  2.11); Theorem A stays 4.5; Theorem B is 4.15 (was 4.14); Section 8 numbers are unchanged.
- **Not applied, the author's decision:** presenting Theorem B as the main result (the journal referee's request;
  text ready as blocks E1–E3 of `REFEREE_SF.txt`). Our referee's caution: Theorem A is not a corollary of B, and B
  rests on a proposition with only an outline proof.
- Not addressed from the journal report: its §3.1 (state the tension between (N0) and internal symmetry in one
  place), §3.4 (flat-point scope in the abstract), §3.5 (appendix with the computations), §3.6, §5 (length).
- Build: 45 pp, clean. The applied text has not been re-read.

## 18 Nov, last: the revision for the external report completed (author: "do whatever you think is best")

This supersedes the "Not applied" and "Not addressed" lines of the section above. Point-by-point account:
`RESPONSE_REFEREE_2026-11-18.md`.
- `tools/apply_lead_2026-11-18.py`: Theorem B leads in the abstract, introduction and conclusion (the boxes and their
  letters kept); the tension between (A1)/(N0) and internal symmetry stated in Section 1.5 and in the conclusion.
- `tools/apply_appendix_2026-11-18.py`: new Appendix A from `appendix_2026-11-18/` (drafted by a separate instance;
  `app_check.py`, 126 checks pass): Proposition 4.14 proved in full, the tables for the eleven modules, the bounds, the
  reach table. The sources table is now Appendix B.
- Sixth referee read, `REFEREE6_S8_2026-11-18.txt` (MINOR REVISION; 10 MUST, 15 SHOULD; scripts in `referee6/`), on
  everything added on 18 Nov. All applied by `tools/apply_referee6_2026-11-18.py` (33 blocks, read from
  `referee6/build_report.py`; pre-copies `tools/S8_src_pre_referee6_2026-11-18.tex` and
  `tools/assemble_pre_referee6_2026-11-18.py`), with the referee's shorter abstract. Main corrections: n ≥ 4 where the
  exchange statements need it and a complete proof of the n = 3 case; "the stronger statement" becomes "the main
  result"; "λ = −½" qualified as holding under the identification with Sym²V₁ (all a·G_λ, λ < −¼, are one quadratic
  module); the status table; the limit sentence of Definition 4.10 with its proof; Lemma 4.4's standing hypothesis;
  the last sentence of the helicity paragraph replaced.
- Build: 52 pp, clean. **The sixth round's corrections have not been re-read.**
- Still open: trimming Sections 5 to 7 (the report's item 4); title; the Record DOI; the cited papers of 18 Nov were
  not read at source; no human expert has checked Section 4.
- Edit order if the source is rebuilt from `S8_src_pre_source_2026-11-18.tex`: apply_source, apply_lead,
  apply_appendix, apply_referee6. Normally edit `tools/S8_src.tex` directly. After any edit of big.tex, re-base the
  `%%BIG%%` ranges (there are now nine, since Remark "The value of λ" is replaced locally).

## 18 Nov, a second set of suggestions from the external referee

The author pasted five "concrete suggestions" (not stored). Checked against the record
(`spectral_route_2026-09/notes/referee_suggestions_2026-11-18/`, DISPOSITIONS_RS.txt) and, for the first, tested
(`spectral_route_2026-09/notes/ultralocal_extension_2026-11-18/`, DISPOSITIONS_UE.txt).
- Applied by `tools/apply_ue_2026-11-18.py` (pre-copy `tools/S8_src_pre_ue_2026-11-18.tex`), blocks written and
  test-compiled by the referee of Test UE:
  - new subsection 4.5, a third form of the selection: Lemma 4.17 (all admissible gauge families on the six
    modules), Lemma 4.18 (a summand in which the gauge planes are Lagrangian is invisible on shell), Theorem 4.19
    (under (N0), (N2), (N3a), (N3b⁺): the space of metrics ⟺ the conserved on-shell sources determine the form ⟺ the
    triple (T, B, P_k) is indecomposable), Remark 4.20 (it is an irreducibility premise in a weak form, chosen with
    the answer in view; nullness, (N2) and (N3b⁺) cannot be dropped);
  - a table of the spans in Appendix A.6; sentences in the abstract, introduction, conclusion and status table;
  - Remark "A conformal form of (P)": the refereed status corrected, and the BRST question answered (the ghost
    reading is exact for the unphysical (4,4) part and gives two states in cohomology, not sixteen).
- Not applied: suggestions 3 and 4 (closed in the record, see DISPOSITIONS_RS.txt) and 5 (5a open, not started).
- Build: 57 pp, clean. **The text of this round was compiled and read in the PDF by its drafter, not by another
  referee.**

## 18 Nov, Theorem B beyond a flat point (the external referee's suggestion 5; author: "Yes, start it")

Worked in `spectral_route_2026-09/notes/curved_backgrounds_2026-11-18/` (DISPOSITIONS_CB.txt takes precedence). My
claim, that the selected theory exists exactly on Einstein backgrounds, was false as stated: the referee found a
counterexample on backgrounds conformal to Einstein. It is true with a homogeneity premise.
- Applied by `tools/apply_cb_2026-11-18.py` (pre-copy `tools/S8_src_pre_cb_2026-11-18.tex`), blocks written,
  proved and test-compiled by the referee:
  - new subsection "Beyond a flat point": Definition 4.21, Proposition 4.22 ((a) the selection holds in every fibre
    with no condition on the background; (b) for a homogeneous theory, gauge invariance holds iff the background is
    Einstein, and the operator is the linearised Einstein operator; (c) the converse, with the de Donder operator of
    Laplace type), Remark 4.23 (free theory only; the counterexample without homogeneity; the rivals; Theorem A and
    the third form);
  - the scope sentences of the abstract, introduction, Remark 4.7, Section 8 and the conclusion;
  - five references (Aragone–Deser, Deser–Henneaux, Deser–Nepomechie, Lichnerowicz, Christensen–Duff).
- Three rows added to the sources table (Appendix B) for today's notes.
- Build: 61 pp, clean. **This round's text was compiled and read by its drafter, not by another referee.**
- Not done: the nonlinear theory and loops (on the λ line the author closed on 16 Oct); the classification without
  homogeneity; Theorem A for sections built from the curvature at generic points.

## 18 Nov, the search for a mechanism behind (A2): field-space supersymmetry and the worldline form

Two scopings, each refereed: `spectral_route_2026-09/notes/field_space_susy_2026-11-18/` (DISPOSITIONS_FSS.txt) and
`spectral_route_2026-09/notes/worldline_fermions_2026-11-18/` (DISPOSITIONS_WL.txt). Outcome: no mechanism. A
spacetime partner field of the metric is closed (proved); the wave-functional form is closed under a premise; the
worldline form is a restatement of (A2) in which the parity projection and the reality condition are inputs.
- Applied by `tools/apply_wl_2026-11-18.py` (pre-copy `tools/S8_src_pre_wl_2026-11-18.tex`): Remark 8.5, "The
  first-quantised form of (A2)", written and test-compiled by the referee of Scoping WL; seven references; one row in
  the sources table.
- Build: 61 pp, clean. The remark was read by its drafter only.

## 18 Nov, the BRST line (side session, refereed) and Remark 2.10

Record: `spectral_route_2026-09/notes/referee_suggestions_2026-11-18/DISPOSITIONS_BRST.txt` (takes precedence over the
note there). Outcome: on the field with its ghosts the orthosymplectic-invariant form restricts to the DeWitt form at
-1/(2N), -1/2 for one ghost pair. This is Siegel's description of the gauge-fixed graviton and is equivalent to
choosing the Feynman-de Donder gauge: (P) in another wording, not a further characterisation. It does not answer the
external report's gauge-choice objection, does not replace irreducibility, and gives no origin for the half-spin
module (cohomology two-dimensional, never sixteen).
- Applied by `tools/apply_osp_2026-11-18.py` (pre-copy `tools/S8_src_pre_osp_2026-11-18.tex`): Remark 2.10, "An
  orthosymplectic form of (P)", after the remark on the conformal form; Siegel 1988 added; one row in the sources
  table.
- Build: 63 pp, clean, no overfull boxes. The remark's main text is the referee's draft; its closing sentences on the
  cohomology were read by their drafter only.

## 20 Nov

- Remark scope:rem:minimal: the sentence "Global anomalies other than the one cited were not examined" replaced by the
  result of Test NSA (`spectral_route_2026-09/notes/stage1_nonspin_anomaly_2026-11-20/`, DISPOSITIONS_NSA.txt, refereed
  MINOR), with two new references (Wang-Wen-Witten 2019, Wang-You 2022; titles and journals checked on arXiv).
  Edited in `tools/S8_src.tex` and `tools/assemble.py` (pre-edit copies `*_pre_nsa_2026-11-20`); 63 pp. The new
  paragraph itself has not been re-read by a referee.
- Later on 20 Nov (author: "lets also write everything up into s8"): the reviewer's Stages II and III, the composite-
  breaking test and the connection-first scoping written into Section 8.4 and Section 9.
  - New: Remarks `scope:rem:operator`, `scope:rem:selection`, `scope:rem:freedom`; the paragraphs "A dynamical
    principle" and "Consistency conditions" now point to them (the sentence "... is open" is replaced); three
    sentences in Section 9 on the connection-first theories; five rows in the sources table; one reference
    (Appelquist-Shrock 2003, title and journal checked on arXiv).
  - Sources: the DISPOSITIONS files of `stage2_canonical_operator_2026-11-20/`, `stage3_selection_2026-11-20/`,
    `composite_breaking_2026-11-20/`, `connection_first_2026-11-20/`, `cf_leads_2026-11-20/`.
  - Refereed once (`referee7/REFEREE7_S8_2026-11-20.txt`, MINOR: 8 MUST, 9 SHOULD, no number wrong). All applied
    with `tools/apply_referee7_2026-11-20.py` (pre-edit copies `S8_src_pre_stages_*`, `S8_src_pre_referee7_*`).
    The applied revision has not been re-read. 66 pp, clean build.
  - To check: `\cite[Prop.~19.1]{Big}` is the number in the current big.aux (label rig:prop:taf); the Big entry
    names the 17 Nov draft. The description of Appelquist-Shrock was read through a summarising tool only.
- Evening, 20 Nov (outside reader's "Priority 1", the connection problem; author: "Yes, Priority 1"): Proposition
  `scope:prop:connection` ("What the bundle of metrics supplies as a connection") added to Section 8.3 after the
  four steps, with three paragraphs on its limits; one reference (Ferreiro Perez - Munoz Masque, arXiv:math/0507075,
  abstract checked) and one row in the sources table. Source: Test MAS,
  `spectral_route_2026-09/notes/minimal_structure_2026-11-20/DISPOSITIONS_MAS.txt` (refereed; verdict
  MAS-NOGO-PARTIAL). The proposition is the referee's own statement; the surrounding paragraphs are the main session's
  and have NOT been read by a referee. `\cite[Lemma~2.1]{SFive}` is the number in the current S5.aux. 67 pp.

## 20 Nov, late: follow-up of the reader's comments (handoff `spectral_route_2026-09/notes/handoff_2026-11-20/`)

- Task 1, Scoping FH (`spectral_route_2026-09/notes/fibre_holonomy_2026-11-20/DISPOSITIONS_FH.txt`, refereed MINOR).
  Pre-edit copies `tools/S8_src_pre_fh_2026-11-20.tex`, `tools/assemble_pre_fh_2026-11-20.py`.
  - Paragraph after Proposition `scope:prop:connection`: four sentences from "WHAT STANDS" (the densitised fibre is the
    metric cone over SL(4,R)/SO(1,3); curvature = symmetric-space part in the Lorentz image + kappa x the
    constant-curvature tensor on the traceless directions, kappa = -s^2/(1+4 lambda); the full holonomy is the generic
    case and the Lorentz holonomy of the metric without density the exception; the curvature commutes with every
    observer's Cartan involution, and no Cartan involution is Lorentz invariant, so no copy of the compact algebra is
    selected). "It does not reach spacetime" now reads "The connection does not reach spacetime".
  - Closing paragraph of that subsection: "with no quanta of their own" replaced, per rider R3 of DISPOSITIONS_FH and
    the rider at the end of DISPOSITIONS_MAS ("no linear field strength" holds at a Lorentz-invariant vacuum), by:
    each composite needs a background or vacuum value that is not Lorentz invariant; its initial data are those of
    the fields it is built from; at a Lorentz-invariant vacuum quanta in all 21 directions need the content of 21
    covector fields (part (e)); the observer case was left "not settled here" pending Task 3 (see below).
  - Build: 67 pp, clean. Not yet read by a referee at this point (see the referee step below).
- Task 2, the reader's Priorities 2 and 3 (sources: `spectral_route_2026-09/notes/s8_priorities_2026-11-20/NOTE.txt`).
  - New subsection 8.5 `scope:sub:vacfam` with Remark `scope:rem:vacuum` (why the vacuum should be pure: one condition,
    technically natural; spectral functionals, weighted traces and orbit principles blind; the fermion-trace lock;
    no dynamics without a ghost or a declared sign; the point datum = majorant-compatible complex structure, Lorentzian
    base only, fixes an axis and a shear; from Prop. `scope:prop:vertical`(iv): no rotation-invariant spinor line and
    no rotation-invariant Majorana mass of rank one, checked by `working/vac_rot_check.py`; the refereed fifty-structure
    screen; the unrefereed forty-architecture screen, labelled so; supersymmetry under the global form) and Remark
    `scope:rem:families` (no family index in the fibre; the Euler number three of Gr_2(V_+) is a restatement, signature
    one, trivial bundle, "colour is half of six"; consistency conditions additive; benchmark bound N >= 8 or 9 only;
    the family-number sweep labelled "screened, not refereed"). Sources BIG Secs. 16-19, 20.3, 23 and Prop. 7.7 (current
    big.aux numbers), DISPOSITIONS_TFS, DISPOSITIONS_FNS, the state-structures and EMJ dispositions.
  - The two table rows (Vacuum, Families) point to the remarks; four rows added to the sources table (fibre's curvature,
    observer composites, the two remarks), which is now split in two parts (it had outgrown a page).
  - References added in `tools/assemble.py`: Candelas-Horowitz-Strominger-Witten 1985 and Gross-Kostant-Ramond-Sternberg
    1998 (journal data confirmed by search; the papers not read at source).
  - Not used, by rule: the lepton ring texture. The K-equivariant index and even-form reports (DISPOSITIONS_Q,
    unrefereed) were sent to a referee before any use (see below).
- Task 3, Scoping OC (`spectral_route_2026-09/notes/observer_composite_2026-11-20/`, DISPOSITIONS_OC.txt takes precedence;
  refereed MINOR, verdict OC-CURIOSITY). Applied:
  - the placeholder of Task 1 replaced by a shortened form of the referee's sentence F1 (composites built with an
    observer can have a linear field strength; the densitised connection pulled back with the observer's Riemannian
    metric 2u♭⊗u♭ - g preserves the polarisation, 9 of 21 directions, no colour, initial data those of g and u;
    generic for composites with a first-order term in the gradient of u; gravity and the observer field, not a gauge
    field);
  - after Prop. `scope:prop:vertical`: "On flat spacetime the connection is trivial ... only through curvature" was
    false for a non-constant observer field; replaced by the referee's short F2 (trivial for a constant observer;
    otherwise curvature quadratic in nabla u, zero exactly where nabla u has rank at most one). This corrects text
    refereed on 17 Nov.
  - Build: 71 pp, clean.
- Referee 8 (`referee8/REFEREE8_S8_2026-11-20.txt`, MINOR: 12 MUST, 21 SHOULD; five scripts beside it; every number,
  label, formula and \cite[...]{Big} number it could check is right). Scope: Proposition `scope:prop:connection` and the
  three paragraphs after it (never refereed before), the two table rows, subsection 8.5, the sources rows, the two new
  references; an addendum read the observer-composite passage and the corrected sentence after Prop.
  `scope:prop:vertical` against DISPOSITIONS_OC (agrees). Pre-edit copies `tools/S8_src_pre_referee8_2026-11-20.tex`,
  `tools/assemble_pre_referee8_2026-11-20.py`. Applied by hand (Edit), all 12 MUST: M1 the observer with a first-order
  shear term already reaches all 21 ("a field of polarisations is the cheapest case" was false); M2 "quanta of its own"
  replaced by the linear-map statement of (e) and the count of 63; M3 "nothing smaller than a connection serves" replaced
  ("must have at least the Lorentz content of a connection; that they must be a connection is not shown"); M4 "Built from
  g alone, the connection does not reach spacetime ... With an observer it gives a composite"; M5 only a PURE vacuum must
  break the rotations (rotation-invariant Majorana masses of ranks 3, 5, 8 exist); M6 the vacuum answer qualified (none
  gives a pure vacuum at the right-handed scale under perturbative control without a ghost or a declared item); M7
  "heavy right-handed Weyl state", the neutrino only when pure; M8 Prop. 17.1 needs no Pati-Salam background, and the
  rival is the maximally entangled rank-one configuration; M9 the Families row and the opening of Remark
  `scope:rem:families` (the record, not the complete account; only an Euler number gives three and it restates the count
  of colours); M10 "no family symmetry" (BIG's words) in place of "no structure of order three"; M11 the chirality
  statement restricted to fields valued in harmonic forms (refereed T1); M12 the family sweep with the qualifier "for a
  reason internal to the framework" and its exact status. SHOULD S1-S4, S6-S21 applied (wedge convention and c = -t at
  lambda = -1/2; the cone's base and radial sign; "for s != 0 the holonomy is all of so(6,4)"; the curvature OPERATOR
  commutes, with the attribution sentence; initial data "beyond theirs"; Pati-Salam orbits; admissible cutoffs; "every
  state, at every mass"; the cone sentence; the rigid indices with their values; unoriented two-planes; the
  power-of-two sentence; the benchmark wording; the literature exception; what CHSW and GKRS contain; the families
  source row points at DISPOSITIONS_TFS, sections 0-9 and REFEREE_TFS only; sources tables use a p{0.3\linewidth} first
  column (underfull lines 31 -> 9); the Big entry now says "draft of 18 November 2026" (the cited numbers are the same in
  the 16 Nov and the current source; the "lambda < -1/4" clause quoted from Sec. 23.2 is from 18 Nov); \cite[Sec.~23.2]
  {Big} added for the pure-spinor/complex-structure equivalence). NOT applied: S5 (cite GMN1992 for the curvature at
  s = 1/2; the referee's recollection, not checked at source).
  **The applied corrections have not been re-read by a referee.** Build: 71 pp, clean, 9 underfull lines.
- Referee KQ (`spectral_route_2026-09/notes/three_from_space_2026-11-18/working/referee_kq/REFEREE_KQ.txt`; K-equivariant
  index MINOR, even forms MINOR; independent engine, every number reproduces). Its MUST items: "no index gives three" and
  "3 x 16 only for de Rham" are false as written (indices add; a repeated summand gives three of one chirality); and the
  refereed T1 of DISPOSITIONS_TFS is too strong: one net chiral family holds only for the content S(X) x 16, while the
  graded content (S+ x 16) + (S- x 16bar) gives three 16 of one chirality and no mirror. Recorded: a REFEREED block at the
  end of DISPOSITIONS_Q.txt and a dated rider at the end of DISPOSITIONS_TFS.txt. In S8 the second item of Remark
  `scope:rem:families` is rewritten ("The count of three that does occur needs a declared field content": the index of
  irreducible twists, n1 + n2 - n3, only the de Rham grading among module-induced twists gives three, the two contents and
  their counts, each content a choice), the Families row reads "the three that occurs, an Euler number, counts chiral
  families only with a declared field content", the closing sentence says the index statements had a second
  independent computation and are applications of known equal-rank results (GKRS 1998), and the sources row points at
  the refereed files only. This text was sent to referee 8 as a follow-up read.
- Referee 8, follow-up (section "FOLLOW-UP (21:50 build)" of `referee8/REFEREE8_S8_2026-11-20.txt`): the index sentences
  match the KQ referee's citable K-i to K-iii and E-iii; nothing from the not-to-cite lists is used; M1-M12 were applied
  correctly. Applied: FM1 (the twelve-dimensional space, spacetime times Gr_2(V_+), named as something the framework does
  not contain; the conjugate generation counted as a third generation of the first chirality, which removes the apparent
  clash with "at most two copies"; "a repeated summand gives three" replaced by the sign rule), FM2 (the Families row
  names that declaration), FM3 (CHSW: half the ABSOLUTE value of the Euler number; GKRS described as the equal-rank
  character identity, not as a Dirac operator twisted by a representation of G, whose index is zero), FS1 ("the record
  found nothing that forces it"), FS2 (plus or minus), FS3 (GKRS cited as an example), FS4 ("an independent reader
  each"), FS5 (item title), FS6 (sources row: sections 0-7 of the note and section 2 of REPORT_EVENFORM only, leaving
  out the texture work). Build: 71 pp, clean, 9 underfull lines. **These last corrections have not been re-read.**
- Committed b4ead04 (20 Nov, at the author's request).

## 20 Nov, last: Section 8 restructured (author: "do s8 as you recommend")

Option 2 of `spectral_route_2026-09/notes/handoff_2026-11-20/PROPOSAL_S8_STRUCTURE_2026-11-20.txt`. Pre-edit copies
`tools/S8_src_pre_restructure_2026-11-20.tex`, `tools/assemble_pre_restructure_2026-11-20.py`.
- `tools/restructure_2026-11-20.py` moved five blocks VERBATIM to the new companion note
  `../S8b_not_supplied/` (S8b, 15 pp; see its README) and put summaries in their place:
  - the anomaly paragraph of Remark `scope:rem:minimal` (non-spin backgrounds) -> a three-sentence summary;
  - in 8.3, everything from "The fourth step can be made precise" to before Remark `scope:rem:closure` (the setup,
    Proposition `scope:prop:connection`, its attribution, the fibre-holonomy paragraph, the three limits, the observer
    composites, the closing paragraph) -> one summary paragraph citing [S8b, Sec. 2];
  - in 8.4, the discussion after Proposition `scope:prop:vertical` (the three readings and the eight structures) -> one
    summary paragraph, keeping the attribution of the proposition (parts (i)-(iii), (v) suggested by a reader; one
    independent check);
  - Remarks `scope:rem:operator`, `scope:rem:selection`, `scope:rem:freedom`, `scope:rem:worldline` -> a short
    paragraph "A first-quantised form"; the paragraphs "A dynamical principle" and "Consistency conditions" now point to
    [S8b, Sec. 3] and state the freedom result in one sentence;
  - Remarks `scope:rem:vacuum`, `scope:rem:families` -> short remarks with the same labels, citing [S8b, Secs. 4-5].
- Also: a sentence in the Section 8 introduction pointing to S8b; the 8.5 introduction; label `scope:sub:gauge` on
  subsection 8.3 (S8b cites it); the sources table's rows for the moved texts replaced by one row pointing to S8b, whose
  appendix lists the record folders; bibitem `SEightB` in `tools/assemble.py`.
- Kept in S8, unchanged: the table of 8.1, the premises, Remarks `scope:rem:minimal` (first two paragraphs) and
  `scope:rem:dimension`, the four steps, Remark `scope:rem:closure`, Proposition `scope:prop:vertical` with its proof,
  the combined Clifford structure.
- Build: 62 pp (was 71), 101 references (was 118), clean, 7 underfull lines. The summaries are new text and were sent,
  with S8b and the move itself, to a referee (`../S8b_not_supplied/referee_restructure/`).
- Restructure referee (`../S8b_not_supplied/referee_restructure/REFEREE_RESTRUCTURE_2026-11-20.txt`, MINOR: 10 MUST,
  18 SHOULD; scripts beside it). The move is exact (five raw blocks byte-identical; 238 of 252 moved sentences verbatim,
  the other 14 differing only by the listed fixes; S8_src differs from the old source only by the summaries and the six
  listed hand edits; all cross-document numbers right). Applied in S8: M1 the anomaly summary (its assumptions and
  limits restored; the global anomalies impose nothing on c = -1 representations; Wang-You cited for the group and the
  vanishing); M2 the connection summary ("natural" defined and used; the generic-curvature exception; every composite
  needs a non-Lorentz-invariant background and has no data of its own); M3 the readings summary rewritten with the
  referee's text (it restores "shares with the fibre its Clifford module and an isomorphism class, and nothing else",
  which Secs. 1.5 and 10 still cite, the one-block flux by (vi), the scope qualifiers, the spins 5/2, 3/2, 1/2, and
  "the statements about an independent connection are standard"); M4 the freedom sentence with its full premises
  (chirality, no anomaly, the conjugate, the (10,1,3), the SEL rider on the c-rule); M5 the first-quantised summary
  (any rank-ten bundle; the theory does not see the identification or the signature); M6 V_6, V_4 defined before
  Proposition 8.4; S12-S18 (intro sentence, "and one restatement of the premise", the vacuum summary's scope and the
  ranks 3, 5, 8, the readings sentence of "Consistency conditions", the record folders listed in the sources row, the
  title-page date now 20 Nov, the SEightB entry with its date and "a physical fermionic operator", sharper pointers).
  Applied in S8b: see its README. Build: 62 pp, clean, 13 underfull lines. These corrections have not been re-read.
