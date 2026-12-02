# BIG: the complete construction (working draft)

The full account of the construction, with its branchings, built on the crux paper. The plan is
[`../PAPER_PLAN.md`](../PAPER_PLAN.md) (the part map, sources, and the author's decisions D1–D3). Not registered in
`PAPERS.md`.

**13 November 2026: started.** The author's decision D3 was "Yes, new big_paper/".
- `big.tex` is a byte-identical copy of `crux_paper/crux.tex` at commit d1bffc9 (88 pp; clean build, no errors).
  The crux stays frozen there and is not edited further.
- `tools/` is a copy of `crux_paper/tools/` (the bibliography, merge and INSPIRE scripts, with the API cache). The
  scripts take the .tex path as an argument, so they run here unchanged, e.g.
  `python tools/assemble_bib.py big.tex tools/refs_verified.tex` and `python tools/merge_section.py big.tex
  working/draft_X.tex`. Some docstrings still say "crux.tex".
- `working/` will hold the part drafts (`draft_*.tex`), the referee reports and the apply diffs.

**Build:** `pdflatex big.tex` three times (the bibliography is inline; no BibTeX).

**Decisions in force:**
- the lock (S3) and the real-structure core of fg (S4) are standalones: BIG states their results and cites them (D1);
- the one-step LR Pati–Salam results stay in Part V only, marked as model building (D2);
- carried over from the crux: own work is one `\cite{Record}`; GU is not cited (changed 18 Nov: Weinstein is credited for the (6,4) identification, see the end of this file); the author's conviction stays out;
  question (a), the cone, stays open.

**13 November 2026: the decision tree (Part 0) drafted, refereed and merged.**
- New Section 2, "The construction as a decision tree" (`sec:tree`): a grade legend, Figure `tree:fig` (eleven stages
  A–K, path taken and alternatives) and Table `tree:tab` (32 nodes with grades and labels). TikZ added to the preamble.
- Draft `working/draft_tree.tex` (pre-referee copy `working/draft_tree_before_referee.tex`); one independent referee
  read, `working/referee_tree.txt` (4 MUST, 17 SHOULD, 10 MINOR), all applied, `working/DISPOSITIONS_tree.txt`. Not
  re-refereed after the fixes.
- Merged by `python working/insert_tree.py --apply`; `working/big_before_tree.tex` is big.tex before the merge.
  The test build `working/test_tree/` was deleted before committing.
- big.tex: 95 pp, no errors, warnings, undefined references or overfull boxes.
- To do when Part III exists: repoint the four nodes cited only to Record (D4, I1, I2, I4's GL-NT) to its sections.
  (Done at the Part III merge.)

**13 November 2026, later: Parts restructured** (`working/restructure_parts.py`; copy before in
`working/big_before_parts.tex`). I `part:select` the kinematic selection (fibre, why, type); II `part:finite` the finite
geometry and the global form; [III `part:branch` the branchings: being drafted in `working/draft_part3.tex`, to be
inserted at the marked comment above Part IV]; IV `part:limits` what no dynamics tested supplies (gauge … rigid);
V `part:declared` what declaring the vacuum gives (numbers, declared); VI `part:ledger` the ledger (ledger, supply,
conclusion). The introduction's reading guide is updated. 96 pp, clean.

**13 November 2026, later: Part III drafted, refereed and merged.**
- Part III `part:branch`, "The branchings", Sections 8–14 (pp. 35–52): the branch points (Table `br:tab:points`);
  Pati–Salam or SO(10) (fourteen directions, the soldered 54 and Lemma `br:lem:inertia`, proton decay with the Fierz
  correction, Test SO10S, the creative round); completions under the strict and extended readings (screen, heterotic
  levels, the RR4 one-loop update, type 0′, the product form); the arena of the vacuum datum (three cones, both sides,
  question (a) kept open, grade O); one step or two (the data line, the three-coupling lemma, GAP5, TS, Higgs parity,
  gauged parity); the potential and the thermal history (readings N/G/PQ, BAU, BAU-S, BAU-D, BAU-L, S-nu, GL-NR,
  GL-NT); the verdicts (Table `br:tab:verdicts`).
- Draft `working/draft_part3.tex` (pre-referee copy `working/draft_part3_before_referee.tex`; sources
  `working/part3_sources.txt`); one independent referee read, `working/referee_part3.txt` (2 MUST, 14 SHOULD,
  14 MINOR), all applied (two with changes), `working/DISPOSITIONS_part3.txt`. Not re-refereed after the fixes.
- Edits outside Part III: Def. `glob:readings` follow-on sentence ("flat or deconfined"); Rem. `rig:rem:hgloop`
  (RR4 of 12 Nov); Rem. `rig:rem:otherstrings` (ii) shortened to a pointer; tree node D4 and `sup:sub:transfer`
  (SO10S qualifiers); "Where" cells of D4, H2, I1, I2, I4 point to Part III; the introduction's reading guide lists
  Part III (and a sentence the old comment line had swallowed is restored).
- New references FradkinShenker1979, HallHarigaya2018 (INSPIRE-verified, `tools/refs_part3.tsv`).
- `working/big_before_part3.tex` is big.tex before the merge. The test build `working/test_part3/` was deleted.
- big.tex: 113 pp, no errors, warnings, undefined references or overfull boxes.
- For the author: the exploratory items kept in, marked exploratory/unrefereed — the soldering field theory
  (`br:sub:soldered`), type 0′ (`br:sub:type0`), Test HPN's M_t 172.55–172.79 GeV and the one-line HP count estimate
  (`br:sub:hp`). Author's decision, 13 Nov: "Keep them, marked".

**In progress (13 Nov):** Part III done (merged). Standalone S2 in `../standalone_papers/S2_lms_contour/` (TIED.md refereed and downgraded first); standalone S4 in `../standalone_papers/S4_lorentzian_real_structure/`.

**13 Nov, later: three precision fixes found while drafting S4** (`working/fix_from_s4.py`): Prop. `prop:lorentzian`(iii)
admissible operators are γ_F D_E for the whole Euclidean menu (D_E(φ,H) among them); its proof idea's "real exactly on the
anti-Hermitian part" restricted to purely Hermitian/anti-Hermitian operators; Rem. `fin:ko-six` scoped to a Lorentzian base
((7,3) admits only KO 4; Euclidean (10,0) admits KO 6). 113 pp, clean. S4 drafted (18 pp) in
`../standalone_papers/S4_lorentzian_real_structure/`; its referee read and the Besnard–Brouder novelty check are running.

**13 Nov, later still: Besnard–Brouder / Bizi credit for (J₋, γ_F)** (from S4's referee report,
`../standalone_papers/S4_lorentzian_real_structure/REFEREE_S4_2026-11-13.txt`; copy before the edits:
`working/big_before_bb_credit.tex`). The datum (J₋, γ_F), with D_F = γ_F D_E and Majorana–Weyl fermions, is already in
Besnard–Brouder, PRD 103 (2021) 035003, §III, and Bizi's thesis (arXiv:1812.00038, §§7.2, 8.1, 8.3); the composition is
Barrett's. Edits:
- §1 introduction (l. 166): "Of eight candidates … exactly one qualifies" now says it is the datum of the Lorentzian
  Standard Model of Bizi and of Besnard–Brouder, with Majorana–Weyl fermions as in Barrett.
- Rem. `fin:ko-six` (l. 1468): "as in Barrett2007" extended to Barrett2007, Bizi2018, BesnardBrouder2021.
- §"The Lorentzian composition", text before Prop. `prop:lorentzian` (l. 1622–1631): "The finite Dirac operators of the
  Euclidean theory are D_E(φ,H)" → "… of the Chamseddine–Connes form are …", and a sentence that they form a subspace of
  the Euclidean menu (all Hermitian, odd, J₊-real operators), which is what "this whole menu" refers to.
- Prop. `prop:lorentzian`(iii): composed operator written with D_E (was D_E(φ,H)); closing sentence in the proposition:
  apart from uniqueness among the eight data, the datum of (iii) is that of Bizi2018 and BesnardBrouder2021, with
  Barrett's composed real structure and Majorana–Weyl fermions.
- Paragraph after the proposition: the qualifying datum is the one Bizi and Besnard–Brouder adopt (Bizi fixes the Krein
  form by kinetic definiteness and the real structure by the Majorana term); what the proposition adds is the eight-case
  classification by real shells and the tachyonic Majorana sector of (J₊, χ₋).
- Ledger §`led:sub:removed`, first bullet: "the selected datum is that of Bizi2018, BesnardBrouder2021".
- New references BesnardBrouder2021 (journal title per Crossref), Bizi2018 (INSPIRE-verified, `tools/refs_bbcredit.tsv`,
  `tools/out_bbcredit.txt`), appended to `tools/refs_verified.tex`; bibliography rebuilt with `tools/assemble_bib.py`.
- Not changed: decision-tree rows (l. 404, E5 l. 538), which state the verdict only.
- big.tex: 113 pp, no errors, warnings, undefined references or overfull boxes.

**13 Nov, later: two precision fixes found while drafting SHORT** (`working/fix_from_short.py`; copy before in
`working/big_before_short_fixes.tex`): §1's m_R uncertainty now says ×0.6–1.7 (90 %, one-loop matching) and points to
Rem. `decl:rem:scale`; §1's time-reversal sentence cites Prop. `type:time` instead of only Record. Not changed: SHORT's
report that §1 understates the Lorentzian datum's conditions — S4's refereed Thm 6.1 shows real shells plus the Majorana
mass already force (J₋, γ_F). 113 pp, clean.

**13 Nov, later: two precision fixes found while drafting S5** (`working/fix_from_s5.py`; copy before in
`working/big_before_s5_fixes.tex`): Thm `gauge:natural`(ii) now says the gradient form holds "up to a first-order gauge
transformation" (the record's Whitehead step); §`sup:sub:open` now says Lemmas G and F were refereed in two rounds
(doors H4/H7 NOTE). 113 pp, clean.

**13 Nov, later: Cor. `gauge:corF` premise corrected after the S5 referee read** (M1 of
`standalone_papers/S5_naturality/REFEREE_S5_2026-11-13.txt`; copy before in `working/big_before_corF.tex`; edited by
hand): the corollary now carries the structure-group hypothesis of Thm `gauge:natural` and the premise that the gauge
bosons are first-order excitations (field strength nonzero at first order in the metric perturbation); the prose after
it says that for colour and SU(2)_L the premise is a reading of data plus "not composites, or bound states, of metric
fluctuations", replacing "the premise is data"; the H5 row of the doors table (App. `app:doors`) adds "read as not
composites of metric fluctuations"; the summary after that table in App. `app:doors` of closures resting on premises
("reduce to H5") adds that H5 assumes this for every factor. §`sup:sub:open` already points to "the premise of
Corollary `gauge:corF`" and is unchanged. No grade or other claim changed. 113 pp, clean.

**13 Nov, later: S3 referee fixes** (BIG-DISCREPANCIES of `standalone_papers/S3_lock/REFEREE_S3_2026-11-13.txt`; copy
before in `working/big_before_s3_fixes.tex`; edited by hand):
- (b) Rem. `rem:local` (l. 3201): "a saddle of the truncated potential, the setting of the claim in CCvS2013" (was "of
  the spectral potential"); the matching sentence of the declared-vacuum paragraph (l. 4379) also says "truncated
  potential".
- (a) Thm `sign:partner` (l. 3693–3696): (H2) now reads "apart from a term that depends on H only through the scalar
  field tr H(x)H(x)†, all H-dependence of the action, at constant and at non-constant fields, comes from that trace", and
  the radius is "held by the term of (H2), for example a potential ∫g(tr HH†) d⁴x" (was "any function of tr HH†"); the
  proof's first sentence (l. 3704) says the term of (H2) gives the partners the same quadratic form "since the first
  variation of tr H(x)H(x)† vanishes on partners". (The referee showed that a derivative term c tr(∂H∂H†) escaped the
  old wording, and that locality is not needed.)
- (d) Lemma `lem:formfactor` proof (l. 3565–3567): cites Iochum–Levy–Vassilevich for the form factor with Laplace-
  transform cutoffs and says the computation holds verbatim for complex τ; §`sign:sub:majorana` (l. 3666): the Majorana
  form-factor sentence cites Kurkov–Lizzi–Vassilevich with the record.
- New references ILV2012 (CMP 316 (2012) 595) and KLV2014 (PLB 731 (2014) 311), INSPIRE-verified
  (`tools/refs_s3ref.tsv`, `tools/out_s3ref.txt`), appended to `tools/refs_verified.tex`; bibliography rebuilt with
  `tools/assemble_bib.py` (176 entries; the rebuild also re-sorts by first citation, which moves Record from 5th to 8th).
- Checked: BIG does not state S3's old Prop 7.5 (unit outsides), which the referee found stated with the wrong group
  action (M1); `rem:boundaries` only reports the two-region verdict. Any future statement of it here must let U act
  identically on the L and R slots (frozen lock Prop 4.6). Not changed: (c) needs no edit; (H1) still writes
  Tr_{R⊕R̄} f_R(D_A²/Λ²), where S3 now writes Tr(P_{R⊕R̄} f_R(D_A²/Λ²)) (referee S7, raised for S3 only).
- big.tex: 114 pp, no errors, warnings, undefined references or overfull boxes.

**13 Nov: titles chosen and AI disclosure rewritten** (see PAPER_PLAN.md, "Titles and AI disclosure"). Builds clean.

**14 Nov: corrections from the requirements audit** (`../spectral_route_2026-09/notes/requirements_audit_2026-11-13/NOTE.md`
§3 and §7, refereed twice; applied at the author's instruction, "make the fixes"; copy before in
`working/big_before_audit_fixes.tex`; edited by hand):
- (v) was misstated ("two tunings of f₂Λ², for m_R/Λ and v/Λ"; "one coefficient sets both scales"). Rem. `num:rem:tunings`
  is rewritten: with Newton's constant fixing f₂Λ² = π²M̄²_Pl/8, the scalar mass terms are of order (g·M̄_Pl)², with
  g·M̄_Pl ≈ 1.3 × 10¹⁸ GeV, for any cutoff; the Majorana masses change them by less than 10⁻⁷; m_R and v are declared and
  tuned against that scale, (m_R/gM̄_Pl)² ≈ 10⁻⁹ and (v/gM̄_Pl)² ≈ 4 × 10⁻³²; the coefficient fixes neither scale.
  Reworded to match: the (v) row of Table `led:tab:inputs`, Rem. `led:rem:kinds` (first and last paragraphs), the item in
  §1's summary table and the K row of the introduction's table ("two tuned scalar masses").
- (ii) at three families: a new paragraph after the one-family derivation in §`led:sub:declared` (Test II-3F, refereed,
  II-DEGENERATE). With T0 the record's reason holds (top doublet 1.4 × 10⁻³ s_max above a down-type one); for other
  textures the split is 5 × 10⁻⁹ to 6 × 10⁻⁵ s_max with a texture-dependent sign, and exactly zero on the span of the inner
  fluctuations; the colour-octet and hypercharge-7/6 leptoquark doublets are degenerate with them; a (15,2,2) mass term of
  at least 10⁻⁶ s_max makes a b–τ doublet the lightest, with the top doublet a quarter of that term above it; loops not
  computed. The (ii) row of the table gets a three-family clause.
- (iv): the anti-correlation now states its condition, a common sign of the boundary mass squared (the (iv) paragraph of
  §`led:sub:declared` and Rem. `led:rem:kinds`), with one sentence on opposite signs (the portals to the carrier decide).
  The (iv) row names the colour-octet doublets.
- J6 and texture T0: the J-list of §`sup:sub:entry` (J6 is the baryon asymmetry through leptogenesis, which relies on
  the type-II term when the neutrino Dirac masses equal the up-type ones); the leptogenesis row of Table
  `decl:tab:consequences`; row I4 of the introduction's table; node I4 in §`br:sub:thermalverdict`. §`br:sub:seesaw` gets
  one sentence: with other textures thermal N₁ leptogenesis, at M_1 ≈ 10⁹–10¹² GeV, is possible with small declared
  type-II coefficients; a fit, untested.
- θ̄: Rem. `led:rem:kinds` calls it a condition that the data impose on the phases of declared couplings (was "Standard
  Model data"); J8 asks why those phases are small.
- (iii): "on the linear field" added to "(vi) implies (iii)" in the table and in Rem. `led:rem:kinds`.
- Table `led:tab:inputs` is now `[tp]`. The longer table no longer fit as a top float and had been pushed to the last
  page; it now sits on p. 88, beside §22.1.
- Not changed: tree node K ("two tunings (v)" is right as written); the declared-vacuum sentence "one of the two tunings
  of input (v) fixes its size w" (right). No numbered environment was added, so SHORT's cited numbers stand.
- big.tex: 115 pp, no errors, warnings, undefined references or overfull boxes. The applied text was not re-refereed.

**14 Nov: Test BNL, the box-null doublets at one loop** (`../spectral_route_2026-09/notes/box_null_loops_2026-11-14/NOTE.md`
§7, refereed, no MUST; applied at the author's instruction; edited by hand; git holds the text before):
- (ii) at three families, the paragraph after the one-family derivation in §`led:sub:declared`. "Loops were not computed"
  is replaced by the one-loop result. The scalar loop is the same on all the doublets left degenerate at tree level. The
  gauge loops (every scheme tested) and a PS-invariant (15,2,2) mass shift each in proportion to its (15,2,2) fraction:
  0 and 1 for two down-type doublets, 1/4 for the top doublet. So the top doublet is never the lightest. The paragraph
  closes with "no one-loop effect in this content supplies it".
- The (ii) row of Table `led:tab:inputs` gets "At one loop the top doublet is never the lightest."
- big.tex: 115 pp, no errors, warnings or undefined references. Not re-refereed.

**14 Nov: Test L3F, the lock at three families** (`../spectral_route_2026-09/notes/three_family_lock_2026-11-14/NOTE.md`
§3, refereed, LOCK3-HOLDS; applied at the author's instruction, "apply them"; edited by hand; git holds the text before):
- Rem. `rem:lockscope`: "with three families the identity holds family by family, but the weak sense of 'prefers' does
  not carry over" is replaced by the refereed statement. The weak sense carries over against every configuration with the
  same heavy-neutrino masses m_R,i, each spread within its family: a preference needs a ghost below 2 max m_R,i, and a
  minimum, even a local one, needs one below 2 min m_R,i unless f vanishes on that window. It fails only against
  configurations that change the heavy masses, which the declared family matrix fixes.
- §`sup:sub:open`: the clause ", and, with three families, in the weak sense of preference" is deleted from the locks
  beyond their settings.
- The frozen crux (`crux_paper/crux.tex`, the base of BIG at d1bffc9) carries the same two sentences and was not edited,
  as with the 14 Nov audit fixes.
- big.tex: 115 pp, no errors, warnings, undefined references or overfull boxes. Not re-refereed.

**15 Nov: the sharpened requirements in §`sup:sub:conditions`** (applied at the author's instruction, "yes write them in";
edited by hand; git holds the text before). One new paragraph, after "The record's last rounds sharpen alternative (a)" and
before "Condition `sup:cond:strict` is a screen". Sources: the state-structure inventory, Test BNL, Test L3F and Scoping
EMJ, all refereed; the combination round and Scoping DT, unrefereed and called unrefereed in the text.
- (i): what must be selected is D5's orbit, against a spread Majorana mass, E and the sextet.
  - PS-invariant signs would suffice, but no positive PS- or U(8)-invariant functional supplies them, with three families
    as with one at fixed heavy-neutrino masses.
  - A point datum also selects the orbit: a majorant-commuting orthogonal complex structure of the right-handed class,
    equivalently a right-handed pure spinor. It breaks PS by hand, exists on the geometric fibre only over a Lorentzian
    base, and fixes an oriented spatial axis and a shear.
  - The emergence of a metric with a time direction supplies the PS type, not the datum.
- (ii): a T3R-odd splitting on the tree-degenerate doublets, favouring up-type quark couplings over lepton couplings,
  larger than the one-loop spread in the (15,2,2) fraction, at a stable D5. Neither the gauge loops (every scheme tested)
  nor D5's own loops, which favour lepton couplings, supply it.
- (iv) with the decuplet-over-sextet ordering: the scoped monotone anti-correlation (referee A's form). Both together need
  mixed-sign channel weights, with a negative-norm compact-channel mediator, or channels outside so(10) with declared
  mediators. Scoping DT's "two independent signs" (8a, 8b) was left out because it is unrefereed.
- The searches: none of the 50 state-setting structures (refereed), and none of the combinations or the 40 deeper-theory
  architectures (unrefereed), supplies an input by its own consistency. Among the architectures, only supersymmetry
  forces the pure-spinor cone, and strict K2 excludes it.
- big.tex: 116 pp (was 115), no errors, warnings, undefined references or overfull boxes. Not re-refereed. The crux is
  not affected.

**16 Nov: the (ii) one-loop wording narrowed to the refereed scope of the sandwich lemma** (S7 referee T2, M1-M3,
`../spectral_route_2026-09/notes/spec_paper_plan_2026-11-16/DISPOSITIONS.txt`; at the author's instruction, "Yes, correct BIG"):
- `led:sub:declared` (ii) paragraph: the scalar-universality hypothesis stated; "never the lightest" becomes "never strictly the
  lightest on the affine part"; narrow tuned windows of the (iv) mass with generic neutrino Dirac masses noted.
- Table `led:tab:inputs` (ii) row and the 15 Nov `sup:sub:conditions` sentence changed to match.
- big.tex: 116 pp, clean. Not re-refereed.

**16 Nov, later: the pure-spinor sentence of `sup:sub:conditions` corrected** (S7's two referee reads,
`../standalone_papers/S7_specification/DISPOSITIONS_S7_2026-11-16.txt` M1 and `DISPOSITIONS2_S7_2026-11-16.txt` M1, S2;
at the author's instruction, "Yes, fix BIG"):
- "is forced only by supersymmetry, which the strict reading excludes" was too blunt. The strict reading excludes N = 1
  and leaves only a non-chiral N = 8 with Pati-Salam-charged supercharges (Proposition `glob:screen`).
- For a nilpotent charge whose square gives the cone's quadrics the text now gives the sharper reason: odd (4,1,2)
  generators that, as Lorentz scalars, map states obeying the strict reading to states that do not, and, for one
  multiplet of spinors of one chirality, have a two-form, not a scalar, in the (6,1,1). Cited to the record.
- The spinor statement is proved for spin 1/2 by S7's second referee and has not been read by another referee.
- The copy before the edit is `working/big_before_k2_sentence_2026-11-16.tex`. big.tex: 116 pp, clean. Not re-refereed.
- Not changed: the same wording in the 15 Nov entry above, which is a log of what was written then; and the door-0,
  deeper-theories and K2-scoping notes.

**18 Nov: audit against the record of 14-18 Nov** (at the author's instruction, "update the s8 and other papers fully to
reflect the current state of the program"). The audit is `working/AUDIT_2026-11-18.txt` (an independent instance; every
anchor checked, the list compiled on scratch copies). All 29 BIG entries applied by `tools/apply_audit_2026-11-18.py`;
five references added by `tools/add_bib_2026-11-18.py` and `tools/assemble_bib.py`. Copy before:
`working/big_before_audit_2026-11-18.tex`.
- MUST (5): "The geometry fixes what a generation is" (abstract, §1.5) becomes "Under the stated premises the geometry
  selects ..."; §23.2, mixed-sign weights do not need a negative-norm mediator (Screen GTM: undetermined); the (6,4)
  factor beside the Lorentz group credited to Maraner 2004; "irreducible implies first order" credited to KMS and
  Terng 1978.
- SHOULD (13 items): the gauge fields (the conjugate-families reason for the separate bundle in §15.1; the conditional
  existence statement and the gauge-fields-first route in §15.4); Tests WN, RV and MM at the end of §4.5 and one
  sentence in §1.3; the fibre's spinor bundle and the flux-spin lemma in §7.1; what the GTM and L120 screens found;
  the Austermann wording; R6 marked unrefereed; "decuplet-over-sextet ordering"; the λ < −1/4 scope of the EMJ
  sentence; Appendix C source rows for 13-18 Nov.
- OPTIONAL (6 items): Test SD; Test Q9-GW; Appendix B rows; three sentences S8 already had; the premises in the
  one-sentence summary; the date.
- Not applied: B25 (citing S7), deferred until S7's title is chosen. Not decided: S8 credits Weinstein beside
  Austermann for the (6,4) identification, BIG and SHORT credit Austermann alone; the author's call.
- No result number of BIG moved. big.tex: 119 pp (was 116), no errors, undefined references or overfull boxes.
  **The new text has not been read by a referee**, and the audit did not read §§3.1-3.2, 6, 7.2, 8-11, 12.1-12.3,
  13-14, 16-17, most of 18, 19, 20.1-20.2, 21.1-21.2 or the bodies of Appendices B and C line by line.
- S8 copies passages of big.tex by line range: the ranges were re-based (`../standalone_papers/S8_why_metrics/tools/
  rebase_big_ranges_2026-11-18.py`) and S8.tex checked identical, up to whitespace, to the version before this edit.

**18 Nov, later: Weinstein credited beside Austermann** (author: "Add the credit"). The identification of (6,4) with
Pati-Salam and one generation is now "observed by Weinstein and published by Austermann", with S8's wording and
reference (`WeinsteinGU`), applied by `tools/add_weinstein_credit_2026-11-18.py`. This replaces the earlier rule "GU is not cited" for this one credit; the
author's conviction still stays out. No line was added, so S8's line ranges did not move; S8 picks up the same credit
in one sentence it copies from BIG. Builds clean: BIG 119 pp, SHORT 16 pp, S8 42 pp.

**18 Nov, Barrett 2024.** `tools/add_barrett2024_2026-11-18.py` adds one sentence to the related-work paragraph of the
introduction citing J. W. Barrett, *Commuting Clifford actions*, arXiv:2405.08716 (read in full at source), and the
entry `Barrett2024` to `tools/refs_verified.tex`. The sentence sits inside an existing line, so S8's line ranges did
not move (S8.tex reassembles identically). Pre-copy `working/big_before_barrett2024_2026-11-18.tex`. Build 119 pp,
clean. S4 carries the fuller credit (see its dispositions).

**24 Nov: the light-Higgs benchmark's checks of 22-24 Nov** (author: "do 1 then 2", after Check IH-R). Applied by
`tools/apply_benchmark_2026-11-24.py` (five exact-match edits; pre-copy `working/big_before_benchmark_2026-11-24.tex`).
- §`br:sub:glnt` (Test GL-NT): "D5 surviving inflation, which was not computed" is replaced by what Checks VC, IH and
  IH-R computed. D5 survives inflation up to H ≈ 1e13 GeV; the light Higgs survives an inflaton of the declared classes at
  threshold only where the matched Higgs mass is at least about 125.6 GeV, which the record's matchings straddle.
- Remark `sign:neutral`: three paragraphs on Ranking RK, Audit AA, Checks IC, BV, LD, RI, VC, IH and IH-R. They cover
  the parity-complete benchmark point under the record's controls, its added items, its vacuum, and its history through
  inflation, which is undecided at the record's precision with the declared inflaton classes and xi = 1/6.
- Table `tests:table`: three rows (RK, BV, RI, LD; AA, IC; VC, IH, IH-R), with daggers. Table `src:table`: the nine note
  folders, in the row of Remark `sign:neutral`.
- Sec. `br:sub:pg`: one sentence on the walls question for that completion's own history.
- Referee: one independent read, `working/referee_benchmark_2026-11-24.txt` (MINOR REVISION; 4 MUST, 12 SHOULD,
  8 MINOR). All 24 items were applied by `tools/apply_benchmark_fixes_2026-11-24.py` (pre-copy
  `working/big_before_benchmark_fixes_2026-11-24.tex`); see `working/DISPOSITIONS_benchmark_2026-11-24.txt`. Not
  re-refereed after the fixes.
- Every edit falls after line 2702; lines 1-1800 are byte-identical to the copy before both edits, so S8's %%BIG
  ranges (all below line 1800) did not move.
- Build: 121 pp (was 119), no errors, warnings, undefined references or overfull boxes.
- Not yet in BIG: the 19-22 Nov items outside the benchmark line (Tests MP-SC, HSM; Scoping NP2; Check SO; the Higgs
  premise screen; creative round HC; Audit HA; computation CB). Scoping MD (23 Nov) concerns the benchmark's
  Peccei-Quinn dial and is also not yet in.

**30 Nov: fixes from the whole-construction review** (`../spectral_route_2026-09/notes/construction_review_2026-11-30/
SYNTHESIS.md` §5 A; author: "do the fixes and the two-step test first"). Applied by `tools/apply_review_fixes_2026-11-30.py`
(pre-copy `working/big_before_review_fixes_2026-11-30.tex`):
- tree: new node D0 (the identification of the physical fermions with the fibre's half-spinor, premise (A2), graded P);
  D2 re-graded "T, given D0";
- H3 qualified: the exchange windows sit on the truncated spectral action's quartic b tr(G²), b = 2c₄ > 0;
- Remark `led:rem:kinds`: the ledger's entries are stated against the spectral potential; against a generic renormalisable
  LR–PS potential (ii)–(v) are coupling regions;
- new Remark `rem:separation` after Cor. `cor:separate`: (N0) and the SO(10) case of Thm `why:thm:positivity`, integer spin
  under the observer's rotations, and the BRST cohomology of the spinor module (from S8's `fib:rem:osp`).
- S8's %%BIG%% ranges re-based (`../standalone_papers/S8_why_metrics/tools/rebase_big_ranges_2026-11-30.py`; all +7 lines);
  S8.tex reassembled identical up to whitespace.
- Not yet: node J1 (pending Test TSC); the decuplet-only arena for H2 (a reviewer's computation, not yet archived).
- Build: 128 pp, no errors, warnings or undefined references. Not re-read by a referee.

**30 Nov: node J1, Test TSC** (`../spectral_route_2026-09/RESULTS_2026-11-30_testTSC_two_step_corner.md`; frozen, run,
results refereed ACCEPT WITH CORRECTIONS). J1 now says the spectral relations are excluded on the two-step line too: at the
corner where g₃, g_{B−L}, g_L, g_R meet, with the cutoff there, M_t = 184.4 GeV for the carrier that gives 190 GeV at
one step (tree-level matching, light doublet = h_u). Grade unchanged (E). Edited by hand (pre-copy
`working/big_before_tsc_J1_2026-11-30.tex`). S8 ranges re-based (`rebase_big_ranges_tsc_2026-11-30.py`, all +2);
S8.tex reassembled byte-identical. Build: 128 pp, no warnings.
