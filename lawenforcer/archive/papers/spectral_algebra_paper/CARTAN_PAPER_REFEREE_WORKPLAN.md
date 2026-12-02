# Referee evaluation of `y14_cartan_spin_finite_algebra` — findings audit and work plan

**Date:** 2026-08-02.
**Subject:** external referee-style evaluation of the Paper-I split
(*Cartan–spin reconstruction of the Standard Model finite algebra*).
**Verdict on the report itself:** high quality, adversarially checked here;
every concrete technical claim in it is **correct**, including the one
normalization overstatement it found. No claim in the report was refuted,
but two of its framing complaints understate what the manuscript already
proves (see F1, F5 below).

## 0. Independent verification performed (2026-08-02)

- Re-ran `scripts/348_order_zero_cartan_split_gate.py`: PASS. The script
  verdict is *stronger* than the paper's own framing: slaved action excluded
  by order zero (Lemma A), internal ideal splits excluded, eight admissible
  assignments, two J-conjugate minima, minimum ≅ A_PS.
- Scratch check `check_referee_lattice.py`: radical vectors annihilated;
  rank(∩_N)=2; det G_ext = **−1** with primitive columns (∩_N/2), det = **−4**
  with the actual ∩_N columns — the referee's normalization point is
  **confirmed**; the paper's displayed G_ext does use the primitive columns,
  so the *matrix* is right and only the closing sentence of
  Thm `thm:relative-duality` ("unimodular completion of the absolute
  intersection form") overstates.
- Dimension tables re-checked: 257/165/40 (order-zero closures) and
  26/24 (rank-1/rank-2 factorwise centralizers) confirmed.

## 1. Findings triage

| # | Referee issue | Status after audit | Class |
|---|---|---|---|
| F1 | "Reconstruction" too strong; D4–D6 encode the answer; retitle/reframe as conditional selection | Partly right, partly answerable with new lemmas (see below) | B + C + D |
| F2 | "Holonomy" ungrounded (no connection constructed) | Correct for the standalone paper (the parent programme's connection is not imported) | C |
| F3 | Central chain not realized on one written bimodule; no π_PS on W⊕W̄; K_F unconnected to Cartan carrier | Correct; the paper concedes it explicitly. Both carriers are 32-dim complex, so an intertwiner theorem is *plausible* and worth attempting | **A** |
| F4 | Equalizer theorem should be scoped to "the specified Majorana block" | Correct as a wording matter; the clean repair (full D on the Cartan carrier) rides on F3 | A + C |
| F5 | Novelty/literature inadequate (CCM 2007, CC–vS 2013, 2026 PLB DeWitt–PS paper) | Correct that the section is missing. **Key fact the referee does not know:** the 2026 PLB article (Austermann, doi:10.1016/j.physletb.2026.140447) is, per `EXTERNAL_LITERATURE_MECHANISM_REVIEW_v94.md` §5.3, *the public summary of this programme itself* — prior art to cite and disclose, not independent scooping | C + D |
| F6 | det = −1 completes ∩_N/2, not ∩_N; "unimodular completion of the absolute intersection form" literally false | **Confirmed** (−4 with absolute columns). Exact fix known | C |
| F7 | Hypercharge is a weight calculation, not a gauge derivation | Already conceded in `rem:no-global-group`; rename the proposition | C |
| F8 | "Claude" as author violates journal AI-authorship policies | Journal-dependent; deliberate programme-wide choice | D |

Class A = new mathematics; B = new lemmas upgrading a rule to a theorem;
C = bounded text edits; D = author decision required.

### Where the referee undersells the manuscript (usable in a response)

1. **Colour–weak tensor blocks are not excluded "by rule".** The order-zero
   classification *includes* the tensor-product enlargements — the 257 and
   165 cases contain M₈(ℂ) colour⊗weak blocks — and they are eliminated by
   the declared minimality principle, not by fiat. What is a rule is
   minimality itself and the bivector generating set; the enumeration over
   enlargements is a theorem.
2. **The slaved (unsplit) action is excluded by theorem** (Lemma
   `lem:slaved`), not assumed away; script 348 certifies this. So the
   support split itself is forced by order zero; only *which* assignment is
   taken is settled by minimality.

## 2. Work plan

### WP-A. One-carrier realization (F3 + F4 repair) — the substantive item

Goal: kill the three-constructions seam. Steps, script-first:

1. **Script (next free number, ≥402):** build π_PS explicitly on
   H_F = W ⊕ W̄ block-by-block on (W₊, W₋, W̄₊, W̄₋) for the PAA support
   assignment; verify order zero, the A_N restriction, and read off the two
   characters on L ⊕ JL — i.e. *derive* eq. (5.2)–(5.3)
   (`eq:two-character-actions`) instead of asserting them.
2. Extend D_M by zero to the full doubled carrier; verify self-adjointness,
   oddness, J-reality; verify the equalizer computation lands on the same
   ker(χ_ℓ − χ_R) from the full-carrier commutators.
3. **Intertwiner attempt:** both H_F and K_F are ℂ³², carrying
   (A_SM, J, γ) structures. Decompose both as A_SM-bimodules into
   irreducible classes with multiplicities and compare, including the
   grading and J-transport. Two acceptable outcomes:
   - unitary equivalence found → new theorem, upgrades the paper exactly as
     the referee's essential-revision #4 asks;
   - a proven multiplicity/grading obstruction → state it as a lemma and
     demote K_F to an explicitly independent example (referee's alternative
     branch: "reduce the prominence of the latter").
4. **Full-D construction on the Cartan carrier** (referee's "clean repair"
   for F4): exhibit a full D whose non-Majorana blocks satisfy first order
   on all of A_N, and prove the Majorana character equality is its only
   algebra-reducing condition.
5. Fold results into the paper: new subsection in §5 (representation +
   characters derived), revised §6 opener (intertwiner theorem or
   obstruction lemma), rescoped Thm `thm:equalizer` statement.

### WP-B. Justify or fence rule D4 (F1 substance)

New lemmas, all finite-dimensional and scriptable:

1. **Compactness selection lemma:** among the bivectors of the (6,4) DeWitt
   space, exactly the factorwise ones (Λ²E₆ ⊕ Λ²E₄ = maximal compact
   subalgebra of so(6,4) fixed by the D3 Cartan involution) act
   skew-adjointly on the definite spinor inner product; the mixed bivectors
   E₆∧E₄ are the noncompact directions. This upgrades "factorwise" from
   prescription to a consequence of D3 + unitarity of the carrier.
2. **Eliminative lemma for the alternatives the referee names:** compute the
   star envelopes of (a) the full Cl(E₆⊕E₄) action and (b) the graded
   tensor product on the same carrier; show each is a full matrix algebra
   (no proper finite SM-bearing subalgebra survives order zero on the
   doubled carrier), so the alternatives die by theorem, not exclusion.
3. Rewrite D4's prose: the only remaining *rule* content is (i) generation
   by spin bivectors (justified by 1) and (ii) minimality (kept as a named
   selection principle, prominent in title/abstract/main theorem).

### WP-C. Bounded edits (F1 wording, F2, F4 wording, F6, F7)

1. **Title/abstract/main theorem:** make the conditional character primary.
   Candidate title: *"A conditional reconstruction of the Standard Model
   finite algebra from a (6,4) Cartan split"* (final choice = author).
   Main theorem restated to open with the hypotheses: "Under the
   factorwise-envelope, support-minimality, rank-one-orbit, and
   nonzero-Majorana prescriptions …".
2. **Holonomy → compact terminology sweep (F2):** replace "compact
   holonomy", "holonomy ideals", "spin-holonomy bivectors", "complete Cartan
   holonomy" with "maximal compact Lie algebra", "compact spin-factor
   ideals", etc. (~15 sites incl. D4, `eq:three-ideals` prose,
   Thm `thm:order-zero`, appendix). Alternatively add one definition
   remark; the sweep is cleaner for a standalone paper.
3. **F6 fix (mandatory):** in Thm `thm:relative-duality`, replace the final
   sentence by "…a unimodular completion of the primitive saturation
   ∩_N/2 of the intersection pairing"; add the basis-free formulation via
   the saturation of im(K₀(A_N) → K₀(A_N)^∨); add one honest sentence that
   the divided form has not been shown to be itself an index pairing.
4. **F4 wording:** Thm `thm:equalizer` title → "First-order equalizer of the
   Majorana block"; statement scoped to D_M (the full-D scope upgrade comes
   from WP-A.4 if it lands).
5. **F7:** rename Prop `prop:hypercharge` → "Standard hypercharge weight
   embedding"; keep `rem:no-global-group` as is.

### WP-D. Related-work section (F5)

New §1.x "Relation to prior work and precise novelty":

- Chamseddine–Connes 2007 (*Why the Standard Model*, KO-6 classification
  route) and CCM 2007 — already in the bibliography, must be engaged.
- Chamseddine–Connes–van Suijlekom 2013 (arXiv:1304.8050) — Pati–Salam from
  weakened first order; contrast: there the algebra is an input class, here
  it is selected from the DeWitt/Cartan datum.
- **Austermann PLB 2026** (doi:10.1016/j.physletb.2026.140447) — cite AND
  disclose the relationship (programme's own published summary); state
  exactly what the present paper adds beyond it (the full proofs it defers).
- Finite-real-spectral-triple structure theory (Krajewski; Paschke–Sitarz)
  — reformulating the support-assignment category in standard
  bimodule/multiplicity language, as the referee suggests, also serves WP-A.
- Optionally Veras I–V (Zenodo 2026) as parallel-lineage work.
- Close with the explicit novelty list (the referee's own four candidates):
  support-assignment enumeration; rank-one factorwise-centralizer
  comparison; two-character maximality theorem; chain-relative lattice
  completion.

### WP-E. Author decisions required (blocking, not researchable)

1. **Byline (F8):** keep "Claude" as author (accepting desk-rejection risk
   at Elsevier/Springer venues) vs. move to a signed AI-contribution
   disclosure with L. McCurrach as sole author. Venue-dependent.
2. Final title wording (WP-C.1 candidate offered).
3. Whether WP-A.3's intertwiner, if it fails, should trigger restructuring
   §6 or just a scope remark.

### Sequencing

1. WP-A.1–2 and WP-B.1–2 scripts (independent, can run in parallel).
2. WP-A.3–4 (depends on A.1).
3. All WP-C edits + WP-D section (text-only; C.3/C.5 can go in immediately).
4. Rebuild with `v94\tectonic.exe` (NOT pdflatex), re-run
   `build_standalone_series.py`, record new sha256.
5. Optional: draft referee response noting §1's two undersell points.

## 3. Non-issues (no action)

- All core calculations (signatures, mod-16 table, Clifford envelopes,
  257/165/40, Segre orbit, 26/24, equalizer, K₀ matrices, det −1 on the
  primitive form) verified by the referee and re-verified here.
- The paper's existing honesty apparatus (D1–D6, `rem:no-global-group`,
  `rem:dirac-nonunique`, the limitations list) was singled out as a
  strength; preserve it through all edits.

---

# EXECUTION RECORD (2026-08-02, same day)

All work packages executed. Paper rebuilt (24 pp, tectonic, zero undefined
refs), series zip re-issued: final sha256 `8185f4ee9ff210536a5addda502840aaff24414a9d4910928495df5eee24c396` (after the byline/disclosure change was also applied to Papers II and III, both rebuilt).

## WP-A — one-carrier realization: DONE, stronger than planned
Script `403_cartan_carrier_one_realization.py` (46/46):
- pi_PS written block-by-block on (W+, W-, cW+, cW-):
  (m x 1_2, conj m x 1_2, 1_4 x conj qL, 1_4 x conj qR); envelope dim 40
  re-derived on the explicit carrier; order zero verified on the full
  algebra.  Paper: new §4 subsection `sec:explicit-rep`
  (lem:carrier-blocks, eq:pi-blocks / eq:pio-blocks with pi^o = the
  sector-swapped transpose).
- Two-character actions DERIVED: pi = diag(conj chi_l, conj chi_R),
  pi^o = diag(conj chi_R, conj chi_l) on (L, JL) — equals the old display
  after basis swap + the star automorphism (rem:character-convention);
  equalizer invariant; thm:equalizer proof updated, retitled
  "First-order equalizer of the Majorana block".
- **First-order classification (prop:first-order-class, proof fully
  in-paper, certificate optional):** kinematic first-order space for A_N
  = {0}; for A_SM = exactly 16-dim, supported on W- <-> cW- only,
  T symmetric, entries (mu, beta, w in C^{3x2}): lepton-lepton
  [[mu,beta],[beta,0]] (e^c-e^c entry FORBIDDEN — concords with
  rem:dirac-nonunique's [[a,b],[b,0]]) + 12-dim leptoquark cross part
  (the known non-physical modulus, cites Cacic + Boyle-Farnsworth).
  Cartan carrier is Yukawa-STERILE; the two-character equalizer is the
  ONLY algebra-reducing mechanism. This answers referee issue 4 beyond
  the requested repair (no "full D" exists to worry about).
- **Intertwiner adjudicated NEGATIVELY (thm:dressing-obstruction):**
  central colour element eigenvalue multiplicities (6,6) on H_F vs
  (12,0) on K_F; robust under every real star automorphism. Combined
  with prop:yukawa-selection (identical self-adjoint spectra; K_F
  Yukawa-active, 32-dim first-order space containing species-aligned
  D_F) => K_F is SELECTED by demanding nonzero Yukawas, not
  independently chosen. §6 opener rewritten; new subsection
  `sec:dressings`. Referee's "connect or reduce prominence" resolved by
  a provable connection.

## WP-B — D4 upgrade: DONE
Script `404_d4_compactness_eliminative.py` (14/14): skew-adjoint
bivectors of Cl(6,4) = exactly factorwise so(6)+so(4) (Cartan fixed
algebra); mixed 24 self-adjoint, spectrum +-1/2, nonunitary flows; all
named alternatives (full bivector envelope, total even Clifford, graded
tensor Cl(0,10)) close to one 512-dim M16(C), centre 2, on the same
carrier. Paper: new §3 subsection `sec:d4-justification`
(lem:compactness, prop:eliminative, self-contained proofs via the
even-part isomorphism + periodicity table). D4 prose was subsequently
strengthened by WP-U1: carrier nondegeneracy now replaces the minimality
clause, so no support-minimization rule remains.

## WP-C — bounded edits: DONE
- Title -> "A conditional reconstruction of the Standard Model finite
  algebra from a (6,4) Cartan split"; abstract rewritten (conditional
  framing + new results); thm:main restated as the Conditional
  reconstruction theorem with D4-D6 explicit and four numbered clauses.
- Holonomy sweep complete: "compact spin ideals" / "maximal compact spin
  algebra" throughout + terminological-caution paragraph in §1;
  lem:slaved renamed "Slaved-action obstruction". Zero remaining
  occurrences outside the caution paragraph.
- F6 fix: thm:relative-duality closes with "unimodular completion of the
  primitive saturation cap_N/2", plus the explicit det x4 caveat;
  def:relative-duality gains the basis-free saturation formulation;
  remark gains the not-an-index-pairing caveat.
- prop:hypercharge retitled "Hypercharge weight embedding".
- Limitations list updated (intertwiner item replaced by the proven
  obstruction; classification limitation now scoped to K_F only).

## WP-D — related work: DONE
New §1 subsection "Relation to prior work and precise novelty": CC 2007
(Why the SM / PRL), CCvS 2013, Krajewski, Paschke-Sitarz, Barrett 2007,
Jureit-Stephan, Cacic, DLM 2014, Boyle-Farnsworth, and Austermann PLB
2026 (S. Austermann, doi:10.1016/j.physletb.2026.140447) cited with the
programme relationship disclosed ("announced at summary level within the
same metric-bundle programme; defers proofs; the present paper is the
standalone proof-complete treatment"). Six-item novelty list + explicit
not-new list. 11 bib entries added (verified against the extraction
paper's checked bibliography).

## WP-E — author decisions: RESOLVED per user 2026-08-02
Byline = L. McCurrach alone; \and Claude and the \thanks footnote
removed; pdfauthor updated; concise disclosure paragraph added before
the bibliography: "Use of large language models. Large language models
(Anthropic's Claude) were used substantially in the research, drafting,
and verification of this paper. All definitions, theorems, and proofs
were reviewed by the author, who takes sole responsibility for the
content."

## WP-U1--U4 — conditionality-ceiling upgrade: DONE

- **WP-U1 (carrier nondegeneracy):** replaced factorwise/support minimality
  by the intrinsic requirement that the compact carrier have no scalar-only
  summand.  The order-zero classification now proves that this is equivalent
  to the two split assignments PAA/APP, to envelope dimension 40, and to the
  Pati--Salam algebra.  Script `406_scalar_summand_nondegeneracy.py` passes
  5/5 checks.
- **WP-U2 (all projective lines):** replaced the chosen-orbit comparison by
  a maximization over every nonzero Majorana line.  The equalizer has real
  dimension 24 exactly on the rank-one/Segre locus and dimension 13 on the
  rank-two stratum, independently of the Schmidt ratio.  Script
  `405_all_line_first_order_equalizer.py` passes 9/9 checks.
- **WP-U3 (reality selection):** ported the KO-sign table and mod-16
  selection into Paper I.  With the four-dimensional gravitational input,
  finite KO-dimension six selects the DeWitt branch `(n_-,n_+)=(6,4)` and
  excludes the rival `(10,0)` branch.  Script
  `407_reality_selection_port.py` passes 8/8 checks.
- **WP-U4 (Cartan gauge):** proved that the positive/negative splitting
  space is the graph ball of strict contractions, hence contractible; the
  reference Cartan splitting is therefore a gauge representative rather
  than an additional discrete choice.  Script
  `408_cartan_splitting_contractible.py` passes 5/5 checks.

The paper title, abstract, dependency ledger, and main reconstruction
theorem were updated accordingly.  The only remaining activation hypothesis
is the nonzero Majorana coefficient.

## Residual items
- The referee-response letter itself (drafting optional; §1 undersell
  points + this record are the source material).
- Papers II and III byline: DONE same day (Claude removed, disclosure paragraph added, both rebuilt).
- Zenodo/arXiv upload = user task, as before.
