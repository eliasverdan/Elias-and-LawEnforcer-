# Restatement: submission draft for review (22 Oct 2026)

*The request was "ok, lets work on the main papers now", then "continue", after four decision questions were put
aside: the public evidence, Reading A's role, the overlap with the gauge-metric paper, and the companions. The
restatement (RS) goes first because it is closest to submission. The draft holds three batches:*

- *batch 1: every readiness item that needs no author decision;*
- *batch 2: one recommended default, the overlap, kept separate so that it can be reversed;*
- *batch 3: the fixes from an independent referee read (§7).*

- **The committed paper is untouched.** `restatement_paper/restatement.tex` was not changed. This folder was
  committed on 24 Oct (95becf1).
- **Where the items come from:** `spectral_route_2026-09/notes/paper_readiness_2026-10-21/` (READINESS.md §2 RS;
  `working/restatement_readiness.txt` §§2–5). RS also takes the changes of the gauge-metric (GM) submission version,
  b636e76.
- **Line numbers** below are those of the draft `restatement.tex` (2,706 lines; the committed file has 2,760).

## 1. Files

| file | content |
|---|---|
| `restatement.tex` | the edited copy (batches 1–3) |
| `restatement.pdf` | built from it: 41 pages; no error, undefined reference or overfull box (the two old cosmetic underfull boxes remain) |
| `working/ABSTRACT_arxiv.txt` | the arXiv abstract, 1,851 characters (limit 1,920) |
| `working/apply_batch1.py` | batch 1: 29 tagged edits that need no decision |
| `working/apply_batch2_overlap.py` | batch 2: the overlap default, 5 edits |
| `working/apply_batch3_referee.py` | batch 3: the referee's fixes. Part A works with or without batch 2; part B goes with batch 2 |
| `working/restatement_after_batch1.tex`, `working/restatement_after_batch2.tex` | the draft after batches 1 and 2 |
| `working/REFEREE_2026-10-22.txt` | the independent referee report (§7) |
| `working/restatement.tex.diff`, `working/restatement.tex.wdiff` | line and word diffs against the committed paper (+141 / −195 lines) |
| `working/anchors_rs.py` | the line numbers in this file |

**To reverse the overlap default:** take `working/restatement_after_batch1.tex`, run
`apply_batch3_referee.py … --part-a-only`, and rebuild. This was tested: it builds cleanly at 42 pages.

## 2. Decisions

- **Public evidence: not applied.** M1 waits for this decision. Recommended: a curated Zenodo archive with a DOI.
- **Reading A's role: not applied.** RS's 50 citations of [ReadingA] are unchanged; the referee found all 30 distinct
  pin-cites intact. Recommended: split Reading A in two; RS's citations are then re-pointed with it.
- **Overlap: applied as the recommended default** (batch 2, completed by batch 3 part B).
  - Section 2 now says which results come from GM (l.298–300), and Theorem 2.6 cites GM in its header (l.401).
  - The proofs of Lemma 2.5 (`lem:quadric`), Theorem 2.6 (`thm:gauge`) and Proposition 2.12 (`prop:volume`) become
    citations of GM Lem 3.1, Thm 3.2 and Prop 7.1, each with an outline.
  - The two short proofs, of Proposition 2.7 and Corollary 2.8, keep their arguments and gain an attribution.
  - RS's own content stays: the identity that `rem:sign` uses, and part (ii) of `prop:volume` with the stabiliser
    so(6,3).
  - **The referee recommends this default only if GM is posted first, with its arXiv number in the bibitem.**
    Otherwise the proof of the theorem the paper rests on would sit in a companion cited "in preparation", and batch
    1 alone should be kept. With GM first, which is what was decided for GM (D3), the condition is met.
- **Companions.** [Finite] and [GaugeMetric] are cited as "in preparation", which fits both posting them first and
  posting them later. [ReadingA] is unchanged.
- **Taken without a decision, because the record settles them:**
  - The vacuum option needs no change in RS. RS already declares (a), Assumption `ass:vacuum`, and lists (b) as open
    problem (b).
  - O1 and the heterotic remark are left out (readiness C1 and C8).
  - The statement on the use of language models is the one accepted for GM, without the serial commas. The referee
    notes that the author has to confirm it for this paper too (its "reviewed by the author" now covers these edits).
- **Also for the author:** the S1 premise adds the global form to the declared inputs (vii). That changes the list of
  inputs, so the referee asks for the author's explicit approval.
- **The arXiv category** is metadata only: hep-th primary, cross-listed to math-ph and hep-ph (readiness 4.6).
  Endorsement is still to arrange.

## 3. What changed, by readiness item (batch 1)

### MUST

- **M3, `rem:sign`.** The referee's pass is §7; its verdict is that the remark is fit for submission after batch 3.
  - TDiff/WTDiff (l.589–600):
    - the cross term vanishes on the volume-preserving planes, so "among the DeWitt forms" λ = −1/n;
    - prior art: Álvarez et al., JHEP 08 (2015) 078, eqs. (2.28) and (3.8), the graviton block of the gauge-fixed
      WTDiff operator; also GM Rem 5.2;
    - the V₀ clause: "In neither restricted formulation does the condition give the conformal direction a sign: …".
  - The LMS evidence (l.619–625) is now stated as LMS computed it: "a numerical finding of [LMS] for pure gravity
    with Λ ≤ 0 in the canonical ensemble (Euclidean Schwarzschild–AdS black holes in cavities, Λ = 0 included, and
    static, spherically symmetric perturbations, in four dimensions with checks in three and five), which they offer
    as a hypothesis for general saddles".
  - For Λ > 0, "the rule gives the physical volume mode a negative eigenvalue" (GM Rem 6.5).
  - Row A31 (l.2620) points the first bullet to GM Rem 5.2, checked in section 22 of GM's ancillary script. The other
    checks are in that script's sections 15, 20 and 22.
- **M4, Test BAU-D.**
  - It was run on 8 Oct, and three places said it was not.
  - The body (l.2546–2555) now says that the joint test was closed without a run (three free declared inputs could
    each decide its outcome).
  - It adds that the scan of the lightest neutrino mass was run: "In one of the two declared thermal histories the
    lower bound it certifies depends on δ: 3–4.25 meV for δ between 124° and 244°, and at most 1 meV over the rest of
    the 3σ range, up to 364° (normal ordering). In the other history nothing was certified, so the dependence is not
    robust." (START_HERE l.143–158; the RESULTS verdict.)
  - Row A25 (l.2604) and the Completions bibitem (l.2638) agree with it.
- **M5, the statement on the use of language models** (l.2429–2432).
- **M6, the abstract** (l.74–91). It is 1,851 characters (it was about 2,056) and also carries S4 and C6:
  - "internal type";
  - "for one family in flat space, with constant Majorana fields and the bidoublet off";
  - "one technically natural condition … all along one common direction".
- **M1 (public evidence) and M2 (citable companions): not done.** They need the decisions in §2.

### SHOULD

- **S1, the boson half of the global form, now a premise:**
  - Main Theorem D (l.201–204): "Taken, as a premise, as the group of the whole theory, …";
  - Section 6.2 (l.1493–1495): "once that form is taken, as a premise, for every field; local physics cannot decide
    the premise, since for the same fields the product and quotient theories differ only globally";
  - input (vii) of the Conclusion (l.2388–2389).
- **S2, Li's sign** (corrected by the referee's MUST-1 in batch 3):
  - Main Theorem E (l.216–221) and Section 7.3 (l.1791–1798) now say that on the composite cone, rank one is the
    product shape, so Li's sign there selects the product.
  - On the linear field the sign selects rank one but not the product, which is the separate condition of
    Theorem F / Corollary 8.6.
- **S3, the W_B row** (l.2200) now includes the follow-up Test S-nu-T, and the Completions bibitem runs to 15 Oct.
- **S5, record jargon replaced:**
  - the lock scan, now "again found none" (l.1742);
  - "FAIL" (l.1895);
  - "OVERLAP" (l.2200);
  - "reading N/G" (l.2448, l.2469, l.2546);
  - the test codes in the Completions bibitem;
  - "kill test" in the KE10Test bibitem.
- **S6, the novelty sentence** (l.1994): "None of this identification is new; we record two refinements."
- **S7, GM check counts:** A28 (l.2607) "sections 1–14 (87 of its 136 checks)"; A31 as above.
- **S8, the date line** (l.69) is now `\date{}`.
- **Not in the paper:** S9 (which companions go with RS: a decision), S10 (category and endorser) and S11 (record
  staleness, the housekeeping commit).

### COULD

- **Applied:**
  - C5: the hypercharge remark (l.860–861) is scoped to the observer's ultralocal Euclideanisation, and the closing
    sentence (l.2424–2425) gives "rather than so(7)⊕so(3), so(9) or so(10)";
  - C6: "one family" in the abstract.
- **Not applied:** C1 (O1, left out), C2 (LN, H3, H9), C3 (defect handle and falsifier), C4 (Tests KS, P′ and Q-Λ)
  and C7 (cosmetic). C8 (heterotic) is deferred.

### Consistency with the gauge-metric submission version

- **`rem:lambda`'s counting bullet** (l.553–556) matches GM Section 8 and GM's conclusion; the referee checked it.
- **Bibitems:**
  - GaugeMetric (l.2658): author, the submission title, "in preparation";
  - AustermannNotice: "v6" dropped, since the record now reads v7;
  - AustermannNoGo: "(scripts and results)" added;
  - Álvarez et al. added (l.2660);
  - Finite (l.2627): "in preparation".
- **All 14 GM pin-cites** resolve to the intended items, in number and in statement (the referee checked them against
  a fresh GM build).

## 4. Checks

- **Build.** Three pdflatex passes give 41 pages, with no error, undefined reference or citation, overfull box or
  LaTeX warning. The two underfull boxes are the old ones.
- **Numbering.** All 80 labels keep their printed numbers, compared with the committed build. The language-model
  statement is `\section*`.
- **The reversal path** (batch 1 plus batch 3 part A) builds cleanly at 42 pages.

## 5. What still blocks submission

- **M1:** a public, frozen archive of the cited records and scripts, cited in Appendix B and in the 12 research-record
  bibitems.
- **M2:** citable [Finite] and [GaugeMetric], and the DOI of the 21 Aug deposit. With batch 2, GM must be posted
  before RS.
- **Reading A:** RS's 50 citations follow Reading A's role.
- **Your approvals:**
  - the language-model statement;
  - the S1 premise, which is now among the declared inputs;
  - the overlap default.
- **A QA script and manifest for this revision** (referee item 9), run once the dispositions are final, before a
  commit.

## 6. Not applied, to decide later

- Readiness COULD C2, C3, C4 and C7, and A1's "the bidoublet outside of [RSFull]".
- Referee COULD-9: the equation numbers of Álvarez et al. were verified in arXiv v4, not in the JHEP version.
- The arXiv metadata file, to write once the title, category and companions are fixed.

## 7. The independent referee read and what was done with it

Report: `working/REFEREE_2026-10-22.txt`. The referee checked the draft after batches 1–2:

- it rebuilt the draft, the committed paper and GM;
- it ran 60 of 60 independent exact SymPy checks;
- it read Álvarez et al. and LMS, and checked both Zenodo records;
- it verified every GM pin-cite and every record number;
- it measured the verbatim overlap of Section 2 with GM, which falls from 30% to 21%.

**Verdict:** close but not yet, with 1 MUST, 2 SHOULD and 9 COULD. On M3: `rem:sign` is fit for submission after
SHOULD-1.

| finding | what | done | where |
|---|---|---|---|
| MUST-1 | S2 had put Li's sign on the wrong arena: on the cone, rank one *is* the product shape | fixed, with the referee's texts | l.216–221, l.1791–1798 |
| SHOULD-1 | the LMS evidence was scoped too broadly | fixed | l.619–625 |
| SHOULD-2 | BAU-D lacked its qualifiers (one history, not robust, the 3σ range) | fixed | l.2546–2555 |
| COULD-1 | A31: point to GM Rem 5.2 and section 22; "sections 15, 20 and 22" | fixed | l.2620 |
| COULD-2 | "(n ≥ 3)" for the complex form | fixed | l.605 |
| COULD-3 | rem:sign wording (the conformal direction; "forces on the fibre"; "at the level of the symbol") | fixed | l.596–600, l.614 |
| COULD-4 | S1 wording, and the premise's reason | fixed | l.201–204, l.1493–1495 |
| COULD-5 | so(10), not SO(10), in the closing list | fixed | l.2425 |
| COULD-6 | "again found none"; "the exact absence of ΔB = 1 processes" | fixed | l.1742, l.2546 |
| COULD-7 | gaps in the batch-2 outlines | fixed (part B) | l.394–398, l.439–450, l.673–687 |
| COULD-8 | the abstract's last condition ("technically natural", "one common direction") | fixed | l.74–91 |
| COULD-9 | the equation numbers in Álvarez et al.'s JHEP version | not applied | — |
| batch-2 condition (2) | Section 2 says what comes from GM, and thm:gauge's header cites it | applied (part B) | l.298–300, l.401 |

**After batch 3:**

- the build is clean at 41 pages;
- all 80 labels keep their numbers;
- the abstract is 1,851 characters;
- the reversal path builds at 42 pages.

The batch-3 text was not re-read by the referee. One more independent read of the final text is worth doing before
submission, as it was for GM.

## 8. 1 Nov 2026: the carrier (Test MC)

Test MC (`spectral_route_2026-09/notes/module_choice_2026-11-01/`, pre-registered and refereed) found that the
Chamseddine–Connes bimodule is the only carrier admitting a quark Yukawa coupling. Its REPORT sec. 8 edits are applied
here and in `../restatement.tex`:

- the proof of `thm:reconstruction`: Test MC extends Reading A's comparison to both J-odd support splits;
- new Remark `rem:carrier` (4.3) after it: the four carriers on S, the classification (citing the Cartan paper's new
  Prop 7.9), and the three premises (a vacuum first order for A_SM with fluctuation vevs, the same split in every
  family, a grading commuting with A_PS);
- the Conclusion: the bimodule is the only carrier admitting a quark Yukawa coupling, no longer "an additional module
  choice"; after the Krein-form sentence, the Yukawa matrices of input (vi) already imply the module;
- check A32 and the bibliography entry `TestMC`.

The build is clean at 42 pages. The later results of Section 4 move up by one; no external citation uses them. The
drafted texts were refereed with the test; the applied wording was not re-read by a referee.

## 9. 1 Nov 2026 (later): carrier nondegeneracy (Test CN)

Test CN (`spectral_route_2026-09/notes/carrier_nondegeneracy_2026-11-01/`, pre-registered with one dated amendment,
refereed) found that, within the almost-commutative framework, carrier nondegeneracy is not an independent premise.
The other order-zero assignments gauge su(8), and the one that admits quark masses leaves two colour SU(3)'s unbroken.
Its REPORT sec. 8 edits are applied here and in `../restatement.tex`:

- a third paragraph in Remark `rem:carrier` (4.3), including the support-split sentence (unimodularity keeps fermion
  number on the gamma_F-halves, where it is anomalous);
- the qualifier "on the colour-chirality split used here" in the appendix item on the fermion-number U(1);
- check A33 and the bibliography entry `TestCN`.

The build is clean at 43 pages (was 42). The drafted wording was refereed with the test; the applied text was not
re-read by a referee.

## 10. 14 Nov 2026: two corrections from the requirements audit

The requirements audit (`spectral_route_2026-09/notes/requirements_audit_2026-11-13/NOTE.md` §7, refereed twice)
found two lines of this paper wrong or unsupported; the author asked for the fixes. Applied here and in
`../restatement.tex` (details in `../README.md`, "Edit of 14 November 2026"):

- Section `sec:doublet`: the sentence "The splitting of the doublets remains an input in every case" had no
  three-family computation behind it. The computation (Test II-3F) is now summarised after it.
- "What is declared", item (v): "two tunings of f₂Λ², for m_R/Λ and v/Λ" is replaced by the two scalar masses that set
  m_R and v, tuned against the natural mass g·M̄_Pl ≈ 1.3 × 10¹⁸ GeV. Item (iv) names the colour-octet doublets.
- The bibliography entry `ReqAudit`.

The build is clean at 44 pages (was 43). Not re-read by a referee.

Later the same day, from Test BNL (`spectral_route_2026-09/notes/box_null_loops_2026-11-14/NOTE.md` §7, refereed),
one sentence was added after the II-3F summary in `sec:doublet`: at one loop the top doublet is still never the
lightest. The bibliography gained the entry `BNL`. Still 44 pages, clean.

16 Nov: the (ii) one-loop sentence narrowed to the refereed scope of the sandwich lemma (S7 referee T2, spec_paper_plan_2026-11-16/DISPOSITIONS.txt): the top doublet is the lightest only in narrow tuned windows of the (iv) mass; never strictly lightest on the affine part. Rebuilt clean; not re-refereed.
