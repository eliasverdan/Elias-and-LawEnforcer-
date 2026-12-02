# SHORT: the economical version (draft, 13 Nov 2026)

`short.tex` is SHORT of `../PAPER_PLAN.md`: the shortest faithful account of the construction, the paper most people
will read. It is a distillation of BIG (`../big_paper/big.tex`, 113 pp as built on 13 Nov), which it cites for every
proof as `\cite{Big}`, with `\cite{GaugeMetric}` for the gauge-metric paper and one `\cite{Record}` for the research
record. Refereed once (13 Nov, `REFEREE_SHORT_2026-11-13.txt`: 3 MUST, 8 SHOULD, 9 MINOR), report applied
(`DISPOSITIONS_SHORT_2026-11-13.txt`). Not registered in `PAPERS.md`.

(The older `../short_paper/` folder is an unrelated, superseded draft and was not touched.)

## State

- `short.pdf`: 16 pp (body about 12.5 pp, references 3.5 pp). pdflatex x3: no errors, no undefined references or
  citations, no overfull or underfull boxes.
- Abstract: 1,537 characters of LaTeX source with whitespace collapsed (limit 1,920).
- Every `\cite[...]{Big}` locator re-checked against `../big_paper/big.aux` (13 Nov build) after the referee pass.
- Sections: 1 Introduction (question; what the geometry selects; where the selection stops; what this paper uses and
  does not claim; prior work; how the results were obtained), 2 The space of metrics and one gauge principle,
  3 The internal type (3.1 How special this is), 4 The vacuum and the finite geometry, 5 The global form of the gauge
  group, 6 What is selected, and what is declared (one table), 7 Why no dynamics we tested supplies the vacuum,
  8 What declaring the vacuum gives, 9 Conclusion, Use of large language models, References (50 items).
- `short_pre_referee_2026-11-13.tex`: the text before the referee pass.

## Files

- `short.tex`: the paper. Build: `pdflatex short.tex` three times (inline bibliography, no BibTeX).
- `SOURCES.txt`: every claim of SHORT mapped to the BIG label (and big.tex line) it summarises.
- `tools/assemble_bib.py`: rebuilds the bibliography in first-citation order by copying BIG's bibitems verbatim
  (keeps the `Big` placeholder), reports missing keys and the abstract length.
  Run: `python tools/assemble_bib.py short.tex ../big_paper/big.tex`.
- `REFEREE_SHORT_2026-11-13.txt`, `DISPOSITIONS_SHORT_2026-11-13.txt`: the referee report and what was done with it.

## Rules followed

Every claim is one BIG makes, with BIG's qualifiers; nothing is strengthened. Own work: `Big`, `GaugeMetric`, `Record`
only. External references: BIG's verified bibitems only, copied verbatim. No citation of GU (changed 18 Nov: Weinstein is credited for the (6,4) identification, see the end of this file); no mention of the author's
conviction; question (a), the cone, open (Section 4.3), and the top-quark masses of Section 8 marked as resting on it.
British spelling. LLM statement adapted from BIG's wording.

## Decisions answered (13 Nov)

- **One table or two** (former decision 5): one. Table 1 (BIG's Table 1) kept, its declared items numbered (i)-(vii)
  as in BIG's Table 10, and the reasons for (ii)-(v) given in one paragraph of Section 6 (referee S1).
- **Own referee read before posting** (former decision 6): done, 13 Nov; report applied.
- **"Inputs: K1, strict K2, a declared vacuum"** (former decision 4): read as "one path, no branches"; the other
  declared inputs, theta-bar and the uncounted readings stay listed (Section 6), and the conclusion now states the
  count with "beyond the framework and the parameters of the Standard Model" and the uncounted readings and tunings
  (referee M2).

## Still open

1. **SHORT's title.** Draft: "What the space of Lorentzian metrics selects in the Standard Model: the short account"
   (line break now after "selects").
2. **BIG's final title** for the `Big` bibitem. Placeholder: "What the space of Lorentzian metrics selects in the
   Standard Model, and what it leaves to be declared: the complete construction, in preparation". big.tex's current
   title has no subtitle ": the complete construction".
3. **BIG's theorem and section numbers** are cited explicitly from the 13 Nov build; re-check against BIG's final
   numbering (SOURCES.txt lists the labels behind every number).
4. **Date** (13 November 2026).

## To do before posting (placeholders left as they are, referee m8)

- `Record` bibitem: "doi:10.5281/zenodo.[to be assigned]" (shared DOI with BIG, PAPER_PLAN order 3).
- `GaugeMetric` bibitem: "companion paper, submission version, 21 October 2026"; replace with the arXiv number once
  S1 (GM) is posted.
- `Big` bibitem: subtitle ": the complete construction" is not in big.tex's current `\title`; set once BIG's final
  title is fixed (item 2 above).

**13 Nov: titles chosen and AI disclosure rewritten** (see PAPER_PLAN.md, "Titles and AI disclosure"). Builds clean.

**14 Nov: corrections from the requirements audit** (`../spectral_route_2026-09/notes/requirements_audit_2026-11-13/NOTE.md`
§3 and §7; applied at the author's instruction, with the matching BIG edits; copy before in
`short_before_audit_fixes_2026-11-14.tex`):
- Table 1, item (v): "two tuned scalar masses, for m_R and the electroweak scale" (was "two tunings of one coefficient").
- §6's reasons paragraph: (ii) gets a three-family clause citing [Big, Sec. 22.1]; (iv) names the colour-octet doublets;
  (v) now says that with Newton's constant fixing the Einstein–Hilbert coefficient the spectral action gives the scalars
  masses of order g·M̄_Pl ≈ 1.3 × 10¹⁸ GeV, that m_R and v are tunings against it, and that the coefficient fixes neither,
  citing [Big, Rem. 20.2].
- The four-kinds paragraph: (vi) data; θ̄ a condition that the data impose on the phases of declared couplings (was
  "Standard Model data"); (iii) on the linear field; (v) a pair of tuned masses. The uncounted list and the conclusion
  say "two mass tunings" / "two tuned scalar masses".
- 16 pp, no errors or warnings. SOURCES.txt updated. Not re-refereed.
- Later on 14 Nov, from Test BNL (refereed): the (ii) sentence of the inputs paragraph gains "at one loop the top doublet
  is never the lightest", citing [Big, Sec. 22.1], where BIG states the result. Still 16 pp, clean. SOURCES.txt updated.

16 Nov: the (ii) one-loop sentence narrowed to the refereed scope of the sandwich lemma (S7 referee T2, spec_paper_plan_2026-11-16/DISPOSITIONS.txt): the top doublet is the lightest only in narrow tuned windows of the (iv) mass; never strictly lightest on the affine part. Rebuilt clean; not re-refereed.

18 Nov: audit against the record of 14-18 Nov (`../big_paper/working/AUDIT_2026-11-18.txt`, Part 2; applied with the
BIG entries by `../big_paper/tools/apply_audit_2026-11-18.py`; copy before: `short_before_audit_2026-11-18.tex`). Eight
entries: "the geometry fixes what a generation is" (abstract, §6) becomes "under the stated premises the geometry
selects ..."; the Austermann wording; one sentence on the weaker premises in §3.1; one on the gauge fields in §7; the
summary sentence; "each half is one generation"; the date. 16 pp, clean. All 95 locators into BIG still exist with the
same numbers. Not re-refereed. SOURCES.txt line references are stale.

**18 Nov, later: Weinstein credited beside Austermann** (author: "Add the credit"). The identification of (6,4) with
Pati-Salam and one generation is now "observed by Weinstein and published by Austermann", with S8's wording and
reference (`WeinsteinGU`), applied by `../big_paper/tools/add_weinstein_credit_2026-11-18.py`. This replaces the earlier rule "GU is not cited" for this one credit; the
author's conviction still stays out. No line was added, so S8's line ranges did not move; S8 picks up the same credit
in one sentence it copies from BIG. Builds clean: BIG 119 pp, SHORT 16 pp, S8 42 pp.
