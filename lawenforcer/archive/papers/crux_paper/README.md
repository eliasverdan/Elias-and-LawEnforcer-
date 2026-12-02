# Crux paper (working draft)

*What the space of metrics selects in the Standard Model, and what it leaves to be declared* (working title),
L. McCurrach. One paper with the programme's central results: what the space of Lorentzian metrics selects (the
kinematic type of one generation, and the results that strengthen it), and why no dynamics tested supplies the rest.
It rebuilds the restatement (`restatement_paper/restatement.tex`), with the gauge-metric paper
(`gauge_metric_paper/gauge_metric.tex`) as its one companion. Not registered in `PAPERS.md`. *14 Nov (record update): registered as row CX in PAPERS.md (REFERENCE, frozen at d1bffc9 as the base of BIG).*

**Status (5 November 2026).**
- Every section is written, and there are no Plan blocks left.
- 80 pp after the referees' cuts (from 84). The build is clean: no errors, warnings, undefined references or bad
  boxes. The abstract is 1,889 characters.
- 165 references. Each is cited in the text and was checked against INSPIRE or Crossref.
  - The author's own notes, tests and scripts are one entry, `Record`. GM has its own entry.
- Three independent referee reads covered §§1-7, §§8-12 and §§13-16 with the appendices (`working/referee_part{1,2,3}.txt`).
  - They raised 8 must-fix, 26 should-fix and 66 minor items. All were applied except one, which was applied by hand.
  - Their suggested cuts were applied on 5 Nov at the author's request, as exact replacements tested on copies
    (`working/cuts_part{1,2,3}.txt`). That saved about 4 pages. The rest was kept to preserve results, numbers and
    caveats, and the introduction's plain-language explanation was left intact.
- Two draft notes remain for the author: the archive's DOI, and approval of the statement on language models.

**6 November 2026: edits after the gauge-loop and Spin(7,7) tests.**
- Applied at the author's request: the proposals of
  `spectral_route_2026-09/notes/gauge_loop_so77_2026-11-05/PAPER_EDITS_PROPOSED.md` (Remark `sign:neutral`, the
  summary sentences, the H8 door, the tests rows) and a new Remark `led:rem:kinds` ("Inputs, premises and data"). Diff:
  `working/apply_gauge_loop_so77_edits_2026-11-06.diff`.
- An independent referee read of those edits (`working/referee_gauge_loop_so77_edits_2026-11-06.txt`) raised 3
  must-fix and 12 should-fix items, plus minors. All must-fix and should-fix items were applied, with most minors. Diff:
  `working/apply_referee_fixes_2026-11-06.diff`. One new reference, Gildener–Weinberg 1976, was checked against INSPIRE.
- Now 83 pp and 166 references. The abstract is 1,915 characters, under arXiv's 1,920. The build is clean, with no
  warnings, undefined references or bad boxes. The log has 8 "Infinite glue shrinkage found in box being split" lines
  on the long-table pages. TeX ignores these; there were already 6 at a99c0d2, and the added rows account for the rest.

**8 November 2026: edits after the gauge-loop tests of 6–8 Nov (GL-W to GL-EB).**
- Applied at the author's request ("yes, let's do your recommendations"). They bring the paper's gauge-loop text up to
  date with `spectral_route_2026-09/notes/gl_mechanisms_2026-11-06/NOTE.md` §§6–7:
  - Remark `sign:neutral` gets two paragraphs: the window with the (15,2,2), and the light doublet with the one-loop
    dilaton coupling;
  - the introduction, the sign summary, the opening of the rigidity section, the ledger remark and Table
    `led:tab:inputs` say "a vacuum at m_R only at the edge of perturbative control" in place of "no vacuum at m_R that
    survives the one-loop uncertainty";
  - three tests-table rows and a source row are added.
- An independent referee read (`working/referee_gl_edits_2026-11-08.txt`) raised 4 must-fix, 9 should-fix and 14 minor
  items. All 32 OLD→NEW pairs were applied with `tools/referee_fixes.py` (selection
  `working/selection_gl_edits_2026-11-08.txt`). The result is byte-identical to the referee's tested build.
  - The must-fix items were sentences that still carried the old claim or now contradicted it: the summary's next
    sentence, Table `led:tab:inputs` row (i) and `sup:sub:conditions`. GL-EB's "lower edge of the experimental range"
    now reads "about 123 GeV, the lower edge of the tests' window of 122.2–128.2 GeV".
- Diff against 2bb534d: `working/apply_gl_edits_and_referee_fixes_2026-11-08.diff`. The first-pass diff is
  `working/apply_gl_edits_2026-11-08.diff`.
- Now 84 pp. The build is clean: no warnings, undefined references or bad boxes, and 7 long-table glue messages. The
  abstract is unchanged at 1,915 characters. The draft date is 8 November. Not committed.
- Not applied, because they belong to another session's files: the referee's item 27, the headers of
  `glhe/GLHE_REPORT.txt` and `glsq/GLSQ_REPORT.txt`, which still say "Not refereed"; and the proposed edits to the
  vacuum-selection note (`gl_mechanisms_2026-11-06/VACUUM_NOTE_EDITS_PROPOSED.md`).

**9 November 2026: door H10 graded.**
- Applied at the author's request ("Yes, propagate it"), after the record's door table was updated
  (`spectral_route_2026-09/notes/dynamics_blueprint_2026-10/NOTE.md`, the H10 row and the counts after it).
- The source is `spectral_route_2026-09/notes/h10_scoping_2026-11-09/NOTE.md`, refereed with independent code: no
  must-fix items, two should-fix and eight minor, all applied. Its blindness lemma: under a Kac–Moody symmetry acting on
  the family through more than so(6,4) and multiples of the identity, every continuous invariant function of the
  vacuum takes the same value at D5 and E (with a four- or six-form at level one, D5 and E are conjugate).
- Door H10 moves from UNTESTED to CLOSED (theorem), for the vacuum's discrete datum on the linear field. The first pass
  changed five passages: the counts in `led:sub:doors`, the open-doors sentence in `sup:sub:open`, the H10 row of the
  door table, and the appendix counts with two of its alternatives (naturalness: nineteen closed, eight by a theorem;
  without the H7b credit: one UNTESTED). First-pass diff: `working/apply_h10_grade_2026-11-09.diff`.
- The counts are now twenty closed (nine by a theorem), nine model building, four open only generically, none
  untested.
- An independent referee read of the edit (`working/referee_h10_edit_2026-11-09.txt`) raised 2 must-fix, 5 should-fix
  and 6 minor items. It found the main counts, the theorem list and the lemma right.
  - The must-fix items were count statements the first pass missed: the naturalness count in `led:sub:doors` (18
    closed, now 19) and both counts of the appendix's third alternative, the split of H7 (now nineteen closed, eight by
    a theorem; and eight by a theorem, six by data).
  - The others: the table's date (9 November); the new sentence's quantifiers (continuous functions; multiples of the
    identity, not a phase) and its scope (the linear field); the row's scope (to select D5 the symmetry must be broken,
    and the direction of the breaking is then the datum; as a dynamics the door is door 0), its two-form case and its
    "odd levels"; a source-table entry for the H10 note; H10 in the two lists of closures that rest on a lemma refereed
    once; the draft-status box.
  - All 14 OLD→NEW pairs were applied with `tools/referee_fixes.py` (selection
    `working/selection_h10_edit_2026-11-09.txt`). The result was byte-identical to the referee's tested build. One
    further edit, not the referee's: the row's two-form clause now ends "so every continuous invariant is constant".
  - The referee's item 13, the 9 Nov counts missing from the record's summary (BP §0 item 3), was applied there.
- Diff against 9567745: `working/apply_h10_grade_and_referee_fixes_2026-11-09.diff`. The referee fixes alone:
  `working/apply_referee_fixes_h10_2026-11-09.diff`.
- The draft date is 9 November. Still 84 pp. The build is clean: no errors, warnings, undefined references or bad
  boxes, and 6 long-table glue messages (7 on 8 Nov). The abstract is unchanged. Not committed.

**12 November 2026: the spin-content remark, the record of 9–12 Nov, and the open problem.**
- Applied at the author's request ("lets do 1, 2, 3 and make sure the papers include 4"). The pre-edit paper is
  `working/before_2026-11-12/`. Diff against 4d9e5e2: `working/apply_edits_2026-11-12.diff`.
- **Remark `gauge:rem:spin`** (new, in "What a Lorentzian metric can build"): the quanta of a theory of the metric
  alone. Source: `spectral_route_2026-09/notes/dof_lemma_2026-11-12/NOTE.md` with its script. A referee read
  (`working/referee_spin_remark_2026-11-12.txt`, independent scripts in `working/referee_spin_2026-11-12/`) confirmed
  the lemma for k² ≠ 0 and raised 3 must-fix items. The first draft's "no vector particles, whatever the action" was
  false at k² = 0: conformal gravity has a pair of helicities ±1. The remark now says so, and the clause added to
  "What stays open" on a trace over the total space is conditional. Pairs P1–P5 and P7 applied
  (`working/selection_spin_remark_2026-11-12.txt`). Four new references, checked against INSPIRE
  (`tools/refs_spin.tsv`, `tools/refs_riegert.tsv`).
- **The record of 9–12 November.** Drafted as 40 OLD→NEW pairs with sources (`working/currency_edits_2026-11-12.txt`):
  the parity defect of the Higgs benchmark and Tests GL-JN to GL-JN4; large N_F, Tests IRU and QFP and the positivity
  look in place of "untested"; fermion-number neutrality; the neutrino side of the window (GL-NR, GL-NT); Test B1T;
  four tests rows and their sources; the parity-gauging scoping; the dates.
  - **Not applied: the drafter's item 3 (pairs 3a–3p), which makes the composite cone admissible throughout the
    paper.** The record has it so since the author's 9 Nov decision on SPEC's K2. The paper keeps question (a) open
    until the author says otherwise; only a minimal pair was applied (`working/cone_minimal_edit_2026-11-12.txt`), which
    removes "the record answers the question both ways" and reports the refereed scoping.
- **The open problem.** One paragraph added to `sup:sub:conditions`, sharpening alternative (a) from the brief's 9 Nov
  round (`working/open_problem_edit_2026-11-12.txt`); marked as an inference.
- A referee read of all of these on a test build (`working/referee_currency_edits_2026-11-12.txt`) found every number
  in agreement with the primary sources and raised 3 must-fix, 11 should-fix and 10 minor items in 26 pairs. 25 were
  applied with `tools/apply_pairs_by_index.py`; for the 26th (m4) the wording "the fit to the third family's masses"
  was used instead of the referee's. The must-fix items: a sentence that said the first point was not recomputed with
  the partners, when it was; "the gauge loops fail on the right-handed scale", stronger than the sources; and the
  source row that still said "answered both ways". The drafter's item 11 (Remark `led:rem:kinds`) was taken out.
- Now 88 pp (85 before the record edits) and 170 references. The build is clean: no warnings, undefined references
  or bad boxes, and 8 long-table glue messages. The abstract is unchanged. The draft date is 12 November. Not
  committed. `working/test_currency_2026-11-12/` holds the test copies (before, after the drafts, final).
- Items 2 and 4 of the request needed no other edit. The open problem is Section "What a dynamics would have to
  supply". The predictions are in "What is predicted", Table `decl:tab:consequences` and the conclusion, at the grades
  the referees set: the right-handed scale is a fit, generic and not directly testable; an R-odd state falsifies a
  declared input, not the geometry; the stable proton of reading N is shared with the spectral Pati–Salam model; the
  spectral top-quark masses are excluded.

**12 November 2026, later: title, statement and archive.**
- At the author's request ("choose appropriate titles, and apply the LLM statements. build the evidence
  archives+papers into 1 .zip archive"). Applied with `tools/finalise_2026-11-12.py`.
- **Title:** *What the space of Lorentzian metrics selects in the Standard Model, and what it leaves to be declared*.
  "Lorentzian" is added to the working title: the signature (6,4), and with it Pati–Salam rather than SO(10), rests
  on the base being Lorentzian. The gauge-metric paper keeps its title; its entry for this paper now carries this
  title ("companion paper, November 2026").
- **Statement on language models:** final as it stood, with its draft note removed. The status box, the "working
  draft" date and the draft note on the archive's DOI are removed too; the date is 12 November 2026. No coloured
  draft text is left.
- 88 pp, clean build. The gauge-metric paper: 31 pp, clean build; only its companion entry changed
  (`gauge_metric_paper/submission_draft_2026-10-21/` keeps the 21 Oct text).
- **Archive:** `release_2026-11-12/build_archive.py` builds one zip with both papers, the tracked files of
  `spectral_route_2026-09/`, `crux_paper/`, `gauge_metric_paper/`, `restatement_paper/` and
  `spectral_algebra_paper/`, the untracked work of 12 Nov, a README, a licence (CC BY 4.0, the author's decision of
  24 Oct), `requirements.txt`, `MANIFEST.sha256`, `BUILD_INFO.txt` and `PATH_CHECK.txt`. All 181 paths that this
  paper's appendices name resolve in it. It replaces the curated set of `ARCHIVE_PLAN.txt`, which covered files to
  24 Oct only, by the whole tracked record. The scripts were not re-run for the build.

**Open before posting.** *14 Nov (record update): on 13 Nov the crux was retired as a separate paper and is not to be posted (PAPER_PLAN.md, "Retired"; its title passes to SHORT); it stays frozen at d1bffc9 as the base of BIG (big_paper/), so the items below that are still open (the DOI, the evidence archive, GM first) now apply to BIG and SHORT; the title and the language-model statement were settled on 13 Nov (PAPER_PLAN.md), and the cone on 12 Nov.*
- The archive has no DOI: the entry `Record` still reads "doi:10.5281/zenodo.[to be assigned]". The zip was built
  from an uncommitted working tree; commit, then rebuild, before depositing.
- The cone (question (a)): **decided by the author on 12 Nov, "Keep it open".** The paper keeps the question open,
  with the minimal pair only. The drafter's pairs 3a–3p (`working/currency_edits_2026-11-12.txt`, item 3) are not
  applied.
- The evidence archive. `ARCHIVE_PLAN.txt` of 24 Oct covers only files up to then. This paper's later evidence needs
  adding, and a second requirements set for the runs on Python 3.11.9/NumPy 2.3.x.
- GM must be posted first, since this paper cites it for proofs. Then replace the GaugeMetric entry with its arXiv number.
- Author decisions: the title; the referees' cuts; the language-model statement; question (a), on the rank-one cone,
  which is stated as open.

**How it was built.**
- Sections were drafted by agents into `working/draft_*.tex`, reviewed against the sources, and merged with
  `tools/merge_section.py`.
- `tools/inspire_bib.py` and `tools/crosscheck.py` check references against INSPIRE or Crossref. The checked entries
  are in `tools/refs_verified.tex`.
- `tools/assemble_bib.py` rebuilds the bibliography from the citations, in order of first citation.
- `tools/referee_fixes.py` checks and applies the referees' OLD -> NEW fixes.
- `working/` holds the section drafts, the referee and cut reports, and the selections applied
  (`working/apply_*.txt`). The `working/test_*` folders, which are build copies used to test each set of
  replacements before applying it, are not committed. `tools/cache/` holds the INSPIRE and Crossref responses the
  checks used.

**Build.** `pdflatex crux.tex` (MiKTeX), three passes.
