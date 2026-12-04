# Follow-up tasks after the 20 November round (prompt for a new agent)

You are picking up a research programme in the repository `<repo>`, branch
`missing-ingredients-2026-09-23`, last commit `97e1478` (nothing is pushed). The programme characterises a
Pati–Salam model from the bundle of Lorentzian metrics. The paper you will edit is **S8**
(`standalone_papers/S8_why_metrics/`, 67 pages). An outside reader sent two rounds of comments on S8; on 20 November
they were worked through as a series of pre-registered tests, each refereed and recorded. Your job is to finish the
follow-up: tidy the record, complete the reply to the reader inside S8, and run one small side check.

Do the tasks in the order given. Do not commit or push unless the author asks.

## Read first

1. The memory index and the note for this round:
   `<home>\.claude\projects\<project>\memory\MEMORY.md` and
   `test-nsa-nonspin-anomaly-2026-11-20.md` in the same folder (it summarises every test below).
2. The dispositions files of the round, all under `spectral_route_2026-09/notes/`. In each folder the DISPOSITIONS
   file **takes precedence** over the reports beside it:
   - `stage1_nonspin_anomaly_2026-11-20/DISPOSITIONS_NSA.txt` (anomalies on non-spin backgrounds)
   - `stage2_canonical_operator_2026-11-20/DISPOSITIONS_CFO.txt` (the fermionic operator)
   - `stage3_selection_2026-11-20/DISPOSITIONS_SEL.txt` (selection of the 16; read its two riders at the end)
   - `connection_first_2026-11-20/DISPOSITIONS_CF2.txt` and `cf_leads_2026-11-20/DISPOSITIONS_CFL.txt`
   - `composite_breaking_2026-11-20/DISPOSITIONS_CB.txt`
   - `minimal_structure_2026-11-20/DISPOSITIONS_MAS.txt` (the connection problem; read its rider at the end)
   - `fibre_holonomy_2026-11-20/DISPOSITIONS_FH.txt` (the so(6,4) holonomy on the fibre)
3. `standalone_papers/S8_why_metrics/README.md` (how S8 is built and what has and has not been refereed) and, in
   `S8.tex`, Section 8 ("What the characterisation does not do"), especially the table of what is established and
   open, Proposition `scope:prop:connection`, Proposition `scope:prop:vertical`, and Remarks `scope:rem:minimal`,
   `scope:rem:operator`, `scope:rem:selection`, `scope:rem:freedom`.

## Standing rules (these are the author's; follow them exactly)

- **S8.tex is generated.** Edit `standalone_papers/S8_why_metrics/tools/S8_src.tex` (and `tools/assemble.py` for new
  bibliography entries), then run `py -3.11 tools/assemble.py` and `pdflatex -interaction=nonstopmode S8.tex` three
  times from the S8 folder. Copy the source to `tools/S8_src_pre_<tag>_<date>.tex` before editing. Check `S8.log` for
  errors, undefined references and overfull boxes. Record every change in the S8 `README.md`.
- **What the paper may claim.** S8 is a characterisation under stated premises. It must nowhere claim that the metric
  bundle is how nature fixes the Standard Model. Premise (A2) (the fermions are sections of the half-spinor bundle)
  stays an assumption. Claim no novelty for textbook facts. The lepton-texture results of 18–19 November are not to be
  cited in any paper.
- **Check the record before proposing or re-running anything**, and present the author only with options that are
  open. Many routes carry a "DO NOT RE-OFFER" line in a dispositions file; respect it.
- **Negative results are progress.** Record them plainly. Do not soften a verdict and do not recommend stopping the
  search.
- **Referee before recording a grade.** New mathematics or new paper text gets one independent adversarial read
  (a fresh subagent given the files, not your conclusion) before you record a verdict or leave text in S8 as
  refereed. Say plainly which text has not been re-read.
- **Pre-register.** For any test, write a short protocol first (questions, your own predictions, fixed verdict
  labels), and state the expected outcome in each script's header before its first run. Score your predictions as
  written afterwards; hand predictions on this line have often been wrong.
- **Tools.** Python is `py -3.11` (numpy, scipy, sympy). Create scripts with the Write tool and then run the file; no
  shell heredocs, inline Python or inline patch commands. At most three subagents at once; their reports are `.txt`
  files in their own folders. For repository searches use the Grep tool restricted to `*.md`, `*.txt`, `*.tex` in
  named folders; recursive shell greps over the notes tree time out.
- **Web and privacy.** Read abstract or HTML pages only. Do not fetch PDF URLs or download any file without the
  author's explicit approval (fetching an arXiv PDF URL makes the tool save the PDF, which counts as a download). Put
  nothing about the author, this project or its paths into any web query.
- **Commits.** Commit or push only when the author asks. End commit messages with
  `Co-Authored-By: Claude Fable 5.2 <noreply@anthropic.com>`.
- **Reporting.** The author follows from another device: every closing message must stand on its own, in plain
  language, with any question and its numbered choices written in the text.

## Task 1: tidy the record and S8 for the fibre-holonomy result (small)

1. Add to S8 one or two sentences on the result of Scoping FH, in the paragraph after Proposition
   `scope:prop:connection` that already mentions the holonomy `so(6,4)`: the fibre with the density is a cone over
   `SL(4,R)/SO(1,3)`; its curvature is the Lorentz part plus a constant-curvature term with coefficient
   `-s^2/(1+4λ)`; the full holonomy is the generic case and the Lorentz holonomy of the undensitised metric the
   exception; the curvature commutes with every observer's Cartan involution and so selects no copy of the compact
   algebra. Take the exact statements from `DISPOSITIONS_FH.txt` ("WHAT STANDS").
2. That paragraph of S8 says composites have "no quanta of their own". `DISPOSITIONS_FH.txt` rider R3 and the rider
   at the end of `DISPOSITIONS_MAS.txt` qualify this: the statement "no linear field strength" holds at a
   Lorentz-invariant vacuum. Adjust the S8 wording so it is true as written. Do not describe the observer-built
   composite as established until Task 3 has been refereed; until then say only what is safe.
3. The record sentence "the fibre's curvature sees Lorentz, not PS" (the 7 October dynamics-sources note; find it with
   Grep in the memory folder and in `spectral_route_2026-09/`) has a corrected replacement in `DISPOSITIONS_FH.txt`.
   Add a dated correction next to each occurrence you find in a live record file; do not rewrite frozen or
   path-pinned files (see the memory note `repo-layout-2026-09-22.md`).
4. Rebuild S8 and note the change in its README.

## Task 2: complete the reply to the reader's Priorities 2 and 3 inside S8

The reader's second list had three priorities. Priority 1 (the connection) is answered by Proposition
`scope:prop:connection`. Priorities 2 and 3 are closed in the record, but S8's table still lists "why the vacuum
should be pure" and "why there are three" as open without saying what was tried.

**Priority 2 (can the pure-spinor vacuum be derived from a natural variational or compatibility principle on the
DeWitt space?).** Write a short remark stating the negative, from refereed sources only. Material to check at source
before using it:
- the vacuum-dynamics search and its closure (memory notes `dynamics-search-closed-2026-10-29.md`,
  `state-structures-inventory-2026-11-14.md`, `deeper-theories-2026-11-15.md`,
  `emergence-complex-structure-2026-11-15.md`; follow each to its folder and its dispositions);
- the statement that the purity condition is one declared sign and that, among the frameworks examined, only
  supersymmetry forces it;
- the refereed result that a complex structure selected by the fibre geometry needs a Lorentzian geometric fibre and
  fixes a spatial axis (Scoping EMJ);
- a one-line consequence of S8's own Proposition `scope:prop:vertical`(iv): under rotations the fibre of the
  half-spinor bundle is two copies of spin two plus spin one, with no invariant vector, so no spinor of the fibre is
  rotation-invariant and a vacuum tied to the fibre's geometry breaks rotations. Verify this by computation before
  writing it.
Much of this is in the larger paper (`big_paper/big.tex`); cite it where S8 already does. Some of these notes are
unrefereed (the state-structures inventory, the deeper-theories scoping): either leave them out or say "screened, not
refereed".

**Priority 3 (can three generations arise as an index or topological invariant of a structure already motivated by
the metric bundle?).** Write a short remark stating the negative. Sources, all under
`spectral_route_2026-09/notes/three_from_space_2026-11-18/` unless noted:
- `DISPOSITIONS_TFS.txt` (refereed): a family index must commute with the Lorentz group and with the gauge group, and
  on the 16 only scalars do;
- `DISPOSITIONS_Q.txt`: the K-equivariant index on the Grassmannian of positive two-planes (Euler number three, but
  always two plus one with net one) and the even-form construction (at least five declarations; predicts a quark
  texture that fails). **Both are unrefereed.** Have them refereed (one adversarial subagent, given
  `working/kindex/REPORT_KINDEX.txt` and `working/evenform/REPORT_EVENFORM.txt` with their scripts) before they go
  into S8; if the referee does not confirm them, cite only the refereed statement;
- `family_upper_bound_2026-11-19/STATUS.txt` (no squeeze on the family number; unrefereed) and the counting-route and
  family-number notes named in the memory index.
Do **not** mention the lepton ring texture or its fit in S8.

Then: update the two rows of S8's table so they point to the new remarks, add rows to the sources table in the
appendix, rebuild, have the new S8 text read by a referee subagent against the dispositions files (as was done for
the earlier additions: see `standalone_papers/S8_why_metrics/referee7/` for the format), apply its corrections, and
record all of it in the README.

## Task 3: a side check of the observer-built composite (small, pre-registered)

`DISPOSITIONS_FH.txt` rider R3 records one new item, found by a referee and computed once: with an observer field
`u`, the densitised fibre connection pulls back (with the background connection of the Riemannian metric
`g − 2 u⊗u` as the referee wrote it; check the sign convention in `working/referee_fh/rf4_aether.py`) to a connection
that preserves the observer's polarisation, with values in `so(3) ⊕ span(T_i)`, and with a field strength on flat
spacetime that is **linear** in the perturbation of `u`. It reaches 9 of the 21 Pati–Salam directions, has no colour,
acts on the graviton's polarisations and needs a preferred frame.

1. **Record check first.** The record has already closed two observer-field ideas: the mimetic observer dust (18
   September) and the primordial shear (memory note `primordial-shear-scoping-2026-11-16.md`, "kinematics was already
   the 18 Sep framed observer"), and S5 (`standalone_papers/S5_naturality/`) has lemmas excluding a compact group
   acting on the graviton's own fibre. Establish whether the composite is already covered by any of these.
2. If it is not covered, write a protocol and test: a closed formula for the connection and its linearised field
   strength (replacing the referee's scaling tests on four sample fields); the algebra generated; whether the result
   survives on a curved background; whether it is an Einstein–aether-type structure already in the literature (thin
   search, abstracts only); and what S5's lemmas and the larger paper's Corollary 15.2 say about it.
3. Have the result refereed, write `DISPOSITIONS` for it, and only then decide whether S8's wording from Task 1 needs
   a further clause. The expected outcome is that it stays a curiosity (a gravity-plus-preferred-frame composite, not
   a gauge field); report whatever is found.

## Task 4: propose, do not execute

S8 has grown from 36 to 67 pages, and Section 8 now carries one proposition and five remarks on what the paper does
not do. Several passages have been read only by their drafter (listed in the README, and in the memory index under
"S8 clean-up": Sections 4.5 and 4.6, Remarks 2.10 and 8.5, the paragraphs around Proposition
`scope:prop:connection`). Write the author a one-page proposal, as a `.txt` file beside this prompt, on:
(a) what should stay in S8 and what could move to a companion note; (b) which passages still need a referee read;
(c) open items from the README (title, the Record DOI, citation numbers that refer to dated drafts of the larger
paper and of S5). Do not restructure S8 without the author's decision.

## What done looks like

- S8 rebuilt cleanly, with: the FH sentences; wording that is true about composites; two new remarks for Priorities 2
  and 3; the table and sources table updated; a referee report on the new text with its corrections applied; the
  README current.
- A dispositions file for Task 3 (or a note saying the record already covers it, with the file and line).
- The proposal file for Task 4.
- A memory update: append to `test-nsa-nonspin-anomaly-2026-11-20.md` (or a new dated note with an index line in
  `MEMORY.md`) what was done, what is refereed and what is not.
- A closing message to the author in plain language: what changed, what failed or is unverified, and one question
  with numbered choices (commit; anything the author must decide).
