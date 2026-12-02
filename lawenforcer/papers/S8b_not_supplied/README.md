# S8b: What the space of metrics does not supply

*A connection, a physical fermionic operator, the vacuum and the number of families.* Companion note to S8
(`../S8_why_metrics/`). Draft of 20 November 2026, 15 pp. Title provisional (not chosen by the author).

- Created 20 Nov 2026 at the author's instruction ("do s8 as you recommend": option 2 of
  `spectral_route_2026-09/notes/handoff_2026-11-20/PROPOSAL_S8_STRUCTURE_2026-11-20.txt`). The long texts of S8's
  Section 8 were moved here verbatim and replaced in S8 by summaries.
- `S8b.tex` is **generated**. Edit `tools/S8b_src.tex`, then run `py -3.11 tools/assemble.py` (it takes BIG's preamble,
  replaces each `%%S8:label%%` by that label's number in `../S8_why_metrics/S8.aux`, and builds the bibliography from
  its own `NEW_BIB`, then S8's `NEW_BIB`, then big.tex), then `pdflatex -interaction=nonstopmode S8b.tex` three times.
  **Build S8 first** whenever S8's numbering may have changed.
- How it was made: `../S8_why_metrics/tools/restructure_2026-11-20.py` moved five blocks out of `S8_src.tex` into `raw/`
  (`Bn_*.tex` verbatim; `Bn_*_conv.tex` with references to labels that stay in S8 rewritten as
  `<Word>~%%S8:label%% of~\cite{SEight}`); `tools/build_src_2026-11-20.py` composed `tools/S8b_src.tex` from them once,
  with the context fixes it lists (the opening of the connection section; "by (vi)"; "what is shown here"; "the
  previous subsection"; the attribution of Proposition 8.4, which stays in S8; two pointers in the first-quantised
  remark; the reading of Section 3.1 in the operator remark; "the uniqueness below 32 of [S8, Remark 8.1]"; the
  anomaly paragraph wrapped as Remark `cmp:rem:anomalies`; S8's statement on generative AI adapted). Do not re-run the
  builder over edits.
- Contents: 1 Introduction and notation; 2 the connection (S8's former Proposition `scope:prop:connection` with its
  attribution, the fibre-holonomy paragraph, the three limits, the observer composites); 3 the fermions (S8's Proposition
  8.4 recalled; the eight structures and the three readings; Remarks on the operator, global anomalies, what
  consistency leaves, asymptotic freedom and breaking, the first-quantised form); 4 the vacuum; 5 the families;
  6 conclusion; statement on generative AI; Appendix A, the record folders.
- Refereeing. The moved texts were read as S8 text: the bridge-subsection readings by S8 referee rounds 4 and 5
  (17-18 Nov), the operator, selection, freedom and anomaly texts by round 7, the connection paragraphs, vacuum and
  families by round 8 and its follow-up (all corrections applied, the last ones not re-read). The first-quantised remark
  was read by its drafter only. The connecting text of this note (introduction, notation, recalled proposition header,
  conclusion, appendix) and the faithfulness of the move were sent to a referee on 20 Nov
  (`referee_restructure/`); see below.
- Restructure referee (`referee_restructure/REFEREE_RESTRUCTURE_2026-11-20.txt`, MINOR: 10 MUST, 18 SHOULD). The move is
  exact (see the S8 README). Applied here: M7 "No natural rule" in the abstract; M8 the abstract's vacuum sentence with
  "at the right-handed scale, under perturbative control"; M9 the introduction names the parts that were not refereed
  (the forty-architecture screen, the family sweep, the reading of Appelquist-Shrock); M10 the introduction says not
  all corrections after the last reads were re-read, and the appendix row names REFEREE4, REFEREE5, referee7, referee8
  and this referee; S1 "the combined module" defined; S2 "the graviton case of that remark"; S3 the notation gains the
  formula for G_lambda, the lapse-like mode, the majorant, V_6 and V_4, the right-handed carrier and the Majorana mass;
  S4, S5 internal pointers (Proposition 3.1(i), Remark 3.3); S6 the conclusion's "declared item" sentence; S7 the
  introduction's "negative, apart from the fermion bundle"; S8 "this note"; S9 title "a physical fermionic operator";
  S10 subsection 3.3 renamed "Anomalies, consistency and asymptotic freedom"; S11 citation punctuation.
  Build: 15 pp, clean, 5 underfull lines. These corrections have not been re-read.
- Open: title; the Record DOI; the SEight entry names the 20 Nov draft of S8; the Big entry (from S8) the 18 Nov draft.
