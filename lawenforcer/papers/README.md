# papers/

One folder per paper: the LaTeX source, the bibliography (inline `thebibliography` unless a `.bib` is present), the
built PDF, the build tools, and the paper's referee reports with their dispositions. Each folder's README gives the
build command and what is open before posting.

## What to read first

1. **SHORT** ([`SHORT_what_metrics_select/`](SHORT_what_metrics_select/)) is the economical version (16 pp): its
   inputs, the chain of results and one table of what is selected, what is not supplied and what is declared.
2. **CN** ([`CN_concept_note/`](CN_concept_note/)) is the conceptual picture in 8 pp.
3. **BIG** ([`BIG_complete_construction/`](BIG_complete_construction/)) is the reference account: a decision tree
   whose every node is marked forced, declared or branch, each branch carried to its verdict. Its appendix "Sources
   and numerical checks" maps each result to the research record (see the path table in the top-level README).
4. The standalones each own one result and its full proofs: S1 (the gauge principle fixing the DeWitt metric), S2
   and S2b (the LMS contour), S3 (the lock), S4 (the real structure), S5 (naturality), S7 (the specification for a
   completion), S8 and S8b (why the space of metrics; what it does not supply), S9 (flavour principles).

## Building

`pdflatex <name>.tex`, run three times, in the paper's folder. S8 and S8b are generated: edit `tools/S8_src.tex` (or
`tools/S8b_src.tex`) and run `python tools/assemble.py`; build S8 before S8b. SHORT's bibliography is rebuilt from
BIG's with `python tools/assemble_bib.py short.tex ../BIG_complete_construction/big.tex`.

Earlier drafts of each paper (`before_*`, `*_pre_referee_*`) are in `archive/papers/<paper>_superseded/`.
`AUDIT_2026-11-18.txt` is the cross-paper audit of 18 November 2026.
