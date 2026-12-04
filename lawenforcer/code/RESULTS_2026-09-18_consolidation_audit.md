# Consolidation audit — 2026-09-18

Non-canonical; no gate or promotion. Existing result files are evidence and will not be edited.

## FROZEN BLOCK — audit and build

P1 (PASS/FAIL, expected PASS after correction): all included TeX sources exist; labels are unique; all references and citations resolve. Script: scripts/consolidation_audit.py. PASS iff missing inputs, duplicate labels, unresolved references and unresolved citations are each zero.
P2 (PASS/FAIL, expected PASS after correction): abstract, introduction, Section 3 and status explicitly give the same eight input categories, with framework qualifications retained. PASS iff each points to the shared complete inventory.
P3 (PASS/FAIL, expected PASS after correction): every numerical assertion in Appendix A.10–A.17 has an evidence row, script and printed value, or is explicitly marked unverified and removed/qualified. This is a manual evidence audit recorded in PROMOTION_MEMO_2026-09-18.md, with structural checks in consolidation_audit.py.
P4 (PASS/FAIL, expected PASS after correction): no unconditional global Euclideanisation uniqueness, universal seesaw-scan conclusion, derived gauge connection, generation count, viable Higgs-mass prediction, or Lorentzian bosonic spectral action is asserted. Manual full-source review; findings recorded individually.
P5 (PASS/FAIL, expected PASS): two foreground pdflatex runs finish successfully, final main.log has zero lines beginning ! and zero undefined references/citations, and the delivered PDF matches main.pdf. Script: consolidation_audit.py (post-build mode).
P6 (PASS/FAIL, expected PASS): every theorem, proposition, lemma and corollary in the included paper has a promotion classification. Mixed statements receive the weakest applicable classification with analytical subclaims distinguished.
INFORMATIVE: layout warnings, proof gaps, source-note discrepancies, convention changes and numerical tolerances are reported without changing old results.

(Results follow below; nothing above this line was edited after the run.)


## Results

P1 PASS. consolidation_audit.py prints missing inputs [], duplicate labels [], unresolved references [] and unresolved citations []. All 11 included source files exist.
P2 PASS. consolidation_audit.py prints identical shared inventory True; the abstract contains the same inventory paragraph as the macro used in the introduction, Section 3 and status.
P3 PASS as a manual evidence audit. All eight requested appendix entries have a detailed evidence row in PROMOTION_MEMO_2026-09-18.md; consolidation_audit.py counts 8 rows. Numerical checks were against complete printed files, not output filtered to result-line prefixes. Old results were not changed.
P4 PASS as a manual full-source review. The memo records every scope/convention correction, including the withdrawn global uniqueness and universal seesaw claims, framed physical-charge dictionary, and metric/shear identification. Negative spectral and Connes–Lott results remain.
P5 PASS. Both final pdflatex passes exited successfully. consolidation_audit.py prints TeX errors 0, undefined lines 0, overfull boxes 0, and delivered PDF equals main.pdf True. Complete logs are consolidation_pdflatex_final1.txt and consolidation_pdflatex_final2.txt.
P6 PASS. consolidation_audit.py finds 24 formal statements and unclassified []. Some labels have no incoming reference; none has a broken reference. The memo explicitly distinguishes analytic subclaims from numerical/interpretive packages.

PDF visual QA: consolidation_pdf_qa.py prints 25 rendered pages, 5 contact sheets and 0 empty text pages. Every page was inspected in the contact sheets; the repaired representation display and appendix entries fit the page. No clipping, overlap or missing glyphs was observed. Harmless underfull spacing and mathematical bookmark warnings remain in the TeX log; these are not undefined references.

Process notes: original source copies are in results/consolidation_original_sources/; editorial scripts and their outputs record both passes. One attempted tool invocation failed in JavaScript parsing before any filesystem mutation (backticks in the script string); corrected invocation ran successfully. The initial pdflatex pass exposed display overflows and new references needing another pass; these were resolved before the final two passes. The new mathematical computations used the locally recorded runtime rather than assuming the handoff's installed versions.

