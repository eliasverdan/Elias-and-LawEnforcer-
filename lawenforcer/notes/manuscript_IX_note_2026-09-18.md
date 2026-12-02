# Manuscript integration IX — 2026-09-18

The user authorised a full update of the active manuscript. Scope: paper_reading_A, its delivered PDF, and new revision/evidence notes. Earlier research records remain historical records; no promotion, numbered gate, or changes to canon, gates, root paper, or predictions ledger are authorised here. No new physical parameter scan is planned.

## Frozen checks before the first audit or build

- IX1 (PASS/FAIL): preserve all twelve existing TeX sources and both current PDF copies in results/manuscript_IX_before; hash all pre-existing research scripts, results, and top-level notes. Expected: snapshot bytes equal originals, with historical records unchanged after integration. Existing manifests continue to describe the pre-update manuscript, whose bytes remain in the snapshot; intentional current-source changes are reported separately.
- IX2 (PASS/FAIL): integrate completed core proofs, shear follow-up, and dynamics III through quantum VIII. Expected: abstract, shared input inventory, introduction, spectral-action discussion, conclusions, appendix and bibliography agree. The new effective potential is not attributed to the unchanged spectral action. No viable saved flavour point, complete quantum theory, generation prediction, Higgs-mass prediction, gauge-connection derivation, or derived cosmology is claimed.
- IX3 (PASS/FAIL): verify every newly reported numerical result against saved outputs or machine-readable evidence without re-running historical research scripts. Expected: references resolve to existing files and displayed rounded values agree. Analytic theorems, finite certificates, restricted loop calculations, and hypotheses are explicitly distinguished.
- IX4 (PASS/FAIL): compile to completion at least twice, then resolve all LaTeX errors, undefined references/citations, multiply defined labels, and overfull boxes. Expected: zero for each in the final log. Copy the final main.pdf to the existing root delivery path and verify equal hashes.
- IX5 (PASS/FAIL): render and visually inspect every final page, including all new equations and tables. Expected: no clipping, overlapping text, missing glyphs or blank accidental pages. Record the page count, render/contact-sheet paths, and any revisions.
- IX6 (INFORMATIVE): record the revision map, current theorem status, unresolved research questions, citation checks, final source/PDF hashes, and any failed build or verification attempts. This is a manuscript integration, not a new promotion decision or an independent replication of every historical computation.

(Results follow below; nothing above this line was edited after the run.)

IX1 snapshot PASS: manuscript_snapshot_IX.py prints 12 TeX sources, 2 PDFs, 656 historical files, and byte equality PASS. The saved originals are in results/manuscript_IX_before.

The first integration-script run stopped after writing main.tex and sec1_intro.tex. A Python search string interpreted LaTeX's backslash-a/backslash-t as escapes, so its guarded replacement failed before writing sec7_spectral.tex. The correction uses raw strings and reads the immutable source snapshot for deterministic replay. This is an editing defect, not a research-result change; manuscript_integrate_IX_run1_output.txt is retained.

The first source-audit run identified a baseline bookkeeping error: the snapshot included its own redirected output log while that log was still being written. The 656-entry baseline therefore contains 655 pre-existing research files and one new IX log. The baseline is retained unedited. The audit now excludes that single named current-run file, reports the correction, and still checks every actual historical research file. No historical result changed.

The first PDF build succeeded at 44 pages; it had the expected first-pass unresolved new references and two overfull equations. The equations were split before the next build. One patch attempt was rejected because it combined deletion and addition of the same path; it made no change and was applied as separate operations.

Audit run 2 passed preservation, label/citation/file resolution and structured claim checks, then stopped because a hash in a printed log resembled an enormous scientific-notation number. Decimal provenance parsing now excludes such values outside the physical/residual range. Run 3 checked 122 displayed decimals and flagged five parser/provenance issues: four unbraced TeX exponents and one explicit conversion to percent. The parser now accepts both exponent forms and records the percentage conversion explicitly. None required changing a research value; every failed audit log is retained.

Source audit run 4 PASS: all 655 historical files unchanged, all 14 snapshots byte-equal, 16 current TeX sources, 93 unique labels, 27 cited bibliography entries, 55 resolving evidence-path references, structured claim checks PASS, 122 decimal transcription checks with zero unmatched values.

Build run 3 has zero errors, undefined references/citations, duplicate-label warnings, overfull boxes, missing glyph warnings or requests to rerun. The first PDF-audit attempt falsely matched the package name rerunfilecheck; the corrected check looks for actual rerun instructions. PDF-audit run 2 passed at 45 nonempty pages, rendered to eight contact sheets. All 45 pages were inspected for layout; pages 29, 31, 33 and 35 were additionally inspected at full image resolution. Final source/equation review then caught a missing backslash before widetilde in the new fermionic action on page 28. That typesetting error was corrected before delivery; the new audit also rejects bare command names and control characters. A final render will verify which pages changed.

## Final outcomes

- IX1 PASS, with the disclosed baseline scope correction: 655 actual historical research files unchanged; 12 original TeX sources and 2 original PDFs preserved byte-for-byte. Current manuscript edits are explicitly authorised and listed in the delivery manifest.
- IX2 PASS: abstract, common inventory, introduction, spectral and EFT branches, conclusions and appendices agree. Completed III–VIII and shear results are integrated with failed screens and scope limits explicit. No canonical promotion or prohibited derived-physics claim was introduced.
- IX3 PASS: 122 decimal transcription checks, structured result checks and 55 evidence references resolve; new formulas and short declared inputs were checked against the saved notes/outputs. This is an evidence integration, not a re-run of all historical calculations.
- IX4 PASS: final build run 4 and PDF audit run 3 report zero errors, undefined references, duplicate labels, overfull boxes, missing glyphs or required reruns. Both delivered PDFs have the same hash.
- IX5 PASS: 45 nonempty rendered pages inspected through eight contact sheets; individual checks of pages 29, 31, 33, 35 and the corrected final page 28. The final render differs only on page 28, which was inspected again. No clipping, overlap, missing glyphs or accidental blank pages observed.
- IX6 INFORMATIVE: revision map, proof/certificate distinctions, bibliography verification, full logs including failed attempts, final source hashes and PDF hash recorded. No independent realistic parameter point, complete quantum model or new promotion is claimed.

Final PDF SHA-256: `b7be2d7a927e0fecc4f860a727a07f9c0fa38627d124e65409210c4804b313b7`.
