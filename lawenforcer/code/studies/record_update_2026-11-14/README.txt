RECORD UPDATE TO 14 NOV 2026 - what was done. Main session.
The author (14 Nov): "I think we should ensure the record or wherever we keep the summary of what we've tried and the
results etc is complete and up to date".

BEFORE. START_HERE.md was last brought up to date on 1 Nov, PAPERS.md on 24 Oct, the context packs on 1 Nov. 73 of
165 note folders were named in none of START_HERE.md, context/spectral_route.md or context/current_state.md.

HOW. BRIEF.txt fixed the rules. Three agents drafted from the folders themselves, reading every DISPOSITIONS and
referee file (working/DRAFT_A.txt: 25 Oct - 8 Nov; DRAFT_B.txt: 9 - 13 Nov; DRAFT_PAPERS.txt: the paper register).
The main session spot-checked the drafts, assembled them by exact-anchor scripts (each anchor matched once), and two
independent fact-checkers read the result against the sources (working/FACTCHECK_1.txt: 2 MUST, 6 SHOULD, 8 MAY;
FACTCHECK_2.txt: 2 MUST, 9 SHOULD, 7 MAY). The main session checked each MUST against its source; all MUST and the
SHOULD items with a source claim were applied. The MAY items and a few SHOULD items on wording stay in those files.

WHAT CHANGED.
- START_HERE.md: "Where things stand (14 November 2026)" with dated headlines for 2-14 Nov; a new block "Since 2
  November (2 Nov - 13 Nov)" with 27 entries; four entries for 25-31 Oct at the end of "Since 27 September"; 13 small
  in-place additions (working-folder paths, commits, and dated notes where a later result qualifies an entry: H10
  closed, the heterotic gate's RR4 correction, the IKKT checks, theta-bar). Word diff: only dated words replaced.
- context/current_state.md and context/spectral_route.md: 42 one-line entries, date ranges to 13 Nov.
- PAPERS.md: last checked 14 Nov; the 13 Nov paper set (BIG, SHORT, S2, S2b, S3, S4, S5, and the crux as CX) as new
  rows and a section; the restatement and the Reading A split documents marked REFERENCE, retired as posting targets
  (PAPER_PLAN.md "Retired", D1 and BIG's part map); GM as S1; four sections updated. Another session's uncommitted
  14 Nov edit of the RS row's content cell was left as it was (working/PAPERS_before_record_update.md is the file as
  found).
- context/submission.md rewritten for the 13 Nov set; context/README.md two rows.
- STATUS.md regenerated. Checks: context_pack.py --check (7 packs resolve), build_status.py --check (current),
  lint_repo.py (5/5 computed checks pass).
- upstream_frameworks_check_2026-11-13/: two headings and one status line corrected (applied, committed a0972bb).

SECOND PASS (14 Nov, later; the author: "do the not done items").
- Stale lines: two agents annotated them in place, as dated "14 Nov (record update)" notes, nothing rewritten:
  46 annotations in 34 note files (working/STALE_FIXES_NOTES.txt) and 24 in 9 paper files: PAPER_PLAN.md, the S2,
  S2b, S3, S4, S5, crux and gauge-metric READMEs and release_2026-11-12/README.md (working/STALE_FIXES_PAPERS.txt).
  Two .tex items were annotated beside their files (vacuum_selection.tex, restatement.tex); no .tex was edited. One
  annotation in a hash-frozen protocol (gl_joint_2026-11-10/working/GJ0_PROTOCOL.txt) sits below the freeze marker;
  the frozen prefix hash is unchanged (checked). Seven items turned out not stale.
- Entered in START_HERE and the packs: the requirements audit (another session's, refereed) and Test BNL (another
  session's, refereed; both labels, BNL-UNCONTROLLED by the frozen rule and BNL-WRONG in substance). PAPERS.md's
  BIG, SHORT and RS rows record that session's BNL edits.
- Fact-checked again: working/FACTCHECK_3.txt (the fixes and the new entries: 1 MUST, 5 SHOULD, 9 MAY) and
  FACTCHECK_4.txt (the annotations: 0 MUST, 3 SHOULD, 6 MAY). The MUST and SHOULD items were applied, with three
  MAY items that were plain errors.
- Checks after the second pass: context_pack.py --check (7 packs resolve), build_status.py --check (current),
  lint_repo.py (5/5). The word diff over spectral_route_2026-09/notes shows no word removed by this update (the only
  removals are the main session's own corrections to the upstream note and the other session's edits of SPEC.md
  and K_krein_graph.md).

STILL NOT DONE.
- Six paper items stay stale because their files (big_paper/README.md, short_paper_2026-11/README.md) were being
  edited by another session; listed in working/STALE_FIXES_PAPERS.txt.
- Box-null DISPOSITIONS.txt still says its record lines are "not applied" while its NOTE.md says they were (another
  session's file, left alone).
- MAY items left in FACTCHECK_1-4. No fact-check of the last small fixes after FACTCHECK_3 and FACTCHECK_4.
- Nothing is committed. PAPERS.md also carries another session's uncommitted edits to the RS row.

LATER, 14 Nov: at another session's request, its state-structures scoping (state_structures_2026-11-14/, refereed,
5 MUST / 10 SHOULD, DISPOSITIONS.txt takes precedence) was entered in START_HERE and both packs, with its three applied
record lines (state-principle scoping row 16, SPEC J3, theta-bar scoping s.0). Wording per its referee: the
decuplet-over-sextet ordering is not called an "orientation" (N1 = Li's sign, N2 = the orientation eta_eff).
