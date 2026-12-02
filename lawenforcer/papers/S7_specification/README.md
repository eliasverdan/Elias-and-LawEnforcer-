# S7: the specification paper (draft, 16 November 2026, revised after four referee reads)

*"What a completion of the metric-bundle Pati–Salam kinematics must supply: a specification and six results that close
classes of mechanism." The title is provisional; the author has not chosen it.*

- **Status:** 24 pp, clean build (`pdflatex S7.tex` three times; one harmless long-table line in the log, as in BIG), no
  draft notes left. Not committed.
  - First read: MAJOR REVISION, 8 MUST, 16 SHOULD, 10 MINOR.
  - Second read: MINOR REVISION, 3 MUST, 11 SHOULD, 13 MINOR.
  - Third read, of the requirements added afterwards: MINOR REVISION, 3 MUST, 11 SHOULD, 14 MINOR.
  - Fourth read, of the corrections of the second and third rounds: MINOR CORRECTIONS, 3 MUST, 7 SHOULD, 9 MINOR; "no
    result falls, and every number and inequality I recomputed is right".
  - All MUSTs and SHOULDs of the four reads are applied. **The corrections of the fourth round have not been read.**
- **Added on 16 Nov, later** (author: "lets prepare it with all the requirements for a theory so that we can publish
  it"): what K1–K4 ask of a completion (Section 2); each job J1–J9 as asked / test / now, with its numbers (Section 4.1,
  Table 3); the comparator of R5, the exact form of R6 and the eight route conditions (Section 6); Appendix A, the table
  of hypotheses a candidate may drop, compressed from BIG; seven references.
- **Files:**
  - `S7.tex`, `S7.pdf`;
  - earlier texts: `S7_pre_referee_2026-11-16.tex`, `S7_before_second_read_2026-11-16.tex`,
    `S7_before_requirements_2026-11-16.tex`, `S7_before_third_read_2026-11-16.tex`,
    `S7_before_fourth_read_2026-11-16.tex`;
  - reports: `REFEREE_S7_2026-11-16.txt` (scripts in `referee/`), `REFEREE2_S7_2026-11-16.txt` (scripts in
    `referee2/`), `REFEREE3_S7_2026-11-16.txt`, `REFEREE4_S7_2026-11-16.txt` (scripts in `referee4/`);
  - dispositions, which take precedence over this file, the latest first: `DISPOSITIONS4_S7_2026-11-16.txt`, `DISPOSITIONS3_S7_2026-11-16.txt`,
    `DISPOSITIONS2_S7_2026-11-16.txt`, `DISPOSITIONS_S7_2026-11-16.txt`;
  - `BIBCHECK_2026-11-16.txt`: the bibliography checked against Crossref and arXiv.
- **Plan and theorem reads it follows:** `spectral_route_2026-09/notes/spec_paper_plan_2026-11-16/`.

## Claims and their grades

| Statement | Grade | Source |
|---|---|---|
| Thm 3.1, vacuum datum | cited | BIG `mt:datum` |
| Section 2 list; Section 4.1 and Table 3; Appendix A | checked against BIG and SPEC by the third referee; numbers agree, no grade changed | REFEREE3_S7 |
| J3's transmutation bound (Section 4.1) | derived in Test Q9-GW's referee read; not read by another | `q9_gw_2026-11-15/` |
| The exact form of R6 (Section 6) | unrefereed in the record; cases rederived by the third referee, the relation by the fourth | `gauge_metric_paper/extension_2026-10-15/` |
| Thm 5.1, locks | cited, refereed | S3; three-family extension: `three_family_lock_2026-11-14/` |
| Lemma 5.3, affinity; Lemma 5.4, sandwich | refereed once with loop code, once as a statement | `box_null_loops_2026-11-14/`; REFEREE_T2_T3 |
| Prop 5.5, tuned windows | numerical, refereed; no loop code rerun for S7 | same |
| Thm 5.7 (A)–(C), monotone anti-correlation | refereed three times | `state_structures_2026-11-14/`; REFEREE_T2_T3; S7 referee |
| Thm 5.7 (A′) | from the first referee's M7; confirmed by the second with its own build | REFEREE_S7, REFEREE2_S7 |
| Prop 5.9, three families | screen refereed once; statement confirmed by the second referee; every inequality recomputed by the fourth | `loophole_120_screen_2026-11-16/`; REFEREE2_S7 |
| Lemma 5.10, Thm 5.11, Cor 5.12 | refereed three times | `emergence_complex_structure_2026-11-15/`; REFEREE_T4; S7 referee |
| Thm 5.14, redundancy | refereed once in the record; sketched here | `door_h9_redundancy_2026-10-15/` |
| Thm 5.16 (a), (b) | refereed twice | REFEREE_T6; S7 referee |
| Thm 5.16 (c) | corrected at each of three reads; last wording read by the fourth, which widened one parenthesis | DISPOSITIONS2 M1, S1; DISPOSITIONS3 S7 |
| Thm 5.16 (c′) | the second referee's result; verified by the fourth for spin ½; reworded after | REFEREE2_S7 (a) |
| Thm 5.16 (d) | confirmed by the second referee | REFEREE2_S7 |
| Table 6, screens | graded row by row | see table |

## Open before posting

1. The author's decision: the title.
2. For the author to confirm: the remark after the nilpotent-charge theorem now says that part (c) uses K2 as a premise.
   That follows BIG's wording, and the third referee agrees; it was applied without asking. SPEC J3 (i) still records the
   point as undecided.
3. The fourth round's corrections (22 small edits) are unread, and so is the sentence citing the two references for
   the R6 relation (Avramidi, eq. 4.61; de Berredo-Peixoto and Shapiro, eq. 20), which were confirmed on arXiv and read
   at those equations by the drafter, not by a referee (DISPOSITIONS4, S6).
4. Section 5.2: write out δ_*; decide how much of content F to define in the paper.
5. Theorem 5.14: keep the sketch and cite the record, or write the proof in full from the H9 note.
6. The unrefereed rows of Table 6: referee them or keep them marked "U".
7. Theorem 5.16 (c′) beyond one Weyl multiplet: two multiplets of one chirality, and a pair of opposite chirality,
   are not covered.
8. S7 cites BIG, S3 and S5 as "in preparation" and the record's Zenodo DOI as "to be assigned": it can be posted only
   with or after them.
9. BIG `sec:supply` should cite S7 once S7 is settled. BIG's R6 sentence has no citation, and its exact form is
   unrefereed in the record (third referee, M2).
10. Not included: the DT two-sign add-on to T3; items C5–C8 of the third report.

## 18 Nov: audit against the record of 14-18 Nov

`../AUDIT_2026-11-18.txt` (an independent instance). Items S7-1 to S7-8 applied by `apply_audit_2026-11-18.py`; copy
before: `S7_before_audit_2026-11-18.tex`. S7-9 (a Planck-line row) left out, as the audit leans.
- MUST: the (6,2,2) mediator is no longer "not tested" (Screen GTM, refereed once: undetermined, no input moves), in
  the text after Proposition 5.9 and in open problem 6.
- SHOULD: a new item under K1 in Section 2 (no origin for the gauge fields; conditional existence, possibly a finite
  group; the conjugate-families reason for the separate bundle; gauge-fields-first theories as model building);
  gauge-type weights in Remark 5.8 (iii); two rows of Table 6; three references; the date and the "Use of generative
  AI" paragraph.
- 26 pp (was 24), clean. **The added text has not been read by a referee.**
- S2, S2b, S3, S4, S5, S1 and the restatement paper were audited the same day and need no change.
