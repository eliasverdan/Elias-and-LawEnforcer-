# Paper readiness pass, 21 Oct 2026

*Read-only survey at the author's request: "survey the restatement, the gauge-metric paper and Reading A against the
record, list the pending write-up decisions and open questions, and propose what each paper needs before submission.
Don't change the papers yet." Three independent reviewers each built their paper in a scratch copy and checked it
against the record. Their full reports, with file:line for every finding, are in `working/`:*

- [`restatement_readiness.txt`](working/restatement_readiness.txt);
- [`gauge_metric_readiness.txt`](working/gauge_metric_readiness.txt);
- [`reading_a_readiness.txt`](working/reading_a_readiness.txt).

*No paper source was changed.*

## 0. Bottom line

| paper | builds | mathematics | distance to submission |
|---|---|---|---|
| **Gauge-metric (GM)**, 30 pp, DRAFT | clean | sound; nothing in the 15–16 Oct follow-ups contradicts it; ancillary rerun 134/134 | **closest**: presentation and packaging fixes only (≈ 1 day plus one final read) |
| **Restatement (RS)**, 41 pp, DRAFT | clean | no contradiction with the post-7 Oct record; four claims need scoping or updating | **near**: ≈ 2–3 days, including a referee pass on `rem:sign` and a public evidence archive |
| **Reading A (RA)**, 82 pp, ACTIVE | clean (reproduces the delivered PDF) | Secs 2–6 and 7.8–7.12 sound; about a dozen statements lag the record | **far**: a role decision first, then ≈ 1–2 weeks (the reviewer recommends a split) |

None of the three is ready to post today. Every blocker is fixable, and **none needs new mathematics**.

## 1. Decisions only the author can make

These block submission across the papers. Recommendations are marked.

1. **Public evidence.** The GitHub repository is **private**.
   - All three papers point at internal notes and scripts as their supporting record: RS has 12 research-record
     bibitems plus Appendix B; RA's App A has about 300 paths; GM's ancillary script is the one self-contained
     exception.
   - An outside reader can reach none of it. The repository is licensed CC BY 4.0, so an archive is possible.
   - Options:
     - (a) a curated, frozen archive with a DOI (e.g. Zenodo) of the cited notes and scripts, cited from the papers
       *(recommended)*;
     - (b) make the repository public;
     - (c) cut the citations to internal records, and make each paper self-contained.
   - With (a) or (b): the scripts need a requirements file in place of the git-ignored `_deps`, and the `two_region_*`
     scripts must stop loading it by an absolute path.
2. **Authorship and AI disclosure.**
   - GM has no author line.
   - RS and RA carry "L. McCurrach" but have no statement on the use of language models. The repository README lists
     "Claude (Anthropic) and L. McCurrach", and the Cartan paper and Paper I each have a "Use of large language models"
     section to model one on.
   - RA's App A also narrates the AI workflow: agents, an orchestrator, "an account usage cut-off". That must go
     whatever is decided.
3. **Posting order and companion citations.**
   - The papers cite one another and unposted companions:
     - GM ↔ RS (seven pinpoint citations from RS into GM);
     - RS → RA (36 numbered citations);
     - RS and RA → [Finite] (the Cartan paper);
     - RA → [Kinematic] (Paper I is the likely target).
   - The DOI of the 21 Aug deposit is unknown.
   - *Recommended order:* GM first (standalone, gr-qc); then RS, with [Finite] and Paper I posted or their citations
     adjusted; then the Reading A successor(s).
4. **Reading A's role.** Three options:
   - (A) split it into a finite-geometry paper (Secs 1–6 and 13.3; ≈ 30–35 pp) and the NCG lock paper proposed on
     7 Oct (Prop 3.6, Sec 7.6, Secs 7.8–7.12; ≈ 20 pp), and keep the generic dynamics (Secs 7.1–7.5, 7.7, 8–12, the
     Test M record) as an arXiv-only record *(the reviewer recommends this)*;
   - (B) keep it whole as an arXiv-only companion;
   - (C) merge its proofs into RS.
   - Under any option, RS's 36 numbered citations must be re-pointed at the same time. Submission versions should be
     new copies, because scripts open the RA files by path.
5. **Overlap.**
   - RS §2 reproduces GM's Thm 3.2, Prop 4.1, Cor 5.1 and Prop 7.1 with proofs.
   - RS also restates RA's lock, doublet wall and vacuum datum.
   - Decide which paper carries which proofs, and say so in the cover letters, to avoid a dual-publication objection.
6. **Vacuum option (a) or (b).** This is still an open question in PAPERS.md. The record now favours making (a), the
   declared hard constraint, final. Option (b) would stay as one paragraph that records its outcome: the exchange
   route trades the bit, leaves the doublet splitting independent, and is blocked by depth.
7. **arXiv categories and endorsement.**
   - GM: gr-qc, cross-listed to hep-th.
   - RS: hep-th, cross-listed to math-ph and hep-ph.
   - RA's successors: math-ph / hep-th.
   - The August audit notes that a first submission needs an endorser.
8. **Two pending write-up items.** The reviewers recommend leaving both out:
   - **O1**, the sentence after RS's `prop:doublet`: it predates the su(16) addendum, cites [Notes] wrongly, and is
     model building;
   - the **heterotic remark** (its note's §8 item 6): it targets a "UV-filter remark" that RS does not contain.

## 2. What each paper needs (MUST items; the reports list SHOULD and COULD)

### Gauge-metric paper

- **M1 Author line.** Add an author line, affiliation and contact, set `pdfauthor`, and delete "Draft … (fourth
  version)".
- **M2 Abstract.** Write one paragraph of at most 1,920 characters. The current abstract is about 4,600 characters with
  a numbered list.
- **M3 Companion citation.** Settle the citation of RS and the posting order, keeping RS's seven pinpoint citations in
  step.
- **M4 Austermann.** Cite his correction notice and no-go next to the PLB paper, as the other papers do.
- **M5 Ancillary files.** Ship them as `anc/`. Clean the script's docstring of version history and internal file
  names, then rerun so that the shipped log matches.
- **M6 Choice counting.** Fix the abstract's "each other route adds a dynamics and one choice": two table rows don't.
  This is the third time a referee round has flagged choice counting.
- **Key SHOULDs:**
  - a remark that (P) presupposes full diffeomorphism invariance (vacuous for TDiff, −1/n for WTDiff; cite Álvarez et
    al.);
  - name the l = 0 volume mode in Rem 6.5;
  - "operational content" becomes "enters through the phase prescription";
  - credit LMS (Sec 4, footnote 3) for the upper end of the window;
  - cite Kontsevich–Segal and Witten;
  - take Pati–Salam out of the abstract and trim Sec 9;
  - put the references in citation order;
  - one fresh independent read of the final text.

### Restatement

- **M1 Public evidence.** Decision 1, then edit 13 places.
- **M2 Companions.** Public, citable [Finite] and [GaugeMetric], plus the deposit's DOI.
- **M3 `rem:sign`.** Give it an independent referee pass. It was applied on 16 Oct without one, and it rests partly on
  the unrefereed extension study. Add the WTDiff prior art, and scope the LMS-window sentence to pure gravity in the
  canonical ensemble.
- **M4 Test BAU-D.** Three places still say "frozen and not run" (l.2610, l.2659, l.2693), but it was run on 8 Oct.
- **M5 Acknowledgements.** Add them, with an AI-use statement.
- **M6 Abstract.** It runs to 2,056 characters against 1,920.
- **Key SHOULDs:**
  - state the boson half of the global form as a premise (l.212–213, l.1567–1568);
  - scope the Li-sign sentences to the composite cone, which strict K2 excludes as an arena (l.226–228, l.1863–1866);
  - bring the W_B row up to Test S-nu-T;
  - in the abstract, add the common product line that several families need, and write "internal type" for "internal
    structure";
  - replace record jargon (FAIL, OVERLAP, "reading N/G", "kill test") with plain wording.

### Reading A

- **M1 Role and citations.** Decision 4, then re-point RS's 36 citations.
- **M2 AI narrative.** Remove the AI-workflow narrative from App A and add an LLM-use statement.
- **M3 Internal style.** Remove the revision history, the internal labels and the capitalised verdicts. Recast Sec 13.4
  ("Failures and superseded conclusions") and delete App B.7.
- **M4 Peccei–Quinn.** Scope the PQ and axion statements to one family (Test DIP), and add strong CP.
- **M5 Lock theorem.** Align `thm:lock` with RS, which proves the form-factor identification for admissible cutoffs
  only.
- **M6 Lock extensions.** Correct "the lock has not been extended": the record extended it on 24–26 Sep.
- **M7 Euclideanisation.** Scope the observer-Euclideanisation reading to ultralocal, trace-flip contours (the 16 Oct
  trust rule).
- **M8 Advocacy.** Remove the two advocacy sentences: "as the programme has always maintained" and "the identification
  on which the programme rests". Both assert the identified reading, which the paper itself excludes.
- **M9 Companions.** Resolve [Kinematic] and [Finite].
- **M10 Gate 538.** Drop it or replace it: it was replaced by the 12 Oct naturality theorem.
- **M11 Public evidence.** A tagged commit with a DOI, and a README that maps A.1–A.40 to scripts.
- **M12 Abstract.** It runs to about 787 words. Print the inventory once.
- **M13 Generic material.** Cut it, or state the 7 Oct screen.
- **Key SHOULDs:**
  - λ: "characterised under a premise" for "singled out twice";
  - the Q9 paragraph needs the 21 Oct depth caveat;
  - update the open problems: W_B is tested, the predictions are answered, the Michel analysis has been examined;
  - add strict K2 and scope the cone results;
  - add Test KS's qualifier;
  - add NCG prior art and scope Thm 5.3's novelty;
  - rename "reading A".

## 3. Record staleness found (a housekeeping commit, independent of the papers)

*Applied on 24 Oct, with the record update to that date. The gauge-metric README's header and "not committed" lines
had already been fixed by the submission version (b636e76).*

- **PAPERS.md:**
  - l.3: last checked 7 Oct;
  - l.28 and l.306: GM v4 "not committed", but it is in c55f8f8;
  - l.195–197: RS "adds no new physics result", and "Appendix A";
  - l.319–338: omits `subcritical_mixing_2026-10-16/`.
- **`gauge_metric_paper/README.md`:** l.3–4 and l.220 ("not committed"); l.194–196 (RS's check range and page count).
- **`restatement_paper/README.md`:** l.1 (revision dates); l.78 (BAU-D "not run"); l.514 (Reading A's page count and
  date); l.523 ("Appendix A").
- **Elsewhere:**
  - `restatement_paper/checks/sign_reading_2026-10-16/EDIT_LIST.md` l.3 still says "NOT APPLIED";
  - the pointers in START_HERE's trust rule on test B are stale;
  - door H3's record updates (its NOTE §7) are still unapplied: the blueprint row reads UNTESTED, and START_HERE has
    no H3 entry.

## 4. Suggested sequence

1. **Decisions 1–4** above: public evidence, authorship and the AI statement, posting order, Reading A's role.
2. **GM to submission:** M1–M6 and the key SHOULDs, then one independent read. About 1 day.
3. **RS to submission:** M1–M6, the `rem:sign` referee pass and the key SHOULDs. About 2–3 days, after the evidence
   archive exists.
4. **Reading A's successors:** the split, the lock paper and RS's re-pointed citations. About 1–2 weeks.
5. **The housekeeping commit** in §3, at any time. About 30 minutes.

*Seen during the pass, not part of it: another session created `spectral_route_2026-09/notes/vacuum_su16_gw_race_2026-10/`
at 19:43 today. It holds a frozen protocol (`working/RACE_FROZEN.txt`), code and a development run. It is untracked
and was not reviewed here.*
