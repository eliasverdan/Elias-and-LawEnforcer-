# Reading A split (22 October 2026): guide for review

Reading A (committed `spectral_route_2026-09/paper_reading_A/`, 55b63e4, 82 pp) is split into three new documents, as
recommended in READINESS.md (decision 4, option A):

- **fg**, a finite-geometry paper;
- **lock**, an NCG lock paper;
- **record**, an arXiv-only research record of the generic dynamics.

Committed on 24 Oct (72c7629) and pushed. The committed Reading A is unchanged (its folder is clean in `git status`). The restatement
draft is unchanged too; its citations are only planned here (§7).

## 1. What is here

| Path | What it is |
|---|---|
| `fg/`, `lock/`, `record/` | the three documents: `main.tex` plus the section files, the built `main.pdf` and `ABSTRACT_arxiv.txt` |
| `new_text/` | every passage written for the split: front matter, the fg introduction's tail, the lock's introduction, setting and conclusion, the record's scope section, the LLM statement |
| `tools/split.py` | assembles the three documents from the committed Reading A, read-only, and from `new_text/`; then applies the cleanup passes (`--no-clean` gives the bare split, `--no-clean=fg,record` skips only those passes, and `--dry-run` leaves the repository untouched) |
| `tools/cleanup_fg.py` | the fg cleanup pass (§9): exact-match edits and the bibitems they need |
| `tools/prior_art_bibitems.txt` | the eight prior-art references, verified on 22 Oct against arXiv, INSPIRE and Crossref |
| `tools/cleanup_lock.py`, `tools/lock_bibitems.txt`, `tools/lock_bibitems_2.txt` | the lock cleanup pass (§10), its six verified references, and the three added after the referee read |
| `tools/cleanup_record.py`, `tools/record_bibitems.txt` | the record cleanup pass (§11), and its five verified references |
| `tools/freeze.py`, `frozen/` | the freezing step for posting (§12): frozen copies of the three documents that build alone, and `frozen/FREEZE_REPORT.txt` |
| `tools/build.py` | builds the three in rounds, so the cross-paper references resolve, and summarises each log |
| `tools/split_log.txt` | every mechanical rewrite and hand edit that `split.py` made |
| `tools/label_map.txt` | each Reading A label and its document and number after the split |
| `tools/rs_repoint.py`, `RS_REPOINT_PLAN.txt` | the plan for re-pointing the restatement's citations (§7) |
| `ARCHIVE_PLAN.txt` | the plan for the public evidence archive (F1) shared by the three documents and the restatement: decisions D1–D14, the proposed layout, README and requirements file, and every file the appendices name (24 Oct; its recommendations taken and D2 and D14 decided the same day, with D13 open; nothing built or uploaded) |
| `tools/survey.py`, `tools/survey_out.txt` | the survey of cross-references and certificate references made before the split |
| `tools/aux_labels.py`, `tools/rs_cites.py`, `tools/abstracts.py` | helpers: label numbers from `.aux`, the restatement's Reading A citations, abstract lengths |

To rebuild: `python tools/split.py`, then `python tools/build.py`. The split script asserts every boundary line of
Reading A it cuts at. Each hand edit must match exactly once, or the script stops.

## 2. The three documents

**fg**: *The finite geometry of the Lorentzian metric bundle: reconstruction and Lorentzian composition.* 27 pp as
split, 29 pp after its cleanup pass (§9).

| Section | From Reading A |
|---|---|
| 1 Introduction | 1.1–1.2 and results (i)–(v) unchanged. New: item (vi), a paragraph pointing to the companions, the appendix paragraph and §1.4 (inventory). |
| 2–6 | Secs 2–6, unchanged apart from the cross-references; 3.7–3.9 moved to the lock paper |
| 7 The reading decision | 13.3 |
| App. A | 16 certificates |

**lock**: *The spectral action and the Standard Model vacuum: the correlated image, a gauge-kinetic lock and
boundaries.* 20 pp.

| Section | From Reading A |
|---|---|
| 1 Introduction, 2 Setting | new; §2 recalls fg's notation, with references into fg |
| 3 The fluctuation image and the tree-level action | 3.7–3.9 become 3.1–3.3 |
| 4 The spectral action and vacuum selection | 7.6 and 7.8–7.12 become 4.1–4.6 |
| 5 Conclusion | new |
| App. A | 7 certificates |

**record**: *Dynamical tests of the finite geometry of the Lorentzian metric bundle: a research record.* 38 pp as
split and after its cleanup pass, 39 pp after the referee fixes (§11). Dated "content as of 28 September 2026"; it has a table of contents.

| Section | From Reading A |
|---|---|
| 1 Scope and status of this record | new, with the 7 Oct screen sentence |
| 2 Conditional spectral-action scenarios | 7.1–7.5 and 7.7 become 2.1–2.6 |
| 3–7 | quanta (8), join (9), dynamics with the portal (10), flavour (11), quantum (12) |
| 8 Status and remaining work | 13.1, 13.2, 13.4 and 13.5 become 8.1–8.4 |
| App. A, App. B | 18 certificates; the evidence register B, unchanged |

Each document has:

- the author line as in GM and RS, with no contact address;
- the LLM statement as in RS;
- bibitems for the companions, all "in preparation";
- the Austermann bibitems as in RS;
- a bibliography cut to the keys it cites (fg 20, lock 18, record 32).

## 3. Numbering

- **fg keeps Reading A's numbers** for every section, proposition, theorem and remark in Secs 1–6. RS's
  citations into those sections therefore keep their numbers; only the certificates change.
- **lock**:
  - Props 3.4–3.6 become 3.1–3.3.
  - In Sec 7, items 7.1–7.6 become 4.1–4.6: the assumption, Prop 7.2, Thm 7.3, Rems 7.4–7.5 and Prop 7.6.
  - Sections 7.6 and 7.8–7.12 become 4.1–4.6.
- **record** is renumbered throughout; see `tools/label_map.txt`.
- **Equations** are numbered through each document, so the equation numbers change. RS cites none.
- **Certificates** are renumbered in each document, in their original order.

| Document | Old → new |
|---|---|
| fg | A.1–A.8 → A.1–A.8; A.10 → A.9; A.11 → A.10; A.13 → A.11; A.15 → A.12; A.18 (part 1) → A.13; A.19 → A.14; A.27 → A.15; A.28 → A.16 |
| lock | A.22–A.26 → A.1–A.5; A.29 → A.6; A.30 → A.7 |
| record | A.9 → A.1; A.12 → A.2; A.14 → A.3; A.16 → A.4; A.17 → A.5; A.18 (whole) → A.6; A.20 → A.7; A.21 → A.8; A.31–A.40 → A.9–A.18 |

A.18 mixes fg checks (local rigidity, spin weights) with record checks (the Clifford-word count and the split-Yukawa
counterexample). fg keeps part 1. The record keeps the whole entry, so part 1 appears twice.

## 4. Cross-paper references

- **Mechanical rewrites.** `split.py` rewrote 77 references and 9 certificate references across documents in one
  style: "Theorem 4.6 of [FiniteGeometry]" and "A.15 of [FiniteGeometry]".
- **Live numbers.** The labels use xr-hyper prefixes (`FG-`, `LK-`, `RC-`). Their numbers stay live across the three
  builds; all of them resolve, with no "??".
- **Before arXiv.** Each document must compile on its own, so the references must first be frozen to literal numbers.
  That is `tools/freeze.py` (§12).
- **Hand edits, before the rewriting.**
  - fg §3.6: deleted "The shared inventory distinguishes the later dynamical branches:".
  - fg: 13.3 becomes `\section`.
  - lock App. A preamble: dropped the A.18 environment clause.
- **Hand edits, after the rewriting.**
  - record §8.3: "(Theorem 4.5(ii) and A.15 of [FiniteGeometry])".
  - record §5.1: one citation for "Section 4 (Theorem 4.6) of [FiniteGeometry]".
- **fg's input macros.** `\InputInventory` and `\InputConventions` have new definitions in fg (only the geometric
  inputs; the dynamics goes to the companions). lock and record keep the originals.

## 5. New text for your review (all in `new_text/`)

- **fg.**
  - Abstract: 1,479 characters.
  - §1: results item (vi) on the reading decision; a paragraph on the companions; the appendix paragraph with the new
    certificate numbers; §1.4 inventory, with the Gate 538 sentence dropped.
- **lock.**
  - Abstract: 1,900 characters.
  - §1 Introduction, with a Scope paragraph on the Riemannian base and one family. It notes that RS proves the
    form-factor identification for admissible cutoffs.
  - §2 Setting.
  - §5 Conclusion.
  - The two section headings.
  - The wording follows RS's referee-corrected statements. A positive cutoff makes *a rank-one spectrum* the
    fixed-norm maximum; on the composite cone that spectrum is the Standard Model line up to gauge. The lock holds
    for a cutoff *of either sign*, as Reading A's Thm 7.3 states it.
- **record.** Abstract (1,539 characters) and §1 Scope.

## 6. Build check

| | pages | undefined refs or cites | overfull | underfull |
|---|---|---|---|---|
| fg | 27 (29 after §9) | 0 | 0 | 7 (4 after §9) |
| lock | 20 (21 after §10) | 0 | 0 | 11 (12 after §10) |
| record | 38 (39 after §11) | 0 | 0 | 30 (14 after §11) |

Reading A's own build had 50 underfull boxes and no overfull ones. All three abstracts are within arXiv's 1,920
characters (fg 1,529 after §9).

## 7. Re-pointing the restatement's citations (planned, not applied)

`RS_REPOINT_PLAN.txt` lists all 50 citations of `ReadingA` in the RS submission draft, with the replacement for
each.

- **36 pinned citations.** Each new pin is computed from the `.aux` files, so the plan follows any later renumbering.
  - 19 go to fg, all with their numbers unchanged.
  - 14 go to lock; one of them, #48 (A.27–A.29), also names fg's A.15–A.16.
  - 2 go to record: Thm 10.2 → Thm 5.2 and A.31 → A.9.
  - 1 (Thm 7.3 → lock Thm 4.3) is rewritten by the wording edit W2.
- **14 unpinned citations.** 13 have a decision in the script's `DECISIONS` table, with its reason; the 14th is
  rewritten by W1.
- **Two wording edits.** These sentences name Reading A as a document:
  - **W1** (l.1147): "which was the reading of the earlier drafts of [ReadingA]" becomes "the fibre's own Krein
    form", citing fg's Thm 4.5.
  - **W2** (l.1751): "Reading A states the theorem for general cutoffs" becomes "The theorem is stated for general
    cutoffs in [SpectralLock, Thm. 4.3]".
- **Bibliography.** `\bibitem{ReadingA}` is replaced, in place, by the three new items. RS's bibliography is not in
  citation order, so nothing else moves.
- **Tested on a scratch copy only.** `python tools/rs_repoint.py --apply IN OUT` writes a re-pointed copy. That copy
  compiles at 41 pp, as the draft does, with no undefined citations and no `ReadingA` left.

**Decisions (22 Oct).** The author approved:

1. the two wording edits W1 and W2, as drafted;
2. #01 (l.121), which cites all three documents as "the detailed record of the programme";
3. #43 (l.2370), which cites fg and lock for the declared inputs.

The author also asked not to apply the plan yet. The plan file and the script mark these approvals.

Still to note: [Finite], the Cartan paper, is left as it is. RS's M2 (public companions) now covers fg, lock and record
as well.

Apply only when the split documents' numbering is final, and when the posting order is settled: RS can cite them only
once they are public or citable.

## 8. Left for the cleanup pass (READINESS.md, Reading A M2–M13 and SHOULDs)

**Already settled by the split:**

- M1: the role is now decided, and the re-pointing is planned;
- M12: three abstracts, with the inventory printed once (fg §1.4);
- M13: the generic material is in the record, under the 7 Oct screen;
- the LLM statement of M2.

**fg:** done on 22 Oct; see §9. What it leaves is listed there.

**lock:** done on 22 Oct; see §10. The original list:

- M2, the AI-workflow narrative: now A.4–A.5 (old A.25–A.26).
- M4, Peccei–Quinn and strong CP: §4.1.
- M5: align Thm 4.3 with RS's admissible class.
- M6, the lock extensions: "The theorem has not been extended to curvature and \(a_6\) terms or to non-constant
  (Wilson-line) backgrounds", in §4.5 just before Rem 4.4.
- From the SHOULDs: strict K2 and the cone scope.
- New with the split:
  - four references to the record's eq. (8), the independent potential, which a journal paper should not lean on;
  - "of (8) of [DynamicsRecord]" at the end of §4.5;
  - "re-run for this revision" in A.4.

**record:** done on 23 Oct; see §11. The original question: it is dated 28 Sep by design, so do its revision
language, capitalised verdicts, the Gate 538 sentence (§8.2) and B.7 "Revision provenance" stay, as a record would
keep them, or go? §11 trims them (decision R1: the default, which the author kept on 24 Oct).

**All three:**

- M11: the App. A preambles name private script paths. fg's now names only "the accompanying archive", with the
  marker F1 (§9). The plan for that archive is `ARCHIVE_PLAN.txt`.
- Old A.18: fg's A.13 now keeps only what fg uses; the record's A.6 keeps the whole entry.
- The date lines read "Draft, 22 October 2026".

## 9. Cleanup pass: fg (22 October)

**How it is applied.**

- `tools/cleanup_fg.py` holds 88 exact-match edits and the 16 bibitems they need. `split.py` applies them after the
  split; `--no-clean` gives the bare split.
- The fg new text is edited in place: the abstract (`new_text/fg_front.tex`), the introduction's tail
  (`new_text/fg_intro_tail.tex`) and `\InputConventions` (in `split.py`).
- Every edit is in `tools/split_log.txt`, tagged `[clean]`.

**Result.**

- fg is 29 pp. Its log has no undefined references or citations, no overfull boxes, 4 underfull boxes (7 before)
  and no warnings. The abstract has 1,529 characters.
- Every label number is unchanged (`tools/label_map_after_fg_cleanup.txt` equals `tools/label_map.txt`). The
  restatement's re-pointing plan therefore stands as approved.
- Thm 5.3's novelty statement is a plain paragraph after its proof, not a numbered remark, so nothing is renumbered.

**What was done, by readiness item.**

- **M3, revision history.**
  - Removed from §1.2, §4 (nine places), §5 (two), §6, §7 and App. A.
  - "Repaired" becomes "the composition (J₋, γ_F)".
  - App. A loses its run histories, sha256 prefixes, "Job 1" and the verdict labels. The protocol files are still
    named, as "frozen before the computation".
- **M7, Euclideanisation scope.** The ultralocal scope (the flip of the trace, one contour for every momentum) is
  stated in the abstract, §1.1, §2.2 (its opening and Rem 2.2), §5.5 and §7. Rem 2.2 adds that convergence alone does
  not single the trace flip out (Prop 2.3 restricts the choice).
- **M8, advocacy.** Both sentences (§1.2 and §4.5) now state the type match in the separated reading: the bidoublet
  is Clifford multiplication by the four directions of V₋, which are directions of the internal bundle, not metric
  modes.
- **M9, companions.**
  - [Kinematic] is gone. The inertia now points to the proof of Prop 2.1 and DeWitt; the branching to Prop 2.5 and
    Austermann.
  - §6.4's unsourced claim about earlier family-count attempts is dropped.
  - [Finite] is kept (decision F2).
- **M10, Gate 538.** The "naturality bound … untouched" clause in Rem 2.2 is dropped. The Gate 538 sentence had already
  gone from §1.4.
- **M11, evidence.** The App. A preamble names only "the accompanying archive", with an AUTHOR TO DECIDE marker (F1;
  plan in `ARCHIVE_PLAN.txt`).
- **M12, inventory.** It is printed once, in §1.4; §3.6 points to it.
- **S1, λ.** The value is characterised, not derived. Rem 2.2 gives the premise and cites GM: Thm 3.2 for the
  null-gauge-mode characterisation, Sec. 10 for the absence of on-shell consequences. §1.1 says which parts use the
  value (the observer's Euclideanisation and what is built on it) and which use only the inertia (6,4).
- **S8, §7's named results.**
  - Now cited: Coleman–Mandula; Jacobson–Mattingly, GW170817 and Oost–Mukohyama–Wang for the aether bound.
  - The size of the violation, and the escape c₃ = −c₁, are cited to the restatement.
  - The soldering clause is scoped to the identified reading.
  - "As recorded earlier" now points to the record's closed-route list.
- **S9, prior art.**
  - Eight new references, each verified (`tools/prior_art_bibitems.txt`): Krajewski; Paschke–Sitarz;
    D'Andrea–Kurkov–Lizzi; Devastato–Farnsworth–Lizzi–Martinetti; Martinetti–Singh; Bochniak–Sitarz; Aydemir et al.,
    whose id is corrected to arXiv:1509.01606; and Baez–Huerta.
  - Now also cited: Connes 1995 and 2006, Chamseddine–Connes 2008 and Cartan.
  - §5 is retitled "Compatible complex structures and the Standard Model stabiliser".
  - Thm 5.3 is presented as the Spin(6,4) form of the Spin(10) fact that the Standard Model group is the intersection
    of SU(5) and Pati–Salam (Baez–Huerta, Thm 9).
- **S10, "reading A".**
  - Assumption 1.1 is now "Finite fibre".
  - The data are named (J₊, χ₋) and (J₋, γ_F); "the fibre's own Krein form" is defined in §4.1.
  - §4.5 is retitled "The composition adopted", Thm 4.6 "The composition with (J₋, γ_F)", and Rem 4.7 "Relation to the
    standard Lorentzian form".
- **New with the split.**
  - §7 now opens on its own: it defines the two readings and cites the lock's §4.4 only for its premise.
  - §1.4 gains the Kaluza–Klein qualifier: healthy kinetic terms need the majorant's Riemannian metric, not the (5,3)
    class (cited to the restatement).

**Decisions for you.**

- **F1.** The public evidence archive (readiness decision 1), to be cited in App. A's preamble. The plan for it, shared
  by the three documents, is `ARCHIVE_PLAN.txt` (24 Oct): it lists every file the appendices name and the decisions
  D1–D14 a Zenodo deposit needs.
  - **Decided 24 Oct** (the author took the plan's recommendations): one curated deposit of 655 files (about 44 MB)
    with the scripts' data files and Reading A. Every file is kept unchanged under its name, with a run recipe in
    the README; logs are published as recorded; CC BY 4.0. The DOI is reserved before the papers cite it, and the
    deposit is published after they are posted.
  - **Decided 24 Oct, D2** (by the author): the restatement's evidence joins this deposit. Its App. B and its 12
    research-record bibitems give 559 files, 369 of them new (52.7 MB), so the deposit is 1,024 files (96.7 MB), all
    committed and unmodified at b636e76. The plan's section 10 lists them. The archive's root now stands for the
    repository's (`restatement_paper/` and `gauge_metric_paper/` sit beside `spectral_route_2026-09/`). The survey
    also corrected D5 (the two FVS derivations need no PYTHONPATH) and extended the README's run recipe: five LD
    scripts need `scripts/` on PYTHONPATH, and Tests DIP, BAU and BAU-L (with D14 also BAU-E, BAU-S and BAU-D) stop
    at K0 unless the packages are installed in `scripts/_deps`. (Corrected the same day: Tests S, S-nu and S-nu-T
    check the versions only.)
  - **Decided 24 Oct, D14** (by the author, option (b)): the 71 scripts and outputs that the restatement's
    protocols name join, with the 4 data files their code names and 5 logs of their scripts that no protocol
    names; they import nothing new. 80 files (114.5 MB), so the deposit is 1,104 files (211.2 MB), all committed and
    unmodified at b636e76. The plan's section 11 lists them.
  - **Decided 24 Oct, the restatement's App. B text for D14** (by the author: "Take the A24 and A29 edits too,
    alongside the A25 sentence"): the plan's section 7 holds the sentence for A25 (each protocol names its scripts,
    records and logs, which are in `scripts/` and `results/`). It also holds the A24 edit (Test DIP's four scripts
    are in `scripts/`, with their logs in `results/`) and the A29 edit ("with their logs and records in"). None of
    them is applied to the restatement yet; they go in with its other archive edits once the DOI exists.
  - **Still open:** D13 (the lock's `results/audit_*` glob), D12's eighth rerun (one of the restatement's frozen
    protocols, for example Test BAU's controls; recommended), D11's timing if the restatement is posted before the
    three, the optional split tooling, the ORCID, and whether the record's A.9 and A.12–A.14 mention NumPy 2.3.5.
    The plan's section 8 lists what remains before the deposit can be built.
- **F2.** [Finite], the Cartan paper, is cited three times (§2.1, the remark after Prop 2.6, §3.5): post it before fg,
  or drop the three citations.
- **F3.** The new names: "Finite fibre", "the fibre's own Krein form χ₋", "the composition (J₋, γ_F)".
- **F4.** fg now cites GM (Thm 3.2 and Sec. 10) and the restatement (§1.4 and §7). That suits posting GM first. If
  fg goes out before the restatement, those two citations stay "in preparation".

**Not done for fg** (as of the first pass; see the referee fixes below):

- the short NCG background paragraph the reviewer noted (axioms, KO table, order zero and one);
- C1, App. A as tables;
- C5, renaming the source files;
- an independent referee read of the cleaned text.

**Referee read and fixes (22 October).**

- **The read.** An independent referee read the cleaned fg: `working/REFEREE_fg_2026-10-22.txt`.
  - Verdict: close, but not ready.
  - 4 MUST, 14 SHOULD and about 20 COULD items.
  - All 88 edits are logged; no unlogged change to the text.
- **Applied at the author's request** ("M1, M2, M4 and S1–S9, S11–S13"), with the referee's replacement text unless
  noted. `cleanup_fg.py` now holds 98 edits (96 since 24 Oct: its two label edits moved to split.py's PRE list; §11).
  - **M1:** §2.1's "identifies the physical choice" is scoped. §2.2's opening sentence is shortened so that it doesn't
    repeat it.
  - **M2, the bidoublet.** The Lorentzian Dirac block is the twisted form, χ₋D_dir = −iΓ(y)γ_F, and the bidoublet
    part of the menu is spanned by Γ(V₋) and its twisted partners (Prop 4.9(iii)). §1.2 and §4.5 now say so. §1.2
    names the datum (J₊, χ₋) whose menu contains Γ(V). §6.1's matching sentence is aligned: the adopted menu
    contains χ₊Γ(v), not Γ(v).
  - **M4:** the TeX comment is removed. F1 stays recorded here.
  - **S1:** "the same contour at every momentum", in §1.1 and Rem 2.2.
  - **S2:** "in the minimal gauge" and "for a fixed contour prescription" restored in Rem 2.2.
  - **S3:** §1.1 lists both uses of λ = −1/2 (the observer constructions, with Props 2.3, 4.9(i) and 5.6, and the
    null four-plane of §5.4); §1.4 states the value as an input. Two labels were added, `sec:object` and
    `sec:unframed`; no number moves.
  - **S4:** the Thm 5.3 paragraph is "at the Lie-algebra level", names ν^c, and refers to the anti-Hermitian
    unimodular part of the equalizer.
  - **S5:** the "fermionic counterpart" sentence and the Connes–Lott degeneracy claim are cut. One sentence now cites
    Elsner and the record's closed-route list.
  - **S6:** the "gravitational half / Higgs half" sentence is deleted.
  - **S7:** the aether sentence now gives a factor between about 10⁶ and 10¹⁰, and the escape needs c₃ = −c₁
    imposed and a further declared coefficient.
  - **S8:** GHP's prescription is called the ultralocal Euclideanisation; the two §4 places say "the observer
    polarisation of Proposition 2.1".
  - **S9:**
    - §1.2 is retitled "The framework and the finite-fibre assumption".
    - J₊ is named in the tachyon sentences of §1.2, §4.3 and §7 (the §7 one added for consistency).
    - The abstract keeps "Composed with Lorentzian spacetime" and adds "with the real structure of KO-dimension six".
  - **S11:** a background paragraph in §1.2 gives the real even finite spectral triple, the KO signs and their table,
    order zero and one, the inner fluctuations and unimodularity. The referee gave no text, so this is new; the
    tuple was left out of its first line to avoid an overfull box.
  - **S12:**
    - [Finite] reads "in preparation".
    - AustermannNoGo keeps "including the note on Siegel isotropy", which Rem 2.2 cites.
    - BIB_FIX replacements are now logged (`[bibfix]`).
  - **S13:**
    - "four independent reasons" becomes "four reasons".
    - The soldering clause gains the referee's argument: so(6)⊕so(4) is maximal in so(6,4) and does not contain the
      Lorentz image. The referee offered this "if that is the intended argument": please confirm it.
- **Result.**
  - fg is 29 pp, with no warnings, no undefined references and no overfull boxes; 4 underfull. The abstract has
    1,573 characters.
  - Every Reading A label number is unchanged. The restatement's re-pointing plan regenerates identically.
- **Left.**
  - M3: freeze the cross-paper references, and settle the posting order. (The freezing tool is written; §12.)
  - S10: App. A file names and the directory name; this goes with F1. Settled on 24 Oct by the archive plan's D4:
    the names and the directory are kept, and the archive's README explains them.
  - S14: a contact address and a data-availability statement; your call.
  - F1–F4.
  - The COULD items C1–C19.
  - Outside fg: the restatement draft uses the same ambiguous "one contour for every momentum" (RS l.564–566).

**Next:** the lock paper (the items under **lock** in §8, plus its own "reading A" and "repaired" wording), then the
record.

## 10. Cleanup pass: lock (22 October)

**How it is applied.**

- `tools/cleanup_lock.py` holds 48 exact-match edits and the bibitems they need. `split.py` applies it after the fg
  pass.
- The lock's new text is edited in place: the abstract, the introduction and the conclusion now say "admissible
  cutoff".
- Every edit is in `tools/split_log.txt`, tagged `[clean] lock`.

**Result.**

- The lock is 20 pp. Its log has no undefined references or citations, no overfull boxes, 11 underfull boxes (as
  before) and no warnings.
- Its abstract has 1,912 characters, close to arXiv's 1,920 limit.
- No label number moved, so the restatement's pins into the lock (Props 3.1–3.3, Secs 4.1–4.6, Thm 4.3, Rems
  4.4–4.5, A.6–A.7) and its re-pointing plan are unchanged.

**What was done, by readiness item** (restatement numbers are those of its 22 Oct draft).

- **M5, the lock theorem.**
  - Theorem 4.3 now takes cutoffs of either sign with ∫(1+u)|f| < ∞. The identity (4.3) holds for all of them.
  - π_f is called the gauge form factor only for admissible cutoffs: superpositions of exponentials, as defined in
    the restatement's Sec. 7.2 and proved there in its Lemma 7.4.
  - The ghost conclusion, §4.3's "no cutoff function …", the abstract, the introduction and the conclusion all say
    "admissible".
- **M6, extensions.** The "not extended … the one place where a preference could still arise" sentences now match the
  restatement's Rem 7.6.
  - For completely monotone cutoffs the lock holds on curved and compact backgrounds whose gauge field acts trivially
    on the right-handed slots.
  - It holds class by class on flat Pati–Salam backgrounds with a parallel D_F.
  - Non-flat gauge backgrounds in the broken directions remain open.
- **M4, Peccei–Quinn and strong CP.** §4.1 now says the axion argument is a one-family statement: three generic
  families break PQ explicitly, as in the restatement's Sec. 7.4, and the doublet splitting stays an input. It adds
  that strong CP is not solved: the parity-allowed mixing with the (15,2,2) gives θ̄ = O(1), a declared input.
- **S4, strict K2 and the cone.**
  - §3.3 states that, with the global form of the restatement's Sec. 6.2 taken for every field, the precursor X (a
    boson in 4⊗2_R) is excluded as an elementary field. The linear field is then the arena, and the cone results
    assume an elementary or protected precursor.
  - §4.2's "the linear model's instability was an artefact" now reads "does not occur on the cone, which needs an
    elementary or protected precursor".
- **S2, the Q9 paragraph (§4.5).** It now adds three things:
  - at tree level on the linear field the orientation is free;
  - with the up-type doublet tuned light, that doublet's own vacuum is deeper than the Standard Model one for every
    c₂ > c₁ > 0;
  - the one-loop claim is untested on the linear field.
  The depth result is cited to the su(16) note as a new research-note bibitem [ExchangeCheck] (decision L1 below).
- **S8, Michel.** Michel's maximal-isotropy criterion is now cited.
- **New with the split.**
  - The four references to the record's eq. (8) now cite the record's Section 5 (the independently chosen effective
    potential), so the lock no longer leans on a record equation. The double "of" is gone.
  - "Reading A" and "repaired" are renamed as in fg: (J₊, χ₋), "the fibre's own Krein form", (J₋, γ_F).
  - §4.4's premise now points to fg's reading decision.
- **M3, revision language and labels.**
  - Gone: "two corrections to its earlier statement", "has now been computed", "its label is that the lock holds",
    "The decision is FAIL …", "the boundary line is closed", and "verdict" twice.
  - The twist sentence "read but not re-run" now says "not re-derived here".
- **M2 and M11, App. A.**
  - The preamble names only "the accompanying archive" and says that failed runs and their corrections are kept with
    the scripts.
  - A.1–A.7 lose the agent, orchestrator and referee narrative, the run histories, the sha256 prefix, "Job 2", the
    "LOCK HOLDS" and "inconclusive" labels and "non-canonical".
  - Every number is kept, and so is every real limitation or deviation:
    - A.3's Galerkin scheme replaced the pre-registered collocation scheme;
    - A.4's checks were not pre-registered;
    - A.5's Galerkin report is incomplete, and its separate final review was not completed;
    - A.6's first protocol is inconclusive as frozen, and a second frozen protocol repeats the scan.
- **Bibliography.** Four items were checked in the background on 22 Oct (`tools/lock_bibitems.txt`: five bibitems
  covering six papers, all verified).
  - Michel's criterion now cites Michel–Radicati 1971 (the origin) and Michel 1980 (the general statement). Both are
    statements about extrema on strata, which the text calls a criterion, not a theorem.
  - CCvSPert gains its journal, J. Geom. Phys. 73 (2013) 222.
  - TwistSurvey is corrected: the second paper is by Martinetti and Zanchettin, "Twisted spectral triples without the
    first-order condition", an unpublished preprint.
  - Karimi is unpublished and stays an arXiv item; its author name matches the restatement.
  - These replacements are logged as `[bibfix]`.

**Decisions for you.**

- **L1.** The su(16) depth result is cited to a new research-note bibitem dated 21 Oct. Keep it, which adds an item to
  the evidence archive of F1 (`ARCHIVE_PLAN.txt`); or cut the sentence to its scope ("the one-loop claim is untested on the linear field").
- **L2.** The lock cites [Finite] twice (the maximality premise in §4.1): same decision as F2.
- **L3.** App. A file names still carry "referee", "orchestrator", "job2" and "run1/run2/run3", as in fg (S10). This
  goes with F1. Settled on 24 Oct by the archive plan's D4: the names are kept, and the archive's README explains
  them.

**Not done for the lock** (as of the first pass; see the referee fixes below):

- an independent referee read;
- the record cleanup (§8, **record**).

**Referee read and fixes (22 October).**

- **The read.** An independent referee read the cleaned lock: `working/REFEREE_lock_2026-10-22.txt`.
  - Verdict: faithful and fully logged (a reconstruction from Reading A plus the logged edits reproduces the files
    exactly), but not ready.
  - 6 MUST, 12 SHOULD and 14 COULD items.
- **Applied at the author's request** ("M2–M5 and its SHOULD items"), with the referee's replacement text unless
  noted. `cleanup_lock.py` now holds 75 edits.
  - **M2:**
    - §2's last bullet is rewritten: in Sections 3–4, D_F is the Euclidean operator D_E (written D_E(φ,H)), not
      χ₊D_L, whose square is −D_E²; J = J_F = J₊ and H_F = S; "the fibre's own Krein form" is glossed.
    - Δ ("those of the precursor X") and Σ (the field of CCvS that separates lepton from quark Dirac masses, as in RS
      Rem 8.8) are defined at first use.
  - **M3:** Prop 3.3 now holds "below the cutoff", strictly decreasing only while an eigenvalue lies inside the
    support (as RS Prop 7.2). Also changed: "No positive cutoff function", and "for a positive cutoff" in the abstract
    and the introduction.
  - **M4:** the extension paragraph now states RS Rem 7.6 (i) and (ii) with the cross-class caveat and RS Prop 8.9
    (no Higgs zero mode), attributed to RS.
  - **M5:** "sixteen of forty random cutoffs (thirty-four of them sign-changing)", in §4.5 and A.4.
  - **S1:** "admissible" in the two remaining §4.5 sentences, and RS's full admissible definition in Thm 4.3.
  - **S2:** Remark 4.4's φ vanishes to second order at t = 0, so g_θ meets the theorem's hypothesis, with the
    proper-time argument named.
  - **S3:** the Q9 depth sentence carries the mass-tuning class (SU(2)_L×SU(2)_R-invariant tree masses) and cites the
    note's §3.4. The bibitem has the note's own title.
  - **S4:** "Maximal isotropy read as a selection rule (the Michel–Radicati conjecture; what [MR, M80] prove is that
    every invariant function has extrema on the strata of maximal little group)".
  - **S5:** the record's "q" and "η‖S‖²" are replaced by the single-trace quartic and "a positive orientation term on
    the sextet part P₆H".
  - **S6:** the dangling split references are fixed:
    - "the independent EFT" now cites record Sec. 5;
    - "the independent ambient-field treatment" becomes "on the linear field … record Sec. 2";
    - the charged-graviton obstruction now cites fg §7;
    - "the companion paper's" becomes "of [Finite]";
    - "the identified reading" is glossed.
  - **S7:** §3.3 is retitled "Quantum diagnostics on the fluctuation image".
  - **S8:** the lock's main.tex no longer carries the unused inventory macros (split.py).
  - **S9:** "A physical outside phase at a boundary does not select the Standard Model vacuum either", in the abstract,
    the introduction and the conclusion. The abstract is trimmed as the referee proposed, to 1,913 characters.
  - **S10:** the Scope paragraph no longer cites BBB for the missing Lorentzian action. It says one is not
    established in general and that Dang–Wrochna define one on scattering spaces, as used in Remark 4.4.
  - **S11:** citations added:
    - the spectral action principle (Chamseddine–Connes 1997);
    - Marshall–Olkin–Arnold (Karamata, Schur convexity);
    - Gorenflo–Vessella (Abel transform);
    - Barvinsky–Vilkovisky and Peskin–Schroeder (proper-time kernel);
    - Vassilevich (a_4, a_6);
    - Beneventano–Gilkey–Kirsten–Santangelo (chiral bag).
    The four in the middle are copied from RS. The other three were verified on 22 Oct (`tools/lock_bibitems_2.txt`,
    3 of 3). Vassilevich's eq. (4.29) gives the a_6 term as 30/360 = 1/12 of tr(EΩ²), as the lock states. The
    chiral-bag paper is cited for the boundary condition (strong ellipticity), not for boundary coefficients.
  - **S12:** "within the truncation" in §4.1's soft-penalty sentence; "a saddle of the truncated potential, the
    setting of the claim in [CCvS2013]".
- **Result.**
  - The lock is 21 pp, with no warnings, no undefined references and no overfull boxes; 12 underfull boxes, all in
    App. A.
  - Every Reading A label number is unchanged, and the restatement's re-pointing plan regenerates identically.
- **Left.**
  - M1, the overlap with RS (readiness decision 5).
  - M6, freezing the references. (The freezing tool is written; §12.)
  - L1–L3.
  - The COULD items C1–C14.

## 11. Cleanup pass: record (23 October)

**How it is applied.**

- `tools/cleanup_record.py` holds 139 exact-match edits and six bibitems: 128 and five in the first pass, 134 after
  the referee fixes, 139 after C1, C4 and C5. `split.py` applies it after the fg and lock passes.
- The record's new text is edited in place: the abstract (`new_text/record_front.tex`) and §1
  (`new_text/record_intro.tex`).
- The record's `main.tex` no longer defines Reading A's inventory macros: the cleanup writes §8.2's inventory out in
  full, with the changes below. The bare split (`--no-clean`, or `--no-clean=record`) keeps the macros.
- Every edit is in `tools/split_log.txt`, tagged `[clean] record`.

**The default taken (decision R1, kept by the author on 24 Oct).** The record keeps its date, "content as of 28 September 2026", and every result,
number, limitation and declared deviation. Its revision history, capitalised verdicts, Gate 538 sentence and B.7 go,
as in fg and the lock (readiness M3, M10). To keep the history as Reading A had it, delete the M3 edits from
`cleanup_record.py`; nothing else depends on them.

**Result.**

- The record is 38 pp, with no warnings, no undefined references or citations and no overfull boxes; 14 underfull
  boxes (30 before). The abstract has 1,540 characters.
- Every label number is unchanged (`tools/label_map_after_record.txt` is byte-identical to
  `label_map_after_lock_ref.txt`), and the restatement's re-pointing plan regenerates identically.
- Its bibliography has 40 items (32 as split): CC1997, DangWrochna, Elsner, TwistSurvey and the five new items are
  added, and BBB is no longer cited.

**What was done, by readiness item.**

- **M3, revision history and labels.**
  - Gone: "historical" (five times), "of the earlier revisions", "pass VIII" in the text, "corrected" in three
    headings, "This supersedes the claim …", "the original charged-scalar problem", and "No result is promoted to the
    canonical programme by this manuscript revision".
  - §8.3, "Failures and superseded conclusions", is now "Negative results and limits". Each paragraph states what
    holds, without revision dates. All of them are kept: the tachyonic shells of the composition (J₊, χ₋); the 56
    negative directions as a statement about the truncation; the cone that selects no vacuum; order one needing the
    photon condition; the double trace that is not enough; the eleven flavour cases that pass the meson screens only
    when parts of the amplitude are omitted; and the Test M record.
  - The capitalised verdicts are gone from §8.2, §8.3 and App. A: NO CHIRAL MATTER, GEOMETRIC HIGGS OBSTRUCTED, DEAD,
    FAIL, INCONCLUSIVE, WEAKENED, CONTROL SUB-PLANCKIAN, OUTSIDE CONTROL, UNSTABLE, PASS-SHARP, TARGET, BROKEN and
    LEAD CLOSED. Where a sentence needs the outcome, it is said in words ("which fails", "undecided", "no fit").
  - The names Test M, Test LD and Test A stay: the restatement uses them (its App. A).
  - App. A loses the sha256 prefixes and the run histories that changed nothing. The declared deviations stay: A.9's
    first run outside the adapted gauge; A.11's NumPy; A.13's tolerance class (restored by the referee fixes, below);
    A.15's dense-output fix; A.16's mode found before freezing;
    A.17's four fixes, failed guess paths and landings; A.18's row evaluated before freezing. "Frozen protocol" is
    defined once, in the preamble. A.6, Reading A's A.18 in full, gets fg's A.13 edits and keeps the record's checks.
  - App. B: the preamble is rewritten (what it covers, what the passes III–VIII are, which kaon rates are not used,
    that the scripts were not re-run). B.7 "Revision provenance" is deleted, and so are the run histories.
- **M10, Gate 538:** the sentence is deleted from §8.2.
- **M11, evidence:** the App. A and App. B preambles name only "the accompanying archive" (F1; plan in
  `ARCHIVE_PLAN.txt`).
- **M4, Peccei–Quinn and strong CP:** the inventory and input 3 are one-family statements, with the restatement's
  Sec. 7.4. Strong CP follows the input list: θ̄ = O(1), a further declared input, as in the lock. Test DIP is dated
  28 Sep, so this is within the record's date.
- **M5, the lock theorem:** "admissible cutoff" where the record cites Theorem 4.3 of the lock (§5.3, §8.1, §8.2,
  §8.4). §8.1's summary of the lock's Props 3.3 and 4.2 now uses the lock's wording: "for a positive cutoff",
  "non-increasing along every ray", "a rank-one spectrum".
- **M6, the lock's extensions:** §8.4 now lists as open only non-flat gauge backgrounds in the broken directions,
  beyond quadratic order. The curved and flat-holonomy extensions, made on 24–26 Sep and so within the record's
  date, point to the lock's §4.5.
- **S3, S4, S5, S7 (later results):** pointers, not rewrites. A new paragraph in §1 lists what was examined later and
  where the restatement records it: the predictions and further completions (its App. A), Michel's criterion and the
  superselection form (Rem. 8.11), the global form under which the EFT fields are admissible and the precursor is
  not (Sec. 6.2), the (5,3) Kaluza–Klein sign (Sec. 9), and that the dynamics must be declared (Sec. 10). The body
  is not updated, so the record keeps its date.
- **Names, as in fg:** (J₊, χ₋), (J₋, γ_F) and "the finite-fibre assumption". Reading A's Yukawa block is "a
  one-family Yukawa block in the menu of (J₊, χ₋)" (fg Prop 4.9(iii)).
- **As in the lock (its referee's S10 and S11):** the Lorentzian-action sentence cites Dang–Wrochna, not BBB, and the
  spectral action principle (CC1997) is cited.
- **Named results without citations (readiness, prior art):** Elsner and TwistSurvey are now cited, and five new
  items: grand symmetry (Devastato–Lizzi–Martinetti), the entropy cutoff (Chamseddine–Connes–van Suijlekom), the
  most-attractive channel (Raby–Dimopoulos–Susskind), monopole overclosure (Preskill), and K(E10)
  (Damour–Kleinschmidt–Nicolai). Asymptotic safety was left uncited; the referee fixes cite it (below).
  - The five were checked on 23 Oct against arXiv, INSPIRE and Crossref (`tools/record_bibitems.txt`, 5 of 5, as
    given; DKN's title now typesets E₁₀).
  - The record's f₀ = ln 2 is confirmed: the entropy function has h(0) = log 2 at the start of the paper's Sec. 4,
    which the record now cites.
  - Raby–Dimopoulos–Susskind is the usual citation for the most-attractive channel, which Cornwall first formulated.
    Their paper could not be read, so that attribution rests on secondary sources.
  - Mouhot's entry is corrected in BIB_FIX: the file is Chapter 2 of the Cambridge course notes (2014), with
    Theorem 4.1 and Sec. 4.2; its link text said "chapter 22".
- **The LLM statement** says "this record" and names both appendices.

**Decisions.** R1 and R2 were decided by the author on 24 Oct ("Keep both defaults, R1 and R2, as the record referee
recommends"), after the referee read below.

- **R1, kept:** trim the revision history and keep the date. The alternative was to keep §8.3 and B.7 as Reading A
  had them.
- **R2, kept:** the pointer paragraph in §1, with the restatement's literal numbers. The alternative was to cut it
  back to "Later tests of the declared construction are recorded with the restatement". `freeze.py` checks its numbers
  against the restatement's `.aux` (§12).
- F1 applies here too: App. A and App. B name the archive's files, including run numbers (as L3). See
  `ARCHIVE_PLAN.txt`.

**Referee read and fixes (23–24 October).**

- **The read.** An independent referee read the cleaned record: `working/REFEREE_record_2026-10-23.txt`.
  - Verdict: close, but not yet fit to post.
  - 3 MUST, 9 SHOULD and 21 COULD items.
  - Faithful: the 128 logged edits, replayed on the bare split, reproduce the record byte for byte. The one exception
    of substance was A.13 (M1).
- **Applied at the author's request** ("M1 and its SHOULD items S1–S9"), with the referee's replacement text unless
  noted. `cleanup_record.py` now holds 134 edits and six bibitems.
  - **M1:** A.13's declared deviation is restored. The script as frozen tested three finite-difference quantities
    against the algebraic tolerance and so reported the hybrid inconsistent; the second run applies the protocol's
    finite-difference tolerance, with identical numbers. The first pass had dropped this, against this section's own
    claim.
  - **S1:** §1's (5,3) item now says that the reduction of §8 needs the majorant, because on the (5,3) class the
    Killing vectors of S³ have negative norm (restatement Sec. 9). "The finding that" is added so that the list reads.
  - **S2:** "the eleven that pass the meson screens only when …", in §8.3 and in this section.
  - **S3:** the openings of §4 and §5 cite fg instead of "above". §8.1's mathematical core is "proved in [FG] (the
    correlated image in [SpectralLock])", and its certificates are "in App. A of [FG] and of [SpectralLock] and in
    A.6". The lock is added to the referee's text: the correlated image is the lock's Prop 3.1.
  - **S4:**
    - "Admissible cutoff" is glossed at first use, in §5.3: a superposition of decaying exponentials, the class for
      which the lock theorem identifies its kernel π_f with the gauge form factor. ("That theorem" replaces a second
      citation of it in the same sentence.)
    - §8.4's sentence on fermion-induced trace functionals is scoped to admissible cutoffs.
    - In §8.3, "one admissible action" is now "one candidate bosonic action".
  - **S5:** readiness M13's "progress" sentence is replaced. The effective-action branch selects the vacuum at the
    price of further choices, and takes from the fibre only what every left–right-symmetric Pati–Salam model has.
  - **S6:** §8.4's parenthetical gives the lock's extensions with their conditions and the cross-class caveat.
  - **S7:** the closed-route list points to `notes/missing_ingredients_2026-09-22/SYNTHESIS.md` in the archive.
    Asymptotic safety now cites Held–Kwapisz–Sartore (checked on 24 Oct against INSPIRE and Crossref, and added to
    `tools/record_bibitems.txt`), as the synthesis note does.
  - **S8, tooling:**
    - `split.py --no-clean` runs again. The labels `sec:object` and `sec:unframed` moved from `cleanup_fg.py` to
      split.py's PRE list; they are labels only, and fg's files are byte-identical. A skipped pass still adds its
      bibitems, since the lock's introduction cites CC1997.
    - `--no-clean=fg,record` skips only the passes named. The record keeps Reading A's inventory macros only when its
      own pass is skipped.
    - `--dry-run` writes its log to the temporary directory and leaves the repository untouched.
    - `cleanup_fg.py` now holds 96 edits.
  - **S9:** A.11 states its outcome ("weakened, not closed: it fits the data only with a free ratio of order one"),
    with its two ratios the same way round as in §8.2.
- **Result.**
  - The record is 39 pp, with no warnings, no undefined references or citations and no overfull boxes; 14 underfull
    boxes. The abstract is unchanged, at 1,540 characters. Its bibliography has 41 items.
  - fg and the lock are byte-identical to their state before these fixes.
  - Every label number is unchanged (`tools/label_map_after_record_ref.txt`), and the restatement's re-pointing plan
    regenerates identically.
- **Left.**
  - M2: freezing the cross-paper references, in all three documents, and the posting order. The referee proposes GM
    and RS first, then fg, the lock and the record on one day. (The freezing tool is written; §12.)
  - M3: the evidence archive (F1; plan in `ARCHIVE_PLAN.txt`, its recommendations taken on 24 Oct). The referee's
    suggestion to put the committed Reading A in it is decided (the plan's D3).
  - R1 and R2 are decided: both defaults kept (24 Oct). Of the referee's accompanying suggestions, C1, C4 and C5 are
    applied (below). Reading A goes into the archive (`ARCHIVE_PLAN.txt`, D3, decided 24 Oct); the sentence in §1
    saying so waits for the archive's DOI (the plan's section 7).
  - The other COULD items: C2, C3 and C6–C21. C15 notes that the R1 alternative was not a clean deletion of the M3
    edits, since some of them also carry fg's names.
  - The restatement's numbers in §1, §8.2 and A.15 are literal (its 22 Oct draft); recheck them if the restatement is
    renumbered.

**C1, C4 and C5, the suggestions attached to R1 and R2 (24 October).** Applied at the author's request, with the
referee's text unless noted.

- **C1:** A.18 names its outcome: the composite vectors of the majorant cannot be the Pati–Salam gauge fields.
- **C4, terms a reader cannot resolve:**
  - "the restatement" in §1 is now "the companion paper [Restatement]", twice.
  - "the precursor \(X\) of the composite cone of [SpectralLock, Sec. 3.1]". "(its Section 6.2)" moves next to "the
    global form of the gauge group", so that "its" cannot be read as the lock's.
  - "The identified reading" in A.10 now points to fg §7.
  - "The observer's majorant" in §8.2 points to fg §7 and to the positive form Q_E of the record's Prop. 4.1. fg
    never defines "majorant", so the Q_E gloss is added to the referee's pointer. §1's use of the term (from S1) gets
    the same gloss.
  - "The canonical mass accommodation" and "the canonical remedy" are now "the singlet accommodation of [CC2012]", in
    §2.3, §2.4 and §8.1; the abstract says "of Chamseddine and Connes". §8.1's "that full remedy" is now "that
    accommodation in full".
  - "The independent ambient scalar space" of §2.1 adds "the linear field of [SpectralLock]".
- **C5:** §1 says "maximal isotropy read as a selection rule (Michel)", as the lock does.
- **Result.**
  - 39 pp, with no warnings, no undefined references or citations and no overfull boxes; 14 underfull boxes. The
    abstract has 1,559 characters.
  - Label numbers are unchanged, the restatement's plan regenerates identically, and fg and the lock are unchanged.
  - `freeze.py`, rerun, passes every check; the record now freezes 59 references, three of them the new pointers.

## 12. Freezing for posting (24 October)

**How it is applied.**

- `python tools/freeze.py`, run after `split.py` and `build.py`, writes `frozen/fg/`, `frozen/lock/` and
  `frozen/record/`. It builds each copy alone and writes `frozen/FREEZE_REPORT.txt`. It exits with status 1 if a
  check fails.
- Each `\ref{FG-…}`, `\ref{LK-…}` and `\ref{RC-…}` becomes the number it prints, read from the sibling builds'
  `main.aux`. The one `\eqref` becomes its number in parentheses. Each `main.tex` loses `\usepackage{xr-hyper}` and its
  two `\externaldocument` lines. Nothing else changes.
- The live sources are only read. The tool refuses to run if a live build is older than its sources or reports
  undefined references.
- Each frozen folder holds what arXiv needs: `main.tex`, its inputs and `ABSTRACT_arxiv.txt`.

**Checks.** All pass on the build of 24 Oct, 01:16.

- Frozen: fg 12 references to 8 labels, the lock 24 to 14, the record 56 to 23 (59 since C4 of §11; rerun on 24 Oct,
  all checks pass).
- Built alone with three pdflatex rounds, each copy has no undefined references or citations and no warnings. Its
  page count and boxes match the live build: 29, 21 and 39 pp.
- The text of each frozen PDF (pdftotext) is identical to the live PDF's.
- Each copy also builds in an isolated scratch folder, with no other document beside it.
- The report lists every literal pin into the restatement (6 in the lock, 7 in the record) and into GM (2 in fg),
  with what that paper's `.aux` holds under the number. All of them land on the intended items: for example, the
  restatement's Sec. 7.4 is "The doublet wall" and its Rem. 8.11 "Principles examined". Pins into other works
  (CC2007, Baez–Huerta, EntropySA, ExchangeCheck) are listed, not checked.

**When to run it.** At posting, from the final builds. Any later change to the three documents, or to the
restatement's or GM's numbering, needs `split.py`, `build.py` and `freeze.py` again.

**Left.**

- The posting order. Once the companions have arXiv numbers, their bibitems ("in preparation") need updating before
  the final freeze.
- The frozen copies still print "Draft, 22 October 2026" (the record referee's C13; the same holds for fg and the
  lock).


## 13. Corrections from the spectral-action audit (30–31 October)

The author's "record and correct" on 30 Oct applied the corrections of
`notes/spectral_action_audit_2026-10-30/NOTE.md` §4 that reach the three documents. Reading A itself stays unchanged
(the evidence archive keeps it at 55b63e4, `ARCHIVE_PLAN.txt` D3); its corrections are an erratum in that note's §7.
A referee read the result on 31 Oct (`notes/spectral_action_audit_2026-10-30/working/referee_papers.txt`), and its
fixes are included below.

- **Where.** A dated block "30 October 2026: spectral-action audit" at the end of the edits in `tools/cleanup_lock.py`
  (11 edits), `tools/cleanup_record.py` (10) and `tools/cleanup_fg.py` (2), and seven edits to `new_text/lock_front.tex`,
  `lock_intro.tex` and `lock_conclusion.tex`, applied by
  `notes/spectral_action_audit_2026-10-30/working/apply/apply_lock_new_text.py`.
- **What.**
  - lock: the trace kinetic convention (a physical mass squared is the K-unit value divided by 2c₄; vectors scale
    by 2c₄, fermions not at all; the proposition's spectrum is no longer called "canonically normalized"), the
    mixed-units supertrace, φ = 0 for Theorem 4.3 and for the Majorana reading of Proposition 4.2 (abstract,
    introduction, scope, setting, conclusion; Schur convexity in the finite spectrum needs no φ = 0), "for completely
    monotone cutoffs" on the extensions and "class by class" on the flat ones, and Li's coefficients renamed ℓ₁, ℓ₂;
  - record: the hybrid's best M_t ≈ 185.6 GeV (was 186.2) and Test A's control at μ = M_t (n* = 1.971,
    M_t = 181.33 GeV), with the couplings read at μ = M_t; the leading-QCD pole proxy's bias (1.0–1.8 GeV low at
    μ = M_t); φ = 0 in the lock summary and in three more passages that state the lock (status.tex twice,
    sec9_dynamics.tex);
  - fg: the doubling sentence of §4 and §6 (the Pfaffian of the same J-bilinear also removes it).
- **Result.** `split.py`, `abstracts.py` (lock 1,915 characters after two short forms), `build.py` and `freeze.py`
  rerun: fg 29 pp, the lock 22 pp (was 21), the record 39 pp; no undefined references, warnings or overfull boxes;
  label numbers unchanged; every freeze check passes. Run `freeze.py` from PowerShell: under Git Bash
  `shutil.which` finds xpdf's pdftotext, whose output is not UTF-8.
