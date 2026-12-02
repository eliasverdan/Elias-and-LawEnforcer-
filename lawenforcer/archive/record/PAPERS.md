# Papers

*Register of every paper in the repository, last checked **2026-11-14**. Start
from [`START_HERE.md`](START_HERE.md) for the research context.*

**The paper set of 13 November supersedes the earlier set.** On 13 Nov the author decided that the crux paper is the
base of one long paper, BIG, and planned the set that will be posted: BIG and a short version, SHORT, sharing one
Zenodo archive, and five standalones, S1 (the gauge-metric paper) to S5, with S2b split from S2.
[`PAPER_PLAN.md`](PAPER_PLAN.md) is the plan (the part map of BIG, the decisions D1-D3, the titles and the posting
order); `big_paper/README.md` logs BIG's progress. The restatement (rebuilt as the crux) and the crux as a separate paper
are retired (`PAPER_PLAN.md`, "Retired"), and Reading A's three split documents are retired as posting targets
through D1 and BIG's part map: their rows below say where their content went. The rows
of the 13 Nov set are first in the table.

**The papers stay where they are.** Scripts open them by path: the monolith
from 177 scripts, the overview from 5, the Cartan paper from 6, and Reading A
from 31 route scripts. Validators also compare the `output/pdf/` mirrors with
`paper/` byte for byte. Moving a paper therefore breaks re-verification. This
file is the consolidation: one table that says which paper is which, how
current it is and where every copy sits. The 13 Nov set lives in `big_paper/`,
`short_paper_2026-11/` and `standalone_papers/`; no script opens those by path yet.

Status legend:
- **DRAFT**: new; not yet reviewed by the authors.
- **ACTIVE**: being revised.
- **REFERENCE**: current as a record of its phase, not being revised.
- **FROZEN**: a finished or deposited deliverable.
- **SUPERSEDED**: replaced; do not build, cite or deposit.

"PDF fresh" means the PDF was built from the current source.

## At a glance

| # | paper | status | source | pages | PDF fresh? | content up to |
|---|---|---|---|---|---|---|
| BIG | **BIG**: *The space of Lorentzian metrics and the Standard Model: the complete construction, its branchings and what it leaves to be declared* (L. McCurrach) | **DRAFT** (being built; the reference account of the 13 Nov set) | `big_paper/big.tex` | 116 | yes (15 Nov) | 13 Nov: started as a byte-identical copy of the crux at d1bffc9 (88 pp; 69c6a51); Part 0, the decision tree (Sec. 2, Figure `tree:fig`, Table `tree:tab`, 32 nodes), refereed once (4 MUST, 17 SHOULD, 10 MINOR; all applied, not re-refereed); the parts restructured into I-VI; Part III, "The branchings" (Secs 8-14), refereed once (2 MUST, 14 SHOULD, 14 MINOR; all applied, not re-refereed), 113 pp (b117ba9); precision fixes found while drafting S4, SHORT and S5; the Besnard-Brouder/Bizi credit for (J₋, γ_F); Cor. `gauge:corF`'s premise corrected after the S5 referee; the S3 referee's fixes (ILV2012, KLV2014; 114 pp; 7c81044); titles and the "Use of generative AI" section (3694105). 14 Nov (uncommitted): the requirements audit's corrections to inputs (ii), (iv), (v), θ̄, J6 and texture T0 (`spectral_route_2026-09/notes/requirements_audit_2026-11-13/NOTE.md` §3, §7), not re-refereed; 115 pp. Then Test BNL's one-loop result (`spectral_route_2026-09/notes/box_null_loops_2026-11-14/NOTE.md`): the (ii) paragraph of `led:sub:declared` and the (ii) row of Table `led:tab:inputs` ("At one loop the top doublet is never the lightest"); not re-refereed; still 115 pp. Then Test L3F (`spectral_route_2026-09/notes/three_family_lock_2026-11-14/NOTE.md`): Rem. `rem:lockscope`'s three-family sentence rewritten and a clause in `sup:sub:open` deleted; not re-refereed; still 115 pp. 15 Nov (uncommitted): one paragraph in `sup:sub:conditions` stating the sharpened requirements on (i), (ii) and (iv) from the 13–15 Nov rounds; not re-refereed; 116 pp. Not yet done: the planned additions to Parts I, II and IV-VI and the appendices, the three referee reads by part, citations of S3, S4 and S5 (big.tex has no bibitem for them yet). Build: `pdflatex big.tex` three times (inline bibliography); log clean. Title chosen 13 Nov under the author's delegation (PAPER_PLAN.md, "Titles and AI disclosure") |
| SHORT | **SHORT**: *What the space of Lorentzian metrics selects in the Standard Model, and what it leaves to be declared* (L. McCurrach) | **DRAFT** | `short_paper_2026-11/short.tex` | 16 | yes (14 Nov) | 13 Nov: written fresh as a distillation of BIG, every claim mapped to a BIG label in `SOURCES.txt`; own work cited only as Big, GaugeMetric and Record; refereed once (`REFEREE_SHORT_2026-11-13.txt`: 3 MUST, 8 SHOULD, 9 MINOR; all applied, `DISPOSITIONS_SHORT_2026-11-13.txt`; 7c81044); title (the crux's, since the crux is not posted) and AI section 13 Nov (3694105). 14 Nov (uncommitted): the requirements audit's corrections (Table 1 item (v), the reasons paragraph, the four-kinds paragraph), not re-refereed; still 16 pp. Then Test BNL's result in the (ii) sentence, citing [Big, Sec. 22.1]; not re-refereed; still 16 pp. Placeholders left: the Record DOI, the GaugeMetric arXiv number, the Big bibitem ("in preparation"). Build: `pdflatex short.tex` three times; `python tools/assemble_bib.py short.tex ../big_paper/big.tex` rebuilds the bibliography from BIG's. Log clean |
| S2 | **S2**: *The LMS contour in a cavity: the heat-capacity criterion for every DeWitt parameter in the window* (L. McCurrach) | **DRAFT** (standalone, gr-qc / hep-th) | `standalone_papers/S2_lms_contour/S2.tex` | 21 | yes (13 Nov) | 13 Nov: written from `gauge_metric_paper/index_theorem_scoping_2026-11-11/` and its referee files (b117ba9). The main theorem (n = 4, Λ ≤ 0, static spherical sector, every α in the window: no eigenvalue with Re μ ≤ 0 if I″ > 0, exactly one if I″ ≤ 0), the secular equation, the closed-form zero mode and the Gregory-Ross comparison. Refereed once as a whole (`REFEREE_S2_2026-11-13.txt`: 6 MUST, 13 SHOULD, 12 MINOR; "major revision of presentation and references; no revision of the analytic results"); all items disposed in `DISPOSITIONS_S2_2026-11-13.txt`; its Section 7 split off as S2b on the author's decision (27 → 21 pp). Title accepted by the author 13 Nov. Open (README): the Louko-Whiting paragraph, X. Liu's thesis not read, the model generation in the AI statement. Build: `pdflatex S2.tex` three times; log clean (5 underfull boxes) |
| S2b | **S2b**: *The canonical contour with the cone angle free: finite truncations of the black hole in a cavity* (L. McCurrach) | **DRAFT** (not refereed as a standalone note) | `standalone_papers/S2b_cone_angle_note/S2b.tex` | 9 | yes (13 Nov) | 13 Nov: S2's old Section 7, split off (b117ba9); read once as part of the S2 draft, with those items applied before the split; rests in part on the rewritten CONE.md §3 and ALPHA.md, which were not re-refereed (their DISPOSITIONS take precedence); the log-dressing sign corrected by the S2 referee. Title chosen 13 Nov (PAPER_PLAN.md). Before submission: a standalone referee read; whether the numerics of §3.3-3.4 stay. Build: `pdflatex S2b.tex` three times; log clean (1 underfull box) |
| S3 | **S3**: *A gauge-kinetic lock on the Majorana vacuum of the spectral Pati-Salam model* (L. McCurrach) | **DRAFT** (standalone, math-ph / NCG; owns the lock proofs under D1) | `standalone_papers/S3_lock/S3.tex` | 18 | yes (13 Nov) | 13 Nov: built from the frozen lock (`paper_reading_A_split_2026-10-22/frozen/lock/`, 22 pp) around full proofs (Thm 4.4 the lock, Schur convexity, the shapes, Lemma 6.1, the Majorana and partner locks with Cor 6.5; the partner lock moved here from S5); refereed once (`REFEREE_S3_2026-11-13.txt`: 3 MUST, 7 SHOULD, 9 MINOR; all applied, `DISPOSITIONS_S3_2026-11-13.txt`): Lemma 4.3 credited to Iochum-Levy-Vassilevich 2012, Lemma 6.1 a modest extension of Kurkov-Lizzi-Vassilevich 2014, the false Prop 7.5 and the rest of the computed Section 7 moved out to BIG Part IV and the record (20 → 18 pp; 7c81044). Title chosen 13 Nov (PAPER_PLAN.md); AI section 3694105. The Big bibitem is a placeholder. 14 Nov (uncommitted): the three-family item of the scope remark rewritten after Test L3F (`spectral_route_2026-09/notes/three_family_lock_2026-11-14/NOTE.md`); not re-refereed; still 18 pp. Build: `pdflatex S3.tex` three times; log clean |
| S4 | **S4**: *Real mass shells and the finite Krein structure of the Pati-Salam spectral triple* (L. McCurrach) | **DRAFT** (standalone, math-ph / NCG; owns the real-structure proofs under D1) | `standalone_papers/S4_lorentzian_real_structure/S4.tex` | 19 | yes (13 Nov) | 13 Nov: the real-structure core of fg with analytic proofs (Prop 3.2, the eight menus, Thm 6.1 classification, the tachyon theorem and no-go for (J₊, χ₋), Thm 7.1 the composition (J₋, γ_F)); refereed once (`REFEREE_S4_2026-11-13.txt`: 5 MUST, 9 SHOULD, 9 MINOR; dispositions in `DISPOSITIONS_S4_2026-11-13.txt`): (J₋, γ_F) credited to Besnard-Brouder 2021 and Bizi 2018, the composition to Barrett; the paper's own content is the classification by real shells and the tachyon theorem (b117ba9, 7c81044). Title accepted by the author 13 Nov (was "A Lorentzian real structure for the Pati-Salam spectral triple"). Build: `pdflatex S4.tex` three times; log clean (4 underfull boxes) |
| S5 | **S5**: *No natural gauge field from a Lorentzian metric* (L. McCurrach) | **DRAFT** (standalone, math-ph) | `standalone_papers/S5_naturality/S5.tex` | 14 | yes (13 Nov) | 13 Nov: the naturality theorem with Lemmas G and F, framed as folklore with proofs (NOVELTY.txt: MathSciNet, Terng 1978 in full, Gilkey's book and the gauge-natural-bundle literature not read); refereed once (`REFEREE_S5_2026-11-13.txt`: 4 MUST, 8 SHOULD, 8 MINOR, "minor revision, mathematics sound"; MUST, SHOULD and m1-m7 applied, `DISPOSITIONS_S5_2026-11-13.txt`): Cor F now needs the structure-group hypothesis and the premise that gauge bosons are first-order excitations, propagated to BIG and the record (7c81044). Title chosen 13 Nov (PAPER_PLAN.md). Build: `pdflatex S5.tex` three times; log clean |
| S7 | **S7**: *What a completion of the metric-bundle Pati-Salam kinematics must supply: a specification and six results that close classes of mechanism* (L. McCurrach; title provisional, not chosen by the author) | **DRAFT** (standalone, hep-th; not in the 13 Nov plan, added 16 Nov at the author's request) | `standalone_papers/S7_specification/S7.tex` | 24 | yes (16 Nov) | 16 Nov (uncommitted): drafted from `spectral_route_2026-09/notes/spec_paper_plan_2026-11-16/` (plan, and referee reads of the theorems T2, T3, T4, T6). The specification (K1-K4, J1-J9, R1-R6), six results (the locks, cited to S3; the sandwich lemma; the monotone Casimir anti-correlation with a three-family proposition from Screen L120; the complex-structure theorem; the redundancy theorem, sketched; the nilpotent-charge theorem), a table of graded screens and a one-page entry test. Refereed twice on 16 Nov: `REFEREE_S7_2026-11-16.txt` (MAJOR REVISION: 8 MUST, 16 SHOULD, 10 MINOR) and `REFEREE2_S7_2026-11-16.txt` (MINOR REVISION: 3 MUST, 11 SHOULD, 13 MINOR); all MUSTs applied (`DISPOSITIONS_S7_2026-11-16.txt`, `DISPOSITIONS2_S7_2026-11-16.txt`, which take precedence); the edits of the second round are not re-read. 16 Nov, later (uncommitted): the requirements written out in full at the author's request (what K1-K4 ask; each job as asked / test / now with its numbers; the comparator of R5 and the exact form of R6; an appendix with the hypotheses table compressed from BIG), 17 to 23 pp; read a third time, `REFEREE3_S7_2026-11-16.txt` (MINOR REVISION: 3 MUST, 11 SHOULD, 14 MINOR), all applied (`DISPOSITIONS3_S7_2026-11-16.txt`); read a fourth time for the corrections of the second and third rounds, `REFEREE4_S7_2026-11-16.txt` (MINOR CORRECTIONS: 3 MUST, 7 SHOULD, 9 MINOR; no result falls), all applied (`DISPOSITIONS4_S7_2026-11-16.txt`, which takes precedence), the fourth round's corrections not re-read; two literature references for the R6 relation confirmed, read and cited afterwards; 24 pp; bibliography checked (`BIBCHECK_2026-11-16.txt`); no draft notes left. Before posting (README): the author's choice of title; the author's confirmation that Theorem 5.16 (c) uses K2 as a premise (settled in the text from BIG's wording); the unrefereed rows of Table 6; S7 cites BIG, S3 and S5 as in preparation; BIG `sec:supply` does not yet cite S7. Build: `pdflatex S7.tex` three times. **18 Nov (uncommitted):** audited against the 14–18 Nov record (`standalone_papers/AUDIT_2026-11-18.txt`); items S7-1 to S7-8 applied by `apply_audit_2026-11-18.py` (the gauge-field item under K1, the gauge-type weights and the (6,2,2) screen, two table rows, three references); 26 pp, clean; the added text is not refereed. |
| S8 | **S8**: *Why the space of metrics? A characterisation of the internal space of one Standard Model generation* (L. McCurrach; title not confirmed by the author) | **DRAFT** (standalone; not in the 13 Nov plan, written 17 Nov at the author's request) | `standalone_papers/S8_why_metrics/S8.tex` (generated: edit `tools/S8_src.tex`, run `tools/assemble.py`) | 62 | yes (20 Nov) | **20 Nov:** the outside reader's Stages I–III and Priorities 1–3, the fibre-holonomy and observer-composite results added and refereed (`referee7/`, `referee8/`; committed b4ead04); then, at the author's instruction, the long texts of Section 8 (the connection proposition and its limits, the readings of the vertical spinor bundle, the remarks on the operator, selection, freedom, the first-quantised form, the vacuum and the families, the non-spin anomaly paragraph) moved verbatim to the companion S8b and replaced by summaries (option 2 of `spectral_route_2026-09/notes/handoff_2026-11-20/PROPOSAL_S8_STRUCTURE_2026-11-20.txt`; `tools/restructure_2026-11-20.py`): 71 → 62 pp, clean. The S8 README is the full log. Earlier: 17–18 Nov (uncommitted): a characterisation under stated premises (Tests WN and RV, with Test MM and Test SD as remarks). Refereed five times (`REFEREE_S8` to `REFEREE5_S8`); all items applied (`DISPOSITIONS_S8_2026-11-17.txt`, which takes precedence). 18 Nov: the gauge-field results added (the weak existence statement, the remark that the gauge fields are not further directions of the internal space, connection-only gravity in the comparison, the flux–spin lemma in general form) and read by the fifth referee (MINOR, 3 MUST, all applied; the corrections not re-read). Open: title, the Record DOI. Its BIG line ranges were re-based after the 18 Nov edit of big.tex (`tools/rebase_big_ranges_2026-11-18.py`). **18 Nov, later (uncommitted):** revised for an external journal-style report (`RESPONSE_REFEREE_2026-11-18.md`): Theorem B leads; the tension between the Lorentz action and internal symmetry stated; a new source-side subsection with the exchange theorem (proved; from `spectral_route_2026-09/notes/source_form_2026-11-18/`); Appendix A with the full proofs and tables; sixth referee read (MINOR, 10 MUST, all applied, not re-read). 52 pp, clean. **18 Nov, last (uncommitted):** a second set of referee suggestions checked against the record and, for the first, tested (Test UE, pre-registered, refereed): new subsection 4.5, a third form of the selection (the on-shell sources determine the form ⟺ indecomposable ⟺ the space of metrics, under one family, null planes and positive modes). 57 pp, clean. Then Theorem B beyond a flat point (new Section 4.6, Proposition 4.22: pointwise selection on any background; for a homogeneous theory, exact gauge invariance iff the background is Einstein; refereed, with a counterexample to the unhomogeneous claim). 61 pp, clean. Then Remark 8.5 (the first-quantised form of (A2), a restatement) and Remark 2.10 (an orthosymplectic form of (P): Siegel's description of the gauge-fixed graviton, a restatement with its cost; from the refereed BRST record). 63 pp, clean. |
| S8b | **S8b**: *What the space of metrics does not supply: a connection, a physical fermionic operator, the vacuum and the number of families* (L. McCurrach; title provisional) | **DRAFT** (companion note to S8, created 20 Nov at the author's instruction) | `standalone_papers/S8b_not_supplied/S8b.tex` (generated: edit `tools/S8b_src.tex`, run `tools/assemble.py`, which takes the numbers of S8 results from `../S8_why_metrics/S8.aux`; build S8 first) | 15 | yes (20 Nov) | 20 Nov (uncommitted): the long texts of S8 Section 8 moved verbatim, with listed context fixes (`tools/build_src_2026-11-20.py`), plus a new introduction, notation, recalled Proposition on the vertical spinor bundle, conclusion and sources appendix. The moved texts were read as S8 text by S8's referees (rounds 4, 5, 7, 8; the first-quantised remark by its drafter only); the connecting text and the move itself were refereed (`referee_restructure/`, MINOR: the move exact; 10 MUST and 18 SHOULD in the new text, all applied to S8 and S8b, not re-read). See its README. Clean build |
| CX | **Crux paper**: *What the space of Lorentzian metrics selects in the Standard Model, and what it leaves to be declared* (L. McCurrach) | REFERENCE (frozen at d1bffc9 as the base of BIG; retired as a separate paper on 13 Nov and not to be posted; its title passes to SHORT) | `crux_paper/crux.tex` | 88 | yes (12 Nov) | 4-5 Nov: written section by section from the restatement, refereed in three reads by part (8 MUST, 26 SHOULD, 66 MINOR; all applied) and cut (a99c0d2, 5 Nov); 6, 8, 9 and 12 Nov: the gauge-loop edits, the GL-W to GL-EB edits, door H10, Remark `gauge:rem:spin` and the record of 9-12 Nov, each with an independent referee read of the edit; 12 Nov: title, language-model statement and the 12 Nov archive (`release_2026-11-12/`), committed d1bffc9. Not edited since (503fa39 added only `working/test_currency_2026-11-12/`). Build: `pdflatex crux.tex` three times; log clean |
| R | **Reading A**: *The finite geometry of the Lorentzian metric bundle: reconstruction, a classical vacuum, and dynamical tests* (L. McCurrach) | REFERENCE (split on 22–24 Oct into R-fg, R-lock and R-rec, which the 13 Nov paper plan retires as posting targets in favour of S3, S4 and BIG; the integrated manuscript is unchanged; its 30 Oct erratum is §7.1 of `spectral_route_2026-09/notes/spectral_action_audit_2026-10-30/NOTE.md`) | `spectral_route_2026-09/paper_reading_A/main.tex` + 17 `\input` files | 82 | yes (28 Sep) | 28 Sep: the gauge-field-origin revision (the KK line and Test HLS among the closed routes, the tested flux vacua unstable, the gauge fields elementary with declared kinetic terms; Test M with its Test LD caveat; certificates A.33–A.40). 27 Sep: the physical-hierarchy revision (the Δ-Hessian at the physical hierarchy settles the CCvS tension; the Lorentzian lock rerun; Austermann's withdrawal and Siegel note cited; the enlarged tangent group and the Gauss-block test among the closed routes), on top of the 26 Sep Lorentzian-repair revision (the literal composition's tachyonic neutrinos, the unique repaired composition (J₋, γ_F), the Lorentzian lock remark) and the 22–23 Sep audit and missing-ingredients revisions |
| R-fg | **fg**: *The finite geometry of the Lorentzian metric bundle: reconstruction and Lorentzian composition* (L. McCurrach) | REFERENCE (retired as a posting target by the 13 Nov paper plan, through D1 and BIG's part map in `PAPER_PLAN.md`): its real-structure core is S4, with analytic proofs; the rest goes into BIG Part II. Kept as the source S4's README cites; frozen copy in `frozen/fg/` | `spectral_route_2026-09/paper_reading_A_split_2026-10-22/fg/main.tex` + section files, generated by `tools/split.py` | 29 | yes (1 Nov) | 1 Nov: one sentence in `sec3_triple.tex` citing `[Finite]` Prop 7.9 (Test MC: a quark Yukawa coupling selects the bimodule). 30–31 Oct: the spectral-action audit's correction (`SPLIT.md` §13). 22–24 Oct: Reading A's Secs 1–6 and 13.3 (its 28 Sep content), cleaned (96 edits), refereed, fixes applied; frozen copy in `frozen/fg/`; committed 72c7629 |
| R-lock | **The lock**: *The spectral action and the Standard Model vacuum: the correlated image, a gauge-kinetic lock and boundaries* (L. McCurrach) | REFERENCE (retired as a posting target by the 13 Nov paper plan, through D1 and BIG's part map in `PAPER_PLAN.md`): S3 owns the lock theorem, Schur convexity, the shapes and the no-go proofs, built from `frozen/lock/`; BIG keeps the doublet wall and the datum. This settles the lock referee's M1 | `…/paper_reading_A_split_2026-10-22/lock/main.tex`, generated likewise | 22 | yes (31 Oct) | 30–31 Oct: the spectral-action audit's corrections (`SPLIT.md` §13). 22–24 Oct: Reading A's Secs 3.7–3.9, 7.6 and 7.8–7.12, with a new introduction, setting and conclusion; cleaned (75 edits), refereed, fixes applied except the overlap with RS (M1); frozen copy in `frozen/lock/` |
| R-rec | **The record**: *Dynamical tests of the finite geometry of the Lorentzian metric bundle: a research record* (L. McCurrach) | REFERENCE (retired as a posting target by the 13 Nov paper plan, through D1 and BIG's part map in `PAPER_PLAN.md`): BIG's appendices absorb the record of closed routes (PAPER_PLAN.md, part map). Frozen copy in `frozen/record/` | `…/paper_reading_A_split_2026-10-22/record/main.tex`, generated likewise | 39 | yes (31 Oct) | 30–31 Oct: the spectral-action audit's corrections (`SPLIT.md` §13). 22–24 Oct: the rest of Reading A (its generic dynamics and the Test M record), dated as of 28 Sep, with pointers to RS for later results; cleaned (139 edits), refereed, fixes applied; frozen copy in `frozen/record/` |
| RS | **Restatement**: *What the space of Lorentzian metrics selects in the Standard Model, and what must be declared* (L. McCurrach) | REFERENCE (retired by the 13 Nov paper plan, `PAPER_PLAN.md` "Retired": rebuilt as the crux, now BIG; its title, in the crux's wording, passes to SHORT). Not to be posted; its submission draft is retired with it. The 14 Nov corrections were made at the author's request | `restatement_paper/restatement.tex` | 44 | yes (14 Nov) | 24 Sep: the construction restated in proposition–proof form after the missing-ingredients review and the two-region test; two independent reviews applied; the lock on curved backgrounds and the pre-registered predictive tests A–C folded in. 26 Sep: the Lorentzian composition (Prop 6.1), flat gauge backgrounds (T1, Sec 6.4), the lock on curved backgrounds now Thm 6.8. 27 Sep: the local question settled (the Δ-Hessian at the physical hierarchy), the Lorentzian lock rerun, Austermann's withdrawal cited, the enlarged tangent group among the closed routes. 28 Sep: new Sec 5.1 'Where the gauge fields could come from' (the KK line, Test FVS, Test HLS; the gauge fields elementary) and new Sec 9.3 (Test M, T4, the (k_tr, n) map, Test LD with LD-P), rows A17–A22. 29 Sep: new Sec 5.2, the spin–Pati–Salam global form (check A23). 7 Oct: cut to the kinematic answer (40 → 33 pp): the KK line, the lock extensions, the boundary calculation and the completions condensed and cited to the full draft (`restatement_paper/before_2026-10-07/`); new Main Theorem C (Lorentzian composition), new Sec 9 (what the failed routes have in common: a diagnosis, not a no-go), the three-family Peccei–Quinn correction (Test DIP), Appendix A (completions), checks A24–A25. 7 Oct (later): Sec 9 gains the Kac–Moody paragraph (the K(E10) kill test: no K(E10) spinor carries one fibre chirality), check A26. 10 Oct: Section 2 gains a gauge characterisation of the fibre metric by the diffeomorphism symmetry (the forms giving the pure-gauge planes of light-like waves zero norm are the multiples of G_{−1/2}; no invariance or λ assumed), with harmonic gauge, the graviton quotient and the (6,4) signature, and the volume element as a second characterisation; Main Theorem A keeps λ < −1/4 and adds the characterisation of −1/2; refereed (characterised under a premise, not derived); checks A27–A28 (33 → 38 pp). 10 Oct (later): Section 2 revised after the outside review of the standalone paper (Theorem thm:gauge in its general form, Corollary cor:conformalsign, Gamma as twice the differential, the weight-one mechanism for the volume Hessian; 38 → 39 pp) 12 Oct: the selection rests on the gauge condition. The condition (pure-gauge directions of light-like waves null, gravitons positive) is the premise of Main Theorem A and forces the sign λ < −1/4, which was previously taken from GR; rem:lambda gains the companion's chain (Fierz–Pauli closure, canonical reduction λ/(1+λ), one-loop measure, inventory); rem:volume says the volume Hessian is −½ only in the variables g_μν (Test VH: inverse metric +½, frames −1) and is off shell; new rem:so4 (the so(4) factor receives the null diffeomorphism-gauge planes but no connection); checks A29 (Tests DH, VH) and A30 (so(4)); 14 exact-anchor edits by checks/gauge_principle_2026-10-12_apply.py after an independent referee (checks/referee/REPORT_principle_2026-10-12.txt), QA restatement_delivery_2026-10-12_principle.py 11/11 (39 → 40 pp). 12 Oct (later): rem:observers' escape clause made precise (c₃ = −c₁ is open but buys nothing the vacuum lacks: alone it is a gauge artefact; a physical frame needs it imposed and a declared c₂; in an isotropic universe it supplies only the polarisation), with Section 9 to match; 3 exact-anchor edits by checks/observers_2026-10-12_apply.py, QA restatement_delivery_2026-10-12_observers.py 12/12 (40 pp) 14 Oct: the W_B holonomy sector, as a superselection, is a declared alternative, no longer undecided (Test S-nu OVERLAP: strict passes with leptogenesis at their own link W_R mass, 1-2.4e13 GeV, clear the margin up to 26-fold under X-parity P; it holds the vacuum metastably, with more inputs), with the Conclusion to match; 7 exact-anchor edits by checks/wb_sector_2026-10-14_apply.py, QA restatement_delivery_2026-10-14_wb.py 12/12 (40 pp). 15 Oct: the order-parameter rule after prop:spinps-fields is Martin's 1992 criterion for gauged R-parity, now cited (prior art found by the 14 Oct gauge-bundle survey); 2 exact-anchor edits by checks/martin_citation_2026-10-15_apply.py, QA restatement_delivery_2026-10-15_martin.py 12/12 (40 pp). 16 Oct: new Remark rem:sign, where the sign λ < −1/4 comes from and what it means (full diffeomorphism invariance is needed, TDiff and WTDiff leave a (6,3)-type form; (P) over complex null covectors holds in Euclidean signature; the Liu–Marolf–Santos contour reading holds for Λ ≤ 0 only), the inventory sentence in the gauge-metric paper's fourth-version form, the observer's Euclideanisation scoped to the ultralocal trace flip, check A31; 7 exact-anchor edits by checks/sign_reading_2026-10-16/apply_draft.py, QA restatement_delivery_2026-10-16_sign.py (40 → 41 pp; no independent referee pass). 22 Oct: the submission draft, a copy in `restatement_paper/submission_draft_2026-10-22/` (batch 1, the readiness items that need no decision; batch 2, the overlap default; batch 3, the fixes of an independent referee read, which includes the pass on rem:sign; 41 pp; committed 95becf1); `restatement.tex` was not changed by it. 30–31 Oct: the spectral-action audit's corrections, in both copies (top masses 181.3, 176.7 and about 185.6 GeV; scope and convention lines; `spectral_route_2026-09/notes/spectral_action_audit_2026-10-30/NOTE.md` §4). 1 Nov: Test MC's edits, in both copies (`spectral_route_2026-09/notes/module_choice_2026-11-01/REPORT.txt` sec. 8): the proof of thm:reconstruction, new Rem 4.3 rem:carrier (the module is selected by quark masses and implied by input (vi), under three stated premises), the Conclusion, check A32 and the entry TestMC; the submission draft builds at 42 pp (`submission_draft_2026-10-22/CHANGES.md` §8). 1 Nov (later): Test CN's edits, in both copies (`spectral_route_2026-09/notes/carrier_nondegeneracy_2026-11-01/REPORT.txt` sec. 8): a third paragraph in rem:carrier (within the almost-commutative framework carrier nondegeneracy is not independent; the support split is fixed too), the fermion-number qualifier in App. A, check A33 and the entry TestCN; the submission draft builds at 43 pp (CHANGES.md §9). 14 Nov: the requirements audit's two corrections, in both copies (the three-family doublet result after the (ii) sentence of `sec:doublet`; input (v) restated as two scalar masses tuned against the natural scale g·M̄_Pl ≈ 1.3 × 10¹⁸ GeV; bibitem ReqAudit; `spectral_route_2026-09/notes/requirements_audit_2026-11-13/NOTE.md` §7); both build at 44 pp. Then one sentence after the II-3F summary in `sec:doublet` and a bibitem BNL (Test BNL, `spectral_route_2026-09/notes/box_null_loops_2026-11-14/NOTE.md`), both copies; still 44 pp |
| GM | **Gauge-metric paper**: *Which metric on the space of metrics? One gauge principle, and what follows from it: the DeWitt parameter, the conformal sign, the canonical supermetric and the cosmological term* (L. McCurrach, from the submission version on) | **DRAFT** (submission version, not yet posted; S1 of the 13 Nov paper plan, to be posted first; needs the arXiv endorser for gr-qc) | `gauge_metric_paper/gauge_metric.tex` | 31 | yes (12 Nov) | 12 Nov (d1bffc9): the companion entry (bibitem `Restatement`) now carries the crux's title as "companion paper, November 2026" (that title is now SHORT's); still 31 pp, clean build; `submission_draft_2026-10-21/` keeps the 21 Oct text. 25 Oct (8c570e1): two citations added in the sphere-phase remarks, Maldacena and Chen–Stanford–Tang–Yang; still 31 pp (`submission_draft_2026-10-21/CHANGES.md` §11). Submission version, 21 Oct (b636e76): from the fourth version, with the author line, a one-paragraph abstract, Austermann's correction notice and no-go, Remarks 5.2 and 6.5, a statement on the use of language models, and the ancillary script cleaned with two new checks (136/136); refereed (`submission_draft_2026-10-21/working/REFEREE_2026-10-21.txt`); the fourth version is in `before_2026-10-21/`. Fourth version, 15 Oct, refereed (`REFEREE_2026-10-15_v4.txt`; ancillary 134/134), committed c55f8f8; the third version is in `before_2026-10-15/`. New: the reverse closure (Thm 4.4) and closure in its own gauge (Prop 4.6), (P) over complex null covectors (Prop 3.6), the Euclidean window as the Schur complement over a gauge plane (Thm 6.3, Cor 6.4, Rem 6.5), and the value of λ against its sign (Sec 10); see the section "Gauge-metric paper" below, which also lists the 15–16 Oct follow-up folders. Third version, 12 Oct, refereed (`REFEREE_2026-10-12_v3.txt`); the second version is in `before_2026-10-12/`. One principle (P): pure-gauge modes of light-like waves have zero length. Chain: Thm 3.2 fixes G_{-1/2} (no gauge fixing, observer or field variables); Prop 4.2 Fierz-Pauli closure ((alpha,beta)=(1,1/2) unique in the de Donder family); Cor 5.1 conformal sign (the conformal-factor problem); Prop 6.1 canonical reduction (pi^{0mu}=0 gives lam/(1+lam) for every observer and n; ADM/HKT iff -1/2; indefinite window (-1,-1/n) = Liu-Marolf-Santos); Prop 7.4 and Rem 7.5: the cosmological term (the volume Hessian depends on the variables; volume affinity selects g_mu nu); Sec 8 inventory (each route adds a dynamics and one choice); Rem 9.1 the so(4) factor (it receives the null diffeomorphism-gauge planes, yet there is no metric-generated connection; Coleman-Mandula). Characterised under (P), not derived from geometry. Prop 7.6 / Rem 7.7 (12 Oct, later): at one loop in the minimal gauge λ enters the measure only through the conformal direction (weight log((1−n/2)/(1+nλ)) with Knopki–Kuntz's cutoff; scheme-dependent), and at −½ the measure reduces to its normalisation in any scheme; Rem 7.5 and §10 answer an outside review (affinity is a chart property; λ is invisible on shell). Ancillary `gauge_metric_paper/ancillary/gauge_metric_checks.py`: 87/87 in the third version, 136/136 in the submission version |
| M | **Monolith**: *Standard Model structure from the bundle of Lorentzian metrics* (Claude and L. McCurrach) | REFERENCE (phases I–II) | `paper/sm_from_lorentzian_metrics_standalone_clean.tex` | 495 | yes (sha matches `paper/MONOLITH_QUANTUM_CONSTRUCTION_BUILD_2026-09-08.json`) | 8 Sep |
| P1 | **Paper I**: *The bundle of Lorentzian metrics I: kinematics, force localisation, and the O'Neill reduction* | REFERENCE | `series/paper1_kinematic_core.tex` | 27 | yes (rebuilt 27 Sep) | 7 Sep; 27 Sep: one citation sentence (Austermann's withdrawal) |
| C | **Cartan paper**: *A conditional reconstruction of the Standard Model finite algebra from Lorentzian DeWitt reality* (Reading A's `[Finite]` companion) | REFERENCE | `spectral_algebra_paper/y14_cartan_spin_finite_algebra.tex` | 29 | yes (rebuilt 1 Nov; the 22 Sep build had 27, the 9 Aug PDF 26) | 7 Sep; 1 Nov: Test MC's edits (new Prop 7.9 prop:quark-selection, the classification of the 32-dimensional modules admitting a quark Yukawa coupling, proved in the paper; Rem 7.10 on lepton Yukawa blocks and the grading; the abstract, Sec 7 introduction, Prop 7.7, Rem 7.8, Thm 9.1(iv), limitations and App B); Thm 4.6, 7.6, 7.7 and 9.1 keep their numbers; pre-edit source and PDF in `spectral_algebra_paper/before_2026-11-01/`; the Zenodo package is not rebuilt. 1 Nov (later): Test CN's edits (Remark 4.7 rem:nondeg-scope gains the derived unitary Lie algebras of the eight assignments, with no gauge-group claim; a pointer from the limitations); still 29 pp |
| O | **Overview**: *… the chain of results* | FROZEN | `overview/metric_bundle_overview.tex` | 18 | yes (rebuilt 22 Sep) | 7 Sep |
| T | **Threshold test**: *A photon-threshold test of the selected metric-bundle reference* | FROZEN (8 Sep deliverable, [COND/NEG]) | `paper/metric_bundle_threshold_test.tex` | 5 | yes | 8 Sep |
| F | **Flavour note**: *Flavour selection without supplied mass targets* | FROZEN (8 Sep supplement) | `paper/metric_bundle_flavour_selection.tex` | 5 | yes | 8 Sep |
| B | **Radion benchmark sheet** (generated, no .tex) | FROZEN | `benchmarks/classical_reference/build_benchmark_pdf.py` → `output/pdf/classical_reference_radion_benchmark.pdf` | 2 | yes | 8 Sep |
| AP | *Canonical orbifold APS compression and the fixed-vacuum finite spectral operator* | FROZEN (deposited 21 Aug) | `spectral_algebra_paper/y14_orbifold_aps_compression.tex` | 19 | yes | 2 Aug |
| FM | *Binary-tetrahedral flavour and the Majorana activation obstruction* | FROZEN (deposited 21 Aug) | `spectral_algebra_paper/y14_flavour_majorana_activation.tex` | 12 | yes | 2 Aug |
| D | *The minimal dynamical spectral action of the reconstructed Pati–Salam triple: a vacuum-selection no-go* | FROZEN (erratum of 30 Oct: §7.3 of `spectral_route_2026-09/notes/spectral_action_audit_2026-10-30/NOTE.md`) | `spectral_algebra_paper/y14_dynamical_spectral_action.tex` | 8 | yes | 3 Aug |
| H | *The declared H15 completion … the matching-norm theorem and the fork-blocked Higgs-mass threshold* | FROZEN (erratum of 30 Oct: §7.3 of `spectral_route_2026-09/notes/spectral_action_audit_2026-10-30/NOTE.md`) | `spectral_algebra_paper/y14_h15_threshold_note.tex` | 5 | yes | 3 Aug |
| A2 | *The gravity-locked spectral moment excludes moment-matched Majorana activation* | FROZEN (erratum of 30 Oct: §7.3 of `spectral_route_2026-09/notes/spectral_action_audit_2026-10-30/NOTE.md`) | `spectral_algebra_paper/y14_activation_f2_note.tex` | 3 | yes | 3 Aug |
| P2 | *Paper II stub: the discrete sector … (working draft)* | FROZEN (stalled; the 14 Sep critique found the K3/ADE sector removable) | `series/paper2_discrete_sector_stub.tex` | 4 | yes | 7 Aug |
| N | *A Grammar for Particle Physics?* (non-technical draft, Markdown) | FROZEN draft | `short_paper/metric_bundle_programme_nontechnical.md` | none | n/a | 31 Aug |
| K | Kinematic core, extraction A | SUPERSEDED by P1 | `kinematic_core/kinematic_core.tex` | 7 | no | 7 Sep (edited despite its banner) |
| S | Condensed theorem chain | SUPERSEDED by O (VOID 11 Aug) | `short_paper/metric_bundle_condensed.tex` | 10 | no | 11 Aug |
| SA | *The Standard Model finite algebra from Y14 Cartan–spin geometry …* | SUPERSEDED by C, AP and FM | `spectral_algebra_paper/y14_spectral_algebra.tex` | 31 | yes | 31 Jul |
| FG | *The finite geometry of the Standard Model from the bundle of Lorentzian metrics* | SUPERSEDED by C, AP and FM | `spectral_algebra_paper/y14_finite_geometry_extraction.tex` | 29 | yes | 31 Jul |
| X | Discrete-sector fragment (a drop-in `\subsection`) | SUPERSEDED (orphan) | `paper/discrete_sector_parameter_free.tex` | none | n/a | 29 Jun |

These paper-like reports sit next to the papers:
- `spectral_route_2026-09/notes/status_report.md` and `design_report.md`
  (14 Sep critique)
- `gates/700-799/PROGRAMME_CONSOLIDATION_2026-08-26.md` (non-normative;
  frontier 735)

## The 13 Nov paper set (drafts)

- **Plan:** `PAPER_PLAN.md` (target set, BIG's part map, decisions D1-D3, titles, order). Posting order planned: S1
  first (needs the gr-qc endorser), S2, then BIG and SHORT together with one Zenodo DOI (the `Record` bibitem), S3 and
  S4 before or alongside BIG, S5 last.
- **BIG:** `big_paper/`, log of changes in `big_paper/README.md`; `big.tex` started as a copy of `crux_paper/crux.tex`
  at d1bffc9, with `tools/` copied from the crux. Build: `pdflatex big.tex` three times. Bibliography:
  `python tools/assemble_bib.py big.tex tools/refs_verified.tex`. Part drafts, referee reports, dispositions and the
  copies before each merge are in `big_paper/working/`.
- **SHORT:** `short_paper_2026-11/` (not the older `short_paper/`, row N); `SOURCES.txt` maps every claim to BIG.
  Build: `pdflatex short.tex` three times.
- **Standalones:** `standalone_papers/S2_lms_contour/`, `S2b_cone_angle_note/`, `S3_lock/`,
  `S4_lorentzian_real_structure/`, `S5_naturality/`, and, since 16 Nov, `S7_specification/` (not part of the 13 Nov
  plan; `PAPER_PLAN.md` does not list it yet), since 17 Nov `S8_why_metrics/` and since 20 Nov its companion
  `S8b_not_supplied/` (neither in the 13 Nov plan; both generated from `tools/` sources); each has a README with the claims and their grades; S2–S5 also
  have a referee report, its DISPOSITIONS file (which takes precedence) and the pre-referee copy (S2b, split from S2,
  has none of its own).
  Build: `pdflatex SN.tex` three times in the folder. S1 is the gauge-metric paper (row GM).
- **Committed:** BIG, SHORT and the standalones in 69c6a51, b117ba9, 7c81044 and 3694105 (13 Nov). The 14 Nov
  requirements-audit edits of BIG and SHORT are not committed.
- **Not done:** the Zenodo DOI, the arXiv endorser, the author's final reading (PAPER_PLAN.md, last line); BIG's
  remaining parts and its three referee reads; BIG citing S3, S4 and S5.

## Reading A (the integrated manuscript; split on 22–24 Oct)

- **Split (22–24 Oct), then retired as posting targets (13 Nov).** On 22 Oct (READINESS decision 4, option A) its
  content was to go to arXiv as three documents, rows R-fg, R-lock and R-rec. The 13 Nov paper plan replaced that:
  the lock's proofs are S3, fg's real-structure core is S4, and the rest goes into BIG (Part II and the appendices)
  (`PAPER_PLAN.md`, D1). The committed Reading A stays unchanged as the integrated manuscript and goes into the
  evidence archive with its revision history.
- **Where:** `spectral_route_2026-09/paper_reading_A/`. It is self-contained:
  `main.tex` `\input`s the section files, the bibliography is inline, and
  there are no figures. `spectral_route_2026-09/finite_geometry_reading_A_draft.pdf`
  is the delivered copy and is byte-identical to `main.pdf`. The route's
  delivery scripts assert that equality.
- **Build:** run `pdflatex main.tex` in that folder (MiKTeX) until the log is
  clean: twice in place, three times from a clean copy, so that no reference is
  left undefined. Then copy `main.pdf` to
  `../finite_geometry_reading_A_draft.pdf`. No script runs LaTeX; the build is
  manual. The delivery QA (`scripts/correlated_delivery.py`) then asserts that
  `main.log` has no error line and no `undefined`, `Overfull`,
  `LaTeX Warning:` or `Package hyperref Warning:`, that every `\ref` resolves,
  that the frozen prefix and all 65 named checks still hash, and that
  `main.pdf` is byte-identical to the delivered copy.
- **What it contains:** everything from 16–18 Sep (batches I–IX), the three
  21 Sep revisions (canonical Higgs, PS portal, correlated fluctuations), the
  two 21 Sep notes that were previously left out (vacuum priorities and the
  twisted extension), the independent audit of 22 Sep (stages A–H), the
  missing-ingredients revision of 23 Sep, the Lorentzian-repair revision
  of 26 Sep, and the physical-hierarchy revision of 27 Sep.
- **The 27 Sep revision (75 → 77 pp).** `spectral_route_2026-09/MANUSCRIPT_UPDATE_2026-09-27.md`
  documents it; `scripts/paper_edits_2026-09-27_delivery.py` passes 18/18 (Reading A and P1). The
  pre-edit snapshot is `results/paper_edits_2026-09-27_before/`. It applies the pending items listed
  here on 26–27 Sep:
  - the Δ-Hessian at the physical hierarchy settles the CCvS tension
    (`RESULTS_2026-09-27_physical_hierarchy_hessian.md`, certificate A.30): at v/w ~ 10⁻¹² the SM
    vacuum is a saddle with six shape tachyons at −2c₂ (K-units; −2M_R² physically), CCvS's point is exactly marginal, and
    `ass:vacuum` restricts the fluctuation space;
  - `rem:lorentzian-lock` and A.29 carry the lock rerun (LOCK HOLDS); the "formally inconclusive"
    qualifier is gone;
  - the introduction cites Austermann's correction notice and no-go, and `rem:euclid` his Siegel
    note;
  - `sec9_dynamics.tex` notes that κ(t² − q) and ‖S‖² are the vacuum datum in quadratic form, which no
    Gauss block supplies (A.32);
  - the closed routes gain the enlarged tangent group (Chamseddine–Mukhanov, A.31).

  No numbered environment was added: every label keeps its number, so the restatement's numbered
  citations of Reading A still hold.
- **The 26 Sep revision (69 → 75 pp).** `spectral_route_2026-09/MANUSCRIPT_UPDATE_2026-09-26.md`
  documents it.
  - `scripts/lorentzian_repair_delivery.py` passes 15/15.
  - `scripts/lorentzian_repair_certificates.py` certifies the new exact
    identities (ALL PASS).
  - The pre-edit snapshot is `results/lorentzian_repair_before/`.

  It brings in the three frozen protocols of 26 Sep:
  - `thm:shells`: reading A's own Lorentzian composition has tachyonic
    colour-odd (Majorana) shells, and no mass term with its J and β repairs
    them;
  - `thm:repair`: the unique repaired composition (J₋, γ_F) with
    D_F = χ₊D_L. It gives Euclidean masses on Majorana–Weyl fermions and
    leaves the algebra, equalizers and fluctuations unchanged;
  - the rewritten `sec:adopted`, the updated `thm:physical`,
    `thm:fermionic`, `prop:vectors`, `prop:wick` and `prop:signs`, the
    remark `rem:lorentzian-lock`, and certificate entries A.27–A.29.

  The finite Krein form leaves the input list. The EFT fermion action
  (`eq:eft-fermions`) and the one-family Lagrangian use the repaired
  composition.
- **The 23 Sep revision (60 → 69 pp).** `MANUSCRIPT_UPDATE_2026-09-23.md`
  documents it; `scripts/missing_ingredients_delivery.py` passes 13/13, and
  the 22 Sep `audit_integration_delivery.py` still passes 8/8. It adds:
  - `sec:lock`: Schur convexity, and the gauge-kinetic lock theorem with its
    scope (flat space, constant fields, one Dirac-type sector);
  - `sec:tworegion`: the chiral-bag mirror and the frozen two-region test
    (FAIL);
  - `sec:reading`: the identified reading excluded, the kinematic core as a
    type-matching rule;
  - `ass:vacuum`: the Majorana vacuum declared as a hard constraint (the D5
    datum; not new: CCM Prop. 2.11, CCvS 2013);
  - certificate entries A.25 and A.26.
  It also corrects `sec:vacuum` (order one alone does not select the ν_R
  line) and replaces the "multi-trace" pointers with the Li sign. The
  pre-edit snapshot is `results/missing_ingredients_before/`.
- **The audit's change list is applied.** All five items of
  `AUDIT_2026-09-22_independent.md` §4, with one departure: item 4 asks to
  record the leading-log result, which stages D and F withdrew later the same
  day, so the paper records the stage D–H outcome instead.
  `MANUSCRIPT_UPDATE_2026-09-22.md` documents the revision item by item.
- **What changed:** the tree-level "wrong vacuum" verdicts are withdrawn (a
  new proposition puts the truncation's stationary points at the cutoff, where
  it is invalid); three new subsections give the spectral boundary data and
  the renormalisation-group answer, the twist with its Krein sector, and the
  fibre-curvature test; two appendix certificate entries, A.23 and A.24, carry
  the scripts, numbers and declared deviations.
- **What it now settles, and what it does not:**
  - The 22 Sep revision stated the author decision (the high-scale vacuum as
    an input, or a declared functional outside the spectral action
    principle) and chose neither.
  - The 23 Sep revision follows the frozen two-region FAIL rule and declares
    the vacuum as a hard constraint (`ass:vacuum`, option (a) of
    `START_HERE.md`). Option (b) is kept as the stated alternative.
  - Still open:
    - the doublet splitting, explicit PQ breaking, N_gen and the Yukawas;
    - the lock theorem beyond flat space with constant fields.

    The tension with CCvS's local-minimum claim was settled on 27 Sep (a difference of regime; see
    the 27 Sep revision above).
  - Items the audit left unreviewed are marked as such.
- **Pre-edit snapshots:** eight of them, taken before each integration and
  kept in `spectral_route_2026-09/results/*_before/` and
  `*_original_sources/`; the 22 Sep one is `audit_integration_before/`, with
  its own `SNAPSHOT_SHA256.json`.
- **Companions:** `[Finite]` is the Cartan paper C. `[Kinematic]` ("Kinematic
  core of the metric-bundle programme") matches neither P1 nor K exactly;
  P1 is the likely intended target. **Open question for the authors.**
  *24 Oct: none of the three split documents cites `[Kinematic]`; fg cites `[Finite]` three times (SPLIT.md, F2).*
- **Applied (27 Sep).** The citation items from the review of Austermann's programme
  (`spectral_route_2026-09/notes/austermann_gauss_2026-09-26/README.md` §8) and the content items
  from the three 27 Sep computations are in the 27 Sep revision above, in the restatement and, for
  the citation, in P1.
- **Applied (28 Sep): the gauge-field-origin revision** (`spectral_route_2026-09/MANUSCRIPT_UPDATE_2026-09-28.md`).
  The KK line, Test FVS, Test LD with LD-P and Test HLS are now in the restatement (Secs 5.1 and 9.3, rows A17–A22;
  29 → 38 pp) and in Reading A (sec8_status, certificates A.33–A.40; 77 → 82 pp).
  - The edits were drafted and refereed by a write-up workflow (`notes/writeup_2026-09-28/`).
  - They were applied by `scripts/paper_edits_2026-09-28_apply.py`, after the snapshots
    `restatement_paper/before_2026-09-28/` and `results/paper_edits_2026-09-28_before/`.
  - `scripts/paper_edits_2026-09-28_delivery.py` passes 17/17.
  - Test M is quoted with its Test LD caveat: its pass holds only for the non-renormalisable (4,1,2) carrier.
  - The two exploratory syntheses (the Majorana brainstorm, the KK repair search) are cited as exploratory.

## The Reading A split (22–24 Oct; retired as posting targets 13 Nov)

- **Where:** `spectral_route_2026-09/paper_reading_A_split_2026-10-22/`, with `SPLIT.md` as the guide (committed
  72c7629).
- **Build:** `python tools/split.py`, then `python tools/build.py` (in rounds, so the cross-paper references resolve).
  The sources in `fg/`, `lock/` and `record/` are generated: edit `new_text/` or the cleanup modules, not them.
  `tools/freeze.py` writes `frozen/` copies whose FG-, LK- and RC- references are literal numbers, and checks that
  each builds alone with the live page count and text (`frozen/FREEZE_REPORT.txt`). Rerun all three before posting.
- **Reviews:** one independent referee read each (`working/REFEREE_fg_2026-10-22.txt`, `REFEREE_lock_2026-10-22.txt`,
  `REFEREE_record_2026-10-23.txt`), with the fixes applied; SPLIT.md §9–§11 say what was done and what is left.
- **Status:** retired as posting targets by the 13 Nov paper plan (see "Reading A" above). S3 was built from
  `frozen/lock/` and S4 from fg; their READMEs list the sources section by section.
- **The restatement's citations of Reading A:** `RS_REPOINT_PLAN.txt` was never applied; with the restatement and the
  split both retired it is moot.
- **The evidence archive:** `ARCHIVE_PLAN.txt` (24 Oct) is replaced in practice by the whole-record archive of 12 Nov
  (`release_2026-11-12/build_archive.py`, built for the crux and GM), which has to be rebuilt for the 13 Nov set from
  a committed tree. No DOI yet.
- **Open items of SPLIT.md §9:** F3 (the new names) and F4 (posting order) are superseded by PAPER_PLAN.md (titles,
  order); the lock–restatement overlap is settled by D1; F2 (the Cartan paper) is moot for posting, since no paper of
  the 13 Nov set cites `[Finite]`.

## Restatement (retired 13 Nov)

- **Retired:** rebuilt as the crux paper (4–12 Nov), which is now the base of BIG (`PAPER_PLAN.md`). Not to be posted.
  The 14 Nov edit (the requirements audit's two corrections, both copies, 44 pp, not refereed) is the last;
  `restatement_paper/README.md` records it. The history below is kept as the record of its revisions.

- **Where:** `restatement_paper/`, with a `README.md`. `restatement.tex` is
  self-contained: inline bibliography, no figures.
- **What:** one paper, in proposition–proof form, restating what the
  construction claims after the 22–23 Sep review. It covers:
  - what the fibre selects: the Pati–Salam type rather than SO(10), one 16,
    the hypercharges, the finite algebra under the Cartan paper's D1–D4 (the
    Chamseddine–Connes bimodule was "an additional module choice" until 1 Nov;
    Test MC found it is the only carrier admitting a quark Yukawa coupling, so
    quark masses select it, rem:carrier), and the
    Standard Model as a pure-spinor stabiliser;
  - what it cannot supply: the separate gauge bundle, and the spectral-action
    wall (Schur convexity, the lock theorem and, for completely monotone cutoffs, its extension to curved and
    compact backgrounds, the doublet wall, the two-region FAIL);
  - the one declared condition on the vacuum;
  - the pre-registered predictive tests of 24 Sep
    (`spectral_route_2026-09/RESULTS_2026-09-24_predictive_tests.md`): the
    constrained spectral model predicts M_t = 181.3 GeV once M_h is fitted, and
    Planck-scale quartics give 176.7 GeV (both with the couplings read at μ = M_t; 30 Oct audit). Both are excluded.
- **Relation to Reading A:** since 10 Oct it also carries results of its own: Section 2's gauge characterisation of
  the fibre metric (shared with the gauge-metric paper) and, since 16 Oct, `rem:sign`. Every other statement is
  proved in the paper or cited to Reading A, the Cartan paper, the notes or the two-region record. Its Appendix B
  maps each numerical claim to a script; Appendix A holds the pre-registered tests of the declared construction.
- **Build:** `pdflatex restatement.tex`, three passes from a clean folder.
- **Checks:** `restatement_paper/checks/` (the (A1) checks), and the two
  independent review reports in `checks/referee/`.
- **The 26 Sep revision (26 → 29 pp).** Both pending groups are applied; the
  pre-edit snapshot is `restatement_paper/before_2026-09-26/`, and
  `checks/restatement_delivery_2026-09-26.py` passes 13/13. The QA checks:
  - the log is clean, and references and citations resolve;
  - no withdrawn phrase survives (each was present before the edit);
  - every Reading A theorem number cited exists in its current build;
  - the T1 text went in verbatim up to macro substitutions.

  The revision makes these changes.
  - **Lorentzian (26 Sep).** New Proposition 6.1 (`prop:lorentzian`, the
    Lorentzian composition):
    - only γ_F gives real shells for every admissible D_F;
    - reading A's own Krein form makes the Majorana-type directions
      tachyonic;
    - (J₋, γ_F) with D_F = γ_F D_E is the unique datum that also keeps the
      Majorana mass, and its fermions are Majorana–Weyl with the Euclidean
      masses.

    It is cited to Reading A's Thms 4.4–4.8 and certified in (A14). The
    finite Krein form leaves the input list. `rem:lockscope` and open
    problem (b) state the Lorentzian lock with its formal INCONCLUSIVE label.
  - **T1 (25 Sep).** The insert
    `spectral_route_2026-09/notes/dynamics_tests_2026-09-25/T1_restatement_insert.tex`
    is placed as Section 6.4, "Flat gauge backgrounds" (Props 6.10, 6.13,
    6.14, Rems 6.11, 6.12; (A13)).
    - The curved-background claims in Main Theorem D, the introduction and
      the conclusion now carry thm:lockcurved's right-handed-trivial
      hypothesis.
    - Flat gauge backgrounds are covered class by class.
  - **Citations.** Reading A citations are renumbered for its 26 Sep
    revision (Rem. 7.4 → 7.5, Prop. 7.5 → 7.6). The bibliography gains BBB
    and Dang–Wrochna.
  - **Renumbering.** Section 6 shifts by one: the lock on curved backgrounds
    is now Theorem 6.8.
- **The 27 Sep revision (29 → 29 pp).** The pre-edit snapshot is
  `restatement_paper/before_2026-09-27/`, and `checks/restatement_delivery_2026-09-27.py` passes
  11/11 (see `restatement_paper/README.md`). It applies the three pending groups:
  - the "formally inconclusive" qualifier on the Lorentzian lock is removed from `rem:lockscope`,
    the open problem on the lock and the conclusion, and row A14 cites the rerun;
  - the Austermann credit (l.239–241) cites his correction notice and no-go;
  - open problem (a) becomes the settled paragraph "The local question" (A15); the other open
    problems are re-lettered (a)–(c); the closed routes gain the enlarged tangent group (A16);
  - the Reading A bibitem is dated 27 Sep.
- **The 28 Sep revision (29 → 38 pp)**, the gauge-field-origin revision
  (`spectral_route_2026-09/MANUSCRIPT_UPDATE_2026-09-28.md`; pre-edit snapshot
  `restatement_paper/before_2026-09-28/`).
  - New §5.1, "Where the gauge fields could come from": the KK line, Test FVS and Test HLS. Its
    conclusion is that the gauge fields are elementary.
  - New §9.3: Test M, T4, the (k_tr, n) map, and Test LD with LD-P.
  - Rows A17–A22.
- **The 29 Sep revision (38 → 40 pp).** New §5.2, the spin–Pati–Salam global form (check A23,
  `checks/restatement_checks4.py`).
  - Pre-edit snapshot: `restatement_paper/before_2026-09-29/`.
  - `checks/restatement_delivery_2026-09-29.py` passes 11/11.
  - Committed be43e4e.
- **The 7 Oct revision (40 → 33 pp): the cut to the kinematic answer.** It follows the 7 Oct decision
  to close the completion tests (`START_HERE.md`, "Since 27 September").
  - **Assembly.** It was built from the snapshot `restatement_paper/before_2026-10-07/` by
    `restatement_paper/checks/cut_2026-10-07_assemble.py`. Kept text is verbatim apart from declared
    substitutions, and the new blocks are in `checks/cut_2026-10-07/`.
  - **QA.** `checks/restatement_delivery_2026-10-07.py` passes 15/15, and an independent referee report
    (`checks/referee/REPORT_cut_2026-10-07.txt`) was dispositioned.
  - **Renumbering.** Theorem numbers changed; the README maps old to new. In particular:
    - the lock is now Theorem 7.5;
    - the Lorentzian composition is Proposition 5.1;
    - the global form is Section 6.2;
    - the vacuum assumption is Assumption 8.7.
  - **Historical references.** The numbers given above for earlier revisions refer to the full draft.
- **The Kac–Moody paragraph (7 Oct, later; 33 pp).** Section 9 records the K(E10) chirality kill
  test (`spectral_route_2026-09/notes/e_series_2026-10/NOTE.md`, committed 380a5d1).
  - It was applied by `restatement_paper/checks/ke10_paragraph_2026-10-07_apply.py` to the committed
    text of f063dd0. Check A26 and seven bibliography entries are new.
  - QA: `checks/restatement_delivery_2026-10-07_ke10.py` passes 12/12.
- **The fibre metric characterised by the diffeomorphism symmetry (10 Oct; 39 pp).** Section 2 gains Theorem `thm:gauge`
  (`spectral_route_2026-09/notes/lambda_from_geometry_2026-10-10/NOTE.md`).
  - The forms on Sym²T* that give the pure-gauge planes of light-like waves zero norm are the multiples of
    G_{−1/2}. No invariance or value of λ is assumed.
  - Main Theorem A keeps λ < −1/4 as its hypothesis; within that range the gauge condition characterises −1/2.
  - Refereed: −1/2 is characterised under a premise (the fibre metric is the graviton's field-space metric with
    null gauge modes), not derived. Within the DeWitt family part (b) is known (Giacchini–de Paula Netto–Shapiro 2020; Vilkovisky 1984).
  - The volume element is a second characterisation (Proposition `prop:volume`). Checks A27–A28 are new.
  - Applied by `restatement_paper/checks/gauge_metric_2026-10-10_apply.py` to 72c3ee9; QA
    `checks/restatement_delivery_2026-10-10_gauge.py`.
  - Standalone version: `gauge_metric_paper/gauge_metric.tex` (11 pp, row GM; no author line in this version).
  - Revised again after the outside review of the standalone paper (38 → 39 pp).
    - Theorem `thm:gauge` is in its general form: arbitrary B, any indefinite signature, an open set of null
      directions, (b) with any M.
    - Corollary `cor:conformalsign` is new; Γ is twice the differential.
    - A28 also cites the paper's ancillary checks (64/64).
- **Applied (16 Oct), on the author's instruction.** Remark `rem:sign` on the sign of the conformal mode: its origin
  in full diffeomorphism invariance, (P) over complex null covectors, and its contour reading, which holds for Λ ≤ 0
  only (41 pp). Seven edits by `restatement_paper/checks/sign_reading_2026-10-16/apply_draft.py --really --scope`;
  QA `restatement_delivery_2026-10-16_sign.py`. No independent referee pass was run; the remark was checked against
  the extension study and the gauge-metric paper's fourth version.
- **The submission draft (22 Oct; committed 95becf1).** A separate copy, `restatement_paper/submission_draft_2026-10-22/`
  (`CHANGES.md` is the guide); `restatement.tex` was not changed by it (both copies received the 30–31 Oct,
  1 Nov and 14 Nov edits).
  - Batch 1 (`working/apply_batch1.py`, 29 edits): the readiness items that need no decision, among them rem:sign's
    prior art and scope, Tests BAU-D and M-J, a statement on the use of language models and a 1,851-character arXiv
    abstract.
  - Batch 2 (`apply_batch2_overlap.py`): the overlap default. The proofs of `lem:quadric`, `thm:gauge` and
    `prop:volume` are cited to the gauge-metric paper, which must then be posted first.
  - Batch 3 (`apply_batch3_referee.py`): the fixes of an independent referee read (`working/REFEREE_2026-10-22.txt`:
    1 MUST, 2 SHOULD and 9 COULD), whose §7 is the referee pass on rem:sign (fit for submission after batch 3).
  - 41 pp, with a clean log; the labels and the pin-cites into Reading A are unchanged.
  - Not applied yet: the re-pointing of its Reading A citations (`RS_REPOINT_PLAN.txt` in the split folder), and its
    archive edits (`ARCHIVE_PLAN.txt` §7: the Archive bibitem, App. B's preamble, rows A24, A25 and A29, data
    availability), which wait for the DOI. Open: the companions' citations and the author's approvals in CHANGES.md.

## Gauge-metric paper (S1; submission version, not yet posted)

- **12 Nov (d1bffc9):** one bibitem changed, the companion entry `Restatement`, which now carries the crux's title as
  "companion paper, November 2026" (that title is now SHORT's). 31 pp, clean build. Not in the folder's README.
- **The LMS contour, 11–13 Nov:** `index_theorem_scoping_2026-11-11/` (with `referee/` and its DISPOSITIONS files) is
  the source of the standalones S2 and S2b (`standalone_papers/`), not of this paper.

- **Where:** `gauge_metric_paper/`, with a `README.md` that keeps the version history, newest first.
  `gauge_metric.tex` is self-contained, with its ancillary checks in `ancillary/gauge_metric_checks.py`. Its author
  line, L. McCurrach, dates from the submission version (21 Oct).
- **Versions:**
  - first and second, 10 Oct (the second, 11 pp, is in `before_2026-10-12/`; the first was titled "A gauge
    characterisation of the DeWitt metric and its Pati–Salam type");
  - third, 12 Oct (20 pp, 87/87; in `before_2026-10-15/`);
  - fourth, 15 Oct (30 pp, 134/134; refereed, `REFEREE_2026-10-15_v4.txt`; the seven new references checked in
    `CITATIONS_2026-10-15_v4.txt`). The fourth version is committed (c55f8f8) and kept in `before_2026-10-21/`.
  - submission version, 21 Oct (31 pp, 136/136; refereed, `submission_draft_2026-10-21/working/REFEREE_2026-10-21.txt`;
    committed b636e76; not yet posted). It adds the author line, a one-paragraph abstract of 1,902 characters,
    Austermann's correction notice and no-go, Remarks 5.2 and 6.5, new credits, references in first-citation order
    and a statement on the use of language models (`submission_draft_2026-10-21/CHANGES.md`).
- **What the fourth version adds**, from `extension_2026-10-15/REPORT.md` (directions A–F, 148/148, exploratory):
  - Thm 4.4, the reverse closure: gauge invariance and minimality in the (P) gauge force the Fierz–Pauli symbol, the
    Feynman weight and G_{−1/2}, without Lorentz covariance of the symbol. Prop 4.6: only −½ closes in its own gauge
    with a local weight.
  - Prop 3.6 and Rem 3.7: (P) over complex null covectors gives G_{−1/2} in every signature, Euclidean included. It
    fixes the conformal sign, not a contour.
  - Thm 6.3, Cor 6.4 and Rem 6.5: the canonical supermetric and the Liu–Marolf–Santos slice metric are one Schur
    complement. Agreement of their contour rule with thermodynamics needs ρ > 0, i.e. −1 < λ < −1/n, at the level of
    the symbol. For Λ > 0 the conformal-Killing gauge modes break the rule's premise.
  - Sec 10: the value of λ is invisible on shell; its sign enters through contour and phase prescriptions.
  - Not taken in: Theorem D (higher-derivative gravity and the BGKM condition), the other gauge theories, KSW
    allowability, Hořava.
- **Follow-up folders (15–16 Oct; exploratory and unrefereed; nothing in them is in the paper).** One line each;
  `START_HERE.md` has more.
  - `lms_positive_lambda_2026-10-15/` (43/43): for Λ > 0 the LMS rule fails on the cosmological side of de Sitter
    cavities for every α. On Sⁿ, with the volume mode and the conformal Killing vectors treated apart, it converges
    for α ∈ (−(n+3)/(n+1), −2/n), with an α-independent phase.
  - `lms_microcanonical_caps_2026-10-15/` (18/18) and `lms_microcanonical_constraint_2026-10-15/` (27/27):
    superseded by the next note. Their "ensemble effect" and α = −1 statements hold only when the period is
    integrated first.
  - `lms_microcanonical_representative_2026-10-15/` (18/18): the final verdict, Laplace-last. Black holes agree at
    every α in the window; de Sitter caps disagree at every α.
  - `matter_window_2026-10-15/` (73/73): Einstein–Maxwell keeps the window; for scalars LMS's premise is necessary,
    not sufficient.
  - `matter_window_ir_2026-10-15/` (26/26): on AdS black holes with a constant scalar, agreement needs a new infrared
    condition, K_IR ≤ 0.
  - `matter_window_hairy_2026-10-15/` (28/28): on hairy saddles no local criterion decides. Einstein block-diagonal
    metrics with C > 0 are safe, with one corner exception.
  - `einstein_block_diagonal_2026-10-15/` (25/25): that exception is a lens at the corner, present iff θ₁ < 0.
  - `mixing_threshold_2026-10-16/` (16/16): the trace–scalar mixing threshold, exact at the bifurcation,
    β₀ = √(C/K(λ)).
  - `subcritical_mixing_2026-10-16/` (22/22): on the subcritical and second-potential branches the threshold tends to
    β₀ iff the hairy branch is thermodynamically stable near the bifurcation; on g₄ = −3 there is none near it. The
    (t, p) system is a lower bound everywhere, and with β_E > 0 the corner fails on A_pp > 0 saddles too.
  - Related, outside this folder: `spectral_route_2026-09/notes/covariant_contours_2026-10-15/` (45/45, refereed).
    Gauge-covariant contours along the signature path; the 18 Sep observer-polarisation reading fails.
- **Build:** `pdflatex gauge_metric.tex` (MiKTeX), twice. The log has no error, warning or over/underfull box.

## Monolith

- **Build:** in `paper/`, run
  `./tectonic.exe --only-cached --keep-logs sm_from_lorentzian_metrics_standalone_clean.tex`,
  the engine the build records name (`--only-cached` keeps a fresh Tectonic
  from fetching and changing the PDF hash the validators depend on).
  `tectonic.exe` is not in git; download Tectonic if it is missing. Then copy
  the PDF to `output/pdf/`, because validators require that mirror to be
  byte-identical, and write a new `paper/MONOLITH_*_BUILD_*.json` record,
  following the 14 existing ones.
- **What it covers:** phases I and II up to 8 Sep, section 3.20. Nothing from
  9 Sep onwards is in it.
- **Known errors in its topological sector** (25 Sep topology review, §1 and
  §4; the monolith is frozen and was not edited).
  - The "SM Wilson line" of thm:Wilson (l.11301) is incompatible with a
    constant ν_R vev: ν^c picks up the phase ω².
  - rem:center-resolution (l.26581–26647) uses the statistics orientation
    that rem:orientation-status rejects.
  - With the textbook orientation, the actual S³/T* selects the maximally
    twisted sector, not the SM.
  - Agent A1's further tensions (η on S³/T*, the orbifold parity count) are
    listed in the review's `working/agent_A1_monolith_topology_inventory.txt`
    §4, unverified.
- **Deposit:** `publication/monolith/` is the frozen 21 Aug deposit, 465 pp,
  built through Gate 683. No DOI is recorded anywhere in the repo. Do not
  re-run `scripts/489_build_publication_packages.py`, which overwrites the
  deposit.
- **Working copy:** there is exactly one, in `paper/`.
  `context/monolith.md` lists the validators and records that depend on it.

## PDF freshness

The 7 Sep construction repair edited four sources without rebuilding their
PDFs. Three were rebuilt in place on **2026-09-22** with MiKTeX `pdflatex`,
three passes each, from the unchanged 7 Sep sources:

| paper | pages | log |
|---|---|---|
| P1 `series/paper1_kinematic_core` | 27 | no error, no undefined reference, no warning, no overfull box |
| O `overview/metric_bundle_overview` | 18 | the same |
| C `spectral_algebra_paper/y14_cartan_spin_finite_algebra` | 27 | the same |

Each page count matches the verification-only build of 7 Sep in
`tmp/whole_construction_repair_2026-09-07/build/`, whose hashes are pinned in
`audits/CONSTRUCTION_REPAIR_MANIFEST_2026-09-07.json`. Those pinned builds and
the deposit copies in `publication/` were not touched; the manifest pins the
`.tex` sources, which did not change until P1's citation edit of 27 Sep. P1
was rebuilt again on **2026-09-27** after that edit (27 pp, the same clean
log); its pre-edit source, PDF and log are in `series/before_2026-09-27/`, and
the manifest's P1 hash now records the 7 Sep source. C was edited on **2026-11-01** (Test MC; 29 pp, the same
clean log); its pre-edit source and PDF are in `spectral_algebra_paper/before_2026-11-01/` with
`SNAPSHOT_SHA256.json`, and the manifest's C hash now records that 7 Sep source. Note that the deposit copy of C is the
older 26-page build, so `publication/spectral_series/` and
`spectral_algebra_paper/` now differ, as they already did for the source.

**K** (`kinematic_core/`) is still stale, deliberately: it is superseded and
its README says "DO NOT RELEASE", so there is nothing to rebuild it for.

## Copies and snapshots

| where | what | status |
|---|---|---|
| `publication/monolith/`, `publication/spectral_series/` | the 21 Aug deposit build: monolith, C (pre-repair), AP and FM, with zips and Zenodo text | frozen deposit; scripts 494/585/586/589/594/598/601 read it |
| `output/pdf/` | byte-identical mirrors of M, T and F, plus the radion sheet | live mirrors; validators compare them |
| `spectral_algebra_paper/*.zip`, `spectral_algebra_paper/package_src/`, `spectral_algebra_paper/package_stage/` | older deposit bundles (23 Jul – 2 Aug) | frozen |
| `tmp/*_2026-09-0*/before/` | monolith pre-edit snapshots, one per phase-II pass | validator inputs; keep |
| `tmp/whole_construction_repair_2026-09-07/` | pre-repair copies of the monolith, P1, O, K and C, plus the fresh builds | validator inputs; keep |
| `spectral_route_2026-09/results/*_before/`, `*_original_sources/` | Reading A pre-edit snapshots (the latest, `paper_edits_2026-09-27_before/`) | route evidence |
| `restatement_paper/before_2026-09-26/` … `before_2026-10-07/` | restatement pre-edit snapshots, one per revision (`before_2026-10-07/` is the full 40-pp draft) | revision evidence |
| `gauge_metric_paper/before_2026-10-12/`, `before_2026-10-15/` | the gauge-metric paper's second and third versions: source, PDF, README, ancillary checks and their log | revision evidence |
| `gauge_metric_paper/before_2026-10-21/`, `submission_draft_2026-10-21/` | the fourth version; the submission version's change record, referee report and arXiv layout | revision evidence |
| `restatement_paper/submission_draft_2026-10-22/` | the restatement's submission draft, a separate copy (`working/` holds the batches, the referee report and the diffs) | draft |
| `spectral_route_2026-09/paper_reading_A_split_2026-10-22/frozen/` | frozen copies of fg, the lock and the record, with literal cross-references, rewritten by `tools/freeze.py` | generated |
| `series/before_2026-09-27/` | P1 before its 27 Sep citation edit | revision evidence |
| `archive/backups/`, `archive/monolith_backups/`, `archive/backups/stray_2026-09-22/` | old monolith `.bak` copies | backups |
| `archive/output_pdf_stale/` | retired or older PDFs formerly in `output/pdf/` | archived 2026-09-22 |
| `archive/verification_2026-07/` | July verification packages (monolith snapshots) | archived 2026-09-22 |
| `crux_paper/working/before_2026-11-12/`, `crux_paper/working/test_*` | the crux before its 12 Nov edits; the build copies used to test each set of replacements (`test_currency_2026-11-12/` committed in 503fa39) | revision evidence |
| `release_2026-11-12/` | the 12 Nov archive builder and its zip (crux + GM + the tracked record; built from an uncommitted tree) | superseded by the 13 Nov set; rebuild before deposit |
| `big_paper/working/big_before_*.tex` | BIG before each merge or fix set (tree, parts, part3, bb_credit, short_fixes, s5_fixes, corF, s3_fixes, audit_fixes; the last is untracked) | revision evidence |
| `short_paper_2026-11/short_pre_referee_2026-11-13.tex`, `short_before_audit_fixes_2026-11-14.tex` | SHORT before its referee pass and before the 14 Nov audit edits (the latter untracked) | revision evidence |
| `standalone_papers/*/S*_pre_referee_2026-11-13.tex`, `S2_lms_contour/S2_before_split_2026-11-13.tex`, `S3_lock/removed_sec7_2026-11-13.tex` | the standalones as refereed; S2 before the S2b split; S3's removed Section 7 with the corrected Prop 7.5 wording | revision evidence |

## Predecessor material outside this repository

The parent folder (`../`, i.e. `TOE/`) holds the programme before v94, and
none of it is tracked here:
- `../paper/`: eleven standalone papers of 2–3 May (algebraic core, three
  generations, Higgs kinetic hierarchy, low-scale seesaw, LR parity, and
  others)
- `../paper_I/` … `../paper_V/`: a five-paper series of 3 May, with zips
- `../metric_origin_v68/` … `v90/`: versions of 30 Apr – 23 May
- `../v93/sm_from_lorentzian_metrics_v93.tex`: 5 Jun
- a Lean project (`MetricOrigin/`, `lakefile.toml`)
- `NEXT_SESSION_PROMPT_V95.md`: 20 Aug. It predates phases II–IV, so its plan
  is stale.

## Open questions for the authors

- The posting order is set in PAPER_PLAN.md ("Order"); still open: the arXiv endorser for gr-qc (S1 first).
- The Cartan paper: the question of posting it before fg is moot (fg is retired as a posting target and no paper of
  the 13 Nov set cites `[Finite]`). Whether it is posted at all is not decided in the record.
- Which paper owns the lock theorem: answered 13 Nov (D1): S3 owns the proofs; BIG states and cites them (BIG does not
  yet have bibitems for S3, S4 or S5).
- The evidence archive: one Zenodo DOI shared by BIG and SHORT (the `Record` bibitem); the 12 Nov builder must be
  rerun from a committed tree; the Zenodo account and ORCID are still open.
- Titles: chosen 13 Nov under the author's delegation (PAPER_PLAN.md); S2 and S4 accepted by the author; the others
  and the final reading are the author's.
