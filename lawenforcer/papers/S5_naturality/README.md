# S5: No natural gauge field from a Lorentzian metric (draft, 13 Nov 2026; refereed once, 13 Nov, all MUST/SHOULD applied)

Standalone paper S5 of `PAPER_PLAN.md`: the naturality theorem and the lemmas on the graviton's fibre. The partner
lock moved to S3 on 13 Nov and is not here. `big_paper/big.tex` §`gauge:sub:natural`, §`gauge:sub:lemmas` and
Rem. `gauge:rem:spin` state these results; S5 gives the full proofs.

## Files

| file | what |
|---|---|
| `S5.tex`, `S5.pdf` | the paper, 14 pp after the referee read; three pdflatex passes; no errors, warnings, undefined references, or overfull/underfull boxes |
| `S5_pre_referee_2026-11-13.tex` | the draft as refereed |
| `REFEREE_S5_2026-11-13.txt` | referee report (4 MUST, 8 SHOULD, 8 MINOR); minor revision, mathematics sound |
| `DISPOSITIONS_S5_2026-11-13.txt` | how each referee item was handled (takes precedence over the report) |
| `NOVELTY.txt` | the novelty check (step 1), with the verdict and the residual risk |
| `NEW_REFS.txt` | references not in big.tex, with how each was verified |
| `anc/s5_checks.py`, `anc/s5_checks_output.txt` | independent exact checks C1–C5 (SymPy; imports nothing from the record); C1 extended to n = 6 after referee m4; 17/17 PASS (13 Nov rerun, 77 s) |
| `anc/s5_checks_run2_output_before_n6.txt` | the 15/15 run before n = 6 was added |
| `anc/referee_ref_check.py`, `anc/referee_ref_check_output.txt` | the referee's independent floating-point check (Thm 4.1(a) for n = 3, 4, 6; Lemma G step (i)), rerun 13 Nov: same output as in the report |
| `anc/s5_checks_run1_output_C2_bug.txt` | first run: C2 failed due to a script bug (group tensor product used instead of the Lie-algebra one); fixed, rerun |
| `anc/record_reruns_2026-11-13/` | logs of the record's scripts rerun on 13 Nov: LN 13/13, spin lemma ALL PASS, gauge-plane, variants, frame-plane, Lemma F checks ALL PASS |

## Novelty outcome (details in NOVELTY.txt)

The ingredients are standard: Lemma 2.1, Wang's theorem, Peetre, the first fundamental theorem, Schur. The Euclidean
self-dual connection and BPST are known, and so is the complex self-dual split in Lorentzian signature (Plebański,
Ashtekar). Lemma S is textbook (Barnes–Rivers, van Nieuwenhuizen, Stelle, Riegert). The search did not find the
assembled theorem anywhere. The natural-operations literature (Epstein, Stredder, Gilkey, Slovák, KMS,
Navarro–Sancho) classifies natural tensors and natural frame-bundle connections in a signature-blind way; natural
connections on compact-structure-group bundles are not treated there. The draft therefore presents the result as a
careful statement of folklore with proofs, and the abstract says so. Residual risk: MathSciNet, Terng 1978 in full,
Gilkey's book, and the gauge-natural-bundle literature (Eck; Fatibene–Francaviglia) were not read.

## Claims, sources, grades

Grades: **T** = proved in S5 (proof in the paper); **T, rec** = proof in the paper, taken from the record, refereed
there; **R** = the record's result, stated with an outline only; **L** = literature.

| S5 item | content | grade | record source |
|---|---|---|---|
| Lemma 2.1 | so(1,n−1) → compact type is zero | L (standard), proof given | LN Lemma 1 |
| Def 2.2 | metric-natural; regular; frame-associated; differentiable at η | — | LN §1; H3N (P2)–(P3) |
| Thm 3.1 (A) | trivial on Mink/dS/universal AdS; flat if locally isometric | T, rec | LN Thm A (referee MUST 1 applied) |
| Prop 3.2 (W) | wild structure groups with a positive YM term | T, rec | H4/H7 note §2.3 Lemma W (2 rounds) |
| Thm 3.3 (B) | frame class: ρ = 1, composites d + A_g | T, rec | LN Thm B |
| Thm 3.4 (C) | compact isotropy acts trivially; FRW flat (regular) | T, rec | LN Thm C |
| Thm 4.1 (D)(a) | F⁽¹⁾ = 0 for every local rule differentiable at η, all n ≥ 3 | **T, new short direct proof** generalising H3N Prop 1 step 3 (Peetre for the tempered kernel, all n); also follows from linearised-Riemann generation (BBH 2000); refereed once (this paper's read); checked C1 n = 3–6 | LN Thm D gets it via (b)+(c); H3N Prop 1(c) for n = 4 |
| Thm 4.1 (b) | class B: A⁽¹⁾ = Σ X_i d(c_i(□) R_lin) | T, rec | LN Thm D, K5b/K5d |
| Thm 4.1 (c) | regular: same up to first-order gauge (Whitehead) | R (outline) | LN Thm D |
| Cor 4.2 (F) | propagating compact gauge bosons are not metric-built, **if first-order excitations, not composites of metric fluctuations, and with the structure-group hypothesis of Thm A / Prop W** (referee M1) | T from (a) + premise | LN Cor F (corrected 13 Nov) |
| Prop 5.1 (E) | Euclidean self-dual LC; BPST; all fails | L + T; checked C2 | LN Prop E |
| Prop 6.1 | non-local rules: F⁽¹⁾ = X_E d(E∗v) + X_H d(E₁∗v) | R (outline) | H3N Prop 1 (refereed once) |
| §6 text | light-cone rule on asymptotically flat class; non-regular rules | R | H3N Prop 2; H4/H7 §2.2 |
| Prop 7.1 | zero centraliser | T (Schur); checked C3 | specialness audit §6.4 (exploratory, refereed 29 Oct); BIG `prop:centraliser` |
| Lemma 7.2 (G) | gauge planes, Diff/TDiff/WTDiff/Diff×Weyl | T for Diff (**new analytic proof**, refereed once in this paper's read); computed for the other three (C4, record G2–G4) | H4/H7 §3.3 |
| Lemma 7.3 (F) | Lorentz-invariant vacua | T, rec | H4/H7 §3.3 |
| Lemma 8.1 (S) | spin content around Minkowski | L (textbook), proof given; checked C5 | dof_lemma NOTE (refereed once) |

## Discrepancies with BIG and the record (S5 edits nothing outside this folder)

1. **[Closed 13 Nov: BIG now reads "up to a first-order gauge transformation".]** **BIG Thm `gauge:natural`(ii)** says that for a *regular* rule the first-order perturbation *is*
   Σ X_i d(c_i(□)R_lin). The record (LN Thm D, the Whitehead step) gives this only after a first-order gauge
   transformation. S5 Thm 4.1(c) says "after a first-order gauge transformation". The field-strength conclusion is
   unaffected. Suggest adding "up to a gauge transformation" in BIG.
2. **BIG §`sup:sub:open`** calls Lemmas G and F "refereed once". The H4/H7 note (§6, §7, `working/referee_round2.txt`)
   says they were refereed in two rounds. One of the two is wrong.
3. **BIG's theorem omits Theorem C (FRW) and Theorem B (composites in the frame class).** BIG mentions FRW only in
   the composites caveat. The brief's summary ("composites in the frame class; flat on FRW") matches LN, not
   BIG's statement. S5 states both.
4. **Proof route for Thm D(a).** S5 proves F⁽¹⁾ = 0 directly for every n ≥ 3, without (R), class B or Whitehead. The
   record has (a) only through (b)+(c) (LN), or for local rules in n = 4 through H3N Prop 1(c). Same conclusion,
   new route, not refereed. If accepted, the record's H4 clause (a) argument extends to all n ≥ 3.
5. **Lemma G for Diff.** The record's proof is computational (G1: twelve null planes give the scalars). S5 adds a
   short analytic proof (N_k ∩ N_ξ = ℝ k⊙ξ; Baire on the null cone). TDiff/WTDiff/Diff×Weyl are still computational.
6. **Weyl shift normalisation.** BIG writes h ↦ h + σg; the record writes h → h + 2ση. This is immaterial.
7. **LN §6 literature.** LN lists Epstein, Stredder, KMS, Eck, Fatibene–Francaviglia. S5 adds Slovák 1989/1992,
   Navarro–Sancho, Navarro–Navarro, Terng, Gilkey, Wang, Peetre, Cutler–Wald, McGlinn, O'Raifeartaigh. No record
   claim changes.

No DISPOSITIONS file exists in `lorentzian_naturality_2026-10-12/`, `door_h3_nonlocal_2026-10/`,
`doors_h4_h7_scoping_2026-11-03/` or `dof_lemma_2026-11-12/`. The referee dispositions inside the notes are applied
in the notes as they stand. The dated annotations (LN §4: 24 Oct H3, 3 Nov H4) are reflected in S5 §6.

## Open questions (also in S5 §9)

- Is there a universal non-local rule with the light-cone linearisation?
- Do the FRW and linear statements hold for local, non-regular rules beyond those differentiable at η?
- Lemma S beyond n = 4, on dS/AdS, and under TDiff: not checked.
- Lemma G with mixing actions on other frame fields (tetrad, several vectors): not computed.
- Before submission: the author writes and confirms the LLM statement (now a `\draftnote` placeholder) and confirms
  the "folklore" framing; remaining CHECK items of NEW_REFS.txt (Gilkey1984, Weyl1939 from memory; Hilgert–Neeb
  theorem number). The referee pass of 13 Nov is done (see DISPOSITIONS_S5_2026-11-13.txt). *14 Nov (record update): the LLM statement is no longer a placeholder: on 13 Nov (3694105) it became the common "Use of generative AI" section (S5.tex l.632); `\draftnote` is defined but unused (PAPER_PLAN.md, "Titles and AI disclosure").*

## Referee read, 13 Nov 2026

One adversarial referee (REFEREE_S5_2026-11-13.txt): the mathematics is sound; minor revision. All 4 MUST and 8 SHOULD
items applied, and MINOR m1–m7 applied (m8: no change, as the referee said). Main change (M1): Corollary F now needs the
structure-group hypothesis and the premise that the gauge bosons are first-order excitations, not composites of metric
fluctuations; "the premise is data" was false as worded. Propagated the same day to big.tex (Cor `gauge:corF` and
its prose) and to the record (LN NOTE and the other notes with the same wording), struck through with a dated
correction.
