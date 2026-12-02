# S4: Real mass shells and the finite Krein structure of the Pati–Salam spectral triple (draft, 13 Nov 2026; refereed and revised 13 Nov)

**Title accepted by the author, 13 Nov ("accept both titles").** Old title: "A Lorentzian real structure for the Pati–Salam spectral triple". New title (referee S1): "Real mass shells and the finite Krein structure of the Pati–Salam spectral triple". Reason: the positive datum (J₋, γ_F) is Barrett's composition and the finite datum of Besnard–Brouder 2021 / Bizi 2018; the paper's own content is the eight-case classification by real shells and the tachyon no-go for the Clifford-natural Krein form (J₊, χ₋). The referee's alternative was "Which finite Krein structure? Real mass shells for the Lorentzian Pati–Salam spectral triple".

**Referee pass (13 Nov).** `REFEREE_S4_2026-11-13.txt` (5 MUST, 9 SHOULD, 9 MINOR); dispositions in `DISPOSITIONS_S4_2026-11-13.txt`; pre-referee copy `S4_pre_referee_2026-11-13.tex`. The referee's independent spot check is `anc/referee_ref_spot.py` with its output `anc/referee_rerun_out.txt` (it reads nothing from this folder; it reproduces all menu dimensions, shells, Prop 6.4 closed forms and V).

Standalone paper S4 of `PAPER_PLAN.md` (decision D1: S4 owns the full proofs; `big_paper/big.tex` Prop.
`prop:lorentzian` and Rem. `fin:ko-six` state the results and should cite S4).

## Files

| file | what |
|---|---|
| `S4.tex`, `S4.pdf` | the paper, 19 pp after the referee revision, built with three pdflatex passes: no errors, no undefined references or citations, no overfull boxes (4 underfull hboxes) |
| `S4_pre_referee_2026-11-13.tex` | the draft as refereed |
| `REFEREE_S4_2026-11-13.txt`, `DISPOSITIONS_S4_2026-11-13.txt` | referee report and one-line dispositions |
| `anc/s4_check.py` | independent verification script (NumPy only; imports nothing from the record) |
| `anc/s4_check_output.txt` | its output (ends with the summary line); rerun after the revision: `anc/s4_check_output_rerun.txt` |
| `anc/referee_ref_spot.py`, `anc/referee_rerun_out.txt` | the referee's independent spot check (Jordan–Wigner gammas in a random unitary basis) and its output |
| `NEW_REFS.txt` | references not in fg's or big.tex's checked bibliographies, with their verification status |

## What the paper claims

- **Prop 3.2** (real structures): Cl(6,4) has exactly two Clifford-compatible antiunitaries up to phase, J₊ (J²=1, KO 6) and J₋ = γ_F J₊ (J² = −1, KO 2); both anticommute with χ₊, γ_F and commute with χ₋.
- **Lemma 3.4** (normal form) and **Lemma 4.2** (the eight menus): explicit block form; menu dims 272/240 by κ_F; Hermitian parts 272, 0, 128, 144 (J₊) and 240, 0, 128, 112 (J₋) for β_F = 1, γ_F, χ₊, χ₋; Majorana block symmetric iff κ_F = +1.
- **Prop 4.4**: generators χ₋-Krein-self-adjoint and χ₊-Krein-anti-self-adjoint; Spin(6,4) preserves χ± Krein forms, only Spin(6)×Spin(4) preserves 1 and γ_F; Γ(v) ∈ M(J₊,χ₋); χ₋D_dir = −iΓ(y)γ_F (the referee's twisted form); Γ(v) ∉ M(J₋,γ_F), χ₊Γ(v) ∈.
- **Prop 4.5**: M(J₋,γ_F) = γ_F M_E = i M_E = χ₊ M(J₊,χ₋).
- **Lemmas 5.1–5.8**: base signs (4,6); composed signs (−ε_F, 1, −κ_F, −1); rest-frame reduction (T, E² ∈ −spec D_F²); Weyl identity; kinetic metric; transpose rule; nonvanishing Grassmann action iff κ_tot = −1.
- **Theorem 6.1** (classification) = big.tex Prop. `prop:lorentzian` (i)–(iii). (P1) iff β_F = γ_F; (P2) ⇔ (P4) ⇔ κ_F = +1; (P3) iff β_F ∈ {γ_F, χ₋}; (P1)∧(P2) already force (J₋, γ_F).
- **Prop 6.4**: closed-form neutrino shells for (J₊,χ₋): E² = −((M_R ± √(M_R² − 4m_D²))/2)², none real for m_D, M_R > 0; Euclidean seesaw for (J₋,γ_F).
- **Prop 6.5**: no Lorentz-invariant mass term 1⊗Y₁ + χ_M⊗Y₂ repairs (J₊,χ₋).
- **Prior art (after the referee pass).** (J₋, γ_F) itself, with D_F = γ_F D_E, the symmetric Majorana block, Majorana–Weyl fermions and a nonvanishing action, is in Besnard–Brouder, PRD 103 (2021) 035003, §III eqs. (22)–(24), (28), (30), (43), and Bizi's thesis (arXiv:1812.00038, §§7.2, 8.1, 8.3); the composition is Barrett's (2007). Thm 7.1(a)–(c), (e), (f), Cor 7.2, Cor 4.3's transpose criterion and Lemma 5.8 are recovered, not new. S4's new content: the Cl(6,4) framing (J± the only Clifford-compatible real structures, χ± the uniform Krein forms); the eight menus and the real-shell criterion (P1); (J₋, χ₊) has the same (m_F,n_F) = (6,2) as (J₋, γ_F), so BB's dimension bookkeeping does not fix the Krein form and (P1) separates them; the tachyon theorem for (J₊, χ₋) with closed-form neutrino shells and the no-go; the explicit unitary equivalence V with Barrett's encoding.
- **Theorem 7.1** (the composition (J₋,γ_F)): J = −J_M⊗J₊, β = β_M⊗1, signs (1,1,−1,−1); D_F = γ_F D_E; D = D_M⊗1 − 1⊗D_E on H₊; kinetic metric −1; Majorana–Weyl real form; MW action matrices; algebra/order zero/order one unchanged; Barrett's iD_E encoding via V = exp(iπγ_F/4). **Cor 7.2** (Majorana–Weyl).
- **Prop 8.1** (KO six): for p+q = 10, a KO-six Clifford real structure exists iff q is even; Cl(7,3) only KO 4. **Rem 8.2**: DeWitt fibre, λ < −1/4, condition (P) of GaugeMetric gives −1/2.

All proofs are analytic. Nothing is left as "verified numerically only"; the script is a cross-check.

## Where each proof comes from

| S4 item | record source |
|---|---|
| Prop 3.2, Lemma 3.1 | fg `frozen/fg/sec2_fibre.tex` Prop 2.6 (`prop:J`), whose existence step was "checked by products of gammas (A.2)". S4 replaces this by an analytic existence proof (Cl(6,4) ≅ M₃₂(ℝ), averaged inner product). |
| Lemma 4.2 | fg `sec4_lorentzian.tex` Thm 4.2 (`thm:menu`) and `RESULTS_2026-09-26_reading_A_lorentzian_repair.md` Q1 table (dims and Hermitian parts were numerical there: `scripts/rar_repair.py`, `results/rar_repair_run1_output.txt`). S4's normal-form proof is new and analytic. |
| Prop 4.4 | fg Props 4.4 (`prop:vectors`), 4.9 (`prop:wick`); referee M2 (`working/REFEREE_fg_2026-10-22.txt`, SPLIT.md §9). |
| Prop 4.5 | fg Thm 4.6(a), Prop 4.9(ii); `lorentzian_repair_certificates.py` C3. |
| Lemma 5.4 (rest-frame reduction) | fg Thm 4.3(a) proof; repair protocol claim (d). |
| Lemma 5.5 (Weyl identity), Remark 6.3 | fg Thm 4.5 proof and eq. (weyl-form); repair protocol §6 "plain-language form". |
| Lemma 5.6 (kinetic metric) | fg Thm 4.3(b). |
| Lemmas 5.7, 5.8 (transpose rule, action) | fg Thm 4.8 (`thm:fermionic`) proof. |

(Numbering corrected after the referee pass, m6: Def. 5.2 shares the theorem counter.)
| Thm 6.1 | fg Thms 4.5(i)–(ii), 4.6(f); big.tex `prop:lorentzian`; repair results Q1 (UNIQUE REPAIR). |
| Prop 6.4 | fg Thm 4.5(ii); `lsa_job1` (Job 1, `RESULTS_2026-09-26_lorentzian_spectral_action.md`); certificates C5. S4 gives the 2×2 block derivation. |
| Prop 6.5 | fg Thm 4.5(iii); repair results R-NG. |
| Thm 7.1 | fg Thm 4.6 (`thm:repair`), Thm 4.8(b); repair Q2 checks A–H, R-EQ, R-RECON; erratum of 30 Oct (Pfaffian; D_F² = −D_E²). |
| Prop 8.1, Rem 8.2 | fg Prop 2.6 (Cl(7,3) case), big.tex Prop. `prop:inertia`, Rem. `fin:ko-six`. |

Checked for later corrections: the repair RESULTS file's erratum (30 Oct; K-1 Pfaffian, K-2 D_F² = −D_E²) is incorporated (Section 9 bullets "bosonic dynamics" and "fermionic prescription"); `notes/spectral_action_audit_2026-10-30/NOTE.md` §7.1 (only the doubling sentence touches this material; incorporated); no DISPOSITIONS file exists in `notes/lorentzian_spectral_action_2026-09-26/`, `notes/module_choice_2026-11-01/` or `notes/carrier_nondegeneracy_2026-11-01/`.

## What was checked

- `anc/s4_check.py` rebuilds everything from Pauli matrices with its own gamma construction and checks every numbered statement except the one-line first-order identities of Thm 7.1(g) (see App. A of the paper). Run: `python s4_check.py > s4_check_output.txt` (Python 3.11.9, NumPy 2.3.3 here; a few minutes).
- The record's own certificates (`spectral_route_2026-09/results/lorentzian_repair_certificates_run1_output.txt`, ALL PASS) agree with S4 on every shared number (menus 272/240, Hermitian parts, neutrino closed forms, s = +1).
- The record's numbers (Q1 table of the repair file) match S4's analytic Lemma 4.2 exactly.

## Discrepancies found (reported, not fixed outside this folder)

Status after the referee pass (m7): items 1, 2 and 7 were already fixed in big.tex before the referee read it, except the sentence before Prop. `prop:lorentzian` equating the Euclidean finite Dirac operators with D_E(φ,H), which was fixed on 13 Nov together with the Besnard–Brouder/Bizi credit (see `big_paper/README.md`). Items 3, 4, 6 confirmed by the referee and stated in S4 (item 6 now also in the paper, after β_M = −γ⁰); item 5 confirmed by Crossref.

1. *(stale; fixed in big.tex)* **big.tex Prop. `prop:lorentzian`(iii)**, "Its admissible operators are D_F = γ_F D_E(φ,H)": the admissible operators (the menu, as defined in the proposition) are γ_F D_E for *all* D_E in the 272-dimensional Euclidean menu; the Chamseddine–Connes operators D_E(φ,H) form an 80-dimensional subspace. Suggest "are D_F = γ_F D_E, D_E Hermitian, odd and J₊-real, among them γ_F D_E(φ,H)". (big.tex also says before the proposition "The proposition below concerns this whole menu" about the D_E(φ,H) family.)
2. *(stale; fixed in big.tex)* **big.tex "Idea of the proof"** says "the rest-frame mass shells are real exactly on its anti-Hermitian part". True for elements that are purely Hermitian or purely anti-Hermitian; a mixed element has non-normal T. S4 states (i) for the whole menu and proves it via the Hermitian part.
3. **fg Thm 4.5(iii) / record R-NG**, "no Lorentz-invariant mass term gives a colour-odd direction a real shell": a combination Y₁ = −Y₂γ_F of the two channels vanishes on H₊ (both channels reparametrise one space on H₊; fg Thm 4.8(d) says so). Such a term has only the trivial shell E = 0. R-NG checked basis elements of each channel separately. S4 Prop 6.5 states it for terms nonzero on H₊.
4. **fg Thm 4.5(ii)**, "every neutrino shell is non-real": needs m_D > 0 and M_R > 0 (at M_R = 0 the shells are real Dirac shells; at m_D = 0 there is an E = 0 shell). S4 states the hypotheses.
5. **BBB title**: fg has "…with applications to…", big.tex "…with application to…". S4 follows big.tex.
6. **Kinetic metric sign**: fg/record call (J₋,γ_F)'s kinetic metric "definite"; it is −1 (negative definite) in these conventions (β_M = −γ⁰). Consistent across fg, big and S4; mentioned so the sign convention is a conscious one.
7. *(stale; fixed in big.tex)* **big.tex Rem. `fin:ko-six`** attributes "KO-six exists on λ < −1/4 and not on λ > −1/4" to Prop. `prop:real`; strictly the Euclidean-base analogue differs (inertia (10,0) for λ > −1/4 has q = 0 even, so KO 6 exists there). Harmless for a Lorentzian base, which is the only case used.

## Open questions for the author

- **Q0.** Title accepted by the author, 13 Nov.
- **Q1.** The "Use of large language models" section is copied from big.tex with its cross-references redirected (referees → "of that record", scripts → App. A). Confirm the wording; its draft note stays until you do (referee m9: delete before posting). S4 has now had one referee pass (13 Nov). *14 Nov (record update): on 13 Nov (3694105) the section was replaced by the common "Use of generative AI" section (S4.tex l.1052); `\draftnote` is defined but unused (PAPER_PLAN.md, "Titles and AI disclosure").*
- **Q2.** *(answered)* The novelty draft note was removed: the referee's novelty pass (N1–N7 below) is done and the introduction's "What is new" paragraph is the referee's replacement text.
- **Q3.** *(referee S9 applied)* Remark 8.2 now ends at "inside this branch"; the Austermann sentence moved to the introduction's parenthesis. GaugeMetric is still cited in the remark.
- **Q4.** S4 does not reproduce fg's order-zero/first-order computations (equalizers 24/13/40); it proves only that they are the same for J₊ and J₋ (Thm 7.1(g)). Is that the right split with S3/big?
- **Q5.** *(answered)* Refereed 13 Nov; M1–M5 applied, so big.tex may cite S4.
- **Q6.** The "Record" bibitem cites the Zenodo archive with a DOI to be assigned, as big.tex does.

## Novelty questions (answered by the referee pass of 13 Nov)

Answers (from full texts, `REFEREE_S4_2026-11-13.txt` §NOVELTY): N1 YES — BB2021 §III has exactly (J₋, γ_F) (η_F = χ_F, eq. (23); J_F of KO 2, eq. (24); symmetric Majorana block, eq. (28); Majorana–Weyl, eq. (30); action, eq. (43)); "completely determine" is too strong, since (J₋, χ₊) has the same (6,2). N2 — Bizi's thesis §7.2 tabulates the allowed (n_F, m_F) and picks the "effectively Euclidean" η_F = χ_F (S4's kinetic definiteness on H₊); §8.3 discards ε_F = +1 because the Majorana term vanishes in his action; no shells or tachyons. BBB 2018 treats QED only. N3 — Barrett's construction confirmed (chirality ±i, m = −iM, removed by V). N4 — Bochniak–Sitarz and BWZ (abstracts): a different notion (β_F need not commute with the algebra); cited. N5 — van den Dungen: no classification, no tachyons. N6 — not examined by the referee. N7 — nothing found on tachyonic Majorana sectors for a uniform finite Krein form in the sources read.

- **N1 (critical).** Besnard–Brouder, arXiv:2010.04960 (PRD 103 (2021) 035003): the record's reading (from a fetch summary, flagged UNVERIFIED in `notes/missing_ingredients_2026-09-22/working/P1_ncg.md` §3.1) is that they take the finite fundamental symmetry η_F = χ_F = γ_F and include ν_R Majorana masses (B−L extension). If their real structure is, in BBB's bookkeeping, our J₋ (equivalently the composed −J_M⊗J₊), then the *positive* datum (J₋,γ_F) is theirs, and S4's novelty is the classification, the tachyon theorem for the fibre's own Krein form, and the Cl(6,4) framing. Read §§2–4 and the eqs. 17, 24, 34, 70, 74 the record mentions.
- **N2.** Bizi's thesis (arXiv:1812.00038) and Bizi–Brouder–Besnard (arXiv:1611.07062) §§ on the Standard Model: do they tabulate which finite (J, η) give a Krein-self-adjoint D_F with real spectrum/Majorana terms? BBB's Table 2 lists the uniform readings only (fg Table 2 notes γ_F is outside its uniform class).
- **N3.** Barrett (hep-th/0608221) already has KO 6 finite × Lorentzian, J² = 1 total, Majorana–Weyl, and the iχ⊗D_E encoding. S4 Remark 7.3 says the composed real structure is Barrett's; check that Barrett's fermion action and mass sign agree with Thm 7.1(c),(f).
- **N4.** Bochniak–Sitarz (arXiv:1804.09482) and Bochniak–Williams–Zalecki (arXiv:2002.04506): finite pseudo-Riemannian structures for SM and Pati–Salam; the latter "separates leptons from quarks". Check whether either derives the γ_F-type finite Krein form or tachyonic Majorana sectors.
- **N5.** Van den Dungen (Krein spectral triples and the fermionic action) — any classification of finite fundamental symmetries against real spectra?
- **N6.** Twisted approach (Devastato–Farnsworth–Lizzi–Martinetti; Martinetti 2026, arXiv:2603.03216 "Twisted Standard Model and its Krein structure"): the twist induces a fundamental symmetry; is it χ₊-type (tachyonic in our sense) or γ_F-type?
- **N7.** Is "imaginary mass shells of the Majorana sector under a West-coast/uniform finite Krein form" stated anywhere (search: "tachyon" + "Krein" + "noncommutative"; "Majorana" + "fundamental symmetry" + "Lorentzian spectral triple")?
