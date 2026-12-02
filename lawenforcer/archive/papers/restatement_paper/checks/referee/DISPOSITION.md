# Disposition of the review findings (orchestrator, 23 September 2026)

Two independent reviewers checked the first build of `restatement.tex`:
- **sources and citations:** `REPORT_sources.md`;
- **proofs and numbers:** the scripts `rp1`–`rp5` and their outputs, with the write-up in `REPORT_proofs.*`.

The proof reviewer was cut off by the account usage limit after running rp1–rp5 and was resumed to write up. Its
rp5 mismatch for Prop 8.2 was re-tested by the orchestrator (`rp5b_bag_symmetric.py`); see §2.

## 1. Sources and citations (`REPORT_sources.md`)

All accepted unless marked. "Verified" means the orchestrator checked the source text itself.

| # | finding | action |
|---|---|---|
| 1 | Thm 4.2 overstated: Finite's carrier is not the Chamseddine–Connes module (Finite Thm 7.6, Prop 7.7); Reading A Prop 3.1 compares three assignments only | **verified** in Finite l.1785–1827 and Reading A `sec3_triple.tex`; Thm 4.2 rewritten as (i) algebra selection (Finite Thm 9.1(ii), Thm 4.6) and (ii) the three-assignment order-zero result; "finite geometry" → "finite algebra" in the abstract, §1.1, §1.3, the conclusion and the closing sentence |
| 2 | Cor 5.2: Porrati does not support the sentence | replaced by BDGH (no cross-couplings, with its assumptions), Weinberg–Witten (charged massless |h|>1/2 with covariant current) and Coleman–Mandula; Porrati removed; Weinberg–Witten added |
| 3 | Main Thm F overstated | bag clause now says area-suppressed and that bulk plus boundary still prefer spread; the dichotomy is restricted to the four outsides tested; the matching sentence was added after Prop 8.2 |
| 4 | Rem 7.3: Boyle–Farnsworth and "refinements are new" | reworded (one of four branches; new to this programme, novelty against the literature unchecked) |
| 5 | setting and cutoff class | the abstract now states "constant fields in flat space" and "admissible cutoff". "Admissible" is defined before Lemma 6.4 and widened to finite complex measures on Re τ ≥ c > 0, which covers damped oscillating cutoffs; the proof extends by analyticity in τ. Thm 6.5 separates the identity (any f with finite moments) from the gauge interpretation (admissible f). Main Thm D and the conclusion were updated, and Rem 6.6 notes that Reading A states Thm 7.3 for general f |
| 6 | aether coefficients | reduced Planck mass stated; the field is the observer's polarisation with its induced kinetic term; the c₃ = −c₁ caveat was added |
| 7 | Rem 6.6: independent check at M = 0.3, 34 of 40 sign-changing | corrected |
| 8 | Rem 8.8: Ψ_f wording | corrected |
| 9 | Karimi precision and hedge | §1.3 hedged ("for constant fields in flat space … its Majorana-shape part"); the Prop 6.7 paragraph states his window counterfactually |
| 10 | bibliography | Barrett title and arXiv; BDGH "multi-graviton"; Karimi (2019) [hep-ph]; Weinberg–Witten added; CC PRL 99 (2007) 191601 added for the classification; Kirsten replaced by Bondurant–Fulling eqs. (3.19), (3.21); optional arXiv numbers added |
| 11 | minor items | all applied: "normalised for three families"; the a₆ sentence (equal decuplet and sextet coefficients, conditional on the excluded reading); the orientation-choice clause (Prop 5.6(iii)); the Rem 7.7 lead sentence ("selecting against it"); the §7 equalizer wording (Finite Thm 6.3, same dimensions on lines); "D5 extended from lines"; the A5, A6 and A8 appendix notes; "in the Δ-directions"; "Pati–Salam-universal mass term"; the seed wording |
| 11a | Austermann priority wording | **modified**: "was published by Austermann; the proofs here follow [Finite, ReadingA]". The reviewer's "at summary level" is Finite's characterisation of another author's paper and was not adopted |

Also applied: the KO-six selection of λ < −1/4 is stated for a Lorentzian base. The proof reviewer's rp2 shows that a
Euclidean base with λ > −1/4 also admits KO-six.

## 2. Proofs and numbers (rp1–rp5)

- rp1–rp5 confirm every numbered claim that they test.
- The one mismatch was rp5's Prop 8.2 check, which gave 9.42 and 1.52 against the pair formula's 8.91 and 1.37.
  - Cause: the test used a generic Hermitian D whose spectrum is not symmetric, which violates the proposition's
    hypothesis.
  - Re-test (`rp5b`): for a γ_F-odd D, and for the physical D_E(0, H), the pair formula holds to all printed digits.
  - The generic-D values equal the per-eigenvalue sum of Lemma 8.1, as they should.
  - Prop 8.2 stands.
- Two conventions the reviewer found are now stated in the paper:
  - Prop 5.4: the Pin lift implements P through the twisted adjoint action, and −P under plain conjugation.
  - §4: the Euclidean (10,0) branch also admits KO-six.

## 3. Proof review write-up (`REPORT_proofs.txt`)

All 15 required fixes were accepted and applied. The two that rested on sources were verified first: C_F against CCM
eq. (2.30), and the a₆ contraction against Reading A §7.10.

| # | finding | action |
|---|---|---|
| 1 | Main Thm F had clauses no cited proposition proves | restated with the decreasing-cutoff hypothesis and the Reading A citation; the provable statement "the chiral bag is not the infinite-mass limit of any γ_F-odd mass" (sign P is traceless) was added after Prop 8.3 |
| 2 | the lock results are proved at φ = 0 only | stated in Main Thm D, §1.3, the conclusion and the abstract ("constant Majorana fields") |
| 3 | Prop 8.3 false when D_in acts on ker P | hypothesis added (D_in odd, vanishing on ker P), with the O2 counterexample in the proof; it holds in every use (P_b and P_c invertible; P_a and D_E(0,S) with D_in = D_E(0,H)) |
| 4 | I(t) was ∞ − ∞ | redefined by local densities with θ(∓x); half-line version given |
| 5 | Thm C / Props 5.1, 5.3 | 1+4λ ≠ 0 added to Prop 5.3; gl(V) centraliser abelian added to Prop 5.1; Thm C now says the separation rests on the cited no-go results |
| 6 | Cor 4.6 used a stabiliser inside u(3)⊕u(2) only | Thm 4.5(ii) now states and proves that the PS-stabiliser of ℓ lies in u(3)⊕u(2) (it preserves L_ℓ, hence commutes with J_ℓ) |
| 7 | "technically natural" and "each family" overreached | Cor 7.5 stated for one family, with a technical-naturalness proof (e_ν e_νᵀ is the only SM-invariant line). New Remark 7.2 (several families) is **numerically verified** for n = 2 by the orchestrator (`checks/restatement_checks3.py`: 24, 24, 13, 23, 13, 5). Main Thm E updated |
| 8 | photon condition depends on C_F | CCM eq. (2.30) confirms C_F = {(λ,λ,0)}; stated, with the 20-dimensional unital alternative |
| 9 | Prop 6.2 covered φ = 0 only | rays D_F → cD_F; no stationary point at nonzero constant (φ, H) |
| 10 | Thm 6.5 hypotheses | ∫(1+u)\|f\| < ∞; "prefers" defined |
| 11 | Main Thm A: the selection of Y is Thm 4.5(ii) | stated and cited |
| 12 | Prop 8.2 slips | "PS orbit of the SM line"; r = ½ rank D_F = rank H; the integration-by-parts condition |
| 13 | admissible class | widened to Re τ > 0 with ∫(Re τ)⁻² d\|ν\| < ∞ (covers (1+u)⁻³); every C² compactly supported cutoff shown admissible |
| 14 | a₆ sentence | the contraction C_R = Σ ε_aε_b Ω_abΩ_ab (through tr(EΩ²)) named; λ-independence stated |
| 15 | minor | inner product and faithfulness in Prop 3.2(ii); the J₊ convention note in Prop 4.1; tλ² → tμ² in Rem 8.8 |

Also applied from the item-by-item section:
- λ < −1/4 made explicit in Main Thm B;
- "distinct annihilators" added to Prop 4.4;
- the kernel step N = W̄^⊥ spelled out in Thm 7.1;
- self-adjointness of B_S justified in §8.

The reviewer disclosed that it refined the Prop 6.7 grid in `rp3_spectral.py` after running it.
- The orchestrator re-ran the script on 24 Sep, so `rp3_spectral_output.txt` now matches it: 0 mismatches in 4000
  random quartics.
- The pre-refinement output, with its one grid-artefact mismatch, is kept as
  `rp3_spectral_output_before_grid_refinement.txt`.

After all fixes the paper builds with no error, no undefined reference, no warning and no overfull box (22 pages).
