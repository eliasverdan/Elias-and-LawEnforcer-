# Declared-principle route: a Spin(10)-factorised Yukawa tensor, scoping (10 October 2026)

*At the author's request ("let's try the declared principle route"). Not a frozen protocol, and no fit was run. The
record was checked first; literature was read through abstracts and one full text, as stated.*

*Answer:*
- *The one declared principle that makes the flavour sector predictive has two forms. The minimal one (no 120) is
  already excluded in the closest published setting.*
- *The full-menu form (with the 120) fits in that setting, but its published predictions are best-fit values, not
  robust ranges.*
- *What the construction can add is two fixed scales. That makes a test worth defining, with honest priors (§5).
  (Corrected 11 Oct, §3: the two VEVs are fixed, but the seesaw scale relative to the fit still runs through a free
  doublet VEV confined to a window.)*

Tags: **[R]** record (file named), **[L]** literature, **[A]** short algebra, **[I]** inference.

## 0. The principle, and why it is declared

- **The menu** [R: `../flavour_scoping_2026-10-10/NOTE.md`; DIP inventory §3]. At three families the J-real Dirac menu
  is Sym²(16 ⊗ C³) = (10 ⊕ 126) ⊗ Sym²(C³) ⊕ 120 ⊗ Λ²(C³).
- **What the construction leaves free.** Every irrep direction can carry its own family matrix, so the Yukawas are
  free: about 66 parameters against 22 observables.
- **Principle P-Y** (declared, not derived): the Yukawa tensor factorises along the Spin(10) labels of the menu, with
  one family matrix per label:
  - Y₁₀ and Y₁₂₆, symmetric;
  - Y₁₂₀, antisymmetric.

  Within a label the Higgs directions are the vacuum's; across labels the family structure is shared.
- **Why it is not bundle-forced** [R]. Spin(10) and Spin(6,4) are not symmetries of D_F, and CCWZ does not enforce
  coset relations. By the 7 Oct screen a test of P-Y tests the principle, which any Pati–Salam model can declare. It
  does not test the fibre.

Forms:
- **V1, minimal:** Y₁₂₀ = 0. The masses are the classic 10 + 126 relations, with Clebsch −3 on leptons in the 126 and
  M_R = v_R Y₁₂₆, M_L = v_L Y₁₂₆.
- **V2, full menu:** with Y₁₂₀. The programme's three-family menu contains the 120 in its antisymmetric family channel,
  so V2 is the form the menu itself points to.

## 1. The record [R]

- No fit of any form of P-Y has been run. The DIP inventory's grep finds only T3A's third-family ratio r = y₁₂₆/y₁₀ and
  bibliography entries.
- S1 B3: "minimal 10+126bar SO(10) ties n to the LD-dead (10,1,3)". Test LD broke the multiple-point top-mass fit with
  the covariant (10,1,3) carrier. That verdict concerns the top-mass fit, not a flavour fit. In the leptogenesis
  content the (10,1,3) carrier passed: BAU, BAU-E, BAU-S.

## 2. Literature [L]

- **Joshipura, Patel, arXiv:1102.5148.** Non-supersymmetric 10 + 126̄ fits work with type-I seesaw dominance. Type-II
  dominance "fails completely" (abstract-level).
- **Ohlsson, Pernow, JHEP 11 (2018) 028, arXiv:1804.04560**, full text read. The chain is SO(10) → Pati–Salam at
  10¹⁶ GeV → SM at M_I = 4.8 × 10¹¹ GeV, with a two-Higgs-doublet model below M_I. This is the closest published setting
  to the programme's.
  - Minimal model: 10_H + 126̄_H with a Peccei–Quinn U(1); h real diagonal, f complex symmetric. It **fails**: χ² = 85.9
    for normal ordering, 1424 for inverted.
  - Extended model: plus a 120_H, with g complex antisymmetric. It fits for normal ordering only (χ² ≈ 18.6).
  - The tensions are the θ₂₃ octant (fit 0.287 against 0.538 measured), θ₁₂, and m_d, m_s.
- **Ohlsson, Pernow, JHEP 06 (2019) 085, arXiv:1903.08241** (abstract). Acceptable fits only for normal ordering, with
  type-I alone or a type-I-dominated mixture. They give best-fit predictions for m_ββ, δ_CP and the light masses, and
  the fits are insensitive to the unification scale.
- **Babu, Bajc, Saad, arXiv:1612.04329**; and **Babu, Di Bari, Fong, Saad, arXiv:2409.03840** (abstracts).
  - The minimal non-supersymmetric sector is a real 10, a real 120 and a complex 126.
  - It predicts normal ordering, δ_CP and the lightest mass.
  - The 2024 leptogenesis follow-up finds fits for both orderings, with δ_CP ≈ 230°–300°.
  - That predictivity rests on the reality of the 10 and 120.
- **Fu, King, Marsili, Pascoli, Turner, Zhou, JHEP 11 (2022) 072, arXiv:2209.00021.** Non-supersymmetric SO(10) with
  two-loop scales, leptogenesis, 0νββ, proton decay and cosmic-string gravitational waves, as joint tests.

## 3. Mapping onto the programme [A + I]

- **V1 is the Ohlsson–Pernow minimal model at the programme's scale.**
  - Under P-Y the menu's (1,2,2) direction carries one family matrix for both columns, as a complex 10 with a
    Peccei–Quinn symmetry does. The menu's bidoublet has real dimension 8, a complex bidoublet.
  - The programme's m_R = 4.52 × 10¹³ GeV is fixed by the gauge couplings (one-loop check 5.1 × 10¹³:
    `../qg_boundary_scoping_2026-10-10/`). Their M_I is 4.8 × 10¹¹.
  - The θ₂₃ tension is structural (the 10 + 126 relations), so a two-decade shift of the matching scale is unlikely
    to cure it [I].
- **V2 is their extended model, not Babu–Bajc–Saad's.** The menu's 10 and 120 channels are complex (real dimension 8
  for the bidoublet), so Babu–Bajc–Saad's reality conditions do not hold. Without them V2 has about 31 parameters
  against 18 measured observables:
  - Y₁₀, Y₁₂₆ and Y₁₂₀ give 30 real, less 9 for the U(3) basis;
  - about 10 real VEV ratios;
  - the seesaw scales.

  In general V2 fits but predicts only weakly.
- **What the programme fixes** [R]:
  - v_R = w = √2 m_R/g_R ≈ 1.18 × 10¹⁴ GeV. So M_R = w Y₁₂₆ has no free overall scale; in published fits v_R is a
    fitted parameter.
  - The type-II scale. The P_F principle of BAU-S gives v_t = 3.3 × 10⁻¹¹ to 1.45 × 10⁻¹⁰ GeV at its strict passes.
  - The Clebsches and the matching at m_R; the leptogenesis passes (BAU*) as a possible joint condition.

  These two fixed scales are the construction's real contribution: they remove the two scale parameters that published
  fits tune.
- **Correction (11 Oct, while building Test Y).** "Two fixed scales" overstates it.
  - What is fixed: the two VEVs w and v_t, hence the ratio M_L/M_νc = v_t/w.
  - What is not: the seesaw scales relative to the fitted charged-fermion matrices. M_νc = (w/v₁₂₆) F, with
    F = v₁₂₆ Y₁₂₆ the 126's contribution to M_d − M_e. So they depend on the (15,2,2) doublet VEV v₁₂₆, which is free.
  - What constrains it is a window, not a value: perturbativity (σ_max(Y₁₂₆) ≤ f_max) and the VEV sum rule confine
    v₁₂₆ to [σ_max(F)/f_max, v_max].
  - The construction therefore narrows the published fits' free scale ratio to a window and fixes the type-I/type-II
    ratio. It does not remove the overall seesaw scale. Test Y's protocol (`../../RESULTS_2026-10-11_testY_declared_yukawa.md`
    §1.3) uses this form.

## 4. Candidate test: Test Y ("a declared Spin(10)-factorised Yukawa at the programme's scales")

- **Model.**
  - P-Y, in V2 as primary and V1 as a declared variant.
  - Matching at m_R = 4.52 × 10¹³ GeV, with Standard Model running below. The running values come from a published
    table (Antusch–Maurer-type) or two-loop SM running; to be chosen in the protocol.
  - Seesaw type I + II with M_R = w Y₁₂₆ and M_L = v_t Y₁₂₆, both scales fixed as above, plus a declared band.
- **Data.** Quark and charged-lepton masses and CKM, run to m_R; Δm²₂₁, Δm²₃₁, θ₁₂, θ₁₃ and θ₂₃ from NuFIT, with
  δ_CP reported, not fitted.
- **Fit.** χ² over 18 observables, many starts, and a profile in the fixed-scale band.
- **Decision rules (sketch):**
  - FAIL if no admissible point has χ² below a pre-registered threshold, or a single pull above 3σ, in either
    ordering.
  - PASS otherwise. Then report the predicted ranges, over all points within Δχ² < 4 of the minimum, for:
    - the ordering;
    - m_lightest and Σm_ν;
    - m_ββ;
    - δ_CP and the θ₂₃ octant.
- **Controls.**
  - Reproduce the Ohlsson–Pernow minimal-model failure: χ² of order 80 with their scale and data, to within
    data-vintage differences.
  - Recover a planted synthetic parameter point.
- **Variants:** V1; inverted ordering; the v_t band; the matching scale m_R × {1/3, 3}; one-loop against two-loop
  running.

## 5. Priors and cost [I]

- **V1: FAIL about 80 %.** The closest published setting fails, for a structural reason.
- **V2 with both scales fixed:** acceptable fit about 40 %. If it fits, the predictions are sharper than the
  literature's, because the two scales are not tuned.
- **What a PASS would mean.** A falsifiable package: normal ordering, a δ_CP range, an m_ββ range, plus m_lightest and
  Σm_ν. It is testable by DUNE, Hyper-K, JUNO, KATRIN and LEGEND/nEXO within about a decade. But it tests
  "SO(10)-type Yukawa factorisation at the programme's scales", not the bundle.
- **Cost.** Two to three days in this programme's practice: protocol, fitter, controls, dry runs, referee, run. The
  fitter is new code; the programme's engines run single-family couplings only.

## 6. Recommendation

- Build Test Y with V2 primary and V1 as the expected-fail variant, only with the framing above.
- If the aim is a bundle test, P-Y cannot supply one. If the aim is a falsifiable package from the programme's
  declared physics, this is the most concrete one left.

## 7. Outcome (11 Oct)

Test Y was built, refereed, frozen (prefix 6201d92d) and run: `../../RESULTS_2026-10-11_testY_declared_yukawa.md`.

**Verdict: PASS-BROAD (NO-ONLY).**
- **V2.** It fits all 18 observables exactly at the programme's scales, in both orderings and in every variant. It
  predicts nothing for δ_PMNS, m_lightest or m_ββ. NO comes only from NuFIT's own Δχ².
- **V1.** It is POOR in both orderings, on θ₂₃ in NO, as in the literature. Its seed sets disagree, so it reads
  SEARCH-UNSTABLE.
- **Against the priors of §5.** V2 fit as the 40 % prior allowed, but it was not sharp. V1 failed as expected, but
  that failure is not certified.
- **The correction of §3 was decisive.** v₁₂₆ floats in its window, so the programme's two VEVs do not constrain the
  fit.
