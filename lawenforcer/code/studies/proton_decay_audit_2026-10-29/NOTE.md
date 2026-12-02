# Adversarial audit of the proton-decay exclusion of the soldered SO(10) (29 Oct 2026)

*Exploratory audit, at the user's request.*
- *It audits the chain behind two record notes:*
  - *`../fourteen_directions_2026-10/NOTE.md` §B (9 Oct): the SO(10) unification scale against Super-K;*
  - *`../soldering_2026-10/NOTE.md` §6 (9 Oct): Check L, the two light extras.*
- *Scripts and logs are in `working/`. The record's own scripts were rerun from import-path-adapted copies in
  `working/record_copies/`, made by `r0_make_copies.py`, which prints the diffs.*
- *Nothing existing was edited, and nothing is committed.*
- *30 Oct: committed at the author's request. Dated notes carrying the corrected bound went into START_HERE
  ("Fourteen directions") and `../fourteen_directions_2026-10/NOTE.md` §B2.*
- *Tags: [C] computed here; [R] the record's statement; [L] literature; [A] assumption; [I] inference.*
- *Everything is about the constructions tested. Nothing here is a claim about nature.*
- *Refereed on 29 Oct (`working/referee.txt`, checks in `working/referee_checks/`): 1 MUST-FIX, 6 SHOULD-FIX, 9 MINOR,
  all accepted.*
  - *§0 was rewritten after the referee.*
  - *§1–§9 keep the first draft's text, with dated post-referee notes where it changes.*
  - *§10 lists the dispositions. New checks are in `working/i8_post_referee.py` and `working/i9_mR_pdg_inputs.py`.*
- *Abbreviations for record notes, all under `notes/`:*

  | short | note |
  |---|---|
  | 14D | `fourteen_directions_2026-10/NOTE.md` |
  | SOL | `soldering_2026-10/NOTE.md` |
  | MR | `minimal_rep_2026-10/NOTE.md` |
  | BP | `dynamics_blueprint_2026-10/NOTE.md` |
  | OA | `obstruction_audit_2026-10-28/NOTE.md` |
  | the scoping note | `soldering_numbers_scoping_2026-10-29/NOTE.md` |

## 0. Bottom line (rewritten after the referee, 29 Oct)

1. **The record's numerics reproduce exactly** [C].
   - **Reruns.** The record's scripts rerun under Python 3.11 with the system numpy and scipy, and match run 1 line
     for line. So do the audit's scripts, in the referee's independent reruns.
   - **m_R.** The audit's two-loop SM RGE gives 4.517990 × 10¹³ GeV. It is independent in the RGE only: it takes the
     same Buttazzo couplings at M_t as input.
     - Starting instead from PDG MS-bar inputs at M_Z gives 4.40 × 10¹³ GeV (−2.6 %).
     - The electroweak inputs move m_R by ±0.5 %, α_s by ±1.8 % (`i9`).
   - **PS running.** The coefficients, rederived as exact fractions from highest weights, match the record. M_U
     agrees for all 16 contents to 4 × 10⁻⁴.
2. **One error, in the proton-decay rate (the "7 Oct formula")** [C, L].
   - **The error: a missing factor 2 in the rate.** Measured against the record's formula:
     - the lattice-basis coefficient carries a Fierz factor 2, which is ×4 in the rate;
     - the π⁰ channel has half the squared π⁺ amplitude the record used, which is ×½.
     - Together that is ×2: the record's m_p/(32π f_π²) should be m_p/(16π f_π²), the Nath–Fileviez Pérez form.
     - Restoring this factor alone raises M_* ×1.19. It is essentially the whole correction.
   - **Approximations, now computed.** The record kept a factor-2 margin for these.
     - The chiral amplitude replaced by the direct π⁰ lattice W₀: ×0.54 with the 2017 value. With the 2022 value it
       is ×0.40, which includes the update of α (×0.76).
     - Phase space ×0.96.
     - SO(10)'s X′, Y′ vectors ×1.58.
     - The running factor A ≈ 2.9–3.3 instead of 2.5: ×1.4–1.6.
     - Together these give ×0.85–0.99 in the rate with the 2022 W₀, and ×1.15–1.34 with the 2017 W₀.
   - **Net:** M_* rises ×1.14–1.19 (2022) or ×1.23–1.28 (2017). That is 5.1–6.0 × 10¹⁵ GeV (±11 %) or
     5.5–6.5 × 10¹⁵ GeV.
3. **What that changes.**
   - **K0–K3:** 0.16–0.26 M_* (2022) or 0.15–0.24 (2017). They are more excluded than recorded.
   - **K2 + X6**, the record's only MARGINAL content: 1.03 ± 0.11 M_* (2022) or 0.95 (2017). It is an edge case.
   - **Check L:**
     - r_max is 1.07–1.23 instead of 1.6–4.0;
     - the 20′ needs a cancellation of 1 in 400 at μ = M_X, or about 1 in 2400 by the scale-independent measure;
     - with the 2017 W₀ there is no window.
4. **14D §B's verdict rests on g₄ = g_L = g_R at M_U, and the record already knows that this is a choice.**
   - **In the record** [R]. 14D §B and SOL §6 assume unified couplings and a universal X coupling. For the coset
     realisation, though, the record says that by CCWZ the su(4), su(2) and (6,2,2) kinetic coefficients are
     independent (MR §1.3; BP H8). OA grades that sub-door MODEL-BUILDING.
   - **The audit's addition: the soldered-sector mechanism and the sizes** [C, I].
     - No point of the soldered sector has an SO(10) stabiliser, so analyticity at Φ = 0 cannot be demanded.
     - sign Φ = P₊ − P₋, the retraction of SOL's L7, is then a smooth, covariant, D-even field.
     - With it, the D-even, PS-invariant gauge kinetic form has three coefficients (f₆, f₄, f_X), and a degree-0
       operator shifts the X–fermion coupling.
   - **Sizes** (`i7`, `i8`).
     - c′ = (f₆ − f₄)/(f₆ + f₄) ≈ 0.018–0.031 puts K0–K3 at M_*.
     - At the vacuum that equals Tr(FΦF)/M with M ≈ 1.5–2.8 × 10¹⁷ GeV, i.e. c ≈ 9–16 at M̄_Pl.
     - At c′ = 0, f_X/f̄ ≈ 15–39 does the same.
   - **Which premises decide it.**
     - The operator is non-renormalisable, of HEFT type, and needs a completion below M̄_Pl.
     - SOL's L5, read as a rule ("may not enter a kinetic term"), excludes it.
     - The transport premise P-tr (scoping note C1) fixes c′ = 0 and so returns the excluded matching. f_X stays free,
       though, so τ_p is predicted only if tr(AB) alone is transported.
     - Admitting it also opens the potential, so L3's selection would have to be re-examined, and, by CCWZ, every
       coupling to fermions.
   - **So** the exclusion holds for the constructions tested. A soldered SO(10) realised non-linearly would predict
     neither M_U nor τ_p at given M_U. That agrees with OA's MODEL-BUILDING grade.
5. **Thresholds, which the record did not compute** [C].
   - **At m_R.**
     - Random spectra within ×3 of m_R move M_U by −20/+24 % (K1) and −29/+42 % (K2), 5–95 %.
     - Coherent corners reach ×2.0 with one mass per multiplet, or ×3.8 component by component, which is an
       organised spectrum.
   - **At the 54 scale.**
     - L3's sum rule, m²(20′) + m²(1,3,3) = 4c₄M_X²/g², ties the two masses together.
     - Generic potentials then give ±20–25 %.
     - The ×1.65–1.87 corner is TUNED: about 1 in 600, with c₄ near its perturbative ceiling.
   - None of 20 000 random m_R spectra reaches the ×4.4 that K2 needs. Only two tunings stacked together would.
6. **Check L.**
   - L2 (no (15,1,1)) is confirmed independently.
   - L3's mass numbers are confirmed, but its fixed-μ "floor" is a convention: it vanishes at μ = 1.18 M_X.
   - The scale-independent measure (−6 floors per e-fold) makes TUNED stronger.
   - Tree quartics left flat at M̄_Pl would make the 20′ tachyonic.
7. **Verdicts.**
   - The route verdict (CLOSED as derived dynamics) stands.
   - Item 4 opens no prediction. It makes the soldered SO(10)'s proton-decay status depend on a premise:
     - **EXCLUDED** with the record's Φ-independent kinetic term, with Planck-suppressed analytic terms of natural
       size, or with tr(AB) alone transported;
     - **M_U predicted and excluded, τ_p not predicted** under P-tr, since f_X stays free;
     - **MODEL-BUILDING (ACCOMMODATING)** with the full non-linear operator set.

## 1. Links, graded

Grades:
- **CONFIRMED**;
- **ERROR**, with the corrected value and its effect;
- **UNEXAMINED**, with what it could change and a cheap test.

*Post-referee (29 Oct): the following rows are superseded where the second table below says so: 1.1, 1.2, 2.5, 2.6,
3.1–3.3, 4.2–4.5, 4.7, 4.8 and 5.3. The post-referee grade **APPROXIMATION, now computed** marks an approximation that
the record declared and that the audit has now evaluated.*

| # | link | record [R] | audit | grade |
|---|---|---|---|---|
| 1.1 | m_R value and source | 4.517990e13 GeV from the tree-level parity matching 1/g₁² = (3/5)/g₂² + (2/5)/g₃², two-loop SM; Test LR.3 (24 Sep, `RESULTS_2026-09-24_adjoint_parity_tests.md`) and the Planck S3 value | reproduced by the engine copy and by an independent two-loop RGE: 4.517990e13 (ratio 1.0000) [C] | CONFIRMED |
| 1.2 | m_R inputs, loop order, uncertainty | Buttazzo MS-bar couplings at M_t (PDG-2024 inputs); two loops | one loop 5.17e13; three loops +0.2 %; α_s ± 0.0009 → ±1.8 % (M_U ± 6 %); M_W ± 0.0133 → ±5 % (M_U ± 2 %); M_t → ±0.6 % [C] | CONFIRMED (thresholds: 2.5) |
| 1.3 | m_R's premises under the soldered SO(10) | parity matching needs g_L = g_R at m_R | D lies in S(O(6) × O(4)) (det −1 on each block), so it commutes with the 54 vev diag(a 1₆, −b 1₄) and survives to m_R, as the matching needs; only SM states below m_R [I] | CONFIRMED |
| 2.1 | two-loop coefficients | engine's general formula | exact agreement for all 16 contents, from highest weights and Machacek–Vaughn, typed afresh; SO(10) index sums check for 10, 16, 45, 54, 120, 126, 210 [C] | CONFIRMED |
| 2.2 | (20′,1,1) entry | (20, 8, 6) | (0,2,0) highest weight: dim 20, T = 8, C₂ = 6 [C] | CONFIRMED |
| 2.3 | Yukawa terms | y_t one-loop; 3/2 y_t² in each PS factor | 3/2 is right for the top-only field set; switching y_t off changes M_U by < 10⁻⁴ [C] | CONFIRMED |
| 2.4 | PS running, M_U | table B2 | independent RGE reproduces M_U and 1/α_U to 4e-4 [C] | CONFIRMED |
| 2.5 | thresholds at m_R | step functions, all states at m_R; "move M_U by factors of about 2" (B3) | random spectra in [m_R/3, 3m_R]: M_U × 0.81–1.24 (K1), × 0.71–1.42 (K2), 90 % ranges; corners: × 1.40 / × 1.97 (one mass per PS multiplet), × 1.81 / × 3.77 (component level); m_R itself moves by × 0.6–1.7 [C] | UNEXAMINED: could lift K2 only with an organised spectrum; test in §7, option 2 |
| 2.6 | K0–K3 as the soldered content | all listed states at m_R | K1 (bidoublet + (10,1,3) + (10,3,1)) is the extended-survival content. The 54 vev splits the 126 (a quartic coupling through the 770 channel: 126 × 126bar contains no 54) and the 10 (cubic 10·54·10), so the (15,2,2) and the (6,1,1)s sit at M_U unless tuned. The (10,3,1) stays with the tuned (10,1,3) because the 54 is D-even [I]. K0–K3 bracket it, and K1 is the most excluded | CONFIRMED |
| 3.1 | thresholds at the 54 scale | none | 20′ and (1,3,3) at r M_X, r ∈ [0.2, 5] (plus K1's 126/10 pieces): corners × 1.87 (K1), × 1.65 (K2); random × 0.70–1.39; MS-bar vector constant alone +4.6 % [C] | UNEXAMINED: × 0.54–1.87 on M_X; the 54's masses P′(a), P′(−b) are free, so add them to the §7 option-2 scan |
| 3.2 | Planck-suppressed (c/M) Tr(FΦF) | not considered | 1/α₄ − 1/α_L = c M_X/(g α_U M); c = 8.7 (K0), 15.6 (K1), 12.2 (K2), 16.1 (K3), 3.8 (K2 + X3) at M = M̄_Pl; one unit of c moves M_X by 11–16 % [C] | UNEXAMINED: one free parameter that sets M_U; §7, options 1 and 3 |
| 3.3 | g₄ = g_L = g_R at M_U (Φ-independent gauge kinetic term) | the action of soldering §2.2 | inertia(Φ) = (6,4) excludes Φ ∝ 1, so SO(10) is never restored; Tr(F P₊ F) and Tr(F P₋ F) are allowed, gauge-invariant, Lorentz-scalar, D-even, and positive for \|c′\| < 1; c′ = 0.018 (K0), 0.031 (K1), 0.024 (K2), 0.031 (K3), 0.008 (K2 + X3) puts M_X at M_* [C, I] | UNEXAMINED; the exclusion is conditional on it; test in §7, option 1 |
| 3.4 | bearing of the 24 Sep P/Q/VA tests | — | they fix Higgs-sector boundary data under the spectral unification condition, and contain no gauge-kinetic splitting [R] | CONFIRMED: no bearing |
| 4.1 | M_X = M_U, α_U at the crossing | yes | correct at one loop; the MS-bar vector constant puts M_X 4.6 % above the step-function crossing [C] | CONFIRMED |
| 4.2 | rate normalisation | Γ = m_p/(32π f_π²) α_H² A_R² (1+D+F)² k₁⁴ [1 + (1+V_ud²)²], k₁ = g/(√2 M_X) | lattice basis: C(e^c) = C(e) = (g²/M_X²)(1 + \|V_ud\|²); the Fierz factor 2 is verified (`i6_fierz.py`); the record's effective amplitude is the π⁺ chiral one, √2 × the π⁰ one [C, L] | ERROR |
| 4.3 | hadronic input | α_H = 0.0144 GeV³ with LO chiral PT | direct π⁰ W₀ = −0.159/√2 = −0.112 ± 0.025 GeV² (Yoo et al. 2022, physical point) or −0.131 ± 0.014 (Aoki et al. 2017); chiral PT overestimates the direct value by 1.36–1.38 [L] | ERROR (stale or indirect) |
| 4.4 | X′, Y′ of the (6,2,2) | omitted ("only shorten it") | M_X′ = M_X under the 54: the bracket becomes 2(1+V²)², ×1.583 in the rate [C] | ERROR (acknowledged) |
| 4.5 | running factor | A_R = 2.5 | A_L = 1.24 (QCD, M_Z → 2 GeV), A_SD = 2.21 (e^c), 2.10 (e) (SM, M_Z → m_R), A_PS = 1.09–1.19 (γ = 15/2, 9/2, 9/2): A ≈ 2.9–3.3, ×1.4–1.6 in the rate [C] | ERROR |
| 4.6 | channel and bound | e⁺π⁰, Super-K 2.4e34 yr | still the latest e⁺π⁰ limit found by a web search on 29 Oct 2026 (PRD 102 (2020) 112011); Hyper-K 7.8e34 (90 % CL) and 6.3e34 (3σ), 1 tank, 10 yr, i.e. M_X ≈ 8.1 and 7.7 × 10¹⁵ GeV at K2 + X6's α_U [L, C] | CONFIRMED |
| 4.7 | M_* | 4.47–5.08e15 | 5.12–6.02e15 (2022 W₀; ±11 %), 5.53–6.50e15 (2017 W₀) [C] | ERROR: ×1.14–1.28 |
| 4.8 | flavour structure of the X couplings | V₁ = V₂ = V₃ = 1 | with symmetric 10 + 126 Yukawas V₁ ≈ 1, but V₂ and V₃ (charged-lepton against down-quark mixings) are fixed by the fermion fit; at most about ×1.8 on M_* if \|V^{11}\|² ≈ 0.1 in both channels [I] | UNEXAMINED: lowers M_*, not enough alone; test in §7, option 4 |
| 5.1 | L1 requirement | r_max = 1.57 (both), 4.04 (15 varied), 1.95 (20′ varied) | 1.07, 1.23, 1.10 (2022 W₀); no window at all with the 2017 W₀ [C] | CONFIRMED arithmetic; corrected values |
| 5.2 | L2: no (15,1,1) | 0 antisymmetric Lorentz-invariant forms on V | 2 symmetric and 0 antisymmetric, from finite random Lorentz transformations; representation count Λ²V = (1,1)+(1,0)+(0,1)+(2,1)+(1,2), no singlet; the two-composite variant adds only T = σ(g), a real 10 [C] | CONFIRMED |
| 5.3 | L3: floor 0.2757 g M_X, 1 in 90 | CW at μ = M_X | eigenvalues 12.000 and 18.000 (in g²M_X²/16π²) on the whole 20- and 9-dimensional subspaces; m²(μ) ∝ 1 + 3 ln(M_X²/μ²), zero at μ = 1.18 M_X and 36 times larger with tree quartics set at M̄_Pl; with the corrected M_*, 1 in 402 [C] | CONFIRMED (the "floor" is a convention; TUNED stands) |
| 5.4 | other light patterns | — | inside the soldered content only the 20′ has a large lever (δ(b_L − b₄) = −4/3); (6,1,1) and (15,2,2) give −1/3 each; (10,1,3) gives −3 but D ties it to (10,3,1) at +11/3. Outside: a (15,1,1) from a 45 or 210, a (10,1,1) from a 120 (−1), a (10,2,2) from a 210 (−2/3), Weyl-fermion adjoints (−8/3) [C] | CONFIRMED |

**Post-referee changes to the table (29 Oct).** The item numbers refer to §10.

| # | after the referee | grade now |
|---|---|---|
| 1.1 | The RGE is independent, but its inputs are the engine's Buttazzo couplings. From PDG MS-bar inputs at M_Z, m_R = 4.40e13 (−2.6 %) [C: `i9`; referee rc2] (m4) | CONFIRMED |
| 1.2 | M_W's ±5 % is the Buttazzo fit's g_Y sensitivity. With sin²θ̂(M_Z) and α_em(M_Z) as inputs, the electroweak part is ±0.44 % and ±0.21 % [C: `i9`] (m4) | CONFIRMED |
| 2.5 | Per content, κ = 3, 5–95 %: K1 −20/+24 %, K2 −29/+42 %. The component corner is an organised spectrum (S4) | UNEXAMINED; the corners are TUNED |
| 2.6 | Add: K2's two (6,1,1) at m_R carry colour-triplet scalars (3,1)_{−1/3} with diquark and leptoquark Yukawa couplings. They match the gauge amplitude at K2 + X6 only for y_qq y_ql ≈ 2–4 × 10⁻⁵ (y_eff ≈ 4–6 × 10⁻³). With SM-sized first-family Yukawas, about 3 × 10⁻¹⁰, they are negligible [C: `i8` P6] (m6) | CONFIRMED |
| 3.1 | L3's cubic gives m²(20′) + m²(1,3,3) = 4c₄M_X²/g² and m²(20′)/m²(1,3,3) = (a − r₂)/(b + r₂). Generic potentials: × 0.81–1.24 (K2), × 0.83–1.20 (K1). The corner needs x = (a − r₂)/(a + b) = 1/626 and c₄ ≈ 2 (λ = 4c₄ ≈ 8) [C: `i8` P4; referee rc3 C] (S4) | computed: ±20–25 % natural; corner TUNED |
| 3.2 | The same lever as 3.3, seen at the vacuum: c ≈ 9–16 at M̄_Pl ⇔ c′ ≈ 0.018–0.031 ⇔ M ≈ 1.5–2.8 × 10¹⁷ GeV at c = 1 [C: `i8` P3] (S3) | UNEXAMINED in 14D and SOL; known in the record (S1) |
| 3.3 | Three gauge-kinetic coefficients (f₆, f₄, f_X) and a free X–fermion coupling, not one. At c′ = 0, f_X/f̄ = 15–39 also reaches M_*. The operator is degree 0 and non-linearly realised, and at the vacuum it equals Tr(FΦF)/M with M ≈ 2 × 10¹⁷ GeV. SOL's L5 read as a rule excludes it; P-tr sets c′ = 0. Already in the record for the coset (MR §1.3, BP H8; OA: MODEL-BUILDING) (M1, S1–S3, m8) | premise-dependent: EXCLUDED under the record's action or with tr(AB) alone transported; under P-tr M_U is excluded but τ_p is free (through f_X); MODEL-BUILDING with the non-linear set |
| 4.2 | ERROR stands, independently confirmed (referee rc1 in Cl(10), rc2 with explicit spinors). The factor 2 alone gives M_* × 1.19 (S6) | ERROR |
| 4.3 | Split in two. The π⁺ amplitude used in place of π⁰ is ERROR, and part of 4.2's factor 2. Chiral → direct is an approximation: ChPT/direct = 1.35 (2017) and 1.37 (2022) with each paper's own inputs (m2, m3) | ERROR (π⁺) + APPROXIMATION, now computed |
| 4.4 | The record's B0 reserved its factor 2 for X′, matrix elements and thresholds (m3) | APPROXIMATION, now computed |
| 4.5 | as 4.4 (m3) | APPROXIMATION, now computed |
| 4.7 | Net × 1.14–1.28 = factor 2 (× 1.19) × approximations (× 0.96–1.00 with the 2022 W₀, × 1.04–1.08 with the 2017 W₀) (S6) | ERROR (net) |
| 4.8 | "At most about × 1.8" becomes "about × 1.8 for \|V¹¹\|² ≈ 0.1": special V₂, V₃ suppress e⁺π⁰ further, and then μ⁺π⁰, π⁺ν̄ and K⁰e⁺ set the bound. The record has closed flavour (`flavour_scoping_2026-10-10`; Test Y PASS-BROAD, predicts nothing). Add the scalar triplets of row 2.6 (m5, m6) | UNEXAMINED; ACCOMMODATING at best |
| 5.3 | The fixed-μ "floor" is a convention: it spans +5.2 to −3.2 floors over μ ∈ [M_X/2, 2M_X] and vanishes at 1.18 M_X. The scale-independent measure is −6 floors per e-fold: 1 in 540 at the record's rate, 1 in 2400 at the audit's. With tree quartics flat at M̄_Pl the 20′ has m² = −36 floors, i.e. it is tachyonic [C: `i8` P5] (S5) | CONFIRMED numbers; TUNED strengthened |

## 2. Link 1: m_R

- **Where it comes from** [R].
  - Test LR.3, 24 Sep: "m_R is fixed by SM data alone. With b_L = b_R, g_L = g_R holds exactly throughout the PS
    phase."
  - m_R is where the two-loop SM couplings satisfy 1/α₁ = 0.6/α₂ + 0.4/α₃.
  - The same value is the Planck record's S3, and the B-check's control c2.
- **Reproduction** [C] (`i2_running.py`).
  - Independent two-loop RGE: 4.517990e13. Engine copy at three loops: 4.527703e13. One loop: 5.17e13.
  - The matching function falls at 1.40 per e-fold, so an error δ in the matching moves ln m_R by δ/1.40.
- **Uncertainty** [C].
  - Inputs: M_W ± 0.0133 gives ±5 %, and α_s ± 0.0009 gives ±1.8 %.
  - Loop order: +0.2 %.
  - These move M_U by at most ±6 %, mostly through α_s.
  - d ln M_U / d ln m_R = 0.55 (K1), 0.48 (K2), 0.23 (K2 + X6).
  - The large term is thresholds (link 2.5): random natural spectra move m_R by × 0.6–1.7 (90 % range).
- **Premises in the soldered SO(10)** [I].
  - The 54's vev is D-even, so g_L = g_R holds down to m_R.
  - The (10,1,3) breaks PS → SM there.
  - The soldering puts nothing below m_R.
  - So the premises hold. The tree-level matching is the only approximation, and its MS-bar vector constants move
    m_R by +2 % [C].
- *Post-referee (29 Oct, m4).*
  - *"Independent" above means independent in the RGE only: i2 feeds its RGE with the engine's Buttazzo couplings at
    M_t.*
  - *From PDG MS-bar inputs at M_Z (1/α_em = 127.951, sin²θ̂ = 0.23122, α_s = 0.1180), the same RGE gives
    m_R = 4.40 × 10¹³ GeV, 2.6 % low and inside the ±5 % above (`i9`; the referee's rc2 gets the same).*
  - *The ±5 % from M_W is the Buttazzo fit's g_Y sensitivity. With sin²θ̂ as the input, the electroweak part is ±0.44 %
    (and ±0.21 % from α_em), so α_s's ±1.8 % dominates.*

## 3. Link 2: the running

- **Coefficients** [C] (`i1_group_theory.py`).
  - SU(4) irreps from Dynkin labels: dim by Weyl's formula, C₂ = ⟨λ, λ + 2ρ⟩/2, T = dim C₂/15.
  - Coefficients from the Machacek–Vaughn formulas, written as exact fractions.
  - Every b and b_ab agrees with the record's function to 1e-13.
  - The SO(10) branchings pass dimension and T₄ = T_L = T_R = T_SO(10) checks.
- **Running** [C] (`i2_running.py`, R4).
  - An independent PS RGE starting from the same SM couplings at m_R reproduces every M_U and 1/α_U.
  - y_t is irrelevant.
- **Thresholds at m_R** [C] (`i4_thresholds_dim5.py` T1–T2, `i4b_corner.py`).
  - **Method.**
    - Hall's MS-bar one-loop matching.
    - Vectors at their masses from the (10,1,3) vev: M_LQ/M_WR = g₄/g_R = 1.051, M_Z′/M_WR = 2.30.
    - Every physical scalar component of the K content (11 for K1, 21 for K2) at a mass in [m_R/κ, κ m_R].
    - The parity matching re-solved for μ_R, the PS couplings re-matched, M_U re-found.
  - **Degenerate point:** M_U × 1.01–1.02 (vector constants only).
  - **Random draws (2000):** 90 % ranges M_U × 0.80–1.25 (K2, κ = 2) and × 0.71–1.42 (K2, κ = 3); narrower for K1.
  - **Coherent corners (κ = 3).**
    - With one mass per PS multiplet: × 1.40 (K1), × 1.97 (K2). For K2 the pattern is (10,1,3), (15,2,2) and (6,1,1)
      light; (10,3,1) and the second doublet heavy.
    - Component level: × 1.81 (K1), × 3.77 (K2). For K2:
      - light: the (15,2,2)'s colour octets, the (10,1,3)'s colour sextets and (3,1)_{−1/3}, and the (6,1,1)s;
      - heavy: the whole (10,3,1), the (15,2,2)'s colour-triplet and colourless doublets, and the (10,1,3)'s
        (3,1)_{−4/3} and (1,1)_{−2}.
    - The largest of 20 000 random K2 draws is × 2.32. None reaches the × 4.17 that K2 needs.
- **Contents** [I].
  - In the soldered theory only the (10,1,3), its D-partner (10,3,1) and the second doublet need to be near m_R.
    That is K1.
  - K2 places the 126's (15,2,2) and both (6,1,1) at m_R too. Nothing requires that, and nothing forbids it.
- *Post-referee (29 Oct, S4, m6, m7).*
  - **Spreads per content** (κ = 3, 5–95 %): *K1 −20/+24 %, K2 −29/+42 %.*
  - **The corners are organised spectra.** *The component-level corner needs about twenty masses placed coherently;
    no random draw comes close.*
  - **Light (6,1,1)s add a channel.** *In K2 and K2 + X6 the two (6,1,1)s at m_R contain colour-triplet scalars
    (3,1)_{−1/3}, with diquark and leptoquark couplings from the 10 and the 126. That is scalar-mediated d = 6 decay at
    M_T ≈ m_R.*
    - *It matches the gauge amplitude at K2 + X6 only for y_qq y_ql ≈ 2–4 × 10⁻⁵, i.e. y_eff ≈ 4–6 × 10⁻³ (`i8`
      P6). With SM-sized first-family Yukawas it is negligible.*
    - *It can only add to the rate of the contents that stay alive.*
  - **K2's target is larger than ×4.17.** *Raising M_U lengthens the PS running and so raises A_PS. Evaluated
    self-consistently, K2 needs × 4.38 (`i8` P7).*

## 4. Link 3: the condition at M_U

- **Thresholds at the 54 scale** [C] (T3).
  - With Δ₄L = −(1/2π) Σ (b₄ − b_L)_S ln r_S + 2/(12π), the favourable corner is the 20′ at M_X/5 and the (1,3,3)
    at 5 M_X, plus, for K1, the (15,2,2) and (6,1,1) at M_X/5.
  - That gives M_X × 1.87 (K1) and × 1.65 (K2). The unfavourable corner gives × 0.54–0.60.
  - The (1,3,3) heavier than M_X raises M_U. The record tested it only as a light extra (X4).
  - The perturbative ceiling on the 54's masses (λ ≲ 4π) is about 6 M_X.
  - *Post-referee (29 Oct, S4): the two masses are not independent, so these corners overstate the spread.*
    - *L3's cubic P(φ) = 4c₄(φ − a)(φ − r₂)(φ + b) gives:*
      - *m²(20′) = 4c₄(a + b)(a − r₂) and m²(1,3,3) = 4c₄(a + b)(b + r₂);*
      - *so m²(20′) + m²(1,3,3) = 4c₄M_X²/g² (canonical M_X = g(a + b)).*
    - *The favourable corner therefore needs x = (a − r₂)/(a + b) = 1/626 (a tuning of r₂ against a) and c₄ ≈ 2
      (λ = 4c₄ ≈ 8, near the 4π ceiling).*
    - *Generic potentials respecting the sum rule (x uniform on (0,1), c₄ log-uniform on [0.05, π], L3's one-loop
      floors added; two-loop crossing) give M_X × 0.81–1.24 (K2) and × 0.83–1.20 (K1), 5–95 %. P(≥ 1.5) is
      0.1 % or less (`i8` P4; the referee's rc3 C agrees).*
    - *The 54-scale corner is TUNED, and the natural spread is ±20–25 %.*
- **Planck-suppressed dimension-5** [C] (D1).
  - Φ₀ = diag(a 1₆, −b 1₄) and M_X = g(a+b) (canonical generators, as in the record's L3).
  - (c/M) Tr(FΦF) gives 1/α₄ − 1/α_L = c M_X/(g α_U M).
  - M_X = M_* needs c ≈ 12 (K2) at M = M̄_Pl, or about 60 at M = M_Pl.
  - The operator is SO(10)-, Lorentz- and D-invariant. The record never wrote it.
- **The unification condition itself** [C, I] (`i7_kinetic_function.py`).
  - **Why it can fail.**
    - The sector inertia(Φ) = (6,4) does not contain Φ ∝ 1. Every Φ in it breaks SO(10) to S(O(6) × O(4)) or less.
    - The record's L7 retracts the sector onto Gr(6,10) by Φ → sign Φ = P₊ − P₋, smooth wherever det Φ ≠ 0.
    - The record itself uses a non-polynomial term that is smooth on the sector: the barrier −β log|det Φ| of its
      post-hoc check 3.3, which it calls the smooth version of non-degeneracy.
  - **The allowed term.**
    - −(1/4g₀²) Tr[F (1 + c′ sign Φ) F] is gauge-invariant, Lorentz-scalar and D-even. It is dimension 4.
    - It is positive for |c′| < 1, so L5's health argument (Trap 1) does not exclude it. The record notes that the
      vacuum's internal metric is a majorant of the transported DeWitt form only "up to a scale on each block".
  - **Effect.**
    - 1/α₄ − 1/α_L = 2c′/α₀ at M_X. The X, Y vectors see Tr(T_X sign Φ T_X) = 0 and couple with g₀.
    - K0–K3 reach M_* with c′ = 0.018–0.031.
  - **Reading.**
    - In an ordinary SO(10) with a 54 the same split is a dimension-5 term, because Φ = 0 is in field space.
    - On the soldered sector its natural suppression is the soldering scale, not M̄_Pl.
    - With such a term M_U is no longer predicted, and the proton-decay bound becomes a bound on c′.
  - *Post-referee (29 Oct; M1, S1, S2, S3, m8). This sub-section's first-draft text is corrected as follows.*
    - **Already in the record** (S1) [R].
      - *MR §1.3, for the coset realisation: "By CCWZ … su(4), su(2)_L = su(2)_R and the (6,2,2) part get
        independent kinetic coefficients. 'g₄ = g_L = g_R' holds only if the minimal Tr(FMFM) is also chosen."*
      - *BP H8 repeats it, with the soldering as the next bullet.*
      - *OA regraded "H8, majorant reduction (coset, soldering)" to MODEL-BUILDING: "the coset's couplings are declared
        by CCWZ".*
      - *So the assumption was unexamined in 14D §B and SOL §6, but not in the record. The audit adds only the
        soldered-sector mechanism (sign Φ, from L7's retraction) and the sizes.*
    - **Wording** (m8). *"SO(10) is never restored" means that no point of the sector has an SO(10) stabiliser. The
      operative fact is that analyticity at Φ = 0 cannot be demanded. With c′ = 0, tree-level unification holds
      whatever the field space.*
    - **Three coefficients, not one** (M1) [C: `i8` P1; referee rc3 B].
      - *"−(1/4g₀²) Tr[F f(Φ) F]" is not the most general form. Once sign Φ = S is admitted, the D-even, PS-invariant
        forms at the vacuum have independent coefficients on so(6), so(4) and the 24 X generators.*
      - *Relative to tr(FᵀF):*

        | form | so(6) | so(4) | X |
        |---|---|---|---|
        | tr(FᵀF) | 1 | 1 | 1 |
        | tr(Fᵀ S F), the c′ term | 1 | −1 | 0 |
        | tr(Fᵀ S F S) | 1 | 1 | −1 |
        | tr(Fᵀ Φ⁻¹ F Φ), the transported DeWitt structure | 1 | 1 | −(a/b + b/a)/2 |

      - *So f_X is free. For example, α tr(FᵀF) + β tr(FᵀSFS) with β/α = −0.89 gives f_X/f̄ = 17, and it stays healthy.*
      - *At fixed M_X and α, the four-fermion coefficient is g²/(f_X M_X²), so τ_p ∝ (f_X/f̄)².*
      - *At c′ = 0, M_U = M_* needs f_X/f̄ = (M_*/M_U)²: 15.1 (K0), 38.4 (K1), 17.4 (K2), 30.9 (K3) and 3.1 (K2 + X3)
        with the 2022 W₀; 17.6, 44.7, 20.3, 36.0 and 3.6 with the 2017 W₀ (`i8` P2).*
      - *The X–fermion coupling is free too. ψ†σ̄^μ Γ([S, D_μS]) ψ is SO(10)-covariant and degree 0 in Φ. In unitary
        gauge [S, D_μS] = 4ig A^X_μ, so it shifts the X–fermion coupling (referee rc3 E). By CCWZ, every
        PS × D-invariant coupling can be dressed this way.*
      - *So "the X, Y vectors couple with g₀" holds only for the one-term family. "The proton-decay bound becomes a
        bound on c′" is withdrawn: the bound constrains a combination of c′, f_X and the X–fermion couplings.*
      - *The non-linearly realised theory predicts neither M_U nor τ_p at given M_U.*
    - **"Dimension 4" hides a scale** (S3).
      - *sign Φ has degree 0 but is not analytic. In unitary gauge it equals S₀ exactly: block-diagonal fluctuations,
        i.e. the 20′, the (1,3,3) and the singlets, leave it unchanged.*
      - *In a renormalisable gauge it carries Goldstone couplings 2c′g/M_X. It is a HEFT-type operator,
        non-renormalisable by power counting.*
      - *At the vacuum its so(6)/so(4) split equals that of Tr(FΦF)/M with M = M_X/(2gc′):*
        - *2.0 × 10¹⁷ GeV = M̄_Pl/12 (K2);*
        - *1.5–2.8 × 10¹⁷ GeV across K0–K3 (`i8` P3).*
      - *That is D1's c ≈ 9–16 at M̄_Pl, restated.*
      - *The first draft's "its natural suppression is the soldering scale, not M̄_Pl" is withdrawn. The theory with
        c′ ≠ 0 needs a completion below M̄_Pl. The referee's rough tree-unitarity estimate puts it near 50 M_X; that is
        an order of magnitude only.*
    - **The premises** (S2).
      - *The term escapes L5's health argument, but not L5 as worded. SOL l.236–237: "gravity's indefinite form may
        set the sector, but it may not enter a kinetic term". sign Φ is exactly the signature involution of the
        transported DeWitt form.*
      - *Under the transport premise P-tr, gauge kinetic forms are σ-transports of fixed O(V, G)-invariant forms on
        gl(V). Then f₆ = f₄, so c′ = 0 exactly; f_X stays free.*
        - *That these are the only invariant forms is the scoping note's C1 lemma.*
        - *The f₆ = f₄ part was re-checked by the referee and again in `i8` P1, rows 1 and 4 of the table.*
      - *Admitting non-analytic dependence on Φ is not selective. It also opens:*
        - *the potential: L3's FORCED selection assumes a polynomial V of degree ≤ 4, and SOL §3.3's barrier already
          drops general potentials to 89 % PS;*
        - *the X couplings;*
        - *by CCWZ, every coupling to fermions.*
      - *So the selection result would have to be re-examined too.*
- **The 24 Sep tests P/Q/VA** [R].
  - They ask whether asymptotic safety or the multiple-point principle fix the Higgs-sector quartics. They assume the
    spectral unification g₄ = g_L = g_R at Λ, or LR parity at m_R in S3.
  - They do not touch gauge-kinetic splittings at M_U.

## 5. Link 4: the rate and M_*

**Derivation** [C, L].
- **Lattice convention** (Yoo et al. 2022, eqs. (1)–(2); Aoki et al. 2017):
  - L = Σ C_I ε(q^T C P_χ q)(ℓ^T C P_χ′ q);
  - Γ = (m_p/32π)(1 − m_π²/m_p²)² |Σ C_I W₀^I|²;
  - W₀ = ⟨π⁰|(ud)_R u_L|p⟩ = ⟨π⁺|(ud)_L d_R|p⟩/√2 by isospin (their eq. (10)) = −0.159(15)(20)(25)/√2 GeV²
    (Table VIII, continuum, μ = 2 GeV).
- **X, Y exchange.**
  - k₁² = g²/(2M_X²) multiplies (u^c† σ̄ Q)(e^c† σ̄ Q) and (u^c† σ̄ Q)(d^c† σ̄ L).
  - The Fierz identity (χ† σ̄^μ ψ)(η† σ̄_μ ξ) = +2 (χ†η†)(ψξ) is checked symbolically (`i6_fierz.py`).
  - The SU(2) contraction ε_αβ Q_α Q_β with ε_ijk gives two equal terms, weighted 1 and |V_ud|².
  - Result: C(e^c) = (g²/M_X²)(1 + |V_ud|²).
  - SO(10)'s X′, Y′ ((3,2)_{1/6}, at M_X′ = M_X because the 54 gives the whole (6,2,2) one mass) make
    C(e) = (g²/M_X²)(1 + |V_ud|²).
- **Cross-check.** The same normalisation turns the chiral relation W₀ = α(1+D+F)/(√2 f_π) (Yoo et al. app. B) into
  Γ = m_p/(16π f_π²) A² α²(1+D+F)² Σ|c|². That is the form in the review literature [L] (Nath–Fileviez Pérez,
  Phys. Rept. 441 (2007) 191; recalled, not re-read here). The record has 32π.
- **Running factors.**
  - Anomalous dimensions γ = (23/10 or 11/10, 9/2, 4) for (U(1)_Y, SU(2), SU(3)) below m_R.
  - Above m_R, (15/2, 9/2, 9/2) for (SU(4), SU(2)_L, SU(2)_R), for the single PS operator ε(F_L F_L)(F^c† F^c†).
  - These are consistent with the classic exponents 2/7, 27/38, 23/82, 11/82.
  - Integrated along the two-loop gauge trajectories.

**Rate ratio, audit over record, at equal (M_X, α_U), K2 + X6** [C] (`i3_proton_decay.py`):

| factor | value |
|---|---|
| phase space | 0.959 |
| W₀²: direct 2022 over the record's effective 0.2511 | 0.2005 |
| Fierz factor squared (relabelled after the referee, m1) | 4 |
| X′, Y′ | 1.583 |
| running, ⟨A²⟩ over 2.5² | 1.619 |
| **product** (direct evaluation 1.9702) | **1.971** |

So M_* rises ×1.185 with the 2022 W₀, ×1.279 with the 2017 W₀.

| content | M_U | M_* record | M_U/M_* record | M_* audit (2022) | M_U/M_* | M_U/M_* (2017) | τ at M_U (2022) |
|---|---|---|---|---|---|---|---|
| K0 | 1.32e15 | 4.47e15 | 0.295 | 5.12e15 | 0.257 | 0.239 | 1.1e32 yr |
| K1 | 8.63e14 | 4.69e15 | 0.184 | 5.35e15 | 0.161 | 0.150 | 1.6e31 yr |
| K2 | 1.35e15 | 4.90e15 | 0.276 | 5.65e15 | 0.240 | 0.222 | 7.9e31 yr |
| K3 | 1.00e15 | 4.87e15 | 0.206 | 5.58e15 | 0.180 | 0.167 | 2.5e31 yr |
| K2 + X3 | 3.32e15 | 5.01e15 | 0.663 | 5.86e15 | 0.566 | 0.524 | 2.5e33 yr |
| K2 + X6 | 6.20e15 | 5.08e15 | 1.219 | 6.02e15 | **1.029** | **0.953** | 2.7e34 yr |

- The uncertainty on M_* is ±11 % (1σ): W₀ ±22 % (2022), A_L ±3 %, A_SD and A_PS ±5 %.
- Without the X′ vectors K2 + X6 would sit at 1.145.
- **Provenance of the error** [R].
  - On 28 Sep, the Test DIP drafting aid (`declared_predictions_2026-09-28/orch_b4_direct.py`) noted that the
    protocol formula's effective W₀ is 0.251 against the direct 0.131.
  - That comparison was right for coefficients defined in the lattice basis.
  - The 7 Oct screen (`minimal_rep_2026-10/screen_quick_checks.py`) reused the same prefactor with k₁²-normalised
    gauge operators, and so lost the Fierz factor.
- *Post-referee (29 Oct; S6, m1, m2, m3, m9).*
  - **The bookkeeping in one convention** (S6), against the record's formula:

    | correction | factor in the rate |
    |---|---|
    | Fierz factor squared | × 4 |
    | π⁰ in place of the record's π⁺ amplitude | × ½ |
    | **together: m_p/(32π f_π²) → m_p/(16π f_π²)** | **× 2** |
    | chiral π⁰ → direct π⁰, 2017 W₀ (0.131 against 0.1776) | × 0.54 |
    | chiral π⁰ → direct π⁰, 2022 W₀ (α update × 0.76, then × 0.53) | × 0.40 |
    | phase space | × 0.96 |
    | X′, Y′ | × 1.58 |
    | running factor A | × 1.4–1.6 |

    - *The first draft's §0 double-counted the π⁰ ½: it set m_p/(16π f_π²) against the direct-to-π⁺ ratio.*
    - *The factor 2 alone gives M_* × 1.19. The referee's rc2 gets 6.045e15 for K2 + X6, against the full audit value
      of 6.023e15, so the factor 2 is essentially the whole correction.*
    - *The approximations together give × 0.85–0.99 (2022) or × 1.15–1.34 (2017) in the rate.*
  - **SU(2) terms and X′ signs** (m1). *Relative to the record, the SU(2) terms are not a correction: the record's
    (1 + V_ud²) already contains them. Hence the relabel in the table. `i6` checks only the Fierz identity. The
    constructive signs of the two SU(2) terms and of the X′ term are computed in the referee's rc1, an explicit Cl(10)
    calculation, in units of g²/M_X²:*
    - *C(e^c): terms −1 and −1;*
    - *C(e): −1 from X, Y and −1 from X′, Y′;*
    - *the vector-form coefficient before Fierz is ½ = k₁².*
  - **Citations** (m2).
    - *The Nath–Fileviez Pérez formula is now confirmed: the referee read hep-ph/0601023 §3.2, which gives
      Γ(p → π⁰e⁺) = m_p/(16π f_π²) A_L²|α|²(1+D+F)²{|c(e,d^c)|² + |c(e^c,d)|²} with k₁ = g/(√2 M_X). That replaces
      "recalled, not re-read".*
    - *N–FP use f_π = 139 MeV. This no longer matters once the direct W₀ is used.*
    - *The π⁰ chiral form α(1+D+F)/(√2 f) is Aoki 2017 app. A, eq. (26). Yoo 2022 app. B gives the π⁺ forms.*
    - *"ChPT overestimates by 1.36–1.38" used the record's f = 0.130 and D + F = 1.267. With each paper's own inputs
      it is 1.35 (2017) and 1.37 (2022).*
  - **Grades** (m3). *Rows 4.4 and 4.5 are regraded APPROXIMATION, now computed. The record's B0 reserved its factor 2
    for X′, matrix elements and thresholds, and called the formula a one-operator-pair estimate. ERROR stays for the
    Fierz factor and the π⁺ amplitude.*
  - **Provenance** (m9). *The 28 Sep drafting aid already carried "O(1) operator normalisation (Clebsch, Fierz, sqrt2
    conventions) taken as a factor 2 in amplitude" as an uncertainty, in the error-budget comment at the end of
    `orch_b4_direct.py`. So the ambiguity was known and left unresolved.*

## 6. Link 5: Check L

- **L1** [C] (`i5_checkL.py`).
  - The arithmetic reproduces.
  - With the audit rate (2022 W₀), K2 + X6 at r = 1 gives 1.029 M_*. The windows become r_max = 1.068 (both
    extras), 1.225 (the 15 varied) and 1.102 (the 20′ varied).
  - With the 2017 W₀ there is no window.
  - The soldered theory's own best case, K2 + X3, gives 0.566 (or 0.524) instead of 0.663.
- **L2** [C].
  - Confirmed independently: finite Lorentz transformations, not the algebra, give 2 symmetric and 0 antisymmetric
    invariant forms on V = (0,0) ⊕ (1,1).
  - Composites of Φ alone are symmetric. The two-composite variant (Φ, T) adds only a real 10, (6,1,1) + (1,2,2).
  - The 126's (15,2,2) is not a substitute: it is already in K2, with δ(b_L − b₄) = −1/3.
  - A (15,1,1) needs an added 45 or 210, as the record says.
- **L3** [C].
  - The Hessian on the whole 20′ (20 directions) and (1,3,3) (9 directions) is 12.000 and 18.000 in units of
    g²M_X²/16π², with a Hermitian generator basis; this agrees with the record.
  - The "floor" is a scale choice: m²_20′(μ) ∝ 1 + 3 ln(M_X²/μ²).
    - It vanishes at μ = e^{1/6} M_X.
    - With the tree quartics fixed at μ = M̄_Pl, its magnitude is 36 times the record's value (|m_20′| ≈ 1.7 g M_X).
  - So 1 in 90 is the most lenient reasonable measure. With the corrected M_* it is 1 in 402 (case (b2), 2022 W₀).
  - TUNED, and the UNSUPPLIED verdict, stand.
  - *Post-referee (29 Oct, S5). The two sentences above, "the most lenient reasonable measure" and the magnitude-only
    M̄_Pl statement, are replaced by the following.*
    - *The fixed-μ CW value is a convention, not a floor. It spans +5.2 to −3.2 floors over μ ∈ [M_X/2, 2M_X] and
      vanishes at μ = 1.18 M_X.*
    - *The scale-independent quantity is the running, dm²/d ln μ = −6 floors per e-fold. Measured that way, the
      tuning is 1 in 540 at the record's rate and 1 in 2400 at the audit's (`i8` P5). TUNED is strengthened.*
    - *With tree quartics flat at μ = M̄_Pl, the 20′ comes out at m² = −36 floors at M_X: it is tachyonic, and the PS
      vacuum is unstable along the 20′. So the tree quartics at M̄_Pl must be large and positive. The first draft
      gave only the magnitude, |m_20′| ≈ 1.7 g M_X.*
- **Other light patterns:** see row 5.4. Inside the soldered field content none beats K2 + X3.

## 7. Genuine options, with priors

Priors are this audit's judgement, for the constructions tested.

1. **A Φ-dependent gauge kinetic function on the soldered sector (link 3.3).**
   - It reopens viability for every content: c′ ≈ 0.02–0.03 suffices.
   - It gives up the M_U prediction, and so any proton-decay prediction. In the record's DIP terms, the result would
     be ACCOMMODATING, not predictive.
   - Prior that the soldered EFT admits it: about 75 % [I]. That rests on taking non-degeneracy as part of field
     space, as the record does ("the same postulate as for a tetrad").
   - Prior that some principle in the programme fixes c′ and so yields a number: below 5 %.
   - No parity of the record forbids it: sign Φ is invariant under every block-diagonal element, D included.
   - **Cheap test:**
     - write the most general gauge kinetic function f(P₊, P₋) in the field theory of soldering §2;
     - ask whether anything in the construction fixes the ratio of the two block scales, for instance the
       transported DeWitt form at λ = −½.
   - Thinking plus a short script.
2. **An organised m_R spectrum plus a split 54 (links 2.5 and 3.1).** No extras are needed for K2 if:
   - the 126's colour octets (in its (15,2,2)) and colour sextets (in its (10,1,3)) sit near m_R/3;
   - its (10,3,1) and the other doublets of the (15,2,2) sit near 3 m_R;
   - the 54's 20′ and (1,3,3) are split by ×5 in opposite directions.
   - This combines × 3.77 and × 1.65, about × 6 at leading log, against the needed × 4.17.
   - Multiplet-level corners give only × 3.25, and random spectra never get there.
   - Prior about 10 %.
   - **Cheap test:**
     - write the 126 + 10 + 54 quartics;
     - compute the component spectrum at m_R as a function of the couplings;
     - scan perturbative couplings for the reachable M_U.
   - About a day.
3. **A large Planck-suppressed coefficient, c ≈ 12 (link 3.2).** Prior about 10 %. On the soldered sector it is
   subsumed by option 1.
4. **Flavour suppression of e⁺π⁰ (link 4.8).**
   - At most about × 1.8 on M_*. That is not enough alone for K0–K3, and K2 + X3 would still need the tuned 20′.
   - Prior below 5 %.
   - **Cheap test:** take V₂ and V₃ from the declared Yukawa fits (Test Y) and compute e⁺π⁰, π⁺ν̄ and K⁺ν̄.
5. **The record's light extras (Check L).** Tighter than recorded: 1 in 400 for the 20′, or no window, and the (15,1,1)
   is still unsupplied. Prior below 5 %.
6. **Not an option within the premises: D-parity broken at M_U.**
   - Lifting the (10,3,1) to M_U is worth δ(b_L − b₄) = −11/3.
   - But it removes the LR parity that fixes m_R (link 1.3), and the 54 is D-even.

*Post-referee (29 Oct; M1, S1, S2, S4, m5, m7). The options and priors above are revised as follows. Priors are this
audit's judgement, for the constructions tested.*

| # | option | what it gives | prior |
|---|---|---|---|
| 1 | **The non-linear (CCWZ) operator set on the soldered sector**: sign Φ and its relatives in the gauge kinetic terms (f₆, f₄, f_X) and in the X–fermion couplings (links 3.2–3.3) | Viability for every content: c′ ≈ 0.018–0.031, or f_X/f̄ ≈ 15–39 at c′ = 0, or a shifted X–fermion coupling. No prediction of M_U or τ_p, i.e. ACCOMMODATING. That is OA's MODEL-BUILDING grade for H8 (coset, soldering), which the record already holds. At the vacuum it equals new physics at M ≈ 2 × 10¹⁷ GeV (option 3 of the first draft) | about 75 % that a field theory with non-degeneracy in its field space admits the whole set. Admitting it is a premise call for the author: L5 read as a rule excludes it, and P-tr fixes c′ = 0. Admitting it also requires re-examining L3's selection. About 1 % that anything in the construction fixes these coefficients to a nonzero number. The scoping note's C1 gives c′ = 0 under P-tr, which returns the excluded matching while f_X stays free |
| 2 | **An organised m_R spectrum plus a split 54** (links 2.5 and 3.1) | K2 without extras, if both corners are reached: × 3.77 from the component-level organisation and × 1.65 from the 54, against the × 4.38 needed (self-consistent) | about 2 %: two tunings, the 54 corner at about 1 in 600 with c₄ near its ceiling, on top of an organised spectrum at m_R. Cheap test as before: the spectrum of the 126 + 10 + 54 quartic couplings |
| 3 | **Flavour suppression of e⁺π⁰** (link 4.8) | About × 1.8 on M_* for \|V¹¹\|² ≈ 0.1. Stronger suppression for special V₂, V₃ moves the bound to μ⁺π⁰, π⁺ν̄ and K⁰e⁺. The record has closed flavour as a number source (`flavour_scoping_2026-10-10`; Test Y PASS-BROAD, predicts nothing) | below 5 %, and ACCOMMODATING at best |
| 4 | **The record's light extras** (Check L) | Tighter than recorded: 1 in 400 at μ = M_X, about 1 in 2400 by the running, or no window; the (15,1,1) is still unsupplied | below 3 % |
| — | **Not an option within the premises:** D-parity broken at M_U | — | — |

- *The first draft's cheap test for option 1 has since been run, by the scoping note's C1:*
  - *P-tr gives c′ = 0 and nothing else;*
  - *f_X is a second free lever.*
- *The first draft's option 3 (a large Planck-suppressed coefficient) is the same operator as option 1, seen at the
  vacuum, so it is merged into it.*

## 8. What stands

- **The exclusion of the constructions tested is stronger, not weaker** [C]. That covers step-function contents K0–K3
  with a Φ-independent gauge kinetic term.
- **K2 + X6 is now an edge case, not MARGINAL**: 1.03 ± 0.11 or 0.95. Check L's route verdict stands.
- **Item 4 of §0 sharpens "no numbers come out".** The soldered theory does not fix M_U unless the gauge kinetic term
  is assumed SO(10)-symmetric, and its own sector gives no reason for that.
- *Post-referee (29 Oct; M1, S1, S2). The last bullet is replaced by the following.*
  - *The soldered theory fixes M_U only under a premise:*
    - *polynomial kinetic terms (the record's action);*
    - *L5 read as a rule;*
    - *or P-tr, which gives c′ = 0. Even then f_X is free unless only tr(AB) is transported.*
  - *With the record's action, with natural-size Planck-suppressed terms, or with tr(AB) alone transported, the
    constructions tested are EXCLUDED, more strongly than recorded.*
  - *Under P-tr, M_U is predicted and excluded, but f_X can still lengthen τ_p.*
  - *Without them, the soldered SO(10) is realised non-linearly and predicts neither M_U nor τ_p at given M_U. That is
    the MODEL-BUILDING grade the record already gives H8's coset and soldering (OA).*
  - *Either way no number comes out, and the route verdict, CLOSED as a source of derived dynamics, stands.*

## 9. Files

- `working/r0_make_copies.py`: makes the import-path-adapted copies of `pt_engine.py`, `so10_unification_check.py`
  and `light_extras_check.py`.
  - Original sha256 prefixes: 726a5fa3…, 8a558e39…, 63e1ef07…
  - The diffs touch only the import-path lines.
- `working/record_copies/*_rerun_output.txt`: identical to the record's run-1 logs, apart from the hash lines.
- `working/audit_common.py`: the independent group theory, coefficients, RGEs and SM decompositions.
- `working/i1`–`i7` scripts, each with its `*_output.txt` log:
  - `i1_group_theory`
  - `i2_running`
  - `i3_proton_decay`
  - `i4_thresholds_dim5`
  - `i4b_corner`
  - `i5_checkL`
  - `i6_fierz`
  - `i7_kinetic_function`
- **Literature** [L]:
  - J.-S. Yoo et al., PRD 105 (2022) 074501, arXiv:2111.01608: Table VIII, eqs. (2) and (10), app. B.
  - Y. Aoki et al., PRD 96 (2017) 014506.
  - Super-K, PRD 102 (2020) 112011.
  - Hyper-K Design Report, arXiv:1805.04163 (sensitivity table).
  - Dreiner–Haber–Martin conventions for the Fierz check.
- *Post-referee additions (29 Oct).*
  - *`working/referee.txt`: the referee's report.*
  - *`working/referee_checks/`: the referee's checks, rc1–rc3 with their logs, and `reruns/` with `COMPARISON.txt`.
    All eight i-scripts and both record copies rerun identically.*
  - *`working/i7_kinetic_function.py` now carries a dated note in its docstring withdrawing its "most general" claim.
    The code is unchanged, and its rerun output, `i7_kinetic_function_output_post_referee.txt`, is identical to the
    original log.*
  - *`working/i8_post_referee.py`, with `i8_post_referee_output.txt`: the author's own checks of the referee's new
    numbers:*
    - *P1, the forms table;*
    - *P2, f_X/f̄ at c′ = 0;*
    - *P3, the dimension-5 scale;*
    - *P4, the 54 sum rule and generic potentials;*
    - *P5, L3 by the running;*
    - *P6, the scalar triplets;*
    - *P7, K2's self-consistent target.*
  - *`working/i9_mR_pdg_inputs.py`, with `i9_mR_pdg_inputs_output.txt`: m_R from PDG MS-bar inputs at M_Z, and the
    input sensitivities.*
  - ***Literature*** *[L], as read by the referee:*
    - *Nath and Fileviez Pérez, hep-ph/0601023 §3.2 (rates, k₁ and k₂);*
    - *Aoki et al. 2017, arXiv:1705.01338: eq. (1), Table 4, eq. (23), app. A eq. (26).*

## 10. Referee and dispositions (29 Oct)

The referee's report is `working/referee.txt`. Every item is accepted and none is rejected.

| item | the referee's point | disposition | where it changed |
|---|---|---|---|
| M1 | Admitting sign Φ gives at least three gauge-kinetic coefficients (f₆, f₄, f_X) and a free X–fermion coupling. So "a bound on c′" is wrong, and the theory predicts neither M_U nor τ_p at given M_U | accepted. My own check (`i8` P1, P2) reproduces the forms table and the f_X column: 15.1 / 38.4 / 17.4 / 30.9 / 3.1 at 2022 W₀ | §0 item 4; post-referee rows 3.3, 3.2; §4 note; §7 table option 1; §8 note; `i7` docstring |
| S1 | The freedom is already in the record for the coset (MR §1.3, BP H8) and graded MODEL-BUILDING (OA) | accepted. "Decisive" is now qualified as decisive for 14D §B's verdict; the audit's contribution is the soldered-sector mechanism and the sizes | §0 item 4; §4 note; §7 option 1 |
| S2 | L5 as worded excludes sign Φ in kinetic terms; P-tr gives c′ = 0; non-analytic Φ also opens the potential and every coupling | accepted | §0 item 4; §4 note; §7 option 1 prior (now attached to the whole non-linear set, with the selection to be re-examined); §8 note |
| S3 | "Dimension 4" hides a scale: at the vacuum the operator equals Tr(FΦF)/M with M = M_X/(2gc′) ≈ 2 × 10¹⁷ GeV | accepted. `i8` P3 gives 1.5–2.8 × 10¹⁷ GeV for K0–K3. "Natural suppression at the soldering scale" is withdrawn; c′ ≠ 0 needs a completion below M̄_Pl | §0 item 4; §4 note; row 3.2 |
| S4 | The 54-scale corners ignore L3's sum rule; generic potentials give ±20–25 %; the corner needs a 1-in-600 tuning with c₄ ≈ 2 | accepted. `i8` P4, with the two-loop crossing: × 0.81–1.24 (K2), × 0.83–1.20 (K1). Option 2's prior lowered from 10 % to 2 %; per-content m_R spreads quoted | §0 item 5; rows 2.5, 3.1; §3 and §4 notes; §7 option 2 |
| S5 | L3's fixed-μ "floor" is a convention; the scale-independent measure is −6 floors per e-fold; the M̄_Pl value is tachyonic | accepted. `i8` P5: 1 in 540 (record's rate), 1 in 2400 (audit's) | §0 item 6; row 5.3; §6 note |
| S6 | The first draft's §0 item 2 double-counted the π⁰ ½ | accepted. Rewritten in one convention; the factor 2 alone gives M_* × 1.19 | §0 item 2; §5 note |
| m1 | Relabel "Fierz and SU(2) contraction"; cite the constructive signs | accepted. Relabelled "Fierz factor squared"; rc1 cited | §5 table and note |
| m2 | Citations: N–FP confirmed at 16π; f_π conventions; the π⁰ chiral form is Aoki app. A eq. (26); ChPT/direct is 1.35 and 1.37 with each paper's inputs | accepted | §5 note; row 4.3 |
| m3 | Rows 4.4 and 4.5 are approximations the record declared, not errors | accepted. Graded APPROXIMATION, now computed; ERROR kept for the Fierz factor and the π⁺ amplitude | post-referee rows 4.3–4.5, 4.7 |
| m4 | The m_R RGE is independent only as an RGE; from PDG inputs m_R = 4.40e13; the electroweak error is about ±0.4 % with sin²θ̂ | accepted. `i9`: 4.4014e13; sin²θ̂ ±0.44 %, α_em ±0.21 %, α_s ±1.8 % | §0 item 1; rows 1.1, 1.2; §2 note |
| m5 | "At most × 1.8" is unsupported; cite the record's flavour closure | accepted | row 4.8; §7 option 3 |
| m6 | K2's (6,1,1)s at m_R give scalar-mediated d = 6 decay | accepted. `i8` P6: it matches the gauge amplitude only for y_qq y_ql ≈ 2–4 × 10⁻⁵, so it is negligible with SM-sized couplings | rows 2.6, 4.8; §3 note |
| m7 | K2's target ×4.17 ignores the rise of A_PS | accepted. `i8` P7: × 4.38 self-consistently | §0 item 5; §3 note; §7 option 2 |
| m8 | "SO(10) is never restored": the operative point is that analyticity at Φ = 0 cannot be demanded | accepted | §0 item 4; §4 note |
| m9 | The 28 Sep aid already listed a factor-2 normalisation ambiguity | accepted | §5 note |
| outside scope | The scoping note's C2 quotes the sum rule as (2c₄/g²)M_X² with P4(c)'s non-canonical normalisation but inserts the canonical g | noted for the author. In the canonical normalisation used here, the sum is 4c₄M_X²/g² and the corner needs c₄ ≈ 2. That note is not this audit's to edit | — |
