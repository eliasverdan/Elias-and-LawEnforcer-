# The bidoublet loop's tilt of η_eff on the rank-one orbit

*18 Oct 2026. Brief: "Freeze and compute the bidoublet loop's one-loop tilt of eta_eff on the rank-one orbit (D5 vs
entangled), and check whether its sign is regulator-independent."*

- **Files.**
  - Frozen protocol: `working/BT_FROZEN.txt`, with pre-run corrections C1–C3, the post-stall numerics notes (C4) and
    their exact diffs, and a post-referee note.
  - Record check: `working/A_record.txt`.
  - Script: `working/bt_tilt.py`.
  - Cited run, run 3 (25/25 checks): `working/bt_tilt_run3_output.txt` and `bt_tilt_run3.json`.
  - Pre-run-3 quadrature probes, at off-grid points: `working/probes/`. They were re-run after the referee with
    identical output.
  - Referee: `working/referee.txt`, with checks r1–r9 in `working/referee_checks/`.
- **Earlier runs.** Runs 1 and 2 stalled before computing any tilt value; run 2 printed the Q1 checks first. Their logs
  are kept.
- **Origin.** The non-additive scoping (`notes/nonadditive_spectral_2026-10/NOTE.md` §4) named this the cheapest new
  computation. It guessed the sign would be "presumably regulator-dependent, like the gauge tilt [I]". That guess is
  wrong.
- **Tags:** [R] record, [C] computed here, [C, ref] computed by the referee, [A] derived here, [I] inference.

## 0. Result

- **Verdict (frozen rule): REGULATOR-INDEPENDENT** [C]. The colour-universal complex bidoublet's own one-loop potential
  favours D5 over the entangled rank-one point, η_φ > 0. That holds:
  - for 9 positive regulators at all 96 grid points;
  - for MS-bar matched at Λ/2, Λ and 2Λ, and for the mass-dependent spectral cutoff, at all 54 points where the bidoublet
    is lighter than Λ/4;
  - for two non-positive probe regulators at all 44 points lighter than Λ/10.

  Those are 14 distinct regulators: the spectral cutoff reproduces MS-bar at μ₀ = Λ exactly.
- **What the grid adds** [A; C, ref r9].
  - Within the frozen windows every regulator's one-loop function is concave in m². MS-bar is concave below μ₀, and the
    two probes below 0.74 Λ and 0.85 Λ.
  - So §3's theorem already implies criteria (a)–(c), and the grid tests the implementation.
  - The content is the theorem and its hypotheses: a colour-universal complex bidoublet, one family, and a healthy
    fluctuation operator that is affine in ρ_B. The rule scopes the verdict fairly.
- **Two facts carry the sign.**
  - **The bidoublet's fluctuation operator is affine in H's weak marginal ρ_B** [A; C; C, ref r2]. This holds on the
    rank-one orbit, for any spectral function and at any momentum. The referee confirmed it with the full 4D Dirac
    structure.
  - **So any positive regulator gives a concave function of ρ_B's spectrum** [A], since ln is concave. Its minimum is
    at the pure marginal, which is D5 (§3).
- **A third fact sets the size.** With the a₄ kinetic term the summed mass² is U(8)-invariant [A; C].
  - So no regulator's Λ² term tilts, and the tilt starts at the log, whose coefficient is universal.
  - In all nine positive regulators, 32π²η_φ = L + C_R with slope 1.0000 and C_R from −1.7 to +0.8. Here
    L = ln(Λ²/σ), and σ is the bidoublet's mass² splitting at D5.
  - Under cutoff regulators, the H-dependent momentum dependence of the full spectral fluctuation operator shifts C_R at
    O(1). With the heat-kernel form it lowers the hard-cutoff η_φ at Test M by 7–16% [C, ref r8]. The sign does not
    change.
- **Why the gauge tilt is regulator-dependent and this one is not** [R; A]. Two differences.
  - The gauge loop's mass² trace is not U(8)-invariant on the orbit: the Casimir energy is 6.5 at product points and 5.5
    at maximally entangled ones (P2 l.167-175). So its tilt starts at Λ², with a coefficient that depends on the
    regulator (P2 l.181) and on the gauge parameter, which P2 did not check (l.397).
  - In the log regime the gauge legs, H's wave-function renormalisation, oppose the vector box. So even the log-level
    gauge sign depends on whether one works in renormalised or bare coordinates (P2 l.186-190).
  - At φ = 0 the bidoublet has no analogue of either. There is no H–φ–φ vertex, so it gives H no leg contribution.
- **The size is small** [C]. For a light or a σ-heavy base mass, η_φ = 0.006–0.016 at Test M's scales, which is 1–4%
  of b. At P2's scales it is 0.019–0.030, or 4–7% of b, reading w = m_R. Reading w = M_N, P1 gives 0.016–0.020, about
  4% [C, ref r7]. Cutoff values carry the O(1/L) uncertainty above.
- **It does not decide the bit on the rank-one orbit** [R; C].
  - Under a cutoff reading, the record's gauge tilt is −0.95 b at Test M: 31–43 times the bidoublet's, with the wrong
    sign.
  - At P2's scales the ratio depends on how P2's "m_R" is read:
    - 142–176 times if w = M_N = 3.34 m_R, the Test M ratio [C, ref r7];
    - 1100–1300 times if w = m_R, as frozen.
  - In a mass-independent reading the Λ² term is absent. The bidoublet's right-sign piece then joins P2's favourable
    decuplet–sextet mass split and the favourable vector box; the gauge legs still oppose.
  - The sign of that total is unknown. P2's mass running used a quaternionic bidoublet (P2 l.140), so a total in one
    normalisation also needs that running redone with the complex bidoublet.
- **Variants** [C; C, ref r5].
  - A declared (15,2,2) cancels the log, because the full Dirac menu is U(8)-invariant above both masses.
  - The finite remainder keeps D5's sign for either mass ordering in all 16 cases tested. That is numerical only; no
    theorem covers it.
  - With a₁₅/a₁ between ¼ and 4 (a factor of 2 in mass) the tilt is 6–400 times smaller. A much heavier (15,2,2) leaves
    most of it.
  - A declared Peccei–Quinn-breaking mass changes the tilt by +0.6% at ε = 0.5.
- **The arena** [A; R]. The result is specific to the complex bidoublet.
  - A quaternionic bidoublet gives exactly zero tilt, since φ†φ ∝ 1.
  - The complex φ ∈ M₂(C) is the record's linear-arena span of the Dirac fluctuations (RS l.1163-1164). On the composite
    cone, which strict K2 excludes, the bidoublet is a quaternion (l.1162-1163).
- **In the window theorem's terms** [A; C, ref r6]. At leading log in the a₄ truncation, the loop gives two pieces.
  - **A (1,1,3) current**, δc₃ = L/16π². It helps conditions (i) and (ii) and leaves (iii) alone.
  - **A negative U(8)-invariant double trace**, δγ = −L/128π².
  - **Together** they tighten boundedness (iv) by δc₃ − 8δγ = L/8π².
  - **Sizes.** With b = 1/(8g²), δc₃/b = g²L/(2π²): 0.065 at Test M, and 0.09–0.125 at P2's scales depending on the
    reading of w. δγ/b is −0.008 to −0.016.
  - **Against the benchmark.** A γ = 0 window needs c₃ > 2b/3 (ITER_05 l.274-275). The loop supplies 10–19% of that,
    and it also pushes γ below zero.

## 1. What was frozen

- **The operator** [R]. D_E(φ, H) with A = 1₄ ⊗ [[0, φ], [φ†, 0]], φ ∈ M₂(C), and M = T H Tᵀ (RS l.1149-1156).
  - The bidoublet acts identically on the four colours (RS l.1151-1152).
  - The general φ ∈ M₂(C) is "the linear span of the Dirac fluctuations" (RS l.1163-1164).
  - The density is (Λ⁴/4π²) Σ F(μ/Λ²), with F(m) = ∫₀^∞ u f(u + m) du (lem:density, RS l.1621-1634).
- **Units** [A; C, ref r8].
  - H is mass-valued, and w is the Takagi value of a rank-one H.
  - The quartic is (f₀/8π²) Tr D_F⁴, so b = f₀/4π² = 1/(8g²), using g² = π²/(2f₀) (RS l.1690).
  - φ's kinetic term is (f₀/8π²) Tr_F(∂D_F)². With Tr_F D_F(φ, 0)² = 16|φ|² (Q1c), Z = 2f₀/π².
  - The referee confirmed Z from the actual p² slope of the heat-kernel form: 0.2026413 against 0.2026424.
- **The canonical spectral splitting** [A; C].
  - s(w) = (c_up − c_dn)/Z = (Λ²/2) ∫₀^{w²/Λ²} f/f(0), from prop:doublet (RS l.1882).
  - For the heat kernel, s = (Λ²/2)(1 − e^{−w²/Λ²}). As w/Λ → 0, s → w²/2 = 4g² w_can², using y_M² = 8g².
  - In each source's own convention for w, this matches Reading A's "2g_U²w²" (sec7 l.62-64), P2's "+4 g_U²w²" (P2 l.75,
    l.207) and P2's 0.56 w² [C, ref M11].
- **The mass assignment B0** [A; C, Q1]. This is the record's one-family arena. On a rank-one H with Schmidt weights
  (x², y²) there are two SU(2)_L doublets, four real degrees of freedom each, with
  - m₁² = a + σx² and m₂² = a + σy²;
  - σ = r_d s(w), where r_d rescales the splitting through a declared portal of the same form;
  - a ≥ 0, a declared net base mass.
    - The spectral base mass, −2f₂Λ²/f₀, is tachyonic, so it is absorbed into a.
    - The record already declares the doublet masses (RS l.1924-1925, l.1939-1940).
    - The record's flipped ordering, a light up-type doublet, gives the same masses with a = 0.
- **The tilt** [R; A]. V(δ) = 4[g(m₁²) + g(m₂²)], with g the regulated one-loop potential of one real scalar.
  - On the rank-one orbit the window theorem's exchange is a constant plus η_eff δ, with δ = x²y² (ITER_04 l.421-425).
  - So η_φ := 4[V(E) − V(D5)]/w⁴ is the loop's contribution to η_eff, and η_φ > 0 selects D5.
- **The regulators.**

  | class | regulators |
  |---|---|
  | P, positive | P1 hard 4D cutoff; P2a–c momentum weights e^{−x}, (1+x)^{−3}, e^{−x²}; P3a–c proper time with ρ = θ(x−1) (the heat-kernel spectral regulator), 1 − e^{−x}, (1 − e^{−x})³; P4 Pauli–Villars with two regulators, which is proper time with ρ = (1 − e^{−x})² ≥ 0 [C, ref r3]; P5 a higher-derivative propagator k² + k⁶/Λ⁴ |
  | S, scale-matched | S1a–c MS-bar with the spectral boundary condition (U(8)-breaking quartic zero) at μ₀ = Λ/2, Λ, 2Λ; S2 the mass-dependent spectral cutoff k² + m² < Λ² (identical to S1b) |
  | N, non-positive probes | N1 proper time with ρ negative on [1, 1 + ln 2); N2 momentum weight (1 − x)e^{−x} |

- **The grid.** 96 points:
  - w/Λ ∈ {10⁻³, 1/57, 0.151, 0.4}. 1/57 reads P2's Λ/m_R = 57 with w = m_R; 0.151 is Test M's M_N/Λ
    (RESULTS_2026-09-25 l.245).
  - r_d ∈ {0.1, 1, 10}.
  - a/σ ∈ {0, 0.01, 0.1, 1, 10, 100, 10³, 10⁵}.
- **The decision rule.** REGULATOR-INDEPENDENT required all four of:
  - (a) η_φ > 0 for class P at all 96 points;
  - (b) η_φ > 0 for class S at every point with m_max ≤ Λ/4;
  - (c) η_φ > 0 for class N at every point with m_max ≤ Λ/10;
  - (d) the structure checks pass.

## 2. The structure (Q1) [C; A; C, ref]

- **The mass form** [C, Q1a; C, ref r1].
  - **The check.** Four cutoff functions — heat kernel, rational (1+v)⁻⁴, a compact bump, and the a₄ truncation — and
    twelve random rank-one H each.
  - **The result.** The φ-Hessian of the record's density has eigenvalues 2(Λ²/π²)[4F′(0) + Δ x_r²], each four times,
    with Δ = F′(w²/Λ²) − F′(0). At D5 this is prop:doublet's c_up − c_dn.
  - **Accuracy.** The maximum relative error is 2 × 10⁻¹⁵, and a finite-difference check agrees.
  - **Independent rebuild.** The referee rebuilt D_E in a different basis, with a finite-difference Hessian, and
    confirmed it.
- **Any momentum, any spectral function** [A; C, Q1b; C, ref r2].
  - **The argument.** A(φ) connects only left states, all of them zero modes, to right eigenstates. On a rank-one M the
    right eigenstates are ĥ, with masses ±w, and its massless complement. Summing over colour turns the ĥ overlaps into
    ρ_B = Tr_colour(ĥĥ†).
  - **The consequence.** The φ quadratic form of any second variation Σ k(λ_a, λ_b)|⟨a|δD|b⟩|² is
    tr[(α + βρ_B)φ†φ].
  - **The checks.**
    - Five random kernels give a relative residual of 7 × 10⁻¹⁶.
    - The referee added the full 4D Dirac structure: two momentum modes coupled by γ₅ ⊗ φ, including a non-positive f.
      The residual is at most 2 × 10⁻⁸.
    - β/α changes sign across momenta.
- **The full Dirac menu** [C, Q1d]. With the general 8 × 8 block, (1,2,2) + (15,2,2), the canonical mass operator
  B ↦ (2Λ²/f₀) B F′(G/Λ²) has the same spectrum at D5 and at E (4 × 10⁻¹⁶). Its colour-universal restriction gives B0's
  masses exactly.

## 3. The sign theorem [A]

- **Statement.** Let the bidoublet's fluctuation operator on the rank-one orbit be K(p) = 1_L ⊗ [k₀(p) + k₁(p) ρ_B],
  positive (a healthy bidoublet), with k₁ ≠ 0 somewhere. Then V(δ) increases strictly in δ on [0, ¼], so D5 is the
  orbit's minimum and η_φ > 0. This holds for:
  - any regulator of the form ½∫ R(p) tr ln K(p) with R ≥ 0;
  - any proper-time regulator with ρ ≥ 0, which includes Pauli–Villars.
- **Proof.**
  - The eigenvalues of ρ_B are x² and y² = 1 − x². For momentum weights, V = 2∫R(p)[φ_p(x²) + φ_p(1 − x²)], with
    φ_p(λ) = ln(k₀ + k₁λ).
  - Each φ_p is concave in λ. So φ_p(x²) + φ_p(1 − x²) is concave and symmetric about x² = ½, and it decreases as x²
    moves from ½ to 1.
  - δ = x²(1 − x²) also decreases along that path. So V increases with δ: it is smallest at D5 (x² = 1) and largest at
    E (x² = ½).
  - For proper time, e^{−s(k₀ + k₁λ)} is convex in λ, and the minus sign gives the same conclusion.
- **Remarks.**
  - **The hypothesis that matters** is that K depends on ĥ only through the partial trace ρ_B. That holds for the
    colour-universal block and one family.
    - Family-dependent Yukawas or a non-colour-universal block (V2) break it. So V2's sign is numerical only.
  - **The sign of k₁ is irrelevant.** Either doublet ordering, and any declared rescaling of the splitting, gives the
    same sign.
    - The clause matters: β/α changes sign across momenta (r2).
  - **Concavity in m² is the bubble integral's positivity:** g″ = −½∫R/(k² + m²)² < 0.
  - **MS-bar matched at μ₀** has g″ = (1/32π²) ln(m²/μ₀²), so it cannot flip while m_max ≤ μ₀. At a = 0 the flip sits
    exactly at σ = (e^{3/2}/2) μ₀², that is m_max = 1.50 μ₀ (Q4, matched to 15 digits).
    - Above the matching scale the bidoublet is not a light field.
    - A flip there means imposing the U(8)-symmetric condition below the bidoublet's mass. That is a different boundary
      condition from the spectral one at Λ, not a different regulator.
- **No quadratic divergence at the a₄ kinetic level** [A]. The canonical masses sum to (4/Z)(Λ²/π²) Tr_{C⁸} F′(G/Λ²)
  plus declared U(8)-singlet terms, and that sum is U(8)-invariant. A momentum-independent Z therefore leaves every
  regulator's Λ² term flat.
  - An H-dependent kinetic term breaks this flatness. Under cutoff regulators it shifts the intercept at O(1) (§0, r8).
    It cannot change the sign.

## 4. Numbers (run 3)

- **At the record's scales** [C]. η_φ for r_d = 1 (the spectral splitting):

  | point | a/σ | P1 | P2a | P2b | P2c | P3a | P3b | P3c | P4 | P5 | S1b (= S2) | N1 | N2 | b | class P, as η_φ/b |
  |---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
  | Test M, w/Λ = 0.151 | 0 | 0.0133 | 0.0117 | 0.0090 | 0.0124 | 0.0146 | 0.0164 | 0.0134 | 0.0142 | 0.0118 | 0.0164 | 0.0109 | 0.0087 | 0.4365 | 0.021–0.038 |
  | Test M | 1 | 0.0096 | 0.0082 | 0.0058 | 0.0088 | 0.0109 | 0.0127 | 0.0097 | 0.0106 | 0.0083 | 0.0126 | 0.0073 | 0.0054 | 0.4365 | 0.013–0.029 |
  | P2, w/Λ = 1/57 | 0 | 0.0272 | 0.0254 | 0.0224 | 0.0263 | 0.0285 | 0.0303 | 0.0272 | 0.0282 | 0.0256 | 0.0303 | 0.0247 | 0.0222 | 0.4464 | 0.050–0.068 |
  | P2 | 1 | 0.0234 | 0.0216 | 0.0187 | 0.0225 | 0.0247 | 0.0265 | 0.0234 | 0.0243 | 0.0218 | 0.0265 | 0.0209 | 0.0184 | 0.4464 | 0.042–0.059 |

  With w = 3.34 m_R at P2's scales (w/Λ = 0.0586), P1 gives 0.0195 at a = 0 and 0.0157 at a = σ [C, ref r7].
- **The universal log** [C, Q3; C, ref r4]. At a = 0, w/Λ from 10⁻⁶ to 10⁻², every class-P regulator gives
  32π²η_φ = L + C_R, with |slope − 1| < 5 × 10⁻⁵.
  - The intercepts C_R: P1 −0.19, P2a −0.77, P2b −1.69, P2c −0.48, P3a +0.23, P3b +0.81, P3c −0.17, P4 +0.11,
    P5 −0.69.
  - The referee derived the closed-form intercepts, C = −ln 2 − κ_R, and they match to 5 digits.
  - Regulators change the size by O(1/L), not the sign.
- **The whole grid** [C; C, ref r3].
  - Class P is positive at all 96 points. That includes points where the bidoublet is far above Λ, where it is decoupled
    and tiny but still positive.
  - Class S is positive at all 54 points with m_max ≤ Λ/4, and class N at all 44 points with m_max ≤ Λ/10.
  - The referee reproduced all 15 columns at 7 grid points to 4 × 10⁻¹⁵, with own closed forms and quadrature.
- **Where the sign flips** [C]. These cases are reported, not deciding.
  - MS-bar has no flip while m_max ≤ μ₀ (§3). The grid's first failing points are at 1.41 μ₀ (S1a), 1.07 μ₀ (S1b) and
    1.36 μ₀ (S1c).
  - The probes are concave below 0.74 Λ (N1) and 0.85 Λ (N2) [C, ref r9]. Their first grid flips are at 0.86 Λ.
  - V(δ) increases strictly for every class-P regulator at the 12 profile points. Classes S and N lose that only at the
    two profile points with m_max = 1.07 Λ and 2.73 Λ.

## 5. Variants (secondary) [C; A; C, ref]

- **A declared (15,2,2) (V2), at Test M's scales.**
  - **No log, exactly** [A; C; C, ref r5]. tr(M²) is equal at D5 and E for every pair of base masses (a₁, a₁₅), to
    4 × 10⁻¹⁵, because tr M₀², tr(M₀P) and tr P² are all U(8)-invariant.
  - **Zero at degeneracy** [C]. With equal base masses the tilt vanishes (to 10⁻¹⁴), as T7's U(8) invariance requires.
  - **The finite remainder** [C; C, ref]. It keeps D5's sign for either ordering: 12 cases in run 3, plus 4 more
    (a₁₅/a₁ = 0.9, 1.1 and 10⁴) from the referee.
    - A leading-order reason [A; C, ref r5]: the (15,2,2)'s own portal block has the same U(8) variation as the
      (1,2,2)'s, since tr P₁₅,₁₅² = 7 + tr P₁₁². The mixing term cancels both.
    - So whichever multiplet runs alone below the other favours D5.
    - This is not a theorem; it rests on the numerics.

  | a₁ | a₁₅/a₁ = 0.25 | 0.5 | 1 | 2 | 4 | 100 | B0 at a = a₁ |
  |---|---|---|---|---|---|---|---|
  | σ | 5.8e-5 | 2.4e-5 | 0 | 6.0e-5 | 3.5e-4 | 6.3e-3 | 9.6e-3 |
  | 10σ | 4.5e-4 | 1.4e-4 | 0 | 1.8e-4 | 7.5e-4 | 3.8e-3 | 4.2e-3 |

  (P1 values. P3a and S1b have the same sign everywhere and agree with P1 within 12%, except at a₁ = 10σ,
  a₁₅/a₁ = 100. There the (15,2,2) is above Λ and S1b is about twice P1.)
  - **Size.** With a₁₅/a₁ between ¼ and 4, a factor of 2 in mass, the tilt is 6–400 times smaller. At a₁₅/a₁ = 10⁴, P1
    gives 9.59 × 10⁻³ against B0's 9.65 × 10⁻³: decoupling. MS-bar does not decouple there [C, ref r5].
  - **Why B0 is the baseline.** The record's D_E is colour-universal (RS l.1151-1152), and its three-family span is
    Y₊⊗ℍ + Y₋⊗iℍ (RS l.1927-1932). A (15,2,2) is a declared extra.
- **A declared Peccei–Quinn-breaking mass (V4)**, 2εσ Re det φ, at a = σ.
  - The frozen (1,1,3)-type portal vanishes identically, since φ̃†φ = det(φ)·1₂ (C1, checked).
  - The singlet mass that remains moves η_φ by +0.02%, +0.15% and +0.64% at ε = 0.1, 0.25 and 0.5.

## 6. What it means for the vacuum bit

- **The comparison** [R; A; C; C, ref r7].
  - P2's hard-cutoff split, δm₁₀² − δm₆² = 12g²Λ²/16π² (P2 l.165), is in canonical units.
  - With w_can² = w²/y_M² and y_M² = 8g² (P2 l.290, l.357), the gauge tilt on the rank-one orbit is
    ΔV = −(3/32π²) Λ² w² δ, independent of g. So η_gauge,cutoff = −3Λ²/(32π²w²).
  - The referee reproduced the Casimir energy 13/2 − 4δ and the conversion.

  | point | reading of w | η_gauge,cutoff | in units of b | η_φ (P1; a = 0, a = σ) | ratio |
  |---|---|---|---|---|---|
  | Test M | w = M_N | −0.414 | −0.95 | 0.0133, 0.0096 | 31, 43 |
  | Test M | w = m_R | −4.61 | −10.6 | 0.0211, 0.0173 | 218, 266 |
  | P2 | w = M_N = 3.34 m_R | −2.77 | −6.2 | 0.0195, 0.0157 | 142, 176 |
  | P2 | w = m_R (frozen) | −30.9 | −69 | 0.0272, 0.0234 | 1136, 1320 |

  - w is the Majorana mass, so w = M_N is the consistent reading. The frozen P2 point uses the other one.
  - The gauge Λ² coefficient's gauge-parameter dependence was never checked (P2 l.181, l.397). The ratios inherit that.
- **Under a cutoff reading the total stays wrong** [I]. The gauge Λ² term dominates, by factors of 31 to over 1000. So
  the total one-loop tilt on the rank-one orbit has the wrong sign whatever the bidoublet does.
- **Under a mass-independent reading** [R; I]. This takes the spectral action as an MS-bar boundary condition at Λ, as
  in ordinary NCG phenomenology.
  - The Λ² term is absent.
  - P2 T2(a) finds a favourable decuplet–sextet mass split. The vector box favours product, and the gauge legs oppose
    (P2 l.186-193; P4 R2-Q3, verdict at l.303).
  - The bidoublet adds a right-sign piece.
  - The sign of that total is not known. P2's mass running used the quaternionic bidoublet, "all 76 fields" (P2 l.140),
    which gives no tilt.
  - P2's 80-field complex engine evaluated the full one-loop beta tensor but printed only the bidoublet-mass block [C,
    ref M10]. Its H-quartic block would be an independent RG check of δc₃.
- **So the bit on the rank-one orbit is still the matching question P2 identified** [I]: "a scheme-dependent UV datum"
  (P2 l.41-42).
  - This test settles one piece of it. The colour-universal (1,2,2) loop has the right sign for every positive regulator
    and for MS-bar matched above its mass.
- **Rank-one selection is not addressed.** Conditions (ii) and (iii), and the Li sign, still need declared currents or
  something else. The [A] remark in §0 puts the loop at 10–19% of the (1,1,3) strength a γ = 0 window needs. It also
  lowers γ.

## 7. Scope and limits

- **One family, colour-universal complex (1,2,2).**
  - These are the record's linear-arena fluctuations (RS l.1151-1152, l.1163-1164).
  - A quaternionic bidoublet gives no tilt.
  - Three families fluctuate in Y₊⊗ℍ + Y₋⊗iℍ (RS l.1927-1932); that case is not tested.
- **Constant fields, flat space, φ = 0.** That is the scale m_R, far above v. The calculation is one loop.
- **The magnitudes use the a₄ kinetic term.**
  - In MS-bar, H-dependent kinetic corrections are O(w²/Λ²).
  - Under cutoff regulators the full spectral momentum dependence shifts the intercept at O(1): −7% to −16% for the hard
    cutoff at Test M (r8).
  - The sign theorem covers both, through the lemma, provided the fluctuation operator stays positive.
- **A healthy bidoublet is assumed.** The declared base mass must make it non-tachyonic, since the spectral base mass
  alone is tachyonic at −2f₂Λ²/f₀.
- **Only the rank-one orbit, condition (i).** Conditions (ii)–(iv) appear only in the [A] remark.
- **No gauge loop was recomputed.** The comparison uses P2's split with y_M² = 8g² [A].

## 8. Runs

| run | outcome |
|---|---|
| 1 | stalled before any output; scipy's import takes about 32 s in this runtime, repeated in 8 workers; stopped by hand |
| 2 | Q1 passed (9 checks printed), then stalled in mpmath quadrature on infinite log intervals (P2a over 300 s on one integral); stopped by hand |
| 3 | 25/25 checks; verdict REGULATOR-INDEPENDENT; 240 s; 2200 quadratures, no flags |

- **Fixes between runs.** These touched numerics only: scipy removed, then finite limits with analytic tails. The exact
  diffs are appended to `BT_FROZEN.txt`.
- **Off-grid probes before run 3.** They matched the closed forms (P1, and P3a through E₃) to 10⁻¹² or better. They are
  saved in `working/probes/` and reproduce identically.
- **What was not logged.** Run 3 used the integration error estimates for its flag test (no flags) but did not write
  them out.

## 9. Referee and dispositions

The referee (`working/referee.txt`, 18 Oct) found no MUST-FIX, 9 SHOULD-FIX and 12 MINOR items. Its checks r1–r9 are
in `working/referee_checks/`; one failed first run is kept (r4 run 1, a low-precision closed form of its own). All
items were accepted.

| item | disposition |
|---|---|
| S1, kinetic-correction size | Accepted. "About 2%" replaced. Under cutoff regulators the spectral momentum dependence shifts the intercept at O(1) (7–16% at Test M, r8). "No Λ² tilt" restricted to the a₄ kinetic level (§0, §3, §7). |
| S2, window remark | Accepted. The negative double trace δγ = −L/128π² added; (iv) tightens by L/8π²; the γ = 0 caveat on the 2b/3 benchmark added (§0). |
| S3, identification of w | Accepted. Both readings tabulated (§6); w = M_N called the consistent one; P2-scale numbers given for both (§0, §4). |
| S4, "in every reading" | Accepted. Replaced by the referee's wording (§6). |
| S5, the arena | Accepted. The quaternionic zero, the ρ_B-only hypothesis, V2's numerical-only status, and the need to redo P2's running with the complex bidoublet added (§0, §3, §5, §6, §7). |
| S6, "the whole reason" | Accepted. Both differences named: the Λ² term and the gauge legs (§0). |
| S7, evidential weight | Accepted. The note says the grid tests the implementation and the content is the theorem (§0). |
| S8, gauge-parameter dependence | Accepted. Quoted next to the ratios (§0, §6). |
| S9, sign wording | Accepted. "V increases with δ" (§3). |
| M1–M12 | Accepted. M1 runs wording (§8); M2 flip statement (§4); M3 12% (§5); M4 factor 2 in mass (§0, §5); M5 citation erratum appended to `BT_FROZEN.txt`; M6 14 distinct regulators (§0); M7 Pauli–Villars as proper time (§1, §3); M8 probes saved, error estimates noted (§8, `BT_FROZEN.txt`); M9 "two facts carry the sign" (§0); M10 "never extracted", with the 80-field engine noted (§6, `A_record.txt`, the non-additive note); M11 convention cross-check (§1); M12 citation fixed (§5). |
