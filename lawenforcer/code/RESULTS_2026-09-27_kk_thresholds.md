# Kaluza–Klein thresholds and geometric doublet–triplet splitting — frozen protocol (27 September 2026)

*Written at the author's request ("lets do the threshold computation"), after `RESULTS_2026-09-27_hybrid_kk_finite.md`
(label GEOMETRIC HIGGS OBSTRUCTED; L-bidoublet INCONCLUSIVE).*

*How this protocol was made.*
- An independent adversarial review (three referees) read the draft before freezing, and its fixes are folded in:
  - the flux-vacuum vector operator and the metric–form vector mixing;
  - corrected control numbers;
  - a decision rule that can report "outside control";
  - added zeta controls;
  - a script name-collision fix.
- **Disclosure.** While checking the draft, the physics referee estimated part of the one-loop effect: +2 % (g = 1) and
  +14 % (g = 2) in ln(a/b), from the flux shift of the Killing-type vector subtowers. It also found that the
  non-universal power-law terms are O(1) at Λ_s. No decision rule below was set to reach or avoid a particular outcome.
- The protocol was frozen before any computation of it. Everything above the marker line at the end is frozen. Results
  are appended below it.

## 0. Purpose, rules and inputs

### 0.1 The question

- **Where the hybrid test left it.**
  - In a scalar-channel field (odd under the antipodal ℤ₂), the bidoublet (1,2,2) sits at 3/b² and the colour triplet
    (6,1,1) at 5/a², with a = R₅ and b = R₃.
  - So the doublet is the lighter iff a/b < √(5/3) = 1.29099.
  - The tree-level fitted ratios are 1.3219 (Test M's central trajectory), 1.3073 (composite sibling) and 1.3181
    (one-loop Pati–Salam gauge running). These are 1.3–2.4 % above the threshold.
- **Q.** Do corrections to the Kaluza–Klein gauge relations move the fitted ratio below 1.291, and can the effective
  theory decide this at all? Three kinds are considered.
  1. **Tree level.** The stabilising fluxes also enter the gauge kinetic terms.
  2. **One loop.** The massive Kaluza–Klein towers give threshold corrections.
  3. **The UV.** Is the 12D theory under control at these radii?

### 0.2 Model and formulas

- **(a) Tree relations with flux (flux option (i)).**
  - The gauge-covariant flux is F_n = q_n[vol_n(Dy) + F^a ∧ ω_a], with dω_a = ι_{K_a} vol_n and ω_a co-exact
    (ω_a = ⋆dK_a/λ_K).
  - With the action (1/2κ²)∫[R − 2Λ − Σ F_p²/(2p!)], the 4D gauge kinetic term is
    −(1/2κ²)(1/4) F^a F^b ∫_N [⟨K_a, K_b⟩ + q_n² ⟨ω_a, ω_b⟩] (form norms).
  - On Sⁿ(R), λ_K = 2(n−1)/R², so ∫|ω_a|² = ∫|K_a|²/λ_K.
  - The flux vacuum has q_n² = 2(n−1)/R², from the flux test. So the flux term equals the metric term, and each
    sphere's kinetic term doubles: **g₄² = 6/(M̄_Pl a)² and g_L² = g_R² = 4/(M̄_Pl b)²**. These replace 12/(M̄_Pl a)²
    and 8/(M̄_Pl b)².
  - Equivalently, the metric Killing vector A and the form vector B (along ω) form a 2 × 2 system with
    Z⁻¹M = [[q², −q], [−qλ_K, λ_K]] in each sphere's units. Its eigenvalues are 0 (the gauge boson, B = qA, kinetic
    Z_A + q²Z_B = 2Z_A) and 2λ_K.
  - The ratio relation g₄²/g_L² = (3/2)(b/a)² is unchanged, and the Kaluza–Klein scales rise by about √2.
- **(b) One-loop matching at μ₀ = 1/a.**
  - 1/g_i²(μ₀) = K_i + (1/8π²)[(b_i^light + ζ_i(0)) ln(Λ_UV a) + ½ ζ′_i(0)], with K₄ = (M̄_Pl a)²/6 and
    K_L = (M̄_Pl b)²/4.
  - ζ_i(s) = Σ_{massive modes} β T_i (m²a²)^{−s}.
  - β = (−1)^{2s}(2s+1)(1 − g²s(s+1))/6 per real 4D field of spin s and gyromagnetic ratio g.
  - g = 1 is central: the tree value for charged Kaluza–Klein states (Hosoya, Ishikawa, Ohkuwa and Yamagishi 1984).
    g = 2 is recorded.
  - T_i is the Dynkin index (T(4) = ½) times the dimension of the other factors. Conjugate irreps are both counted.
  - b^light comes from the engine's ps_gauge_coeffs for the trajectory's content.
  - (a, b) are solved self-consistently, with g_i(1/a) read on the trajectory.
- **(c) The Kaluza–Klein spectrum.**
  - Harmonics are labelled by (λ, μ), with multiplicities from Gelfand–Tsetlin branching and the Hodge recursion.
  - Masses are m²a² = C₆(λ) + ρ²C₄(μ), with ρ = a/b, except as follows.
  - **Vectors in the flux vacuum.** Because q_n² = 2Ric_n, the metric-vector operator is exactly Δ_H.
    - Metric co-closed 1-forms on S⁵ (⊗ functions on S³) pair with the C₄ vectors along ⋆₅dξ. Their two branches are
      C₆ ± √(8C₆) + ρ²C₄.
    - Metric co-closed 1-forms on S³ (⊗ functions on S⁵) pair with the C₂ vectors along ⋆₃dξ. Their branches are
      C₆ + ρ²(C₄ ± 2√C₄).
    - Metric vectors built from pairs of functions sit at C₆ + ρ²C₄.
    - All other form vectors take their Casimir masses.
    - The zero branches at the Killing level are the massless gauge bosons, and are excluded.
  - **Spin 2:** non-constant functions, Casimir masses.
  - **Metric spin 0:** TT (Sym² − Ω¹ + Killing − Ω⁰) plus one conformal scalar per non-constant function, with Casimir
    masses.
  - **Form scalars:** Casimir masses. The flux mixing of scalar modes is NOT included (declared).
  - **Parity:** the metric, C₄ and C₂ are even; C₃ is odd (recorded variant, with N_s = 429).
- **(d) Variants.**
  - Central: g = 1, core fields (metric + C₄ + C₂), Λ_UV a ∈ {1, Λ_s a}, on the 3 trajectories.
  - Recorded: g = 2, and core + C₃.
- **(e) UV control and scheme diagnostics.**
  - M₁₂¹⁰ = M̄_Pl²/Vol(N), with Vol(N) = π⁵a⁵b³.
  - Λ_s = M₁₂[(4π)⁶Γ(6)/N_s]^{1/10}, with N_s = 309. Λ_s⁰ is the same with N_s = 1.
  - U(Λ) = ½[(Λa)⁻² + (Λb)⁻²] is the natural size of higher-curvature corrections to the ratio, for O(1)
    coefficients. With coefficients of the natural curvature size λ_K R² ≈ 4–8, it would be several times larger.
  - **Power-law diagnostic.** The zeta scheme drops the power terms Σ_{p<0} c_p (Λa)^{−2p}/(−p). Their non-universal
    part P₄ − (K₄/K_L)P_L, relative to 16π²K₄, is recorded at Λ = Λ_s.

### 0.3 Pre-registered analytic claims (by hand and from the review, before any computation)

- **(a) Flux doubling.**
  - It holds: the exact-moment identity ∫|dK|² = λ_K∫|K|², and the 2 × 2 system of 0.2(a).
  - The corrected free ratio moves UP by about 0.4 % (central 1.3219 → about 1.327). So the margins become about
    1.7–2.8 %.
  - The scales become 1/a ≈ 4.8 × 10¹⁷ GeV and 1/b ≈ 6.4 × 10¹⁷ GeV.
  - 1/b (10^17.80) now lies above the (k_tr, n) window's upper edge, 10^17.77.
- **(b) Control, central.**
  - M₁₂a ≈ 0.85 and M₁₂b ≈ 0.64: the internal radii are below the reduced 12D Planck length.
  - Λ_s a ≈ 3.5 and Λ_s b ≈ 2.7.
  - U(Λ_s) ≈ 11 %, U(Λ_s⁰) ≈ 3.5 % and U(M₁₂) ≈ 190 %.
  - CONTROL: SUB-PLANCKIAN.
- **(c) One loop (recorded).** Shifts of ln(a/b) of a few per cent at g = 1, and of order 10 % at g = 2.
- **(d) Expected label:** DT = OUTSIDE CONTROL. It follows from (b) alone.

### 0.4 Rules

1. **Freezing.** The sha256 of the prefix up to and including the marker is checked by `scripts/kkt_run.py`.
2. **Files.** Logs `results/kkt_run_runN_output.txt`, one per run, with failed runs kept; record `results/kkt_run.json`.
3. **Runtime.** Codex CPython 3.12. The engine (pt_engine, pl_common, jl_common, mp_common) is imported unchanged and
   hash-checked. mpmath comes from `scripts/_deps`.
4. **Numerics.**
   - Heat traces factorise as K(t) = Σ ± S₅(t) S₃(ρ²t). The S³ shifts are multiplied by ρ², and the S³ series
     coefficients are scaled by ρ^{2p}.
   - Single sums obey Σ_{ν≥ν₀} P(ν)e^{−t(ν²−c)} = e^{ct}[Σ_k p_k(½Γ((k+1)/2)t^{−(k+1)/2} + Σ_j ζ(−k−2j)(−t)^j/j!)
     − Σ_{ν=1}^{ν₀−1} P(ν)e^{−tν²}].
   - Alternating sums use −Σ_j η(−k−2j)(−t)^j/j!, with remainder O(e^{−π²/(4ρ²t)}).
   - The paired-branch vector sums use 2e^{−tC}cosh(t√(8C)) = 2e^{−tC}Σ_k (8C)^k t^{2k}/(2k)! (and the S³ analogue
     with 4C). These are polynomial in C term by term.
   - ζ(0) = c₀.
   - ζ′(0) = Σ_{p≠0, p≤P} c_p t_c^p/p + c₀(γ_E + ln t_c) + ∫_{t_c}^∞ K dt/t.
   - ζ(s)Γ(s) = Σ_{p≤P} c_p t_c^{s+p}/(s+p) + ∫_{t_c}^∞ t^{s−1}K dt.
   - Settings: P = 10, JMAX = 16, mpmath at 30 digits, t_c = 0.01 (check at 0.02).
   - The ρ grid is 1.00–1.60 in steps of 0.05, with cubic-spline interpolation checked off-grid to 10⁻⁴. The t_c
     check is made at the grid maximum.
   - Assertions: every weighted mode has m²a² > 0, and |K(64)| < 10⁻²⁰.
   - Tolerances are absolute on |ζ′| ≤ 1, relative above 1.

### 0.5 Tests

- **K0, controls (10⁻¹⁰ unless stated).**
  - (i) Square torus: Z(0) = −1 and Z′(0) = −ln 2π − 2β′(0).
  - (ii) The operator with eigenvalues (k+1)² and multiplicity (k+1)² on S³: ζ(0) = 0 and ζ′(0) = −ζ(3)/2π².
  - (iii) A Pati–Salam-weighted product (the spin-2 tower, SU(4), ρ = 1.3) at s = 9, by the Mellin route against a
    direct sum (L = 260), to 10⁻⁸. Admissibility needs s > 5.
  - (iv) The multiplicity engine agrees with the hybrid test's recursion. The degrees of freedom per torus momentum are
    54 and C(10, p).
  - (v) Test M's central trajectory is reproduced.
  - (vi) Rectangular torus Σ′(m² + ρ²n²)^{−s} at ρ = 1.32: Z(0) = −1 and Z′(0) = −2 ln(2π η(iρ)²).
  - (vii) The S³ Laplacian (eigenvalues ν² − 1, ν ≥ 2, multiplicity ν²): ζ(0) = −1 and ζ′(0) = −ζ(3)/2π² − ln π.
  - (viii) Odd ν only: Σ_{ν odd} ν²(ν²)^{−s}: ζ(0) = 0 and ζ′(0) = 3ζ(3)/2π².
- **T1, the tree flux correction.**
  - The exact-moment Killing identity.
  - The 2 × 2 system: eigenvalues {0, 2λ_K}, massless eigenvector B = qA, kinetic factor 2.
  - The corrected free ratio and the scales on the three trajectories.
- **T2, control.** The numbers of 0.3(b).
- **T3, one loop (recorded estimate).**
  - The component zeta data.
  - The self-consistent ratio for each variant and trajectory.
  - The power-law diagnostic.
- **T4, the label.**

### 0.6 Labels

- **CONTROL:** SUB-PLANCKIAN if M₁₂a < 1 or M₁₂b < 1 (central); otherwise CONTROLLED.
- **DT (doublet–triplet):**
  - **OUTSIDE CONTROL** if CONTROL is SUB-PLANCKIAN, or if the largest |δ ln(a/b)| of the central one-loop model
    exceeds U(Λ_s), or if the non-universal power-law diagnostic exceeds the smallest margin.
  - Otherwise, let [R⁻, R⁺] be the range of the central-model ratios, with the corrected tree ratios included:
    - **PASS** if R⁺(1 + U) < √(5/3)(1 − U);
    - **FAIL** if R⁻(1 − U) > √(5/3)(1 + U);
    - **UNDECIDABLE** otherwise.
  - The threshold √(5/3) carries the same fractional uncertainty U, from higher-derivative corrections to the Φ masses.
- **Recorded:** FLUX DOUBLING CONFIRMED / NOT CONFIRMED; the direction and size of the tree ratio shift; the window
  status of 1/b.

### 0.7 Stated priors

| item | prior |
|---|---|
| K0 controls pass | 90 % |
| flux doubling confirmed | 95 % |
| tree ratio moves up by 0.2–0.6 % | 85 % |
| CONTROL SUB-PLANCKIAN | 97 % |
| DT OUTSIDE CONTROL / UNDECIDABLE / FAIL / PASS | 90 / 7 / 2 / 1 % |

### 0.8 What each outcome means (stated in advance)

- **OUTSIDE CONTROL.** The Kaluza–Klein reading of gauge couplings of realistic size puts the internal radii at or
  below the 12D Planck length. So neither the doublet–triplet question nor any quantitative coupling statement of the
  null-direction test is decided by the 12D effective theory. They are tree-level statements with O(U) or larger
  uncertainty.
  - Geometric doublet–triplet splitting stays possible but uncomputable without a UV completion.
  - The same caveat undercuts the "Kaluza–Klein scale fixes k_tr" reading.
- **PASS, FAIL or UNDECIDABLE.** These can arise only if the control estimate were wrong. They would be read with the
  recorded caveats (scalar flux mixing omitted, scheme dependence).
- **Flux doubling.** Independent of the label, it corrects the Kaluza–Klein scale of the null-direction test by about
  √2. It also moves 1/b out of the window.

(Results follow below; nothing above this line was edited after the run.)

## Results (27 September 2026)

**Overall label under the frozen rules: DT = OUTSIDE CONTROL.** Recorded labels: FLUX DOUBLING CONFIRMED; CONTROL
SUB-PLANCKIAN.
- **Tree level.** The flux doubling is confirmed. It raises the Kaluza–Klein scales by about √2 and moves the fitted
  ratio up by 0.4 %, away from the doublet–triplet threshold.
- **One loop.** The calculable part of the tower threshold barely moves the ratio (≤ 0.16 %). The choice of matching
  scale moves it up by up to 1.2 %. Neither goes toward the doublet side.
- **What could move the ratio by the needed ~2 %** is exactly what the effective theory cannot compute:
  - the radii are below the 12D Planck length (M₁₂a = 0.85);
  - the power-law terms that the zeta scheme drops carry a non-universal 9 % of K₄;
  - higher-curvature corrections are of natural size 11 %.

### Files, hashes, run

- **Protocol prefix** `4808b061…367a`, checked at start-up (PASS). The engine hashes match (PASS).
- **Script** `scripts/kkt_run.py` (`cd353273…ac1d`).
- **Log** `results/kkt_run_run1_output.txt` (1612 s); **record** `results/kkt_run.json`.
- Run 1 is the only run. There are no deviations.

### K0: controls (PASS)

| control | computed | exact |
|---|---|---|
| (i) square torus Z(0), Z′(0) | −1, −2.62106585182302 | −1, −ln 2π − 2β′(0) = −2.62106585182302 |
| (vi) rectangular torus, ρ = 1.32 | −1, −2.29245274490729 | −2 ln(2π η(iρ)²) = −2.29245274490729 |
| (ii) ν² with multiplicity ν² | 0, −0.0608969141167865 | 0, −ζ(3)/2π² |
| (vii) S³ Laplacian (ν² − 1, ν ≥ 2) | −1, −1.20562679996619 | −1, −ζ(3)/2π² − ln π |
| (viii) odd ν only | 0, 0.18269074235036 | 0, 3ζ(3)/2π² |
| (iii) PS-weighted spin-2 tower at s = 9 | 5.35469853404645 × 10⁻⁹ (Mellin) | the same by direct sum (relative 2 × 10⁻¹⁶) |

- **(iv)** The co-exact multiplicities agree with the hybrid test's recursion in 6870 cases, with no negative
  multiplicities. The degrees of freedom are 54 and C(10, p).
- **(v)** Test M's central trajectory is reproduced (M_t = 173.527657 GeV).

### T1: the tree-level flux correction (PASS; FLUX DOUBLING CONFIRMED)

- **Exact moments.** ∫|dK|²/∫|K|² = 8 on S⁵ and 4 on S³ (form norm).
- **The 2 × 2 system.** Its eigenvalues are {0, 2λ_K}, the massless eigenvector is B = qA, and the kinetic factor is 2.

| trajectory | old 1/R₅, 1/R₃ (GeV) | old ratio | corrected 1/R₅, 1/R₃ (GeV) | corrected ratio | change |
|---|---|---|---|---|---|
| central (LRT, Test M) | 3.414, 4.513 × 10¹⁷ | 1.32191 | 4.804 × 10¹⁷ (10^17.682), 6.375 × 10¹⁷ (10^17.804) | **1.32716** | +0.398 % |
| composite sibling | 3.395, 4.439 × 10¹⁷ | 1.30727 | 4.777 × 10¹⁷, 6.267 × 10¹⁷ | 1.31187 | +0.352 % |
| LRT, one-loop PS gauge | 3.418, 4.505 × 10¹⁷ | 1.31814 | 4.809 × 10¹⁷, 6.363 × 10¹⁷ | 1.32327 | +0.390 % |

- **Margins.** Above √(5/3) they are now +2.80 %, +1.62 % and +2.50 %.
- **The window.** 1/R₅ stays inside the (k_tr, n) window W_exp. 1/R₃ now lies outside it: 10^17.80, above the upper edge
  10^17.77.

### T2: control (SUB-PLANCKIAN)

| trajectory | M₁₂ (GeV) | M₁₂a | M₁₂b | Λ_s a | Λ_s b | U(Λ_s) | U(Λ_s⁰) | U(M₁₂) |
|---|---|---|---|---|---|---|---|---|
| central | 4.08 × 10¹⁷ | 0.850 | 0.640 | 3.53 | 2.66 | 11.1 % | 3.5 % | 191 % |
| composite | 4.05 × 10¹⁷ | 0.848 | 0.646 | 3.52 | 2.68 | 11.0 % | 3.5 % | 189 % |
| W2 | 4.08 × 10¹⁷ | 0.849 | 0.641 | 3.53 | 2.66 | 11.1 % | 3.5 % | 191 % |

### T3: one loop (recorded estimate; checks PASS)

- **Numerical checks.**
  - Every weighted mode has m²a² ≥ 3.0 at ρ = 1.00 and 1.60, and |K(64)| ≤ 2 × 10⁻³¹.
  - The t_c check (0.01 against 0.02) agrees to 2.8 × 10⁻¹⁷ at ρ = 1.30 and 1.60.
  - The spline interpolation is checked to 6.3 × 10⁻⁷ at ρ = 1.325.
- **Component zeta data at ρ = 1.30, with unit β,** as (ζ(0), ζ′(0)):
  - The paired vector branches dominate the charged towers: VA5 (−3.49, −1.64) for SU(4), and VA3 (−1.75, −0.52) for
    SU(2)_L.
  - The metric scalars contribute G0 = (4.05, −8.32) for SU(4) and (1.93, −3.94) for SU(2)_L.
  - The spin-2 tower is small: (−0.0023, −0.025).
  - All form components are ≤ 0.04.
- **b_light** (SU4, SU2L, SU2R): LRT (−10, −2, −2); composite (−10.33, −3, −2.33).
- **The self-consistent ratio a/b, by variant:**

| trajectory | g | fields | scheme 1/a | scheme Λ_s |
|---|---|---|---|---|
| central | 1 (central) | core | 1.32859 (+0.01 %) | 1.34483 (+1.23 %) |
| central | 1 | core + C₃ | 1.32859 | 1.34443 |
| central | 2 (recorded) | core | 1.32623 (−0.16 %) | 1.33270 (+0.32 %) |
| composite | 1 | core | 1.31385 | 1.32773 (+1.07 %) |
| composite | 2 | core | 1.31156 | 1.31546 |
| W2 | 1 | core | 1.32475 | 1.34098 (+1.23 %) |
| W2 | 2 | core | 1.32240 | 1.32876 |

  The percentages are shifts of ln(a/b) from each trajectory's common-μ₀ tree ratio.
- **What drives each shift.**
  - The zeta-regularised finite part of the tower moves the ratio by at most 0.16 %.
  - The Λ_s scheme's +1.2 % comes almost entirely from the light running between 1/a and Λ_s:
    (b_i^light + ζ_i(0)) ln(Λ_s a) with b₄ = −10 against b_L = −2.
- **The power-law diagnostic at Λ_s a = 3.53.** P₄ = −5.75 and P_L = −4.56 (in 1/g² units). Their non-universal part
  is −9.0 % of K₄, which is 5.5 times the smallest margin.

### T4: the label

- CONTROL is SUB-PLANCKIAN.
- The central one-loop max |δ ln R| = 1.2 %, below U(Λ_s) = 11.1 %.
- The non-universal power part is 9.0 %, above the smallest margin of 1.6 %.
- **So DT = OUTSIDE CONTROL**, fixed by the first and third criteria.

### What it means

1. **The doublet–triplet question cannot be settled inside the Kaluza–Klein theory.**
   - Gauge couplings of realistic size (g ≈ 0.5) from a 12-dimensional metric require internal radii below the 12D
     Planck length. With the flux doubling, M₁₂a = 0.85 and M₁₂b = 0.64.
   - At such radii, three things are of the same order as the 1.6–2.8 % gap that decides whether the Higgs doublet or
     a colour triplet is lighter:
     - higher-curvature corrections (natural size about 11 %);
     - the scheme-dependent power-law pieces (9 %);
     - the choice of matching scale (1.2 %).
   - Geometric doublet–triplet splitting stays possible, but it cannot be computed without a UV completion.
2. **What can be computed points the wrong way, and weakly.**
   - The flux doubling moves the ratio up by 0.4 %.
   - The one-loop tower, in the zeta scheme, moves it by ≤ 0.16 %.
   - Imposing the Kaluza–Klein relation at the 12D strong-coupling scale moves it up by 1.2 %.
   - None of these brings a/b toward √(5/3) = 1.291.
3. **The flux doubling is a real correction to earlier results.**
   - The null-direction test's Kaluza–Klein scales rise by √2: 1/R₅ = 4.8 × 10¹⁷ GeV and 1/R₃ = 6.4 × 10¹⁷ GeV.
   - 1/R₃ is now outside the window where the top-mass fit wants the transition scale. That weakens the "Kaluza–Klein
     scale = k_tr" reading.
   - The E and Ein labels of the null-direction test are unchanged, since the ratio relation is unchanged.
4. **The same caveat covers all quantitative Kaluza–Klein coupling statements.** Those include the null-direction
   test's free ratio 1.32 and its E and Ein comparisons. They are tree-level statements with O(10 %) theory
   uncertainty, not predictions.

### Priors against outcomes

| item | prior | outcome |
|---|---|---|
| K0 controls pass | 90 % | **PASS** (all eight to 10⁻¹⁵ or better) |
| flux doubling confirmed | 95 % | **CONFIRMED** |
| tree ratio moves up by 0.2–0.6 % | 85 % | **yes** (+0.35 to +0.40 %) |
| CONTROL SUB-PLANCKIAN | 97 % | **yes** |
| DT: OUTSIDE CONTROL / UNDECIDABLE / FAIL / PASS | 90 / 7 / 2 / 1 % | **OUTSIDE CONTROL** |
