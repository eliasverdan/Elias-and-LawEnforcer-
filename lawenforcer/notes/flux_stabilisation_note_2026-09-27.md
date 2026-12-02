# Flux stabilisation of the null-direction space S⁵ × S³ — frozen protocol (27 September 2026)

*Written at the author's request ("test the flux stabilisation next"), after
`RESULTS_2026-09-27_null_direction_kk.md` (label WEAKENED). Frozen at creation, before any computation of this
protocol. Everything above the marker line at the end is frozen. Results are appended below it.*

## 0. Purpose, rules and inputs

### 0.1 The question

- **Where the null-direction test left candidate A.**
  - Kaluza–Klein on S⁵ × S³ carries the Pati–Salam gauge fields.
  - The twisted projective quotient leaves one chiral 16 as a representation.
  - The observed couplings need a radius ratio R₅/R₃ = 1.322. The natural choices give 1 (FAIL) and √2 (the Einstein
    product, INCONCLUSIVE at 14 %).
  - The fermions are massive Kaluza–Klein-scale modes, and the metric does not supply the Majorana Higgs (10,1,3).
- **Q.** Can form fluxes, the standard Freund–Rubin mechanism, do four things?
  1. Fix R₅/R₃, ideally near 1.32.
  2. Stabilise the radii.
  3. Make the family massless and chiral.
  4. Supply the (10,1,3).

### 0.2 Model

- **Action.** 12-dimensional gravity with a cosmological constant and form fields:
  S = (1/2κ²) ∫ √−G [R − 2Λ − Σ_p F_p²/(2 p!)].
- **Backgrounds.** M⁴ × S⁵(a) × S³(b), with three flux options:
  - (i) magnetic F₅ = q₅ vol(S⁵) and F₃ = q₃ vol(S³), with Λ tuned so that M⁴ is flat;
  - (ii) the Freund–Rubin case: a single flux on the whole internal space, F₈ = q vol(S⁵ × S³), equivalently an
    electric F₄ ∝ vol(M⁴), with Λ = 0, which makes M⁴ anti-de Sitter;
  - (iii) no flux.
  Flux quantisation fixes ∫F over the relevant cycle, so q₅ ∝ a⁻⁵, q₃ ∝ b⁻³ and q ∝ a⁻⁵b⁻³.
- **The 4D potential.** In Einstein frame, with σ₅ = ln a and σ₃ = ln b:
  V(σ) = (1/2κ₄²) e^{−5σ₅−3σ₃} [−20e^{−2σ₅} − 6e^{−2σ₃} + 2Λ + Σ flux terms].
  - The flux terms are (n₅²/2)e^{−10σ₅} + (n₃²/2)e^{−6σ₃} in (i) and (n²/2)e^{−10σ₅−6σ₃} in (ii).
  - The kinetic matrix of (σ₅, σ₃) is K̃_ij = n_iδ_ij + n_in_j/2, with (n₅, n₃) = (5, 3), in units of 1/κ₄².
  - Masses are the eigenvalues of K̃⁻¹ Hess(V)/2 in these units. In anti-de Sitter, the AdS radius comes from
    V_min = −3/(κ₄²L²), and stability needs m²L² ≥ −9/4 (Breitenlohner–Freedman).
- **Fermions.** On the ambient-constant (Killing) sector of S⁵ × S³:
  - the internal Dirac operator is D = D₅ ⊗ 1 ⊗ σ₁ + 1 ⊗ D₃ ⊗ σ₂, with Γ_int = σ₃;
  - D₅ = −(5/2a)s₅ and D₃ = −(3/2b)s₃, where s₅ and s₃ are the Killing signs (Bär); s₅ = ±1 is the 4/4̄ of SU(4)
    and s₃ = ±1 is the (2,1)/(1,2);
  - the flux Pauli couplings act as c₅σ₁ (from F̸₅) and c₃σ₂ (from F̸₃), and F̸₈ as c₈σ₃.

### 0.3 Pre-registered analytic claims (by hand, before any computation)

- **(a) Option (i).**
  - The field equations give a² = 8/q₅², b² = 4/q₃² and Λ = q₅² + q₃²/2. So R₅/R₃ = √2 q₃/q₅: a free parameter,
    set by the flux quanta.
  - The observed 1.322 needs q₃/q₅ = 0.935, nearly equal flux densities. Exactly equal densities give √2.
  - The two homogeneous moduli are stable: Hess(B) = diag(320/a², 48/b²) at the extremum.
- **(b) Option (ii).** The internal space must be Einstein, so R₅/R₃ = √2 is forced, giving r = 3/4 against the
  observed 0.858, as in the null-direction test. M⁴ is anti-de Sitter. The stability of the two homogeneous moduli
  against the Breitenlohner–Freedman bound is to be computed.
- **(c) Option (iii).** Flat M⁴ is impossible: there is no extremum with V = 0.
- **(d) The fermions.**
  - M = (D₅ + c₅) ⊗ σ₁ + (D₃ + c₃) ⊗ σ₂ satisfies M² = (D₅ + c₅)² + (D₃ + c₃)².
  - Zero modes exist only on the four tuned points (c₅, c₃) = (5s₅/2a, 3s₃/2b). Each gives one Killing-sign sector,
    one of (4,2,1), (4,1,2), (4̄,2,1), (4̄,1,2), with both internal chiralities: vectorlike, index 0.
  - No choice gives both halves of a family, (4,2,1) (+,+) and (4̄,1,2) (−,−).
  - c₈σ₃ only lifts modes: M² gains c₈².
  - Generally, S⁵ × S³ is stably parallelisable, so Â = 1 and the index of any such operator is 0; on the free,
    twisted ℤ₂ quotient it is 0 as well.
  - **So fluxes cannot give a chiral massless family.**
- **(e) The Higgs from the flux potentials.**
  - The 4-form potential C₄ of F₅, with two legs on S⁵ and two on S³, contains 4D scalars in (10,1,3) and (10,3,1).
    This is because 10|SO(5) = Λ²ℝ⁵ and (1,3)|SO(3) ⊃ 3.
  - The 2-form potential C₂ of F₃, with both legs on S³, contains a (1,2,2), because (2,2)|SO(3) ⊃ 3.

### 0.4 Rules

1. **Freezing.** The sha256 of the prefix up to and including the marker is checked by `scripts/fsk_run.py`.
2. **Files.** Script `scripts/fsk_run.py`; logs `results/fsk_run_runN_output.txt`, one per run, with failed runs
   kept; record `results/fsk_run.json`.
3. **Runtime.** Codex CPython 3.12, numpy only.
4. **Numerics.** Extrema by Newton on the analytic gradient, to 10⁻¹². Hessians from the analytic second derivatives,
   cross-checked by central differences (h = 10⁻⁴) to 10⁻⁶ relative. Zero modes are eigenvalues of M below 10⁻¹⁰.

### 0.5 Tests

- **F0, controls.** For option (i) at random (q₅, q₃), the extremum of V with V = 0 reproduces a² = 8/q₅²,
  b² = 4/q₃² and Λ = q₅² + q₃²/2 to 10⁻¹⁰. The 12D Einstein equations (Ricci against the stress of each flux, per
  block) hold there to 10⁻¹².
- **F1, option (i).**
  - R₅/R₃ as a function of q₃/q₅: the claim √2 q₃/q₅, the value 0.935 for the observed ratio, and √2 at equal
    densities.
  - The spectrum of the homogeneous moduli: both masses positive?
- **F2, option (ii).**
  - The extremum ratio: √2?
  - The two moduli's m²L² against −9/4.
- **F3, option (iii).** Whether V has a critical point with V = 0: no, as claimed.
- **F4, the fermions.** The 64 × 64 Killing-sector model, with a = √2 and b = 1:
  - (i) the zero-mode dimension over a 41 × 41 grid in (c₅, c₃), and at the four tuned points;
  - (ii) at each tuned point, the Pati–Salam content and the signature of Γ_int on the kernel;
  - (iii) with c₈ ≠ 0 there are no zero modes;
  - (iv) recorded: the index 0 from Â(S⁵ × S³) = 1 (p₁ = p₂ = 0, stable parallelisability).
- **F5, the Higgs.** Branching:
  - (i) 10|so(5) contains Λ² (so(5) Casimir 6);
  - (ii) (1,3)|so(3) contains 3;
  - (iii) (2,2)|so(3) contains 3.
  Hence (10,1,3) ⊂ C₄ harmonics and (1,2,2) ⊂ C₂ harmonics at the first level.

### 0.6 Labels

- **R, the ratio:**
  - FIXED √2 in option (ii) (r = 3/4; against the observed 0.858 this is the null-direction test's INCONCLUSIVE);
  - FREE in option (i);
  - labels as computed.
- **S, stability:** STABLE or UNSTABLE for each option, for the homogeneous moduli only; squashing and flux modes are
  not tested.
- **C, chirality:**
  - NO CHIRAL ZERO MODES if F4 finds only vectorlike kernels, and never both halves of a family;
  - CHIRAL otherwise, which would contradict the index claim and indicate an error.
- **H, the Higgs:** YES or NO, from F5.
- **Overall label for candidate A in Kaluza–Klein form:**
  - **NO CHIRAL MATTER** if C = NO CHIRAL ZERO MODES. The gauge fields and the Higgs can live in 12D, but the chiral
    family cannot, without a further ingredient.
  - **SURVIVES** if C = CHIRAL, R is fixed near 1.32, and S = STABLE.
  - **INCONCLUSIVE** otherwise.

### 0.7 Stated priors (before any computation)

| item | prior |
|---|---|
| F0 controls pass | 97 % |
| option (i): ratio free (√2 q₃/q₅); moduli stable | 97 %; 85 % |
| option (ii): ratio √2 forced | 97 % |
| option (ii): both moduli above the Breitenlohner–Freedman bound | 55 % |
| option (iii): no flat vacuum | 97 % |
| C = NO CHIRAL ZERO MODES | 95 % |
| H: (10,1,3) and (1,2,2) from the flux potentials | 90 % |
| overall NO CHIRAL MATTER | 93 % |

### 0.8 What each outcome means (stated in advance)

- **NO CHIRAL MATTER.** This is Witten's 1983 Kaluza–Klein chirality obstruction in our setting. The null-direction
  space with fluxes can host the Pati–Salam gauge fields and the Higgs content: (1,2,2) from the metric or the
  3-form, and (10,1,3) from the 4-form of the stabilising flux. It cannot produce the chiral family.
  - The chiral 16 then needs a further ingredient. Each option undercuts "force fields from a metric" to some
    degree:
    - a higher-dimensional gauge background with non-zero index, which reintroduces fundamental Yang–Mills fields;
    - branes, which break Pati–Salam at their position;
    - fermions without an internal kinetic term, which is not 12D-covariant but is natural if the internal space is
      the fibre's null directions rather than physical space.
  - The flux ratio that fits the couplings is nearly equal densities (q₃/q₅ ≈ 0.94). That is a free parameter, not a
    prediction, unless a principle fixes it.
- **SURVIVES.** Candidate A becomes a complete Kaluza–Klein model to be tested further, with its phenomenology and
  proton decay through the (6,2,2) vectors.

(Results follow below; nothing above this line was edited after the run.)

## Results (27 September 2026)

**Overall label under the frozen rules: NO CHIRAL MATTER.**
- **Fluxes stabilise the spheres but do not predict the ratio.**
  - Option (i) puts one flux on each sphere. Both radii are stabilised with flat M⁴.
  - R₅/R₃ = √2 q₃/q₅ is set by the ratio of the two flux densities.
  - The observed 1.322 needs q₃/q₅ = 0.935.
- **The only option that fixes the ratio is unstable.**
  - Option (ii) is Freund–Rubin: one flux over all of S⁵ × S³. It forces R₅/R₃ = √2.
  - Its relative-size mode is below the Breitenlohner–Freedman bound: m²L² = −18/7 against −9/4.
  - Its AdS₄ radius is only 0.57 R₅.
- **No flux gives a chiral family.**
  - A tuned flux can make one quarter of a family massless.
  - It always comes with both 4D chiralities, and the index is zero.
- **The flux potentials do carry the Higgs.**
  - The 4-form potential of the S⁵ flux contains one physical (10,1,3) and one (10,3,1).
  - The 2-form potential of the S³ flux contains one bidoublet (1,2,2).

### Files, hashes, run

- **Protocol prefix** `3a6c1f75…1a50`, checked at start-up (PASS).
- **Script** `scripts/fsk_run.py` (`6ba1f682…c215`).
- **Input** `results/ndk_run.json` (`100c1376…1fb0`), which supplies the free ratio R₅/R₃ = 1.3219063.
- **Log** `results/fsk_run_run1_output.txt`; **record** `results/fsk_run.json`. Run 1 is the only run. It took 1 s.
- **Implementation choices within the frozen rules** (not deviations):
  - The Hessian cross-check uses central differences of the analytic gradient, with a max-norm relative error.
  - The F4 grid covers c₅ ∈ [−2t₅, 2t₅] and c₃ ∈ [−2t₃, 2t₃], with t₅ = 5/2a and t₃ = 3/2b. So the four tuned
    points are grid nodes.
- **No deviations.**

### F0: controls (PASS)

- **The sphere Ricci tensor.** The conformally flat formula gives (n − 1)/a² to 9.8 × 10⁻¹⁵ for n = 5 and n = 3.
- **The closed form.** At five random flux pairs, the Newton extremum reproduces a² = 8/q₅², b² = 4/q₃² and
  Λ = q₅² + q₃²/2 to 2.7 × 10⁻¹⁵.
- **The 12D Einstein equations** hold per block (M⁴, S⁵, S³ and off-diagonal) to 1.5 × 10⁻¹⁵.
- **The Hessian cross-check** agrees to 8.6 × 10⁻⁷, within the 10⁻⁶ limit. This is the h² truncation error, which
  was estimated at 8.57 × 10⁻⁷ before the run.

### F1: option (i), one flux on each sphere (PASS; R = FREE, S = STABLE)

| q₃/q₅ | R₅/R₃ at the extremum | √2 q₃/q₅ | moduli m²R₅² |
|---|---|---|---|
| 0.500 | 0.7071068 | 0.7071068 | 1.48, 17.32 |
| **0.9347 (observed)** | **1.3219063** | 1.3219063 | 4.13, 21.65 |
| 1 (equal densities) | 1.4142136 | 1.4142136 | 4.51, 22.69 |
| 1.500 | 2.1213203 | 2.1213203 | 6.67, 34.53 |
| 2.000 | 2.8284271 | 2.8284271 | 7.72, 53.08 |

- **The ratio.** R₅/R₃ = √2 q₃/q₅ holds at every extremum, to 1.6 × 10⁻¹⁵. It is a free parameter, set by the
  flux densities: **R = FREE**. Recall the Kaluza–Klein coupling ratio r = g₄²/g_L² = (3/2)(R₃/R₅)².
  - Equal densities give the Einstein ratio √2 (r = 3/4, 14 % from the data).
  - The data need densities about 7 % apart.
- **The Hessian.** Hess(U) = diag(320/a², 48/b²), as claimed in 0.3(a), to 6.7 × 10⁻¹⁵.
- **The moduli.** Both homogeneous moduli are massive at every point: **S = STABLE** (homogeneous modes only).
  - At the observed ratio, m = 2.03/R₅ and 4.65/R₅.
  - With 1/R₅ = 3.41 × 10¹⁷ GeV, that is 6.9 × 10¹⁷ and 1.6 × 10¹⁸ GeV.
- **The price.** Flat M⁴ requires the 12D cosmological constant tuned to Λ = q₅² + q₃²/2. This is the usual
  cosmological-constant tuning of a Minkowski flux vacuum.

### F2: option (ii), Freund–Rubin (PASS; R = FIXED √2, S = UNSTABLE)

- **The ratio.** From three starts the extremum has R₅/R₃ = √2 to 10⁻¹²: **R = FIXED √2**.
- **The vacuum.** M⁴ is anti-de Sitter, with L = 0.567 R₅. There is no separation between the 4D curvature scale
  and the Kaluza–Klein scale.
- **The Einstein equations.** The 12D equations hold per block to 3.5 × 10⁻¹⁴. In the 4D block, R_μν = (U/2)g_μν is
  taken from the reduced action, so this also validates the potential's normalisation.
- **The moduli against the bound:**
  - the overall volume mode has m²L² = 18.000;
  - the relative-size mode at fixed volume has m²L² = −2.5714;
  - the Breitenlohner–Freedman bound is −2.25, so the relative mode is below it: **S = UNSTABLE**.
- **Closed forms** (derived after the freeze, before the run):
  - the volume mode is 18 and the relative mode is −18/(q − 1), with q = 8 internal dimensions: −18/7;
  - so the compactification is stable only for q ≥ 9;
  - this is the product-space instability of Freund–Rubin compactifications found by DeWolfe, Freedman, Gubser,
    Horowitz and Mitra (2002).

### F3: option (iii), no flux (PASS; R = NO MINKOWSKI VACUUM)

- **No flat vacuum.** On the surface V = 0, ∂V/∂σ₅ = 40 e^{−7σ₅−3σ₃} > 0 at all 10⁴ sample points. So there is no
  critical point with V = 0.
- **Recorded.** For Λ > 0 there is exactly one critical point, the Einstein product dS₄ × S⁵ × S³, with a² = 20/Λ and
  b² = 10/Λ.
  - Both moduli are tachyonic there, with m²ℓ² = −6 and −6.
  - For Λ ≤ 0 there is no critical point at all.

### F4: fermions (PASS; C = NO CHIRAL ZERO MODES)

- **Model checks.** M is Hermitian, anticommutes with Γ_int, satisfies M² = (D₅ + c₅)² + (D₃ + c₃)², and
  ω = G₆G₄. All hold to 9 × 10⁻¹⁶.
- **(i) Where the zero modes are.** Over the 41 × 41 grid, zero modes occur only at the four tuned nodes, 16 at each.
  Elsewhere on the grid the smallest |eigenvalue| is 0.15.
- **(ii) What is massless at each tuned point.** Each kernel is one Pati–Salam sector, carrying both internal
  chiralities:

| tuned (s₅, s₃) | (c₅, c₃) | massless content | Γ_int (+, −) | index | on the twisted quotient |
|---|---|---|---|---|---|
| (+, +) | (+1.768, +1.500) | (4,2,1) | (8, 8) | 0 | (4,2,1)_L ⊕ (4,2,1)_R |
| (+, −) | (+1.768, −1.500) | (4,1,2) | (8, 8) | 0 | none |
| (−, +) | (−1.768, +1.500) | (4̄,2,1) | (8, 8) | 0 | none |
| (−, −) | (−1.768, −1.500) | (4̄,1,2) | (8, 8) | 0 | (4̄,1,2)_L ⊕ (4̄,1,2)_R |

- **(ii) continued.** No tuned point, and no grid node, carries both halves of the family. The two halves need
  opposite signs of the F₅ coupling.
- **(iii)** With c₈ = 0.37 there are no zero modes; the smallest |eigenvalue| is exactly 0.37 at the tuned points.
- **(iv) Recorded.** S⁵ × S³ is stably parallelisable, so p₁ = p₂ = 0 and Â₂ = 0.
  - The index of the Dirac operator plus any zeroth-order (flux) term is therefore 0.
  - The equivariant index also vanishes (Atiyah–Hirzebruch), since the isometries act non-trivially.
- **Recorded: the twisted quotient, and a correction to how the null-direction result reads.**
  - Each sphere's antipodal map preserves orientation. So the ℤ₂ acts on the Killing sector as εω ⊗ 1, trivially on
    the internal-chirality factor.
  - The quotient therefore keeps the two halves of the family, (4,2,1) and (4̄,1,2), each with both 4D chiralities.
  - So the null-direction test's "one chiral 16" is chiral as a Spin(10) representation: a 16 rather than a 16′.
    It is not chiral in the 4D sense. As 4D fields the surviving modes are 16 ⊕ 16̄, a vectorlike pair.

### F5: the Higgs (PASS; H = YES)

- **(i)** The 10 of su(4), restricted to so(5), is Λ²ℝ⁵ (Casimir 6).
- **(ii)** Each of (3,1) and (1,3), restricted to so(3), is the 3.
- **(iii)** (2,2), restricted to so(3), is 1 ⊕ 3.
- **Recorded (after the freeze): the physical-mode count.** This uses Frobenius reciprocity on
  (SO(6) × SO(4))/(SO(5) × SO(3)) and the Hodge decomposition, with no harmonic forms in non-trivial
  representations.
  - **(10,1,3):** it appears in the internal 4-forms with multiplicity 2, of which 1 is exact. So C₄ has **one
    physical (10,1,3) scalar**. The same holds for the (10,3,1).
  - **(1,2,2):** C₂ has **one physical scalar**, the co-exact 2-form ⋆₃df on S³, with f the first harmonic.
  - **No mixing with the metric.** The 10 is in none of the metric's SO(5) types, so the (10,·,·) modes have no metric
    partner to mix with.
  - The masses were not computed. They are of Kaluza–Klein order.

### What it means

1. **Fluxes can stabilise the spheres, but they do not predict the ratio.**
   - With one flux on each sphere, both radii are fixed and stable in flat 4D space.
   - The ratio R₅/R₃ is set by the ratio of the two flux densities, which is as free as the couplings it would
     explain.
   - The data need the S³ flux density about 7 % below the S⁵ one.
   - Nothing in the construction relates two different form fields, so this is a fit, not a prediction.
2. **The Einstein ratio has no stable flux realisation.**
   - The only flux that forces a ratio, a single Freund–Rubin flux over the whole internal space, forces √2. That is
     the null-direction test's Einstein product, already 14 % off in the coupling ratio.
   - It is unstable to one sphere growing while the other shrinks: m²L² = −18/7, below the bound −9/4. This happens
     for every product of spheres with fewer than 9 internal dimensions.
   - It would also give a 4D cosmological constant of Kaluza–Klein size.
   - Without flux there is no flat vacuum at all.
3. **The Kaluza–Klein route cannot produce the chiral family.**
   - In every flux background the massless fermions come in left–right pairs within each Pati–Salam sector.
   - Tuning a flux can make one quarter of a family massless. Even on the twisted quotient, which keeps exactly the
     two halves of the family, the two halves need opposite fluxes and each comes with both chiralities.
   - This is Witten's 1983 Kaluza–Klein chirality obstruction. The index theorem makes it general for S⁵ × S³ with
     any flux: Â = 1, and the equivariant index vanishes.
   - It also corrects the reading of the null-direction test. Its "one chiral 16" means a 16 of Spin(10) rather than
     a 16′. In 4D it is a vectorlike 16 ⊕ 16̄.
4. **The flux potentials supply the Higgs fields the model needs.**
   - The 4-form potential of the stabilising S⁵ flux contains exactly one physical (10,1,3) and one (10,3,1). These
     are the left–right symmetric Majorana triplets used by Test M (parity + triplets).
   - The 2-form potential of the S³ flux contains a bidoublet (1,2,2).
   - So in the stable option, the 12D fields carry every Higgs representation of the Pati–Salam model: the
     bidoublet and both triplets.
   - The catch: these fields sit at the Kaluza–Klein scale. A light bidoublet would need tuning, as in any
     Kaluza–Klein Higgs.
5. **Where this leaves candidate A.**
   - In Kaluza–Klein form it is a consistent home for the force fields (Pati–Salam gauge fields from the metric) and
     for the Higgs fields (from the stabilising fluxes).
   - It is not a home for the chiral matter. The family has to come from outside the Kaluza–Klein tower.
   - The pre-registered ways out each cost something:
     - a gauge background with non-zero index, which reintroduces fundamental Yang–Mills fields. For example, a
       bundle pulled back from S⁸ has ch₄ = −c₄/6 ≠ 0;
     - fixed points or branes, which break Pati–Salam there (the present ℤ₂ acts freely);
     - fermions that are not fields on the internal space.
   - The last option matches the metric-bundle reading: the family is the finite, spectral 16 at the observer's
     fibre point, while the gauge and Higgs fields come from the null-direction geometry. That hybrid has the
     structure of candidate B (almost-commutative geometry), but with a geometric origin for the gauge fields. It
     would need its own protocol.
   - A non-compact internal space (Wetterich-type reductions) is another known way around the obstruction. It was
     not pre-registered here.

### Priors against outcomes

| item | prior | outcome |
|---|---|---|
| F0 controls pass | 97 % | **PASS** |
| option (i): ratio free (√2 q₃/q₅); moduli stable | 97 %; 85 % | **yes; yes** (m²R₅² = 4.13, 21.65 at the observed ratio) |
| option (ii): ratio √2 forced | 97 % | **yes** |
| option (ii): both moduli above the Breitenlohner–Freedman bound | 55 % | **no**: the relative mode has −18/7 < −9/4 |
| option (iii): no flat vacuum | 97 % | **yes** |
| C = NO CHIRAL ZERO MODES | 95 % | **yes** |
| H: (10,1,3) and (1,2,2) from the flux potentials | 90 % | **yes** (one physical mode each) |
| overall NO CHIRAL MATTER | 93 % | **NO CHIRAL MATTER** |
