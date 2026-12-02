# Predictive tests A, B, C of the declared-vacuum construction: frozen protocol (24 September 2026)

*Pre-registered before any computation. Everything above the marker line at the end of this protocol is frozen.
Results are appended below it; deviations from the protocol are recorded there as deviations, and the verdict under
the frozen rules is always reported first.*

*Protocol v2.*
- v1 was frozen a few minutes earlier (prefix sha256
  `261c6a68f84c570b910013086340b449317c79f20125a46d1c52c7e6c99b942f`).
- Before any script was written, it was found that v1's primary scalar content, a quaternionic bidoublet (one
  doublet), forces m_u = m_d at the PS scale. It therefore cannot carry the top-dominated Yukawa relations of §A.1.
- v2 replaces it with the complex bidoublet (the linear span of the Dirac fluctuations), with the declared doublet
  splitting of Reading A §7.6. Nothing else changed.

## 0. Purpose, rules and inputs

The restatement paper (`restatement_paper/restatement.pdf`) leaves a construction that selects the Pati–Salam
(PS) type and its finite algebra, with the vacuum declared (one condition) and no forward prediction. On 24 Sep the
author asked for the three avenues that could restore predictivity:
- **A.** Make the surviving theory predictive and test it: the constrained spectral PS model.
- **B.** The last in-class hole in the lock theorem: curved, compact and non-constant backgrounds.
- **C.** Planck-scale (asymptotic-safety-type) boundary conditions.

This protocol fixes the models, the inputs, the observables and the decision rules before anything is computed.
v50's numbers were partly fitted after the fact; these rules exist to prevent that.

Rules.
1. Nothing above the marker changes after freezing (sha256 of the prefix up to and including the marker line).
2. Scripts: `scripts/pt_*.py`. Logs: `results/pt_*_runN_output.txt`, one per run; failed runs are kept.
3. A variant that is not in the variation sets below may be reported, but it cannot change a verdict.
4. Every quantitative verdict states its theory uncertainty as defined here, not as chosen afterwards.

Inputs (PDG 2024 unless stated):
- M_t = 172.57 ± 0.29 GeV (pole); M_h = 125.20 ± 0.11 GeV; α_s(M_Z) = 0.1180 ± 0.0009;
  M_W = 80.3692 ± 0.0133 GeV; M_Z = 91.1880 GeV; v = 246.22 GeV.
- MS-bar couplings at μ = M_t: the NNLO fitting formulas of Buttazzo et al., JHEP 12 (2013) 089, eqs. (55), (57)–(60):
  - λ(M_t) = 0.12604 + 0.00206(M_h/GeV − 125.15) − 0.00004(M_t/GeV − 173.34) ± 0.00030;
  - y_t(M_t) = 0.93690 + 0.00556(M_t/GeV − 173.34) − 0.00042(α_s − 0.1184)/0.0007 ± 0.00050;
  - g₂(M_t) = 0.64779 + 0.00004(M_t/GeV − 173.34) + 0.00011(M_W − 80.384 GeV)/(0.014 GeV);
  - g_Y(M_t) = 0.35830 + 0.00011(M_t/GeV − 173.34) − 0.00020(M_W − 80.384 GeV)/(0.014 GeV);
  - g₃(M_t) = 1.1666 + 0.00314(α_s − 0.1184)/0.0007 − 0.00046(M_t/GeV − 173.34).

  Potential convention V = −½m²|H|² + λ|H|⁴, so λ equals λ_h below (V₄ = ¼λ_h h⁴ with |H|² = h²/2).
  Predicted MS-bar values at M_t are converted to pole masses by inverting these linear formulas (their ± terms are
  part of the theory uncertainty).
- Neutrino target: m₃ ≥ √Δm²_atm ≈ 0.050 eV (normal ordering); Σm_ν < 0.12 eV (cosmology).
- Reduced Planck mass M̄_Pl = 2.435 × 10¹⁸ GeV.
- Engine validation targets (Buttazzo et al. eqs. (61e), (64)):
  - λ(M_Pl ≈ 1.2 × 10¹⁹ GeV) = −0.0143 − 0.0066(M_t/GeV − 173.34) + 0.0018(α_s − 0.1184)/0.0007 + 0.0029(M_h/GeV − 125.15);
  - absolute stability M_h > 129.6 GeV + 2.0(M_t/GeV − 173.34) − 0.5 GeV (α_s − 0.1184)/0.0007 ± 0.3 GeV.

## A. The constrained spectral Pati–Salam model (CSPS)

### A.1 Model (primary: the composite image of the reconstruction)

- **Gauge.** SU(4) × SU(2)_L × SU(2)_R.
- **Fermions.** Three families of 16, including ν_R.
- **Scalars in the PS phase.**
  - A complex bidoublet Φ ∈ (1,2,2), 8 real fields: the linear span of the Dirac fluctuations, Reading A
    Prop. 3.2. It contains the up-type doublet h_u, which couples to t and ν, and the down-type doublet h_d, which
    couples to b and τ.
  - Δ ∈ (4,1,2), complex, 16 real fields: the composite X ∈ M_{4×2}(ℂ) of Reading A Prop. 3.4.

  The quaternionic image (one doublet) is not used: it forces m_u = m_d at the PS scale.
- **Declared vacuum.** ⟨Δ⟩ on the ν_R line, with Δ_{ν} = (w + s)/√2 and s the canonically normalised real radial
  singlet. All heavy vector masses follow from the canonical kinetic term |D_μΔ|². The engine derives and records
  them (W_R^±, the neutral Z′, the leptoquarks). The PS breaking scale is defined as m_R ≡ M_{W_R}(tree).
- **Doublet splitting.** Declared (Reading A §7.6):
  - h_u is the light Higgs h;
  - h_d is removed at m_R;
  - both doublets run above m_R through their gauge couplings;
  - h_d's quartics and portals are not tracked (a stated approximation), and b and τ Yukawas are neglected (top and
    ν dominance).
- **Reduced coupling set.**
  - gauge g₄, g_L, g_R (PS phase), g₁ = √(5/3)g_Y, g₂, g₃ (SM phase);
  - third-family Dirac Yukawas y_t, y_ν;
  - the Majorana coupling f (term −f s N N/2, M_N = f w);
  - the quartics V₄ = ¼(λ_h h⁴ + 2λ_hs h² s² + λ_s s⁴), which are Reading A's normalisation.
- **Beta functions.**
  - PS phase: two-loop gauge for this field content, including the two-loop Yukawa contribution of y_t and y_ν.
    One-loop for y_t, y_ν, f, λ_h, λ_hs and λ_s, from the general formulas of Luo, Wang and Xiao (hep-ph/0211440),
    with the full PS gauge content of each multiplet (h ⊂ (1,2,2), s ⊂ (4,1,2)).
  - SM phase: two-loop for g_i, y_t and λ; three-loop gauge, y_t and λ in variant V4 (Buttazzo et al., app. B).
- **Boundary conditions at Λ** (spectral action; Reading A §7.4, the CC2012-type relations):
  - g₄ = g_L = g_R = g;
  - y_t = 2g/√(3+n) and y_ν = √n · y_t;
  - f = 2g;
  - λ_h = 4g²(3+n²)/(3+n)², λ_hs = 8g² n/(3+n), λ_s = 8g².

  n = y_ν²/y_t² ∈ [0, 3] is the 126-type admixture, and it is the only continuous parameter that the gauge data do
  not fix.
- **Matching at m_R.** Tree-level:
  - α₁⁻¹ = (3/5)α_R⁻¹ + (2/5)α₄⁻¹, α₂ = α_L, α₃ = α₄;
  - y_t continuous;
  - the singlet removed with λ(μ) = λ_h − λ_hs²/λ_s (tree Schur complement);
  - N removed with the Weinberg operator.
  In the primary run all heavy states are removed at μ = m_R; variant V3 removes s and N at their own masses.
- **Neutrino mass.**
  - m_ν3^min = y_ν(M_N)² v²/(2M_N) × η_W, where η_W is the one-loop Weinberg-operator running factor from M_N to
    M_Z (computed).
  - This is the aligned third-family estimate: the heaviest right-handed neutrino paired with the largest Dirac
    Yukawa. Other textures only add contributions, so this is a lower bound on the heaviest light-neutrino mass in
    this model.

### A.2 Procedure

1. **Gauge fit.** From the g_i(M_t) above, find (m_R, Λ, g) such that SM running to m_R, tree matching and PS running
   to Λ give g₄ = g_L = g_R = g at Λ. The two-loop gauge running depends weakly on y_t; iterate with step 2 to
   convergence.
2. **Yukawa and quartic running.** For each n, run from Λ down: PS to m_R, match, SM to M_t. This gives y_t(M_t; n)
   and λ(M_t; n), hence M_t^pole(n) and M_h(n) by inverting the formulas of §0.
3. **Fit n.** Solve M_h(n*) = 125.20 GeV with n* ∈ [0, 3].
4. **Predictions.** Report M_t^pred = M_t^pole(n*) and m_ν3^min(n*).
5. **Stability.** Record:
   - perturbativity (|λ_i| < 4π, y < √(4π)) on [M_t, Λ];
   - boundedness on the PS trajectory (λ_h > 0, λ_s > 0, λ_hs > −√(λ_h λ_s));
   - the SM instability scale, if λ turns negative below M̄_Pl.

### A.3 Variation set (defines the theory uncertainty Δ_th)

Each variant re-fits n* to M_h = 125.20 GeV and recomputes both predictions. Δ_th(X) = max over V1–V7 of
|X_variant − X_central|.
- **V1.** PS gauge running at one loop instead of two.
- **V2.** Matching scale μ_m = m_R/3 and 3m_R (two variants).
- **V3.** s and N removed at their computed masses M_s = √(2λ_s) w and M_N = f w, instead of at m_R.
- **V4.** SM running at three loops (gauge, y_t, λ) instead of two.
- **V5.** α_s at 0.1171 and 0.1189 (two variants; this is experimental, but it is included in Δ_th for simplicity).
- **V6.** The ± theory terms of Buttazzo eqs. (55) and (57) at their signed extremes (two variants).
- **V7.** Finite one-loop gauge thresholds at m_R from the computed heavy vector and scalar spectrum
  (Bertolini, Di Luzio and Malinsky, arXiv:1302.3401, eqs. (21)–(24)). Include only if implemented; otherwise record
  "not implemented".

### A.4 Decision rules

- **A-T (top–Higgs relation).**
  - PASS if n* exists in [0, 3] and |M_t^pred − 172.57 GeV| ≤ 2 × 0.29 GeV + Δ_th(M_t).
  - FAIL if n* does not exist in [0, 3], or if the deviation exceeds that bound.
  - INCONCLUSIVE if Δ_th(M_t) > 5 GeV, because the test is then not predictive.
- **A-N (seesaw scale).**
  - PASS if m_ν3^min ≤ 0.20 eV in the central run.
  - FAIL if m_ν3^min > 0.20 eV in the central run and in every variant.
  - INCONCLUSIVE otherwise.
  - The window is four times the atmospheric scale, which is generous. The bound is one-sided because m_ν3^min is a
    lower bound.
- **A verdict.** ALIVE if A-T and A-N both PASS; DEAD if either FAILs; INCONCLUSIVE otherwise.

A PASS makes the minimal constrained model modestly predictive: one parameter (n) and two observables (M_h, M_t),
plus a seesaw prediction. A FAIL kills this minimal model, not every extension; the extensions must then be counted
as new inputs.

### A.5 Secondary model (reported, not decisive)

The general content: a complex bidoublet plus H = (10,1,3) ⊕ (6,1,1), with the same relations. Report m_R, Λ and
m_ν3^min only.

### A.6 Stated priors (before running)

- A-T PASS: about 40%. One-loop estimates gave 176 GeV; the CC2012-type control gave 173.5 GeV.
- A-N PASS: about 40%. Step 2's 0.6 eV assumed M_N ≈ m_R. With M_N = f w and m_R = g_R w/2 at tree level,
  M_N ≈ 4m_R, which could bring m_ν3 near 0.1 eV.

## B. The lock theorem beyond flat space and constant fields

The flat-space lock theorem (restatement Thm 6.5) is proved for flat space, constant finite fields, one
Dirac-type sector, φ = 0, and the gauge form factor at quadratic order. B asks whether curvature, compactness or
non-constant backgrounds reopen a rank-one preference with a healthy gauge sector.

### B.1 Completely monotone cutoffs, product backgrounds (theorem to be proved)

Claim to be proved or refuted. Let:
- f be completely monotone (f(u) = ∫e^{−τu}dν(τ) with ν ≥ 0);
- (M, g) be any Riemannian four-manifold, compact or of bounded geometry;
- A be any background gauge field in directions commuting with the constant D_F (unbroken directions), so that
  D² = D_A² ⊗ 1 + 1 ⊗ D_F².

Then the H-dependent part of Tr f(D²/Λ²) (per unit volume, or total for compact M) is a Schur-convex function of
the Takagi spectrum of H. The rank-one spectrum is therefore the fixed-norm maximum at every curvature, topology and
unbroken Wilson line.

Numerical verification, required:
- round S⁴ of radius a, using the exact Dirac spectrum;
- S¹_L × ℝ³ with fermion twists θ ∈ {0, π/2, π};
- three CM cutoffs (the heat kernel e^{−u}, (1+u)^{−3}, and ½(e^{−u} + e^{−3u}));
- aΛ and LΛ in {1, 2, 3, 5, 10, 30, 100}.

### B.2 Sign-changing admissible cutoffs on curved and compact backgrounds

- **Backgrounds.** Round S⁴ (radius a) and S¹_L × ℝ³ (θ ∈ {0, π/2, π}).
- **Cutoffs.** Real, with f(0) > 0:
  - f_{A,ω}(u) = e^{−u}(1 + A cos ωu), for A ∈ {0.25, 0.5, 0.75, 1.0, 1.25} and ω ∈ {0.5, 1, 2, 3, 4, 6};
  - f_{B,κ}(u) = e^{−u} − B e^{−κu}, for B ∈ {0.2, 0.5, 0.8} and κ ∈ {0.3, 0.5, 2, 4}.
- **Healthy** means π_f(q) ≥ 0 for all q ∈ [0, 4M] (the flat form factor of restatement Lemma 6.4), with M the
  fixed norm.
- **Norms.** M ∈ {10⁻³, 10⁻², 0.1, 0.3}.
- **Test.**
  - For each healthy cutoff, background parameter and norm, compute ΔV = V(rank one) − min over test spreads
    V(m′).
  - The test spreads are:
    - equal spreads over k modes, k = 2, …, 8;
    - the cone spreads (x², y², xy, xy)·M/z² for y/x ∈ {0.1, 0.3, 0.5, 1}.
  - A flip is ΔV < 0.
- **Background parameters.** aΛ, LΛ ∈ {1, 2, 3, 5, 10, 30, 100}.
- **Decision.**
  - CLOSED (in the regime where the spectral action is an effective description) if no healthy cutoff flips for
    aΛ ≥ 10 and LΛ ≥ 10.
  - OPEN if some healthy cutoff flips there.
  - In either case, record the smallest aΛ (and LΛ) at which any healthy flip occurs.

### B.3 Broken-direction and non-perturbative backgrounds (recorded, not decisive)

- Background gauge fields in broken directions enter through [A, D_F]; at quadratic order this is the lock
  theorem's own form factor.
- Instanton-induced terms are suppressed by e^{−8π²/g²}. Record this factor at the fitted g of A.

### B.4 Prior

CLOSED: about 90%.

## C. Planck-scale boundary conditions (asymptotic-safety type)

### C.0 Engine control (required before C.1 and C.2)

- SM alone, with λ(k_tr) = 0 at k_tr = M_Pl ≈ 1.22 × 10¹⁹ GeV.
- It must reproduce Buttazzo eq. (61e) within 0.003 at the measured masses, and give a stability-type prediction for
  M_h consistent with eq. (64) within 1 GeV.
- If the control fails, C.1 and C.2 are not run until the engine is fixed.

### C.1 Hybrid: spectral gauge and Yukawa relations at Λ, Planck-scale quartics

- **From A.** The gauge fit, the Yukawa boundary relations at Λ (y_t = 2g/√(3+n), y_ν = √n y_t, f = 2g), and the
  field content.
- **What replaces the spectral quartic relations.** λ_h = λ_hs = λ_s = 0 at k_tr = M̄_Pl.
- **Above Λ.** Every coupling, gauge included, continues with the PS beta functions of A.1 up to k_tr.
- **Procedure.** For each n, determine the Yukawas at k_tr by running up from Λ. Then run everything down from k_tr,
  with the quartics starting at 0, through Λ to m_R, and match as in A.
- **Fit and predictions.** Fit n* to M_h = 125.20 GeV; predict M_t and m_ν3^min.
- **Variation set.** k_tr ∈ {M̄_Pl/10, 10M̄_Pl}, plus A's V1, V2, V5 and V6.
- **Decision.** C1-T and C1-N use A's rules. C1 verdict as for A.

### C.2 Joint: spectral quartics at Λ and Planck-scale quartics together

- **Test.** Starting from the spectral quartic values at Λ, as functions of n, run up with the PS beta functions to
  k_tr = M̄_Pl. Is there an n ∈ [0, 3] with max_i |λ_i(k_tr)| ≤ 0.02?
- **Verdict.**
  - CONSISTENT if such an n exists. Then report the resulting zero-parameter predictions of M_t and M_h.
  - INCONSISTENT otherwise.

### C.3 Priors

- C.0 reproduces the literature: about 95%.
- C1-T PASS: about 30%.
- C.2 INCONSISTENT: about 95%, since λ_s(Λ) = 8g² ≈ 2.2 cannot run to zero in three decades.

## D. What these tests can and cannot conclude

- A ALIVE would mean the minimal declared-vacuum PS model is modestly predictive and consistent with M_t, M_h and
  the neutrino scale. It would not derive the vacuum, the family number or flavour.
- A DEAD kills the minimal constrained model. Extensions (non-minimal Yukawa textures, extra scalars, altered
  boundary relations) would each be new inputs.
- B CLOSED removes the last in-class route to a dynamical vacuum inside the spectral action. B OPEN names the regime
  where a spectral vacuum preference with a healthy gauge sector exists.
- C tests Planck-scale conditions as an alternative source of the scalar sector. C.2 tests whether they can coexist
  with the spectral relations.

(Results follow below; nothing above this line was edited after the run.)


## Results for B (appended 24 September 2026, after the run)

Script `scripts/pt_B_lock_backgrounds.py`; log `results/pt_B_lock_backgrounds_run1_output.txt`; record
`results/pt_B_lock_backgrounds.json`. The script checks the frozen prefix (sha256 `6d106cca…413f`, verified at
run time).

### Verdict under the frozen rules: **B CLOSED**

No healthy cutoff flips at aΛ ≥ 10 on S⁴ or at LΛ ≥ 10 on S¹ × ℝ³.

- The largest background parameter at which any healthy flip occurs is aΛ = 3 on S⁴ and LΛ = 5 on the twisted
  circle.
- The 303 recorded flips (out of 168 healthy cutoff–norm pairs) all sit in aΛ ∈ {1, 2, 3} or LΛ ∈ {1, 2, 3, 5}.
- In those regimes the geometry is at the cutoff scale, and neither the spectral action nor the flat health
  criterion is an effective description.

### Controls
- **K-B1.** The flat lock theorem holds in all 1980 healthy flat tests (0 flips).
- **K-B2.** The S⁴ density approaches the flat one: 0.9900, 0.9999 and 0.99999 at aΛ = 10, 100, 300 (heat kernel).
  The twisted-circle density approaches it to 1.000000 at LΛ = 10 (heat kernel).

### B.1: completely monotone cutoffs, theorem and check

**Theorem (proved; numerically confirmed).** Let f be completely monotone, f(u) = ∫e^{−τu}dν(τ) with ν ≥ 0. Let
M be any Riemannian four-manifold, compact or of bounded geometry, and D_M its Dirac operator twisted by a
background gauge field that acts trivially on the right-handed slots. The support of D_F = D_E(0,H) lies in those
slots; gravity alone and SU(2)_L backgrounds qualify. Then

  V(m) = 2 ∫dν(τ) K_M(τ/Λ²) Σ_k e^{−τ m_k} + const,  K_M(s) = Σ_j e^{−sλ_j} |ψ_j(x)|² ≥ 0 pointwise.

Each term is convex in m_k, so V is Schur-convex and the rank-one spectrum is the fixed-norm maximum at every
curvature and topology.

*Proof.* On the support of D_F the cross term γ^μγ₅[A_μ, D_F] vanishes, so D² = D_M² ⊗ 1 + 1 ⊗ D_F² there. The
heat operator factorises, the diagonal heat-kernel density is a sum of non-negative terms, e^{−τm} is convex in m,
and ν ≥ 0. ∎

Numerical check: 0 flips for the three completely monotone cutoffs, on S⁴ for all aΛ ∈ {1, …, 100} and on
S¹_L × ℝ³ for all LΛ and twists θ ∈ {0, π/2, π}.

Precision on the protocol's wording. "Unbroken directions" is read as directions that commute with every D_F
compared at fixed norm, that is, acting trivially on the right-handed slots. Backgrounds in SU(4), SU(2)_R or
B−L directions act on those slots and do not commute with all of the D_F being compared. At quadratic order they
are the flat lock theorem's own form factor (B.3).

### B.2: other admissible cutoffs

- **What the result shows.** Flat Schur convexity needs only f ≥ 0 (restatement Prop. 6.3). On a discrete curved
  spectrum convexity needs f″ ≥ 0 at the sampled points. Positive but oscillating cutoffs (e^{−u}(1 + A cos ωu),
  A < 1) and the sign-changing ones therefore can prefer rank one on a small sphere or circle, and they do.
- **How the effect scales.** It disappears once the spectrum is dense on the scale of the cutoff: aΛ ≳ 5, and at
  the frozen threshold aΛ ≥ 10. The first-order analytic picture agrees. At O(R/Λ²) the curved density is the flat
  one with its argument shifted, F_M(m) ≈ F(m + R/12Λ²). The flat lock identity then applies to the shifted cutoff,
  so no rank-one preference can arise at that order without a negative form factor.
- **Physical reading.** Curvature radii exceed the cutoff length by more than two orders of magnitude even during
  inflation (H ≲ 10¹³ GeV against Λ ~ 10¹⁵ GeV), and there is no compact dimension. The hole is therefore closed in
  every regime where the spectral action is an effective theory.

### B.3: recorded
- Instanton suppression e^{−8π²/g²} = 7 × 10⁻¹³⁸, 1.0 × 10⁻¹²³ and 4.4 × 10⁻¹¹⁴ for g = 0.50, 0.528 and 0.55.
  Non-perturbative gauge effects cannot reverse the shape.
- Broken-direction gauge backgrounds are the lock theorem's own quadratic form factor.

### Consequence

The lock theorem now holds:
- exactly, for every completely monotone cutoff (the heat kernel included), on every Riemannian background with
  gravity and SU(2)_L fields;
- numerically, for every scanned healthy admissible cutoff, on backgrounds larger than ten cutoff lengths.

The last in-class place for a dynamically selected Standard Model vacuum inside the spectral action is closed.


## Results for A and C (appended 24 September 2026, after the runs)

- **Engine:** built by a compute subagent. Scripts `scripts/pt_engine.py`, `pt_A_controls.py`, `pt_C_control.py`,
  `pt_A_run.py`, `pt_C_run.py`; logs `results/pt_*_run1_output.txt` and `run2` (identical numbers).
- **Report:** `results/pt_AC_report.txt`.
- **Protocol integrity:** every script recomputes and checks the frozen prefix hash (`6d106cca…413f`). The subagent
  did not write to this file. The orchestrator appended this section and refereed it (end of section).

### Verdicts under the frozen rules

| test | verdict | central result | bound |
|---|---|---|---|
| controls K1–K4, C.0 | all **PASS** | see below | — |
| **A-T** (top–Higgs relation) | **FAIL** | n* = 1.9785 (unique); M_t^pred = 181.74 GeV | \|ΔM_t\| ≤ 2×0.29 + Δ_th = 1.14 GeV; observed deviation 9.17 GeV |
| A-N (seesaw scale) | PASS | m_ν3^min = 0.0707 eV (M_N = 1.48×10¹⁴ GeV = 3.885 m_R, η_W = 0.728) | ≤ 0.20 eV |
| **A** | **DEAD** | — | — |
| **C1-T** | **FAIL** | n* = 2.5796; M_t^pred = 176.85 GeV | 1.34 GeV; observed 4.28 GeV |
| C1-N | PASS | m_ν3^min = 0.0848 eV | ≤ 0.20 eV |
| **C1** | **DEAD** | — | — |
| **C.2** | **INCONSISTENT** | λ_s(Λ) = 8g² ≈ 2.26 reaches 4π near 3–4×10¹⁶ GeV for every n | no n gives max\|λ_i(M̄_Pl)\| ≤ 0.02 |

Theory uncertainties are as defined in the protocol:
- A: Δ_th(M_t) = 0.557 GeV, the largest variant being V5 (α_s). All other variants stay within 0.22 GeV.
- C.1: Δ_th(M_t) = 0.757 GeV, the largest variant being k_tr = M̄_Pl/10.

### Central numbers of A

- **Gauge fit (two loops):** m_R = 3.821×10¹³ GeV, Λ = 1.222×10¹⁵ GeV, g = 0.5313. One loop gives 4.31×10¹³ GeV,
  2.40×10¹⁵ GeV and 0.528. The drop in Λ comes mainly from the SM two-loop gauge terms.
- **Heavy spectrum:** from |D_μΔ|² with Δ_ν = (w+s)/√2, M_{W_R} = g_R w/2 exactly (as the protocol assumed), the
  leptoquarks sit at g₄w/2, and M_{Z′} = w√(g_R²/4 + 3g₄²/8).
- **At Λ:** y_t = 0.4763, λ_h = 0.315, λ_hs = 0.898, λ_s = 2.258.
- **At m_R:** the light quartic λ_h − λ_hs²/λ_s = −0.0715.
- **At M_t:** the SM quartic reproduces M_h = 125.20 GeV, but y_t(M_t) = 0.9839 against the 0.9329 that
  M_t = 172.57 GeV requires.
- **The tension in one line:** M_h needs n ≈ 1.98, while M_t alone would need n ≈ 3.03 (M_t(3) = 173.36 GeV), where
  λ(M_t) = −0.31.
- **Scan:**

  | n | M_h (GeV) | M_t (GeV) |
  |---|---|---|
  | 0 | 212.7 | 201.7 |
  | 1 | 180.0 | 190.8 |
  | 2 | 123.4 | 181.6 |
  | 2.5 | 64.1 | 177.4 |
  | 3 | — (λ(M_t) = −0.31) | 173.4 |

- **Stability (recorded, not a criterion):** couplings stay perturbative and PS-bounded up to Λ. The SM quartic
  crosses zero at 6.2×10⁵ GeV, so the electroweak vacuum is at best metastable in this model.
- **Secondary model (A.5; complex bidoublet plus (10,1,3) ⊕ (6,1,1)):** m_R = 5.2×10¹⁰ GeV, Λ = 2.1×10¹⁶ GeV,
  m_ν3^min = 79 eV (excluded), M_t = 190 GeV.

### Controls

- **K1:** the 16 Sep one-loop unification is reproduced within 0.7 %.
- **K2 = C.0(i):** the two-loop SM engine reproduces Buttazzo eq. (61) at M_Pl: λ within −0.0009, the g_i within
  0.04 %, y_t within 0.17 %. The three-loop engine gives λ within −0.0002.
- **C.0(ii):** M_h[λ(M_Pl) = 0] = 128.77 GeV against eq. (64)'s 128.35 GeV (+0.43 GeV; the bound is 1 GeV).
- **K3:** the PS scalar and Yukawa beta functions, derived by hand and computed from the general formulas on explicit
  representation matrices, agree to 3×10⁻¹⁴. They reduce to the SM λ beta function. The two-loop gauge coefficients
  are recomputed from traces and reproduce the SM table.
- **K4:** the 16 Sep scan is reproduced to its last digit (x* = 2.074, m_t = 175.9 GeV). The move from that number to
  the new prediction is decomposed:
  - the NNLO pole relation instead of the leading-QCD proxy: +1.9 GeV;
  - the two-loop input couplings: −0.5 GeV;
  - quartics running in the PS phase, which lowers n*: about +1.1 GeV;
  - two loops: the remainder.
  The subagent notes that K4's 0.3 GeV tolerance was set after an exploratory run. K4 is an engine control, not a
  decision rule.

### Deviations and interpretation choices (from the report)
- **V7** needs masses the reduced potential does not fix (the colour-triplet scalars in Δ, and h_d). They were set at
  m_R: a recorded DEVIATION, with effect +0.002 GeV.
- **Scalar loops** run over the tracked fields only; the full PS gauge content enters through the gauge terms, as the
  protocol states. The alternative, with all 16 components of Δ in the loops, moves M_t by −0.37 GeV and changes no
  verdict.
- **V2 changes only m_ν.** With tree matching the gauge fit fixes the matching scale itself, so M_t and M_h are
  unchanged; only the physical m_R, and with it M_N, rescales (m_ν3 × 1/3 and × 3). V2b gives 0.22 eV.

### Referee notes (orchestrator)

1. **Independent check of A-T.** The 16 Sep one-loop running results were converted to pole masses with Buttazzo
   eq. (57) instead of the leading-QCD proxy. They give M_t ≈ 178.6 GeV at the Higgs-fitting x = 2.07, and
   ≈ 174.7 GeV at x = 2.5, where M_h ≈ 68 GeV. The one-loop engine re-fit gives 178.4 GeV (K4). The minimal model was
   therefore already failing at one loop; the earlier "176 GeV, within one-loop accuracy" came from the pole proxy.
   The seesaw number was checked by hand: y_ν(M_N)² v²/(2M_N) η_W gives 0.060–0.074 eV for y_t(M_N) = 0.45–0.50.
2. **Diagnosis.** A and C.1 fail on the same relation: the spectral Yukawa–gauge sum rule
   Y₂ = 3y_t² + y_ν² = 4g² at Λ, with g ≈ 0.53 fixed by unification. It makes y_t(Λ) = 2g/√(3+n) too large at every
   n that gives a Higgs mass near 125 GeV, whichever way the quartics are set, spectral at Λ (A) or zero at the Planck
   scale (C.1). The failure is thus of the spectral boundary relations in their minimal form, not only of the vacuum.
3. **Post-hoc observation (no verdict changes).** The frozen A-N window (≤ 0.20 eV) was generous.
   - m_ν3^min ≥ 0.0707 eV is a lower bound on the heaviest light neutrino in this model.
   - With the oscillation splittings, that bound forces m₁ ≥ 0.050 eV and Σm_ν ≥ 0.17 eV.
   - Planck 2018 with BAO excludes this (Σm_ν < 0.12 eV); DESI 2024 is stronger still.
   - The seesaw scale lands in the right decade, M_N ≈ 4m_R ≈ 1.5×10¹⁴ GeV, but on this estimate its central value is
     in tension with cosmology.
4. **Priors against outcomes.**

   | test | stated prior | outcome |
   |---|---|---|
   | A-T | PASS 40 % | FAIL |
   | A-N | PASS 40 % | PASS |
   | B | CLOSED 90 % | CLOSED |
   | C.0 | 95 % | PASS |
   | C1-T | PASS 30 % | FAIL |
   | C.2 | INCONSISTENT 95 % | INCONSISTENT |

### Combined conclusion of A, B and C

- **B:** no dynamical Standard Model vacuum hides in the spectral action on any physical background. The lock is
  exact for completely monotone cutoffs, and every healthy flip requires geometry at the cutoff scale.
- **A:** the minimal constrained spectral Pati–Salam model, the most predictive honest completion of the declared
  vacuum, is excluded by the top mass once the Higgs mass is fitted. The miss is 9.2 GeV against a 1.1 GeV
  allowance.
- **C:** Planck-scale vanishing quartics do not rescue it (C.1 misses by 4.3 GeV) and cannot coexist with the spectral
  quartics (C.2).
- **What any viable completion must do:** break the minimal Yukawa–gauge sum rule, for example with further Yukawa
  structures or extra states contributing to Y₂ at Λ. Each such addition is a new input and removes the predictive
  surplus that motivated the test.

## Erratum (30 October 2026, spectral-action audit; not part of the frozen protocol or of the run)

Source: `notes/spectral_action_audit_2026-10-30/NOTE.md` §3 (findings P-1 and Ua-1), each confirmed by a verifier.
No verdict, label or grade changes. Appended below everything else; the bytes above are unchanged.

- **The top-mass read-out (P-1).** The A-T and C1-T values of the verdict table (l.354, l.357) and of the combined
  conclusion come from `scripts/pt_engine.py` l.613–619, which reads the couplings at the fixed scale
  μ = 172.57 GeV and then inverts the NNLO pole-mass fit of Buttazzo et al. That fit is defined at μ = M_t: the
  inversion the engine calls, `invert_pole` (l.87), takes "(lambda, y_t) at mu = M_t"; `results/pt_AC_report.txt`
  l.102–103 flags the read-out. Read at μ = M_t, with n* refitted to M_h = 125.20 GeV, the values are the runs'
  own non-verdict self-consistent lines (`results/pt_A_run_run2_output.txt` l.86–87;
  `results/pt_C_run_run2_output.txt` l.72):
  - A-T: n* = 1.97100 and M_t = 181.33 GeV, not 1.9785 and 181.74; the miss is 8.76 GeV against 1.14 GeV. FAIL,
    and A DEAD, stand.
  - C1-T: M_t = 176.70 GeV, not 176.85; the miss is 4.13 GeV against 1.34 GeV. FAIL, and C1 DEAD, stand.
  - A-N on the same reading: m_ν3^min = 0.0704 eV. PASS stands.
  - The combined conclusion's misses become 8.8 GeV (A) and 4.1 GeV (C.1).
  - The restatement and its submission copy printed 181.7 and 176.9 GeV (176.9 also a double rounding of
    176.848); both were corrected on 30 Oct. Reading A prints no Test A or C digit.
- **The heavy-neutrino scale in A's neutrino output (Ua-1).** A's V3 variant and its neutrino-mass output used
  M_N = 4 M_WR, which pairs the doublet W_R convention with the triplet Majorana normalisation. The spectral
  single-carrier value is M_N = √8 M_WR (the 28 Sep declared-input file's erratum of the same day).
  - Rerun that way, M_t is unchanged (181.740 GeV), and V3's shift goes from −0.220 to −0.187 GeV.
  - M_N = 1.05 × 10¹⁴ GeV (2.75 m_R), and m_ν3^min = 0.101 eV. A-N's PASS (≤ 0.20 eV) stands.
- **Hash check.** The frozen prefix's sha256 is unchanged by this append:
  6d106cca5e7200e1b4d12f935cba4a6e525da9da4d2ee31b926265f08836413f.

## Rider, 20 Nov 2026 (Test SRB; appended, frozen prefix untouched)

Source: `notes/sum_rule_breaking_2026-11-20/DISPOSITIONS_SRB.txt` (refereed MINOR; that file takes precedence).
- Test A's number (181.3 GeV with the pole relation at μ = M_t; 181.7 GeV at μ = 172.57 GeV) is correct for its frozen
  model and is not corrected.
- Rider: the model leaves out the partner states that n ≠ 1 requires (the other components of the (15,2,2)). Partial
  completions move M_t by −3.1 to −0.2 GeV and h_d's Yukawas by +0.11 GeV; by the SRB referee's leading-log estimate the
  complete set at its SU(4)-fixed spectral couplings drives λ_s and λ_h negative at m_R, so no Higgs-mass fit survives.
  The exclusion stands.
- Test SRB also found that the states already in the record do not break the sum rule 3y_t² + y_ν² = 4g² under the
  faithful spectral reading: every canonically normalised light Higgs direction obeys it (doublet mixing does not
  escape it), no declared multiplet brings M_t within 3 GeV, and finite thresholds are insufficient. A fit needs an
  extra input (a non-spectral normalisation of h_d, or, outside that protocol, a fitted three-family Dirac–Majorana
  misalignment, estimated only).
