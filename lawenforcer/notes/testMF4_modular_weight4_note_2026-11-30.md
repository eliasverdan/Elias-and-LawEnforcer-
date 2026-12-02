> **WITHDRAWN BEFORE FREEZING (30 Nov 2026).** Never frozen, never run on the real data. Two pre-freeze referee
> reports (`notes/test_mf4_2026-11-30/referee_prefreeze.txt`, `referee_prefreeze2.txt`) both REVISE; withdrawn at the
> author's rule (option B). The structural findings that replaced it are in
> `notes/modular_flavour_scoping_2026-11-29/NOTE.md` §6. Text below is the last draft, kept as a record.

# Test MF4: modular A4 at weight 4 under the construction's parity, in the benchmark's own Yukawa form -- frozen protocol (30 November 2026)

*Written at the author's request of 29–30 Nov ("option 3": write the flavour note and run the weight-4 test). It
replaces the draft Test MF-PR (`RESULTS_2026-11-29_testMFPR_modular_parity.md`, never frozen or run), whose
primary model the pre-freeze referee showed to be excluded by algebra (`notes/test_mfpr_2026-11-29/
referee_prefreeze.txt`, M1; Scoping MF0 §5). Refereed before the freeze twice: `notes/test_mf4_2026-11-30/referee_prefreeze.txt` (REVISE: θ̄_tree, a false
δ symmetry, plant construction) — its items are applied in §0.4 — and a focused read of the revision
(`referee_prefreeze2.txt`). Frozen before any fit to the real data;
results appended below the marker, verdict first. Code: `scripts/mf_common.py`, `mf_frozen.py`, `mf_controls.py`,
`mf_run.py`; Test Y's `ty_common.py` (unchanged) supplies the data vector and the observable extraction.*

## 0. Purpose and rules

### 0.1 The question

At the minimal weight (weight-2 forms), modular A4 with triplet F, F^c and trivial-singlet Higgs cannot produce any
hierarchy: every Dirac matrix lies in the real span {M_S(Y), i M_A(Y)} and s₂/s₁ ≥ ½ for every τ and coupling ratio
(MF0 §5; referee 2.4 M-point grid, main session 2 × 10⁵ random points + polish; the infimum is the cusp). At the next
weight the span is four-dimensional and hierarchies become reachable. **Does modular A4 at weight 4, imposed in the form
P allows and in the benchmark's own Yukawa form (Φ and Σ only), fit the 18 flavour observables, and if so does it
predict δ_PMNS, the lightest neutrino mass and m_ββ with power?**

### 0.2 Premises

- **P (construction):** generalised parity Φ → Φ†, Σ → Σ†, Δ_R ↔ Δ_L, F ↔ F^c (conjugated), acting on the modulus as
  τ → −τ\* (MF-PR draft §1.3; checked by K-MF2).
- **The benchmark's content, Yukawa form and light doublet:** Φ(1,2,2), Σ(15,2,2), Δ_R (Δ_L by P); only Φ and Σ couple
  (no Φ̃, Σ̃: the benchmark's third-family form, Test SR0 §1); one light doublet, family-universal, real, H_b's
  composition (h₀, h₁, h₂, h₃) = (0.87130, 0.000535, 0.013644, −0.490564).
- **Declared (the principle under test): modular flavour symmetry Γ₃ ≅ A4** with F, F^c triplets of weight 2 and
  Φ, Σ, Δ_R trivial singlets of weight 0. Non-SUSY; Yukawas holomorphic modular forms (a restriction: non-holomorphic
  forms exist without SUSY; referee S6).
- **Declared: real Majorana couplings.** P ties the Δ_L couplings to the conjugates of the Δ_R ones but does not make
  the Δ_R couplings real (referee S2). Their reality is taken from the benchmark's declared reality of its couplings;
  s_II = ±1 is inherited from Test Y. Both are disclosed declarations.
- **Declared: θ̄_tree = 0 imposed as a constraint** (referee MF4 M1). P sets θ_QCD = 0, but with Re τ ≠ 0 the mass
  matrices are not Hermitian and θ̄_tree = −arg det(M_u M_d) is generically O(1) (median |θ̄| ≈ 1.2 rad over random
  primary points); it vanishes on the CP-conserving loci (Re τ = 0, Re τ = ±½, |τ| = 1), where the CKM phase cannot
  be produced. The construction's strong-CP result rests on θ̄_tree = 0, so the fit imposes it: a tuning, counted as
  one more condition. A pass is therefore conditional on an unexplained cancellation. (Modular mechanisms that make
  θ̄ vanish by weight conditions — e.g. Feruglio–Strumia–Titov 2023 — are not examined here; under P, F and F^c
  carry equal weights.) A reported variant drops the constraint.
- **Scope (referee M2).** P forces F and F^c into the same representation and weight, but other P-compatible
  assignments exist (Higgs in 1′/1″ with real coefficients; F = F^c = 1 ⊕ 1′ ⊕ 1″ with per-family weights). This test
  covers *triplet F, F^c of weight 2, trivial-singlet Higgs of weight 0*.

### 0.3 Rules

- Frozen record: sha256 of this file up to and including the marker; set as `mf_frozen.EXPECTED_SHA`; real runs refuse
  otherwise. The startup records the sha256 of the five scripts and of the light-state input
  (`notes/strip_predictions_sp_2026-11-28/working/out/rec_Hb.json`), and real runs refuse failing runtime pins
  (Python 3.12.14, numpy 2.5.3, scipy 1.18.1 from `scripts/_deps`, single-threaded BLAS).
- Blindness: no fit of the model to the real data before the freeze. Dry runs use synthetic data only.
- Outputs: `results/mf_controls_runN*`, `results/mf_run_runN*`; dry runs in `notes/test_mf4_2026-11-30/dry/`.
  `mf_run.py` refuses a controls record that is a dry run or was written under another prefix or other scripts.

### 0.4 Changes after the first pre-freeze referee (MF4)

M1 θ̄_tree = 0 imposed (§0.2, §1.5); variant THF without it. M2 the claimed δ → −δ symmetry of the δ profile is
withdrawn (the mirror map also flips δ_CKM, which is fitted). M3 plant construction in log space with ratio and
CP acceptance (§5). S1 what the test hinges on stated (§1.3). S3 verification starts include the verified profile's
own allowed points. S4 CP-conserving loci listed (§1.2). S5 H_LIGHT asserted against §0.2. Minor: docstrings; the
Δm² targets are the measured values × U(0.7, 1.4); singular values ordered s₁ ≥ s₂ ≥ s₃. S2 (a full dry run of the
controls before freezing) is replaced by a dry construction of two plants (§5); the full controls run is the real
run's first step, and a K-MF3 failure turns a FAIL into SEARCH-LIMITED, as stated.

## 1. Model

### 1.1 Forms and invariants

Weight-2 triplet Y = (Y₁, Y₂, Y₃) (Feruglio 1706.08749) in the T-diagonal basis, from η′/η = (iπ/12)E₂ (80 terms;
at Im τ ≥ 0.5, |q|^{1/3} ≤ 0.351 and the 80th term is below 10⁻³⁰; K-MF1 checks the accuracy). The forms are cached
per τ (the finite-difference Jacobian varies the couplings at fixed τ; exact, for speed only).
Weight-4 forms: Y_𝟏 = Y₁² + 2Y₂Y₃, Y_𝟏′ = Y₃² + 2Y₁Y₂, Y_𝟑 = (Y₁² − Y₂Y₃, Y₃² − Y₁Y₂, Y₂² − Y₁Y₃). The four Dirac
structures (3 ⊗ 3 with a weight-4 form → 1): Y_𝟏 M₁, Y_𝟏′ M₁″, M_S(Y_𝟑), M_A(Y_𝟑) (`mf_common.structures`).

### 1.2 Couplings under P

P with τ → −τ\* requires M(τ) = M(−τ\*)† for each Dirac coupling matrix. The q-coefficients are real, so the three
symmetric structures take real coefficients and the antisymmetric one an imaginary coefficient:
**Y_Φ = a₁ Y_𝟏 M₁ + a₂ Y_𝟏′ M₁″ + a_S M_S(Y_𝟑) + i b M_A(Y_𝟑)** with a₁, a₂, a_S, b real, and likewise Y_Σ. Majorana:
f = c₁ Y_𝟏 M₁ + c₂ Y_𝟏′ M₁″ + c_S M_S(Y_𝟑), c's real (§0.2). On Re τ = 0 the Dirac matrices are Hermitian; Re τ ≠ 0
breaks P and CP spontaneously. CP is conserved on Re τ = 0, Re τ = ±½ and |τ| = 1.

### 1.3 Mass matrices

    M_u = v (h₀ Y_Φ + k_q h₁ Y_Σ),   M_d = v (h₂ Y_Φ + k_q h₃ Y_Σ),   M_e = v (h₂ Y_Φ − 3k_q h₃ Y_Σ),
    M_D = v (h₀ Y_Φ − 3k_q h₁ Y_Σ),  M_R = w f,  M_L = s_II v_t f,  m_ν = M_L − M_D M_R⁻¹ M_Dᵀ,

k_q = 1/√12, v = 174.104 GeV, w and the v_t band as Test Y. The relation M_e = 0.0626 M_u − 3.000 M_d of Test SR0
holds identically; here the matrices are not Hermitian at Re τ ≠ 0, so SR0's eigenvalue no-go does not apply as such.
**What the test hinges on** (referee MF4 S1): on the slice b = 0 every Dirac matrix is complex symmetric and SR0's
tension survives with continuous phases in place of signs (a generic computation gives a lepton χ² ≥ 821 at central
quark values); only the antisymmetric couplings i b M_A(Y_𝟑) can open the electron–muon tension.

### 1.4 Parameters

**14 real parameters:** Y_Φ (4), Y_Σ (4), Majorana (3), v_t (1), Re τ ∈ [−½, ½], Im τ ∈ [0.5, 4] (2); plus the
discrete s_II. 18 observables and the condition θ̄_tree = 0: **3 spare.** (Re τ → −Re τ with b → −b conjugates every
phase, δ_CKM included, so it is not a symmetry of the fit; both signs of Re τ are searched.)
Perturbativity: largest singular value of Y_Φ, Y_Σ ≤ √(4π), of f ≤ f_max (couplings as written, not canonically
normalised; referee S6). Admissible: violation ≤ 1 %, Takagi residual < 10⁻⁸, and |θ̄_tree| ≤ 10⁻³ rad.

### 1.5 The strong-CP condition

θ̄_tree = −arg det(M_u M_d) (θ_QCD = 0 by P) enters the fit as an extra residual θ̄/10⁻⁴ rad (not part of χ²) and
admissibility requires |θ̄_tree| ≤ 10⁻³ rad. This is far above the neutron-EDM bound (|θ̄| ≲ 10⁻¹⁰): it tests whether
the fit can sit on the θ̄ = 0 surface at all, not whether the tuning is natural. θ̄ is recorded for every fit.

## 2. Data

Test Y's data vector at μ_m = m_R (two-loop SM running; Test Y's floors; NuFIT 6.0 with SK; noSK for one variant).

## 3. Fit

- Coordinates: couplings 10⁻⁷ sinh(x) (|c| ≤ 10); z_t logistic; Re τ, Im τ linear in their boxes. Local fit: scipy
  `least_squares` (trf, bounds, x_scale = jac, tolerances 10⁻¹⁰); residuals = 18 pulls (δ_CKM wrapped) + 1000 ×
  violation + θ̄/10⁻⁴ (+ profile target). A failing point is recorded with infinite χ², never raised.
- Global search per job: 600 random starts (couplings log-uniform in [10⁻⁶, 3], random signs; Majorana in
  [10⁻⁴, 1.5]; z_t ~ N(0, 2); Re τ uniform; Im τ log-uniform), max_nfev 300; basin hopping from the 20 best distinct
  points, 10 moves each (steps 0.05–1.0; τ steps × 0.1; a sign flip of one coupling with probability ¼), 3–6 rounds
  (stop when the best improves by less than max(0.05, 1 %) over two rounds), max_nfev 800; polish of the 10 best
  (max_nfev 4000). Job result: the lowest-χ² admissible fit.
- Profiles (Test Y §3.3): δ_PMNS 0°–350° step 10°; log₁₀ m_lightest and log₁₀ m_ββ from −4 to −0.5 step 0.25; target
  scale 0.5° / 0.005 dec, on target within 2° / 0.02 dec; starts: the 10 lowest-χ² points **pooled over the cell's seed
  sets** (referee M3) + neighbour + the value's best records + 6 fresh; two sweeps; max_nfev 800.
- Verification of candidate SHARP sets: every grid value adjacent to a candidate set is re-fitted from the 40
  lowest-χ² allowed profile points over all profiles of all allowed cells, **plus every allowed point of the profile
  being verified and every point verification has added**,
  and two perturbations of each (0.05, 0.3), max_nfev 1500; repeated until nothing is added (referee M4).

## 4. Decision rules

- Labels: GOOD χ² ≤ 4; ACCEPTABLE χ² ≤ 9; POOR otherwise.
- Cells (NO, s_II = −1), (IO, −1), (NO, +1), (IO, +1); seed sets A, B (C if both POOR and their χ² differ by > 4):
  NO/−1 5101, 5201, 5301; IO/−1 5102, 5202, 5302; NO/+1 5111, 5211, 5311; IO/+1 5112, 5212, 5312.
- **FAIL:** every cell POOR (SEARCH-UNSTABLE if a cell needing C is unresolved; SEARCH-LIMITED if K-MF3 failed).
- Otherwise: offsets NO 0 / IO 6.1; allowed cells within χ²_ref + 4; predicted sets = unions over allowed cells;
  **PASS-SHARP** if (a) δ set ≤ 12 of 36, or (b) m_lightest set strictly inside the grid and ≤ 0.5 decade, or (c) m_ββ
  set strictly inside the grid with at most half the values of the oscillation-only set; **PASS-BROAD** otherwise;
  **FAIL-EXTERNAL** if every allowed m_lightest exceeds 0.023/0.024 eV or every allowed δ lies outside NuFIT 6.0's 3σ
  range (an empty set falls back to the cell's best-fit δ). A set touching a grid edge cannot be SHARP (Test Y's rule).
- **Power controls (qualifier):** if some cell passes, in the best cell, primary budget, seed sets A and B; a control
  is POOR only if both are POOR. m_s × 0.5 (5701, 5711), m_s × 2 (5702, 5712), m_μ × 1.5 (5703, 5713), m_e × 2 (5704,
  5714), CKM sin θ₁₃ × 2 (5705, 5715); σ scaled with the value; charged-fermion data only. **[LOW-POWER] if all five
  are non-POOR.**
- **Variants (reported):** half the primary's starts, one seed set, in the best cell's s_II branch (−1 if none passes):
  W4T-NO/IO (Φ̃/Σ̃ couplings added: 22 parameters > 18 observables; a fit check, cannot predict; 5601, 5602); TI-NO/IO
  (type I only; 5603, 5604); N-noSK-NO (5607); THF-NO/IO (θ̄ constraint dropped; 5608, 5609).

## 5. Controls (`mf_controls.py`; K-MF1 and K-MF2 must pass)

- **K-MF1:** A4 invariance of M_S, M_A, M₁ under S and T (< 10⁻¹²); weight-2 forms against Feruglio's q-expansions
  to q⁴ (< 10⁻¹⁰); Y₂² + 2Y₁Y₃ = 0 (< 10⁻¹²); weight-2 transformation laws under S and T (< 10⁻¹²); weight-4 laws for
  1 (S, T trivial), 1′ (T → ω) and 3 (ρ(S), ρ(T)) at two points (< 10⁻¹⁰).
- **K-MF2 (seed 11):** 200 random points per form (W2, W4): Dirac M(τ) = M(−τ\*)† and Majorana f(τ) = f(−τ\*)\*
  (< 10⁻¹²); Hermitian mass matrices at Re τ = 0 (< 10⁻¹²).
- **K-MF3 (search reach, on the primary model):** 2 random plants (NO 9101, IO 9201) and **6 data-like fit-built
  plants** (NO 9111–9113, IO 9211–9213; referee M5): the model (with θ̄ = 0) is fitted (400 starts, 3 rounds), with
  **masses in log space (σ = ln 2), other entries at 30 %, δ_CKM at 0.5 rad**, to a generic
  hierarchical synthetic target drawn from broad ranges (m_c/m_t ∈ [10⁻³, 10⁻²], m_u/m_t ∈ [10⁻⁶, 10⁻⁴], m_s/m_b ∈
  [10⁻², 5·10⁻²], m_d/m_s ∈ [2·10⁻², 10⁻¹], m_μ/m_τ ∈ [2·10⁻², 10⁻¹], m_e/m_μ ∈ [10⁻³, 10⁻²], small CKM angles,
  large PMNS angles; Δm² = measured values × U(0.7, 1.4)); the best admissible point is accepted as the plant if its
  loose χ² to the target is < 200, **every intra-sector mass ratio (m₁/m₃, m₂/m₃ in u, d, e) is within a factor 3 of
  the target's and |sin δ_CKM| > 0.3** (referee MF4 M3); its exact observables, with the real data's relative errors,
  are the synthetic data. Plants come from the same search, so recovering them tests re-findability in basins that
  search can reach, not reach into unexplored regions. Recovered if the job result has χ² < 0.1. **PASS:** every constructed plant
  recovered, ≥ 6 constructed of which ≥ 4 fit-built. If it fails, a FAIL reads SEARCH-LIMITED. Pre-freeze dry
  construction under this rule: `notes/test_mf4_2026-11-30/precheck/plant_precheck_run1_output.txt` (result in the
  freeze record). (An earlier measurement under the linear 30 % rule, plants 9111/9211 at loose χ² 24.1/20.2, had no
  file in the record and is superseded.)

## 6. Priors (before running)

FAIL 0.70 (hierarchies are reachable only in a small corner — s₂/s₁ < 0.05 at about 0.1 % of random weight-4 points;
the b = 0 slice keeps SR0's tension; θ̄ = 0 removes one more degree of freedom); PASS-BROAD or [LOW-POWER] 0.20;
PASS-SHARP without [LOW-POWER] 0.10.

## 7. What it can and cannot conclude

- A FAIL closes modular A4 with triplet matter and trivial-singlet Higgs at weights 2 (by algebra) and 4 (by fit) in
  the benchmark's Yukawa form on the construction. Other P-compatible assignments (§0.2) are not covered.
- A PASS-SHARP without [LOW-POWER] gives predictions (δ, m_lightest, m_ββ) that generic Pati–Salam does not make (R5's
  second clause), conditional on the declared principle, the two declared realities and the tuned θ̄_tree = 0 (§0.2):
  a model that fits only on a tuned θ̄ surface is weaker evidence than one that explains θ̄.
- Literature (LIT_MODULAR_GUT.txt, LIT_MODULAR_GCP.txt): Ding, Jiang, King, Lu, Qu (arXiv:2404.06520) — PS × modular
  A4 with the same Yukawa Higgs content, SUSY, complex couplings, triplet–singlet matter (P broken), 19 parameters,
  best model χ² 5.7–7.0 (Models 1, 3, 4: 14–32); SO(10) × A4 (arXiv:2108.09655) — triplet–triplet assignments fit at
  higher weights with complex couplings (23–27 parameters); A4 + gCP (arXiv:2012.13390) — 7-parameter lepton and
  16-parameter quark+lepton fits. No modular GUT with gCP or P was found.

## 8. Implementation

As listed above. Dry switches: `--dry` (synthetic random plant of the primary model, seeds 777/778), `--fast` (dry
only: small budgets and grids; K-MF3 reduced to one random and one fit-built plant). A fast dry run of the whole
pipeline completed on 30 Nov (`notes/test_mf4_2026-11-30/dry/`, run 1, under the earlier budget and plant rule).

(Results follow below; nothing above this line was edited after the run.)
