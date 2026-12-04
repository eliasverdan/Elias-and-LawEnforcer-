# Test MF-PR: modular A4 flavour symmetry under the construction's parity, on the benchmark's light doublet -- frozen protocol (29 November 2026)

*Written at the author's request of 29 Nov ("yes", to building MF-PR, accepting the Φ̃/Σ̃ couplings as the one new
assumption), from Scoping MF0 (`notes/modular_flavour_scoping_2026-11-29/NOTE.md`). Main session. To be refereed
before the freeze; frozen before any fit to the real data; results appended below the marker, the verdict under the
frozen rules first. Code: `scripts/mf_common.py`, `mf_frozen.py`, `mf_controls.py`, `mf_run.py`; Test Y's
`ty_common.py` (unchanged) supplies the data vector and the observable extraction.*

## 0. Purpose and rules

### 0.1 The question

Does a modular A4 (level-3) flavour symmetry, imposed in the form the construction's parity P allows, fit the 18
flavour observables at the programme's scales with few enough parameters to predict δ_PMNS, the lightest neutrino
mass and m_ββ, and keep that power on wrong data?

### 0.2 Premises

- **P (construction):** generalised parity, Φ → Φ†, Σ → Σ†, Δ_R ↔ Δ_L, F ↔ F^c (conjugated).
- **The benchmark's content and light doublet:** Φ(1,2,2), Σ(15,2,2), Δ_R (and Δ_L by P); one light doublet,
  family-universal, real, with the composition stored at H_b (Test SR0 §2): (h₀, h₁, h₂, h₃) = (0.87130, 0.000535,
  0.013644, −0.490564) in (Φ_u, Σ_u, Φ_d, Σ_d).
- **Declared (the principle under test): modular flavour symmetry Γ₃ ≅ A4.** The Yukawa couplings are modular forms
  of a single modulus τ (fitted; its stabilisation is not addressed). Non-supersymmetric; the Yukawas are taken
  holomorphic in τ as in the bottom-up literature (a declaration, since holomorphy is not guaranteed without SUSY).
- **The one new assumption (author, 29 Nov):** the Φ̃ and Σ̃ couplings are present (Test SR0 showed that without them
  the benchmark's Yukawa form fails for Hermitian matrices).

### 0.3 Rules

- Frozen record: sha256 of the raw bytes of this file up to and including the marker text; set as
  `mf_frozen.EXPECTED_SHA`; the scripts refuse a real run otherwise.
- Blindness: no fit of the model to the real data before the freeze (dry runs use synthetic planted data only).
- Outputs: `results/mf_controls_runN*`, `results/mf_run_runN*`; dry runs in `notes/test_mfpr_2026-11-29/dry/`.
- Python 3.12.14, numpy 2.5.3, scipy 1.18.1 from `scripts/_deps` (Test Y's), single-threaded BLAS.

## 1. Model

### 1.1 Assignments (fixed by P and minimality; no free choice in the primary)

- F and F^c: both A4 triplets of modular weight 1 (P maps one to the other, so representation and weight agree).
- Φ, Σ, Δ_R: trivial singlets 1, weight 0. P maps Φ → Φ†, so Φ's representation must be real: 1 (not 1′, 1″).
- Hence the Yukawas are weight-2 forms: the unique weight-2 level-3 triplet Y = (Y₁, Y₂, Y₃) (Feruglio 1706.08749),
  T-diagonal basis, ρ(T) = diag(1, ω, ω²), ρ(S) = (2J − 3·1)/3 (real symmetric). Computed from
  η′/η = (iπ/12) E₂ with E₂ to 400 terms.

### 1.2 Invariants

From 3 ⊗ 3 ⊗ Y → 1 (singlet x₁y₁ + x₂y₃ + x₃y₂): the symmetric matrix M_S(Y) (from 3_S) and the antisymmetric
M_A(Y) (from 3_A); for the Majorana term only M_S. Written out in `mf_common.MS`, `MA`.

### 1.3 What P implies for the couplings (derived; checked by K-MF2)

P with τ → −τ\* requires M(τ) = M(−τ\*)† for each Dirac coupling matrix. With real q-expansion coefficients,
Y(−τ\*) = Y(τ)\*, so M_S(Y(−τ\*))† = M_S(Y(τ)) and M_A(Y(−τ\*))† = −M_A(Y(τ)). Hence **each Dirac matrix is
a M_S(Y) + i b M_A(Y) with a, b real**, and the Majorana matrix is c M_S(Y) with c real. (Scoping MF0 said "all
couplings real"; the antisymmetric coefficient is imaginary — the same pattern as P-Y-R's real Y₁₂₆ and imaginary
Y₁₂₀.) On the imaginary axis (Re τ = 0) every Dirac matrix is Hermitian and P is unbroken; Re τ ≠ 0 breaks P and CP
spontaneously, so the mass matrices at the fitted τ are in general not Hermitian.

### 1.4 Mass matrices

With Y_Φ, Y_Φ̃, Y_Σ, Y_Σ̃ as in §1.3 and k_q = 1/√12 (theta-bar scoping §3.1, real h):

    M_u = v (h₀ Y_Φ + h₂ Y_Φ̃ + k_q (h₁ Y_Σ + h₃ Y_Σ̃)),   M_d = v (h₂ Y_Φ + h₀ Y_Φ̃ + k_q (h₃ Y_Σ + h₁ Y_Σ̃)),
    M_e = v (h₂ Y_Φ + h₀ Y_Φ̃ − 3k_q (h₃ Y_Σ + h₁ Y_Σ̃)),  M_D = v (h₀ Y_Φ + h₂ Y_Φ̃ − 3k_q (h₁ Y_Σ + h₃ Y_Σ̃)),
    M_R = w f,  M_L = s_II v_t f,  f = c M_S(Y),  m_ν = M_L − M_D M_R⁻¹ M_Dᵀ,

v = 174.104 GeV, w = √2 m_R/g_R (Test Y), v_t in the BAU-S band (Test Y §1.3), s_II = ±1 (§4.2).

### 1.5 Parameters and perturbativity

- **12 real parameters:** (a, b) for each of Φ, Φ̃, Σ, Σ̃ (8), c (1), v_t (1; logistic in the band), Re τ ∈ [−½, ½],
  Im τ ∈ [0.5, 4] (2). 18 observables (Test Y §2.3): **6 spare.** Plus the discrete s_II.
- τ is not restricted to the fundamental domain (points outside are redundant, not wrong). Re τ → −Re τ maps a
  solution to its CP conjugate (δ → −δ), so both signs are kept.
- Perturbativity: largest singular value of each Dirac coupling matrix ≤ √(4π), of f ≤ f_max (Test Y). A fit is
  admissible if the violation is ≤ 1 % and the Takagi residual < 10⁻⁸.

## 2. Data

Test Y's data vector at μ_m = m_R (two-loop SM running; Test Y's floors; NuFIT 6.0 with SK).

## 3. Fit

- **Coordinates:** couplings c = 10⁻⁷ sinh(x) (|c| ≤ 10); z_t logistic; Re τ, Im τ linear in their boxes.
- **Local fit:** scipy `least_squares` (trf, bounds, x_scale = jac, tolerances 10⁻¹⁰); residuals = 18 pulls (δ_CKM
  wrapped) + 1000 × violation (+ the profile target).
- **Global search per job:** 1200 random starts (couplings log-uniform in [10⁻⁶, 3] with random signs; c in
  [10⁻⁴, 1.5]; z_t ~ N(0, 2); Re τ uniform; Im τ log-uniform), max_nfev 400; basin hopping from the 20 best distinct
  points, 10 moves each per round (Gaussian steps 0.05–1.0 in the coordinates, τ steps scaled by 0.1, a sign flip of
  one coupling with probability ¼), 3–10 rounds (stop when the best improves by less than max(0.05, 1 %) over two
  rounds), max_nfev 800; polish of the 10 best (max_nfev 4000). Job result: the admissible fit with the lowest χ².
- **Profiles:** as Test Y §3.3 (δ_PMNS 0°–350° step 10°; log₁₀ m_lightest and log₁₀ m_ββ from −4 to −0.5 step 0.25;
  targets scale 0.5° / 0.005 dec, on target within 2° / 0.02 dec; starts: 10 best fits of the cell + neighbour + own
  records + 6 fresh; two sweeps; max_nfev 800).
- **Verification of candidate SHARP sets** (simplified from Test Y): every grid value adjacent to a candidate set is
  re-fitted from all allowed profile points (up to 40) of all allowed cells and two perturbations of each (scales
  0.05, 0.3), max_nfev 1500; values that become allowed are added; repeated until nothing is added.

## 4. Decision rules

### 4.1 Labels

GOOD χ² ≤ 4; ACCEPTABLE χ² ≤ 9; POOR otherwise (Test Y §4.1).

### 4.2 Verdict (primary: W2 with Φ̃/Σ̃, programme scales)

- **Cells:** (NO, s_II = −1), (IO, −1), (NO, +1), (IO, +1); seed sets A, B (C if both POOR and their χ² differ by more
  than 4): NO/−1 5101, 5201, 5301; IO/−1 5102, 5202, 5302; NO/+1 5111, 5211, 5311; IO/+1 5112, 5212, 5312.
- **FAIL:** every cell POOR (SEARCH-UNSTABLE if a cell needing C is unresolved; SEARCH-LIMITED if K-MF3 failed).
- Otherwise Test Y-PR's rules (§4.2 there): offsets NO 0 / IO 6.1; allowed cells within χ²_ref + 4; predicted sets the
  unions over allowed cells; **PASS-SHARP** if (a) δ set ≤ 12 of 36, or (b) m_lightest set strictly inside the grid
  and spanning ≤ 0.5 decade, or (c) m_ββ set strictly inside the grid with at most half the grid values of the
  oscillation-only set; **PASS-BROAD** otherwise; **FAIL-EXTERNAL** if every allowed m_lightest exceeds the
  cosmological bound (0.023 / 0.024 eV) or every allowed δ lies outside NuFIT 6.0's 3σ range.

### 4.3 Power controls (qualifier)

Run if some cell passes, in the best cell (its ordering and s_II), primary budget, seed sets A and B; a control counts
POOR only if both are POOR. Charged-fermion data only: m_s × 0.5 (5701, 5711), m_s × 2 (5702, 5712), m_μ × 1.5 (5703,
5713), m_e × 2 (5704, 5714), CKM sin θ₁₃ × 2 (5705, 5715); σ scaled with the value. **[LOW-POWER] if all five are
non-POOR.**

### 4.4 Variants (reported; cannot change the verdict)

Half the primary's starts, one seed set, in the best cell's s_II branch (−1 if no cell passes):

| id | change | seed |
|---|---|---|
| NT-NO, NT-IO | no Φ̃/Σ̃ couplings (the benchmark's own Yukawa form; 8 parameters) | 5601, 5602 |
| TI-NO, TI-IO | type I only | 5603, 5604 |
| W4-NO, W4-IO | F, F^c weight 2: weight-4 forms (singlets 1, 1′ and triplet); each Dirac matrix a₁ Y_𝟏 M₁ + a₂ Y_𝟏′ M₁″ + a_S M_S(Y_𝟑) + i b M_A(Y_𝟑), Majorana c₁, c₂, c_S (22 parameters: 16 + 3 + v_t + τ) | 5605, 5606 |
| N-noSK-NO | NuFIT without SK | 5607 |

Reading stated in advance: if NT passes while the primary does too, the Φ̃/Σ̃ assumption was not needed; if W4 passes
where W2 fails, the minimal weight is what fails.

## 5. Controls (`mf_controls.py`; K-MF1 and K-MF2 must pass)

- **K-MF1:** A4 invariance of M_S, M_A, M₁ under S and T (< 10⁻¹²); weight-2 forms against Feruglio's q-expansions
  to q⁴ at Im τ > 1.1 (< 10⁻¹⁰); the constraint Y₂² + 2Y₁Y₃ = 0 (< 10⁻¹²); the weight-2 and weight-4 transformation
  laws under S and T (< 10⁻¹² and < 10⁻¹⁰).
- **K-MF2 (seed 11):** at 200 random points per form (W2, W4): M(τ) = M(−τ\*)† for the four Dirac matrices and
  f(τ) = f(−τ\*)\* for the Majorana matrix (< 10⁻¹²); at Re τ = 0 the four mass matrices are Hermitian (< 10⁻¹²).
- **K-MF3 (search reach):** 10 planted points (random parameters, finite and admissible, Δm²₂₁/|Δm²₃ℓ| < 0.1; NO
  seeds 9101–9105, IO 9201–9205), synthetic data = their observables with the real data's relative errors; recovered
  if the job result has χ² < 0.1. PASS: every constructed plant recovered, at least 8 constructed. If it fails, a FAIL
  reads SEARCH-LIMITED. (Random plants are not data-like; this measures reach, not data-like difficulty.)

## 6. Priors (before running)

FAIL 0.55 (triplet–triplet assignments make hierarchies hard; the literature's viable modular GUT fits use
triplet–singlet assignments, which P forbids); PASS-BROAD or [LOW-POWER] 0.30; PASS-SHARP without [LOW-POWER] 0.15.

## 7. What it can and cannot conclude

- It tests the declared principle (modular A4 at the minimal weight) together with P and the benchmark's light doublet;
  the construction fixes the representations and weights (§1.1) and the reality structure (§1.3).
- A PASS-SHARP without [LOW-POWER] is a set of predictions (δ, m_lightest, m_ββ) that generic Pati–Salam does not make
  (R5's second clause). A FAIL closes the minimal-weight modular A4 route on the construction; W4 and NT are reported.
- Literature: Ding, Jiang, King, Lu, Qu (arXiv:2404.06520) — PS × modular A4 with the same Yukawa Higgs content, SUSY,
  complex couplings, triplet–singlet assignments (P broken), 19 parameters, χ² ≈ 5.7–7.0; Yao–Lu–Ding (2012.13390) —
  A4 + gCP lepton models (7 parameters, χ² ≈ 4.9) and quark+lepton fits with one τ (16 parameters). No modular GUT
  with gCP or with P was found (LIT_MODULAR_GUT.txt, LIT_MODULAR_GCP.txt).

## 8. Implementation

`mf_common.py` (forms, invariants, model, search, profiles), `mf_frozen.py` (freeze gate; records the sha256 of all
five scripts), `mf_controls.py`, `mf_run.py` (refuses a controls record under another prefix or other scripts).
Dry-run switches `--dry` (synthetic planted data, seeds 777/778) and `--fast` (dry only: small budgets and grids).

(Results follow below; nothing above this line was edited after the run.)
