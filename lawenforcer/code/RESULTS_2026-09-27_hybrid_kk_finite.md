# The hybrid: Kaluza–Klein force fields on finite matter — frozen protocol (27 September 2026)

*Written at the author's request ("test the hybrid next"), after `RESULTS_2026-09-27_flux_stabilisation.md` (label
NO CHIRAL MATTER). Frozen at creation, before any computation of this protocol. Everything above the marker line at
the end is frozen. Results are appended below it.*

## 0. Purpose, rules and inputs

### 0.1 The question

- **Where things stand.**
  - The null-direction space N = (S⁵ × S³)/ℤ₂ of the DeWitt fibre carries the Pati–Salam gauge fields as
    Kaluza–Klein components of a 12D metric (null-direction test, WEAKENED).
  - Fluxes can stabilise N, but no flux gives a chiral family: Kaluza–Klein fermions on N are vectorlike (flux test,
    NO CHIRAL MATTER).
  - Reading A derives one chiral family as a finite space: the 16 = (4,2,1) ⊕ (4̄,1,2) of Spin(10).
- **The hybrid.**
  - The force fields come from the Kaluza–Klein geometry of N.
  - The matter comes from the finite geometry: 4D left-handed Weyl fields valued in a finite space, with no internal
    Dirac operator.
  - The Higgs fields should come from fields on N.
- **Q.**
  1. Do the Kaluza–Klein gauge fields act on the finite 16 exactly as the Pati–Salam group does, with the couplings of
     the null-direction test?
  2. Is the result chiral and anomaly-free?
  3. Which fields on N can give the finite fermions Yukawa couplings?
  4. Can those fields supply light Higgs fields?
     - The bidoublet (1,2,2) must reach the electroweak scale.
     - The Majorana triplet (10,1,3) must reach m_R ≈ 4.5 × 10¹³ GeV.
     - Both must do so with M_KK ≈ 3–5 × 10¹⁷ GeV.

### 0.2 Model

- **Geometry.** M⁴ × N, with N = S⁵(a) × S³(b) and the antipodal ℤ₂.
  - a = R₅ and b = R₃ are the radii of the null-direction test.
  - The free ratio is a/b = 1.3219 on Test M's trajectory.
  - N is stabilised as in flux option (i).
- **Finite matter as Killing spinors.**
  - On Sⁿ(a) (n = 5, 3) we use stereographic coordinates u, with metric Ω²δ and Ω = 2a/(1 + |u|²).
  - The Killing spinors there are ψ_s(u; ψ₀) = (1 + |u|²)^{−1/2}(1 + s i u·γ)ψ₀, with s = ±1 and Killing number
    s i/(2a).
  - ψ₀ lies in the Cl(n) module: ℂ⁴ for n = 5, ℂ² for n = 3. The γ are Hermitian and square to +1.
  - The finite space is the set of products ψ₅ ⊗ ψ₃ ⊗ v, with v fixed by Γ₉ = +1 (one internal chirality), on the
    twisted quotient.
  - The twisted quotient keeps the sectors with ω = L₅L₃ = +i, where L_n = exp(π Σ_k ρ(E_{2k−1,2k})) lifts −1. These
    sectors are the 16 of the null-direction test.
  - The fermion field is χ(x) ⊗ ψ(y), with left-handed 4D chirality and no internal Dirac operator. So Witten's
    obstruction does not arise.
- **Gauge coupling.** The Kaluza–Klein covariant derivative is ∂_μ − A^a_μ 𝓛_{K_a}.
  - 𝓛_K is the Kosmann derivative: 𝓛_Kψ = ∇_Kψ + ¼ Σ_{ij} (∇_iK_j) γ_iγ_jψ (frame indices).
  - It is taken along the Killing vectors K_{AB} = X_A∂_B − X_B∂_A.
- **Yukawa couplings.**
  - Left-handed Weyl fields pair symmetrically (χ^Tεχ is symmetric in flavour).
  - So a single-family Yukawa needs a symmetric internal bilinear ψ^T C₈ Γ^{(k)} ψ′ on one internal chirality.
  - The candidate partners are fields on N with gauge-invariant non-derivative couplings:
    - a scalar Φ (k = 0);
    - a p-form potential C_p, through its field strength F_{p+1} (k = p + 1);
    - the metric, which has no minimal non-derivative coupling without an internal Dirac operator.
- **Kaluza–Klein masses.**
  - On the symmetric space S⁵ × S³, the Hodge Laplacian acts on a harmonic in the Pati–Salam irrep (R₆, R₄) as
    C₆(R₆)/a² + C₄(R₄)/b².
  - The Casimirs are normalised to the vectors: C₆(6) = 5 and C₄((2,2)) = 3.
  - The antipodal map is the central element (−1, −1). So every harmonic in (R₆, R₄) has parity χ(R₆)χ(R₄), where χ
    = (−1)^rank.

### 0.3 Pre-registered analytic claims (by hand, before any computation)

- **(a) The gauge coupling.**
  - On each sphere, the Kosmann derivatives preserve the Killing spinors of each sign. They act on ψ₀ as:
    - ρ_s(E_{ij}) = ½γ_iγ_j for i, j ≤ n;
    - ρ_s(E_{i,n+1}) = s(i/2)γ_i.
  - These are the two Weyl representations of so(n+1): Casimir n(n+1)/8, inequivalent, with Cartan products of
    opposite sign.
  - Their trace ratio to the vector representation is T_vec/T_fund = 2.
  - So the finite fermions carry the Pati–Salam charges with exactly the couplings g₄, g_L, g_R of the null-direction
    test (charge universality).
- **(b) Chirality.**
  - The finite space is (4,2,1) ⊕ (4̄,1,2).
  - It has no invariant bilinear form, so it is complex and hence chiral.
  - The SU(4)³ anomaly cancels between the 4 and the 4̄.
  - Each SU(2) has four doublets, so there is no global anomaly.
- **(c) Yukawa channels.**
  - In 8 Euclidean dimensions, Sym²S⁺ = Λ⁰ ⊕ Λ⁴₊ and Λ²S⁺ = Λ². Odd forms do not pair S⁺ with S⁺.
  - Hence a p-form potential couples to the family:
    - symmetrically (flavour-symmetric, so every single-family mass) iff p + 1 ≡ 0 mod 4: C₃ or C₇;
    - antisymmetrically only iff p + 1 ≡ 2 mod 4: C₁ or C₅;
    - not at all for even p: C₂, C₄, C₆.
  - A scalar couples symmetrically.
  - The potentials C₄ (F₅) and C₂ (F₃) of the stabilising fluxes, and the metric, give no Yukawa coupling.
  - On N, the scalar bilinears of the 16 are exactly the first harmonics:
    - X_A ∈ (6,1,1), on pairs within (4,2,1) and within (4̄,1,2);
    - Y_B ∈ (1,2,2), on (4,2,1) × (4̄,1,2) pairs;
    - with no constant part and no X_AY_B part.
  - The ν^cν^c bilinear has no scalar part and a non-zero 4-form part. So the Majorana mass needs the Λ⁴₊ channel.
  - All these bilinears are odd under the antipodal map (ε² = −1). So their partner fields must be odd.
- **(d) Light Higgs fields.**
  - **The bidoublet** can only come from a scalar-channel field (Φ, or C₇), and that field is odd.
    - Its lowest odd modes are (1,2,2) at 3/b² and (6,1,1) at 5/a².
    - The bidoublet is the lighter iff a/b < √(5/3) = 1.2910.
    - At the data ratio (≈ 1.32) the colour triplet (6,1,1) is lighter by about 5 % in mass². So tuning the bulk mass
      to make the doublet light leaves a colour-triplet tachyon.
  - **The Majorana triplet** comes from C₃, which is odd.
    - Its (10,1,3) mode sits at 9/a² + 4/b².
    - That is above two other modes of the same field: the (6,1,1) mode x^i vol₃ at 5/a² and the (15,2,2) at
      8/a² + 3/b².
    - A gauge 3-form has no tunable mass. At the data radii the (10,1,3) weighs ≈ 1.4 × 10¹⁸ GeV and cannot condense
      at m_R.
    - A massive 3-form tuned to make the (10,1,3) light turns the (6,1,1) and the (15,2,2) tachyonic.
- **(e) The finite-Higgs fallback (recorded, analytic).**
  - Suppose instead the Higgs is an inner fluctuation of the finite Dirac operator.
  - Its kinetic term and potential then come from the spectral action, with normalisation g_S² = 1/S.
  - The gauge kinetic terms get both contributions: 1/g_i² = S + K_i, with K_i > 0 from the 12D metric.
  - So g_S > max g_i, and the spectral sum rule 3y_t² + y_ν² = 4g_S² is strictly tighter than in test A, at the same
    scale and n.
  - Test A's failure mode (y_t(Λ) too large) is therefore not relieved. The quantitative version is not run here.

### 0.4 Rules

1. **Freezing.** The sha256 of the prefix up to and including the marker is checked by `scripts/hyb_run.py`.
2. **Files.** Script `scripts/hyb_run.py`; logs `results/hyb_run_runN_output.txt`, one per run, with failed runs
   kept; record `results/hyb_run.json`.
3. **Runtime.** Codex CPython 3.12. The engine (pt_engine, pl_common, jl_common, mp_common) is imported unchanged,
   with its hashes checked, as in the null-direction test: numpy from the runtime, the engine's scipy from
   `scripts/_deps`.
4. **Numerics.**
   - Finite differences are central.
     - First derivatives use h = 10⁻⁵, with tolerance 10⁻⁷ relative.
     - The Laplacian uses h = 10⁻⁴, with tolerance 10⁻⁵.
   - Algebraic identities hold to 10⁻¹⁰.
   - Least-squares fits hold to 10⁻¹⁰ relative residual.
   - Random points come from a seeded generator.

### 0.5 Tests

- **H0, control.** Test M's central trajectory is reproduced as in the null-direction test: M_t = 173.527657, and g₄
  and g_L at k_tr, to 10⁻⁵.
- **G, the gauge coupling.**
  - (i) The stereographic spin connection has the curvature of Sⁿ(a): R_kl = (Ω²/4a²)[γ_k, γ_l], at random points,
    for n = 5 and n = 3.
  - (ii) The Killing spinors satisfy ∇_kψ_s = s(i/2a)Ωγ_kψ_s.
  - (iii) For all Killing vectors (15 on S⁵, 6 on S³) and both signs:
    - 𝓛_Kψ_s(·; ψ₀) = ψ_s(·; ρ_s(K)ψ₀), with ρ_s constant over points;
    - ρ_s is as claimed in 0.3(a);
    - the ρ_s close under the so(n+1) brackets;
    - the Casimir is n(n+1)/8;
    - the Cartan products have opposite signs for s = ±.
  - (iv) T_vec/T_fund = 2 for su(4), su(2)_L and su(2)_R, from ρ.
- **C, chirality and anomalies.** On the family (the ω = +i sectors), check:
  - its content;
  - that no non-zero bilinear form B satisfies ρ(E)^T B + B ρ(E) = 0 for all generators (so it is complex);
  - that d_abc = tr(T_a{T_b, T_c}) = 0 for SU(4), and that it is non-zero on (4,2,1) alone;
  - the numbers of SU(2)_L and SU(2)_R doublets.
- **Y, the Yukawa channels.**
  - (i) In Cl(8), the symmetric and antisymmetric parts of ψ^T C₈ Γ^{(k)} ψ′ on S⁺ × S⁺, for k = 0, …, 8, with their
    ranks.
  - (ii) The coupling table for the scalar, C₁ to C₇, and the metric.
  - (iii) The scalar bilinears of the family on N, fitted to {1, X_A, Y_B, X_AY_B} at 200 random points: the residual,
    the vanishing coefficients, the Pati–Salam pattern, and oddness.
  - (iv) For the ν^cν^c pair: its scalar bilinear vanishes and its 4-form bilinear does not.
- **L, light Higgs fields.**
  - (i) The Laplacians of X_A and Y_B by finite differences (5/a² and 3/b²), and the Casimirs of the Pati–Salam irreps
    used, from explicit matrices.
  - (ii) The spectra of Φ (functions) and C₃ (co-exact 3-forms): the lowest odd Pati–Salam irreps, with multiplicities
    from Gelfand–Tsetlin branching and the Hodge recursion of the flux test, and masses² C₆/a² + C₄/b². The branching
    is cross-checked against the explicit-matrix branchings of the flux test.
  - (iii) The data ratio a/b on three trajectories, as in the null-direction test: Test M's central one, the composite
    sibling, and one-loop Pati–Salam gauge running.
  - (iv) The labels below.

### 0.6 Labels

- **G:** PASS if all of G(i)–(iv) hold; FAIL otherwise.
- **C:** PASS if the content is (4,2,1) ⊕ (4̄,1,2), complex, anomaly-free, and has an even number of doublets; FAIL
  otherwise.
- **Y:**
  - FLUX POTENTIALS DECOUPLED if C₄, C₂ and the metric have no symmetric channel, as claimed;
  - FLUX POTENTIALS COUPLE otherwise.
- **L-bidoublet:** compare the three data ratios r_j with √(5/3).
  - PASS if all r_j < 0.97 √(5/3).
  - FAIL if all r_j > 1.03 √(5/3).
  - INCONCLUSIVE otherwise.
  - The ±3 % band allows for Kaluza–Klein threshold corrections.
- **L-Majorana:** FAIL if the (10,1,3) is not the lightest odd irrep of C₃; PASS otherwise.
- **Overall:**
  - **HYBRID INCONSISTENT** if G or C fails.
  - **GEOMETRIC HIGGS OBSTRUCTED** if G and C pass, and L-Majorana or L-bidoublet fails.
  - **HYBRID VIABLE** if G and C pass and both L labels pass.
  - **INCONCLUSIVE** otherwise.

### 0.7 Stated priors (before any computation)

| item | prior |
|---|---|
| H0 control | 97 % |
| G PASS | 95 % |
| C PASS | 98 % |
| Y = FLUX POTENTIALS DECOUPLED | 90 % |
| L-bidoublet: PASS / INCONCLUSIVE / FAIL | 10 / 60 / 30 % |
| L-Majorana FAIL | 90 % |
| overall GEOMETRIC HIGGS OBSTRUCTED | 85 % |

### 0.8 What each outcome means (stated in advance)

- **GEOMETRIC HIGGS OBSTRUCTED.**
  - The hybrid solves the force-field problem kinematically. The isometries of the null-direction space act on the
    finite chiral family with universal couplings, and nothing forces the matter to be vectorlike.
  - But the scalar sector cannot come from fields on N:
    - the fields that stabilise N do not couple to the family at all;
    - the fields that can couple cannot make a light Majorana triplet.
  - The Higgs fields must then be finite: inner fluctuations of D_F. The division of labour becomes: gauge fields from
    the geometry of N, matter and Higgs from the finite space.
  - By 0.3(e), the spectral Higgs relations then return in a strictly tighter form. So the next test is either the
    quantitative one (test A with Kaluza–Klein gauge kinetic terms) or a Higgs sector without the spectral relations.
- **HYBRID VIABLE.** A light geometric Higgs is possible. The next steps are the quartic couplings and the Yukawa
  overlaps.
- **HYBRID INCONSISTENT.** There is an error in identifying the finite space with the Killing sector. It must be found
  before anything else.

(Results follow below; nothing above this line was edited after the run.)

## Results (27 September 2026)

**Overall label.**
- Run 1, the script as frozen: **HYBRID INCONSISTENT**. G(iv) failed only because the script compared a
  finite-difference quantity with the algebraic tolerance. The deviation it caught was 1.8 × 10⁻¹⁰.
- Run 2, which applies rule 4's tolerance class to every finite-difference quantity and changes no number:
  **GEOMETRIC HIGGS OBSTRUCTED**.

In summary:
- **Gauge fields and matter work together.**
  - The Kaluza–Klein gauge fields of the null-direction space act on the finite family through the Kosmann
    derivative, exactly as the Pati–Salam spin representation does. The couplings are universal.
  - The family is chiral and anomaly-free.
- **The fields that stabilise N cannot give the family Yukawa couplings.** Nor can the metric. Only a scalar-channel
  field (the 10 of SO(10)) and a 3-form (the 126) can.
- **The Majorana triplet can never be a light mode.** In the 3-form it sits above three lighter odd irreps of the same
  field.
- **The bidoublet is undecided.** It competes with a colour triplet from the same 10, and at the data's radius ratio
  the triplet is 2.3 % lighter. That is within the pre-registered ±3 % band, so the label is INCONCLUSIVE.

### Files, hashes, runs

- **Protocol prefix** `89c7f9ee…f8bf`, checked at start-up in both runs (PASS). The engine hashes match (PASS).
- **Script** `scripts/hyb_run.py`: run 1 `47da6ab0…bba5`, run 2 `5b028474…70c5`.
- **Logs** `results/hyb_run_run1_output.txt` (175 s) and `results/hyb_run_run2_output.txt` (205 s).
- **Records** `results/hyb_run_run1.json` (run 1) and `results/hyb_run.json` (run 2).
- **Deviation (the only one): tolerance class.**
  - Rule 4 sets 10⁻⁷ for finite-difference quantities and 10⁻¹⁰ for algebraic identities.
  - The representation matrices ρ are obtained by finite differences, through the Kosmann derivative.
  - Run 1 nevertheless tested three FD-derived quantities against 10⁻¹⁰:
    - G(iii)'s opposition of the Cartan products;
    - G(iv)'s ratios, which deviate from 2 by at most 1.8 × 10⁻¹⁰, so this check failed;
    - C's anomaly coefficients, which passed narrowly at 9.6 × 10⁻¹¹.
  - Run 2 uses 10⁻⁷ for these, and also for the scalarity of the Cartan products and lifts (G(iii)), the rank
    tolerance and doublet threshold in C, and the ν^c tests in Y(iv).
  - The seed is the same, and every number in the two logs is identical. The only line that differs is G's status.

### H0: control (PASS)

Test M's central trajectory is reproduced: M_t = 173.527657 GeV, M_h = 125.20000 GeV, and
(g₄, g_L, g_R)(k_tr) = (0.471958, 0.521331, 0.521331).

### G: the gauge coupling (PASS in run 2)

| check | S⁵ (a = √2, module ℂ⁴) | S³ (a = 1, module ℂ²) |
|---|---|---|
| (i) curvature R_kl = (Ω²/4a²)[γ_k, γ_l] | 1.2 × 10⁻¹⁰ | 9.8 × 10⁻¹¹ |
| (ii) Killing equation ∇_kψ_s = s(i/2a)Ωγ_kψ_s | 8.1 × 10⁻¹¹ | 6.2 × 10⁻¹¹ |
| (iii) ρ_s constant over 12 points | 4.3 × 10⁻¹¹ | 6.5 × 10⁻¹¹ |
| (iii) ρ_s against the claim ½γ_iγ_j, s(i/2)γ_i | 1.2 × 10⁻¹¹ | 2.9 × 10⁻¹¹ |
| (iii) so(n+1) closure; Casimir − n(n+1)/8 | 1.8 × 10⁻¹¹; 9.9 × 10⁻¹¹ | 3.2 × 10⁻¹¹; 1.3 × 10⁻¹⁰ |
| Cartan products (s = +1, −1) | +i/8, −i/8 | −¼, +¼ |
| lifts of −1 (s = +1, −1) | +i, −i | −1, +1 |

- **(iv) T_vec/T_fund = 2** for all 15 generators of su(4) and all 6 of su(2)_L ⊕ su(2)_R, to 1.8 × 10⁻¹⁰.
- **The two su(2) factors.** Each so(4) Weyl representation is acted on by exactly one of them. The anti-self-dual set
  acts on the (2,1), which is s₃ = −1.
- **Charge universality holds.** The finite fermions carry the Pati–Salam charges with the null-direction test's
  couplings g₄, g_L and g_R.
- **Dictionary to the null-direction test.** The 4 has lift +i (s₅ = +1); the (2,1) has lift +1 (s₃ = −1). The family
  (ω = +i) is therefore the sectors (s₅, s₃) = (+1, −1) = (4,2,1) and (−1, +1) = (4̄,1,2).

### C: chirality and anomalies (PASS)

- **Content.** The family is (4,2,1) ⊕ (4̄,1,2).
- **Chirality.** No invariant bilinear form exists on the family. There are 4 on all four sectors together
  (16 ⊕ 16′), one per pair of dual irreducible components. So the family is complex, and hence chiral.
- **The SU(4)³ anomaly.** It is 9.6 × 10⁻¹¹ on the family, which is zero to finite-difference accuracy. As a control,
  it is 2.0000 on (4,2,1) alone.
- **No global anomaly.** SU(2)_L and SU(2)_R have 4 doublets each.

### Y: the Yukawa channels (PASS; FLUX POTENTIALS DECOUPLED)

- **(i) The 8D bilinears.** In Cl(8), with C symmetric and CΓC⁻¹ = Γ^T to 9 × 10⁻¹⁶, the ranks of S⁺ ⊗ S⁺ → Λ^k are:

  | k | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
  |---|---|---|---|---|---|---|---|---|---|
  | symmetric | 1 | 0 | 0 | 0 | **35** | 0 | 0 | 0 | 1 |
  | antisymmetric | 0 | 0 | 28 | 0 | 0 | 0 | 28 | 0 | 0 |

  So Sym²S⁺ = Λ⁰ ⊕ Λ⁴₊ and Λ²S⁺ = Λ².
- **(ii) The coupling table.**
  - Symmetric channel, so all Yukawas: the scalar, C₃ (F₄) and C₇ (F₈).
  - Antisymmetric only, so flavour-antisymmetric Yukawas only: C₁ and C₅.
  - None at all: **C₂ (F₃), C₄ (F₅) and C₆**.
  - The metric has none, since there is no non-derivative coupling without an internal Dirac operator.
- **(iii) The family's scalar bilinears on N.**
  - At 200 random points they are fitted by {1, X_A, Y_B, X_AY_B} with residual 1.1 × 10⁻¹⁴.
  - The constant coefficient (5.7 × 10⁻¹⁵) and the X_AY_B coefficients (1.4 × 10⁻¹⁵) vanish.
  - X_A ∈ (6,1,1) appears only within a sector (size 1.000; across sectors 3.7 × 10⁻¹⁵).
  - Y_B ∈ (1,2,2) appears only across sectors (size 1.000; within a sector 8.9 × 10⁻¹⁶).
  - The bilinears are odd: B(antipode) + B = 1.3 × 10⁻¹⁵.
  - **So the Dirac channel is exactly SO(10)'s 10 = (6,1,1) ⊕ (1,2,2).** The bidoublet comes with a colour-triplet
    partner at fixed relative strength.
- **(iv) The ν^cν^c pair.**
  - The lepton weight of the 4̄ has J = +3i/2.
  - For both SU(2)_R weights, the scalar bilinear is 1.4 × 10⁻¹⁶ and the 4-form bilinear is 4.000 (relative to |ψ|²).
  - So ν^c is a pure (null) spinor at every point, and **the Majorana mass can come only through the Λ⁴₊ channel (a
    3-form potential), never through a scalar.**

### L: light Higgs fields (PASS; L-bidoublet INCONCLUSIVE, L-Majorana FAIL)

- **(i) Checks.**
  - The Laplacians of X_A and Y_B by finite differences give 5/a² and 3/b², to 1.5 × 10⁻⁷.
  - The Casimirs from explicit matrices (6: 5, 15: 8, 10: 9, 20′: 12; (2,2): 3, (3,1)/(1,3): 4) equal the
    Gelfand–Tsetlin values.
  - The branchings to so(5) and so(3) agree with explicit restrictions.
  - The Hodge recursion reproduces the flux test's (10,1,3) and (1,2,2) counts.
- **(iii) The data ratio.**

  | trajectory | M_t (GeV) | 1/R₅ (GeV) | 1/R₃ (GeV) | a/b = R₅/R₃ | against √(5/3) = 1.29099 |
  |---|---|---|---|---|---|
  | central (LRT, Test M) | 173.528 | 3.414 × 10¹⁷ | 4.513 × 10¹⁷ | 1.32191 | +2.39 % |
  | composite sibling | 173.265 | 3.395 × 10¹⁷ | 4.439 × 10¹⁷ | 1.30727 | +1.26 % |
  | LRT, one-loop PS gauge | 173.504 | 3.418 × 10¹⁷ | 4.505 × 10¹⁷ | 1.31814 | +2.10 % |

- **(ii) The spectra at the central radii.** Only odd irreps are listed, since only odd fields can couple.

  | scalar-channel field (functions) | C₆ | C₄ | mass (GeV) |
  |---|---|---|---|
  | **(6,1,1)** | 5 | 0 | 7.634 × 10¹⁷ |
  | **(1,2,2)** | 0 | 3 | 7.817 × 10¹⁷ |
  | (20′,2,2) | 12 | 3 | 1.418 × 10¹⁸ |
  | (6,3,3) | 5 | 8 | 1.487 × 10¹⁸ |

  | C₃ (co-exact 3-forms) | multiplicity | C₆ | C₄ | mass (GeV) |
  |---|---|---|---|---|
  | (6,1,1) | 1 | 5 | 0 | 7.634 × 10¹⁷ |
  | (15,2,2) | 2 | 8 | 3 | 1.242 × 10¹⁸ |
  | (64,1,1) | 1 | 15 | 0 | 1.322 × 10¹⁸ |
  | **(10,1,3), (10,3,1), (10̄,1,3), (10̄,3,1)** | 1 each | 9 | 4 | **1.365 × 10¹⁸** |

- **(iv) The labels.**
  - **L-bidoublet: INCONCLUSIVE.** The colour triplet (6,1,1) is lighter than the bidoublet by 4.6 % in mass² (2.3 % in
    mass) at the central radii. All three ratios exceed √(5/3) by 1.3–2.4 %, inside the ±3 % band.
  - **L-Majorana: FAIL.** The (10,1,3) is not the lightest odd irrep of C₃. The (6,1,1), (15,2,2) and (64,1,1) lie
    below it.
    - The pre-registered claim named the first two; the (64,1,1) (C₆ = 15 against 9 + 4R₅²/R₃² = 15.99) is an addition
      found by the enumeration.
    - The gap to the (6,1,1) holds for any radii, since 5/a² < 9/a² + 4/b².
- **Recorded.** A gauge 3-form has no mass parameter. Its (10,1,3) is fixed at 1.37 × 10¹⁸ GeV, about 3 × 10⁴ times
  m_R ≈ 4.5 × 10¹³ GeV.

### What it means

1. **The hybrid supplies force fields for the programme's matter.**
   - The isometries of the null-direction space act on the finite family as the Pati–Salam group does. The charges are
     exact, the couplings universal, the matter chiral and the anomalies cancelled.
   - It is the first configuration in the programme where geometric force fields and chiral matter coexist
     consistently. The graviton stays neutral, and Witten's obstruction is avoided because the fermions are the finite
     space rather than Kaluza–Klein modes.
   - This answers the blocker raised on 27 September ("we don't have force fields at all") at the kinematic level. The
     gauge couplings themselves stay free: the radius ratio is still a fitted number.
2. **The geometry cannot supply the Higgs sector.**
   - **The couplings.** Chiral spinors in 8 internal dimensions pair only through even, symmetric forms (Λ⁰ ⊕ Λ⁴₊). So
     the fields that stabilise N (the 4-form and 2-form potentials) and the metric cannot couple to the family at all.
     The Higgs representations found in the flux test sit in fields that cannot give the family masses.
   - **The masses.** The fields that can couple put the needed Higgs in the wrong place in their spectrum.
     - The Majorana triplet is always above lighter modes of its own field (robust, independent of the radii). It
       cannot be light without tachyons.
     - The bidoublet competes with a colour triplet, and the data leave it undecided.
3. **By-products.**
   - The Dirac channel is exactly SO(10)'s 10 = (6,1,1) ⊕ (1,2,2). So the doublet–triplet splitting problem reappears
     in Kaluza–Klein form, and the radius ratio decides it: the doublet is the lighter iff R₅/R₃ < √(5/3) = 1.291. The
     data sit at 1.31–1.32, just on the wrong side and within the threshold uncertainty.
   - That makes a sharp target. If the one-loop Kaluza–Klein thresholds move the fitted ratio below 1.29, a light
     doublet with a heavy colour triplet follows from the geometry.
   - The Majorana mass can come only through a 4-form channel, the 126, never through a scalar.
4. **What follows.**
   - The division of labour becomes: gauge fields from the geometry of N, matter from the finite space, and at least
     the Majorana Higgs from the finite space too (an inner fluctuation of D_F).
   - By 0.3(e), the spectral Higgs relations then return with g_S > max g_i, which does not relieve test A's failure
     mode. So the scalar sector remains the open problem. The options are:
     - (a) test the finite-Higgs hybrid quantitatively: test A with Kaluza–Klein gauge kinetic terms, expected to be
       worse;
     - (b) take the Higgs sector as input, without spectral relations;
     - (c) find a mechanism that makes a specific Kaluza–Klein mode light, such as a flux- or Wilson-line-induced shift
       for the (10,1,3);
     - (d) settle the doublet–triplet question with the Kaluza–Klein threshold corrections to the fitted ratio.

### Priors against outcomes

| item | prior | outcome |
|---|---|---|
| H0 control | 97 % | **PASS** |
| G PASS | 95 % | **PASS** in run 2; FAIL in run 1 on the tolerance class |
| C PASS | 98 % | **PASS** |
| Y = FLUX POTENTIALS DECOUPLED | 90 % | **yes** |
| L-bidoublet: PASS / INCONCLUSIVE / FAIL | 10 / 60 / 30 % | **INCONCLUSIVE** (+1.3 to +2.4 %) |
| L-Majorana FAIL | 90 % | **FAIL** |
| overall GEOMETRIC HIGGS OBSTRUCTED | 85 % | **GEOMETRIC HIGGS OBSTRUCTED** (run 2); HYBRID INCONSISTENT in run 1 |
