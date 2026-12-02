# Chamseddine–Mukhanov on the metric bundle's tangent group SO(7,7): kinematics and ghost count — frozen protocol (27 September 2026)

*Written for item 3a of the 27 Sep dynamics-sources discussion ("do the computations in order", the third). It
precedes any computation for this protocol. Everything above the marker line at the end is frozen. Results are
appended below it.*

## 0. Purpose, rules and inputs

### 0.1 The question

- **The mechanism.** Chamseddine and Mukhanov (CM; arXiv:1602.02295, JHEP 03 (2016) 020; v3 read from arXiv on 27 Sep
  2026, not stored in the repo) take a tangent space of dimension N > 4 over a 4-manifold, with the tangent group SO(1, N−1).
  - The soldering form e^A_α is rectangular, and the metric is g_αβ = e^A_α e^B_β η_AB.
  - The metricity condition (their eq. (10)) fixes Γ to be Christoffel. It also fixes the spin-connection components
    ω^{ab} to Levi-Civita and sets the mixed ω^{aÎ} to 0 (their (63), in the gauge e^μ_Î = 0).
  - It leaves free only the connection A^{ÎĴ} of the normal directions: 2(N−4)(N−5) components.
  - The spin curvature splits as R^{AB} = F^{ÎĴ} n n + Riem e e (their (52)). So the invariant
    −¼ R_αβ^{AB} R^{αβ}_{AB} contains the Yang–Mills term of the normal group (their (55)–(57)).
  - The Riem² it also contains can be completed to Gauss–Bonnet by the other quadratic invariants, "to avoid the
    ghost" (a = b/4 = c − ¼).
  - Their realistic case is SO(1,13) ⊃ SO(1,3) × SO(10). Its fermions come doubled (16 + mirror 16̄).
- **Our case.** In our convention (signature (1,3) = one positive, three negative) the metric bundle's tangent space is
  ℝ^{7,7} = ℝ^{1,3} ⊕ ℝ^{6,4}. The fibre is the DeWitt (6,4) at λ = −½.
  - The CM analogue has tangent group SO(7,7), with spacetime soldered into a (1,3)-plane and the normal group
    SO(6,4).
  - Pati–Salam SO(6) × SO(4) is its maximal compact subgroup. The observer polarisation of Q1 (18 Sep) has exactly
    this stabiliser.
- **Q.** Does the CM mechanism on SO(7,7) give the Pati–Salam connection a healthy Yang–Mills term with no light
  ghost? What happens to the 24 non-compact directions, the 40 mixed components, the fermions and the Stelle ghost?
  What, if anything, has to be added to make the theory healthy?

### 0.2 Conventions

- **The metric.** η = diag(+1 [t]; −1, −1, −1 [space]; +1 × 6 [internal I]; −1 × 4 [internal II]) on ℝ^{7,7}. The
  indices are A = 0…13, with a = 0…3 for spacetime and Î = 4…13 internal.
- **Controls:**
  - CM's SO(1,13) is (+; −, −, −; −×10) in this convention, with the internal part the sign of space;
  - the Nesti–Percacci SO(11,3) is (+; −, −, −; +×10), with the internal part the sign of time.
- **The Clifford module.** Cl(7,7) ≅ M₁₂₈(ℝ), built as the 7-fold graded tensor power of Cl(1,1) with real 2×2 blocks.
  Then Γ_A is symmetric when Γ_A² = +1 and antisymmetric when Γ_A² = −1.
  - The chirality is Γ_* = Γ₀Γ₁⋯Γ₁₃ (real, Γ_*² = +1). S_± are its ±1 eigenspaces (64 real each).
  - For (1,13) and (11,3), the 128-dimensional complex module is obtained by multiplying the internal gammas of the
    wrong sign by i.
- **The 4D complex structure** is J = Γ₀Γ₁Γ₂Γ₃ (J² = −1). The internal chirality is Γ_int = Γ₄⋯Γ₁₃. The colour
  chirality is Γ_(6) = Γ₄⋯Γ₉, and the weak chirality Γ_(4) = Γ₁₀⋯Γ₁₃.

### 0.3 Pre-registered analytic claims (by hand, before any computation)

- **(a) Counting.** CM's count is signature-blind: for N = 14 the metricity system has 16N = 224 equations in
  40 + 4·91 = 404 unknowns (Γ symmetric, ω antisymmetric).
  - The solution space is affine, of dimension 180 = 4 × 45.
  - Its homogeneous part is {Γ = 0, ω_β ∈ stab(e)}, and stab(e) is the normal algebra so(6,4).
  - The 40 mixed components per direction are fixed: they vanish in the adapted frame. The graviton is SO(6,4)-neutral,
    since g depends only on e and η, and stab(e) fixes e.
- **(b) The gauge kinetic form is necessarily indefinite.**
  - so(6,4) is simple, and its complexification so(10, ℂ) is simple. So every ad-invariant symmetric form on it is a
    multiple of the Killing form. The multiple is fixed by the invariant −¼ R^{AB}R_{AB}, which contracts with η.
  - The Killing form has signature (21 negative on so(6) ⊕ so(4); 24 positive on the (6,4) boosts).
  - So the invariant theory has 24 ghosts, if Pati–Salam is healthy, or 21.
  - The controls so(10) ⊂ so(1,13) and so(10) ⊂ so(11,3) are definite, i.e. healthy.
- **(c) Unified couplings.** The vector-representation trace has Dynkin index 1 on each of su(4) ≅ so(6), su(2)_L and
  su(2)_R, in the normalisation T(fund) = ½: 6 = Λ²4, and 4 = (2,2) = 2 ⊕ 2 under each SU(2). So g₄ = g_L = g_R at the
  scale of the action, the same boundary condition as the spectral action's.
- **(d) Fermions.**
  1. **Chirality.** In (7,7) a real Weyl (Majorana–Weyl) S₊ exists. J commutes with spin(1,3) ⊕ spin(6,4) and is a
     complex structure on S₊. S₊ ≅ (2, 16) as a complex space, with uniform 4D and internal chirality, and
     16 → (4,2,1) ⊕ (4̄,1,2). That is one family, with no mirror, against CM's doubled 16 + 16̄.
  2. **The invariant kinetic term vanishes.** The SO(7,7)-invariant bilinears are C₊ = ∏(positive Γ) and
     C₋ = ∏(negative Γ). Both C_±Γ^a are antisymmetric: the transpose sign is (−1)^{q(q−1)/2} = (−1)²¹ for C₋ and
     (−1)^{p(p−1)/2+p−1} = (−1)²⁷ for C₊ (p = q = 7).
     - A single Majorana–Weyl field's kinetic term ψᵀC Γ^a ∂_a ψ is therefore a total derivative.
     - The first non-vanishing covariant kinetic operator uses the soldering-built J: C₋ J Γ^a, which is symmetric.
  3. **Half a family of ghosts.** Its canonical form is K₀ = C₋JΓ⁰ = −Γ_(4), the weak chirality. It is traceless,
     with signature (32, 32) on S₊.
     - So with the covariant kinetic term, half the family, (4,2,1) or (4̄,1,2), has negative norm: 8 ghost Weyl
       fermions per family.
     - This is the corpus's F1 ("chirality = double wrong sign") and the reason for Reading A's non-uniform Krein
       form.
- **(e) The Stelle ghost.** The −¼ R^{AB}R_{AB} term contains −¼ Riem².
  - In 4D, Riem² = 2C² − GB + R²/3.
  - With CM's other invariants (a R² − b Ric² + c' Riem², c' = c − ¼), the Weyl² coefficient is 2c' − b/2. The
    massive spin-2 ghost is absent iff c = ¼ + b/4. CM's full Gauss–Bonnet choice also removes the scalaron.
  - This is a tuning of free coefficients, available in every signature.
- **(f) The majorant reduction.** Take a majorant M on the normal space (positive definite, with stabiliser
  S(O(6) × O(4))) and impose ∇M = 0, a second metricity condition.
  - This leaves the free connection so(6) ⊕ so(4): 84 = 4 × 21.
  - The kinetic form restricted to it is definite (healthy), and g₄ = g_L = g_R survives.
  - The fermion kinetic form K₀Γ_(4) = −1 is definite, and the PS generators are antisymmetric, i.e. unitary.
  - If M is instead dynamical (a gauged σ-model on SO(6,4)/(SO(6) × SO(4)), dimension 24), its kinetic term gives
    exactly the 24 non-compact vectors a positive mass. With the M-contracted F², all 45 are then healthy.

### 0.4 Rules

1. **Freezing.** The sha256 of the prefix up to and including the marker line is checked by `scripts/cmk_run.py` at
   start-up.
2. **Files.**
   - Script `scripts/cmk_run.py`.
   - Logs `results/cmk_run_runN_output.txt`, one per run, with failed runs kept.
   - Record `results/cmk_run.json`.
3. **Runtime.** Codex CPython 3.12 with `scripts/_deps`, numpy only, `PYTHONIOENCODING=utf-8`.
4. **Numerics.**
   - Ranks and null spaces by SVD, with relative threshold 10⁻¹⁰.
   - Signatures by eigenvalues, with |λ| < 10⁻⁹ max|λ| counted as zero.
   - Random data from numpy's default_rng(20260927).
5. **Crash protection.** Each test runs in its own guarded block. A crash makes that test INCONCLUSIVE.

### 0.5 Tests

- **C0, the Clifford module.** For each signature it must satisfy {Γ_A, Γ_B} = 2η_AB to 10⁻¹². For (7,7) also:
  - Γ_A real, with transpose sign equal to the sign of η_AA;
  - Γ_* real with Γ_*² = +1 and tr Γ_* = 0.
- **T1, kinematics.**
  - Solve CM's eq. (10) at a point for each signature, with a random (1,3)-plane soldering (the adapted frame and a
    randomly boosted one) and random ∂e.
  - (i) The system is consistent (residual < 10⁻¹⁰).
  - (ii) Its homogeneous solution space has dimension 180.
  - (iii) It equals {Γ = 0} × ℝ⁴ ⊗ stab(e).
  - (iv) dim stab(e) = 45, with the Killing-form signature (21, 24) for (7,7), and (45, 0) up to overall sign for the
    controls.
  - (v) The tangent–normal block P_T ω_β P_N of every solution vanishes (< 10⁻¹⁰). P_T is the η-orthogonal projector
    onto the soldered plane and P_N = 1 − P_T. In the adapted frame, this is ω^{aÎ} = 0.
- **T2, the gauge kinetic form.**
  - (i) The space of ad-invariant symmetric bilinear forms on stab(e) is one-dimensional. It is computed from the
    invariance equations under three random elements, and verified on all 45 basis elements.
  - (ii) The form induced by −¼ R^{AB}R_{AB}, i.e. η_ÎK̂ η_ĴL̂ on A^{ÎĴ}, has the signature: (7,7) indefinite (21 of one
    sign, 24 of the other); (1,13) and (11,3) definite.
  - (iii) The ratios tr_vec(X²)/tr_fund(X²) for X in su(4) ≅ so(6), su(2)_L and su(2)_R are equal (1 : 1 : 1) to
    10⁻¹².
    - The fundamental traces are taken on the chiral spinor spaces: Γ_(6) = +i on the Cl(6) module for the 4, and
      Γ_(4) = ±1 on the Cl(4) module for the two 2's.
    - su(2)_{L,R} are the (anti-)self-dual parts of so(4).
- **T3, fermions.** For (7,7):
  - (i) J² = −1. J commutes with all Γ_ab, all Γ_ÎĴ and Γ_*.
  - (ii) On S₊ ⊗ ℂ, the eigenspaces of J (±i, 32 each) carry uniform internal chirality Γ_int.
  - (iii) The joint multiplicities of (Γ_(6), Γ_(4)) on the J = +i space (32 complex dimensions) are (+i, ±1): 16 and
    (−i, ∓1): 16, zero otherwise, for one of the two correlations. That is (4,2,1) ⊕ (4̄,1,2) ⊗ the Weyl 2.
  - (iv) The symmetry on S₊ of C₊Γ^a, C₋Γ^a, C₊JΓ^a and C₋JΓ^a, for a = 0…3.
  - (v) The signature of K₀ = C₋JΓ⁰ on S₊, and which PS component carries the negative part.
  - (vi) With the insertion Γ_(4):
    - the symmetry of C₋JΓ^aΓ_(4) on S₊ (a = 0…3), i.e. a non-vanishing kinetic term;
    - the signature of K₀Γ_(4) on S₊;
    - [Γ_(4), Γ_ÎĴ] = 0 for Pati–Salam and ≠ 0 for the boosts;
    - Pati–Salam generators antisymmetric, i.e. unitary for the definite form.
  - Recorded: the (1,13) control. The Dirac form Γ⁰ gives the canonical form (Γ⁰)² = 1 on the complex Weyl 64, which
    is definite. Majorana–Weyl is not available there (quaternionic spinors, as CM state); that is not computed here.
- **T4, the Stelle ghost (numerical identity check).**
  - On random tensors with the Riemann symmetries (the algebraic Bianchi identity imposed by projection) in 4D, with
    η₄ = diag(1, −1, −1, −1):
    - Riem² = 2C² − GB + R²/3;
    - Ric² = (C² − GB)/2 + R²/3.
  - Then the Weyl² coefficient of CM's action is 2c' − b/2, so c = ¼ + b/4 is ghost-free.
- **T5, the majorant reduction.**
  - (i) Add ∇M = 0 to the T1 system, with M = 1₁₀ in the adapted frame. The homogeneous space then has dimension 84 and
    equals ℝ⁴ ⊗ (so(6) ⊕ so(4)).
  - (ii) The induced form restricted there is definite.
  - (iii) T2(iii) survives.
  - (iv) The dynamical majorant: for δM = XᵀM + MX with X ∈ so(6,4), the mass form m²(X) = ‖XᵀM + MX‖² has 24
    positive eigenvalues (exactly the boosts) and 21 zeros.

### 0.6 Verdicts

- **For the SO(7,7)-invariant theory:**
  - **GHOSTS** if T2(ii) is indefinite for (7,7), or T3(v) is indefinite;
  - **HEALTHY** if both are definite. That is impossible by 0.3(b), so it would indicate an error.
- **For the reduced theory:**
  - **HEALTHY-BY-REDUCTION** if T5(i)–(iii) and T3(vi) give definite forms with the PS structure;
  - **FAIL** otherwise.
- **Overall label, for CM on the metric bundle:**
  - **GHOSTS / HEALTHY-BY-REDUCTION**, the expected outcome;
  - GHOSTS / FAIL;
  - HEALTHY (an error);
  - **INCONCLUSIVE** if C0, T1(i) or T1(ii) fails.

### 0.7 Stated priors

| item | prior |
|---|---|
| T1 counting 180, stab = so(6,4), mixed components zero | 97 % |
| T2 invariant form indefinite (21, 24) for (7,7), definite for the controls | 99 % |
| T2(iii) 1 : 1 : 1 | 95 % |
| T3(ii)–(iii) one family, no mirror | 90 % |
| T3(iv) C_±Γ^a antisymmetric, C₋JΓ^a symmetric | 80 % |
| T3(v) K₀ signature (32, 32) | 80 % |
| T4 identities | 97 % |
| T5 reduction healthy, 24 massive boosts | 90 % |
| Overall GHOSTS / HEALTHY-BY-REDUCTION | 80 % |

### 0.8 What the outcomes mean (stated in advance)

- **GHOSTS / HEALTHY-BY-REDUCTION.**
  - **The CM mechanism on the metric bundle's own tangent group is not healthy as it stands.** The 24 non-compact
    directions of the normal group SO(6,4) are Yang–Mills ghosts: the gauge kinetic form of a non-compact simple group
    is never definite. Half of each family has negative norm under the invariant fermion kinetic term.
  - **The same structure repairs both: a majorant with stabiliser Pati–Salam** (the observer polarisation, Q1).
    - Made covariantly constant, it reduces the normal group to SO(6) × SO(4). Then the spin-curvature-squared term
      contains a healthy PS Yang–Mills term with g₄ = g_L = g_R, and the fermion form becomes definite.
    - Made dynamical, it gives masses to the (6,2,2) vectors.
  - **What is left is small.** After the reduction, the gauge sector is SO(1,3) × PS Yang–Mills with the unified
    normalisation: the boundary condition the spectral action already supplies. It shares its coefficient with Riem²,
    and a Gauss–Bonnet tuning is needed to remove the Stelle ghost.
    - Net dynamical content beyond the spectral action: none for the vacuum or the magnitudes.
    - The gain is a geometric origin for the gauge kinetic term, conditional on the majorant. It comes with one
      structural observation: a single majorant is what makes both the gauge and the fermion sectors of the
      Lorentzian construction unitary.
- **GHOSTS / FAIL.** The route is closed for the metric bundle.
- **HEALTHY.** An error in the computation. Report and do not interpret.

(Results follow below; nothing above this line was edited after the run.)

## Results (27 September 2026)

**Verdict under the frozen rules (run 1): GHOSTS / FAIL.**
- The FAIL is an artefact of my test specification, not of the physics (deviation 1).
- With CM's adapted gauge, which is what claims 0.3(a) and 0.3(f) refer to, run 2 gives **GHOSTS / HEALTHY-BY-REDUCTION**.
- Every other part of the protocol passes identically in both runs.

### Files, hashes, runs

- **Protocol prefix.** `64655d9b…482f`, checked at start-up by both runs (PASS).
- **Script `scripts/cmk_run.py`:**
  - run 1: `4adca5f3…f361`;
  - run 2: `e87c0b3d…0952`. It differs only by the adapted-gauge data of deviation 1 and the recorded formula check.
- **Logs.** `results/cmk_run_run1_output.txt` and `results/cmk_run_run2_output.txt`.
- **Records.** `results/cmk_run_run1.json` (run 1) and `results/cmk_run.json` (run 2).

### Deviations

1. **T1(v) and T5(i) as specified used the wrong data.**
   - The protocol asked for "random ∂e" at the point. Run 1 therefore drew all 14 rows of ∂_β e^A_α at random, including
     the normal rows ∂e^Î.
   - But claim 0.3(a) ("the mixed components vanish in the adapted frame") and claim 0.3(f) (∇M = 0 with M = 1₁₀ in the
     adapted frame) are statements in CM's adapted gauge. That gauge is their (62): e^Î_μ = 0 on an open set, so
     ∂e^Î = 0 at the point.
   - **With ∂e^Î ≠ 0 the soldered plane tilts into the normal directions.** Metricity then forces the tangent–normal
     block to equal the soldering's second fundamental form: W_β[Î, a] E_{aα} = −∂_β E_{Îα}.
     - Run 2 checks this relation to 3.8 × 10⁻¹⁴ for (7,7), and to 7.5 × 10⁻¹⁵ and 1.9 × 10⁻¹⁴ for the controls.
     - That block is fixed by the data: the homogeneous solutions have none, to 0 and 2.2 × 10⁻¹⁵. It is removed by a
       local SO(7,7) rotation, which is how CM reach their (63).
     - So run 1's "mixed 9.7" is gauge, not physics.
   - **For the same reason, a majorant held fixed (∂M = 0) is not covariantly constant** while the normal space rotates.
     That is run 1's T5(i) residual of 1.4.
   - **Run 2 uses the adapted gauge.** In the adapted frame ∂e^Î = 0. In the boosted frame the same data are boosted by
     the constant L, so the normal part relative to the boosted plane vanishes. T1(v) and T5(i) then pass.
   - All other numbers of T1 (rank, dimensions, stab(e), Killing form, Christoffel), and all of T2, T3, T4 and T5(ii)–(iv),
     are the same in both runs.
2. **Runtime.** `cmk_run.py` does not put `scripts/_deps` on the path, so it ran with the Codex runtime's own numpy 2.3.5
   instead of the `_deps` copy. It uses numpy linear algebra only.

### Results by test (run 2; run 1 identical except where noted)

| test | result |
|---|---|
| C0 | {Γ_A, Γ_B} = 2η_AB exactly for (7,7), (1,13) and (11,3). (7,7): real, with transpose sign = sign of η_AA; Γ_* real, Γ_*² = 1, traceless → **PASS** |
| T1 (i)–(iv) | For each signature and frame: rank 224 and residual ≤ 3.9 × 10⁻¹⁴. The homogeneous space has dimension **180** = {Γ = 0} × ℝ⁴ ⊗ stab(e) (\|Γ_hom\| ≤ 2 × 10⁻¹⁵). dim stab(e) = **45**. Killing form **(24+, 21−)** for (7,7) and **(0+, 45−)** for both controls. Γ = Christoffel to ≤ 4 × 10⁻¹³ → **PASS** |
| T1 (v) | Run 2 (adapted gauge): tangent–normal block ≤ 3.2 × 10⁻¹⁴ → **PASS**. Run 1 (unrestricted ∂e): 9.7 → FAIL as specified (deviation 1) |
| T2 (i)–(ii) | One invariant form in each case, proportional to the induced −¼R^{AB}R_{AB} form to 5 × 10⁻¹⁵. Induced signature: (7,7) **(21+, 24−)**; (1,13) and (11,3) **(45+)** → **PASS** |
| T2 (iii) | tr_vec/tr_fund = **2.000000000000** on su(4), su(2)_a and su(2)_b, so **g₄ = g_L = g_R** → **PASS** |
| T3 (i)–(iii) | J² = −1 exactly, and J commutes with spin(1,3), spin(6,4) and Γ_*. S₊ is 64 real; the J = +i space is 32 complex, with uniform internal chirality −i. Joint (Γ_(6), Γ_(4)) multiplicities (−i, +1): 16 and (+i, −1): 16 → **one family (4,2,1) ⊕ (4̄,1,2), no mirror** → **PASS** |
| T3 (iv) | On S₊: C₊Γ^a and C₋Γ^a **antisymmetric** for a = 0…3, so the invariant Majorana–Weyl kinetic term is a total derivative. C₋JΓ^a (and C₊JΓ^a) **symmetric** → **PASS** |
| T3 (v) | K₀ = C₋JΓ⁰ = **−Γ_(4)** exactly on S₊. Signature **(32, 32)** → **PASS**: the two Pati–Salam halves have opposite norm |
| T3 (vi) | C₋JΓ^aΓ_(4) symmetric (a = 0…3). K₀Γ_(4) **definite** (0+, 64−; the overall sign is free). [Γ_(4), PS] = 0 and \|[Γ_(4), boost]\| = 2. PS generators antisymmetric (unitary), boosts symmetric → **PASS** |
| T4 | On five random algebraic curvature tensors: Riem² = 2C² − GB + R²/3 and Ric² = (C² − GB)/2 + R²/3 to 7 × 10⁻¹⁵, with the Weyl tensor traceless. So the Weyl² coefficient is 2c′ − b/2 → **PASS** |
| T5 (i) | Run 2: with ∇M = 0 the system is consistent (residual 8.4 × 10⁻¹⁵). The homogeneous space has dimension **84** = ℝ⁴ ⊗ (so(6) ⊕ so(4)) (projection residual 6 × 10⁻¹⁶) → **PASS**. Run 1: residual 1.4 → FAIL as specified (deviation 1) |
| T5 (ii)–(iv) | Induced form on so(6) ⊕ so(4) **(21+)**, definite. Ratios 2 : 2 : 2. Dynamical majorant: mass form **(24+, 0:21)**, and the massive directions are exactly the 24 boosts → **PASS** |
| recorded (1,13) | Γ₀ Hermitian and the others anti-Hermitian, so the Dirac canonical form is (Γ⁰)² = 1, definite |

- **The invariant theory: GHOSTS** on two counts:
  - the gauge form is (21, 24);
  - the fermion canonical form is (32, 32).
- **The reduced theory: HEALTHY-BY-REDUCTION.**

### What it means

1. **The CM mechanism on the metric bundle's own tangent group is not healthy as it stands. It fails twice, for one
   reason.**
   - **The gauge sector.** Metricity leaves exactly the normal connection free: 4 × 45 components, of SO(6,4). The
     graviton is neutral, and the 40 mixed components per direction carry no data: they are gauge.
     - But SO(6,4) is simple and non-compact. Its only invariant form is the Killing form, and the induced Yang–Mills
       term has signature (21, 24).
     - With Pati–Salam healthy, the 24 (6,2,2) directions are Yang–Mills ghosts. No SO(7,7)-invariant contraction
       avoids this.
     - CM's own SO(1,13) and the Nesti–Percacci SO(11,3) are definite, because their normal groups are the compact
       SO(10).
   - **The fermion sector.** The Majorana–Weyl spinor of Spin(7,7) is exactly one family, with no mirror. That is
     better than CM's doubled 16 + 16̄, and it is the corpus's one-chiral-16 result.
     - But the invariant bilinears C_±Γ^a are antisymmetric, so a single Majorana–Weyl field has no invariant kinetic
       term at all.
     - The first covariant one uses the soldering's volume element J. Its canonical form is −Γ_(4): the (4,2,1) and
       (4̄,1,2) halves have opposite norm, 8 ghost Weyl fermions per family.
     - This is the corpus's F1 ("chirality = double wrong sign") in the CM setting.
2. **One structure repairs both: a majorant with stabiliser Pati–Salam**, which is Q1's observer polarisation.
   - Imposed as a second metricity condition (∇M = 0), it cuts the free connection to so(6) ⊕ so(4) (84 components). The
     induced Yang–Mills form is then definite, and g₄ = g_L = g_R comes out of the trace.
   - The same majorant's insertion Γ_(4) gives the fermions a non-vanishing, definite kinetic term, with the PS
     generators acting unitarily. This is Reading A's repair (D_F = χ₊D_L and the non-uniform Krein form) reappearing
     as the unitarity condition of the CM theory.
   - Made dynamical instead, a σ-model on SO(6,4)/(SO(6) × SO(4)), it gives exactly the 24 (6,2,2) vectors a positive
     mass. With the M-contracted F² all 45 are then healthy. Those vectors carry B − L = ±2/3 diquark and leptoquark
     charges, so their mass must sit near or above the unification scale.
3. **What is left is small.** After the reduction, the gauge sector is SO(1,3) × PS Yang–Mills with the unified
   normalisation, which is the boundary condition the spectral action already supplies.
   - It shares its coefficient with Riem². The massive spin-2 ghost is absent only if c = ¼ + b/4 (a tuning of free
     coefficients). CM's full Gauss–Bonnet choice also removes the scalaron.
   - **Net new dynamics: none for the vacuum or the magnitudes.**
   - **The gain is structural.** In the CM setting, a single majorant, the observer's polarisation, makes both the gauge
     and the fermion sectors of the Lorentzian construction unitary. It turns the corpus's two separate repairs (the
     Krein form of Reading A, and the Pati–Salam reduction of the fibre group) into one.

### Priors against outcomes

| item | prior | outcome |
|---|---|---|
| T1 counting 180, stab = so(6,4), mixed components zero | 97 % | counting and stab confirmed. "Mixed zero" holds in the adapted gauge; run 1's unrestricted data made it fail as specified (my specification error) |
| T2 invariant form indefinite (21, 24) for (7,7), definite for the controls | 99 % | yes |
| T2(iii) 1 : 1 : 1 | 95 % | yes (2 : 2 : 2) |
| T3(ii)–(iii) one family, no mirror | 90 % | yes |
| T3(iv) C_±Γ^a antisymmetric, C₋JΓ^a symmetric | 80 % | yes; C₊JΓ^a is symmetric too (not pre-registered) |
| T3(v) K₀ signature (32, 32) | 80 % | yes, K₀ = −Γ_(4) exactly |
| T4 identities | 97 % | yes |
| T5 reduction healthy, 24 massive boosts | 90 % | yes in the adapted gauge; run 1 failed as specified (same cause as T1(v)) |
| Overall GHOSTS / HEALTHY-BY-REDUCTION | 80 % | frozen rules: GHOSTS / FAIL (artefact); corrected: **GHOSTS / HEALTHY-BY-REDUCTION** |
