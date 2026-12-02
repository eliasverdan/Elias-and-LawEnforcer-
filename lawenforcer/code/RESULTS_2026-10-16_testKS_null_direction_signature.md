# Test KS: the null-direction space's own signature. Does the natural reduction give healthy Pati–Salam gauge fields? Frozen protocol (16 October 2026)

*Written for the 16 Oct discussion of the Kaluza–Klein line. The author asked whether the 27 Sep result was significant
("we've systematically failed to obtain PS gauge fields geometrically - the fact we got it with the KK line seems
significant?"). I proposed this sign check, and the author said "lets do it".*

- *Everything above the marker line at the end is frozen. Results are appended below it. Deviations are recorded
  there as deviations, and the verdict under the frozen rules is always reported first.*
- *Disclosure. The following preceded the freeze.*
  - *A scratch prototype of check KS3 (an exact point evaluation of the Ricci scalar in 5D and in 4+3 dimensions, for
    both internal signs) ran before the first draft. It found the pointwise formula R(G) = R_int − ¼ g_int(K,K)
    F_μν F^μν in every case tried.*
  - *The §4 priors were set in the first draft, before any dry run. The value 19/3 of F5(b) was a hand computation in
    that draft.*
  - *A full dry run of the first draft (dry run 1, prefix 997b97ae…) gave EXIT S.*
  - *The first draft was then refereed (`notes/test_ks_2026-10-16/referee_2026-10-16.txt`; disposition in
    `notes/test_ks_2026-10-16/DISPOSITION_2026-10-16.txt`). This revision applies it: P-S2 restated, the signs now
    computed rather than stipulated, the EXIT S title corrected and scoped, the flux card F6 added (the referee derived
    its content by hand), and F5(c) recast. Dry runs after the revision are kept beside dry run 1.*

## 0. Purpose, rules and inputs

### 0.1 The question

- **The 27 Sep result** (`RESULTS_2026-09-27_null_direction_kk.md`, WEAKENED).
  - Kaluza–Klein reduction on the null-direction space N = (S⁵ × S³)/ℤ₂ gave the Pati–Salam gauge fields as components
    of a 12-dimensional metric, with a neutral graviton and g_L = g_R.
  - It used the observer's majorant to put a Riemannian metric on N, the round product S⁵ × S³.
  - Its failures (free radius ratio, no chiral zero modes, no stable flux vacuum) are recorded in the flux, repair and
    FVS tests and in the blueprint's NG-G5†.
- **What the reduction itself gives.** N is the projectivised null cone of the DeWitt form G on V = Sym²T*ₓX ≅ ℝ^{6,4},
  the fibre's tangent space.
  - Without a majorant, N carries one canonical metric structure: the conformal class [g_N], obtained by pulling G
    back along any section of the cone. (N, [g_N]) is the conformal compactification of ℝ^{5,3}, the pseudo-Riemannian
    Einstein universe Ein^{5,3}.
  - Its signature is (5,3). The S⁵ factor (the unit sphere of V₊, the spatial-metric block) is G-positive. The S³
    factor (V₋: the three shifts and the conformal mode) is G-negative.
- **Why it matters** (16 Oct, chat).
  - [I] A degrees-of-freedom count: a field determined by the 4D metric carries at most gravity's two polarisations.
    So extra fields must depend on further directions, and Kaluza–Klein on a compact space built from the fibre is the
    natural candidate. (The count is not yet written up as a lemma.)
  - If the reduction itself supplied a healthy N, the gauge fields would be derived from the bundle–spacetime
    interaction.
  - If health needs the majorant, the bundle supplies N's topology and its Pati–Salam action, and the metric on N is a
    declared datum.
- **The questions.**
  - **Q1 (sign).** With N's natural structure, are the Kaluza–Klein kinetic terms of all 21 Pati–Salam gauge fields
    healthy, and is the Kaluza–Klein spin-2 spectrum free of tachyons?
  - **Q2 (closure).** Which Pati–Salam-invariant metrics on N give healthy gauge fields, and is any of them natural,
    i.e. in G's conformal class or invariant under the Lorentz action on the fibre?
  - **Q3 (flips).** Does any mechanism on a pre-registered list (the overall sign, λ, a Euclidean base, the canonical
    3+1 split, a dynamical majorant, Pati–Salam-invariant fluxes) cure the sign while keeping Pati–Salam?
- **Expectation, stated now.**
  - In every convention, the gauge fields of one sphere factor are ghosts. Which factor depends on the overall sign of
    the vertical metric.
  - In the record's own (7,7) convention (MONO `prop:total-sig`: V₊ shares the sign of the base time direction) the
    ghosts are the SU(4) fields. In the opposite convention they are the SU(2)_L × SU(2)_R fields.
  - Correction to the 16 Oct chat, which said "ghost SU(2)s": that holds only in the opposite convention.

### 0.2 Premises (declared; not tested)

- **P-KK.** A 12-dimensional metric on X × N (or on an N-fibration over X) is dynamical, with the 12D Einstein–Hilbert
  action.
  - The gauge fields come from Killing vectors. Pati–Salam-invariant fluxes and their admixture into the gauge kinetic
    terms are treated in F6.
  - Warping and dilatons are no restriction here. A Pati–Salam-invariant warp factor or dilaton on N is constant, by
    transitivity (KS5(a)), and any positive weight preserves each block's sign.
  - Stabilisation is not addressed beyond F6's existence statement.
- **P-SIG.** The base is Lorentzian with η = diag(1,−1,−1,−1), as in Test TT. The vertical metric enters as c·G.
  - c = +1 is the record's choice. Y¹⁴ then has signature (7,7) (MONO `prop:total-sig`, l.26774) and Cl(7,7)
    Majorana–Weyl spinors (`prop:MW`).
  - c = −1 is tested as F1.
- **P-HEALTH.** Curvature sign: MTW / Landau–Lifshitz, so the round unit Sⁿ has R = +n(n−1) (KS3 shows R_int = 6s).
  - The action is S = −(1/2κ²)∫√|G| R in the mostly-minus convention, the sign that makes the 4D graviton healthy.
  - A 4D vector is healthy iff its kinetic term has the sign of the textbook Kaluza–Klein vector with a spacelike
    circle. Stated relatively: a Killing field whose norm has the base-time sign gives a ghost, and the 4D graviton's
    sign does not depend on that sign.
  - A spin-2 or scalar mode is tachyonic iff its 4D mass squared is negative.
- **P-S2.** Consider any solution of the field equations whose metric is a warped product e^{2A(y)} ḡ₄ + g_int, with ḡ₄
  maximally symmetric (Minkowski, AdS₄ or dS₄) and with scalar and p-form matter. Its transverse-traceless spin-2 modes
  obey the massless scalar wave equation of the full metric [L: C. Bachas and J. Estes, "Spin-2 spectrum of defect
  theories", JHEP 06 (2011) 005, arXiv:1103.2800, sec. 2, eqs. (2.19)–(2.23); generalising C. Csáki, J. Erlich,
  T. J. Hollowood and Y. Shirman, Nucl. Phys. B 581 (2000) 309, hep-th/0001033].
  - Their eq. (2.28) obtains m² ≥ 0 from the positivity of the internal metric. With an indefinite metric the same
    integral is indefinite.
  - On a Pati–Salam-invariant background the warp factor is constant (KS5(a)). The masses are then the eigenvalues of
    the internal scalar Laplacian, which is ultrahyperbolic for an indefinite internal metric.
  - The natural representative solves no vacuum equations: an Einstein α g_{S⁵} + β g_{S³} needs β/α = ½. A solution
    with flat X exists with the record's flux option (i) (F6(b)).
  - KS6 is therefore the spin-2 spectrum on that solution, and in general the spectrum of the operator.

### 0.3 Rules

1. **Freezing.** As in Tests TT, DH and VH:
   - the sha256 of the bytes up to and including the marker text;
   - the file is LF and is never re-saved;
   - results are appended in binary mode.
2. **Script.** `scripts/ks_check.py`.
   - It refuses a real run until EXPECTED_SHA is set; that guard runs before any file is opened. The prefix-hash check
     runs after the run's log is created, so a wrong prefix leaves an ABORT log and uses up a run number.
   - The exact cards use Fraction. sympy 1.14.0 (from `scripts/_deps`) only differentiates explicit metric components
     and functions, in KS3 and in KS6(a)'s wave-operator evaluation. All other algebra is in Fraction.
   - The numerical cards (Monte Carlo cross-checks) use numpy with the fixed seed 20261016.
   - Interpreter: the Codex 3.12 runtime with its numpy. `scripts/_deps` is appended to sys.path after numpy is
     imported, so numpy is the runtime's and only sympy comes from `_deps`.
3. **Records.**
   - `results/ks_check_runN_output.txt` and `.json`.
   - Dry runs (KS_DRY=1) write to `notes/test_ks_2026-10-16/dry/`.
   - A crash counts as INVALID, and its log is kept.

## 1. Objects

- **The fibre.** V = Sym²ℝ⁴ with the basis E_ab (a ≤ b): E_aa = e_a e_aᵀ and E_ab = e_a e_bᵀ + e_b e_aᵀ.
  - G_λ(h,k) = tr(ηhηk) + λ tr(ηh) tr(ηk), with λ = −½ unless stated.
  - V₋ = span{E_01, E_02, E_03, η}: the three shifts and the conformal direction (the record's P-LAB, Tests LR and TT).
    V₊ is its G-orthogonal complement.
- **Orthonormal coordinates.** h = (x, y) ∈ ℝ⁶ ⊕ ℝ⁴. In them Q_G = diag(1₆, −1₄) is G, and Q_J = 1₁₀ is the majorant
  G_J. Q₅ = diag(1₆, 0₄) and Q₃ = diag(0₆, 1₄) give g_{S⁵} and g_{S³}.
- **The space N.** The cone C = {G(h,h) = 0, h ≠ 0} and N = C/ℝ^×.
  - The unit section S = {|x| = |y| = 1} ≅ S⁵ × S³ gives N = S/ℤ₂, with ℤ₂: (x,y) ↦ (−x,−y).
  - Tangent spaces: T = x^⊥ ⊕ y^⊥.
  - Moments on S: ⟨hhᵀ⟩ = diag(1₆/6, 1₄/4).
- **Metrics on N.**
  - The natural class [g_N]: the pull-back of G along any section. On S, g_N = g_{S⁵} − g_{S³} (unit radii).
  - The 27 Sep metric: g_J = g_{S⁵} + g_{S³} (the majorant's pull-back, equal radii).
  - Pati–Salam-invariant metrics: α g_{S⁵} + β g_{S³}.
  - In the 12D metric the internal block is c·g (c = ±1). In the mostly-minus convention, spacelike means negative.
- **The Pati–Salam action.** k = so(6) ⊕ so(4) acts linearly on (x, y), with Killing fields K_X(h) = Xh, X ∈ k.
- **The boosts.** p consists of X = [[0, b], [bᵀ, 0]], b a 6 × 4 matrix. X induces the field ξ_X = Xh − m h on S, with
  m = xᵀ b y.
  - For any constant form Q on V with Q(h, T) = 0, its pull-back obeys (L_ξ Q)(u,v) = Q(Xu,v) + Q(u,Xv) − 2m Q(u,v)
    on T.
- **The Lorentz action.** ρ(A)h = AᵀhA, with ρ_*(L)h = Lᵀh + hL for L ∈ so(1,3).

## 2. Checks

- **KS0, the guards.** The prefix hash, and an environment record (Python, numpy, sympy, and where each was loaded
  from).
- **KS1, the fibre** (exact; Fraction congruence diagonalisation).
  - (a) [control] G₋½ has inertia (6,4). G restricted to V₋ is negative definite, (0,4); G restricted to V₊ is
    positive definite, (6,0); and V₊ ⊕ V₋ = V.
  - (b) The λ scan, over λ ∈ {−3, −1, −½, −⅖, −⅓, −3/10, −¼, −⅕, 0, 1}. The inertia (positive, negative, zero) is
    (6,4,0) for λ < −¼, (6,3,1) at λ = −¼ and (7,3,0) for λ > −¼.
- **KS2, the natural structure on N** (exact, at 12 rational points of S⁵ × S³).
  - (a) The pull-back of G to T has inertia (5,3). The block x^⊥ is positive, (5,0); the block y^⊥ is negative,
    (0,3); and there are no cross terms.
  - (b) Section independence up to scale. For the sections s_f = f·s, with f = 1 + q·h (q a fixed rational vector and
    f > 0 at the points), the pulled-back form equals f² g_N exactly.
  - (c) [control] The majorant's pull-back is positive definite, (8,0).
- **KS3, the Kaluza–Klein sign rule** (exact point evaluation). Here g_int and R_int are the toy internal metrics below,
  not N's.
  - 5D: G = η ⊕ s(dy + A)² with s = ±1 and A = (E x¹, −B x²/2, B x¹/2, 0), for (B,E) ∈ {(0,0), (2,0), (0,2), (2,1)},
    at x = 0. The claim is R(G) = −¼ s F_μν F^μν, with F_μν F^μν = 2(B² − E²).
  - 4+3: the internal metric is s times the round unit S³ in the coordinates (t = cos θ, φ, ψ). The gauge field lies
    along K = ∂_φ + ∂_ψ, whose norm (1+t)/2 is not constant. At x = 0 and t = ⅓ the claim is
    R(G) = R_int − ¼ g_int(K,K) F_μν F^μν, with R_int = 6s.
  - The formula is O'Neill's, and is algebraic in the dimension.
  - Reading (P-HEALTH). The induced 4D term is +(1/8κ²)⟨g_int(K,K)⟩ F_μν F^μν.
    - [control] The textbook spacelike case (s = −1) gives −(1/4g²)F_μν F^μν, with 1/g² = −⟨g_int(K,K)⟩/(2κ²) > 0.
    - So a Killing field is healthy iff its norm has the sign of the base's spatial directions. One with g_int(K,K) > 0
      (the base-time sign) gives a ghost.
- **KS4, the kinetic matrix on N** (exact; computed from the forms, with a Monte Carlo cross-check).
  - The full 21 × 21 matrix M_IJ = c ⟨(K_I h)ᵀ Q_G (K_J h)⟩ = c tr(X_Iᵀ Q_G X_J ⟨hhᵀ⟩), for the generators X_I of
    so(6) ⊕ so(4) and c = ±1. The control uses −Q_J (spacelike) in place of c Q_G.
  - Pointwise, at the 12 KS2 points: (K_I h)ᵀ Q_G (K_I h) is ≥ 0 on so(6) and ≤ 0 on so(4), and not identically 0.
  - Claimed: M is block-diagonal, with so(6) entries c·⅓ and so(4) entries −c·½. The same holds in the
    su(2)_L ⊕ su(2)_R basis (the self-dual and anti-self-dual combinations on ℝ⁴): diagonal, with one sign.
  - Each entry is labelled healthy or ghost by KS3's rule, using the sign of η's spatial entries.
  - Monte Carlo: 2 × 10⁵ points, agreement to 2 × 10⁻² (absolute).
  - [control] With −Q_J all 21 entries are healthy, with magnitudes ⅓ and ½: the 27 Sep 2/(n+1).
  - Recorded: which block is a ghost for c = ±1.
  - Recorded: the natural class fixes equal radii (KS5(c)), so |g₄²/g_L²| = 3/2, with opposite signs. Equal radii is
    the 27 Sep choice (E), which already FAILED T1 (r = 0.85 against 3/2). So the couplings exclude the natural class
    independently of the sign.
- **KS5, closure among Pati–Salam-invariant metrics** (exact, at the KS2 points).
  - (a) Transitivity: the 21 Killing fields span T (rank 8).
  - (b) The isotropy algebra at a point (the kernel of X ↦ Xh on k) has dimension 13 = dim so(5) + dim so(3). The
    isotropy-invariant symmetric forms on T form a 2-dimensional space, spanned by g_{S⁵}|_T and g_{S³}|_T. So, by (a),
    every Pati–Salam-invariant metric is α g_{S⁵} + β g_{S³} with constants α and β.
  - (c) [derived] e^{2ω} g_N is Pati–Salam-invariant iff ω is constant, by (a). So the natural class meets the
    invariant family exactly at β/α = −1, with equal radii.
  - (d) [derived, with KS3 and KS4] All 21 fields are healthy iff α and β both have the spatial sign, i.e. the metric
    is Riemannian. Then β/α > 0 is free; the 27 Sep free ratio R₅/R₃ = 1.32 lives here.
  - (e) The Lorentz action.
    - ρ_*(so(1,3)) lies in so(G). The rotations lie in k (they preserve V₊ and V₋); the boosts lie in p (they
      exchange them).
    - For each of the 24 basis boosts: L_ξ g_N = −2m g_N exactly (a conformal Killing field), m is not identically
      zero, and the tensors L_ξ g_{S⁵}|_T and L_ξ g_{S³}|_T are linearly independent over the sample points.
    - For every X ∈ p (checked exactly for three random rational b at all points): on T,
      L_ξ(α g_{S⁵} + β g_{S³}) = [[−2mα P_x, (α+β) P_x b P_y], [(α+β) P_y bᵀ P_x, −2mβ P_y]]. Since m = xᵀ b y is not
      identically zero for b ≠ 0, invariance forces α = β = 0. So no nonzero Pati–Salam-invariant metric is invariant
      under any boost, the three ρ-boosts included.
    - For each of the 21 Killing generators: L_K g_{S⁵} = L_K g_{S³} = 0 exactly.
    - Recorded [L].
      - The action of SO₀(1,3) on N is nontrivial (each boost field is nonzero). An isometry group of a compact
        Riemannian manifold is compact (Myers–Steenrod), and SO₀(1,3) has no nontrivial continuous homomorphism into a
        compact group. So no Lorentz-invariant Riemannian metric exists on N. The same argument covers every compact
        manifold on which SO₀(1,3) acts nontrivially, including the flag manifolds of SO(6,4).
      - No flag manifold SO(6,4)/P carries an SO(6,4)-invariant metric of any signature: the grading element of P acts
        on g/p with weights of one sign, so every invariant symmetric form vanishes. N carries an invariant conformal
        class only.
- **KS6, the towers.**
  - (a) Kaluza–Klein masses on the natural invariant representative c·g_N (equal unit radii).
    - The sign is computed. The wave operator of η ⊕ s·g_int, with g_int the round unit S³ (resp. S²), is evaluated
      exactly on cos(ω x⁰)·Y, where Y = t is a b = 2 harmonic of S³ (resp. Y = cos θ, an l = 1 harmonic of S²). The
      claim is ω² = −8s (resp. −2s): a mode of a factor with metric sign s contributes −s·l(l+n−1) to m²R².
    - The block signs come from KS2(a) times c. For a mode Y_a ⊗ Y_b ∈ H^a(S⁵) ⊗ H^b(S³), m²R² is the sum of the two
      factors' contributions.
    - On N (the ℤ₂ quotient) the untwisted modes have a + b even.
    - The claim: along the even levels of the timelike sphere, m²R² = −a(a+4) (c = +1, levels (a,0)) or −b(b+2)
      (c = −1, levels (0,b)), which tends to −∞. Checked for a, b ≤ 60.
    - The claim: the only massless level is (0,0), the graviton. Exactly, (a+2)² − (b+1)² = 3 iff
      (a − b + 1)(a + b + 3) = 3.
    - Recorded: the counts of tachyonic levels and states (with multiplicities dim H^a(S⁵)·dim H^b(S³)) at cutoffs
      a, b ≤ 10, 20, 40, 60.
  - (b) [control] The majorant (both factors with the spatial sign): m²R² = a(a+4) + b(b+2) ≥ 0, massless only at
    (0,0), with the same computed sign rule.
  - (c) Recorded (not part of the decision): the conformally coupled scalar (the Yamabe operator, ξ = 3/14,
    R[g_N] = 20 − 6 = 14) has eigenvalues ±[(a+2)² − (b+1)²]. Its kernel is exactly b = a + 1: the K-types
    H^a(ℝ⁶) ⊗ H^{a+1}(ℝ⁴) of the minimal representation of SO(6,4) (`notes/minimal_rep_2026-10/NOTE.md`). All of
    them have a + b odd, so on N they are twisted fields (homogeneity −3).
- **KS7, the flip list.**
  - **F1 (the overall sign c).**
    - Computed: the total signatures, as the inertia of the block metrics. Y¹⁴ = η ⊕ c·G: (7,7) for c = +1 [control
      against `prop:total-sig`] and (5,9) for c = −1. X × N = η ⊕ c·g_N: (6,6) and (4,8). With the majorant,
      η ⊕ (spatial sign)·g_J: (1,11).
    - Majorana–Weyl spinors exist iff p − q ≡ 0 mod 8: (7,7) yes, (5,9) no, (6,6) yes, (4,8) no, (1,11) no.
    - The claim: the ghost block is so(6) (SU(4)) for c = +1 and so(4) (SU(2)_L × SU(2)_R) for c = −1 (from KS4).
  - **F2 (λ).** From KS1(b).
    - N's class has signature (5,3) for every λ < −¼ in the scan.
    - For λ > −¼ it is (6,2): N = (S⁶ × S²)/ℤ₂ with isometry so(7) ⊕ so(3), not Pati–Salam; [derived] the two blocks
      have opposite signs, so one block is a ghost by the same rule.
    - At λ = −¼ the form is degenerate (kernel η). The quotient by the kernel has inertia (6,3), so
      N′ = (S⁵ × S²)/ℤ₂ with class (5,2) and isometry so(6) ⊕ so(3), not Pati–Salam. This is the trace-free (Weyl)
      DeWitt metric.
  - **F3 (a Euclidean base, the Wick and conformal rotations).** G_λ with δ in place of η (exact inertia over the
    scan).
    - λ < −¼ gives (9,1). Then N_E = (S⁸ × S⁰)/ℤ₂ ≅ S⁸ with a Riemannian class, (8,0), and isometry so(9): not
      Pati–Salam.
    - λ > −¼ gives (10,0), the sign of the trace direction after the Gibbons–Hawking–Perry rotation: the cone is empty.
    - (With a Euclidean base there is no time, so health is not defined; Wick-rotating back restores (6,4).)
  - **F4 (the canonical 3+1 split).** The ADM supermetric on Sym²ℝ³, G₃(h,k) = tr(hk) − tr h tr k (λ₃ = −1), has
    inertia (5,1). So N₃ ≅ S⁴ with a Riemannian class, (4,0), and isometry so(5): not Pati–Salam. G₋½ restricted to
    V₊, (6,0), or to V₋, (0,4), has no null directions.
  - **F5 (a dynamical majorant).**
    - (a) Exact: KS5(e).
    - (b) For every X ∈ p: ⟨|L_ξ g_J|²_{g_J}⟩_N = (19/3)|b|²_F, from ⟨|P_x b P_y|²_F⟩ = (5/8)|b|²_F and ⟨m²⟩ =
      |b|²_F/24.
      - The pointwise identity |L_ξ g_J|² = 8|P_x b P_y|²_F + 32m² is checked exactly at the KS2 points for the 24
        basis boosts.
      - The average is exact by moments, with a Monte Carlo cross-check (2 × 10⁵ points, 2 × 10⁻² relative).
      - For X ∈ k the value is 0.
      - Recorded: |b|²_F = ½ tr(ρ_*(L)²) for the three ρ-boosts, exact.
    - (c) Reading [I; declared, not computed], a dilemma.
      - (1) Compensated. An x-dependent majorant together with its compensating off-diagonal modes is an x-dependent
        diffeomorphism of N, i.e. a 12D diffeomorphism: pure gauge, and unobservable.
      - (2) Pinned. If a coupling pins N's identification point by point, the deformation is the Stueckelberg mode of
        the Kaluza–Klein vectors along ξ, with gradient energy of order M̄²_Pl times (b).
        - Generically that gives order-one Einstein-aether couplings, excluded by |c₁ + c₃| ≲ 10⁻¹⁵ (restatement
          `rem:observers`), unless the induced combination is tuned. The combination is not computed.
        - A pinning coupling that acts on the metric fluctuation δg ∈ V charges the graviton (restatement
          `cor:separate`).
  - **F6 (Pati–Salam-invariant fluxes)** [(a)–(b) computed; (c) derived by sign counting, not machine-checked;
    following `RESULTS_2026-09-27_flux_stabilisation.md` and `RESULTS_2026-09-27_kk_thresholds.md` sec. 0.2(a)].
    - (a) The Pati–Salam-invariant internal forms on N have degrees 0, 3, 5 and 8 only. These are the invariants of
      the isotropy so(5) ⊕ so(3) in Λ(ℝ⁵ ⊕ ℝ³), computed exactly degree by degree. The record's flux options therefore
      exhaust the invariant magnetic fluxes: (i) F₅ ⊕ F₃, (ii) F₈ (Freund–Rubin), (iii) no flux, and combinations.
    - (b) Existence with flat X. In the flux test's conventions (mostly plus, S = (1/2κ²)∫√|G|[R − 2Λ − Σ F²/(2p!)]),
      with block signs α, β = ±1 on the two spheres:
      - the contractions F² = p! q² sgn(det h) and F_{m…}F_n^{…} = (p−1)! q² sgn(det h) h_mn are checked exactly for
        diagonal block metrics of either sign;
      - option (i) solves the block Einstein equations with R₅² = 8/q₅², R₃² = 4/q₃² and Λ = q₅² α⁵ + q₃² β³/2 for all
        four sign pairs. So every (5,3) Pati–Salam-invariant metric (any ratio, via the flux quanta) is on-shell with
        flat X, and P-S2 applies to it;
      - options (ii) and (iii) need an Einstein internal metric, i.e. R₅²/R₃² = 2β/α > 0: impossible when the blocks
        have opposite signs.
    - (c) [derived] Gauge kinetic terms. The admixed form ω_K (d ω_K = i_K vol) does not depend on the metric's sign as
      a form, and its norm picks up one block sign per leg.
      - For F₅ and F₃, ω_K has n − 2 legs on K's own sphere (3 or 1, both odd). So it flips exactly as g(K,K) does:
        the ghost block stays a ghost.
      - For F₈, ω_K = ω ∧ vol(other sphere), whose sign factor is sgn det g_int = −1 in both conventions.
      - So no Pati–Salam-invariant flux can cure the ghost block.
    - (d) Spin-2: Bachas–Estes applies to these p-form backgrounds (P-S2), so KS6(a) is the spin-2 spectrum on-shell.

## 3. Decision rules

- **Order.** Exits are evaluated in this order, and the first that applies is the verdict: INVALID, EXIT D, EXIT S,
  EXIT X.
- **INVALID** if KS0 fails, or if a control fails: KS1(a); KS2(c); KS3's spacelike 5D cases; KS4's majorant control;
  KS6(b); F1's (7,7). All of these are computed.
- **EXIT D: DERIVED.** Some convention c gives all 21 KS4 entries the healthy sign, and KS6(a) has no tachyonic level,
  for a metric in N's natural class.
  - Reachability. EXIT D cannot occur unless the arithmetic is wrong: KS2(a)'s (5,3) and KS3's sign rule force
    opposite signs on the two blocks. It is kept, as are the computed controls, as a guard against coding errors.
- **EXIT S: SEPARATED. "ON N'S NATURAL CONFORMAL CLASS THE PATI–SALAM KALUZA–KLEIN REDUCTION IS UNHEALTHY: THE GAUGE
  FIELDS OF ONE SPHERE FACTOR ARE GHOSTS (SU(4) AT c = +1, SU(2)_L × SU(2)_R AT c = −1), AND THE SPIN-2 OPERATOR IS
  ULTRAHYPERBOLIC, WITH A TOWER UNBOUNDED BELOW. HEALTHY PATI–SALAM GAUGE FIELDS NEED A RIEMANNIAN
  PATI–SALAM-INVARIANT METRIC ON N, WHICH IS NEITHER IN G'S CLASS NOR LORENTZ-INVARIANT (PURE-METRIC AND
  PATI–SALAM-INVARIANT-FLUX REDUCTIONS; F6)."**
  - This exit applies if all of the following come out as stated in §2: KS1(b), KS2(a)–(b), KS3, KS4, KS5(a), (b) and
    (e), KS6(a), and KS7 F1–F6 (F6 parts (a) and (b)).
- **EXIT X: FAILS AS STATED.** Any other failure.
- **Rails.**
  - Never write that the Kaluza–Klein line is dead. Its separated form (a declared Riemannian metric on an abstract N:
    the 27 Sep WEAKENED result, and NG-G5†) is not touched by this test.
  - Never write that the majorant or the radius ratio is derived.
  - The test concerns N's natural metric structure. Each of the following gets one phrase and is not tested:
    - non-Pati–Salam-invariant or higher-derivative couplings (Chern–Simons terms, R²);
    - Lorentz-invariant indefinite metrics on the flag manifolds;
    - non-compact natural spaces (the pseudo-spheres {G = ±1} and the majorant space SO(6,4)/K). A gauge algebra
      containing so(6,4) has only multiples of the indefinite Killing form as invariant kinetic forms, so its ghosts
      are unavoidable [L];
    - 12D conformal gravity or a compensator: a Pati–Salam-invariant compensator is constant, so it picks the same
      representative;
    - analytic continuation. Flipping one block's sign is the majorant's Cartan involution itself. A real metric with
      two or more timelike directions lies outside the allowable domain of Kontsevich and Segal [L: M. Kontsevich and
      G. Segal, "Wick rotation and the positivity of energy in quantum field theory", arXiv:2105.10161];
    - two-time physics: N already is the projective shadow of ℝ^{6,4} (the conformal compactification of ℝ^{5,3}),
      which still leaves three times;
    - ghost reinterpretations (Lee–Wick, PT-symmetric, fakeons): not considered;
    - the chirality problem;
    - stabilisation beyond F6(b).
  - F5(c) and F6(c) are readings.

## 4. Stated priors

Set in the first draft, before dry run 1, except F6 (added after the referee, who derived its content by hand).

| item | prior |
|---|---|
| KS2 (5,3), and KS3's formula for both signs | 99 % (KS3 was prototyped; see the disclosure) |
| KS4: one block a ghost in each convention, SU(4) at c = +1 | 98 % |
| KS6: an unbounded tachyonic spin-2 tower | 98 % |
| KS5(b): exactly two invariant forms | 97 % |
| F5(b): 19/3 | 90 % (a hand computation) |
| F6(a)–(b) as stated | 95 % (added after the referee) |
| overall EXIT S / X / INVALID / D | 95 / 3 / 2 / 0 % |

## 5. What each outcome means (stated in advance)

- **EXIT S.**
  - The bundle supplies N's topology, its Pati–Salam action and its natural conformal class. That class makes the
    gauge fields of one sphere factor ghosts, and no Pati–Salam-invariant flux, warp factor or dilaton changes this.
  - Healthy gauge fields need a Riemannian metric on N. That is not natural: it needs the majorant (a frame choice).
    Data-compatible couplings also need a free radius ratio, because the natural class's equal radii already failed
    the 27 Sep coupling test.
  - Reading: the 27 Sep Kaluza–Klein line is the separated reading (restatement `cor:separate`) in geometric form
    (H11†, MODEL-BUILDING), not a derivation.
  - The degrees-of-freedom lemma, and for Kaluza–Klein the chirality repair (non-free orbifolds), remain as items. *12 Nov: the chirality repair was run, RR2-NO-CHIRAL; see the note under "Next items" below.*
- **EXIT D.** The first derivation of Pati–Salam gauge fields from the bundle–spacetime interaction. The next steps
  would be the coupling ratio and chirality.
- **EXIT X.** Investigate before any reading.

## 6. Implementation

- **`scripts/ks_check.py`:**
  - guard and records;
  - Fraction linear algebra (congruence inertia, null spaces, ranks);
  - an exact point evaluation of the Ricci scalar, and of the wave operator on harmonics;
  - moment integrals and Monte Carlo cross-checks;
  - cards KS0–KS7 in that order, then the decision.

(Results follow below; nothing above this line was edited after the run.)


## Freeze record (appended 16 October 2026, at freezing)

- **Prefix sha256** (up to and including the marker text): `0e5e90b2885cf2d7447e6804ee3b9305a82619660e3691eec77cb4fb9c121201`.
- **Approval.** Frozen on the author's instruction ("lets do it", 16 Oct, after the proposal to scope the sign
  check as a frozen test). Refereed before the freeze; the report and its disposition are in
  `notes/test_ks_2026-10-16/referee_2026-10-16.txt` and `notes/test_ks_2026-10-16/DISPOSITION_2026-10-16.txt`.
- **Dry runs** (KS_DRY=1, before the freeze) are kept in `notes/test_ks_2026-10-16/dry/`.
- **Start-up check.** `scripts/ks_check.py` (EXPECTED_SHA) refuses a real run on any other prefix.
- **Interpreter:** the Codex 3.12 runtime with its numpy; sympy 1.14.0 from `scripts/_deps`.


## Results: Test KS (run 1, 16 October 2026)

- **Script:** `scripts/ks_check.py` (sha256 5a879500…). The prefix check passed (0e5e90b2… = EXPECTED_SHA).
  - Runtime: the Codex 3.12.14 interpreter with numpy 2.3.5, and sympy 1.14.0 from `scripts/_deps`.
  - Run time: 454 s.
- **Records:** `results/ks_check_run1_output.txt` (sha256 a9f416ee…) and `results/ks_check_run1.json`.
- **Checks.** No failure line.
  - Every control passes: KS0, KS1(a), KS2(c), KS3ctrl, KS4ctrl, KS6(b), F1ctrl.
  - Every EXIT S item passes: KS1(b), KS2(a)–(b), KS3, KS4, KS5(a), (b) and (e), KS6(a), F1–F6.
  - KS6(c), recorded only, passes.
  - The log is identical to dry run 2 apart from the header, the hash-guard line and the run time.
- **Deviations:** none. The revision after the referee was not re-refereed (see the disposition file).

**VERDICT: EXIT S. SEPARATED. On N's natural conformal class the Pati–Salam Kaluza–Klein reduction is unhealthy: the
gauge fields of one sphere factor are ghosts (SU(4) at c = +1, SU(2)_L × SU(2)_R at c = −1), and the spin-2 operator is
ultrahyperbolic, with a tower unbounded below. Healthy Pati–Salam gauge fields need a Riemannian Pati–Salam-invariant
metric on N, which is neither in G's class nor Lorentz-invariant (pure-metric and Pati–Salam-invariant-flux
reductions; F6).**

What the run certifies:

| question (§0.1) | answer | cards |
|---|---|---|
| Q1, the gauge fields | All signs are computed from G itself, not stipulated. At c = +1 (the record's (7,7)), the so(6) entries are +⅓, so the SU(4) fields are ghosts, and the so(4) entries are −½ (healthy). At c = −1 the signs reverse, and the SU(2)_L × SU(2)_R fields are the ghosts. The pointwise signs hold at all 12 points, and the Monte Carlo agrees to 1.0 × 10⁻³. KS3's 5D data fix which sign is healthy: the spacelike circle gives −1/8 per 1/κ² (textbook), the opposite sign +1/8 (a ghost) | KS3, KS4 |
| Q1, spin-2 | The exact wave operator gives ω² = −8s on S³ (b = 2) and −2s on S² (l = 1): modes of a factor with the base-time sign are tachyonic. m²R² = −a(a+4) along (a,0) at c = +1, and −b(b+2) along (0,b) at c = −1, both tending to −∞. The only massless level is (0,0). Tachyonic levels up to a, b ≤ 60: 960 at c = +1 and 900 at c = −1 | KS6(a) |
| Q2, closure | The Pati–Salam-invariant metrics are α g_{S⁵} + β g_{S³}: the isotropy has dimension 13 and exactly two invariant forms. The natural class meets this family only at β/α = −1, with equal radii. Healthy means Riemannian, with a free ratio. No nonzero invariant metric is invariant under any boost (the block formula, with m ≢ 0). The ρ-rotations lie in k and the ρ-boosts in p, with \|b\|²_F = 6 | KS5 |
| Q3, the flips | **F1:** the sign c only swaps which sphere's fields are ghosts. The natural (6,6) and Y¹⁴'s (7,7) carry Majorana–Weyl spinors; the majorant's (1,11) does not. **F2:** (5,3) for every λ < −¼. Above −¼ it is (6,2) with so(7) ⊕ so(3); at −¼ it is (5,2) with so(6) ⊕ so(3); neither is Pati–Salam. **F3:** a Euclidean base gives S⁸ with so(9), not Pati–Salam; with the GHP rotation the cone is empty. **F4:** the ADM supermetric gives S⁴ with so(5), not Pati–Salam. **F5:** moving the majorant costs ⟨\|L_ξ g_J\|²⟩ = (19/3)\|b\|²_F ≠ 0; the reading is a dilemma. **F6:** the invariant fluxes have degrees 3, 5 and 8 only. Option (i) is on-shell with flat X for all four sign pairs (same radii; Λ changes sign). Options (ii) and (iii) are impossible for opposite-sign blocks | F1–F6 |
| recorded | The Yamabe operator's kernel is exactly the minimal-representation K-types (b = a + 1), all in the twisted sector | KS6(c) |

Reading, under the frozen rails:

- **The 27 Sep result stands as a kinematic fact.** N's isometries are Pati–Salam. With a Riemannian metric on N, the
  Pati–Salam gauge fields are healthy Kaluza–Klein fields and the graviton is neutral.
- **What this test settles is where that metric comes from.** The fibre gives N a conformal class of signature (5,3).
  In that class:
  - the Kaluza–Klein fields of one sphere factor are ghosts, and the spin-2 tower is tachyonic;
  - this holds whichever overall sign is chosen;
  - Pati–Salam-invariant fluxes, warp factors and dilatons do not change it (F6, P-KK).
- **Health needs a Riemannian Pati–Salam-invariant metric.**
  - That is the majorant's flip of one block. The data also need a free radius ratio, because the natural class's equal
    radii failed the 27 Sep coupling test.
  - Such a metric is neither in G's class nor Lorentz-invariant.
  - So the Kaluza–Klein line is the separated reading in geometric form (restatement `cor:separate`; H11†,
    MODEL-BUILDING). The bundle supplies N's topology, its Pati–Salam action and its conformal class; the healthy
    metric is declared.
- **A pattern across the flips.** Every mechanism that removes the indefinite sign also removes Pati–Salam:
  - a Euclidean base gives S⁸ with SO(9);
  - the canonical split gives S⁴ with SO(5);
  - λ ≥ −¼ gives SO(7) × SO(3) or SO(6) × SO(3);
  - the remaining mechanism is the majorant itself.
  
  The Lorentzian (6,4) that selects Pati–Salam is the same signature that makes N (5,3). This is the Kaluza–Klein form
  of the record's statement that Pati–Salam arises iff the base is Lorentzian and λ < −¼.
- **Recorded, not decisive.** The natural convention's (6,6) Kaluza–Klein space carries Majorana–Weyl spinors, like
  Y¹⁴'s (7,7); the healthy (1,11) does not. Health and the record's Majorana–Weyl structure pull opposite ways.
- **Not touched:**
  - the separated Kaluza–Klein form (27 Sep, WEAKENED; NG-G5†);
  - the chirality problem;
  - stabilisation beyond F6(b);
  - non-Pati–Salam-invariant or higher-derivative couplings;
  - non-compact natural spaces;
  - ghost reinterpretations.
- **Next items, unchanged by this test:**
  - the degrees-of-freedom lemma;
  - for Kaluza–Klein, the chirality repair (non-free orbifolds), as model-building. *12 Nov (residue run-down, RR2, `notes/residue_rundown_2026-11-12/NOTE.md` §2; refereed once): no finite quotient of N with fixed points keeps SU(3)_c × SU(2)_L in the record's embedding [A + C]; for any finite group the bulk zero modes are absent or vectorlike on the Riemannian metric [A; index theorems read in Witten 1983 only; C on the Killing sector for 34 groups]. Matter at fixed loci stays declared input and was not examined. RR2-NO-CHIRAL.*

### Priors against outcomes

| item | prior | outcome |
|---|---|---|
| KS2 (5,3), and KS3's formula for both signs | 99 % | yes |
| KS4: one block a ghost in each convention, SU(4) at c = +1 | 98 % | yes |
| KS6: an unbounded tachyonic spin-2 tower | 98 % | yes (ω² = −8s computed; rays to −∞) |
| KS5(b): exactly two invariant forms | 97 % | yes |
| F5(b): 19/3 | 90 % | yes (exact by moments; Monte Carlo 6.3337) |
| F6(a)–(b) as stated | 95 % (added after the referee) | yes |
| overall EXIT S / X / INVALID / D | 95 / 3 / 2 / 0 % | **EXIT S** |
