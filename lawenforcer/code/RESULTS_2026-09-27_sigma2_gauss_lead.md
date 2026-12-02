# The σ₂ lead: can a Gauss block supply Reading A's Li term? — frozen protocol (27 September 2026)

*Written at the author's request ("test the σ₂ lead"). It tests §6 of `notes/austermann_gauss_2026-09-26/README.md` and
precedes any computation for this protocol. Everything above the marker line at the end is frozen. Results are appended
below it. Deviations are recorded there, and the verdict under the frozen rules is always reported first. Disclosure:
the two identities of §0.1 (the ε-weighted σ₂ form of the Gauss block, and Cauchy–Binet for G_H) were checked
numerically on 26 Sep (E8 of `notes/austermann_gauss_2026-09-26/austermann_gauss_checks.py`). Nothing else here has
been computed.*

## 0. Purpose, rules and inputs

### 0.1 The lead

- **The Gauss block.** Take a submanifold M ⊂ N with second fundamental form II, mean curvature H = tr II, and shape
  operators A_α along an orthonormal normal frame with norm signs ε_α = ±1. Then

  B(M) := |H|² − |II|² = Σ_α ε_α [(tr A_α)² − tr A_α²] = Σ_α ε_α 2σ₂(A_α).

  The Gauss equation reads R_M = R_N^tan + B(M), where R_N^tan is the trace of the ambient curvature over the tangent
  planes of M.
- **Its sign in an energy.** An ambient-curvature action c∫_M R_N|_M with c > 0 has an energy density (static or
  Euclidean) containing −c R_N^tan = −c R_M + c·B(M).
  - On a positive-norm normal with A_α ⪰ 0, 2σ₂(A_α) ≥ 0, with equality iff rank A_α ≤ 1.
  - That is Li's sign: a negative purity coefficient held up by a double trace, at unit ratio.
- **The match with Reading A.** Reading A's declared potential (`paper_reading_A/sec9_dynamics.tex`,
  eq:positive-potential) contains κ(t² − q) = 2κσ₂(G_H).
  - H ∈ Sym²(ℂ⁴ ⊗ ℂ²_R) = (10,1,3) ⊕ (6,1,1) is the Majorana precursor, G_H = HH†, t = tr G_H, q = tr G_H².
  - The spectral potential's quartic in H is 2c₄q (sec9, V_sp).
  - A term κ_G(t² − q) added to it makes the rank-one orbit the fixed-t minimum iff κ_G > 2c₄.
- **Why it is worth testing.** In the lock theorem the finite data enter D² only through D_F², so every single-trace
  functional is a separable sum over the spectrum of D_F, and Schur-convexity follows. A Gauss block would enter D²
  through the Lichnerowicz term R_N/4. There it is a multiple of the identity that is a non-separable symmetric
  function of the finite data (σ₂ of a shape operator), outside the lock theorem's premise.
- **What was missing.** An object natural to the construction whose shape operators carry the Majorana data.

### 0.2 The question

- **Q.** Is there a submanifold M natural to the construction for which B(M), as a function of the precursor H, contains
  a term −b·q with b > 0 fixed by the construction? If so, is b > 2c₄?
- **Natural** means built only from:
  - X with its Lorentzian metric;
  - Y = Met(X) with G_λ at λ = −1/2 and a Diff-natural horizontal distribution: the trivial ("tautological")
    distribution of Austermann's Prop. 3.1, or the universal first-jet connection (which pulls back to Levi-Civita), or
    an independent linear connection where stated;
  - the observer data (n and the framed observer);
  - the Cl(7,7) spinor bundle restricted to metric sections;
  - the finite configuration space W = Sym²(ℂ⁸), ℂ⁸ = ℂ⁴ ⊗ ℂ²_R, with the trace metric Re tr(δH δH′†) (the kinetic
    metric of eq:eft-action).

  No new fields, dimensions or metrics are allowed.

### 0.3 Candidates

Every submanifold of the construction that has a second fundamental form:
- **S1.** Metric sections g(X) ⊂ Y, with any of the horizontal distributions of §0.2.
- **S2.** Fibres Y_x ⊂ Y.
- **S3.** Observer rest spaces Σ_n ⊂ X.
- **S4.** Gauge orbits and cones in W (flat trace metric).
  - The groups are U(8) (the symmetry of t and q, i.e. of the lock theorem) and U(4)⊗U(2)_R (the gauge action
    H ↦ VHVᵀ, V = U₄ ⊗ U_R).
  - The cones are those over the orbits, including the Veronese cone of rank-one H.
- **S5.** The zeroth-order term of the Cl(7,7) Dirac operator restricted to a metric section (spinorial Gauss formula).
- **X1** (recorded; outside the definition of natural). W promoted to a physical fibre over X, with a Lorentz-invariant
  total metric f(H)g ⊕ G_W and an ambient Einstein–Hilbert action.

### 0.4 Pre-registered analytic claims (derived by hand before any computation)

- **(a) Representation (S1, S2, S5).**
  - The normal data of every submanifold of Y are V-valued, with V = (6,1,1) ⊕ (1,2,2) under the frame-adapted
    Pati–Salam algebra.
  - The weights (B−L, T3R, T3L) of V are (±2/3, 0, 0), three each, and (0, ±½, ±½).
  - The Majorana direction ν^cν^c has weight (2, −1, 0), or its negative.
  - G_H-type data are PS irreps (1⊕15, 1, 1⊕3). None of them occurs in V, and every one contains the weight (0,0,0),
    whereas V has no weight with B−L = 0 and T3L = 0.
  - The smallest n for which V^⊗n contains the Majorana weight is 5 (three sextets for B−L, two bidoublets for T3R).
    For (0,0,0) it is 2.
  - So B(M) can carry Majorana or G_H data only through composites of the metric's own fibre fields, of degree ≥ 5 or
    ≥ 2 respectively. Identifying the precursor with such a composite makes Pati–Salam act on the metric's own fibre.
    That is the identified reading, excluded by `notes/missing_ingredients_2026-09-22/SYNTHESIS.md` §0 item 4 and
    §2.4. **S1 and S5 fail K-rep.**
  - The fibres are totally geodesic: the metric is block-diagonal with an x-independent vertical block. So
    B(Y_x) = 0, and **S2 fails K-rep trivially.**
- **(b) Spinorial Gauss formula (S5).**
  - The zeroth-order term of the restricted Dirac operator is Clifford multiplication by the mean-curvature vector.
    That is a grade-1 element Γ(H_mc) with H_mc ∈ V.
  - Grade-1 operators change (B−L, T3R, T3L) by V-weights only, so their matrix element from ν^c to its Majorana
    partner is zero. The smallest Clifford grade with a non-zero element is 5 (the 126).
  - For a Lorentz-invariant section, H_mc lies on the conformal direction (26 Sep, E9). That gives the
    conformal-direction bidoublet (m_u = m_d).
- **(c) Umbilicity (S1 in a Lorentz-invariant vacuum; X1).**
  - In a Lorentz-invariant configuration each shape operator A_ξ on TX commutes with so(1,3), which acts irreducibly on
    ℝ⁴. By Schur, A_ξ = a_ξ·1. Then σ₂(A_ξ) = 6a_ξ² and B = 12 Σ_α ε_α a_α²: B carries no spectral information about
    any internal field.
  - For S1 in the natural geometries, the section's II is a constant tensor fixed by homogeneity. The O'Neill A-term
    vanishes at the section because the curvature lies in the isotropy algebra. The non-metricity of an independent
    connection vanishes in a Lorentz-invariant vacuum, since there is no invariant rank-3 tensor. So B does not depend
    on H.
  - For X1 with horizontal block f(H)g, a_α = −½ ∂_α ln f and B = (d(d−1)/4)|∇_W ln f|², which is 3|∇_W ln f|² at
    d = 4.
  - With the spectral action's own R-coefficient f = 1 − a·t (a₂ and a₄ order: a coupling of R to tr D_F², which
    involves H only through t), B depends on H only through t. It is shape-blind.
  - A q-dependence needs an a₆-type coupling f ⊃ −b′·q. The leading q-coefficient of the energy c·B is then 48c·a·b′,
    with the sign of a·b′. It is set by curvature couplings, not by the Gauss equation.
- **(d) Homogeneity (S4).**
  - W is flat, and dilations H ↦ λH map orbits to orbits and cones to themselves.
  - The induced metric scales by λ², so B = R_M scales as λ⁻². B is homogeneous of degree −2 in H, never of degree 4.
  - This holds for every orbit and every cone, the Veronese cone included. **S4 fails K-form.**
- **(e) Observer slices (S3).**
  - The rest-space shape operator is the extrinsic curvature K of Σ_n, with a timelike unit normal (ε = −1). So
    B = −[(tr K)² − tr K²] = −2σ₂(K). Its energy sign is anti-Li (positive shear energy).
  - Any map from K to the Majorana data orients the condensate by the observer frame. That is the identified reading,
    excluded by SYNTHESIS §2.4: a physical frame orienting the condensate has c₁ ~ 10⁻⁹–10⁻⁵, against
    |c₁₃| ≤ 10⁻¹⁵ from GW170817. **S3 fails K-scope** (and K-sign).
- **(f) Residue (recorded).**
  - t² − q = 2σ₂(G_H) = 2‖Λ²H‖², the squared norm of the rank-one (Veronese) equations Λ²H = 0.
  - For z ∈ ℂ⁸ with 4×2 reshaping Z, Reading A's sextet part of zzᵀ satisfies ‖S(zzᵀ)‖² = σ₂(ZZ†) = det(Z†Z). This is
    the squared norm of the product (Segre) equations.
  - So both vacuum-shape terms of eq:positive-potential are squared norms of the equations of the minimal orbit.
  - The (6,1,1) ⊂ V is the only V-valued part of Sym²(4̄,1,2), and ν^c is pure: its vector bilinear vanishes by
    weights.

### 0.5 Kill conditions and verdicts

The kill conditions:
- **K-rep.** B(M) can depend on H only through composites whose identification is the identified reading.
- **K-form.** B(M) is not a polynomial of degree 4 in H with construction-fixed coefficients.
- **K-scope.** The candidate needs the identified reading, or an input outside §0.2.
- **K-sign.** The q-coefficient of the energy c·B(M) is not negative.
- **K-size.** b ≤ 2c₄, in Reading A's normalization (eq:positive-potential and V_sp).

They are applied in this order, and the first kill decides.

The verdicts:
- **LEAD ALIVE:** some candidate passes all five.
- **LEAD CONDITIONAL:** some candidate passes K-rep, K-form, K-scope and K-sign, but its b is not fixed by the
  construction.
- **LEAD CLOSED:** every candidate S1–S5 is killed.
- **INCONCLUSIVE:** a control fails, or a candidate cannot be decided.

X1 cannot change the verdict, because it fails K-scope by definition. Its K-form and K-sign status are recorded.

### 0.6 Rules

1. **Freezing.** Nothing above the marker changes after freezing (sha256 of the prefix up to and including the marker
   text). `scripts/sgl_common.py` checks it at start-up.
2. **Files.** `scripts/sgl_common.py` and `scripts/sgl_tests.py`. Logs go to `results/sgl_tests_runN_output.txt`, one per
   run, with failed runs kept. The record is `results/sgl_tests.json`.
3. **Runtime.** CPython 3.12 (`…\codex-primary-runtime\dependencies\python\python.exe`) with `scripts/_deps`, and
   `PYTHONIOENCODING=utf-8`. Only numpy is used. No corpus engine is imported.
4. **Crash protection.** Each control and test runs in its own guarded block. A crash makes only that part
   INCONCLUSIVE.
5. **Reporting.** Every verdict states the numbers it rests on.
6. **Variants.** A variant outside §0.8 may be reported, but it cannot change a verdict.

### 0.7 Conventions

- **Curvature.** R(X,Y)Z = [∇_X,∇_Y]Z − ∇_[X,Y]Z, so the round sphere has positive scalar curvature (anchor in C1).
- **Gauss block.** As in §0.1, with contractions by the induced metric and by the ambient metric on normals.
- **Finite differences.** Central differences of metric functions with step 1e-4, and analytic Jacobians for
  embeddings.
- **Cl(10)_ℂ.** A Jordan–Wigner Fock basis with five oscillators b_k.
  - Γ_{2k−1} = b_k + b_k† and Γ_{2k} = i(b_k − b_k†).
  - H_k = b_k†b_k − ½, B−L = (2/3)(H₁+H₂+H₃), T3L = (H₄+H₅)/2, T3R = (H₄−H₅)/2.
  - The 16 is the even-occupation subspace.
  - Representation content does not depend on the real form, so Cl(10)_ℂ stands in for Cl(6,4) and Cl(7,7) in T1.
- **W.** Sym²(ℂ⁸) as ℝ⁷², with an orthonormal basis for Re tr(AB†). The combined index is (I,a) ↦ 2I + a, with I the
  colour–lepton index (0–3, lepton = 3) and a ∈ {↑, ↓} the SU(2)_R index.
- **S.** As in sec9: S_{Ia,Jb} = (H_{Ia,Jb} − H_{Ib,Ja})/2.

### 0.8 Controls and tests

**Controls** (all must pass before the verdict counts):
- **C1 Gauss identity.**
  - Random quadratic embeddings in random curved ambient metrics: (d, N) = (2,4) and (3,5) Riemannian, and a spacelike
    (3,4) and a spacelike (2,4) in Lorentzian ambients.
  - Pass if |R_M − (R_N^tan + B)| ≤ 1e-4 · max(1, |R_M|).
  - Plus the sphere anchor.
- **C2 Orbit routine.** Tolerance 1e-8 relative:
  - SO(3) on ℝ³: B = 2/r²;
  - SO(4) on ℝ⁴: 6/r²;
  - SU(2) on ℂ²: 6/r²;
  - U(1)² on ℂ² at (1,1): 0.
- **C3 Identities.** Relative tolerance 1e-10:
  - for 20 random H: t² − q = 2σ₂(G_H) = 2Σ|2×2 minors of H|²;
  - for 20 random z: ‖S(zzᵀ)‖² = σ₂(ZZ†) = det(Z†Z);
  - the S-projection of W has complex rank 6.
- **C4 Schur.** The commutant of so(1,3) in gl(4) has dimension 1.
- **C5 Clifford.**
  - {Γ_a, Γ_b} = 2δ_ab.
  - The even subspace carries the weights of (4,2,1) ⊕ (4̄,1,2), each with multiplicity one.
  - Y = (B−L)/2 + T3R gives the charges of the 16.

**Tests:**
- **T1 (S1, S2, S5; K-rep).**
  - (i) The weights of V. The smallest n with the Majorana weight in V^⊗n (expected 5), and with (0,0,0) (expected 2).
    V has no weight with (B−L, T3L) = (0, 0).
  - (ii) In Cl(10), ν^c = |1,1,1,0,1⟩, and its Majorana partner is the state of weight (−1, +½, 0).
    - Every grade-1 Clifford element has zero matrix element between them.
    - The smallest grade with a non-zero element is found by enumerating all Clifford monomials of grades 1–5
      (expected 5).
    - The ad-charges of the grade-1 span equal the V weights.
  - (iii) S2: at a random point, the fibre Christoffels Γ^μ_{mn} of the tautological metric on Met(ℝ²) vanish, so
    II(Y_x) = 0.
  - If (i)–(iii) come out as expected, S1, S2 and S5 are KILLED at K-rep.
- **T2 (S1 in a Lorentz-invariant vacuum; X1; umbilicity).**
  - (i) C4.
  - (ii) For random warped metrics f(y)g₀ ⊕ G_W(y) on ℝ⁴ × ℝ³, with g₀ Euclidean and with g₀ Lorentzian, the constant
    section has B = 3|∇ ln f|²_{G_W} (finite differences; relative tolerance 1e-5).
  - (iii) On W with f = 1 − a·t, |∇_W t|² = 4t for random H. So B is equal on fixed-t shells: the spread over 200
    random shapes is ≤ 1e-12 relative.
  - (iv) Recorded. With f = 1 − a·t − b′·q, |a| = 0.1, |b′| = 0.01 and t = 1: for the four sign combinations, the sign
    of E(rank one) − E(uniform) for the energy E = 3|∇_W ln f|². Expected: the sign of a·b′.
  - S1 is killed at K-rep by T1. T2 records why no Lorentz-invariant alternative helps. X1 is recorded as shape-blind
    at the a₄ order.
- **T3 (S4; K-form).**
  - Orbits of U(8) and of U(4)⊗U(2)_R, and the cones over them (adding the dilation generator), at t = 1, through:
    - the rank-one product z = e_{(3,↑)};
    - the rank-one entangled z = (e_{(0,↑)} + e_{(1,↓)})/√2;
    - near rank one, √(1−ε²) z₁z₁ᵀ + ε z₂z₂ᵀ with z₁ = e_{(3,↑)}, z₂ = e_{(3,↓)} and ε ∈ {0.3, 0.1, 0.03, 0.01};
    - rank two, (z₁z₁ᵀ + z₂z₂ᵀ)/√2;
    - uniform, 1₈/√8;
    - a random generic point.
  - Compute B and the orbit dimension at each point.
  - Homogeneity: B(2H) = B(H)/4 to 1e-8 relative at every point. If homogeneity holds, S4 is KILLED at K-form.
  - Recorded: the ε-dependence of B near rank one (fitted exponent), and which shape minimizes c·B at t = 1.
- **T4 (S3; K-sign).**
  - De Sitter in flat slicing, −dτ² + e^{2𝓗τ}dx⃗², sliced at τ = 0.
  - Expected: B = −[(tr K)² − tr K²] = −6𝓗², with R_M = 0 and R_N^tan = 6𝓗² (relative tolerance 1e-5).
  - S3 is KILLED at K-scope by SYNTHESIS §2.4, with K-sign confirmed by T4.
- **T5 (residue; recorded).** C3's identities. The V-valued part of Sym²(4̄,1,2) is the (6,1,1), and the S-projection
  has rank 6 (C3).

### 0.9 Stated priors (before any computation)

| item | prior |
|---|---|
| Controls C1–C5 pass | 92 % |
| T1 as expected (n_min = 5 and 2; minimal grade 5; fibres geodesic) | 95 % |
| T2 (ii)–(iii) as expected | 95 % |
| T2 (iv): sign(E(rank one) − E(uniform)) = sign(a·b′) in all four cases | 85 % |
| T3 homogeneity holds | 98 % |
| T3 recorded: B diverges like ε⁻² near rank one | 55 % |
| T4 as expected | 95 % |
| Verdict: LEAD CLOSED / CONDITIONAL / ALIVE / INCONCLUSIVE | 88 / 4 / 1 / 7 % |

### 0.10 What the outcomes mean

- **LEAD CLOSED.**
  - The Gauss equation cannot supply Li's sign in this construction. Every submanifold with a second fundamental form
    has V-valued normal data. V carries neither the Majorana charges nor a G_H-type weight below degrees 5 and 2.
    Lorentz invariance makes spacetime shape operators umbilic. Internal orbits and cones give degree −2.
  - The σ₂ observation stays an algebraic identity: the Li term is 2κ‖Λ²H‖², the squared violation of the rank-one
    equations. So "a positive σ₂ term" is the same as "a positive coefficient on the squared violation of D5".
  - D5 remains the declared one-bit input. The note's §6 is updated to point here.
  - A future geometric derivation of the Li sign needs an object whose normal data carry B−L = ±2. That would be an
    extension of the construction, not the metric bundle.
- **LEAD CONDITIONAL.** The surviving candidate is described. Its free coefficient becomes a declared input with a
  geometric reading, not a derivation.
- **LEAD ALIVE.** The candidate and its ratio b/(2c₄) are reported. A separate protocol re-derives them independently
  before anything else is changed.
- **INCONCLUSIVE.** The failing control or candidate is named and fixed in a rerun protocol.

(Results follow below; nothing above this line was edited after the run.)

## Results (appended 27 September 2026, after the run)

### Files, hashes and deviations

- **Scripts** (sha256 as logged; the files on disk still match):
  - `scripts/sgl_common.py` (`8a86da9f…`): start-up. It checks the prefix `0d80a322…10f5`, and the run logged PASS.
  - `scripts/sgl_tests.py` (`e891fd33…`): C1–C5 and T1–T5, each in its own guarded block.
- **Log:** `results/sgl_tests_run1_output.txt` (one run, 49 s, no crashes).
- **Record:** `results/sgl_tests.json`.
- **Runtime:** CPython 3.12.14, numpy 2.5.3. No corpus engine is imported.
- **Deviation (one).** In T1(iii), Met(ℝ²) at λ = −1/2 is degenerate (λ = −1/n), so it was run at λ = −0.3, and the
  physical Met(ℝ⁴) at λ = −1/2 was added. Both give Γ^μ_{mn} = 0 exactly. The S2 verdict does not depend on the choice.
- **Variant (after the run; not verdict-bearing).** Generic U(n)-orbits for n = 2, 3, 4, 8, in
  `scripts/sgl_variant_generic_orbits.py` (`7f42c297…`), with log `results/sgl_variant_generic_orbits_run1_output.txt`.
  It was first run inline; the saved file reproduces that output exactly.

### Controls (all pass)

| control | result |
|---|---|
| C1 Gauss identity | sphere anchor R = 0.49999999. The residuals \|R_M − (R_N^tan + B)\| are 2.2e-8, 3.1e-8, 3.8e-8 and 1.3e-8 for the (2,4) and (3,5) Riemannian and the (3,4) and (2,4) spacelike-in-Lorentzian cases. The reversed sign of Austermann's eq. (6) misses by 0.38, 0.37, 0.57 and 3.90. |
| C2 orbit routine | SO(3): 0.6920415225 = 2/r²; SO(4) and SU(2): 2.0761245675 = 6/r²; U(1)²: 0 |
| C3 identities | Cauchy–Binet to 8.8e-16; ‖S(zzᵀ)‖² = σ₂(ZZ†) = det(Z†Z) to 2.4e-16; S-projection rank 6 |
| C4 Schur | commutant of so(1,3) on ℝ⁴ has dimension 1 |
| C5 Clifford | Clifford relations exact; the even subspace is (4,2,1) ⊕ (4̄,1,2) with sixteen distinct weights; Y reproduces one family plus ν^c |

### Verdict: **LEAD CLOSED**

Every natural candidate is killed at the first applicable condition of §0.5.

| candidate | kill | numbers |
|---|---|---|
| S1 metric sections | K-rep | V has no weight with (B−L, T3L) = (0, 0). The Majorana weight first appears in V^⊗5, the zero weight in V^⊗2. The ad-charges of the grade-1 Clifford span are exactly the six V weights. |
| S2 fibres | K-rep (II = 0) | fibre Christoffels Γ^μ_{mn} = 0 exactly (Met(ℝ⁴) at λ = −1/2; Met(ℝ²) at λ = −0.3) |
| S3 observer slices | K-scope (SYNTHESIS §2.4) | K-sign confirmed: de Sitter slice, R_M = 0, R_N^tan = 2.94000002 = 6𝓗², B = −2.94000002 = −6𝓗² (anti-Li) |
| S4 orbits and cones in W | K-form | B(2H)/B(H) = 0.2500000000 at all 40 points (four families × ten points): degree −2 |
| S5 restricted Dirac operator | K-rep | grade-1 elements have zero ν^c → partner matrix element. By grade 1–5 the non-zero monomials number 0, 0, 0, 0, 32, so the minimal grade is 5. |

X1 (recorded, outside scope):
- (ii) The warped Gauss block is B = 3|∇ ln f|²_{G_W}: 4.10328515 against 4.10328515 (Euclidean g₀), and 8.05999064
  against 8.05999059 (Lorentzian g₀).
- (iii) With f = 1 − a·t, B is identical on the t = 1 shell (relative spread 1.1e-15 over 200 shapes): shape-blind.

K-size is not reached, since no candidate survives.

### Recorded items

- **T2(iv): the q-sign follows the curvature couplings.** With f = 1 − a·t − b′·q, E(rank one) − E(uniform) is:
  - +0.0621 for (a, b′) = (+0.1, +0.01);
  - −0.0477 for (+0.1, −0.01);
  - −0.0299 for (−0.1, +0.01);
  - +0.0363 for (−0.1, −0.01).

  So the sign is sign(a·b′) in all four cases (prior 85 %). Whether X1 favours rank one is decided by the a₄ and a₆
  curvature couplings, not by the Gauss equation.
- **T3: what the field-space geometry prefers.** All values at t = 1.

  | family | rank one (product) | rank one (entangled) | rank two | uniform | generic | near rank one, ε = 0.3 → 0.01 |
  |---|---|---|---|---|---|---|
  | U(8) orbit | +98 (dim 15) | +98 | +314 (27) | +560 (36) | **0** (64) | 879 → 720 072, \|B\| ~ ε^−1.98 |
  | U(8) cone | −112 | −112 | −388 | −700 | **−4032** | offset −756 from the orbit, same divergence |
  | U(4)×U(2)_R orbit | +20 (9) | +47 (12) | +20 (9) | +38 (12) | +50.47 (19) | +18 at every ε (dim 10) |
  | U(4)×U(2)_R cone | −52 | −85 | −52 | −94 | **−291.53** | −72 at every ε |

  - Every cone value equals the orbit value minus k(k−1) (98 − 210 = −112, 560 − 1260 = −700, 0 − 4032 = −4032),
    which is the cone formula. This is an internal consistency check of the orbit routine.
  - For every family the minimum of B at fixed t is a generic shape, never rank one. An energy +c·B therefore
    favours the spread; S4 would also fail K-sign.
  - U(8) orbits diverge like ε⁻² on the approach to rank one (prior 55 %: yes for U(8)). The gauge-group path tested
    shows no divergence.
- **Variant: principal U(n)-orbits are scalar-flat.**
  - For n = 2, 3, 4, 8 and every random generic point tested (18 points), |H|² = |II|² to machine precision, so
    B = 0 exactly, with |H|² between 16 and 42 000.
  - The identity was found by the frozen run and confirmed by the variant. It was not pre-registered, and its
    explanation was not pursued.
- **T5: the residue.** The rank-one product vacuum has t² − q = 0 and ‖S‖² = 0. The rank-one entangled line has
  t² − q = 0 and ‖S‖² = 0.25. So the two declared terms enforce rank one and product separately, as eq:eft-vacuum
  uses them.

### What the result means (§0.10, case LEAD CLOSED)

- **The Gauss equation cannot supply Li's sign in this construction.** The three mechanisms bound every Gauss-type
  realisation:
  - the metric bundle's normal data carry no B−L = ±2 and no G_H-type weight below degrees 5 and 2 (S1, S2, S5);
  - spacetime-type submanifolds are umbilic by Lorentz invariance, so they are shape-blind (S1 in any
    Lorentz-invariant vacuum, and X1);
  - internal submanifolds of the flat field space give degree −2, and they favour generic orbits anyway (S4).
- **The σ₂ observation stays an identity.** Reading A's Li term is 2κ‖Λ²H‖², the squared violation of the rank-one
  (Veronese) equations. The sextet term is the squared violation of the product (Segre) equations. "A positive σ₂
  term" is therefore the same thing as "a positive coefficient on the squared violation of D5". The Gauss equation
  would have been a geometric reason for that coefficient's sign. It is not available, so D5 stays the declared
  one-bit input.
- **Where a derivation would have to come from** [I]. It would need an internal submanifold of a *curved* field
  space, with its own length scale, whose second fundamental form carries the (10,1,3). That is new geometry, outside
  the metric bundle.
- **Byproduct.** The Gauss sign correction of 26 Sep is now confirmed on generic curved embeddings, Riemannian and
  Lorentzian (C1): the reversed sign misses by 0.37–3.9 in every case.

### Stated priors against outcomes

| item | prior | outcome |
|---|---|---|
| Controls C1–C5 pass | 92 % | pass |
| T1 as expected | 95 % | as expected |
| T2 (ii)–(iii) as expected | 95 % | as expected |
| T2 (iv) sign rule | 85 % | holds in all four cases |
| T3 homogeneity | 98 % | holds at all 40 points |
| T3 recorded: ε⁻² divergence | 55 % | yes for U(8) orbits (exponent −1.98); none along the gauge-group path |
| T4 as expected | 95 % | as expected |
| Verdict CLOSED / CONDITIONAL / ALIVE / INCONCLUSIVE | 88 / 4 / 1 / 7 % | **CLOSED** |

## Erratum (30 October 2026, spectral-action audit; not part of the frozen protocol or of the run)

Source: `notes/spectral_action_audit_2026-10-30/NOTE.md` §3 (its DRIFT list of note lines), confirmed by a verifier.
No verdict, label or grade changes. Appended below everything else; the bytes above are unchanged.

- **Scope of the Schur-convexity sentence (l.30–31).** "Every single-trace functional is a separable sum over the
  spectrum of D_F, and Schur-convexity follows" holds for a positive cutoff in flat space with constant fields
  (`prop:schur`); on curved or compact backgrounds it is proved for completely monotone cutoffs. A separable sum
  Σ g(λ) is Schur-convex only when g is convex, and a positive non-monotone cutoff on a circle at LΛ = 2–4 breaks
  it. The motivation for testing a Gauss block, a non-separable term, is unaffected.
