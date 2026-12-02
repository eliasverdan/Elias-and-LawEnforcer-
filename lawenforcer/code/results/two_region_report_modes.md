# Two-region boundary calculation: report of agent `modes`

Role: the exact per-mode engine, the M → ∞ limit, and the gauge form factor T3.

Status: IN PROGRESS (sections 1–3 written; tables in sections 2–5 are filled in as the runs finish).

- Protocol: `RESULTS_2026-09-23_two_region_boundary.md` (frozen; not edited).
- Library: `scripts/two_region_modes_lib.py` (defines only). It exports:
  - the C2 reference `h_mode`, `W_mode`, `h_inf_mode`, `W_inf_mode`;
  - the general-matrix exact engine `interface_moments` and the bag engine;
  - the PS generators.
- Labels: [C] computed, [P] proved (the derivation is given here), [I] inference, [S] speculation.
- Units: the fixed norm is N = Tr D_in² = 2 throughout, so a rank-one inside Majorana mode has |h| = 1. Λ = 1/√t.
- W_1D denotes the 1D interface moment summed over the 32 finite modes. Per unit area the 4D term is
  Λ³ (4π)^(−3/2) · 2 · W_1D.

---

## 1. The exact per-mode interface trace (C2 reference)

### 1.1 Spinor multiplicity [P]

- In 4D Euclidean signature the normal Clifford pair (γⁿ, γ5) generates a Cl(2) ≅ M₂(ℂ).
- The tangential γ^a (a = 1, 2, 3) anticommute with both. The tangential curvature terms γ^{ab} lie in the
  commutant of Cl(γⁿ, γ5). So ℂ⁴ = ℂ²(tangential 3D spinor) ⊗ ℂ²(1D module, γⁿ → σ_x, γ5 → σ_y).
- For constant tangential fields, D² = D₃² ⊗ 1 + 1 ⊗ D₁², with the two pieces commuting.
- Hence the interface term per unit area is (4πt)^(−3/2) · **2** · I(t). The 2 is tr_{3D spinor} 1.

### 1.2 Derivation [P]

Take one mode: D = −iσ_x ∂_x + σ_y m(x), with m = m₁ for x < 0 and m₂ for x > 0.

- Then D² = −∂² + m(x)² + σ_z m′(x) = H₊ ⊕ H₋, with H_± = −∂² + m(x)² ± g δ(x) and g = m₂ − m₁.
- **Jost construction at z = −s.** Set κ_j = √(m_j² + s). The solution decaying to the left is e^{κ₁x}; the one
  decaying to the right is e^{−κ₂x}. The Wronskian in sector ± is W_± = κ₁ + κ₂ ± g (bound state iff W_± = 0).
- The diagonal Green's function minus the half-and-half uniform reference, integrated over the line, is
  ΔG_± = [(κ₁ − κ₂ ∓ g)/(4κ₁²) + (κ₂ − κ₁ ∓ g)/(4κ₂²)]/W_± = ∂_s log[W_± / (2√(κ₁κ₂))].
  (I checked this against the textbook δ-potential formula at m₁ = m₂.)
- **Sum of the two sectors (resolvent).** Using κ₁² − κ₂² = −g(m₁ + m₂):

  R(s) = ∂_s log[(κ₁+κ₂+g)(κ₁+κ₂−g)/(κ₁κ₂)] = (s − m₁m₂)(κ₁κ₂ − s − m₁m₂) / (2 s κ₁² κ₂²).

- **Heat trace (inverse Laplace).**

  I(t; m₁, m₂) = ½[1 − e^{−t m₁²} − e^{−t m₂²} + φ(t)] − (m₁m₂/2) ∫₀ᵗ φ(τ) dτ,
  φ(τ) = e^{−(m₁²+m₂²)τ/2} I₀((m₂²−m₁²)τ/2).

- **Spectral measure,** with (a, b) = (min, max)(m₁², m₂²):

  ρ(E) = ½(1 − sgn m₁m₂) δ(E) − ½δ(E − m₁²) − ½δ(E − m₂²) + (E + m₁m₂)/(2πE√((E−a)(b−E))) on (a, b).

- **General cutoff.** For any f, W_f per mode = ∫ρ(E) B_f(E/Λ²) dE, with B_f(e) = Γ(3/2)⁻¹ ∫₀^∞ u^{1/2} f(u+e) du
  (the tangential momentum integral). For the heat kernel B = e^{−e}. The smooth step used is the stage-3 one,
  f(x) = 1/(1 + e^{(x−1)/0.1}).

### 1.3 Properties [P]

- I ≡ 0 for m₁ = m₂ (C3).
- I is symmetric under m₁ ↔ m₂ (parity) and under (m₁, m₂) → (−m₁, −m₂) (conjugation by σ_x).
- Small t: I = (t/4)(m₂ − m₁)² + O(t²). The ±gδ terms cancel between the sectors, so there is no √t term.
- Large t: I → ½(1 − sgn m₁m₂). This is the Jackiw–Rebbi zero mode, present iff m₁m₂ < 0.
- Above both thresholds (E > b) the interface carries no continuum spectral weight: the phase shifts of the
  two σ_z sectors cancel.
- The relative sign of m₁ and m₂ is physical: it is the per-mode Josephson/Andreev datum.
- **Outer boundary condition.** The protocol's box extraction on [−L, L] equals this L = ∞ result only if the outer
  boundary condition is parity-symmetric. Otherwise it picks up ½[b_l(m₁) − b_r(m₁) + b_r(m₂) − b_l(m₂)].

### 1.4 Verification [C] (`scripts/two_region_modes_verify.py`, log `results/two_region_modes_verify_run2_output.txt`)

- **Independent discretisation.** A two-element p-version Legendre–Galerkin for the first-order form ‖Dψ‖²:
  - ψ is continuous at 0, so the δ-terms are not put in by hand;
  - outer chiral-bag conditions are parity-symmetric;
  - the mesh is identical for the step and both references.
- **Heat kernel** (9 mode pairs, including two Jackiw–Rebbi steps, m₂ = 10 and a no-step case; t = 0.3, 1, 3):
  - closed form, spectral-measure quadrature and Galerkin at (L, N_p) = (8, 140) and (12, 200) agree;
  - worst relative deviation ≤ 2.2e-7, typically 1e-9;
  - L = 8 and L = 12 agree to 1e-9.
- **Smooth step.**
  - Box engines converge in L only when L ≫ 2k t/(π · 0.1). At L = 8–12 they are off by up to 80% (run1, kept),
    so the step Galerkin uses L = 60 and 100 (N_p = 190, 310).
  - Agreement with the exact measure is ≤ 1e-7.
  - Spectral measure versus the independent complex-s resolvent contour: max |Δ| is printed in the log.
  - **Warning to box-based engines:** the smooth-step cutoff needs L ≳ 60 at t = 3.
- **Two further checks** are in the M = ∞ discussion of section 3:
  - M → ∞ convergence per mode: M(I_M − I_∞) → e^{−tλ²}/(2√(πt)), to 5 digits, both signs of λ (minf run1, sec. 1);
  - numerical failures at M = 3e4 in verify run1 (scipy `ive` overflow) are fixed in the library; run1 is kept.

**C2: PASS** (criterion 1e-4 relative; achieved about 1e-8, and the 1e-6 target is met).

### 1.5 General-matrix exact engine (used for everything non-commuting) [P + C]

The per-mode formula generalises to arbitrary Hermitian D₁, D₂ (n × n) by a Krein / Dirichlet-decoupling
identity:
- Decouple at x = 0 with a Dirichlet condition. For Dirichlet the left and right half-lines have mirror spectra, so
  the half-and-half references cancel.
- The Dirichlet-to-Neumann maps are K_j = √(D_j² + s).
- The result is

  log det_rel(s) = log det(K₁ + K₂ + Δ) + log det(K₁ + K₂ − Δ) − log det K₁ − log det K₂,  Δ = D₂ − D₁.

- An operator-valued version, needed for T3, comes from the ε-derivative of D_j² → D_j² + εQ (Daleckii–Krein).
- Moments ∫ρ B are evaluated on a hairpin contour inside the analyticity strip of B.

Checks:
- per mode it reduces to 1.2 (agreement 1e-13);
- against Galerkin on three random non-commuting 3 × 3 pairs (heat and step), and on a Q-weighted trace
  (verify run2);
- against the 32-dim commuting reduction to 4e-14 (commuting run2, sec. 1).

This is the same construction as the `xcheck` agent's engine, written independently.

---

## 2. The M → ∞ limit: the induced boundary condition [P]

### 2.1 Derivation

- Take the outside to be x > 0 with mass M P, P Hermitian, Γ-odd and J-real, invertible on the sector it gaps.
- The decaying outside solutions are ψ ≈ e^{−M|P|x}u, with (−iσ_x)(−M|P|)u + σ_y MPu = O(1). This gives
  |P|u = −σ_z P u.
- Continuity at 0 therefore imposes the local bag condition

  **ψ(0⁻) ∈ {σ_z ⊗ sign P = −1}.**

- In the stage-3/referee orientation (region x > 0, χ = −σ_z ⊗ χ_F) this is the chiral bag with χ_F = −sign P.
  - For the Γ-even choice P = 1 it is the stage-3 bag.
  - For the physical Γ-odd P, sign P anticommutes with γ_F, so the condition mixes chiralities (P_b: L ± R) or
    particle with antiparticle (P_a: an Andreev-type condition).
  - It is J-compatible, because sign P commutes with J_F.
- The same limit follows from the exact determinant. As M → ∞:
  - in the σ_z = + sector, K₁+K₂+Δ → 2M|P|Π₊ ⊕ Π₋(K − D_in)Π₋;
  - in the σ_z = − sector, K₁+K₂−Δ → 2M|P|Π₋ ⊕ Π₊(K + D_in)Π₊.
  - Hence

    R_∞(s) = ∂_s log[ det(Π₊(K + D_in)Π₊) · det(Π₋(K − D_in)Π₋) / det K ],  K = √(D_in² + s),

    with Π_± the spectral projectors of P.
  - O1 and O2 have the same limit: the O(1) shift D_in on the P-range enters only through a Schur complement,
    at O(1/M).

### 2.2 Per mode (commuting: D_in = λ, P = p = ±1) [P, C]

- The limit is I_∞ = ½[erfc(pλ√t) − e^{−tλ²}]. The approach is I_M = I_∞ + e^{−tλ²}/(2M√(πt)) + O(M⁻²).
- The coefficient was checked to 5 digits (minf run1, sec. 1). O1 − O2 = O(M⁻²).
- The 1/M term is Schur-convex. It is a positive "massless-mode penalty" that at M = 10 still dominates the
  absolute values; for example it contributes about 8.5/M for P_b at the SM vacuum.

### 2.3 Comparison with the stage-3 chiral bag (C1) [P, C]

- P = 1 (Γ-even) gives det(K + D)/det K. For a ±λ pair this is ∂_s log(s/(s + λ²)), i.e. **1 − e^{−tλ²}**.
- C1 is therefore a special case of the limit formula. Numerically it reproduces the referee's 0.136706, 0.387374,
  0.770075 (λ = 0.7) and 0.490844, 0.894601, 0.998829 (λ = 1.5) exactly.
- The same bag engine, with P = ∓χ_F, reproduces the referee's mixed-chirality doublet coefficients:
  - χ_F = 1: up 2te^{−t}, down 2t (exact);
  - χ_F = χ₋: up −0.1137, −0.8672, −3.2201 against the referee's least-squares fit −0.1137, −0.8668, −3.2128.
    The difference is the referee's fit truncation, of the size already visible in his χ_F = 1 entry (0.3044 vs the
    exact 0.2987 at t = 3).
- **C1: PASS.**
- For a Γ-odd P and a commuting pair (λ, p), (−λ, −p), the limit is

  (1 − e^{−tλ²}) − erf(pλ√t) = [chiral-bag term] + [odd Josephson term].

  The odd term is −(2/√π)√t pλ + O(λ³) at small λ. Summed over modes it is a **linear coupling
  −(2/√π)√t Re Tr(H_in V_out†)** between the inside and outside condensates: an alignment term that is absent
  from the doubled-space bag.

### 2.4 Is the physical limit Schur-concave?

- **P_a (and P_a(U)): no.** [P at small scale, C at t ∈ {0.3, 1, 3}]
  - For real H, W_∞ = Σ_k [1 − e^{−th_k²} − erf(√t h_k)].
  - At fixed norm the odd term dominates at small √t‖H‖. By Cauchy–Schwarz it is minimised by H ∝ +1₈, the
    outside's own condensate: vacuum transfer.
  - On the cone Tr H₀ = r² is constant, so the next term decides. W_∞ = const + (2/(3√π))t^{3/2}r⁶(1 − 3δ′) − 2t²r⁸(…),
    with δ′ = c²s² = δ/r⁴. Spreading is favoured iff √t r² < 1/√π ≈ 0.56, i.e. whenever the Majorana mass is below
    about 0.56 Λ, which is the physical regime.
- **P_b: yes on the Takagi spectrum, but orientation-blind.** [P]
  - Because P_b = D_E(1₂, 0), Π_± are (L ± R)/√2. The compressions are
    Π_±(K ± D_in)Π_± = ½(√s + √(D_R² + s) ± D_R).
  - Their product per eigenvalue pair collapses to ½√s(√s + κ). Exactly:

    **W_∞^{P_b}(H) = Σ_k 2·I(t; 0, σ_k) = Σ_k [e^{−x_k/2} I₀(x_k/2) − e^{−x_k}],  x_k = tσ_k²,**

    where σ_k are the Takagi (singular) values of H. Each Majorana mode sees the infinite bidoublet wall as a
    step to a massless phase.
  - g(x) = e^{−x/2}I₀(x/2) − e^{−x} = x/2 − (5/16)x² + … is concave for x < 3.807 and convex beyond.
  - So W_∞^{P_b} is Schur-concave in (σ_k²) whenever tσ_max² < 3.8. That is the stage-3 mirror sign, but W depends
    on the Takagi values only: product and entangled lines of equal spectrum tie (see 3.1).
  - Checked: the bag engine against the closed form on seven rank-one lines and two random full-rank H, agreement
    ≤ 1.5e-15 (minf run1, sec. 3).
- **P_c:** see section 4.

---

## 3. The decisive structural result: every listed outside is flavour-blind [P + C]

### 3.1 Theorem

- Let U ∈ U(8) act on H_F as 𝒰 = (U on the eight L slots) ⊕ (U on the eight R slots) on particles, and Ū on
  antiparticles. Here (colour i, weak a) on L is identified with the same label on R through the bidoublet unit.
- 𝒰 commutes with J_F and γ_F, and is x-independent. It maps D_E(0, H) ↦ D_E(0, U H Uᵀ).
- The symmetry groups of the listed outsides are:
  - P_b: fixed by all of U(8) (it needs only U_L = U_R);
  - P_a and P_c: fixed by O(8);
  - P_a(U₀): fixed by U₀ O(8) U₀†.
- Therefore W(UHUᵀ) = W(H) for U in the respective group. This holds at every M, in O1 and O2, and for every
  cutoff (it is a unitary conjugation of the whole two-region operator).
- Neither O(8) nor U(8) preserves the Segre variety of ℂ⁴ ⊗ ℂ² (its stabiliser in U(8) is U(4) × U(2)).
  - O(8) is transitive on real unit vectors, so the SM line ν_Rν_Rᵀ ties with every real entangled line
    (for P_a and P_c).
  - U(8) is transitive on all unit vectors, so for P_b every rank-one line ties, with any Schmidt coefficients and
    phases.
- The protocol's "stabiliser SU(4) × SU(2)_diag" of P_b understates the symmetry of the problem. W is a trace, and
  the listed P are all built from identity matrices on ℂ⁸, so the problem cannot see the colour ⊗ weak tensor
  structure at all.

### 3.2 Numerical confirmation (`scripts/two_region_modes_symmetry.py`, log `results/two_region_modes_symmetry_run1_output.txt`)

- Algebra: |𝒰P𝒰† − P| ≤ 8e-16 for all P under O(8) and for P_b under U(8); for P_a and P_c under U(8) it is 1.2.
- Exact engine, random complex H, M = 10 (O1), M = 30 (O2) and M = ∞, heat and step:
  - W(VHVᵀ) − W(H) ≤ 5e-14 for the symmetries;
  - 1e-3 to 4e-2 for the non-symmetries (control).
- SM line against entangled lines, t = 1: the product ν_R, the real entangled (ν_R + d_R⁰)/√2 and a 4-term real
  entangled vector give identical W to 10 digits for P_a, P_b and P_c, at M = 10 and M = ∞, for heat and step.
- P_b finite-M product minus entangled (real and complex), M = 3 … 100, O1 and O2, both cutoffs: |Δ| ≤ 4e-13
  (minf run1, sec. 3).

### 3.3 Consequences

- **T2 FAIL for every physical P** (P_a, P_a(U), P_b, P_c), at every M and for both cutoffs. Product never beats
  entangled at equal spectrum; they tie exactly.
- For P_a, P_a(U) and P_c the winner is moreover determined by P:
  - the real (P-aligned) phase wins, as in the Josephson scan;
  - for P_a(U) the minimiser is transported by U;
  - that is vacuum transfer.
- T1 on the linear arena also fails in the strict sense: the minimiser set is a union of symmetry orbits, so it is
  never exclusively Segre.

[I] This is the precise form of the orchestrator's "vacuum transfer" prior. The wall can supply a rank preference
(P_b is Schur-concave in the Takagi values), but no outside of this list can supply the product (maximal-commutant,
24 vs 13) preference. That preference is exactly the D5 premise of `ADDENDUM_2026-09-23b_D5.md`.

---

## 4. T1 / T2 per outside phase

### 4.1 P_a: commuting sector exact, complex sector by spot checks

**The commuting reduction** (`scripts/two_region_modes_commuting.py`, log `results/two_region_modes_commuting_run2_output.txt`).
- [D_E(0,H), P_a] = 0 iff H is real symmetric. Joint modes (Tv, ±Tv)/√2 have (m_in, m_out) = (h, h+M) in O1 and
  (h, M) in O2; the L sector contributes 0.
- W_1D = Σ_k 2 I(h_k, ·) over the eigenvalues h_k of H. It agrees with the 32-dim exact engine to 4e-14.

**Linear arena, real sector (sec. 6: exhaustive minimisation of the symmetric function of the 8 signed
eigenvalues).**
- For every (cutoff, M ∈ {3, 10, 30, ∞}, O1/O2, t) the minimiser is **all eight eigenvalues equal and positive,
  H ∝ +1₈**. That is the outside's own condensate.
- Examples (heat, t = 1):

  | M | W(+1₈) | W(ν_Rν_R) | W(−ν_Rν_R) | W(−1₈) |
  |---|---|---|---|---|
  | 10 (O1) | −1.731 | +0.205 | +1.893 | +4.410 |
  | ∞ | −2.123 | −0.211 | +1.475 | +4.003 |

- **T1 (linear arena) FAIL.** The minimum is a full-rank configuration determined by P: vacuum transfer.

**Complex sector (exact engine, spot checks).**
- Josephson scan W(e^{iα}ν_Rν_R), α = 0 … π (7 points), heat, t = 1:
  - M = 10: 0.205 → 1.893, monotone;
  - M = ∞: −0.211 → 1.475, monotone.
- Random complex X on the cone, M = 10, t = 1: W = 0.40–0.74 (heat) and 0.34–1.46 (step), against rank-one real
  values of 0.205 (heat) and 0.185 (step).
- So nothing complex found lies below the real aligned sector. This is not a proof over all of Sym²(ℂ⁸).

**Cone family**, H₀(θ) with eigenvalues r²(c², s², cs, −cs, 0⁴). Only ±H₀ commute.
- Lower branch = +H₀ (aligned) in every case.
- The minimum is at max spread (θ = π/4) at **t = 0.3** for every M and both cutoffs. It is at rank one for t = 1
  and 3 at M ≥ 10 and M = ∞. At M = 3, t = 1 it is also at spread.
- With the complex relative phase β of the y-term (sec. 4b), at M = 10, step, t = 1, β = π/4 the spread point
  (0.1809) lies below rank one (0.1848).
- Analytic reason, M = ∞ small-scale expansion [P]:
  - the Josephson term −erf is θ-independent at O(h) on the cone, since Tr H₀ = r²;
  - the O(h³) part of −erf favours spread and beats the Schur-concave O(h⁴) chiral-bag part iff √t r² < 1/√π ≈ 0.56;
  - with r = 1 the threshold is t ≈ 0.32, matching the numerics.
- **T1 (cone) FAIL** at t = 0.3, i.e. in the physical regime m_R ≪ Λ.

**T2 FAIL [P]** by the O(8) theorem of section 3 (numerically: product = real entangled to 10 digits).

### 4.2 P_a(U)

- Exact covariance: W_{P_a(U)}(UKUᵀ) = W_{P_a}(K), verified to 1e-9 (commuting run2, sec. 2).
- Hence the minimiser over the real-transported sector is U Uᵀ, the outside's condensate.
- The SM line under four random U (M = 10, O1, heat, t = 1) lies +0.065, +0.195, +0.527, +0.590 above the best
  rank-one line U e₆e₆ᵀ Uᵀ.
- **T2 FAIL:** the winner depends on U. **T1 and T3** are the P_a results, transported.

### 4.3 P_b

- **W depends only on the Takagi values σ_k of H**, at every M, in both variants, for every cutoff [P, section 3].
- W is exactly separable: W = Σ_k w_M(σ_k), with w_M the interface moment of a 4-state block
  (pL_k, pR_k, aL_k, aR_k) [P]. Checked against the 32-dim engine to 6e-14 (`two_region_modes_blocks.py`).
- At M = ∞ it has the closed form of section 2.4.
- **Cone:** the minimum is at rank one for every t ∈ {0.3, 1, 3}, M ∈ {10, 30, ∞}, heat and step (minf run1, sec. 3).
  At M = ∞, heat, the gaps W(π/4) − W(0) are 0.018, 0.151 and 0.640.
- **T1:**
  - cone: PASS;
  - linear arena: the minimiser is the whole rank-one set, see 4.5 (blocks run). The SM Segre square attains the
    minimum only together with every entangled rank-one line. Strict reading ("the minimum must be the square of a
    Segre vector"): FAIL. Lax reading ("is attained at"): PASS.
- **T2 FAIL [P]:** product − entangled = 0 to ≤ 4e-13 at M = 3 … 100 and exactly at M = ∞.

### 4.4 P_c

- Symmetry O(8) [P]. Real product and real entangled tie (−0.09036 at M = ∞, heat, t = 0.3).
- Complex lines are higher (Josephson): at M = ∞, heat, t = 0.3, i·ν_R gives +0.392 and the complex entangled line
  gives +0.125.
- **T2 FAIL [P].**
- Real-arena minimiser and cone: section 4.5.

(4.5: block minimisers and the P_b/P_c cones at finite M — being filled in.)

---

## 5. T3: the wall-localised tangential gauge kinetic coefficient

### 5.1 Formula [P for generators commuting with D_in and D_out; protocol prescription otherwise]

- **Factorisation.** For a generator T with [π(T), D_in] = [π(T), D_out] = 0, the cross term
  {γ^a(−i∂_a + A_aT), γ5 D_F} = γ^aγ5 A_a[T, D_F] vanishes. Hence D² = D₃(T)² + D₁², with commuting pieces.
  Here π(T) = T ⊕ (−T*) on particle ⊕ antiparticle.
- **The 3D factor.** For a 2-component 3D spinor of charge q in constant F, the a₂ coefficient is
  tr(E²/2 + Ω²/12) = q²F²/2 − q²F²/6 = **q²F²/3** (Landau-level check: 2qBt coth(qBt) = 2 + (2/3)(qBt)² + …).
  It is positive, i.e. healthy: the same sign as the bulk Yang–Mills term, whose 4D analogue (2/3)q²F² gives
  CCM's f₀/(24π²).
- **The wall term.** Per unit area,

  (1/3)(4π)^(−3/2) Λ⁻¹ · C_AB · F^A_ab F^B_ab,  C_AB = Tr_{H_F}[π(T_A)π(T_B) 𝓘_G],  𝓘_G = ∫ρ_op(E) G_f(E/Λ²) dE.

  - ρ_op is the operator-valued interface spectral measure.
  - G_f(e) = B_f″(e) = −Γ(1/2)⁻¹ ∫₀^∞ u^(−1/2) f′(u+e) du ≥ 0. For the heat kernel G = e^(−e), so 𝓘_G = the interface
    heat trace with the finite weight inserted.
  - For the smooth step, G_f is not monotone: it rises from 0.57 at e = 0 to 1.20 at e = 1 and then falls to 0.
- **Commuting case:** C_AA = Σ_j ⟨j|π(T_A)²|j⟩ 𝓘_j, with 𝓘_j the per-mode G-moment.
- **Broken generators** (by D_in or by P): the same trace is the protocol's prescription, i.e. Casimir weighting on
  the finite modes. It drops the [T, D_F] mass-mixing vertex, so it is not an exact wall F² coefficient. [I]

### 5.2 Positivity condition (precise)

- **No wall ghost ⟺ C_AB ⪰ 0 on the full PS algebra** (21 × 21 positive semidefinite), for each cutoff, M and t.
- **Per mode (heat, M = ∞):**
  - 𝓘_j = ½[erfc(p_jλ_j√t) − e^{−tλ_j²}];
  - this is < 0 for every massive mode aligned with the outside (p_jλ_j > 0, since erfc x < e^{−x²} for x > 0);
  - it is > 0 for anti-aligned modes (which carry the Jackiw–Rebbi zero mode);
  - it is 0 for massless-inside modes.
- **Hence, at M = ∞ (commuting, heat): C ⪰ 0 iff every generator acts on the anti-aligned massive modes at least as
  strongly (Casimir-weighted) as on the aligned ones.**
- The alignment that minimises W (section 2.4) is exactly the configuration that violates this condition.
- **Per Takagi mode for P_b at M = ∞:** 2𝓘 = ⟨G_f⟩_{arcsine on [0, tσ²]} − G_f(tσ²).
  - This is ≥ 0 for every σ iff G_f is non-increasing on average (true for the heat kernel).
  - It is negative for the smooth step when tσ² sits near the peak of G_f at e ≈ 1.
- **Finite M:** each massless-inside mode adds +e^0/(2M√(πt)). So unbroken generators, which act only on massless
  modes at the SM vacuum, are ≥ 0 at finite M and exactly 0 at M = ∞.

### 5.3 Results at the SM vacuum ν_Rν_R (N = 2)

Logs: `results/two_region_modes_T3_run1_output.txt`, `results/two_region_modes_T3exact_run1_output.txt`.

The algebra is split into three subspaces:
- E = stab(D_in) ∩ stab(P): the factorisation is exact;
- Uo = unbroken inside but broken by P (prescription);
- B = broken by the inside vacuum (prescription).

| P, phase | dims E/Uo/B | E (exact) | Uo | B: heat | B: smooth step |
|---|---|---|---|---|---|
| P_a, aligned (+, the W-preferred phase) | 6/6/9 | ≥ 0 (= 0 at M = ∞) | ≥ 0 | **< 0**: M = 10 (t = 0.3, 1: min −0.063, −0.075); M = 30 (all t); M = ∞ (all t: −0.189, −0.132, −0.022) | **< 0** at t = 1 (M = 10: −0.525; 30: −0.565; ∞: −0.585) and M = ∞, t = 0.3 |
| P_a, anti-aligned (−) | 6/6/9 | ≥ 0 | ≥ 0 | > 0 everywhere | **< 0** at t = 1 (M = 10: −0.139; 30: −0.181; ∞: −0.202), M = 30 and ∞ at t = 0.3 |
| P_b (either phase; U(8)-symmetric) | 9/3/9 | ≥ 0 (= 0 at ∞) | ≥ 0 | > 0 everywhere (M = ∞: min 0.031, 0.069, 0.079) | **< 0** at t = 1 (M = 10: −0.073; 30: −0.135; ∞: −0.167) and M = ∞, t = 0.3 (−0.042) |
| P_c, aligned (+) | 3/9/9 | > 0 (= 0 at ∞) | ≥ 0 | **< 0** at M = ∞, t = 0.3 (−0.057) | **< 0** at t = 1 (M = 10: −0.261; 30: −0.324; ∞: −0.356) and M = ∞, t = 0.3 |
| P_c, anti-aligned (−) | 3/9/9 | > 0 | ≥ 0 | > 0 | **< 0** at M = 30, t = 1 (−0.041), M = ∞, t = 0.3, 1 (−0.049, −0.082) |

Checks:
- analytic: at M = ∞ (P_a, aligned, heat) C(leptoquark) = ½ · ½[erfc(√t) − e^{−t}] = −0.075560, −0.052645,
  −0.008870, equal to the engine;
- the commuting per-mode operator equals the matrix-engine operator to 3e-14.

Named generators (heat, t = 1, M = ∞):
- P_a, +ν_R: leptoquark −0.053, W_R −0.053, B−L −0.079; gluon, W_L and Y are 0;
- P_a, −ν_R: leptoquark +0.369;
- P_b: leptoquark +0.069;
- P_c, +ν_R: +0.003.

At the P_a real-sector minimiser +1₈ the whole C is ≤ 0 (heat, all t, M ≥ 10): a wall ghost for every generator
acting on the R sector.

**T3 verdict.**
- The exact subspace is ≥ 0 in every case computed [C]. The unbroken SM generators have no wall ghost, and at
  M = ∞ their wall term vanishes.
- The broken generators (prescription) are negative:
  - for the W-preferred aligned phase of P_a and P_c already with the heat kernel;
  - for every P with the smooth-step cutoff at t = 1.
- **T3 FAIL for every P** under the protocol's "both cutoffs" rule. With the heat kernel alone, P_b and the
  anti-aligned P_a / P_c would pass.

---

## 6. Controls, criteria, decision

### 6.1 Controls

| control | status | evidence |
|---|---|---|
| C1 chiral bag, χ_F = 1 → 1 − e^{−tλ²} per active pair | **PASS** [P + C] | It is the P = 1 case of the derived M → ∞ formula. Bag engine = exact to 1e-9, and = the referee's six numbers. The mixed-chirality doublet coefficients reproduce the referee within his fit error (verify run1/run2). |
| C2 per-mode steps, including m₁m₂ < 0, numerical vs exact to 1e-4 | **PASS** [C] | Heat: ≤ 2.2e-7 relative (typically 1e-9). Smooth step with L = 60/100 Galerkin: ≤ 1e-7. Spectral measure vs contour resolvent: ≤ 1e-13 (verify run2). |
| C3 no step ⇒ I = 0; L-independence | **PASS** [P + C] | Exact at m₁ = m₂; matrix engine with D₂ = D₁ gives 2e-17; Galerkin L = 8 vs 12 agree to 1e-9. For box engines with the smooth step, L-independence requires L ≳ 60. |
| C4 two independent engines, ≥ 3 non-commuting configurations, 1e-3 | **PASS** [C] | Own exact matrix engine vs own two-element Galerkin: three random non-commuting 3 × 3 pairs, heat and step, 1e-9. A Q-weighted trace also checked. Cross-agent: my 32-dim P_b / P_c / P_a values at the SM vacuum (M = 10, M = ∞) equal the `xcheck` agent's to 10–12 digits (1.147270842717, 0.011643085296, 0.205203716991). |

### 6.2 Criteria (M ≥ 10 and M → ∞, both cutoffs, t ∈ {0.3, 1, 3}; N = 2)

| P | T1 (cone) | T1 (linear arena) | T2 | T3 |
|---|---|---|---|---|
| P_a | **FAIL** (t = 0.3, all M, both cutoffs; t = 1 step with a relative phase) [C + P] | **FAIL**: minimiser H ∝ +1₈ = the outside condensate [C, real sector exhaustive; complex spot checks] | **FAIL** [P]: O(8) tie; Josephson-aligned | **FAIL**: broken < 0 (aligned phase: heat and step; anti-aligned: step) |
| P_a(U) | FAIL (= P_a transported) | FAIL: minimiser U Uᵀ | **FAIL** [P + C]: the winner moves with U; the SM line loses by 0.065–0.59 | FAIL (= P_a) |
| P_b | **PASS** (rank one for all t, M ∈ {10, 30, ∞}, both cutoffs) [C; P at M = ∞ heat, tσ² < 3.8] | minimum on the whole rank-one set, degenerate (all rank-one lines tie): strict **FAIL** / lax PASS [P + C] | **FAIL** [P]: U(8) tie, product = entangled at every M | **FAIL**: smooth step t = 1 broken < 0 (heat alone would PASS) |
| P_c | **FAIL** (t = 0.3 spread at M = ∞; see 4.5 for finite M) [C] | see 4.5 | **FAIL** [P]: O(8) tie; Josephson-aligned | **FAIL**: aligned heat M = ∞, t = 0.3; step t = 1 |

**Decision rule applied literally: FAIL.**
- No physical P passes T1, T2 and T3.
- T2 fails for every P exactly, as a symmetry theorem, independent of M, the variant, the cutoff and t.
- The boundary line therefore closes by the protocol's rule. The vacuum is to be declared through the
  hard-constraint axiom of `ADDENDUM_2026-09-23b_D5.md`.

### 6.3 Informative items

- **Γ-even (doubled-space) control**, P = 1₃₂ at M = ∞ (minf run1, sec. 6):
  - the cone minimum is at rank one for all t and both cutoffs;
  - heat gaps W(π/4) − W(0) = 0.030, 0.253, 1.160;
  - this reproduces the stage-3 Schur-concave result.
- **Γ-odd versus Γ-even.** The physical Γ-odd outside differs from the doubled-space bag by the odd Josephson term
  −erf(pλ√t) per commuting mode. That term is linear in the condensate and produces alignment.
- **Josephson / Andreev reading.**
  - W(e^{iα}ν_Rν_R), t = 1, heat, α = 0 … π: P_a rises monotonically from −0.211 to 1.475 (M = ∞); P_c from 0.012 to
    0.671 (M = ∞); P_b is flat (U(8)).
  - The aligned phase has the lower W. The anti-aligned phase carries the Jackiw–Rebbi zero modes and a positive,
    ghost-free broken-generator T3 with the heat kernel.
- **O1 vs O2.**
  - Per mode the difference is O(M⁻²) (M²ΔI = −0.11 / +0.08 at M = 3000).
  - In the 32-dim problems at M = 10 the variants differ by ≤ 4% of W and never change an argmin or a sign
    classification.
- **Finite-M correction.** I_M − I_∞ = e^{−tλ²}/(2M√(πt)) per mode. This is Schur-convex: a massless-mode count.
  - At M = 10 it is about 8.5/M in absolute size for P_b at the SM vacuum.
  - It never overturns the rank-one preference of P_b in the computed cases.
- **Magnitude relative to the bulk:** section 4.5 (cones run: the length ℓ with Vol/Area < ℓ needed).

---

## 7. Not done / caveats

- **Complex (non-commuting) linear arena for P_a and P_c:** only spot checks (Josephson scans, random complex H and
  X, cone relative phases). There is no global minimisation over Sym²(ℂ⁸). T2 does not depend on it: it is a
  symmetry statement.
- **T3 for broken generators** is the protocol's factorised prescription, which drops the [T, D_F] mass-mixing
  vertex. Only the subspace E (commuting with D_in and P) is exact.
- **Single norm** N = 2; scale dependence enters only through tλ², so t ∈ {0.3, 1, 3} spans it. One smooth-step
  width (0.1).
- **Scope limits** are those of the protocol: one family, flat interface, constant fields, Euclidean, φ_in = 0.
- **Superseded logs are kept:**
  - `verify_run1`: smooth-step Galerkin at L = 8/12 unconverged; scipy `ive` NaN at M = 3e4;
  - `commuting_run1`: step-cutoff per-mode quadrature missed the cutoff feature at large M and t, e.g. step M = 30,
    t = 3 cone "interior" minimum;
  - run2 and the library fix (θ-substitution with breakpoints; asymptotic I₀) replace them.
- **Provenance.** Every log starts with sha256 prefixes of the library and the script. The library was edited
  between run1 and run2, and those hashes differ.

## 8. Files

- **Scripts** (`scripts/`):
  - `two_region_modes_lib.py` (library; C2 reference);
  - `two_region_modes_verify.py`, `two_region_modes_commuting.py`, `two_region_modes_minf.py`;
  - `two_region_modes_symmetry.py`, `two_region_modes_blocks.py`, `two_region_modes_cones.py`;
  - `two_region_modes_T3.py`, `two_region_modes_T3exact.py`.
- **Logs** (`results/`):
  - `two_region_modes_verify_run1_output.txt` (superseded), `two_region_modes_verify_run2_output.txt`;
  - `two_region_modes_commuting_run1_output.txt` (superseded), `two_region_modes_commuting_run2_output.txt`;
  - `two_region_modes_minf_run1_output.txt`, `two_region_modes_symmetry_run1_output.txt`,
    `two_region_modes_blocks_run1_output.txt`, `two_region_modes_cones_run1_output.txt`;
  - `two_region_modes_T3_run1_output.txt`, `two_region_modes_T3exact_run1_output.txt`.
