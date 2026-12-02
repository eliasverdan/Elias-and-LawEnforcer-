# Test SO10S: does SO(10) invariance of the carrier's quartic potential, imposed where SO(10) breaks to Pati–Salam, fix the sign of η_eff? Frozen protocol (29 October 2026)

*Requested on 29 Oct by the session that started this one: "Run a short, frozen check ... Does SO(10) invariance of the
carrier's quartic potential, imposed where SO(10) breaks to Pati–Salam, fix the sign of η_eff?", with the outcomes
FIXED-D5 / FIXED-ANTI / FREE / CONDITIONAL to be pre-registered.*

- *Everything above the marker line at the end is frozen. Results are appended below it. Deviations are recorded there
  as deviations, and the verdict under the frozen rules is always reported first.*
- *Disclosure. Before the freeze, the record files of §0.2–§0.3 and one literature source (§0.4) were read. No script
  for this test existed and nothing was computed. The expectations of §5 are hand estimates, not checked. The protocol
  was not refereed before the freeze.*
- *Nothing here edits a paper, canon/, START_HERE.md, PAPERS.md, the blueprint or any existing file, and nothing is
  committed (the starting session's instruction). Freezing rests on the prefix hash and the file times.*
- *Tags: [R] record (file and line); [L] literature; [A] short algebra; [I] inference; [C] computed (results only).
  Everything is about the constructions tested; nothing here is a claim about nature.*

## 0. Question, definitions, sources

### 0.1 The question

- In the soldered theory, SO(10) is gauged above the scale M₅₄ at which the soldering composite Φ ∈ 1 + 54 breaks it
  to Pati–Salam × D [R: `notes/soldering_2026-10/NOTE.md` (SOL) l.176–191, L1; l.202–220, L3]. Above M₅₄ the couplings
  of the carrier's SO(10) multiplet obey SO(10) relations. At M₅₄ those relations are matching conditions for the
  Pati–Salam-invariant potential of the carrier.
- **Question.** With the carrier in a 126, do those relations, together with the couplings of Φ to the 126 at the
  matching scale, fix the sign of η_eff?
- **Why it is not already closed.** Door H9's §5(c) says of so(6,4) that the 126 quartics on its θ-even blocks are
  unprotected: "Nothing protects such relations: the constraint breaks so(6,4), and Pati–Salam loops regenerate
  independent terms" [R: `notes/door_h9_redundancy_2026-10-15/NOTE.md` (H9N) l.198–202, l.207–208]. Here SO(10) is
  gauged above M₅₄, so its relations hold at M₅₄ at tree level. Below M₅₄ Pati–Salam running breaks them (§6).

### 0.2 The definition of η_eff, as extracted

- **The arena** [R: `paper_reading_A/sec9_dynamics.tex` (RA)].
  - l.18–19: H ∈ Sym²(ℂ⁴ ⊗ ℂ²_R) = (10,1,3) ⊕ (6,1,1) = Δ ⊕ S.
  - l.38: S_{Ia,Jb} = (H_{Ia,Jb} − H_{Ib,Ja})/2 and Δ = H − S. With G_H = HH†, t = tr G_H and q = tr G_H².
  - l.54: kinetic term tr(D_μH)†D^μH. l.155: "All norms below are Frobenius."
  - l.88: the Majorana block couples to the fermions as Δ ⊗ f_Δ + S ⊗ f_S, with separate family matrices.
- **The bit as a coupling.**
  - RA l.158–162: V₀ = λ_H(t − w²)² + κ(t² − q) + η‖S‖² + …, and "The coefficient η has mass dimension two".
  - RA l.172–173: ‖S‖² "is the squared violation of the product equations".
  - `notes/necessary_conditions_2026-10-28/NOTE.md` l.50–51 (N2, N3); `notes/dynamics_blueprint_2026-10/NOTE.md`
    l.1230–1231: the bit "is the sign of a coupling, η_eff".
- **The quartic η_eff** [R: `notes/vacuum_bit_loop_2026-10/iterations/ITER_04.md` l.420–426].
  - "Take a rank-one point H = hhᵀ with |h| = 1 and Schmidt values (x, y), and write δ = x²y²."
  - "The sextet norm is ‖S‖² = ‖P_(6,1,1)H‖² = δ."
  - "So on the rank-one orbit the exchange is a constant plus η_eff‖S‖², with η_eff = c₁ + c₃/2 − (3/2)c₁₃. This is
    RA's η, carried by the couplings."
  - ITER_04 l.427–430: every global minimum lies on D5's orbit for η_eff > 0, and at the maximally entangled point
    (δ = 1/4) for η_eff < 0. ITER_05 l.67–68 states the same; ITER_05 l.164–169 gives the Clifford-graded form
    η_eff = c₄₅ − c₂₁₀.
- **So, as extracted.** η_eff is the coefficient of the term linear in δ in the quartic potential restricted to the
  rank-one orbit {hhᵀ} at fixed norm (|h| = 1, so t = 1), when the rest of the potential is constant on that orbit
  (U(8)-invariant). D5 is the product points (δ = 0); E is the maximally entangled point (δ = 1/4).
- **Transcription to the SO(10) setting** [A, I].
  - Above M₅₄ the quadratic part of the 126 potential is SO(10)-invariant, m²Q₂ with Q₂ := ‖Σ‖². On the arena Q₂
    equals t (up to a constant) only for the canonical identification ζ_can of §1.3.
  - The part of the potential that does not see the orbit is therefore constant at fixed Q₂, not at fixed t.
  - **The graded quantity** is η_eff := dF/dδ at δ = 0, with F := V₄/Q₂² restricted to the rank-one orbit O_ζ of §1.3
    (convention Q). Its sign decides whether D5 is a local minimum along the orbit at fixed Q₂. With an SO(10)-invariant
    quadratic part it also decides the radial minima, since V_min ∝ −1/F.
  - The record's literal fixed-t value is reported beside it (convention t): η_eff^(t) := d/dδ [V₄/Q₂(D5)²] along O_ζ
    at |h| = 1. The two agree at ζ_can.

### 0.3 Record inputs (read, not redone)

- SOL l.149: the 126 and the 10 are "untouched by the soldering". l.169–172: V is SO(10)-invariant and the matter
  Lagrangian carries "Phi-couplings". L4 (l.222–225): the (6,2,2) are eaten; (20′,1,1) at P′(a), (1,3,3) at P′(−b),
  two singlets, all set independently. l.84–88 and l.281: the reference potential and its masses at a = 1, k₁ = 1,
  k₂ = ½: (20′,1,1) and (1,3,3) at 1, singlets at 1 and 21.
- H9N l.212–222: the 126's θ-even part is (6,1,1) ⊕ (10,1,3) ⊕ (10̄,3,1), its θ-odd part (15,2,2).
- ITER_03 (`notes/vacuum_bit_loop_2026-10/iterations/ITER_03.md`):
  - l.295–303: Sym²(126) = 54 ⊕ 1050 ⊕ 2772 ⊕ 4125; four Hermitian quartics J_R, with Σ_R J_R = Q₂²; no cubic and no
    (3,1) invariants; D5 is pure (J_R(D5) = 0 for R ≠ 2772).
  - l.312–321: the holomorphic quartics.
  - l.339–349, the compact control: "D5 (the SU(5) singlet) is selected when λ₂₇₇₂ < min(λ₅₄, λ₁₀₅₀, λ₄₁₂₅). That
    condition is sufficient, not shown to be necessary." l.352–357: the J-vectors of the representatives.
  - The cone points are mapped to the 126 by the Cl(6,4) bilinear ψᵀCΓ^{a1…a5}ψ (`working/s3a_quartics.py`,
    docstring l.17–18).
- ITER_05 l.146–178: End(16) = 1 + 45 + 210; "F1 is the SO(10) Clebsch structure"; l.103–105: the accidental U(8)
  weights the three su(8) channels equally, so it gives η_eff = 0.
- RA l.311–320: the thirteen phase-neutral PS quartics of the arena.
- **The two untracked notes of 29 Oct** (read only).
  - `notes/kappa_group_theory_2026-10-29/NOTE.md` l.16–18 and l.36–43: the sign of the exchange combination η_eff
    flips between natural group-theory assignments of c₁, c₃ and c₁₃.
  - `notes/positivity_vacuum_scoping_2026-10-29/NOTE.md` l.33–34: "Boundedness from below constrains the double-trace
    combination, but both orbits are allowed inside it."
  - Neither treats the 126's own SO(10)-invariant quartics or the 54 couplings at the matching scale, so neither
    answers this question.

### 0.4 Literature

- [L] Bertolini, Di Luzio and Malinský, Phys. Rev. D 85 (2012) 095014, arXiv:1202.0807 (ar5iv text, read 29 Oct).
  The 126 self-interactions have four real couplings λ₀, λ₂, λ₄, λ′₄ and one complex coupling η₂, on (ΣΣ)₂(ΣΣ)₂:
  "all the couplings are real but η₂ and γ₂".
- [L] For every Weyl spinor ψ of Spin(10) the vector ψᵀCΓ_aψ is null (Cartan's pure-spinor identity), from memory.

## 1. Fields, couplings, matching

### 1.1 Multiplets in scope

- **Σ**: one complex scalar in the 126 (self-dual 5-forms on ℂ¹⁰), with its conjugate Σ̄ in the 126̄. "126 ⊕ 126̄" is
  read as this one complex field; a second, independent 126̄ is outside the scope (§6).
- **Φ**: the soldering composite in 1 + 54, a real symmetric 10 × 10 matrix, with the PS vacuum
  Φ₀ = diag(a 1₆, −b 1₄), a, b > 0.
- **The carrier**: the (10,1,3)-type block of the 126 that contains D5, with its LR partner. The arena of the bit is
  that block plus the 126's (6,1,1).

### 1.2 Couplings

- **The 126 self-couplings:** V₄(Σ) = Σ_R λ_R J_R(Σ) + (κ I₄(Σ) + c.c.), with R ∈ {54, 1050, 4125, 2772}.
  - J_R(Σ) := ⟨Σ⊗Σ, P_R(Σ⊗Σ)⟩, with P_R the Casimir projectors on Sym²(126) (the record's invariants).
  - I₄ := Σ_ab (ΣΣ)_ab², with (ΣΣ)_ab := Σ_{c<d<e<f} Σ_acdef Σ_bcdef.
  - The ph-channel functions K_R′ := ⟨Σ⊗Σ̄, P_R′(Σ⊗Σ̄)⟩, R′ ∈ {1, 45, 210, 770, 5940, 8910}, are an overcomplete
    second basis. Up to normalisation, the literature's λ₀ is the R′ = 1 term and its λ₂ the R′ = 45 term plus a
    singlet admixture.
  - Completeness of this list is control C2.
- **The Φ–Σ couplings** (renormalisable and SO(10)-invariant).
  - Cubic: g₁ (tr Φ) Q₂, and κ₁ Φ_ab (ΣΣ)_ab + c.c.
  - Quartic: g₂ (tr Φ)² Q₂; g₃ tr(Φ²) Q₂; g₄ H₃; κ₂ (tr Φ) Φ_ab (ΣΣ)_ab + c.c.; κ₃ (Φ²)_ab (ΣΣ)_ab + c.c.
  - H₃ := Σ_abcd Φ_ac Φ_bd N_ab,cd, with N_ab,cd := Σ_{m<n<o} Σ̄_abmno Σ_cdmno.
  - [A] The 54 does not occur in 126 ⊗ 126̄, so a coupling Φ·Σ·Σ̄ exists only through tr Φ. Completeness is control C2.
- **V_Φ**: the soldered potential, a polynomial in tr Φᵏ, k ≤ 4 (SOL P7); the remnant masses at Φ₀ are free (SOL L4).
  - The exact witnesses use the reference potential V_ref = (k₁/4)(tr Φ² − 10a²)² + (k₂/4) tr(Φ² − a²)², at a = b = 1,
    k₁ = 1, k₂ = ½.
  - They also use V_ref + (ν/36) ℓ(Φ)², with ℓ := α₂(tr Φ² − 10) + α₁(tr Φ − 2). This keeps Φ₀ as the minimum and the
    non-singlet masses, and changes only the singlet mass matrix.

### 1.3 The matching and the arena

- **Matching** at μ = M₅₄. The PS-invariant potential of Σ is V(Φ₀ + φ, Σ), with the massive remnants
  φ ∈ (20′,1,1) ⊕ (1,3,3) ⊕ 2(1,1,1) eliminated at tree level and zero momentum.
  - The (6,2,2) are eaten (unitary gauge), and the heavy vectors have no non-derivative coupling to Σ, so at tree level
    they add nothing to the potential [A].
  - The matched quartic is V₄ + V_thr, with V_thr = −½ Σ J_φ (M²)⁻¹ J_φ. The sources J_φ are linear in φ, from
    g₁…g₄ and κ₁…κ₃ with one Φ set to Φ₀.
  - The matched quadratic part is m²Q₂ plus universal shifts, plus g₄ H₃(Φ₀), plus a holomorphic mass from κ₁–κ₃.
- **The arena**: the (10,1,3)-type block containing D5 and the (6,1,1) block of the 126.
- **The identification with the record's H** uses the Clifford bilinear B(ψ,χ)_I := ψᵀCΓ_{i1}⋯Γ_{i5}χ on 8_R ⊂ 16,
  the record's map, extended linearly to Sym²(8_R): ι_ζ(H) := B(H_Δ) + ζ B(H_S). Three values of ζ are natural:
  - **ζ = 1**, the record's map: the 126 part of the fermion bilinear.
  - **ζ_can := c_S^(−1/2)**, the canonical one: Q₂(ι(H)) ∝ ‖H‖², so Q₂ is t up to a constant, as RA's kinetic term has
    it.
  - **ζ_Yuk := c_S^(−1)**, the Majorana-block one: the RR block of the 126's Yukawa matrix is H.
  - Here c_S := [Q₂(B(H_S))/‖H_S‖²] / [Q₂(B(H_Δ))/‖H_Δ‖²], computed in S3. [A] D-parity gives c_S = ½.
- **The rank-one orbit**: O_ζ := {ι_ζ(hhᵀ)}, parametrised by the Schmidt form h = x c₁⊗r₁ + y c₂⊗r₂, with
  δ = x²y²/(x² + y²)². D5 = ι(c₁c₁ᵀ ⊗ r₁r₁ᵀ) and E is δ = 1/4.

## 2. Method

- **S1, construction** (exact integer or Gaussian-integer arithmetic throughout).
  - Λ⁵ℂ¹⁰ in the basis e_I (252 increasing 5-subsets) with the standard Hermitian form. The generators
    L_ab e_b = e_a, L_ab e_a = −e_b act as derivations.
  - The Euclidean Hodge star, *² = −1. The 126 is the *-eigenspace containing D5 = (e₀+ie₁)∧(e₂+ie₃)∧⋯∧(e₈+ie₉).
  - PS: so(6) on e₀…e₅, so(4) on e₆…e₉, and su(2)_± by the 't Hooft combinations (L₆₇ ± L₈₉)/2, (L₆₈ ∓ L₇₉)/2,
    (L₆₉ ± L₇₈)/2. SU(2)_R is the factor under which D5 is a triplet.
  - PS projectors on the 126 (P_Δ, P_S, P_L, P_15) are polynomials in the Casimirs.
  - Cl(10): Γ_2k = σ₃^⊗k ⊗ σ₁ ⊗ 1^⊗(4−k) and Γ_2k+1 = σ₃^⊗k ⊗ σ₂ ⊗ 1^⊗(4−k), with spin generators ½Γ_aΓ_b ↔ L_ab.
    The 16 is {σ₃^⊗5 = +1}. C is chosen from {Γ₁Γ₃Γ₅Γ₇Γ₉, Γ₀Γ₂Γ₄Γ₆Γ₈} so that CΓ_(5) is symmetric on the 16.
    The 10-bilinear is v_a(ψ) := ψᵀCΓ_aψ.
  - 8_R: the 16's weight vectors with σ₃ labels s₃ = s₄ and an even number of minus signs among s₀, s₁, s₂. Its
    product basis is w(c, r); w₁ := w(+++, ++) and w₂ := w(+−−, −−).
  - Checks: B and v are equivariant under all 45 generators; B(16, 16) lies in the 126; B(w₁, w₁) ∝ D5.
- **S2, counts** (exact).
  - The character method: W(D₅) with 1920 elements, c_λ = Σ_w sgn(w) m(w(λ+ρ) − ρ), ρ = (4,3,2,1,0), with plethysms
    from power sums.
  - Decompositions of Sym²(126), 126 ⊗ 126̄ and Sym⁴(16).
  - SO(10) singlets in:
    - Sym²(126) ⊗ Sym²(126̄), the (2,2) quartics;
    - Sym⁴(126), the holomorphic quartics;
    - Sym³(126) ⊗ 126̄, the (3,1) quartics;
    - Sym³(126) and Sym²(126) ⊗ 126̄, the cubics;
    - (1+54) ⊗ 126 ⊗ 126̄, (1+54) ⊗ Sym²(126), Sym²(1+54) ⊗ 126 ⊗ 126̄ and Sym²(1+54) ⊗ Sym²(126), the Φ–Σ
      couplings.
  - Explicit ranks: of {J_R}, of {K_R′} and of their union, at 12 random Gaussian-integer points of the 126; of the
    four holomorphic self-contractions of (ΣΣ) over 4, 3, 2 and 1 indices, at 6 points. The Fierz matrix that expresses
    the K_R′ in the J_R is solved exactly.
- **S3, the arena.** B on the 36 bilinears B(w_i, w_j), i ≤ j; split by P_Δ and P_S; check that the image is the arena
  block (rank 36, no P_L or P_15 part); c_S exactly; ζ_can and ζ_Yuk.
- **S4, the orbit functions** (exact; for every ζ at once).
  - Σ_ζ(x,y) = A + ζ S′, with A and S′ the Δ and S parts of B((xw₁ + yw₂)⊗(xw₁ + yw₂)).
  - The coefficient matrices M^R_kl := ⟨V_k, P_R V_l⟩ with V₀ = A⊗A, V₁ = A⊗S′ + S′⊗A, V₂ = S′⊗S′, so that
    J_R(ζ) = Σ_kl ζ̄^k ζ^l M^R_kl.
  - Evaluated at (x,y) ∈ {(1,0), (1,1), (2,1), (3,1), (3,2), (5,2)}. Each entry is fitted to α s⁴ + β s²p + γ p²
    (s = x² + y², p = x²y²) from three points and checked exactly at the others.
  - Hence j_R(δ) := J_R/Q₂² as exact rational functions of δ and ζ, and η_eff (convention Q), η_eff^(t), the δ²
    coefficient, and F(¼) − F(0) (D5 against E), as linear forms in the λ_R.
  - PS invariance: J_R at a non-Schmidt rank-one h equals its value from (s, p).
  - On O_ζ: I₄ and the PS-singlet part of (ΣΣ)₅₄ (expected identically zero).
- **S5, the Hessian at D5** (exact).
  - h_R(x) := ‖P_R(D5⊗x + x⊗D5)‖² as Hermitian matrices on the 126, for R ∈ {54, 1050, 4125}; restricted to the arena.
  - Checks: h_R ⪰ 0; h_R vanishes on the PS-orbit tangent (gauge and radial directions); the full-126 kernel dimensions
    against ITER_03's compact control (111, 61, 16).
  - The entangling directions e_ζ := ι_ζ(sym(w₁ ⊗ w(c, r₂))), c ≠ c₁. η_eff from the Hessian must equal S4's value.
  - The phase of ζ: η_eff at |ζ| = ζ_can for arg ζ ∈ {0, π/2, π, 3π/2}.
- **S6, the 54 at matching** (exact).
  - (a) The PS-singlet sources J_k, k = 1, 2, for φ = s₁E₆ + s₂E₄ (E₆ := diag(1₆, 0₄), E₄ := diag(0₆, 1₄)): their
    weights on each PS block.
  - (b) The quadratic splitting m²_S − m²_Δ from g₄H₃(Φ₀), as a function of (a, b).
  - (c) The orders in (x, y) on O_ζ of the (20′,1,1) and (1,3,3) parts of the holomorphic and Hermitian sources, and of
    the holomorphic PS-singlet source.
  - (d) The singlet-exchange tilt Δη_thr = d/dδ [−½ J(δ)ᵀ K⁻¹ J(δ)/Q₂²] at δ = 0, with K the singlet Hessian of V_Φ.
  - (e) A direct check: J_k computed from the definitions on O_ζ at the S4 points reproduces the block form.
- **S7, the witnesses** (exact rational couplings, exact certificates).
  - **W±** (the 126 alone; κ = 0, all Φ–Σ couplings zero): λ = (λ₅₄, λ₁₀₅₀, λ₄₁₂₅, λ₂₇₇₂) = (11/10, 11/10, 11/10, 1)
    and (9/10, 9/10, 9/10, 1). Boundedness: V₄ ≥ min_R λ_R Q₂² > 0, since J_R ≥ 0 [A].
  - **T±** (the 54 alone makes the quartic non-universal): λ_R = 1, κ = 0, V_Φ = V_ref, g₁ = g₂ = 0, κ_i = 0,
    g₄ = 1/100 and g₃ = ±1/10. Certificates:
    - the full quartic part of V(Φ,Σ) is ≥ (k₁/4 + k₂/40)|Φ|⁴ + Q₂² − (10|g₂| + |g₃| + 4|g₄|)|Φ|²Q₂ > 0 [A];
    - the matched quartic of Σ is > 0 (an exact operator-norm bound on the sources);
    - K ≻ 0 and the non-singlet masses are > 0;
    - V_ref ≥ 0 = V_ref(Φ₀).
  - **Fallback**, used only if T± do not give both signs: g₃ ∈ {±1/100, ±1/10, ±1/2} × g₁ ∈ {0, ±1/10}.
  - **Q±** (the secondary quantity of §3): as T±, but with g₃ = 0 and g₄ = ±1/100, certified by the same bounds.
- **S8, X2: the local Li sign** (the 126 alone; for each ζ).
  - T₁(ζ) := span{ι_ζ(sym(w₁ ⊗ w_j))}, the rank-one tangent at D5. C(ζ) is its Q₂-orthogonal complement in the arena.
    K₀ := ∩_R ker(h_R|C) is what no quartic sees at second order, and C′ := C ⊖ K₀.
  - X2 holds for Δ := (λ_R − λ₂₇₇₂)_R ≠ 0 iff M(Δ) := Σ_R Δ_R h_R restricted to C′ is positive definite.
  - **ANTI search**: Δ₁₀₅₀ = −1 and (Δ₅₄, Δ₄₁₂₅) ∈ {0, 1, 3, 10, 30, 100, 1000}², keeping η_eff < 0. If that finds
    nothing, every Δ ∈ {0, ±1/10, ±1/3, ±1, ±3, ±10, ±100, ±1000}³. Candidates are screened in floating point and
    certified by an exact LDLᵀ, over ℚ or ℚ(√2).
  - **D5 side**: Δ = (1, 1, 1), certified likewise, together with positivity on the entangling directions.
  - **If no ANTI point is certified**: K′ := ker((h₅₄ + h₄₁₂₅)|C′) and h₁₀₅₀ on K′ are computed exactly, and the
    implication X2 ⟹ sign(η_eff) is derived. The search is then repeated with the singlet-threshold Hessian term τ_s‖P_S x‖²
    of S6 added, τ_s ∈ {±1/10, ±1, ±10} (relative to Q₂(D5)⁻²).
- **S9, X3 and X3′.**
  - X3: λ_R all equal and κ = 0, with any Φ–Σ couplings and any soldered V_Φ (T± decide).
  - X3′: g₄ is the only non-zero Φ–Σ coupling (g₄ = 1/100), over V_Φ ∈ {V_ref} ∪ {V_ref + (ν/36)ℓ²}, with
    (α₁, α₂) ∈ {(−1,1), (1,1), (1,−1), (2,−1), (−1,2), (0,1), (1,0)} and ν ∈ {1, 10, 40, 100}. Each V_Φ is certified
    (Φ₀ its minimum, K ≻ 0).
- **S10, supplementary** (reported, not grade-deciding).
  - (i) Whether RA's U(8) invariants t² and q, pulled back by ι_ζ, lie in the span of the J_R restricted to the arena
    (an exact rank test at 8 random rational arena points).
  - (ii) Optional: a numerical global minimisation of F over the arena (≥ 50 starts) for W− and for any X2 ANTI
    witness, reporting the minimiser's type (rank of ι_ζ⁻¹(Σ), and δ if it is rank one). Leaving (ii) out is recorded
    as a deviation.

## 3. Outcomes and decision rules (pre-registered)

- **The admissible set A** (tree-level matching at M₅₄):
  - A1: the matched quartic of Σ is > 0 on the 126 minus 0, and the full quartic part of V(Φ,Σ) is > 0 off the origin;
  - A2: Φ₀ is a non-degenerate minimum of V_Φ in the soldered sector (singlet Hessian K ≻ 0, positive non-singlet
    masses);
  - A3: every coupling has modulus at most 4π (the witnesses use at most 2).
- **A witness** is a point of A with exact rational couplings, exact certificates of A1–A2, and an exact sign of
  η_eff.
- **Outcomes, for each identification ζ ∈ {1, ζ_can, ζ_Yuk}, on the sign of η_eff (convention Q):**
  - **FIXED-D5**: η_eff > 0 on all of A, shown from the exact expression and A's constraints.
  - **FIXED-ANTI**: η_eff < 0 on all of A.
  - **FREE**: A has witnesses of both signs, and so does A under each of the conditions X2, X3 and X3′.
  - **CONDITIONAL**: A has witnesses of both signs, but under one of X2, X3 or X3′ every point has one sign. The grade
    names the condition.
  - **DEGENERATE** (added to the four): η_eff ≡ 0 for every coupling. The δ² coefficient is then graded by the same
    rules, and the grade says so.
- **The conditions.**
  - X1, boundedness, is inside A.
  - X2 is the local Li sign at D5 (S8).
  - X3: all non-universality comes from the soldered 54 (S9).
  - X3′: it comes only through g₄ (S9), with V_Φ ranging over the S9 family.
  - Not admitted as a condition: the sign condition itself, or any condition equivalent to it. For the secondary
    quantity this includes "the intermediate PS phase is stable with only the carrier light", which is the statement
    m²_S > m²_Δ.
- **Overall grade.** If the three identifications agree, their common grade. If not, CONDITIONAL, with the
  identification as the condition and the three grades listed.
- **Convention t** is reported. It does not change the grade: it holds t fixed, and on the arena t is not constant on the
  SO(10)-invariant part unless ζ = ζ_can. The difference is a multiple of λ₂₇₇₂, which the SO(10)-invariant mass term
  cancels at the radial minimum (§0.2).
- **Secondary quantity**, graded by the same rules on A: the quadratic RA-type tilt m²_S − m²_Δ at matching. It comes
  from g₄H₃(Φ₀); the holomorphic mass vanishes on O_ζ [A].
- **Reported, not graded:**
  - the combined tilt τ := F′(0)/F(0) + 2σ′(0)(m²_S − m²_Δ)/μ², with μ² the carrier's tachyonic mass and σ the
    sextet fraction of Q₂ on O_ζ;
  - the single-channel signs, i.e. η_eff of each K_R′ and each J_R alone.
- **Invalid runs.** If any control fails, the run is INVALID: the cause is found, fixed and rerun, and the deviation is
  recorded. If the orbit fit fails PS invariance, the run is investigated before any reading.

## 4. Controls (pass criteria)

- **C1, the PS decomposition of the 126.**
  - Joint eigenspaces of (C_so(6), C_su(2)+, C_su(2)−) with dimensions 6 for (6,1,1), 30 and 30 for the two decuplets
    (SU(2)_R triplet and SU(2)_L triplet), and 60 for (15,2,2). Exact.
  - The two decuplets have opposite SU(4) chirality: opposite eigenvalues of L₀₁ + L₂₃ + L₄₅ on their colour singlets.
  - D5 lies in the SU(2)_R-triplet decuplet.
  - Compared with the literature's 126 = (6,1,1) + (10,3,1) + (10̄,1,3) + (15,2,2), up to the 4 ↔ 4̄ naming.
- **C2, the invariant counts against the literature.** Pass if:
  - there are 4 (2,2) quartics, 1 holomorphic quartic, 0 (3,1) quartics and 0 cubics, matching BDM 2012's four real
    couplings and one complex one;
  - the rank of {J_R} ∪ {K_R′} is 4;
  - the holomorphic candidates have rank 1;
  - the Φ–Σ counts are cubic 1 Hermitian + 1 holomorphic and quartic 3 Hermitian + 2 holomorphic, as listed in §1.2.
    If the counts differ, the list is completed and the deviation recorded.
- **C3, known limits.**
  - **K1, the uniform limit**: λ_R all equal gives η_eff = 0 exactly, for every ζ.
  - **K2, the designated known limit (record)**: ITER_05 F1's End(16) shares for X = ψψ†, ψ ∈ 8_R normalised with
    Schmidt values (x, y): |P₁X|² = 1/16, |P₄₅X|² = 5/16 − δ and |P₂₁₀X|² = 10/16 + δ, exact at three or more points.
  - **K3 (record)**: ITER_03's compact J-vectors J_R/Q₂², in the order (54, 1050, 4125, 2772): D5 (0, 0, 0, 1); the
    S-invertible decuplet (0, 0, 1/3, 2/3); the real sextet (1/14, 0, 25/42, 1/3). Exact. Also the full-126 kernel
    dimensions of S5.
  - **K4 (literature)**: Σ_a v_a(ψ)² = 0 for every ψ ∈ 16, exact at random Gaussian-integer ψ. On 8_R, v = 0 iff h is
    a product.
- **C4, internal.**
  - Σ_R J_R = Q₂² and Σ_R′ K_R′ = Q₂².
  - J_R ≥ 0 and K_R′ ≥ 0.
  - The first-order SO(10) variation of every J_R and K_R′ vanishes exactly.
  - C(P_R V) = c_R P_R V on spot checks.
  - The orbit fits close at the extra points.
  - η_eff from S4 equals η_eff from S5.
  - ι_ζ(Sym²(8_R)) is the arena.

## 5. Expectations (hand estimates, disclosed)

- c_S = ½, so ζ_can = √2 and ζ_Yuk = 2.
- At ζ = 1: j₄₁₂₅ ≡ 0 on O₁, j₅₄ = O(δ²) and j₁₀₅₀ = δ + O(δ²). Then η_eff = λ₁₀₅₀ − λ₂₇₇₂ (convention Q) and
  η_eff^(t) = λ₁₀₅₀ − 2λ₂₇₇₂.
- At other ζ: η_eff = Σ_R (λ_R − λ₂₇₇₂) w_R(ζ) with w_R ≥ 0, and w₄₁₂₅ > 0 away from ζ = 1.
- The holomorphic quartic and holomorphic masses vanish on O_ζ.
- The 54 enters η_eff only through the PS-singlet modes at first order in δ. Its sign is set by sign(g₃g₄) and by the
  singlet mass matrix, and both signs occur in the V_Φ family. The quadratic tilt is ∝ g₄(a + b)², with positive
  group theory.
- X2: h₄₁₂₅ ≻ 0 on C′, so there is no obstruction.
- Grade: FREE about 80 %; CONDITIONAL through X2 about 10 %; DEGENERATE or other about 10 %.

## 6. Not covered

- Running from M₅₄ to m_R: PS loops break the SO(10) relations. P2 has gauge loops moving η at O(g⁴/16π²) per e-fold;
  RO has the one-loop tilt.
- One-loop matching and the soldering sector's own loops.
- Proton decay: the minimal content is EXCLUDED by the record (SOL §4).
- Strict-K2 subtleties:
  - the LR partner and one-sidedness (the SO(10) quartics' LR-mixing terms are not examined);
  - D-parity;
  - the statement of K2 in SO(10) terms.
- Other multiplets: the 10 and its sextet (the "usual 126/10 sector"), a second independent 126̄, a 45 or a 210.
- The (6,4) version (ITER_03).
- Global minimisation over the whole 126.
- Yukawa and fermion-loop contributions.
- CP phases of the holomorphic couplings beyond the witnesses.
- Non-polynomial and non-renormalisable Φ insertions. A uses renormalisable polynomial couplings only.
  - On the soldered sector Φ's inertia is fixed at (6,4), so the retraction sign(Φ) is a dimensionless,
    SO(10)-covariant spurion. The sibling audit `notes/proton_decay_audit_2026-10-29/NOTE.md` §4 raised this before
    the freeze.
  - sign(Φ)-dressed quartics, and non-renormalisable polynomial ones, are treated in the NOTE as a separately labelled
    variant, by argument. They are not graded here.

## 7. Files and rules

- **Freezing.** The sha256 of the bytes up to and including the marker text. The file is LF only and is never re-saved;
  results are appended in binary mode. `so10s_common.py` refuses a run on any other prefix.
- **Folder**: `notes/so10_sign_check_2026-10-29/`.
  - `NOTE.md`.
  - `working/so10s_common.py`: the prefix check, logging and the construction.
  - `working/so10s_chars.py`: the S2 character counts.
  - `working/so10s_run.py`: S1–S10, the controls and the decision.
  - Logs: `working/out/so10s_run_runN_output.txt`.
- **Runtime**: python 3.11 (numpy, sympy); `scripts/_deps` is not used; PYTHONIOENCODING=utf-8.
- **Development.** While the code is written, S1–S3 and the controls C1, C2, C4 (construction parts), K2, K3 and K4 may
  be run, with logs in `working/dev/`; they are disclosed. No η_eff coefficient, witness sign, threshold sign or X-test
  (S4–S9) is evaluated before run 1.
- **Crashes.** A crash makes that run INVALID. Its log is kept, and later runs are numbered.

(Results follow below; nothing above this line was edited after the run.)


## Freeze record (appended 29 October 2026, at freezing)

- **Prefix sha256** (up to and including the marker text): `413a63dabd98c92ec1ffa00005f5730ed05b329e390facee166a46837fc3f4ce`.
- **Frozen at** 2026-10-29 18:24 (+01:00), before any script for this test existed
  (`notes/so10_sign_check_2026-10-29/` did not exist).
- **Approval.** Frozen on the starting session's instruction ("Freeze a protocol before any script exists"). Not
  refereed before the freeze.
- **Pre-freeze edits.** One scope line was added to §6 before freezing, at the coordinator's message about the sign(Φ)
  spurion raised by the sibling proton-decay audit. It does not change the method.
- **Start-up check.** `notes/so10_sign_check_2026-10-29/working/so10s_common.py` (PREFIX_SHA) refuses a run on any
  other prefix.


## Results: Test SO10S (run 1, 29 October 2026)

- **Verdict under the frozen rules: FREE.** It holds for each identification (ζ = 1, ζ_can = √2, ζ_Yuk = 2), and so
  overall. The secondary quantity, the quadratic splitting m²_S − m²_Δ at matching, is FREE too.
- **Scripts** (sha256), in `notes/so10_sign_check_2026-10-29/working/`:
  - `so10s_run.py` d22c33ac…, `so10s_common.py` 7324499a…, `so10s_chars.py` d4212e70….
  - The prefix check passed (413a63da… = PREFIX_SHA).
  - Runtime: python 3.11.9, numpy 2.3.3, sympy 1.14.0; `scripts/_deps` not used. Run time 233 s.
- **Records:** `out/so10s_run_run1_output.txt` (c9482265…) and `out/so10s_run_run1.json` (0ca9b072…).
- **Development run** (protocol §7): `dev/so10s_dev_run1_output.txt` (10bc2986…).
  - S1–S3 and the construction controls only, 27/27. No S4–S9 quantity was evaluated before run 1.
  - `so10s_run.py` was edited after it (50a2b586… → d22c33ac…), in run-only code paths only (deviation D3).
    `so10s_common.py` and `so10s_chars.py` are unchanged.
- **Checks:** 60/60, no failure line.

### Controls

- **C1 PASS.**
  - The PS projector traces on the 126 are 6, 30, 30 and 60.
  - Y = L₀₁ + L₂₃ + L₄₅ has eigenvalues {3i ×3, i ×9, −i ×18} on the SU(2)_R decuplet and the conjugate set on the
    other, so the two decuplets have opposite SU(4) chirality.
  - D5 lies in the SU(2)_R decuplet.
  - This is the literature's (6,1,1) + (10,3,1) + (10̄,1,3) + (15,2,2), up to the 4 ↔ 4̄ naming.
- **C2 PASS.**
  - Characters: Sym²(126) = 54 + 1050 + 2772 + 4125; 126 ⊗ 126̄ = 1 + 45 + 210 + 770 + 5940 + 8910;
    Λ²(126) = 945 + 6930; Sym⁴(16) = 54 + 1050 + 2772.
  - SO(10) singlets: (2,2) 4; holomorphic quartic 1; (3,1) 0; cubic 0. This is BDM 2012's four real couplings and one
    complex one.
  - Φ–Σ couplings: cubic 1 Hermitian + 1 holomorphic; quartic 3 Hermitian + 2 holomorphic. The 54 is absent from
    126 ⊗ 126̄, and the 210 from Sym²(1 + 54).
  - Explicit ranks {J}, {K}, union: 4, 4, 4. The four holomorphic contractions have rank 1. The constructed weights
    equal the character.
- **C3.**
  - K1 PASS: the η_eff coefficients sum to zero for every ζ.
  - K2, the designated known limit, PASS: ITER_05 F1's shares 1/16, 5/16 − δ and 10/16 + δ, exact at 5 points.
  - K3 PASS: ITER_03's compact J-vectors exactly, and the full-126 Hessian kernels 111, 61 and 16.
  - K4 PASS.
- **C4 PASS**, on the items implemented: sums and positivity at 12 points; the Fierz matrix exact; the orbit fits close
  at the extra points; S4 = S5 for η_eff; S4h; C4d; ι_ζ(Sym²(8_R)) = the arena. Two listed C4 items were not in run 1
  (D1); run post hoc, they PASS.

### The numbers [C, exact]

- **c_S = 1/2**, so ζ_can = √2 and ζ_Yuk = 2.
- **ζ = 1** (the record's map):
  - Q₂(δ)/Q₂(0) = 1 − δ/2;
  - j₅₄ = (7/20) δ²/(1 − δ/2)², j₁₀₅₀ = δ/(1 − δ/2), j₄₁₂₅ ≡ 0.
- **η_eff (convention Q)**, with V₄ = Σ_R λ_R J_R + (κ I₄ + c.c.):
  - ζ = 1: η_eff = λ₁₀₅₀ − λ₂₇₇₂;
  - ζ_can: (2/3 + 4√2/9)(λ₁₀₅₀ − λ₂₇₇₂) + (4/3 − 8√2/9)(λ₄₁₂₅ − λ₂₇₇₂);
  - ζ_Yuk: (16/9)(λ₁₀₅₀ − λ₂₇₇₂) + (4/9)(λ₄₁₂₅ − λ₂₇₇₂).
  - λ₅₄ and the holomorphic κ never enter at first order. On the orbit I₄ and the holomorphic PS-singlet source vanish
    identically.
- **Convention t:** λ₁₀₅₀ − 2λ₂₇₇₂ at ζ = 1; equal to convention Q at ζ_can; (16/9)λ₁₀₅₀ + (4/9)λ₄₁₂₅ − (2/9)λ₂₇₇₂
  at ζ_Yuk.
- **The phase of ζ** at |ζ| = √2: the weights on λ₁₀₅₀ and λ₄₁₂₅ stay non-negative at every phase tested. They are
  (2/3 ± 4√2/9, 4/3 ∓ 8√2/9) at arg ζ = 0 and π, and (2/3, 4/3) at ±π/2.
- **Single ph channels** at ζ = 1 (η_eff of K_R′ alone): 1: 0; 45: −6/35; 210: 0; 770: −3/5; 5940: −3/7; 8910: 6/5.
- **D5 against E** at ζ = 1: F(E) − F(D5) = (1/35)(λ₅₄ − λ₂₇₇₂) + (2/7)(λ₁₀₅₀ − λ₂₇₇₂).
- **Hessian at D5**, on the entangling direction u + ζs (real ζ): h₅₄ = 0, h₁₀₅₀ = (256/9)(2 + ζ)²,
  h₄₁₂₅ = (1024/9)(1 − ζ)².
- **The 54 at matching.**
  - The singlet sources per block at (a,b): Δ (12a − 12b, 12a − 4b); S (20a − 4b, 4a − 12b); L as Δ;
    15 (14a − 10b, 10a − 6b).
  - H₃(Φ₀) gives m²_S − m²_Δ = 4g₄(a + b)².
  - The (20′,1,1) sources are x²y² × const on the orbit, so their exchange is O(δ²). The (1,3,3) sources vanish.
- **Threshold tilt.**
  - General: Δη_thr = −ζ²c_S g₄ (U + g₄w_Δ)ᵀ K⁻¹ 8(a + b)(1, −1)ᵀ, with w_Δ = (12(a − b), 12a − 4b) and
    U = (6g₁ + 12g₂ tr Φ₀ + 12g₃a, 4g₁ + 8g₂ tr Φ₀ − 8g₃b).
  - For V_ref at a = b = 1: Δη_thr = (16ζ²/21) g₄ (4g₁ + 16g₂ − 2g₃ + 5g₄). This is [A] from the computed weights, and
    it reproduces the run's values.
  - With g₄ alone, sign(Δη_thr) = sign(K₁₁ + K₁₂).
- **Witnesses** (exact):
  - W±: η_eff = ±1/10 (ζ = 1), ±(1/5 − 2√2/45) (ζ_can) and ±2/9 (ζ_Yuk); V₄ ≥ (9/10)Q₂².
  - T± (g₃ = ±1/10, g₄ = 1/100, λ uniform, V_ref): Δη_thr = −1/875 and +1/525 at ζ = 1, scaling with ζ². Both the
    full and the matched quartic are certified positive (matched ≥ 27163/46875 Q₂²).
  - X3′ family: both signs. For example V_ref gives D5, and V_ref + (40/36)[(tr Φ² − 10) − (tr Φ − 2)]² gives the
    opposite sign. All 29 members are certified.
  - Q±: m²_S − m²_Δ = ±4/25.
- **X2.**
  - dim C = 28 and K₀ = 0 for every ζ. The D5 side Δ = (1,1,1) is certified.
  - ANTI witness: Δ = (Δ₅₄, Δ₁₀₅₀, Δ₄₁₂₅) = (0, −1, 1), i.e. the admissible point λ = (2, 1, 3, 2), with min λ = 1,
    so bounded.
  - At that point D5 is a strict local minimum against all 28 rank-raising directions of the arena, and a saddle along
    the entangling ones (η_eff < 0). Certified by exact LDLᴴ over ℚ(i) and ℚ(√2)(i).
- **S10(i).** The restricted J_R span 4 dimensions. RA's U(8) single trace q is in their span for no ζ; t² is in it
  only at ζ_can.

### Deviations

- **D1.** The protocol's C4 lists the first-order SO(10) invariance of every J_R and K_R′ and the relation
  C(P_RV) = c_R P_RV. Run 1 did not implement them. They were run post hoc, labelled, in
  `working/so10s_posthoc_c4.py` (bbb563b6…), log `working/posthoc/so10s_posthoc_c4_output.txt` (dfe92218…), and all
  four PASS exactly.
- **D2.** S10(ii), the optional numerical global minimisation, was not run.
- **D3.** `so10s_run.py` was edited between the development run and run 1, in run-only paths:
  - a shared δ symbol;
  - the threshold's sextet fraction taken from S4's exact Q₂ parts, with C4d checking it against the c_S formula;
  - the added check S4h.
- **D4.** The phase scan of ζ was computed from S4's orbit fit; the protocol lists it under S5. S4 and S5 agree at real
  ζ (C4c).

### Reading

- **FREE.** At the matching scale SO(10) invariance fixes the form of η_eff, not its sign.
  - At the record's identification η_eff = λ₁₀₅₀ − λ₂₇₇₂, the difference of two of the four Hermitian 126 couplings.
    That is one of the three inequalities of ITER_03's sufficient condition for D5.
  - The 54 adds a tree-level singlet-exchange term of free sign and a quadratic sextet–decuplet splitting
    4g₄(a + b)² of free sign.
  - Boundedness, the local Li sign, the 54-only hierarchy and the g₄-only hierarchy each leave both signs.
- **The bit is relocated, not derived.**
- **Post-hoc variant (the coordinator's question).** sign(Φ) insertions and non-renormalisable polynomial Φ couplings
  are treated in the NOTE §4, by argument. FREE survives both.
- **Not covered:** running to m_R, one-loop matching, proton decay, strict-K2 subtleties, the 10 sector, global
  minimisation over the 126 (NOTE §6).


## Post-referee block (appended 29 October 2026, after the referee report)

- **Referee:** `notes/so10_sign_check_2026-10-29/working/referee.txt` (sha256 52d0a46f…), with independent code in
  `working/referee_checks/`. It raised 4 MUST-FIX, 5 SHOULD-FIX and 8 MINOR items; all are accepted. The dispositions
  are in the NOTE, §8.
- **What the referee confirms.** The prefix hash and the file times. An unmodified rerun reproduces run 1 exactly.
  Every grade-deciding number is reproduced with independent code.
- **Verdict under the frozen rules: unchanged, FREE**, for η_eff at every identification and overall.
- **Secondary quantity: FREE.** Run 1's decision skipped the rule's X2 clause for it; see D6.

### New deviations

- **D5. The combined tilt τ**, pre-registered as "reported, not graded", was omitted from run 1. It is reported now,
  post hoc [C, exact; `working/so10s_postref.py` 26ab0455…, log `working/posthoc/so10s_postref_output.txt` 7fa55e3e…].
  - Definition: τ = η_eff/F(D5) + 2ζ²c_S (m²_S − m²_Δ)/μ², in units a = b = 1, with μ² the carrier's tachyonic mass at
    matching.
  - Values at ζ = 1:
    - T+: −10/8669 + (4/25)/μ². It is D5 for μ² < 17338/125 ≈ 139, although η_eff < 0.
    - T−: 50/25967 + (4/25)/μ².
    - Q+: 10/26237 + (4/25)/μ².
    - Q−: 10/26237 − (4/25)/μ². It is E for μ² < 52474/125 ≈ 420.
  - Both terms scale by 2 at ζ_can and by 4 at ζ_Yuk.
  - Once g₄ ≠ 0, the quadratic term dominates for a carrier light compared with the 54 scale, and τ's sign follows g₄.
    Both signs occur, so no grade changes.
- **D6. The secondary quantity.** Its FREE used Q± only, and uniform λ fails X2.
  - Post-hoc witness pair: λ = (2,2,2,1), i.e. Δ = (1,1,1), whose X2 run 1 certified exactly; g₄ = ±1/100; V_ref.
  - A1: the matched quartic is ≥ 316861/328125 Q₂², and the full-quartic bound holds. A2 as for V_ref.
  - m²_S − m²_Δ = ±4/25.
  - With the threshold Hessian included X2 still holds: the second derivative on C is ≥ 2.52 (float margin), against
    the exact bound 16ε = 0.55.
  - FREE stands.

### Corrections to the results and reading above (nothing above the marker is changed)

1. **Closed form** (S5).
   - For every complex ζ: η_eff = (1/9)|2+ζ|²(λ₁₀₅₀ − λ₂₇₇₂) + (4/9)|1−ζ|²(λ₄₁₂₅ − λ₂₇₇₂), plus Δη_thr.
   - By Schur this covers every PS-equivariant identification inside the 126, up to scale.
   - The λ₁₀₅₀ weight vanishes at ζ = −2. RA's canonical kinetic term is |ζ| = √2.
2. **Qualifiers on "form"** (M1, M2).
   - The form holds with renormalisable polynomial Φ couplings and tree-level matching, up to O(M₅₄/Λ).
   - At that order three dimension-5 operators Φ·Σ²Σ̄² break the SO(10) relations on the arena and move η_eff at first
     order. In each, one Φ joins two bilinears; the 54 occurs three times in Sym²(126) ⊗ Sym²(126̄).
   - Checked post hoc [C]: slope −24/5 for T = XX at ζ = 1, and rank 5 on the arena.
   - NOTE §4's "O(M₅₄²/Λ²)" is wrong.
3. **The record line.** It replaces the wording of the "Reading" above and of NOTE §5:
   "With renormalisable polynomial Φ couplings and tree-level matching, SO(10) invariance at M₅₄ fixes the form of
   η_eff up to O(M₅₄/Λ): at the spinor-square identification it is λ₁₀₅₀ − λ₂₇₇₂ plus a free 54-threshold term. It
   does not fix its sign. With sign Φ insertions, which the soldered completion admits, SO(10) fixes nothing beyond
   PS × D. FREE in both cases."
4. **Convention t** (m1). W± are witnesses in convention Q only. Bounded convention-t pairs: (3,3,3,1) against W− at
   ζ = 1; W± at ζ_can; W+ against (1,1,1,20) at ζ_Yuk.
5. **Unitarity** (S2).
   - As stated, the witnesses exceed tree-level s-wave unitarity in the ΣΣ̄ singlet channel by ×9 to ×24.
   - Every sign and certificate is homogeneous in the couplings, so ×1/30 restores unitarity and changes nothing.
   - A3 missed the N = 126 enhancement.
6. **A record claim contradicted** (S3).
   - ITER_05 l.169 says "F1 is the SO(10) Clebsch structure: the unique 45 and 210 of 126 ⊗ 126̄, restricted to the
     arena". That is false for the 210: on the 126 arena the 210 is blind at first order at ζ = 1, and no ζ matches
     F1's slope of +8/5.
   - F1 is the End(16) structure of H ∈ Sym²(16) = 10 ⊕ 126.
7. **Extended survival** (S4). sign(g₄) decides which block is tuned light. It does not decide D5 against the other
   orbits inside Δ.
8. **Floating-point checks** (m6). K3b, C1's chirality, C2d, S1j, S6a′, S6c and K2 are floating point. The
   grade-deciding numbers are exact.
9. **Stale quote** (m5). The sibling audit's row 2.6 now reads "through the 770 channel", in agreement.
10. **Procedure** (m8). Future freezes should send the prefix hash to the coordinator at freezing, or commit the
    prefix, so that the freeze does not rest on file times.

### Post-hoc results, not pre-registered

- **S1, running above M₅₄.**
  - G := Σ_AB (Re⟨L_AΣ, L_BΣ⟩)² = 1750K₁ + 160K₂₁₀ + 40K₇₇₀, exactly.
  - Take a universal (U(126)-invariant) 126 quartic above M₅₄, with no tree-level 54 or Yukawa couplings. Run down at
    one loop, it gains −c·G, with c = (3g⁴/32π²) ln(Λ/M₅₄) > 0.
  - So Δη_eff = +24c (ζ = 1), +(80 − 32√2)c (ζ = √2) and +64c (ζ = 2), all toward D5. Under that unregistered
    condition the result would be FIXED-D5 at leading log.
  - With tree-level 54 couplings the free Δη_thr competes, so FREE under the frozen rules stands.
- **m7.** J_R and K_R′ are invariant, exactly, under a finite rotation in the (0,6) and (5,9) planes, induced on Λ⁵ by
  5×5 minors.

### Reading, corrected

- **FREE, as frozen.**
- In the constructions tested, SO(10) invariance at the 54 scale constrains the form of η_eff (the closed form, within
  the qualifiers above) but not its sign.
- The bit is relocated, not derived. It is free because the UV couplings are free. A universal UV quartic plus SO(10)
  gauge running alone would give the D5 sign (post hoc).

### Cross-note (30 Oct; nothing above the marker is changed)

- *From the creative round (`notes/creative_round_so10_2026-10-29/NOTE.md` §0 item 3 and §3.4, refereed): the
  post-hoc S1 result above holds in the quartic channel only. The same one-loop gauge running generates the 770
  coupling, g₄ = (3g⁴/16π²)(ln(M_X²/Λ²) − ⅓) in MS-bar from g₄(Λ) = 0, with the anti-D5 sign for every Λ above about
  1.6 M_X in any scheme (the crossover is 0.85 M_X in MS-bar, 0.61 M_X in DR-bar and 1.0 M_X with a cutoff; nearer
  M_X the sign is a scheme-dependent finite part). For a carrier light compared with the 54 scale the dimension-two
  term then dominates τ, by about ×300 at a fixed carrier vev, so universal-blind UV data give anti-D5. With a unitary
  universal quartic the premise is consistent only for Λ ≲ 8–12 M₅₄; beyond that the D5 quartic turns negative at
  matching. FREE under the frozen rules is unaffected.*
