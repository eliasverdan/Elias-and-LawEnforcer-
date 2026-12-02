# The Standard-Model orbit maximises tr M_V⁴ on the (10,1,3) for all 0 < g_R²/g_4² < 6

24 November 2026. Written during the independent audit of `vacuum_selection_note_2026-11-07/vacuum_selection.tex`.
Status: proof by hand, every step checked numerically with fresh code (`working/a1_trm4.py`,
`working/a2_proof_checks.py`). Read by one adversarial referee with independent code
(`working/referee_proof.txt`, scripts in `working/referee_proof/`): sound, no must-fix; its three should-fix and
six minor items are applied below. The referee is another Claude instance; this is not peer review.

This closes the gap that Phase 0 (P0.2, "What is not proved") and the note's Proposition leave open: the range
√3 − 1 < g_R²/g_4² < 6, which contains the physical value 0.91, was numerical only.

## 1. Setting and statement

W = Sym²(ℂ⁴) ⊗ ℂ³ is the (10,1,3). Write H = (A₁, A₂, A₃) with A_i complex symmetric 4×4 matrices, in a real
basis of the SU(2)_R triplet, and ⟨H, H′⟩ = Σ_i tr A_i† A′_i. SU(4) acts by A_i ↦ U A_i Uᵀ and SU(2)_R by real
rotations of the index i. Generators: T_a·A = T_a A + A T_aᵀ with tr T_a T_b = ½ δ_ab, and (J_j·H)_i = −i ε_jik A_k.
Couplings x = g_4², y = g_R², t = y/x.

F(H) = Σ_{A,B} (g_A g_B Re⟨δ_A H, δ_B H⟩)², summed over the 15 + 3 generators.

The record's tr M_V⁴ (with M²_AB = 2 g_A g_B Re⟨δ_A H, δ_B H⟩) is 4F.

The Standard-Model orbit is {λ (eeᵀ) ⊗ c : e ∈ ℂ⁴, c ∈ ℂ³ with c·c = 0}; a representative is e = e₁,
c = (1, i, 0)/√2.

**Theorem.** Let ‖H‖ = 1.
1. For 0 ≤ t ≤ 6, F(H) ≤ F(SM) = x² (15/4 + 3t + (3/2) t²).
2. For 0 < t < 6 equality holds exactly on the Standard-Model orbit.
3. More precisely, for every t ≥ 0,

   F(SM) − F(H) ≥ x² [ (1 − t + t²/2)(1 − tr G²) + 2 (1 − tr ρ²) + (t/2)(6 − t) ‖Σ_i A_i ⊗ A_i‖² ],

   with G_ik = tr A_i† A_k (3×3) and ρ = Σ_i A_i A_i† (4×4), both positive semidefinite with trace 1.
4. For t > 6 the bound fails: H = eeᵀ ⊗ c with c real has F − F(SM) = x² (t/2)(t − 6) > 0.

At the endpoints t = 0 and t = 6 the maximum is attained on the larger set {eeᵀ ⊗ c : c arbitrary}.

**Extension to Sym²(ℂ⁸) = (10,1,3) ⊕ (6,1,1).** This is not needed for the theorem on W. It is the record's
Theorem B (`phase0/P0_RESULTS.md`), and the referee re-derived it numerically: for H = H₁₀ + H₆,
F(H) = F(H₁₀) + (3/2) x² ‖H₁₀‖² ‖H₆‖² + F(H₆), with F(H₆) ≤ (5/4) x² ‖H₆‖⁴ (identity checked to 2×10⁻¹⁴). Since
(3/2) x² < 2 F(SM) and (5/4) x² < F(SM), the bound F ≤ F(SM) ‖H‖⁴ holds on all of Sym²(ℂ⁸) for 0 ≤ t ≤ 6, with
equality only for H₆ = 0. The pure sextet is a second, much lower local maximum.

## 2. Four invariants

At unit norm define

- u₂ = tr G² = Σ_ik |G_ik|²,
- u₃ = tr G Gᵀ = Σ_ik (G_ik)² = ‖B‖², where B = Σ_i A_i ⊗ A_i,
- u₄ = tr ρ²,
- u₅ = Σ_ik tr[(A_i† A_k)²] (real).

Elementary facts: u₂ ≤ 1 with equality iff G has rank one iff the A_i are pairwise proportional (H = A ⊗ c);
u₄ ≤ 1 with equality iff ρ has rank one; u₃ ≥ 0, and for H = A ⊗ c with unit factors u₃ = |c·c|².

## 3. Step 1: closed form

**F = x² (¾ + u₂ + 2u₄) + y² (1 + ½u₂ + ½u₃) + 2xy (2u₄ − 2u₅ − ½u₂ + ½u₃).**

- SU(2) block. Re⟨J_j H, J_k H⟩ = δ_jk − Re G_jk, so the block contributes y² tr(1 − Re G)² = y² (1 + tr(Re G)²)
  = y² (1 + ½u₂ + ½u₃).
- Mixed block. ⟨T_a H, J_j H⟩ = 2 tr(T_a L_j) with the Hermitian matrices L_j = −i Σ_ik ε_jik A_k A_i†. With
  Σ_a (tr T_a X)² = ½ (tr X² − ¼ (tr X)²): Σ_a,j (2 tr T_a L_j)² = Σ_j [2 tr L_j² − ½ (tr L_j)²]. Contracting the
  ε's gives Σ_j tr L_j² = u₄ − u₅ and Σ_j (tr L_j)² = u₂ − u₃. The block enters F twice.
- SU(4) block. By the Casimir decomposition (the record's Theorem A, re-derived independently here) the SU(4)
  block is (15/4) P₃₅ + (3/4) P₂₀′ − (1/4) P₄₅, where P_R is the weight of H ⊗ H on the SU(4) type R. The
  antisymmetric weight is P₄₅ = ½ (1 − u₂). The D-term identity Σ_a ⟨H, T_a·H⟩² = (3/2) P₃₅ − (3/2) P₂₀′ − ½ P₄₅
  = 2u₄ − ½ fixes the other two. The result is ¾ + u₂ + 2u₄.

Numerical check: closed form against a brute-force sum over explicit generators, 200 random points at four
coupling pairs, largest difference 3.6×10⁻¹⁵.

At the Standard-Model point u₂ = u₄ = 1, u₃ = u₅ = 0, which gives F(SM). Subtracting:

(F(SM) − F)/x² = (1 − t + t²/2)(1 − u₂) + (2 + 4t)(1 − u₄) + 4t u₅ − (t + t²/2) u₃.   (★)

## 4. Step 2: the lemma

**Lemma (sum of minors).** u₃ − u₅ ≤ 1 − u₄.

Equivalently, with n_{ab;cd} = Σ_i (A_i,ac A_i,bd − A_i,ad A_i,bc), the sum of the 2×2 minor tensors of the A_i:
Σ_abcd |n_{ab;cd}|² ≤ 2 [(tr ρ)² − tr ρ²]. The proof does not use the symmetry of the A_i, the number of
matrices or their size.

*Proof.* Let 𝔸 = (A₁ | A₂ | A₃): ℂ⁴ ⊗ ℂ³ → ℂ⁴ be the 4×12 matrix with 𝔸(e_c ⊗ f_i) = A_i e_c, and Γ = 𝔸†𝔸.
The nonzero spectrum of Γ is that of ρ = 𝔸𝔸†.

(i) By Cauchy–Binet, ‖Λ²𝔸‖²_HS = tr Λ²Γ = e₂(spec ρ) = ½ (1 − u₄).

(ii) Let ι: Λ²ℂ⁴ → Λ²(ℂ⁴ ⊗ ℂ³), ι(u ∧ v) = Σ_i (u ⊗ f_i) ∧ (v ⊗ f_i). Then
(Λ²𝔸) ι (e_c ∧ e_d) = Σ_i A_i e_c ∧ A_i e_d = Σ_{a<b} n_{ab;cd} e_a ∧ e_b, so
‖(Λ²𝔸) ι‖²_HS = ¼ Σ_abcd |n_{ab;cd}|² = ½ (u₃ − u₅). (Σ |n|² = 2u₃ − 2u₅ by direct contraction, for any A_i,
with u₃ and u₅ written as the corresponding index contractions.)

(iii) ι†ι = 3·1, so ιι† = 3Π with Π the orthogonal projector onto the image of ι. Hence
½ (u₃ − u₅) = 3 tr[(Λ²Γ) Π].

(iv) If Γ = Σ_m γ_m |ψ_m⟩⟨ψ_m| with orthonormal ψ_m, then Λ²Γ = Σ_{m<n} γ_m γ_n |ψ_m ∧ ψ_n⟩⟨ψ_m ∧ ψ_n| and the
ψ_m ∧ ψ_n are unit vectors. So tr[(Λ²Γ) Π] = Σ_{m<n} γ_m γ_n ‖Π(ψ_m ∧ ψ_n)‖².

(v) For unit vectors ψ, φ ∈ ℂ⁴ ⊗ ℂ³ (orthonormality is not needed): ‖Π(ψ ∧ φ)‖² ≤ 1/3, and the bound is
attained. Indeed ‖Πξ‖ = sup_β |⟨ι(β), ξ⟩|/√3 over unit
β = Σ_{c<d} β_cd e_c ∧ e_d. Writing ψ_i ∈ ℂ⁴ for the i-th slice of ψ, ⟨ι(β), ψ ∧ φ⟩ = Σ_i ψ_iᵀ β̄ φ_i, so
|⟨ι(β), ψ ∧ φ⟩| ≤ ‖β‖_op Σ_i ‖ψ_i‖ ‖φ_i‖ ≤ ‖β‖_op. A complex antisymmetric matrix has singular values in equal
pairs (s₁, s₁, s₂, s₂), so 1 = Σ_{c<d} |β_cd|² = s₁² + s₂² and ‖β‖_op ≤ 1.

(vi) Therefore ½ (u₃ − u₅) ≤ 3 · ⅓ · Σ_{m<n} γ_m γ_n = tr Λ²Γ = ½ (1 − u₄). ∎

Numerical checks: the inequality on 4000 random tuples of rectangular matrices of mixed sizes and counts;
adversarial maximisation of the ratio of the two sides for 3 × (4×4) general and symmetric matrices (largest ratio
1 − 4×10⁻¹⁰); step (v) on 20 000 random draws (largest value 1 + 7×10⁻¹⁶).

In terms of the Casimir pieces the lemma reads p_(20′,1) ≤ ½ p_(20′,5) + ⅓ p_(45,3): the one piece whose
coefficient exceeds the top one for √3 − 1 < t < 6 cannot be populated without populating two pieces that cost
more.

**The lemma is not new mathematics.** The referee pointed out a two-line route through a classical inequality:
by the triangle inequality ‖Σ_i Λ²A_i‖ ≤ Σ_i ‖Λ²A_i‖ = Σ_i e₂(A_i A_i†)^{1/2}, and by the superadditivity of
E_k^{1/k} on positive semidefinite matrices (Marcus and Lopes, Canad. J. Math. 9 (1957) 305; citation from memory,
to be checked) Σ_i e₂(A_i A_i†)^{1/2} ≤ e₂(ρ)^{1/2}. The chain was confirmed on 5000 random tuples. What is new is
its use here.

**The lemma cannot be replaced by positivity of quartic invariants (added 24 Nov, later the same day;
unrefereed).** The five weights of H⊗H and the nine weights of H⊗H̄ are non-negative, and the nine are linear in
the five. Maximising Σ k_R p_R under those fourteen constraints is a linear programme. Its optimum equals the
highest-weight value exactly for t ≤ 0.73 and exceeds it by 1.1 % at t = 0.91, 1.7 % at t = 1 and 10 % at t = 6
(`working/census/c4_ps_lp.py`, `c4_output.txt`; COMPUTER-ASSISTED). So between √3 − 1 and 6 the theorem needs an
inequality that is not a consequence of those positivities; the lemma is one. The same obstruction appears for the
126 of SO(10) (`SO10_126_reduction.md`).

## 5. Step 3: conclusion

In (★) write 4t u₅ − (t + t²/2) u₃ = −4t (u₃ − u₅) + (3t − t²/2) u₃ and use the lemma:

(F(SM) − F)/x² ≥ (1 − t + t²/2)(1 − u₂) + 2 (1 − u₄) + (t/2)(6 − t) u₃.

Since 1 − t + t²/2 = ½ [(t − 1)² + 1] > 0, every term is non-negative for 0 ≤ t ≤ 6. This is items 1 and 3.

Equality for 0 < t < 6 forces u₂ = 1, u₄ = 1 and u₃ = 0. Then H = A ⊗ c with unit factors, ρ = AA† has rank one,
so the symmetric matrix A has rank one and A = eeᵀ (A = uvᵀ symmetric forces v ∝ u), and u₃ = |c·c|² = 0, so c is
null. Unit null vectors of ℂ³ form one orbit of SO(3). This is item 2. The orbit is the highest-weight orbit of
(10,1,3), of dimension 9 = 18 − 9.

For H = eeᵀ ⊗ c with c real and unit: u₂ = u₃ = u₄ = u₅ = 1, and (★) gives (F(SM) − F)/x² = 3t − t²/2. This is
item 4 and agrees with the record's counterexample, tr M⁴(D5) − tr M⁴(S-inv) = 2y(6x − y).

Numerical checks: (★) against brute force to 1.6×10⁻¹⁴; adversarial minimisation of the difference between (★)
and the lower bound at t = 0.3, 0.907, 1.28, 3, 5.9 (smallest value +9×10⁻¹², never negative); direct multistart
maximisation of F at t = 0.906 (the physical value at m_R), 1.28, 3 and 5.9 returns F(SM) from 30, 30, 30 and 18
of 30 starts and nothing higher, and at t = 6.5 returns the real-c point, 88.25 against F(SM) = 86.625.

## 6. Consequences for the note

- The second bullet of the Proposition ("numerically, not proved") can be replaced by a theorem covering the
  whole range 0 < y/x < 6.
- The lower bound of item 3 is a quantitative gap. For 0 < t < 6 the maximum is non-degenerate apart from the
  nine orbit (Goldstone) directions. This does not follow from the bound alone and needs a second-order
  computation, which the referee did: the 50 transverse directions split 36 + 12 + 2, with 1 − u₄ positive on 48
  and u₃ positive on the two eeᵀ ⊗ c̄ directions. Numerically the Hessian of F on the sphere has exactly 9 zero
  modes and 50 definite ones at t = 0.05, 0.906, 3, 5.5, 5.99; 11 zero modes at t = 0 and t = 6; two wrong-sign
  modes at t = 6.5. The transverse eigenvalues of the Hessian of F(SM) − F at x = 1 are 4t(6 − t) (×2),
  8 + 4t + 2t² (×6), 12 + 8t (×12), 8 + 16t (×18) and 12 + 12t + 2t² (×12); these closed forms are fitted to the
  numerical spectrum at five couplings, not derived. At the physical ratio the softest transverse mode is 13.3.
- The value 6 is sharp and has a simple meaning: it is where a real SU(2)_R direction (which keeps a U(1) of
  SU(2)_R but breaks B − L completely) overtakes the null direction (which keeps hypercharge).
