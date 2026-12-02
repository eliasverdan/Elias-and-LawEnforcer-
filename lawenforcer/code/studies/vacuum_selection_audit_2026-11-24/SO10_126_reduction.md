# SO(10), 126: is the SU(5) orbit the maximum of tr M_V⁴? Status: NOT PROVED; reduced to one matrix inequality

24–25 November 2026. Scripts and outputs: `working/census/` (`crossing.py`, `c1`–`c7`). Refereed once
(`working/referee2.txt`, own construction and code in `working/referee2/`): SOUND WITH CORRECTIONS, one must-fix
(a false sentence about multistart runs, corrected in Section 3), all findings applied here. The referee's two
lemmas are in Section 2(h).

**Status in one line.** The claim "the highest-weight orbit of the 126 (the ν_Rν_R direction, unbroken SU(5)) maximises
tr M_V⁴ at fixed norm" is **not proved**. It is now reduced to a single explicit inequality between two matrix
invariants. That inequality holds numerically with a 46 % margin, is proved with a constant four times too large,
is proved exactly for a class of states that misses the dangerous direction, and **cannot** be proved by the
method that settles the easy cases.

Labels: [T] proved; [CA] exact identity verified by computer; [N] numerical; [Conj] conjecture.

## 1. Setting

One coupling. H in the 126, |H| = 1, M_ab = Re⟨T_aH, T_bH⟩ over the 45 generators, F(H) = tr M². Normalisation: the
generators of the 16 have eigenvalues ±½ (tr T_aT_b = 4δ_ab on the 16, 70δ_ab on the 126). At the highest-weight vector
the vector spectrum is 5 (×1), 1 (×20), 0 (×24), so F(hw) = 45.

Write H as a symmetric 16×16 matrix S (the 126 is the part of Sym²(16) orthogonal to the ten matrices Γ_a; the Γ_a
are symmetric, with tr Γ_aΓ_b† = 16δ_ab). Then tr SS† = 1 and tr SΓ_a† = 0 for all a. Define

- ρ = SS† (a 16×16 density matrix),
- T_ab = tr(SΓ_a†SΓ_b†) (a complex symmetric traceless 10×10 matrix: the 54 in H⊗H).

The highest-weight orbit is S = χχᵀ with χ a pure spinor: ρ has rank one and T = 0.

## 2. Exact results

**(a) Channel form [T, given the standard decomposition of Sym²(126)].** Sym²(126) = 54 ⊕ 1050 ⊕ 4125 ⊕ 2772 and
F = 165 p₅₄ + 21 p₁₀₅₀ − 3 p₄₁₂₅ + 45 p₂₇₇₂, where p_R ≥ 0 are the weights of H⊗H in each part (sum 1) and
p₂₇₇₂ = 1 on the highest-weight orbit. The 54 has a larger coefficient than the top part, so the simple Casimir
argument fails. The claim is equivalent to

  p₅₄ ≤ (1/5) p₁₀₅₀ + (2/5) p₄₁₂₅.

**(b) Closed form [T, given the same decomposition].** For every unit H in the 126,

  **F = 13 + 32 tr ρ² + ‖T‖²**, ‖T‖² = Σ_ab |T_ab|².

Both sides are quartic invariants of type (2,2). That space is four-dimensional because Sym²(126) has four parts,
each once (Schur). The referee closed the argument in exact arithmetic: in the Fock basis the generators and the
Γ_a are Gaussian-integer matrices, the identity holds exactly at eight Gaussian-integer points of the 126, and the
4×4 matrix of the four invariants at four of them has non-zero determinant, so the identity holds identically
(`working/referee2/r5_exact.py`). The two auxiliary relations 1 − tr ρ² = (5/8)p₅₄ + (3/4)p₁₀₅₀ + (3/2)p₄₁₂₅ and
‖T‖² = 140 p₅₄ are floating-point fits with residual below 10⁻¹⁵ in both constructions (`c5`) [CA].

**(c) The claim in matrix form.** F ≤ 45 for all H is therefore **equivalent** to

  **‖T‖² ≤ 32 (1 − tr ρ²)**  for all symmetric S with tr SS† = 1 and tr SΓ_a† = 0.

Read as physics: T is the "pairing" of the state with itself through a vector index, 1 − tr ρ² is its impurity as a
spinor bilinear. Both vanish on the highest-weight orbit; the claim is that the pairing can never grow faster than the
impurity.

**(d) The inequality needs the constraint, in either form [T].** On the 126, T_ab = −2 tr[Λ²S · Λ²(Γ_a†, Γ_b†)],
with Λ²(A,B)(u∧v) = (Au∧Bv + Bu∧Av)/2, so the claim says the 54 part of Λ²S is small. Off the 126 both forms fail,
at different points. For S = Γ_v/4 with v null, Λ²S lies entirely in the 54 and the exterior-power form gives
exactly 196 against 32(1 − tr ρ²) = 28, a ratio of 7, the unconstrained maximum. For S = χχᵀ with χ not a pure
spinor, the plain-trace form gives ‖T‖² > 0 against 0. So a proof must use tr SΓ_a† = 0.

**(e) No degree-four sum of squares proves it [CA].** Positivity of the weights of H⊗H (four numbers) and of H⊗H̄
(six numbers, linear in the first four through the crossing matrix in `c1_output.txt`, which the referee
rationalised and reproduced) gives a linear programme whose optimum is 2475/47 = 52.66, not 45. Precisely: no
certificate 45 − F = Σ a_R p_R + Σ b_S q_S with non-negative coefficients exists, and every degree-(2,2) sum of
squares reduces to that form after averaging over the group. The dual of the programme is itself a theorem:
F ≤ 2475/47 for every unit H. The same obstruction holds for Pati–Salam: the programme proves that theorem only
for g_R²/g_4² ≤ √3 − 1 = 0.73 (`c4_output.txt`; reproduced by the referee and by the census), not at the physical
0.91. The lemma in `PROOF_trM4_maximum.md` is therefore a genuinely stronger ingredient, and the 126 needs its
analogue.

**(f) Proved on the extremal-weight subspace [T].** Let f_i be the weight basis of the 16 and S = Σ z_i f_if_iᵀ (the
span of the 16 extremal weight vectors of the 126; the constraint holds automatically). Then tr ρ² = Σ|z_i|⁴. The
vector f_iᵀΓ_a†f_j is non-zero only when the weights of f_i and f_j add up to a weight ±e_k of the 10; each state has
exactly five such partners, the vector then has squared length 2 and points along that weight direction. Distinct
weight directions give orthogonal contributions, and each of the ten directions collects four pairs. So

  ‖T‖² = 16 Σ_ν |Σ_{pairs in ν} ± z_iz_j|² ≤ 64 Σ_{matched pairs} |z_i|²|z_j|² ≤ 64 Σ_{i<j} |z_i|²|z_j|² = 32(1 − tr ρ²),

by Cauchy–Schwarz over the four pairs. Equality forces a single non-zero z_i. Hence F ≤ 45 on this subspace and all
its SO(10) images, with equality only on the highest-weight orbit. Every step was rechecked by the referee. On this
subspace the largest ratio ‖T‖²/[32(1 − tr ρ²)] is exactly 1/3, at |z_i|² = 1/16, which is the SO(5)×SO(5) point
below. **The subspace therefore misses the dangerous direction**, where the ratio is 7/13, and its images fill at
most 72 of the 251 dimensions of the unit sphere.

**(g) Strict local maximum [CA].** The Hessian of F on the unit sphere at the highest-weight vector has eigenvalues
−128 (×190), −96 (×30), −32 (×10) and 0 (×22 = 21 orbit directions + the radial one). Reproduced by the referee from
the analytic second variation.

**(h) The pairing is bounded by the impurity, with a constant four times too large [T; the referee's lemmas, which
I rechecked line by line].** In a Takagi frame S = Σ s_i f_if_iᵀ put a_i = s_i², c_ij = f_iᵀΓ†f_j ∈ ℂ¹⁰, and split
T = T_o + T_d into the pairs i ≠ j and the diagonal terms.

- *Fact.* |c_ij|² ≤ 2 for all unit f_i, f_j, because the 10×10 Gram matrix f_iᵀΓ_a†Γ_b f̄_i = δ_ab + iA_ab is
  positive semidefinite, so its largest eigenvalue is at most 2.
- *Lemma A (no constraint).* ‖T_o‖² ≤ 16 Σ_{i≠j} a_ia_j |c_ij|² ≤ 32(1 − tr ρ²). Proof: ‖T_o‖² is a quadratic form
  in u_(ij) = s_is_j with the entrywise square of Π_(kl),(ij) = c̄_kl·c_ij; Π is 16 times a projector, so the
  Schur test gives Σ_b |Π_ab|² = 16 Π_aa, and Π_aa = |c_ij|² ≤ 2. Consequence: the inequality (c) holds for every
  S whose Takagi vectors are pure spinors, which contains (f) without a weight basis.
- *Lemma B (uses the constraint).* ‖T_d‖² ≤ 32(1 − tr ρ²) on the 126. Proof: with P_ik = c̄_ii·c_kk and
  t_i = P_ii ≤ 2, the constraint Σ s_k c_kk = 0 gives s_iP_ii = −Σ_{k≠i} s_kP_ik, hence
  a_iP_ii² ≤ (1 − a_i)(16t_i − t_i²) ≤ 28(1 − a_i); the off-diagonal terms give at most 4(1 − tr ρ²).
- *Corollary.* ‖T‖² ≤ 128(1 − tr ρ²) for every S in the 126, hence F ≤ 45 + 96(1 − tr ρ²).

This proves the qualitative statement and not the claim. The two pieces are extreme at different points: at the
Spin(7) point T = T_d exactly (ratio 7/13), at the SO(5)×SO(5) point T = T_o exactly (ratio 1/3). The conjectured
sharp constant is the larger of the two separate suprema, so the pieces compete for one budget instead of adding,
and a proof has to capture that competition, which the triangle inequality does not.

## 3. Numerical picture

- **F has at least two local maxima.** The highest-weight orbit (F = 45) is the global maximum in every search:
  24 of 24 of my starts, 32 of the referee's 34. The other 2 of the referee's runs ended on the SO(5)×SO(5) orbit,
  which is a strict local maximum with F = 25 (Hessian −48 ×100, −32 ×25, −16 ×100, 0 ×27; the zero modes are
  exactly the orbit, the phase and the radial direction). My earlier sentence that multistart "always ends on the
  highest-weight orbit" was wrong. [N]
- The sharp constant appears to be 7/13 of what is needed: sup ‖T‖²/[32(1 − tr ρ²)] = 0.53846 = 7/13 (`c6`; the
  referee's own optimiser, 135 starts, did not beat it). It is reached only from structured starts; all 40 of the
  referee's dense random starts ended at the local maximum 1/3 of this ratio, so the evidence for 7/13 rests on
  the structured starts. [N] Equivalent forms of the conjectured sharp statement:
  ‖T‖² ≤ (224/13)(1 − tr ρ²); p₅₄ ≤ p₁₀₅₀/10 + p₄₁₂₅/5; F ≤ 45 − (192/13)(1 − tr ρ²). [Conj]
- Special points (all with rational weights; unbroken algebras verified by the referee from the stabiliser):

| Point | Unbroken group | (p₅₄, p₁₀₅₀, p₄₁₂₅, p₂₇₇₂) | Vector spectrum | F | Nature |
|---|---|---|---|---|---|
| highest weight, S = χχᵀ, χ pure | SU(5) | (0, 0, 0, 1) | 5; 1 ×20 | 45 | global maximum (numerical), strict local maximum |
| nearest competitor, S ∝ the 126 part of ξξᵀ, ξ maximally impure | Spin(7) | (1/35, 2/7, 0, 24/35) | 16/7 ×7; 1; ½ ×16 | 291/7 = 41.57 | degenerate critical point, not a local maximum |
| maximal pairing, S = unitary/4 | SO(5)×SO(5) | (1/14, 0, 25/42, 1/3) | 1 ×25 | 25 | strict local maximum |

  The competitor is 7.6 % below the highest-weight orbit; there ρ has eigenvalues 7/8, 1/56 (×7), 0 (×8). The
  search for further extreme points and further local maxima was not completed.

## 4. Why the Pati–Salam proof does not carry over

The Pati–Salam lemma treats the field as a linear map from colour space to colour ⊗ isospin, takes its second
exterior power, and bounds the isospin-singlet part of a decomposable two-vector by 1/3. That splitting of a colour
index from an isospin index is not SO(10)-covariant: in the 16 the two are fused. The natural SO(10) analogue is the
second exterior power of S itself, which gives the identity T_ab = −2 tr[Λ²S · Λ²(Γ_a†, Γ_b†)]: the pairing is the 54
component of Λ²S, and the claim becomes "the 54 carries at most 1/7 of ‖Λ²S‖² when S has no 10 component"
(numerically at most 1/13). The unconstrained bound is 1, so the whole content is in how the constraint enters, and
I did not find the argument.

## 5. What would close it

1. A proof of ‖T‖² ≤ 32(1 − tr ρ²). In a Takagi frame S = Σ s_i f_if_iᵀ, with c_ij = (f_iᵀΓ_a†f_j)_a ∈ ℂ¹⁰:
   T = Σ_{i<j} s_is_j (2c_ijc_ijᵀ − c_iic_jjᵀ − c_jjc_iiᵀ), the constraint is Σ s_ic_ii = 0, the ten-dimensional
   Fierz identity gives c_ii·c_ii = 0, c_ii·c_ij = 0, c_ii·c_jj = −2c_ij·c_ij, and Σ_j |c_ij|² = 10. Target:
   ‖T‖² ≤ 64 Σ_{i<j} s_i²s_j². There is a factor 13/7 = 1.86 of room. Section 2(h) proves each half separately;
   what is missing is the cross term between pairs and diagonal terms, where the constraint must be used. The
   cleanest unused form of the constraint is Σ_a Γ_a S̄ Γ_a = 0 (the five-form property; referee). The lemmas are
   not degree-four sums of squares, so the obstruction of 2(e) does not apply to this route.
2. Failing that, a second-level (degree six) sum-of-squares certificate. It is a finite computation, but the
   isotypic decomposition of Sym³(126) (341 376 dimensions) makes it hours per sample point on this machine; not
   attempted.

## 6. Consequence for the audit

The table of groups in `REPORT.md` keeps SO(10) 126 as NUMERICAL, now with the structure above: global maximum
numerically, a second local maximum at F = 25, and a rigorous bound F ≤ 45 + 96(1 − tr ρ²). The new closed form
gives a one-line statement of what the gauge loops prefer in SO(10): they maximise purity and pairing together, and
the SU(5) direction wins because pairing is bounded by impurity.
