# Finite spectral triple check for the (6,4) metric-bundle fibre (2026-09-15)

Scripts: `fst_check.py` (KO survey), `fst_check2.py` (algebra, order zero, Casimirs), `fst_check3.py` (finite Dirac operator, inner fluctuations, equalizer), `fst_check4.py` (invariant closure, hypercharge). All numerical, 32×32 complex matrices, tolerances 10⁻⁸ to 10⁻⁷; random real coefficients where a generic element is needed; one family. Every "verified" below means the script prints the stated numbers.

## What was built

The fibre tangent V = Sym²(T*X) with the DeWitt form of inertia (6,4) is written as the graded tensor product Cl(6,4) = Cl(6,0) ⊗̂ Cl(0,4) on S = S(V₊) ⊗ S(V₋) = ℂ⁸ ⊗ ℂ⁴. The Cartan datum is the choice of which six directions carry Hermitian gammas (V₊) and which four carry anti-Hermitian ones (V₋); the standard inner product on S is then positive and the compact bivectors Γ_aΓ_b with a, b in the same block are anti-Hermitian, the mixed ones Hermitian (the 24 boost directions of the symmetric pair). Two block chiralities χ₊ (colour block) and χ₋ (weak block) give the fibre chirality γ_F = χ₊χ₋.

## Results

**1. KO-dimension (Part 1).** Searching all products of gammas for a Clifford-compatible antilinear J (JΓ_aJ⁻¹ = ηΓ_a for all a, η = ±1):

| algebra | η = +1 | η = −1 |
|---|---|---|
| Cl(6,4) | J² = +1, Jγ = −γJ: **KO-6** | J² = −1, Jγ = −γJ: KO-2 |
| Cl(4,6) (same branch, opposite overall sign of G) | KO-2 | **KO-6** |
| Cl(7,3) | J² = −1, Jγ = +γJ: KO-4 | KO-4 |
| Cl(3,7) | KO-4 | KO-4 |

So the negative-trace DeWitt branch (inertia {6,4}) admits the KO-6 real structure that the Connes–Chamseddine finite geometry requires, whichever overall sign convention is used for the Clifford algebra, and the positive-trace branch (inertia {7,3}) never does. This sharpens the finite-algebra paper's statement ("the (7,3) branch is quaternionic") and removes a convention worry: the selection is of the inertia class, not of a sign convention.

**2. Real structure and grading (Part 2).** For Cl(6,4) with η = +1, J = Γ₀Γ₂Γ₄Γ₇Γ₉ ∘ conj. Verified: J² = +1; J anticommutes with γ_F (KO-6); J anticommutes with χ₊ and commutes with χ₋. So J swaps the two halves of the colour block (4 ↔ 4̄) while preserving the weak chirality: **particle/antiparticle conjugation is the chirality of the colour block**, and left/right is the chirality of the weak block. The Connes–Chamseddine finite Hilbert space, grading and real structure are exactly (S, γ_F, J).

**3. The finite algebra (Part 2).** The real even Clifford algebras of the two blocks have real dimensions 32 and 8 and commute with their block chiralities: Cl⁰(V₊) ≅ M₄(ℂ) (with the volume element of V₊ as the complex unit, acting as ±i on 4 and 4̄) and Cl⁰(V₋) ≅ ℍ_L ⊕ ℍ_R. Hence A_F = M₄(ℂ) ⊕ ℍ_L ⊕ ℍ_R is the even Clifford algebra of the polarised fibre; it is not put in by hand.

**4. Order zero forces the bimodule (Part 2).** The direct-sum algebra must act with orthogonal supports. With the Clifford J and b^o = Jb*J⁻¹:
- M₄(ℂ) on the χ₊ = −1 sector, ℍ_L⊕ℍ_R on the χ₊ = +1 sector: order-zero residual 4×10⁻¹⁸ (the Connes–Chamseddine bimodule);
- the conjugate assignment: 3×10⁻¹⁸;
- M₄(ℂ) on the χ₋ = +1 sector, ℍ⊕ℍ on the χ₋ = −1 sector: residual 0.1, fails.
So order zero selects the two conjugate Cartan assignments, as the finite-algebra paper states, and the reason is now explicit: the right action of M₄(ℂ) must land on the other colour-chirality half.

**5. Gauge group and the 16 (Part 2).** π(A_F) has real dimension 40; its anti-Hermitian part has dimension 22 = u(4) ⊕ su(2) ⊕ su(2); unimodularity removes the u(1), leaving the 21 Pati–Salam generators. On S, the Casimirs (normalised so that C₂(4) = 15/8 and C₂(2) = 3/4) give: γ_F = +1 sector = (4,2,1) ⊕ (4̄,1,2), the 16, with the weak doublet on the 4 half and the R doublet on the 4̄ half; γ_F = −1 sector its conjugate.

**6. Finite Dirac operator and inner fluctuations (Parts 3–4).** A Chamseddine–Connes-type D_F was built from fibre data: a Dirac block D_dir = i Σ_b y_b (1 ⊗ γ_b) with y a real vector in V₋ (odd in the weak block, colour-diagonal, Hermitian, J-commuting; the Yukawa direction is a real 4-vector in the negative block, i.e. the real form of the (2,2) bidoublet), plus a Majorana block on the Segre line ℓ = e_{I=4} ⊗ e_{ȧ} ∈ (4,2_R) (the ν_R direction): D_maj = |Jℓ⟩⟨ℓ| + h.c. Verified: D_F is Hermitian, odd, J-commuting.

Inner fluctuations with a, b running over a basis of π(A_F):
- first order a[D_F, b]: complex dimension 24 (8 from the Dirac block, 16 from the Majorana block);
- second order â[A₁, b̂] with â = JaJ⁻¹: complex dimension 128;
- physical (self-adjoint, J-commuting) directions: first order 24 real, second order 72 real; the invariant closure of both has real dimension 80.

Decomposition of the invariant closure under su(4) ⊕ su(2)_L ⊕ su(2)_R, with the u(1) ⊂ u(4) charge squared as an extra label:

| (C₂ su4, C₂ L, C₂ R, q²) | real dim | multiplet |
|---|---|---|
| (0, 3/4, 3/4, 0) | 8 | one complex bidoublet Φ in (1,2,2) |
| (5/2, 0, 0, 4) | 12 | one complex (6,1,1) |
| (9/2, 0, 2, 4) | 60 | one complex (10,1,3) |

The second-order space alone is (10,1,3) ⊕ (6,1,1) = Sym²(2_R ⊗ 4), 72 real, exactly the H_{ȧIḃJ} field of Chamseddine–Connes–van Suijlekom and the "72-real space" the corpus records in contract row S64-MAJFORK. The Dirac-induced space alone is the invariant bidoublet. The first-order Majorana-induced space (16 real, the Σ_{ȧI} field of CCvS) is not gauge-invariant by itself (residual 0.4) and its physical projection lies inside the H space (dimension of the union is 72, not 88): Σ is the rank-one slice of H, which is the "composite H = ΣΣ" scenario of the 2015 CCvS paper. Nothing else appears. This is the "confirm Pati–Salam with the CCvS Higgs content and nothing else" check, passed for the CC-form D_F.

**7. First-order condition and hypercharge (Parts 3–4).** The real dimension of the equalizer {a ∈ A_F : [[D, a], b^o] = 0 ∀ b}:
- Dirac block only: 40 (the whole algebra; the Dirac block respects order one);
- Majorana line on the Segre orbit (ν_R): **24**;
- Majorana line of Schmidt rank two: **13**;
- full D_F: 24.
These are the finite-algebra paper's numbers, reproduced independently. The 24-dimensional equalizer has M₄-projection of dimension 20 (block-diagonal M₃(ℂ) ⊕ ℂ on the ν_R colour line, residual 6×10⁻¹⁶), ℍ_L-projection 4 and ℍ_R-projection 2 (diagonal (λ, λ̄) on the two R states), with 20 + 4 + 2 − 24 = 2 identifications: the ℂ inside M₄ and the ℂ inside ℍ_R are the same element (rank 2 over ℝ). That is ℂ ⊕ ℍ ⊕ M₃(ℂ) with Connes' shared ℂ, i.e. the hypercharge U(1) emerging from the ν_R Majorana direction.

## What this establishes and what remains input

Established: given the almost-commutative framework (a finite spectral triple with real structure, inner fluctuations as the origin of gauge and Higgs fields), the finite data (A_F, H_F, J, γ) are derived from the DeWitt Clifford module plus the Cartan datum, with KO-dimension 6, the Pati–Salam gauge group after unimodularity, one 16 per family, and the CCvS Higgs content; the first-order condition along the ν_R direction reduces the algebra to the Standard Model's with hypercharge as the shared ℂ. The metric bundle's job in this reading is precisely to explain the finite geometry that Chamseddine, Connes and van Suijlekom take as input.

Inputs that remain: the framework itself (the fluctuation principle is a postulate); the Cartan datum (a point of SO(6,4)/(SO(6)×SO(4)), 24 parameters; contract row S0-KREIN says it is not canonical); the direct-sum rather than tensor-product algebra structure (this is what "almost-commutative" means); the form of D_F (colour-diagonal Dirac block plus a rank-one right-handed Majorana line; a generic odd J-real operator gives more Higgs fields); the number of families; all Yukawa values.

Two observations for the next step. The Dirac Yukawa direction is a real vector y ∈ V₋; the only rotation-invariant direction in V₋ is the conformal mode, and a Yukawa along it is SU(2)_diag-symmetric, giving m_u = m_d and m_ν = m_e per family at the matching scale, which is wrong at face value; so the fibre cannot fix the Yukawa direction by isotropy alone. And the gauge-coupling boundary condition of the spectral action, with this Higgs content, is the calculation of CCvS 2015 ("Grand unification in the spectral Pati–Salam model"), which is where this route lives or dies.

## Correction (2026-09-16, from step two)

The sentence in section 6 that the Dirac Yukawa family matrices are "real symmetric" describes only the restricted ansatz D_dir = i Σ_b (1 ⊗ γ_b) ⊗ Y_b, which puts the same family matrix on the left-to-right and right-to-left blocks. The general odd, Hermitian, J-commuting Dirac block is X^{LR} ⊗ Y + X^{RL} ⊗ Y† on the particle sector with the conjugate on the antiparticle sector, and Y is then an arbitrary complex matrix (the Chamseddine–Connes structure); with the same-matrix ansatz Y is forced Hermitian and the vacuum up- and down-type masses become equal. The Majorana entries are symmetric. See step2_result.md, section 3.
