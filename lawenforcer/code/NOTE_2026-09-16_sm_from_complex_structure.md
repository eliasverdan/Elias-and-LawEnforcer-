# The Standard Model group as the joint stabiliser of the polarisation and a compatible complex structure on the (6,4) fibre tangent

Non-canonical note, 2026-09-16 (workplans/spectral_route_2026-09/). Mathematics only; numerical checks in the appendix (scripts `test2_sm_stabiliser.py`, `test3_spacetime_complex_structure.py`).

## 0. Setting and conventions

Let V be a real vector space of dimension 10 with a symmetric bilinear form G of inertia (6,4). (In the application V = Sym²(T*_xX) with the DeWitt form G_λ, λ < −1/4; nothing below uses more than (V, G).) Cl(V,G) is the Clifford algebra with v² = +G(v,v); its irreducible complex module S has dimension 32, with chirality γ_F and the two half-spin modules S^± of dimension 16. For ψ ∈ S write

  L_ψ := { v ∈ V_ℂ : Γ(v)ψ = 0 } ⊂ V_ℂ.

L_ψ is totally isotropic (Γ(v)²ψ = G(v,v)ψ). ψ is *pure* if dim L_ψ = 5, the maximal value. For a maximal isotropic L ⊂ V_ℂ with L ∩ L̄ = 0 one has V_ℂ = L ⊕ L̄, and the endomorphism J_L = +i on L, −i on L̄ is a real operator on V with J_L² = −1 and G(J_Lv, J_Lw) = G(v,w).

A *polarisation* (the Cartan datum) is R ∈ End(V) with R² = 1, G(Rv,w) = G(v,Rw), V₊ = ker(R−1) positive definite of dimension 6, V₋ = ker(R+1) negative definite of dimension 4. Its stabiliser in SO(G) ≅ SO(6,4) is SO(6)×SO(4), with Lie algebra so(6)⊕so(4) ≅ su(4)⊕su(2)⊕su(2). Given R, S = S(V₊) ⊗̂ S(V₋) = ℂ⁸ ⊗ ℂ⁴ (graded tensor product: Γ(v₊) = γ₊(v₊)⊗1, Γ(v₋) = χ₆⊗γ₋(v₋)), and S^+ = (4,2,1) ⊕ (4̄,1,2), S^− = (4,1,2) ⊕ (4̄,2,1) under Spin(6)×Spin(4) = SU(4)×SU(2)_L×SU(2)_R.

## 1. Compatible complex structures have type (3,2)

**Proposition 1.** Let J ∈ End(V) satisfy J² = −1 and G(Jv,Jw) = G(v,w) for all v,w.
(a) J ∈ so(V,G), i.e. G(Jv,w) = −G(v,Jw).
(b) Let V be regarded as a complex vector space with i·v := Jv, and put h(v,w) := G(v,w) − i G(Jv,w). Then h is a Hermitian form (ℂ-linear in v, antilinear in w, h(w,v) = conj h(v,w)) with Re h = G, and its signature is (3,2).
(c) The stabiliser of J in O(V,G) is the unitary group U(h) ≅ U(3,2), of dimension 25; its maximal compact subgroup is U(3)×U(2), of dimension 13.
(d) The set of all such J is the homogeneous space O(6,4)/U(3,2), of dimension 20.

*Proof.* (a) G(Jv,w) = G(J v, J(J⁻¹w)) = G(v, J⁻¹w) = −G(v,Jw). (b) h(Jv,w) = G(Jv,w) − iG(J²v,w) = i(G(v,w) − iG(Jv,w)) = i h(v,w); h(v,Jw) = G(v,Jw) − iG(Jv,Jw) = −G(Jv,w) − iG(v,w) = −i h(v,w) by (a); h(w,v) = G(v,w) − iG(Jw,v) = G(v,w) + iG(Jv,w) = conj h(v,w). If h has signature (r,s), choose an h-unitary basis; in the underlying real basis G = Re h is the diagonal form with 2r entries +1 and 2s entries −1. Hence (2r, 2s) = (6, 4). (c) An ℝ-linear map commuting with J is ℂ-linear; if it also preserves G = Re h it preserves Im h(v,w) = −G(Jv,w), hence h; conversely U(h) ⊂ O(G) commutes with multiplication by i = J. dim U(3,2) = 25; maximal compact U(3)×U(2). (d) O(6,4) acts transitively on compatible complex structures (Witt), with stabiliser U(3,2). ∎

So the 3 + 2 split, and with it the group U(3)×U(2) = S(U(3)×U(2)) × U(1), is forced by the signature (6,4) alone: three is half of six and two is half of four.

## 2. The ν_R line is a pure spinor whose complex structure commutes with the polarisation

Fix R. Choose e_I ∈ S(V₊) a Weyl spinor of Spin(6) (a weight vector of the 4; in the application I = 4 is the lepton colour direction) and e_ȧ ∈ S(V₋) a Weyl spinor of Spin(4) in the 2_R (in the application T_3R = +½, the ν_R slot). Put ℓ := e_I ⊗ e_ȧ ∈ (4,1,2) ⊂ S^−.

**Proposition 2.** (a) L_ℓ = L⁺ ⊕ L⁻ with L⁺ = { v ∈ V₊⊗ℂ : γ₊(v)e_I = 0 } of dimension 3 and L⁻ = { v ∈ V₋⊗ℂ : γ₋(v)e_ȧ = 0 } of dimension 2. Hence ℓ is pure.
(b) L_ℓ ∩ L̄_ℓ = 0.
(c) J_ℓ := J_{L_ℓ} is a real, G-compatible complex structure on V that commutes with R; J_ℓ = J⁺ ⊕ J⁻ with J⁺ = J_{L⁺} on V₊ and J⁻ = J_{L⁻} on V₋. Its Hermitian type is (3,2), with V₊ the positive and V₋ the negative complex subspace.
(d) A vector of Schmidt rank two in (4,1,2), e_I⊗e_ȧ + e_J⊗e_ḃ with (I,ȧ) ≠ (J,ḃ), is not pure (dim L = 1), and a generic Weyl spinor of Spin(6,4) is not pure.

*Proof.* (a) Γ(v₊ + v₋)(e_I⊗e_ȧ) = γ₊(v₊)e_I ⊗ e_ȧ + χ₆e_I ⊗ γ₋(v₋)e_ȧ = γ₊(v₊)e_I ⊗ e_ȧ ± e_I ⊗ γ₋(v₋)e_ȧ. The first summand lies in S(V₊)^{opp}⊗S(V₋) and the second in S(V₊)^{same}⊗S(V₋) (γ₊(v₊) reverses the Spin(6) chirality), so the sum vanishes iff both vanish: v₊ ∈ L⁺ and v₋ ∈ L⁻. Every Weyl spinor of Spin(6) ≅ SU(4) and of Spin(4) is pure (the pure-spinor variety is the whole projectivised half-spin module in dimensions ≤ 6), so dim L⁺ = 3 and dim L⁻ = 2 and dim L_ℓ = 5. (b) L⁺ ∩ L̄⁺ is a real isotropic subspace of the definite space V₊, hence 0; likewise for L⁻; and L_ℓ ∩ L̄_ℓ = (L⁺∩L̄⁺) ⊕ (L⁻∩L̄⁻). (c) By (a),(b), V₊⊗ℂ = L⁺ ⊕ L̄⁺ and V₋⊗ℂ = L⁻ ⊕ L̄⁻, so J_ℓ preserves V₊ and V₋, i.e. commutes with R; reality and G-compatibility are the general facts recalled in §0; on V₊ the form h restricts to a positive Hermitian form of complex dimension 3, on V₋ to a negative one of dimension 2. (d) The pure-spinor variety of Spin(10) has dimension 10 in P¹⁵, so purity is a closed condition of codimension 5; the rank-two statement is the numerical check A.6. ∎

Remark. The pure spinor ℓ carries strictly more information than J_ℓ: J_ℓ determines the line ℂℓ (as the unique line annihilated by L_ℓ) but not the vector.

## 3. The joint stabiliser and the Standard Model

Let T_3R, T_3L ∈ so(4) and T_BL := (i/2)(B−L) ∈ so(6) be the usual generators acting on S (anti-Hermitian; T_3R = (i/2)diag(1,−1) on 2_R, T_BL = (i/2)diag(1/3,1/3,1/3,−1) on the 4), and let ρ: so(6,4) → End(S) be the spinor representation, ρ(X) = ¼ Σ_{ab} (XG)_{ab} Γ_aΓ_b, characterised by [ρ(X), Γ(v)] = Γ(Xv).

**Theorem.** Let ℓ be as in §2 (I = lepton, ȧ = ν_R). Then:
(i) stab(R) ∩ stab(J_ℓ) = u(3) ⊕ u(2) ⊂ so(6) ⊕ so(4), of dimension 13, the maximal compact subalgebra of u(3,2) = stab(J_ℓ); explicitly u(3) = su(3) ⊕ u(1)_{B−L} (the stabiliser of J⁺ in so(6) ≅ su(4), i.e. of the line ℂe_I in su(4)) and u(2) = su(2)_L ⊕ u(1)_{T_3R} (the stabiliser of J⁻ in so(4) = su(2)_L ⊕ su(2)_R: su(2)_L fixes e_ȧ ∈ 2_R, and the stabiliser of its line in su(2)_R is u(1)_{T_3R}).
(ii) The centre of u(3)⊕u(2) is two-dimensional, spanned by
   ρ(J_ℓ) = 2 T_3R − 3 T_BL   and   Y := T_3R + T_BL.
   ρ(J_ℓ) generates the centre U(1) of U(3,2); on the half-spin module containing Jℓ it has eigenvalues (i/2)(−5, −1, +3) with multiplicities (1, 10, 5). Y is the hypercharge: on that half-spin module its eigenvalues are i·(1/6 ×6, −2/3 ×3, 1/3 ×3, −1/2 ×2, 1 ×1, 0 ×1), the Standard Model hypercharges of one generation.
(iii) The stabiliser of the *vector* ℓ inside u(3)⊕u(2), {X : ρ(X)ℓ = 0}, is su(3) ⊕ su(2)_L ⊕ u(1)_Y, of dimension 12: the Standard Model Lie algebra. Indeed Yℓ = 0 while ρ(J_ℓ)ℓ = (5i/2)ℓ.
(iv) (Branching.) Since Γ(L_ℓ)ℓ = 0, S = Cl(V_ℂ)ℓ = Λ•(L̄_ℓ)·ℓ, and the half containing Jℓ decomposes under ρ(J_ℓ) as Λ⁰ ⊕ Λ² ⊕ Λ⁴ of a five-dimensional complex space, i.e. 16 = 1 ⊕ 10 ⊕ 5̄ with the charges of (ii). Under u(3)⊕u(2) the five-space is (3,1) ⊕ (1,2), so Λ² = (3̄,1) ⊕ (3,2) ⊕ (1,1) = u^c ⊕ Q ⊕ e^c and Λ⁴ = (3̄,1) ⊕ (1,2) = d^c ⊕ L, Λ⁰ = ν^c, with the hypercharges of (ii). The conjugate half carries the opposite charges.

*Proof.* (i) J_ℓ commutes with R, so an element of so(6)⊕so(4) commutes with J_ℓ iff its so(6) part commutes with J⁺ and its so(4) part with J⁻; the stabiliser of an orthogonal complex structure on ℝ⁶ in so(6) is u(3), on ℝ⁴ in so(4) is u(2). The identification of the u(1) factors: the complex structure J⁺ is the one determined by the pure spinor e_I, whose stabiliser in SU(4) is the stabiliser of the line ℂe_I, i.e. U(3) with centre generated by B−L; J⁻ is determined by e_ȧ ∈ 2_R, fixed by SU(2)_L, and its stabiliser in SU(2)_R is the U(1) generated by T_3R. (ii) The centre of u(3)⊕u(2) is u(1)_{B−L}⊕u(1)_{T_3R}; ρ(J_ℓ) lies in it because J_ℓ is central in u(3,2), and the coefficients are computed in A.5 (residual 8×10⁻¹⁶); the eigenvalues in A.5. (iii) su(3) fixes the lepton colour direction, su(2)_L acts trivially on 2_R, Yℓ = (T_3R + T_BL)ℓ = (i/2 − i/2)ℓ = 0; ρ(J_ℓ)ℓ = (2·(i/2) − 3·(−i/2))ℓ = (5i/2)ℓ; so the kernel of X ↦ ρ(X)ℓ on the 13-dimensional algebra is the 12-dimensional subalgebra stated (A.4b). (iv) Standard Cartan–Chevalley construction; the charge of Λ^k is −5/2 + k. ∎

**Corollary (the breaking pattern).** SO(6,4) ⊃ SO(6)×SO(4) = Pati–Salam ⊃ U(3)×U(2) ⊃ S(U(3)×U(2)) = the Standard Model group is the chain of stabilisers of (R), (R, J), (R, ℓ): a polarisation, a compatible complex structure commuting with it, and a vector in the pure-spinor line of J. By Proposition 1 every compatible J has type (3,2); by Proposition 2 the pair (J⁺, J⁻) is the same thing as a Weyl spinor line of Spin(6) times a Weyl spinor line of Spin(4); the choices form SO(6)/U(3) × SO(4)/U(2), of dimension 6 + 2 = 8, and all are conjugate under Pati–Salam. The extra U(1) generated by J_ℓ itself is what distinguishes stab(J_ℓ) from the Standard Model; it is broken by fixing the vector ℓ (a Majorana condensate along the ν_R direction does exactly this, and preserves Y).

## 4. Remark: no spacetime datum supplies J

For V = Sym²(T*X) with G = G_{−1/2}, no compatible complex structure on V is invariant under SO₀(1,3), under an observer's SO(3), under the little group E(2) of a null direction, or under the stabiliser of a Weyl spinor; an observer together with an axis (SO(2)) admits a 32-component family of dimension up to 4, none canonical. The obstructions are elementary: an invariant J commutes with the Casimir (SO₀(1,3): eigenspaces of dimensions 1 and 9; SO(3): 2, 3, 5) or with the nilpotent null rotations (whose joint kernel is a 2-plane on which G has a 1-dimensional radical, which J would have to preserve), and a real J with J² = −1 preserves no odd-dimensional or 1-dimensional subspace. Details and numbers: RESULTS_2026-09-16_tests.md, Test 3. Hence J is internal data. A null direction v does supply the maximal null 4-plane N_v = v⊙T*X (exactly at λ = −1/2), and N_v⊗ℂ plus an isotropic line of N_v^⊥/N_v is an E(2)-invariant Dirac structure L with L ∩ L̄ = N_v⊗ℂ, not a complex structure.

## 5. What this replaces and what it does not touch

Replaced: the derivation of the breaking pattern Pati–Salam → Standard Model from a discrete sector (ADE cap, S³/T*, deck ℤ₃, Wilson lines). The pattern is the stabiliser chain of §3, forced up to conjugacy by the inertia (6,4) of the DeWitt form; the only data are a complex structure commuting with the polarisation and a vector in its pure-spinor line. In the noncommutative-geometry reading (Euclidean, KO-6) that vector is the ν_R Majorana direction, and the first-order condition reproduces the same 12-dimensional algebra (A.4b). In the Lorentzian reading of the finite geometry (RESULTS_2026-09-16_krein_triple.md) the Majorana line is not available in the finite Dirac operator, and the complex structure must be supplied as a separate datum.

Not touched: the number of generations; the origin of the gauge connection (the naturality bound and the charged-graviton argument stand); the dynamics; the Yukawa values; the Higgs mass. Nothing here is a prediction; it is a classification of what the signature forces.

## Appendix: numerical checks (`scripts/test2_sm_stabiliser.py`, output in `results/test2_output.txt`)

A.1 L_ℓ: dim 5; max |G(L,L)| = 0.0; rank [L, L̄] = 10 (so L ∩ L̄ = 0).
A.2 J_ℓ: max |Im| = 1.0×10⁻¹⁷; J_ℓ² = −1, J_ℓᵀGJ_ℓ = G, [J_ℓ, R] = 0 all True; J_ℓ|V₊ pairs (e₀,e₁), (e₂,e₃), (e₄,e₅), J_ℓ|V₋ pairs (e₆,e₇), (e₈,e₉).
A.3 Hermitian form on L: eigenvalues (−1,−1,1,1,1), signature (3,2); dim stab(J_ℓ) = 25; dim stab(J_ℓ) ∩ (so(6)⊕so(4)) = 13; closed under brackets.
A.4 Step-one equalizer (Majorana line on ℓ): real dim 24, anti-Hermitian part 13, of which 12 lie in the bivector algebra so(6)⊕so(4) on S and the thirteenth is the centre of u(4) (the 6-vector iχ₊); unimodular part = 12 = tot(equalizer) ∩ bivectors ⊂ ρ(stab); ρ(stab) = unimodular equalizer ⊕ ℝ·ρ(J_ℓ).
A.4b {X ∈ stab(J_ℓ) ∩ (so(6)⊕so(4)) : ρ(X)ℓ = 0}: dim 12, equal to the unimodular equalizer; ρ(J_ℓ)ℓ = 2.5 i ℓ; |Yℓ| = 1.1×10⁻¹⁶.
A.5 ρ(J_ℓ) on the half-spin module containing Jℓ: eigenvalues i(−2.5, −0.5, 1.5) with multiplicities (1, 10, 5); ρ(J_ℓ) = 2.0000 T_3R − 3.0000 T_BL, residual 8.2×10⁻¹⁶; Y = T_3R + T_BL, T_3R, T_BL, T_3L all in ρ(stab); Y eigenvalues (−2/3 ×3, −1/2 ×2, 0 ×1, 1/6 ×6, 1/3 ×3, 1 ×1); |[Y, D_maj]| = 3×10⁻¹⁶, |[ρ(J_ℓ), D_maj]| = 7.07; ρ(J_ℓ) commutes with su(2)_L, not with su(2)_R.
A.6 Schmidt-rank-two line: dim L = 1; twenty random Weyl spinors: dim L = 1 in all cases; first-order equalizer dims 24 (Segre) versus 13 (rank two), as in step one.
A.7 (Test 3, `test3_spacetime_complex_structure.py`): centraliser of the Lorentz algebra in so(6,4) is 0-dimensional; SO(3): Casimir eigenspaces of dimensions 2, 3, 5; SO(2): solutions found from 40/40 random starts, tangent dimensions 2 and 4, five classes of tr(Jρ(J₃)) ∈ {−8,−4,0,4,8}; E(2) and the null-rotation group: centralisers of dimensions 1 and 5, every element nilpotent (indices 3 and 5), invariant 2-plane with G of rank 1.
