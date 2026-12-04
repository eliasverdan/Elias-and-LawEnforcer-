# Results: the Chamseddine–Connes–Mukhanov two-sided identity with the derived finite Dirac operator (Q3b, 2026-09-18)

Non-canonical; no gate. Follows Q3 of RESULTS_2026-09-18_qg_tests.md. Script `scripts/qg_q3b_ccm_dirac.py`; output `results/qg_q3b_output.txt`; numbers `results/qg_q3b_numbers.json`.

Background. In arXiv:1411.0977 the two-sided equation (1/n!)⟨Z[D,Z]ⁿ⟩ = γ, with Z = 2EJEJ⁻¹ − 1 and E = ½(1+Y₊) ⊕ ½(1+iY₋), is formulated with D the Dirac operator of the manifold. The paper does not treat a product with a finite space and says nothing about a finite Dirac operator (checked on the ar5iv text on 2026-09-18: "physical applications will follow in a separate publication"). On the derived triple the Dirac operator is D = D_M ⊗ 1 + γ_M ⊗ D_F with D_F the Yukawa and Majorana blocks of reading A, so [D, Z] = γ^μ∂_μZ + γ_M ⊗ K with K := [D_F, Z], and the question is whether the terms containing K drop out of the normalised trace. If they do, the volume quantisation holds exactly with matter; if not, it holds only to leading order in the fermion masses over the quantum-of-geometry scale.

Finite model. At a point, ∂_μZ is free data: Z_μ := dZ(dy_μ, dy'_μ) for four tangent vectors dy_μ, dy'_μ to the two spheres. Take Euclidean 4×4 gammas γ^μ and γ_M = γ¹γ²γ³γ⁴, and evaluate T := (1/4!) tr_F[Z (Σ_μ γ^μ ⊗ Z_μ + γ_M ⊗ K)⁴]/N as a 4×4 spinor matrix, decomposed in the Clifford basis {1, γ^μ, γ^{μν}, γ^μγ_M, γ_M} (sixteen coefficients). With K = 0 the identity reads T = (a ε(y,dy) + b ε(y',dy')) γ_M with the other fifteen coefficients zero. The orientation convention of Q3 with a = b = ½ (E' = ½(1 − iY')) is used; the paper's own convention (a = −b) is run as well. D_F is the one-family Dirac block of RESULTS_2026-09-17_connes_lott_elsner.md (neutral bidoublet directions, masses m_u, m_d) and the Majorana block of norm w, taken from the Connes–Lott scripts.

## FROZEN BLOCK (written before the run)

Q3b.1 Control (PASS/FAIL). With K = 0 the finite model reproduces T = (aε + bε′)γ_M with a, b as in Q3.3, the other fifteen coefficients below 10⁻¹⁰. This certifies that the internal trace kills the non-antisymmetric spinor structures in the model.

Q3b.2 Structural vanishing (PASS/FAIL). The pure-K coefficients, tr_F(Z K⁴) and tr_F(Z K²), vanish for every D_F: K anticommutes with Z because Z² = 1, so K maps each eigenspace of Z to the other, and tr(Z K^{2j}) = tr₊((AB)^j) − tr₋((BA)^j) = 0 by cyclicity, with A, B the two off-diagonal blocks of K. Prediction: PASS for the Yukawa block, the Majorana block and their sum, at 10⁻¹².

Q3b.3 Mixed terms (the substantive item). The coefficients with one, two or three factors of K and the rest Z_μ. I have no analytic argument either way. Prediction, low confidence: they do not all vanish for the Yukawa block; the coefficient of γ_M is unchanged (it is the pure-Z_μ term), and non-zero coefficients appear along γ^{μν} (two factors of K) and along γ^μ or γ^μγ_M (odd numbers). For the Majorana block alone the odd-K coefficients vanish (K_maj is off-diagonal in the colour chirality and Z is block-diagonal), the even ones may not. Recorded either way; INFORMATIVE unless every mixed coefficient vanishes, in which case Q3b.3 is a PASS and the identity is exact with matter.

Q3b.4 Scaling (INFORMATIVE). With the masses in D_F scaled by m ∈ {1, 0.1, 0.01}, a coefficient with k factors of K scales as m^k; in the physical regime (∂Z of order the quantum-of-geometry scale M, D_F of order the fermion masses) any surviving correction is suppressed by (m_F/M)^k.

Q3b.5 (INFORMATIVE). Which parts of the derived D_F commute with the represented Clifford algebras π(C₊) and π(C₋), and with Z: reported.

Decision rule. Q3b.1 and Q3b.2 must pass for the model to be trusted. Q3b.3 decides whether the identity is exact or only leading-order on the derived triple with matter.

Not claimed: the manifold part (the degree theorem), the existence of the maps Y on a given four-manifold, the value of the quantum of volume.

---

(Results follow below; nothing above this line was edited after the run.)

---

## Results (`scripts/qg_q3b_ccm_dirac.py`; output `results/qg_q3b_output.txt`; numbers `results/qg_q3b_numbers.json`)

Two script defects were fixed between the first and the reported run, neither affecting any number: a bookkeeping error that counted the γ_M coefficient under the "vector" heading, and a leftover diagnostic print. One diagnostic was added after the first run (the alignment check, marked INFORMATIVE). The finite Dirac operators: the reading-A Yukawa block D_dir1 = 0.42 E_up + 0.907 E_dn (m_u = 0.105, m_d = 0.227 in units where the Yukawa direction has norm 1; module `scripts/cl_onefamily.py`, extracted verbatim from the three-family script) is J-real and odd but not Hermitian: it is Krein-self-adjoint, as reading A requires; the Majorana line |Jℓ⟩⟨ℓ| + h.c. of norm 1 (w = 1) is Hermitian; a Hermitian generic negative-block vector (the fst_check3 Dirac block) was run as well. The differential dZ was computed exactly (relative residual 6×10⁻¹¹ against central differences) and Z² = 1.

Q3b.1 PASS. With K = 0 the model gives T = (½ε(y,dy) + ½ε(y',dy'))γ_M in the a = b convention (coefficient 1.601111 for ε = −1.6908, ε' = 4.8930) and (½ε − ½ε')γ_M in the paper's convention; a and b separately reproduce Q3.3; the fifteen other Clifford coefficients are at most 1.3×10⁻¹⁵. So the two-sided identity holds as an operator identity in the finite model, not only for its antisymmetrised part: the symmetric spinor structures cancel.

Q3b.2 PASS. tr(ZK²)/N and tr(ZK⁴)/N are below 3×10⁻¹⁵ for every block, as predicted from the anticommutation of K with Z.

Q3b.3, mixed terms: sharper than the low-confidence prediction.
- Majorana block: every mixed coefficient vanishes (≤ 7×10⁻¹⁶ at all orders k = 1..4). The Majorana mass drops out of the identity exactly.
- Reading-A Yukawa block: exactly one structure survives, the k = 1 term with a vector (γ^σ) coefficient of size 2.15×10⁻² (norm-1 block, the tangent frame of the run); the k = 2, 3, 4 terms vanish (≤ 2×10⁻¹⁵), and so do the scalar, 2-form, axial and γ_M parts at k = 1. Yukawa plus Majorana gives the same single term.
- Hermitian generic block: axial-vector (γ^σγ_M) terms at k = 1 (6.72) and k = 3 (3.38) and nothing else. Whether the surviving odd term is a vector or an axial vector is decided by the Hermiticity type of the block: Krein-self-adjoint gives a vector at first order only, Hermitian gives an axial vector at first and third order.
- In every case the γ_M coefficient is exactly unchanged (1.601111 with and without K): the volume-form part of the identity is untouched by matter.
- Both orientation conventions give the same structure.

So with matter the identity reads (1/4!)⟨Z[D,Z]⁴⟩ = (½ε + ½ε′)γ_M + γ^σJ_σ, with J linear in the Yukawa block and cubic in ∂Z (an axial vector with a cubic companion for a Hermitian block). Q3b.3 is INFORMATIVE as frozen: the identity is not exact as an operator identity, but its failure is confined to one odd Clifford component at first order in the Yukawa block, and the volume form is exact.

Q3b.4 (INFORMATIVE). The k = 1 coefficient scales as 2.15×10⁻², 2.15×10⁻³, 2.15×10⁻⁴ for m = 1, 0.1, 0.01, the higher orders staying at 10⁻¹⁵: the correction carries one power of m_F/M.

Q3b.5 (INFORMATIVE). The reading-A Yukawa block commutes exactly with the represented colour algebra π(C₋) and not with π(C₊) (commutator norm 1.41); the Majorana line commutes with neither (1.0 and 1.0); the generic block behaves like the Yukawa block.

Alignment check (INFORMATIVE, added after the run). For the generic Hermitian block, whose Yukawa direction is a vector d in the index space of C₊, placing the sphere point at y = d/|d| makes every odd-order term vanish (≤ 1.4×10⁻¹⁶ at k = 1, 0 at k = 3), while a generic y gives 15.5 and 5.0. This is consistent with the surviving term being the pullback by Y of the interior product of the sphere's volume form with the Yukawa direction, which vanishes where Y is aligned with that direction; this reading is an interpretation supported at one point, not a proof, and it was not tested for the two-direction reading-A block.

## Verdict

The Chamseddine–Connes–Mukhanov volume quantisation survives the derived finite Dirac operator in the sense that matters: the volume form is exactly unchanged, the Majorana sector drops out completely, and the Yukawa block contributes a single first-order term, vector-valued, suppressed by m_F/M, which vanishes when the quantum-of-geometry map is aligned with the Yukawa direction. Read as an operator equation, the paper's condition with matter acquires one extra constraint, J_σ = 0, which in reading A says that the map Y and the fibre vector of the Dirac operator point the same way; in reading A the Yukawa directions are four of the five generators of C₊, so this is a statement about the fibre. The signs, the two algebras and now the compatibility with the Yukawa and Majorana sectors are all supplied by the fibre; what remains open is the manifold part.

Not claimed: the manifold part and the degree theorem; the identification of J with a pullback form beyond the numerical alignment check; anything about the value of the quantum of volume.
