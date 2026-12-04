# Results: Lorentzian finite geometry of the (6,4) fibre, Tests 1–3 (2026-09-16)

Status: non-canonical workplan result. Executes HANDOFF_PROMPT.md §4–§6. Does not open a gate; does not touch canon/, gates/, paper/ or the ledger. Scripts in `scripts/` (`test1_bbb_signature.py`, `test2_sm_stabiliser.py`, `test3_spacetime_complex_structure.py`); every printed number quoted below is from those scripts unless labelled "by hand". Environment: Python 3.11.9, numpy 2.3.3, scipy 1.16.2, run in the foreground with `python -u` from inside `scripts/`.

---

## FROZEN BLOCK (written before any test computation was run)

### Test 1 — Bizi–Brouder–Besnard signature (handoff §4)

Frozen expectation (handoff, verbatim): "exactly one finite combination composes correctly; it is J₋ with the West-coast β (the colour-block chirality), giving finite (m,n) = (2,2) and total (6,0), which is the (7,7) class of Y."
Frozen criterion (handoff, verbatim): "PASS if one combination reproduces the direct total and it is one of the paper's admissible Lorentzian finite types; FAIL if none does or if only the Euclidean J₊ does. Report all four combinations either way."
Handoff's predicted sign values (to be verified, not assumed): κ″ = +1 always; κ = +1 for β = χ₋ and κ = −1 for β = χ₊; ε = +1 for J₊, −1 for J₋; ε″ = −1 for both.

Executor's pre-run note (written after reading arXiv:1611.07062 §2–3, before running): the paper's relations are J² = ε, Jχ = ε″χJ, Jη = εκ ηJ, ηχ = ε″κ″ χη (their eqs. 2–5), i.e. κ and κ″ carry the prefactors ε and ε″. The handoff's predicted κ, κ″ values are the values of the bare commutation signs; with the paper's prefactors they change. Also, the paper's West-coast fundamental symmetry is η₊ = i^{q(q−1)/2} χ^q M_as with M_as the product of the anti-self-adjoint gammas; for q = 4 this is the product of the four anti-Hermitian Γ₆…Γ₉, i.e. ∝ χ₋, not χ₊. So I expect the "(2,2), total (6,0)" combination to be (J₋, β = χ₋) rather than (J₋, β = χ₊). This is recorded here so that the outcome is judged against the handoff's frozen criterion (which is stated in terms of the direct total, not the β label) and the label discrepancy is reported separately.

Arbiter: Cl(1,3)⊗̂Cl(6,4) = Cl(7,7) on ℂ¹²⁸, spacetime factor first (γ₀ Hermitian, γ₁₂₃ anti-Hermitian), its J₊/J₋ found by `real_structures`, its η± by the paper's formulas, four signs read off directly, (m,n) from Table 1; then the paper's product formulas (7)–(9) applied to (spacetime West-coast pair (J₋, η₊ = γ₀)) × (each finite combination), compared operator-by-operator with the direct total.

### Test 2 — Standard Model as joint stabiliser of R and J_ℓ (handoff §5)

Frozen expectation: PASS on all six steps: (1) L_ℓ = {v ∈ V⊗ℂ : Γ(v)ℓ = 0} is 5-dimensional isotropic with L_ℓ ∩ L̄_ℓ = 0; (2) J_ℓ (= +i on L_ℓ, −i on L̄_ℓ) is real, J_ℓ² = −1, J_ℓᵀGJ_ℓ = G, and commutes with R = diag(+1₆, −1₄); (3) Hermitian signature of (V,G,J_ℓ) is (3,2); dim Stab(J_ℓ) ⊂ so(6,4) = 25; dim Stab(J_ℓ) ∩ (so(6)⊕so(4)) = 13; (4) that 13-dimensional algebra equals, as a subspace of End(S), the anti-Hermitian part of the step-one equalizer ℂ⊕ℍ⊕M₃(ℂ) (u(1)⊕su(2)⊕u(3)); (5) J_ℓ ∈ so(6,4) acting on the 16 has three eigenvalues with multiplicities (1,5,10); its U(1) is a combination of T_3R and T_BL; hypercharge Y = T_3R + T_BL lies in the compact stabiliser and has the Standard Model eigenvalues on the 16; (6) for a Schmidt-rank-two line, L is not 5-dimensional (not pure), no complex structure.
Frozen criterion (handoff): FAIL if J_ℓ is not real or not G-compatible, or if the stabiliser dimensions differ. Tolerances 10⁻⁸–10⁻⁷.

### Test 3 — spacetime data and compatible complex structures on V (handoff §6)

Frozen expectation: SO₀(1,3): V = 1⊕9, NO; SO(3): V = 1⊕1⊕3⊕5, NO (the 5 is odd-dimensional of real type); SO(2): YES with a continuous non-canonical family (parameters to be counted); null little group E(2): NO invariant complex structure, but the null 4-plane N_v of F2 and a Dirac (generalised-complex) structure L with L ∩ L̄ ≠ 0 exist; Weyl-spinor stabiliser: NO on the full V.
Frozen criterion (handoff): "PASS/FAIL here means the table is complete and each entry is proved (a representation-theoretic argument or an explicit obstruction), not that the answer is yes." Each entry is decided by the numerical solution of the linear system {J : [J, h] = 0 ∀ h ∈ 𝔥, JᵀG + GJ = 0} intersected with J² = −1, plus the decomposition of V into 𝔥-irreducibles by Casimir/weight computation, and a representation-theoretic proof in the text.

---

(Results follow below; nothing above this line was edited after the runs.)

---

## Test 1 — results (`scripts/test1_bbb_signature.py`, output `results/test1_output.txt`, numbers `results/test1_signs.json`)

**Conventions read from the paper** (arXiv:1611.07062 §2–3, ar5iv text, fetched 2026-09-16). Cl(p,q): p gammas square to +1 and are Hermitian, q square to −1 and are anti-Hermitian. χ = i^{(p−q)/2}γ₁…γ_{2ℓ}. Fundamental symmetries η₊ = i^{q(q−1)/2}χ^q M_as (product of the anti-self-adjoint gammas; all gammas Krein-self-adjoint) and η₋ = i^{p(p+1)/2}χ^p M_s (all gammas Krein-anti-self-adjoint). J₊γ = γJ₊, J₋γ = −γJ₋. Relations J² = ε, Jχ = ε″χJ, Jη = εκ ηJ, ηχ = ε″κ″ χη. Table 1: (κ or ε, κ″ or ε″) = (1,1) → 0, (−1,−1) → 2, (−1,1) → 4, (1,−1) → 6. Table 2: West-coast (J₋, η₊): (m,n) = (p+q, p−q); East-coast (J₊, η₋): (p+q, q−p); North (J₋, η₋) and South (J₊, η₊): m = −p−q. Tensor product (their eqs 7–9): χ = χ₁⊗̂χ₂, J = J₁χ₁^{|J₂|} ⊗̂ J₂χ₂^{|J₁|}, η = i^{|η₁||η₂|} η₁χ₁^{|η₂|} ⊗̂ η₂χ₂^{|η₁|}; dimensions add mod 8. Lorentzian 4-manifold (4,6); admissible finite QED spaces (2,2) for ε₂ = −1 and (6,6) for ε₂ = +1; totals (6,0) and (2,4).

**Part A, the finite space Cl(6,4).** The paper's χ equals +γ_F. Independent search reproduces fst_check2's J₊ and J₋ = γ_F J₊ up to sign. The paper's η₊ = −χ₋ (Krein sign of all Γ: +1) and η₋ = +χ₊ (Krein sign −1). So the handoff's labels are reversed relative to the paper: the West-coast fundamental symmetry is the weak-block chirality χ₋, the East-coast one is the colour-block chirality χ₊. Four combinations, signs from eqs (2)–(5), bare commutation signs in brackets:

| J | β | ε | ε″ | κ | κ″ | (m,n) | [J·β, β·χ] |
|---|---|---|---|---|---|---|---|
| J₊ | χ₊ | +1 | −1 | −1 | −1 | (2,6) | [−, +] |
| J₊ | χ₋ | +1 | −1 | +1 | −1 | (6,6) | [+, +] |
| J₋ | χ₊ | −1 | −1 | +1 | −1 | (6,2) | [−, +] |
| J₋ | χ₋ | −1 | −1 | −1 | −1 | (2,2) | [+, +] |

Table 2 check: West-coast (J₋, η₊ ∝ χ₋) gives (p+q, p−q) = (10,2) ≡ (2,2) ✓; East-coast (J₊, η₋ ∝ χ₊) gives (10,−2) ≡ (2,6) ✓. The handoff's predicted sign values (κ″ = +1 always; κ = +1 for χ₋, −1 for χ₊) are the bare commutation signs; with the paper's prefactors ε, ε″ they become κ″ = −1 always and κ as in the table. ε and ε″ were as predicted.

**Part B, Cl(1,3) with γ₀ Hermitian.** η₊ = −γ₀, η₋ = −γ₁γ₂γ₃ (Krein signs +1, −1). (J₋, η₊): signs (1,−1,−1,1) → (4,6) ✓ the paper's Lorentzian value. (J₋, η₋) also (4,6); (J₊, ·) → (4,2).

**Part C, the total Cl(7,7) on ℂ¹²⁸ (spacetime factor first).** Clifford relations verified; χ_tot = +χ_st⊗γ_F; both J₊ and J₋ exist (J² = +1 for both: Majorana–Weyl); η₊(7,7) = +γ₀⊗χ₊, η₋(7,7) ∝ γ₁γ₂γ₃⊗χ₋. Signs and (m,n): West (J₋,η₊) and East (J₊,η₋): (1,1,1,−1) → **(6,0)**; North (J₋,η₋) and South (J₊,η₊): (1,1,−1,−1) → (2,0). Table 2 agrees.

**Part D, composition by the paper's product rule** with the West-coast base pair (J₋, η₊ = −γ₀) of Cl(1,3) (|J₁| = 1, |η₁| = 1):

| finite (J₂, β₂) | (m₂,n₂) | composed J | composed η | composed (m,n) | arithmetic (4+m₂, 6+n₂) |
|---|---|---|---|---|---|
| (J₊, χ₊) | (2,6) | not a Clifford real structure | not a fundamental symmetry of Cl(7,7) | (6,4) | (6,4) |
| (J₊, χ₋) | (6,6) | not a Clifford real structure | η₊ | (2,4) | (2,4) |
| (J₋, χ₊) | (6,2) | J₋ | not a fundamental symmetry | (2,0) | (2,0) |
| (J₋, χ₋) | (2,2) | J₋ | η₊ = γ₀⊗χ₊ | **(6,0)** | (6,0) |

The arithmetic sum rule holds in all four cases (as the paper proves), but only (J₋, χ₋) composes to the Clifford real structure and the Krein fundamental symmetry of Cl(7,7) itself; its composed (m,n) = (6,0) equals the directly computed West-coast total. Note the reconciliation with the handoff's intuition: the total fundamental symmetry is γ₀⊗χ₊, which does carry the colour-block chirality on the fibre factor, while the finite triple's own fundamental symmetry is χ₋; the difference is the factor χ₂^{|η₁|} in eq. (9), since η₁ = γ₀ is odd.

**Part E, verdict against the frozen criterion: PASS.** Exactly one finite combination reproduces the direct total, it is J₋ (J² = −1) with finite (m,n) = (2,2), which is the paper's admissible Lorentzian type for ε₂ = −1, and the total is (6,0), the (7,7) class of Y. The Euclidean J₊ does not compose. Correction to the frozen expectation: the fundamental symmetry of the selected finite space is χ₋ (weak-block chirality; the paper's η₊), not χ₊. Consistency check: the paper's own QED finite space (§8) has η₂ = diag(−σ₃, σ₃) = −1 on the left-chirality states and +1 on the right-chirality ones, particle and antiparticle alike, i.e. the weak chirality, and χ₂ of γ_F type: the same structure.

## Test 2 — results (`scripts/test2_sm_stabiliser.py`, output `results/test2_output.txt`, numbers `results/test2_numbers.json`, J_ℓ saved in `results/test2_Jl.npy`)

Spinor representation ρ(X) = ¼Σ(XG)_{ab}Γ_aΓ_b verified: |[ρ(X),Γ(v)] − Γ(Xv)| = 1.8×10⁻¹⁵; compact generators anti-Hermitian.

1. dim L_ℓ = 5; max |G(L,L)| = 0.0; rank [L, L̄] = 10 (L ∩ L̄ = 0). **PASS.**
2. J_ℓ real (max |Im| = 1.0×10⁻¹⁷), J_ℓ² = −1, J_ℓᵀGJ_ℓ = G, [J_ℓ, R] = 0, J_ℓ ∈ so(6,4): all True; block form: pairs (e₀e₁)(e₂e₃)(e₄e₅) on V₊ and (e₆e₇)(e₈e₉) on V₋. **PASS.**
3. Hermitian form on L: eigenvalues (−1,−1,1,1,1), signature (3,2). dim Stab(J_ℓ) = 25; dim Stab(J_ℓ) ∩ (so(6)⊕so(4)) = 13; closed under brackets. **PASS.**
4. Equalizer: real dim 24, anti-Hermitian part 13. tot(equalizer_anti) has dimension 13, of which exactly 12 lie in the bivector algebra so(6)⊕so(4) ⊂ End(S) and the thirteenth direction is the centre of u(4), which acts on S as the 6-vector iχ₊ (tot(eq_anti) ⊂ bivectors ⊕ ℝ·iχ₊: True); dim [tot(eq_anti) ∩ ρ(stab_c)] = 12; dim of the sum = 14. The unimodular anti-Hermitian equalizer has dimension 12, equals tot(eq_anti) ∩ bivectors, and lies inside ρ(stab_c); ρ(stab_c) = (unimodular equalizer) ⊕ ℝ·ρ(J_ℓ); ρ(J_ℓ) ∉ tot(eq_anti). **Literal equality of the two 13-dimensional spaces FAILS for a structural reason** (the equalizer algebra is not a subalgebra of so(6)⊕so(4): its extra u(1) is the u(4) centre, a 6-vector; the stabiliser's extra u(1) is generated by J_ℓ itself). The corrected statement holds: the 12-dimensional Standard-Model algebra is common to both, and it is exactly {X ∈ stab(J_ℓ) ∩ (so(6)⊕so(4)) : ρ(X)ℓ = 0} (step 4b: dim 12, equal to the unimodular equalizer; ρ(J_ℓ)ℓ = 2.5iℓ, |Yℓ| = 1.1×10⁻¹⁶). Against the frozen criterion (J_ℓ real and G-compatible, stabiliser dimensions 25 and 13): **PASS with this correction.**
5. ρ(J_ℓ) on the 16: eigenvalues i(−2.5, −0.5, 1.5) with multiplicities (1, 10, 5): 1 ⊕ 10 ⊕ 5̄. ρ(J_ℓ) = 2.0000 T_3R − 3.0000 T_BL (residual 8.2×10⁻¹⁶); it commutes with su(2)_L and not with su(2)_R. Y = T_3R + T_BL ∈ ρ(stab_c) (as are T_3R, T_BL, T_3L); its eigenvalues on the 16 are i·(−2/3 ×3, −1/2 ×2, 0 ×1, 1/6 ×6, 1/3 ×3, 1 ×1), the Standard-Model hypercharges. |[Y, D_maj]| = 3.2×10⁻¹⁶ (preserved by the ν_R vacuum), |[ρ(J_ℓ), D_maj]| = 7.07 (broken). **PASS.** (Bookkeeping: ℓ itself lies in (4,1,2) ⊂ 16̄; the half-spin module on which the eigenvalues were read contains Jℓ = ν^c with charge −5/2.)
6. Schmidt-rank-two line: dim L = 1 (not pure); twenty random Weyl spinors in the 16: dim L = 1 in all cases; first-order equalizer dims 24 (Segre) vs 13 (rank two). **PASS.**

Verdict: PASS on the frozen criterion, all six steps, with step 4's "equality as subspaces" replaced by the exact statement above. Follow-on B written: NOTE_2026-09-16_sm_from_complex_structure.md.

## Test 3 — results (`scripts/test3_spacetime_complex_structure.py`, output `results/test3_output.txt`)

Setup verified: G_{−1/2} on Sym²(ℝ⁴) with η = diag(1,−1,−1,−1) has inertia (6,4); the Lorentz action δh = −(ωᵀh + hω) preserves it; the little group of v = e₀+e₃ is 3-dimensional with a 2-dimensional derived algebra of null rotations (N³ = 0).

| H | dim End_H(V) | dim centraliser in so(6,4) | invariant compatible J? | obstruction / family |
|---|---|---|---|---|
| SO₀(1,3) | 2 | 0 | NO | V = 1 ⊕ 9: Killing-Casimir eigenspaces of dims 1, 9 (odd) |
| SO(3), observer | 6 | 1 | NO | V = (1⊕1) ⊕ 3 ⊕ 5: Casimir eigenspaces of dims 2, 3, 5 (odd) |
| SO(2), observer + axis | 26 | 11 | YES | 40/40 starts converge; tangent dims {2, 4}; 5 classes of tr(Jρ(J₃)) ∈ {−8,−4,0,4,8}; 32 connected components (see below) |
| E(2), null little group | 6 | 1 | NO | centraliser nilpotent (index 3); V^N 2-dim with G of rank 1 |
| null rotations N ≅ ℝ² (Weyl-spinor stabiliser) | 12 | 5 | NO | centraliser abelian, all elements nilpotent (index 5); same V^N obstruction |

SO(2) family. Isotypic blocks: charge 0 (real dim 4, G-signature (2,2)), charge ±1 (dim 4, (2,2)), charge ±2 (dim 2, (2,0)). Invariant compatible J = J₀ ⊕ J₁ ⊕ J₂ with J₀ ∈ O(2,2)/U(1,1) (dimension 2, four components), J₁ ∈ {±i} ∪ two copies of U(1,1)/(U(1)×U(1)) (dimension 2), J₂ = ±(rotation): 4 × 4 × 2 = 32 components of dimension 2 or 4, matching the tangent dimensions found and the five tr(Jρ(J₃)) classes. Nothing canonical. Every such J has Hermitian type (3,2) (Proposition 1 of the B note), as the Hermitian-sign column confirms.

F2 verified: the induced form on N_v = v⊙T*X has rank 0 at λ = −1/2 and rank 1 (three-dimensional null part) at λ = −1, −0.3, 0; dim N_v = 4; N_v^⊥ has dimension 6 and N_v^⊥/N_v has signature (2,0); N_v is E(2)-invariant (residual 4×10⁻¹⁶); L = N_v⊗ℂ ⊕ ℂ(w₁+iw₂) is 5-dimensional, isotropic (2×10⁻¹⁶), E(2)-invariant (8×10⁻¹⁶), with dim L ∩ L̄ = 4: a Dirac structure, not a complex structure.

Verdict: the table is complete and each entry is proved (Follow-on C below): **PASS** in the handoff's sense. Outcome as expected: no canonical spacetime datum induces a compatible complex structure; the minimal datum (observer + axis) is Lorentz-violating and leaves a 32-component family.

## Follow-on C — the obstruction as a proposition

**Proposition.** Let (V, G) = (Sym²(T*_xX), G_{−1/2}) with the induced action of the Lorentz group, and let H ⊂ SO₀(1,3) be a subgroup containing either the rotation group SO(3) of some observer or the group N ≅ ℝ² of null rotations fixing some null direction (in particular H = SO₀(1,3), an observer's SO(3), the little group E(2) of a null direction, or the stabiliser of a Weyl spinor). Then V admits no H-invariant G-compatible complex structure.

*Proof.* Let J be H-invariant with J² = −1 and G(Jv,Jw) = G(v,w). (i) J commutes with every operator in the associative algebra generated by ρ(𝔥), hence preserves each eigenspace and each kernel of such an operator; a real subspace preserved by J carries the complex structure J and has even dimension. (ii) If H ⊇ SO(3): the Casimir C = Σ_iρ(J_i)² lies in that algebra and its eigenspaces are the isotypic components 5, 3 and 1⊕1, of dimensions 5, 3, 2 (computed: eigenvalues 3, 1, 0). The 5 and the 3 are odd-dimensional, contradicting (i). (For H = SO₀(1,3) the Killing-form Casimir has eigenspaces 1 and 9.) (iii) If H ⊇ N: the joint kernel V^N = ker ρ(N₁) ∩ ker ρ(N₂) is preserved by J by (i); dim V^N = 2 and G|_{V^N} has rank 1 (eigenvalues −1, 0). Since J is a G-isometry preserving V^N, it preserves the radical V^N ∩ (V^N)^⊥, which is 1-dimensional; but a 1-dimensional real subspace cannot be J-invariant. Contradiction. E(2) and the Weyl-spinor stabiliser contain N. ∎

Consequently the complex structure that selects the Standard Model inside Pati–Salam (Test 2) is internal data: it is not determined by the metric, by an observer, by a null direction or by a spinor at x. In the noncommutative-geometry reading that datum is the ν_R Majorana direction: the vector ℓ, a pure spinor, whose annihilator defines J_ℓ and whose stabiliser inside Stab(R) ∩ Stab(J_ℓ) = U(3)×U(2) is the Standard Model group (Test 2, step 4b). In the Lorentzian reading of the finite geometry (RESULTS_2026-09-16_krein_triple.md) the Majorana line is not available in D_F, so the complex structure must be posited directly. What a null direction v does give (fact F2) is the maximal null 4-plane N_v ⊂ V at λ = −1/2 and the E(2)-invariant Dirac structure L = N_v⊗ℂ ⊕ ℂ(w₁+iw₂) with real index 4; a Dirac structure with nonzero real index is a generalised-complex-type object, not a complex structure, and it has stabiliser type Levi GL(4,ℝ)×SO(2) rather than U(3,2).

## Optional exploration — the light-cone parabolic reduction (`scripts/optional_parabolic.py`, output `results/optional_parabolic_output.txt`). Report only.

Identification of (V, G) with the Clifford ℝ^{6,4}: the G-orthonormal eigenbasis of the Gram matrix in the trace-orthonormal symmetric-matrix basis (positive block first); this fixes the Cartan datum as the observer polarisation of the frame e₀. N_v is totally null in these coordinates (5×10⁻¹⁶).
- dim Stab(N_v) ⊂ so(6,4) = 31 = Levi 17 (gl(4): 16, so(2): 1) + nilradical 14 (= 4·2 + Λ²(4)).
- The 16 under the Levi: so(2) charges ±1 with multiplicities (8, 8); gl(4) dilation weights (−1, −½, 0, ½, 1) with multiplicities (1, 4, 6, 4, 1); jointly: charge +1 carries weights (−1, 0, +1) with multiplicities (1, 6, 1) = Λ^{even}(N_v), charge −1 carries weights ∓½ with multiplicities (4, 4) = Λ^{odd}(N_v). So 16 = (1+6+1) ⊕ (4+4) as expected.
- Stab(N_v) ∩ (so(6)⊕so(4)): dim 7, Killing form signature (0 positive, 6 negative, 1 null), centre 1, derived algebra 6: so(4) ⊕ so(2) (the maximal compact of the Levi GL(4)×SO(2)). On the 16: the so(4) Killing-Casimir has eigenvalues (0, 3/4, 1) with multiplicities (2, 8, 6) and the centre has charges ±1 with multiplicities (8, 8). The dimension 7 is the same for ten random SO(6)×SO(4) rotations of N_v, as it must be (the compact group acts transitively on maximal null 4-planes).
- Stab(N_v) ∩ u(3,2): dim 11, Killing form signature (6, 4, 1), centre 1, derived algebra 10 with Killing signature (6, 4, 0) and trivial centre; the same dimension 11 for ten random rotations of N_v. The centre element has eigenvalues ±0.062i on the 16 (up to normalisation, two charges of multiplicity 8).
No physical conclusion is drawn.

## Summary table

| item | frozen expectation | outcome | numbers | what it changes |
|---|---|---|---|---|
| Test 1: BBB signature | exactly one finite combination composes to the direct (7,7) total; it is J₋ with "West-coast β = χ₊", finite (2,2), total (6,0) | PASS; the combination is (J₋, β = χ₋), the paper's own η₊ (label corrected); (J₊ Euclidean) does not compose | finite (m,n): (J₊,χ₊) (2,6), (J₊,χ₋) (6,6), (J₋,χ₊) (6,2), (J₋,χ₋) (2,2); total West/East (6,0), North/South (2,0); composition reproduces (6,0) only for (J₋,χ₋) | the fibre's finite geometry has a Lorentzian reading, (2,2) with J² = −1 and Krein form ⟨·, χ₋ ·⟩ (left- and right-chirality states of opposite Krein norm), which composes with spacetime to Y's class; the Euclidean KO-6 reading does not |
| Test 2: SM as joint stabiliser | PASS on six steps; 13 = 13 equality of the equalizer and the compact stabiliser | PASS; step 4's literal equality replaced: common 12-dimensional SM algebra = stabiliser of the vector ℓ; the 13th directions differ (u(4) centre vs ρ(J_ℓ)) | dim L_ℓ = 5; type (3,2); stab dims 25, 13; 16 = 1⊕10⊕5̄ with charges (−5,−1,3)/2; ρ(J_ℓ) = 2T_3R − 3T_BL; Y = T_3R + T_BL with SM eigenvalues; rank-2 line dim L = 1 | the breaking pattern PS → SM is "choose a compatible complex structure commuting with R and a vector in its pure-spinor line", forced to type (3,2) by the signature; the discrete-sector apparatus is unnecessary for the pattern (not for the generation count) |
| Test 3: spacetime data | NO for SO₀(1,3), SO(3), E(2), Weyl stabiliser; YES non-canonical family for SO(2) | as expected; each entry proved (Follow-on C) | centralisers 0, 1, 11, 1, 5; Casimir eigenspaces (1,9), (2,3,5); V^N rank-1 radical; SO(2): 32 components of dim ≤ 4; F2: rank 0 at λ = −1/2 only | the complex structure is internal data; the Standard-Model selection cannot be geometrised by any Lorentz-covariant datum at x |
| Follow-on A: Krein triple | (no frozen criterion; questions only) | INFORMATIVE: menu = Λ²(16) = 120; Majorana blocks antisymmetric; ν_R line absent; no SM singlet in D_F; Higgs = bidoublet (+ Λ²(2_R⊗4̄) with a Majorana-type direction); bilinear symmetry = κ; proxy potential non-breaking | 240 vs 272; projection of the Majorana line 0.00; singlets 0 vs 2; second order 56 = 36 + 20; Tr(Φ²) = −1 on the Krein bidoublet | in the Lorentzian reading the seesaw, the singlet mixing that lowers m_H, and the first-order route to the SM algebra are all absent from D_F; the rule "Sym²(16) iff m = 6, Λ²(16) iff m = 2" makes the choice of reading a sharp fork |
| Follow-on B | note if Test 2 passes | written: NOTE_2026-09-16_sm_from_complex_structure.md | — | proposal-level; promotion is the human's call |
| Follow-on C | obstruction proposition if Test 3 negative | written above | — | closes "geometrise J from spacetime" routes at a point |
| Optional | 16 = (1+6+1) ⊕ (4+4) under the Levi | as expected; intersections reported | Stab(N_v) 31 = 17 + 14; ∩ compact = so(4)⊕so(2) (7); ∩ u(3,2) = 11 | none drawn |

## For a reader who has not seen this folder

Established (numerically, with the scripts named above, to 10⁻⁸ or better). The finite geometry that the (6,4) DeWitt fibre supplies admits exactly two natural real structures, J₊ (J² = +1, KO-6, the Euclidean Connes–Chamseddine triple of steps one to three) and J₋ = γ_F J₊ (J² = −1). In the Bizi–Brouder–Besnard classification of Krein spectral triples, the pair (J₋, β = χ₋), with the weak-block chirality as fundamental symmetry, is the unique choice of finite space that composes with Lorentzian spacetime (m,n) = (4,6) to the (7,7) class of the total space, (m,n) = (6,0); its finite type is (2,2), the admissible Lorentzian type of the paper, and its structure coincides with the paper's own QED example. Independently of which reading is physical, the breaking pattern Pati–Salam → Standard Model is a statement about complex structures: any G-compatible complex structure on the fibre tangent has Hermitian type (3,2) (three is half of six, two is half of four), its stabiliser is U(3,2) with maximal compact U(3)×U(2), the ν_R pure spinor supplies one such structure commuting with the polarisation, and the Standard-Model algebra is exactly the stabiliser of that spinor vector; hypercharge is T_3R + (B−L)/2 and the 16 branches as 1 ⊕ 10 ⊕ 5̄. No Lorentz-covariant spacetime datum at a point supplies such a complex structure (proved case by case); the datum is internal.

Refuted or corrected. The handoff's expectation that the Lorentzian fundamental symmetry is the colour-block chirality: it is the weak-block chirality (the colour-block one appears only in the total space's fundamental symmetry through the graded product). The expectation that the first-order equalizer's compact part coincides with the compact stabiliser of J_ℓ as 13-dimensional algebras: they share the 12-dimensional Standard-Model algebra and differ by one u(1) each. Most consequentially, in the Lorentzian (2,2) reading the Dirac-operator menu is the antisymmetric 120 of Spin(10), not 10 ⊕ 126: one-family Majorana masses vanish, there is no Standard-Model-singlet direction in D_F, hence no seesaw, no singlet-mixing repair of the Higgs mass, and no first-order-condition route to the Standard-Model algebra; the menu is Sym²(16) exactly when the finite space has m = 6 (κ = +1) and Λ²(16) when m = 2 (κ = −1). Steps one to three remain correct as the Euclidean reading.

Next decisive computation. The fork between the Euclidean (m = 6) and Lorentzian (m = 2) readings is now a single sign, κ, and it decides whether the Majorana sector exists at all. What fixes κ physically is the form of the fermionic action on the total space: the Connes–Chamseddine–Marcolli Grassmann bilinear (JΨ, DΨ), which on the total (7,7) space is symmetric (κ_tot = +1) and hence vanishes, or the Elsner/Bizi–Brouder–Besnard sesquilinear Krein form (Ψ, DΨ), which needs no J. The decisive calculation is therefore to write the one-family fermionic action of the total Lorentzian almost-commutative space Cl(1,3)⊗̂Cl(6,4) in both forms with the physical-state (Weyl) projection of Bizi–Brouder–Besnard §7, and determine which form reproduces a Lorentz-invariant Dirac Lagrangian with a Majorana ν_R mass; if only the sesquilinear form does, the Majorana entry must be sought in the total-space Dirac operator rather than the finite one, and the whole seesaw analysis of step two must be redone there. Nothing in this folder is a Higgs-mass prediction, a generation count, or a derivation of the gauge connection.

