# Results: vacuum alignment of the Majorana line with three families and seesaw-constrained Majorana matrices (2026-09-18)

Non-canonical; no gate. Continues RESULTS_2026-09-18_vacuum_alignment.md (one family: V_tree = const + 32g²w²(|d_up|²m_u² + |d_dn|²m_d²) on the PS orbit of the ν_R line; the colour direction is pure gauge; the tree minimum sits on the R-slot with the smaller Dirac mass, so the third family prefers the charged slot). Script `scripts/three_family_alignment.py`; output `results/three_family_alignment_output.txt`; numbers `results/three_family_alignment_numbers.json`.

Construction. Same machinery as the one-family script. Majorana block D_maj = (|Jℓ⟩⟨ℓ| + |ℓ⟩⟨Jℓ|) ⊗ M with M a 3×3 complex symmetric family matrix and ℓ_θ,φ = cos θ |ν_R⟩ + e^{iφ} sin θ |e_R⟩ the R-doublet direction of the lepton (colour-singlet) line; Dirac block D_dir = E_up ⊗ Y_ν + E_dn ⊗ Y_e with the neutral bidoublet directions (the alignment functional sees only the lepton slot, so the family matrices are the lepton ones). Yukawa configurations: (U) quark–lepton unified, Y_ν = Y_u, Y_e = Y_d (hierarchical, standard CKM, unification-scale ratios to y_t); (S) split, Y_e = diag(y_e, y_μ, y_τ) with physical ratios (2.9×10⁻⁶, 6.1×10⁻⁴, 1.0×10⁻²) to y_t and Y_ν = Y_u with the third entry raised to 1.44 y_t (the x ≈ 2.07 of the Higgs-mass accommodation). Majorana matrices: (a) seesaw-derived, M = Y_ν m_ν⁻¹ Y_νᵀ v², v = 174 GeV, with m_ν = U diag(m₁, m₂, m₃) Uᵀ from the PMNS angles (θ₁₂ = 33.4°, θ₂₃ = 49°, θ₁₃ = 8.6°, δ = 0 and δ = 3π/2), normal and inverted ordering, lightest mass 0, 0.01 and 0.05 eV, with the splittings Δm²₂₁ = 7.4×10⁻⁵ eV² and |Δm²₃₁| = 2.5×10⁻³ eV²; (b) diagonal hierarchies diag(ε², ε, 1) and diag(1, ε, ε²), ε = 0.05; (c) twenty random complex symmetric matrices. Only the direction of M matters for alignment; its scale w is separate.

## FROZEN BLOCK (written before the run)

A1 Formula (PASS/FAIL). V_tree(θ, φ) − V_tree(0, 0) = 32g² sin²θ [A_e − A_ν] with A_ν = Tr(MM†Y_ν†Y_ν), A_e = Tr(MM†Y_e†Y_e), independent of φ and with no cross term, certified to 10⁻¹⁰ relative in every configuration (the one-family formula with m² replaced by the family traces). The neutral slot is the tree minimum iff A_ν < A_e.

A2 Seesaw-constrained matrices (PASS/FAIL of the neutral vacuum). For every seesaw-derived M, in both Yukawa configurations, both orderings, all lightest masses and both phases, A_ν/A_e > 10³ (dominated by the third family: (y_ν3/y_τ)² ≈ 6×10³ unified, 1.3×10⁴ split), so the tree minimum is the charged slot. Prediction: the neutral vacuum FAILS for every seesaw-compatible Majorana matrix; kill criterion 2 of the dynamics note stands with three families.

A3 Which matrices would align (INFORMATIVE). The neutral slot is preferred iff M is dominated by a family whose neutrino Dirac Yukawa is below its charged-lepton Yukawa. In configuration U that is the first family only (y_u < y_d); in configuration S no family qualifies (y_ν1 = y_u > y_e), so no Majorana matrix gives a neutral tree vacuum. The reversed hierarchy diag(1, ε, ε²) is neutral in U and charged in S; the random matrices are charged in both.

A4 Depth (INFORMATIVE). (A_ν − A_e)/(‖M‖² y_t²) for the seesaw matrices, i.e. the misalignment in units of 32g²w²y_t².

Decision rule. A2 decides. If it fails as predicted, the spectral-action route's tree-level vacuum breaks electric charge for every realistic Majorana matrix, and the Majorana line needs a selection principle outside the spectral action. Loop corrections were found 100× smaller in the one-family study and are not recomputed here.

Not claimed: anything about the quark sector's alignment (the line is leptonic); the (15,2,2)-type Dirac directions beyond the third-family ratio used; loop corrections.

---

(Results follow below; nothing above this line was edited after the run.)

---

## Results (`scripts/three_family_alignment.py`; output `results/three_family_alignment_output.txt`; numbers `results/three_family_alignment_numbers.json`)

Construction certified. The three-family Dirac block is Hermitian, J-real and odd in both configurations, and the one-family Euclidean directions satisfy E = B + B† + JBJ⁻¹ + h.c. with B the particle L←R block, so the family generalisation reduces to the one-family operator for real diagonal matrices (module `scripts/align_onefamily.py`, extracted verbatim from the one-family script). The seesaw matrices were built from m_ν = U diag(m₁, m₂, m₃) Uᵀ with lightest mass 0.001, 0.01 and 0.05 eV (0.001 in place of 0 to keep m_ν invertible); their heaviest eigenvalues range from 5×10¹⁴ to 3×10¹⁶ GeV with y_t = 1 and v = 174 GeV, consistent with the seesaw scale recorded earlier.

A1 PASS. V(θ, φ) = a + b sin²θ with fit residual ≤ 10⁻¹⁴ relative to b in every case and no φ dependence, and b = 2g²(A_e − A_ν) with A_ν = Tr(MM†Y_ν†Y_ν), A_e = Tr(MM†Y_e†Y_e): the one-family formula with m² replaced by the family traces (the factor 2 in place of 32 is the normalisation of the neutral directions, whose flavour entry is 0.25 for a unit Yukawa; the four orderings of the trace give the same value for all matrices tried). The neutral slot is the tree minimum iff A_ν < A_e.

A2 FAIL of the neutral vacuum, as predicted. In all 34 cases of both configurations the tree minimum is the charged slot. For the twelve seesaw matrices A_ν/A_e = 6.4×10³ (unified) and 2.07×10⁴ (split), independent of the ordering, the lightest mass and the phase, because every seesaw-compatible M is dominated by the third family; diag(ε², ε, 1) gives the same ratios, diag(1, ε, ε²) gives 4.8×10³ and 8.3×10³, and the twenty random matrices 6.4×10³ and 2.06×10⁴.

A3 partly FAIL as frozen, and informative. The reversed hierarchy diag(1, ε, ε²) with ε = 0.05 is charged even in the unified configuration, because ε⁴y_t² still exceeds y_d²: the Yukawa hierarchy y_t/y_u ≈ 1.7×10⁵ beats any Majorana hierarchy short of M₃₃/M₁₁ < y_d/y_t ≈ 10⁻⁵, which would put the third-family right-handed neutrino below 10¹⁰ GeV and destroy the seesaw. The per-family statement holds as frozen: only the first family of the unified configuration prefers the neutral slot, and in the split configuration no family does.

A4. V(charged) − V(neutral) = −0.0625 (unified) and −0.130 (split) in units of 32g²w²y_t² for ‖M‖ = 1.

## Verdict

The kill criterion of the dynamics note stands with three families and with realistic Majorana matrices. The tree-level spectral-action potential of the derived triple places the ν_R Majorana condensate on the charged R-slot for every Majorana matrix compatible with the observed neutrino masses, in both the quark–lepton-unified and the 126-split Yukawa configurations, by a factor of 10³ to 10⁴ in the alignment functional; loop corrections were two orders of magnitude smaller in the one-family study and cannot reverse this. So the neutral vacuum, and with it the Standard Model as the stabiliser of the ν_R pure spinor, is not selected by the spectral action of the derived triple: the Majorana line needs a selection principle outside the spectral action, as the polarisation did before Q1. This is the sharpest negative result on the spectral-action route so far.

Not claimed: loop corrections with three families; the (15,2,2) Dirac directions beyond the third-family ratio used; anything about the Connes–Lott route, where the Majorana line is frozen.
