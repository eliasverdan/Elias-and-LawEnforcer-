# Results: the Connes–Lott–Elsner bosonic action for the derived Pati–Salam triple (2026-09-17)

Status: non-canonical workplan result; no gate opened. Script `scripts/cle_action.py`; printed output `results/cle_output.txt`; numbers `results/cle_numbers.json`. Reading A throughout: finite triple (A_F, S, D_F) with J = J₊, finite Krein form χ₋, composed with the West-coast Lorentzian base by the Bizi–Brouder–Besnard rules, so that on the total space β_tot = β_M⊗χ₊ and J_tot = J_M⊗J₊γ_F (RESULTS_2026-09-17_fermionic_action.md).

## Setting (derived by hand before running; the script verifies each step)

Connes–Lott: universal forms π(a₀ da₁⋯da_k) = a₀[D,a₁]⋯[D,a_k]; junk J² = π(d(ker π ∩ Ω¹)) = {Σ[D,a_i][D,b_i] : Σ a_i[D,b_i] = 0}; Ω²_D = π(Ω²)/J²; connection ρ ∈ Ω¹_D, curvature θ = P⊥(dρ + ρ²) with P⊥ the projection onto the complement of the junk; Elsner/BBB Lorentzian version: Krein adjoints, projection orthogonal for the Krein trace form (requires it non-degenerate on the junk), action ℒ_b = −Tr_z(θ×θ) with z positive commuting with π(A), Jπ(A)J⁻¹ and D.

On the almost-commutative total space, with D = D_M⊗1 + χ_M⊗D_F, every finite 1-form appears as χ_M⊗ρ_F, so:
- Krein self-adjointness of χ_M⊗ρ_F (β_tot = β_M⊗χ₊, χ_M^× = −χ_M) is χ₊ρ_F†χ₊ = −ρ_F: colour-even (bidoublet-type) 1-forms are anti-Hermitian, colour-odd (Σ-type, particle→antiparticle) 1-forms are Hermitian. This agrees with the finite menu condition χ₋ρ†χ₋ = ρ.
- The curvature splits into (2,0) (gauge field strength), (1,1) (covariant derivatives of ρ_F, with base factor γ^μχ_M) and (0,2) (1⊗(dρ_F + ρ_F²)). The (1,1) junk vanishes identically for any almost-commutative product (the kernel condition Σh_ic_i = 0 with one-form coefficients h_i gives Σh_i[D_F,c_i] = [D_F,Σh_ic_i] = 0); the (0,2) junk is C^∞(X)⊗J²_F; the (2,0) junk is the usual symmetric part.
- Base traces: Tr_M((γ^μχ_M)^×(γ^νχ_M)) = −4η^{μν}, Tr_M(1) = 4. Hence, with ⟨A,B⟩_K := Tr_F(χ₊A†χ₊B) on finite operators,
  ℒ ⊃ 4 η^{μν}⟨D_μρ_F, D_νρ_F⟩_K − 4⟨θ_F, θ_F⟩_K,  θ_F = P⊥(dρ_F + ρ_F²),
  so the kinetic metric of the finite scalars is 4⟨E_i,E_j⟩_K, positive on colour-even directions and NEGATIVE on colour-odd ones, and the potential is V = 4⟨θ_F,θ_F⟩_K, positive on colour-even 2-forms and negative on colour-odd ones.
- z must commute with D_F; the Majorana block links the particle and antiparticle sectors, so z is a scalar; the gauge kinetic normalisation is then the trace form Tr_F(χ₊π(T)†χ₊π(T)) on the gauge generators.

---

## FROZEN BLOCK (written before the script was run)

E1. dim_ℝ π(Ω¹_F) = 48 (the 24 complex dimensions of step one); dim π(Ω²_F) and dim J²_F unknown, to be recorded.

E2. The Krein trace form ⟨·,·⟩_K is non-degenerate on J²_F, so the Lorentzian junk projection exists. Expected YES (BBB state this for QED and the Standard Model; no argument either way for Pati–Salam). Kill criterion 1 of NOTE_2026-09-17_dynamical_routes.md.

E3. z is forced to be a scalar; the gauge trace form gives equal normalisation for su(4), su(2)_L and su(2)_R (each 2δ_ab in the CC representation, left action): the Connes–Lott analogue of g₄ = g_L = g_R.

E4. Kinetic metric on the physical Ω¹_D (Krein-self-adjoint, J-real): positive definite on the 8 bidoublet directions, negative definite on the 16 Σ directions. If so, the Majorana-induced scalar Σ is a ghost in the Lorentzian Connes–Lott–Elsner action and cannot be a dynamical field; the consistent truncation freezes the Majorana line in D_F and keeps the bidoublet only.

E5. Potential on the bidoublet with the Majorana line frozen: bounded below (the quartic ‖P⊥(ρ²)‖² is positive); the quadratic term at ρ = 0 is 8⟨P⊥dE_k, P⊥dE_l⟩_K, which receives NEGATIVE contributions from the colour-odd cross terms [D_dir,a][D_maj,b] unless they lie in the junk. Prediction: if they survive the projection, ρ = 0 (i.e. Φ̃ = D_F) is not the minimum and the vacuum is displaced; otherwise ρ = 0 is the global minimum as in the Euclidean Connes–Lott model. Unknown which; to be recorded. Kill criterion 2: no colour- and charge-preserving minimum.

E6. The Higgs mass ratio m_H/m_t from the CLE potential and kinetic metric (Goldstone directions removed) is a number the model fixes; no prediction is frozen for its value.

---

(Results follow below; nothing above this line was edited after the run.)

---

## Results (`scripts/cle_action.py`; printed output `results/cle_output.txt` (five configurations) and `results/cle_output_quick.txt` (generic configuration with the Goldstone count); numbers `results/cle_numbers.json`)

Two script defects were fixed before the reported runs and are recorded here: (i) the field space was first defined with an extra J-reality condition on ρ ∈ π(Ω¹), which is wrong (only ρ + JρJ⁻¹ is J-real; the Connes–Lott action is built from ρ alone), and gave 2 accidental directions instead of 24; (ii) the pseudo-inverse used to lift bidoublet elements to universal forms inverted numerical-noise singular values (cutoff added). Neither touches the frozen block. The Dirac block is a random neutral (Q_em-preserving) unit-norm element of the colour-singlet (1,2,2) of the (6,6) menu (seed 5), so that m_ν = m_u = 0.1051 and m_e = m_d = 0.2268, √(m_u²+m_d²) = 0.25; the Majorana line is the projection of the Euclidean D_maj onto the menu, norm 1.414.

E1. dim_ℝ π(Ω¹_F) = 48 (kernel of π on universal 1-forms: 1552); dim_ℝ π(Ω²_F) = 88; dim_ℝ J²_F = 72, of which 40 colour-even and 32 colour-odd; dim Ω²_D = 16. PASS on the frozen part (48); the rest recorded.

E2. The Krein trace form ⟨A,B⟩_K = Re Tr(χ₊A†χ₊B) restricted to the junk has 40 positive, 32 negative and 0 zero eigenvalues (range [−1, +1]): non-degenerate. The Krein-orthogonal projection exists (⟨junk, P_K X⟩_K = 9×10⁻¹⁶, P_K idempotent). PASS. Kill criterion 1 not triggered: the Connes–Lott–Elsner action exists for this triple.

E3. The commutant of π(A_F), its opposite and D_F is ℂ·1 (real dimension 2; without D_F it is ℂ⁴, one complex scalar per bimodule block), so z is a scalar. With Killing-normalised generators (Tr_fund(T²) = −½ on the 4 and on the 2) the gauge kinetic form ⟨T,T⟩_K is 2δ_ab on su(4), su(2)_L and su(2)_R alike and positive definite: the Connes–Lott normalisation gives g₄ = g_L = g_R. PASS.

E4. The Connes–Lott field space (Krein-self-adjoint part of π(Ω¹)) has real dimension 24 = 8 colour-even (the bidoublet (1,2,2), anti-Hermitian) + 16 colour-odd (the Majorana-induced Σ-type 1-forms, Hermitian). The kinetic metric 4⟨E_i,E_j⟩_K is +4·1 on the bidoublet and −4·1 on the Σ directions: 8 positive, 16 negative eigenvalues. PASS as predicted: in the Lorentzian Connes–Lott–Elsner action the Majorana-induced scalar has a negative kinetic term and cannot be a dynamical field. The consistent truncation freezes the Majorana line in D_F and keeps the bidoublet; gauge invariance of the truncation is then that of the subgroup preserving the Majorana line (dimension 13), not of the full U(A_F), whose other generators move D_F into the Σ directions.

E5. Potential on the bidoublet with the Majorana line frozen, V = 4⟨P⊥(dρ+ρ²), P⊥(dρ+ρ²)⟩_K (quartic polynomial, checked against direct evaluation to 3×10⁻¹⁴):

- Every colour-odd part of dρ lies in the junk: after the Krein projection the colour-odd norm of P⊥(dE_k) is 10⁻¹⁵ for all eight basis elements. Hence the predicted negative quadratic contributions are absent, the Krein-projected potential coincides exactly with the Euclidean Connes–Lott potential (identical Hessians), V ≥ 0 with V(0) = 0, the global minimum found numerically is 0 (to 10⁻¹⁶), and V is bounded below (minimum on the sphere |φ| = 10 is +2.2×10³). The vacuum is ρ = 0, i.e. Φ̃ = D_F: the Connes–Lott vacuum is the input Dirac operator, as in the classical model. Kill criterion 2 not triggered: the minimum preserves colour and charge because D_F does.
- Spectrum at the vacuum (mass² = eigenvalues of (2K)⁻¹H, kinetic metric K = 4·1), five configurations, masses in units of √(m_u²+m_d²) = 0.25:

| Dirac block | dim field space | massive modes (charge) | massless modes | of which Goldstones |
|---|---|---|---|---|
| generic, m_d = 2.16 m_u | 8 | 0.58 (neutral), 0.83, 0.83 (charged pair), 1.53 (neutral) | 4 | 3 (of the 13-dim Majorana-preserving group; residual 10⁻¹⁵) → 1 physical |
| m_d = 3 m_u | 8 | 0.44, 0.82, 0.82, 1.57 | 4 | 3 → 1 physical |
| single doublet, m_d = 0 | 8 | 0.92, 0.92 (charged), 1.69 (neutral) | 5 | (3) → 2 physical |
| degenerate, m_u = m_d | 4 | 1.41 (= 2 m_u) | 3 | |
| no Majorana line | 8 | 1.41 | 7 | 5 (all gauge directions inside the bidoublet) → 2 physical |

In units of m_u the generic massive modes are 1.39, 1.98, 1.98, 3.64. Along the massless directions the potential grows quartically (V(½v) = 0.018, V(v) = 0.29), so they are flat at tree level only at the origin. The physical massless mode in the generic case is neutral: the relative phase of the up-type and down-type vacuum values, the accidental U(1) of the tree-level two-doublet potential. Without the Majorana line the potential has a single massive (radial) mode √2·√(m_u²+m_d²) and two physical flat directions (relative modulus and phase of the two vacuum values); the Majorana line lifts the relative modulus and produces the charged and second neutral masses. This is the Connes–Lott analogue of the doublet splitting of the spectral action.
- The Dirac block D_dir itself does not lie in the field space (the bidoublet 1-forms and the menu's (1,2,2) are different real forms of the same representation), so the "switch off the vacuum" direction is not available to the field; the vacuum cannot relax to zero.

E6. Recorded, not predicted: the scalar masses are of the order of the fermion masses of the same family, as in every Connes–Lott model, with the ratios in the table. For the third family (m_b ≪ m_t) the spectrum is close to the single-doublet row: a charged Higgs at 0.92 m_t, a neutral at 1.69 m_t, and a massless neutral pseudoscalar; no neutral scalar near 125 GeV appears at tree level for one family. INFORMATIVE: one family, tree level, no running, no three-family spread.

## Verdict

- The Lorentzian Connes–Lott–Elsner action exists for the derived triple (E2) and reproduces the unification-type gauge normalisation (E3). Both kill criteria of NOTE_2026-09-17_dynamical_routes.md are passed.
- Its only genuinely Lorentzian effect is the sign of the Majorana-induced scalar's kinetic term (E4): Σ is a ghost. The Σ/H composite scenario therefore has no consistent Lorentzian Connes–Lott dynamics; the Majorana mass must be a fixed entry of D_F. On the bidoublet the Lorentzian and Euclidean potentials coincide (E5).
- With the Majorana line frozen, the Connes–Lott potential is non-negative with the input Dirac operator as its vacuum, gives the charged and neutral scalars masses of order the fermion masses fixed by the up/down spread, and leaves one neutral pseudoscalar massless at tree level. As a Higgs-mass mechanism this is the classical Connes–Lott situation, not an improvement on the spectral action; as an existence result for a Lorentzian bosonic dynamics of the derived triple it is positive.
- What would change the picture: three families (the potential depends on the mass spread across families, and the massless mode may be lifted), and the a₂-type mass terms that the spectral action supplies and Connes–Lott does not. Neither is computed here.

Not claimed: a Higgs-mass prediction; a Lorentzian spectral action; a resolution of the doublet-splitting tuning; anything about the H field beyond its rank-one slice Σ.

