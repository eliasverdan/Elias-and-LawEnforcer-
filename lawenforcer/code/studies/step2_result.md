# Step 2: spectral-action boundary conditions, one-loop unification, and the finite Dirac operator (2026-09-16)

Scripts: `gut_rg.py` (running, boundary conditions, seesaw), `dirac_menu.py` (classification of allowed finite Dirac operators; imports the step-one scripts). External calibration: Chamseddine–Connes–van Suijlekom, arXiv:1304.8050 (2013) and arXiv:1507.08161 (2015), abstracts and HTML text fetched 2026-09-16.

## 1. Gauge unification with the derived Higgs content

One-loop coefficients from the derived content (three families of 16 contribute index 2 to every factor; complex scalars weighted 1/3):

| scenario | Higgs content | (b₄, b_L, b_R) |
|---|---|---|
| composite | Φ(1,2,2) + Δ(4̄,1,2) | (−31/3, −3, −7/3) |
| general | Φ + Δ + H[(10,1,3)+(6,1,1)] | (−7, −3, +13/3) |
| bidoublet only | Φ | (−32/3, −3, −3) |

The composite coefficients are those of the 2015 paper's composite scenario (they write them with the opposite sign convention as 31/3, 3, 7/3). My conventions reproduce the corpus's 2026-09-10 two-scale fit with the Gate-426 anchors to five digits (m_R = 3.9991×10¹³, Λ = 2.3347×10¹⁵, g_U = 0.52800).

With PDG inputs at M_Z (α₁⁻¹ = 59.02, α₂⁻¹ = 29.58, α₃⁻¹ = 8.475), tree matching at m_R and the spectral boundary condition α₄ = α_L = α_R at Λ:

| scenario | below m_R | m_R (GeV) | Λ (GeV) | g_U |
|---|---|---|---|---|
| composite | SM | 4.2×10¹³ | 2.4×10¹⁵ | 0.528 |
| composite | 2HDM | 4.4×10¹³ | 1.3×10¹⁵ | 0.534 |
| general | SM | 4.9×10¹⁰ | 5.3×10¹⁶ | 0.521 |
| bidoublet only | SM | 5.1×10¹³ | 2.2×10¹⁵ | 0.528 |

The 2015 paper's composite result is Λ = 2.5×10¹⁵, m_R = 4.25×10¹³, so the derived triple lands on their central case. Their "fundamental" and "left–right" scenarios include a (2,2,1+15) field that the fibre does not produce: the fibre's Dirac block is colour-diagonal, and the (1,1,1+15) and (2,2,15) fluctuations exist only when the Dirac Yukawas break SU(4), which is exactly the statement in their 2013 text that "the 1+15 of SU(4) decouple if we assume exact SU(4) symmetry".

As the corpus's reassessment already said, three low-energy couplings against three unknowns (m_R, Λ, g_U) give no predictive surplus. The predictions come from the two further spectral-action relations below.

## 2. The spectral-action relations and what they predict

From the a₄ coefficient with E and Ω as in the step-one derivation: the gauge term is (f₀/16π²)(2/3)T F², with T the Dynkin index of H_F per gauge factor (12 for three families, equal for SU(4), SU(2)_L, SU(2)_R), so f₀ = π²/(2g_U²); the Higgs kinetic term is (f₀/8π²)Tr(D_μΦ D^μΦ) and the quartic (f₀/8π²)Tr(Φ⁴). Normalising the Higgs canonically gives the Chamseddine–Connes–Marcolli relations in this triple:

- Y₂ ≡ Σ over the 16 (colour-weighted) of |y_f|² = 4 g_U² at Λ;
- λ(Λ) = 4 g_U² b/a² with a = Y₂, b = Σ|y_f|⁴, in the convention V = λ(H†H)², m_H² = 2λv².

For a Dirac block of pure 10-type (colour-diagonal, hence y_ν = y_t, y_e = y_b) and top dominance: y_t(Λ) = g_U and λ(Λ) = g_U². Running down at one loop (Pati–Salam regime Λ → m_R with the composite content, Standard Model below, the ν_R decoupled at m_R):

| scenario | y_t(m_t) | m_t pole (GeV) | λ(m_t) | m_H (GeV) |
|---|---|---|---|---|
| composite | 1.017 | 186 | 0.26 | 177 |
| general | 1.055 | 193 | 0.29 | 187 |
| bidoublet only | 1.016 | 186 | 0.26 | 177 |
| observed | 0.935 | 172.6 | 0.129 | 125.2 |

Sensitivities: the Pati–Salam Yukawa coefficient c_PS between 4.5 and 6.5 moves m_t by ±0.6 GeV; y_t(Λ) = 0.9 g_U gives 178 GeV; 1.1 g_U gives 193. The gauge couplings run back to their PDG values at m_t, so the fit is self-consistent.

Reading. The top mass comes out 8% high at one loop. That is inside the model's own freedom: the bidoublet contains two doublets, and a second vacuum value κ' reduces the Standard Model top Yukawa by κ/v; two-loop running and thresholds at m_R are unevaluated; and the pure-10 assumption y_ν = y_t gives the lowest possible value, since any 126-type (15,2,2) admixture that splits y_ν from y_t raises y_t(Λ) toward √(4/3) g_U. So m_t is consistent but not sharp. The Higgs mass comes out 40% high, which is the standard noncommutative-geometry overshoot of 2007; in that setting it is cured by the mixing of the doublet with the singlet scalar that carries the ν_R Majorana scale (Chamseddine–Connes 2012), and here that singlet is the neutral component of the Δ/H fields whose vacuum value is m_R. Until the full scalar potential of this triple is computed from the spectral action, m_H is not a prediction of this step; it is the calculation that decides whether the derived triple survives.

Seesaw. With M_R of order m_R and y_ν = y_t at m_R, the composite scenario gives m_ν3 ≈ 0.6 eV, a factor 13 above the observed scale; consistency needs M_R ≈ 5×10¹⁴ GeV, i.e. a Majorana entry an order of magnitude above the Pati–Salam scale or an m_R an order of magnitude higher than the one-loop fit. The general scenario, with m_R ≈ 5×10¹⁰ GeV, is excluded by neutrino masses unless the Majorana entry sits four orders above the breaking scale. This favours the composite scenario, in agreement with the 2015 paper's remark that m_R is tied to Majorana masses of 10¹¹–10¹³ GeV.

## 3. Which finite Dirac operators the fibre allows

The real space of odd, Hermitian, J-commuting operators on the one-family spinor space has dimension 272 and decomposes under su(4)⊕su(2)_L⊕su(2)_R as

| multiplet | real dim | origin |
|---|---|---|
| (1,2,2) | 8 | Dirac, colour-singlet bidoublet |
| (15,2,2) | 120 | Dirac, colour-adjoint bidoublet |
| (6,1,1) | 12 + 12 | Majorana-type, two copies |
| (10̄,1,3) | 60 | right-handed Majorana |
| (10,3,1) | 60 | left-handed Majorana |

This is exactly Sym²(16) = 10 ⊕ 126 of Spin(10) restricted to Pati–Salam: 10 = (1,2,2)⊕(6,1,1) and 126 = (6,1,1)⊕(10,3,1)⊕(10̄,1,3)⊕(15,2,2). The antisymmetric 120 is absent. The reason is structural: for J² = 1, JD = DJ and D = D†, the form ⟨Jψ, Dχ⟩ is symmetric, so an odd D restricted to the 16 is a symmetric bilinear on it. So the KO-6 real structure on the (6,4) fibre allows precisely the symmetric Spin(10) Yukawa channels, which is the renormalisable 10 ⊕ 126 Yukawa sector of SO(10) grand unification. My earlier guess that the left-handed Majorana block would be antisymmetric was wrong; the computation gives Sym² on both sides.

What the fibre adds to this. The 10 is the vector representation of Spin(6,4), i.e. the fibre tangent V = V₊ ⊕ V₋ itself: a 10-type Dirac Yukawa is Clifford multiplication by a V₋-valued family operator (the bidoublet directions are the four negative-norm directions, shift-like and conformal), and the (6,1,1) ⊂ 10 is Clifford multiplication by V₊ directions, which must vanish in the vacuum by colour conservation. The 126 is the self-dual 5-form part of the Clifford algebra. The fibre's one distinguished vector, the conformal mode v̂ (the metric section itself), cannot be the whole Yukawa structure: a single direction gives a vacuum Dirac block whose singular values are four-fold degenerate (colour × up/down), i.e. m_u = m_d, m_ν = m_e and no CKM mixing (verified numerically; two directions with the same family structure still give the degeneracy). Splitting up from down requires the Dirac block to carry Y on left-to-right and Y† on right-to-left, which the fibre allows and which leaves Y a general complex matrix. Splitting quarks from leptons requires the (15,2,2) ⊂ 126 entries.

Correction to the step-one note: the sentence there saying the Dirac Yukawas are "real symmetric" family matrices described the restricted ansatz with the same operator on both chirality blocks. The general allowed structure is the Chamseddine–Connes one: complex Dirac matrices M_u, M_d (36 real for three families, quark–lepton unified at the 10 level), symmetric Majorana matrices for ν_R (and ν_L) from the 126.

## 4. Decision on D_F

Adopt the Chamseddine–Connes form realised in the fibre: a colour-diagonal Dirac block of 10-type with complex M_u and M_d, a symmetric ν_R Majorana entry on the Segre line of the 126's (10̄,1,3), and, if realistic charged-lepton and down-quark masses are to be fitted at the Pati–Salam scale, (15,2,2)-type entries from the 126. The first-order condition on the ν_R line reduces the algebra to ℂ⊕ℍ⊕M₃(ℂ) (step one). The composite Higgs scenario is the one consistent with neutrino masses. The remaining inputs of the model are then the two scales, the SO(10)-type 10 ⊕ 126 Yukawa matrices, and the cutoff moments f₂, f₄. Nothing in the fibre fixes the Yukawa values, and the fibre's distinguished direction is excluded as the sole structure, so the Yukawa sector is input, exactly as in the spectral Standard Model.

## 5. Status and the three calculations that decide this route

Nothing is refuted at one-loop accuracy: unification exists at sensible scales, the top mass is within the model's freedom, and the Higgs mass overshoot is the known one with a known repair. The decisive calculations, in order:

1. The scalar potential of this triple from the spectral action (the 2013 paper gives the structure), including the Δ/H–Φ mixing, to see whether the light Higgs quartic is lowered from 0.26 to 0.13 by the singlet mechanism.
2. Two-loop running with thresholds at m_R and the second doublet's vacuum value, to see whether the 8% top-mass overshoot is absorbed.
3. The neutrino-mass scale: whether the Majorana entry naturally sits an order of magnitude above m_R in the composite scenario, or whether two-loop effects move m_R up by that factor.

These are standard calculations in the spectral Pati–Salam literature, now attached to a finite geometry that the metric bundle explains rather than assumes.
