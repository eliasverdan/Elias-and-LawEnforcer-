# Step 3: the spectral-action scalar potential of the derived triple (2026-09-16)

Scripts: `potential.py` (exact quartic potential on the fluctuation space, doublet splitting, singlet mixing, vacuum selection, running), `scan_x.py` (closed-form scan over the one Yukawa ratio the fibre leaves free). Both import the step-one chain. One family, top/neutrino dominance, one loop, tree-level matching at the Pati–Salam scale.

## 1. What the potential is

From the a₄ coefficient with E = −Φ² + iγ^μγ₅ D_μΦ + gauge + curvature and the gauge normalisation f₀ = π²/(2g_U²) (index 12 per factor), the scalar sector of the almost-commutative spectral action is, in canonically normalised real fields φ_i (orthonormal in the trace form, which is simultaneously the kinetic and the Λ²-mass form):

V(φ) = 4g_U² Tr(Φ⁴) − (4g_U² f₂Λ²/π²) Tr(Φ²), Φ = Σ φ_i E_i,

with Φ ranging over the 80-dimensional physical fluctuation space of step one (bidoublet 8 ⊕ H 72) and the vacuum Φ = D_F. Everything about the quartic sector is therefore a trace over the finite Hilbert space, computable exactly. The quartic tensor on the (bidoublet ⊕ ν_R-line) subspace was computed from Tr(E_aE_bE_cE_d) and checked against direct evaluation (residual 6×10⁻¹⁴). At the fibre's own Yukawa structure the numbers reproduce the Chamseddine–Connes analytic formulas λ = 4g²b/a² and λ_eff = 4g²(b − 2e²/d)/a² exactly (0.279 and 0.139), which validates the normalisation chain from the finite triple to the four-dimensional couplings. The mass term is universal and is treated, as in Chamseddine–Connes, as renormalised and free; only the quartics are boundary conditions.

## 2. Results at the fibre's own Yukawa structure (pure 10-type Dirac block, y_ν = y_t)

**Doublet splitting.** With the ν_R Majorana vacuum ⟨s⟩ = w (which commutes with SU(2)_L, su(3) and Q_em and breaks T_3R and B−L, verified), the bidoublet splits into two SU(2)_L doublets: one receives mass² = 2g_U²w² = 0.56w², the other receives nothing. The shifted one is the up-type doublet (it gives ν_L–ν_R and u masses: matrix element 0.25 to ν, 0 to e); the unshifted one is the down-type doublet (0.25 to e, 0 to ν). The singlet fluctuation has mass² = 8λ_s w² = 4.5w². So at tree level the spectral action's own mass terms make the up-type doublet heavy and leave the down-type doublet light: the natural vacuum of this potential gives the top no mass.

**Quartics.** Tr(E_ℓ⁴) = 1/16 for both doublets; the mixing coefficient of ℓ²s² is 0 for the down-type doublet and 1/4 for the up-type; Tr(E_s⁴) = 1/2. Hence, in the Standard Model convention V = λ(H†H)²:

| light doublet | λ_SM(m_R) without mixing | with singlet mixing |
|---|---|---|
| down-type (the potential's own choice) | 0.279 | no mixing exists: 0.279 |
| up-type (made light by a tuned mass term) | 0.279 | 0.139 |

The singlet mechanism of Chamseddine–Connes 2012 is present in the derived triple, but it acts only on the up-type doublet, and it halves the quartic exactly because y_ν = y_t is forced by the colour-diagonal block. No other H direction has a tree-level vertex with the light doublet (residual 6×10⁻¹⁶), so this is the full tree-level story.

**Running to m_t.** With the composite-scenario scales (Λ = 2.4×10¹⁵, m_R = 4.2×10¹³) and the model's own top Yukawa: λ_SM(m_R) = 0.279 gives m_H = 178 GeV; 0.139 gives m_H = 171 GeV. To reach 125.2 GeV this model needs λ_SM(m_R) ≈ −0.14 (the running is stronger than the real Standard Model's because the model's y_t overshoots). The four e-folds between Λ and m_R cannot supply a change of that size.

**Vacuum selection.** With the universal mass term the quartic Tr(Φ⁴)/Tr(Φ²)² picks, on the unit sphere: in the bidoublet, a vacuum with all singular values equal (ratio 1/32 against 1/16 for a single neutral doublet), i.e. equal up- and down-type vacuum values with SU(2)_L×SU(2)_R → SU(2)_diag and m_u = m_d, which is exactly the SU(2)_diag problem the monolith found for the metric section; in the H space, a rank-16 Majorana matrix that breaks su(3) (commutator norm 0.32; the ν_R line gives 10⁻¹⁶), ratio 1/16 against 1/2 for the ν_R line; on the whole space the bidoublet direction wins. So the Standard-Model-preserving vacuum is not selected by the spectral quartic. Getting it requires three non-universal mass terms (up-type doublet light, ν_R direction in H, rank-one neutral bidoublet) on top of the usual Λ² hierarchy tuning. The Chamseddine–Connes framework permits this, since it never predicts mass terms, but it should be counted.

## 3. The one freedom the fibre leaves: the 126-type admixture

The fibre's Dirac menu is 10 ⊕ 126 (step two). Adding 126-type (15,2,2) Dirac entries makes y_ν ≠ y_t; with x = y_ν²/y_t² the tree-level relations become y_t(Λ) = g_U√(4/(3+x)) and λ_SM(Λ) = 4g_U²(3 − x²)/(3+x)² with mixing (4g_U²(3+x²)/(3+x)² without). Scan:

| x | y_t(Λ) | λ_SM(Λ) | m_t pole (GeV) | m_H (GeV) |
|---|---|---|---|---|
| 1 (pure 10) | 0.528 | +0.139 | 186 | 171 |
| √3 | 0.486 | 0 | 179 | 146 |
| 2.07 | 0.469 | −0.056 | 176 | 125.2 |
| 2.5 | 0.450 | −0.120 | 172 | 68 |

m_H = 125.2 GeV requires y_ν/y_t = 1.44 at the cutoff; the same value gives m_t = 176 GeV, two percent above the measured pole mass and within a one-loop analysis's accuracy. The sensitivity is steep: m_H moves by about 25 GeV per 0.25 in x near the solution.

## 4. Verdict

1. With its own, most natural Dirac operator (colour-diagonal, y_ν = y_t), the derived triple gives m_H ≈ 171–178 GeV and m_t ≈ 186 GeV. That is excluded.
2. The Chamseddine–Connes singlet mechanism is reproduced exactly in this triple, but at y_ν = y_t it is structurally half of what is needed, and it is attached to the doublet that the same potential makes heavy.
3. A single 126-type ratio, y_ν/y_t ≈ 1.44, fits m_H and simultaneously brings m_t to within 2%. This is one input for two outputs, the same freedom Chamseddine and Connes used in 2012, and the 126 entries are needed anyway to split quark from lepton masses. It is an accommodation, not a prediction.
4. The spectral quartic does not select the Standard-Model vacuum; it prefers equal up/down vacuum values and a colour-breaking Majorana direction. The physical vacuum costs three non-universal mass terms.

So the route lands exactly where the spectral Pati–Salam model already is: gauge unification with two free scales, the top mass roughly right, the Higgs mass accommodated by one Yukawa ratio, the vacuum put in by hand. What the metric bundle adds is the explanation of the finite geometry and one sharp negative: its most natural Dirac operator, the pure 10-type block, is ruled out by the Higgs mass, so the self-dual 5-form (126-type) directions of the fibre must carry Yukawa couplings.

## 5. Caveats and what would sharpen this

One loop throughout; tree-level integration of the singlet at m_R with the couplings frozen over the four e-folds from Λ (a coupled one-loop scalar running over that window would shift the quartics by a few hundredths at most); top dominance and one family; the x-scan uses the closed forms with y_ν run alongside y_t above m_R; no Pati–Salam thresholds; the negative λ_SM(Λ) at x ≈ 2 raises the usual metastability question, as in the Standard Model. The decisive follow-up is a three-family 10 ⊕ 126 Yukawa fit at the Pati–Salam scale: if the charged-fermion masses and mixings force the third-family x away from 2, the accommodation fails; if they allow it, the Higgs mass is consistent with the fit at one loop and a two-loop analysis is warranted.
