# Results: the (6,4) finite geometry as an indefinite (Krein) spectral triple (Follow-on A, 2026-09-16)

Non-canonical. Script `scripts/followonA_krein_triple.py`; full printed output in `results/followonA_output_full.txt`; numbers in `results/followonA_numbers.json`. Pair selected by Test 1 (RESULTS_2026-09-16_tests.md): J = J₋ = γ_F J₊ (J₋² = −1, J₋Γ_a = −Γ_aJ₋), β = χ₋ (the weak-block chirality; the paper's η₊ up to sign, making all ten Γ_a Krein-self-adjoint). Krein form (ψ,φ) = ⟨ψ, βφ⟩, Krein adjoint D‡ = βD†β.

Pre-registration status. The handoff gives no PASS/FAIL criterion for Follow-on A, only the questions to answer, and I wrote no frozen block before running it. The analytic expectation stated in §1 (menu ≅ Λ²(16), symmetry sign of the fermionic bilinear = κ) was derived by hand before the script was run and is confirmed by it, but since it was not written down first, every item below is labelled INFORMATIVE, not PASS.

## 1. The Dirac menu: Λ²(16), not Sym²(16)

Space computed: odd D on S with D‡ = D and J₋D = DJ₋ (real vector space).

| (J, β) | (m,n) | κ | real dim of menu | fermionic bilinear (Jψ, Dχ) on the 16 |
|---|---|---|---|---|
| (J₊, χ₊) | (2,6) | −1 | 240 | antisymmetric |
| (J₊, χ₋) | (6,6) | +1 | 272 | symmetric |
| (J₋, χ₊) | (6,2) | +1 | 272 | symmetric |
| (J₋, χ₋) selected | (2,2) | −1 | 240 | antisymmetric |
| reference: (J₊, Hilbert β = 1) | KO-6 | +1 | 272 | symmetric |

272 = real dimension of Sym²(16) (the 10 ⊕ 126 of step two); 240 = real dimension of Λ²(16) = the 120 of Spin(10). Decomposition of the selected (2,2) menu under su(4)⊕su(2)_L⊕su(2)_R (labels C₂su4, C₂L, C₂R, −ad(ω)²; real multiplicities):

| label | real dim | multiplet |
|---|---|---|
| (0, 3/4, 3/4, 0) | 8 | (1,2,2) |
| (4, 3/4, 3/4, 0) | 120 | (15,2,2) |
| (5/2, 0, 2, 4) | 36 | (6,1,3) |
| (5/2, 2, 0, 4) | 36 | (6,3,1) |
| (9/2, 0, 0, 4) | 40 | (10,1,1) ⊕ (10̄,1,1) |

Total 240 = the 120 of Spin(10) restricted to Pati–Salam. The (6,2) menu, for comparison, is (1,2,2) 8 ⊕ (6,1,1) 24 ⊕ (15,2,2) 120 ⊕ (10̄,1,3) 60 ⊕ (10,3,1) 60 = 10 ⊕ 126, identical to the Euclidean KO-6 menu.

Why (by hand, confirmed above). D ↦ βD sends {odd, D‡ = D, JD = DJ} bijectively to {odd, Hermitian, JD' = s D'J} with s the bare commutation sign of J and β; and J₋X J₋⁻¹ = −J₊XJ₊⁻¹ for odd X. So the menu is the Hermitian odd J₊-real operators (Sym²(16)) when ε·s = κ = +1 and i times the anti-Hermitian odd J₊-real operators (Λ²(16)) when κ = −1. Since κ = +1 ⟺ m = 6 and κ = −1 ⟺ m = 2 (Table 1 of Bizi–Brouder–Besnard), **the Yukawa menu of the finite geometry is Sym²(16) = 10 ⊕ 126 iff m = 6 and Λ²(16) = 120 iff m = 2.** The Lorentzian-admissible (2,2) space has m = 2.

Answers to the handoff's questions: the antisymmetric 120 does appear; it is the whole menu. The Majorana blocks are antisymmetric, not symmetric (a generic menu element: L-Majorana block antisymmetric, norm 4.90; R-Majorana block antisymmetric, norm 5.79). Consequences: a one-family Majorana entry vanishes identically (the ν_R Majorana line |J₋ℓ⟩⟨βℓ| projects to the menu with norm 0.00; the Euclidean D_maj projects with relative norm 1.4×10⁻¹⁶); a three-family Majorana matrix is antisymmetric, of rank at most two. The Euclidean Dirac block iΣy_b(1⊗g4_b) projects with relative norm 1.3×10⁻¹⁶; its Krein counterpart is Σy_b(1⊗g4_b) with real y (anti-Hermitian, Krein-self-adjoint, J₋-real), i.e. i times the Euclidean one.

## 2. Symmetry of the fermionic bilinear

For any (J, β) pair one has, with ε = J², Jβ = εκ βJ, D‡ = D: (Jη, Dξ) = ⟨JβDξ, J²η⟩·… = κ (Jξ, Dη). So the symmetry sign of A(ψ,χ) = (Jψ, Dχ) is exactly κ. Numerically: symmetric for the three κ = +1 rows of the table above, antisymmetric for the two κ = −1 rows.

For the selected (2,2) triple and the Krein Chamseddine–Connes-form D_F^K = Σy_b(1⊗g4_b): the bilinear on the 16 is antisymmetric; its Dirac block (4,2,1)×(4̄,1,2) has norm 5.89 and both Majorana blocks vanish. So on the finite space every channel of the 120 survives as a Grassmann bilinear (an antisymmetric form pairs distinct states), and no channel of the 10 ⊕ 126 exists. On the total space Cl(1,3)⊗̂Cl(6,4) the composed sign is κ_tot = +1 (Test 1, Part C), so the total J-bilinear (JΨ, DΨ) is symmetric and vanishes for Grassmann Ψ; Bizi–Brouder–Besnard avoid this by taking the fermionic Lagrangian to be the sesquilinear Krein form (Ψ, DΨ) with no J, and their QED finite space (their §8, ε₂ = −1) is of this (2,2) type with an antisymmetric (120-type) Dirac mass matrix im(−σ₂⊕σ₂). Which fermionic action is physical is not decided here. INFORMATIVE.

## 3. Inner fluctuations with the Krein conditions

Physical projection: Krein-self-adjoint and J₋-commuting, real closure.

- D_F^K = Krein bidoublet Dirac block: dim_ℂ Ω¹ = 8, second order 0; physical first-order space 8 real = one complex (1,2,2); second order empty. Higgs content: the bidoublet only. No (10,1,3), no (6,1,1).
- D_F^K plus one R-sector Majorana-type element of the menu (a (6,1,3)⊕(10̄,1,1) direction, the only Majorana-type directions available): dim_ℂ Ω¹ = 40, second order 128; physical first order 34 real (8 ⊕ 18 ⊕ 6 ⊕ 2, not gauge-invariant by itself, residual 0.19, the analogue of the non-invariant Σ of step one), physical second order 56 real = (6,1,3) 36 ⊕ (10̄,1,1) 20 = Λ²(2_R⊗4̄), the Krein counterpart of the H = Sym²(2_R⊗4̄) field of Chamseddine–Connes–van Suijlekom.
- Standard-Model-singlet directions (commuting with Q_em, su(3), T_3L) in the menu: **0** in the Krein menu against 2 in the Euclidean menu (the real and imaginary parts of the ν_R Majorana line). Q_em- and colour-preserving but Pati–Salam-breaking directions: 0 against 2. So no vacuum value of a Krein finite Dirac operator, and no Higgs field generated from it, can break Pati–Salam to the Standard Model without breaking electric charge or colour: the 120 contains no Standard-Model singlet. The first-order-condition route of step one to ℂ⊕ℍ⊕M₃(ℂ) is therefore unavailable in the Lorentzian reading; the breaking pattern must come from the complex structure J_ℓ of Test 2, which exists independently of D_F.

## 4. Proxy potential (Euclidean trace on the Krein fluctuation space)

Stated explicitly: this is a proxy. The Lorentzian bosonic spectral action is not established (Bizi–Brouder–Besnard: "the derivation of the full spectral action is still a difficult open problem"), and the Euclidean trace is not an invariant of the Krein structure.

- Euclidean trace form Tr(E_iE_j) on the Krein bidoublet (8 real directions): eigenvalues (−1)×8, signature (0,8); the Hilbert form Tr(E_i†E_j) is the identity.
- On the Hilbert unit sphere of the Krein bidoublet: Tr(Φ⁴) ∈ [0.032, 0.062], Tr(Φ²) = −1.000 throughout.
- Hence V = 4g²Tr(Φ⁴) − μ²Tr(Φ²) = 4g²Tr(Φ⁴) + μ²|Φ|² on the bidoublet: with the universal mass term of the Euclidean sign there is no symmetry breaking at all, and with the opposite sign the potential is the Euclidean one with Φ → iΦ.
- The doublet-splitting analysis of potential.py (which doublet is shifted by ⟨s⟩ = w; the ℓ²s² mixing) has no counterpart: the Krein fluctuation space contains no singlet s, because the menu contains no ν_R Majorana line. The questions "is the up-type doublet still the shifted one" and "does the light doublet mix with the singlet" are void in this reading.

## 5. Summary of Follow-on A

| item | outcome | numbers |
|---|---|---|
| menu of the (2,2) Krein triple | INFORMATIVE: Λ²(16) = 120, not 10 ⊕ 126 | 240 real; (1,2,2)⊕(15,2,2)⊕(6,3,1)⊕(6,1,3)⊕(10,1,1)⊕(10̄,1,1) |
| rule | menu = Sym²(16) iff κ = +1 (m = 6); Λ²(16) iff κ = −1 (m = 2) | four pairs verified |
| Majorana blocks | antisymmetric; one-family Majorana masses vanish; ν_R line absent | projection norm 0.00 |
| fermionic bilinear symmetry | sign = κ; antisymmetric on the (2,2) finite space, symmetric on the (7,7) total | κ_F = −1, κ_tot = +1 |
| Higgs content (Krein CC-form) | bidoublet only; with a Majorana-type direction, Λ²(2_R⊗4̄) = (6,1,3)⊕(10̄,1,1) at second order | 8; 56 |
| SM-singlet directions in D_F | none (Euclidean: 2) | 0 vs 2 |
| proxy potential | Euclidean trace negative definite on the Krein bidoublet; no singlet; splitting analysis void | Tr(Φ²) = −1 |

What it changes. The programme's steps one to three (KO-6, J₊, Hilbert) stand as the Euclidean reading. Test 1 selects the Lorentzian reading (J₋, χ₋) as the one that composes with spacetime to the (7,7) class of Y, and in that reading the ν_R Majorana mechanism (seesaw, the singlet mixing that lowers m_H, the first-order reduction to the Standard-Model algebra) is absent from the finite Dirac operator, while the breaking pattern survives through the complex structure (Test 2). The two readings differ by the sign κ, i.e. by whether the finite space has m = 6 or m = 2. Deciding between them requires the Lorentzian bosonic action or an independent argument about the fermionic action's form; neither is available in this folder.
