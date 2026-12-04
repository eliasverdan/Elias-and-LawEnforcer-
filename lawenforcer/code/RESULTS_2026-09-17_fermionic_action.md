# Results: the one-family fermionic action on the total Lorentzian space Cl(1,3)⊗̂Cl(6,4) (2026-09-17)

Status: non-canonical workplan result; no gate opened; canon/, gates/, paper/ and the ledger untouched. Script `scripts/decisive_fermionic_action.py`; printed output `results/decisive_output.txt`; numbers `results/decisive_numbers.json`. Follows RESULTS_2026-09-16_tests.md (Test 1 conventions) and RESULTS_2026-09-16_krein_triple.md (the κ rule). Environment as before.

Question (from the 2026-09-16 summary): on the total Lorentzian almost-commutative space, with Bizi–Brouder–Besnard's physical-state (Weyl) projection, which fermionic action, the Connes–Chamseddine–Marcolli Grassmann bilinear ½(JΨ̃, DΨ̃) or the Elsner/Bizi–Brouder–Besnard sesquilinear Krein form (Ψ, DΨ), reproduces a Lorentz-invariant Dirac Lagrangian with a ν_R Majorana mass, and in which reading of the fibre's finite geometry?

Setting. Base: Cl(1,3), γ₀ Hermitian, γ₁₂₃ anti-Hermitian, West-coast pair (J_M = J₋, β_M = η₊ = −γ₀), D_M = iγ^μ∂_μ (Krein-self-adjoint because ∂_μ is anti-self-adjoint; as a matrix iγ^μ is Krein-anti-self-adjoint). Fibre: the four pairs (J_F, β_F) ∈ {(J₊,χ₊) (2,6), (J₊,χ₋) (6,6), (J₋,χ₊) (6,2), (J₋,χ₋) (2,2)} with their Dirac menus (Sym²(16) for κ_F = +1, Λ²(16) for κ_F = −1). Total: χ = χ_M⊗γ_F, J and β from the paper's eqs (8), (9), D = D_M⊗1 + χ_M⊗D_F (their D₁⊗̂1 + 1⊗̂D₂). Physical states (their §7): H^phys = {χΨ = Ψ}; physical particle space Ψ_p ∈ (χ_M = +1)⊗(4,2,1) ⊕ (χ_M = −1)⊗(4,1,2) (32 complex dimensions for one family); Ψ = (1+J)Ψ_p. Finite Dirac operator of Chamseddine–Connes form: the (1,2,2) bidoublet Dirac block of the menu (random direction, seed 5) plus the ν_R Majorana line projected onto the menu (nonzero only for Sym² menus).

---

## FROZEN BLOCK (written before the script was run)

F1 (sanity). For every pair, χ_M⊗D_F and the matrix iγ^μ⊗1 are odd; χ_M⊗D_F is Krein-self-adjoint and J-commuting; iγ^μ⊗1 is Krein-anti-self-adjoint and J-commuting. Expected PASS (the paper's tensor-product theorem).

F2. The composed β makes all fourteen gammas uniformly Krein-self-adjoint (Spin(7,7)-invariant Krein form) only for (J₋, χ₋). Expected PASS (Test 1).

F3. εκ of the total is +1 for the fibre pairs with β_F = χ₋, i.e. (2,2) and (6,6), and −1 for (6,2) and (2,6). The kinetic metric N = β(γ₀⊗1) restricted to the physical particle space is positive definite for (2,2) and (6,6) (β = γ₀⊗χ₊, χ₊ = +1 on particles) and indefinite, with opposite signs on the two weak chiralities, for (6,2) and (2,6) (β ∝ γ₀⊗χ₋). Consequently, with Ψ = (1+J)Ψ_p, the antiparticle half doubles the particle Lagrangian when εκ = +1 and cancels it when εκ = −1. Expected: (6,2) and (2,6) are physically excluded (ghost chirality, or vanishing action).

F4. The sesquilinear form Ψ†βDΨ on H^phys is Spin⁺(1,3)-invariant for all four pairs (mass part invariant, kinetic part covariant, S⊗1 Krein-unitary and commuting with J).

F5. The Grassmann J-bilinear: the mass matrix M₀ = C†β(χ_M⊗D_F) and the kinetic matrices M₁^μ = C†β(γ^μ⊗1), restricted to H^phys, have the SAME symmetry sign, κ_tot = −κ_F (because the product J = (J_Mχ_M)⊗̂(J_Fγ_F) commutes with both operators once J_F is odd). Grassmann fields keep the antisymmetric part of M₀ and the symmetric part of M₁. Hence ½(JΨ̃, DΨ̃) never contains both a kinetic and a mass term: for (2,2) and (2,6) the kinetic term is present and every finite mass term vanishes; for (6,6) and (6,2) the mass terms are present and the kinetic term vanishes. The CCM form is unusable in all four readings. The sesquilinear form contains the kinetic and Dirac-mass terms in (Ψ_p, DΨ_p) and the Majorana terms in the J-cross term (JΨ_p, DΨ_p) + c.c., which survives for Grassmann Ψ_p iff κ_tot = −1.

F6. Dirac masses from the bidoublet: present in all four readings as a Lorentz-invariant mass pairing the two base chiralities (up to a chiral phase, i.e. 1-type versus γ⁵-type).

F7. The ν_R Majorana mass: present exactly for (6,6) and (6,2) (Sym² menus): the J-cross term restricted to ν_R⊗ν_R is an antisymmetric, Spin⁺(1,3)-invariant bilinear of the form ψ_R^T C ψ_R; absent for (2,2) and (2,6) (no line in the menu, and the cross term is symmetric).

F8. Total-space Lorentz-scalar mass channels 1⊗X and χ_M⊗X (X odd on S_F; the total operator odd, Krein-self-adjoint, J-commuting): both have real dimension 240 (Λ²) for (2,2) and 272 (Sym²) for (6,6); the 1⊗X channel is i times the χ_M⊗X channel. No Majorana or Standard-Model-singlet channel exists in the total space for (2,2).

Decision rule. The computation is decisive if F3, F5 and F7 hold. Then: the fermionic action must be the sesquilinear Krein form; exactly two readings are physical, the paper's two admissible ones, (2,2) [J₋, total (6,0), Spin(7,7)-uniform, Dirac neutrinos, no seesaw] and (6,6) [J₊, the programme's KO-6 real structure with the Krein form ⟨·,χ₋·⟩, total (2,4), not Spin(7,7)-uniform, Majorana ν_R mass and the whole 10⊕126 sector]; and the Majorana entry cannot be relocated to the total-space Dirac operator in the (2,2) reading.

---

(Results follow below; nothing above this line was edited after the run.)

---

## Results (`scripts/decisive_fermionic_action.py`; every number is printed in `results/decisive_output.txt` on the lines prefixed `##`)

Two script defects were found on the first run and fixed before the reported run: the Dirac block was originally obtained by projecting one fixed operator onto each menu (which made the Sym² readings' Dirac masses spuriously zero, because their bidoublet is χ₋D_dir rather than D_dir or iD_dir); it is now a random element (seed 5) of the menu's own colour-singlet (1,2,2) subspace, of real dimension 8 in all four readings; and the kinetic-covariance test compared with Λ where Λ⁻¹ was required. Neither change touches the frozen block.

Base check: β_M = −γ₀, J_M² = +1, base signs (1,−1,−1,1), i.e. (m,n) = (4,6); the Spin⁺(1,3) test element has ΛᵀηΛ = η, S†γ₀S = γ₀ and commutes with χ_M.

| reading | κ_F | menu | ν_R line | total signs (ε,ε″,κ,κ″) | (m,n) | εκ | Krein form uniform over 14 Γ | J_tot Clifford-compatible | kinetic metric on particles | CCM J-bilinear: kinetic / masses | sesquilinear: Dirac / Majorana |
|---|---|---|---|---|---|---|---|---|---|---|---|
| (J₊,χ₊) (2,6) | −1 | Λ² 240 | absent | (−1,1,1,−1) | (6,4) | −1 | no | no | 16 +, 16 − (ghost chirality) | no / no | yes / no |
| (J₊,χ₋) (6,6) | +1 | Sym² 272 | present | (−1,1,−1,−1) | (2,4) | +1 | **yes** | no | definite (32 of one sign) | **yes / yes** | **yes / yes** |
| (J₋,χ₊) (6,2) | +1 | Sym² 272 | present | (1,1,−1,−1) | (2,0) | −1 | no | yes | 16 +, 16 − (ghost chirality) | yes / yes | yes / yes |
| (J₋,χ₋) (2,2) | −1 | Λ² 240 | absent | (1,1,1,−1) | (6,0) | +1 | **yes** | **yes** | definite (32 of one sign) | no / no | yes / no |

F1 PASS. In all four readings χ_M⊗D_F is odd, Krein-self-adjoint and J-commuting, and iγ^μ⊗1 is odd, Krein-anti-self-adjoint and J-commuting.

F2 FAIL as frozen, corrected. "Spin(7,7)-uniform" is two conditions. The Krein form is uniform over the fourteen gammas whenever β_F = χ₋, i.e. for (6,6) as well as (2,2) (β_tot = −γ₀⊗χ₊, the paper's η₊ of Cl(7,7) up to sign); the composed J is a Clifford-compatible real structure of Cl(7,7) whenever J_F = J₋, i.e. for (6,2) as well as (2,2). Only (2,2) has both. For (6,6), J_tot = J_M⊗(J₊γ_F) anticommutes with the four base gammas and commutes with the ten fibre gammas: the West-coast J on the base and the East/South-coast J on the fibre, a legitimate real structure of the almost-commutative product (paper's tensor-product theorem, verified in F1) but not of the 14-dimensional Clifford module.

F3 PASS. εκ = +1 exactly for β_F = χ₋ [(2,2), (6,6)] and −1 for β_F = χ₊. The kinetic metric β(γ₀⊗1) on the 32-dimensional physical particle space is definite for (2,2) and (6,6) (all eigenvalues −1 with the paper's sign of η₊(1,3) = −γ₀; the overall sign of a fundamental symmetry is conventional) and indefinite for (2,6) and (6,2) (16 eigenvalues +1 and 16 eigenvalues −1: the two weak chiralities have kinetic terms of opposite sign). The doubling identity (JΨ, AJΨ) = εκ(Ψ, AΨ) holds for the Dirac-mass operator (ratios +1.000, +1.000, −1.000, −1.000 in the four readings, matching εκ) and, with the sign −εκ appropriate to a Krein-anti-self-adjoint matrix, for iγ·k⊗1. So with Ψ = (1+J)Ψ_p the antiparticle half doubles the particle Lagrangian for (2,2) and (6,6) and cancels it for (2,6) and (6,2). The readings (2,6) and (6,2) are physically excluded on both counts.

F4 PASS. In all four readings the sesquilinear mass form is invariant under the Spin⁺(1,3) element, the kinetic form transforms by a Lorentz matrix (residual 2.4×10⁻¹⁴; the matrix is Λ⁻¹), and S⊗1 commutes with J_tot.

F5 FAIL as frozen, corrected, and decisive. The mass matrix M₀ = C†β(χ_M⊗D_F) and the kinetic matrices M₁^μ = C†β(γ^μ⊗1) on H^phys have OPPOSITE symmetry types, not the same: for (2,2) and (2,6), M₀ symmetric (|M₀| = 2.828) and all four M₁^μ antisymmetric; for (6,6) and (6,2), M₀ antisymmetric (|M₀| = 3.464) and all four M₁^μ symmetric. The error in the frozen mechanism: eq. (8) with |J_M| = |J_F| = 1 gives J_tot = J_M⊗(J_Fγ_F), the base factor is J_M alone, which anticommutes with γ^μ; so the kinetic matrix has symmetry −κ_tot and the mass matrix +κ_tot. Since Grassmann fields keep the antisymmetric part of M₀ and the symmetric part of M₁, the CCM form ½(JΨ̃, DΨ̃) is identically zero for κ_tot = +1 [(2,2), (2,6)] and complete (kinetic term, Dirac masses and Majorana mass) for κ_tot = −1 [(6,6), (6,2)]. This is the same pattern as the 4-dimensional Majorana Lagrangian and as the Euclidean CCM construction (where ε_tot = −1 plays the role of κ_tot).

F6 PASS. Dirac masses from the bidoublet appear in all four readings in the sesquilinear form: the mass form on physical particles is Hermitian, purely off-diagonal between the two base chiralities (LL and RR blocks 0, LR block norm 1.414), and every 2×2 base block equals c·(u₊†γ₀u₋) with residual 0.0, i.e. the standard Dirac structure ψ̄ m ψ with a complex m (chiral phase arg m). Quark and lepton masses are equal (colour-singlet bidoublet): |m_ν| = |m_u| and |m_e| = |m_d| in every reading (0.2351/0.0855, 0.1716/0.3220, 0.3058/0.1890, 0.2191/0.3790 for the four random directions). A charge-violating ν_L–e_R entry appears because the random (1,2,2) direction has charged components; a vacuum would be taken neutral. Not a defect of the structure.

F7 PASS. The J-cross term (JΨ_p, DΨ_p) is antisymmetric for (6,6) and (6,2), supported entirely on the ν_R⊗ν_R block (norm 1.414, all other entries 0), Spin⁺(1,3)-invariant, and proportional to the base Majorana matrix (C_M†β_M) restricted to the χ_M = −1 Weyl block: a genuine ψ_R^T C ψ_R Majorana mass. For (2,2) and (2,6) the cross term is symmetric and its ν_R block is 0.

F8 PASS. The total-space Lorentz-scalar channels 1⊗X and χ_M⊗X have real dimension 240 for (2,2) and (2,6) and 272 for (6,6) and (6,2); 1⊗X = i·(χ_M⊗X) and χ_M⊗X equals the finite menu in all four readings; the Euclidean Majorana line projects onto the 1⊗X channel with norm 0.000 for (2,2) and (2,6). There is no Majorana channel in the total-space Dirac operator for the Λ² readings.

## Decision

Two readings survive the kinetic-metric and εκ tests, and they are exactly the paper's two admissible finite spaces, (2,2) with ε₂ = −1 and (6,6) with ε₂ = +1 (their totals (6,0) and (2,4)).

1. Reading (6,6) = (J₊, β_F = χ₋): the programme's KO-6 real structure J₊ with the West-coast Krein form ⟨·, χ₋·⟩ on the finite space. Both fermionic actions work: the CCM Grassmann J-bilinear (kinetic + Dirac + Majorana, exactly as in the Euclidean construction) and the Elsner/BBB sesquilinear form with Ψ = (1+J)Ψ_p (kinetic + Dirac in (Ψ_p, DΨ_p), Majorana in the J-cross term). The Dirac menu is 10 ⊕ 126, the ν_R Majorana line is present, and steps one to three of the workplan carry over unchanged (the potential still lacks a Lorentzian bosonic action). The Krein form is Spin(7,7)-invariant; the real structure is not Clifford-compatible with the fourteen gammas, i.e. this is a structure of the almost-commutative product X × F, not of a 14-dimensional spin manifold.

2. Reading (2,2) = (J₋, β_F = χ₋): the full Spin(7,7) structure (uniform Krein form and Clifford-compatible J). The sesquilinear form gives a Lorentz-invariant Dirac Lagrangian with Dirac masses only; the CCM J-bilinear vanishes identically (the physical fermion is a Majorana–Weyl spinor of the total space, JΨ = Ψ, for which the J-bilinear reduces to the sesquilinear form); there is no ν_R Majorana mass in the finite Dirac operator nor in the total-space scalar channels. Neutrinos are Dirac; there is no seesaw and no singlet-mixing repair of the Higgs mass.

So the answer to the question posed on 2026-09-16 is: in the (6,6) reading both forms reproduce a Lorentz-invariant Dirac Lagrangian with a ν_R Majorana mass; in the (2,2) reading neither does, and the Majorana entry cannot be relocated to the total-space Dirac operator. The fork is no longer "which fermionic action" but "which real structure on the total space": a Clifford-compatible charge conjugation for all fourteen directions of Y (J_tot² = +1, Majorana–Weyl fermions, no Majorana masses), or the almost-commutative charge conjugation J_M⊗J₊γ_F (J_tot² = −1, complex Weyl fermions, the Chamseddine–Connes Majorana sector). Test 1's frozen criterion (composition to the (7,7) class) selects the first; the programme's own construction (a finite spectral triple on the fibre, no fibre derivatives, S3-LOR open) uses only the second. Which principle the programme adopts is a decision for the human, not a computation; this note records that the two are incompatible and what each costs.

## What this changes in the 2026-09-16 conclusions

- RESULTS_2026-09-16_krein_triple.md §2 said the CCM form vanishes on the total space because κ_tot = +1. That is correct for the (2,2) reading only; for the (6,6) reading κ_tot = −1 and the CCM form is complete. The general statement is: the Lorentzian CCM form is complete iff κ_tot = −1, i.e. iff the finite reading has m_F = 6.
- The seesaw, the singlet mixing and the first-order route to the Standard-Model algebra are available in the Lorentzian setting, in the (6,6) reading, with the same finite data as steps one to three. They are unavailable only if one insists on the Spin(7,7)-Clifford-compatible real structure.
- The breaking-pattern result (Test 2, NOTE_2026-09-16_sm_from_complex_structure.md) is independent of this choice.

Not claimed: a Lorentzian bosonic spectral action; a Higgs-mass prediction; a generation count; a derivation of the gauge connection; a decision between the two readings.

