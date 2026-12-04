# Results: the Connes–Lott potential with three families and the Majorana-scale dependence (2026-09-18)

Non-canonical; no gate. Script `scripts/cl_three_families.py`; output `results/cl3_output.txt`; numbers `results/cl3_numbers.json`. Continues RESULTS_2026-09-17_connes_lott_elsner.md (reading A, (6,6) Krein structure, Majorana line frozen, bidoublet field, junk projected with the total-space Krein trace).

Construction. H_F = S ⊗ ℂ³, A_F acting family-blind. Dirac block D_dir = X + J X J⁻¹ with X = E_up^{LR}⊗Y_u + E_up^{RL}⊗Y_u† + E_dn^{LR}⊗Y_d + E_dn^{RL}⊗Y_d† on the particle sector (E_up, E_dn the neutral up-type and down-type directions of the (6,6) bidoublet; the antiparticle sector carries the conjugate matrices through J). Majorana block D_maj = |Jℓ⟩⟨ℓ|⊗M + |ℓ⟩⟨Jℓ|⊗M̄ with M complex symmetric (J-reality forces M^T = M). Both are checked odd, Krein-self-adjoint and J-real. Configurations: (a) one family embedded (Y = diag(1,0,0)) as a control; (b) degenerate families Y_u = Y_d = 1; (c) hierarchical Y_u = diag(6×10⁻⁶, 3×10⁻³, 1), Y_d = V_CKM diag(1.3×10⁻⁵, 2.5×10⁻⁴, 1.25×10⁻²) (unification-scale ratios to m_t, standard CKM angles), M of norm w with singular values in ratio 1 : 0.5 : 0.2, for w ∈ {1, 10, 100}; plus a one-family Majorana-scale scan w ∈ {0, 0.5, √2, 10, 100} at N = 32.

## FROZEN BLOCK (written before the run)

F1. With three families the Connes–Lott field space (Krein-self-adjoint colour-even part of π(Ω¹)) is still 8-dimensional: the Higgs is family-blind, the family matrices sit in the coefficients of the potential.

F2. The Krein trace form is non-degenerate on the junk in every configuration (existence persists).

F3. Majorana-scale scan (one family): the Hessian at ρ = 0 has four eigenvalues growing like w² and four that are O(m²) or zero. Prediction, by analogy with the spectral action's doublet splitting: the doublet that couples to ν_R (the up-type doublet) is the one that becomes heavy with w; the light four are the down-type doublet: three Goldstones and the massless pseudoscalar.

F4. Three hierarchical families: the massless neutral pseudoscalar of the one-family potential remains massless at tree level (the accidental relative-phase U(1) is not broken by family structure in a potential built from Φ̃†Φ̃-type invariants). Uncertain; recorded either way.

F5. The vacuum stays at ρ = 0 (Φ̃ = D_F) and the fermion masses at the vacuum are the input singular values.

F6. The light scalar masses (the O(m) modes) in units of m_t for the hierarchical configuration are numbers to record, not predicted. If the heavy modes scale with w, then for a realistic w/m_t ≈ 10¹¹ they decouple and the light spectrum is: three Goldstones, the massless pseudoscalar, and whatever O(m_t) modes survive.

Decision rule. F3 decides which doublet the Connes–Lott potential makes light (the counterpart of the spectral action's "wrong doublet" result). F4 decides whether three families cure the massless pseudoscalar.

---

(Results follow below; nothing above this line was edited after the run.)

---

## Results (`scripts/cl_three_families.py`; output `results/cl3_output.txt`; numbers `results/cl3_numbers.json`)

One defect was found and fixed before the reported run: the first version multiplied the neutral up-type and down-type directions by phases to make their flavour entries real, which destroys J-reality (a J-real operator times a phase is not J-real); the interim check "E = E_p + J E_p J⁻¹" failed and the run was stopped. In the reported run that check passes, all three-family Dirac operators are odd, Krein-self-adjoint and J-real, and the "one family embedded" control reproduces the one-family Hessian of RESULTS_2026-09-17_connes_lott_elsner.md to four digits (0.1707, 0.3446, 0.3446, 1.1729).

F1 PASS. The Connes–Lott field space is 24-dimensional and its colour-even (bidoublet) part 8-dimensional in every three-family configuration; the Higgs is family-blind. With hierarchical family matrices π(Ω²) grows from 88 to 136 and Ω²_D from 16 to 64, but the junk stays 72-dimensional.

F2 PASS. The Krein trace form on the junk has 40 positive, 32 negative and no zero eigenvalues in every configuration.

F3 FAIL as frozen, and informative. Majorana-scale scan (one family, m_u = 0.105, m_d = 0.227), scalar masses √m² at ρ = 0:

| w | zero modes | Goldstones | physical massless | massive modes |
|---|---|---|---|---|
| 0 | 7 | 5 | 2 | 0.353 |
| 0.5 | 4 | 3 | 1 | 0.110, 0.151, 0.151, 0.368 |
| √2 | 4 | 3 | 1 | 0.146, 0.208, 0.208, 0.383 |
| 10 | 4 | 3 | 1 | 0.151, 0.216, 0.216, 0.386 |
| 100 | 4 | 3 | 1 | 0.151, 0.216, 0.216, 0.386 |

No mode grows with the Majorana scale: the Hessian saturates for w ≳ m. The pieces of dρ quadratic in the Majorana line either lie in the junk or do not couple to the bidoublet, and the mixed pieces are junk (colour-odd residual after projection 10⁻¹⁵). So, unlike the spectral action, the Connes–Lott potential gives no bidoublet component a mass of order m_R: there is no doublet-splitting problem here, and also no doublet-splitting mechanism. The Majorana line's whole effect is to lift the two physical flat directions of the pure-bidoublet potential to one (the modes 0.15 and the charged pair appear as w is switched on) and to set the light spectrum, which then freezes.

F4 FAIL as frozen, and informative. Three hierarchical families (m_t = 0.25, m_c = 7.5×10⁻⁴, m_b = 3.1×10⁻³, m_s = 6×10⁻⁵, standard CKM, quark–lepton unified):

| w | zero modes (all Goldstones) | light neutral modes | charged pair | heavy neutral |
|---|---|---|---|---|
| 1 | 3 | ≲ 0.004 and 0.0051 (0.020 m_t) | 0.2476 (0.99 m_t) | 0.4316 (1.73 m_t) |
| 10 | 3 | ≲ 0.004 and 0.0046 (0.018 m_t) | 0.2394 (0.96 m_t) | 0.4270 (1.71 m_t) |
| 100 | 3 | numerically unresolved | 0.2385 (0.95 m_t) | 0.4269 (1.71 m_t) |

The massless neutral pseudoscalar of the one-family potential is lifted by the family spread, but only to the light-fermion scale (a few times m_b, i.e. a few GeV in the real world); the light CP-even neutral, which in one family is 0.58√(m_u²+m_d²), likewise sinks to the light-fermion scale as m_b/m_t → 0.0125. At w = 100 the junk projection loses accuracy (colour-odd residual 2×10⁻² and two slightly negative eigenvalues of 3×10⁻³), so only w = 1 and 10 are reported as reliable. Degenerate families give masses (1.29, 1.81, 1.81, 3.60)·m_t with one physical massless mode, close to the one-family values (1.39, 1.98, 1.98, 3.65).

F5 PASS. V(0) = 0 and V is positive on the sphere |φ| = 10 in every configuration; the vacuum is the input Dirac operator.

F6 recorded. For the realistic hierarchy the Connes–Lott spectrum of the derived triple is: three Goldstones, two light neutral scalars at ≲ 0.02 m_t, a charged Higgs at 0.96–0.99 m_t and a heavy neutral at 1.7 m_t. There is no neutral scalar near 125 GeV, and the light neutrals at a few GeV are excluded. This is the classical Connes–Lott outcome: scalar masses track fermion masses.

## Verdict

Three families do not rescue the Connes–Lott route as a Higgs-sector model: the family spread lifts the massless mode only to the light-fermion scale and leaves the heavy neutral at 1.7 m_t with nothing at 125 GeV. Two structural facts are new and clean: the Majorana scale decouples from the bidoublet potential (no O(m_R) doublet masses, so no doublet-splitting problem and no mechanism either), and the family dependence enters only through the mass spread, exactly as in the original Connes–Lott models. The Connes–Lott–Elsner action remains the derived triple's only existing Lorentzian bosonic action, and its content is now fully characterised at tree level for one and three families.

Not claimed: loop corrections; the a₂-type mass terms of the spectral action; anything about the ghost-like Σ sector beyond its exclusion.

