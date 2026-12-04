# Results: vacuum alignment of the Majorana condensate on CP³ × S² (2026-09-18)

Non-canonical; no gate. Script `scripts/vacuum_alignment.py`; output `results/align_output.txt`; numbers `results/align_numbers.json`. Route 2 of NOTE_2026-09-17_dynamical_routes.md.

What is computed. Given a neutral electroweak vacuum of the bidoublet, Φ_dir = κ_u E_up + κ_d E_dn (Euclidean, Hermitian, J₊-real, colour-singlet), the Majorana condensate direction ℓ is allowed to range over the Pati–Salam orbit of the Segre vector, ℓ = c ⊗ d with c ∈ ℂ⁴ (colour, unit) and d ∈ ℂ² (the 2_R, unit), i.e. over CP³ × S² (the complex-structure field of Test 2). D_maj(ℓ) = w(|J₊ℓ⟩⟨ℓ| + h.c.). The tree-level spectral-action potential V = 4g²Tr(Φ⁴) − μ²Tr(Φ²) with Φ = Φ_dir + D_maj(ℓ) (step three's normalisation, g = 0.528) is evaluated on the orbit, and the one-loop Coleman–Weinberg correction from the gauge bosons (mass matrix m²_ab ∝ Re Tr([T_a,Φ]†[T_b,Φ]) over the 21 Pati–Salam generators) and from the fermions (eigenvalues of Φ†Φ) is computed for comparison, with the standard coefficients (1/64π²)[3Σ_V m_V⁴(log m_V²/μ² − 5/6) − 2Σ_f m_f⁴(log m_f²/μ² − 3/2)], scalars omitted. The physically required minimum is the ν_R slot: c = lepton colour, d = the T_3R = +½ state, which is the only slot on the orbit that preserves SU(3)_c × U(1)_em.

## FROZEN BLOCK (written before the run; the tree-level statement was derived by hand first)

By hand: Tr(Φ²) is constant on the orbit; Tr(Φ⁴) − const = 4Tr(Φ_dir²D_maj²) + 2Tr((Φ_dirD_maj)²), and Tr(Φ_dir²D_maj(ℓ)²) = 2w²⟨ℓ|Φ_dir²|ℓ⟩ = 2w²(|d_up|²κ_u² + |d_dn|²κ_d²) for a colour-singlet bidoublet, independent of c.

A1. The universal mass term is flat on the orbit; the tree-level potential is flat along CP³ (the colour orientation of the condensate is undetermined at tree level for a colour-singlet bidoublet).

A2. Along S² the tree-level potential is minimised at the R-slot with the SMALLER Dirac mass: the ν_R slot iff κ_u < κ_d, the T_3R = −½ slot (charged-lepton or down-quark type, which breaks U(1)_em) iff κ_u > κ_d. For the third family (m_t > m_b, and y_ν ≈ 1.44 y_t after the Higgs-mass fit) the tree-level minimum on the orbit is charge-breaking. Kill criterion 2 of the dynamics note is expected to be TRIGGERED at tree level for the realistic hierarchy. The second cross term 2Tr((Φ_dirD_maj)²) may modify the coefficient but is not expected to reverse the sign; to be recorded.

A3. One loop: the gauge-boson term prefers the direction that breaks the fewest generators, i.e. the lepton colour (colour-preserving) along CP³, where tree level is flat; the fermion term is flat along CP³ and prefers the HEAVIER Dirac slot along S² (opposite to tree level) but is suppressed by 1/(16π²) relative to the tree quartic and cannot overturn it.

A4. Numbers to record: the tree-level barrier between the ν_R and the T_3R = −½ slot in units of g²w²κ², and the one-loop gauge and fermion differences between the lepton and quark colour slots.

Decision rule. A2 is the decisive item: if the tree-level minimum is the charged slot whenever κ_u > κ_d, the spectral-action vacuum of the derived triple cannot be aligned with the electroweak vacuum for the third-family hierarchy without an additional term (the (10,1,3) self-couplings, which in the spectral action are fixed, would have to be examined next), and the "vacuum selection by the order-one condition" of the paper's §7.5 selects a direction that the tree-level potential does not favour.

---

(Results follow below; nothing above this line was edited after the run.)

---

## Results (`scripts/vacuum_alignment.py`; output `results/align_output.txt`; numbers `results/align_numbers.json`)

The Euclidean neutral directions E_up, E_dn (χ₋ times the (6,6)-menu directions) are Hermitian, odd, J₊-real, commute with each other, and have entries 0.25 on the ν/u and e/d slots respectively. Three bidoublet vacua (κ_u, κ_d) ∈ {(0.42, 0.907), (0.907, 0.42), (1, 0)} and two Majorana norms w ∈ {1, 10}. Identities verified on 200 random orbit points per case: Tr(Φ²) constant on the orbit (spread 10⁻¹⁵); Tr(Φ⁴) − Tr(Φ_dir⁴) − Tr(D_maj⁴) = 4Tr(Φ_dir²D_maj²) + 2Tr((Φ_dirD_maj)²) (residual 10⁻¹⁵); Tr(Φ_dir²D_maj²) = 2w²(|d_up|²m_u² + |d_dn|²m_d²) (residual 10⁻¹⁶); and Tr((Φ_dirD_maj)²) = 0 identically (10⁻³²). Hence, exactly,

  V_tree(ℓ) = const + 32 g² w² (|d_up|² m_u² + |d_dn|² m_d²),   ℓ = c ⊗ d,

independent of the colour vector c.

A1 PASS with a correction to the reading. The potential is exactly flat along CP³, tree level and one loop alike (the ν_R and u_R slots have identical V_tree, identical gauge-boson masses and identical fermion masses), because a colour rotation that moves the condensate leaves the colour-singlet bidoublet invariant: the colour orientation of the condensate is pure gauge, not a flat direction waiting to be lifted. The frozen A3 expectation that gauge loops would select the lepton direction was misconceived; there is nothing to select. The physical statement is that the Standard Model's colour group is whichever SU(3) stabilises the condensate.

A2 PASS, and it is the decisive item. On the physical direction (the S² of R-slots relative to the bidoublet's up/down axis) the tree-level potential is minimised at the slot with the smaller Dirac mass. Numbers: for (κ_u, κ_d) = (0.42, 0.907), i.e. m_u = 0.105 < m_d = 0.227, V(ν_R) = 2.3789 < V(e_R) = 2.7393, the meridian from ν_R to e_R is monotonic, and the barrier is V(e_R) − V(ν_R) = 0.32312 × 4g²w² = 8(m_d² − m_u²) × 4g²w² exactly (0.04039 × 8); for (0.907, 0.42) the ordering is reversed, V(ν_R) = 2.7393 > V(e_R) = 2.3789, and the charged slot is the minimum. The barrier scales as w² (36.05 at w = 10). For the third family, with y_t > y_b and y_ν ≈ 1.44y_t after the Higgs-mass fit, the T_3R = −½ slot has the smaller Dirac mass and the tree-level minimum on the orbit is the charge-breaking one. Kill criterion 2 of the dynamics note is TRIGGERED for the realistic hierarchy.

A3 PASS on the size, corrected on the mechanism. The one-loop Coleman–Weinberg differences between slots are two orders of magnitude below the tree barrier (fermion term differences 4×10⁻⁴ against 0.36 at w = 1) and cannot overturn it; the gauge term is identical for all slots (pure gauge along CP³; the gauge-boson spectrum depends only on which R-slot carries the condensate through Φ_dir, and the twelve broken generators are the same in every case).

## Verdict

The complex-structure field on CP³ × S² has one physical direction, the S² of R-slots relative to the electroweak vacuum, and on it the spectral action's tree-level quartic, whose coefficient is fixed positive, aligns the Majorana condensate with the R-fermion of smallest Dirac mass. With the fibre's colour-singlet bidoublet this is the ν_R slot only if the up-type Dirac mass is smaller than the down-type one. For the physical third family it is not, so the spectral-action vacuum of the derived triple does not align to preserve electric charge; the selection of the ν_R direction by the first-order condition (paper §7.5) is a selection the tree-level potential opposes. This sharpens step three's finding that the potential prefers non-Standard-Model vacua: the misalignment is exact, analytic (V ∝ |d_up|²m_u² + |d_dn|²m_d²), and independent of the colour direction. What could change it: the (10,1,3) self-couplings and the bidoublet–triplet couplings beyond the rank-one orbit, which in the spectral action are fixed and would have to be computed on the full 72-dimensional H space with the bidoublet vacuum; a (15,2,2) admixture that makes y_ν the smallest Dirac Yukawa, which is the opposite of what the Higgs-mass fit needs; or a different bosonic action (the Connes–Lott potential has no analogue of this term, since Σ is not dynamical there).

Not claimed: the global minimum of the full H potential; anything beyond tree level plus the stated one-loop estimate; scalars are omitted from the one-loop sum.

