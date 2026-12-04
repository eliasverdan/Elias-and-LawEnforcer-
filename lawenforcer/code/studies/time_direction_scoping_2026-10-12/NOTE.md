# Could the time direction supply the gauge fields and the vacuum? Scoping note (12 October 2026)

*Written at the author's request of 12 Oct 2026:*
- *"if the obstruction is related to the spacetime time direction, perhaps this is the clue we need to a)source the
  gauge fields and b) source the dynamics&vacuum? this is something we need to consider carefully";*
- *then "do the scoping note first, then the T-twist check".*

*This note is exploratory and not pre-registered. The one test it leads to, Test TT, is frozen separately:
`../../RESULTS_2026-10-12_testTT_time_reversal_twist.md`.*

Labels:
- [R] in the record (the file is named);
- [C] computed (the script is named);
- [L] literature, with what was read;
- [I] inference.

## 0. Summary

1. **One feature, two jobs.** The Lorentzian time direction selects the Pati–Salam type, and the same feature forbids
   generating compact gauge fields from the metric.
   - **It selects** [R]:
     - the (6,4) inertia of G₋½ needs a Lorentzian base;
     - the observer's Cartan involution R = τ∘T (τ the observer's time reflection, T trace reversal) has stabiliser
       so(6) ⊕ so(4), and the observer's Euclideanisation matches it only at λ = −½ (Q1);
     - chirality needs both wrong signs (fact F1);
     - with a Euclidean base the fibre is (9,1) or (10,0), and the second SU(2) is lost.
   - **It forbids** [C, 12 Oct]:
     - the boosts are non-compact, so so(1,n−1) has no nonzero homomorphism into a compact algebra (Lemma 1);
     - every compact-type connection natural in a Lorentzian metric is trivial or a composite (Theorems A–D).
   - **One map does both** [C, Test TT run 1, card TT1]. τ is the image ρ(T_n) of the observer's time reflection, and trace
     reversal commutes with ρ(O(1,3)). So Ad(R)∘ρ = ρ∘Ad(T_n) on so(1,3):
     - the rotations land in the compact part so(6) ⊕ so(4);
     - the boosts land in the non-compact part (6,4).

     The time reflection that defines the compact Pati–Salam algebra sends the time direction's own generators, the
     boosts, into the directions Pati–Salam excludes.
   - Trap 1 of the 28 Sep brainstorm already said this for kinetic terms: "the sign that selects Pati–Salam is the sign
     that forbids building dynamics out of the fibre". The naturality theorem extends it to connections.
2. **So the time direction explains why the gauge bundle and the vacuum must come from outside the metric. It does not
   supply them.**
   - Every continuous channel is closed in the record (section 2).
   - The two literature routes not yet in the record give a reformulation and a choice of quantum state, not a source:
     gauge bosons as Goldstone modes of a timelike condensate, and the CPT-symmetric universe.
3. **The aether escape clause is not empty, but it buys nothing the vacuum lacks** (section 3). This corrects my chat
   message of 12 Oct, whose three-way dilemma was too strong.
4. **What survives Lemma 1 is discrete:** the four components of the Lorentz group.
   - On the fibre, P and T have one image, the left–right parity [R, 22 Sep].
   - What was open: the antiunitary realisation of T, and its bearing on D5, θ̄ and the arrow of time.
   - Test TT (frozen ca77fdb4, run 1: **EXIT N**) settles these. The geometric time reversal is charge-conjugating, and
     by CPT it is the left–right parity. It adds nothing (section 4).

## 1. The two jobs, with sources

| statement | status | where |
|---|---|---|
| the (6,4) inertia, PS as the compact stabiliser, for λ < −1/4 | [R] | restatement Main Thm A; P3_structure item 4 |
| the observer polarisation R = τ∘T: G(h, Rh) is the Frobenius norm, R² = 1, stabiliser so(6) ⊕ so(4); the observer Euclideanisation equals it only at λ = −½ | [R] | Reading A Prop. 2.1; restatement rem:observers; `notes/cosmology_2026-10-10/BRAINSTORM.md` (table row "the observer polarisation (Q1)") |
| chirality needs the Lorentzian h₀ᵢ sign and the conformal sign; a Wick-rotated base makes the 4-block (3,1) | [R] | `HANDOFF_PROMPT.md` fact F1 |
| a majorant on V is a choice of time direction; the fibre supplies none canonically | [R] | `notes/brainstorm_dynamics_2026-09-28/BRAINSTORM.md` §2.1 (Trap 1), Gate 603 |
| no nonzero homomorphism so(1,n−1) → compact; compact-type metric-natural connections trivial on Minkowski, dS and universal AdS, composites in the frame class, flat on FRW, F_lin = 0 around Minkowski; all fail in Euclidean signature (BPST) | [C] | `notes/lorentzian_naturality_2026-10-12/NOTE.md` (uncommitted) |
| Ad(R)∘ρ = ρ∘Ad(T_n): rotations → so(6) ⊕ so(4), boosts → the (6,4) block | [C] | Test TT run 1, card TT1(f) |

## 2. Route by route

| # | route | what it would supply | verdict | where |
|---|---|---|---|---|
| 1 | Euclidean-first base: Wick rotation, no-boundary contour, signature change | compact gauge fields (the self-dual spin connection; BPST on S⁴) | **closed.** The PS type and chirality are lost ((9,1)/(10,0); F1). The self-dual connection becomes complex in Lorentzian signature (∗∗ = −1 on two-forms). The no-boundary geometry works only if Euclidean-first (Test G CONDITIONAL). A signature-change surface is Majorana-blind | naturality Prop. E; `RESULTS_2026-09-24_qg_structure_tests.md`; missing-ingredients stage 3 |
| 2 | the observer as a label (the separated reading) | the type and J | **labels only**: no dynamics, no selection | restatement rem:observers, cor:separate; Trap 1 |
| 3 | the observer as a physical field (Einstein-aether, khronon, mimetic) | the vacuum's orientation | **excluded as induced.** The escape clause is not empty, but it supplies only the PS type in an isotropic universe (section 3) | rem:observers; `notes/missing_ingredients_2026-09-22/working/A1_implications.md` F5; `notes/topology_cosmology_2026-09-29/working/agent_C3_*.txt` (e2–e3); `RESULTS_2026-09-18_quanta_on_the_metric.md` (no dust) |
| 4 | one non-compact connection containing Lorentz and PS (gauged SO(6,4), SO(3,11), Spin(11,3), Chamseddine–Mukhanov SO(7,7), soldering) | gauge fields together with gravity | **closed in the programme.** Without a majorant: ghosts or charged gravitons. The centraliser of Lorentz in so(6,4) is 0. The soldering field theory is CLOSED (Check L). The healthy (11,3) cousin is a different theory (SURVIVES-WITH-EXTRAS) | `notes/missing_ingredients_2026-09-22/working/P3_structure.md` F6/F8; `notes/soldering_2026-10/NOTE.md`; `notes/fourteen_directions_2026-10/NOTE.md` |
| 5 | Kaluza–Klein on the null-direction space (Killing fields) | the PS gauge fields | **kinematic only.** No chiral matter, no geometric Higgs, no UV control, unstable flux vacua. It needs the majorant, and the KK field needs the Killing field | restatement §6.3; `RESULTS_2026-09-27_null_direction_kk.md`, `_kk_thresholds.md`, `_flux_stabilisation.md`, `_hybrid_kk_finite.md`; `notes/kk_repair_2026-09-27/SYNTHESIS.md` |
| 6 | composite gauge fields of the majorant sigma model (HLS) | the PS vectors | **DEAD** | `RESULTS_2026-09-28_hls_composite_gauge_fields.md` |
| 7 | **new:** gauge bosons as Goldstone modes of a timelike vector condensate (Bjorken 1963; Nambu 1968; Kraus–Tomboulis 2002; Chkareuli–Froggatt–Jejelava–Nielsen 2008; Escobar–Urrutia 2015) | the gauge fields themselves | **reformulation, not a source.** See the notes below the table | [L] abstracts listed in section 6 |
| 8 | the cosmological rest frame (FRW; the Ricci eigenvector) | a physical n without new fields | **n only, never J.** n exists but is the matter rest frame. Isotropy leaves no axis, so no complex structure. Compact connections are flat on FRW (Thm C) | P3_structure F9; naturality Thm C; Saadeh et al. 2016 |
| 9 | **new:** time reflection at the big bang (the CPT-symmetric universe, Boyle–Finn–Turok 2018) | the vacuum | **selects a quantum state, not the symmetry-breaking pattern.** See the notes below the table | [L] 1803.08928 abstract; [I] |
| 10 | the discrete footprint: P and T | a parity, a strong-CP mechanism, a selection of D5 | P is the LR parity: Test LR CONSISTENT, and strong CP is not solved by it (DIP D3). T: Test TT | P3_structure F7; `RESULTS_2026-09-24_adjoint_parity_tests.md`; DIP §D3 |

Notes on rows 7 and 9.
- **Row 7, why it is only a reformulation.**
  - The vector multiplet has to be postulated in the adjoint of an internal group chosen in advance.
  - With the fixed-norm constraint, the model is equivalent to the ordinary gauge theory. In both results below, current
    conservation and Gauss's law are imposed as initial conditions.
    - Abelian: QED in the nonlinear gauge A² = n²M², to all orders in perturbation theory (Escobar–Urrutia 1507.07801).
    - SO(N): a non-perturbative Hamiltonian equivalence to SO(N) Yang–Mills, "independent of any gauge fixing"
      (Escobar–Urrutia 1506.06171).
  - So the "time direction" is a gauge artefact and carries no physics, and nothing in it fixes Pati–Salam.
  - This is consistent with Lemma 1: the condensate is not built from the metric.
- **Row 9, why it selects nothing internal.**
  - It predicts no long-wavelength primordial gravitational waves.
  - Its dark-matter ν_R needs a Z₂ acting on one ν_R. In PS that Z₂ is not covariant: ν_R shares the (4̄,1,2) with
    u^c, d^c and e^c. So its "lightest neutrino massless" corollary does not carry over.
  - CPT has trivial image on the fibre (ρ(PT) = 1), so the reflection carries no internal footprint.

## 3. The aether escape clause, made precise

**The record** (restatement rem:observers).
- The observer's polarisation, made a dynamical unit timelike field with its induced kinetic term, is an Einstein-aether
  field with c₁ = 6f²/M̄²_Pl and c₃ = 0.
- That gives c₁ ≈ 2×10⁻⁹ to 6×10⁻⁶ for f from 4×10¹³ to 2.4×10¹⁵ GeV.
- GW170817 bounds |c₁ + c₃| ≲ 10⁻¹⁵, so this is excluded "unless a symmetry enforces c₃ = −c₁".

**The literature** [L].
- The induced form, c₁ alone, is the sigma-model kinetic term. Carroll–Dulaney–Gresham–Tam (0812.1049, 0812.1050):
  - it is the only aether kinetic term whose Hamiltonian is bounded below;
  - the Maxwell (c₃ = −c₁) and scalar (c₂) terms are only perturbatively stable.
- So **the healthy form is exactly the excluded one.**

**The escape clause, c₃ = −c₁.**
1. **With nothing else (c₂ = c₄ = 0)**, the kinetic term is Maxwell's, (c₁/2)F² with F = du.
   - In flat space with the unit constraint, this is Nambu's QED in a nonlinear gauge. Its equivalence to ordinary QED
     is proved to all orders, given current conservation and Gauss's law as initial conditions (Escobar–Urrutia
     1507.07801; Franca–Montemayor–Urrutia 1203.1659). So n = A/M is gauge-dependent, and R_n cannot orient anything
     physical.
   - In Einstein-aether terms, c₁₂₃ = 0 makes the spin-0 mode non-propagating. That lies outside the viable region,
     which needs c₁₄ < c₂ (Oost–Mukohyama–Wang).
   - Its F = 0 sector is the mimetic constraint, tested on 18 Sep: no dust from the observer congruence.
2. **A physical, viable time direction needs c₂ > c₁₄ = c₁ declared as well.** The bounds already verified in the record
   (agent C3 e3: Oost–Mukohyama–Wang 1802.04303; Gupta et al. 2104.04596) then allow it at the programme's scale:
   - c_a = c₁₄ = c₁ ≈ 2.1×10⁻⁹ at f = m_R = 4.5×10¹³ GeV, against |c_a| ≲ 10⁻⁷ (Gupta et al.'s region (ii));
   - c_θ = 3c₂ < 0.3, and c_ω = 2c₁ is free;
   - this untuned branch closes at f ≈ 3×10¹⁴ GeV (Gupta et al.'s region (ii); 4.4×10¹⁴ GeV for
     Oost–Mukohyama–Wang's region (i)), so it includes m_R;
   - a tuned branch reaches higher (referee S7). It needs Oost–Mukohyama–Wang's region (ii) (2×10⁻⁶ ≲ c₁₄ ≲ 2.5×10⁻⁵
     with 0 < c₂ − c₁₄ ≲ 2×10⁻⁷) or Gupta et al.'s region (i) (c_θ ≈ 3c_a, i.e. c₂ ≈ c₁ here). With that third
     tuning, f from 1.4×10¹⁵ to 5.0×10¹⁵ GeV is allowed, which covers the top of rem:observers' range.

   So my chat claim, that a time-direction field is "never stable, GW-safe and physically effective at once", was too
   strong. A declared and tuned aether is allowed.
3. **What it costs.**
   - Two declared inputs. The first is c₃ = −c₁: the programme has no symmetry that gives it, and at f = m_R it is a
     tuning of c₃ against c₁ to about 5 parts in 10⁷. The second is c₂. The tuned branch above f ≈ 10¹⁵ GeV adds a
     third, c₂ ≈ c₁.
   - A Hamiltonian unbounded below in flat space, perturbatively stable with gravity in the viable region.
   - Matter-sector Lorentz violation from coupling the condensate to the aether: not analysed.
4. **What it buys.**
   - A polarisation R_n, which is the PS type the kinematics already gives.
   - The SM datum J needs a spatial axis. A twisting aether supplies one from its vorticity (A1 F5(e)). But the cosmic
     aether is irrotational and geodesic by isotropy (P3 F9), and vector-mode anisotropy is bounded by
     (σ_V/H)₀ < 4.7×10⁻¹¹ (Saadeh et al. 2016). A khronon (ω = 0) supplies PS, never J (A1 F5(e)).
   - Neither the D5 bit (the Majorana shape), nor the scales, nor the Yukawas. Aligning the condensate with (n, ω̂) is a
     further coupling to declare.
5. **Verdict.** The escape clause is non-empty but buys nothing the vacuum lacks. This sharpens rem:observers' last
   sentence; a one-sentence edit is possible (offered, not made).

## 4. The discrete footprint, and the question for Test TT

**Known** [R: P3_structure F7, `working/stage2/p3_parity_lr.py`; Test LR; DIP §D3].
- Lemma 1 leaves only π₀(O(1,3)) = {1, P, T, PT}.
- On V, ρ(PT) = ρ(−1) = 1, and ρ(P) = ρ(T) = τ: +1 on V₊, and (−,−,−,+) on V₋ (shifts, conformal).
- The Pin lift P̂ = γ₆γ₇γ₈ commutes with SU(4), swaps SU(2)_L and SU(2)_R, maps the menu onto itself, and sends
  (4,2,1) to (4,1,2).
- Geometric parity is the LR parity. It can be exact and broken spontaneously, but it does not solve strong CP: the
  complex Φ–Σ mixing through ⟨Δ_R⟩ is parity-allowed, so θ̄ = O(1) at tree level.

**Not in the record.**
- T is antiunitary, so its action on the fermions involves the real structure.
- Is the geometric T the charge-preserving T of particle physics?
- Does it act differently from P on D5, on θ̄, or on what the cosmological arrow of time can select?

**Outcome: Test TT** (`../../RESULTS_2026-10-12_testTT_time_reversal_twist.md`; frozen ca77fdb4, refereed, run 1).
**EXIT N: nothing new. The geometric time reversal is parity times CPT.** The checks are exact Clifford computations on
the record's total-space module Cl(7,7), for both real-structure classes.
- The antiunitary geometric T keeps both chiralities and the Majorana–Weyl content. It sends (4,2,1)_L to (4̄,1,2)_L
  and reverses every Hermitian su(4) charge: it is charge-conjugating ("CT").
- P_lin·T_lin = +Θ_lin, so 𝒫𝒯 = Θ. Given CPT, invariance under the geometric T is invariance under the left–right
  parity.
- The charge-preserving T of the Standard Model needs a reflection of V₊ (det −1 on V₊), which the Lorentz group never
  supplies. **The time reversal of low-energy physics is not the fibre's time reflection.**
- D5 is unchanged (equalizer dimensions 24/13), the left–right bit flips as under P, and strong CP stays as in DIP.
- With the parity imposed, the arrow of time (the sign of H) can bias only a 𝒫-even, 𝒯-odd charge such as the B−L
  density. It never biases the left–right bit, and it cannot choose between D5's shapes.
- The Kramers sign of 𝒯 is not gauge-invariant: composing with ω = exp(3πi(B−L)/2) flips it.
- The referee showed that these identities are forced by counting gamma parities. The run certifies bookkeeping, not an
  empirical finding.

## 5. Where this leaves (a) and (b)

- **(a) The gauge fields.**
  - The time direction is the reason they cannot come from the metric: its generators map into the non-compact
    directions.
  - Its discrete remnant (P = T on the fibre) supplies a parity, not a connection.
  - The literature's emergent-gauge mechanism (row 7) postulates the gauge multiplet.
  - The separated reading stands (cor:separate, Cor. F of the naturality note).
- **(b) The dynamics and the vacuum.**
  - As a label, the time direction supplies the polarisation. Made physical with declared inputs, it supplies the
    polarisation again, plus J only where there is vorticity, which the isotropic universe does not provide.
  - It supplies neither D5, nor the scales, nor the Yukawas.
  - Its discrete part is the left–right parity the record already has (Test TT, EXIT N).
- **No further test is proposed.** The routes are either in the record, or are reformulations of inputs.

## 6. Literature used here

Read on 12 Oct (abstracts, unless stated; bibliographic details checked by the Test TT referee, S8):
- Carroll, Dulaney, Gresham, Tam, "Instabilities in the aether", arXiv:0812.1049, and "Sigma-model aether",
  arXiv:0812.1050.
- Franca, Montemayor, Urrutia, arXiv:1203.1659, PRD 85 (2012) 085008.
- Escobar & Urrutia, arXiv:1507.07801, PRD 92 (2015) 025042: the Abelian Nambu model is QED in a nonlinear gauge, to
  all orders in perturbation theory.
- Escobar & Urrutia, arXiv:1506.06171: a non-perturbative Hamiltonian equivalence of the SO(N) Nambu model to SO(N)
  Yang–Mills.
- Kraus & Tomboulis, "Photons and gravitons as Goldstone bosons, and the cosmological constant", hep-th/0203221,
  PRD 66 (2002) 045015.
- Chkareuli, Froggatt, Jejelava, Nielsen, "Constrained gauge fields from spontaneous Lorentz violation",
  arXiv:0710.3479, NPB 796 (2008) 211; Chkareuli & Jejelava, arXiv:0704.0553.
- Boyle, Finn, Turok, "CPT-symmetric universe", arXiv:1803.08928, PRL 121 (2018) 251301.
- Saadeh, Feeney, Pontzen, Peiris, McEwen, "How isotropic is the Universe?", arXiv:1605.07178, PRL 117 (2016) 131302.

Bibliographic only, as cited by the papers above:
- Bjorken, "A dynamical origin for the electromagnetic field", Ann. Phys. 24 (1963) 174.
- Nambu, Prog. Theor. Phys. Suppl. (Extra Number, 1968) 190.

Already in the record (verified there):
- Jacobson & Mattingly, gr-qc/0007031.
- Oost, Mukohyama, Wang, arXiv:1802.04303.
- Gupta et al., arXiv:2104.04596.
- Blas, Pujolàs, Sibiryakov, arXiv:0909.3525.
