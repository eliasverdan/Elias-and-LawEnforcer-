# Metric-bundle programme: status evaluation (2026-09-14)

Written by the orchestrating session from the normative canon (foundation contract, construction corrections, programme status, predictions ledger, logical chain), the monolith, the 2026-08-26 consolidation, and three verified-in-progress layer maps produced by reader agents (discrete/family sector, selected classical graph, phenomenology). Where a statement rests on a reader map rather than my own reading, the map is cited; the maps carry their own file locators.

## 1. Verdict in one paragraph

The programme has a small, clean, genuinely established kinematic core; a large, well-documented catalogue of things the metric bundle provably cannot do; and no derived dynamics, no derived generation count, no derived symmetry breaking, and no live forward prediction. Every dynamical statement in the corpus is conditional on two analytic foundations that have been open since the August reset and that the corpus itself classifies as mathematics problems, not computations (canon/FOUNDATION_CONTRACT_v94.md rows S3-LOR, S5-BVOPEN, both `[OPEN]`). The discrete sector that once supplied "three generations" is a self-consistent piece of lattice arithmetic imported on a declared premise (D1-ADE `[AX]`) and is no longer used by the model the programme now calls "selected". That selected model, the two-edge interval graph S2 of September 2026, is not derived from the bundle (audits/PHYSICAL_INTERPRETATION_2026-09-10.md, section 1: "A derivation of this graph and its dynamics from propagation on the original metric fibre is not assumed"), carries several hundred supplied numbers, and in every honest vacuum calculation prefers the electroweak-symmetric endpoint (canon/PROGRAMME_STATUS_2026-09-07.md, lines 3–19). The programme's own 2026-08-26 consolidation recommended stopping extension of the dynamics spine and consolidating around the structural core; what happened instead was a fortnight of new model-building. The durable value lies in the kinematic theorems, two general negative theorems (the naturality bound and the no-natural-observer theorem), the KO-6 finite-algebra reconstruction, and the map of obstructions.

## 2. What is genuinely established (theorems with no physical input)

These are the results I would defend to a hostile referee. Each is a theorem from the ontology `F0-X`/`F0-Y` alone, or from it plus one explicitly named selector.

- **DeWitt uniqueness.** Every nondegenerate Lorentz-isotropy-invariant symmetric form on the fibre tangent Sym²(T*X) is aG_λ, a≠0, 1+4λ≠0; the family is trace ⊕ traceless by Schur (contract row F1-G `[THM/DEF]`; monolith thm:unique, lines ~4632–4660).
- **Signature.** G_λ has inertia (6,4) for every λ<−1/4, (7,3) for λ>−1/4, degenerate at −1/4 (F1-SIG `[THM]`; monolith prop:sig 3721–3770; script 268). The negative block is the three shift-like modes h_0i plus the conformal mode; the whole content of "λ<−1/4" is that the conformal-mode kinetic sign is negative, which is the sign of general relativity's DeWitt supermetric (Gibbons–Hawking–Perry).
- **Curvature.** R_F = −9 on actual variations, λ-independent (F1-CURV `[THM]`; correction C1-METRIC; the older −36 belongs to G/4).
- **Non-flatness.** Identifying Y_x with an open subset of a vector space does not make G_λ constant (F1-NOFLAT `[NEG]`).
- **Frame-algebra type.** The maximal compact subalgebras of so(6,4) are of type so(6)⊕so(4) ≅ su(4)⊕su(2)⊕su(2), with Clifford-cover form K_Δ = (Spin(6)×Spin(4))/⟨(−1,−1)⟩ (K1-ALG `[THM]`; prop:maxcompact 4222–4260).
- **The 16.** A positive half-spin module of Spin(6,4) branches as (4,2,1)⊕(4̄,1,2), one Pati–Salam generation's worth of slots; on the (7,7) total space Cl(7,7)=M(128,ℝ), Majorana–Weyl spinors exist, and Δ⁺=(2,16)⊕(2̄,16̄) (K2-16 `[THM]`; thm:branching 4262–4300; prop:MW and thm:one-gen 26763–26850).
- **Hypercharge.** Y=(B−L)/2+T_3R with B−L acting on R⁶₊ and T_3R on R⁴₋ (thm:hypercharge 4503–4527; the logical chain calls this Lean-checked).
- **Compact reduction.** For an so(6,4)-valued Yang–Mills connection with an Ad-invariant form, unitarity forces A^𝔪=0, leaving the 21 compact generators; (so(6,4),𝔨) is a symmetric pair and the 𝔪 directions are Goldstone coset fields, which disposes of the BRST objection (thm:compact-reduction 6538–6690; script 98).
- **The reach no-go and the naturality bound.** The universal first-order Diff-natural metric-compatible connection on the first jet bundle pulls back to Levi-Civita on every section (thm:universal-first-jet-connection, script 265); the induced image of so(1,3) in so(6,4) is 6-dimensional (3 in 𝔨, 3 in 𝔪) and misses 18 of the 21 compact directions; order-3 reach vanishes on Einstein manifolds and order-4 reach does not close to a subalgebra (sec:metric-reach 5117–5619). Gate 538 generalises this to a theorem: any natural G-connection built locally and equivariantly from a metric on Xⁿ that reaches a generic gauge orbit has dim G ≤ n(n−1)/2 = dim so(n), saturated by Levi-Civita, verified symbolically for n=2…11 and consistent with Kaluza–Klein on product total spaces (gates/500-599/NATURALITY_BOUND_GENERAL_GATE_v94.md, RESULT EXIT 1, 15/15). Contract row E2-NOREACH `[NEG]` records the consequence.
- **No natural observer.** Oriented, time-oriented Lorentzian metric data with any finite jet supply no Lorentz-natural timelike line, spatial projector or foliation (Gate 603, gates/600-699/LAMBDA_HDA_BRIDGE_NECESSITY_GATE_v94.md, tests T1–T3). Hence the ADM/Hojman–Kuchař–Teitelboim route to λ=−1/2 (Gate 588's exact conditional coincidence λ_HKT,momentum=−1/2) cannot become an ontology-only derivation; λ=−1/2 stays `AX-LAMBDA` (F1-L `[AX]`).
- **No canonical positive completion.** The homogeneous pseudo-Riemannian fibre determines no GL⁺(4)-invariant positive Hilbert majorant; any positive majorant needs an observer polarization and breaks boosts (S0-KREIN `[NEG]`, Gates 591/603).
- **Dimension count.** The Pati–Salam compact-algebra dimensions occur only for n=4 (prop:dim-count 4591–4620). This is a clean fact, though its evidential weight is modest since the target was chosen.
- **The KO-6 finite-algebra reconstruction** (spectral_algebra_paper/y14_cartan_spin_finite_algebra.tex, abstract lines 65–105): a Clifford-compatible real structure carrying the KO-six signs selects the negative-trace branch, hence (6,4); compact bivectors force the factorwise envelope; carrier-nondegeneracy leaves the two conjugate Cartan assignments M₄(ℂ)⊕ℍ_L⊕ℍ_R; maximising the first-order equalizer over projective lines in the right-chiral carrier selects the rank-one Segre orbit (real dimension 24 versus 13); conditional on those premises plus a nonzero Majorana coefficient, the chain to ℂ⊕ℍ⊕M₃(ℂ) is forced. This is conditional finite-dimensional mathematics, 26 pages, no computer certificates, and it is the one piece of the programme drafted for external contact (topics/outreach_van_suijlekom.md). Correction C8-SELECTION lists its premises honestly.

Two qualifications the corpus itself makes and that must travel with every item above. First, "Pati–Salam is the maximal compact of so(6,4)" is a statement about the frame algebra of the ten-dimensional fibre tangent bundle, not about an isometry group; the isometry group of (Y_x,G_λ) is GL⁺(4,ℝ) acting by congruence, whose Killing vectors are base frame changes. Correction C2-ACTION says exactly this ("The compact algebra of a tangent-frame metric, a group acting by fibre isometries, and an independent coefficient gauge group are different data"). As a Kaluza–Klein space the metric bundle therefore yields only gravity; this is the structural reason behind E2-NOREACH and Gate 538. Second, the kinematic core is not the programme's alone: S. Austermann, "Pati–Salam gauge unification from the Lorentzian DeWitt metric", Phys. Lett. B (2026) 140447, is cited in series/paper1_kinematic_core.tex lines 159–169 with the statement that the programme's kinematic sections "should be read as a careful re-derivation of that shared setting … not as a novelty claim."

## 3. What is declared input, and what each input buys

The contract's own vocabulary: `[AX]` is an independent input. The load-bearing ones, with what they purchase and why derivation failed:

| input | status | buys | derivation attempts |
|---|---|---|---|
| AX-LAMBDA (λ=−1/2) | F1-L `[AX]` | trace-reversal involution; exact GR match | signature fixes only λ<−1/4; Gate 588 HKT match is conditional on foliation/ADM/momentum-bridge data; Gate 603 proves no natural observer supplies them |
| AX-PHYS (E1-PHYS) | `[AX]` | global compact reduction, global group form, principal bundle, the independent 21-component connection, a propagating 16, couplings | E2-NOREACH `[NEG]`; full-carrier spectral tests negative (thm:full-carrier-gauge-no-go); Gate 596 vertical-frame reuse removes only the bundle carrier, not the connection |
| AX-SA (S1-SA) | `[AX]` | the Dirac operator, its domain, cutoff, boundary and trace prescription: everything dynamical | S3-LOR and S5-BVOPEN `[OPEN]`; S0-KREIN `[NEG]` |
| D1-ADE (with premise (b)) | `[AX]` since 2026-08-17 | E₆ cap, S³/T* link, deck ℤ₃, η ledger, c=1/3, n_char=3 | Gate 529: coercivity fails in the traceless-Ricci direction for the committed a₄ coefficients, Gauss–Bonnet cannot repair it, the Ricci-flat rescue is circular (map_discrete.md, negatives) |
| A4 (non-trivial ℤ₃ holonomy) | input | Pati–Salam → SM breaking pattern | the trivial vacuum is a strict local minimum, lower in energy, preferred at all temperatures, bounce >400 (thm:trivial-stable); the orbifold escape needs fixed-point data the Morse reading lacks (Gate 537) |
| A5 (which SU(2) is weak) | input, "certified irreducible" | the SM rather than its mirror | thm:LR-exact degeneracy; scripts 543/544/553 close orientation, η-reality and Ω^spin₅(Bℤ₃) routes |
| GEN3-COV, GEN3-FAC | `[AX]` | exactly three regular deck modes; K_reg over the T* triplet | Gate 584 (form hypotheses allow rank 2 and every rank ≥2); Gates 592, 595, 602, 605 (locality, CAR purity, no-global-symmetry, KO-6 repair, wall index are all amplification-blind) |
| Σ_cosm or P^mat_ADE | branch datum | existence of the spacetime cover on which the pushforward is defined | no theorem fixes Σ_cosm; P^mat_ADE certified irreducible (script 441) |
| statistics-orientation bit | input | D_CW<1 and the ordering of Wilson vacua | raw Euclidean statistics give the opposite sign; chosen by a stability dichotomy (rem:orientation-status; script 244) |
| 2×45 adjoint fermions | input, not in any contract row | Hosotani stability of the SM Wilson line | "geometric origin open" (rem:stability) |
| interface data {κ_Δ, δ_EW, ℓ_cc, m₁₂²} | proved-irreducible boundary data | the m_H band closure | Gate 444: no committed channel generates m₁₂² |
| measured anchors (α_s, m_t, y_t, V_us, m_s/m_d, m_e/m_μ, T_rh, Ω_DM) | inputs | Λ_det's order of magnitude (3.1 of 3.5 decades from α_s), θ_d, the CKM audits | none |
| S2 model data | inputs | the entire selected classical action | see section 6 |

Counting at contract granularity, three physical generations cost five independent declared inputs (D1-ADE, GEN3-COV, GEN3-FAC, E1-PHYS/E3-ONE16, one branch datum), with A4 and A5 needed additionally for the breaking pattern (map_discrete.md, narrative (i)). The logical chain's slogan that the analytic layer is "one replaceable premise" undercounts this (map_discrete.md, red flags).

## 4. What is proved impossible or refuted, with generality rating

GENERAL means the result constrains any construction on this ontology; CLASS means it constrains a named class; MODEL means it constrains one frozen model or card.

- **GENERAL. Naturality bound**: no natural connection from a metric exceeds so(n) (Gate 538). Closes every "the gauge fields come from the metric" route, including all higher-jet and higher-curvature composites.
- **GENERAL. No natural observer** (Gate 603). Closes ontology-only derivations of λ=−1/2 and of any ADM splitting.
- **GENERAL. No canonical positive majorant on the fibre** (S0-KREIN). Closes a canonical Krein–Dirac realization without auxiliary polarization.
- **GENERAL. Hadamard universality**: no boundary state gives a near-scale-invariant spectrum (Gate 535, logical chain Tier 1).
- **GENERAL (for the fibre). The trace direction is not an interval**: it is fibre-internal, its Morse action has no reflection isometry, the DeWitt cone is at infinite metric distance (Gate 752, EXIT O); the exact trace-reversal involution has fixed locus X × (unimodular fibre) and yields a half-line, not a defect (Gate 756, S73-GEOMTRIAD `[NEG]`). Kills the original "5+9" genealogy of the interval graph.
- **GENERAL (within ADE). G_geom unavailable**: collapsing colour A₂ with the cap E₆ collapses all 240 E₈ roots and gives link S³/2I with H₁=0 (rem:E6-not-E8-contraction). Kills geometrising physical colour as K3 cycles.
- **CLASS. Coercivity failure** of the committed a₄ gravitational form (Gate 529). Kills the analytic derivation of ADE-ness; and, per the discrete-sector reader, silently voids the global-saddle theorem stack whose proofs invoke "positive gravitational quadratic part by Lemma grav-quadratic-positivity" while still printing Λ_det=7.46×10¹⁴ GeV as forward (map_discrete.md, red flag 2).
- **CLASS. Rank-free family theorem** (Gate 584): perfect Majorana plus nonzero Dirac forms admit rank 2 and every rank ≥2; the former "flat, hence three-dimensional" derivation was circular. Together with Gates 592/595/602/605: no standard operator-algebraic or index principle selects m=1.
- **CLASS. Exact deck-ℤ₃ grading**: no perturbative exchange of deck-charged modes can violate it (Gate 731, S49); the committed solar lifting is therefore unsourced by 8.85–22.65× and the fractional instanton cannot be tuned without raising m_b/m_t tenfold (Gate 733).
- **CLASS. Chord theorem** (2026-09-09): for the homogeneous minimal parent, V(x) − chord > 6869 x(1−x)/(122880 π² T⁴) for all interior Wilson angles, uniformly over ten kinetic lengths, every finite common bridge and arbitrary constant masses; the transparent-parent theorem gives θ=π as the unique global minimum for every regular positive profile; no restriction on the four gauge densities alone can force breaking (audits/PROTECTED_PARENT_VACUUM_2026-09-09.md, COMMON_ORIGIN_WILSON_2026-09-09.md, GAUGE_RESTRICTION_VACUUM_2026-09-09.md; PROGRAMME_STATUS lines 3–11). Kills electroweak breaking in the minimal interval model.
- **CLASS. Exact-row nonuniqueness**: infinitely many actions preserve the reference vacuum, all quadratic data and every nonlinear natural row while shifting the scalar-photon vertex (audits/MATCHING_COMPLETION_OBSTRUCTION_2026-09-08.md; SIZE_RESPONSE_RESULTS_2026-09-10.md). Kills "the two-derivative graph action is a finite-parameter family fixed by calibration".
- **CLASS. C17-CARRIER**: a finite graph has five-dimensional UV growth; fourteen-dimensional heat weights cannot be transferred to it.
- **MODEL. Row 11, the gauge-coupling relation**: at the committed scales, D_R−D_L is predicted at 38.4–41.3 against 61.5 measured, equivalently α_s(M_t) 0.024 against 0.108 (Gate 426; audits/SPECTRAL_GAUGE_REASSESSMENT_2026-09-10.md, section 2). The reassessment withdraws the "460σ" rhetoric (no theory-error model) and finds that the later "no-rescue" theorem of Gate 446 used b_R−b_L in place of b_L−b₄, so the claim of a perturbative meeting at e⁹⁶M_KK is erroneous; a threshold-free two-scale fit exists with M≈4×10¹³ GeV, U≈2.5×10¹⁵ GeV, which "has no gauge-coupling predictive surplus by itself" (section 4). The fixed-scale model remains inconsistent.
- **MODEL. m_μ/m_e** ≈506 against 206.77 under the mandated matching (ledger row 7).
- **MODEL. The 2026-09-08 threshold test**: certified first-two charged-lepton pole ratio 1.4389 against 206.77; reconciliation needs a ≥98.6% uniform relative pole correction (audits/PREDICTION_DELIVERABLE_2026-09-08.md).
- **MODEL. Thomson holdout**: α_tree⁻¹=68π/3≈71.2 against 137.04; the b>1 repair violates radius stationarity (audits/PHYSICAL_QUANTUM_NEXT_RESULTS_2026-09-08.md).
- **MODEL. Flavour**: the localization ansatz gives m_τ=21606 MeV against 1777; the aligned single-spurion class forces |V_ud V_us|=0; the family-symmetric successor has every charged-family pole triply degenerate (audits/FLAVOUR_RESTRICTION_RESULTS_2026-09-08.md; FLAVOUR_HOLDOUT_2026-09-08.md; SYMMETRY_RESTRICTED_WILSON_2026-09-09.md).
- **MODEL. Leptogenesis**: η_B misses by ≈205× after the 26.7× mis-sourced isolated mass is corrected (Gates 734/735).
- **MODEL. Gate 761**: the matched two-domain EFT is not evaluable and its uncoupled core prefers θ=0 (S78-EFTVIAB `[OPEN]`).

## 5. What is open, and whether it is mathematics or computation

- **S3-LOR** (mathematics). "A general absolute Lorentzian spectral trace with the properties used by the programme has not been constructed." Gate 690 shows sharply why: a nonzero time-translation-invariant spacetime heat operator is not Schatten on the infinite time axis; only relative densities per unit time exist. Gate 696: the natural observer-positive nonminimal multiplier has empty resolvent for every ξ≠1. The fibre coset SL(4,ℝ)/SO(3,1) has continuous Plancherel spectrum growing like |λ|⁶ (topics/INDEFINITE_TRACE_PROBLEM_v94.md).
- **S5-BVOPEN** (mathematics). No common Lorentzian complex-power calculus and Gaussian supertrace for the full BV/BRST system with gauge-fixing independence; Gates 690–705 supply compact Euclidean and ξ=1 exceptions only.
- **Coercivity of the spectral-action gravitational sector** by a route other than the definite-form criterion (mathematics; Gate 529 section 7.5). Until closed, D1-ADE stays an axiom and the global-saddle stack is vacuous for the committed coefficients.
- **A rank-fixing principle** not defined by the family commutant (mathematics; Gate 592's hard stop). Every candidate the corpus has named is amplification-blind. My judgement: this is not an open problem but a closed one; the honest position is that N_gen is an input.
- **A5**: a conjugation-odd, energy-valued object entering through a non-vanishing-type condition (mathematics; monolith reader guide 852–858).
- **The bridge from Y¹⁴ to any internal graph**: identify the interval coordinate, incidence and lengths with retained fibre states including the discarded transverse spectrum (mathematics; audits/GEOMETRY_DYNAMICS_BRIDGE_AUDIT_2026-09-09.md section 4). Nothing in the corpus does this.
- **A physical origin tying gauge density contrast to fermion response** that both excludes the matched-fermion counterexample and determines the electroweak angle (model-building).
- **Global evolution** of S2 beyond the local chart; existence of compatible constrained Cauchy data beyond admitted families (C86) (mathematics, but about a supplied model).
- **The calibration-preserving response** dP/du|_C for any row (computation; the predictive-power review's own decisive milestone, never evaluated).
- **A committed source of the solar lifting** and a CP source plus reheating model for η_B (model-building).
- **Total interacting PQ quality**; the 2.53×10⁻²³ Gaussian bound covers only its own sector (C34).

## 6. The selected classical graph model: what it is and what it is not

What it is (canon/CLASSICAL_REFERENCE_MODEL_2026-09-08.md, sections 1–2): one metric g, one size field b, 312 real coefficient scalars, a short edge with group (SU(4)×SU(2)_L×SU(2)_R)/ℤ₂, a long edge with group (SU(3)×Spin(5)×U(1))/ℤ₆, an 18-coordinate junction sigma section, gauge connections of dimensions 21 and 19, three families of five-dimensional Dirac multiplets, a relative U(1)_PQ connection with a charged messenger, edge lengths L₀b/4 and L₀b, and decoders that turn a dimensionless "Card" into dimensionful masses. The classical-graph reader counts eleven positive dimensionful parameters plus w* and ρ_Λ, roughly 370 Card numbers of which 312 are promoted to fields with a hand-chosen target, two flavour matrices written down by fiat, a list of zero-settings for portals and higher-curvature terms, and the Card's own metadata reading "Deterministic rational/identity fixture; no observed datum selected any coordinate" (map_classical.md, narrative (ii), red flag 1).

Where it came from: Gate 758 (2026-08-31) introduced it as "a coherent minimal successor to the failed shared-bulk scalar construction", a two-domain Hosotani/orbifold-GUT model whose PS-to-SM projector is "not metric-bundle-derived"; the long-edge Spin(5) is the SO(6,5) enlargement named in contract row S63-HIGGSBIRTH as "the smallest honest algebraic enlargement … but it requires mirror matter"; Gates 759–761 froze its fermion card, found no scale map L⁻¹=c_LΛ, and found the coupled theory not evaluable (map_classical.md, narrative (i)). The fibre's DeWitt metric, its (6,4) signature and R_F=−9 enter the S2 action nowhere; the S2 scalar target metric is a hand-chosen hyperbolic 313-space.

What the eleven "foundation steps" of 2026-09-07/08 established: local smooth existence, uniqueness in a fixed Coulomb/harmonic gauge chart, and continuous dependence for fully compatible constrained data of this supplied model in a small positive chart on T³ (correction C85), plus an assortment of exact finite algebraic checks ("26 exact checks", "87/87") that every paragraph says "do not certify" the continuum theorems. The canon's own sentence: "No physical parameter in this specification is fixed by the new existence theorem" (CLASSICAL_REFERENCE_MODEL line 223). This is PDE well-posedness for a hand-written classical field theory; it says nothing about the metric bundle.

What it is not: a vacuum. The reference angle θ*=1 exists only because a nonlocal selector κ(w−w*)² puts it there; with the selector removed the angular energy is monotone from θ=0; with it retained, one-loop stationarity fails for every κ>0 in the retained block (map_classical.md, red flag 2; PROGRAMME_STATUS lines 19, 29). The only electroweak-broken witness anywhere in this layer needs a gauge density contrast of 256 chosen by hand, has depth 8.45×10⁻⁶/L₀⁴, and moves its angle from 2.04 to 0.91 under a 1% change of a tuned far length (map_classical.md, red flag 11).

My judgement agrees with the reader's: S2 is a two-interval gauge-Higgs-unification model of the Hosotani–Sakamura type decorated with 312 boundary scalars, a Jordan-frame radion and an interval PQ sector. The only content Y¹⁴ contributes beyond what any Pati–Salam model builder starts with is a ℤ₂ topological restriction on the SM bundle (ρ₂c₁(det F)=0, contract row E4-VFHOME). The real mathematics in this layer (the chord theorem, the transparent-parent theorem, the gauge-only obstruction, the h(b) nonuniqueness, C17) would be publishable as results about interval gauge-Higgs models with minimal boundary structure. Presenting it in a 495-page monolith as "the present construction" of the metric-bundle programme is a change of subject that the corpus's own bridge audit concedes: there is no derivation "from the original metric-bundle premises to the physical field content, graph reduction and predictive action" (audits/GEOMETRY_DYNAMICS_BRIDGE_AUDIT_2026-09-09.md).

## 7. Empirical contact: scorecard

The phenomenology reader classified every ledger row and every September test against the normative documents. The category "genuine forward prediction that agrees with data" is empty (map_predict.md, narrative (i)).

| row / test | quantity | status | why |
|---|---|---|---|
| 1 | m_H ≈ 125–126 GeV | postdiction, conditional | the standard λ(Λ)=0 near-criticality mechanism with the cutoff relocated to 7.5×10¹⁴ GeV; that cutoff takes 3.1 of its 3.5 decades from measured α_s; band closure rides on m₁₂²=0.9952w², which Gate 444 proves no committed channel generates |
| 3 | sin²θ₂₃ = 0.4888 | labelling-internal diagnostic | the same matrix in the standard mass-ordered convention gives sin²θ₂₃=1.000 and \|U_e3\|²=0.956 (rem:solar-flavour-status) |
| 4 | sin²θ₁₃ = 1/(2(1+m_s/m_d)) | postdiction with a post-hoc factor | GST θ_d=√(m_d/m_s) times a μ–τ-maximal block, the textbook θ₁₃≈θ_C/√2; the ledger m_s/m_d=20 gives 0.0238, observed 0.0220 "requires" 1.0864, and script 53 then identifies the factor with e^{1/12}=1.0869; the "0.05% concordance" compares the derived 21.74 with the value inverted from observation; lattice m_s/m_d≈20.1 sits ≈7% below 21.74 and is RG-invariant, so the "scheme translation" caveat cannot absorb it |
| 5 | strong CP θ̄=0 | reopened `[OPEN]` | correction C3-CP: Hermiticity gives a real determinant of undetermined sign; the 9×10⁻²² radiative number withdrawn |
| 7 | m_μ/m_e | refuted ×2.49 | mandated matching |
| 11 | gauge-coupling relation | refuted at fixed scales | Gate 426; "460σ" and the e⁹⁶ no-rescue theorem withdrawn by the 2026-09-10 reassessment, the inconsistency not |
| 2, 10, 21 | ordering, solar sector, octant | parked / withdrawn | the committed texture gives sin²θ₁₂=3×10⁻⁴ (script 459) |
| 13, 14 | Jarlskog, GJ down-mixing | audits / anchors | consume V_us, m_s/m_d, m_e/m_μ |
| 15–17, 19, 20 | κ_λ, ΔN_eff, LFV, DM nulls | "the SM is right" nulls | cannot confirm; row 15 contradicted by the admitted cubic Wilson coefficient |
| 18 | τ_p ~ 10³⁴ yr | conditional on an unspecified ΔB=1 completion | Gate 586 requirement 7 |
| 22 | tensor r | no value | C10-COUNTERTERM |
| leptogenesis | η_B | out of reach ×205; solar source short ×22.65 | Gates 733–735 |
| 2026-09-08 threshold test | m₂/m₁ | 1.4389 vs 206.77 | frozen synthetic Card |
| 2026-09-08 Thomson holdout | α⁻¹ | 71.2 vs 137.04 | b=1 reference |
| 2026-09-08 flavour selection | m_τ | 21606 vs 1777 MeV; \|V_ud V_us\|=0 | localization ansatz; aligned spurion |

The normative statement is PROGRAMME_STATUS line 81: "No new observed Higgs/flavour/EDM/proton/dark-matter/inflation/baryogenesis prediction follows." The 2026-08-26 consolidation's "forward predictions that hold" (rows 3, 4, 5, 17, 20) were all conditional, reopened or demoted within twelve days.

Parameter accounting: the corpus refuses a count ("no fixed finite parameter count shared by all extensions"). The old branch consumes at least eight measured anchors, four interface data, one imposed boundary condition and about nine discrete choices and returns roughly eight in-window numbers, several reusing the inputs; the S2 branch has hundreds of supplied numbers and, by the exact-row nonuniqueness theorem, infinitely many free physical vertices even after calibration (map_predict.md, narrative (v); map_classical.md, narrative (ii)).

## 8. Process and epistemics

Volume against content. The repository holds 790 Python scripts, 529 gate records (496 numbered), roughly 200 dated audits, a monolith of 37,000 LaTeX lines (458 pages at the 7 September build, 495 by 8 September), plus five standalone papers. Against this, the established content of section 2 fits in about fifteen pages, and the KO-6 paper is 26 pages.

The reset and the corrections. A foundation reset was installed on 2026-08-14 (Gate 586) because maintained surfaces presented kinematics "as a selected physical group, connection, propagating field or multiplicity", used the wrong fibre curvature sign, conflated a₂ and a₄ weights, advertised r=0 as a prediction, and carried zero-parameter slogans (gates/500-599/FOUNDATION_SEMANTIC_PROPAGATION_GATE_v94.md, required repairs 1–8). Three weeks later, the 7 September corrections (C1–C86) fixed the metric normalization, withdrew the strong-CP forward claim, corrected the Mellin-to-heat weights f̂_k=f_k/Γ(k), declared the singular cutoff diagnostic non-physical, and recorded that fourteen-dimensional weights cannot be transferred to the graph. Both events were healthy; both were needed because closures had been declared ahead of derivations.

Recurring failure modes, each documented by the corpus about itself:

1. Stale constants propagated through several gates before provenance was checked: the instanton value 10⁻⁴ belonging to a retired coupling; the isolated light mass off by 26.7×; "two of two constants audited turned out mis-sourced" (PROGRAMME_CONSOLIDATION_2026-08-26.md, section 6).
2. Structure elaborated on top of untraced inputs, then walked back: gates 728–732 built on inputs that 733–735 dismantled (same source).
3. Finite checks read as continuum proofs: the September foundation paragraphs lead with "26 exact checks", "36", "28", "42", "41", "51", "87/87", each followed by the sentence that the checks do not certify the theorems (map_classical.md, red flag 4).
4. Certificate bugs surfacing only through order-by-order cross-checks: the exact-action Hermitisation error of 7 September completed mode blocks within the block rather than across the pair, producing a non-Hermitian Hessian and a spurious "ζ_H within 4% of 2" result later invalidated (recorded in the prior session's memory; the audit files are audits/GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_V2_AUDIT.md and companions).
5. Closure language for conditional results: "A_reg is not a premise. It is derived twice" survives at monolith line 9869 against contract rows GEN3-COV/GEN3-FAC `[AX]`; rem:center-resolution still says the holonomy sector "is dynamically selected" against Gate 537 (map_discrete.md, red flags 1, 3).
6. Unbannered supersession: 497 of 529 gate documents carry no banner; ledger row 4 still reads "forward", row 16 still reads "U", the "460σ" figure survives in three normative places after its withdrawal (map_predict.md, red flags).
7. Model replacement presented as continuation: the September interval graph is a successor to a failed construction, born in a gate that calls it "not metric-bundle-derived", yet the monolith's section 3 presents it as "Present construction".

Is the gate system helping? On the evidence, it catches errors well and late. Pre-registration with declared kills is genuinely good practice, and gates 529, 537, 538, 584, 603, 731, 752, 756 are exactly the kind of sharp negatives that pre-registration produces. But the same machinery manufactures volume: a certificate passing its finite checks is treated as an event even when its physical content is nil, and each event generates gate records, ledger rows, monolith passages and audits that later require correction. The corpus's own consolidation diagnosed this on 26 August ("twenty-nine gates of dynamics work have added conditional structure above two unclosed foundations without reducing the conditionality") and recommended consolidation around the structural core. The fortnight that followed produced eleven foundation steps and a new model instead.

What a hostile referee would say first: that the paper is a 495-page document whose abstract-level claims (Pati–Salam from the DeWitt metric; one 16; a hypercharge formula) are fifteen pages of clean mathematics already published independently, that everything past those pages is either conditional on two open analytic problems or imported, that the only quantitative confrontations with data have failed, and that the authors' own status document says no prediction follows. The referee would then ask why the paper is not fifteen pages long.

## 9. Red flags and internal inconsistencies

Collected from the three reader maps and my own reading; the maps carry locators.

- The global-saddle theorem stack invokes a positivity lemma whose hypothesis Gate 529 refuted for the committed coefficients, and its downstream numbers (Λ_det=7.46×10¹⁴ GeV, M₃=5.61×10⁹ GeV, M_X=1.03×10¹⁶ GeV) are still printed as forward in the monolith and carried as branch-local in the logical chain; no document marks them as resting on a refuted hypothesis.
- The "immutable inputs" of S2 are a synthetic validation fixture (Card metadata: "no observed datum selected any coordinate; all engine tests remain not_run"), yet its charged-lepton pole ratio is compared with CODATA as a "prediction deliverable" and reported in PROGRAMME_STATUS as a "conditional incompatibility".
- The S2 "stationary reference" is not a vacuum of S2 under any established sense (selector-inserted; one-loop stationarity fails for all κ>0), yet the canon calls it "Usable now".
- 312 four-dimensional singlet scalars with a free mass are added to the Standard Model content with no assessment of cosmological, fifth-force or Higgs-portal consequences, and their one-loop counterterm already lies outside the finite potential ansatz.
- Row 4's closure is a documented postdiction; the corpus quotes only the old [17,22] band for m_s/m_d and deflects current lattice values with a scheme caveat that cannot apply to an RG-invariant ratio.
- The reactor "agreement" and the solar refutation are one committed matrix read in incompatible labellings.
- thm:austermann-k3-index's bulk condition c₁(L)²=8 has no external source (rem:austermann-provenance).
- Gate 584's certificate reruns at 31/32 on 2026-09-13 (a text-needle failure); cosmetic, but the contract header lists it as a frontier certificate.
- The monolith's outlook still calls the framework "predictive in the Popperian sense" and lists five near-term tests, in the same document whose status section says none of those observables are forward predictions.
- The consolidated tables still print τ_p, M_DM, Ω_DM, Σm_ν, m_ββ and T_rh from branches the same tables label historical or flavour-invalid.
- The 2026-09-08 threshold candidate scale (L₀⁻¹=88.75 MeV) implies additional charged leptons below 1 MeV, treated as a deferred "wider spectrum" question rather than an immediate exclusion.
- topics/ADE_INPUT_DECOMPOSITION.md (unbannered) still asserts "3=disc(E₆) derived" and "no independent three generations input", both contradicted by the contract.

## 10. The load-bearing structure in one diagram

```
F0-X spin Lorentzian base [AX]
  └─ F0-Y  Y = Lor+(T*X), fibre GL+(4)/SO0(1,3), homotopy S^3 [DEF]
       └─ F1-G DeWitt family unique [THM]
            ├─ F1-SIG (6,4) for lambda < -1/4 [THM]      F1-CURV R_F = -9 [THM]
            └─ F1-L  lambda = -1/2 [AX]  <── Gate 603: no natural observer [NEG]; Gate 588 HKT match [COND]
                 ├─ K1-ALG  compact FRAME algebra = Pati-Salam type [THM]   (C2-ACTION: not an isometry group)
                 ├─ K2-16   half-spin 16; Cl(7,7) MW spinor = (2,16)+(2bar,16bar) [THM]
                 ├─ hypercharge Y = (B-L)/2 + T3R [THM]
                 ├─ compact reduction A^m = 0 [THM]
                 └─ KO-6 finite algebra M4(C)+H_L+H_R -> C+H+M3(C) [COND on KO-6, envelope, maximality, Majorana != 0]
       E2-NOREACH: metric generates no PS connection [NEG]; Gate 538: dim G <= dim so(n) [THM, general]
       S0-KREIN: no canonical positive completion [NEG]
            └─ E1-PHYS  global form, bundle, INDEPENDENT connection, propagating 16 [AX]
                 └─ S1-SA  operator, domain, cutoff, trace prescription [AX]
                      ├─ S3-LOR  absolute Lorentzian trace [OPEN]  ─┐
                      ├─ S5-BVOPEN  BV complex-power calculus [OPEN] ─┼─ S2..S78: 54+ rows, all [COND] or [NEG]
                      └─ Lambda_det = 7.46e14 GeV [COND; proof invokes a lemma refuted by Gate 529]
       D1-ADE  crepant ADE bubbles (+ premise (b)) [AX]  <── Gate 529 coercivity fails [NEG]
            ├─ E6 cap, S^3/T*, deck Z3, eta ledger [THM given D1-ADE]
            ├─ A4 nontrivial holonomy [input; trivial vacuum preferred]   A5 L<->R [input; irreducible]
            └─ GEN3-COV, GEN3-FAC [AX]  <── Gate 584 rank-free [NEG]; 592/595/602/605 [NEG]
                 └─ three families, Z3 textures  ──> rows 3, 4 (postdictions), 7, 11 (refuted), leptogenesis (out of reach)
       S2 interval graph (Gate 758, "not metric-bundle-derived") [supplied model]
            ├─ C85 local smooth existence [THM about the supplied model]
            ├─ chord / transparent-parent theorems: EW-symmetric endpoint wins [NEG, class]
            └─ threshold, Thomson, flavour holdouts: fail by 144x, 92%, 12x [NEG, model]
```

## 11. Assessment: where the programme's durable value actually lies

1. **The kinematic core**, sections 2 of this report: fifteen pages of theorems that survive every correction. Its novelty is shared with Austermann (PLB 2026); the programme's version is more carefully scoped (frame algebra, not gauge group; slots, not fields).
2. **The naturality bound** (Gate 538). If it is genuinely absent from the natural-bundle literature in this form (the gate's own K6 kill checked Epstein, Stredder, Kolář–Michor–Slovák, Eck, Fatibene–Francaviglia and did not fire), it is a citable general theorem: Levi-Civita is the largest natural connection any metric admits. It should be written up alone.
3. **The no-natural-observer theorem** (Gate 603) and the no-canonical-majorant result (Gate 591). Together they say precisely why the (6,4) fibre cannot be quantised canonically without auxiliary data; that is a useful negative about the whole "observerse" idea.
4. **The KO-6 finite-algebra reconstruction.** Conditional, finite-dimensional, checkable by hand, and the one result that speaks the language of the community most likely to engage (noncommutative geometry). The outreach draft to van Suijlekom is the right instinct.
5. **The obstruction catalogue.** The rank-free family theorem, the exact deck grading, the coercivity failure, the trivial-vacuum theorem, the trace-direction no-go, the chord theorem. These are real results about what a class of constructions cannot do, and they are more valuable than the conditional positives built around them.
6. **The 2026-09-09 interval-model theorems**, relabelled as what they are: results about minimal-boundary interval gauge-Higgs models.

What has no durable value in its present form: the dynamics spine (54 conditional rows on two open foundations), the determinant cutoff and every scale derived from it, the flavour and cosmology tables, and the S2 model as a candidate "metric-bundle Standard Model".

The consolidation of 26 August was right and should be executed: state the kinematic theorems, the general negatives and the KO-6 result as a tight claim set, explicitly separated from everything conditional; relabel the interval model as a separate piece of model-building with its own name and honest input count; retire the ledger rows that the normative documents already disown. If dynamics work continues, the only effort that reduces conditionality is on S3-LOR and S5-BVOPEN, and that is a mathematics programme. The design question, whether a different construction would make those two problems disappear rather than require their solution, is addressed in the companion design report.
