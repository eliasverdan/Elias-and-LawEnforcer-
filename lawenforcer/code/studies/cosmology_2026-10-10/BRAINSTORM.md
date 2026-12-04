# Dark energy, dark matter and singularities: what the observed universe says about the metric bundle (10 October 2026)

*Exploratory brainstorm at the author's request: "our metric bundle program has stalled. our kinematics are as strong as
theyve ever been, but the dynamics and vacuum escape us. i think part of it may be because we are still not considering
all the observed ingredients in the universe … dark energy and cosmological constant, dark matter, blackhole/big bang
singularities etc. … maybe we missed something, or our work since then could allow us to glean an insight." Not a frozen
protocol: nothing here counts as a verdict under the programme's rules. Scripts and logs are in `working/`. Revised the
same day after a referee pass (4 must-fix and 7 should-fix findings, all applied; see §9).*

Tags: **[C]** computed here (script named), **[R]** from the programme's records (file named), **[I]** argument or
inference, **[L]** literature (checked where stated), **[S]** speculative.

## 0. Bottom line

1. **No cosmological ingredient supplies the missing vacuum dynamics.** Every route tried below runs into one of the
   28 Sep traps (§7). The 29 Sep scoping's verdict stands: inflaton, dark matter and Λ are outside the construction,
   as the vacuum is.
2. **What is new is kinematic, and smaller than a first pass suggested.** The record already ties the fibre's
   conformal sign to attractive gravity through Giulini–Kiefer, with the threshold at λ < −⅓ (monolith, paper 1,
   Gate 588; §2.3). Here is what this note adds:
   - **[C] The cosmological term encodes λ = −½.** √(−det(η+h)) = 1 + ½ tr H − ¼ G₋½(h,h) + O(h³). More generally the
     Hessian of |det|^p is −p G₋ₚ. This characterises λ = −½ without a gauge choice: it is the volume element's
     Hessian. The λ = −½ half of F2 follows.
   - **[C] The gradient of the cosmological term is the conformal direction η ∈ V₋.** Its level sets are the
     unimodular slices, with frame group O(6,3), on which the family is vector-like, (4,2) ⊕ (4̄,2). As a type
     dictionary only, the cosmological term's linear part is the gravitational partner of the electroweak vev (§2.2).
   - **[C + L] A second bridge to Giulini–Kiefer.**
     - The Schur complement over the lapse (harmonic time) compares velocity forms with velocity forms. It gives
       λ₃ = λ/(1+λ) and reproduces the ADM velocity metric at GR without renaming velocities as momenta.
     - It puts Giulini–Kiefer's attraction threshold exactly at the Pati–Salam threshold λ = −¼, for −1 < λ.
     - Under this bridge the record's "three levels" (−¼ from the conformal sign, −⅓ from attraction, −½ from GR) lose
       their middle step: attraction and PS type coincide.
     - It is a choice of bridge, not a derivation. AX-LAMBDA stays (Gate 588's rules).
   - **[C] The Big Bang's BKL billiard runs on the fibre.** Kasner in harmonic time is a null geodesic of the fibre at
     exactly λ = −½, so the BKL billiard near the Big Bang and inside black holes runs on the programme's fibre. It
     sees no Pati–Salam structure.
3. **Dark matter [C + R].** The spin–PS global form gives R = P_M(−1)^{2s} = +1 on every admissible field.
   - The record already had "no new particle is stable" and "no gauge-singlet fermions" (SCOPING §2, §3.2).
   - New here: **no N = 1 supersymmetry with PS-neutral supercharges** (every superpartner, the gravitino included, is
     inadmissible). So neither neutralino nor matter-parity dark matter is available.
   - Dark matter is a declared input.
4. **Data hooks.**
   - At best-fit angles, the leptogenesis texture's lowest Σm_ν (64.1 meV) is DESI-DR2-compatible by 0.1 meV.
     With free angles there is no robust floor (BAU-S), and BAU-D's δ-dependence holds in H2 only.
   - The tighter 2026 ΛCDM numbers (53–57 meV) are in tension with every normal-ordering spectrum (≥ 58.8 meV), ours
     included. w₀w_a relaxes the bound to 95–170 meV.
   - *Correction, 18 Oct 2026* [L, `../bundle_predictions_2026-10/working/referee.txt` M2, S6].
     - The 57 meV came from 2601.16165, a reanalysis of DESI DR1 by authors outside the collaboration. Its current
       abstract (v3, 28 Aug 2026) gives M_ν < 0.049 eV (ΛCDM; full shape + BAO + CMB + SNe) and < 0.077 eV (w₀w_a).
     - The collaboration's own update is DESI DR2 Results IV (July 2026, arXiv:2607.27410), which adds ACT DR6 and
       SPT-3G D1 to the CMB. It gives Σm_ν < 0.0592 eV with Lyα full shape and < 0.0565 eV without, and w₀w_a 0.166 eV.
     - Under DIP's OD1 and K12 these Σ ≥ 0 bounds are reported only, and 56.5 meV, which excludes the normal-ordering
       floor, is inadmissible as D4 is. The deciding row stays D2′, which every band of the packages passes.
     - The squeeze falls on normal ordering itself; the packages sit 1.4–5.3 meV above the floor.
   - Hyper-K tests reading N's exact baryon number.
   - Axion dark matter at the PS scale would force r ≲ 10⁻¹².
5. **A correction [C].** The 29 Sep inflaton row used the non-conformal sign of ξ.
   - With the conformal sign, a quartic gives ε > 4/3 everywhere.
   - A double well inflates only if its vev approaches √6 M̄, which is Kallosh–Linde's conformal inflation with a
     Planckian vev.
   - The programme's vevs are ≲ 10¹⁴ GeV, so no spectral scalar is the inflaton.
   - The numbers λ ≈ 2 × 10⁻¹¹ at φ* ≈ 15 M̄ are withdrawn.
6. **Black holes.**
   - The species scale for the programme's content is 10^17.08–10^17.31 GeV [C]. It lies outside M-Sigma's central
     member's window (≤ 10^16.53), but inside the heavier-Σ members' windows (to 10^17.19, kill windows to 10^17.56).
   - Quantum gravity breaks reading N's exact B only at unobservable rates.
   - **[I, speculative, unchecked]** Gauged (−1)^F might let the periodic spin structure on a circle bound (a
     Z₂-string-dressed bubble of nothing). If so, it would evade the Ooguri–Vafa version of the swampland constraint on
     Majorana neutrinos, but not the AdS-distance version.
7. **Recommendation (§8).** Restatement material, if the author wants it:
   - the volume-Hessian characterisation of λ = −½;
   - the second Giulini–Kiefer bridge, next to the record's;
   - the supersymmetry exclusion, in the global-form section.

   Also: an erratum line for the inflaton row, and no new completion test unless the author chooses one.

## 1. Where cosmology stood, and what the work since 29 September adds

The 29 Sep scoping (`notes/topology_cosmology_2026-09-29/SCOPING.md`) found a small cosmology:
- PS breaks before the end of inflation;
- exact B (reading N) makes leptogenesis the only baryogenesis route;
- no inflaton (ξ = 1/6), but the SM vacuum is safe;
- no dark matter; Λ only as a conditional sign; the gravitational contour undecided (Test G).

What the later work adds that bears on cosmology:

| result | why it matters here | record |
|---|---|---|
| Spin–PS: G_F = (Spin(1,3) × PS)/⟨(−1, c)⟩, c = exp(3πi(B−L)) = (−1)^F | makes R-parity trivial (§4); gauges (−1)^F (§5.2) | [R] restatement, global-form section (`sec:globalform`); SCOPING §3.2 |
| Unimodular fibre (6,3), family vector-like (7 Oct); "the conformal mode supplies SU(2)_R and the chirality" | Λ couples to that direction (§2) | [R] `notes/minimal_rep_2026-10/NOTE.md` §1.5, l.79 |
| Soldered image T of the conformal mode, if dynamical, breaks SU(2)_L × SU(2)_R → SU(2)_V | the internal counterpart of §2.2's dictionary | [R] `notes/soldering_2026-10/NOTE.md` L6 (l.245–250) |
| BAU-S, BAU-D neutrino results | DESI's bound depends on the dark-energy model (§3) | [R] RESULTS_2026-09-30_testBAU-S (l.429–450, 566–568), …BAU-D (l.447–458, 496–497, 556) |
| M-Sigma: surviving windows for the multiple-point boundary | compare with the black-hole species scale (§5.2) | [R] RESULTS_2026-09-30_testMSigma_mpp_sigma_closure.md (verdict block) |
| Giulini–Kiefer already used: restriction bridge λ = −α, attraction ⟺ λ < −⅓, helium 0.4 < α < 0.55 | the starting point of §2.3 | [R] monolith l.1932–1951; `series/paper1_kinematic_core.tex` rem:three-levels (l.302–316); Gate 588 |

## 2. The cosmological term is the fibre's own potential [C]

Notation: H = η⁻¹h, G_λ(h,h) = tr(H²) + λ(tr H)², V₋ = shifts ⊕ conformal mode, V₊ = shears ⊕ lapse-like mode (the
e0 observer's split). Script: `working/cc_fibre_checks.py`, log `…_run1_output.txt`.

### 2.1 Expansion of √(−g)

- **A1.** √(−det(η+h)) = 1 + ½ tr H − ¼ G₋½(h,h) + O(h³), checked symbolically for a general symmetric h.
  - The quadratic part of Λ√(−g) is the λ = −½ DeWitt form. This is the familiar remark that a cosmological constant
    gives the graviton a non-Fierz–Pauli "mass term" (Fierz–Pauli is G₋₁).
  - What is new for the programme is that this combination is exactly its fibre metric.
- **A2.** The second derivative of |det(η + th)|^p at t = 0 is −p G₋ₚ(h,h). So λ = −½ is the density weight ½ of the
  volume element, in every dimension.
  - This fits EHTW's level-zero forms ([R] K(E10) note): −½ on every very-extended (spacetime) gravity line and −1 on
    the over-extended (spatial) ones. Those are the volume element's Hessian and its lapse reduction (§2.3) [I].
- **A3.** For null v, det(η + t v⊙w) = −(1 + t v·w)² exactly (a rank-two perturbation). So √(−det) is affine in t and
  the quadratic term vanishes: by A1, G₋½(v⊙w, v⊙w) = 0 for every w.
  - This is the λ = −½ half of F2. The other half, that no other λ makes N_v null, is the direct computation
    G_λ(v⊙w, v⊙w) = (2 + 4λ)(v·w)².
- **Characterisations of λ = −½ now on record:**
  - de Donder graviton kinetic metric (gauge-fixed);
  - Q1's involution (the observer polarisation, specific to n = 4);
  - F2;
  - EHTW;
  - GR's trace reversal and the Bianchi identity (monolith l.1953–1956);
  - HKT via Gate 588's momentum bridge.

  New here: the Hessian of the volume element (A2), which needs no gauge choice and no bridge.

### 2.2 The gradient, its stabiliser, and chirality

- **A4.** ½ tr H = G₋½(−½η, h). So the gradient of the volume with respect to the DeWitt form is −½η, a negative-norm
  vector (G(η,η) = −4) lying in V₋ (|η − P_{V₋}η| = 10⁻¹⁵).
- **A5.**
  - stab_{so(6,4)}(η) = so(6,3), dim 36.
  - With the e0 majorant, K ∩ stab(η) = so(6) ⊕ so(3), dim 18.
  - The level sets of the volume are the unimodular slices, whose tangent η^⊥ (traceless h) has inertia (6,3) for
    every λ (part E; [R] minimal_rep NOTE §1.5).
- **A6** [R + I].
  - The 16 of Spin(6,3) is (4,2) ⊕ (4̄,2): vector-like. It is the 16 of Spin(6,4) restricted to SU(4) × SU(2)_V, the
    diagonal of SU(2)_L × SU(2)_R: the content of Pati–Salam after a bidoublet vev, where Dirac masses are allowed.
  - The so(3) of K ∩ stab(η) is the projection of the spatial rotations: it rotates the three shifts and fixes η.
- **A7.** −½G₋½ has inertia (4,6): the volume is convex along V₋ (the weak half) and concave along V₊ (the colour
  half).

**The dictionary these give** (groups and representations only; in the separated reading nothing physical connects the
two columns):

| gravity, at a point | internal Pati–Salam |
|---|---|
| conformal direction η, the gradient of √(−g) | neutral, custodial-singlet direction of the bidoublet |
| the cosmological term's linear part (a tadpole along η) | the electroweak vev |
| stabiliser O(6,3), observer-compact part O(6) × O(3) | SU(4) × SU(2)_V (PS after a bidoublet vev) |
| spatial rotations of the shifts | custodial SU(2)_V |
| the three shifts (lapse and shift are multipliers) | the three eaten Goldstones |
| the conformal mode (fixed by the Hamiltonian constraint) | the physical Higgs boson |
| level sets of √(−g) (unimodular slices), type (6,3) | the vector-like family (4,2) ⊕ (4̄,2) |
| Λ and m_H², the two relevant parameters of GR + SM | both sit in this one slot |

The shifts ↔ Goldstones and conformal mode ↔ Higgs rows were already noted (9 Oct, in chat).
- The soldering note found the internal counterpart: the soldered image T of the conformal mode, if made dynamical,
  breaks SU(2)_L × SU(2)_R → SU(2)_V ([R] soldering NOTE L6).
- What is new is that the *cosmological term* fills the "vev" row on the gravitational side, with the right stabiliser
  and the right (vector-like) remnant.

### 2.3 The lapse, attractive gravity, and the record's Giulini–Kiefer bound

- **B0. What the record already has** [R].
  - **Monolith** (§"The Giulini–Kiefer bound (secondary confirmation)", l.1932–1951):
    - prop:param: "G_λ restricted to the spatial sector gives λ = −α";
    - gravity attracts iff α > ⅓, "giving λ < −⅓";
    - helium 0.4 < α < 0.55;
    - λ = −½ distinguished by GR, the involution, the Bianchi identity and "observational centrality".
  - **Paper 1**, rem:three-levels (l.302–316): (1) the conformal sign gives λ < −¼; (2) attractive gravity gives the
    tighter λ < −⅓; (3) trace reversal selects −½. The weaker rays "do not erase the selector".
  - **Gate 588** (HKT; `gates/500-599/HKT_LAMBDA_SELECTOR_GATE_v94.md` l.200–250):
    - the spatial restriction matches the ADM *momentum* co-metric (coefficient −½), while the ADM velocity metric has
      −1;
    - "a form acting on velocities is not to be renamed a form acting on momenta";
    - verdict: AX-LAMBDA → AX-HDA-BRIDGE, no ledger reduction.
- **B1** [C, part C]. Take homogeneous, zero-shift deformations, with H⁰₀ = 2a (the lapse) and spatial block s,
  t = tr s. Then

  G_λ = 4(1+λ)·(a + λt/(2(1+λ)))² + tr s² + (λ/(1+λ))·t²,   and each shift adds −2|v|².

  - The Schur complement over the lapse direction gives the canonical parameter **λ₃ = λ/(1+λ)**.
  - At λ = −½ the spatial part is the ADM / Wheeler–DeWitt *velocity* metric (λ₃ = −1), and the lapse part is
    2(a − t/2)². That lapse part vanishes in harmonic time, N ∝ √h (the gauge of the cosmological billiards).
  - The inertia adds up: (5,1) + lapse (1,0) + shifts (0,3) = (6,4).
- **B2** [L, read in full: Giulini–Kiefer, Phys. Lett. A 193 (1994) 21, gr-qc/9405040].
  - Their line element on Riem Σ is tr(H²) − β(tr H)² (velocities, GR β = 1), and the momentum metric has parameter α,
    with α + β = 3αβ (GR α = ½).
  - It is degenerate at β = ⅓ and indefinite above, where the minus sign is the scale factor.
  - Eq. (8): the volume's acceleration carries −(3α − 1). Gravity attracts, and Λ > 0 acts repulsively, exactly on the
    indefinite side.
  - Eq. (11): G_cosmo = 2G/(3β − 1). Helium (1994) gave α ∈ [0.40, 0.55].
- **B3. A second bridge** [C, `working/gk_lambda_map.py`].
  - The record's bridge restricts (a = 0) and compares with GK's α (momentum) form, which is why Gate 588 needs a
    momentum-to-tangent bridge.
  - The Schur bridge compares the programme's velocity form with GK's velocity form (β = −λ₃). At GR it gives the ADM
    velocity coefficient −1 directly, with no renaming.

  | | record's bridge (restriction) | Schur bridge (this note) |
  |---|---|---|
  | map | λ = −α (momentum form) | λ₃ = λ/(1+λ) = −β (velocity form) |
  | GR | −½ ↔ α = ½ | −½ ↔ β = 1 |
  | attraction (indefinite WDW metric) | λ < −⅓ | −1 < λ < −¼ |
  | helium 1994 (α ∈ [0.40, 0.55]) | λ ∈ [−0.55, −0.40] | λ ∈ [−0.667, −0.458] |
  | G_cosmo/G_N ∈ [0.90, 1.13] (BBN-level, order of magnitude [L, from memory]) | λ ∈ [−0.522, −0.483] | λ ∈ [−0.518, −0.480] |

  - The two bridges agree at GR. They disagree on −⅓ < λ < −¼: attractive under the Schur bridge, repulsive under the
    restriction.
  - Below λ = −1 the Schur bridge breaks down. The lapse coefficient 4(1+λ) turns negative, λ₃ > 1 and the reduced
    metric is definite (GK's repulsive side), while the 4D form is still (6,4) (log: λ = −1.5, −2, −3).
  - Hořava–Lifshitz's λ_HL is GK's β, so the Schur bridge maps the PS threshold to HL's λ_HL = ⅓ [L, from memory].
- **What it means** [I].
  - Under the Schur bridge, and on −1 < λ, **the fibre is Pati–Salam type exactly when the reduced Wheeler–DeWitt
    metric is indefinite**: the regime in which GK show gravity attracts and Λ > 0 accelerates. Levels (1) and (2) of
    rem:three-levels then coincide.
  - **It is a choice of bridge, not a derivation.**
    - The programme's λ is not a parameter of a family of dynamical theories, so any off-GR comparison needs a
      deformation family and a bridge.
    - The Schur bridge's advantage is that it compares like with like and reproduces the ADM velocity metric at GR.
    - Its cost is that it treats the lapse (a Lagrange multiplier in the canonical theory) as a direction to reduce
      over, which is a gauge choice (harmonic time) for homogeneous modes.
    - By Gate 588's rules a numerical match cannot delete AX-LAMBDA. At best it exchanges it for a stated bridge input.
  - **Observationally**, both bridges put λ within a few per cent of −½: the record's "observational centrality",
    restated.
  - **Trap 1, read through this** (a gloss, not a theorem). The conformal-mode part of the indefiniteness is the sign GK
    tie to attraction, and the shift part is the Lorentzian signature (negative for every λ). Neither can be changed.
    Trap 1 can only be routed round:
    - by a gauge symmetry, as GR does;
    - by a majorant, as every healthy result in the programme did;
    - or by infinitely many fields, as in the minimal representation ([R] minimal_rep NOTE: "Trap 1 is a statement
      about finitely many fields").
- **Caveat.** λ ≠ −½ does not define a diffeomorphism-invariant theory (GK: only β = 1 closes the
  hypersurface-deformation algebra without extra fields). Every off-GR statement here lives inside the GK/HL
  deformation family.

### 2.4 The Big Bang and black-hole interiors run on the fibre

- **C1** [C, part D]. Kasner in harmonic time, g(τ) = η exp(τ diag(2, 2p₁, 2p₂, 2p₃)), is a geodesic of the fibre for
  every λ (the symmetric-space exponential; the Euler–Lagrange check is exact).
  - On the Kasner constraints, G = 4a² + 4 + 4λ(a+1)². At λ = −½ this is 2(a−1)², null exactly in harmonic time
    (a = 1).
  - A null lapse exists iff λ ≤ −½, so λ = −½ is the double root.
- **Consequence** [I + L].
  - Near spacelike singularities (the Big Bang, and the Schwarzschild interior, Kasner (−⅓, ⅔, ⅔)), gradients
    decouple (BKL).
  - Each point's metric then moves on null geodesics of this fibre between wall bounces. This is the one regime in
    which the fibre is the literal configuration space of physics.
- **What it does not give** [R + I].
  - The billiard sees only the ADM 3D sector (harmonic gauge freezes the lapse direction).
  - The fibre's holonomy is Lorentz ([R] the join, JN2), so transporting the 16 through the billiard rotates only
    spacetime spin.
  - K(E10) is closed by level parity ([R] 7 Oct).
- **A rhyme to record and drop** [I]. Every Kasner epoch has exactly one negative exponent, so a generic spacelike
  singularity supplies a time direction and a distinguished axis: formally the framed observer (n, u). Using it would
  couple the internal vacuum to the spacetime frame, which is the identified reading, excluded.

### 2.5 What this buys, and what it does not

- **It buys:**
  - a characterisation of λ = −½ with no gauge choice and no bridge (A2), and with it F2's λ = −½ half (A3);
  - a second Giulini–Kiefer bridge that respects Gate 588's velocity/momentum rail and aligns the attraction threshold
    with the PS threshold (B3);
  - the BKL fact (C1);
  - a physical gloss on Trap 1's conformal part.
- **A remark on unimodular gravity** (conditional; demoted after refereeing).
  - In the separated reading the fibre is that of the bundle of pointwise metrics, which exists whatever the dynamics.
    So no formulation of gravity changes the bundle's type.
  - Only on the stronger reading, where the type is matched to gravity's *dynamical configuration space*, do
    fixed-determinant unimodular gravity and Weyl-transverse gravity give the vector-like type (6,3).
  - Henneaux–Teitelboim unimodular gravity (full metric plus an auxiliary field) and vacuum-energy sequestering keep
    the conformal mode. The bundle's chirality says nothing against them, so it does not force the old vacuum-energy
    problem on the programme.
  - A Weyl-lifted theory with a dilaton (BST) keeps the direction in the dilaton: (6,3) ⊕ (0,1) = (6,4).
- **It does not buy:**
  - a number;
  - a vacuum;
  - any relation between Λ and v.

  Reading the §2.2 dictionary as an identification ("Λ ≠ 0 because the electroweak vev is non-zero") is Trap 3: it
  implies no quantitative relation, and the two scales differ by 10⁻³⁰ in units of their natural sizes.

## 3. Dark energy and the cosmological constant: ideas screened

| id | idea | content | screen | keep? |
|---|---|---|---|---|
| E1 | Λ ↔ electroweak vev as a principle ("type locking") | §2.2's dictionary as dynamics | Trap 3; no checkable relation; the internal-metric field that would carry it is the dead metric-valued Higgs (Trap 1) | no; keep only the dictionary |
| E2 | Unimodular / Weyl-transverse gravity versus chirality | §2.5 remark | needs a premise stronger than the separated reading; formulation-dependent (Henneaux–Teitelboim and sequestering are untouched) | record as a conditional remark; not restatement material |
| E3 | Baum–Hawking: Λ → 0⁺ from the no-boundary weight | needs Euclidean-first | Test G: the construction does not fix the contour [R] | no |
| E4 | Anomaly-induced conformal-mode dynamics (Antoniadis–Mazur–Mottola) or vacuum-energy sequestering (Kaloper–Padilla) | the spectral a₄ *is* the trace anomaly, so the content fixes its coefficients; sequestering's residual Λ is the average of T^μ_μ | contested and not bundle-specific; sequestering is compatible with the bundle (§2.5) but predicts nothing here [L, from memory] | no, record |
| E5 | DESI-conditional neutrino statement | §3 below | a data hook shared with every normal-ordering model; not a test of the bundle | **yes**, data-watch |
| E6 | Coincidences: our m₁ edges (1.3–4.6 meV) ≈ ρ_Λ^{1/4} = 2.24 meV; ρ_Λ^{1/4} ≈ (2.3 TeV)²/M̄ | numerology | Trap 3 | no |
| E7 | A spectral quintessence | every spectral scalar is conformally coupled: m²_eff = R/6 = H²/2 in a matter era, and in the Einstein frame its potentials with sub-Planckian vevs are steep (§6) | no light spectral scalar exists; dynamical dark energy would be a declared field | no; if DESI-type evolution reaches 5σ it lies outside the construction |

**E5 in detail** [R + L, checked 10 Oct].
- **The data.** No new DESI collaboration cosmology release appeared in 2026. The headline numbers are still DR2 (2025):
  - w₀w_a preferred at 2.8–4.2σ, depending on the supernova sample; 3.2σ with DES-Dovekie, w₀ = −0.803 ± 0.054,
    w_a = −0.72 ± 0.21; DES Y6 (January 2026) closest to ΛCDM.
  - ΛCDM bounds on Σm_ν: 0.0642 eV (DESI DR2 + CMB); 0.053 eV frequentist; 0.057 eV with full shape (2601.16165,
    preprint).
  - w₀w_a relaxes the bound to 0.095–0.17 eV.
  - *Correction, 18 Oct 2026* [L, `../bundle_predictions_2026-10/working/referee.txt` M2, S6, m9].
    - "No new DESI collaboration cosmology release appeared in 2026" is wrong. DESI DR2 Results IV (Lyα
      Alcock–Paczyński and full shape, July 2026, arXiv:2607.27410) appeared before this check.
    - Its numbers: Σm_ν < 0.0592 eV (ΛCDM, with Lyα full shape, Planck PR4 + ACT DR6 + SPT-3G D1 + lensing); < 0.0565
      eV without Lyα full shape; w₀w_a 0.166 eV; w₀w_a preferred at 2.7σ (DESI + CMB) and 3.2σ with supernovae.
    - 2601.16165 is a reanalysis of DESI DR1 by authors outside the collaboration. Its current abstract (v3, 28 Aug
      2026) gives M_ν < 0.049 eV (ΛCDM) and < 0.077 eV (w₀w_a), not 0.057 eV.
    - E5's conclusion stands: a data hook shared with every normal-ordering model, not a test of the bundle.
- **The programme's side.**
  - At the NuFIT best-fit angles BAU-S's lowest Σm_ν is 64.1 meV, compatible with 0.0642 eV by 0.1 meV
    ([R] START_HERE).
  - With δ and θ₂₃ free there is no robust Σ floor ([R] BAU-S l.566–568).
  - BAU-D: in H2 the certified edge is δ-dependent (Σ 64.2 meV at δ 154–184°, no certified edge at δ 304–364° where
    strict passes reach 60.2 meV). H1 is UNDECIDED and the result is not ROBUST ([R] BAU-D l.447, 496–497, 556).
- **Honest statement.** Like every normal-ordering spectrum (≥ 58.8 meV), the texture is in tension with the tighter
  2026 ΛCDM numbers and comfortable if dark energy evolves. One line belongs in START_HERE's data hooks.

## 4. Dark matter: ideas screened

### 4.1 D1. Spin–PS makes R-parity trivial [C, part F]

- **The rule.** In G_F a field is admissible iff (−1)^{2s}·c = +1, where c = (−1)^(SU(4) quadrality) = exp(3πi(B−L))
  = P_M, the matter parity of non-supersymmetric GUTs ([R] SCOPING §3.2, S1–S3). Hence R = P_M(−1)^{2s} = +1 on
  *every* admissible field.
- **Already in the record:**
  - "the only exact Z₂ is (−1)^F, so no new particle is stable" (SCOPING §2, dark-matter row);
  - Wang–Wen–Witten's exclusion of gauge-singlet fermions (SCOPING §3.2).
- **New here:**
  - **No N = 1 supersymmetry with PS-neutral supercharges.** A neutral Q flips (−1)^{2s} and keeps c, so every
    superpartner of an admissible field is inadmissible: sfermions (c = −1 scalars), gauginos and higgsinos (c = +1
    fermions), and the PS-singlet gravitino.
    - Supercharges could survive only with odd SU(4) quadrality. Since PS's own Z₂ must act trivially, that means
      (4,2,1) or (4̄,1,2): eight supercharges, N = 8-like, with colour acting as an R-symmetry, which is non-chiral.
  - **No matter-parity dark matter.** The non-supersymmetric GUT mechanism (Kadastik–Kannike–Raidal 0907.1894;
    Frigerio–Hambye 0912.1545; Mambrini et al. 1502.06929 [L, from memory]) stabilises R-odd scalars in a 16 or fermions
    in 10/45/54 multiplets. Both are inadmissible.
  - **For the string route** (28 Sep §4.2(a)): only non-supersymmetric string Pati–Salam vacua can carry the bundle's
    global form.
- **Screen.**
  - It is kinematic, with no ghosts and no vacuum preference.
  - It is bundle-specific relative to generic PS: the product form Spin × PS allows R-odd fields. It is shared with
    every theory whose global form makes (−1)^F a gauge element (spin-Spin(10), Wang–Wen–Witten 1810.00844 §5.1.3 as
    summarised in SCOPING §3.2).
- **What would falsify it.** An observed superpartner, or a stable R-odd relic, would falsify the G_F form, though not
  PS.
  - A 10 Oct search found no paper stating the supersymmetry exclusion for the spin-GUT forms [L]. It is a one-line
    corollary; check further before claiming novelty.

### 4.2 D2. What dark matter can still be (declared inputs, all PS-generic)

- **An axion.** It needs a second PQ-charged field ([R] DIP B5).
  - If f_a sits at the PS-breaking scale (~10¹⁴ GeV), B9's history (PS broken before the end of inflation) makes the
    axion pre-inflationary.
  - Misalignment then needs θ_i ~ 0.05, and isocurvature forces H_I ≲ 10⁸ GeV, i.e. r ≲ 10⁻¹² [L, order of
    magnitude].
  - B-modes seen by LiteBIRD / CMB-S4 would therefore exclude axion dark matter at the PS scale.
- **A light component of the 16.** For example a keV N₁ with tiny mixing. This requires dropping the texture T0: in T0
  the light data fix M_N1 ∈ [2.2 × 10³, 5.9 × 10⁶] GeV ([R] SCOPING §2).
- **Primordial black holes.** They need a declared inflaton with features.
- **A hidden sector.** Its fermions must carry odd SU(4) quadrality, or be absent (D1).

### 4.3 D3. Dead, with the reason

| candidate | reason |
|---|---|
| gravitational dark matter from the spectral action | no R² term (Dirac a₄ = −18C² + 11E₄; SCOPING §3.5); the C² mode is a Planckian ghost (`topology_cosmology_2026-09-29/working/agent_C3_ncg_cosmology_global_structure.txt`) |
| observer / mimetic dust | tested 18 Sep: no dust from the observer congruence [R] |
| PS monopoles | Parker and MACRO bounds exclude GUT monopoles as dark matter; B9 dilutes them anyway [L + R] |
| Z₂ strings | diluted (B9) [R] |
| inert O(6,4) minimal-rep tower | coloured above level 0 [R] |
| a Majoron | B−L is gauged; the only broken global combination is eaten [I] |

## 5. Singularities: ideas screened

### 5.1 The Big Bang

- **S1. BKL on the fibre (§2.4).** Kinematic and exact. Keep it as a remark: the one regime where "the metric at a
  point" is the dynamics is the one the fibre describes literally. No PS content.
- **S2. Bars–Steinhardt–Turok passage through the singularity** [L, from memory: BST 1307.1848; BCST 1112.2470;
  critique Carrasco–Chemissany–Kallosh 1311.3671].
  - Every spectral scalar is conformally coupled, so the spectral bosonic sector can be Weyl-lifted. Gravity's
    conformal mode becomes BST's dilaton, with the ghost sign, and the scalar field space has signature (N, 1).
  - BST's geodesically complete passage through an "antigravity" region then applies formally.
  - Screen: antigravity has a negative effective G, and Kallosh et al. argue it is unphysical. That is Trap 1 in a new
    place. Low prior (≲ 5 %). Drop as a source of dynamics.
- **S3. The contour and the no-boundary state.** Test G stands [R]: not decided by the construction. Drop.
- **S4. Penrose's Weyl curvature hypothesis.** A conformally flat Big Bang means the section approaches the singularity
  along η, the cosmological term's gradient. A type rhyme only. Drop.
- **Closed earlier:** E10 / K(E10) (level parity), IKKT's emergent 3+1 (content match), Euclidean "pre-Big-Bang
  SO(10)" (the Euclidean fibre at λ = −½ is (9,1)) [R].

### 5.2 Black holes

- **S5. The species scale as the boundary scale** [C, part G].
  - Black-hole thermodynamics puts gravity's cutoff at Λ_sp = M̄/√N.
  - Counting the programme's content (48 Weyl fermions, 21 PS vectors, the graviton, and the menu scalars from a bare
    bidoublet to the full Sym²(16)) gives N = 144–412 and Λ_sp = 10^17.31–10^17.08 GeV.
  - **How it sits against M-Sigma** ([R] RESULTS_…MSigma, verdict block). The surviving multiple-point windows are
    member by member:
    - central member (M_Σ = m_R): 10^15.25–10^16.53 GeV;
    - M_Σ = 10¹⁵: up to 10^17.04;
    - M_Σ = 3 × 10¹⁵: up to 10^17.19;
    - the kill windows extend to 10^16.84 / 10^17.38 / 10^17.56.

    So the species scale lies outside the central member's window, and inside only the heavier-Σ members'. The record
    stresses that the window is not the Planck scale.
  - Caveats: O(1) conventions (M̄ against M_Pl moves Λ_sp by √(8π) = 5.0×) and the counting rule.
  - **Screen.** "Multiple point at the species scale" would be a completion test, a line closed on 7 Oct. It fails the
    generic-LR-PS screen, except that N depends on the bundle-restricted content.
  - Record only. A frozen card would need a pre-registered N, an M_Σ, and the author's call.
- **S6. Exact B against quantum gravity** [I].
  - Black holes and wormholes violate global charges, so reading N's perturbatively exact B is broken at least by
    Planck-suppressed operators. That gives τ_p ≳ 10⁴⁴ yr, unobservable.
  - The data-facing statement ("no observable proton decay; Hyper-K discriminates against the SO(10) cousin") is
    unchanged.
- **S7. Majorana neutrinos, the swampland, and gauged (−1)^F** [L + I, speculative, unchecked].
  - **The constraint.** Ibáñez–Martín-Lozano–Valenzuela (1706.05392, abstract-level reading) compactify the SM on a
    circle and find stable non-supersymmetric AdS₃ vacua for Majorana neutrinos unless Λ were ~7× larger, or one extra
    light Weyl fermion exists. That conflicts with the Ooguri–Vafa conjecture.
    - D1 forbids a PS-singlet rescue fermion in G_F.
  - **The argument.**
    - The dangerous sector is the periodic spin structure, protected from Witten's bubble of nothing because it does
      not bound.
    - In G_F, though, the periodic structure equals the antiperiodic one with holonomy c, and c lies in the connected
      group PS. So the periodic circle bounds a disk carrying PS flux.
    - Below m_R it bounds with a Z₂ string wrapping the bubble's bolt: the strings that SCOPING S4 found twist the spin
      structure.
    - The string's extra action (~m_R²R²) is small against the bubble's own (~M̄²R²).
  - **If right**, the Ooguri–Vafa (instability) version of the constraint would not apply to the programme's Majorana
    neutrinos; the SM alone has no element acting as (−1)^F.
  - **What it would not reach.** The AdS-distance and Lüst–Palti–Vafa versions (Gonzalo–Ibáñez–Valenzuela 2109.10961)
    constrain the radion potential itself, not its stability, and are untouched.
  - **Status.** A day's topology-plus-literature check would settle it (cobordism of Spin–G_F circles; bubbles in AdS₃;
    García Etxebarria–Montero–Sousa–Valenzuela 2005.06494 [L, from memory]). It bears on swampland conjectures, not on
    data.
- **S8. Z₂ quantum hair** (gauged (−1)^F): equals (−1)^{2J}, trivial. Drop.

## 6. Inflation: a sign correction to the 29 Sep note [C]

Script: `working/inflaton_sign_check.py` (imports the 29 Sep functions unchanged); log `…_run1_output.txt`.

- **The error.** The 29 Sep check (`topology_cosmology_2026-09-29/working/cosmo_quick_checks.py`, part (b)) uses
  Ω² = 1 + ξφ²/M̄² with ξ = 1/6 and calls it conformal.
  - A conformally coupled scalar lowers the effective Planck mass: M̄² − φ²/6, from the Weyl-invariant combination
    −½(∂φ)² − (1/12)Rφ² in mostly-plus signature.
  - In the script's convention the conformal value is ξ = −1/6.
  - Part (d) (Hubble mass +2H²) uses the conformal sign. Part (b) does not.
- **Reproduced** at the script's sign: n_s 0.9646 / 0.9675, r 0.0070 / 0.0059, λ 2.5 / 2.1 × 10⁻¹¹, φ* 15.3 / 15.9 M̄.
  These are the numbers in SCOPING §2 and its memory note.
- **At the conformal sign:**
  - For the quartic, V_E = (λ/4)φ⁴/(1 − φ²/6)² = 9λ sinh⁴(χ/√6), so ε = (4/3)coth²(χ/√6) > 4/3 for every field
    value and every λ (numerics against the analytic form: 10⁻¹⁵).
  - A double well (λ/4)(φ² − v²)² does inflate if v² approaches 6M̄²: at v² = 6M̄² it is exactly Kallosh–Linde's flat
    SO(1,1) potential (part 4 of the script, added after the referee pass, reproducing the referee's scratch check):

    | v² | n_s at N = 60 | r at N = 60 |
    |---|---|---|
    | 0.98·6M̄² | 0.960 | 2.3 × 10⁻³ |
    | 0.95·6M̄² | 0.928 | 7 × 10⁻⁴ |

  - For sub-Planckian vevs the hilltop is far too curved: η_top = −2(1−c)/(3c) ≈ −4M̄²/v², with c = v²/6M̄².
  - Every vev of the spectral scalars is ≲ 10¹⁴ GeV, so **no spectral scalar is the inflaton**.
  - Buck–Fairbairn–Sakellariadou (1005.1188) find conformally coupled Higgs slow roll in the spectral action only with
    two-loop running of the quartic, in conflict with the measured top mass [L, abstract].
- **What changes.**
  - "No inflaton" stands, on a sounder basis.
  - The numbers "λ ≈ 2 × 10⁻¹¹ at φ* ≈ 15 M̄" in SCOPING §2 (inflaton row) should be withdrawn by an erratum line; the
    frozen working files are not edited.
  - The "PS during inflation" item (§3.3 there) uses the Hubble mass +2H², the conformal sign, so it is unaffected.
  - Habit A again: a sign convention mislabelled as conformal. The SC249 lesson (a hard-coded sign) applies to
    exploratory scripts too.

## 7. The screen, applied

The six questions of the 28 Sep brainstorm (§3), plus the 7 Oct generic-LR-PS question (7):

| item | 1 ghosts | 2 fermion-induced shape | 3 relation implied | 4 artefact | 5 SM calibration | 6 inputs down / unique | 7 generic PS same? | verdict |
|---|---|---|---|---|---|---|---|---|
| A1–A3 volume Hessian | none (kinematic) | no | none | exact | GR | characterises AX-LAMBDA's value | no: generic PS has no fibre | **write up** |
| B3 Schur bridge | none | no | λ ≈ −½ vs G_cosmo: holds (both bridges) | exact algebra; bridge declared | GR | no ledger change (Gate 588) | no | **write up beside the record's bridge** |
| C1 BKL | none | no | none | exact | GR | — | no | remark |
| D1 supersymmetry exclusion | none | no | no N = 1 superpartners | exact | the SM is R-even | removes options | product form differs | **write up** |
| E5 DESI-conditional ν | — | — | Σm_ν vs w(z) | from frozen runs | NO minimum 58.8 meV | — | yes (any NO model) | data-watch |
| E2 unimodular | none | no | none | — | — | — | — | conditional remark only |
| S5 species-scale MPP | — | — | M_t at Λ_sp | O(1) conventions | SM MPP | − | yes, except N | record only |
| S7 bubble of nothing | — | — | none (swampland) | unchecked | the SM cannot | — | product form differs | optional check |
| E1 type locking | via metric Higgs | — | Λ ↔ v: none testable | — | — | inputs up | — | drop (Trap 3) |
| S2 BST antigravity | negative G | — | — | — | — | — | — | drop (Trap 1) |
| E3, E4, E6, E7, S3, S4, S8 | — | — | — | — | — | — | — | drop, recorded |

Why none of this reaches the vacuum, in one line per trap:
- **Trap 1.** The conformal part of the indefinite sign is, under either bridge, the sign of attractive gravity.
  Cosmology confirms the sign rather than relaxing it.
- **Trap 2.** Every cosmological effect on the internal fields is shape-blind:
  - Hubble masses are 2H² on every direction (ξ = 1/6);
  - de Sitter and thermal effects see the norm, and are already on the dead list [R];
  - an anthropic preference for the charge-preserving orbit cannot stabilise a saddle, and the Hessian test makes the
    D5 vacuum a saddle [R].
- **Trap 3.** Every Λ ↔ particle-physics identification implies a relation the data do not show (E1, E6).
- **Homogeneity.** The universe supplies a time direction (the cosmic rest frame) but no axis, so no J. Coupling it to
  the internal vacuum is the identified reading anyway.

## 8. Recommendation

1. **Restatement, kinematic core (if the author wants it; half a day plus the usual referee and QA pass).** In line with
   the 7 Oct decision to write up the kinematic answer:
   - A1–A3: λ = −½ is the volume element's Hessian; the λ = −½ half of F2 follows.
   - B3: the Schur bridge beside the record's restriction bridge. Under it levels (1) and (2) of rem:three-levels
     coincide on −1 < λ. Present it as a bridge, not a deletion of AX-LAMBDA.
   - One sentence in Section 9's diagnosis: the conformal part of Trap 1's sign is the sign of attractive gravity.
2. **Restatement global-form section:** the supersymmetry corollary of D1 (an hour; check the literature for prior
   statements first).
3. **Housekeeping.**
   - Withdraw the inflaton numbers in SCOPING §2 (an erratum line, not an edit of the frozen working files).
   - Correct the 29 Sep memory note (done).
   - Add the DESI-conditional neutrino line to START_HERE's data hooks.
4. **Optional, only on the author's call:** the S7 check (a day; swampland-facing).
5. **Not recommended:**
   - the unimodular remark as a restatement claim (§2.5);
   - a species-scale card (S5);
   - BST antigravity;
   - conformal inflation from a spectral dilaton (the exact flat functional is monotone and offers no minima: the
     audit's stage A, Habit A);
   - type locking;
   - anomaly or sequestering dark energy;
   - the numerical coincidences.

What the author asked, answered directly:
- **"Did we miss something?"** Less than it first looked. The record already ties the fibre's conformal sign to
  attractive gravity (via Giulini–Kiefer, at −⅓).
- **What is new:**
  - the cosmological term itself encodes the programme's DeWitt metric at λ = −½ (its Hessian);
  - a velocity-to-velocity bridge under which the Pati–Salam threshold is exactly Giulini–Kiefer's attraction
    threshold;
  - the BKL billiard runs on the fibre;
  - the spin–PS global form excludes N = 1 supersymmetry, and with it the standard particle dark-matter candidates.
- **"Does it give the dynamics?"** No. It says that the conformal part of the obstacle to dynamics (Trap 1) is the sign
  that makes gravity attract. That sharpens the case for the 7 Oct strategy: the bundle's lasting content is kinematic,
  and its predictions run through content restrictions (spin–PS, KO-6, Majorana–Weyl). The global form is where this
  note found its one new particle-physics consequence (D1).

## 9. Caveats, referee record and files

- **Not pre-registered.** The priors are one judgement.
- **[L] items marked "from memory"** need checking before citing: HL's λ_HL relations; the BBN bound on G_cosmo; the
  axion isocurvature scaling; BST, KKR, Frigerio–Hambye and GMSV. Giulini–Kiefer was read in full. The DESI numbers come
  from a 10 Oct search (preprint status unverified for 2601.16165); IMV and GIV from their abstracts.
- **The type dictionary (§2.2) is a correspondence of groups and representations**, not an identification.
- **Every off-GR statement about λ** lives inside the GK/HL deformation family and depends on the chosen bridge.
- **S7 is an argument, not a computation.**
- **Referee pass (10 Oct, one agent, report in this session's transcript).** It found 4 must-fix and 7 should-fix
  defects plus optional ones. All are applied in this revision:
  - the record's existing GK bridge (monolith, paper 1, Gate 588) and the −⅓ versus −¼ difference;
  - the −1 < λ condition;
  - Trap 1's shift part and its other evasions;
  - the unimodular claim demoted;
  - the G_cosmo interval stated as used;
  - the inflation statement limited to sub-Planckian vevs;
  - the neutrino results restated from the records;
  - the M-Sigma windows given member by member;
  - D1's overlap with the record;
  - the keV-N₁ option conditioned on dropping T0;
  - the bottom line's tags;
  - the optional items (√(8π) = 5.0; F2's halves; the C² ghost citation; the stabiliser wording; N = 8-like
    supercharges; the species card's screen).

  The referee confirmed every [C] number against the logs, the GK quotations, the inflaton sign, the R-parity table and
  the coherence of S7's topology.
- **Files:**
  - `working/cc_fibre_checks.py` with `…_run1_output.txt`: parts A–G (the cosmological-term expansion; inertia and
    stabilisers; lapse reduction; Kasner; unimodular inertia; the R-parity table; the species scale).
  - `working/gk_lambda_map.py` with `…_run1_output.txt`: both Giulini–Kiefer bridges and the BBN mapping.
  - `working/inflaton_sign_check.py` with `…_run1_output.txt`: the sign correction.
  - `working/volume_legendre_check.py` with `…_run1_output.txt`: §10.
  - The scripts use the Codex 3.12 runtime with `spectral_route_2026-09/scripts/_deps` (numpy, scipy, sympy).

## 10. Follow-up (same day): what the cosmological-constant term gives to build on

*The author asked: "is there nothing for us to use or build on regarding the CC term?"*

### 10.1 The volume principle: one object behind every appearance of −½ [C + R]

Script `working/volume_legendre_check.py`, log `…_run1_output.txt`. Write vol(g) = |det g|^{1/2}, the density of the
cosmological term, and 𝔤(g) = |det g|^{1/2} g⁻¹, twice its gradient (the "gothic" inverse metric).

| structure | how it comes from vol | check |
|---|---|---|
| the fibre metric G₋½ | the Hessian of vol (A1, A2): every dimension, no gauge choice | [C] part A |
| trace reversal T | the differential of 𝔤 at η is −T (indices raised), in every dimension | [C] 2 |
| T is an involution | 𝔤(𝔤(g)) = \|det g\|^{(n−4)/4} g: 𝔤 is an involution of the fibre exactly in n = 4, where det 𝔤 = det g; T² = 1 and G₋½(h, Tk) = G₀(h,k) only in n = 4 | [C] 1, 3 |
| the observer polarisation (Q1) | R = τ∘T with τ the observer's time reflection: G(h, Rh) is the Frobenius norm, R² = 1, stabiliser so(6) ⊕ so(4) (dim 21) | [C] 4; [R] 28 Sep E-series addendum |
| de Donder (harmonic) gauge | ∂_μ𝔤^{μν} = 0 is linear in 𝔤, whose linearisation is −T h; the minimal gauge-fixed graviton operator has field-space metric G₋½ | [C] 5; standard |
| harmonic time (Schur bridge B1, Kasner C1) | for homogeneous metrics, 𝔤^{00} constant | [I] |
| F2 | volume affine along null deformations (A3) | [C] part A |
| the Einstein–Hilbert density | √g R = 𝔤^{μν}R_μν | standard |

**Statement** [C + I]. The kinematic chain can be run from a single object:
- the space of metrics at a point, with its linear structure, and the volume density (the one zero-derivative term a
  diffeomorphism-invariant gravitational action can have);
- four dimensions;
- an observer.

Then Pati–Salam follows: the fibre metric is vol's Hessian, the involution is vol's gradient map, and the majorant is
that involution composed with the observer's time reflection.
- Today the record declares two structures: the value λ = −½ (AX-LAMBDA) and the involution (the trace reversal). Here
  one natural object supplies both, and the de Donder, F2, lapse and Kasner appearances of −½ trace back to it.
- In other dimensions the volume still gives λ = −½, but its gradient map is no longer an involution. So "the volume
  element's own geometry supplies an observer polarisation" holds only in four dimensions. This restates the E-series
  addendum's "λ = −2/n is involutive; only n = 4 gives −½", now with a reason for the −½.

**Status under the programme's rules.**
- This is an exchange of inputs, not a deletion (Gate 588's rule). The new input is the principle "the fibre carries the
  Hessian geometry of the volume element".
- It is arguably the most natural candidate, because:
  - it uses the only potential term gravity has;
  - the density weight ½ is forced by diffeomorphism invariance (a weight-one density);
  - it needs no gauge choice and no bridge.
- Literature [L]: not checked. The Hessian of √g and the gothic metric are textbook objects; the packaging and its use for
  the fibre's type are, as far as this note knows, new. Check before claiming.

**Use.** A short proposition for the kinematic write-up (restatement §2–3 or the standalone lock paper's background):
"the volume principle", with the 4D-only involution and the PS stabiliser. Half a day plus QA.

### 10.2 A framing for the vacuum problem (no new numbers) [I]

- **The shared form.** The missing vacuum term has the same algebraic form as the cosmological term.
  - The cosmological term is a determinant-type (top elementary-symmetric) potential of the metric.
  - The D5 / purity term is a low elementary-symmetric potential of the Majorana condensate: σ₂ vanishes exactly on the
    rank-one (pure, SM) orbit ([R] the σ₂ lead: "Li term = D5 in quadratic form").
  - Both are allowed by the symmetry, and neither coefficient is fixed by the theory.
- **Gravity's trick.** Gravity has a known way to change the status of such a coefficient. Unimodular gravity
  (Henneaux–Teitelboim in covariant form) makes Λ a constant of integration, set by the state rather than the
  Lagrangian.
- **The internal analogue.** D5 would become an initial condition. The record already has both ingredients:
  - Test U's pure-state principle P_U forces D5;
  - the Hessian test found that a hard constraint, rather than a soft potential, stabilises the D5 saddle.
- **Value.** It changes the bit's status (coupling → constant of integration), not the input count. One paragraph at
  most.

### 10.3 What does not build

- **Formulas linking Λ to particle physics** (m_H² ∝ Λ is off by ~10⁴⁴; ρ_Λ^{1/4} ≈ (2.3 TeV)²/M̄; Λ ↔ v): Trap 3.
- **A metric-valued internal field** with the volume as its potential and its Hessian as its kinetic metric: the dead
  metric-valued Higgs (Trap 1).
- **Λ-driven inflation or dark energy from spectral fields**: the conformal coupling forbids it (§6, E7).
- **The soldering route's −log|det Φ| barrier** is the internal analogue of a log-volume term and made PS vacua generic
  ([R] soldering NOTE). The route is closed on proton decay and light extras (Check L), and the analogy does not reopen
  it.
