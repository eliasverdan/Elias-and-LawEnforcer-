# The declared inputs as one package under strict K2: admissible packages, joint consistency, and what they predict (scoping, 15 October 2026)

*Written at the request of the session that ran the door-H22† scoping. On 15 Oct the author asked whether testing the
declared inputs together for numerical predictions is still worthwhile. Three things are new since DIP (28 Sep): strict
K2 (adopted 14 Oct), the W_B package (Tests S-nu and S-nu-T), and the DESI pressure on Σm_ν.*

*This is an exploratory scoping.*
- *No pre-registration file was written before the work. The rule for freezing a test is the brief's: freeze only if the
  scoping leaves a consistency question that needs computation. §8 explains why none is frozen, and where that departs
  from the rule read literally.*
- *The carriers' numbers (§5) are read from the frozen records; nothing in a record is re-run.*
- *One independent referee read the first version against the record and recomputed its numbers in its own code
  (`working/referee.txt`: 1 MUST-FIX, 8 SHOULD-FIX, 20 MINOR). Every finding was checked here and accepted. This
  version applies them; the dispositions are in §10. The MUST-FIX changed the verdict on the separate-cones form of the
  W_B package (§2.3–§2.4, §4).*
- *Nothing here edits a paper, canon/, START_HERE.md, PAPERS.md or an existing note or record, and nothing is committed.*
- *The wording stays at the record's level: the statements concern the declared packages and the tests run on them, not
  nature.*

Labels:
- **[R]** the record, cited by file and section or by restatement label;
- **[C]** computed here, in `working/`;
- **[C, referee]** computed by the referee, in `working/referee_scratch/`;
- **[I]** an inference made here;
- **[L]** literature, from memory;
- **[web]** checked on 15 Oct 2026.

Aliases (paths from `spectral_route_2026-09/`):
- **DIP** = `RESULTS_2026-09-28_declared_input_predictions.md`;
- **BAU**, **BAU-E**, **BAU-S**, **BAU-L**, **BAU-D** = `RESULTS_2026-09-29_testBAU_baryogenesis.md`,
  `RESULTS_2026-09-29_testBAU-E_edge_followup.md`, `RESULTS_2026-09-30_testBAU-S_typeII_sign.md`,
  `RESULTS_2026-09-30_testBAU-L_doublet_leptogenesis.md`, `RESULTS_2026-09-30_testBAU-D_delta_floor.md`;
- **TS**, **TSN**, **TST** = `RESULTS_2026-09-30_testS_superselected_D5.md`,
  `RESULTS_2026-10-13_testS-nu_link_consistent_W_B.md`, `RESULTS_2026-10-14_testS-nu-T_tail_rule.md`, with the records
  `results/tsn_run_run1.json`, `results/tst_run_run1.json` and their checkpoints; **TSB** = TS's build report,
  `notes/test_s_2026-09-30/build_report.txt`;
- **SPEC** = `notes/dynamics_blueprint_2026-10/SPEC.md`; **K2N** = `notes/k2_uv_screen_2026-10-11/NOTE.md`;
- **TCS** = `notes/topology_cosmology_2026-09-29/SCOPING.md`; **ODS** = `notes/outside_dynamics_2026-09-30/SCOPING.md`;
  **S2** = `notes/outside_dynamics_2026-09-30/S2_topological_vacuum.txt`;
- **DN** = `notes/door_h22_sector_selection_2026-10/NOTE.md`; **CSP** = `notes/door_h22_g_cs_parity_2026-10-15/NOTE.md`;
  **NGE** = `notes/ng_v5_sector_energetics_2026-10-15/NOTE.md`;
- **RS** = `../restatement_paper/restatement.tex`, cited by label; **SH** = `../START_HERE.md`;
- **BS** = `notes/brainstorm_dynamics_2026-09-28/BRAINSTORM.md`; **FLS** = `notes/flavour_scoping_2026-10-10/NOTE.md`;
  **TOP** = `notes/topology_2026-09-25/TOPOLOGY_AND_BEYOND.md`.

Scripts (in `working/`, Codex CPython 3.12.14 with `scripts/_deps`):

| script | what it does | output |
|---|---|---|
| `jp_carriers.py` | the carriers' light-neutrino parameters and scales, read from TSN's and TST's records; Σm_ν and m_ββ recomputed from the chart coordinates and checked against the frozen code's values at the 54 matched exact points (deviation 0 in m_1 and Σm_ν, 1.4e-15 in m_ββ) | `jp_carriers_output.txt`, `jp_carriers.json` |
| `jp_structure.py` | the doublet type-II operator against the identified signs (2000 random configurations); the lift on L(3,1); the X-parity labels of TSN and TST read from their records | `jp_structure_output.txt` |
| `jp_edge_check.py` | which v_t ceiling binds at Test S-nu's v_t > 0 strict passes | `jp_edge_check_output.txt` |
| `referee_scratch/*.py` | the referee's independent rebuild of every number, the composites under each identification, and the left-cone minimisation in the two rings | `referee_scratch/*_output.txt` |

## 0. In brief

1. **Admissible packages under strict K2** (§2, §3).
   - **B, the four-dimensional triplet content.** This is DIP's card C0: Φ, Σ, Δ_R, Δ_L, S_L and S_R, with D5
     declared.
     - It is on record in C0's form: linear Δ's, with D5 made a local minimum by declared quartic signs.
     - Strict K2 makes every elementary PS → SM Higgs a (10,1,3) or larger (K2N-G2). The rest of MENU-LR is DIP's card
       choice.
     - Strict K2 changes nothing in B's local physics.
   - **A, the W_B cone package.** Strict K2 excludes the elementary precursor X (RS `prop:spinps-fields`). A strict-K2
     form of the cone is fixed by three choices:
     - which signs of the precursors are identified (the target);
     - which functions of them the action may use (the ring);
     - the metric.

     Three forms are admissible [I; C and C, referee].
     - **A1, the precursor pair modulo c.** Only the simultaneous sign is identified. The action may use every
       c-invariant function, including N = X_R X_L†, M = X_R X_Lᵀ and the declared elementary X_L mass and kinetic term
       (TS: "declared outside the cone").
       - The doublet trilinear μ_Φ X_L†ΦX_R is allowed.
       - This is the record's own setting (TS, BAU-L, TSN), and the form in which RS's "same local physics" holds.
       - Test S-nu's and Test S-nu-T's carriers are its carriers, as computed.
     - **A2-S, separate cones built from the menu's own blocks.** Each sign is identified, and the action uses only
       polynomials in the Majorana blocks H_L = X_L X_Lᵀ and H_R = X_R X_Rᵀ.
       - There is no μ_Φ: the trilinear is odd under the left sign.
       - There is no Hermitian X_L mass: ‖X_L‖² = ‖H_L‖ is not a polynomial in H_L.
       - Its type II is the H_L tadpole of the triplet content. The construction's own four-cycle gives it the sign
         v_t > 0 (BAU-S Prop. 1.3).
     - **A2-X, separate cones with every invariant.** Each sign is identified, and the action may use H_L and
       K_L = X_L X_L†. So the record's declared Hermitian X_L mass is allowed.
       - There is no μ_Φ.
       - The H_L-linear terms are only holomorphic X_L² masses, about 25 orders below the Hermitian one (BAU-L
         sec. 1.3).
       - So A2-X has no type II without a tuning.
   - **The brief's first candidate, as worded, is not one package.** "The constrained-S reading" identifies each sign.
     "A declared μ_Φ" needs the left sign unidentified. The two coexist only in A1, which keeps the pair's relative sign
     as a field.
2. **Consistency, question (a): yes, for B and A1** (§4). "Consistent" means three things at once:
   - D5 held;
   - the baryon asymmetry under the record's rules, with the current tail rule z_tail = 2;
   - the oscillation data at the NuFIT 6.0 best fit, normal ordering.

   Per package:
   - **B** is consistent at M_WR = m_R = 4.52e13 GeV with either sign of v_t (BAU, BAU-E, BAU-S, BAU-D) [R].
   - **A1** is consistent at M_WR = 1.18–2.32e13 GeV under X-parity P (v_t < 0) [R: TST]. Twenty carriers do it at
     z_tail = 2: 12 cells and 8 exact fixed points, σ = 2.38–35.1.
   - **A2-S** is consistent only classically. Its left sector sits at the apex of its cone, the regime Test S placed
     outside its certified analysis (TS sec. 0.3).
     - With a declared β-type sign that gives v_t < 0, A1's carriers transfer onto it [I].
     - With its own sign (v_t > 0), the record's P∘Z2^L subset applies: MARGINAL [I, from the record's subset label].
   - **A2-X has no type II**, so its leptogenesis is T0-I. At m_R that is a certified FAIL in H2 and THEORY-LIMITED in
     H1 (BAU) [R]. It is untested at the link masses. The baryon asymmetry is the first condition A2-X does not meet on
     record.
   - So among the strict-K2 forms of the cone, only A1 is consistent on record, and A1 goes beyond the
     constrained-S reading.
3. **Outputs beyond a generic left–right-symmetric Pati–Salam (LR-PS) model, question (b): no positive one, and nothing
   bundle-specific** (§6).
   - **Proton decay.** The one item that differs from a generic LR-PS model with the same fields is DIP's A4p: no
     proton decay in any channel, in reading N.
     - It is NCG-shared, holds in every package, and carries DIP's threshold caveat.
     - In A it discriminates under DIP's factor-10 rule at 17 of 20 carriers (z_tail = 2), judged at each carrier's
       own colour-triplet scalar mass.
     - Under the factor-100 variant it discriminates at only 3 of 20, the lowest-σ k3 entries with margin 2.0, and at
       none of the 4 at z_tail = 1. That is the same fragility DIP records for B [C, confirmed by the referee].
   - **Neutrino bands.** These are ranges of the passes the searches found, not certified edges, and the normal
     ordering is a card input.
     - A1 at z_tail = 2 [C]: m_1 = 3.1–15.7 meV, Σm_ν = 62.5–86.2 meV (13 of 20 below D2's 64.2 meV),
       m_ββ = 0.47–11.3 meV.
     - B [R]: Σm_ν from 60.2 meV (δ free), 62.0 meV (v_t < 0 at the best fit) or 64.1 meV (P_F at the best fit), up to
       the D2′ edge (103 meV); m_ββ ≤ 17.5 meV at the best fit (18.6 meV with free angles).
     - A generic LR-PS model with T0 and the same declarations gives the same.
   - **Scales.** None is testable.
     - B: M_WR = 4.52e13, M_X = 4.75e13 and M_Z′ = 1.04e14 GeV. These are fits; the ratios are PS-generic.
     - A1 [C]: M_WR = 1.18–2.32e13 GeV; leptoquark vectors at or above the twisted gap, 1.42–2.61e14 GeV;
       colour-triplet scalars at 1.08–2.58e14 GeV. This window is set by declared inputs (the NCG-shared spectral link
       and the declared sector).
   - **No gauge-neutral fermion at any mass.** This restates strict K2, the declared extension of the derived global
     form of the fermions. It is not a prediction. Any superpartner, gravitino or PS-singlet fermion falsifies it.
4. **Count** (§7, one rule).
   - Declared items: B 23, A1 34, A2-S 29 (27 with its own sign), A2-X 28.
   - Outputs beyond generic LR-PS: one null item, NCG-shared and dependent on the reading.
   - Bundle-specific outputs: none.
5. **No test frozen** (§8).
   - Question (a) is answered by the record.
   - Two per-form questions are left open: A2-S with its own sign, and A2-X at the link masses. Each would need
     computation.
   - I recommend against freezing them, for the reasons in §8, chiefly:
     - the 7 Oct screen;
     - TSN sec. 6 on what a MARGINAL needs;
     - T0-I's certified FAIL in H2 at m_R.
   - For those forms this departs from the brief's rule read literally. The author may decide otherwise.

## 1. What the record already settles

- **DIP (28 Sep)** [R]: PREDICTIVE-NULL [reading N; A4p; NCG-SHARED] / ACCOMMODATING [reading G] / PREDICTIVE-NULL
  [reading PQ].
  - The one qualifying item is A4p, exact ΔB = 1 conservation: the fermion-number U(1) that unimodularity removes from
    the gauge group survives in the NCG action, and 4B = F + (B−L) survives D5.
  - It discriminates under DIP's factor-10 rule (margin 663 at heavy states at m_R). Under the factor-100 variant
    RV-100 it is FRAGILE: V-μ ×3 has margin 0.82.
  - Everything else is generic to PS, LR or the seesaw, or is a fit.
  - DIP ran before strict K2, with the global form open (its inventory item 6.13).
- **Strict K2 (SPEC §1, adopted 14 Oct on the commissioning session's instruction; the author's own decision is not
  recorded, SPEC §0)** [R]: every state at every mass obeys (−1)^{2s}c = +1, with c = exp(3πi(B−L)).
  - In four dimensions every elementary PS → SM Higgs is then a (10,1,3) or larger (K2N-G2; Martin 1992).
  - It excludes an elementary (4̄,1,2) or (4,2,1) scalar (RS `prop:spinps-fields`), supersymmetry and every
    gauge-neutral fermion.
- **The 7 Oct screen** (SH, the strategy block): "would a generic left–right-symmetric Pati–Salam model with the same
  declared inputs give the same answer? If so, the test is not about the metric bundle." The six-question screen is BS
  §3, numbered R1–R5 in SPEC §3.
- **Leptogenesis** [R].
  - **Triplet content (B's).** T0-P(real) PASS in both histories (BAU). It is EDGE-ROBUST and TEMPERATURE-ROBUST
    (BAU-E).
    - Under the declared principle P_F (BAU-S) every strict pass has v_t > 0. At the best-fit angles the lowest
      Σm_ν is 64.1 meV; with δ and θ₂₃ free it falls to 60.4 meV.
    - The edge depends on δ (BAU-D: H2 DELTA-DEPENDENT/MAJOR, H1 UNDECIDED).
    - The mechanism is PS-generic: T0-P passes for 6 of 10 Haar-random V_L (BAU).
    - Type I alone (T0-I) fails: certified FAIL in H2, best R_hi 0.0129; THEORY-LIMITED in H1, sequential values
      ≤ 0.147.
  - **Doublet content (A1's).** PASS under both X-parities at m_R (BAU-L).
- **The W_B sector** [R].
  - TSN: OVERLAP. 42 L1-consistent strict carriers have σ ≥ σ_hi at M_WR = 0.95–2.36e13 GeV (z_tail = 3).
  - TST: EDGE-ROBUST. At z_tail = 2 there are 20 such carriers, all under X-parity P, with the P∘Z2^L subset MARGINAL.
    TSN's own carriers do not stay strict at z_tail = 2.
  - The sector is a declared initial condition.
    - No principle selects it (DN).
    - The Chern–Simons filter has no reason from parity (CSP: CLOSED).
    - It is never the energetic global minimum of the 16 sectors at the carriers (NGE: NO WINDOW).
- **The record already keeps X_L outside the cone reading** (TS secs. 0.3, 1.4 and 6; TSB issue 5) [R]. The cone
  metric is degenerate at X_L = 0, so X_L enters as a free complex scalar with a declared mass κ_L w²/2: "a hybrid".
- **The earlier conflict of contents is resolved by BAU-L** (ODS §0 item 3; ODS §4) [R]. The best cosmological result
  and the dynamics routes no longer need incompatible contents: leptogenesis also works in the doublet content.

## 2. Strict K2 and the carriers

### 2.1 The criterion

- A field is admissible iff (−1, c) acts trivially on it (RS `prop:spinps-fields`) [R].
  - Lorentz scalars need c = +1, that is, even SU(4) quadrality.
  - The whole menu Sym²(16), the gauge fields and the declared extensions (15,1,1) and (1,1,3) are admissible.
  - An elementary scalar in (4̄,1,2) or (4,2,1) is not admissible.
- For a constrained field, a sigma model with target T, the condition is that c act trivially on T [I]. The record
  applies it this way to the rank-one cone (TCS S3: "the cone itself is admissible as a constrained (10,1,3) ⊕ (6,1,1)
  field S of rank one"; RS: "The rank-one Majorana field S = XX^T of the declared vacuum is admissible").
- **The identified signs must be target quotients, not gauged signs** [I; referee S4].
  - RS and TCS S3 add: "Gauging the sign X → −X does not help." With an independent ℤ₂ gauge field the faithful group
    is again the product form.
  - So the separate sign identifications of A2-S and A2-X (§2.3) are admissible only as quotients of the target: no
    independent ℤ₂^L gauge field, and no sum over ℤ₂^L bundles.
  - A1's identification is by c itself, a gauge element of G_F, and the remark does not touch it.

### 2.2 Package B

- B's fields are menu irreps with linear, unconstrained targets. They are all admissible [R].
- Strict K2 adds no operator restriction to B's potential beyond gauge invariance [I]. Every field B has is c-even, so
  every gauge-invariant polynomial in them is c-invariant.
- **B is on record in C0's form.** In the V-M1 form, D5 is a hard constraint, and by parity Δ_L is constrained too.
  Then B's type-II mediator sits at a cone apex at the one-sided vacuum, as A2-S's does (§2.4). BAU's pass is for C0's
  linear Δ_L [I; referee m14].

### 2.3 Package A: three strict-K2 forms of the cone

The cone package of Tests S and S-nu has bulk precursors X_R ∈ (4,1,2) and X_L ∈ (4,2,1) (P partners). Their
composites are the Majorana blocks H_R = X_R X_Rᵀ and H_L = X_L X_Lᵀ of D_F (TS sec. 0.3; S2 A1). c acts as −1 on each X.

| | **A1: the pair modulo c** | **A2-S: separate cones, block polynomials** | **A2-X: separate cones, every invariant** |
|---|---|---|---|
| target | (ℂ⁸ × ℂ⁸)/⟨c⟩, c = (X_L, X_R) ↦ (−X_L, −X_R) | the rank-one cones {H_L}, {H_R} embedded in Sym²(ℂ⁸) | (ℂ⁸/±1) × (ℂ⁸/±1) |
| identified | the simultaneous sign only | each sign separately (target quotients, §2.1) | each sign separately (target quotients) |
| ring | every c-invariant function: H_L, H_R, N = X_R X_L† (menu quantum numbers (1⊕15,2,2)), M = X_R X_Lᵀ ((6⊕10,2,2), outside the menu), K_L = X_L X_L†, K_R | polynomials in H_L, H_L†, H_R, H_R† | functions of H_L, K_L and of H_R, K_R |
| metric | the record's hybrid: spectral for X_R, declared elementary for X_L (TS sec. 1.4) | the spectral metric on the cones, degenerate at the apex (TSB issue 5) | declared elementary for X_L, as the record's hybrid |
| Hermitian X_L mass (the record's κ_L portal) | allowed | not in the ring: ‖X_L‖² = ‖H_L‖ is not a polynomial in H_L, and not smooth at the apex [C, referee] | allowed |
| one-sided vacuum X_L = 0, X_R ≠ 0 | a smooth point: c acts freely where X_R ≠ 0 [C: A4] | the apex of the left cone | the fixed point of the left sign [C: A4] |
| doublet trilinear O = X_L†ΦX_R | allowed: μ_Φ O = μ_Φ Tr(ΦN) | absent: O is odd under the left sign [C: A1, A2] | absent |
| type II | μ_Φ's tadpole: the record's doublet type II (BAU-L) | the H_L tadpole: the triplet type II on a rank-one H_L | none without a tuned hierarchy (§2.4) |
| relation to the product theory | the same local physics: its c-invariant ring is the product theory's local operator algebra (RS after `prop:spinps-fields`) [C, referee] | differs at the apex | differs at the left sign's fixed point |

- **The identity** [C: `jp_structure` A3, 2000 random configurations, max relative deviation 1.5e-12]:
  O² = Σ H_L^{*(ai)(bk)} Φ_ij Φ_kl H_R^{(aj)(bl)}.
  - The contraction holds the β-type (10,3,1) × (10,1,3) piece of the triplet content, plus a (6,1,1) × (6,1,1) piece
    with det Φ. On random configurations the latter is a median 31 % of |O²| [C, referee].
  - At the one-sided vacuum ⟨H_R⟩ has no (6,1,1) part. So only the β-type piece sources H_L there.
  - So the separate-cones forms keep the β-type term and lose only its square root.
- **The record's own setting is A1** [R + I].
  - Test S declares the X_L sector outside the cone reading: its cone metric is degenerate at X_L = 0, so X_L enters as
    a free complex scalar whose mass κ_L w²/2 is declared (TS secs. 0.3, 1.4 and 6; TSB issue 5). The record calls this
    a hybrid.
  - With the declared μ_Φ of Test S-nu (through BAU-L), that hybrid is admissible under strict K2 only as A1.
  - A2-X is the same hybrid with the left sign identified as well, which forbids μ_Φ.
  - A2-S is the cone reading extended to the left sector without the hybrid. There TSB's issue 5 becomes the apex of the
    left cone.
  - If A1's ring were cut down to block polynomials, A1 would lose μ_Φ and coincide with A2-S. A1 → A2-S changes the
    identification and the ring together [referee M1(iii)].
- **The X-parity in A1** [I; confirmed by the referee]. In A1, P² on X is not a separate datum: ±1 differ by c, which
  acts trivially on the target. What BAU-L's two X-parities distinguish is how P acts on the relative sign:
  - X-parity P maps N → +N† and makes N transform like Φ and Σ (Φ → Φ†, Σ → Σ†; DIP D3);
  - P∘Z2^L maps N → −N†.

  The construction fixes neither (BAU-L sec. 1.1). The choice stays a declared binary.
- **K = L(3,1)** [I + C: B; referee]. π₁ = ℤ₃ is odd, and Hom(ℤ₃, ℤ₂) is trivial. A section that vanishes nowhere
  lifts to the universal cover with monodromy εW_B, ε = ±1, and γ³ = 1 forces ε³ = 1. So no identification adds a
  twisted sector, and Test S's twisted spectrum is the same in every form.
- **The right sector is the same in every form, up to the X_L content** [I; referee m17]. At D5, X_R ≠ 0, so every
  target is smooth there, and Test S's σ (the twisted gap against the shape tachyon, in the spectral metric G =
  Tr(dD)²) holds in each. The X_L content enters only TS's t_K and its chain: t_K is 0.632944 against 0.632998, and the
  chain slope moves by about 2 % (TS sec. 1.4).
- **No single-X states near X = 0** [I; referee m19].
  - Single X quanta are c-odd, so they are not admissible states in any form.
  - So the cone sector has no particle description in a phase with SU(2)_R (or PS) restored.
  - The history condition "no restoration" is therefore needed for A's carrier itself, not only against defects.
  - In A2-X the left sector at X_L = 0 has only pair states (even under the left sign).

### 2.4 The type-II term in each form

- **A1: the record's doublet type II** [R: BAU-L secs. 1.2–1.3; S2 D1].
  - μ_Φ makes a tadpole for the lepton component of X_L: w_L/w_d = −(μ_1κ + μ_2κ′*)/(√2 m_χ²), with
    m_χ² = κ_L w_d²/2 from the declared portal.
  - So v_t = ∓|w_L|²/(2w), with the sign set by the X-parity.
  - The fermions' four-cycle gives here only a holomorphic X_L² mass, about 3e3 GeV² against m_χ² ≈ 1e28 GeV² (BAU-L
    sec. 1.3). The sign is therefore the X-parity's alone.
  - The carriers rest on the declared elementary X_L kinetic term (TS sec. 1.4; BAU-L's normalisation). With the
    spectral metric alone, X_L at ⟨X_L⟩ = w_L ≈ 1e2 GeV would sit near the apex, where the metric degenerates
    [referee S8].
- **A2-S: the triplet type II on a rank-one H_L** [I + R; classical].
  - The ring has no Hermitian X_L mass. Its lowest left term is a ρ-type portal |H_L|²|H_R|², which is |X_L|⁴ in
    X-coordinates.
  - So a term linear in H_L — the "holomorphic X_L² mass" of S2 D1, written in H-coordinates — pushes H_L off the apex,
    and ⟨H_L⟩ = t/m²_{H_L} [C, referee: the minimum on the cone is at t/m² to 6e-9].
  - Its direction (ν_Lν_L ⊗ G*) is rank one in the eight-dimensional internal index, so the constraint is met.
  - The linear terms are three:
    - the spectral a₄ four-cycle, a tree-level odd source (BAU-S sec. 1.4, last item);
    - its fermion-induced logarithm (BAU-S Prop. 1.3);
    - declared β-type quartics (reading N allows any sign).
  - sign(v_t) = sign(c) sign(T_b), with T_b = ‖m_D^{T/2} G m_D^{1/2}‖² > 0 for S_u = +1.
    - For the tree-level a₄ term c = c₄ > 0 exactly.
    - For the fermion log c = c_eff. BAU-S found c_eff ≥ 0.0123 at every strict pass, but it can be ≤ 0 where the
      shares are mixed (BAU-S sec. 0.2) [referee m3].
    - So **the construction's own sign in A2-S is v_t > 0**.
  - **This is a classical statement** [referee M1(v)].
    - The left cone sits at its apex, where the angular directions lose their metric: the regime TS placed "outside
      S1" (TS sec. 0.3).
    - The sign of ⟨H_L⟩ survives: the static response to a linear source is along t.
    - Its size, and the use of H_L as a heavy mediator with f = 1, assume a gapped left sector, which is not shown at
      the apex.
- **A2-X: no type II without a tuning** [I; C, referee: the minimisation].
  - With a Hermitian mass m_χ²|X_L|² and a holomorphic source t X_L X_Lᵀ, the left sector condenses only if
    2|t| > m_χ², to |X_L|² = (2|t| − m_χ²)/(2λ).
  - On the record's sizes |t| ≲ 3e3 GeV² against m_χ² ≈ 1e28 GeV² (BAU-L sec. 1.3). So X_L = 0, there is no type II,
    and the leptogenesis is type I only (T0-I).
  - That is S2 D1's and ODS §0 item 3's statement. It holds in A2-X, and in A1 with μ_Φ = 0. It does not hold in A2-S,
    whose ring has no Hermitian X_L mass.
- **The one-sided vacuum needs a declared left–right portal in every form** [I]. The spectral potential is left–right
  symmetric and gives H_L the mass² −2c₂ at the one-sided vacuum (S2 A1). Test S declares the X_L mass outside the cone
  (TS sec. 0.3).

### 2.5 What strict K2 removes, and what it adds

- **Removed** [R + I]:
  - the elementary X in the product form: Test M's X_R and X_L, and the brainstorm's §4.1 package as written (TCS S3);
  - every PS-singlet fermion, which excludes BAU-L sec. 1.7's singlet completion of the linear seesaw, the inverse
    seesaw and sterile states beyond the three ν_R;
  - supersymmetry (SPEC K2 consequences).
  
  The mixed dimension-five operator c_M (F X_L*)(F^c X_R) remains admissible in A1: it is c-even, and BAU-L declared it
  zero. In A2-S and A2-X it is absent, since it is odd under the left sign like μ_Φ.
- **Added** [R]:
  - ℤ₂ strings at the Pati–Salam breaking for every admissible carrier (RS `cor:spinps-strings`), in both packages,
    with the history condition that Pati–Salam (in A, SU(2)_R) breaks before the end of inflation;
  - in A, the same condition for the carrier itself (§2.3, no single-X states near X = 0).

## 3. The packages and their declared inputs

| item | B (4D triplet content) | A1 (pair modulo c) | A2-S (cones, block polynomials) | A2-X (cones, every invariant) |
|---|---|---|---|---|
| 1. reading (RS (vii)) | separate gauge bundle; elementary gauge fields; declared kinetic terms, g₄ = g_L = g_R at Λ | same, on M⁴ × K | same | same |
| 2. global form | strict K2 | strict K2 | strict K2, separate signs as target quotients | same as A2-S |
| 3. parity | exact P, one-sided breaking | same | same | same |
| 4. reading of the couplings | N (U(1)_F kept), or G | N or G | N or G | N or G |
| 5. content | MENU-LR: Φ, Σ, Δ_R, Δ_L, S_L, S_R; heavy states at m_R | bulk gauge fields and Φ; bulk precursor pair mod c, spectral for X_R ("bulk finite triple for X", TSN sec. 6) with declared elementary X_L kinetic term; brane families; a (15,2,2) (bulk or brane, see row 10) | bulk gauge fields and Φ; bulk cones H_L, H_R with the spectral potential and metric; brane families; a (15,2,2) | as A1, with the left sign identified |
| 6. the vacuum datum | D5 (RS (i)), here by declared quartic signs (C0) | the W_B sector, a declared initial condition (DN, NGE, CSP); D5 held metastably for σ ≥ σ_hi | same | same |
| 7. the internal space | — | K = L(3,1), rigid (π₁ = ℤ₃); its size; its stabilisation (no mechanism on record) | same | same |
| 8. the one-sided vacuum | declared quartic signs (Test LR.2) | the κ_L portal (sets m_χ) | a ρ-type portal (sets m_{H_L}) | the κ_L portal |
| 9. doublet splitting (RS (ii)) and the two f₂Λ² tunings (RS (v)) | declared | declared (the radial condensation tuned) | declared | declared |
| 10. the (15,2,2) | Σ above Φ (RS (iv)) | needed to break M_e = M_d (TS keeps "the PS Yukawa relations", which the light charged-lepton and down-quark masses exclude [L]). In the bulk W_B removes its colour triplets but leaves the untwisted (8,2,2) and second (1,2,2) zero modes, whose masses must be declared (S2 B6); on the brane RS (iv) returns as it is [referee S5] | same | same |
| 11. families and Yukawas (RS (vi)) | N_f = 3; Y_u, Y_d, the (15,2,2) parts | the same, families on a point-like brane | same | same |
| 12. the Dirac texture | T0 (M_νD = M_u at M_WR), S_u = +1; two lepton–quark phases free | same | same | same |
| 13. the Majorana matrix | F: renormalisable Δ_R coupling, fitted (reconstructed from the light data and v_t); cap f_max w from perturbativity | F: dimension-five operator, fitted; Test BAU's cap declared (BAU-L sec. 1.4) | F: the H_R block, fitted; cap | F: dimension-five, fitted; cap declared |
| 14. the type II | v_t: β-type quartics (sign and size declared), or P_F (sign derived, M_Δ band declared) | μ_Φ (size) and the X-parity (sign); EFT vertex f = 1 | the H_L tadpole: declared β (sign and size), or the own sign (v_t > 0); heavy H_L mediator (f = 1) | none |
| 15. minimal content | — | c_M = 0; no complex dimension-five operator linear in X_L; no (1,1,3) or (1,3,1), or κ_T = 0 (BAU-L sec. 1.3) | — | — |
| 16. the link | — | L1: Σ(M_N/M_WR)² = 8, the spectral Majorana normalisation (TS sec. 1.3(a)) | same | same |
| 17. θ̄ | declared (DIP B5; RS open problem (d)) | same | same | same |
| 18. history | H1 or H2 with Test BAU's tail rule (now z_tail = 2); Pati–Salam broken before the end of inflation | same, at M_WR (TSN D2 scaling of H2) | same | same |
| 19. cosmological sectors | inflaton, dark matter, Λ declared (TCS §2; SPEC J9) | same | same | same |

- RS (iii), the Peccei–Quinn phase or the source of the bottom mass, is not an extra item at N_f = 3: Y_d supplies it
  (RS (iii); DIP S1(i) PQ-OPEN).
- §7 counts the separate declarations of each column by one rule.

## 4. Consistency, condition by condition

| condition (data row) | B | A1 | A2-S | A2-X |
|---|---|---|---|---|
| D5 held | by declaration [R: DIP C0] | metastably in the W_B sector: σ ≥ σ_hi at 20 carriers (z_tail = 2) [R: TST]; initial condition; tunnelling unchecked | as A1 (same right sector, §2.3) [I] | as A1 [I] |
| baryon asymmetry, the record's rules | PASS at m_R, both histories, either sign of v_t; P_F (v_t > 0) PASS [R: BAU, BAU-E, BAU-S] | PASS at the link mass under X-parity P: OVERLAP, EDGE-ROBUST at z_tail = 2 and 1 [R: TSN, TST] | with a declared β of the v_t < 0 sign: A1's carriers transfer [I]. With its own sign (v_t > 0): MARGINAL [I], from the record's P∘Z2^L subset (MARGINAL at z_tail = 2 and 1, σ ≤ 1.35) [R; C: `jp_structure` (C)]. Classical (§2.4) | type I only: certified FAIL in H2 and THEORY-LIMITED in H1 at m_R [R: BAU]; untested at the link masses |
| oscillations (D1, NuFIT 6.0) | input at the best fit; V3 (δ, θ₂₃ free) PASS; IO PASS in H2 without P_F, THEORY-LIMITED under P_F [R: BAU, BAU-S] | input at the best fit; V3-L and V4-L not run at the link (TSN D8) | as A1 | as A1 |
| charged-fermion masses (FLS; Test Y) | the (15,2,2) parts fit them (Test Y: the full menu fits all 18 flavour observables) [R] | needs a (15,2,2), with the octet and second-doublet masses declared (§3 row 10) [referee S5] | same | same |
| DESI with the oscillation prior (D2′, decisive) | m_lightest ≤ 23 meV is a chart input: passes [R] | passes (chart input) | passes | — (no pass to score) |
| DESI ΛCDM, Σ ≥ 0 prior (D2, reported only) | under P_F at the best-fit angles the lowest strict passes have 64.1 meV, 0.1 meV under D2 (BAU-S); v_t < 0 passes reach 62.0 meV (BAU run 1, class 2); with δ free, 60.2 meV (BAU-D) [R] | 13 of 20 carriers below 64.2 meV [C] | v_t < 0: as A1; own sign: every v_t > 0 strict pass of Test S-nu has Σm_ν ≥ 65.0 meV [C: `jp_edge_check`] | — |
| KamLAND-Zen (D6) | m_ββ ≤ 17.5 meV (best fit), 18.6 meV (free angles) < 28 meV [R] | m_ββ ≤ 11.3 meV [C] | as A1 | — |
| nucleon decay (D7–D9) | none observed; reading N forbids it [R: DIP B4] | same | same | same |
| colliders and K_L → μe (D12) | margins of 7.5e7 [R: DIP B1] | M_WR ≥ 1.18e13 GeV and leptoquark vectors ≥ 1.4e14 GeV: margins above 1e8 [C] | as A1 | as A1 |
| strings and history (D13) | Gμ ≈ 2.9e-10; Pati–Salam breaks before the end of inflation [R: DIP B9; RS `cor:spinps-strings`] | Gμ ≈ 2.94e-10 × (M_WR/m_R)² = 2.0–7.7e-11, order of magnitude (it doubles in the doublet normalisation) [I; referee m10]; the same history condition, also for the carrier (§2.3) | as A1 | as A1 |
| perturbativity | Λ = 1.35e15 GeV, g < 2 [R: DIP B2] | y_t^PS ≤ √(4π) at each grid mass M_k by the chart; at the carriers 0.53–0.58 (cells, at M_k) and 0.54–0.57 (fixed points, at M*) [C, referee]; X_L share 22–35 % at the z_tail = 2 cells [R: TST entries] | no electroweak share: the H_L vev is about 1e-10 GeV [I] | — |
| one-sided vacuum | declared quartic signs | declared κ_L; its stability with μ_Φ is not established (BAU-L, what the PASS does not establish) | declared ρ portal; not computed | declared κ_L |
| **verdict** | **CONSISTENT** [R] | **CONSISTENT** under X-parity P [R] | **classical only**: consistent with a declared v_t < 0 sign [I]; **MARGINAL** with its own sign [I] | **not consistent on record**: no type II; T0-I fails in H2 at m_R [R]; untested at the link |

- **Question (a), answered.** Admissible packages consistent with everything at once exist: B (on record at m_R) and A1
  (on record at the link masses).
- **Where consistency is not established on record, by form.**
  - **A2-X: the baryon asymmetry.** Without a type II the leptogenesis is T0-I. At m_R it is a certified FAIL in H2 and
    THEORY-LIMITED in H1. It is not run at the link masses.
  - **A2-S with its own sign: D5 against the baryon asymmetry, at the margin** [I].
    - The record's thresholds (TSN sec. 1.6): a strict fixed point has σ ≥ σ_hi for every spectrum at
      M* ≤ 2.407e13 GeV; possibly up to 2.969e13 GeV; never above.
    - The v_t > 0 strict fixed points lie at M* ≥ 2.774e13 GeV with σ ≤ 1.392 (TSN), and at M* ≥ 2.870e13 GeV with
      σ ≤ 1.355 (TST z_tail = 2). They sit inside the "possibly" band, and their σ is set by their spectra.
    - TSN's one v_t > 0 cell entry at or above σ_hi (k3, M_WR = 2.313e13 GeV, σ = 2.148) is not strict at its own fixed
      point (M* = 2.442e13 GeV, σ = 1.954).
    - The reason is in the record: with v_t > 0 the type II adds to the type I (Δ = 1). For the same light masses the
      type I must be smaller, so the heavy states are heavier and σ ∝ μ_*²/M_eff² is lower [I].
    - MARGINAL is neither a conflict nor an exclusion. TSN sec. 6 says the margin "decides nothing".
  - **Why the record's subset applies to A2-S** [C: `jp_edge_check.py`; confirmed by the referee from the decisive
    records].
    - All 120 strict passes of Test S-nu with v_t > 0 (73 in the decisive grid jobs, 47 in the recorded variant
      H2-FIXED) sit at the top of their chart: u_vt = 0.954–1.000.
    - Their |v_t| is only 3–39 % of the doublet ceiling vt_ceil_k. So the binding edge is the existence edge w σ₁²/4
      (BAU sec. 1.4), which A2-S shares.
    - TST's v_t > 0 strict passes behave the same way: 13 at z_tail = 2 and 5 at z_tail = 1, all ≤ 0.386 of the
      ceiling [C, referee].
- **What the 7 Oct screen says about the verdicts.** Every "CONSISTENT" above would hold in a generic LR-PS model with
  the same declarations. BAU: "the mechanism is PS-generic". W_B is PS group theory (RS `prop:chargebit`), and the link
  is the spectral normalisation. The consistency belongs to the declared packages, not to the bundle.

## 5. The carriers' light-neutrino parameters (read from the records)

All carrier cards are normal ordering at the NuFIT 6.0 best fit (δ = 212°, s₂₃² = 0.470). The recorded angles at the
54 matched points confirm this [C]. Light masses are low-energy values (BAU sec. 1.1). The ranges are those of the
strict passes the searches found; the searches maximise the asymmetry, so the ranges are not certified edges. These are
A1's carriers. A2-S inherits the v_t < 0 ones only under a declared β (§4).

| set | n | M_WR (GeV) | σ | m_1 (meV) | Σm_ν (meV) | m_ββ (meV) | Σm_ν < 64.2 meV | M_1 (GeV) |
|---|---|---|---|---|---|---|---|---|
| TSN, z_tail = 3 (17 cells, 25 fixed points) | 42 | 0.95–2.36e13 | 2.14–87.3 | 2.33–17.15 (median 3.65) | 61.5–89.3 (median 63.3) | 0.15–13.4 (median 2.7) | 27 | 1.6e4–1.5e12 |
| TST, z_tail = 2, the current rule (12 cells, 8 fixed points) | 20 | 1.18–2.32e13 | 2.38–35.1 | 3.06–15.7 (median 3.9) | 62.5–86.2 (median 63.7) | 0.47–11.3 (median 2.6) | 13 | 1.8e4–6.5e11 |
| TST, z_tail = 1 (4 fixed points) | 4 | 1.43–1.95e13 | 4.74–15.1 | 3.06–3.72 | 62.5–63.4 | 0.47–2.16 | 4 | 4.5e11–5.0e11 |

- v_t < 0 at every carrier except one TSN cell entry (L-II+, σ = 2.148), whose fixed point is not strict [C].
- **The z_tail = 2 carriers sit at search edges** [C, referee: from TST's entries].
  - All 12 cells have their producer at z = 2.000, the new tail edge.
  - 5 of the 12 sit at Δ = 10.00, L-II-U's untuned edge (the TUNED threshold).
  - Six of the 20 are interior (TST Observation 1).
- The X_L share of the light Higgs, sin²θ, is 12–32 % at TSN's carriers, read at the grid point where each chart point
  was found, and 22–35 % at TST's z_tail = 2 cells [R: entries].
- m_ββ ≥ 9 meV (the optimistic reach of LEGEND-1000 and nEXO [L]) at 8 of 42 TSN carriers and 1 of 20 TST carriers [C].
- Per-carrier tables are in `jp_carriers_output.txt`.
- **For comparison, B [R].**
  - BAU run 1: H1 m_1 5.1–12 meV, Σm_ν 65.5–78.3 meV, m_ββ 1.4–6.1 meV; H2 m_1 2.8–23 meV, Σm_ν 62–103 meV,
    m_ββ 0.28–17.5 meV.
  - BAU-S, under P_F at the best fit: Σm_ν from 64.1 meV. V3-S, with free angles: from 60.4 meV, and m_ββ up to
    18.6 meV.
  - BAU-D: at δ = 334–364°, Σm_ν down to 60.2 meV.
- **Data.** [web] No DESI DR3 neutrino result was found on 15 Oct 2026. The frequentist 53 meV bound is DIP's row D4,
  inadmissible under DIP K12 because it excludes the generic normal-ordering minimum. DIP's rows stand.

## 6. Ledger of outputs

Classes: **NOT-A-PREDICTION** (restates a declared input, is a fit, or is a window set by declared inputs); **generic
LR-PS** (also SEESAW- or PS-generic, DIP's ladder); **NCG-shared** (holds in the spectral PS model of CCvS);
**bundle-specific**. "7 Oct" asks whether a generic LR-PS model with the same declared inputs gives the same answer.

| # | output | package | value | class | type | data, score |
|---|---|---|---|---|---|---|
| O1 | no proton decay in any channel (A4p) | every package, in reading N | τ_p = ∞ perturbatively | **NCG-shared** | NULL | D7–D9: NOT-EXCLUDED. A Hyper-K or DUNE signal would exclude it; a null does not confirm it, since reading G with small couplings is null too |
| O2 | proton decay in reading G | all | rate free. At couplings 0.1 the lifetime is 3.6e30 yr for B (M_S = m_R) [R], and 1.2e32–3.8e33 yr for A at z_tail = 2 (1.0e32–8.9e33 yr for TSN) with M_S each carrier's shape-mode mass [C] | NOT-A-PREDICTION | — | under the Super-K bound for \|yy′\| ≲ 1.2e-4 (B) or 7e-4–4e-3 (A). Within Hyper-K's reach (1e35 yr) for \|yy′\| ≳ 6.0e-5 (B), 3.5e-4–2.0e-3 (A at z_tail = 2) or 6.5e-4–1.3e-3 (A at z_tail = 1) [C, referee] |
| O3 | Σm_ν band | B; A1 | B from 60.2 meV (δ free), 62.0 meV (v_t < 0) or 64.1 meV (P_F) at the best fit, up to 103 meV; A1 62.5–86.2 meV (z_tail = 2) | generic LR-PS (texture T0) | POSITIVE, not sharp | D2′ passes (an input). D2 is reported only, and points below 64.2 meV exist in both |
| O4 | m_ββ band | B; A1 | B ≤ 17.5 meV (best fit), 18.6 meV (free angles); A1 0.47–11.3 meV | generic (seesaw, T0) | POSITIVE, not sharp | D6 NOT-EXCLUDED; a minority in reach of LEGEND-1000 and nEXO |
| O5 | mass ordering | B; A1 | NO is a card input. B's IO card passes in H2 (BAU V4); IO is not run at the link (A) | NOT-A-PREDICTION | — | NO-only would come from NuFIT's Δχ² (Test Y), not the packages |
| O6 | M_WR, M_X, M_Z′, Λ | B | 4.52e13, 4.75e13, 1.04e14, 1.35e15 GeV | NOT-A-PREDICTION (fit, surplus 0); ratios PS-generic | — | D12 CONSISTENT (margins 7.5e7) |
| O7 | M_WR window, leptoquark vectors, colour-triplet scalars | A1 | 1.18–2.32e13 GeV; at or above the twisted gap, 1.42–2.61e14 GeV (+1.4 % at the k3 carriers from the vector's own mass² term, +0.1 % at k6 [referee m4]); 1.08–2.58e14 GeV (z_tail = 2) [C] | NOT-A-PREDICTION: a window set by declared inputs. Its ingredients: the NCG-shared link and the PS-generic W_B (RS `prop:chargebit`) | — | UNTESTABLE |
| O8 | no gauge-neutral fermion at any mass | all | no superpartner, gravitino or PS-singlet fermion; no sterile state beyond the three ν_R, the lightest of which is ≥ 1.6e4 GeV at A1's carriers [C] | NOT-A-PREDICTION: restates strict K2, whose fermion half is derived and whose extension "at any mass" is declared (SPEC K2) | NULL | no superpartner or light sterile state established [L] |
| O9 | ℤ₂ strings; Pati–Salam broken before the end of inflation | all | Gμ ≈ 2.9e-10 (B), 2.0–7.7e-11 (A, order of magnitude) | generic to the G_F global form (any PS model may adopt it) | CONSISTENCY | D13: HISTORY-DEPENDENT |
| O10 | θ̄ | all | declared | NOT-A-PREDICTION | — | — |
| O11 | electroweak vacuum metastable | all | μ_inst ≈ 3e10 GeV (B) | SEESAW-GENERIC | — | — |
| O12 | the baryon asymmetry itself | B; A1 | η_B reached (a target, not an output) | consistency | CONSISTENCY | PASS (§4) |
| O13 | the sign of v_t | B; A1; A2-S | B: free, or + under P_F; A1: the X-parity (declared); A2-S: + by its own four-cycle | NOT-A-PREDICTION (not an observable) | — | — |

**O1 in detail** [C; counts confirmed by the referee].
- Under DIP's own rule, A is trivially DISCRIMINATING. That rule lets the reference model put its triplets anywhere from
  the card's heavy scale up, and A's heavy scale is M_WR.
- The stricter test used here puts the triplets at each carrier's own shape-mode mass √(2(σ−1)) M_eff, at couplings
  0.1:

  | carrier set | below 2.4e33 yr (factor 10) | below 2.4e32 yr (RV-100) |
  |---|---|---|
  | z_tail = 2 | 17 of 20 | 3 of 20 (the k3 entries at σ ≈ 2.38, lifetime 1.20–1.21e32 yr, margin 2.0) |
  | z_tail = 1 | 4 of 4 | 0 of 4 |
  | TSN | 32 of 42 | 12 of 42 |

- So under RV-100 A discriminates only through its lowest-σ carriers. That is the same kind of fragility DIP records for
  B's V-μ ×3.

**The screens, output by output.** R1–R5 and Habit A are SPEC §3's numbering of BS §3's six questions:
- R1: ghosts from the (6,4) form;
- R2: a fermion-induced vacuum preference;
- R3: relations among measured parameters;
- A: a truncation, or a single numerical path;
- R4: the SM's own answer;
- R5: whether the input count falls, and whether the item goes beyond generic PS.

| # | R1 | R2 | R3 | A | R4 | R5 | 7 Oct |
|---|---|---|---|---|---|---|---|
| O1 | no | no | none (a null) | the discriminating label rests on DIP's factor-10 rule, fixed after the margin was seen; RV-100 as above | the SM keeps B accidentally at the renormalisable level; R-SS has no renormalisable mediator | the only item beyond generic; NCG-shared | different from reading G, but shared with CCvS |
| O2 | no | no | none | DIP's route-1 estimate (a rate uncertainty of about ×6) | — | no | generic |
| O3 | no | no | T0's M_νD = M_u, checked through the BAU pass | search samples at the best-fit angles; the tail rule | the generic NO minimum, 58.8 meV. The shift above it is 1.4 meV (B, δ free), 3.7 meV (A1, z_tail = 2), 2.7 meV (TSN) or 5.3 meV (B, P_F at the best fit) [referee m5], below σ(Σ) ≈ 15–20 meV (BAU-D §5) | no | generic |
| O4 | no | no | as O3 | as O3 | — | no | generic |
| O5 | — | — | — | — | — | an input | — |
| O6 | no | no | g_L = g_R against the SM gauge data (surplus 0) | two-loop running, V7 thresholds | the SM's own running | a fit | generic |
| O7 | no: elementary gauge fields, definite cone metric at D5 | yes: D5 is a saddle of the fermion-induced spectral potential (Trap 2), and the sector outruns it kinematically without flipping it (S2 C1) | the link L1, the Majorana half of the a₄ normalisation whose Dirac half failed three times; untestable here | one-loop t_K, tree matching; TSN's variants all OVERLAP | — | raises the count (§7) | generic, given the declared sector and link |
| O8 | no | no | none | — | the SM has no PS-singlet fermion either | a restatement | generic, given the global form |
| O9 | no | no | none | DIP's Gμ estimate, order of magnitude | — | no | generic |
| O10 | — | — | — | — | — | declared | — |
| O11 | no | no | none | SM running | the SM's own | no | generic |
| O12 | no | no: P_F's tadpole fixes a sign, not a vacuum shape | T0 | the tail rule; the histories are idealisations | — | consistency | generic (BAU: PS-generic) |
| O13 | no | A2-S's own sign is fermion-induced (a sign, not a shape) | none | — | — | not an observable | generic |

- **Bundle-specific outputs: none.** Positive outputs beyond generic LR-PS: none. Null outputs beyond generic LR-PS: one
  (O1, NCG-shared, reading N, with DIP's threshold caveat).
- **What strict K2 contributes** [I].
  - It makes B's breaking Higgs a triplet or larger.
  - It splits A into A1, A2-S and A2-X (§2), and only A1 is consistent on record.
  - It removes the singlet-fermion seesaw completions (O8).
  
  None of these is an observable beyond generic LR-PS: any LR-PS model that declares the G_F global form gets the same
  (SPEC K2; K2N-G2 is Martin's even quadrality).

## 7. Count of inputs against outputs

**The rule** [referee m9].
- One item per separate declaration: a reading or principle, a discrete choice, a sign, a tuning, a declared scale, or a
  declared idealisation.
- Fitted continuous parameters are counted apart.
- The cosmological sectors count one each (inflaton, dark matter, Λ).

| declaration | B | A1 | A2-S | A2-X |
|---|---|---|---|---|
| framework: the reading (vii), strict K2, exact P, reading N or G | 4 | 4 | 4 | 4 |
| content: the scalar content; heavy thresholds at m_R (B) / the bulk carrier form; the elementary X_L kinetic term; brane families; the (15,2,2) choice (A) | 2 | 4 | 3 | 4 |
| vacuum: D5 (B) / the W_B sector, K = L(3,1), K's size, K's stabilisation (A); the one-sided portal or signs; the doublet splitting; two f₂Λ² tunings; RS (iv) (B) or the (8,2,2) and (1,2,2)′ masses (A) | 6 | 9 | 9 | 9 |
| Yukawa and Majorana: N_f = 3 and the Yukawa matrices; T0; S_u = +1; the declared heavy-mass cap (A1, A2-X) | 3 | 4 | 3 | 4 |
| type II: sign and size (B: β-type or P_F with the M_Δ band; A1: X-parity and μ_Φ; A2-S: declared β); the f = 1 vertex (A1, A2-S) | 2 | 3 | 3 (1 with its own sign) | 0 |
| minimal content: c_M = 0; no complex dimension-five operator linear in X_L; no (1,1,3) or (1,3,1) | 0 | 3 | 0 | 0 |
| the link L1 | 0 | 1 | 1 | 1 |
| θ̄; the history (H1 or H2); Pati–Salam broken before the end of inflation | 3 | 3 | 3 | 3 |
| cosmological sectors | 3 | 3 | 3 | 3 |
| **declared items** | **23** | **34** | **29** (27 with its own sign) | **28** |
| continuous parameters | g; the quartics (free in reading N); Y_u, Y_d and the (15,2,2) parts (Hermitian under P, about 36 real); F (12 real, fitted); the lepton–quark phases (2); the unmeasured m_1 and Majorana phases (3) | the same, less the triplet quartics; plus μ_Φ, κ_L, the radius (fixed by the link per spectrum) | the same as A1, with β and the ρ portal in place of μ_Φ and κ_L | the same as A1, less μ_Φ |
| outputs beyond generic LR-PS | 1 null (O1), NCG-shared | 1 null (O1) | 1 null (O1) | 1 null (O1) |
| outputs bundle-specific | 0 | 0 | 0 | 0 |
| consistent on record | yes (C0, at m_R) | yes (X-parity P, at the link) | classically, with a declared sign | no (T0-I) |

- Against DIP, strict K2 changes neither the count of outputs nor their classes. The W_B package adds 4–11 declared
  items over B (A2-S with its own sign 4, A2-X 5, A2-S 6, A1 11) and returns no new output (R5).
- In flavour alone the record already counts about 66 parameters against 22 observables (FLS; Test Y PASS-BROAD).

## 8. Should a test be frozen? No

- **The brief's rule:** freeze a test only if the scoping leaves a consistency question that needs computation.
- **Question (a) is answered by the record**, for B (BAU, BAU-S, BAU-E, BAU-D at m_R) and for A1 (TSN, TST at the link
  masses). Strict K2 changes neither's local physics (§2.2, §2.3).
- **Two per-form questions are left open, and each would need computation.**
  - **A2-S with its own sign.** A rerun of TSN/TST's v_t > 0 classes in the triplet-form chart. Its expected outcome
    is the record's MARGINAL: the chart top is the existence edge in both (§4).
  - **A2-X at the link masses.** A rerun of TSN's grid with v_t = 0 (T0-I). At m_R this card is a certified FAIL in H2
    and reaches at most 15 % of η_B in H1's sequential values (BAU).
- **Not recommended**, for four reasons:
  1. Both bear on the declared W_B setting, the spectral link and LR-generic leptogenesis, so they fail the 7 Oct
     screen.
  2. A MARGINAL is settled by precision items, σ to about ±15 % at the next order (TSN sec. 6), not by a rerun at the
     same precision.
  3. The best outcome of either removes at most one declared sign, and the form still has 27–28 items and no new
     output (R5).
  4. Rerunning would be patch-and-retest drift (Habit B).
- **For those two forms this departs from the brief's rule read literally** [referee S6]. Question (a) itself does not
  need a test. The author may decide otherwise.
- **What would change this.**
  - A Hyper-K or DUNE nucleon-decay signal would exclude reading N in every package (DIP KL2).
  - Cosmological bounds with the oscillation prior would put the best-fit-angle bands under tension:
    - below about 62.5 meV (61.5 meV for TSN's z_tail = 3 carriers) for A1's carriers;
    - below about 60 meV for B with free angles.

    The generic normal ordering (58.8 meV) would come under similar pressure (DIP KL7).
  - A principle that fixes the X-parity would decide A1's type-II sign. A principle that fixes the H_L-linear terms
    would decide A2-S's, as the spectral four-cycle's positive coefficient now does [referee m11].

## 9. Caveats

1. **Search ranges, not edges.**
   - The carriers' bands are the strict passes TSN and TST found. Their searches maximise the asymmetry, at the
     best-fit angles only. V3-L and V4-L were not run at the link (TSN D8).
   - The z_tail = 2 cells sit at the tail edge, and five of them at the untuned edge (§5).
2. **T0 at the W_R mass.** T0 is imposed at the W_R mass, not at μ_*. The Dirac masses are off by up to about 4 % at the
   lowest grid point (TSN sec. 1.3).
3. **The transfer to A2-S is an inference.**
   - It holds for a declared heavy H_L mediator (f = 1) and a declared β of the v_t < 0 sign.
   - A2-S's v_t < 0 chart contains L-II-U's. Test BAU's soft edge β/ρ ≤ 1 is |v_t| ≤ v²/w = 2 × 174²/w (DIP D8;
     5e-10 GeV at m_R), while L-II-U's ceiling is at most 0.983 × 174²/w (BAU-L sec. 1.4), about half of it. For
     v_t < 0 every reconstruction branch exists (BAU sec. 1.4).
   - m̂^II = v_t G* and h = m_D/v are unchanged, since T0 is imposed on the mass matrices and the X_L share only bounds
     the chart [referee].
   - With Test BAU's M_Δ band (M_Δ ≥ M_WR/3), the type-II vertex factor at the H1 carriers' producers can fall to about
     0.87–0.88 [I; the referee computes f = 0.877 at y = (13/6)²]. That effect is not computed.
   - A2-S itself is classical at the left apex (§2.4).
4. **Reading-G lifetimes.**
   - They use DIP's route-1 number scaled as M_S⁴, with M_S the tree-level shape-mode mass √(2(σ−1)) M_eff, from TS's
     σ = gap²/(4ĉ₄M_eff²), ĉ₄ = ½.
   - TS's one-loop corrections are 3–10 %. The diquark couplings of the shape modes are free in reading G.
5. **The sector.**
   - W_B is a declared initial condition, and its tunnelling rate is unchecked (TS R7; TSN caveats).
   - K's stabilisation has no mechanism on record.
   - Under strict K2, bulk fermions must be PS-charged, and bulk families lose their quarks in W_B (TOP §3).
6. **Monopoles in A** are not assessed. In A, SU(4) is broken by the holonomy, not by a four-dimensional vev [I].
7. **Strict K2 is the commissioning session's adoption** (SPEC §0). With K2′ instead, more would change [referee m12]:
   - an elementary X with a hidden h could be admissible, and §2.3's split would not be forced;
   - B's triplet content would no longer be forced, since K2N-G2 is a strict-K2 statement;
   - O8 would change, since K2′ admits PS-neutral fermions with h = −1.
8. **The apex.**
   - In A2-S the left sector sits at the apex of its cone, before the tadpole and within about v_t of it after. That is
     the regime TS placed outside S1.
   - In B's V-M1 form the same holds for Δ_L.
   - In A1 the record avoids it by the declared elementary X_L.
9. **Charged-fermion masses in A** (§3 row 10). As TS declared it, with the bidoublet alone, A keeps M_e = M_d at M_WR
   [L: the light generations exclude it]. This is a generic PS issue, cured by a (15,2,2) at the cost of the declared
   masses of row 10.

## 10. Referee dispositions

All 29 findings were checked against the record or recomputed, and all were accepted.

- **M1 (the ring of A2): accepted.** The separate-cones form splits into A2-S (block polynomials) and A2-X (every
  invariant, with the Hermitian X_L mass). A2-X has no type II without a tuning, and reverts to T0-I. A2-S's type II is
  classical at the apex. Applied in §0 items 1–2, §2.3 (table and the record's setting), §2.4, §3, §4, §6 (O13), §7, §8,
  §9 item 8. "And only here" is deleted. The verdict on the separate-cones form changed: from "consistent with a
  declared sign; MARGINAL with its own" to "A2-S classical only; A2-X not consistent on record".
- **S1 (A4p discriminating): accepted.** The counts and the RV-100 margin are in §0 item 3 and in O1's detail. The
  per-carrier criterion is named as this note's.
- **S2 ("first conflict"): accepted.** Now "where consistency is not established on record", per form, without "only".
- **S3 (thresholds): accepted.** 2.407e13 and 2.969e13 GeV, "strict fixed points", and TSN's cell pass at
  2.313e13 GeV (§4).
- **S4 (gauging the sign): accepted.** §2.1.
- **S5 (the (15,2,2) in A): accepted.**
  - §3 row 10 replaces "dropped".
  - §4 gains a row for charged-fermion masses.
  - Caveat 9 is added.
  - The count gains one item for A.
- **S6 (no-freeze against the rule): accepted.** §8 states the departure and adds TSN sec. 6's argument.
- **S7 ([I] for MARGINAL in A2): accepted.** §0, §4.
- **S8 (the elementary or spectral metric in A1): accepted.** "or spectral" is dropped and the apex caveat added (§2.4).
- **MINOR m1–m20: accepted.**
  - m1: the cones are renamed H_L, H_R.
  - m2: the identity's (6,1,1) piece (§2.3).
  - m3: c₄ against c_eff (§2.4).
  - m4: "at or above the twisted gap" (O7).
  - m5: the shifts (O3 screens).
  - m6: Hyper-K |yy′| (O2).
  - m7: B's m_ββ with free angles, and 62.0 meV (§0, §4, §5).
  - m8: the search edges (§5, §9).
  - m9: one counting rule, now B 23 and A1 34. The referee's estimate for A1's old rule was about 27; with the
    (15,2,2) items and the cap counted for every package the new rule gives 34.
  - m10: Gμ scaling (§4, O9).
  - m11: P_F against the spectral four-cycle (§8).
  - m12: K2′ (§9 item 7).
  - m13: "forces this content" reworded (§0, §1).
  - m14: "B on record in C0" (§2.2).
  - m15: y_t^PS at M_k (§4).
  - m16: N's menu quantum numbers, and M added (§2.3).
  - m17: the X_L content in t_K (§2.3).
  - m18: O7's class.
  - m19: no single-X states (§2.3, §2.5).
  - m20: jp_edge_check cited (§4, Files).

## Files

- `NOTE.md` (this file).
- `working/jp_carriers.py`, with `jp_carriers_output.txt` and `jp_carriers.json`.
- `working/jp_edge_check.py`, with `jp_edge_check_output.txt`: which v_t ceiling binds at the v_t > 0 strict passes
  of Test S-nu.
- `working/jp_structure.py`, with `jp_structure_output.txt`. Run 1 printed "(A) FAIL" at A3's 1.5e-12 against a 1e-12
  tolerance. That is double-precision round-off; the tolerance is 1e-10 from run 2 on, disclosed in the script.
- `working/referee.txt`, the referee's report.
- `working/referee_scratch/`, the referee's scripts and outputs: `ref_carriers`, `ref_structure`, `ref_shares`,
  `ref_edge`, `ref_explore`, `ref_explore2`.
