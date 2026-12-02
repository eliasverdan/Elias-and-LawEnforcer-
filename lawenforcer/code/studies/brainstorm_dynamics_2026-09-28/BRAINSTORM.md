# Why the dynamics keep failing, and where a fix could come from (28 September 2026)

*Exploratory brainstorm, written at the author's request: "the dynamics have been a constant headache … the gauge
field connection has been a headache … a brainstorm around what's gone wrong, whether there's a pattern, and any new
ideas or frameworks that might fit". Not a frozen protocol. Nothing was computed beyond the short inline algebra marked
[C].*

*Sources: `START_HERE.md` (27 Sep); `notes/dynamics_diagnosis_2026-09-25/DIAGNOSIS.md`; `notes/design_report.md` and
`notes/status_report.md` (14 Sep); `notes/missing_ingredients_2026-09-22/SYNTHESIS.md` with its two addenda and
`working/A3_literature.md`; the KK-repair and Majorana syntheses (27 Sep);
`notes/topology_2026-09-25/TOPOLOGY_AND_BEYOND.md`; `RESULTS_2026-09-27_physical_hierarchy_hessian.md`; the frozen
part of `RESULTS_2026-09-28_declared_input_predictions.md` (DIP).*

Tags:
- **[R]** from a committed record (cited).
- **[I]** inference made here.
- **[C]** short algebra done here.
- **[L]** literature, from memory; check before citing.
- **[S]** speculation.

## 0. Bottom line

1. **The failures are not independent.** Almost every dynamical failure since v50 falls into one of three structural
   traps, and the rest into two working habits (§2):
   - *Trap 1, indefiniteness.* The sign that makes the fibre Pati–Salam is the sign that forbids healthy dynamics built
     from it.
   - *Trap 2, Pauli democracy.* Every functional induced by the fermions prefers the spread vacuum; the Standard Model
     is the concentrated one. *(30 Oct, spectral-action audit: for ghost-free cutoffs, in flat space with constant fields and the bidoublet off; with it on the preference can tip, by an amount ∝ (|φ|/m_R)².)*
   - *Trap 3, one object with two jobs.* Each identification creates a rigid relation, and every such relation beyond
     group theory has failed.
   - *Habit A.* Approximation artefacts read as dynamics (the v50 era most of all).
   - *Habit B.* Patch-and-retest drift: each failure patched with a new declared input, so predictivity only goes
     down.
2. **The sharpest new reading (§2.1, [I]).**
   - The fibre's negative block V₋ (the three shifts h_0i and the conformal mode) contains only non-propagating
     components of the graviton. Both physical polarisations lie in V₊.
   - GR tolerates V₋'s wrong sign because a gauge symmetry and a constraint remove it. SU(2)_L × SU(2)_R is the
     rotation group of V₋.
   - Give that structure matter-like dynamics without gravity's gauge symmetry, and the wrong sign returns as a ghost.
   - The only cure is a majorant, which is a choice of foliation: a point the homogeneous geometry cannot supply.
3. **"Derive the dynamics from the metric bundle" has a structural answer: not from inside the construction.** That is
   a result worth stating, not a gap to keep patching.
   - The gauge connection has the same answer (§2.6). In any consistent version it is an elementary field on an
     abstract bundle.
   - The fibre fixes the connection's *type*, and perhaps its global form (spin-PS, §4.3).
4. **One convergence stands out (§4.1).** Four separately run threads point at one completion:
   - the composite "cone" carrier (4̄,1,2) with a dimension-five Majorana operator;
   - plus the W_B = exp(4πiY) holonomy sector.

   The Hessian test's six tachyons are exactly the colour-triplet directions that W_B removes. This is the most
   internally consistent package found, and its decisive check (Test S) has not been run.
5. **Frameworks where the traps are absent by construction exist (§4.2)**, each with a cheap first kill test:
   - level-one string Pati–Salam, the natural home of everything that has worked;
   - the supergravity-coset template for a non-compact symmetry;
   - the E10/BKL reading of the space of metrics;
   - emergent (deconstructed or matrix) internal geometry;
   - coset-space dimensional reduction.
6. **Recommendation (§5).**
   - Record "no dynamics from inside" as a result.
   - Publish the kinematic core, the lock theorem and the no-go catalogue.
   - If dynamics work continues, go outside deliberately: one framework at a time, cheapest kill test first.
   - Put every new proposal through the six questions of §3 before building it.

## 1. The failures, sorted by cause

| line of work | meant to supply | what killed it | trap |
|---|---|---|---|
| v50-era spectral action on Y¹⁴ | couplings, scales, masses, three families, leptogenesis | no Lorentzian spectral trace on the (7,7) total space (S3-LOR, Gate 690); a₄-truncation minima the exact functional lacks; Λ_det from a lemma Gate 529 refuted; three families from the declared D1-ADE; row 11, m_μ/m_e, Thomson and η_B all failed when checked [R: status_report §§3–5] | Habit A |
| PS connection from the fibre: vertical frame connection, normal bundle, gauged SO(6,4), Chamseddine–Mukhanov SO(7,7) | geometric force fields | the charged graviton; Killing form (21+, 24−); 24 Yang–Mills ghosts and half-family fermion ghosts, healthy only with a majorant [R: design_report Fact 2; CM test] | 3, 1 |
| spectral action as vacuum selector, in every variant tried (Euclidean, Lorentzian, Krein, twisted, graded, supertrace, boundary, two-region, 5D walls, holonomies, curved, a₆) | the SM vacuum (D5) | the lock: SM preference needs a gauge ghost below ~2m_R; the D5 vacuum is a saddle with six tachyons [R] | 2 |
| spectral boundary relations (steps 2–3, A, C.1, the finite-Higgs hybrid) | M_t, M_h | compositeness overshoot: 3y_t² + y_ν² = 4g² failed three times (181.7, 176.9, 186.2 GeV) [R] | 3 |
| running from Planck zeros (T2) | orientation, doublet type | fermion boxes give λ_T < 0, ρ < 0 and a down-type light doublet [R] | 2 |
| MPP plus parity (Test M) | M_t | passes only at M̄_Pl (T4) and only with the (4,1,2) carrier (Test LD); +2.6 GeV over the SM's own criticality [R] | Habit B |
| KK on the null-direction space N | geometric PS gauge fields, a Higgs | Witten index 0; the control identity (M_D ℓ)² V f = 2/g² puts the radii at the D-dim Planck length; the flux vacua are unstable (FVS); the geometric Higgs is obstructed; the Riemannian N itself needs the majorant (§2.1) [R + I] | 3, 1 |
| composite PS vectors from the majorant (HLS) | force fields | massive or photon-breaking once tied to the majorant; b₄ < 0 [R] | 3 |
| metric-valued Higgs; the 54′ polarisation model | the Higgs; PS selection | ghost bidoublet; ghost (6,2,2) block [R: design_report 4B; SYNTHESIS §4] | 1 |
| Gauss equation (Austermann), σ₂ lead | a Yang–Mills term, the Li term | the YM coefficient vanishes at the section; the Gauss block is D5 in quadratic form [R] | 1, 3 |
| topology, holonomies, orbifolds | the vacuum | projects, never selects; the charge-bit no-go [R] | 1 (homogeneity) |

## 2. The pattern

### 2.1 Trap 1: indefiniteness

- **The fact** [R].
  - The frame algebra is of Pati–Salam type only for inertia (6,4), i.e. λ < −1/4. That is the sign of GR's
    conformal mode (design_report §2 row 2; status_report §2).
  - At λ = −1/2 the DeWitt form h_μν h^μν − ½h² is the graviton's own kinetic metric in harmonic (de Donder) gauge
    [I, standard].
- **What V₋ is** [C].
  - Expand the form about η. The shifts enter as −2h_0i²: three negative directions.
  - On the diagonal block (h_00, h_ii) the form is u·u − ½(w·u)² with w = (−1, 1, 1, 1). Its one negative
    eigenvector is u ∝ w, i.e. the pure trace h_μν ∝ η_μν.
  - So V₋ = {shift perturbations, conformal mode}. All four are non-propagating in GR: the shifts are Lagrange
    multipliers removed by diffeomorphisms, and the conformal mode is fixed by the Hamiltonian constraint.
  - Both physical polarisations (h₁₁ − h₂₂ and h₁₂ for a wave along z) lie in V₊.
  - This is the programme's own "gravity on V₊, weak/Higgs half on V₋" ([R], the join batch), with a physical reason
    attached.
- **The consequence** [I].
  - GR can afford V₋'s wrong sign only because a gauge symmetry and a constraint remove it.
  - Any construction that lends the fibre's structure to matter (gauge fields, a Higgs, fermion norms) without that
    gauge symmetry inherits the sign as a ghost.
  - That one mechanism lies behind a list the records treat as separate facts:
    - gauged SO(6,4): Killing form (21+, 24−) [R];
    - Chamseddine–Mukhanov on SO(7,7): 24 YM ghosts, and (4,2,1) and (4̄,1,2) with opposite norm ("chirality = double
      wrong sign") [R];
    - the metric-valued Higgs: a ghost bidoublet [R, design_report 4B];
    - the linear 54′ model: a ghost (6,2,2) block [R];
    - reading A's literal Lorentzian product: tachyonic neutrinos [R, Job 1];
    - **not recorded before** [I; the projective-quadric fact is standard, L]: the KK line. The space of null lines of
      ℝ^{6,4} is canonically a *conformal* manifold of signature (5,3), with conformal group SO(6,4). The Riemannian
      S⁵ × S³ of the KK line is the metric a majorant picks (START_HERE: "cut by the observer's majorant"). With the
      canonical signature the S³ is "timelike", and its Killing vectors, the SU(2)_L × SU(2)_R gauge fields, would get
      wrong-sign kinetic terms. The KK line ran through Trap 1 too. It was healthy only because the majorant was put
      in.
- **The cure, and why it cannot be dynamics** [R + I].
  - Every healthy result in the programme contains a majorant:
    - Q1's observer polarisation (PS stabiliser at λ = −1/2);
    - reading A's repair (a definite kinetic metric);
    - CM's reduction;
    - the KK cut.
  - A majorant on V is a choice of time direction: the GHP rotation of V₋. The fibre supplies none canonically
    (Gate 603; S0-KREIN).
  - So the majorant is one of three things, none of which gives dynamics from the fibre:
    - a gauge label (the separated reading: no dynamics);
    - a physical field (Lorentz violation, against |c₁₃| ≤ 10⁻¹⁵ from GW170817);
    - a sigma-model field on SO(6,4)/K whose dynamics must be declared.
- **A check from the other side** [C].
  - When metric components are genuine scalars, e.g. the moduli of a torus compactification to d dimensions, their
    Einstein-frame kinetic metric is DeWitt with λ = +1/(d−2) > −1/4. This follows from the volume modulus's healthy
    coefficient n + n²/(d−2).
  - Such field spaces are definite or (7,3), and none is of PS type. The PS type belongs to gravity's configuration
    space, never to a space of physical scalars.
- **Homogeneity** [R + I].
  - The fibre, the null cone and the majorant space are homogeneous under a group containing PS.
  - A homogeneous space supplies orbits, representations and invariant functionals, never a point. The SM vacuum is a
    point: SM = stab(R, J, ℓ), a majorant, a complex structure and a Majorana line [R].
  - So "no natural observer", "topology projects, never selects" and "D5 is one bit" are one statement (Curie's
    principle).
- **In one line.** The sign that selects Pati–Salam is the sign that forbids building dynamics out of the fibre. The
  structure that removes it (a majorant) is a point the homogeneous geometry cannot supply.

### 2.2 Trap 2: Pauli democracy

- **The fact** [R]. A positive single trace Tr F(D†D) with F convex is Schur-convex, so rank one (the SM direction)
  is its fixed-norm *maximum*.
  - This has been extended to curved backgrounds, to flat connections and to Lorentzian signature.
  - An SM preference needs π(q) < 0 below ~2m_R: a gauge ghost.
- **The physics** [I].
  - The fermion vacuum energy −Σᵢ∫log(k² + mᵢ²) is lowest when the mass is shared among as many species as possible,
    because log is concave.
  - The SM does the opposite at every stage: one superheavy right-handed direction per family, one light doublet, one
    heavy family, small mixing.
  - The thing that could protect the unbroken subgroups is gauge stiffness. In an induced theory that stiffness comes
    from the same fermions with the same positivity, which is why the lock ties the vacuum sign to a gauge ghost.
- **A picture that tells you where signs come from** [I; L: Ho 1998 and Ohmi–Machida 1998 on spin-1 condensates].
  D5's charge bit is the ferromagnetic-versus-polar question of a spin-1 (SU(2)_R triplet) condensate. The pure state
  (maximal Σ⟨T_a⟩², the SM) competes with the polar one (zero ⟨T⟩, charge-breaking), and the sign of the
  spin-dependent contact term decides. Read that way:
  - gauge D-terms are antiferromagnetic: +g²Σ⟨T_a⟩² prefers spread (η/α = −3.2 [R]);
  - heavy-scalar exchange in a current channel is ferromagnetic: −cΣ⟨T_a⟩² (Test J's (1,1,3) [R]);
  - heavy-scalar exchange in the 10 channel anti-aligns [R, Majorana synthesis item 7];
  - Stoner's lesson: a democratic fermion band energy is beaten only by an interaction energy that the same fermions
    do not generate.
- **Where it reappears** [R]: T2's fermion boxes, the down-type light doublet, phase II's flavour democracy, CLE's
  block traces, the Krein sector, a₆'s shape-blindness.

### 2.3 Trap 3: one object, two jobs

Every identification is a relation between things nature lets vary independently. The relations tested:

| identification | relation it implies | outcome |
|---|---|---|
| gauge bundle = the metric-fluctuation bundle V | the graviton carries PS charge | excluded (charged graviton; Boulanger et al. hep-th/0007220) [R] |
| all bosonic terms from one fermion trace (f₀) | 3y_t² + y_ν² = 4g², λ = 8g²ρ, y_M² = 8g²; the Majorana quartic tied to the kinetic terms | M_t 181.7, 176.9 and 186.2 GeV; m_H 171–178 GeV; the f₀ lock [R] |
| gauge coupling = internal geometry (isometries) | (M_D ℓ)² V f = 2/g² | radii at the D-dim Planck length; equal radii 3/2 against 0.85 [R] |
| PS vectors = composite connection of the majorant | the HLS tie | photon broken or vectors massive [R] |

- **Only group theory has survived:** hypercharge, the 16, left–right parity, and m_R = 4.5 × 10¹³ GeV from SM data
  through parity.
- **Precedents** [L].
  - Induced or compositeness unification overshoots the same way: Terazawa–Akama–Chikashige 1977; Bardeen–Hill–Lindner
    1990.
  - Cremmer–Julia (1979) noted that N = 8 supergravity's scalars live on E7(7)/SU(8), with the compact SU(8) acting on
    the fermions through a composite connection.
  - Ellis–Gaillard–Maiani–Zumino (1980) tried to make that SU(8) the unifying group. They stalled at the step Test HLS
    failed: making the composite connection propagate.
  - The metric bundle's SO(6,4)/PS is structurally the same object. The programme has been re-walking that path.

### 2.4 Habit A: approximation artefacts read as dynamics

- **v50's predictions** came from three sources [R: status_report §§3–5; audit stage A]:
  - a functional that is not defined (a Lorentzian trace on Y¹⁴), evaluated in a truncation (a₄) that manufactures
    minima the exact functional does not have;
  - scales from a refuted lemma;
  - three families from a declared premise.
- **The habit recurred** [R]: the 4 Sep ζ_H (the Hermitisation bug), the 21 Sep tree-level vacuum verdicts, and the
  a₄ "1.2383" coincidence.
- **The corrective is already partly adopted**: the exact functional, an independent position-space check and a
  frozen protocol. Keep it mandatory.

### 2.5 Habit B: patch-and-retest drift

- **The record.**
  - There are 32 RESULTS files dated 16–21 Sep and 34 dated 22–28 Sep. No dynamics test has passed robustly.
  - Each failure was followed by a patch (a Lorentzian repair, a lens quotient, a covariant carrier, a declared
    extension), and each patch added an input.
  - Predictivity has only fallen: v50's ledger, then Test M (one fit and one number), then DIP's frozen expectation of
    PREDICTIVE-NULL.
- **"Close" is mostly the SM's own near-criticality.** At fixed M_h the construction moves M_t by +2.6 GeV from the
  SM's λ = 0 line [R, diagnosis §1].
- **The no-go screens came late.** The lock, the control identity and the charged graviton each arrived after the
  lines they closed had been built.
- **The hypothesis generator stayed local.** Each new idea was a neighbour of the last failure.

### 2.6 What this says about the gauge connection

The connection problem is all three traps at once:
- taking it from the fibre charges the graviton (Trap 3);
- gauging the fibre's own group gives ghosts (Trap 1);
- taking it from isometries of an auxiliary space makes it Planckian (Trap 3) and still needs the majorant (Trap 1);
- making it composite fails (Trap 3, and the EGMZ precedent).

The consistent answer is an elementary connection on an abstract bundle. The fibre fixes its type, and possibly its
global form (spin-PS, §4.3). There are only three ways to have a force field that is "geometric" and UV-controlled at
g ≈ 0.5:
- brane or Chan–Paton gauge fields, or heterotic current algebra (strings);
- a coset-space reduction of a higher-dimensional gauge field;
- emergence from a renormalisable theory (deconstruction, matrix models).

None of the three uses the fibre directly.

### 2.7 The diagnosis in one paragraph

The metric bundle is a kinematic object: a homogeneous space with an indefinite quadratic form. Homogeneity means it
supplies orbits and never points. Its indefiniteness is what selects Pati–Salam, and it is also what turns into ghosts
the moment that structure is given dynamics. The only dynamics it induces natively, the fermion trace and the
Levi-Civita connection, is either blind to the internal directions or pushes them toward democracy. Each attempt to
extract more by making one structure play two physical roles produced a relation that nature does not obey. None of
this is bad luck, and none of it is specific to one functional. It is how a kinematic selection rule behaves when it
is asked to act as a mechanism.

## 3. What a working framework has to supply, and a screen for new ideas

**Job specification.** It follows from the traps, and each item is one of the records' open inputs.
- **J1.** Gauge fields with healthy kinetic terms and g ≈ 0.5 near 10¹⁵–10¹⁷ GeV, which do not charge the graviton
  and are UV-controlled. Isometry gauge fields fail J1 at g ≈ 0.5 [R]; §2.6 lists the three kinds that do not.
- **J2.** A bosonic sector, not induced by the fermions, that orients the Majorana condensate (D5) and makes the
  up-type doublet light. Or a superselection that removes the wrong orientations from the field space.
- **J3.** A point in G/K. Something physical (a vev, a topological sector, an initial condition) has to pick the
  vacuum, because the geometry cannot.
- **J4.** Magnitudes. Either boundary data at a scale in 10^16.12–10^17.77 GeV, with n on the fitted curve to about
  0.7 % [R], or honest inputs.
- **J5.** Keep what the fibre gives: the PS type, the 16, KO-6, left–right parity, λ = −1/2.

**Six questions to ask before building anything.** Each would have flagged a line that later failed.
1. Does it give dynamics to anything carrying the (6,4) form without a majorant? Then expect ghosts (Trap 1). If it
   uses a majorant, is the majorant gauge or physical?
2. Is any vacuum-shape preference computed from a functional induced by the fermions (a trace of a positive function
   of D, a fermion loop, a fermion box in the running)? Then expect the spread vacuum unless there is a ghost
   (Trap 2).
3. Which relation among independently measured parameters does it imply? Check that relation against data before
   building (Trap 3).
4. Does the key minimum or number come from a truncation or a single numerical path? (Habit A)
5. What does the SM alone give under the same condition? (The calibration.)
6. Does the net count of declared inputs go down? If not, what does it predict that generic PS does not? (Habit B)

## 4. Ideas

### 4.1 A convergence worth taking seriously: the cone carrier with W_B [R + I]

**Four threads that were run separately point at one package:**
- **Test LD** [R]. Test M's top-mass pass survives only with the (4,1,2) composite carrier, whose Majorana term is
  dimension five. The renormalisable (10,1,3) breaks it.
- **The topology review** [R]. On the cone, the W_B = exp(4πiY) sector makes the SM orbit the only vacuum orbit and
  removes the leptoquark. The charge-bit no-go lives only on the linear (10,1,3) arena.
- **The Hessian test** [R + C].
  - The six shape tachyons are X = r e₃⊗e₀ + ε e_j⊗e₁ with j = 0, 1, 2 a colour index: a colour triplet.
  - On the cone every rank-raising deformation has this form. The lepton and same-isospin deformations are rotations.
  - W_B = diag(ω, ω, ω, 1) multiplies all six by ω. So in the W_B sector the saddle's unstable directions are not
    zero modes.
- **Level-one string Pati–Salam** [L].
  - At Kac–Moody level one only antisymmetric SU(4) representations and SU(2) doublets are allowed, so neither the
    (10,1,3) nor any SU(2) triplet can appear.
  - Neutrino Majorana masses then come from non-renormalisable (4,1,2)²-type operators (Antoniadis–Leontaris 1989;
    Antoniadis–Leontaris–Rizos 1990).

**The package.**
- The (4̄,1,2) carrier with a dimension-five Majorana operator.
- D5 realised as the W_B holonomy sector on a small internal space with π₁ ⊇ ℤ₃. The space carries elementary
  higher-dimensional gauge fields, so the control identity, which concerns isometry gauge fields, does not apply.
- Parity-symmetric left–right physics below the compactification scale.

**What it buys.**
- D5 becomes a discrete, stable, ghost-free datum instead of a hard constraint imposed on a saddle.
- The leptoquark degeneracy goes.
- There is no (10,1,3) leg drag.

**What it costs** [R: KK repair §3.3; topology review §3].
- An internal space, and its stabilisation.
- The ℤ₃ needs J, so D5's colour half enters as topology rather than being derived.
- Quarks need character-compensated or localised families, which loses the PS Yukawa relations.
- There is no four-dimensional PS phase above the compactification scale.

**A scale question it raises** [I].
- With elementary gauge couplings the compactification scale 1/R is free. But the SU(4) relation α₃ = α̃ now has to
  hold at 1/R, and with parity the SM data put that crossing at 4.52 × 10¹³ GeV [R, Test LR].
- So 1/R ≈ m_R. The twisted gap (~1/3R) and the tachyon scale are of the same order, and whether the gap wins is a
  real O(1) question (Test S, §4.3).
- Test M's four-dimensional PS running up to ~10¹⁷ GeV is lost in this package: the two cannot both hold.

### 4.2 Frameworks where the traps are absent by construction

**(a) Level-one string Pati–Salam** [L + I].
- **Why it fits.**
  - The ingredients that have worked (tree-level heavy exchange, Planck-scale boundary conditions, algebraic
    selection rules, holonomies) are native to string compactifications.
  - String gauge fields (current algebra, Chan–Paton) get g from the string coupling, so they escape the isometry
    control identity.
  - Chirality comes from index theorems.
  - Level one forces the §4.1 carrier.
  - The heterotic string scale, about 5.3 × 10¹⁷ g GeV (Kaplunovsky 1988), lies inside the (k_tr, n) window.
- **Costs.** The metric bundle becomes the reason for Pati–Salam rather than a mechanism. String vacua bring the
  landscape. Most controlled models are supersymmetric.
- **Cheap kill tests.**
  - **U-1.** Can level-one PS content reproduce the SM couplings with g₄ = g_L = g_R at M_str without large
    thresholds? The programme's own LR fit puts that equality at Λ ≈ 1.35 × 10¹⁵ GeV, two decades lower, so expect
    thresholds or new content. Prior for a clean pass: about 10 %.
  - **M-1.** Test M with level-one content only (no triplets), a dimension-five Majorana operator, k_tr = M_str fixed
    from the heterotic relation, and n fitted to M_h. Does M_t pass? Prior: about 20 %.

**(b) The supergravity-coset template for a non-compact symmetry** [L + I].
- **The template.** Healthy theories with a non-compact symmetry all work the same way. In N = 8 supergravity:
  - E7(7) acts on scalars in E7(7)/SU(8);
  - the fermions carry the compact SU(8);
  - the gauge kinetic matrices depend on the scalars and stay positive;
  - even non-compact SO(p,q) gaugings are consistent (Hull 1984).
- **Transcribed to the metric bundle.**
  - SO(6,4) acts, and the majorant is a scalar in SO(6,4)/K.
  - The fermions carry PS, the vector kinetic term is Tr(F R F R), and the 24 (6,2,2) vectors are Higgsed.
  - Every majorant is then gauge-equivalent, which dissolves Trap 1's "non-canonical majorant".
  - In SO(10) language the majorant is the 54 that breaks SO(10) → PS × D-parity. D-parity is the programme's
    spacetime-parity result.
- **What it gives:** one relation, g₄ = g_L = g_R at the SO(6,4) → PS scale, and a heavy (6,2,2) vector multiplet.
  Nothing for D5.
- **Status.** It is the consistent form of CM's HEALTHY-BY-REDUCTION and deserves a paragraph in the restatement,
  with the EGMZ history. Low odds as a source of dynamics.

**(c) The space of metrics as a dynamical arena: BKL and E10** [L + S].
- **The established line.** It has matter as spinors over the space of metrics at a point, with an actual dynamical
  principle:
  - near spacelike singularities, Einstein's equations decouple point by point;
  - each point's metric then moves on superspace with the DeWitt form, which the E10 (or AE3) coset extends;
  - the fermions become K(E10) spinors (Damour–Henneaux–Nicolai 2002; Damour–Kleinschmidt–Nicolai 2006);
  - Meissner–Nicolai (2015) identify the 48 fermions of three families (right-handed neutrinos included) with the
    56 − 8 of SU(8).
- **Reread.** The corpus set K(E10) aside because it replaces the fibre. Read instead as the fibre's dynamical
  completion, it is the closest existing thing to what the programme wanted.
- **First question** (reading, then algebra): is the four-dimensional spacetime DeWitt fibre at λ = −1/2, or its
  Cl(6,4) data, the level-zero piece of a Kac–Moody coset whose compact subalgebra contains PS?
- **Odds.** Low. But it is the one direction that changes what "dynamics" means instead of patching it.

**(d) Emergent internal geometry** [L + I].
- **The idea.** If gauge fields are to be geometric at g ≈ 0.5 with UV control, the geometry has to emerge from a
  renormalisable theory:
  - deconstruction (Arkani-Hamed–Cohen–Georgi 2001);
  - or fuzzy extra dimensions generated by a matrix potential (Aschieri–Grammatikopoulos–Steinacker–Zoupanos 2006).

  The vacuum is then the minimum of a tree-level bosonic matrix potential, outside Trap 2.
- **Caveat.** Gravitational KK does not deconstruct well (Arkani-Hamed–Georgi–Schwartz 2003). So the gauge fields
  come from the commutant of the vacuum, not from isometries.
- **A wild card inside it** [I].
  - The fibre's content, ten bosonic coordinates with a (6,4) form plus a complex 16, is the IKKT matrix model's
    content in signature (6,4).
  - Since p − q ≡ 2 (mod 8), (6,4) has the same spinor reality as the well-studied Euclidean IKKT model.
  - But its natural reading makes V₋ the emergent spacetime and SU(2)_L × SU(2)_R that spacetime's Euclidean
    rotations: a Woit-type theory rather than the separated reading.
  - A reading week decides whether that is interesting.

**(e) Coset-space dimensional reduction** [L + I].
- **The idea.** In CSDR (Forgács–Manton 1980; Kapetanakis–Zoupanos 1992) the Higgs comes from the internal components
  of a higher-dimensional gauge field.
  - Its potential is the tree-level F² on the coset, fixed by structure constants: bosonic, and outside Trap 2.
  - The orientation becomes a discrete choice of embedding.
- **Caveats.**
  - It imports a higher-dimensional gauge group (an input).
  - The commutator-squared part is D-term-like (antiferromagnetic), so the orientation must come from the linear
    structure-constant term.
  - Manton's six-dimensional predictions failed.
- **Test.** CSDR of a compact group over N or N3: does any embedding put the vacuum on the pure (D5) orbit
  automatically?

### 4.3 Cheap items inside the programme's arena, not yet run

- **Test S (superselected D5).** START_HERE lists it as untested.
  - Question: in the W_B sector, with elementary gauge fields and 1/R ≈ 4.5 × 10¹³ GeV (§4.1), does the twisted gap
    lift the six colour-triplet tachyons (gap² > 2c₂ in the Hessian's units)?
  - And does it do so while the dimension-five Majorana scale stays compatible with the seesaw, given free y_ν?
  - Both sides are O(1) × m_R, so the answer is not obvious. Prior that a window exists: about 35 %.
  - About a day, built on the Hessian and topology scripts.
- **Spin-PS.** The topology review's §7 item 4(i), never run.
  - Question: does the single Cl(7,7) module force the global structure (Spin(1,3) × Spin(6,4))/ℤ₂? The Majorana–Weyl
    64 = (2,16) ⊕ (2̄,16̄) is invariant under (−1, −1).
  - If so, fermions exist on non-spin spacetimes only with a PS 't Hooft flux: w₂(TX) is tied to the PS bundle.
  - It is the one link between the frame bundle and the PS bundle that the charged-graviton argument allows
    (Wang–Wen–Witten §5.1.3 is the SO(10) version).
  - No dynamics, but it is the honest answer to "how does the separate bundle exist".
  - Hours. Prior that the structure is forced: about 85 %.
- **An exchange-sign atlas.**
  - For every irrep in menu ⊗ menu and menu ⊗ menu*, compute the sign of tree-level heavy-scalar exchange on the pure
    and the spread orbits, separately for the colour and the charge half.
  - This turns "the vacuum bit" into "which heavy boson exists", which a UV framework can then be asked to supply.
  - Test J did two representations. About a day.
- **The (5,3) remark.** One paragraph for the restatement.
  - The space of null lines is canonically conformal of signature (5,3), with conformal group SO(6,4). PS is the
    isometry group of the metric a majorant picks.
  - Check the sign of the S³ Killing-vector kinetic term with the canonical metric (expected: negative).
  - An hour.

### 4.4 Considered here and dropped, so they are not re-proposed

- **Gravity-induced double traces from the Einstein-frame rescaling** [C].
  - V/Ω⁴ with Ω² = 1 − 2κ²ξ|H|² adds a term ∝ ξμ²(Tr D_F†D_F)²/M_P².
  - Because the spectral action ties μ² and M_P² to the same f₂Λ², it is O(g²) rather than Planck-suppressed.
  - But a double trace depends only on the norm (η = 0 on the cone), so whatever its sign it cannot orient the
    vacuum.
- **Fakeons and Lee–Wick.** The lock needs Euclidean π < 0, not a timelike pole [R, the 23 Sep addendum's table].
- **A maximum-entropy potential, now that the gauge fields are elementary.**
  - The gauge ghost goes away.
  - But entropy alone restores the symmetry (its maximum is at D = 0). It orients the vacuum only against an energetic
    term that drives the breaking, with a free ratio, so it reduces to Q9.
- **The fibre as a moduli space.** Healthy moduli have λ = +1/(d−2) (§2.1): no PS.
- **A heavy 10 with the DeWitt sign.**
  - The (4̄,1,2)'s purity violation sits in the colour-sextet channel, which lies in V₊ and attracts, so it
    anti-aligns.
  - The bidoublet is the ghost block.
  - Had the colour half been in V₋, the fibre's own sign would have aligned the condensate. It is not.
- **Anomaly or cobordism selection.** Both vacua are anomaly-consistent, so this is a filter, not a selector [R,
  topology review 6.4].
- **Decoherence (einselection).** It favours coherent (pure) states but cannot stabilise a saddle.
- **Instanton ('t Hooft determinant) terms.** They are not single traces, but e^{−8π²/g²} is negligible at these
  couplings [R].

## 5. Recommendation

1. **State the structural answer as a result.** Inside the construction the dynamics cannot be derived:
   - Trap 1 closes dynamics built on the fibre;
   - Trap 2 closes fermion-induced vacuum selection;
   - Trap 3 closes identifications.

   This is stronger and more general than the list of closed routes, and it belongs in the restatement as one short
   section.
2. **Publish what is durable:**
   - the kinematic core;
   - λ = −1/2 ↔ PS stabiliser, as a statement about gravity;
   - the lock theorem, as a standalone result on spectral Pati–Salam models;
   - the control identity;
   - the no-go catalogue;
   - DIP's outcome when it lands.
3. **If a dynamics line continues, go outside deliberately and one framework at a time**, cheapest kill test first:
   - the most concrete: the §4.1 package, via Test S (a day);
   - the most consequential: level-one string PS, via U-1 then M-1 (a day or two);
   - the most conceptual: the E10/BKL reading (a reading project).
4. **Cheap clean-ups:** spin-PS (hours), the (5,3) remark (an hour), the exchange-sign atlas (a day).
5. **Adopt the §3 screen** for every new proposal. Before building inside a class, write down the no-go that would
   kill it.

## 6. Caveats

- This is a brainstorm, not a protocol. The priors are one judgement.
- **The V₋ reading (§2.1) is an interpretation of known facts.** It explains the ghost list; it is not a theorem that
  every construction on the fibre has a ghost.
  - A proof would be worth having: "any SO(6,4)-covariant positive kinetic form requires a reduction to K".
  - That is essentially the fact that non-compact simple groups have no non-trivial finite-dimensional unitary
    representations, applied field by field.
- **The (5,3) statement about N** is standard projective-quadric geometry. The ghost sign of the S³ isometries is
  inferred, not computed.
- **[L] items are from memory**, including Kaplunovsky's scale, the level-one representation content and the
  Antoniadis–Leontaris–Rizos models. Check them before citing.
- **Test S's scale** follows from imposing α₃ = α̃ at the compactification scale under parity. That is a modelling
  choice, not a result.

## Addendum (28 Sep, later): E10, E11 and the ten-dimensional fibre

*Prompted by the author: "E10 might be interesting because the fibre is 10-dimensional … there might be a connection
there?" Exploratory, not pre-registered. Script: `e_series_check.py`; log: `e_series_check_run1_output.txt`.*

### What the "10" is

The two tens are different objects.
- E10's 10 is its rank: the ten *spatial* directions of eleven-dimensional supergravity. The Cartan subalgebra carries
  the diagonal scale factors, with a DeWitt form of signature (9,1) (Damour–Henneaux–Nicolai) [L].
- The fibre's 10 is dim Sym²(ℝ⁴), with DeWitt signature (6,4).

No isometry relates them, so the numerical match alone is not a connection. Checking it anyway found three precise
links.

### A1. E11 fixes λ = −1/2, and only four dimensions give the observer structure [C]

- **The invariant form at level zero is a DeWitt form.** Build E_n as gl(n) plus the 3-form root. Its length 2 forces
  G^{ab} = δ^{ab} − J/9 on roots, hence G_ab = δ_ab + J/(9−n) on gl(n). So λ = 1/(9−n):

  | algebra | λ | what it is |
  |---|---|---|
  | E8 | +1 | — |
  | E9 | — (affine, degenerate) | — |
  | E10 | −1 | the ADM supermetric on spatial metrics |
  | E11 | −1/2 | the covariant (de Donder) value: the programme's λ_DeWitt |

- **The fibre is E11's level-zero gravity sector.** In E11's four-dimensional decomposition, level zero is
  GL(4)/SO(1,3) ⊕ E7(7)/SU(8) (Riccioni–West 2007 [L]).
  - The gl(4) block is orthogonal to e7 and inherits λ = −1/2 by restriction [C].
  - So the programme's fibre, with its λ, is exactly E11's level-zero four-dimensional gravity sector.
  - AX-LAMBDA, which Gate 603 showed the metric alone cannot supply, is the value E11's invariant form induces.
- **Why four dimensions.**
  - The trace reversal τ(k) = k + λη tr_η k is an involution iff λ = −2/n. That equals E11's −1/2 only for n = 4 [C].
  - At n = 4, λ = −1/2, R = τ∘T (T the time reflection) is a Cartan involution of the (6,4) form: R² = 1, R ∈ O(G),
    and G(·, R·) is positive definite. Its stabiliser in so(6,4) has dimension 21, i.e. so(6) ⊕ so(4) [C].
  - That is the programme's Q1 (observer polarisation, PS stabiliser only at λ = −1/2) in algebraic form. The observer
    majorant exists at E11's λ only in four dimensions.
- **What A1 does not do.** E11 fixes λ; it does not make so(6,4) or PS a symmetry.
  - K(E11) acts on the level-zero tangent space V only through Lorentz.
  - E11's four-dimensional internal group is SU(8) = K(E7), not the fibre's frame algebra. Meissner–Nicolai's
    three-family identification [L] uses SU(3) × U(1) ⊂ SU(8), not PS.

### A2. The fibre as E10's ten directions [C + I]

- **The construction.** Take E10's level-zero vector space to be V, and let the DeWitt form choose the involution:
  θ_G = Ad(diag(ε))∘ω with ε of signature (6,4). Then:
  - the level-zero fixed algebra is so(6,4), whose compact part is Pati–Salam;
  - E10's 32-component spinor restricts to 16 ⊕ 16̄ of Spin(6,4) [I; the representation for the twisted involution
    is to be checked].
- **This reproduces the kinematic core exactly.** It is the precise form of the "10 = 10" intuition.
- **Weyl orbits of the sign-type involutions** [C, breadth-first search on the Z2 characters]. The rule: the Tits
  lift gives ṡ θ_h ṡ⁻¹ = θ_{s(h)}, so the same orbit implies conjugate involutions.
  - E10 has three orbits: {(10,0)}; {(9,1), (6,4), (5,5), (2,8), (1,9)}; and {(8,2), (7,3), (4,6), (3,7), (0,10)}. So in
    E10 the fibre's frame algebra so(6,4) is Weyl-dual to a ten-dimensional Lorentz algebra so(9,1). It is not dual
    to the compact frame of Damour–Henneaux–Nicolai.
  - E11 has four orbits. One is {(10,1), (6,5), (2,9)}, which is the M-theory orbit: Hull's M, M′ and M*, the last up to
    the 3-form sign convention, consistent with Englert–Houart–Taormina–West 2003 and Keurentjes 2004 [L]. So the fibre
    plus one timelike direction, (6,5), is Hull's M′ signature, Weyl-equivalent to ordinary eleven-dimensional
    M-theory.
- **Higher levels in this frame** [I]: level 0 carries 54 + 45 + 1, where the 54 contains the majorant's (6,2,2) and
  the 54′ direction; level 1 is Λ³V (120); level 2 is Λ⁶V ≅ Λ⁴V (210). These are SO(10)-type tensors in their (6,4)
  forms, which the programme's KO-6 menu (10 + 126) lacks.
- **Caveats.**
  - A2 reads the fibre as E10's ten *spatial* directions, which is not its role in the programme.
  - A field theory over four-dimensional spacetime with target E10/K_(6,4) has indefinite kinetic terms: Trap 1 again.
  - E10's dynamics is naturally one-dimensional (BKL). There the single negative direction of the (9,1) Cartan space
    is the billiard's clock, not a ghost; a four-dimensional sigma model on any E10 coset has at least the
    conformal-mode ghost.

### A3. What it means for the programme [I]

- **A1 is solid, small and worth writing up.** It gives λ = −1/2 an algebraic origin inside E11, and a precise "why four
  dimensions" for the observer majorant and the PS stabiliser. It also fits Trap 1's diagnosis: the fibre belongs to
  gravity's sector (E11's level zero), not to matter.
- **A2 is a genuine structural rhyme**, worth a paragraph. It is not a mechanism.
- **Neither supplies the dynamics** the programme lacks: no PS gauge fields and no vacuum selector.
- **Next checks.**
  - Is the programme's observer polarisation R_n = τ∘T the level-zero restriction of the relation between E11's
    Cartan involution and Englert–Houart's temporal involution (X ↦ −ηXᵀη)? Their ratio on V is T; the E11 form
    supplies τ. An hour.
  - The K_(6,4)(E10) spinor representation, and whether its level-zero content matches (4,2,1) + (4̄,1,2) with the
    right chirality. A day.
  - Reading:
    - West 2001 (the gl(11) form);
    - Riccioni–West 2007 (the D = 4 decomposition);
    - Englert–Houart 2004 (the temporal involution);
    - Keurentjes 2004 (signatures);
    - Damour–Henneaux–Nicolai 2003 (billiards);
    - Damour–Kleinschmidt–Nicolai 2006 (K(E10) fermions);
    - Meissner–Nicolai 2015.
